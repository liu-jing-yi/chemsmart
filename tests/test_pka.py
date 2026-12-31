import importlib
from pathlib import Path
from types import SimpleNamespace

import click
import pytest
from click.testing import CliRunner

from chemsmart.cli.pka import rewrite_pka_batch_cli_args
from chemsmart.cli.run import run
from chemsmart.cli.sub import sub
from chemsmart.io.file import PKaCDXFile
from chemsmart.jobs.job import JobFailedError
from tests.helpers import (
    assert_pka_analysis_finds_job_outputs,
    attach_fake_array_server,
    build_pka_batch_table,
    build_pka_outputs,
    build_pka_shared,
    invoke_pka,
    invoke_pka_direct,
    invoke_sub_process_pipeline_directly,
    require_backend_pka_subcommand,
    submitted_cli_args,
    submitted_jobs,
    submitted_pka_child_jobs,
    write_program_signature_file,
    write_test_backend_project,
)


def test_rewrite_pka_batch_cli_args_empty_entry_returns_copy():
    shared = ["gaussian", "-f", "table.csv", "pka", "batch"]
    rewritten = rewrite_pka_batch_cli_args(shared, {})
    assert rewritten == shared
    assert rewritten is not shared


def test_rewrite_pka_batch_cli_args_keeps_options_the_row_leaves_unset():
    """Row fields that are absent or None leave the shared options alone."""
    shared = [
        "gaussian",
        "-f",
        "table.csv",
        "-c",
        "0",
        "-m",
        "1",
        "pka",
        "batch",
    ]
    entry = {
        "filepath": "acid2.xyz",
        "label": "acid2",
        "charge": None,
        "multiplicity": None,
    }
    rewritten = rewrite_pka_batch_cli_args(shared, entry)
    assert rewritten[rewritten.index("-c") + 1] == "0"
    assert rewritten[rewritten.index("-m") + 1] == "1"
    assert "--proton-index" not in rewritten
    assert "--scheme" not in rewritten
    assert rewritten[-1] == "submit"


def test_rewrite_pka_batch_cli_args_replaces_table_with_submit_row():
    shared = [
        "gaussian",
        "-f",
        "table.csv",
        "pka",
        "--scheme",
        "proton exchange",
        "--reference",
        "ref.xyz",
        "batch",
    ]
    entry = {
        "filepath": "acid2.xyz",
        "proton_index": 3,
        "charge": 1,
        "multiplicity": 2,
        "scheme": "direct",
        "label": "acid2",
    }
    rewritten = rewrite_pka_batch_cli_args(shared, entry)
    assert "batch" not in rewritten
    assert "submit" in rewritten
    assert "acid2.xyz" in rewritten
    assert "table.csv" not in rewritten
    assert rewritten[rewritten.index("--proton-index") + 1] == "3"
    assert rewritten[rewritten.index("--charge") + 1] == "1"
    assert rewritten[rewritten.index("--scheme") + 1] == "direct"
    assert "--reference" not in rewritten
    # Engine options must sit under gaussian/orca, before the pka group.
    assert rewritten.index("--label") < rewritten.index("pka")
    assert rewritten.index("--charge") < rewritten.index("pka")
    assert rewritten.index("--multiplicity") < rewritten.index("pka")
    assert rewritten[rewritten.index("--label") + 1] == "acid2"


def test_require_pka_batch_size_rejects_fewer_than_two():
    import click

    from chemsmart.cli.pka import require_pka_batch_size

    with pytest.raises(click.UsageError, match="at least 2 table rows"):
        require_pka_batch_size(1, unit="table rows")

    require_pka_batch_size(2, unit="table rows")


def test_resolve_array_cli_args_pka_entries_use_rewrite_callback():
    from types import SimpleNamespace

    from chemsmart.cli.pka import rewrite_pka_batch_cli_args
    from chemsmart.jobs.batch import (
        resolve_array_cli_args,
        set_job_batch_entry,
    )

    job1 = SimpleNamespace(label="acid1")
    job2 = SimpleNamespace(label="acid2")
    set_job_batch_entry(
        job1,
        {
            "filepath": "acid1.xyz",
            "proton_index": 2,
            "charge": 0,
            "multiplicity": 1,
            "scheme": "direct",
            "label": "acid1",
        },
    )
    set_job_batch_entry(
        job2,
        {
            "filepath": "acid2.xyz",
            "proton_index": 2,
            "charge": 1,
            "multiplicity": 2,
            "scheme": "direct",
            "label": "acid2",
        },
    )
    shared = ["gaussian", "-f", "table.csv", "pka", "-s", "direct", "batch"]
    cli_lists = resolve_array_cli_args(
        [job1, job2], shared, rewrite_cli=rewrite_pka_batch_cli_args
    )
    assert len(cli_lists) == 2
    assert "acid1.xyz" in cli_lists[0]
    assert "acid2.xyz" in cli_lists[1]
    assert all("submit" in args for args in cli_lists)


_ENSEMBLE_SOLVENT_CONTRADICTIONS = (
    "one job per species",
    "one solvent SP per species",
    "lowest-energy optimized conformer",
    "use the lowest conformer",
    "solvent SPs stay",
    "solvent SPs remain",
    "Solvent single-points remain one",
)


def _assert_no_ensemble_solvent_contradiction(text):
    text = " ".join(text.split())
    for phrase in _ENSEMBLE_SOLVENT_CONTRADICTIONS:
        assert phrase not in text, phrase


def _assert_ensemble_solvent_help(text):
    normalized = " ".join(text.split())
    _assert_no_ensemble_solvent_contradiction(normalized)
    assert "matching solvent single-point" in normalized
    assert "num-cores" in normalized
    assert "_c0" in normalized
    assert "_c1" in normalized


def _molecule_from_smiles(smiles):
    from rdkit import Chem
    from rdkit.Chem import AllChem

    from chemsmart.io.molecules.structure import Molecule

    rdkit_mol = Chem.MolFromSmiles(smiles)
    rdkit_mol = Chem.AddHs(rdkit_mol)
    AllChem.EmbedMolecule(rdkit_mol, randomSeed=0xC0FFEE)
    AllChem.UFFOptimizeMolecule(rdkit_mol)
    return Molecule.from_rdkit_mol(rdkit_mol)


def _capture_sub_pka_jobs(tmp_path, monkeypatch, backend, extra_sub_args):
    """Run ``chemsmart sub ... pka`` in test mode and return created jobs."""
    require_backend_pka_subcommand(sub, backend)
    config_root = write_test_backend_project(tmp_path, backend)
    monkeypatch.setenv("CHEMSMART_CONFIG_DIR", str(config_root))

    _, captured = attach_fake_array_server(monkeypatch, tmp_path)
    runner = CliRunner()
    result = runner.invoke(
        sub,
        [
            "--test",
            "--server",
            "dummy",
            "--no-scratch",
            backend,
            "-p",
            "test",
            *extra_sub_args,
        ],
    )
    return result, submitted_pka_child_jobs(captured)


def _first_hydrogen_index(molecule):
    return next(
        i + 1 for i, symbol in enumerate(molecule.symbols) if symbol == "H"
    )


def _write_crest_main_out(path, normal=True):
    text = (
        "Conformer-Rotamer Ensemble Sampling Tool\n"
        "$ crest mol.xyz --chrg 0 --uhf 0\n"
    )
    if normal:
        text += "CREST terminated normally.\n"
    else:
        text += "CREST failed.\n"
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    Path(path).write_text(text)


def _write_translated_conformers(path, molecule, n, shift=0.5):
    for index in range(n):
        frame = molecule.copy()
        frame.positions = frame.positions + [index * shift, 0.0, 0.0]
        frame.write_xyz(str(path), mode="w" if index == 0 else "a")


def _direct_pka_job(
    backend,
    molecule,
    jobrunner,
    *,
    sampling=False,
    num_conformers=1,
    label="mol_pka",
    scheme="direct",
    reference_file=None,
    reference_proton_index=None,
):
    proton_index = _first_hydrogen_index(molecule)
    molecule.charge = 0
    molecule.multiplicity = 1
    reference_kwargs = {}
    if reference_file is not None:
        reference_kwargs = {
            "reference_file": reference_file,
            "reference_proton_index": reference_proton_index,
            "reference_charge": 0,
            "reference_multiplicity": 1,
        }
    if backend == "gaussian":
        from chemsmart.jobs.gaussian.pka import GaussianpKaJob
        from chemsmart.jobs.gaussian.settings import GaussianpKaJobSettings

        settings = GaussianpKaJobSettings(
            proton_index=proton_index,
            scheme=scheme,
            functional="B3LYP",
            basis="6-31G*",
            sampling=sampling,
            num_conformers=num_conformers,
            **reference_kwargs,
        )
        job_cls = GaussianpKaJob
    else:
        from chemsmart.jobs.orca.pka import ORCApKaJob
        from chemsmart.jobs.orca.settings import ORCApKaJobSettings

        settings = ORCApKaJobSettings(
            proton_index=proton_index,
            scheme=scheme,
            functional="B3LYP",
            basis="def2-SVP",
            sampling=sampling,
            num_conformers=num_conformers,
            **reference_kwargs,
        )
        job_cls = ORCApKaJob
    return job_cls(
        molecule=molecule,
        settings=settings,
        label=label,
        jobrunner=jobrunner,
    )


def _make_crest_search_job(molecule, jobrunner, label="ha_crest"):
    from chemsmart.jobs.crest.conformers import CRESTConformerSearchJob
    from chemsmart.jobs.crest.settings import CRESTJobSettings

    settings = CRESTJobSettings.default()
    settings.jobtype = "conformers"
    settings.charge = 0 if molecule.charge is None else molecule.charge
    settings.multiplicity = (
        1 if molecule.multiplicity is None else molecule.multiplicity
    )
    return CRESTConformerSearchJob(
        molecule=molecule,
        settings=settings,
        label=label,
        jobrunner=jobrunner,
    )


@pytest.mark.parametrize("backend", ["gaussian", "orca"])
@pytest.mark.parametrize("stage", ["crest", "opt", "sp"])
def test_pka_array_task_exit_status(
    backend, stage, tmp_path, monkeypatch, setup_sub_pka_batch_test, capsys
):
    """Replay two Slurm tasks through the generated script and real CLI."""
    import runpy

    from chemsmart.jobs.crest.conformers import CRESTConformerSearchJob
    from chemsmart.jobs.gaussian.pka import GaussianpKaJob
    from chemsmart.jobs.orca.pka import ORCApKaJob
    from chemsmart.settings.submitters import ArrayRunScript

    table, captured = setup_sub_pka_batch_test(backend)
    result = CliRunner().invoke(
        sub,
        [
            "--test",
            "--server",
            "dummy",
            "--no-scratch",
            "--run-in-parallel",
            backend,
            "-p",
            "test",
            "-f",
            str(table),
            "pka",
            "-s",
            "direct",
            *(["--sampling"] if stage == "crest" else []),
            "batch",
        ],
    )
    assert result.exit_code == 0, result.output
    tasks = dict(enumerate(submitted_cli_args(captured), start=1))
    assert set(tasks) == {1, 2}
    script = tmp_path / "run_pka_array.py"
    ArrayRunScript(task_cli=tasks, filename=script).write()
    job_cls = GaussianpKaJob if backend == "gaussian" else ORCApKaJob
    first, second = submitted_pka_child_jobs(captured)
    failed_job = getattr(first, f"{stage}_jobs")[0]
    calls = []

    def run_child(child, **kwargs):
        calls.append(child.label)
        if child.PROGRAM == "crest":
            _write_crest_main_out(child.outputfile)
            child.molecule.write_xyz(child.best_file, mode="w")
        # A stale success marker must never hide an explicit engine failure.
        child.is_complete = lambda: True
        if child.label == failed_job.label:
            raise JobFailedError("simulated engine failure")

    monkeypatch.setattr(CRESTConformerSearchJob, "_run", run_child)
    monkeypatch.setattr(job_cls.opt_job_class, "_run", run_child)
    monkeypatch.setattr(job_cls.sp_job_class, "_run", run_child)
    monkeypatch.delenv("CHEMSMART_TASK_ID", raising=False)
    monkeypatch.setenv("OMP_NUM_THREADS", "1")
    monkeypatch.setenv("SLURM_ARRAY_TASK_ID", "1")
    with pytest.raises(SystemExit) as failed:
        runpy.run_path(str(script), run_name="__main__")
    assert failed.value.code == 1
    assert "simulated engine failure" in capsys.readouterr().err
    expected = [job.label for job in first.opt_jobs] if stage == "sp" else []
    assert calls == [*expected, failed_job.label]
    calls.clear()

    monkeypatch.setenv("SLURM_ARRAY_TASK_ID", "2")
    with pytest.raises(SystemExit) as succeeded:
        runpy.run_path(str(script), run_name="__main__")
    assert succeeded.value.code == 0
    assert calls == [
        job.label
        for job in second.crest_jobs + second.opt_jobs + second.sp_jobs
    ]


class TestSharedReferenceJobs:
    def test_batch_fragments_share_one_reference_opt_and_sp(
        self, tmp_path, monkeypatch, gaussian_jobrunner_no_scratch
    ):
        """Two proton-exchange jobs must launch one HRef and one Ref- pair."""
        monkeypatch.chdir(tmp_path)
        reference = tmp_path / "pyridinium_reference.xyz"
        reference.write_text(
            "3\nref\nO 0.0 0.0 0.0\nH 0.0 0.0 1.0\nH 0.0 1.0 0.0\n"
        )
        target = tmp_path / "pyridine.xyz"
        target.write_text(
            "3\npyr\nN 0.0 0.0 0.0\nH 0.0 0.0 1.0\nH 0.0 1.0 0.0\n"
        )

        from chemsmart.io.molecules.structure import Molecule
        from chemsmart.jobs.job import Job

        molecule = Molecule.from_filepath(str(target))
        calls = []

        def _fake_run(self, **kwargs):
            calls.append(self.label)
            Path(self.inputfile).write_text("")

        monkeypatch.setattr(Job, "run", _fake_run)

        first = _direct_pka_job(
            "gaussian",
            molecule,
            gaussian_jobrunner_no_scratch,
            label="pyridine_series_frag1_pka",
            scheme="proton exchange",
            reference_file=str(reference),
            reference_proton_index=2,
        )
        second = _direct_pka_job(
            "gaussian",
            molecule,
            gaussian_jobrunner_no_scratch,
            label="pyridine_series_frag2_pka",
            scheme="proton exchange",
            reference_file=str(reference),
            reference_proton_index=2,
        )

        assert (
            first.ref_acid_opt_jobs[0].label == "pyridinium_reference_HRef_opt"
        )
        assert (
            first.ref_conjugate_base_opt_jobs[0].label
            == "pyridinium_reference_Ref_opt"
        )
        assert (
            first.ref_acid_sp_jobs[0].label
            == "pyridinium_reference_HRef_sp_SMD_water"
        )
        assert (
            first.ref_conjugate_base_sp_jobs[0].label
            == "pyridinium_reference_Ref_sp_SMD_water"
        )
        assert [job.label for job in second.ref_opt_jobs] == [
            job.label for job in first.ref_opt_jobs
        ]
        assert [job.label for job in second.ref_sp_jobs] == [
            job.label for job in first.ref_sp_jobs
        ]
        assert (
            first.protonated_opt_jobs[0].label
            != second.protonated_opt_jobs[0].label
        )

        first._run_ref_opt_jobs()
        second._run_ref_opt_jobs()
        first._run_ref_opt_jobs()
        first._run_shared_reference_jobs(
            first.ref_sp_jobs, "reference solution phase SP"
        )
        second._run_shared_reference_jobs(
            second.ref_sp_jobs, "reference solution phase SP"
        )
        second._run_shared_reference_jobs(
            second.ref_sp_jobs, "reference solution phase SP"
        )

        assert calls == [
            "pyridinium_reference_HRef_opt",
            "pyridinium_reference_Ref_opt",
            "pyridinium_reference_HRef_sp_SMD_water",
            "pyridinium_reference_Ref_sp_SMD_water",
        ]

    def test_batch_fragments_share_one_reference_crest(
        self, tmp_path, monkeypatch, gaussian_jobrunner_no_scratch
    ):
        """Two fragments launch one HRef CREST and one Ref- CREST."""
        monkeypatch.chdir(tmp_path)
        reference = tmp_path / "pyridinium_reference.xyz"
        reference.write_text(
            "3\nref\nO 0.0 0.0 0.0\nH 0.0 0.0 1.0\nH 0.0 1.0 0.0\n"
        )
        target = tmp_path / "pyridine.xyz"
        target.write_text(
            "3\npyr\nN 0.0 0.0 0.0\nH 0.0 0.0 1.0\nH 0.0 1.0 0.0\n"
        )

        from chemsmart.io.molecules.structure import Molecule
        from chemsmart.jobs.job import Job

        molecule = Molecule.from_filepath(str(target))
        calls = []

        def _fake_run(self, **kwargs):
            calls.append(self.label)
            assert self.jobrunner.PROGRAM == "crest"
            Path(self.xyzfile).parent.mkdir(parents=True, exist_ok=True)
            Path(self.xyzfile).write_text("")
            _write_crest_main_out(self.outputfile)
            self.molecule.write_xyz(self.best_file, mode="w")

        monkeypatch.setattr(Job, "run", _fake_run)

        first = _direct_pka_job(
            "gaussian",
            molecule,
            gaussian_jobrunner_no_scratch,
            sampling=True,
            label="pyridine_series_frag1_pka",
            scheme="proton exchange",
            reference_file=str(reference),
            reference_proton_index=2,
        )
        second = _direct_pka_job(
            "gaussian",
            molecule,
            gaussian_jobrunner_no_scratch,
            sampling=True,
            label="pyridine_series_frag2_pka",
            scheme="proton exchange",
            reference_file=str(reference),
            reference_proton_index=2,
        )

        assert (
            first.ref_acid_crest_job.label == "pyridinium_reference_HRef_crest"
        )
        assert (
            second.ref_acid_crest_job.label == first.ref_acid_crest_job.label
        )
        assert (
            first.protonated_crest_job.label
            != second.protonated_crest_job.label
        )

        first._run_crest_jobs()
        first._run_ref_crest_jobs()
        second._run_crest_jobs()
        second._run_ref_crest_jobs()
        first._run_crest_jobs()
        first._run_ref_crest_jobs()

        assert calls.count("pyridinium_reference_HRef_crest") == 1
        assert calls.count("pyridinium_reference_Ref_crest") == 1

        for job in (first, second):
            selected = job._selected_crest_conformers()
            assert [len(group) for group in selected] == [2, 2, 2, 2]
        _write_crest_main_out(
            first.ref_acid_crest_job.outputfile, normal=False
        )
        with pytest.raises(
            JobFailedError, match=first.ref_acid_crest_job.label
        ):
            second._selected_crest_conformers()

    def test_sibling_waits_for_running_reference_crest(
        self, tmp_path, monkeypatch, gaussian_jobrunner_no_scratch
    ):
        """A fragment waits while another process still holds the CREST lock."""
        monkeypatch.chdir(tmp_path)
        reference = tmp_path / "pyridinium_reference.xyz"
        reference.write_text(
            "3\nref\nO 0.0 0.0 0.0\nH 0.0 0.0 1.0\nH 0.0 1.0 0.0\n"
        )
        target = tmp_path / "pyridine.xyz"
        target.write_text(
            "3\npyr\nN 0.0 0.0 0.0\nH 0.0 0.0 1.0\nH 0.0 1.0 0.0\n"
        )

        from chemsmart.io.molecules.structure import Molecule
        from chemsmart.jobs.job import Job

        molecule = Molecule.from_filepath(str(target))
        calls = []

        def _fake_run(self, **kwargs):
            calls.append(self.label)

        monkeypatch.setattr(Job, "run", _fake_run)

        job = _direct_pka_job(
            "gaussian",
            molecule,
            gaussian_jobrunner_no_scratch,
            sampling=True,
            label="pyridine_series_frag2_pka",
            scheme="proton exchange",
            reference_file=str(reference),
            reference_proton_index=2,
        )
        href = job.ref_acid_crest_job
        ref = job.ref_conjugate_base_crest_job
        Path(href.inputfile).parent.mkdir(parents=True, exist_ok=True)
        Path(href.inputfile).write_text("")
        Path(href.inputfile + ".lock").write_text("running\n")
        ref.is_complete = lambda: True

        def _sleep(seconds):
            href.is_complete = lambda: True

        monkeypatch.setattr("chemsmart.jobs.chain.pka.time.sleep", _sleep)

        job._run_ref_crest_jobs()

        assert calls == []
        assert href.is_complete() is True


class TestAqueousProtonSolutionFreeEnergy:
    def test_value_at_298_15_k(self):
        from chemsmart.analysis.pka import (
            aqueous_proton_solution_free_energy_kcal_mol,
        )

        g_soln = aqueous_proton_solution_free_energy_kcal_mol(298.15)
        assert g_soln == pytest.approx(-270.3, abs=0.05)

    def test_temperature_dependence_of_gas_and_standard_state_terms(self):
        import math

        from chemsmart.analysis.pka import (
            aqueous_proton_solution_free_energy_kcal_mol,
        )
        from chemsmart.utils.constants import R, atm_to_pa, energy_conversion

        delta_g_solv = -265.9
        entropy_kcal_mol_k = 26.016 / 1000.0
        r_kcal_mol_k = energy_conversion("j/mol", "kcal/mol", R)
        r_liter_atm_mol_k = R / atm_to_pa * 1000.0

        def gas_plus_standard_state(temperature):
            g_gas = (
                2.5 * r_kcal_mol_k * temperature
                - temperature * entropy_kcal_mol_k
            )
            g_std = (
                r_kcal_mol_k
                * temperature
                * math.log(r_liter_atm_mol_k * temperature)
            )
            return g_gas + g_std

        g_298 = aqueous_proton_solution_free_energy_kcal_mol(
            298.15, delta_g_solv=delta_g_solv
        )
        g_373 = aqueous_proton_solution_free_energy_kcal_mol(
            373.15, delta_g_solv=delta_g_solv
        )
        assert g_298 - delta_g_solv == pytest.approx(
            gas_plus_standard_state(298.15)
        )
        assert g_373 - delta_g_solv == pytest.approx(
            gas_plus_standard_state(373.15)
        )
        assert g_373 != pytest.approx(g_298)

    def test_compute_pka_direct_uses_computed_default(
        self, install_fake_thermochemistry, tmp_path, monkeypatch
    ):
        files = build_pka_outputs(tmp_path, "gaussian")
        install_fake_thermochemistry()
        from chemsmart.analysis.pka import (
            aqueous_proton_solution_free_energy_kcal_mol,
            compute_pka,
        )

        result = compute_pka(
            ha_gas_file=files["ha.log"],
            a_gas_file=files["a.log"],
            ha_solv_file=files["has.log"],
            a_solv_file=files["as.log"],
            scheme="direct",
            temperature=298.15,
        )
        expected = aqueous_proton_solution_free_energy_kcal_mol(298.15)
        assert result["delta_G_proton_kcal_mol"] == pytest.approx(expected)
        assert result["delta_G_proton_user_supplied"] is False

    def test_compute_pka_direct_honors_user_override(
        self, install_fake_thermochemistry, tmp_path, monkeypatch
    ):
        files = build_pka_outputs(tmp_path, "gaussian")
        install_fake_thermochemistry()
        from chemsmart.cli.pka import compute_pka

        result = compute_pka(
            ha_gas_file=files["ha.log"],
            a_gas_file=files["a.log"],
            ha_solv_file=files["has.log"],
            a_solv_file=files["as.log"],
            scheme="direct",
            temperature=298.15,
            delta_G_proton=-270.0,
        )
        assert result["delta_G_proton_kcal_mol"] == -270.0
        assert result["delta_G_proton_user_supplied"] is True


class TestPkaEnsembleAnalysis:
    """Ensemble G_eff analysis for multi-conformer pKa outputs."""

    def test_ensemble_effective_free_energy_two_equal_g(self):
        import math

        from chemsmart.analysis.pka import ensemble_effective_free_energy
        from chemsmart.utils.constants import R, energy_conversion

        g = -1.0
        temperature = 298.15
        g_eff = ensemble_effective_free_energy([g, g], temperature)
        rt_hartree = energy_conversion("j/mol", "hartree", R * temperature)
        assert g_eff == pytest.approx(g - rt_hartree * math.log(2))

    def test_ensemble_effective_free_energy_single_value_unchanged(self):
        from chemsmart.analysis.pka import ensemble_effective_free_energy

        assert ensemble_effective_free_energy([-0.5], 298.15) == pytest.approx(
            -0.5
        )

    def test_compute_pka_two_file_pairs_uses_g_eff(
        self, install_fake_thermochemistry, tmp_path, monkeypatch
    ):
        import math

        files = build_pka_outputs(tmp_path, "gaussian")
        install_fake_thermochemistry()
        ha2 = tmp_path / "ha2.log"
        a2 = tmp_path / "a2.log"
        has2 = tmp_path / "has2.log"
        as2 = tmp_path / "as2.log"
        for path in (ha2, a2, has2, as2):
            write_program_signature_file(path, "gaussian")

        from chemsmart.cli.pka import compute_pka
        from chemsmart.utils.constants import R, energy_conversion

        temperature = 298.15
        single = compute_pka(
            ha_gas_file=files["ha.log"],
            a_gas_file=files["a.log"],
            ha_solv_file=files["has.log"],
            a_solv_file=files["as.log"],
            scheme="direct",
            temperature=temperature,
        )
        result = compute_pka(
            ha_gas_file=[files["ha.log"], str(ha2)],
            a_gas_file=[files["a.log"], str(a2)],
            ha_solv_file=[files["has.log"], str(has2)],
            a_solv_file=[files["as.log"], str(as2)],
            scheme="direct",
            temperature=temperature,
        )
        rt_hartree = energy_conversion("j/mol", "hartree", R * temperature)
        expected_g_ha = single["G_soln_HA_au"] - rt_hartree * math.log(2)
        expected_g_a = single["G_soln_A_au"] - rt_hartree * math.log(2)
        assert result["G_soln_HA_au"] == pytest.approx(expected_g_ha)
        assert result["G_soln_A_au"] == pytest.approx(expected_g_a)
        assert result["num_conformers_HA"] == 2
        assert result["num_conformers_A"] == 2

    def test_print_pka_summary_mentions_ensemble_g_eff(
        self, install_fake_thermochemistry, tmp_path, monkeypatch, capsys
    ):
        files = build_pka_outputs(tmp_path, "gaussian")
        install_fake_thermochemistry()
        ha2 = tmp_path / "ha2.log"
        a2 = tmp_path / "a2.log"
        has2 = tmp_path / "has2.log"
        as2 = tmp_path / "as2.log"
        for path in (ha2, a2, has2, as2):
            write_program_signature_file(path, "gaussian")

        from chemsmart.cli.pka import print_pka_summary

        print_pka_summary(
            ha_gas_file=[files["ha.log"], str(ha2)],
            a_gas_file=[files["a.log"], str(a2)],
            ha_solv_file=[files["has.log"], str(has2)],
            a_solv_file=[files["as.log"], str(as2)],
            scheme="direct",
            temperature=298.15,
        )
        output = capsys.readouterr().out
        assert "G_eff" in output
        assert "2 conformers" in output

    def test_analyze_auto_discovers_ensemble(self, tmp_path, monkeypatch):
        for name in (
            "acid1_pka_HA_opt_c1.log",
            "acid1_pka_HA_opt_c2.log",
            "acid1_pka_A_opt_c1.log",
            "acid1_pka_A_opt_c2.log",
            "acid1_pka_HA_sp_c1.log",
            "acid1_pka_HA_sp_c2.log",
            "acid1_pka_A_sp_c1.log",
            "acid1_pka_A_sp_c2.log",
        ):
            write_program_signature_file(tmp_path / name, "gaussian")

        called = {}

        def _fake_print(*args, **kwargs):
            called["kwargs"] = kwargs

        import chemsmart.cli.pka as pka_cli

        monkeypatch.setattr(pka_cli, "print_pka_summary", _fake_print)
        runner = CliRunner()
        result = runner.invoke(
            run,
            [
                "pka",
                "-s",
                "direct",
                "analyze",
                "-ha",
                str(tmp_path / "acid1_pka_HA_opt_c1.log"),
            ],
        )
        assert result.exit_code == 0, result.output
        assert called["kwargs"]["ha_gas_file"] == [
            str(tmp_path / "acid1_pka_HA_opt_c1.log"),
            str(tmp_path / "acid1_pka_HA_opt_c2.log"),
        ]
        assert called["kwargs"]["a_gas_file"] == [
            str(tmp_path / "acid1_pka_A_opt_c1.log"),
            str(tmp_path / "acid1_pka_A_opt_c2.log"),
        ]
        assert called["kwargs"]["ha_solv_file"] == [
            str(tmp_path / "acid1_pka_HA_sp_c1.log"),
            str(tmp_path / "acid1_pka_HA_sp_c2.log"),
        ]
        assert called["kwargs"]["a_solv_file"] == [
            str(tmp_path / "acid1_pka_A_sp_c1.log"),
            str(tmp_path / "acid1_pka_A_sp_c2.log"),
        ]


class TestPkaCrestSampling:
    """CREST sampling helpers, pKa job labels, and conformer extract path."""

    def test_pka_subjob_label_n1_and_n_greater_than_1(self):
        from chemsmart.utils.datasets import pka_subjob_label

        assert (
            pka_subjob_label("mol_pka", "HA", "opt", 1, 1) == "mol_pka_HA_opt"
        )
        assert pka_subjob_label("mol_pka", "A", "sp", 2, 1) == "mol_pka_A_sp"
        assert (
            pka_subjob_label("mol_pka", "HA", "opt", 1, 3)
            == "mol_pka_HA_opt_c1"
        )
        assert (
            pka_subjob_label("mol_pka", "A", "sp", 2, 3) == "mol_pka_A_sp_c2"
        )

    def test_select_crest_conformers_rejects_missing_output(
        self, temporary_working_dir, water_molecule, crest_jobrunner_no_scratch
    ):
        from chemsmart.jobs.chain.sampling import select_crest_conformers

        crest_job = _make_crest_search_job(
            water_molecule, crest_jobrunner_no_scratch
        )
        with pytest.raises(JobFailedError, match=crest_job.label):
            select_crest_conformers(crest_job, 1, water_molecule)

    def test_missing_crest_output_cannot_report_a_completed_cycle(
        self,
        tmp_path,
        monkeypatch,
        water_molecule,
        gaussian_jobrunner_no_scratch,
    ):
        monkeypatch.chdir(tmp_path)
        job = _direct_pka_job(
            "gaussian",
            water_molecule,
            gaussian_jobrunner_no_scratch,
            sampling=True,
        )
        monkeypatch.setattr(job, "_run_crest_jobs", lambda: None)
        monkeypatch.setattr(
            job,
            "_run_opt_jobs",
            lambda: pytest.fail("Unexpected optimization"),
        )
        with pytest.raises(
            JobFailedError, match=job.protonated_crest_job.label
        ):
            job.run()

    @pytest.mark.parametrize("count", [1, 3])
    @pytest.mark.parametrize(
        "case", ["failed", "missing", "corrupt", "empty", "truncated", "io"]
    )
    def test_sampling_rejects_unusable_crest_results(
        self,
        tmp_path,
        monkeypatch,
        water_molecule,
        crest_jobrunner_no_scratch,
        count,
        case,
    ):
        from chemsmart.io.molecules.structure import Molecule
        from chemsmart.jobs.chain.sampling import select_crest_conformers

        monkeypatch.chdir(tmp_path)
        job = _make_crest_search_job(
            water_molecule, crest_jobrunner_no_scratch
        )
        _write_crest_main_out(job.outputfile, normal=case != "failed")
        if case != "missing":
            # Neither partial results nor a second file may hide a failed read.
            water_molecule.write_xyz(job.best_file, mode="w")
            water_molecule.write_xyz(job.conformers_file, mode="w")
        preferred = Path(job.best_file if count == 1 else job.conformers_file)
        if case == "corrupt":
            preferred.write_text("invalid XYZ header\n")
        elif case == "empty":
            preferred.write_text("")
        elif case == "truncated":
            preferred.write_text("3\nwater\nO 0 0 0\nH 0 0 1\n")
        elif case == "io":

            def fail_read(*args, **kwargs):
                raise OSError(5, "Input/output error")

            monkeypatch.setattr(Molecule, "from_filepath", fail_read)

        with pytest.raises(JobFailedError, match=job.label) as err:
            select_crest_conformers(job, count, water_molecule)
        if case == "failed":
            assert "did not terminate normally" in str(err.value)
        elif case == "io":
            assert "Input/output error" in str(err.value)

    @pytest.mark.parametrize("backend", ["gaussian", "orca"])
    @pytest.mark.parametrize("reference", [False, True])
    def test_failed_sampling_blocks_dft_and_cached_completion(
        self,
        tmp_path,
        monkeypatch,
        water_molecule,
        gaussian_jobrunner_no_scratch,
        orca_jobrunner_no_scratch,
        backend,
        reference,
    ):
        monkeypatch.chdir(tmp_path)
        runner = (
            gaussian_jobrunner_no_scratch
            if backend == "gaussian"
            else orca_jobrunner_no_scratch
        )
        ref = tmp_path / "ref.xyz"
        water_molecule.write_xyz(str(ref), mode="w")
        job = _direct_pka_job(
            backend,
            water_molecule,
            runner,
            sampling=True,
            scheme="proton exchange",
            reference_file=str(ref),
            reference_proton_index=_first_hydrogen_index(water_molecule),
        )
        for child in (
            job.opt_jobs + job.sp_jobs + job.ref_opt_jobs + job.ref_sp_jobs
        ):
            child.is_complete = lambda: True
        for child in job.crest_jobs + job.ref_crest_jobs:
            _write_crest_main_out(child.outputfile)
            child.molecule.write_xyz(child.best_file, mode="w")
        assert job.is_complete()
        bad = job.ref_crest_jobs[-1] if reference else job.crest_jobs[-1]
        Path(bad.best_file).unlink()
        assert not job.is_complete()
        bad.molecule.write_xyz(bad.best_file, mode="w")
        _write_crest_main_out(bad.outputfile, normal=False)
        assert not job.is_complete()

        def failed_search():
            raise JobFailedError("simulated CREST failure")

        monkeypatch.setattr(bad, "run", failed_search)
        monkeypatch.setattr(
            job, "_run_opt_jobs", lambda: pytest.fail("Unexpected DFT")
        )
        with pytest.raises(
            JobFailedError, match="simulated CREST failure"
        ) as err:
            job.run()
        assert bad.label in str(err.value)
        assert not Path(job._reference_lock_path(bad)).exists()

    @pytest.mark.parametrize(
        "species, expected", [("styrene", 1), ("octane", 3)]
    )
    def test_sampling_real_crest_ensembles(
        self,
        species,
        expected,
        crest_outputs_directory,
        crest_jobrunner_no_scratch,
        tmp_path,
        monkeypatch,
    ):
        import shutil

        from chemsmart.io.molecules.structure import Molecule
        from chemsmart.jobs.chain.sampling import select_crest_conformers

        monkeypatch.chdir(tmp_path)
        folder = Path(crest_outputs_directory) / f"{species}_conformers"
        source = Molecule.from_filepath(folder / "crest_input_copy.xyz")
        source.charge, source.multiplicity = 0, 1
        job = _make_crest_search_job(source, crest_jobrunner_no_scratch)
        Path(job.folder).mkdir()
        shutil.copyfile(folder / f"{species}_conformers.out", job.outputfile)
        shutil.copyfile(folder / "crest_conformers.xyz", job.conformers_file)
        shutil.copyfile(folder / "crest_best.xyz", job.best_file)
        selected = select_crest_conformers(job, 3, source)
        assert len(selected) == expected
        assert all(
            (mol.charge, mol.multiplicity) == (0, 1) for mol in selected
        )
        if expected == 1:
            Path(job.conformers_file).unlink()
            assert len(select_crest_conformers(job, 3, source)) == 1
        else:
            # A complete first frame can mask loss of the rest of an ensemble.
            selected[0].write_xyz(job.conformers_file, mode="w")
            with pytest.raises(JobFailedError, match="incomplete ensemble"):
                select_crest_conformers(job, 3, source)

    def test_select_crest_conformers_fewer_than_n_uses_available(
        self,
        temporary_working_dir,
        water_molecule,
        crest_jobrunner_no_scratch,
        caplog,
    ):
        import logging

        from chemsmart.jobs.chain.sampling import select_crest_conformers

        water_molecule.charge = 0
        water_molecule.multiplicity = 1
        crest_job = _make_crest_search_job(
            water_molecule, crest_jobrunner_no_scratch, label="short_crest"
        )
        _write_crest_main_out(crest_job.outputfile, normal=True)
        _write_translated_conformers(
            Path(crest_job.folder) / "crest_conformers.xyz",
            water_molecule,
            2,
        )
        with caplog.at_level(logging.WARNING):
            selected = select_crest_conformers(crest_job, 3, water_molecule)
        assert len(selected) == 2
        assert selected[0].charge == 0
        assert "requested 3" in caplog.text

    def test_select_crest_conformers_slices_fixture_ensemble(
        self,
        temporary_working_dir,
        crest_jobrunner_no_scratch,
        multiple_molecules_xyz_file,
    ):
        import shutil

        from chemsmart.io.molecules.structure import Molecule
        from chemsmart.jobs.chain.sampling import select_crest_conformers

        source = Molecule.from_filepath(multiple_molecules_xyz_file, index="1")
        source.charge = 0
        source.multiplicity = 1
        crest_job = _make_crest_search_job(
            source, crest_jobrunner_no_scratch, label="ens_crest"
        )
        _write_crest_main_out(crest_job.outputfile, normal=True)
        shutil.copy(
            multiple_molecules_xyz_file,
            Path(crest_job.folder) / "crest_conformers.xyz",
        )
        selected = select_crest_conformers(crest_job, 3, source)
        expected = Molecule.from_filepath(
            multiple_molecules_xyz_file, index=":", return_list=True
        )[:3]
        assert len(selected) == 3
        for got, want in zip(selected, expected):
            assert got.positions == pytest.approx(want.positions)
            assert got.charge == 0

    @pytest.mark.parametrize("backend", ["gaussian", "orca"])
    def test_default_path_has_no_crest_jobs_and_keeps_labels(
        self,
        backend,
        single_molecule_xyz_file,
        gaussian_jobrunner_no_scratch,
        orca_jobrunner_no_scratch,
    ):
        from chemsmart.io.molecules.structure import Molecule

        jobrunner = {
            "gaussian": gaussian_jobrunner_no_scratch,
            "orca": orca_jobrunner_no_scratch,
        }[backend]
        mol = Molecule.from_filepath(single_molecule_xyz_file)
        job = _direct_pka_job(backend, mol, jobrunner, label="1a_pka")
        assert job.crest_jobs == []
        assert job.protonated_crest_job is None
        assert job.conjugate_base_crest_job is None
        assert job.protonated_job.label == "1a_pka_HA_opt"
        assert job.conjugate_base_job.label == "1a_pka_A_opt"
        if job.sp_jobs is None:
            job._create_sp_jobs()
        model = "SMD" if backend == "gaussian" else "CPCM"
        assert job.protonated_sp_job.label == f"1a_pka_HA_sp_{model}_water"
        assert job.conjugate_base_sp_job.label == f"1a_pka_A_sp_{model}_water"

    @pytest.mark.parametrize("backend", ["gaussian", "orca"])
    def test_sampling_n1_includes_original_and_crest_pairs(
        self,
        backend,
        temporary_working_dir,
        single_molecule_xyz_file,
        gaussian_jobrunner_no_scratch,
        orca_jobrunner_no_scratch,
    ):
        from chemsmart.io.molecules.structure import Molecule

        jobrunner = {
            "gaussian": gaussian_jobrunner_no_scratch,
            "orca": orca_jobrunner_no_scratch,
        }[backend]
        mol = Molecule.from_filepath(single_molecule_xyz_file)
        job = _direct_pka_job(
            backend, mol, jobrunner, sampling=True, label="1a_pka"
        )
        assert len(job.crest_jobs) == 2
        assert job.protonated_crest_job.label == "1a_pka_HA_crest"
        assert job.conjugate_base_crest_job.label == "1a_pka_A_crest"
        assert [child.label for child in job.opt_jobs] == [
            f"1a_pka_{species}_opt_c{i}"
            for species in ("HA", "A")
            for i in (0, 1)
        ]
        assert [child.label for child in job.sp_jobs] == [
            f"1a_pka_{species}_sp_c{i}"
            for species in ("HA", "A")
            for i in (0, 1)
        ]

    def test_sampling_n1_uses_extracted_crest_geometry(
        self,
        temporary_working_dir,
        single_molecule_xyz_file,
        gaussian_jobrunner_no_scratch,
    ):
        import numpy as np

        from chemsmart.io.molecules.structure import Molecule

        mol = Molecule.from_filepath(single_molecule_xyz_file)
        job = _direct_pka_job(
            "gaussian",
            mol,
            gaussian_jobrunner_no_scratch,
            sampling=True,
            label="1a_pka",
        )
        original = np.array(mol.positions, copy=True)
        shifted = mol.copy()
        shifted.positions = original + np.array([1.0, 0.0, 0.0])
        ha_crest = job.protonated_crest_job
        a_crest = job.conjugate_base_crest_job
        _write_crest_main_out(ha_crest.outputfile, normal=True)
        _write_crest_main_out(a_crest.outputfile, normal=True)
        best_path = Path(ha_crest.folder) / "crest_best.xyz"
        shifted.write_xyz(str(best_path), mode="w")
        a_crest.molecule.write_xyz(a_crest.conformers_file, mode="w")

        selected = job._selected_crest_conformers()
        assert selected is not None
        ha_confs, a_confs, *_ = selected
        assert len(ha_confs) == len(a_confs) == 2
        assert ha_confs[0].positions == pytest.approx(original)
        assert ha_confs[1].positions == pytest.approx(shifted.positions)
        assert not np.allclose(ha_confs[1].positions, original)
        job._prepare_target_opt_jobs(ha_confs, a_confs)
        assert job.protonated_job.molecule.positions == pytest.approx(original)
        assert job.protonated_opt_jobs[1].molecule.positions == pytest.approx(
            shifted.positions
        )
        assert job.protonated_job.label == "1a_pka_HA_opt_c0"

    @pytest.mark.parametrize("backend", ["gaussian", "orca"])
    def test_sampling_n3_labels_opt_c0_to_c3(
        self,
        backend,
        temporary_working_dir,
        single_molecule_xyz_file,
        gaussian_jobrunner_no_scratch,
        orca_jobrunner_no_scratch,
    ):
        from chemsmart.io.molecules.structure import Molecule

        jobrunner = {
            "gaussian": gaussian_jobrunner_no_scratch,
            "orca": orca_jobrunner_no_scratch,
        }[backend]
        mol = Molecule.from_filepath(single_molecule_xyz_file)
        job = _direct_pka_job(
            backend,
            mol,
            jobrunner,
            sampling=True,
            num_conformers=3,
            label="1a_pka",
        )
        assert [child.label for child in job.protonated_opt_jobs] == [
            "1a_pka_HA_opt_c0",
            "1a_pka_HA_opt_c1",
            "1a_pka_HA_opt_c2",
            "1a_pka_HA_opt_c3",
        ]
        assert [child.label for child in job.conjugate_base_opt_jobs] == [
            "1a_pka_A_opt_c0",
            "1a_pka_A_opt_c1",
            "1a_pka_A_opt_c2",
            "1a_pka_A_opt_c3",
        ]
        assert job.protonated_job.label == "1a_pka_HA_opt_c0"
        if job.sp_jobs is None:
            job._create_sp_jobs()
        assert [child.label for child in job.protonated_sp_jobs] == [
            "1a_pka_HA_sp_c0",
            "1a_pka_HA_sp_c1",
            "1a_pka_HA_sp_c2",
            "1a_pka_HA_sp_c3",
        ]
        assert [child.label for child in job.conjugate_base_sp_jobs] == [
            "1a_pka_A_sp_c0",
            "1a_pka_A_sp_c1",
            "1a_pka_A_sp_c2",
            "1a_pka_A_sp_c3",
        ]

    @pytest.mark.parametrize("backend", ["gaussian", "orca"])
    def test_submit_rejects_num_conformers_without_sampling(
        self, tmp_path, monkeypatch, backend
    ):
        require_backend_pka_subcommand(run, backend)
        acid = tmp_path / "acid.xyz"
        acid.write_text("2\nacid\nC 0.0 0.0 0.0\nH 0.0 0.0 1.0\n")
        config_root = write_test_backend_project(tmp_path, backend)
        monkeypatch.setenv("CHEMSMART_CONFIG_DIR", str(config_root))
        runner = CliRunner()
        result = runner.invoke(
            run,
            [
                "--no-scratch",
                "--fake",
                backend,
                "-p",
                "test",
                "-f",
                str(acid),
                "-c",
                "0",
                "-m",
                "1",
                "pka",
                "-N",
                "3",
                "-s",
                "direct",
                "submit",
            ],
        )
        assert result.exit_code != 0
        assert "-N/--num-conformers requires --sampling" in result.output


def _conformer_index(filename):
    suffix = Path(filename).stem.rsplit("_c", 1)[-1]
    if suffix.isdigit() and suffix != Path(filename).stem:
        return int(suffix)
    return 1


def _conformer_mock_energies(filename):
    """Return distinct J/mol energies so each conformer changes G_soln.

    HA and A- use different conformer slopes so the ensemble ΔG is not the
    same as the conformer-1 ΔG.
    """
    name = Path(filename).name
    index = _conformer_index(name)
    slope = 8000.0 if "_HA_" in name else 400.0
    electronic = -1.0e6 - index * slope
    if "_sp" in name:
        electronic -= 5.0e4
    return electronic, electronic + 1000.0


def _install_conformer_thermochemistry(monkeypatch):
    class _FakeThermochemistry:
        def __init__(self, filename, **kwargs):
            electronic, qh = _conformer_mock_energies(filename)
            self.electronic_energy = electronic
            self.qrrho_gibbs_free_energy = qh
            self.zero_point_energy = electronic
            self.enthalpy = electronic
            self.qrrho_enthalpy = qh
            self.gibbs_free_energy = qh

    monkeypatch.setattr(
        "chemsmart.analysis.pka.Thermochemistry",
        _FakeThermochemistry,
    )


def _touch_output(path, program):
    signature = (
        "Gaussian, Inc.\n" if program == "gaussian" else "* O   R   C   A *\n"
    )
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(signature)


class TestPkaEnsembleJobOutputs:
    """Job API, analyze, and batch-analyze share one ensemble file set."""

    def test_conformer_paths_sort_c10_after_c9(self):
        from chemsmart.utils.datasets import output_paths_in_conformer_order

        class _Job:
            def __init__(self, outputfile):
                self.outputfile = outputfile

        ordered = output_paths_in_conformer_order(
            [
                _Job("mol_HA_opt_c10.log"),
                _Job("mol_HA_opt_c2.log"),
                _Job("mol_HA_opt_c9.log"),
                _Job("mol_HA_opt_c1.log"),
            ]
        )
        assert [Path(path).name for path in ordered] == [
            "mol_HA_opt_c1.log",
            "mol_HA_opt_c2.log",
            "mol_HA_opt_c9.log",
            "mol_HA_opt_c10.log",
        ]

    def test_mismatched_gas_and_sp_counts_name_the_species(self):
        from chemsmart.utils.datasets import collect_pka_species_outputs

        class _Job:
            def __init__(self, outputfile):
                self.outputfile = outputfile

        with pytest.raises(
            ValueError,
            match=r"HA gas-phase and solvent file counts must match \(2 vs 1\)",
        ):
            collect_pka_species_outputs(
                ha_opt_jobs=[_Job("ha_c1.log"), _Job("ha_c2.log")],
                a_opt_jobs=[_Job("a_c1.log")],
                ha_sp_jobs=[_Job("ha_sp_c1.log")],
                a_sp_jobs=[_Job("a_sp_c1.log")],
            )

    @pytest.mark.parametrize("backend", ["gaussian", "orca"])
    def test_one_conformer_paths_stay_legacy(
        self,
        backend,
        temporary_working_dir,
        single_molecule_xyz_file,
        gaussian_jobrunner_no_scratch,
        orca_jobrunner_no_scratch,
        monkeypatch,
    ):
        from chemsmart.cli.pka import compute_pka
        from chemsmart.io.molecules.structure import Molecule

        _install_conformer_thermochemistry(monkeypatch)
        jobrunner = {
            "gaussian": gaussian_jobrunner_no_scratch,
            "orca": orca_jobrunner_no_scratch,
        }[backend]
        mol = Molecule.from_filepath(single_molecule_xyz_file)
        job = _direct_pka_job(backend, mol, jobrunner, label="legacy_pka")
        monkeypatch.setattr(job, "_opt_jobs_are_complete", lambda: True)
        files = job._pka_output_files()
        assert list(files) == ["HA", "A-"]
        for species in ("HA", "A-"):
            assert len(files[species]["gas"]) == 1
            assert len(files[species]["solv"]) == 1
            assert "_c" not in Path(files[species]["gas"][0]).name
            assert "_c" not in Path(files[species]["solv"][0]).name

        job_result = job.print_thermochemistry()
        analyzed = compute_pka(
            ha_gas_file=files["HA"]["gas"][0],
            a_gas_file=files["A-"]["gas"][0],
            ha_solv_file=files["HA"]["solv"][0],
            a_solv_file=files["A-"]["solv"][0],
            scheme="direct",
        )
        assert job_result["pKa"] == pytest.approx(analyzed["pKa"])
        assert job_result["num_conformers_HA"] == 1
        thermo = job.compute_thermochemistry()
        assert isinstance(thermo["HA"], dict)
        assert thermo["HA"]["name"] == "HA"

    @pytest.mark.parametrize("backend", ["gaussian", "orca"])
    def test_three_crest_frames_and_original_pass_four_gas_and_sp_paths(
        self,
        backend,
        temporary_working_dir,
        single_molecule_xyz_file,
        gaussian_jobrunner_no_scratch,
        orca_jobrunner_no_scratch,
    ):
        from chemsmart.io.molecules.structure import Molecule

        jobrunner = {
            "gaussian": gaussian_jobrunner_no_scratch,
            "orca": orca_jobrunner_no_scratch,
        }[backend]
        mol = Molecule.from_filepath(single_molecule_xyz_file)
        job = _direct_pka_job(
            backend,
            mol,
            jobrunner,
            sampling=True,
            num_conformers=3,
            label="acid_pka",
        )
        files = job._pka_output_files()
        for species, gas_tag, solv_tag in (
            ("HA", "HA_opt", "HA_sp"),
            ("A-", "A_opt", "A_sp"),
        ):
            gas_names = [Path(path).name for path in files[species]["gas"]]
            solv_names = [Path(path).name for path in files[species]["solv"]]
            assert gas_names == [
                f"acid_pka_{gas_tag}_c0.{_output_ext(backend)}",
                f"acid_pka_{gas_tag}_c1.{_output_ext(backend)}",
                f"acid_pka_{gas_tag}_c2.{_output_ext(backend)}",
                f"acid_pka_{gas_tag}_c3.{_output_ext(backend)}",
            ]
            assert solv_names == [
                f"acid_pka_{solv_tag}_c0.{_output_ext(backend)}",
                f"acid_pka_{solv_tag}_c1.{_output_ext(backend)}",
                f"acid_pka_{solv_tag}_c2.{_output_ext(backend)}",
                f"acid_pka_{solv_tag}_c3.{_output_ext(backend)}",
            ]

    @pytest.mark.parametrize("backend", ["gaussian", "orca"])
    def test_reference_ensembles_include_all_four_species(
        self,
        backend,
        temporary_working_dir,
        single_molecule_xyz_file,
        gaussian_jobrunner_no_scratch,
        orca_jobrunner_no_scratch,
        monkeypatch,
    ):
        from chemsmart.io.molecules.structure import Molecule
        from chemsmart.utils.datasets import PKaOutputTable

        jobrunner = {
            "gaussian": gaussian_jobrunner_no_scratch,
            "orca": orca_jobrunner_no_scratch,
        }[backend]
        reference = temporary_working_dir / "ref_acid.xyz"
        reference.write_text("2\nref\nO 0.0 0.0 0.0\nH 0.0 0.0 1.0\n")
        mol = Molecule.from_filepath(single_molecule_xyz_file)
        job = _direct_pka_job(
            backend,
            mol,
            jobrunner,
            sampling=True,
            num_conformers=3,
            label="acid_pka",
            scheme="proton exchange",
            reference_file=str(reference),
            reference_proton_index=2,
        )
        files = job._pka_output_files()
        assert list(files) == ["HA", "A-", "HRef", "Ref-"]
        for species in files:
            assert len(files[species]["gas"]) == 4
            assert len(files[species]["solv"]) == 4
            gas_indexes = [
                Path(path).stem.rsplit("_c", 1)[1]
                for path in files[species]["gas"]
            ]
            solv_indexes = [
                Path(path).stem.rsplit("_c", 1)[1]
                for path in files[species]["solv"]
            ]
            assert gas_indexes == ["0", "1", "2", "3"]
            assert solv_indexes == ["0", "1", "2", "3"]

        for group in files.values():
            for path in group["gas"] + group["solv"]:
                _touch_output(path, backend)

        # Use real backend filenames, including ORCA's ref_c0 and ref_cb_c0.
        # A broad ref_c* glob must not mix these two species.
        captured = {}
        monkeypatch.setattr(
            "chemsmart.cli.pka.print_pka_summary",
            lambda **kwargs: captured.update(kwargs),
        )
        result = CliRunner().invoke(
            run,
            [
                "pka",
                "analyze",
                "-ha",
                files["HA"]["gas"][0],
                "-hr",
                files["HRef"]["gas"][0],
                "-rp",
                "4.5",
            ],
        )
        assert result.exit_code == 0, result.output
        table_path = temporary_working_dir / "outputs.csv"
        table_path.write_text(
            "basename,href_gas,ref_gas,href_sp,ref_sp,pka_ref\n"
            f"acid,{files['HRef']['gas'][0]},{files['Ref-']['gas'][0]},"
            f"{files['HRef']['solv'][0]},{files['Ref-']['solv'][0]},4.5\n"
        )
        table = PKaOutputTable.from_file(str(table_path))
        table.prepare(scheme="proton exchange")
        for species, field in (
            ("HA", "ha"),
            ("A-", "a"),
            ("HRef", "href"),
            ("Ref-", "ref"),
        ):
            for phase, column in (("gas", "gas"), ("solv", "sp")):
                expected = [
                    Path(path).resolve() for path in files[species][phase]
                ]
                cli_paths = captured[f"{field}_{phase}_file"]
                batch_paths = table.entries[0][f"{field}_{column}"]
                assert [Path(path).resolve() for path in cli_paths] == expected
                assert [
                    Path(path).resolve() for path in batch_paths
                ] == expected

    @pytest.mark.parametrize("backend", ["gaussian", "orca"])
    def test_short_search_keeps_each_original_and_its_own_optimized_sp(
        self,
        backend,
        temporary_working_dir,
        water_molecule,
        gaussian_jobrunner_no_scratch,
        orca_jobrunner_no_scratch,
        monkeypatch,
    ):
        import numpy as np

        runner = {
            "gaussian": gaussian_jobrunner_no_scratch,
            "orca": orca_jobrunner_no_scratch,
        }[backend]
        job = _direct_pka_job(
            backend, water_molecule, runner, sampling=True, num_conformers=3
        )
        # CREST returns fewer than requested, with different counts per species.
        for search, count in zip(job.crest_jobs, (1, 2)):
            _write_crest_main_out(search.outputfile)
            _write_translated_conformers(
                search.conformers_file, search.molecule, count
            )
            search.is_complete = lambda: True
        monkeypatch.setattr(job, "_run_crest_jobs", lambda: None)
        optimized = {}
        phases = []

        def run_phase(*, jobs, **kwargs):
            phases.append([child.label for child in jobs])
            for child in jobs:
                child.is_complete = lambda: True
                if "_opt_" in child.label:
                    final = child.molecule.copy()
                    final.positions = final.positions + [
                        0.0,
                        len(optimized) + 1.0,
                        0.0,
                    ]
                    optimized[child.label] = final
                    child._output = lambda mol=final: SimpleNamespace(
                        normal_termination=True, molecule=mol
                    )

        monkeypatch.setattr(
            "chemsmart.jobs.chain.pka.run_phase_jobs", run_phase
        )
        if backend == "orca":
            monkeypatch.setattr(
                job, "_subjob_output", lambda child, **kw: child._output()
            )
        job._run()
        assert phases == [
            [
                f"mol_pka_{species}_{stage}_c{i}"
                for species, count in (("HA", 2), ("A", 3))
                for i in range(count)
            ]
            for stage in ("opt", "sp")
        ]
        for search, opts in zip(
            job.crest_jobs,
            (job.protonated_opt_jobs, job.conjugate_base_opt_jobs),
        ):
            np.testing.assert_allclose(
                opts[0].molecule.positions, search.molecule.positions
            )
            assert opts[0].molecule is not search.molecule
            assert all(
                (opt.molecule.charge, opt.molecule.multiplicity)
                == (search.molecule.charge, search.molecule.multiplicity)
                for opt in opts
            )
        for sp in job.sp_jobs:
            final = optimized[sp.label.replace("_sp_", "_opt_")]
            np.testing.assert_allclose(sp.molecule.positions, final.positions)
        assert job.is_complete()
        job.protonated_sp_jobs[0].is_complete = lambda: False
        assert not job.is_complete()

    def test_reference_series_excludes_similarly_named_files(self, tmp_path):
        from chemsmart.utils.datasets import glob_pka_ensemble_files

        base = tmp_path / "ref [1]"
        for suffix in ("_c0", "_c1", "_c10", "_c2", "_cb_c0", "_crest_c1"):
            Path(f"{base}{suffix}.out").touch()
        assert glob_pka_ensemble_files(str(base), "_c*", "", (".out",)) == [
            f"{base}_c{i}.out" for i in (0, 1, 2, 10)
        ]

    def test_mismatched_original_and_crest_indices_are_rejected(self):
        from chemsmart.analysis.pka import _species_solution_free_energy

        with pytest.raises(
            ValueError, match="HA conformer indices must match"
        ):
            _species_solution_free_energy(
                ["ha_opt_c0.log", "ha_opt_c1.log"],
                ["ha_sp_c1.log", "ha_sp_c2.log"],
                {},
                298.15,
                "HA",
            )

    def test_gaussian_sp_phase_rebuilds_after_early_output_collection(
        self,
        single_molecule_xyz_file,
        gaussian_jobrunner_no_scratch,
        monkeypatch,
    ):
        """An early path collection must not freeze solvent jobs to the input geometry."""
        import numpy as np

        from chemsmart.io.molecules.structure import Molecule

        mol = Molecule.from_filepath(single_molecule_xyz_file)
        job = _direct_pka_job(
            "gaussian", mol, gaussian_jobrunner_no_scratch, label="acid_pka"
        )
        input_positions = np.array(job.protonated_sp_job.molecule.positions)
        job._pka_output_files()
        assert job.protonated_sp_job.molecule.positions == pytest.approx(
            input_positions
        )

        shifted = mol.copy()
        shifted.positions = input_positions + np.array([1.0, 0.0, 0.0])

        class _Optimized:
            normal_termination = True
            molecule = shifted

        for opt_job in job.opt_jobs:
            opt_job.is_complete = lambda: True
            opt_job._output = lambda: _Optimized()

        monkeypatch.setattr(
            "chemsmart.jobs.chain.pka.run_phase_jobs", lambda **kwargs: None
        )
        job._run_sp_jobs()
        assert job.protonated_sp_job.molecule.positions == pytest.approx(
            shifted.positions
        )
        assert not np.allclose(
            job.protonated_sp_job.molecule.positions, input_positions
        )

    def test_job_analyze_and_batch_analyze_share_ensemble_pka(
        self,
        temporary_working_dir,
        single_molecule_xyz_file,
        gaussian_jobrunner_no_scratch,
        monkeypatch,
    ):
        from chemsmart.cli.pka import compute_pka
        from chemsmart.io.molecules.structure import Molecule
        from chemsmart.utils.datasets import PKaOutputTable

        _install_conformer_thermochemistry(monkeypatch)
        mol = Molecule.from_filepath(single_molecule_xyz_file)
        job = _direct_pka_job(
            "gaussian",
            mol,
            gaussian_jobrunner_no_scratch,
            sampling=True,
            num_conformers=3,
            label="acid_pka",
        )
        monkeypatch.setattr(job, "_opt_jobs_are_complete", lambda: True)
        files = job._pka_output_files()
        for species in files:
            for path in files[species]["gas"] + files[species]["solv"]:
                _touch_output(path, "gaussian")

        job_result = job.print_thermochemistry()
        analyzed = compute_pka(
            ha_gas_file=files["HA"]["gas"],
            a_gas_file=files["A-"]["gas"],
            ha_solv_file=files["HA"]["solv"],
            a_solv_file=files["A-"]["solv"],
            scheme="direct",
        )
        first_only = compute_pka(
            ha_gas_file=files["HA"]["gas"][0],
            a_gas_file=files["A-"]["gas"][0],
            ha_solv_file=files["HA"]["solv"][0],
            a_solv_file=files["A-"]["solv"][0],
            scheme="direct",
        )

        table_path = temporary_working_dir / "outputs.csv"
        table_path.write_text("basename\nacid\n")
        table = PKaOutputTable.from_file(str(table_path))
        table.prepare(check_file_exists=True, scheme="direct")
        batch_results = table.run_pka(
            output_cls=compute_pka,
            scheme="direct",
        )

        assert job_result["num_conformers_HA"] == 4
        assert job_result["num_conformers_A"] == 4
        assert job_result["pKa"] == pytest.approx(analyzed["pKa"])
        assert batch_results[0]["pKa"] == pytest.approx(job_result["pKa"])
        assert job_result["pKa"] != pytest.approx(first_only["pKa"])

        thermo = job.compute_thermochemistry()
        assert len(thermo["HA"]) == 4
        assert len(thermo["A"]) == 4

        runner = CliRunner()
        cli_result = runner.invoke(
            run,
            [
                "pka",
                "-s",
                "direct",
                "analyze",
                "-ha",
                files["HA"]["gas"][0],
            ],
        )
        assert cli_result.exit_code == 0, cli_result.output
        assert f"{job_result['pKa']:.2f}" in cli_result.output


def _output_ext(backend):
    return "log" if backend == "gaussian" else "out"


class TestPkbConversion:
    """pKb = pKs − pKa conversion for analysis and summaries."""

    def test_pks_to_pkb_arithmetic(self):
        from chemsmart.analysis.pka import pks_to_pkb

        assert pks_to_pkb(4.5, 14.0) == pytest.approx(9.5)
        assert pks_to_pkb(6.75, 16.7) == pytest.approx(9.95)
        assert pks_to_pkb(10.0, 14.0) == pytest.approx(4.0)

    def test_resolve_pkb_reporting_defaults(self):
        from chemsmart.analysis.pka import DEFAULT_PKS, resolve_pkb_reporting

        assert resolve_pkb_reporting() == (False, None, False)
        assert resolve_pkb_reporting(pkb=False, pks=None) == (
            False,
            None,
            False,
        )
        assert resolve_pkb_reporting(pkb=True) == (True, DEFAULT_PKS, True)
        assert resolve_pkb_reporting(pkb=True, pks=16.7) == (True, 16.7, False)
        assert resolve_pkb_reporting(pkb=False, pks=16.7) == (
            True,
            16.7,
            False,
        )

    def test_compute_pka_does_not_return_pkb(
        self, install_fake_thermochemistry, tmp_path, monkeypatch
    ):
        files = build_pka_outputs(tmp_path, "gaussian")
        install_fake_thermochemistry()
        from chemsmart.cli.pka import compute_pka

        result = compute_pka(
            ha_gas_file=files["ha.log"],
            a_gas_file=files["a.log"],
            href_gas_file=files["hb.log"],
            ref_gas_file=files["b.log"],
            ha_solv_file=files["has.log"],
            a_solv_file=files["as.log"],
            href_solv_file=files["hbs.log"],
            ref_solv_file=files["bs.log"],
            pka_reference=6.75,
        )
        assert "pKa" in result
        assert "pKb" not in result
        assert "pKs" not in result

    def test_warn_if_default_pks_non_aqueous(self, caplog):
        import logging

        from chemsmart.analysis.pka import warn_if_default_pks_non_aqueous

        with caplog.at_level(logging.WARNING):
            warn_if_default_pks_non_aqueous(True, "acetonitrile")
        assert any(
            "pKs = 14.0" in rec.message and "acetonitrile" in rec.message
            for rec in caplog.records
        )

        caplog.clear()
        with caplog.at_level(logging.WARNING):
            warn_if_default_pks_non_aqueous(True, "water")
            warn_if_default_pks_non_aqueous(False, "acetonitrile")
            warn_if_default_pks_non_aqueous(True, None)
        assert not caplog.records

    def test_analyze_pkb_defaults_pks_to_14(
        self, install_fake_thermochemistry, tmp_path, monkeypatch
    ):
        files = build_pka_outputs(tmp_path, "gaussian")
        install_fake_thermochemistry()
        runner = CliRunner()
        result = runner.invoke(
            run,
            [
                "pka",
                "--pkb",
                "analyze",
                "-ha",
                files["ha.log"],
                "-a",
                files["a.log"],
                "-hr",
                files["hb.log"],
                "-r",
                files["b.log"],
                "-has",
                files["has.log"],
                "-as",
                files["as.log"],
                "--href-solv",
                files["hbs.log"],
                "--ref-solv",
                files["bs.log"],
                "-rp",
                "6.75",
            ],
        )
        assert result.exit_code == 0, result.output
        assert "pKs = 14.00 (default aqueous)" in result.output
        assert "Computed pKa(HA) = 6.75" in result.output
        assert "Computed pKb(B)  = 7.25" in result.output

    def test_analyze_pks_without_pkb_enables_reporting(
        self, install_fake_thermochemistry, tmp_path, monkeypatch
    ):
        files = build_pka_outputs(tmp_path, "gaussian")
        install_fake_thermochemistry()
        runner = CliRunner()
        result = runner.invoke(
            run,
            [
                "pka",
                "--pks",
                "16.7",
                "analyze",
                "-ha",
                files["ha.log"],
                "-a",
                files["a.log"],
                "-hr",
                files["hb.log"],
                "-r",
                files["b.log"],
                "-has",
                files["has.log"],
                "-as",
                files["as.log"],
                "--href-solv",
                files["hbs.log"],
                "--ref-solv",
                files["bs.log"],
                "-rp",
                "6.75",
            ],
        )
        assert result.exit_code == 0, result.output
        assert "pKs = 16.70 (user-supplied)" in result.output
        assert "Computed pKa(HA) = 6.75" in result.output
        assert "Computed pKb(B)  = 9.95" in result.output

    def test_analyze_pkb_with_custom_pks(
        self, install_fake_thermochemistry, tmp_path, monkeypatch
    ):
        files = build_pka_outputs(tmp_path, "gaussian")
        install_fake_thermochemistry()
        runner = CliRunner()
        result = runner.invoke(
            run,
            [
                "pka",
                "--pkb",
                "--pks",
                "16.7",
                "analyze",
                "-ha",
                files["ha.log"],
                "-a",
                files["a.log"],
                "-hr",
                files["hb.log"],
                "-r",
                files["b.log"],
                "-has",
                files["has.log"],
                "-as",
                files["as.log"],
                "--href-solv",
                files["hbs.log"],
                "--ref-solv",
                files["bs.log"],
                "-rp",
                "6.75",
            ],
        )
        assert result.exit_code == 0, result.output
        assert "pKs = 16.70 (user-supplied)" in result.output
        assert "Computed pKb(B)  = 9.95" in result.output

    def test_batch_analyze_pkb_adds_table_columns(
        self, install_fake_thermochemistry, tmp_path, monkeypatch
    ):
        monkeypatch.chdir(tmp_path)
        basename = "target"
        for suffix in ("_pka_HA_opt", "_pka_A_opt", "_pka_HA_sp", "_pka_A_sp"):
            (tmp_path / f"{basename}{suffix}.log").write_text(
                "Gaussian, Inc.\n"
            )
        for name in ("ref_HA_opt", "ref_A_opt", "ref_HA_sp", "ref_A_sp"):
            (tmp_path / f"{name}.log").write_text("Gaussian, Inc.\n")

        table = tmp_path / "pka_output.csv"
        table.write_text(
            "basename,ha_gas,a_gas,ha_sp,a_sp,href_gas,ref_gas,href_sp,ref_sp,pka_ref\n"
            f"{basename},,,,,ref_HA_opt.log,ref_A_opt.log,ref_HA_sp.log,ref_A_sp.log,6.75\n"
        )
        install_fake_thermochemistry()

        runner = CliRunner()
        result = runner.invoke(
            run,
            ["pka", "--pkb", "batch-analyze", "-o", str(table)],
        )
        assert result.exit_code == 0, result.output
        assert "pKb" in result.output
        assert "pKs" in result.output
        assert "7.25" in result.output
        assert "14.00" in result.output

    def test_print_pka_summary_warns_default_pks_non_water(
        self, install_fake_thermochemistry, tmp_path, monkeypatch, caplog
    ):
        import logging

        files = build_pka_outputs(tmp_path, "gaussian")
        install_fake_thermochemistry()
        from chemsmart.cli.pka import print_pka_summary

        with caplog.at_level(logging.WARNING):
            print_pka_summary(
                ha_gas_file=files["ha.log"],
                a_gas_file=files["a.log"],
                href_gas_file=files["hb.log"],
                ref_gas_file=files["b.log"],
                ha_solv_file=files["has.log"],
                a_solv_file=files["as.log"],
                href_solv_file=files["hbs.log"],
                ref_solv_file=files["bs.log"],
                pka_reference=6.75,
                pkb=True,
                solvent_id="acetonitrile",
            )
        assert any(
            "pKs = 14.0" in rec.message and "acetonitrile" in rec.message
            for rec in caplog.records
        )


class TestPKa:
    """pKa CLI, batch submission, and job workflow tests."""

    def test_run_pka_detects_gaussian_and_dispatches(
        self, tmp_path, monkeypatch
    ):
        files = build_pka_outputs(tmp_path, "gaussian")
        called = {}

        def _fake_print(*args, **kwargs):
            called["kwargs"] = kwargs

        import chemsmart.cli.pka as pka_cli

        monkeypatch.setattr(pka_cli, "print_pka_summary", _fake_print)

        runner = CliRunner()
        result = invoke_pka(runner, files)

        assert result.exit_code == 0
        assert "kwargs" in called
        assert called["kwargs"]["ha_gas_file"] == files["ha.log"]
        assert called["kwargs"]["a_solv_file"] == files["as.log"]
        assert called["kwargs"]["pka_reference"] == 6.75

    def test_run_pka_direct_analyze_dispatches(self, tmp_path, monkeypatch):
        files = build_pka_outputs(tmp_path, "gaussian")
        called = {}

        def _fake_print(*args, **kwargs):
            called["kwargs"] = kwargs

        import chemsmart.cli.pka as pka_cli

        monkeypatch.setattr(pka_cli, "print_pka_summary", _fake_print)

        runner = CliRunner()
        result = invoke_pka_direct(runner, files, delta_g_proton=-270.0)

        assert result.exit_code == 0
        assert called["kwargs"]["ha_gas_file"] == files["ha.log"]
        assert called["kwargs"]["delta_G_proton"] == -270.0
        assert called["kwargs"]["scheme"] == "direct"

    def test_run_pka_detects_orca_and_dispatches(self, tmp_path, monkeypatch):
        files = build_pka_outputs(tmp_path, "orca")
        called = {}

        def _fake_print(*args, **kwargs):
            called["kwargs"] = kwargs

        import chemsmart.cli.pka as pka_cli

        monkeypatch.setattr(pka_cli, "print_pka_summary", _fake_print)

        runner = CliRunner()
        result = invoke_pka(runner, files)

        assert result.exit_code == 0
        assert "kwargs" in called
        assert called["kwargs"]["href_gas_file"] == files["hb.log"]

    def test_run_pka_mixed_programs_analyze(self, tmp_path, monkeypatch):
        files = build_pka_outputs(tmp_path, "gaussian")
        write_program_signature_file(Path(files["bs.log"]), "orca")
        called = {}

        def _fake_print(*args, **kwargs):
            called["kwargs"] = kwargs

        import chemsmart.cli.pka as pka_cli

        monkeypatch.setattr(pka_cli, "print_pka_summary", _fake_print)

        runner = CliRunner()
        result = invoke_pka(runner, files)

        assert result.exit_code == 0, result.output
        assert called["kwargs"]["href_solv_file"] == files["hbs.log"]
        assert called["kwargs"]["ref_solv_file"] == files["bs.log"]

    def test_run_pka_batch_analyze_orca_outputs(
        self,
        tmp_path,
        monkeypatch,
        write_tmp_file,
        install_fake_thermochemistry,
    ):
        """batch-analyze should build Thermochemistry objects for ORCA files."""
        monkeypatch.chdir(tmp_path)
        basename = "target"
        for suffix in ("_pka_HA_opt", "_pka_A_opt", "_pka_HA_sp", "_pka_A_sp"):
            write_tmp_file(f"{basename}{suffix}.out", "* O   R   C   A *\n")
        for name in ("ref_HA_opt", "ref_A_opt", "ref_HA_sp", "ref_A_sp"):
            write_tmp_file(f"{name}.out", "* O   R   C   A *\n")

        table = write_tmp_file(
            "pka_output.csv",
            "basename,ha_gas,a_gas,ha_sp,a_sp,href_gas,ref_gas,href_sp,ref_sp,pka_ref\n"
            f"{basename},,,,,ref_HA_opt.out,ref_A_opt.out,ref_HA_sp.out,ref_A_sp.out,10.6\n",
        )

        constructed = install_fake_thermochemistry()

        runner = CliRunner()
        result = runner.invoke(
            run,
            [
                "pka",
                "-T",
                "333.15",
                "-csg",
                "100",
                "-ch",
                "100",
                "batch-analyze",
                "-o",
                table,
            ],
        )

        assert result.exit_code == 0, result.output
        assert "target_pka_HA_sp.out" in constructed
        assert "ref_HA_sp.out" in constructed
        assert "pKa" in result.output

    def test_run_pka_batch_analyze_mixed_gaussian_orca(
        self,
        tmp_path,
        monkeypatch,
        write_tmp_file,
        install_fake_thermochemistry,
    ):
        """batch-analyze stays program-agnostic via Thermochemistry(filename=...)."""
        monkeypatch.chdir(tmp_path)
        basename = "target"
        for suffix in ("_pka_HA_opt", "_pka_A_opt", "_pka_HA_sp", "_pka_A_sp"):
            write_tmp_file(f"{basename}{suffix}.out", "* O   R   C   A *\n")
        for name in ("ref_HA_opt", "ref_A_opt", "ref_HA_sp", "ref_A_sp"):
            write_tmp_file(f"{name}.log", "Gaussian, Inc.\n")

        table = write_tmp_file(
            "pka_output.csv",
            "basename,ha_gas,a_gas,ha_sp,a_sp,href_gas,ref_gas,href_sp,ref_sp,pka_ref\n"
            f"{basename},,,,,ref_HA_opt.log,ref_A_opt.log,ref_HA_sp.log,ref_A_sp.log,10.6\n",
        )

        constructed = install_fake_thermochemistry()

        runner = CliRunner()
        result = runner.invoke(
            run,
            [
                "pka",
                "batch-analyze",
                "-o",
                table,
            ],
        )

        assert result.exit_code == 0, result.output
        assert "target_pka_HA_sp.out" in constructed
        assert "ref_HA_sp.log" in constructed
        assert "pKa" in result.output

    def test_run_pka_batch_analyze_gaussian_outputs(
        self,
        tmp_path,
        monkeypatch,
        write_tmp_file,
        install_fake_thermochemistry,
    ):
        """batch-analyze should preserve Gaussian table behavior."""
        monkeypatch.chdir(tmp_path)
        basename = "target"
        for suffix in ("_pka_HA_opt", "_pka_A_opt", "_pka_HA_sp", "_pka_A_sp"):
            write_tmp_file(f"{basename}{suffix}.log", "Gaussian, Inc.\n")
        for name in ("ref_HA_opt", "ref_A_opt", "ref_HA_sp", "ref_A_sp"):
            write_tmp_file(f"{name}.log", "Gaussian, Inc.\n")

        table = write_tmp_file(
            "pka_output.csv",
            "basename,ha_gas,a_gas,ha_sp,a_sp,href_gas,ref_gas,href_sp,ref_sp,pka_ref\n"
            f"{basename},,,,,ref_HA_opt.log,ref_A_opt.log,ref_HA_sp.log,ref_A_sp.log,6.75\n",
        )

        constructed = install_fake_thermochemistry()

        runner = CliRunner()
        result = runner.invoke(
            run,
            ["pka", "batch-analyze", "-o", table],
        )

        assert result.exit_code == 0, result.output
        assert "target_pka_HA_opt.log" in constructed
        assert "ref_HA_sp.log" in constructed
        assert "pKa" in result.output

    def test_compute_pka_proton_exchange_requires_pka_reference(self):
        from chemsmart.cli.pka import compute_pka

        with pytest.raises(ValueError, match="pka_reference is required"):
            compute_pka(
                ha_gas_file="ha.log",
                a_gas_file="a.log",
                scheme="proton exchange",
                pka_reference=None,
            )

    def test_compute_pka_proton_exchange_requires_all_files(self):
        from chemsmart.cli.pka import compute_pka

        with pytest.raises(ValueError, match="Missing required files"):
            compute_pka(
                ha_gas_file="ha.log",
                a_gas_file="a.log",
                scheme="proton exchange",
                pka_reference=6.75,
                # href_gas_file, ref_gas_file, ha_solv_file, a_solv_file,
                # href_solv_file, ref_solv_file all left as None
            )

    def test_compute_pka_direct_requires_solvent_files(self):
        from chemsmart.cli.pka import compute_pka

        with pytest.raises(
            ValueError, match="ha_solv_file and a_solv_file are required"
        ):
            compute_pka(
                ha_gas_file="ha.log",
                a_gas_file="a.log",
                scheme="direct",
                delta_G_proton=-265.9,
                # ha_solv_file/a_solv_file omitted
            )

    def test_pka_thermochemistry_missing_scf_energy(
        self, tmp_path, monkeypatch
    ):
        class _MissingScfThermochemistry:
            electronic_energy = None
            qrrho_gibbs_free_energy = -1.0

            def __init__(self, filename, **kwargs):
                pass

        monkeypatch.setattr(
            "chemsmart.analysis.pka.Thermochemistry",
            _MissingScfThermochemistry,
        )

        from chemsmart.analysis.pka import pka_solvent_scf_energy

        with pytest.raises(ValueError, match="Could not extract SCF energy"):
            pka_solvent_scf_energy(str(tmp_path / "missing.out"))

    def test_pka_thermochemistry_missing_qh_gibbs(self, tmp_path, monkeypatch):
        class _MissingQhThermochemistry:
            electronic_energy = -1.0
            qrrho_gibbs_free_energy = None

            def __init__(self, filename, **kwargs):
                pass

        monkeypatch.setattr(
            "chemsmart.analysis.pka.Thermochemistry",
            _MissingQhThermochemistry,
        )

        from chemsmart.analysis.pka import pka_gas_phase_data

        with pytest.raises(
            ValueError,
            match="Could not extract quasi-harmonic Gibbs free energy",
        ):
            pka_gas_phase_data(str(tmp_path / "gas.out"))

    def test_print_pka_summary_direct_scheme(
        self,
        capsys,
        gaussian_pKa_HA_optimization_outputfile,
        gaussian_pKa_A_optimization_outputfile,
        gaussian_pKa_HA_single_point_outputfile,
        gaussian_pKa_A_single_point_outputfile,
    ):
        """The 'direct' scheme branch of print_pka_summary is otherwise
        only reached via print_pka_summary mocked out in CLI tests, so
        exercise the real formatted-output body directly here."""
        from chemsmart.cli.pka import print_pka_summary

        print_pka_summary(
            ha_gas_file=gaussian_pKa_HA_optimization_outputfile,
            a_gas_file=gaussian_pKa_A_optimization_outputfile,
            ha_solv_file=gaussian_pKa_HA_single_point_outputfile,
            a_solv_file=gaussian_pKa_A_single_point_outputfile,
            scheme="direct",
            delta_G_proton=-265.9,
            temperature=373.15,
        )
        output = capsys.readouterr().out
        assert "Direct Dissociation Scheme" in output
        assert "Computed pKa(HA)" in output

    def test_compute_pka_thermochemistry_includes_href_and_ref(
        self,
        gaussian_pKa_HA_optimization_outputfile,
        gaussian_pKa_A_optimization_outputfile,
        gaussian_pKa_HB_optimization_outputfile,
        gaussian_pKa_B_optimization_outputfile,
    ):
        """HRef/Ref branches (only reached with a 4-file proton-exchange
        scheme) are not exercised by the HA/A-only tests elsewhere."""
        from chemsmart.analysis.pka import compute_pka_thermochemistry

        results = compute_pka_thermochemistry(
            ha_file=gaussian_pKa_HA_optimization_outputfile,
            a_file=gaussian_pKa_A_optimization_outputfile,
            href_file=gaussian_pKa_HB_optimization_outputfile,
            ref_file=gaussian_pKa_B_optimization_outputfile,
        )
        assert results["HA"]["name"] == "HA"
        assert results["A"]["name"] == "A-"
        assert results["HRef"]["name"] == "HRef"
        assert results["Ref"]["name"] == "Ref-"

    def test_require_pka_charge_multiplicity_reports_missing_charge(self):
        from types import SimpleNamespace

        from chemsmart.cli.pka import require_pka_charge_multiplicity

        opt_settings = SimpleNamespace(charge=None, multiplicity=1)
        with pytest.raises(click.UsageError, match="-c/--charge"):
            require_pka_charge_multiplicity(opt_settings)

    def test_require_pka_charge_multiplicity_reports_missing_multiplicity(
        self,
    ):
        from types import SimpleNamespace

        from chemsmart.cli.pka import require_pka_charge_multiplicity

        opt_settings = SimpleNamespace(charge=0, multiplicity=None)
        with pytest.raises(click.UsageError, match="-m/--multiplicity"):
            require_pka_charge_multiplicity(opt_settings)

    def test_require_pka_charge_multiplicity_includes_source_hint(self):
        from types import SimpleNamespace

        from chemsmart.cli.pka import require_pka_charge_multiplicity

        opt_settings = SimpleNamespace(charge=None, multiplicity=None)
        with pytest.raises(click.UsageError, match=r"\(from row 2\)"):
            require_pka_charge_multiplicity(
                opt_settings, source_hint="from row 2"
            )

    def test_require_pka_charge_multiplicity_passes_when_both_set(self):
        from types import SimpleNamespace

        from chemsmart.cli.pka import require_pka_charge_multiplicity

        opt_settings = SimpleNamespace(charge=0, multiplicity=1)
        assert require_pka_charge_multiplicity(opt_settings) is None

    def test_is_pka_batch_invocation_false_for_non_pka_subcommand(self):
        from types import SimpleNamespace

        from chemsmart.cli.pka import is_pka_batch_invocation

        ctx = SimpleNamespace(invoked_subcommand="other", parent=None)
        assert is_pka_batch_invocation(ctx) is False

    def test_is_pka_batch_invocation_false_when_submit_present(self):
        from types import SimpleNamespace

        from chemsmart.cli.pka import is_pka_batch_invocation

        ctx = SimpleNamespace(
            invoked_subcommand="pka",
            args=["batch", "submit"],
            parent=None,
        )
        assert is_pka_batch_invocation(ctx) is False

    def test_is_pka_batch_invocation_true_when_batch_present(self):
        from types import SimpleNamespace

        from chemsmart.cli.pka import is_pka_batch_invocation

        ctx = SimpleNamespace(
            invoked_subcommand="pka",
            args=["batch"],
            parent=None,
        )
        assert is_pka_batch_invocation(ctx) is True

    def test_compute_pka_thermochemistry_href_ref_only(
        self,
        gaussian_pKa_HB_optimization_outputfile,
        gaussian_pKa_B_optimization_outputfile,
    ):
        """ha_file/a_file may be omitted when only reference species are
        needed, exercising the "not provided" branches for each."""
        from chemsmart.analysis.pka import compute_pka_thermochemistry

        results = compute_pka_thermochemistry(
            href_file=gaussian_pKa_HB_optimization_outputfile,
            ref_file=gaussian_pKa_B_optimization_outputfile,
        )
        assert "HA" not in results
        assert "A" not in results
        assert results["HRef"]["name"] == "HRef"
        assert results["Ref"]["name"] == "Ref-"

    def test_resolve_pka_analysis_scheme_direct_uses_default(self):
        from chemsmart.cli.pka import _resolve_pka_analysis_scheme

        assert (
            _resolve_pka_analysis_scheme(scheme="direct", delta_g_proton=None)
            == "direct"
        )

    def test_resolve_pka_analysis_scheme_ignores_delta_g_for_exchange(
        self, caplog
    ):
        from chemsmart.cli.pka import _resolve_pka_analysis_scheme

        with caplog.at_level("INFO"):
            scheme = _resolve_pka_analysis_scheme(
                scheme="proton exchange", delta_g_proton=-265.9
            )
        assert scheme == "proton exchange"
        assert "Ignoring -dG/--delta-g-proton" in caplog.text

    def test_resolve_pka_analysis_scheme_defaults_to_proton_exchange(self):
        from chemsmart.cli.pka import _resolve_pka_analysis_scheme

        assert (
            _resolve_pka_analysis_scheme(scheme=None, delta_g_proton=None)
            == "proton exchange"
        )

    def test_validate_direct_analyze_files_reports_missing(self, tmp_path):
        from chemsmart.cli.pka import validate_direct_analyze_files

        with pytest.raises(click.UsageError, match="all four output files"):
            validate_direct_analyze_files(
                ha=str(tmp_path / "ha.log"), a=None, ha_solv=None, a_solv=None
            )

    def test_validate_direct_analyze_files_reports_not_found(
        self, tmp_path, write_tmp_file
    ):
        from chemsmart.cli.pka import validate_direct_analyze_files

        ha = write_tmp_file("ha.log", "Gaussian, Inc.\n")
        missing_a = tmp_path / "missing_a.log"
        with pytest.raises(click.UsageError, match="missing_a.log"):
            validate_direct_analyze_files(
                ha=ha,
                a=str(missing_a),
                ha_solv=ha,
                a_solv=ha,
            )

    def test_validate_direct_analyze_files_passes_when_all_present(
        self, write_tmp_file
    ):
        from chemsmart.cli.pka import validate_direct_analyze_files

        ha = write_tmp_file("ha.log", "Gaussian, Inc.\n")
        assert (
            validate_direct_analyze_files(ha=ha, a=ha, ha_solv=ha, a_solv=ha)
            is None
        )

    def test_auto_discover_direct_pka_files_reports_missing_companions(
        self, write_tmp_file
    ):
        from chemsmart.cli.pka import _auto_discover_direct_pka_files

        ha_gas = write_tmp_file("target_pka_HA_opt.log", "Gaussian, Inc.\n")
        with pytest.raises(click.UsageError, match="Auto-discovery"):
            _auto_discover_direct_pka_files(ha_gas)

    def test_auto_discover_direct_pka_files_finds_all_companions(
        self, write_tmp_file
    ):
        """Success path (program auto-detected from the HA gas file's
        signature) when every companion output already exists on disk."""
        from chemsmart.cli.pka import _auto_discover_direct_pka_files

        ha_gas = write_tmp_file("target_pka_HA_opt.log", "Gaussian, Inc.\n")
        for suffix in ("_pka_A_opt", "_pka_HA_sp", "_pka_A_sp"):
            write_tmp_file(f"target{suffix}.log", "Gaussian, Inc.\n")

        results = _auto_discover_direct_pka_files(ha_gas)
        assert all(key in results for key in ("a", "ha_solv", "a_solv"))

    def test_validate_reference_options_noop_when_no_reference(self):
        from chemsmart.cli.pka import validate_reference_options

        shared = {"reference": None, "scheme": "direct"}
        assert validate_reference_options(shared) is None

    def test_validate_reference_options_requires_proton_exchange_scheme(self):
        from chemsmart.cli.pka import validate_reference_options

        shared = {"reference": "ref.xyz", "scheme": "direct"}
        with pytest.raises(click.UsageError, match="proton exchange"):
            validate_reference_options(shared)

    def test_validate_reference_options_reports_missing_fields(self):
        from chemsmart.cli.pka import validate_reference_options

        shared = {
            "reference": "ref.xyz",
            "scheme": "proton exchange",
            "reference_proton_index": None,
            "reference_color_code": None,
            "reference_charge": None,
            "reference_multiplicity": None,
        }
        with pytest.raises(click.UsageError, match="reference-proton-index"):
            validate_reference_options(shared)

    def test_validate_reference_options_passes_when_all_set(self):
        from chemsmart.cli.pka import validate_reference_options

        shared = {
            "reference": "ref.xyz",
            "scheme": "proton exchange",
            "reference_proton_index": 8,
            "reference_color_code": None,
            "reference_charge": 0,
            "reference_multiplicity": 1,
        }
        assert validate_reference_options(shared) is None

    def test_is_existing_output_path_variants(self, tmp_path, write_tmp_file):
        from chemsmart.utils.datasets import pka_field_paths_exist

        assert pka_field_paths_exist(None) is False
        assert pka_field_paths_exist("") is False
        real_file = write_tmp_file("a.log", "x")
        assert pka_field_paths_exist(real_file) is True
        assert pka_field_paths_exist(str(tmp_path / "missing.log")) is False

    def test_validate_pka_table_program_flags_mismatch(self, write_tmp_file):
        from chemsmart.cli.pka import _validate_pka_table_program

        orca_file = write_tmp_file("a.out", "* O   R   C   A *\n")

        fake_table = SimpleNamespace(entries=[{"ha_gas": orca_file}])

        with pytest.raises(click.UsageError, match="was detected as"):
            _validate_pka_table_program(fake_table, "gaussian")

    def test_validate_pka_table_program_passes_when_matching(
        self, write_tmp_file
    ):
        from chemsmart.cli.pka import _validate_pka_table_program

        orca_file = write_tmp_file("a.out", "* O   R   C   A *\n")

        fake_table = SimpleNamespace(entries=[{"ha_gas": orca_file}])

        assert _validate_pka_table_program(fake_table, "orca") is None

    def test_validate_analyze_files_reports_missing_gas_and_solv(self):
        from chemsmart.cli.pka import validate_analyze_files

        with pytest.raises(click.UsageError, match="all 8 output files"):
            validate_analyze_files(
                ha=None,
                a=None,
                href=None,
                ref=None,
                ha_solv=None,
                a_solv=None,
                href_solv=None,
                ref_solv=None,
                reference_pka=6.75,
            )

    def test_validate_analyze_files_requires_reference_pka(
        self, write_tmp_file
    ):
        from chemsmart.cli.pka import validate_analyze_files

        f = write_tmp_file("x.log", "Gaussian, Inc.\n")
        with pytest.raises(click.UsageError, match="reference-pka"):
            validate_analyze_files(
                ha=f,
                a=f,
                href=f,
                ref=f,
                ha_solv=f,
                a_solv=f,
                href_solv=f,
                ref_solv=f,
                reference_pka=None,
            )

    def test_validate_analyze_files_reports_nonexistent_paths(
        self, tmp_path, write_tmp_file
    ):
        from chemsmart.cli.pka import validate_analyze_files

        f = write_tmp_file("x.log", "Gaussian, Inc.\n")
        missing = str(tmp_path / "missing.log")
        with pytest.raises(click.UsageError, match="do not exist"):
            validate_analyze_files(
                ha=missing,
                a=f,
                href=f,
                ref=f,
                ha_solv=f,
                a_solv=f,
                href_solv=f,
                ref_solv=f,
                reference_pka=6.75,
            )

    def test_validate_analyze_files_reports_nonexistent_solv_path(
        self, tmp_path, write_tmp_file
    ):
        from chemsmart.cli.pka import validate_analyze_files

        f = write_tmp_file("x.log", "Gaussian, Inc.\n")
        missing_solv = str(tmp_path / "missing_solv.log")
        with pytest.raises(click.UsageError, match="do not exist"):
            validate_analyze_files(
                ha=f,
                a=f,
                href=f,
                ref=f,
                ha_solv=missing_solv,
                a_solv=f,
                href_solv=f,
                ref_solv=f,
                reference_pka=6.75,
            )

    def test_validate_analyze_files_passes_when_all_present(
        self, write_tmp_file
    ):
        from chemsmart.cli.pka import validate_analyze_files

        f = write_tmp_file("x.log", "Gaussian, Inc.\n")
        assert (
            validate_analyze_files(
                ha=f,
                a=f,
                href=f,
                ref=f,
                ha_solv=f,
                a_solv=f,
                href_solv=f,
                ref_solv=f,
                reference_pka=6.75,
            )
            is None
        )

    def test_auto_discover_pka_files_reports_missing_companions(
        self, write_tmp_file
    ):
        from chemsmart.cli.pka import _auto_discover_pka_files

        ha_gas = write_tmp_file("target_pka_HA_opt.log", "Gaussian, Inc.\n")
        href_gas = write_tmp_file("ref_HRef_opt.log", "Gaussian, Inc.\n")
        with pytest.raises(click.UsageError, match="Auto-discovery"):
            _auto_discover_pka_files(ha_gas, href_gas, program="gaussian")

    def test_auto_discover_pka_files_finds_all_companions_auto_program(
        self, write_tmp_file
    ):
        """Success path with program=None (auto-detected via
        get_program_type_from_file from the HA gas file's signature)."""
        from chemsmart.cli.pka import _auto_discover_pka_files

        ha_gas = write_tmp_file("target_pka_HA_opt.log", "Gaussian, Inc.\n")
        for suffix in ("_pka_A_opt", "_pka_HA_sp", "_pka_A_sp"):
            write_tmp_file(f"target{suffix}.log", "Gaussian, Inc.\n")

        href_gas = write_tmp_file("ref_HRef_opt.log", "Gaussian, Inc.\n")
        for suffix in ("_Ref_opt", "_HRef_sp", "_Ref_sp"):
            write_tmp_file(f"ref{suffix}.log", "Gaussian, Inc.\n")

        results = _auto_discover_pka_files(ha_gas, href_gas)
        assert all(
            key in results
            for key in (
                "a",
                "ha_solv",
                "a_solv",
                "ref",
                "href_solv",
                "ref_solv",
            )
        )

    def test_run_pka_analyze_direct_auto_discovers_companion_files(
        self, tmp_path, monkeypatch, write_tmp_file
    ):
        """`-s direct analyze -ha ...` alone should auto-discover
        a/ha-solv/a-solv from the standard suffix convention."""
        monkeypatch.chdir(tmp_path)
        ha_gas = write_tmp_file("target_pka_HA_opt.log", "Gaussian, Inc.\n")
        for suffix in ("_pka_A_opt", "_pka_HA_sp", "_pka_A_sp"):
            write_tmp_file(f"target{suffix}.log", "Gaussian, Inc.\n")

        called = {}

        def _fake_print(*args, **kwargs):
            called["kwargs"] = kwargs

        import chemsmart.cli.pka as pka_cli

        monkeypatch.setattr(pka_cli, "print_pka_summary", _fake_print)

        runner = CliRunner()
        result = runner.invoke(
            run,
            [
                "pka",
                "-s",
                "direct",
                "-dG",
                "-265.9",
                "analyze",
                "-ha",
                ha_gas,
            ],
        )

        assert result.exit_code == 0, result.output
        assert called["kwargs"]["ha_gas_file"] == ha_gas
        assert called["kwargs"]["a_gas_file"] == str(
            tmp_path / "target_pka_A_opt.log"
        )
        assert called["kwargs"]["ha_solv_file"] == str(
            tmp_path / "target_pka_HA_sp.log"
        )

    def test_run_pka_analyze_proton_exchange_auto_discovers_companion_files(
        self, tmp_path, monkeypatch, write_tmp_file
    ):
        """`analyze -ha ... -hr ...` (default scheme) should auto-discover
        the remaining six companion output files."""
        monkeypatch.chdir(tmp_path)
        ha_gas = write_tmp_file("target_pka_HA_opt.log", "Gaussian, Inc.\n")
        for suffix in ("_pka_A_opt", "_pka_HA_sp", "_pka_A_sp"):
            write_tmp_file(f"target{suffix}.log", "Gaussian, Inc.\n")

        href_gas = write_tmp_file("ref_HRef_opt.log", "Gaussian, Inc.\n")
        for suffix in ("_Ref_opt", "_HRef_sp", "_Ref_sp"):
            write_tmp_file(f"ref{suffix}.log", "Gaussian, Inc.\n")

        called = {}

        def _fake_print(*args, **kwargs):
            called["kwargs"] = kwargs

        import chemsmart.cli.pka as pka_cli

        monkeypatch.setattr(pka_cli, "print_pka_summary", _fake_print)

        runner = CliRunner()
        result = runner.invoke(
            run,
            [
                "pka",
                "analyze",
                "-ha",
                ha_gas,
                "-hr",
                href_gas,
                "-rp",
                "6.75",
            ],
        )

        assert result.exit_code == 0, result.output
        assert called["kwargs"]["ha_gas_file"] == ha_gas
        assert called["kwargs"]["href_gas_file"] == href_gas
        assert called["kwargs"]["a_gas_file"] == str(
            tmp_path / "target_pka_A_opt.log"
        )
        assert called["kwargs"]["ref_gas_file"] == str(
            tmp_path / "ref_Ref_opt.log"
        )

    def test_run_pka_batch_analyze_bad_table_becomes_usage_error(
        self, write_tmp_file
    ):
        """A table whose referenced companion files don't exist on disk
        should surface prepare()'s ValueError as a clean click.UsageError,
        not an uncaught exception."""
        table = write_tmp_file(
            "table.csv",
            "basename,ha_gas,a_gas,ha_sp,a_sp,href_gas,ref_gas,href_sp,ref_sp,pka_ref\n"
            "target,,,,,ref_HA_opt.log,ref_A_opt.log,ref_HA_sp.log,ref_A_sp.log,10.6\n",
        )
        runner = CliRunner()
        result = runner.invoke(
            run,
            ["pka", "batch-analyze", "-o", table],
        )
        assert result.exit_code != 0
        assert "File not found" in result.output

    def test_run_pka_batch_analyze_explicit_program_validates_table(
        self,
        tmp_path,
        monkeypatch,
        write_tmp_file,
        install_fake_thermochemistry,
    ):
        """Explicit -p should be checked against every table file's
        detected program (not just left to 'auto')."""
        monkeypatch.chdir(tmp_path)
        basename = "target"
        for suffix in ("_pka_HA_opt", "_pka_A_opt", "_pka_HA_sp", "_pka_A_sp"):
            write_tmp_file(f"{basename}{suffix}.log", "Gaussian, Inc.\n")
        for name in ("ref_HA_opt", "ref_A_opt", "ref_HA_sp", "ref_A_sp"):
            write_tmp_file(f"{name}.log", "Gaussian, Inc.\n")

        table = write_tmp_file(
            "pka_output.csv",
            "basename,ha_gas,a_gas,ha_sp,a_sp,href_gas,ref_gas,href_sp,ref_sp,pka_ref\n"
            f"{basename},,,,,ref_HA_opt.log,ref_A_opt.log,ref_HA_sp.log,ref_A_sp.log,6.75\n",
        )

        install_fake_thermochemistry()

        runner = CliRunner()
        result = runner.invoke(
            run,
            [
                "pka",
                "batch-analyze",
                "-o",
                table,
                "-p",
                "gaussian",
            ],
        )
        assert result.exit_code == 0, result.output
        assert "pKa" in result.output

    def test_run_pka_analyze_direct_requires_ha(self):
        runner = CliRunner()
        result = runner.invoke(
            run,
            ["pka", "-s", "direct", "-dG", "-265.9", "analyze"],
        )
        assert result.exit_code != 0
        assert "-ha/--ha is required" in result.output

    def test_run_pka_analyze_proton_exchange_skips_discovery_without_ha_and_href(
        self,
    ):
        """Without both -ha and -hr, auto-discovery can't run at all, so
        this should fall straight through to the missing-files error."""
        runner = CliRunner()
        result = runner.invoke(run, ["pka", "analyze", "-rp", "6.75"])
        assert result.exit_code != 0
        assert "all 8 output files are required" in result.output

    def test_run_pka_analyze_direct_partial_auto_discovery(
        self, tmp_path, monkeypatch, write_tmp_file
    ):
        """Explicitly providing one optional file (-a) alongside -ha
        should still auto-discover only the remaining missing ones."""
        monkeypatch.chdir(tmp_path)
        ha_gas = write_tmp_file("target_pka_HA_opt.log", "Gaussian, Inc.\n")
        explicit_a = write_tmp_file("custom_a.log", "Gaussian, Inc.\n")
        # _auto_discover_direct_pka_files unconditionally discovers and
        # checks all three companions (even ones already explicitly
        # provided), so the naming-convention "a" file must exist too.
        for suffix in ("_pka_A_opt", "_pka_HA_sp", "_pka_A_sp"):
            write_tmp_file(f"target{suffix}.log", "Gaussian, Inc.\n")

        called = {}

        def _fake_print(*args, **kwargs):
            called["kwargs"] = kwargs

        import chemsmart.cli.pka as pka_cli

        monkeypatch.setattr(pka_cli, "print_pka_summary", _fake_print)

        runner = CliRunner()
        result = runner.invoke(
            run,
            [
                "pka",
                "-s",
                "direct",
                "-dG",
                "-265.9",
                "analyze",
                "-ha",
                ha_gas,
                "-a",
                explicit_a,
            ],
        )
        assert result.exit_code == 0, result.output
        assert called["kwargs"]["a_gas_file"] == explicit_a
        assert called["kwargs"]["ha_solv_file"] == str(
            tmp_path / "target_pka_HA_sp.log"
        )

    def test_run_pka_analyze_proton_exchange_partial_auto_discovery(
        self, tmp_path, monkeypatch, write_tmp_file
    ):
        """Explicitly providing one optional file (-a) alongside -ha/-hr
        should still auto-discover only the remaining missing ones."""
        monkeypatch.chdir(tmp_path)
        ha_gas = write_tmp_file("target_pka_HA_opt.log", "Gaussian, Inc.\n")
        explicit_a = write_tmp_file("custom_a.log", "Gaussian, Inc.\n")
        # _auto_discover_pka_files unconditionally discovers and checks
        # all six companions (even ones already explicitly provided), so
        # the naming-convention "a" file must exist too.
        for suffix in ("_pka_A_opt", "_pka_HA_sp", "_pka_A_sp"):
            write_tmp_file(f"target{suffix}.log", "Gaussian, Inc.\n")

        href_gas = write_tmp_file("ref_HRef_opt.log", "Gaussian, Inc.\n")
        for suffix in ("_Ref_opt", "_HRef_sp", "_Ref_sp"):
            write_tmp_file(f"ref{suffix}.log", "Gaussian, Inc.\n")

        called = {}

        def _fake_print(*args, **kwargs):
            called["kwargs"] = kwargs

        import chemsmart.cli.pka as pka_cli

        monkeypatch.setattr(pka_cli, "print_pka_summary", _fake_print)

        runner = CliRunner()
        result = runner.invoke(
            run,
            [
                "pka",
                "analyze",
                "-ha",
                ha_gas,
                "-hr",
                href_gas,
                "-a",
                explicit_a,
                "-rp",
                "6.75",
            ],
        )
        assert result.exit_code == 0, result.output
        assert called["kwargs"]["a_gas_file"] == explicit_a
        assert called["kwargs"]["ref_gas_file"] == str(
            tmp_path / "ref_Ref_opt.log"
        )

    def test_resolve_pka_submit_proton_options_color_code_from_parent(self):
        """When the parent group already resolved -cc, it must be used
        directly without falling back to ctx.obj."""
        from types import SimpleNamespace

        from chemsmart.cli.pka import resolve_pka_submit_proton_options

        parent = SimpleNamespace(
            params={"proton_index": None, "color_code": 4}
        )
        ctx = SimpleNamespace(
            parent=parent,
            obj={"pka_proton_index": None, "pka_color_code": None},
        )
        proton_index, color_code = resolve_pka_submit_proton_options(ctx)
        assert color_code == 4
        assert ctx.obj["pka_color_code"] == 4

    def test_run_pka_unparseable_output_raises(self, tmp_path):
        """analyze no longer pre-detects program type; parsing fails on bad files."""
        files = build_pka_outputs(tmp_path, "unknown")

        runner = CliRunner()
        result = invoke_pka(runner, files)

        assert result.exit_code != 0

    def test_sub_orca_pka_batch_reconstructs_per_job_cli_args(
        self, tmp_path, monkeypatch, captured, write_tmp_file
    ):
        require_backend_pka_subcommand(sub, "orca")
        orca_cli = importlib.import_module("chemsmart.cli.orca.orca")

        from chemsmart.io.molecules.structure import Molecule

        acid1 = write_tmp_file(
            "acid1.xyz", "2\nacid1\nC 0.0 0.0 0.0\nH 0.0 0.0 1.0\n"
        )
        acid2 = write_tmp_file(
            "acid2.xyz", "2\nacid2\nN 0.0 0.0 0.0\nH 0.0 0.0 1.0\n"
        )

        table = write_tmp_file(
            "batch.xyz",
            "filepath proton_index charge multiplicity\n"
            f"{acid1} 2 0 1\n"
            f"{acid2} 2 1 2\n",
        )

        config_root = write_test_backend_project(tmp_path, "orca")
        monkeypatch.setenv("CHEMSMART_CONFIG_DIR", str(config_root))

        captured["submissions"] = []

        fake_server, captured = attach_fake_array_server(
            monkeypatch, tmp_path, captured
        )
        real_from_filepath = Molecule.from_filepath

        def _fake_from_filepath(filepath, *args, **kwargs):
            if str(filepath) == table:
                placeholder = Molecule(
                    symbols=["C", "H"],
                    positions=[[0.0, 0.0, 0.0], [0.0, 0.0, 1.0]],
                    charge=0,
                    multiplicity=1,
                )
                if kwargs.get("return_list"):
                    return [placeholder]
                return placeholder
            return real_from_filepath(filepath, *args, **kwargs)

        monkeypatch.setattr(
            orca_cli.Molecule, "from_filepath", _fake_from_filepath
        )

        runner = CliRunner()
        result = runner.invoke(
            sub,
            [
                "--server",
                "dummy",
                "--test",
                "orca",
                "--project",
                "test",
                "--filename",
                table,
                "pka",
                "--scheme",
                "direct",
                "batch",
            ],
        )

        assert result.exit_code == 0, result.output
        assert len(captured["submissions"]) == 1
        submission = captured["submissions"][0]
        assert submission["test"] is True
        cli_args = submission["cli_args"]
        assert isinstance(cli_args, list)
        assert len(cli_args) == 2
        assert all("submit" in args for args in cli_args)
        assert str(acid1) in cli_args[0]
        assert str(acid2) in cli_args[1]
        children = submitted_pka_child_jobs(captured)
        assert len(children) == 2

    def test_sub_orca_pka_batch_rewrites_per_entry_file_args(
        self, tmp_path, monkeypatch, captured, write_tmp_file
    ):
        require_backend_pka_subcommand(sub, "orca")
        orca_cli = importlib.import_module("chemsmart.cli.orca.orca")

        from chemsmart.io.molecules.structure import Molecule

        acid1 = write_tmp_file(
            "acid1.xyz", "2\nacid1\nC 0.0 0.0 0.0\nH 0.0 0.0 1.0\n"
        )
        acid2 = write_tmp_file(
            "acid2.xyz", "2\nacid2\nN 0.0 0.0 0.0\nH 0.0 0.0 1.0\n"
        )

        table = write_tmp_file(
            "batch.xyz",
            "filepath proton_index charge multiplicity\n"
            f"{acid1} 2 0 1\n"
            f"{acid2} 2 1 2\n",
        )

        config_root = write_test_backend_project(tmp_path, "orca")
        monkeypatch.setenv("CHEMSMART_CONFIG_DIR", str(config_root))

        captured = {"submissions": []}
        attach_fake_array_server(monkeypatch, tmp_path, captured)
        real_from_filepath = Molecule.from_filepath

        def _fake_from_filepath(filepath, *args, **kwargs):
            if str(filepath) == table:
                placeholder = Molecule(
                    symbols=["C", "H"],
                    positions=[[0.0, 0.0, 0.0], [0.0, 0.0, 1.0]],
                    charge=0,
                    multiplicity=1,
                )
                if kwargs.get("return_list"):
                    return [placeholder]
                return placeholder
            return real_from_filepath(filepath, *args, **kwargs)

        monkeypatch.setattr(
            orca_cli.Molecule, "from_filepath", _fake_from_filepath
        )

        runner = CliRunner()
        result = runner.invoke(
            sub,
            [
                "--server",
                "dummy",
                "--test",
                "orca",
                "--project",
                "test",
                "--filename",
                table,
                "pka",
                "--scheme",
                "direct",
                "batch",
            ],
        )

        assert result.exit_code == 0, result.output
        assert len(captured["submissions"]) == 1
        children = submitted_pka_child_jobs(captured)
        assert len(children) == 2
        cli_args = submitted_cli_args(captured)
        assert len(cli_args) == 2
        assert str(acid1) in cli_args[0]
        assert str(acid2) in cli_args[1]
        assert "submit" in cli_args[0]
        assert "batch" not in cli_args[0]
        assert str(table) not in cli_args[0]

    def test_sub_orca_pka_batch_shared_reference_loaded_once(
        self, tmp_path, monkeypatch, captured, write_tmp_file
    ):
        require_backend_pka_subcommand(sub, "orca")
        orca_cli = importlib.import_module("chemsmart.cli.orca.orca")

        from chemsmart.io.molecules.structure import Molecule
        from chemsmart.jobs.orca.settings import ORCApKaJobSettings

        acid1 = write_tmp_file(
            "acid1.xyz", "2\nacid1\nC 0.0 0.0 0.0\nH 0.0 0.0 1.0\n"
        )
        acid2 = write_tmp_file(
            "acid2.xyz", "2\nacid2\nN 0.0 0.0 0.0\nH 0.0 0.0 1.0\n"
        )
        reference = write_tmp_file(
            "ref.xyz", "2\nref\nO 0.0 0.0 0.0\nH 0.0 0.0 1.0\n"
        )

        table = write_tmp_file(
            "batch.xyz",
            "filepath proton_index charge multiplicity\n"
            f"{acid1} 2 0 1\n"
            f"{acid2} 2 1 2\n",
        )

        config_root = write_test_backend_project(tmp_path, "orca")
        monkeypatch.setenv("CHEMSMART_CONFIG_DIR", str(config_root))

        captured["submissions"] = []
        reference_pair_call_count = {"count": 0}

        attach_fake_array_server(monkeypatch, tmp_path, captured)
        real_from_filepath = Molecule.from_filepath
        real_reference_pair_molecules = (
            ORCApKaJobSettings.reference_pair_molecules
        )

        def _fake_from_filepath(filepath, *args, **kwargs):
            if str(filepath) == table:
                placeholder = Molecule(
                    symbols=["C", "H"],
                    positions=[[0.0, 0.0, 0.0], [0.0, 0.0, 1.0]],
                    charge=0,
                    multiplicity=1,
                )
                if kwargs.get("return_list"):
                    return [placeholder]
                return placeholder
            return real_from_filepath(filepath, *args, **kwargs)

        def _counting_reference_pair(self):
            reference_pair_call_count["count"] += 1
            return real_reference_pair_molecules(self)

        monkeypatch.setattr(
            orca_cli.Molecule, "from_filepath", _fake_from_filepath
        )
        monkeypatch.setattr(
            ORCApKaJobSettings,
            "reference_pair_molecules",
            _counting_reference_pair,
        )

        runner = CliRunner()
        result = runner.invoke(
            sub,
            [
                "--server",
                "dummy",
                "--test",
                "orca",
                "--project",
                "test",
                "--filename",
                table,
                "pka",
                "--scheme",
                "proton exchange",
                "--reference",
                reference,
                "--reference-proton-index",
                "2",
                "--reference-charge",
                "0",
                "--reference-multiplicity",
                "1",
                "batch",
            ],
        )

        assert result.exit_code == 0, result.output
        assert len(captured["submissions"]) == 1
        # Construct the reference pair once for the entire array.
        assert reference_pair_call_count["count"] == 1

    def test_sub_orca_pka_batch_first_exchange_rest_direct(
        self, tmp_path, monkeypatch, captured, write_tmp_file
    ):
        require_backend_pka_subcommand(sub, "orca")
        orca_cli = importlib.import_module("chemsmart.cli.orca.orca")

        from chemsmart.io.molecules.structure import Molecule

        acid1 = write_tmp_file(
            "acid1.xyz", "2\nacid1\nC 0.0 0.0 0.0\nH 0.0 0.0 1.0\n"
        )
        acid2 = write_tmp_file(
            "acid2.xyz", "2\nacid2\nN 0.0 0.0 0.0\nH 0.0 0.0 1.0\n"
        )
        reference = write_tmp_file(
            "ref.xyz", "2\nref\nO 0.0 0.0 0.0\nH 0.0 0.0 1.0\n"
        )

        table = write_tmp_file(
            "batch.xyz",
            "filepath proton_index charge multiplicity\n"
            f"{acid1} 2 0 1\n"
            f"{acid2} 2 1 2\n",
        )

        config_root = write_test_backend_project(tmp_path, "orca")
        monkeypatch.setenv("CHEMSMART_CONFIG_DIR", str(config_root))

        captured["submissions"] = []

        attach_fake_array_server(monkeypatch, tmp_path, captured)
        real_from_filepath = Molecule.from_filepath

        def _fake_from_filepath(filepath, *args, **kwargs):
            if str(filepath) == table:
                placeholder = Molecule(
                    symbols=["C", "H"],
                    positions=[[0.0, 0.0, 0.0], [0.0, 0.0, 1.0]],
                    charge=0,
                    multiplicity=1,
                )
                if kwargs.get("return_list"):
                    return [placeholder]
                return placeholder
            return real_from_filepath(filepath, *args, **kwargs)

        monkeypatch.setattr(
            orca_cli.Molecule, "from_filepath", _fake_from_filepath
        )

        runner = CliRunner()
        result = runner.invoke(
            sub,
            [
                "--server",
                "dummy",
                "--test",
                "orca",
                "--project",
                "test",
                "--filename",
                table,
                "pka",
                "--scheme",
                "proton exchange",
                "--reference",
                reference,
                "--reference-proton-index",
                "2",
                "--reference-charge",
                "0",
                "--reference-multiplicity",
                "1",
                "batch",
            ],
        )

        assert result.exit_code == 0, result.output
        assert len(captured["submissions"]) == 1
        children = submitted_pka_child_jobs(captured)
        cli_args = submitted_cli_args(captured)

        assert children[0].settings.scheme == "proton exchange"
        assert children[1].settings.scheme == "direct"
        assert len(cli_args) == 2
        assert "submit" in cli_args[0]
        assert "submit" in cli_args[1]
        assert "--reference" in cli_args[0]
        assert "--reference" not in cli_args[1]
        assert "--scheme" in cli_args[1]
        scheme_idx = cli_args[1].index("--scheme")
        assert cli_args[1][scheme_idx + 1] == "direct"

    def test_run_gaussian_pka_help_is_submission_only(
        self, tmp_path, monkeypatch, single_molecule_xyz_file
    ):
        require_backend_pka_subcommand(run, "gaussian")
        config_root = write_test_backend_project(tmp_path, "gaussian")
        monkeypatch.setenv("CHEMSMART_CONFIG_DIR", str(config_root))
        runner = CliRunner()
        result = runner.invoke(
            run,
            [
                "--no-scratch",
                "--fake",
                "gaussian",
                "-p",
                "test",
                "-f",
                single_molecule_xyz_file,
                "pka",
                "--help",
            ],
        )

        assert result.exit_code == 0, result.output
        assert "\n  submit" in result.output
        assert "\n  batch" in result.output
        assert "\n  analyze" not in result.output
        assert "\n  thermo" not in result.output
        assert "\n  batch-analyze" not in result.output
        assert "--sampling" in result.output
        assert "--no-sampling" in result.output
        assert "--num-conformers" in result.output
        assert "-N" in result.output
        assert "--preview" in result.output
        _assert_ensemble_solvent_help(result.output)

    def test_run_gaussian_pka_no_subcommand_auto_dispatches_to_submit(
        self, tmp_path, monkeypatch, single_molecule_xyz_file
    ):
        """``pka`` with no explicit submit/batch subcommand (and a
        non-table input file) should auto-dispatch to submit()."""
        require_backend_pka_subcommand(run, "gaussian")
        config_root = write_test_backend_project(tmp_path, "gaussian")
        monkeypatch.setenv("CHEMSMART_CONFIG_DIR", str(config_root))

        from chemsmart.jobs.job import Job

        monkeypatch.setattr(Job, "run", lambda self: None)

        runner = CliRunner()
        result = runner.invoke(
            run,
            [
                "--no-scratch",
                "--fake",
                "gaussian",
                "-p",
                "test",
                "-c",
                "0",
                "-m",
                "1",
                "-f",
                single_molecule_xyz_file,
                "pka",
                "-s",
                "direct",
                "-dG",
                "-265.9",
                "-pi",
                "19",
            ],
        )
        assert result.exit_code == 0, result.output

    def test_gaussian_pka_batch_requires_filename(self, tmp_path, monkeypatch):
        """``pka batch`` without a parent -f/--filename (e.g. a
        --pubchem-only invocation) raises a clear UsageError."""
        from unittest.mock import MagicMock, patch

        require_backend_pka_subcommand(run, "gaussian")
        config_root = write_test_backend_project(tmp_path, "gaussian")
        monkeypatch.setenv("CHEMSMART_CONFIG_DIR", str(config_root))

        with patch(
            "chemsmart.io.molecules.structure.Molecule.from_pubchem",
            return_value=[MagicMock()],
        ):
            runner = CliRunner()
            result = runner.invoke(
                run,
                [
                    "--no-scratch",
                    "--fake",
                    "gaussian",
                    "-p",
                    "test",
                    "-c",
                    "0",
                    "-m",
                    "1",
                    "-l",
                    "ammonia",
                    "--pubchem",
                    "222",
                    "pka",
                    "-s",
                    "direct",
                    "-dG",
                    "-265.9",
                    "batch",
                ],
            )
        assert result.exit_code != 0
        assert "Batch mode requires" in result.output

    def test_gaussian_pka_batch_malformed_table_becomes_usage_error(
        self, tmp_path, monkeypatch, write_tmp_file
    ):
        require_backend_pka_subcommand(run, "gaussian")
        config_root = write_test_backend_project(tmp_path, "gaussian")
        monkeypatch.setenv("CHEMSMART_CONFIG_DIR", str(config_root))

        table = write_tmp_file(
            "bad_table.csv",
            "filepath,proton_index,charge,multiplicity\n"
            "does_not_exist.xyz,2,0,1\n",
        )

        runner = CliRunner()
        result = runner.invoke(
            run,
            [
                "--no-scratch",
                "--fake",
                "gaussian",
                "-p",
                "test",
                "-f",
                table,
                "pka",
                "-s",
                "direct",
                "-dG",
                "-265.9",
                "batch",
            ],
        )
        assert result.exit_code != 0

    def test_run_orca_pka_help_is_submission_only(
        self, tmp_path, monkeypatch, single_molecule_xyz_file
    ):
        require_backend_pka_subcommand(run, "orca")
        config_root = write_test_backend_project(tmp_path, "orca")
        monkeypatch.setenv("CHEMSMART_CONFIG_DIR", str(config_root))
        runner = CliRunner()
        result = runner.invoke(
            run,
            [
                "--no-scratch",
                "--fake",
                "orca",
                "-p",
                "test",
                "-f",
                single_molecule_xyz_file,
                "pka",
                "--help",
            ],
        )

        assert result.exit_code == 0, result.output
        assert "\n  submit" in result.output
        assert "\n  batch" in result.output
        assert "\n  analyze" not in result.output
        assert "\n  thermo" not in result.output
        assert "\n  batch-analyze" not in result.output
        assert "--sampling" in result.output
        assert "--no-sampling" in result.output
        assert "--num-conformers" in result.output
        assert "-N" in result.output
        assert "--preview" in result.output
        _assert_ensemble_solvent_help(result.output)

    def test_run_pka_help_keeps_output_analysis_commands(self):
        runner = CliRunner()
        result = runner.invoke(
            run, ["--no-scratch", "--fake", "pka", "--help"]
        )

        assert result.exit_code == 0, result.output
        assert "analyze" in result.output
        assert "batch-analyze" in result.output

    @pytest.mark.parametrize("backend", ["gaussian", "orca"])
    def test_sub_pka_csv_table_auto_routes_to_batch(
        self, backend, captured, setup_sub_pka_batch_test
    ):
        """Table -f input should use batch workflow without requiring -pi."""
        require_backend_pka_subcommand(sub, backend)
        table, captured = setup_sub_pka_batch_test(backend)

        runner = CliRunner()
        result = runner.invoke(
            sub,
            [
                "--test",
                "--server",
                "dummy",
                "--no-scratch",
                backend,
                "-p",
                "test",
                "-f",
                str(table),
                "pka",
                "-s",
                "direct",
                "batch",
            ],
        )

        assert result.exit_code == 0, result.output
        assert "proton-index is required" not in result.output
        assert len(captured["submissions"]) == 1
        assert len(submitted_pka_child_jobs(captured)) == 2

    @pytest.mark.parametrize("backend", ["gaussian", "orca"])
    def test_sub_pka_csv_table_without_batch_subcommand(
        self, backend, captured, setup_sub_pka_batch_test
    ):
        """Omitting the batch subcommand still routes table input to batch."""
        require_backend_pka_subcommand(sub, backend)
        table, captured = setup_sub_pka_batch_test(backend)

        runner = CliRunner()
        result = runner.invoke(
            sub,
            [
                "--test",
                "--server",
                "dummy",
                "--no-scratch",
                backend,
                "-p",
                "test",
                "-f",
                str(table),
                "pka",
                "-s",
                "direct",
            ],
        )

        assert result.exit_code == 0, result.output
        assert "proton-index is required" not in result.output
        assert len(captured["submissions"]) == 1
        assert len(submitted_pka_child_jobs(captured)) == 2

    @pytest.mark.parametrize("backend", ["gaussian", "orca"])
    def test_sub_pka_csv_table_submit_subcommand_routes_to_batch(
        self, backend, captured, setup_sub_pka_batch_test
    ):
        """Explicit submit with table -f still uses row-wise batch processing."""
        require_backend_pka_subcommand(sub, backend)
        table, captured = setup_sub_pka_batch_test(backend)

        runner = CliRunner()
        result = runner.invoke(
            sub,
            [
                "--test",
                "--server",
                "dummy",
                "--no-scratch",
                backend,
                "-p",
                "test",
                "-f",
                str(table),
                "pka",
                "-s",
                "direct",
                "submit",
            ],
        )

        assert result.exit_code == 0, result.output
        assert "proton-index is required" not in result.output
        assert len(captured["submissions"]) == 1
        assert len(submitted_pka_child_jobs(captured)) == 2

    @pytest.mark.parametrize("backend", ["gaussian", "orca"])
    def test_sub_pka_batch_reconstructed_run_args_accept_proton_index(
        self, monkeypatch, backend, captured, setup_sub_pka_batch_test
    ):
        """Batch run script should replay the full pka batch command under run."""
        require_backend_pka_subcommand(sub, backend)
        table, captured = setup_sub_pka_batch_test(backend)

        runner = CliRunner()
        result = runner.invoke(
            sub,
            [
                "--test",
                "--server",
                "dummy",
                "--no-scratch",
                backend,
                "-p",
                "test",
                "-f",
                str(table),
                "pka",
                "-s",
                "direct",
                "batch",
            ],
        )
        assert result.exit_code == 0, result.output
        assert captured["submissions"]

        cli_args = submitted_cli_args(captured)
        assert len(cli_args) == 2
        assert all("submit" in args for args in cli_args)
        children = submitted_pka_child_jobs(captured)
        assert len(children) == 2
        assert children[0].batch_entry["filepath"] in cli_args[0]
        assert children[1].batch_entry["filepath"] in cli_args[1]

        from chemsmart.jobs.gaussian.pka import GaussianpKaJob
        from chemsmart.jobs.orca.pka import ORCApKaJob

        run_labels = []

        def _fake_pka_run(self, **kwargs):
            run_labels.append(self.label)

        monkeypatch.setattr(GaussianpKaJob, "run", _fake_pka_run)
        monkeypatch.setattr(ORCApKaJob, "run", _fake_pka_run)

        for task_cli in cli_args:
            run_result = runner.invoke(
                run, ["--no-scratch", "--fake"] + list(task_cli)
            )
            assert run_result.exit_code == 0, run_result.output
            assert "proton-index is required" not in run_result.output
        assert len(run_labels) == 2

    @pytest.mark.parametrize("backend", ["gaussian", "orca"])
    def test_sub_pka_cdxml_batch_uses_coloured_proton_fragments(
        self,
        tmp_path,
        monkeypatch,
        backend,
        colored_proton_two_molecule_cdxml_file,
        captured,
    ):
        """CDXML batch should create one job per coloured-proton fragment."""
        require_backend_pka_subcommand(sub, backend)
        config_root = write_test_backend_project(tmp_path, backend)
        monkeypatch.setenv("CHEMSMART_CONFIG_DIR", str(config_root))

        captured = {"submissions": []}
        attach_fake_array_server(monkeypatch, tmp_path, captured)

        runner = CliRunner()
        result = runner.invoke(
            sub,
            [
                "--test",
                "--server",
                "dummy",
                "--no-scratch",
                backend,
                "-p",
                "test",
                "-f",
                colored_proton_two_molecule_cdxml_file,
                "-c",
                "0",
                "-m",
                "1",
                "pka",
                "-s",
                "direct",
                "batch",
            ],
        )

        assert result.exit_code == 0, result.output
        assert "Expected 5 fields" not in result.output
        assert "proton-index is required" not in result.output
        labels = [job.label for job in submitted_pka_child_jobs(captured)]
        assert len(labels) == 2
        assert all("_idx" in label for label in labels)

    @pytest.mark.parametrize("backend", ["gaussian", "orca"])
    def test_sub_pka_cdxml_batch_uses_molecule_charge_without_parent_flags(
        self,
        tmp_path,
        monkeypatch,
        backend,
        colored_proton_two_molecule_cdxml_file,
        captured,
    ):
        """CDXML batch should infer charge/mult from parsed Molecule objects."""
        require_backend_pka_subcommand(sub, backend)
        config_root = write_test_backend_project(tmp_path, backend)
        monkeypatch.setenv("CHEMSMART_CONFIG_DIR", str(config_root))

        captured = {"submissions": []}
        attach_fake_array_server(monkeypatch, tmp_path, captured)

        runner = CliRunner()
        result = runner.invoke(
            sub,
            [
                "--test",
                "--server",
                "dummy",
                "--no-scratch",
                backend,
                "-p",
                "test",
                "-f",
                colored_proton_two_molecule_cdxml_file,
                "pka",
                "-s",
                "direct",
                "batch",
            ],
        )

        assert result.exit_code == 0, result.output
        child_jobs = submitted_pka_child_jobs(captured)
        assert len(child_jobs) == 2
        for job in child_jobs:
            assert job.settings.charge == 0
            assert job.settings.multiplicity == 1

    def test_get_pka_molecules_auto_assigns_charge_and_multiplicity(
        self, colored_proton_cdxml_file
    ):
        from chemsmart.io.file import PKaCDXFile

        pka_mol = PKaCDXFile(colored_proton_cdxml_file).get_pka_molecules(
            index="-1"
        )
        assert pka_mol.charge == 0
        assert pka_mol.multiplicity == 1

    @pytest.mark.parametrize("backend", ["gaussian", "orca"])
    def test_sub_pka_cdxml_batch_reconstructed_scripts_target_single_fragment(
        self,
        tmp_path,
        monkeypatch,
        backend,
        colored_proton_two_molecule_cdxml_file,
        captured,
    ):
        """Batch run script should replay the full CDXML batch command."""
        require_backend_pka_subcommand(sub, backend)
        config_root = write_test_backend_project(tmp_path, backend)
        monkeypatch.setenv("CHEMSMART_CONFIG_DIR", str(config_root))

        captured = {"submissions": []}
        attach_fake_array_server(monkeypatch, tmp_path, captured)

        runner = CliRunner()
        result = runner.invoke(
            sub,
            [
                "--test",
                "--server",
                "dummy",
                "--no-scratch",
                backend,
                "-p",
                "test",
                "-f",
                colored_proton_two_molecule_cdxml_file,
                "-c",
                "0",
                "-m",
                "1",
                "pka",
                "-s",
                "direct",
                "batch",
            ],
        )

        assert result.exit_code == 0, result.output
        assert len(captured["submissions"]) == 1

        cli_args = submitted_cli_args(captured)
        assert len(cli_args) == 2
        assert all("submit" in args for args in cli_args)
        assert all(
            str(colored_proton_two_molecule_cdxml_file) in args
            for args in cli_args
        )
        assert "--index" in cli_args[0]
        assert cli_args[0][cli_args[0].index("--index") + 1] == "1"
        assert "--index" in cli_args[1]
        assert cli_args[1][cli_args[1].index("--index") + 1] == "2"

        from chemsmart.jobs.gaussian.pka import GaussianpKaJob
        from chemsmart.jobs.orca.pka import ORCApKaJob

        run_labels = []

        def _fake_pka_run(self, **kwargs):
            run_labels.append(self.label)

        monkeypatch.setattr(GaussianpKaJob, "run", _fake_pka_run)
        monkeypatch.setattr(ORCApKaJob, "run", _fake_pka_run)

        for task_cli in cli_args:
            run_result = runner.invoke(
                run, ["--no-scratch", "--fake"] + list(task_cli)
            )
            assert run_result.exit_code == 0, run_result.output
            assert "proton-index is required" not in run_result.output
        assert len(run_labels) == 2
        assert all("_idx" in label for label in run_labels)

    @pytest.mark.parametrize("backend", ["gaussian", "orca"])
    def test_sub_pka_cdxml_batch_ignores_sibling_csv(
        self,
        tmp_path,
        monkeypatch,
        backend,
        colored_proton_two_molecule_cdxml_file,
        captured,
    ):
        """CDXML batch must not fall back to a sibling CSV submission table."""
        require_backend_pka_subcommand(sub, backend)
        sibling_csv = Path(colored_proton_two_molecule_cdxml_file).with_suffix(
            ".csv"
        )
        sibling_csv.write_text(
            "filepath,proton_index,charge,multiplicity\n"
            "only_one_row.xyz,1,0,1\n",
            encoding="utf-8",
        )

        config_root = write_test_backend_project(tmp_path, backend)
        monkeypatch.setenv("CHEMSMART_CONFIG_DIR", str(config_root))

        captured = {"submissions": []}
        attach_fake_array_server(monkeypatch, tmp_path, captured)

        runner = CliRunner()
        result = runner.invoke(
            sub,
            [
                "--test",
                "--server",
                "dummy",
                "--no-scratch",
                backend,
                "-p",
                "test",
                "-f",
                colored_proton_two_molecule_cdxml_file,
                "-c",
                "0",
                "-m",
                "1",
                "pka",
                "-s",
                "direct",
                "batch",
            ],
        )

        assert result.exit_code == 0, result.output
        labels = [job.label for job in submitted_pka_child_jobs(captured)]
        assert len(labels) == 2
        assert all("_idx" in label for label in labels)

    def test_pka_resolve_proton_index_accepts_explicit_index(self):
        from chemsmart.cli.pka import resolve_proton_index

        proton_index, molecules = resolve_proton_index("acid.xyz", 8, None)
        assert proton_index == 8
        assert molecules is None

    def test_resolve_proton_index_color_code_requires_cdxml(
        self, single_molecule_xyz_file
    ):
        from chemsmart.cli.pka import resolve_proton_index

        with pytest.raises(ValueError, match="color-code can only be used"):
            resolve_proton_index(
                single_molecule_xyz_file, proton_index=None, color_code=2
            )

    def test_resolve_proton_index_detects_submission_table(self, tmp_path):
        from chemsmart.cli.pka import resolve_proton_index

        table = build_pka_batch_table(tmp_path)
        with pytest.raises(ValueError, match="Use the 'batch' subcommand"):
            resolve_proton_index(str(table), proton_index=None)

    def test_resolve_proton_index_requires_index_for_plain_file(
        self, single_molecule_xyz_file
    ):
        from chemsmart.cli.pka import resolve_proton_index

        with pytest.raises(ValueError, match="0 SMARTS matches"):
            resolve_proton_index(single_molecule_xyz_file, proton_index=None)

    def test_resolve_pka_batch_row_auto_detects_coloured_proton(
        self, colored_proton_cdxml_file
    ):
        from chemsmart.cli.pka import resolve_pka_batch_row
        from chemsmart.io.molecules.structure import PKaMolecule

        proton_index, molecule = resolve_pka_batch_row(
            colored_proton_cdxml_file, proton_index=None
        )
        assert proton_index == 8
        assert isinstance(molecule, PKaMolecule)
        assert molecule.proton_index == 8

    def test_resolve_pka_batch_row_explicit_index_overrides_cdxml(
        self, colored_proton_cdxml_file
    ):
        from chemsmart.cli.pka import resolve_pka_batch_row
        from chemsmart.io.molecules.structure import Molecule

        proton_index, molecule = resolve_pka_batch_row(
            colored_proton_cdxml_file, proton_index=8
        )
        assert proton_index == 8
        assert isinstance(molecule, Molecule)

    def test_resolve_pka_batch_row_rejects_multi_molecule_cdxml(
        self, colored_proton_two_molecule_cdxml_file
    ):
        from chemsmart.cli.pka import resolve_pka_batch_row

        with pytest.raises(ValueError, match="single-molecule CDXML"):
            resolve_pka_batch_row(
                colored_proton_two_molecule_cdxml_file, proton_index=None
            )

    def test_resolve_pka_batch_row_wraps_color_detection_failure(
        self, colored_proton_cdxml_file
    ):
        """An unmatched -cc/--color-code should surface a clear,
        re-wrapped ValueError rather than the raw lookup failure."""
        from chemsmart.cli.pka import resolve_pka_batch_row

        with pytest.raises(ValueError, match="No atoms with color code 999"):
            resolve_pka_batch_row(
                colored_proton_cdxml_file, proton_index=None, color_code=999
            )

    def test_batch_pka_jobs_from_cdxml_wraps_resolve_error_as_usage_error(
        self, single_molecule_xyz_file
    ):
        """resolve_proton_index's ValueError (e.g. -cc on a non-CDXML
        file) must surface as a click.UsageError, not an uncaught one."""
        from types import SimpleNamespace

        from chemsmart.cli.pka import batch_pka_jobs_from_cdxml

        ctx = SimpleNamespace(
            obj={
                "filename": single_molecule_xyz_file,
                "pka_shared": {},
                "pka_proton_index": None,
                "pka_color_code": 2,
            },
            parent=None,
        )
        with pytest.raises(click.UsageError, match="color-code can only"):
            batch_pka_jobs_from_cdxml(
                ctx,
                skip_completed=False,
                create_jobs_fn=lambda *a, **kw: None,
                invoke_submit_fn=lambda *a, **kw: None,
            )

    def test_batch_pka_jobs_from_cdxml_rejects_single_molecule(
        self, single_molecule_xyz_file
    ):
        """When resolve_proton_index resolves a single molecule (no
        per-fragment list), batch mode refuses it and points the user at
        ``pka submit`` instead of creating jobs."""
        from types import SimpleNamespace

        from chemsmart.cli.pka import batch_pka_jobs_from_cdxml

        ctx = SimpleNamespace(
            obj={
                "filename": single_molecule_xyz_file,
                "pka_shared": {},
                "pka_proton_index": 2,
                "pka_color_code": None,
            },
            parent=None,
        )

        with pytest.raises(click.UsageError, match="pka submit"):
            batch_pka_jobs_from_cdxml(
                ctx,
                skip_completed=False,
                create_jobs_fn=lambda *a, **kw: pytest.fail(
                    "create_jobs_fn should not be called for a single molecule"
                ),
            )

    @pytest.mark.parametrize("backend", ["gaussian", "orca"])
    def test_sub_pka_csv_table_cdxml_blank_proton_index_auto_detects(
        self,
        tmp_path,
        monkeypatch,
        backend,
        colored_proton_cdxml_file,
        captured,
        write_tmp_file,
    ):
        """CDXML rows with blank proton_index auto-detect the coloured proton."""
        require_backend_pka_subcommand(sub, backend)

        acid2 = tmp_path / "acid2.xyz"
        acid2.write_text(
            "2\nacid2\nN 0.0 0.0 0.0\nH 0.0 0.0 1.0\n", encoding="utf-8"
        )
        table = write_tmp_file(
            "pka_cdxml.csv",
            "filepath,proton_index,charge,multiplicity\n"
            f"{colored_proton_cdxml_file},,0,1\n"
            f"{acid2},2,0,1\n",
        )

        config_root = write_test_backend_project(tmp_path, backend)
        monkeypatch.setenv("CHEMSMART_CONFIG_DIR", str(config_root))

        captured = {"submissions": []}
        attach_fake_array_server(monkeypatch, tmp_path, captured)

        runner = CliRunner()
        result = runner.invoke(
            sub,
            [
                "--test",
                "--server",
                "dummy",
                "--no-scratch",
                backend,
                "-p",
                "test",
                "-f",
                table,
                "pka",
                "-s",
                "direct",
                "batch",
            ],
        )

        assert result.exit_code == 0, result.output
        assert len(captured["submissions"]) == 1
        children = submitted_pka_child_jobs(captured)
        assert len(children) == 2
        assert children[0].settings.proton_index == 8

    @pytest.mark.parametrize("backend", ["gaussian", "orca"])
    def test_sub_pka_csv_table_cdxml_explicit_proton_index_overrides(
        self,
        tmp_path,
        monkeypatch,
        backend,
        colored_proton_cdxml_file,
        captured,
        write_tmp_file,
    ):
        """Explicit table proton_index overrides CDXML coloured-proton detection."""
        require_backend_pka_subcommand(sub, backend)

        acid2 = tmp_path / "acid2.xyz"
        acid2.write_text(
            "2\nacid2\nN 0.0 0.0 0.0\nH 0.0 0.0 1.0\n", encoding="utf-8"
        )
        table = write_tmp_file(
            "pka_cdxml.csv",
            "filepath,proton_index,charge,multiplicity\n"
            f"{colored_proton_cdxml_file},8,0,1\n"
            f"{acid2},2,0,1\n",
        )

        config_root = write_test_backend_project(tmp_path, backend)
        monkeypatch.setenv("CHEMSMART_CONFIG_DIR", str(config_root))

        captured = {"submissions": []}
        attach_fake_array_server(monkeypatch, tmp_path, captured)

        runner = CliRunner()
        result = runner.invoke(
            sub,
            [
                "--test",
                "--server",
                "dummy",
                "--no-scratch",
                backend,
                "-p",
                "test",
                "-f",
                table,
                "pka",
                "-s",
                "direct",
                "batch",
            ],
        )

        assert result.exit_code == 0, result.output
        assert len(captured["submissions"]) == 1
        children = submitted_pka_child_jobs(captured)
        assert len(children) == 2
        assert children[0].settings.proton_index == 8

    @pytest.mark.parametrize("backend", ["gaussian", "orca"])
    def test_sub_pka_csv_table_rejects_multi_molecule_cdxml_row(
        self,
        tmp_path,
        monkeypatch,
        backend,
        colored_proton_two_molecule_cdxml_file,
        write_tmp_file,
    ):
        """Multi-molecule CDXML paths in a table row must fail clearly."""
        require_backend_pka_subcommand(sub, backend)

        acid2 = tmp_path / "acid2.xyz"
        acid2.write_text(
            "2\nacid2\nN 0.0 0.0 0.0\nH 0.0 0.0 1.0\n", encoding="utf-8"
        )
        table = write_tmp_file(
            "pka_cdxml.csv",
            "filepath,proton_index,charge,multiplicity\n"
            f"{colored_proton_two_molecule_cdxml_file},,0,1\n"
            f"{acid2},2,0,1\n",
        )

        config_root = write_test_backend_project(tmp_path, backend)
        monkeypatch.setenv("CHEMSMART_CONFIG_DIR", str(config_root))

        from chemsmart.settings.server import Server

        fake_server = Server(name="dummy")
        fake_server.submit = lambda job, test=False, cli_args=None, **kw: None
        monkeypatch.setattr(
            "chemsmart.settings.server.Server.from_servername",
            lambda _name: fake_server,
        )

        runner = CliRunner()
        result = runner.invoke(
            sub,
            [
                "--test",
                "--server",
                "dummy",
                "--no-scratch",
                backend,
                "-p",
                "test",
                "-f",
                table,
                "pka",
                "-s",
                "direct",
                "batch",
            ],
        )

        assert result.exit_code != 0
        assert "single-molecule CDXML" in result.output

    def test_orca_pka_job_generates_ha_and_a_subjobs(
        self, single_molecule_xyz_file, orca_jobrunner_no_scratch
    ):
        """ORCA pKa should prepare HA/A opt and SP jobs with Gaussian-style labels."""
        from chemsmart.io.molecules.structure import Molecule
        from chemsmart.jobs.orca.opt import ORCAOptJob
        from chemsmart.jobs.orca.pka import ORCApKaJob
        from chemsmart.jobs.orca.settings import ORCApKaJobSettings
        from chemsmart.jobs.orca.singlepoint import ORCASinglePointJob

        mol = Molecule.from_filepath(single_molecule_xyz_file)
        mol.charge = 0
        mol.multiplicity = 1
        proton_index = next(
            i + 1 for i, symbol in enumerate(mol.symbols) if symbol == "H"
        )

        settings = ORCApKaJobSettings(
            proton_index=proton_index,
            scheme="direct",
            functional="B3LYP",
            basis="def2-SVP",
        )

        job = ORCApKaJob(
            molecule=mol,
            settings=settings,
            label="1a_pka",
            jobrunner=orca_jobrunner_no_scratch,
        )

        assert len(job.opt_jobs) == 2
        assert isinstance(job.protonated_job, ORCAOptJob)
        assert isinstance(job.conjugate_base_job, ORCAOptJob)
        assert job.protonated_job.label == "1a_pka_HA_opt"
        assert job.conjugate_base_job.label == "1a_pka_A_opt"
        assert job.conjugate_base_job.settings.charge == -1

        assert len(job.sp_jobs) == 2
        assert isinstance(job.protonated_sp_job, ORCASinglePointJob)
        assert isinstance(job.conjugate_base_sp_job, ORCASinglePointJob)
        assert job.protonated_sp_job.label == "1a_pka_HA_sp_CPCM_water"
        assert job.conjugate_base_sp_job.label == "1a_pka_A_sp_CPCM_water"

    def test_orca_pka_subjob_is_complete_uses_parent_folder(
        self,
        single_molecule_xyz_file,
        orca_jobrunner_no_scratch,
        tmp_path,
        write_tmp_file,
    ):
        """Sub-jobs should detect completed outputs in the parent pKa folder."""
        from chemsmart.io.molecules.structure import Molecule
        from chemsmart.jobs.orca.pka import ORCApKaJob
        from chemsmart.jobs.orca.settings import ORCApKaJobSettings

        mol = Molecule.from_filepath(single_molecule_xyz_file)
        mol.charge = 0
        mol.multiplicity = 1
        proton_index = next(
            i + 1 for i, symbol in enumerate(mol.symbols) if symbol == "H"
        )
        settings = ORCApKaJobSettings(
            proton_index=proton_index,
            scheme="direct",
            functional="B3LYP",
            basis="def2-SVP",
        )
        job = ORCApKaJob(
            molecule=mol,
            settings=settings,
            label="5a_pka",
            jobrunner=orca_jobrunner_no_scratch,
        )
        job.folder = str(tmp_path)

        for name in ("5a_pka_HA_opt", "5a_pka_A_opt"):
            write_tmp_file(f"{name}.out", "****ORCA TERMINATED NORMALLY****\n")

        assert all(j.is_complete() for j in job.opt_jobs)

    def test_orca_pka_sp_uses_final_stationary_point(
        self, water_output_gas_path, orca_jobrunner_no_scratch, tmp_path
    ):
        from chemsmart.io.orca.output import ORCAOutput
        from chemsmart.jobs.orca.pka import ORCApKaJob
        from chemsmart.jobs.orca.settings import ORCApKaJobSettings

        output = ORCAOutput(water_output_gas_path)
        job = ORCApKaJob(
            molecule=output.all_structures[0],
            settings=ORCApKaJobSettings(
                proton_index=2,
                scheme="direct",
                functional="B3LYP",
                basis="def2-SVP",
            ),
            label="water_pka",
            jobrunner=orca_jobrunner_no_scratch,
        )
        job.folder = str(tmp_path)
        (tmp_path / "water_pka_HA_opt.out").write_bytes(
            Path(water_output_gas_path).read_bytes()
        )
        job._create_sp_jobs()
        assert job.protonated_sp_job.molecule.positions.tolist() == [
            [0.0, 0.0, 0.087341],
            [-0.755205, 0.0, -0.509670],
            [0.755205, 0.0, -0.509670],
        ]

    def test_orca_pka_run_sp_jobs_after_completed_opt(
        self,
        single_molecule_xyz_file,
        orca_jobrunner_no_scratch,
        tmp_path,
        monkeypatch,
        captured,
        write_tmp_file,
    ):
        from chemsmart.io.molecules.structure import Molecule
        from chemsmart.jobs.orca.pka import ORCApKaJob
        from chemsmart.jobs.orca.settings import ORCApKaJobSettings

        mol = Molecule.from_filepath(single_molecule_xyz_file)
        mol.charge = 0
        mol.multiplicity = 1
        proton_index = next(
            i + 1 for i, symbol in enumerate(mol.symbols) if symbol == "H"
        )
        settings = ORCApKaJobSettings(
            proton_index=proton_index,
            scheme="direct",
            functional="B3LYP",
            basis="def2-SVP",
        )
        job = ORCApKaJob(
            molecule=mol,
            settings=settings,
            label="5a_pka",
            jobrunner=orca_jobrunner_no_scratch,
        )
        job.folder = str(tmp_path)

        for name in ("5a_pka_HA_opt", "5a_pka_A_opt"):
            write_tmp_file(f"{name}.out", "****ORCA TERMINATED NORMALLY****\n")

        captured["sp_labels"] = []

        def _fake_run_phase_jobs(*, jobs=None, jobs_factory=None, **kwargs):
            phase_jobs = jobs_factory() if jobs_factory is not None else jobs
            for child_job in phase_jobs:
                captured["sp_labels"].append(child_job.label)
                child_job.is_complete = lambda: True

        monkeypatch.setattr(
            "chemsmart.jobs.chain.pka.run_phase_jobs",
            _fake_run_phase_jobs,
        )
        monkeypatch.setattr(job, "_run_opt_jobs", lambda: None)
        monkeypatch.setattr(
            job, "_subjob_output", lambda *args, **kwargs: None
        )

        job._run()
        assert all(j.is_complete() for j in job.opt_jobs)
        assert captured["sp_labels"] == [
            "5a_pka_HA_sp_CPCM_water",
            "5a_pka_A_sp_CPCM_water",
        ]

    def test_orca_pka_subjob_is_complete_recognizes_legacy_output(
        self,
        single_molecule_xyz_file,
        orca_jobrunner_no_scratch,
        tmp_path,
        write_tmp_file,
    ):
        """Pre-rename ORCA pKa outputs should still count as complete."""
        from chemsmart.io.molecules.structure import Molecule
        from chemsmart.jobs.orca.pka import ORCApKaJob
        from chemsmart.jobs.orca.settings import ORCApKaJobSettings

        mol = Molecule.from_filepath(single_molecule_xyz_file)
        mol.charge = 0
        mol.multiplicity = 1
        proton_index = next(
            i + 1 for i, symbol in enumerate(mol.symbols) if symbol == "H"
        )
        settings = ORCApKaJobSettings(
            proton_index=proton_index,
            scheme="direct",
            functional="B3LYP",
            basis="def2-SVP",
        )
        job = ORCApKaJob(
            molecule=mol,
            settings=settings,
            label="1a_pka",
            jobrunner=orca_jobrunner_no_scratch,
        )
        job.folder = str(tmp_path)

        write_tmp_file("1a_pka.out", "****ORCA TERMINATED NORMALLY****\n")

        assert job._subjob_is_complete(
            job.protonated_job, legacy_label="1a_pka"
        )

    def test_orca_pka_run_executes_ha_and_a_opt_jobs(
        self,
        single_molecule_xyz_file,
        orca_jobrunner_no_scratch,
        monkeypatch,
        captured,
    ):
        """ORCA pKa opt phase should run both acid and conjugate-base jobs."""
        from chemsmart.io.molecules.structure import Molecule
        from chemsmart.jobs.orca.pka import ORCApKaJob
        from chemsmart.jobs.orca.settings import ORCApKaJobSettings

        mol = Molecule.from_filepath(single_molecule_xyz_file)
        mol.charge = 0
        mol.multiplicity = 1
        proton_index = next(
            i + 1 for i, symbol in enumerate(mol.symbols) if symbol == "H"
        )

        settings = ORCApKaJobSettings(
            proton_index=proton_index,
            scheme="direct",
            functional="B3LYP",
            basis="def2-SVP",
        )
        job = ORCApKaJob(
            molecule=mol,
            settings=settings,
            label="1a_pka",
            jobrunner=orca_jobrunner_no_scratch,
        )

        captured["labels"] = []

        def _fake_run_phase_jobs(*, jobs, **kwargs):
            for child_job in jobs:
                captured["labels"].append(child_job.label)

        monkeypatch.setattr(
            "chemsmart.jobs.chain.pka.run_phase_jobs",
            _fake_run_phase_jobs,
        )

        job._run_opt_jobs()
        assert captured["labels"] == ["1a_pka_HA_opt", "1a_pka_A_opt"]

    @pytest.mark.parametrize("backend", ["gaussian", "orca"])
    def test_run_pka_batch_table_processing(
        self, tmp_path, monkeypatch, backend, captured
    ):
        """pKa table batch returns a BatchJob; run executes all child jobs."""
        require_backend_pka_subcommand(run, backend)
        table = build_pka_batch_table(tmp_path)
        config_root = write_test_backend_project(tmp_path, backend)
        monkeypatch.setenv("CHEMSMART_CONFIG_DIR", str(config_root))

        captured["runs"] = []

        from chemsmart.jobs.gaussian.batch import GaussianBatchJob
        from chemsmart.jobs.orca.batch import ORCABatchJob

        captured["children"] = []

        def _fake_batch_run(self, **kwargs):
            for child in self.jobs:
                captured["runs"].append(child.label)
                captured["children"].append(child)

        monkeypatch.setattr(GaussianBatchJob, "run", _fake_batch_run)
        monkeypatch.setattr(ORCABatchJob, "run", _fake_batch_run)

        runner = CliRunner()
        result = runner.invoke(
            run,
            [
                "--no-scratch",
                "--fake",
                backend,
                "-p",
                "test",
                "-f",
                str(table),
                "pka",
                "-s",
                "direct",
                "batch",
            ],
        )

        assert result.exit_code == 0, result.output
        assert "Batch job submission is not supported" not in result.output
        assert len(captured["runs"]) == 2
        assert set(captured["runs"]) == {"acid1_pka", "acid2_pka"}
        # `pka analyze` finds every output each row's job writes.
        for child in captured["children"]:
            if backend == "gaussian":
                child._create_sp_jobs()
            outputs_dir = tmp_path / child.label
            outputs_dir.mkdir()
            assert_pka_analysis_finds_job_outputs(
                outputs_dir,
                {
                    "ha_gas": child.protonated_job.label,
                    "a": child.conjugate_base_job.label,
                    "ha_solv": child.protonated_sp_job.label,
                    "a_solv": child.conjugate_base_sp_job.label,
                },
                backend,
            )

    @pytest.mark.parametrize("backend", ["gaussian", "orca"])
    def test_run_pka_batch_with_no_scratch(
        self, tmp_path, monkeypatch, backend, captured
    ):
        """Explicit --no-scratch should not require a scratch directory."""
        require_backend_pka_subcommand(run, backend)
        table = build_pka_batch_table(tmp_path)
        config_root = write_test_backend_project(tmp_path, backend)
        monkeypatch.setenv("CHEMSMART_CONFIG_DIR", str(config_root))

        missing_scratch = tmp_path / "missing_scratch"
        from chemsmart.jobs import runner as runner_module

        monkeypatch.setattr(
            runner_module.user_settings, "scratch", str(missing_scratch)
        )

        captured["runs"] = []

        from chemsmart.jobs.gaussian.batch import GaussianBatchJob
        from chemsmart.jobs.orca.batch import ORCABatchJob

        def _fake_batch_run(self, **kwargs):
            for child in self.jobs:
                captured["runs"].append(child.label)

        monkeypatch.setattr(GaussianBatchJob, "run", _fake_batch_run)
        monkeypatch.setattr(ORCABatchJob, "run", _fake_batch_run)

        runner = CliRunner()
        result = runner.invoke(
            run,
            [
                "--fake",
                "--no-scratch",
                backend,
                "-p",
                "test",
                "-f",
                str(table),
                "pka",
                "-s",
                "direct",
                "batch",
            ],
        )

        assert result.exit_code == 0, result.output
        assert "Specified scratch dir does not exist" not in result.output
        assert len(captured["runs"]) == 2

    def test_run_rejects_non_job_batch_payload(self, pbs_server):
        """Scheduler-style batch payloads that are not Job lists stay blocked."""

        from chemsmart.cli.run import process_pipeline
        from chemsmart.jobs.runner import JobRunner

        ctx = click.Context(run)
        ctx.ensure_object(dict)
        ctx.obj["jobrunner"] = JobRunner(server=pbs_server, fake=True)

        with pytest.raises(
            ValueError, match="Expected a list of Job instances"
        ):
            process_pipeline.__wrapped__(ctx, ["not-a-job", "also-not-a-job"])

    @pytest.mark.parametrize("backend", ["gaussian", "orca"])
    def test_sub_pka_batch_rejects_single_row_csv(
        self, tmp_path, monkeypatch, backend, colored_proton_cdxml_file
    ):
        """pka batch rejects single-row tables; use submit for one molecule."""
        require_backend_pka_subcommand(sub, backend)

        table = tmp_path / "pka_cdxml.csv"
        table.write_text(
            "filepath,proton_index,charge,multiplicity\n"
            f"{colored_proton_cdxml_file},,0,1\n"
        )

        config_root = write_test_backend_project(tmp_path, backend)
        monkeypatch.setenv("CHEMSMART_CONFIG_DIR", str(config_root))

        from chemsmart.settings.server import Server

        fake_server = Server(name="dummy")
        fake_server.submit = lambda job, test=False, cli_args=None, **kw: None
        monkeypatch.setattr(
            "chemsmart.settings.server.Server.from_servername",
            lambda _name: fake_server,
        )

        runner = CliRunner()
        result = runner.invoke(
            sub,
            [
                "--test",
                "--server",
                "dummy",
                "--no-scratch",
                backend,
                "-p",
                "test",
                "-f",
                str(table),
                "pka",
                "-s",
                "direct",
                "batch",
            ],
        )

        assert result.exit_code != 0
        assert "at least 2 table rows" in result.output
        assert "pka submit" in result.output

    @pytest.mark.parametrize("backend", ["gaussian", "orca"])
    def test_sub_pka_batch_rejects_single_fragment_cdxml(
        self, tmp_path, monkeypatch, backend, colored_proton_cdxml_file
    ):
        """pka batch rejects single-fragment CDXML; use submit instead."""
        require_backend_pka_subcommand(sub, backend)

        config_root = write_test_backend_project(tmp_path, backend)
        monkeypatch.setenv("CHEMSMART_CONFIG_DIR", str(config_root))

        from chemsmart.settings.server import Server

        fake_server = Server(name="dummy")
        fake_server.submit = lambda job, test=False, cli_args=None, **kw: None
        monkeypatch.setattr(
            "chemsmart.settings.server.Server.from_servername",
            lambda _name: fake_server,
        )

        runner = CliRunner()
        result = runner.invoke(
            sub,
            [
                "--test",
                "--server",
                "dummy",
                "--no-scratch",
                backend,
                "-p",
                "test",
                "-f",
                colored_proton_cdxml_file,
                "-c",
                "0",
                "-m",
                "1",
                "pka",
                "-s",
                "direct",
                "batch",
            ],
        )

        assert result.exit_code != 0
        assert "single fragment" in result.output
        assert "pka submit" in result.output

    def test_run_pka_direct_omitted_delta_g_computes_default(
        self, tmp_path, monkeypatch
    ):
        files = build_pka_outputs(tmp_path, "gaussian")
        called = {}

        def _fake_print(*args, **kwargs):
            called["kwargs"] = kwargs

        import chemsmart.cli.pka as pka_cli

        monkeypatch.setattr(pka_cli, "print_pka_summary", _fake_print)

        runner = CliRunner()
        result = invoke_pka_direct(runner, files, delta_g_proton=None)

        assert result.exit_code == 0, result.output
        assert called["kwargs"]["delta_G_proton"] is None
        assert called["kwargs"]["scheme"] == "direct"

    def test_pka_docs_describe_matching_conformer_solvent_jobs(self):
        root = Path(__file__).resolve().parents[1]
        required = (
            "N + 1 solvent single-point calculations",
            "_c0",
            "matching",
            "_c1",
            "--num-cores",
        )
        for relative in (
            "docs/source/pka-calculations.rst",
            "docs/source/gaussian-pka-calculations.rst",
            "docs/source/orca-pka-calculations.rst",
        ):
            text = (root / relative).read_text()
            _assert_no_ensemble_solvent_contradiction(text)
            for phrase in required:
                assert phrase in text, f"{relative} missing {phrase!r}"

    def test_resolve_pka_sampling_options_rejects_n_without_sampling(self):
        from chemsmart.cli.pka import resolve_pka_sampling_options

        assert resolve_pka_sampling_options(False, 1) == (False, 1)
        assert resolve_pka_sampling_options(True, 3) == (True, 3)

        with pytest.raises(
            click.UsageError, match="-N/--num-conformers requires --sampling"
        ):
            resolve_pka_sampling_options(False, 3)

    def test_pka_settings_sampling_defaults_and_builders(self):
        from chemsmart.jobs.gaussian.settings import (
            GaussianJobSettings,
            GaussianpKaJobSettings,
        )
        from chemsmart.jobs.orca.settings import (
            ORCAJobSettings,
            ORCApKaJobSettings,
        )

        gaussian_defaults = GaussianpKaJobSettings(proton_index=10)
        assert gaussian_defaults.sampling is False
        assert gaussian_defaults.num_conformers == 1

        orca_defaults = ORCApKaJobSettings(proton_index=10)
        assert orca_defaults.sampling is False
        assert orca_defaults.num_conformers == 1

        shared = {
            "scheme": "direct",
            "reference": None,
            "reference_proton_index": None,
            "reference_charge": None,
            "reference_multiplicity": None,
            "reference_conjugate_base_charge": None,
            "reference_conjugate_base_multiplicity": None,
            "delta_g_proton": None,
            "conjugate_base_charge": None,
            "conjugate_base_multiplicity": None,
            "solvent_model": None,
            "solvent_id": None,
            "sampling": True,
            "num_conformers": 3,
            "temperature": 298.15,
            "concentration": 1.0,
            "pressure": 1.0,
            "cutoff_entropy_grimme": 100.0,
            "cutoff_enthalpy": 100.0,
            "skip_completed": True,
            "reference_color_code": 4,
        }
        gaussian = GaussianpKaJobSettings.build_gaussian_pka_settings(
            10,
            shared,
            GaussianJobSettings(functional="B3LYP", basis="6-31G*"),
        )
        orca = ORCApKaJobSettings.build_orca_pka_settings(
            10,
            shared,
            ORCAJobSettings(functional="B3LYP", basis="def2-SVP"),
        )
        for settings in (gaussian, orca):
            assert settings.sampling is True
            assert settings.num_conformers == 3
            assert settings.proton_index == 10

        with pytest.raises(ValueError, match="num_conformers must be >= 1"):
            ORCApKaJobSettings(proton_index=10, num_conformers=0)

        with pytest.raises(ValueError, match="Unknown pKa shared options"):
            GaussianpKaJobSettings.build_gaussian_pka_settings(
                10,
                {**shared, "not_a_pka_option": 1},
                GaussianJobSettings(functional="B3LYP", basis="6-31G*"),
            )

    def test_validate_reference_options_requires_reference_for_proton_exchange(
        self, tmp_path
    ):
        from chemsmart.cli.pka import validate_reference_options

        with pytest.raises(click.UsageError, match="-r/--reference"):
            validate_reference_options(
                {"scheme": "proton exchange", "reference": None}
            )
        validate_reference_options({"scheme": "direct", "reference": None})

        ref = tmp_path / "ref.xyz"
        ref.write_text("2\nref\nO 0.0 0.0 0.0\nH 0.0 0.0 1.0\n")
        shared = {
            "scheme": "proton exchange",
            "reference": str(ref),
            "reference_proton_index": None,
            "reference_color_code": None,
            "reference_charge": None,
            "reference_multiplicity": None,
        }
        with pytest.raises(
            click.UsageError, match="When --reference is provided"
        ):
            validate_reference_options(shared)

    @pytest.mark.parametrize("backend", ["gaussian", "orca"])
    def test_submit_proton_exchange_without_reference_fails(
        self, tmp_path, monkeypatch, backend
    ):
        """Default proton-exchange submit requires -r/--reference."""
        require_backend_pka_subcommand(run, backend)
        acid = tmp_path / "acid.xyz"
        acid.write_text("2\nacid\nC 0.0 0.0 0.0\nH 0.0 0.0 1.0\n")
        config_root = write_test_backend_project(tmp_path, backend)
        monkeypatch.setenv("CHEMSMART_CONFIG_DIR", str(config_root))

        runner = CliRunner()
        result = runner.invoke(
            run,
            [
                "--no-scratch",
                "--fake",
                backend,
                "-p",
                "test",
                "-f",
                str(acid),
                "-c",
                "0",
                "-m",
                "1",
                "pka",
                "-pi",
                "2",
                "submit",
            ],
        )

        assert result.exit_code != 0
        assert "-r/--reference" in result.output

    def test_resolve_proton_index_uses_smarts_for_xyz_without_pi(
        self, tmp_path
    ):
        from chemsmart.cli.pka import (
            resolve_ionizable_site,
            resolve_proton_index,
        )

        mol = _molecule_from_smiles("c1ccccc1O")
        path = tmp_path / "phenol.xyz"
        mol.write(str(path), format="xyz")

        proton_index, molecules = resolve_proton_index(str(path), None, None)
        assert molecules is None
        assert mol.chemical_symbols[proton_index - 1] == "H"
        assert proton_index == resolve_ionizable_site(mol, mode="acid")

    def test_resolve_proton_index_uses_base_smarts_without_pi(self, tmp_path):
        from chemsmart.cli.pka import (
            resolve_ionizable_site,
            resolve_proton_index,
        )

        mol = _molecule_from_smiles("c1ccncc1")
        path = tmp_path / "pyridine.xyz"
        mol.write(str(path), format="xyz")

        site, molecules = resolve_proton_index(
            str(path), None, None, mode="base"
        )
        assert molecules is None
        assert mol.chemical_symbols[site - 1] == "N"
        assert site == resolve_ionizable_site(mol, mode="base")

    def test_resolve_proton_index_cdxml_pkb_colored_n(
        self, colored_basic_atom_cdxml_file
    ):
        from chemsmart.cli.pka import resolve_proton_index
        from chemsmart.io.molecules.structure import Molecule

        site, molecules = resolve_proton_index(
            colored_basic_atom_cdxml_file, None, None, mode="base"
        )
        mol = Molecule.from_filepath(colored_basic_atom_cdxml_file)
        assert molecules is None
        assert mol.chemical_symbols[site - 1] == "N"

    def test_resolve_proton_index_cdxml_pkb_color_code(
        self, two_color_basic_atom_cdxml_file
    ):
        from chemsmart.cli.pka import resolve_proton_index
        from chemsmart.io.molecules.structure import Molecule

        with pytest.raises(ValueError, match="Multiple uniquely coloured"):
            resolve_proton_index(
                two_color_basic_atom_cdxml_file, None, None, mode="base"
            )
        site, molecules = resolve_proton_index(
            two_color_basic_atom_cdxml_file, None, 4, mode="base"
        )
        mol = Molecule.from_filepath(two_color_basic_atom_cdxml_file)
        assert molecules is None
        assert mol.chemical_symbols[site - 1] == "N"

    def test_resolve_proton_index_cdxml_pkb_colored_h_errors(
        self, colored_proton_cdxml_file
    ):
        from chemsmart.cli.pka import resolve_proton_index

        with pytest.raises(ValueError, match="colour the basic"):
            resolve_proton_index(
                colored_proton_cdxml_file, None, None, mode="base"
            )

    def test_resolve_proton_index_uncolored_cdxml_falls_through_to_pka_smarts(
        self, single_molecule_cdxml_file_benzene
    ):
        from chemsmart.cli.pka import resolve_proton_index

        with pytest.raises(ValueError, match="SMARTS matches"):
            resolve_proton_index(
                single_molecule_cdxml_file_benzene, None, None, mode="acid"
            )

    def test_resolve_proton_index_uncolored_cdxml_falls_through_to_pkb_smarts(
        self, uncolored_pyridine_cdxml_file
    ):
        from chemsmart.cli.pka import (
            resolve_ionizable_site,
            resolve_proton_index,
        )
        from chemsmart.io.molecules.structure import Molecule

        site, molecules = resolve_proton_index(
            uncolored_pyridine_cdxml_file, None, None, mode="base"
        )
        mol = Molecule.from_filepath(uncolored_pyridine_cdxml_file)
        assert molecules is None
        assert mol.chemical_symbols[site - 1] == "N"
        assert site == resolve_ionizable_site(mol, mode="base")

    def test_resolve_proton_index_cdxml_pkb_two_fragments(
        self, colored_basic_atom_two_molecule_cdxml_file
    ):
        from chemsmart.cli.pka import resolve_proton_index

        site, molecules = resolve_proton_index(
            colored_basic_atom_two_molecule_cdxml_file,
            None,
            None,
            mode="base",
        )
        assert site is None
        assert len(molecules) == 2
        for mol in molecules:
            assert mol.chemical_symbols[mol.proton_index - 1] == "N"

    def test_resolve_proton_index_pka_colour_still_wins_over_smarts(
        self, colored_proton_cdxml_file
    ):
        from chemsmart.cli.pka import resolve_proton_index

        proton_index, molecules = resolve_proton_index(
            colored_proton_cdxml_file, None, None, mode="acid"
        )
        assert molecules is None
        assert proton_index == 8

    def test_prepare_pkb_submit_molecule_protonates_and_increments_charge(
        self,
    ):
        from chemsmart.cli.pka import prepare_pkb_submit_molecule

        mol = _molecule_from_smiles("N")
        n_index = next(
            i + 1
            for i, symbol in enumerate(mol.chemical_symbols)
            if symbol == "N"
        )
        mol.charge = 0
        mol.multiplicity = 1
        settings = type("Settings", (), {"charge": 0, "multiplicity": 1})()

        protonated, proton_index, updated = prepare_pkb_submit_molecule(
            mol, n_index, settings
        )
        assert protonated.num_atoms == mol.num_atoms + 1
        assert protonated.chemical_symbols[proton_index - 1] == "H"
        assert proton_index == protonated.num_atoms
        assert protonated.charge == 1
        assert updated.charge == 1
        assert updated.multiplicity == 1

    def test_prepare_pkb_submit_molecule_rejects_hydrogen(self):
        from chemsmart.cli.pka import prepare_pkb_submit_molecule

        mol = _molecule_from_smiles("N")
        h_index = next(
            i + 1
            for i, symbol in enumerate(mol.chemical_symbols)
            if symbol == "H"
        )
        settings = type("Settings", (), {"charge": 0, "multiplicity": 1})()
        with pytest.raises(ValueError, match="heavy atom"):
            prepare_pkb_submit_molecule(mol, h_index, settings)

    def test_resolve_pka_batch_row_pkb_auto_detects_coloured_n(
        self, colored_basic_atom_cdxml_file
    ):
        from chemsmart.cli.pka import resolve_pka_batch_row

        site, molecule = resolve_pka_batch_row(
            colored_basic_atom_cdxml_file, proton_index=None, pkb=True
        )
        assert molecule.chemical_symbols[site - 1] == "N"

    def test_resolve_pka_batch_row_uses_smarts_for_xyz_without_pi(
        self, tmp_path
    ):
        from chemsmart.cli.pka import (
            resolve_ionizable_site,
            resolve_pka_batch_row,
        )

        mol = _molecule_from_smiles("c1ccccc1O")
        path = tmp_path / "phenol.xyz"
        mol.write(str(path), format="xyz")

        proton_index, molecule = resolve_pka_batch_row(
            str(path), proton_index=None
        )
        assert molecule.chemical_symbols[proton_index - 1] == "H"
        assert proton_index == resolve_ionizable_site(mol, mode="acid")

    def test_resolve_pka_batch_row_smarts_errors_without_unique_xyz_site(
        self, single_molecule_xyz_file
    ):
        from chemsmart.cli.pka import resolve_pka_batch_row

        with pytest.raises(ValueError, match="SMARTS matches"):
            resolve_pka_batch_row(single_molecule_xyz_file, proton_index=None)

    @pytest.mark.parametrize("backend", ["gaussian", "orca"])
    def test_sub_pka_xyz_without_pi_uses_smarts(
        self, tmp_path, monkeypatch, backend
    ):
        mol = _molecule_from_smiles("c1ccccc1O")
        path = tmp_path / "phenol.xyz"
        mol.write(str(path), format="xyz")
        from chemsmart.cli.pka import resolve_ionizable_site

        expected = resolve_ionizable_site(mol, mode="acid")
        result, jobs = _capture_sub_pka_jobs(
            tmp_path,
            monkeypatch,
            backend,
            [
                "-f",
                str(path),
                "-c",
                "0",
                "-m",
                "1",
                "pka",
                "-s",
                "direct",
                "submit",
            ],
        )
        assert result.exit_code == 0, result.output
        assert len(jobs) == 1
        assert jobs[0].settings.proton_index == expected
        assert jobs[0].settings.charge == 0
        assert jobs[0].molecule.num_atoms == mol.num_atoms

    @pytest.mark.parametrize("backend", ["gaussian", "orca"])
    def test_sub_pkb_xyz_with_pi_protonates_before_job(
        self, tmp_path, monkeypatch, backend
    ):
        mol = _molecule_from_smiles("N")
        path = tmp_path / "ammonia.xyz"
        mol.write(str(path), format="xyz")
        n_index = next(
            i + 1
            for i, symbol in enumerate(mol.chemical_symbols)
            if symbol == "N"
        )
        result, jobs = _capture_sub_pka_jobs(
            tmp_path,
            monkeypatch,
            backend,
            [
                "-f",
                str(path),
                "-c",
                "0",
                "-m",
                "1",
                "pka",
                "--pkb",
                "-s",
                "direct",
                "-pi",
                str(n_index),
                "submit",
            ],
        )
        assert result.exit_code == 0, result.output
        assert len(jobs) == 1
        job = jobs[0]
        assert job.settings.pkb is True
        assert job.settings.charge == 1
        assert job.molecule.num_atoms == mol.num_atoms + 1
        assert job.settings.proton_index == job.molecule.num_atoms
        assert job.molecule.chemical_symbols[
            job.settings.proton_index - 1
        ] == ("H")
        assert job.molecule.charge == 1
        assert job.protonated_job.settings.charge == 1
        assert job.conjugate_base_job.settings.charge == 0

    @pytest.mark.parametrize("backend", ["gaussian", "orca"])
    def test_sub_pkb_cdxml_colored_n_without_pi(
        self, tmp_path, monkeypatch, backend, colored_basic_atom_cdxml_file
    ):
        from chemsmart.io.molecules.structure import Molecule

        mol = Molecule.from_filepath(colored_basic_atom_cdxml_file)
        n_index = next(
            i + 1
            for i, symbol in enumerate(mol.chemical_symbols)
            if symbol == "N"
        )
        result, jobs = _capture_sub_pka_jobs(
            tmp_path,
            monkeypatch,
            backend,
            [
                "-f",
                colored_basic_atom_cdxml_file,
                "-c",
                "0",
                "-m",
                "1",
                "pka",
                "--pkb",
                "-s",
                "direct",
                "submit",
            ],
        )
        assert result.exit_code == 0, result.output
        assert len(jobs) == 1
        job = jobs[0]
        assert job.settings.pkb is True
        assert job.settings.charge == 1
        assert job.molecule.num_atoms == mol.num_atoms + 1
        assert job.settings.proton_index == job.molecule.num_atoms
        assert job.molecule.chemical_symbols[
            job.settings.proton_index - 1
        ] == ("H")
        assert mol.chemical_symbols[n_index - 1] == "N"

    @pytest.mark.parametrize("backend", ["gaussian", "orca"])
    def test_sub_pkb_uncolored_cdxml_falls_through_to_smarts(
        self, tmp_path, monkeypatch, backend, uncolored_pyridine_cdxml_file
    ):
        from chemsmart.io.molecules.structure import Molecule

        mol = Molecule.from_filepath(uncolored_pyridine_cdxml_file)
        result, jobs = _capture_sub_pka_jobs(
            tmp_path,
            monkeypatch,
            backend,
            [
                "-f",
                uncolored_pyridine_cdxml_file,
                "-c",
                "0",
                "-m",
                "1",
                "pka",
                "--pkb",
                "-s",
                "direct",
                "submit",
            ],
        )
        assert result.exit_code == 0, result.output
        assert len(jobs) == 1
        job = jobs[0]
        assert job.settings.pkb is True
        assert job.settings.charge == 1
        assert job.molecule.num_atoms == mol.num_atoms + 1
        assert job.molecule.chemical_symbols[
            job.settings.proton_index - 1
        ] == ("H")

    @pytest.mark.parametrize("backend", ["gaussian", "orca"])
    def test_sub_pkb_cdxml_batch_per_fragment(
        self,
        tmp_path,
        monkeypatch,
        backend,
        colored_basic_atom_two_molecule_cdxml_file,
    ):
        result, jobs = _capture_sub_pka_jobs(
            tmp_path,
            monkeypatch,
            backend,
            [
                "-f",
                colored_basic_atom_two_molecule_cdxml_file,
                "-c",
                "0",
                "-m",
                "1",
                "pka",
                "--pkb",
                "-s",
                "direct",
                "batch",
            ],
        )
        assert result.exit_code == 0, result.output
        assert len(jobs) == 2
        for job in jobs:
            assert job.settings.pkb is True
            assert job.settings.charge == 1
            assert job.molecule.chemical_symbols[
                job.settings.proton_index - 1
            ] == ("H")
            assert job.batch_entry["proton_index"] is not None
            assert (
                job.molecule.chemical_symbols[
                    job.batch_entry["proton_index"] - 1
                ]
                == "N"
            )
            assert job.batch_entry["charge"] == 0
            assert "_idx" in job.label

    @pytest.mark.parametrize("backend", ["gaussian", "orca"])
    def test_sub_pkb_batch_table_uses_basic_atom_index(
        self, tmp_path, monkeypatch, backend
    ):
        mol = _molecule_from_smiles("N")
        path = tmp_path / "ammonia.xyz"
        mol.write(str(path), format="xyz")
        n_index = next(
            i + 1
            for i, symbol in enumerate(mol.chemical_symbols)
            if symbol == "N"
        )
        other = _molecule_from_smiles("CN")
        second = tmp_path / "methylamine.xyz"
        other.write(str(second), format="xyz")
        other_index = list(other.chemical_symbols).index("N") + 1
        table = tmp_path / "pkb.csv"
        table.write_text(
            "filepath,proton_index,charge,multiplicity\n"
            f"{path},{n_index},0,1\n"
            f"{second},{other_index},0,1\n"
        )
        result, jobs = _capture_sub_pka_jobs(
            tmp_path,
            monkeypatch,
            backend,
            [
                "-f",
                str(table),
                "pka",
                "--pkb",
                "--sampling",
                "-N",
                "3",
                "-s",
                "direct",
                "batch",
            ],
        )
        assert result.exit_code == 0, result.output
        assert [job.label for job in jobs] == [
            "ammonia_pka",
            "methylamine_pka",
        ]
        for job, base, site in zip(jobs, (mol, other), (n_index, other_index)):
            assert job.settings.sampling
            assert job.settings.num_conformers == 3
            assert job.settings.charge == 1
            assert job.settings.proton_index == base.num_atoms + 1
            assert (
                job.molecule.chemical_symbols[job.settings.proton_index - 1]
                == "H"
            )
            assert job.batch_entry["proton_index"] == site
            assert job.batch_entry["charge"] == 0

    def test_run_skips_failed_pka_fragment_and_continues(
        self, pbs_server, monkeypatch
    ):
        """One failed pKa fragment does not stop the rest of a local batch."""
        from chemsmart.cli.run import process_pipeline
        from chemsmart.jobs.chain.pka import PKaJob
        from chemsmart.jobs.job import Job
        from chemsmart.jobs.runner import JobRunner

        class _Fragment(PKaJob, Job):
            def __init__(self, label):
                super().__init__(molecule=None, label=label, jobrunner=None)

        calls = []

        def _fake_run(self):
            calls.append(self.label)
            if self.label == "frag_bad":
                raise ValueError("optimization failed")

        from chemsmart.jobs.batch import BatchJob

        monkeypatch.setattr(_Fragment, "run", _fake_run)
        monkeypatch.setattr(
            _Fragment, "is_complete", lambda self: self.label == "frag_ok"
        )
        monkeypatch.setattr(
            JobRunner, "from_job", lambda *args, **kw: ctx.obj["jobrunner"]
        )
        ctx = click.Context(run)
        ctx.ensure_object(dict)
        ctx.obj["jobrunner"] = JobRunner(server=pbs_server, fake=True)
        jobs = [_Fragment("frag_bad"), _Fragment("frag_ok")]
        with pytest.raises(click.ClickException, match="optimization failed"):
            process_pipeline.__wrapped__(ctx, BatchJob(jobs=jobs))

        assert calls == ["frag_bad", "frag_ok"]


class TestPkaCliDirectBranchCoverage:
    """Targeted coverage for chemsmart/cli/gaussian/pka.py branches not
    reached by the higher-level batch/analyze tests above: submit()'s
    own multi-fragment CDXML routing, the multi-molecule-index job
    list, the proton-exchange reference validation in batch(), and the
    defensive job_settings-not-set branches in batch() and
    _create_pka_jobs_from_molecules()."""

    @pytest.mark.parametrize("backend", ["gaussian", "orca"])
    def test_sub_pka_submit_subcommand_handles_multifragment_cdxml(
        self,
        tmp_path,
        monkeypatch,
        backend,
        colored_proton_two_molecule_cdxml_file,
    ):
        """Explicit 'submit' (not 'batch') with a multi-fragment CDXML
        should still create one job per fragment, via submit()'s own
        `pka_molecules is not None` branch rather than
        batch_pka_jobs_from_cdxml."""
        require_backend_pka_subcommand(sub, backend)
        config_root = write_test_backend_project(tmp_path, backend)
        monkeypatch.setenv("CHEMSMART_CONFIG_DIR", str(config_root))

        _, captured = attach_fake_array_server(monkeypatch, tmp_path)

        runner = CliRunner()
        result = runner.invoke(
            sub,
            [
                "--test",
                "--server",
                "dummy",
                "--no-scratch",
                backend,
                "-p",
                "test",
                "-f",
                colored_proton_two_molecule_cdxml_file,
                "-c",
                "0",
                "-m",
                "1",
                "pka",
                "-s",
                "direct",
                "submit",
            ],
        )

        assert result.exit_code == 0, result.output
        # Multiple selections are submitted together as one array.
        assert len(captured["submissions"]) == 1
        labels = [job.label for job in submitted_jobs(captured)]
        assert len(labels) == 2
        assert all("_idx" in label for label in labels)

    @pytest.mark.parametrize("backend", ["gaussian", "orca"])
    def test_sub_pka_submit_multi_index_creates_one_job_per_index(
        self,
        tmp_path,
        monkeypatch,
        backend,
        two_rotated_molecules_xyz_file,
    ):
        """Selecting multiple molecule indices from a multi-structure
        file together with an explicit -pi proton index takes the
        `len(molecules) > 1 and molecule_indices` branch, creating one
        job per selected index instead of a single job."""
        require_backend_pka_subcommand(sub, backend)
        config_root = write_test_backend_project(tmp_path, backend)
        monkeypatch.setenv("CHEMSMART_CONFIG_DIR", str(config_root))

        _, captured = attach_fake_array_server(monkeypatch, tmp_path)

        runner = CliRunner()
        result = runner.invoke(
            sub,
            [
                "--test",
                "--server",
                "dummy",
                "--no-scratch",
                backend,
                "-p",
                "test",
                "-f",
                two_rotated_molecules_xyz_file,
                "-c",
                "0",
                "-m",
                "1",
                "-i",
                "1,2",
                "pka",
                "-s",
                "direct",
                "-pi",
                "7",
                "submit",
            ],
        )

        assert result.exit_code == 0, result.output
        # Multiple selections are submitted together as one array.
        assert len(captured["submissions"]) == 1
        labels = [job.label for job in submitted_jobs(captured)]
        assert len(labels) == 2
        assert all("_idx" in label for label in labels)

    def test_batch_proton_exchange_missing_all_reference_options_raises(
        self, tmp_path, monkeypatch
    ):
        """scheme=proton exchange with no reference options at all should
        list every missing option in one UsageError."""
        config_root = write_test_backend_project(tmp_path, "gaussian")
        monkeypatch.setenv("CHEMSMART_CONFIG_DIR", str(config_root))
        table = build_pka_batch_table(tmp_path)

        from chemsmart.settings.gaussian import GaussianProjectSettings

        project_settings = GaussianProjectSettings.from_project("test")

        import importlib

        pka_mod = importlib.import_module("chemsmart.cli.gaussian.pka")
        batch_cmd = pka_mod.pka.commands["batch"]

        shared = build_pka_shared(scheme="proton exchange")
        ctx = click.Context(batch_cmd)
        ctx.obj = {
            "pka_shared": shared,
            "filename": str(table),
            "jobrunner": None,
            "project_settings": project_settings,
            "job_settings": None,
            "keywords": {},
        }
        with ctx:
            with pytest.raises(click.UsageError) as exc_info:
                batch_cmd.callback(
                    skip_completed=False, proton_index=None, color_code=None
                )
        message = str(exc_info.value)
        assert "-r/--reference" in message
        assert "-rc/--reference-charge" in message
        assert "-rm/--reference-multiplicity" in message

    def test_batch_proton_exchange_noncdxml_reference_missing_proton_index_raises(
        self, tmp_path, monkeypatch, write_tmp_file
    ):
        """A non-CDXML reference file without --reference-proton-index
        cannot be auto-detected, so it must be reported as missing."""
        config_root = write_test_backend_project(tmp_path, "gaussian")
        monkeypatch.setenv("CHEMSMART_CONFIG_DIR", str(config_root))
        table = build_pka_batch_table(tmp_path)
        reference = write_tmp_file(
            "reference_acid.xyz", "2\nref\nN 0.0 0.0 0.0\nH 0.0 0.0 1.0\n"
        )

        from chemsmart.settings.gaussian import GaussianProjectSettings

        project_settings = GaussianProjectSettings.from_project("test")

        import importlib

        pka_mod = importlib.import_module("chemsmart.cli.gaussian.pka")
        batch_cmd = pka_mod.pka.commands["batch"]

        shared = build_pka_shared(
            scheme="proton exchange",
            reference=reference,
            reference_charge=0,
            reference_multiplicity=1,
        )
        ctx = click.Context(batch_cmd)
        ctx.obj = {
            "pka_shared": shared,
            "filename": str(table),
            "jobrunner": None,
            "project_settings": project_settings,
            "job_settings": None,
            "keywords": {},
        }
        with ctx:
            with pytest.raises(click.UsageError) as exc_info:
                batch_cmd.callback(
                    skip_completed=False, proton_index=None, color_code=None
                )
        assert "-rpi/--reference-proton-index" in str(exc_info.value)

    def test_batch_proton_exchange_cdxml_reference_resolve_failure_raises_usage_error(
        self, tmp_path, monkeypatch
    ):
        """Documents BUGS_FOUND.md #42: resolve_reference_proton raises
        ValueError on failure, but batch() only catches click.UsageError,
        so a real CDXML reference-proton auto-detect failure currently
        propagates uncaught instead of becoming a friendly UsageError."""
        config_root = write_test_backend_project(tmp_path, "gaussian")
        monkeypatch.setenv("CHEMSMART_CONFIG_DIR", str(config_root))
        table = build_pka_batch_table(tmp_path)

        from chemsmart.settings.gaussian import GaussianProjectSettings

        project_settings = GaussianProjectSettings.from_project("test")

        import importlib

        pka_mod = importlib.import_module("chemsmart.cli.gaussian.pka")
        batch_cmd = pka_mod.pka.commands["batch"]

        shared = build_pka_shared(
            scheme="proton exchange",
            reference="reference.cdxml",
            reference_charge=0,
            reference_multiplicity=1,
        )
        ctx = click.Context(batch_cmd)
        ctx.obj = {
            "pka_shared": shared,
            "filename": str(table),
            "jobrunner": None,
            "project_settings": project_settings,
            "job_settings": None,
            "keywords": {},
        }
        with (
            ctx,
            monkeypatch.context() as m,
        ):
            m.setattr(
                PKaCDXFile,
                "resolve_reference_proton",
                staticmethod(
                    lambda *a, **k: (_ for _ in ()).throw(
                        ValueError("no coloured proton found")
                    )
                ),
            )
            with pytest.raises(ValueError, match="no coloured proton found"):
                batch_cmd.callback(
                    skip_completed=False, proton_index=None, color_code=None
                )

    def test_batch_proton_exchange_full_reference_options_succeeds(
        self, tmp_path, monkeypatch, write_tmp_file
    ):
        """All reference options supplied: the missing-options check
        passes (covers the `if missing:` False arm) and the first table
        row keeps scheme='proton exchange' while later rows are forced
        to 'direct' (covers both arms of the per-row scheme rewrite)."""
        config_root = write_test_backend_project(tmp_path, "gaussian")
        monkeypatch.setenv("CHEMSMART_CONFIG_DIR", str(config_root))
        table = build_pka_batch_table(tmp_path)
        reference = write_tmp_file(
            "reference_acid.xyz", "2\nref\nC 0.0 0.0 0.0\nH 0.0 0.0 1.0\n"
        )

        from chemsmart.settings.gaussian import GaussianProjectSettings

        project_settings = GaussianProjectSettings.from_project("test")

        import importlib

        pka_mod = importlib.import_module("chemsmart.cli.gaussian.pka")
        batch_cmd = pka_mod.pka.commands["batch"]

        shared = build_pka_shared(
            scheme="proton exchange",
            reference=reference,
            reference_proton_index=2,
            reference_charge=0,
            reference_multiplicity=1,
        )
        ctx = click.Context(batch_cmd)
        ctx.obj = {
            "pka_shared": shared,
            "filename": str(table),
            "jobrunner": None,
            "project_settings": project_settings,
            "job_settings": None,
            "keywords": {},
        }
        with ctx:
            jobs = batch_cmd.callback(
                skip_completed=False, proton_index=None, color_code=None
            ).jobs

        assert len(jobs) == 2
        assert jobs[0].batch_entry["scheme"] == "proton exchange"
        assert jobs[1].batch_entry["scheme"] == "direct"

    def test_batch_job_settings_none_skips_merge(self, tmp_path, monkeypatch):
        """ctx.obj['job_settings'] falsy should skip the opt_settings.merge
        call rather than erroring, covering batch()'s defensive
        `if job_settings:` False arm."""
        config_root = write_test_backend_project(tmp_path, "gaussian")
        monkeypatch.setenv("CHEMSMART_CONFIG_DIR", str(config_root))
        table = build_pka_batch_table(tmp_path)

        from chemsmart.settings.gaussian import GaussianProjectSettings

        project_settings = GaussianProjectSettings.from_project("test")

        import importlib

        pka_mod = importlib.import_module("chemsmart.cli.gaussian.pka")
        batch_cmd = pka_mod.pka.commands["batch"]

        shared = build_pka_shared(scheme="direct")
        ctx = click.Context(batch_cmd)
        ctx.obj = {
            "pka_shared": shared,
            "filename": str(table),
            "jobrunner": None,
            "project_settings": project_settings,
            "job_settings": None,
            "keywords": {},
        }
        with ctx:
            jobs = batch_cmd.callback(
                skip_completed=False, proton_index=None, color_code=None
            ).jobs

        assert len(jobs) == 2
        # Rows end in _pka so `pka analyze` finds their outputs.
        assert {job.label for job in jobs} == {"acid1_pka", "acid2_pka"}

    def test_create_pka_jobs_from_molecules_job_settings_none_skips_merge(
        self, tmp_path, monkeypatch
    ):
        """job_settings falsy should skip opt_settings.merge in
        _create_pka_jobs_from_molecules too (its own copy of the same
        defensive guard as batch())."""
        config_root = write_test_backend_project(tmp_path, "gaussian")
        monkeypatch.setenv("CHEMSMART_CONFIG_DIR", str(config_root))

        from chemsmart.io.molecules.structure import Molecule
        from chemsmart.settings.gaussian import GaussianProjectSettings

        project_settings = GaussianProjectSettings.from_project("test")

        import importlib
        from types import SimpleNamespace

        pka_mod = importlib.import_module("chemsmart.cli.gaussian.pka")

        water = Molecule(
            symbols=["O", "H"],
            positions=[[0.0, 0.0, 0.0], [0.96, 0.0, 0.0]],
            charge=0,
            multiplicity=1,
        )
        water.proton_index = 2

        ctx = SimpleNamespace(
            obj={
                "project_settings": project_settings,
                "job_settings": None,
                "keywords": {},
                "jobrunner": None,
                "filename": "frag.cdxml",
            }
        )
        shared = build_pka_shared(scheme="direct")

        from chemsmart.cli.pka import _create_pka_jobs_from_molecules

        jobs = _create_pka_jobs_from_molecules(
            ctx,
            [water],
            shared,
            False,
            batch_class=pka_mod.GaussianBatchJob,
            job_class=pka_mod.GaussianpKaJob,
            settings_builder=pka_mod._gaussian_pka_settings,
            program="Gaussian",
        ).jobs

        assert len(jobs) == 1
        assert jobs[0].label == "frag_idx1_pka"
        assert jobs[0].settings.charge == 0
        assert jobs[0].settings.multiplicity == 1

    def test_submit_empty_molecules_skips_charge_multiplicity_inference(
        self, tmp_path, monkeypatch
    ):
        """ctx.obj['molecules'] falsy (empty list) should skip
        apply_pka_molecule_charge_multiplicity, covering submit()'s
        `if molecules:` False arm. Downstream `molecules[-1]` access
        still requires a non-empty list, so this is expected to fail
        past that point with an IndexError -- the branch under test
        has already run by then."""
        config_root = write_test_backend_project(tmp_path, "gaussian")
        monkeypatch.setenv("CHEMSMART_CONFIG_DIR", str(config_root))

        from chemsmart.settings.gaussian import GaussianProjectSettings

        project_settings = GaussianProjectSettings.from_project("test")

        import importlib

        pka_mod = importlib.import_module("chemsmart.cli.gaussian.pka")
        submit_cmd = pka_mod.pka.commands["submit"]

        job_settings = project_settings.opt_settings()
        job_settings.charge = 0
        job_settings.multiplicity = 1

        shared = build_pka_shared(scheme="direct")
        ctx = click.Context(submit_cmd)
        ctx.obj = {
            "pka_shared": shared,
            "filename": "acid.xyz",
            "jobrunner": None,
            "project_settings": project_settings,
            "job_settings": job_settings,
            "keywords": {"charge", "multiplicity"},
            "molecules": [],
            "molecule_indices": None,
            "label": "acid",
        }
        with ctx:
            with pytest.raises(IndexError):
                submit_cmd.callback(
                    skip_completed=False, proton_index=2, color_code=None
                )


class TestSubProcessPipelineDirectInvocation:
    """Direct-invocation tests for ``cli/sub.py``'s ``process_pipeline``
    and the per-task ``rewrite_pka_batch_cli_args`` helper, covering
    rewrite branches that real pKa-batch CLI runs don't naturally hit."""

    def test_missing_subcommand_key_skips_cleanup(self):
        """``_clean_command`` must no-op (not raise) when ``ctx.obj``
        has no "subcommand" key at all -- ``MyGroup``/``MyCommand``
        always populate it in real invocations, so downstream code
        (``_reconstruct_cli_args``) still assumes it is present and
        raises once cleanup returns; that later ``KeyError`` is exactly
        what proves ``_clean_command`` itself didn't raise first."""
        with pytest.raises(KeyError, match="subcommand"):
            invoke_sub_process_pipeline_directly(
                ["gaussian", "-p", "test", "opt"],
                subcommand_list=None,
                _omit_subcommand_key=True,
            )

    def test_no_sub_entry_in_subcommand_list_skips_cleanup(self):
        """``_clean_command_list`` finds no entry named "sub" (e.g. if
        invoked from something other than the ``sub`` entry point), so
        it must no-op instead of raising."""
        cli_args = invoke_sub_process_pipeline_directly(
            ["gaussian", "-p", "test", "opt"],
            subcommand_list=[{"name": "other", "kwargs": {"verbose": {}}}],
        )
        assert cli_args == ["gaussian", "-p", "test", "opt"]

    def test_batch_entry_without_filename_token_injects_row_file(self):
        """When reconstructed args contain no "-f"/"--filename" token,
        the row's file is injected so the task replays that row."""
        cli_args = rewrite_pka_batch_cli_args(
            ["gaussian", "-p", "test", "pka", "submit"],
            {
                "filepath": "acid1.xyz",
                "proton_index": 2,
                "charge": 0,
                "multiplicity": 1,
                "scheme": None,
                "label": None,
            },
        )
        idx = cli_args.index("--filename")
        assert cli_args[idx + 1] == "acid1.xyz"
        assert idx < cli_args.index("pka")

    def test_batch_scheme_and_label_none_skip_their_rewrite_blocks(self):
        """``scheme``/``label`` are always populated by the real pKa
        job-creation call sites, but the helper still defensively
        guards against them being ``None`` -- exercise that guard
        directly. See BUGS_FOUND.md #54."""
        cli_args = rewrite_pka_batch_cli_args(
            ["gaussian", "-p", "test", "-f", "table.csv", "pka", "submit"],
            {
                "filepath": "acid1.xyz",
                "proton_index": 2,
                "charge": 0,
                "multiplicity": 1,
                "scheme": None,
                "label": None,
            },
        )
        assert "--label" not in cli_args
        assert "--scheme" not in cli_args
        assert "acid1.xyz" in cli_args

    def test_batch_scheme_direct_drops_trailing_reference_flag_without_value(
        self,
    ):
        """``_drop_option`` must handle a reference flag that is the
        very last token (no following value) without raising."""
        cli_args = rewrite_pka_batch_cli_args(
            [
                "gaussian",
                "-p",
                "test",
                "-f",
                "table.csv",
                "pka",
                "submit",
                "--reference",
            ],
            {
                "filepath": "acid1.xyz",
                "proton_index": 2,
                "charge": 0,
                "multiplicity": 1,
                "scheme": "direct",
                "label": "acid1_pka",
            },
        )
        assert "--reference" not in cli_args

    def test_batch_entry_replaces_preexisting_proton_index_tokens(self):
        """If the reconstructed args already contain a stale
        "--proton-index" pair (e.g. from the table's own submit-level
        option), it must be dropped and replaced by the row-specific
        value, not duplicated."""
        cli_args = rewrite_pka_batch_cli_args(
            [
                "gaussian",
                "-p",
                "test",
                "-f",
                "table.csv",
                "pka",
                "submit",
                "--proton-index",
                "99",
            ],
            {
                "filepath": "acid1.xyz",
                "proton_index": 2,
                "charge": 0,
                "multiplicity": 1,
                "scheme": "direct",
                "label": "acid1_pka",
            },
        )
        assert cli_args.count("--proton-index") == 1
        idx = cli_args.index("--proton-index")
        assert cli_args[idx + 1] == "2"

    def test_batch_entry_charge_as_trailing_token_without_value(self):
        """``_set_option`` must handle its long option being the very
        last token in the reconstructed args (no following value).

        "submit" must precede "--charge" here so that the always-run
        proton-index insertion (which targets the position right after
        "submit") lands before "--charge" instead of after it, keeping
        "--charge" the last token by the time ``_set_option`` runs."""
        cli_args = rewrite_pka_batch_cli_args(
            [
                "gaussian",
                "-p",
                "test",
                "-f",
                "table.csv",
                "pka",
                "submit",
                "--charge",
            ],
            {
                "filepath": "acid1.xyz",
                "proton_index": 2,
                "charge": 0,
                "multiplicity": 1,
                "scheme": None,
                "label": None,
            },
        )
        assert cli_args.count("--charge") == 1
        assert cli_args[-1] == "--charge"

    def test_batch_entry_short_form_charge_flag_gets_updated_value(self):
        """``_set_option`` must also resolve the short-form alias
        ("-c") when the long form isn't present."""
        cli_args = rewrite_pka_batch_cli_args(
            [
                "gaussian",
                "-p",
                "test",
                "-f",
                "table.csv",
                "-c",
                "99",
                "pka",
            ],
            {
                "filepath": "acid1.xyz",
                "proton_index": 2,
                "charge": 0,
                "multiplicity": 1,
                "scheme": None,
                "label": None,
            },
        )
        idx = cli_args.index("-c")
        assert cli_args[idx + 1] == "0"

    def test_batch_entry_short_form_charge_as_trailing_token_without_value(
        self,
    ):
        """``_set_option`` must handle the short-form alias being the
        very last token too (no following value), mirroring the
        long-option case above.

        A pre-existing "-m 1" pair is included so the always-run
        multiplicity rewrite updates it in place instead of appending
        a new pair after "-c", which would otherwise disturb the
        "-c is last" setup this test relies on."""
        cli_args = rewrite_pka_batch_cli_args(
            [
                "gaussian",
                "-p",
                "test",
                "-f",
                "table.csv",
                "-m",
                "1",
                "pka",
                "submit",
                "-c",
            ],
            {
                "filepath": "acid1.xyz",
                "proton_index": 2,
                "charge": 0,
                "multiplicity": 1,
                "scheme": None,
                "label": None,
            },
        )
        assert cli_args.count("-c") == 1
        assert cli_args[-1] == "-c"

    def test_batch_entry_without_pka_marker_raises(self):
        """The per-task rewriter needs the "pka" job token to place
        engine- vs pKa-level options; without it, it must fail loudly
        rather than append options in an arbitrary position."""
        with pytest.raises(ValueError, match="job token 'pka'"):
            rewrite_pka_batch_cli_args(
                ["gaussian", "-p", "test", "-f", "table.csv"],
                {
                    "filepath": "acid1.xyz",
                    "proton_index": 2,
                    "charge": 0,
                    "multiplicity": 1,
                    "scheme": None,
                    "label": None,
                },
            )

    def test_print_command_flag_prints_reconstructed_args(self, capsys):
        invoke_sub_process_pipeline_directly(
            ["gaussian", "-p", "test", "opt"],
            print_command=True,
        )
        captured = capsys.readouterr()
        assert "gaussian" in captured.out

    def test_non_test_submission_skips_test_warning_log(self, caplog):
        invoke_sub_process_pipeline_directly(
            ["gaussian", "-p", "test", "opt"],
            test=False,
        )
        assert "Not submitting" not in caplog.text


class TestOrcaPkaCliDirectBranchCoverage:
    """chemsmart/cli/orca/pka.py has its own copy of the
    proton-exchange reference-validation logic inside batch() (a
    near-duplicate of chemsmart/cli/gaussian/pka.py's), which the
    existing gaussian-focused tests in TestPkaCliDirectBranchCoverage
    never exercise since they only import chemsmart.cli.gaussian.pka.
    These tests mirror that coverage for the ORCA module directly."""

    def _orca_batch_cmd(self):
        import importlib

        pka_mod = importlib.import_module("chemsmart.cli.orca.pka")
        return pka_mod, pka_mod.pka.commands["batch"]

    def test_batch_proton_exchange_missing_all_reference_options_raises(
        self, tmp_path, monkeypatch
    ):
        config_root = write_test_backend_project(tmp_path, "orca")
        monkeypatch.setenv("CHEMSMART_CONFIG_DIR", str(config_root))
        table = build_pka_batch_table(tmp_path)

        from chemsmart.settings.orca import ORCAProjectSettings

        project_settings = ORCAProjectSettings.from_project("test")
        _, batch_cmd = self._orca_batch_cmd()

        shared = build_pka_shared(scheme="proton exchange")
        ctx = click.Context(batch_cmd)
        ctx.obj = {
            "pka_shared": shared,
            "filename": str(table),
            "jobrunner": None,
            "project_settings": project_settings,
            "job_settings": None,
            "keywords": {},
        }
        with ctx:
            with pytest.raises(click.UsageError) as exc_info:
                batch_cmd.callback(
                    skip_completed=False, proton_index=None, color_code=None
                )
        message = str(exc_info.value)
        assert "-r/--reference" in message
        assert "-rc/--reference-charge" in message
        assert "-rm/--reference-multiplicity" in message

    def test_batch_proton_exchange_noncdxml_reference_missing_proton_index_raises(
        self, tmp_path, monkeypatch, write_tmp_file
    ):
        config_root = write_test_backend_project(tmp_path, "orca")
        monkeypatch.setenv("CHEMSMART_CONFIG_DIR", str(config_root))
        table = build_pka_batch_table(tmp_path)
        reference = write_tmp_file(
            "reference_acid.xyz", "2\nref\nN 0.0 0.0 0.0\nH 0.0 0.0 1.0\n"
        )

        from chemsmart.settings.orca import ORCAProjectSettings

        project_settings = ORCAProjectSettings.from_project("test")
        _, batch_cmd = self._orca_batch_cmd()

        shared = build_pka_shared(
            scheme="proton exchange",
            reference=reference,
            reference_charge=0,
            reference_multiplicity=1,
        )
        ctx = click.Context(batch_cmd)
        ctx.obj = {
            "pka_shared": shared,
            "filename": str(table),
            "jobrunner": None,
            "project_settings": project_settings,
            "job_settings": None,
            "keywords": {},
        }
        with ctx:
            with pytest.raises(click.UsageError) as exc_info:
                batch_cmd.callback(
                    skip_completed=False, proton_index=None, color_code=None
                )
        assert "-rpi/--reference-proton-index" in str(exc_info.value)

    def test_batch_proton_exchange_cdxml_reference_resolve_failure_raises(
        self, tmp_path, monkeypatch
    ):
        """Mirrors BUGS_FOUND.md #42 for the ORCA copy of this logic:
        resolve_reference_proton's ValueError isn't caught by batch()'s
        `except click.UsageError`, so it propagates uncaught."""
        config_root = write_test_backend_project(tmp_path, "orca")
        monkeypatch.setenv("CHEMSMART_CONFIG_DIR", str(config_root))
        table = build_pka_batch_table(tmp_path)

        from chemsmart.settings.orca import ORCAProjectSettings

        project_settings = ORCAProjectSettings.from_project("test")
        pka_mod, batch_cmd = self._orca_batch_cmd()

        shared = build_pka_shared(
            scheme="proton exchange",
            reference="reference.cdxml",
            reference_charge=0,
            reference_multiplicity=1,
        )
        ctx = click.Context(batch_cmd)
        ctx.obj = {
            "pka_shared": shared,
            "filename": str(table),
            "jobrunner": None,
            "project_settings": project_settings,
            "job_settings": None,
            "keywords": {},
        }
        with (
            ctx,
            monkeypatch.context() as m,
        ):
            m.setattr(
                PKaCDXFile,
                "resolve_reference_proton",
                staticmethod(
                    lambda *a, **k: (_ for _ in ()).throw(
                        ValueError("no coloured proton found")
                    )
                ),
            )
            with pytest.raises(ValueError, match="no coloured proton found"):
                batch_cmd.callback(
                    skip_completed=False, proton_index=None, color_code=None
                )

    def test_orca_batch_proton_exchange_cdxml_reference_usage_error_is_caught(
        self, tmp_path, monkeypatch
    ):
        """Unlike the ValueError case above, a click.UsageError raised
        by resolve_reference_proton IS caught by batch()'s own
        `except click.UsageError:` and folded into the combined
        "missing options" error instead of propagating raw."""
        config_root = write_test_backend_project(tmp_path, "orca")
        monkeypatch.setenv("CHEMSMART_CONFIG_DIR", str(config_root))
        table = build_pka_batch_table(tmp_path)

        from chemsmart.settings.orca import ORCAProjectSettings

        project_settings = ORCAProjectSettings.from_project("test")
        pka_mod, batch_cmd = self._orca_batch_cmd()

        shared = build_pka_shared(
            scheme="proton exchange",
            reference="reference.cdxml",
            reference_charge=0,
            reference_multiplicity=1,
        )
        ctx = click.Context(batch_cmd)
        ctx.obj = {
            "pka_shared": shared,
            "filename": str(table),
            "jobrunner": None,
            "project_settings": project_settings,
            "job_settings": None,
            "keywords": {},
        }
        with (
            ctx,
            monkeypatch.context() as m,
        ):
            m.setattr(
                PKaCDXFile,
                "resolve_reference_proton",
                staticmethod(
                    lambda *a, **k: (_ for _ in ()).throw(
                        click.UsageError("no coloured proton found")
                    )
                ),
            )
            with pytest.raises(click.UsageError) as exc_info:
                batch_cmd.callback(
                    skip_completed=False, proton_index=None, color_code=None
                )
        assert "-rpi/--reference-proton-index" in str(exc_info.value)

    def test_batch_proton_exchange_full_reference_options_succeeds(
        self, tmp_path, monkeypatch, write_tmp_file
    ):
        config_root = write_test_backend_project(tmp_path, "orca")
        monkeypatch.setenv("CHEMSMART_CONFIG_DIR", str(config_root))
        table = build_pka_batch_table(tmp_path)
        reference = write_tmp_file(
            "reference_acid.xyz", "2\nref\nC 0.0 0.0 0.0\nH 0.0 0.0 1.0\n"
        )

        from chemsmart.settings.orca import ORCAProjectSettings

        project_settings = ORCAProjectSettings.from_project("test")
        _, batch_cmd = self._orca_batch_cmd()

        shared = build_pka_shared(
            scheme="proton exchange",
            reference=reference,
            reference_proton_index=2,
            reference_charge=0,
            reference_multiplicity=1,
        )
        ctx = click.Context(batch_cmd)
        ctx.obj = {
            "pka_shared": shared,
            "filename": str(table),
            "jobrunner": None,
            "project_settings": project_settings,
            "job_settings": None,
            "keywords": {},
        }
        with ctx:
            jobs = batch_cmd.callback(
                skip_completed=False, proton_index=None, color_code=None
            ).jobs

        assert len(jobs) == 2
        assert jobs[0].batch_entry["scheme"] == "proton exchange"
        assert jobs[1].batch_entry["scheme"] == "direct"

    def test_batch_job_settings_none_skips_merge(self, tmp_path, monkeypatch):
        config_root = write_test_backend_project(tmp_path, "orca")
        monkeypatch.setenv("CHEMSMART_CONFIG_DIR", str(config_root))
        table = build_pka_batch_table(tmp_path)

        from chemsmart.settings.orca import ORCAProjectSettings

        project_settings = ORCAProjectSettings.from_project("test")
        _, batch_cmd = self._orca_batch_cmd()

        shared = build_pka_shared(scheme="direct")
        ctx = click.Context(batch_cmd)
        ctx.obj = {
            "pka_shared": shared,
            "filename": str(table),
            "jobrunner": None,
            "project_settings": project_settings,
            "job_settings": None,
            "keywords": {},
        }
        with ctx:
            jobs = batch_cmd.callback(
                skip_completed=False, proton_index=None, color_code=None
            ).jobs

        assert len(jobs) == 2
        assert {job.label for job in jobs} == {"acid1_pka", "acid2_pka"}

    def test_batch_no_filename_raises_usage_error(self, tmp_path, monkeypatch):
        """batch() requires the parent -f/--filename; without it, it
        must raise a UsageError rather than proceeding with `None`."""
        config_root = write_test_backend_project(tmp_path, "orca")
        monkeypatch.setenv("CHEMSMART_CONFIG_DIR", str(config_root))

        from chemsmart.settings.orca import ORCAProjectSettings

        project_settings = ORCAProjectSettings.from_project("test")
        _, batch_cmd = self._orca_batch_cmd()

        shared = build_pka_shared(scheme="direct")
        ctx = click.Context(batch_cmd)
        ctx.obj = {
            "pka_shared": shared,
            "filename": None,
            "jobrunner": None,
            "project_settings": project_settings,
            "job_settings": None,
            "keywords": {},
        }
        with ctx:
            with pytest.raises(click.UsageError, match="Batch mode requires"):
                batch_cmd.callback(
                    skip_completed=False, proton_index=None, color_code=None
                )

    def test_batch_table_parse_error_becomes_usage_error(
        self, tmp_path, monkeypatch, write_tmp_file
    ):
        """A malformed table should surface as a friendly UsageError
        (batch()'s `except (FileNotFoundError, ValueError)` guard)."""
        config_root = write_test_backend_project(tmp_path, "orca")
        monkeypatch.setenv("CHEMSMART_CONFIG_DIR", str(config_root))
        bad_table = write_tmp_file(
            "bad_table.csv", "not,a,valid,pka,table\n1,2,3,4,5\n"
        )

        from chemsmart.settings.orca import ORCAProjectSettings

        project_settings = ORCAProjectSettings.from_project("test")
        _, batch_cmd = self._orca_batch_cmd()

        shared = build_pka_shared(scheme="direct")
        ctx = click.Context(batch_cmd)
        ctx.obj = {
            "pka_shared": shared,
            "filename": bad_table,
            "jobrunner": None,
            "project_settings": project_settings,
            "job_settings": None,
            "keywords": {},
        }
        with ctx:
            with pytest.raises(click.UsageError):
                batch_cmd.callback(
                    skip_completed=False, proton_index=None, color_code=None
                )

    def test_pka_group_with_no_subcommand_and_non_table_input_dispatches_to_submit(
        self, tmp_path, monkeypatch, single_molecule_xyz_file
    ):
        """When invoked with no explicit submit/batch subcommand and a
        non-table input file, the pka group must auto-dispatch straight
        to submit() (as opposed to batch(), used for table inputs)."""
        config_root = write_test_backend_project(tmp_path, "orca")
        monkeypatch.setenv("CHEMSMART_CONFIG_DIR", str(config_root))

        from chemsmart.settings.server import Server

        fake_server = Server(name="dummy")
        captured = {"labels": []}
        fake_server.submit = (
            lambda job, test=False, cli_args=None, **kw: captured[
                "labels"
            ].append(job.label)
        )
        monkeypatch.setattr(
            "chemsmart.settings.server.Server.from_servername",
            lambda _name: fake_server,
        )

        from chemsmart.io.molecules.structure import Molecule

        hydrogen = _first_hydrogen_index(
            Molecule.from_filepath(single_molecule_xyz_file)
        )
        result = CliRunner().invoke(
            sub,
            [
                "--test",
                "--server",
                "dummy",
                "--no-scratch",
                "orca",
                "-p",
                "test",
                "-f",
                single_molecule_xyz_file,
                "-c",
                "0",
                "-m",
                "1",
                "pka",
                "-s",
                "direct",
                "-pi",
                str(hydrogen),
            ],
        )

        assert result.exit_code == 0, result.output
        assert len(captured["labels"]) == 1

    def test_submit_empty_molecules_skips_charge_multiplicity_inference(
        self, tmp_path, monkeypatch
    ):
        """submit()'s `if molecules:` guard must not blow up when the
        list is empty (covers its False arm); the subsequent
        unconditional `molecules[-1]` then raises IndexError, mirroring
        the equivalent Gaussian-side test above."""
        config_root = write_test_backend_project(tmp_path, "orca")
        monkeypatch.setenv("CHEMSMART_CONFIG_DIR", str(config_root))

        from chemsmart.settings.orca import ORCAProjectSettings

        project_settings = ORCAProjectSettings.from_project("test")
        job_settings = project_settings.opt_settings()
        job_settings.charge = 0
        job_settings.multiplicity = 1

        import importlib

        pka_mod = importlib.import_module("chemsmart.cli.orca.pka")
        submit_cmd = pka_mod.pka.commands["submit"]

        shared = build_pka_shared(scheme="direct")
        ctx = click.Context(submit_cmd)
        ctx.obj = {
            "pka_shared": shared,
            "filename": "acid.xyz",
            "jobrunner": None,
            "project_settings": project_settings,
            "job_settings": job_settings,
            "keywords": {"charge", "multiplicity"},
            "molecules": [],
            "molecule_indices": None,
            "label": "acid",
        }
        with ctx:
            with pytest.raises(IndexError):
                submit_cmd.callback(
                    skip_completed=False, proton_index=2, color_code=None
                )


class TestIonizableSiteSMARTS:
    def test_acid_and_base_smarts_are_the_resolver_patterns(self):
        from chemsmart.cli.pka import (
            _IONIZABLE_SITE_SMARTS,
            PKA_ACID_SMARTS,
            PKB_BASE_SMARTS,
        )

        assert _IONIZABLE_SITE_SMARTS["acid"] is PKA_ACID_SMARTS
        assert _IONIZABLE_SITE_SMARTS["base"] is PKB_BASE_SMARTS
        assert "[CX3](=O)[OX2H1][#1]" in PKA_ACID_SMARTS
        assert "[c][OX2H1][#1]" in PKA_ACID_SMARTS
        assert "[SX2H1][#1]" in PKA_ACID_SMARTS
        assert "[NX4;+1][#1]" in PKA_ACID_SMARTS
        assert "[nH;+1][#1]" in PKA_ACID_SMARTS
        assert "[nX2;H0]" in PKB_BASE_SMARTS

    @pytest.mark.parametrize("smiles", ["c1ccccc1O", "CC(=O)O"])
    def test_acid_smarts_unique_hydrogen(self, smiles):
        from chemsmart.cli.pka import resolve_ionizable_site

        mol = _molecule_from_smiles(smiles)
        proton_index = resolve_ionizable_site(mol, mode="acid")
        assert mol.chemical_symbols[proton_index - 1] == "H"

    def test_acid_smarts_errors_when_carboxylic_and_phenol_both_present(self):
        from chemsmart.cli.pka import resolve_ionizable_site

        mol = _molecule_from_smiles("O=C(O)c1ccc(O)cc1")
        with pytest.raises(ValueError, match="2 SMARTS matches"):
            resolve_ionizable_site(mol, mode="acid")

    def test_acid_smarts_does_not_select_generic_alcohol(self):
        from chemsmart.cli.pka import resolve_ionizable_site

        mol = _molecule_from_smiles("CCO")
        with pytest.raises(ValueError, match="0 SMARTS matches"):
            resolve_ionizable_site(mol, mode="acid")

    def test_base_smarts_unique_pyridine_nitrogen(self):
        from chemsmart.cli.pka import resolve_ionizable_site

        mol = _molecule_from_smiles("c1ccncc1")
        site = resolve_ionizable_site(mol, mode="base")
        assert mol.chemical_symbols[site - 1] == "N"

    def test_base_smarts_errors_when_two_amines_present(self):
        from chemsmart.cli.pka import resolve_ionizable_site

        mol = _molecule_from_smiles("NCCN")
        with pytest.raises(ValueError, match="2 SMARTS matches"):
            resolve_ionizable_site(mol, mode="base")

    def test_base_smarts_does_not_select_amide_nitrogen(self):
        from chemsmart.cli.pka import resolve_ionizable_site

        mol = _molecule_from_smiles("CC(=O)N")
        with pytest.raises(ValueError, match="0 SMARTS matches"):
            resolve_ionizable_site(mol, mode="base")


def _forbid_pka_job_construction(monkeypatch):
    import importlib

    def _reject(*args, **kwargs):
        raise AssertionError("pKa job constructor called during preview")

    for module_name, attribute in (
        ("chemsmart.cli.gaussian.pka", "GaussianpKaJob"),
        ("chemsmart.jobs.gaussian.pka", "GaussianpKaJob"),
        ("chemsmart.jobs.orca.pka", "ORCApKaJob"),
        ("chemsmart.jobs.chain.sampling", "build_pka_crest_job"),
    ):
        module = importlib.import_module(module_name)
        monkeypatch.setattr(module, attribute, _reject)


def _preflight_table(output):
    lines = []
    started = False
    for line in output.splitlines():
        if line.startswith("fragment  "):
            started = True
        if not started:
            continue
        if not line.strip():
            break
        lines.append(line)
    return "\n".join(lines)


def _invoke_pka_preview(tmp_path, monkeypatch, backend, filename, *pka_args):
    require_backend_pka_subcommand(run, backend)
    config_root = write_test_backend_project(tmp_path, backend)
    monkeypatch.setenv("CHEMSMART_CONFIG_DIR", str(config_root))
    _forbid_pka_job_construction(monkeypatch)
    runner = CliRunner()
    args = [
        "--no-scratch",
        "--fake",
        backend,
        "-p",
        "test",
        "-f",
        str(filename),
        "-c",
        "0",
        "-m",
        "1",
        "pka",
        "--preview",
        "-s",
        "direct",
        *pka_args,
    ]
    return runner.invoke(run, args)


class TestPkaPreview:
    @pytest.mark.parametrize("backend", ["gaussian", "orca"])
    def test_single_coloured_acid_preview(
        self, tmp_path, monkeypatch, backend, colored_proton_cdxml_file
    ):
        result = _invoke_pka_preview(
            tmp_path,
            monkeypatch,
            backend,
            colored_proton_cdxml_file,
            "batch",
        )
        assert result.exit_code == 0, result.output
        table = _preflight_table(result.output)
        assert table.startswith("fragment  label")
        assert "phenol_pka" in table
        assert "pKa" in table
        assert "8 H" in table
        assert "ChemDraw colour" in table
        assert "explicit" not in table
        assert "SMARTS" not in table
        assert "0" in table
        assert "1" in table
        assert table.endswith("ok")
        assert table.count("\n") == 2
        assert "ChemDraw molecular fragment" not in result.output

    @pytest.mark.parametrize("backend", ["gaussian", "orca"])
    def test_two_coloured_acid_fragments_preview(
        self,
        tmp_path,
        monkeypatch,
        backend,
        colored_proton_two_molecule_cdxml_file,
    ):
        from chemsmart.cli.pka import list_pka_preflight_sites

        result = _invoke_pka_preview(
            tmp_path,
            monkeypatch,
            backend,
            colored_proton_two_molecule_cdxml_file,
            "batch",
        )
        assert result.exit_code == 0, result.output
        table = _preflight_table(result.output)
        sites = list_pka_preflight_sites(
            colored_proton_two_molecule_cdxml_file, None, "acid"
        )
        assert len(sites) == 2
        rows = [line for line in table.splitlines() if line[:1].isdigit()]
        assert len(rows) == 2
        assert rows[0].startswith("1  ")
        assert rows[1].startswith("2  ")
        for number, (molecule, site, source) in enumerate(sites, start=1):
            element = molecule.chemical_symbols[site - 1]
            site_text = f"{site} {element}"
            assert source == "ChemDraw colour"
            assert f"phenol_two_molecule_idx{number}_pka" in rows[number - 1]
            assert site_text in rows[number - 1]
            assert "ChemDraw colour" in rows[number - 1]
            assert "pKa" in rows[number - 1]
        assert rows[0] != rows[1]
        assert "idx1_pka" in rows[0]
        assert "idx2_pka" in rows[1]
        assert "ChemDraw molecular fragment" in result.output
        assert (
            "Parent -c/--charge 0 and -m/--multiplicity 1 apply "
            "to every ChemDraw molecular fragment."
        ) in result.output
        assert "Salts, counterions" in result.output

    @pytest.mark.parametrize("backend", ["gaussian", "orca"])
    def test_two_coloured_base_fragments_preview(
        self,
        tmp_path,
        monkeypatch,
        backend,
        colored_basic_atom_two_molecule_cdxml_file,
    ):
        result = _invoke_pka_preview(
            tmp_path,
            monkeypatch,
            backend,
            colored_basic_atom_two_molecule_cdxml_file,
            "--pkb",
            "batch",
        )
        assert result.exit_code == 0, result.output
        table = _preflight_table(result.output)
        rows = [line for line in table.splitlines() if line[:1].isdigit()]
        assert len(rows) == 2
        for number, row in enumerate(rows, start=1):
            assert row.startswith(f"{number}  ")
            assert f"pyridine_two_molecule_idx{number}_pka" in row
            assert "pKb" in row
            assert " N" in row
            assert "ChemDraw colour" in row
            assert "added H" in row

    @pytest.mark.parametrize("backend", ["gaussian", "orca"])
    def test_uncoloured_smarts_preview(
        self, tmp_path, monkeypatch, backend, uncolored_pyridine_cdxml_file
    ):
        result = _invoke_pka_preview(
            tmp_path,
            monkeypatch,
            backend,
            uncolored_pyridine_cdxml_file,
            "--pkb",
            "batch",
        )
        assert result.exit_code == 0, result.output
        table = _preflight_table(result.output)
        assert "SMARTS" in table
        assert "ChemDraw colour" not in table
        assert "explicit" not in table
        assert "pKb" in table
        assert " N" in table
        assert "pyridine_uncolored_pka" in table
        assert "added H" in table

    @pytest.mark.parametrize("backend", ["gaussian", "orca"])
    def test_explicit_index_overrides_colour(
        self, tmp_path, monkeypatch, backend, colored_proton_cdxml_file
    ):
        from chemsmart.io.molecules.structure import Molecule

        molecule = Molecule.from_filepath(colored_proton_cdxml_file)
        explicit = next(
            index
            for index, symbol in enumerate(molecule.chemical_symbols, start=1)
            if symbol == "H" and index != 8
        )
        result = _invoke_pka_preview(
            tmp_path,
            monkeypatch,
            backend,
            colored_proton_cdxml_file,
            "-pi",
            str(explicit),
            "batch",
        )
        assert result.exit_code == 0, result.output
        table = _preflight_table(result.output)
        assert f"{explicit} H" in table
        assert "explicit" in table
        assert "ChemDraw colour" not in table
        assert "SMARTS" not in table
        assert "8 H" not in table

    @pytest.mark.parametrize("backend", ["gaussian", "orca"])
    def test_ambiguous_colour_fails_before_jobs(
        self, tmp_path, monkeypatch, backend, two_color_basic_atom_cdxml_file
    ):
        result = _invoke_pka_preview(
            tmp_path,
            monkeypatch,
            backend,
            two_color_basic_atom_cdxml_file,
            "--pkb",
            "batch",
        )
        assert result.exit_code != 0
        assert "Multiple uniquely coloured" in result.output
        assert "constructor called" not in result.output
        assert _preflight_table(result.output) == ""

    def test_multiple_smarts_sites_fail_before_jobs(
        self, tmp_path, monkeypatch
    ):
        molecule = _molecule_from_smiles("Oc1ccc(O)cc1")
        path = tmp_path / "hydroquinone.xyz"
        molecule.write(str(path), format="xyz")
        result = _invoke_pka_preview(
            tmp_path, monkeypatch, "gaussian", path, "batch"
        )
        assert result.exit_code != 0
        assert "SMARTS matches" in result.output
        assert "constructor called" not in result.output

    def test_preview_without_batch_does_not_create_jobs(
        self, tmp_path, monkeypatch, colored_proton_cdxml_file
    ):
        result = _invoke_pka_preview(
            tmp_path,
            monkeypatch,
            "gaussian",
            colored_proton_cdxml_file,
        )
        assert result.exit_code == 0, result.output
        table = _preflight_table(result.output)
        assert "phenol_pka" in table
        assert "8 H" in table
        assert "constructor called" not in result.output


def _invoke_pka_without_charge(
    tmp_path, monkeypatch, backend, filename, *pka_args
):
    require_backend_pka_subcommand(run, backend)
    config_root = write_test_backend_project(tmp_path, backend)
    monkeypatch.setenv("CHEMSMART_CONFIG_DIR", str(config_root))
    _forbid_pka_job_construction(monkeypatch)
    runner = CliRunner()
    args = [
        "--no-scratch",
        "--fake",
        backend,
        "-p",
        "test",
        "-f",
        str(filename),
        "pka",
        "-s",
        "direct",
        *pka_args,
    ]
    return runner.invoke(run, args)


class TestPkaSeminarValidation:
    @pytest.mark.parametrize("backend", ["gaussian", "orca"])
    def test_missing_charge_and_multiplicity_fail_before_preview(
        self, tmp_path, monkeypatch, backend
    ):
        molecule = _molecule_from_smiles("Oc1ccccc1")
        path = tmp_path / "phenol.xyz"
        molecule.write(str(path), format="xyz")
        preview = _invoke_pka_without_charge(
            tmp_path, monkeypatch, backend, path, "--preview"
        )
        assert preview.exit_code != 0
        assert "Fragment 1" in preview.output
        assert "-c/--charge" in preview.output
        assert "-m/--multiplicity" in preview.output
        assert "constructor called" not in preview.output

    @pytest.mark.parametrize("backend", ["gaussian", "orca"])
    def test_missing_charge_and_multiplicity_fail_before_submit(
        self, tmp_path, monkeypatch, backend
    ):
        molecule = _molecule_from_smiles("Oc1ccccc1")
        path = tmp_path / "phenol.xyz"
        molecule.write(str(path), format="xyz")
        submitted = _invoke_pka_without_charge(
            tmp_path, monkeypatch, backend, path
        )
        assert submitted.exit_code != 0
        assert "Charge and multiplicity are required" in submitted.output
        assert "-c/--charge" in submitted.output
        assert "-m/--multiplicity" in submitted.output
        assert "constructor called" not in submitted.output

    @pytest.mark.parametrize("backend", ["gaussian", "orca"])
    def test_multi_fragment_preview_without_parent_flags_keeps_parsed_charge(
        self,
        tmp_path,
        monkeypatch,
        backend,
        colored_proton_two_molecule_cdxml_file,
    ):
        result = _invoke_pka_without_charge(
            tmp_path,
            monkeypatch,
            backend,
            colored_proton_two_molecule_cdxml_file,
            "--preview",
            "batch",
        )
        assert result.exit_code == 0, result.output
        assert "ChemDraw molecular fragment" in result.output
        assert "Parent -c/--charge" not in result.output
        assert "Parent -m/--multiplicity" not in result.output
        table = _preflight_table(result.output)
        rows = [line for line in table.splitlines() if line[:1].isdigit()]
        assert len(rows) == 2
        assert "constructor called" not in result.output

    def test_output_errors_name_species_and_conformer(self, monkeypatch):
        from chemsmart.analysis.pka import _species_solution_free_energy

        def _fail_gas(filepath, **kwargs):
            if str(filepath).endswith("_c2.log"):
                raise ValueError(
                    f"File '{filepath}' did not terminate normally. "
                    "Skipping thermochemistry calculation for this file."
                )
            return -1.0, 0.01

        monkeypatch.setattr(
            "chemsmart.analysis.pka.pka_gas_phase_data", _fail_gas
        )
        monkeypatch.setattr(
            "chemsmart.analysis.pka.pka_solvent_scf_energy",
            lambda filepath, **kwargs: -1.1,
        )
        with pytest.raises(ValueError, match=r"HA c2: File '.*_c2.log'"):
            _species_solution_free_energy(
                ["ha_opt_c1.log", "ha_opt_c2.log"],
                ["ha_sp_c1.log", "ha_sp_c2.log"],
                {},
                298.15,
                "HA",
            )

        def _imaginary(filepath, **kwargs):
            raise ValueError(
                f"Invalid geometry optimization for {filepath}. "
                "A valid optimized geometry should not contain "
                "imaginary frequencies."
            )

        monkeypatch.setattr(
            "chemsmart.analysis.pka.pka_gas_phase_data", _imaginary
        )
        with pytest.raises(
            ValueError, match=r"A- conformer 1: Invalid geometry"
        ):
            _species_solution_free_energy(
                ["a_opt.log"],
                ["a_sp.log"],
                {},
                298.15,
                "A-",
            )

    def test_inconsistent_conformer_temperatures_warn(self, caplog):
        import logging

        from chemsmart.analysis.pka import (
            _warn_inconsistent_conformer_temperatures,
        )

        with caplog.at_level(logging.WARNING):
            _warn_inconsistent_conformer_temperatures(
                "HA",
                [
                    ("ha_opt_c1.log", 298.15),
                    ("ha_opt_c2.log", 310.0),
                ],
            )
        assert "HA conformer outputs use inconsistent temperatures" in (
            caplog.text
        )
        assert "ha_opt_c1.log=298.15 K" in caplog.text
        assert "ha_opt_c2.log=310 K" in caplog.text

        caplog.clear()
        with caplog.at_level(logging.WARNING):
            _warn_inconsistent_conformer_temperatures(
                "HA",
                [
                    ("ha_opt_c1.log", 298.15),
                    ("ha_opt_c2.log", 298.15),
                ],
            )
        assert "inconsistent temperatures" not in caplog.text
