"""Duplicate optimized minima in Gaussian and ORCA pKa ensembles."""

import logging
import shutil
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

from chemsmart.analysis import pka
from chemsmart.io.molecules.structure import Molecule
from chemsmart.utils.constants import HARTREE_TO_KCAL_MOL, energy_conversion


@pytest.fixture(params=["gaussian", "orca"])
def output_pairs(request, orca_outputs_directory):
    if request.param == "orca":
        root = Path(orca_outputs_directory)
        return [
            (
                root / f"phenol_pka_{name}.out",
                root / f"phenol_pka_{name}_sp.out",
            )
            for name in ("HB", "B")
        ]
    return [
        tuple(
            Path(
                request.getfixturevalue(
                    f"gaussian_pKa_{name}_{job}_outputfile"
                )
            )
            for job in ("optimization", "single_point")
        )
        for name in ("HA", "A")
    ]


def test_duplicate_output_pair_does_not_shift_pka(
    output_pairs, tmp_path, caplog
):
    (ha, ha_sp), (a, a_sp) = output_pairs
    args = dict(
        ha_gas_file=str(ha),
        ha_solv_file=str(ha_sp),
        a_gas_file=str(a),
        a_solv_file=str(a_sp),
        scheme="direct",
    )
    single = pka.compute_pka(**args)
    args["ha_gas_file"] = [str(ha), str(shutil.copy(ha, tmp_path))]
    args["ha_solv_file"] = [str(ha_sp), str(shutil.copy(ha_sp, tmp_path))]
    with caplog.at_level(logging.INFO, logger=pka.__name__):
        result = pka.compute_pka(**args)
    assert result == single
    assert result["num_conformers_HA"] == 1
    assert "HA: excluding duplicate" in caplog.text
    assert str(tmp_path / ha.name) in caplog.text
    assert (tmp_path / ha_sp.name).exists()


def _water(positions, charge=0, multiplicity=1):
    return Molecule(
        symbols=["O", "H", "H"],
        positions=np.array(positions, dtype=float),
        charge=charge,
        multiplicity=multiplicity,
    )


WATER = np.array([[0.0, 0.0, 0.0], [0.96, 0.0, 0.0], [-0.24, 0.91, 0.0]])


@pytest.mark.parametrize(
    "other,delta_kcal,expected",
    [
        (_water(WATER), 0.049, 1),
        (_water(WATER), 0.051, 2),
        (_water(WATER, charge=1), 0.0, 2),
        (_water(WATER, multiplicity=3), 0.0, 2),
        (_water([[0, 0, 0], [0.96, 0, 0], [-0.96, 0, 0]]), 0.0, 2),
    ],
)
def test_energy_and_geometry_are_both_required(other, delta_kcal, expected):
    kept = pka._distinct_pka_conformers(
        [_water(WATER), other],
        [0.0, delta_kcal / HARTREE_TO_KCAL_MOL],
        [-1.0, -1.0],
        ["one", "two"],
        "HA",
    )
    assert kept == list(range(expected))


@pytest.mark.parametrize("length,expected", [(1.498, 1), (1.502, 2)])
def test_rmsd_cutoff(length, expected):
    # For a diatomic, optimal RMSD is half the bond length difference.
    molecules = [
        Molecule(
            symbols=["C", "C"],
            positions=np.array([[0.0, 0.0, 0.0], [d, 0.0, 0.0]]),
            charge=0,
            multiplicity=1,
        )
        for d in (1.3, length)
    ]
    kept = pka._distinct_pka_conformers(
        molecules, [-1.0, -1.0], [-1.0, -1.0], ["one", "two"], "HA"
    )
    assert kept == list(range(expected))


def test_symmetry_requires_permuting_equivalent_hydrogens():
    # Swapping two tetrahedral hydrogens cannot be undone by rotation alone.
    xyz = (
        np.array([[0, 0, 0], [1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]])
        * 0.63
    )
    molecules = [
        Molecule(
            symbols=["C", "H", "H", "H", "H"],
            positions=positions,
            charge=0,
            multiplicity=1,
        )
        for positions in (xyz, xyz[[0, 2, 1, 3, 4]])
    ]
    assert pka._distinct_pka_conformers(
        molecules, [-1.0, -1.0], [-1.0, -1.0], ["one", "two"], "HA"
    ) == [0]


def test_mirror_images_are_distinct():
    xyz = np.array(
        [[0, 0, 0], [1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]]
    )
    molecules = [
        Molecule(
            symbols=["C", "H", "F", "Cl", "Br"],
            positions=positions.astype(float),
            charge=0,
            multiplicity=1,
        )
        for positions in (xyz, xyz * [-1, 1, 1])
    ]
    assert pka._distinct_pka_conformers(
        molecules, [-1.0, -1.0], [-1.0, -1.0], ["one", "two"], "A-"
    ) == [0, 1]


def test_keep_lowest_solution_pair_with_permuted_hydrogens(monkeypatch):
    rotated = WATER[[0, 2, 1]] @ np.array([[0, -1, 0], [1, 0, 0], [0, 0, 1]])
    structures = [_water(WATER), _water(rotated + 3)]
    energies = {"gas1": -10.0, "gas2": -9.99999, "sp1": -10.1, "sp2": -10.2}

    def thermo(filename, **kwargs):
        idx = int(filename[-1]) - 1
        e = energies[filename]
        if e is None:
            return SimpleNamespace(electronic_energy=None)
        corr = [0.01, 0.02][idx]
        return SimpleNamespace(
            molecule=structures[idx],
            electronic_energy=energy_conversion("hartree", "j/mol", e),
            qrrho_gibbs_free_energy=energy_conversion(
                "hartree", "j/mol", e + corr
            ),
        )

    monkeypatch.setattr(pka, "Thermochemistry", thermo)
    result = pka.compute_pka(
        ha_gas_file="gas1",
        ha_solv_file="sp1",
        a_gas_file="gas2",
        a_solv_file="sp2",
        href_gas_file=["gas1", "gas2"],
        href_solv_file=["sp1", "sp2"],
        ref_gas_file=["gas2", "gas1"],
        ref_solv_file=["sp2", "sp1"],
        pka_reference=5.0,
    )
    for name in ("HRef", "Ref"):
        assert result[f"num_conformers_{name}"] == 1
        assert result[f"E_gas_{name}_au"] == pytest.approx(-9.99999, abs=1e-10)
        assert result[f"G_corr_{name}_au"] == pytest.approx(0.02)
        assert result[f"E_solv_{name}_au"] == pytest.approx(-10.2)
        assert result[f"G_soln_{name}_au"] == pytest.approx(-10.18)

    energies["sp2"] = None
    with pytest.raises(
        ValueError, match="HA conformer 2: Could not extract SCF energy"
    ):
        pka._species_solution_free_energy(
            ["gas1", "gas2"], ["sp1", "sp2"], {}, 298.15, "HA"
        )
