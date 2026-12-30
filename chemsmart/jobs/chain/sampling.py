"""CREST conformer selection used by pKa jobs."""

import logging
import os

import numpy as np

from chemsmart.jobs.job import JobFailedError

logger = logging.getLogger(__name__)


def build_pka_crest_job(molecule, label, settings, parent_job):
    """Build a CREST conformer-search job for one pKa species.

    CREST settings are loaded from ``settings.crest_project`` when that YAML
    exists. Otherwise default conformer settings are used. Charge and
    multiplicity come from ``molecule``; ``nprocs`` comes from the parent
    jobrunner.

    Args:
        molecule: HA or A- ``Molecule`` to sample.
        label (str): CREST job label (for example ``{label}_HA_crest``).
        settings: pKa job settings exposing ``crest_project``.
        parent_job: Parent Gaussian or ORCA pKa job.

    Returns:
        CRESTConformerSearchJob: Job with a typed CREST runner.
    """
    from chemsmart.jobs.crest.conformers import CRESTConformerSearchJob
    from chemsmart.jobs.runner import JobRunner

    parent_runner = parent_job.jobrunner
    crest_settings = _pka_crest_job_settings(molecule, settings, parent_runner)
    job = CRESTConformerSearchJob(
        molecule=molecule,
        settings=crest_settings,
        label=label,
        jobrunner=None,
        skip_completed=parent_job.skip_completed,
    )
    job.jobrunner = JobRunner.from_job(
        job,
        server=parent_runner.server,
        fake=parent_runner.FAKE,
        num_cores=parent_runner.num_cores,
    )
    return job


def select_crest_conformers(crest_job, num_conformers, source_molecule):
    """Read up to N conformers from a normally terminated pKa search.

    The source supplies charge and multiplicity, never coordinates. Read the
    job's own log and XYZ files directly so an I/O error cannot be mistaken
    for a short ensemble by the best-effort CREST output properties.
    """
    from chemsmart.io.crest.file import CRESTMainOut
    from chemsmart.io.molecules.structure import Molecule

    count = max(num_conformers or 1, 1)
    path = crest_job.outputfile
    try:
        log = CRESTMainOut(path)
        if not log.normal_termination:
            raise JobFailedError(
                f"CREST job {crest_job.label} did not terminate normally. "
                f"See {path}."
            )

        path = crest_job.best_file if count == 1 else crest_job.conformers_file
        try:
            os.stat(path)
        except FileNotFoundError:
            if count == 1:
                path = crest_job.conformers_file
            elif log.num_conformers in (None, 1):
                path = crest_job.best_file
            else:
                raise
        conformers = Molecule.from_filepath(path, index=":", return_list=True)
        if not conformers:
            raise ValueError("no usable conformers")
        if path == crest_job.best_file and len(conformers) != 1:
            raise ValueError("expected one geometry in crest_best.xyz")
        if (
            path == crest_job.conformers_file
            and log.num_conformers is not None
            and len(conformers) < log.num_conformers
        ):
            raise ValueError(
                f"incomplete ensemble: expected {log.num_conformers} "
                f"conformers, read {len(conformers)}"
            )
        composition = source_molecule.element_counts
        for molecule in conformers:
            if molecule.element_counts != composition:
                raise ValueError(
                    "atom composition differs from the sampled species"
                )
            if not np.isfinite(molecule.positions).all():
                raise ValueError("non-finite coordinates")
    except (OSError, ValueError, IndexError, TypeError) as exc:
        raise JobFailedError(
            f"CREST job {crest_job.label} could not read {path}: {exc}"
        ) from exc

    if len(conformers) < count:
        logger.warning(
            "CREST job %s produced %d conformer(s); requested %d. "
            "Using the available set.",
            crest_job.label,
            len(conformers),
            count,
        )
    selected = conformers[:count]
    for molecule in selected:
        molecule.charge = source_molecule.charge
        molecule.multiplicity = source_molecule.multiplicity
    return selected


def _default_pka_crest_settings():
    from chemsmart.jobs.crest.settings import CRESTJobSettings

    settings = CRESTJobSettings.default()
    settings.jobtype = "conformers"
    return settings


def _pka_crest_job_settings(molecule, settings, parent_runner):
    from chemsmart.settings.crest import CRESTProjectSettings

    crest_project = settings.crest_project
    crest_settings = None
    if crest_project is not None:
        try:
            crest_settings = CRESTProjectSettings.from_project(
                crest_project
            ).conformer_settings()
        except FileNotFoundError:
            logger.warning(
                f"No CREST project settings found for {crest_project!r}; "
                "using default CREST conformer settings."
            )

    if crest_settings is None:
        crest_settings = _default_pka_crest_settings()
    else:
        crest_settings = crest_settings.copy()
        if crest_settings.jobtype is None:
            crest_settings.jobtype = "conformers"

    crest_settings.charge = molecule.charge
    crest_settings.multiplicity = molecule.multiplicity
    if parent_runner is not None and parent_runner.num_cores is not None:
        crest_settings.nprocs = parent_runner.num_cores
    return crest_settings
