.. _pka-calculations:

##################
 pKa Calculations
##################

CHEMSMART provides pKa workflows in two separate stages:

#. **Job submission** — generate and run Gaussian or ORCA calculations for HA, A⁻, and (optionally) a reference acid.
   With ``--pkb``, the input is the free base B; CHEMSMART protonates it and runs the same HA / A⁻ jobs. See
   :ref:`gaussian-pka-calculations`, :ref:`orca-pka-calculations`, and :ref:`pka-pkb`.

#. **Output analysis** — compute pKa values from completed output files using the backend-independent command
   ``chemsmart run pka``. Add ``--pkb`` / ``--pks`` to also report pKb = pKs − pKa. Analysis is **program-agnostic**:
   the same workflow reads Gaussian ``.log`` and ORCA ``.out`` files and extracts the energies and thermal corrections
   needed for the pKa cycle.

.. toctree::
   :maxdepth: 2
   :caption: pKa Calculations

   gaussian-pka-calculations
   orca-pka-calculations

.. contents:: Table of Contents
   :local:
   :depth: 2

************************
 Execution Architecture
************************

**Job submission**

-  ``chemsmart run/sub gaussian ... pka [submit|batch]`` — prepare and run Gaussian pKa calculations.

-  ``chemsmart run/sub orca ... pka [submit|batch]`` — prepare and run ORCA pKa calculations.

-  Add ``--pkb`` to protonate a free-base input and run the same HA / A⁻ jobs; add ``--pks`` for a non-default
   autoprotolysis constant (see :ref:`pka-pkb`).

-  Use ``chemsmart run`` locally; use ``chemsmart sub`` on an HPC cluster (see :ref:`cli-batch-array-submission` and
   :ref:`pka-hpc-batch-submission`).

-  The run command exits with a nonzero status if a required target or reference optimization or single-point
   calculation fails or remains incomplete. In a Slurm array, each task reports its own status. Other tasks can
   continue. A successful exit does not certify the absence of imaginary frequencies in optimized structures.

-  A single structure yields one job (``pka submit``). ``pka batch`` requires a CSV table or multi-molecule CDXML with
   **at least two** rows or fragments; use ``submit`` for a single molecule.

-  When ``pka`` is invoked without an explicit subcommand, a submission table triggers ``batch``; otherwise ``submit``
   runs.

-  Optional CREST conformational sampling is off by default (``--sampling``). Pass ``-N`` / ``--num-conformers`` on the
   ``pka`` group to set the maximum number of CREST frames per species, in addition to the original geometry. Each
   receives a gas-phase optimization with frequencies and a matching solvent single point. Use ``-n`` / ``--num-cores``
   on ``run`` or ``sub`` to set the CPU core count. See :ref:`pka-crest-sampling`.

**Output analysis**

-  ``chemsmart run pka analyze`` — single-system analysis from up to eight output files.
-  ``chemsmart run pka batch-analyze`` — table-driven batch analysis.
-  Add ``--pkb`` and/or ``--pks`` on the ``pka`` group to also report pKb = pKs − pKa (see :ref:`pka-pkb`).
-  Both commands use the same pKa analysis workflow. Gaussian ``.log`` and ORCA ``.out`` files can be mixed in the same
   batch table; each file is read and interpreted on its own.
-  Analysis never invokes ``gaussian`` or ``orca`` job submission — only reads completed output files.

Theory
======

The pKa of an acid HA in aqueous solution is defined by the equilibrium:

.. math::

   \text{HA}_{(\text{aq})} \rightleftharpoons \text{A}^{-}_{(\text{aq})} + \text{H}^{+}_{(\text{aq})}

The pKa is related to the standard Gibbs free energy change by:

.. math::

   \text{p}K_{\text{a}} = \frac{\Delta G^{\circ}_{\text{aq}}}{2.303 \cdot R \cdot T}

where :math:`R` is the gas constant and :math:`T` is the temperature.

**********************
 Thermodynamic Cycles
**********************

CHEMSMART supports two thermodynamic cycles for pKa calculations:

**1. Proton Exchange (Isodesmic) Cycle** (Default, Recommended)

This is the default when ``-s`` is omitted for both job submission and output analysis. A reference acid HRef with known
experimental pKa is required to cancel systematic errors:

.. math::

   \text{HA} + \text{Ref}^{-} \rightarrow \text{A}^{-} + \text{HRef}

The pKa is computed as:

.. math::

   \text{p}K_{\text{a}}(\text{HA}) = \text{p}K_{\text{a}}(\text{HRef}) + \frac{\Delta G_{\text{soln}}}{2.303 \cdot R \cdot T}

where:

.. math::

   \Delta G_{\text{soln}} = \left[ G(\text{A}^{-})_{\text{soln}} + G(\text{HRef})_{\text{soln}} \right] - \left[ G(\text{HA})_{\text{soln}} + G(\text{Ref}^{-})_{\text{soln}} \right]

**2. Direct Cycle**

Uses :math:`G_{\text{soln}}(\text{H}^{+})` in the aqueous dissociation cycle:

.. math::

   \text{p}K_{\text{a}} = \frac{G(\text{A}^{-})_{\text{aq}} + G_{\text{soln}}(\text{H}^{+}) - G(\text{HA})_{\text{aq}}}{2.303 \cdot R \cdot T}

Kelly, Cramer, and Truhlar :math:`\Delta G^{*}_{\text{solv}}(\text{H}^{+}) = -265.9` kcal/mol is the solvation free
energy of the proton, not :math:`G_{\text{soln}}(\text{H}^{+})`. If ``-dG`` is omitted,
:math:`G_{\text{soln}}(\text{H}^{+})` is computed as :math:`G^{\circ}_{\text{gas}}(\text{H}^{+}) + RT \ln(RT /
P^{\circ}) + \Delta G^{*}_{\text{solv}}(\text{H}^{+})` (approximately :math:`-270.3` kcal/mol at 298.15 K; aqueous water
only). Pass ``-dG`` to override.

*********************
 Dual-Level Approach
*********************

CHEMSMART implements a dual-level approach:

#. **Thermal corrections** (:math:`G_{\text{corr}}`) from gas-phase frequency calculations using quasi-harmonic Gibbs
   free energy:

   .. math::

      G_{\text{corr}} = G_{\text{qh}}(T) - E_{\text{gas}}

#. **Solvent energies** (:math:`E_{\text{solv}}`) from high-level single-point calculations in implicit solvent (e.g.,
   SMD or CPCM).

#. **Total free energy in solution**:

   .. math::

      G_{\text{soln}} = E_{\text{solv}} + G_{\text{corr}}

#. **Ensemble free energy** (when a species has more than one conformer):

   .. math::

      G_{\text{eff}} = -RT \ln \sum_i \exp(-G_{\text{soln},i}/RT)

   Each conformer still has :math:`G_{\text{soln},i} = E_{\text{solv},i} + G_{\text{corr},i}`. Analysis replaces that
   species’ :math:`G_{\text{soln}}` with :math:`G_{\text{eff}}` (evaluated with a log-sum-exp shift). A single conformer
   is unchanged.

.. note::

   All internal energies are stored in Hartree (au). :math:`\Delta G_{\text{soln}}` (proton exchange) and :math:`\Delta
   G_{\text{diss}}` (direct dissociation) are converted to kcal/mol for the pKa formula (1 Hartree = 627.5094740631
   kcal/mol).

**********************************
 Job Submission (Gaussian / ORCA)
**********************************

.. note::

   Within one pKa calculation (one molecule), the HA / A⁻ optimizations, solvent single-points, and any reference legs
   always run one after another. Parallelism across different molecules or table rows belongs on the cluster: use
   ``chemsmart sub`` so each target is an array task (see :ref:`cli-batch-array-submission`). Locally, ``chemsmart run``
   with a batch table or CDXML still processes targets one after another.

Job submission is backend-specific. Use the dedicated pages for full examples and parameter tables:

-  :ref:`gaussian-pka-calculations`
-  :ref:`orca-pka-calculations`

**Commands**

The default scheme is **proton exchange**, which requires a reference acid (``-r``, ``-rpi``, ``-rc``, ``-rm``). Use
``-s direct`` only when you want the direct dissociation cycle without a reference acid.

.. code:: bash

   # Proton exchange (default) — reference acid required
   chemsmart run gaussian -p my_project -f acid.xyz -c 0 -m 1 pka \
       -pi 10 -r ref_acid.xyz -rpi 21 -rc 1 -rm 1

   chemsmart run orca -p my_project -f acid.xyz -c 0 -m 1 pka \
       -pi 10 -r ref_acid.xyz -rpi 21 -rc 1 -rm 1

   # Direct cycle — no reference acid; must set -s direct explicitly
   chemsmart run gaussian -p my_project -f acid.xyz -c 0 -m 1 pka -pi 10 -s direct
   chemsmart run orca -p my_project -f acid.xyz -c 0 -m 1 pka -pi 10 -s direct

   # Opt-in CREST sampling (N=1 uses crest_best.xyz; -N must follow pka)
   chemsmart run gaussian -p my_project -f acid.xyz -c 0 -m 1 pka \
       --sampling -N 3 -pi 10 -s direct

   # pKb submit: input is the free base B; omit -pi when SMARTS finds one site
   chemsmart run gaussian -p my_project -f pyridine.xyz -c 0 -m 1 pka \
       --pkb -r ref_acid.xyz -rpi 21 -rc 1 -rm 1

   # Batch submission (proton exchange requires reference options on the pka group)
   chemsmart run gaussian -p my_project -f pka_input.csv pka \
       -r ref_acid.xyz -rpi 21 -rc 1 -rm 1 batch

   # Batch submission (direct cycle)
   chemsmart run gaussian -p my_project -f pka_input.csv pka -s direct batch

**Submission input table** (``pka batch``)

Comma- or whitespace-delimited table with columns ``filepath``, ``proton_index``, ``charge``, ``multiplicity``. With
``--pkb``, ``proton_index`` is the **basic-atom** index to protonate. Leave ``proton_index`` blank to use ChemDraw
colour (CDXML) or a unique SMARTS match (see :ref:`pka-site-resolution`).

.. _pka-crest-sampling:

****************************************
 Optional CREST Conformational Sampling
****************************************

Without ``--sampling``, each species gets one gas-phase opt+freq and one solvent single-point with unnumbered filenames.
With ``--sampling``, CHEMSMART optimizes the original geometry of each species (``_c0``) alongside up to N CREST
geometries (``_c1`` onward). For example, ``--sampling -N 3`` gives up to four optimization and solvent pairs per
species. The original geometry is the structure supplied to CREST after protonation or deprotonation. Each solvent
calculation uses the final geometry from its own optimization.

**Flags** (on the ``pka`` group, after ``pka``):

-  ``--sampling`` / ``--no-sampling`` — run CREST on HA and A⁻ before DFT. Default: off. When a reference acid is
   configured, HRef and Ref⁻ are sampled as well.
-  ``-N`` / ``--num-conformers`` — maximum number of CREST conformers per species (must be ``>= 1``; default ``1``).
   Values greater than 1 require ``--sampling``.

Place ``-N`` **after** ``pka``.

**Geometry selection**

-  ``N = 1``: use ``crest_best.xyz`` (else the first frame of energy-sorted ``crest_conformers.xyz``).
-  ``N > 1``: use up to N frames of energy-sorted ``crest_conformers.xyz``.

CREST is gas-phase unless a CREST project YAML (the same ``-p`` name as Gaussian/ORCA, when present) already sets a
solvent. The HA / A⁻ pair is built **before** sampling, so atom order after CREST does not matter.

**Workflow**

For each sampled species (HA, A⁻, and HRef / Ref⁻ when a reference acid is set):

.. code:: text

   Original geometry (_c0) and up to N CREST geometries (_c1 through _cN)
       -> up to N + 1 gas-phase optimization/frequency calculations
       -> up to N + 1 solvent single-point calculations
       -> one solution free energy per optimized structure
       -> one representative per distinct optimized minimum
       -> one ensemble effective free energy

Each selected conformer receives its own gas-phase opt+freq job and a solvent single-point on that optimized geometry.
Gas-phase and solvent outputs must form a matching pair: the same count, in conformer order (``c0``, ``c1``, ``c2``, …,
``c10``). A mismatch raises an error that names the species and both counts. CHEMSMART validates every pair before
checking for duplicate minima.

With ``--sampling``, CREST must terminate normally for both target species and both reference species when a reference
is specified. Each search must yield at least one usable geometry. If a search fails or its coordinates are missing or
unreadable, the task exits with a nonzero status before DFT starts. The original structure cannot replace a failed
search.

A normal search can yield fewer conformers than requested. CHEMSMART uses the available set and reports the count. Keep
the CREST logs and coordinates alongside the DFT results so that a restart can verify sampling.

**Analysis**

For Gaussian and ORCA, CHEMSMART checks each target and reference species separately. Two optimized structures count as
duplicates if their gas-phase electronic energies differ by at most 0.05 kcal/mol and their all-atom root-mean-square
deviation is at most 0.10 Å after alignment. The alignment allows translation, rotation, and permutations of equivalent
atoms that preserve elements and connectivity. It includes hydrogen atoms and excludes reflections.

CHEMSMART processes pairs in order of increasing solution free energy. It retains a pair only if it differs from all
previously retained minima. The log identifies excluded duplicates and their representatives. The reported conformer
counts and Boltzmann sum include only retained pairs. All output files remain available.

Ensemble free energies use the dual-level :math:`G_{\text{eff}}` above. Checks on completed outputs are under
:ref:`pka-output-analysis`.

.. _pka-site-resolution:

***********************************************
 Ionizable Site Resolution (pKa and ``--pkb``)
***********************************************

Job submission locates a single ionizable site in this order. The same sequence applies to ordinary pKa and to
``--pkb``:

#. **Explicit** ``-pi`` / ``--proton-index`` (always wins).

   -  pKa: 1-based index of the **hydrogen to remove**.
   -  ``--pkb``: 1-based index of the **heavy atom to protonate**. A hydrogen index is rejected.

#. **ChemDraw colour** (``.cdxml`` / ``.cdx`` only).

   -  pKa: uniquely coloured **hydrogen**.
   -  ``--pkb``: uniquely coloured **non-hydrogen** (the basic atom).
   -  Use ``-cc`` / ``--color-code`` when more than one non-majority colour exists.
   -  This step is skipped when the file is not CDXML, or when every atom shares one colour (no colour markup).
   -  Ambiguous colour markup (several uniquely coloured candidates) is an error. SMARTS is **not** used as a fallback
      in that case.

#. **RDKit SMARTS** — exactly one matching site. Zero or several matches raise an error asking for ``-pi`` or ``-cc``.

SMARTS patterns are conservative:

-  **pKa:** carboxylic acid H, phenol H, thiol H, and ammonium/iminium H. Generic alcohols are not selected.
-  **``--pkb``:** neutral nitrogen bases (aliphatic and aromatic amines, pyridine-like ring nitrogen, anilines). Amides,
   nitro groups, nitriles, and quaternary nitrogen are excluded.

.. note::

   Colour a hydrogen for pKa. For ``--pkb``, colour the **basic heavy atom** (for example the pyridine nitrogen) the
   same way. Colouring a hydrogen while ``--pkb`` is set is an error: colour the basic atom, or drop ``--pkb`` and run
   pKa.

***************************************
 ChemDraw CDXML / CDX Input (pKa Jobs)
***************************************

pKa job submission can read structures directly from ChemDraw ``.cdxml`` and ``.cdx`` files. CHEMSMART reads atom
colours in the drawing to identify the ionizable site (see :ref:`pka-site-resolution`). For pKa, colour the **acidic
proton** (or the ``H`` in a functional group such as –OH) with a distinct colour. For ``--pkb``, colour the **basic
heavy atom** instead. CHEMSMART auto-detects a uniquely coloured site so ``-pi`` is often unnecessary.

**Single-molecule submit**

When ``-f`` points to one CDXML structure with a single fragment, omit ``-pi`` if the coloured site is unique:

.. code:: bash

   chemsmart run gaussian -p my_project -f phenol.cdxml -c 0 -m 1 pka \
       -r ref_acid.xyz -rpi 21 -rc 1 -rm 1

   chemsmart run gaussian -p my_project -f phenol.cdxml -c 0 -m 1 pka -s direct

   # pKb: colour the pyridine nitrogen (not a hydrogen)
   chemsmart run gaussian -p my_project -f pyridine.cdxml -c 0 -m 1 pka \
       --pkb -r ref_acid.xyz -rpi 21 -rc 1 -rm 1

Use ``-cc`` / ``--color-code`` when several atoms share similar styling and you need to select a specific ChemDraw
colour-table index. The reference acid may also be a CDXML file; in that case ``-rpi`` can be omitted when the reference
proton is uniquely coloured (or use ``-rcc`` / ``--reference-color-code``). If the CDXML file has **no colour markup**
(all atoms the same colour), site resolution falls through to SMARTS, the same as for XYZ.

**Multi-molecule CDXML (one job per fragment)**

A single ``.cdxml`` / ``.cdx`` file may contain **multiple molecules** (multiple ChemDraw molecular fragments).
CHEMSMART performs **per-fragment** colour detection and creates **one pKa job per fragment**. With ``--pkb``, each
fragment is protonated at its coloured (or SMARTS) basic atom. Salts, counterions, explicit solvent, catalyst/ligand
pairs, and other disconnected components may not be independent molecules. ``--preview`` and ``pka batch`` print that
warning once per multi-fragment file.

Pass the file with ``pka batch`` (use ``pka submit`` for a single-fragment file):

.. code:: bash

   chemsmart run gaussian -p my_project -f acids.cdxml -c 0 -m 1 pka \
       -r ref_acid.xyz -rpi 21 -rc 1 -rm 1 batch

   chemsmart run orca -p my_project -f acids.cdxml -c 0 -m 1 pka -s direct batch

Job labels are derived from the filename. Gaussian and ORCA both use ``acids_idx1_pka``, the same index as ``-i``, so
the outputs are ``acids_idx1_pka_HA_opt`` and ``acids_idx1_pka_A_opt``.

**Charge and multiplicity**

How charge and multiplicity are resolved depends on the input mode:

.. list-table::
   :header-rows: 1
   :widths: 35 65

   -  -  Input mode
      -  Charge / multiplicity source

   -  -  CSV batch table
      -  **Required columns** on each row (``charge``, ``multiplicity``). The parent ``gaussian`` / ``orca`` command
         does not need ``-c`` / ``-m`` when ``-f`` is a table.

   -  -  Multi-fragment CDXML (``-f`` is ``.cdxml`` / ``.cdx``)

      -  Parent ``-c`` / ``-m``, when set on the ``gaussian`` or ``orca`` command, apply to every ChemDraw molecular
         fragment. ``--preview`` states that explicitly. An omitted flag uses the charge or multiplicity parsed from
         that fragment.

   -  -  Single-molecule submit (XYZ, LOG, CDXML, …)
      -  ``-c`` and ``-m`` on the backend command are required unless already present on merged project/job settings.

Blank ``proton_index`` in a table row uses the site order in :ref:`pka-site-resolution` (ChemDraw colour, then SMARTS).
It does **not** remove the requirement for ``charge`` and ``multiplicity`` columns in CSV tables.

**CDXML paths inside a CSV batch table**

You can mix XYZ and CDXML inputs in the same submission table. Each row becomes one pKa job. Leave ``proton_index``
blank to auto-detect the site (coloured atom on CDXML; unique SMARTS match on XYZ and uncoloured CDXML). An explicit
value overrides detection. With ``--pkb``, a blank or explicit ``proton_index`` is the **basic-atom** index.

.. code:: text

   filepath,proton_index,charge,multiplicity
   /path/to/acid1.xyz,12,0,1
   /path/to/acid2.cdxml,,0,1

Multi-molecule CDXML files cannot be expanded from a table row. Pass them directly as ``-f`` with ``pka batch`` (see
above) to create one job per ChemDraw fragment.

.. note::

   If ``-f`` is a multi-molecule CDXML file (not a CSV table), pass ``pka batch`` to expand one job per ChemDraw
   fragment. Single-fragment CDXML files use ``pka submit``. For general CDXML structure handling outside pKa, see
   :doc:`chemdraw-organometallic`.

.. _pka-chemdraw-preview:

******************
 ChemDraw preview
******************

``--preview`` reads a structure file, prints one row per ChemDraw fragment, and stops before creating or submitting
Gaussian, ORCA, or CREST jobs. It does not write job directories.

.. code:: bash

   chemsmart run gaussian -p my_project -f acids.cdxml -c 0 -m 1 \
       pka --preview -s direct batch

   chemsmart run orca -p my_project -f acids.cdxml -c 0 -m 1 \
       pka --preview -s direct batch

The table columns are fragment number, job label, mode (``pKa`` or ``pKb``), selected site (atom index and element),
selection source, input charge, input multiplicity, and status. Fragment order follows the ChemDraw document.

-  ``-pi`` / ``--proton-index`` takes precedence and is reported as ``explicit``.
-  A uniquely coloured site is reported as ``ChemDraw colour``.
-  An uncoloured drawing with one SMARTS match is reported as ``SMARTS``.

For ``pKa``, the site is the hydrogen that will be removed. For ``--pkb``, the site is the heavy atom that will be
protonated, and the status also gives the index of the hydrogen added to the free base. Ambiguous colour markup or more
than one SMARTS site stops the command before any job is created. Charge and multiplicity follow the table above, and a
missing value stops ``--preview`` and job submission before any Gaussian, ORCA, or CREST job is created. The
multi-fragment warning is described under **Multi-molecule CDXML**.

**Proton and reference options for CDXML**

.. list-table::
   :header-rows: 1
   :widths: 15 15 70

   -  -  Short
      -  Long
      -  Description

   -  -  ``-pi``
      -  ``--proton-index``
      -  Optional when a uniquely coloured ChemDraw site or a unique SMARTS match is present. pKa: hydrogen to remove.
         ``--pkb``: heavy atom to protonate.

   -  -  ``-cc``
      -  ``--color-code``
      -  ChemDraw colour-table index for the target site (``.cdxml`` / ``.cdx`` only). pKa: acidic proton. ``--pkb``:
         basic heavy atom.

   -  -  ``-rpi``
      -  ``--reference-proton-index``
      -  Optional when ``-r`` is a CDXML file with a uniquely coloured reference proton.

   -  -  ``-rcc``
      -  ``--reference-color-code``
      -  ChemDraw colour-table index for the reference proton (``.cdxml`` / ``.cdx`` reference only).

**Job output file naming**

Each pKa job creates gas-phase opt+freq and solvent single-point sub-jobs. Output filenames follow the sub-job label:

.. list-table::
   :header-rows: 1
   :widths: 30 70

   -  -  Sub-job label suffix
      -  Species
   -  -  ``_HA_opt``
      -  Target acid HA (gas-phase opt+freq)
   -  -  ``_A_opt``
      -  Target conjugate base A⁻ (gas-phase opt+freq)
   -  -  ``_HA_sp_<solvent>``
      -  HA solvent single-point, with the same solvent suffix as a normal single point
   -  -  ``_A_sp_<solvent>``
      -  A⁻ solvent single-point, with that same solvent suffix
   -  -  ``_HRef_opt`` / ``_Ref_opt``
      -  Reference acid / conjugate base (proton exchange only)
   -  -  ``_HRef_sp_<solvent>`` / ``_Ref_sp_<solvent>``
      -  Reference solvent single-points (proton exchange only)
   -  -  ``_HA_crest`` / ``_A_crest``
      -  CREST sampling of HA / A⁻ (``--sampling`` only)
   -  -  ``_HA_opt_cN`` / ``_A_opt_cN``
      -  N-th CREST conformer gas-phase opt+freq (1-based)
   -  -  ``_HA_sp_cN`` / ``_A_sp_cN``
      -  N-th CREST conformer solvent single-point (1-based)
   -  -  ``_HRef_opt_cN`` / ``_Ref_opt_cN``
      -  N-th reference conformer gas-phase opt+freq
   -  -  ``_HRef_sp_cN`` / ``_Ref_sp_cN``
      -  N-th reference conformer solvent single-point

For Gaussian and ORCA, table rows use ``<stem>_pka`` and ChemDraw fragments use ``<stem>_idx<N>_pka``. In the
``batch-analyze`` table, enter ``<stem>`` or ``<stem>_idx<N>`` as the ``basename``. With ``--pkb``, HA is BH⁺ and A⁻ is
B. With ``--sampling``, index 0 denotes the original geometry. Each gas-phase optimization and solvent single point has
a matching conformer index. The reference suffixes above apply to Gaussian. For ORCA, see ``ref_acid_opt.out`` and the
other reference examples in the ORCA pKa documentation.

.. _pka-pkb:

**************************
 pKb from pKa (``--pkb``)
**************************

There is no separate ``pkb`` command. Internally HA is always BH⁺ and A⁻ is always B. ``--pkb`` has two independent
uses:

**Submit** — the input file is the **free base** B. CHEMSMART protonates the resolved basic site, then runs the existing
pKa jobs. ``-c`` / ``-m`` remain the charge and multiplicity of the file passed in. After protonation, the HA (BH⁺)
charge is the input charge plus one; the conjugate-base (B) charge still defaults to the original ``-c``.

Proton-exchange submit still requires a reference acid (``-r``, ``-rpi``, ``-rc``, ``-rm``, …). The experimental value
is the **pKa** of HRef in that solvent. For amines, HRef should be a similar cationic acid. Direct-cycle submit (``-s
direct``) is still allowed; pKb conversion does not depend on how pKa was obtained.

**Analyze** — ``--pkb`` and/or ``--pks`` convert a computed pKa after the usual analysis step:

.. math::

   \mathrm{p}K_{\mathrm{b}} = \mathrm{p}K_{\mathrm{s}} - \mathrm{p}K_{\mathrm{a}}

This works on any completed HA / A⁻ outputs, including jobs that were not submitted with ``--pkb``.

**pKs**

``--pks`` is the solvent autoprotolysis constant. If ``--pkb`` is set and ``--pks`` is omitted, ``14.0`` is used. That
default is the conventional aqueous value (approximately :math:`\mathrm{p}K_{\mathrm{w}}` near 25 °C). It is **not**
valid for other solvents, which have different autoprotolysis constants. Supplying ``--pks`` without ``--pkb`` on
analysis also enables pKb reporting.

.. warning::

   Default pKs = 14.0 is for aqueous water only. When that default is applied and ``-si`` / ``--solvent-id`` is not
   water (or ``h2o``), CHEMSMART warns: pass ``--pks`` for a literature non-aqueous autoprotolysis constant.

.. code:: bash

   # Submit free base; default pKs = 14 (water)
   chemsmart run gaussian -p my_project -f pyridine.xyz -c 0 -m 1 pka \
       --pkb -pi 1 -r ref_acid.xyz -rpi 21 -rc 1 -rm 1

   # Non-aqueous: supply literature pKs (warning if default 14 is used)
   chemsmart run gaussian -p my_project -f pyridine.xyz -c 0 -m 1 -si acetonitrile pka \
       --pkb --pks 33.3 -r ref_acid.xyz -rpi 21 -rc 1 -rm 1

   # Analysis: print pKb from existing HA/A- outputs
   chemsmart run pka --pkb analyze \
       -ha acid1_pka_HA_opt.log -hr ref_acid_pka_HRef_opt.log -rp 6.75

   chemsmart run pka --pkb --pks 16.7 analyze \
       -ha acid1_pka_HA_opt.log -hr ref_acid_pka_HRef_opt.log -rp 6.75

.. _pka-file-naming-caution:

.. warning::

   **Output file names connect the calculation to the analysis.** ``pka analyze`` and ``pka batch-analyze`` find the
   companion outputs only by their names: from ``-ha acid1_pka_HA_opt.log`` they look for ``acid1_pka_A_opt.log``,
   ``acid1_pka_HA_sp_smd_water.log`` and ``acid1_pka_A_sp_smd_water.log`` in the same folder. A single point written
   without a solvent suffix (``acid1_pka_HA_sp.log``) is still found. Auto-discovery silently looks for the wrong files
   if you:

   -  rename or move output files after the calculation,
   -  give a ``-l`` / ``--label`` whose outputs no longer follow the ``<name>_pka_<species>`` pattern, or
   -  analyze outputs from another program or an older CHEMSMART version that named them differently.

   .. admonition:: Changed in version 3.6.5

      For several structures, the structure index comes before ``_pka`` (``acid_idx2_pka_HA_opt``). ``gaussian pka``
      jobs from a table end in ``_pka``. Outputs written by earlier versions that do not follow these names are not
      found by auto-discovery: pass them with the explicit file options.

   In those cases, pass every file explicitly (``-a``, ``-has``, ``-as``, ``-r``, ``-hrs``, ``-rs``), or list all paths
   in the ``batch-analyze`` table, and check the files CHEMSMART reports using before trusting the pKa.

.. _pka-hpc-batch-submission:

********************************************
 HPC Cluster Submission (``chemsmart sub``)
********************************************

On a cluster, use ``chemsmart sub`` instead of ``chemsmart run``. Array concurrency, ``-M`` / ``--max-tasks``,
``--test``, and scheduler support are documented in :ref:`cli-batch-array-submission` and
:doc:`configuration-server-settings`.

**Single molecule**

.. code:: bash

   chemsmart sub gaussian -p my_project -f acid.xyz -c 0 -m 1 pka -pi 10 -s direct submit

**Batch table or multi-fragment CDXML**

One array task per table row or ChemDraw fragment:

.. code:: bash

   chemsmart sub gaussian -p my_project -f pka_input.csv pka -s direct batch

   chemsmart sub gaussian -p my_project -f acids.cdxml -c 0 -m 1 pka -s direct batch

   chemsmart sub -s SLURM --run-in-parallel -M 4 gaussian -p my_project -f pka_input.csv pka -s direct batch

   chemsmart sub --test --print-command gaussian -p my_project -f pka_input.csv pka -s direct batch

Output file names match local runs (for example ``acid1_pka_HA_opt.log`` for Gaussian, or ``acid1_pka_HA_opt.out`` for
ORCA). See :ref:`pka-file-naming-caution` before renaming or moving them.

.. _pka-output-analysis:

*****************************************
 Output Analysis (``chemsmart run pka``)
*****************************************

All post-processing lives under ``chemsmart run pka``. No Gaussian or ORCA backend is invoked during analysis.

Each output must have terminated normally. A file that did not, or a gas-phase optimization that still has imaginary
frequencies, stops analysis with an error that names the species (``HA``, ``A-``, ``HRef``, or ``Ref-``) and the
conformer (``cN``, or the conformer position for a legacy file without ``_cN``). Imaginary-frequency checking stays
enabled for those gas-phase optimizations. Analysis warns when parsed thermochemistry temperatures differ among a
species' conformers. Solvent identity is not compared: Gaussian and ORCA outputs do not expose one shared solvent field.
Confirm that paired conformers used the same solvent model and solvent.

Thermochemistry extraction
==========================

For each output file, analysis:

#. Open the file and detect the program (Gaussian or ORCA).
#. Reads the gas-phase SCF energy and quasi-harmonic Gibbs free energy (for opt+freq outputs).
#. Reads the solvent-phase SCF energy (for single-point outputs).
#. Raises a clear error if a required quantity cannot be extracted.

Computing pKa from Output Files (``analyze``)
=============================================

If you have completed output files for a single acid, compute pKa with ``analyze``.

**Proton exchange (default)**

Only ``-ha`` and ``-hr`` are strictly required; the remaining six companion files are auto-discovered when they follow
the naming convention below. ``-rp`` / ``--reference-pka`` is required.

.. code:: bash

   chemsmart run pka analyze \
       -ha acid1_pka_HA_opt.log \
       -hr ref_acid_pka_HRef_opt.log \
       -rp 6.75 \
       -T 333.15 -c 1.0 -csg 100 -ch 100

Provide all eight files explicitly when auto-discovery is not appropriate:

.. code:: bash

   chemsmart run pka analyze \
       -ha acid1_pka_HA_opt.log \
       -a acid1_pka_A_opt.log \
       -hr ref_acid_pka_HRef_opt.log \
       -r ref_acid_pka_Ref_opt.log \
       -has acid1_pka_HA_sp.log \
       -as acid1_pka_A_sp.log \
       -hrs ref_acid_pka_HRef_sp.log \
       -rs ref_acid_pka_Ref_sp.log \
       -rp 6.75 \
       -T 298.15

**Direct dissociation**

Four output files are required (HA, A⁻, and their solvent single-points). Specify ``-s direct`` on the ``pka`` group
**before** the ``analyze`` subcommand. Omit ``-dG`` to use the computed aqueous :math:`G_{\text{soln}}(\text{H}^{+})`
default, or pass ``-dG`` to override:

.. code:: bash

   chemsmart run pka -s direct analyze \
       -ha acid1_pka_HA_opt.log \
       -T 298.15

Only ``-ha`` is strictly required; ``-a``, ``-has``, and ``-as`` are auto-discovered from the target-acid suffix
convention when omitted.

**pKb conversion**

``--pkb`` (and/or ``--pks``) reports :math:`\mathrm{p}K_{\mathrm{b}} = \mathrm{p}K_{\mathrm{s}} -
\mathrm{p}K_{\mathrm{a}}` from the same HA / A⁻ files. See :ref:`pka-pkb`.

.. code:: bash

   chemsmart run pka --pkb analyze \
       -ha acid1_pka_HA_opt.log \
       -hr ref_acid_pka_HRef_opt.log \
       -rp 6.75

   chemsmart run pka --pkb --pks 16.7 analyze \
       -ha acid1_pka_HA_opt.log \
       -hr ref_acid_pka_HRef_opt.log \
       -rp 6.75

File autodetection (``analyze``)
================================

When companion paths are omitted, CHEMSMART takes the basename of the HA or HRef gas-phase file by removing its species
suffix, then looks for that same basename with each companion suffix. ``acid1_idx2_pka_HA_opt.log`` has basename
``acid1_idx2_pka``.

**From the HA gas-phase file (``-ha``)**

-  ``<basename>_A_opt.<ext>`` — conjugate base gas-phase
-  ``<basename>_HA_sp.<ext>`` or ``<basename>_HA_sp_<solvent>.<ext>`` — HA solvent single-point
-  ``<basename>_A_sp.<ext>`` or ``<basename>_A_sp_<solvent>.<ext>`` — conjugate base solvent SP

If ``<basename>_pka_HA_opt_c*.<ext>`` (or ``.out``) files exist, auto-discovery uses that sorted ensemble and the
matching ``_A_opt_c*``, ``_HA_sp_c*``, and ``_A_sp_c*`` files instead of the single-file suffixes. Otherwise the
single-file suffixes above are used. Older ensembles starting at ``_c1`` remain readable. CHEMSMART does not infer an
original structure from unnumbered files in the same directory. For ``batch-analyze``, use the target basename and
specify each sampled reference path with its ``_c0`` suffix to include all numbered members of that series.

Gas-phase and solvent outputs for each species must form a matching pair: the same number of files, in conformer order
(``c0``, ``c1``, ``c2``, …, ``c10``). Analysis rejects unequal counts and names the species and both counts.

**From the HRef gas-phase file (``-hr``)**

-  ``<basename>_Ref_opt.<ext>`` — reference conjugate base
-  ``<basename>_HRef_sp.<ext>`` — reference acid solvent SP
-  ``<basename>_Ref_sp.<ext>`` — reference conjugate base solvent SP

ORCA's reference names (``ref_acid_opt.out``, ``ref_acid_cb_opt.out``, ``ref_acid_sp.out``, ``ref_acid_cb_sp.out``) are
also recognised, including one solvent suffix such as ``ref_acid_sp_smd_water.out``. An older optimization without
``_opt`` (``ref_acid.out``) is still found. ``acid1_idx2_pka_HA_opt.log`` is matched with ``acid1_idx2_pka_A_opt.log``,
not with a file that uses a different basename.

Alternative suffixes (``_HRef_opt``, ``_pka_cb``, etc.) are also recognised. The file extension (``.log`` or ``.out``)
is chosen from the detected program. Override any auto-discovered path with the corresponding flag.

If a required file is missing or cannot be parsed, analysis stops with a clear error (missing paths or missing
thermochemistry data).

Batch Processing of Output Files (``batch-analyze``)
====================================================

Parse a table of pre-computed output file paths to calculate pKa values in batch.

**Proton exchange (default)**

.. code:: bash

   chemsmart run pka -T 333.15 -c 1.0 -csg 100 -ch 100 batch-analyze \
       -o pka_output_table.csv \
       -O results.dat

**Direct dissociation**

Specify ``-s direct``. Omit ``-dG`` to use the computed aqueous default:

.. code:: bash

   chemsmart run pka -s direct batch-analyze \
       -o pka_output_table_direct.csv \
       -O results_direct.dat

**pKb conversion**

Add ``--pkb`` and optionally ``--pks`` on the ``pka`` group. The summary table gains ``pKb`` and ``pKs`` columns.

.. code:: bash

   chemsmart run pka --pkb batch-analyze -o pka_output_table.csv -O results.dat
   chemsmart run pka --pkb --pks 16.7 batch-analyze -o pka_output_table.csv

The formatted batch summary table is printed to stdout. When ``-O`` / ``--output-results`` is given, the same formatted
report is written to that file (not a wide CSV of input columns).

Output table format
-------------------

The output table (``-o`` / ``--output-table``) must contain at least a ``basename`` column. Other file paths may be
omitted and are auto-discovered from ``basename`` when blank.

**Required column**

-  ``basename``: Unique identifier for each acid. Used for file auto-discovery.

**Target-acid columns (both schemes)**

Accepted header aliases include ``ha_opt``, ``a_opt``, ``ha_solv``, ``a_solv``, etc. (see column list below).

When blank, CHEMSMART searches for ``<basename><suffix>.<ext>`` in the current working directory. Suffixes are tried in
order; both ``.log`` and ``.out`` are tested.

.. list-table::
   :header-rows: 1
   :widths: 20 50 30

   -  -  Column
      -  Description
      -  Auto-discovery suffixes (first match wins)

   -  -  ``ha_gas``
      -  HA gas-phase opt+freq output
      -  ``_pka_HA_opt_c*``, ``_pka_HA_opt``, ``_pka_HA``, ``_pka``

   -  -  ``a_gas``
      -  A⁻ gas-phase opt+freq output
      -  ``_pka_A_opt_c*``, ``_pka_A_opt``, ``_pka_A``, ``_pka_cb``

   -  -  ``ha_sp``
      -  HA solvent single-point output
      -  ``_pka_HA_sp_c*``, ``_pka_HA_sp``, ``_pka_sp``

   -  -  ``a_sp``
      -  A⁻ solvent single-point output
      -  ``_pka_A_sp_c*``, ``_pka_A_sp``, ``_pka_cb_sp``

**Reference-acid columns (proton exchange only)**

Ignored for direct dissociation. Blank reference columns inherit values from the previous row.

.. list-table::
   :header-rows: 1
   :widths: 20 80

   -  -  Column
      -  Description
   -  -  ``href_gas``
      -  HRef gas-phase opt+freq output (not auto-discovered from ``basename``; provide explicitly or inherit)
   -  -  ``ref_gas``
      -  Ref⁻ gas-phase opt+freq output
   -  -  ``href_sp``
      -  HRef solvent single-point output
   -  -  ``ref_sp``
      -  Ref⁻ solvent single-point output
   -  -  ``pka_ref``
      -  Experimental pKa of the reference acid

**Example** ``pka_output_table.csv``:

.. code:: text

   basename,ha_gas,a_gas,ha_sp,a_sp,href_gas,ref_gas,href_sp,ref_sp,pka_ref
   phenol,,,,,ref_acid_pka_HRef_opt.log,ref_acid_pka_Ref_opt.log,ref_acid_pka_HRef_sp.log,ref_acid_pka_Ref_sp.log,6.75
   benzoic_acid,,,,,,,,,6.75

``batch-analyze`` options
-------------------------

.. list-table::
   :header-rows: 1
   :widths: 15 15 70

   -  -  Short
      -  Long
      -  Description

   -  -  ``-o``
      -  ``--output-table``
      -  **Required.** Path to the output-file table.

   -  -  ``-O``
      -  ``--output-results``
      -  Optional path for the formatted results report. Stdout always receives the summary table.

   -  -  ``-p``
      -  ``--program``
      -  Require every populated output path to match ``gaussian`` or ``orca``. Default: ``auto`` (per-file detection;
         supports mixed tables).

Mixed Gaussian / ORCA tables
----------------------------

With ``-p auto`` (default), the program behind each output file is detected automatically. A batch table may contain
Gaussian ``.log`` targets and ORCA ``.out`` reference files in the same run. Use ``-p gaussian`` or ``-p orca`` only
when you want to **validate** that all populated paths belong to one backend.

*************************
 Analysis Scheme Options
*************************

These options apply to ``chemsmart run pka`` (``analyze`` and ``batch-analyze``). They are separate from submission
options on ``chemsmart run/sub gaussian ... pka`` and ``chemsmart run/sub orca ... pka``.

.. list-table::
   :header-rows: 1
   :widths: 15 15 70

   -  -  Short
      -  Long
      -  Description

   -  -  ``-s``
      -  ``--scheme``
      -  Thermodynamic cycle: ``direct`` or ``proton exchange``. Default: ``proton exchange``.

   -  -  ``-dG``

      -  ``--delta-g-proton``

      -  :math:`G_{\text{soln}}(\text{H}^{+})` override in kcal/mol for the direct cycle. If omitted, a T-dependent
         aqueous default is computed from Kelly, Cramer, and Truhlar :math:`\Delta G^{*}_{\text{solv}}(\text{H}^{+}) =
         -265.9` kcal/mol.

   -  -
      -  ``--pkb``
      -  Also print pKb = pKs − pKa. If ``--pks`` is omitted, 14.0 is used.

   -  -
      -  ``--pks``
      -  Solvent autoprotolysis constant. Supplying ``--pks`` also enables pKb reporting.

.. note::

   If ``-dG`` is omitted for the direct cycle, :math:`G_{\text{soln}}(\text{H}^{+})` is computed from Kelly, Cramer, and
   Truhlar :math:`\Delta G^{*}_{\text{solv}}(\text{H}^{+}) = -265.9` kcal/mol (aqueous water at the requested
   temperature). Pass ``-dG`` to override.

.. warning::

   Default pKs = 14.0 is for aqueous water only. When ``--pkb`` is used without ``--pks`` and the solvent is not water,
   CHEMSMART warns and you should pass a literature ``--pks``. See :ref:`pka-pkb`.

*********************
 Output File Options
*********************

Used by ``analyze`` (not ``batch-analyze``, which reads paths from the table).

**Gas-phase optimization + frequency files**

.. list-table::
   :header-rows: 1
   :widths: 15 15 70

   -  -  Short
      -  Long
      -  Description

   -  -  ``-ha``
      -  ``--ha``
      -  HA gas-phase opt+freq output.

   -  -  ``-a``
      -  ``--a``
      -  A⁻ gas-phase opt+freq output.

   -  -  ``-hr``
      -  ``--href``
      -  HRef gas-phase opt+freq output.

   -  -  ``-r``
      -  ``--ref``
      -  Ref⁻ gas-phase opt+freq output.

**Solvent single-point files**

.. list-table::
   :header-rows: 1
   :widths: 15 15 70

   -  -  Short
      -  Long
      -  Description

   -  -  ``-has``
      -  ``--ha-solv``
      -  HA solvent single-point output.

   -  -  ``-as``
      -  ``--a-solv``
      -  A⁻ solvent single-point output.

   -  -  ``-hrs``
      -  ``--href-solv``
      -  HRef solvent single-point output.

   -  -  ``-rs``
      -  ``--ref-solv``
      -  Ref⁻ solvent single-point output.

*************************
 Thermochemistry Options
*************************

Shared by ``analyze`` and ``batch-analyze``.

.. list-table::
   :header-rows: 1
   :widths: 15 15 70

   -  -  Short
      -  Long
      -  Description

   -  -  ``-T``
      -  ``--temperature``
      -  Temperature in Kelvin. Default: ``298.15`` K.

   -  -  ``-c``
      -  ``--concentration``
      -  Concentration in mol/L. Default: ``1.0`` mol/L.

   -  -  ``-P``
      -  ``--pressure``
      -  Pressure in atm. Default: ``1.0`` atm.

   -  -  ``-csg``
      -  ``--cutoff-entropy-grimme``
      -  Cutoff frequency (cm⁻¹) for entropy using Grimme's quasi-RRHO. Default: ``100.0``.

   -  -  ``-cst``
      -  ``--cutoff-entropy-truhlar``
      -  Cutoff frequency (cm⁻¹) for entropy using Truhlar's quasi-RRHO. Mutually exclusive with ``-csg``.

   -  -  ``-ch``
      -  ``--cutoff-enthalpy``
      -  Cutoff frequency (cm⁻¹) for enthalpy using Head-Gordon's method. Default: ``100.0``.

   -  -  ``-rp``
      -  ``--reference-pka``
      -  Experimental pKa of HRef. Required for proton exchange analysis.

Output Format
=============

When computing pKa from output files, CHEMSMART prints a detailed summary. The format depends on the analysis scheme.

**Proton exchange**

.. code:: text

   ==============================================================================
   pKa Calculation - Dual-level Proton Exchange Scheme
   ==============================================================================
   Reaction: HA + Ref- -> A- + HRef
   Temperature: 373.15 K

   Method:
     G_corr = qh-G(T) - E_gas  (from gas-phase freq calculation)
     G_soln = E_solv + G_corr  (solution free energy)
     DG_soln = [G(A-)_soln + G(HRef)_soln] - [G(HA)_soln + G(Ref-)_soln]
     pKa = pKa_ref + DG_soln / (RT * ln10)
   ------------------------------------------------------------------------------

   Gas-Phase Electronic Energies (E_gas, au):
     HA:    -345.7419436500
     A-:    -344.9153986020
     HRef:  -365.8436493070
     Ref-:  -365.4561783660

   Thermal Corrections (G_corr = qh-G - E_gas, au):
     HA:    0.0931931305
     A-:    0.0758935969
     HRef:  0.1404528844
     Ref-:  0.1267467582

   Solvent Single-Point Energies (E_solv, au):
     HA:    -346.4882221850
     A-:    -345.8989956310
     HRef:  -366.5974351550
     Ref-:  -366.1368369100

   Solution Free Energies (G_soln = E_solv + G_corr, au):
     HA:    -346.3950290545
     A-:    -345.8231020341
     HRef:  -366.4569822706
     Ref-:  -366.0100901518
   ------------------------------------------------------------------------------

   pKa Calculation:
     DG_soln = 0.1250349015 au
             = 78.4606 kcal/mol
     pKa(HRef)_ref = 6.75

     *** Computed pKa(HA) = 52.70 ***
   ==============================================================================

When ``--pkb`` or ``--pks`` is set, the summary adds pKs and pKb lines:

.. code:: text

   pKs = 14.00 (default aqueous)

   *** Computed pKa(HA) = 52.70 ***
   *** Computed pKb(B)  = -38.70 ***

With an explicit ``--pks``, the source reads ``(user-supplied)`` instead of ``(default aqueous)``.

When a species has more than one conformer, the solution-free-energy lines read ``HA (2 conformers, G_eff):`` and the
method block notes :math:`G_{\text{eff}} = -RT \ln \sum \exp(-G_i/RT)`.

**Direct dissociation**

.. code:: text

   ==============================================================================
   pKa Calculation - Direct Dissociation Scheme
   ==============================================================================
   Reaction: HA -> A- + H+
   Temperature: 298.15 K

   Method:
     G_corr = qh-G(T) - E_gas  (from gas-phase freq calculation)
     G_soln = E_solv + G_corr  (solution free energy)
     DG_diss = G_soln(A-) + G_soln(H+) - G_soln(HA)
     pKa = DG_diss / (2.303 * R * T)
   ------------------------------------------------------------------------------

   Gas-Phase Electronic Energies (E_gas, au):
     HA:  -345.7419436500
     A-:  -344.9153986020

   Thermal Corrections (G_corr = qh-G - E_gas, au):
     HA:  0.0931931305
     A-:  0.0758935969

   Solvent Single-Point Energies (E_solv, au):
     HA:  -346.4882221850
     A-:  -345.8989956310

   Solution Free Energies (G_soln = E_solv + G_corr, au):
     HA:  -346.3950290545
     A-:  -345.8231020341
   ------------------------------------------------------------------------------

   pKa Calculation:
     G_soln(H+) = -270.2811 kcal/mol
                  (computed aqueous default for water at 298.15 K)
     DG_diss = 0.1412066215 au
             = 88.6085 kcal/mol

     *** Computed pKa(HA) = 64.95 ***
   ==============================================================================

**Batch analyze output**

``batch-analyze`` prints a compact table whose ΔG column header matches the scheme. The same formatted report is written
to ``-O`` when provided.

**Typical table** (single-acid basenames):

.. code:: text

   ==============================================================================
   Batch pKa Results (Dual-level Proton Exchange)
   ==============================================================================
   Temperature: 298.15 K
   Pressure: 1.0 atm
   basename                              pKa   ΔG_soln (kcal/mol)
   ------------------------------------------------------------------------------
   phenol                               10.12             13.4567
   benzoic_acid                          4.20              5.7890
   ==============================================================================

**Multi-fragment CDXML workflow** — after ``chemsmart sub ... -f pka_scale.cdxml pka batch`` and ``chemsmart run pka
batch-analyze``, use the fragment basename (``<stem>_idx<N>``, for example ``pka_scale_idx1``). Example (values from a
test reference acid; not physically meaningful):

.. code:: text

   ==============================================================================
   Batch pKa Results (Dual-level Proton Exchange)
   ==============================================================================
   Temperature: 278.15 K
   Pressure: 1.0 atm
   basename                              pKa   ΔG_soln (kcal/mol)
   ------------------------------------------------------------------------------
   pka_scale_idx1                       -8.17            -23.8913
   pka_scale_idx4                       -1.24            -15.0654
   pka_scale_idx3                        9.22             -1.7521
   pka_scale_idx5                       -2.68            -16.8958
   ==============================================================================

For direct dissociation, the header reads ``Batch pKa Results (Direct Dissociation)`` and the column is labeled
``ΔG_diss (kcal/mol)``. With ``--pkb`` or ``--pks``, the table also includes ``pKb`` and ``pKs`` columns.

References
==========

#. Kelly, C. P.; Cramer, C. J.; Truhlar, D. G. (2006). *J. Phys. Chem. B*, 110, 16066. (Absolute proton solvation
   energy)
#. Grimme, S. (2012). *Chem. Eur. J.*, 18, 9955. (Quasi-RRHO method)
#. Marenich, A. V.; Cramer, C. J.; Truhlar, D. G. (2009). *J. Phys. Chem. B*, 113, 6378. (SMD solvation model)

See Also
========

-  :doc:`thermochemistry-analysis`
