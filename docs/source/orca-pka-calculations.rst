.. _orca-pka-calculations:

#######################
 ORCA pKa Calculations
#######################

This page covers **ORCA pKa job submission**. The command structure mirrors Gaussian pKa for a consistent experience.

.. note::

   Output-file analysis is backend-independent. After calculations finish, use ``chemsmart run pka analyze`` or
   ``chemsmart run pka batch-analyze``. See :ref:`pka-calculations` for the full analysis workflow, table formats, and
   thermochemistry options.

.. contents:: Table of Contents
   :local:
   :depth: 2

*************
 Quick Start
*************

**Proton exchange (default)**

Unless ``-s direct`` is given, CHEMSMART uses the **proton exchange** scheme and expects a reference acid.

.. code:: bash

   chemsmart run orca -p my_project -f acid.xyz -c 0 -m 1 pka \
       -pi 10 \
       -r ref_acid.xyz \
       -rpi 21 \
       -rc 1 \
       -rm 1

Where:

-  ``-p my_project``: ORCA project settings
-  ``-f acid.xyz``: Input geometry
-  ``-c 0 -m 1``: Charge and multiplicity of HA. With ``--pkb``, these are the charge and multiplicity of the **free
   base** B; HA (BH⁺) charge becomes ``-c + 1``.
-  ``-pi 10``: 1-based proton index. Optional when ChemDraw colour or a unique SMARTS match identifies the site (see
   :ref:`pka-site-resolution`). With ``--pkb``, ``-pi`` is the heavy atom to protonate.
-  ``-r`` / ``-rpi`` / ``-rc`` / ``-rm``: Reference acid HRef. Proton exchange still requires the experimental **pKa**
   of HRef (for amines, use a similar cationic acid).

This runs gas-phase opt+freq and CPCM/water solvent single-points for HA, A⁻, HRef, and Ref⁻.

**CREST sampling (optional)**

Sampling is off by default. Pass ``--sampling`` on the ``pka`` group. ``-N`` / ``--num-conformers`` (default ``1``) must
appear **after** ``pka``; it is distinct from ``chemsmart run/sub -n/--num-cores``. ``N = 1`` uses ``crest_best.xyz``
and ``N > 1`` takes up to N frames from ``crest_conformers.xyz``. The original geometry of each species is an additional
starting structure. Each receives one gas-phase opt+freq job and one matching solvent single-point:

.. code:: text

   Original geometry (_c0) and up to N CREST geometries (_c1 through _cN)
       -> up to N + 1 gas-phase optimization/frequency calculations
       -> up to N + 1 solvent single-point calculations
       -> one solution free energy per optimized structure
       -> one representative per distinct optimized minimum
       -> one ensemble effective free energy

Each requested CREST search must terminate normally and yield usable coordinates before DFT starts. If fewer than N
conformers are available, CHEMSMART uses the available set. Gas and solvent outputs must form matching pairs. See
:ref:`pka-crest-sampling`.

.. code:: bash

   chemsmart run orca -p my_project -f acid.xyz -c 0 -m 1 pka \
       --sampling -N 3 -pi 10 -s direct

**Direct cycle**

.. code:: bash

   chemsmart run orca -p my_project -f acid.xyz -c 0 -m 1 pka \
       -pi 10 \
       -s direct

**pKb (free base → BH⁺)**

Pass the free base and ``--pkb``. Site resolution follows ``-pi``, then ChemDraw colour, then SMARTS
(:ref:`pka-site-resolution`). Omit ``--pks`` only in water (default 14.0); otherwise pass a literature value
(:ref:`pka-pkb`).

.. code:: bash

   chemsmart run orca -p my_project -f pyridine.xyz -c 0 -m 1 pka \
       --pkb \
       -r ref_acid.xyz -rpi 21 -rc 1 -rm 1

   chemsmart run orca -p my_project -f pyridine.xyz -c 0 -m 1 -si acetonitrile pka \
       --pkb --pks 33.3 \
       -r ref_acid.xyz -rpi 21 -rc 1 -rm 1

**ChemDraw CDXML / CDX input**

ChemDraw ``.cdxml`` and ``.cdx`` files are supported. For pKa, colour the acidic proton in ChemDraw. For ``--pkb``,
colour the **basic heavy atom** (not a hydrogen). CHEMSMART detects a uniquely coloured site automatically, so ``-pi``
can be omitted for single-fragment inputs. Uncoloured CDXML falls through to SMARTS.

.. code:: bash

   chemsmart run orca -p my_project -f phenol.cdxml -c 0 -m 1 pka \
       -r ref_acid.xyz -rpi 21 -rc 1 -rm 1

   chemsmart run orca -p my_project -f phenol.cdxml -c 0 -m 1 pka \
       -r ref_acid.cdxml -rc 1 -rm 1

   chemsmart run orca -p my_project -f pyridine.cdxml -c 0 -m 1 pka \
       --pkb -r ref_acid.xyz -rpi 21 -rc 1 -rm 1

See :ref:`pka-calculations` for site precedence, multi-molecule CDXML workflows, and colour-code options. Pass
``--preview`` to print that interpretation and stop before any job is created. See :ref:`pka-chemdraw-preview`.

************************
 Job Output File Naming
************************

ORCA batch submission appends ``_pka`` to the input stem when forming the job label. For input ``acid1.xyz`` the label
is ``acid1_pka`` and typical outputs are:

.. code:: text

   acid1_pka_HA_opt.out
   acid1_pka_A_opt.out
   acid1_pka_HA_sp_smd_water.out
   acid1_pka_A_sp_smd_water.out

With ``--sampling -N 1``, the original HA geometry gives ``acid1_pka_HA_opt_c0.out`` and ``acid1_pka_HA_sp_c0.out``. The
best CREST geometry gives ``acid1_pka_HA_opt_c1.out`` and ``acid1_pka_HA_sp_c1.out``. The same numbering applies to A⁻,
HRef, and Ref⁻. Only distinct optimized minima contribute to the Boltzmann sum.

These names align with the ``batch-analyze`` autodiscovery convention ``<basename>_pka_*`` when ``basename`` is
``acid1``.

For proton exchange, the reference outputs are named from the reference file, e.g. for ``-r ref_acid.xyz``:

.. code:: text

   ref_acid_opt.out               # HRef gas-phase
   ref_acid_cb_opt.out            # Ref- gas-phase
   ref_acid_sp_smd_water.out      # HRef solvent SP (SMD water)
   ref_acid_cb_sp_smd_water.out   # Ref- solvent SP (SMD water)

For sampled references the original pairs are ``ref_acid_c0.out`` and ``ref_acid_sp_c0.out`` for HRef, and
``ref_acid_cb_c0.out`` and ``ref_acid_cb_sp_c0.out`` for Ref⁻. CREST frames start at ``_c1``.

With several structures selected by ``-i``, the structure index comes before ``_pka``: ``acid1_idx2_pka_HA_opt.out``.
``pka analyze`` takes the basename ``acid1_idx2_pka`` and looks for ``acid1_idx2_pka_A_opt.out`` and the other species
suffixes.

.. warning::

   ``pka analyze`` finds the companion outputs by these names. Renaming or moving the files breaks auto-discovery; see
   :ref:`pka-file-naming-caution`.

************************************
 Batch Processing with Input Tables
************************************

``pka batch`` requires at least two table rows (or a multi-molecule CDXML file); use ``pka submit`` for a single
molecule.

Proton exchange (default — reference acid required):

.. code:: bash

   chemsmart run orca -p my_project -f pka_input_table.csv pka \
       -r ref_acid.xyz -rpi 5 -rc 0 -rm 1 batch

Direct cycle:

.. code:: bash

   chemsmart run orca -p my_project -f pka_input_table.csv pka -s direct batch

.. note::

   When ``-f`` is a submission table, the parent ``orca`` command does not require ``-c`` / ``-m``.

.. note::

   For proton exchange with multiple batch rows, only the first row uses the reference acid; subsequent rows switch to
   the direct cycle (same behaviour as Gaussian batch).

   Locally (``chemsmart run``), batch rows run one after another. On a cluster, use ``chemsmart sub`` so each row or
   fragment can run as its own array task. See :ref:`cli-batch-array-submission` and :ref:`pka-hpc-batch-submission`.

Table Format
============

Required columns: ``filepath``, ``proton_index``, ``charge``, ``multiplicity``. See :ref:`gaussian-pka-calculations` for
CSV examples. Leave ``proton_index`` blank to use ChemDraw colour or a unique SMARTS match (:ref:`pka-site-resolution`).
With ``--pkb``, ``proton_index`` is the basic-atom index.

ChemDraw CDXML / CDX batch input
================================

Pass a multi-molecule CDXML file directly as ``-f`` with ``pka batch``. Each ChemDraw fragment becomes one pKa job with
per-fragment coloured-proton detection. Labels are ``<basename>_idx<N>_pka`` (outputs such as
``acids_idx1_pka_HA_opt.out``), the same index as ``-i``.

.. code:: bash

   chemsmart run orca -p my_project -f acids.cdxml -c 0 -m 1 pka \
       -r ref_acid.xyz -rpi 21 -rc 1 -rm 1 batch

   chemsmart run orca -p my_project -f acids.cdxml -c 0 -m 1 pka -s direct batch

For cluster submission of multi-fragment CDXML, see :ref:`cli-batch-array-submission` and
:ref:`pka-hpc-batch-submission`.

******************************************
 Computing pKa from Existing Output Files
******************************************

.. code:: bash

   chemsmart run pka analyze \
       -ha acid1_pka_HA_opt.out \
       -hr ref_acid_opt.out \
       -rp 6.75 \
       -T 298.15

ORCA ``.out`` and Gaussian ``.log`` files can be combined in ``batch-analyze``. See :ref:`pka-calculations`.

************
 Parameters
************

ORCA pKa options mirror Gaussian submission options. The main default difference is the solvent model (**CPCM** instead
of **SMD**).

.. list-table::
   :header-rows: 1
   :widths: 15 15 70

   -  -  Short
      -  Long
      -  Description

   -  -  ``-pi``
      -  ``--proton-index``
      -  Optional when ChemDraw colour or a unique SMARTS match identifies the site. pKa: hydrogen to remove. ``--pkb``:
         heavy atom to protonate. See :ref:`pka-site-resolution`.

   -  -  ``-cc``
      -  ``--color-code``
      -  CDXML colour-table index for the target site (acidic proton, or basic atom with ``--pkb``).

   -  -
      -  ``--pkb``
      -  Submit: protonate the input free base (B → BH⁺), then run pKa jobs. Analysis: also print pKb = pKs − pKa.

   -  -
      -  ``--pks``
      -  Solvent autoprotolysis constant. If ``--pkb`` is set and ``--pks`` is omitted, 14.0 is used (water only).

   -  -  ``-s``
      -  ``--scheme``
      -  ``direct`` or ``proton exchange`` (default).

   -  -
      -  ``--sampling`` / ``--no-sampling``
      -  Run CREST on HA, A⁻, and any reference acid before DFT. Default: off. See :ref:`pka-crest-sampling`.

   -  -  ``-N``

      -  ``--num-conformers``

      -  Number of lowest-energy CREST conformers per sampled species (default ``1``). Must appear after ``pka``.
         Distinct from ``-n`` / ``--num-cores``. Each conformer receives a gas-phase opt+freq job and a matching solvent
         single-point. The original geometry is additional to N. Values greater than 1 require ``--sampling``.

   -  -
      -  ``--preview``
      -  Print a preflight table for the input structure and stop before creating or submitting jobs. See
         :ref:`pka-chemdraw-preview`.

   -  -
      -  ``--conjugate-base-charge``
      -  Charge of A⁻. Defaults to ``charge - 1``.

   -  -
      -  ``--conjugate-base-multiplicity``
      -  Multiplicity of A⁻.

   -  -  ``-sm``
      -  ``--solvent-model``
      -  Solvation model for solvent SP. Default: ``CPCM``.

   -  -  ``-si``
      -  ``--solvent-id``
      -  Solvent identifier. Default: ``water``.

   -  -  ``-r``
      -  ``--reference``
      -  Reference acid geometry (proton exchange).

   -  -  ``-rpi``
      -  ``--reference-proton-index``
      -  Proton index on HRef.

   -  -  ``-rcc``
      -  ``--reference-color-code``
      -  CDXML colour index for the reference proton.

   -  -  ``-rc`` / ``-rm``
      -  ``--reference-charge`` / ``--reference-multiplicity``
      -  Required with ``-r`` for proton exchange batch/submit.

   -  -
      -  ``--reference-conjugate-base-charge``
      -  Charge of Ref⁻.

   -  -
      -  ``--reference-conjugate-base-multiplicity``
      -  Multiplicity of Ref⁻.

   -  -  ``-rp``
      -  ``--reference-pka``
      -  Experimental pKa of HRef (required for ``chemsmart run pka analyze`` only).

   -  -  ``-T``
      -  ``--temperature``
      -  Default: ``298.15`` K.

   -  -  ``-c``
      -  ``--concentration``
      -  Default: ``1.0`` mol/L.

   -  -  ``-P``
      -  ``--pressure``
      -  Default: ``1.0`` atm.

   -  -  ``-csg`` / ``-cst`` / ``-ch``
      -  ``--cutoff-entropy-grimme``, etc.
      -  Entropy and enthalpy cutoffs (cm⁻¹). See :ref:`pka-calculations`.

   -  -  ``-dG``

      -  ``--delta-g-proton``

      -  :math:`G_{\text{soln}}(\text{H}^{+})` override in kcal/mol for the direct cycle. If omitted, a T-dependent
         aqueous default is computed from Kelly, Cramer, and Truhlar :math:`\Delta G^{*}_{\text{solv}}(\text{H}^{+}) =
         -265.9` kcal/mol.

.. warning::

   Default pKs = 14.0 is for aqueous water only. When ``--pkb`` is used without ``--pks`` and ``-si`` is not water (or
   ``h2o``), CHEMSMART warns: pass a literature ``--pks``. See :ref:`pka-pkb`.

**********
 Examples
**********

Example 1: Direct Cycle Submission
==================================

.. code:: bash

   chemsmart run orca -p orca_m062x -f phenol.xyz -c 0 -m 1 pka \
       -pi 13 \
       -s direct \
       -T 298.15

Example 2: Proton Exchange Submission
=====================================

.. code:: bash

   chemsmart run orca -p orca_m062x -f benzoic_acid.xyz -c 0 -m 1 pka \
       -pi 15 \
       -r acetic_acid.xyz \
       -rpi 10 \
       -rc 0 \
       -rm 1 \
       -T 310.15 \
       -sm CPCM \
       -si water

Example 3: Batch Submission from CSV
====================================

.. code:: bash

   chemsmart run orca -p orca_m062x -f pka_scale.csv pka \
       -r ref_acid.xyz \
       -rpi 21 \
       -rc 1 \
       -rm 1 \
       batch

Example 4: Analyze Completed ORCA Outputs
=========================================

.. code:: bash

   chemsmart run pka analyze \
       -ha phenol_pka_HA_opt.out \
       -hr ref_acid_opt.out \
       -rp 6.75 \
       -T 298.15 -c 1.0 -csg 100 -ch 100

Example 5: Mixed Gaussian/ORCA Batch Analysis
=============================================

.. code:: bash

   chemsmart run pka batch-analyze -o pka_output.csv

With ``-p auto`` (default), ORCA target ``.out`` files and Gaussian reference ``.log`` files in the same table are
supported. See :ref:`pka-calculations`.

Example 6: pKb Submit and Analyze
=================================

.. code:: bash

   chemsmart run orca -p orca_m062x -f pyridine.xyz -c 0 -m 1 pka \
       --pkb \
       -r acetic_acid.xyz -rpi 10 -rc 0 -rm 1

   chemsmart run pka --pkb analyze \
       -ha pyridine_pka_HA_opt.out \
       -hr ref_acid_pka_HRef_opt.out \
       -rp 6.75

   chemsmart run pka --pkb --pks 16.7 analyze \
       -ha pyridine_pka_HA_opt.out \
       -hr ref_acid_pka_HRef_opt.out \
       -rp 6.75

Example 7: CREST Sampling
=========================

.. code:: bash

   chemsmart run orca -p orca_m062x -f phenol.xyz -c 0 -m 1 pka \
       --sampling -N 3 \
       -pi 13 \
       -s direct

``-N`` follows ``pka``. Analysis of multi-conformer ``_c*`` outputs uses Boltzmann :math:`G_{\text{eff}}` when matching
gas and solvent files are present. See :ref:`pka-crest-sampling`.

**********
 See Also
**********

-  :ref:`pka-calculations`
-  :ref:`gaussian-pka-calculations`
-  :doc:`thermochemistry-analysis`
