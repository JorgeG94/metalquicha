.. _validation:

===========================
Physics Validation Testing
===========================

(this file was partially generated with an LLM but carefully checked by me, Jorge)

This document describes the physics validation test suite for metalquicha, which ensures that code changes don't introduce numerical regressions.

.. contents::
   :local:
   :depth: 2

Overview
========

The validation suite runs quantum chemistry calculations and compares the computed total energies against reference values. All tests must pass before merging code changes.

**Key features**:

- Automated testing of fragmented and unfragmented calculations
- Energy comparison with configurable tolerance (default: 1.0e-6 Hartree)
- Support for multi-molecule calculations (conformers, isomers)
- CI/CD integration ready
- Detailed logging for debugging failures

Directory Structure
===================

.. code-block:: text

   validation/
   └── inputs/
       ├── *.json          # Input JSON files (geometry, fragments, parameters)

   validation_tests.json   # Test manifest with expected energies
   run_validation.py       # Validation test runner script
   validation_logs/        # Generated: stdout/stderr from each calculation

Output Files
------------

The validation script generates:

- ``output_*.json`` - Calculation results for each test
- ``validation_logs/*.log`` - Stdout/stderr from each calculation (for debugging)

Workflow
========

Adding a New Test
-----------------

1. Create Input File
^^^^^^^^^^^^^^^^^^^^

Input decks live under ``validation/inputs/`` in a tree by hardware, engine and
method, so that listing a directory answers "what is covered" rather than
scrolling past two hundred files::

   validation/inputs/
   |-- sample_inputs/          geometries, shared by every backend
   |-- cpu/mqc/rhf/            the cenzontle CPU backend, one directory per method
   |   |-- df-hf/  uhf/  mp2/  ri-mp2/  ccsd/  ccsd-t/  ri-ccsd/  ...
   |-- cpu/tblite/gfn1/        the semi-empirical backend
   |-- gpu/cuest/dft/          the cuEST GPU backend
   `-- gpu/terco/              the terco GPU backend
       |-- ri-ccsd-t/  tddft/  polarizability/  ...

The geometries deliberately stay at the top, shared: a deck three levels down
reaches one with ``../../../sample_inputs/``. Paths inside a deck are resolved
relative to that deck, so nothing here is absolute and the whole tree can be
moved or copied.

Decks for the CPU suite are **generated**, so a new one goes in
``tools/cpu_validation/gen_cpu_validation.py`` rather than here -- a deck added
by hand under ``cpu/mqc/`` is deleted by the next regeneration. Add a deck by hand only for a backend the generator does not
cover:

.. code-block:: bash

   cat > validation/inputs/cpu/tblite/gfn1/my_test.json << EOF
   {
     "schema": {"name": "mqc-frag", "version": "1.0"},
     "molecules": [{
       "xyz": "../../../sample_inputs/my_molecule.xyz",
       "molecular_charge": 0,
       "molecular_multiplicity": 1
     }],
     "model": {"method": "XTB-GFN1"},
     "driver": "Energy"
   }
   EOF

2. Generate Reference Energy
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Run the calculation to get the reference energy:

.. code-block:: bash

   # Run calculation
   ./build/mqc validation/inputs/cpu/tblite/gfn1/my_test.json

   # Extract energy from output JSON
   cat output_my_test.json | grep '"total_energy"' | head -1

3. Update Test Manifest
^^^^^^^^^^^^^^^^^^^^^^^^

Edit ``validation_tests.json`` to add your test with expected energy:

.. code-block:: json

   {
     "description": "Physics validation tests for metalquicha",
     "tolerance": 1.0e-6,
     "tests": [
       {
         "name": "My test case",
         "input": "inputs/cpu/tblite/gfn1/my_test.json",
         "expected_energy": -123.456789,
         "type": "unfragmented"
       }
     ]
   }

**Test types**:

- ``unfragmented``: Single molecule, no fragmentation
- ``fragmented``: Many-body expansion calculation
- ``multi_molecule``: Multiple independent molecules (conformers, isomers)

**Optional per-case keys**:

- ``tolerance``: overrides the suite default for this case alone, for a reference
  with a known approximation in it
- ``requires``: the name of an optional backend the case needs, as ``mqc --version``
  spells it in its ``features:`` line. A build without it **skips** the case rather
  than failing it -- optional backends are off by default, so without this a default
  build would fail every gated case and bury the real failures. ``"requires":
  "dlfind"`` is what the geometry optimization cases use
- ``expected_distances`` and ``distance_tolerance``: check the optimized structure,
  not only its energy. See below

**Checking a structure**

An optimization case is checked on its geometry as well as its energy, because a run
that stopped somewhere else on the surface can still land inside the energy
tolerance -- floppy clusters have minima separated by microhartrees -- while the
structure is plainly not the reference one.

The comparison is on the **sorted list of every interatomic distance**, in Angstrom.
Raw coordinates are not comparable between runs: nothing fixes the molecule's
position or orientation, so two identical structures differ by a rigid motion and an
elementwise comparison fails on a correct answer. Sorted distances are unchanged by
translation and rotation, and still catch what matters -- a broken bond, a
dissociated fragment, the wrong isomer.

.. code-block:: json

   {
     "name": "Optimize water dimer MBE(2) GFN2 (DL-FIND)",
     "input": "inputs/cpu/tblite/gfn2/w2_dimer_optimize.json",
     "expected_energy": -10.149006723,
     "type": "fragmented",
     "requires": "dlfind",
     "expected_distances": [0.958281, 0.960065, "..."],
     "distance_tolerance": 0.02
   }

The case also fails if the optimization did not converge. Add
``"expect_converged": false`` for a case that is meant not to.

4. Run Validation
^^^^^^^^^^^^^^^^^

.. code-block:: bash

   # Run all tests
   python3 run_validation.py

   # Verbose output
   python3 run_validation.py -v


   # Use custom executable
   python3 run_validation.py --exe ./my_build/mqc

Running the Validation Suite
=============================

Basic Usage
-----------

.. code-block:: bash

   # Run all validation tests
   python3 run_validation.py

Output:

.. code-block:: text

   ============================
   Metalquicha Validation Suite
   ============================

   ✓ Converted validation/inputs/cpu/tblite/gfn1/h3o.json
   ✓ Converted validation/inputs/cpu/tblite/gfn1/prism.json
   ...

   Running 10 validation tests...

   [ 1/10] Unfragmented glycine tripeptide ... ✓ PASSED
   [ 2/10] Charged cluster MBE ............... ✓ PASSED
   [ 3/10] Glycine 10-mer MBE ................ ✓ PASSED
   ...

   ============================
   Summary: 10/10 tests passed
   ============================

Advanced Options
----------------

.. code-block:: bash

   # Verbose mode (shows all output)
   python3 run_validation.py -v



   # Use custom executable
   python3 run_validation.py --exe /path/to/mqc

   # Specify custom test manifest
   python3 run_validation.py --tests my_tests.json

Test Types
==========

Unfragmented Tests
------------------

Single molecule calculations without fragmentation.

**Example**: ``validation/inputs/cpu/tblite/gfn1/h3o.json``

.. code-block:: json

   {
     "name": "Hydronium ion unfragmented",
     "input": "inputs/cpu/tblite/gfn1/h3o.json",
     "expected_energy": -5.773131213617977,
     "type": "unfragmented"
   }

**JSON output structure**:

.. code-block:: json

   {
     "h3o": {
       "total_energy": -5.773131213617977
     }
   }

Fragmented Tests (MBE/GMBE)
---------------------------

Many-body expansion calculations with fragment-based energies.

**Example**: ``validation/inputs/cpu/tblite/gfn1/prism.json`` (MBE(2) on water prism)

.. code-block:: json

   {
     "name": "Water prism MBE",
     "input": "inputs/cpu/tblite/gfn1/prism.json",
     "expected_energy": -34.6736678571,
     "type": "fragmented"
   }

**JSON output structure** (abbreviated):

.. code-block:: text

   {
     "prism": {
       "total_energy": -34.6736678571,
       "levels": [
         {
           "level": 1,
           "n_fragments": 6,
           "energies": [...]
         },
         {
           "level": 2,
           "n_fragments": 15,
           "energies": [...]
         }
       ]
     }
   }

Multi-Molecule Tests
--------------------

Multiple independent molecules (conformers, isomers) in one input.

**Example**: ``validation/inputs/cpu/tblite/gfn1/multi_frag.json``

.. code-block:: json

   {
     "name": "Multi-fragment calculation",
     "input": "inputs/cpu/tblite/gfn1/multi_frag.json",
     "expected_energies": {
       "molecule_1": -34.6736678571,
       "molecule_2": -34.6736678571
     },
     "type": "multi_molecule"
   }

**JSON output structure**:

.. code-block:: json

   {
     "multi_frag": {
       "molecule_1": {
         "total_energy": -34.6736678571
       },
       "molecule_2": {
         "total_energy": -34.6736678571
       }
     }
   }

Energy Extraction
=================

The validation script extracts the top-level ``total_energy`` field for each calculation type.

Unfragmented Calculations
--------------------------

.. code-block:: json

   {
     "basename": {
       "total_energy": -123.456789
     }
   }

Extracted value: ``-123.456789``

Fragmented Calculations (MBE/GMBE)
-----------------------------------

.. code-block:: text

   {
     "basename": {
       "total_energy": -123.456789,
       "levels": [...]
     }
   }

Extracted value: ``-123.456789`` (intermediate level energies are not validated)

Multi-Molecule Calculations
----------------------------

.. code-block:: json

   {
     "basename": {
       "molecule_1": {"total_energy": -123.45},
       "molecule_2": {"total_energy": -124.56}
     }
   }

Extracted values: ``molecule_1: -123.45``, ``molecule_2: -124.56``

Tolerance Configuration
=======================

Default energy tolerance is ``1.0e-6`` Hartree, configurable in ``validation_tests.json``:

.. code-block:: text

   {
     "description": "Physics validation tests for metalquicha",
     "tolerance": 1.0e-6,
     "tests": [...]
   }

The test passes if:

.. code-block:: python

   abs(computed_energy - expected_energy) < tolerance

Validation Test Examples
=========================

The validation suite includes several representative test cases:

GMBE(1) Test (Overlapping Fragments)
-------------------------------------

**Test**: ``overlapping_gly3.json``

- **System**: Glycine tripeptide with overlapping fragments
- **Method**: GMBE(1) with inclusion-exclusion principle
- **Expected energy**: -47.0192718920 Ha
- **Purpose**: Validates PIE coefficient enumeration and overlapping fragment logic

GMBE(3) Test (Higher-Order)
----------------------------

**Test**: ``nlevel_3_ov_decane.json``

- **System**: Decane molecule with overlapping fragments
- **Method**: GMBE(3) (trimers)
- **Expected energy**: -33.0506139740 Ha
- **Purpose**: Validates higher-order GMBE calculations

Standard MBE(2) Test
--------------------

**Test**: ``prism.json``

- **System**: Water prism (6 water molecules)
- **Method**: MBE(2) (dimers)
- **Expected energy**: -34.6736678571 Ha
- **Purpose**: Validates standard many-body expansion

Large System Test
-----------------

**Test**: ``w20_isomer.json``

- **System**: Water 20-mer isomer
- **Method**: MBE(2)
- **Expected energy**: -115.6850246841 Ha
- **Purpose**: Validates performance on larger systems

Charged Cluster Test
--------------------

**Test**: ``charged_cluster.json``

- **System**: Charged molecular cluster
- **Method**: MBE(2)
- **Expected energy**: -45.7161383790 Ha
- **Purpose**: Validates fragment charge handling

CI Integration
==============

For GitHub Actions or similar:

.. code-block:: yaml

   name: Validation Tests

   on: [push, pull_request]

   jobs:
     validate:
       runs-on: ubuntu-latest
       steps:
         - uses: actions/checkout@v2

         - name: Build metalquicha
           run: |
             mkdir build && cd build
             cmake ..
             make -j

         - name: Run validation tests
           run: |
             python3 run_validation.py --exe ./build/mqc

The script exits with code 1 on any test failure, causing CI to fail.

Troubleshooting
===============

Common Issues
-------------

**"No JSON files found"**
   Create ``validation/inputs/`` directory and add JSON files


**Energy mismatch**
   Check for:

   - Different compiler optimization levels (``-O2`` vs ``-O3``)
   - Different dependency versions (tblite, LAPACK)
   - Numerical instabilities in the method
   - Incorrect reference energy (re-run and update)

**Calculation timeout**
   Default is 300s per test. Edit ``run_validation.py`` if needed:

   .. code-block:: python

      timeout = 600  # 10 minutes

**Test fails intermittently**
   May indicate:

   - A bug in xtb caused by a compiler version, math library, etc. (this has been observed in MacOS)
   - Numerical instabilities in SCF convergence
   - Compiler-specific floating-point behavior

Debugging Failed Tests
----------------------

1. **Check the log file**:

   .. code-block:: bash

      cat validation_logs/my_test.log

2. **Run test manually with verbose output**:

   .. code-block:: bash

      ./build/mqc validation/inputs/cpu/tblite/gfn1/my_test.json

3. **Check JSON output**:

   .. code-block:: bash

      cat output_my_test.json | python3 -m json.tool

4. **Compare energies**:

   .. code-block:: bash

      python3 -c "import json; print(json.load(open('output_my_test.json')))"

5. **Run with different compilers** to check portability:

   .. code-block:: bash

      # gfortran
      cmake -DCMAKE_Fortran_COMPILER=gfortran ..
      make
      python3 run_validation.py

      # ifort
      cmake -DCMAKE_Fortran_COMPILER=ifort ..
      make
      python3 run_validation.py

Best Practices
==============

1. **Add tests for new features**: Every new feature should have at least one validation test
2. **Use representative systems**: Include small (fast) and large (realistic) test cases
3. **Document expected behavior**: Add comments in test manifest explaining what each test validates
4. **Update reference energies carefully**: Only update when intentional physics changes occur
5. **Check all test types**: Include unfragmented, fragmented, and multi-molecule examples
6. **Run before committing**: Always run validation suite before pushing changes

Generating Reference Energies
==============================

Best Practices
--------------

1. **Use release build** for consistency:

   .. code-block:: bash

      cmake -DCMAKE_BUILD_TYPE=Release ..
      make

2. **Run multiple times** to ensure reproducibility:

   .. code-block:: bash

      for i in {1..5}; do
        ./build/mqc validation/inputs/cpu/tblite/gfn1/my_test.json
        grep total_energy output_my_test.json
      done

3. **Document the compiler and flags** used:

   .. code-block:: bash

      gfortran --version
      cmake .. -LA | grep CMAKE_Fortran_FLAGS

4. **Cross-validate** with external codes if possible (e.g., run XTB standalone)

Density Functional Energies
===========================

Kohn-Sham energies are checked separately from the manifest suite, by
``validation/check_dft``, because a single total energy confounds two questions
that fail for different reasons. Run it as:

.. code-block:: bash

   ./build/check_dft && python3 validation/check_dft.py

The Fortran half converges a reference, dumps our grid and our density, and
writes its own exchange-correlation numbers. The Python half then asks three
things of PySCF:

1. **Is the functional called correctly?** PySCF evaluates the same two libxc
   functionals on *our* density and *our* weights, and integrates them the same
   way. Both codes are calling one library on identical numbers, so this must
   agree to roundoff. It tests the quadrature and the factor of rho, nothing
   else.
2. **Is the density right?** PySCF builds its own converged density and
   evaluates it on *our* grid points with *our* weights. The grid cancels, so
   what is left is the density.
3. **Do the self-consistent totals agree?** Both codes run their own SCF on
   their own grid. This is the only comparison where the grids do *not* cancel,
   which is what makes the first two worth having: when this one fails alone,
   the grid is the difference.

Measured agreement is **4e-12 to 4.7e-11** across twenty restricted and
unrestricted cases -- LDA through meta-GGA, global hybrids, and the two
range-separated functionals. ``KS_TOL`` is set at 1e-9, well above that, because
the SCF convergence thresholds set the floor rather than the integration.

.. warning::

   **This comparison depends on the PySCF version, and the failure is silent.**

   Use the interpreter from the project's virtual environment -- ``python3``
   after sourcing ``mqc_env.sh``, which is Python 3.12 with PySCF 2.14. Do not
   use ``python3.10``.

   PySCF changed its default DFT grid. Versions from roughly 2.7 onward apply
   the per-element :math:`\xi` scale factors of the Treutler-Ahlrichs radial
   mesh (*J. Chem. Phys.* **102**, 346), gated on
   ``pyscf.dft.radi.ATOM_SPECIFIC_TREUTLER_GRIDS``, which defaults to true.
   Earlier versions, including 2.6.2, use :math:`\xi = 1` for every element.
   mqc applies the scale factors -- see ``src/methods/mqc_dft_radial.f90`` and
   the table in ``mqc_dft_radial_data.f90`` -- so against an older PySCF the two
   codes are integrating on **different radial grids**.

   What that looks like is not an obvious error. Every Kohn-Sham case fails by
   1e-8 to 1e-6 while the first two checks above still pass, because those are
   the ones where the grid cancels. The size ordering is the textbook
   grid-sensitivity ordering rather than anything structural: M06-L and the
   B97 series worst at ~5e-7, TPSS famously insensitive at ~1e-8, plain
   GGA and global hybrids around 5e-8. It reads exactly like a regression in
   the exchange-correlation code, and it is not one.

   ``check_dft.py`` now refuses to run against a PySCF whose grid convention
   does not match, rather than producing twenty plausible failures.

   One trap behind the trap: packages in ``~/.local/lib/python3.10`` are visible
   to *any* Python 3.10, virtual environment or not. The project venv is
   protective only because it is a different minor version.

Validation Test Manifest Schema
================================

The ``validation_tests.json`` file has the following structure:

.. code-block:: text

   {
     "description": "Physics validation tests for metalquicha",
     "tolerance": 1.0e-6,
     "tests": [
       {
         "name": "Test name (required)",
         "input": "path/to/input.json (required)",
         "expected_energy": -123.456,  // for single molecule
         "expected_energies": {...},   // for multi-molecule
         "type": "unfragmented|fragmented|multi_molecule (required)"
       }
     ]
   }

**Fields**:

- ``description``: Human-readable description of test suite
- ``tolerance``: Energy comparison tolerance (Hartree)
- ``tests``: Array of test objects

**Test object**:

- ``name``: Descriptive test name
- ``input``: Path to the JSON input deck
- ``expected_energy``: Expected total energy (for single molecule tests)
- ``expected_energies``: Dictionary of expected energies (for multi-molecule tests)
- ``type``: Test type (``unfragmented``, ``fragmented``, or ``multi_molecule``)
- ``expected_gradient``: Expected nuclear gradient, one ``[x, y, z]`` triple per
  atom in Hartree/Bohr, compared component by component
- ``gradient_tolerance``: Bound on each gradient component (default ``1.0e-7``)
- ``check_translation``: Fail the case when :math:`\sum_A \partial E/\partial R_A`
  exceeds ``translation_tolerance`` (default ``1.0e-8``). Off by default, where
  a non-zero residual is only reported

Gradients
---------

A gradient case pins every component rather than ``expected_gradient_norm``,
which is still read and still passes but cannot distinguish a correct gradient
from one with a sign error, a swapped pair of atoms, or a wrong component that
preserves the magnitude.

The translational residual is free -- it needs no reference value -- and is
printed for any case whose output carries gradient components. Treat it as a
smoke test rather than a criterion: it is structurally blind to
exchange-correlation terms, because a rigid translation leaves the Becke
partition unchanged, and it has passed at 2e-15 over an exchange-correlation
gradient term wrong by 0.77 Hartree/Bohr.

Set the SCF convergence tighter than usual in a gradient deck. The gradient is
a derivative of the converged energy, so an unconverged density shows up in it
linearly rather than quadratically: the CPU gradient cases stop the SCF at
``1e-11``, and at the suite default of ``1e-8`` they sat ~1e-7 from PySCF for
that reason alone.

The CPU gradient cases are generated, not hand-written -- see
``tools/cpu_validation/gen_cpu_validation.py``, whose ``GRADIENT_CASES`` table
adds one case per code path. Their references come from PySCF with
``grid_response = True``, which is not its default: without it PySCF omits the
derivative of the quadrature weights while metalquicha includes it, and the two
disagree by ~1e-4 with nothing wrong on either side.

Double hybrid gradients sit in a separate table, ``GRADIENT_DH_CASES``, and
their references are a different kind of thing: PySCF ships no analytic double
hybrid gradient, so each reference is a Richardson-extrapolated central
difference of PySCF's *own* total energy, two step sizes combined as
:math:`(4 D(h/2) - D(h))/3` to remove the :math:`h^2` truncation term. That is
worth more than an analytic reference would be, not less -- it shares no
derivative code at all with what it is checking -- but it does cap the
achievable agreement. Those cases are held to ``1.0e-7``, the same bound the
Kohn-Sham cases use and looser than the ``1.0e-8`` of the Hartree-Fock ones;
measured agreement is a few times 1e-9. Only three cases, and one per
perturbative coefficient rather than one per molecule, because each reference
component costs four converged SCF-plus-MP2 runs on the PySCF side.

The same extrapolation, against metalquicha's own energy, is what
``validation/check_dh_gradient`` does; it runs four functional/geometry
combinations and agrees to between 2e-11 and 2e-10. A plain central difference
leaves an :math:`h^2` error near 1e-6, which would hide a real mistake of the
same size -- so the second step size is doing work here rather than adding
confidence to something already settled.

Contributing New Tests
======================

When contributing new test cases:

1. **Use descriptive names**: ``"GMBE(2) water dimer with H-caps"`` not ``"Test 1"``
2. **Add comments in JSON**: Explain what the test validates
3. **Include .xyz files**: Commit geometry files to ``validation/inputs/``
4. **Document the system**: Add a comment describing the molecular system
5. **Test edge cases**: Include unusual charges, multiplicities, or geometries
6. **Verify portability**: Run on different compilers before submitting

Example contribution:

.. code-block:: json

   {
     "name": "Charged peptide with broken bonds",
     "input": "inputs/cpu/tblite/gfn1/charged_peptide.json",
     "expected_energy": -78.1234567890,
     "type": "fragmented",
     "comment": "Tests H-capping on charged system with multiple broken C-C bonds"
   }
