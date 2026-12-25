.. _installation:

------------
Installation
------------

.. contents::


Obtaining Metalquicha
======================

Currently, the only way to obtain Metalquicha is to clone the git repository from the
`project web site <https://github.com/JorgeG94/metalquicha>`_. Simply:

.. code-block:: bash

   git clone git@github.com:JorgeG94/metalquicha.git

Building Metalquicha
=======================

As of now, Metalquicha uses tblite as its quanutm chemistry engine thus, it is the
most complex dependency to account for. Basically, you'll need one of the supported
Fortran compilers for tblite. I recommend using gfortran, ifort, of ifx. Flang, NVFortran,
and other compilers are not quite supported by tblite as of now.

You can build without tblite, but as of now there is no other quantum chemistry engine so
you'll just have an MPI distributed program. So for now, just build with tblite.

Metalquicha uses CMake as its build system, the minimum CMake version is 3.22. To build Metalquicha,
you will need the following dependencies:

- A Fortran compiler (supported by tblite)
- CMake
- An MPI implementation with support for the `mpi_f08` module
- BLAS and LAPACK libraries

A simple way to install the dependencies is using conda, simply do:

.. code-block:: bash

   conda env create --name mqc --file environment.yml
   conda install -c conda-forge -n mqc gfortran=14.2.0
   conda activate mqc

Then, to build Metalquicha, you can use the following commands:

.. code-block:: bash

   mkdir build
   cd build
   cmake -DCMAKE_INSTALL_PREFIX=$PATH_TO_YOUR_INSTALL ..
   make -j install

An example path to your INSTALL can be `$HOME/install/metalquicha`.

Optional components
===================

Some backends are chosen at configure time. To see what a binary actually ended up
with, run ``mqc --version``, which prints a ``features:`` line.

.. list-table::
   :header-rows: 1
   :widths: 28 12 60

   * - Option
     - Default
     - What it adds
   * - ``MQC_ENABLE_TBLITE``
     - ``ON``
     - xTB (GFN1, GFN2) through tblite
   * - ``MQC_ENABLE_CZT``
     - ``ON``
     - CPU Gaussian integrals: Hartree-Fock, MP2, coupled cluster
   * - ``MQC_ENABLE_LIBXC``
     - ``ON``
     - Exchange-correlation functionals, for CPU DFT
   * - ``MQC_ENABLE_DLFIND``
     - ``OFF``
     - Geometry optimization, through DL-FIND
   * - ``MQC_ENABLE_CUEST``
     - ``OFF``
     - GPU integrals (needs ``CUEST_ROOT`` and an sm_80 card)
   * - ``MQC_ENABLE_TERCO``
     - ``OFF``
     - Device-resident SCF, through terco (needs ``TERCO_ROOT``)
   * - ``MQC_ENABLE_HDF5``
     - ``OFF``
     - Binary checkpoints carrying gradients and Hessians
   * - ``MQC_ENABLE_CREST``
     - ``OFF``
     - Conformer and ensemble sampling, through CREST
   * - ``MQC_ENABLE_DFTD3``
     - ``OFF``
     - Empirical dispersion on DFT, through s-dftd3
   * - ``MQC_ENABLE_DFTD4``
     - ``OFF``
     - Charge-dependent dispersion on DFT, through dftd4
   * - ``MQC_ENABLE_DCORR``
     - ``OFF``
     - Both of the above at once
   * - ``MQC_ENABLE_F12``
     - ``OFF``
     - Slater-geminal integrals, for the F12 methods

``MQC_ENABLE_DLFIND`` is off for a licensing reason rather than a technical one:
DL-FIND is LGPL-3 and metalquicha is MIT. It is fetched and linked as a shared
library so the two stay separable, and turning it on is a choice the person
building makes. See :doc:`geometry_optimization`.

``MQC_ENABLE_DFTD3`` is off for the same reason -- s-dftd3 is LGPL-3.0-or-later
-- and is likewise fetched as a shared library and reached through its C API.
Without it a deck naming ``keywords.dft.dispersion`` is refused rather than run
without the correction. See :doc:`input_files`.

``MQC_ENABLE_DFTD4`` is the same again for ``dftd4``, which serves
``"d4"``. The two are independent: neither implies the other, a build may have
either, both or neither, and a deck naming a correction whose library is absent
is refused with the name of the option that would have supplied it.
``MQC_ENABLE_DCORR`` turns both on with one flag; it adds nothing else.

``MQC_ENABLE_F12`` is off because of what it costs to build. The integrals are
libfint's own, but they need a 108 MB table compiled in: several minutes more, up
to about 3.5 GB of memory for the compiler, and a larger binary. Without it
the F12 methods are refused with the name of this option.

``MQC_ENABLE_CREST`` is off for its licence too -- CREST is LGPL-3.0 -- and for
a second one: it needs ``WITH_GFN0=ON`` to be useful, and CREST's own tblite pin
disagrees with the release this project builds against. See
:doc:`conformer_sampling`.

``MQC_ENABLE_TERCO`` links terco, which runs a whole SCF -- Hartree-Fock or
Kohn-Sham, restricted or unrestricted -- resident on the device. mqc builds the
basis and the initial density on the CPU and hands both over; nothing comes back
until the SCF has converged.

terco is built by ``nvfortran``, but this build never compiles any of it and so
does not need that compiler either: terco is reached through its C ABI and
linked as a shared library, the same way :ref:`cuEST <perlmutter>` is. gfortran,
ifx and nvfortran all link the same ``libterco``, and what has to be named is
the checkout:

.. code-block:: bash

   cmake -B build -DMQC_ENABLE_TERCO=ON -DTERCO_ROOT=/path/to/terco

``TERCO_ROOT/lib``, ``TERCO_ROOT/build-shared-gpu`` and
``TERCO_ROOT/build-xc-gpu`` are searched for ``libterco``; naming the file
outright with ``-DTERCO_LIBRARY=<path>`` overrides all of them. terco's own
``include/trc_c_interfaces.f90`` is compiled from its checkout rather than
copied here, so an ABI that drifts is a compile error in this build instead of a
wrong number at run time.

What terco runs:

- Hartree-Fock and Kohn-Sham, restricted and unrestricted (an unrestricted
  closed shell included), with any functional terco carries -- global and
  range-separated hybrids and VV10 among them. A name it cannot run is refused
  with terco's own list. ``keywords.dft.nlc_grid_level`` reaches it.
- Cartesian and spherical shells, up to the linked build's angular momentum
  ceiling, which is asked for at run time; the default terco build stops at d.
- Density-fitted J and K (``keywords.scf.density_fitting``) for a restricted
  closed shell, over ``model.aux_basis``.
- RI-MP2 and the double hybrids, over ``model.aux_basis``. terco's PT2 weights
  are checked against mqc's own table for the same functional.
- Continuum solvation (``keywords.pcm``, C-PCM and IEF-PCM), on a cavity built
  from mqc's own radii, so it is the cavity the CPU backend builds.
- RI-CCSD and RI-CCSD(T) over closed-shell Hartree-Fock, over
  ``model.aux_basis``.
- Analytic gradients for all of the above except the continuum, on one rank. The RI-MP2 and double-hybrid gradients need a
  closed shell in vacuum and no spin-component scaling of plain RI-MP2, whose
  scaled energy terco's gradient is not the derivative of; the reference may
  be fitted. The RI-CCSD and RI-CCSD(T) gradients need a closed shell with
  exact integrals in the reference, and a terco of ABI 1.41 or later. When a gradient
  follows, the correlation energy is converged to 1e-10 hartree and the
  amplitudes to 1e-8, or tighter if ``keywords.cc.tolerance`` asks for it.
  The SCF stays at ``keywords.scf.tolerance``, and at its default of 1e-8 that is
  the larger error: up to 2.5e-7 hartree/bohr on HCN, methanol and a water
  dimer. That is enough for an optimization. A Hessian differences the gradient
  and magnifies it, so tighten the SCF for frequencies: water at
  RI-CCSD(T)/6-31G moves by 0.35 cm\ :sup:`-1` between the default and
  ``1e-12``.
- Analytic Hessians (``driver: Hessian``) for Hartree-Fock and Kohn-Sham,
  and for RI-MP2 and the double hybrids over a closed shell with exact
  integrals in the reference, on one rank. The correlated ones come without
  infrared intensities, terco's dipole derivatives being the reference's. What terco's Hessian does not cover it declines, with its reason
  in the log, and the Hessian is differenced from gradients as before. A
  functional's grid is held fixed in it, so the frequencies differ from the
  differenced ones by what the grid leaves unconverged. The SCF is converged
  to a commutator norm of 1e-8 or tighter for one.
  ``keywords.hessian.response_tolerance`` and ``response_max_iter`` have no
  counterpart there and are ignored with a warning.
- Infrared intensities beside that Hessian, and Raman activities
  (``properties.raman``), from terco's analytic dipole and polarizability
  derivatives: closed-shell Hartree-Fock, LDA, GGA and global hybrids, exact
  integrals. Where terco has no dipole derivatives the intensities are left
  out and the log says why. Its dipole derivatives move a functional's grid
  with the nuclei, where the CPU backend's hold it fixed, so Kohn-Sham
  intensities from the two differ by what the grid leaves unconverged: 1.4e-3
  km/mol for water at B3LYP on a level-3 grid, 1.5e-5 on a level-7 one.
- Nuclear magnetic shieldings (``properties.nmr``) and Fermi-contact
  spin-spin couplings (``properties.spin_spin_coupling``), for the same
  references. The couplings are the contact term alone, as on the CPU
  backend. See :doc:`nmr_shielding` and :doc:`spin_spin_coupling`.
- Excited states (``keywords.excited_states``): the TDA and RPA singlets and
  triplets of a closed shell, the roots of an unrestricted reference and
  spin-flip TDA, over Hartree-Fock, LDA, GGA and global hybrids; the
  closed-shell ones over a fitted reference too. See :doc:`excited_states`.
- The static polarizability (``properties.polarizability``), over Hartree-Fock
  and closed-shell LDA, GGA and global hybrids, in Cartesian d shells. See
  :doc:`polarizability`.
- The ``sad``, ``sap``, ``core`` and ``gwh`` guesses, which terco builds itself,
  and ``minao`` and ``sac``, which mqc builds and hands over.
- ``keywords.scf.level_shift``, which terco applies only until DIIS takes over.
  It changes the path to the converged state, not the state.
- Charges (Mulliken, CHELPG, Hirshfeld, MBIS), Mayer bond orders, Fukui
  indices and the quasi-atomic bonding analysis (``gms_quao``). They are
  computed by the CPU backend's own code from the density and orbitals terco
  returns. All three Fukui SCFs run on the device, on one context.

What the backend covers is narrower than the CPU path, and each limit is
**refused** rather than worked around, because every one of them would otherwise
return a plausible number to a different question:

- **No exact MP2, conventional coupled cluster, stability analysis, second-
  order SCF or accelerator other than DIIS.**
- **No spin-orbit-coupled excited states**, and none over a range-separated,
  meta-GGA, VV10 or double-hybrid functional or in a continuum. No
  polarizability in spherical d shells, over a fitted reference or with those
  functionals.
- **No shieldings, couplings, infrared intensities or Raman activities for an
  open shell, a fitted reference, a continuum** or a range-separated,
  meta-GGA, VV10 or double-hybrid functional. Raman activities come with
  terco's analytic Hessian or not at all: beside
  ``keywords.hessian.method`` ``"semi-numerical"`` or ``"numerical"``, a
  dispersion correction, or a Hessian terco declines, they are refused.
- **No gradient through the continuum**, nor through RI-MP2 or a double
  hybrid over an open shell, or plain RI-MP2 with spin-component scaling. Nor
  through RI-CCSD or RI-CCSD(T) over a density-fitted or unrestricted
  reference, or any of them with every occupied orbital frozen.
- **No effective core potentials.**
- **An ABI check.** This build needs a terco of C ABI 1.47 or later, which
  CMake checks when it configures, and a libterco whose ABI is not the one
  mqc was compiled against is refused before any other call.

A fragmented run puts one fragment on each worker rank, and each worker binds
itself to GPU ``node_rank mod n_gpus`` before its first fragment. Rank 0
coordinates and computes nothing, so four GPUs are kept busy by five ranks:

.. code-block:: bash

   mpirun -np 5 ./mqc deck.json

A launcher that already gives each rank one GPU (``srun --gpus-per-task=1``,
which ``tools/run.sh`` uses inside a SLURM job) leaves a single device visible,
and every rank takes it.

A generally contracted basis, cc-pVDZ among them, is *not* refused: terco reads
one contracted function per shell, so the driver splits each contraction column
into its own shell before handing the basis over. That is exact -- the columns
are already independent functions over shared exponents, and libcint's AO
ordering puts the split shells where the general one was -- but it repeats the
primitive work the columns used to share, which is the cost general contraction
exists to avoid.

.. code-block:: bash

   cmake -B build -DMQC_ENABLE_DLFIND=ON

Each of the fetched dependencies can be pointed at a local clone instead of being
downloaded, which is how to configure on a cluster node with no network:

.. code-block:: bash

   cmake -B build -DMQC_ENABLE_DLFIND=ON \
         -DFETCHCONTENT_SOURCE_DIR_LIBDLFIND=/path/to/libdlfind \
         -DFETCHCONTENT_SOURCE_DIR_LIBFINT=/path/to/libfint

Building with the Fortran Package Manager (fpm)
===============================================

First, you can install the FPM by following the instructions at https://fpm.fortran-lang.org/install/index.html#install

Once you have fpm installed, you can build Metalquicha by running the following command:

.. code-block:: bash

   fpm install --prefix=$PATH_TO_YOUR_INSTALL --compiler mpifort

Running Metalquicha
=======================

Metalquicha takes a single JSON input file, in a format compliant with the QCSchema
specification.

You can see examples of the JSON input files in the `sample_json` directory of the
Metalquicha repository.

.. note::

   **Changed in 0.2.0.** Earlier versions converted the JSON to an intermediate
   ``.mqc`` file with a ``mqc_prep.py`` helper, and read that. Both are gone;
   pass the ``.json`` file directly. See :ref:`migrating_from_mqc`.

Run Metalquicha by passing it your input:

.. code-block:: bash

   ./mqc input.json

This will run Metalquicha in serial mode (i.e. 1 MPI process). TBLite will use OpenMP
threads to enable parallelism within the single MPI process. To run Metalquicha in parallel
you can use `mpirun`, or `mpiexec`. For example, to run with 4 MPI processes:

.. code-block:: bash

   mpirun -n 4 ./mqc input.json

Metalquicha will run on multiple nodes, you can do that by using:

.. code-block:: bash

   mpirun -np 64 --map-by ppr:32:node ./mqc input.json

This will run Metalquicha with 64 MPI processes, with 32 processes per node.
