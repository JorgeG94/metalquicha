============
Capabilities
============

This document provides a comprehensive overview of Metalquicha's current features and capabilities.

Fragmentation Methods
=====================

Many-Body Expansion (MBE)
--------------------------

Standard many-body expansion for non-overlapping molecular fragments:

- **Supported levels**: 1-body (monomers) through N-body expansions
- **Energy expression**:

  .. math::

     E_{MBE(n)} = \sum_{I} E_I - \sum_{I<J} \Delta E_{IJ} + \sum_{I<J<K} \Delta E_{IJK} - \ldots

- **Fragment generation**: Automatic enumeration of all n-mer combinations
- **Counterpoise**: ``vmfc`` solves every subfragment in its parent's basis, and
  ``ssfc`` solves every term of order two and above in the basis of the whole
  system, so the basis-set superposition error cancels within each term instead
  of accumulating in it. Energies only; see :doc:`counterpoise`
- **Periodic systems**: energies, gradients and the virial of a molecular liquid or
  crystal, each term computed at its nearest images; truncated at the dimer cutoff,
  with no lattice sums (:ref:`periodic-systems`)
- **Use cases**: Molecular clusters, water clusters

Generalized Many-Body Expansion (GMBE)
---------------------------------------

Advanced method for overlapping fragments using Principle of Inclusion-Exclusion (PIE):

- **Overlapping fragments**: Handles systems where fragments share atoms
- **PIE-based correction**: Automatically computes intersection terms with proper coefficients
- **GMBE(N) variants**:

  - GMBE(1): Primaries are monomers
  - GMBE(N): Primaries are N-mers (e.g., dimers for GMBE(2))

- **Intersection depth control**: Maximum k-way intersection level configurable
- **Use cases**: Strongly interacting systems, covalently bonded clusters

Fragment Molecular Orbital method (FMO_n)
------------------------------------------

Fragments solved in the electrostatic field of the others, iterated to
self-consistency, rather than in vacuum:

- **Two nested SCFs**: an inner fragment SCF against a fixed field, and an outer
  monomer loop that converges the field itself
- **Exact embedding**: nuclear attraction integrals plus the Coulomb operator of
  the neighbours' density matrices, not fitted point charges
- **Supported levels**: FMO2, FMO3 and beyond; level equal to the fragment count
  is the full expansion and reproduces the supermolecular energy exactly
- **Point-charge cutoff**: distant fragments approximated by atomic populations
  past a configurable separation (GAMESS's ``RESPPC``), which is what makes the
  method scale
- **Use cases**: hydrogen-bonded clusters, solvated molecules -- anywhere the
  monomers are substantially polarized
- **Fragment methods**: Hartree-Fock, restricted Kohn-Sham (with D3/D4 per
  fragment), and the MP2 family. PIEDA decomposes each pair's interaction
- **Covalent cuts**: adjusted frozen orbitals (``bond_breaking: "afo"``), with
  Hartree-Fock or Kohn-Sham; hydrogen caps are refused
- **Restrictions**: closed shell, energies only

Electrostatically Embedded MBE (EE-MBE)
----------------------------------------

Many-body expansion with fragments embedded in point charges:

- **Point-charge embedding**: each neighbour represented by Mulliken or CHELPG
  atomic charges, self-consistently updated
- **Ordinary MBE assembly**: total embedded energies, no response term, which is
  what distinguishes it from FMO with the same charges
- **Shares all machinery with FMO**, including the level, the cutoff and the
  distributed execution
- **Use cases**: the same systems as FMO, at lower cost per fragment

See :doc:`fmo` for both.

Distance-Based Screening
-------------------------

Intelligent fragment filtering based on inter-monomer distances:

- **Cutoff specification**: Per n-mer level cutoffs (dimers, trimers, etc.)
- **Distance metric**: Minimal atom-to-atom distance between constituent
  monomers, for levels 2 through 10 (named keys go up to ``octamer``; levels 9
  and 10 take numeric keys). Cutoffs must not increase with level
- **Screening scope**:

  - **MBE**: Screens all generated fragments before calculation
  - **GMBE**: Screens primary fragments before PIE enumeration

- **Units**: Angstroms
- **Example**: With ``2 = 5.0``, all dimers with inter-monomer distance > 5.0 Å are excluded
- **Performance**: Dramatically reduces fragment count for large systems

Quantum Chemistry Methods
==========================

``model.method`` names the method and the root-level ``backend`` the engine
that runs it. The engine is xTB through tblite, the CPU ab initio backend, or
one of two GPU backends. A combination that an engine does not implement is refused by name
before anything runs. It is never handed to an engine that would return a
plausible number from the wrong formula.

Extended Tight-Binding (XTB)
-----------------------------

Semi-empirical quantum chemistry via the `tblite <https://github.com/tblite/tblite>`_ library:

- **GFN2-xTB**: Latest parametrization, general-purpose, highest accuracy
- **GFN1-xTB**: Earlier version, faster, good for large systems

Energies, gradients and finite-difference Hessians, with ALPB or GBSA solvation
(below). tblite runs on one thread: threaded, it corrupts a result rather than
failing, so xTB is the one method that is pinned. ``-DMQC_ENABLE_TBLITE=OFF``
builds without it.

Ab Initio (CPU): cenzontle
--------------------------

Gaussian-basis methods on the CPU, in ``backends/cenzontle/``. Integrals come
from `libfint <https://github.com/JorgeG94/libfint>`_, an all-Fortran port of
`libcint <https://github.com/sunqm/libcint>`_ that also carries effective core
potentials. Everything below is validated against PySCF on
the same geometries and the same basis data. Where it is named, the reference
is GAMESS. The work is threaded with OpenMP throughout.

- **Hartree-Fock**: restricted, unrestricted and restricted open-shell
  (``model.restricted_open``, which Kohn-Sham takes too; see
  :doc:`input_files`), with a direct, in-core or density-fitted Fock build. Density fitting is restricted only. Initial
  guesses are ``core``, ``gwh``, ``sac``, ``sad`` and ``auto``; see
  :doc:`scf_guess`.
- **SCF convergence and stability**: DIIS, EDIIS and ADIIS, a level shift, and
  a second-order finish. The second-order step is trust-region Newton on the
  orbital rotations, and DIIS hands over to it once it is close. That finish
  can escape a saddle point, not only detect one. ``keywords.scf.stability``
  checks whether a converged restricted reference is a minimum. It does this
  through the lowest eigenvalue of the real singlet orbital Hessian. See
  :doc:`scf_convergence`.
- **Effective core potentials**: ``model.ecp``, given in a file separate from
  the basis. Energies and analytic gradients; a Hessian is taken by
  differences of the gradient.
- **Scalar relativity**: ``model.relativistic: "sfx2c1e"``, the spin-free
  one-electron X2C core Hamiltonian, all-electron. Energies from Hartree-Fock,
  Kohn-Sham, MP2 and coupled cluster, alone or in a many-body expansion;
  analytic gradients wherever there is one without it (Hartree-Fock, Kohn-Sham,
  double hybrids, MP2, RI-CCSD and RI-CCSD(T)), and their Hessian by central
  differences of that gradient;
  TDA and RPA excited states, restricted and unrestricted (not spin-flip).
- **RI-MP2-F12, RI-CCSD-F12 and RI-CCSD(T)-F12**: explicitly correlated, ansatz
  3C(FIX) with CABS singles, for closed-shell energies. Coupled cluster is
  CCSD-F12a, CCSD-F12b, CCSD(F12\*) or, by default, the perturbative
  (2)\ :sub:`F12` correction, each with an ordinary (T).
  Needs ``-DMQC_ENABLE_F12=ON``; see :doc:`input_files`.
- **MP2**: conventional and density-fitted (RI-MP2), with SCS and SOS scaling,
  and in local pair natural orbitals for large closed shells (:doc:`dlpno_mp2`).
  The same- and opposite-spin components are kept separately. ``freeze_core``
  is on by default. An open shell runs over an unrestricted reference, exact
  or density-fitted, as an energy: same-spin is then the alpha-alpha and
  beta-beta blocks together and opposite-spin the mixed one, and frozen
  orbitals are counted per spin. The gradient and the Hessian need a
  restricted reference.
- **Composite energies**: ``"driver": "Composite"`` optimizes a closed-shell
  molecule with RI-MP2, takes its thermal corrections, and adds RI-MP2 at the
  basis set limit, RI-CCSD(T) in a small basis and the correlation of the core
  into one energy. See :doc:`composite`.
- **Coupled cluster**: CCSD and CCSD(T) over a restricted or an unrestricted
  reference. Two formulations for the closed-shell case -- spin-adapted over
  spatial orbitals by default, and spin orbitals for checking it against
  (``keywords.cc.spin_adapted: false``) -- which are exact for each other and
  agree to machine precision, so the choice is how a number is computed and not
  which number; spatial is the default because it is roughly sixteen times
  smaller. An open-shell reference takes the spin-orbital path necessarily,
  since the spin-adapted equations are derived for a closed shell. Density
  fitting is available for the restricted case only: the fitted three-index
  block has no spin blocks, so an unrestricted deck asking for it is refused
  rather than quietly given the restricted answer.
- **Kohn-Sham DFT**: the whole ladder -- LDA, GGA, hybrid, meta-GGA,
  range-separated hybrid and double hybrid -- restricted and unrestricted, over
  `libxc <https://libxc.gitlab.io/>`_, so most of what libxc carries is available
  by name, with friendly names and double-hybrid compositions layered on top.
  The quadrature drops basis functions that do not reach a block of grid points,
  which is what keeps its cost in proportion to the Fock build rather than
  dominating it; the threshold and the block size are both ``keywords.dft``.
  Range separation uses erf-attenuated integrals, which puts ωB97X and
  CAM-B3LYP in reach. Non-local correlation (VV10) is evaluated as the double
  integral it is, on a coarser grid of its own, which is what ωB97X-V, ωB97M-V and
  B97M-V need; it enters the Fock build, so the energy is self-consistent rather
  than a correction applied afterwards. Laplacian-dependent meta-GGAs are
  refused rather than approximated. Grids are Treutler-Ahlrichs radial times
  Lebedev angular with a Becke partition, from the same level tables PySCF
  uses.
- **Double hybrids**: ``b2plyp``, ``b2gp-plyp`` and ``mpw2plyp``, with
  conventional or density-fitted perturbative terms. The energy works for
  restricted and unrestricted references. The gradient and the Hessian need a
  closed shell (below).
- **Raman activities**: scattering activities and depolarization ratios per
  normal mode, from the static polarizability differenced along each
  Cartesian coordinate. Closed-shell Hartree-Fock and Kohn-Sham, beside an
  analytic Hessian. ``properties.raman``; see :doc:`vibrational_analysis`.
- **Nuclear magnetic shielding**: the shielding tensor of every nucleus over
  gauge-including atomic orbitals, with its isotropic value and anisotropy.
  Closed-shell Hartree-Fock, and Kohn-Sham with an LDA, a GGA or a global
  hybrid. ``properties.nmr``; see :doc:`nmr_shielding`. The same at points
  with no nucleus, ``properties.nmr.probes``, whose negative is the
  nucleus-independent chemical shift (NICS) of a ring.
- **Spin-spin couplings**: the indirect nuclear coupling constants that split
  an NMR line, all four of Ramsey's terms, in hertz for the observed isotopes and as
  reduced couplings. Closed-shell Hartree-Fock and Kohn-Sham.
  ``properties.spin_spin_coupling``; see :doc:`spin_spin_coupling`.
- **Electric field gradients**: the field gradient at every nucleus, its
  principal values and asymmetry, and the quadrupole coupling constant of
  :sup:`2`\ H, :sup:`14`\ N, :sup:`17`\ O and the other quadrupolar isotopes
  to chlorine. Closed-shell Hartree-Fock and Kohn-Sham.
  ``properties.electric_field_gradient``; see :doc:`electric_field_gradient`.
- **Static polarizability**: the dipole polarizability tensor, its isotropic
  value and its anisotropy, from the coupled-perturbed response.
  Closed-shell Hartree-Fock and Kohn-Sham with any functional, exact
  integrals, gas phase; a narrower set on terco. ``properties.polarizability``; see
  :doc:`polarizability`.
- **Empirical dispersion**: ``keywords.dft.dispersion`` adds D3(BJ)
  (``"d3bj"``) or D4 with its three-body term (``"d4"``) to a Kohn-Sham energy
  and gradient. The values come from simple-dftd3 and dftd4. Both are LGPL, so
  each is off at build time unless asked for: ``-DMQC_ENABLE_DFTD3``,
  ``-DMQC_ENABLE_DFTD4``, or ``-DMQC_ENABLE_DCORR`` for both. A build without
  the requested library refuses the deck. A Hessian with dispersion on takes
  the finite-difference path. Under FMO and EE-MBE the correction is applied
  per fragment and per n-mer. A ``-V`` functional is refused because it
  already has its own dispersion. See :doc:`input_files`.
- **Multiconfigurational**: CASSCF and CASCI over a complete active space, with
  the space named directly or chosen from atomic orbital character by AVAS. The
  active space can also be cut into subspaces with occupation windows (ORMAS),
  which expresses a truncated CI, a RAS, several non-communicating active spaces
  or a fragment model with limited charge transfer -- and keeps the determinant
  count down where a complete space would be hopeless. Orbitals are optimised
  for either kind of space, or left as the reference has them.
  The multiplicity names the spin of the state, for doublets and up too, and the
  lowest state of that spin is what comes back even where another lies below.
  An odd electron count has an energy only, over a complete space. See
  :doc:`input_files`.
- **State-averaged CASSCF**: ``keywords.mcscf.n_states`` optimises one set of
  orbitals against several singlet roots. With equal weights, analytic
  gradients are available for any or all roots, and so are nonadiabatic
  couplings between pairs of roots. State averaging is refused with ORMAS, on a
  CASCI, with a Hessian driver and under fragmentation. See :doc:`sa_casscf`.
- **Excited states**: TDA and RPA linear response over Hartree-Fock or Kohn-Sham
  (see `Excited States`_ below and :doc:`excited_states`).
- **NEO**: nuclear-electronic orbital Hartree-Fock and DFT, with the epc17-1
  and epc17-2 electron-proton correlation functionals. Chosen protons are given
  their own orbitals. Electrons must be closed-shell, only hydrogen can be
  quantised, and only energies are computed. See :doc:`neo`.
- **SAPT**: the interaction energy of two monomers as a sum of named physical
  terms -- electrostatics, exchange, induction, dispersion and their exchange
  counterparts -- rather than as a difference of two totals. ``sapt0`` is the
  first rung, monomers at Hartree-Fock and the interaction through second order;
  ``sapt2`` is the next one that exists, there being no SAPT1. Everything is in
  the dimer-centred basis, which is what makes the terms counterpoise-corrected
  by construction. Two fragments exactly -- see :doc:`sapt`.

..
   Hidden until the feature is announced:

   - **EFP and MakeFP**: MakeFP builds a complete effective fragment potential
     from one closed-shell SCF and writes it as a ``.efp`` file GAMESS can read.
     The potential has multipoles, polarizabilities, dispersion, exchange-repulsion
     and charge transfer. An EFP run evaluates the EFP2 interaction energy of a
     system made entirely of such fragments, and its gradient with respect to
     shifting and turning each one. Dynamics moves the fragments as rigid bodies,
     in vacuum. A mixed quantum/EFP system is not supported. EFMO uses both on the fly; see the makefp page and the efmo page.

Basis sets come from the Basis Set Exchange data shipped in ``basis_sets/``, and
whether a set is Cartesian or spherical is taken from the file rather than assumed.

Ab Initio (GPU)
---------------

Two GPU backends, both optional and both narrower than the CPU path:

- **cuEST** (``"backend": "cuest"``), through NVIDIA's library. It covers
  Hartree-Fock and Kohn-Sham, restricted and unrestricted, with analytic
  gradients. The functionals are 20 built-ins from LDA through meta-hybrid,
  range-separated and VV10. The VV10 gradient is refused. J and K are always
  density-fitted. Hessians are finite differences of the gradient. Continuum
  solvation is C-PCM only. MP2, coupled cluster, excited states, ECPs, EDIIS,
  ADIIS, the second-order SCF, the level shift, ``model.cartesian`` and CHELPG
  charges are all refused.
- **terco** (``"backend": "terco"``, ``-DMQC_ENABLE_TERCO``). It runs a
  whole Hartree-Fock or Kohn-Sham SCF, restricted or unrestricted, on the
  device, exact or density-fitted, with RI-MP2, double hybrids, closed-shell
  RI-CCSD and RI-CCSD(T) over Hartree-Fock, and C-PCM or IEF-PCM. Analytic
  gradients run on one rank, RI-MP2, the double hybrids, RI-CCSD and
  RI-CCSD(T) included for a closed shell in vacuum, and not through the
  continuum. Hartree-Fock and Kohn-Sham Hessians are terco's analytic ones,
  with infrared intensities and Raman activities for a closed shell; so are
  RI-MP2 and double-hybrid Hessians over a closed-shell reference with exact
  integrals, without intensities, and over a fitted reference they are
  differenced from gradients. Shieldings and Fermi-contact couplings run
  there too. ``keywords.scf.gdm`` is forwarded
  to terco's own geometric direct minimisation. It takes Cartesian or spherical
  shells up to the linked build's angular momentum ceiling, and has no ECPs.
  See :doc:`installation`.

Implicit Solvation
------------------

Implicit solvation models account for solvent effects without explicit solvent molecules:

**Supported models:**

- **PCM**: a polarizable continuum for Hartree-Fock and Kohn-Sham, restricted
  and unrestricted, configured through ``keywords.pcm``. The CPU implementation
  is the smooth switching/Gaussian (SWIG) discretization of Lange and Herbert.
  It is solved as either C-PCM or IEF-PCM (``keywords.pcm.method``: ``cpcm``
  or ``iefpcm``), and follows ``pyscf.solvent.pcm`` term for term -- the same
  Lebedev points per sphere, the same switching function, the same fitted
  per-point Gaussian exponents -- so the two can be compared directly. cuEST
  runs C-PCM only, validated against PySCF's, and refuses ``iefpcm``. terco
  runs both, on the CPU backend's own cavity radii. MP2 runs in the
  continuum under a named scheme, ``keywords.pcm.correlation``: ``pte`` for
  any MP2, ``ptd`` for closed-shell RI-MP2 with its relaxed density. See
  :doc:`continuum_solvation`.
- **ALPB**: Analytical Linearized Poisson-Boltzmann (xTB; recommended for GFN2-xTB)
- **GBSA**: Generalized Born with Solvent-Accessible Surface Area (xTB)

**Supported solvents:**

.. list-table::
   :header-rows: 1
   :widths: 30 70

   * - Category
     - Solvents
   * - Water
     - ``water``, ``h2o``
   * - Alcohols
     - ``methanol``, ``ch3oh``, ``ethanol``, ``c2h5oh``, ``1-propanol``, ``propanol``,
       ``2-propanol``, ``isopropanol``, ``1-butanol``, ``butanol``, ``2-butanol``,
       ``1-octanol``, ``octanol``, ``decanol``
   * - Polar aprotic
     - ``acetone``, ``acetonitrile``, ``ch3cn``, ``dmso``, ``dimethylsulfoxide``,
       ``dmf``, ``dimethylformamide``, ``thf``, ``tetrahydrofuran``
   * - Aromatics
     - ``benzene``, ``toluene``, ``pyridine``, ``aniline``, ``nitrobenzene``,
       ``chlorobenzene``, ``phenol``
   * - Halogenated
     - ``chloroform``, ``chcl3``, ``dichloromethane``, ``ch2cl2``, ``dcm``,
       ``carbon tetrachloride``, ``ccl4``
   * - Ethers
     - ``diethylether``, ``ether``, ``dioxane``, ``furan``
   * - Alkanes
     - ``pentane``, ``hexane``, ``n-hexane``, ``cyclohexane``, ``heptane``,
       ``n-heptane``, ``octane``, ``n-octane``, ``decane``, ``hexadecane``
   * - Other organics
     - ``nitromethane``, ``formamide``, ``cs2``, ``carbondisulfide``
   * - Esters/acids
     - ``ethyl acetate``, ``ethylacetate``, ``acetic acid``, ``aceticacid``,
       ``formic acid``, ``formicacid``
   * - Special
     - ``woctanol`` (wet octanol), ``inf`` (infinite dielectric/conductor)

**Usage example:**

.. code-block:: json

   {
     "model": {
       "method": "XTB-GFN2",
       "solvent": "water",
       "solvation_model": "alpb"
     }
   }

Calculation Types
=================

Energy Calculations
-------------------

- **Single-point energies**: Total electronic energy
- **Component breakdown**: SCF, MP2 same/opposite spin, coupled-cluster
  singles/doubles/triples, kept separately so a total can be taken apart
- **Output**: Hartrees, per-fragment energies, MBE contributions

Gradient Calculations
---------------------

- **Analytical gradients**: Energy derivatives with respect to nuclear positions
- **Hydrogen cap redistribution**: Automatic gradient mapping for capped bonds
- **Units**: Hartree/Bohr
- **Applications**: Geometry optimization, molecular dynamics

What has a gradient on the CPU backend, at a glance:

.. list-table::
   :header-rows: 1
   :widths: 34 12 54

   * - Method
     - Gradient
     - Notes
   * - Hartree-Fock, restricted and unrestricted
     - yes
     - Exact or density fitted
   * - Kohn-Sham: LDA, GGA, hybrid, meta-GGA
     - yes
     - Restricted and unrestricted; meta-GGA restricted only
   * - Kohn-Sham: non-local correlation (``-V``)
     - yes
     - ωB97X-V, ωB97M-V, B97M-V. Self-consistent, restricted and unrestricted,
       on a separate grid set by ``keywords.dft.nlc_grid_level``. The gradient
       is restricted only, like the meta-GGAs, and CPU backend only: the GPU
       path calls cuEST's own non-local entry points and is compiled but not
       yet run against the library
   * - Effective core potentials
     - no
     - ``model.ecp``, a separate file from the basis. Energies and analytic
       gradients, for every method that has a gradient without one. There
       are no analytic second derivatives, so a Hessian is differenced from
       gradients. MCSCF, SAPT, FMO, xTB and the GPU
       backend refuse a potential, as does an automatically counted frozen
       core
   * - Scalar relativity (sf-X2C-1e)
     - yes
     - ``model.relativistic: "sfx2c1e"``. Energies from Hartree-Fock,
       Kohn-Sham, MP2 and coupled cluster, all-electron only. Analytic
       gradients wherever there is one without it, coupled cluster and double
       hybrids included; their Hessian by central differences of that gradient (the analytic
       Hessian needs the second derivative of the X2C core Hamiltonian, which
       is not built); and excited states (the transition moments are not
       transformed to the X2C picture). Response properties and anything over
       Hirshfeld's free atoms are refused, as are an ECP and the paths that build their own molecules (MCSCF, SAPT, FMO,
       EFMO, EFP)
   * - Kohn-Sham: range-separated hybrid
     - yes
     - **Needs an auxiliary basis.** The exact-ERI path builds no second
       exchange derivative at the screened omega, so the fitted one is the
       only one
   * - MP2, restricted
     - yes
     - All four combinations of fitted reference and fitted correlation,
       with or without a frozen core -- ``freeze_core`` is on by default, and
       the default deck gets the gradient of the energy it computed. The
       amplitudes span the active occupied space; the relaxed density gains an
       occupied-frozen block resolved directly from the Lagrangian. (No
       virtual-frozen block exists to build: ``n_frozen_core`` freezes leading
       core orbitals and no virtuals)
   * - Double hybrids (``b2plyp``, ``b2gp-plyp``, ``mpw2plyp``)
     - yes
     - Restricted, all-electron, GGA-based; exact or fitted reference. The
       *Hessian* is analytic under the same conditions; over a fitted
       reference it needs the perturbative term fitted too -- see
       :doc:`analytic_hessians`
   * - CASSCF and ORMAS-SCF
     - yes
     - No Z-vector: a converged MCSCF is stationary with respect to both the
       orbital rotations and the CI coefficients, so the response terms vanish.
       CASCI has no gradient
   * - State-averaged CASSCF
     - yes
     - Equal weights only. Any or all roots, plus nonadiabatic couplings
       between pairs; this does need a Z-vector. See :doc:`sa_casscf`
   * - RI-CCSD, RI-CCSD(T)
     - yes
     - Closed shell, over a reference with exact integrals; frozen core
       allowed. The Lambda equations are solved after the energy, and the
       relaxation is the RI-MP2 gradient's own. The amplitudes are converged
       to 1e-10 hartree in the energy when a gradient follows, whatever the
       deck's tolerance. The gradient costs about as much again as the energy
       for CCSD, and the triples' part two and a half to four and a half times
       the triples' energy. terco has both on the GPU, under the same
       restrictions and with no ECPs
   * - Any other coupled cluster
     - no
     - Conventional integrals, an open shell, the spin-orbital formulation
       and a density-fitted reference are each refused by name
   * - Anything unrestricted beyond HF and semilocal/hybrid KS
     - no
     - See the refusal table below

**The four MP2 combinations are four different energies**, not one energy
reached four ways, and each gets its own gradient:

.. list-table::
   :header-rows: 1
   :widths: 22 22 56

   * - Reference
     - Correlation
     - What differentiates it
   * - exact
     - exact
     - ``mp2``. Four-centre derivatives throughout
   * - exact
     - fitted
     - ``ri-mp2``. The two-particle density stays three-index and contracts
       against three- and two-centre derivatives. The Z-vector's operator and
       the two potentials built from the relaxed density are fitted as well,
       whatever the reference was: the exact operator is a four-centre Fock
       build per iteration and was most of the wall clock, and fitting it moves
       the gradient by the fitting error only -- 4e-8 on water/6-31G under
       cc-pVTZ-RIFIT, a few 1e-6 under the coarsest sets. The reference's own
       two-electron derivative stays exact
   * - fitted
     - fitted
     - ``ri-mp2`` plus ``keywords.scf.density_fitting``. The response operator,
       both potentials built from the relaxed density and the reference's
       two-electron derivative all move onto the auxiliary basis
   * - fitted
     - exact
     - ``mp2`` plus ``keywords.scf.density_fitting``, and what a double hybrid
       needs. **Consistent, not cheap**: the two-particle density is still
       four-index and the four-centre integrals are still built. What fitting
       buys is that the reference being differentiated is the one the SCF
       converged

One auxiliary basis serves both halves when both are fitted, which is the only
combination a deck can express -- ``model.aux_basis`` is the only place a
fitting set is named.

Double hybrids
~~~~~~~~~~~~~~

``b2plyp``, ``b2gp-plyp`` and ``mpw2plyp`` have analytic gradients, restricted
and all-electron, over an exact or a density-fitted reference. This is not the
hybrid gradient
with a correlation gradient added on, and the difference is the whole of the
work:

- The self-consistent field is over the *semilocal* part only. The perturbative
  term is evaluated once on the converged Kohn-Sham orbitals and never fed back
  into the density, so those orbitals are not stationary with respect to the
  energy being differentiated. An orbital response is therefore mandatory rather
  than an accuracy refinement -- the same Z-vector the MP2 gradient uses, but
  contracted against a *Kohn-Sham* operator.
- That operator contains :math:`V_{xc}`, so two pieces the Hartree-Fock path
  never needed had to exist first: the exchange-correlation kernel
  :math:`f_{xc}` at the GGA rung, which turns the coupled-perturbed
  Hartree-Fock equations into coupled-perturbed Kohn-Sham ones, and the
  skeleton derivative :math:`\partial_R \mathrm{Tr}(P V_{xc}[D])` for a
  :math:`P` that is symmetric and indefinite and is not a density.

Both are validated on their own before the gradient uses them -- the kernel
through a static polarizability against PySCF, the potential derivative against
a finite difference that moves the grid with the nuclei -- because a
disagreement seen only at the end of a Z-vector solve could be any of five
things.

**The perturbative term is fitted when the deck names an auxiliary basis**, and
differentiated as fitted -- an ``Energy`` run and a ``Gradient`` run of one deck
report the same energy. That is worth stating because it was not always true:
until the fitted correlation gradient learned about functionals, a gradient run
had to fall back to exact integrals to stay consistent with its own assembly,
which left the two drivers disagreeing by the fitting error and left the dense
:math:`n_{ao}^4` two-particle density in the one place fitting exists to remove
it. Naming an auxiliary basis is now what makes a double hybrid gradient
affordable, not merely comparable to the reference implementations.

So there are three combinations a deck can ask for, and all three are
differentiated as asked:

.. list-table::
   :header-rows: 1
   :widths: 40 30 30

   * - Deck
     - Correlation
     - Reference
   * - no auxiliary basis
     - exact
     - exact
   * - ``model.aux_basis``
     - fitted
     - exact
   * - ``+ keywords.scf.density_fitting``
     - fitted
     - fitted

What is refused rather than approximated
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Every one of these returns an error naming what is missing, rather than a
number computed from a formula that does not apply:

.. list-table::
   :header-rows: 1
   :widths: 30 70

   * - Case
     - Why it is refused
   * - Meta-GGA over an unrestricted reference
     - The kinetic energy density carries a term per spin that is not built;
       the restricted case is implemented
   * - Range-separated hybrid gradients without an auxiliary basis
     - The second exchange derivative at the screened omega comes from fitting
       a second tensor against ``erf(omega r)/r``; the exact-ERI path has no
       equivalent second pass. Give an auxiliary basis
   * - Correlation over a density-fitted unrestricted reference
     - The fitted unrestricted SCF and its gradient are implemented,
       Hartree-Fock and Kohn-Sham through a range-separated hybrid, and MP2
       runs over one. Coupled cluster and a double hybrid over one are
       refused: neither has been validated there
   * - Spin-scaled MP2 (SCS, SOS)
     - The amplitudes enter the response equations, where the two spin cases
       are no longer separable, so the scaled gradient is not the unscaled one
       rescaled
   * - Double hybrid over an open shell
     - Needs an unrestricted MP2 relaxed density and a spin-resolved response,
       neither of which is built. The *energy* is supported: its perturbative
       term is evaluated over the unrestricted orbitals
   * - Meta-GGA or range-separated double hybrid
     - The kernel exists at the GGA rung. A meta-GGA one needs
       :math:`f_{xc}` in :math:`\tau`; a range-separated one needs the response
       operator and the potential derivative at the screened omega. The three
       double hybrids carried here are all GGA-based, so this is reachable only
       by composing your own
   * - Frozen-core double hybrid
     - Not because the blocks are missing -- plain MP2 builds them and takes
       its frozen-core gradient -- but because the perturbative term's
       assembly has not been taught, or validated with, a frozen core over a
       Kohn-Sham operator with its kernel in the response. The *energy* does
       honour ``freeze_core``, so this refuses rather than returning the
       all-electron gradient of a frozen-core energy
   * - Coupled cluster other than closed-shell RI-CCSD and RI-CCSD(T)
     - The gradient exists for fitted, spin-adapted CCSD and CCSD(T) over an
       exact closed-shell reference. Conventional integrals would need the
       two-particle density carried back to the atomic orbitals in four-index
       form

Geometry Optimization
---------------------

- **Optimizer**: DL-FIND, through libdlfind, behind ``MQC_ENABLE_DLFIND`` (off by
  default -- it is LGPL and this program is MIT)
- **Algorithms**: L-BFGS, conjugate gradient, steepest descent
- **Coordinates**: Cartesian, HDLC (internals within each monomer, Cartesians
  between them), DLC
- **Fragmented systems**: MBE and GMBE gradients drive it unchanged. The term list
  is frozen at the starting geometry so distance screening cannot change the energy
  expression mid-run
- **Backends**: any method with a gradient -- xTB, cuEST, terco, and the CPU ab
  initio backend, whose coverage and refusals are the table above. There is no
  optimizer-level restriction on the backend: whatever refuses a gradient
  refuses it on the first step, with its own message
- **Output**: optimized structure, a trajectory, and a machine-readable record of
  the run
- **Conical intersections**: the lowest point where two SA-CASSCF states meet,
  by gradient projection or a penalty function
- See :doc:`geometry_optimization`

Molecular Dynamics
------------------

- **Integrator**: this program's own velocity Verlet, in every build
- **Ensembles**: NVE, NVT, NPH and NPT
- **Thermostats**: Bussi (stochastic velocity rescaling), Langevin, Nose-Hoover
  chains, Andersen and Berendsen, at constant or linearly changing temperature
- **Barostats**: stochastic cell rescaling, Martyna-Tobias-Klein and Berendsen,
  isotropic, for a periodic cell
- **Periodic systems**: a many-body expansion with any method that has a gradient, or
  GFN1/GFN2-xTB on the whole cell (with tblite 0.8.0 or newer)
- **Clusters**: an optional soft wall against evaporation
- **Methods**: any with a gradient, fragmented or not
- **Output**: an extended-xyz trajectory written as the run goes, a restart file
  and a machine-readable summary
- See :doc:`molecular_dynamics`

Hessian Calculations
--------------------

There are two, and the backend picks -- a request that cannot be honoured
analytically is not refused, it falls back.

- **Analytic**, for a restricted Hartree-Fock or Kohn-Sham reference: second
  derivatives without displacing anything, built in the pieces the standard
  decomposition uses (nuclear repulsion, the per-atom perturbation, the
  coupled-perturbed solve, the explicit second-derivative assembly) so it can be
  compared with PySCF's ``hessian.rhf`` and ``hessian.rks`` stage by stage
  rather than only at the end. Taken whenever the calculation is restricted, not
  density fitted, has no coupled-cluster correlation, no continuum solvent and
  no hydrogen caps. MP2 and the double hybrids are on this path too, each
  adding its correlation block to the reference one. See
  :doc:`analytic_hessians` for which functionals qualify and where a double
  hybrid falls back.
- **Semi-numerical** otherwise: central differences of *analytic gradients*,
  ``H[i,j] = (g_j(x_i + h) - g_j(x_i - h)) / 2h``. Only one derivative is taken
  numerically, which keeps most of the digits that differencing energies twice
  would lose.

Why the analytic one is worth having: the finite-difference Hessian costs
``6N+1`` gradient evaluations and inherits each one's convergence noise amplified
by ``1/h``. That amplification lands hardest on the low-frequency modes, which is
where the rigid-rotor harmonic-oscillator partition function is most sensitive,
so the noise ends up in the thermochemistry numbers people quote -- and it makes
a transition-state search unreliable, since that needs one negative eigenvalue
whose sign a noisy near-zero mode can flip.

- **Configurable displacement**: step size for the semi-numerical path
  (default: 0.005 Bohr), ``keywords.hessian.displacement``, honoured on every rank count
- **Hydrogen cap redistribution**: Proper Hessian transformation for capped atoms
- **Units**: Hartree/Bohr²
- **Applications**: Vibrational frequencies, reaction path analysis

Excited States
--------------

Linear-response excitation energies out of a converged reference, asked for
with ``keywords.excited_states`` on an ordinary energy deck -- an excitation
is not a derivative order, so the driver does not change.

- **Two methods**: ``tda``, the Tamm-Dancoff approximation over the **A**
  block alone, and ``rpa``, the full Casida problem through the
  Stratmann-Scuseria-Frisch subspace reduction. Different approximations, not
  two routes to one answer
- **Two manifolds out of a closed shell**: singlets, triplets, or ``both``
  merged into one list ordered by energy with each root's spin recorded
- **References**: restricted and unrestricted, Hartree-Fock and Kohn-Sham,
  from LDA through range-separated hybrid. Range-separated exchange is a
  second attenuated **K** build, never taken from libxc
- **Per root**: excitation energy, excited-state total energy, transition
  dipole and oscillator strength in both the length and the velocity gauge,
  and the leading natural transition orbital weight
- **Refused rather than approximated**: meta-GGA, VV10, a density-fitted
  reference, continuum solvation, a hydrogen-capped fragment, a correlated
  reference, and the cuEST backend. A response operator missing a term still
  converges and its spectrum still looks like a spectrum
- **On terco**: singlets, triplets, unrestricted roots and spin-flip TDA over
  Hartree-Fock, LDA, GGA and global hybrids, in the length gauge; closed-shell
  roots over a density-fitted reference too
- **Spin-flip TDA** (``"method": "sf-tda"``): the states one flip below a
  high-spin unrestricted reference, for diradicals, bond breaking and
  singlet-triplet gaps. Collinear, so exact exchange is the only coupling;
  each state comes with its :math:`\langle S^2\rangle`. No transition
  moments
- **Spin-orbit coupling** (``"spin_orbit": "somf"``, ``"one_electron"`` or
  ``"koseki"``) between the ground state and TDA singlets and triplets of a
  closed shell: couplings in cm\ :sup:`-1` and the spin-orbit-mixed levels,
  over the non-relativistic or the sf-X2C-1e Hamiltonian, with each level's
  oscillator strength and the lowest triplet's phosphorescence: sublevel
  radiative rates and the average lifetime
- See :doc:`excited_states`

Properties
==========

Asked for under ``properties``, beside ``keywords`` rather than inside it: these
change nothing about the energy, so ``driver`` stays ``"energy"``. There are
four.

- **Bonding analysis** -- bond orders and valences over **QUAO**, the
  quasi-atomic orbitals, a basis in which every orbital belongs to one atom. Its
  ``energy_decomposition`` option adds **IEDA**, the intrinsic energy
  decomposition analysis of Del Angel Cruz, Gordon and Ruedenberg: summed over
  that same basis, it reports what each atom contributes on its own and what
  exists only because the atoms are bonded.
  ``properties.bonding_analysis``. Under closed-shell RI-MP2,
  ``properties.density: "relaxed"`` points it, with the charges and bond
  orders, at the relaxed density's natural orbitals.
- **Fukui functions**, the derivative of the density with respect to the electron
  count at fixed nuclei. Three values rather than one, because that derivative
  has a kink at every integer: adding an electron and removing one are different
  questions. Computed over Hartree-Fock or any Kohn-Sham functional, with the
  two ions unrestricted, and condensed onto atoms by a population scheme
  (``population``: ``hirshfeld``, the default, ``chelpg`` or ``mulliken``).
  ``properties.fukui``.
- **Atomic charges**, Mulliken, Lowdin, CHELPG, Hirshfeld or MBIS, partitioning the density the
  calculation already converged -- Hartree-Fock or any Kohn-Sham functional,
  restricted or unrestricted, at no cost beyond the SCF that was going to run
  anyway. The object is the request and ``scheme`` only says how, so
  ``"charges": {}`` is a valid ask. An unrestricted reference also gets Mulliken
  Hirshfeld or MBIS spin populations from ``P_alpha - P_beta``; there is no CHELPG counterpart,
  because that scheme fits the electrostatic potential and the total density
  alone determines it. ``properties.charges``.
- **Intrinsic atomic and bond orbitals** (Knizia's IAO/IBO): basis-set
  insensitive atomic charges, and the occupied orbitals localised into cores,
  lone pairs and bonds with each one's share per atom. Hartree-Fock or
  Kohn-Sham; an unrestricted reference is analysed one spin at a time and
  gets spin populations too. ``properties.intrinsic_orbitals``; see
  :doc:`intrinsic_orbitals`.
- **Natural orbitals**: the occupations of the orbitals that diagonalise the
  most complete one-particle density the method has -- the spin-summed density
  of an unrestricted reference, or the relaxed density of closed-shell
  RI-MP2 -- with two counts of effectively unpaired electrons.
  ``properties.natural_orbitals``; see :doc:`natural_orbitals`.
- **Wiberg bond orders in Lowdin's basis**, ``"scheme": "wiberg_lowdin"``
  under ``properties.bond_orders``: the same sum of squares as Mayer's, taken
  in Lowdin's orthonormal basis. The bare ``"wiberg"`` is refused, since an
  NBO analysis means the natural-atomic-orbital one by it.
- **Mayer bond orders**, over the converged density and the AO overlap:
  ``B_AB = sum_{mu in A, nu in B} (DS)_mu,nu (DS)_nu,mu`` for a closed shell,
  and a spin-resolved sum -- not that expression with the total density -- for
  an open one. Reported per atom pair with the per-atom valence beside it, at
  no cost beyond the SCF. Shaped like ``charges``: the object is the request
  and ``scheme`` only says which definition. ``properties.bond_orders``.
- **Bond orders over fragments**: on a many-body expansion of disjoint
  fragments, both bond-order schemes and the quasi-atomic bond index of
  ``properties.bonding_analysis`` are expanded as the energy is, caps dropped,
  into one matrix for the whole system. At the order that reaches the whole
  system it is the unfragmented matrix. See :doc:`charges_and_bond_orders`.

Charges and bond orders have a second surface as well: the Python interface
reaches both directly, from a closed-shell Hartree-Fock density, for the
trial-partition loop that :doc:`charges_and_bond_orders` describes -- along
with the semi-empirical Wiberg-Mayer bond orders from xTB, which have no deck
surface at all and are a different quantity from the Mayer orders above. The
restriction there is the entry point rather than the schemes, which take a
density matrix and do not care what produced it.

Two more exist as machinery without a user-facing surface: distributed multipole
analysis, and orbital localization (Boys/Foster and Edmiston-Ruedenberg),
used by AFO.

Hydrogen Capping
================

Automatic treatment of broken covalent bonds:

**How it works:**

1. System connectivity analyzed from bond list
2. Broken bonds identified when fragments are extracted
3. Hydrogen caps placed at bond-breaking positions
4. Cap positions computed from original bond geometry

**Gradient/Hessian redistribution:**

- Forces on caps redistributed to original heavy atoms
- Maintains proper derivative continuity
- Transparent to end user - handled automatically

**Placement:**

- One hydrogen per broken bond, whatever the two elements are; every bond is
  treated as single
- The cap sits on the line from the kept atom to the removed one, at
  ``cap_scale`` times the bond length. The default, 1.0, puts it exactly on the
  removed atom; about 0.71 gives a physical C-H distance for a C-C bond

**Or don't cap: adjusted frozen orbitals (AFO).** ``bond_breaking: "afo"`` takes
the other route FMO offers. Rather than terminating the fragment with a hydrogen,
a small model system around the cut bond is built, closed off with hydrogens,
solved and localized, and the orbital sitting on the bond is lifted out of it and
frozen -- so the bond is represented to both sides by the same orbital.

The default is ``"none"``, which refuses a partition that severs a bond
rather than closing it silently. An FMO run takes ``"none"`` or ``"afo"``;
``"caps"`` is refused there as not implemented for that expansion.

Input/Output
============

Input Formats
-------------

A single JSON deck describes the whole calculation:

.. code-block:: json

   {
     "molecules": [{
       "xyz": "system.xyz",
       "molecular_charge": 0,
       "molecular_multiplicity": 1
     }],
     "model": {
       "method": "gfn2"
     },
     "keywords": {
       "fragmentation": {
         "method": "MBE",
         "level": 3,
         "cutoffs": {
           "dimer": 5.0,
           "trimer": 4.0
         }
       }
     },
     "driver": "Gradient"
   }

``driver`` is a string, not an object, and everything that configures a method
lives under ``keywords``. Cutoffs are named by n-mer -- ``dimer``, ``trimer`` --
rather than numbered. See :doc:`input_files` for the complete reference.

The ``.mqc`` keyword format and its ``mqc_prep.py`` generator were removed in
0.2.0; ``mqc_docs/source/input_files.rst`` carries the migration table.

Output Formats
--------------

**JSON results:**

- Per-fragment energies and properties
- MBE/GMBE breakdown by n-mer level
- Fragment distances (for screening analysis)
- Total energy, gradient, Hessian

**Log output:**

- Fragment generation statistics
- Screening statistics (fragments kept/discarded)
- Timing information
- MPI rank information

Parallelization
===============

MPI Parallelization
-------------------

**Hierarchical design:**

- **World communicator**: All MPI ranks
- **Node communicator**: Ranks within physical compute nodes
- **Distribution strategy**:

  - Fragments assigned to node leaders
  - Node leaders distribute to local ranks
  - Load balancing across nodes

**Supported modes:**

- Multi-node calculations
- Single-node multi-core
- Serial execution (for debugging)

Fragment Distribution
---------------------

**Serial mode:**

- Single rank computes all fragments
- Useful for small systems, debugging

**MPI coordinator-worker:**

- Coordinator (rank 0) generates fragments
- Workers receive fragment assignments
- Results aggregated on coordinator

**Unfragmented calculations:**

- Direct calculation on rank 0
- No MPI overhead for single-molecule systems

Configuration Options
=====================

Everything below is JSON, and everything that configures a method lives under
``keywords``. The full reference is :doc:`input_files`; this is the shape.

.. code-block:: json

   {
     "keywords": {
       "scf":      {"maxiter": 100, "tolerance": 1e-8, "guess": "sad"},
       "dft":      {"grid_level": 3, "screening_tolerance": 1e-12, "block_size": 512},
       "cc":       {"maxiter": 50, "spin_adapted": true},
       "hessian":  {"finite_difference_displacement": 0.001},
       "pcm":      {"method": "cpcm", "dielectric": 78.4},
       "fragmentation": {
         "method": "MBE",
         "level": 3,
         "cutoffs": {"dimer": 5.0, "trimer": 4.0}
       }
     }
   }

Fragmentation Cutoffs
---------------------

Per-level distance cutoffs in Angstrom, under
``keywords.fragmentation.cutoffs``. Keys are either the n-mer name or the level
as a decimal string -- ``"dimer"`` and ``"2"`` mean the same level, and one
object may mix the two spellings:

.. list-table::
   :header-rows: 1
   :widths: 20 30 50

   * - Level
     - Name
     - Note
   * - 2
     - ``dimer``
     -
   * - 3
     - ``trimer``
     -
   * - 4
     - ``tetramer``
     -
   * - 5
     - ``pentamer``
     -
   * - 6
     - ``hexamer``
     -
   * - 7
     - ``heptamer``
     -
   * - 8
     - ``octamer``
     - The highest level distance screening covers

**Behavior:**

- Negative or zero cutoff = no screening for that level
- Missing cutoff = no screening for that level
- Monomers (1-body) always included regardless of cutoffs

.. note::

   The ``%block ... end`` keyword format these options were once written in went
   away with the ``.mqc`` reader in 0.2.0. A deck written that way is refused by
   the schema validator before the reader sees it;
   ``mqc_docs/source/input_files.rst`` carries the migration table.

System Requirements
===================

**Supported platforms:**

- Linux (primary target)
- macOS (tested)
- Windows (via WSL)

**Compiler requirements:**

- Modern Fortran compiler (gfortran 11+, Intel ifort/ifx); nvfortran and
  LLVM Flang without tblite. ``-DMQC_ENABLE_SERIAL=ON`` builds without OpenMP,
  MPI and tblite, for a compiler that cannot yet build those
- A C compiler, which CMake's project setup requires. The default integral
  library, libfint, is all Fortran
- CMake 3.22+

**Dependencies:**

- MPI library (OpenMPI, MPICH, Intel MPI)
- BLAS/LAPACK
- libfint and libxc, for the CPU ab initio backend
- tblite (for XTB methods, on by default)
- Optional: simple-dftd3 and dftd4 (dispersion), DL-FIND (optimization),
  CREST (conformers), HDF5 (checkpoints), cuEST and terco (GPU)

**Memory considerations:**

- Fragment count scales combinatorially with system size
- Distance screening reduces memory footprint
- Large systems (>20 monomers) may require HPC resources

Limitations and Future Work
============================

Current Limitations
-------------------

Each of these is a refusal by name unless it says otherwise. A deck that asks
for one gets an error naming what is missing, not a number from a formula that
does not apply.

1. **Relativistic Hamiltonians**: scalar relativity only, through
   ``model.relativistic: "sfx2c1e"``: energies and gradients. Spin-orbit coupling exists only as a state
   interaction between TDA roots (:doc:`excited_states`); there is no
   two-component X2C, and no ZORA or DKH; each is refused by name. The second
   derivative of the X2C Hamiltonian, and property operators in its picture,
   are not built
2. **Open-shell correlation**: unrestricted MP2 has one gradient, RI-MP2 over
   an exact reference (``czt_uri_mp2_gradient``), which is also what a Hessian
   of it differences. It matches differences of PySCF's fitted unrestricted
   MP2 energy to :math:`1.4\times10^{-9}` hartree/bohr on the hydroxyl and
   methyl radicals and triplet oxygen. Conventional unrestricted MP2, RI-MP2
   over a fitted unrestricted reference, the spin-scaled variants and the
   double hybrids still need a restricted reference for their derivatives. Coupled
   cluster takes an unrestricted reference, but density-fitted coupled cluster
   does not. An unrestricted SCF can be density-fitted, Hartree-Fock or
   Kohn-Sham, energy and gradient; MP2 runs over that fitted reference, and
   coupled cluster and a double hybrid do not. An open-shell double hybrid has
   an energy and no gradient
3. **Multireference dynamic correlation**: CASSCF and ORMAS-SCF give the
   reference, and the one correction on top of it is single-state strongly
   contracted NEVPT2 (``keywords.mcscf.pt2``), energy only. There is no
   CASPT2, partially contracted or quasi-degenerate NEVPT2, or MRCI; NEVPT2
   on a state average, on an ORMAS space, or with a gradient is refused. The
   multiconfigurational path also needs an even electron count, because it
   starts from a closed-shell SCF. State averaging is singlets only
4. **Local and explicitly correlated methods**: DLPNO-MP2 is a closed-shell
   energy (:doc:`dlpno_mp2`), with no gradient and not for fragments. There is
   no local coupled cluster, so that is canonical and scales like it. The F12
   methods are closed-shell energies
5. **Derivatives that do not exist**: there are no nuclear gradients for
   coupled cluster beyond closed-shell RI-CCSD(T), spin-scaled MP2, excited states,
   or NEO. There is also no CASSCF Hessian, single-state
   or averaged. The gradient table above gives the full list. An excited-state
   ``Gradient`` deck is refused by the reader
6. **Analytic second derivatives**: restricted references only, and within
   those, everything except density fitting -- so Hartree-Fock, LDA, GGA,
   meta-GGA, hybrids, range-separated hybrids, the VV10 ``-V`` functionals, MP2
   and the GGA double hybrids are covered, and any open shell is not. What is
   not covered falls back to the semi-numerical path rather than failing. That
   includes a deck with D3/D4 dispersion on, since neither library supplies
   second derivatives. The grid response is omitted, as it is in the reference
   this is checked against. Agreement with PySCF is 1e-8 at STO-3G and loosens
   to 2e-5 on cc-pVDZ for a functional, which is quadrature rather than the
   derivatives -- worth 0.16 cm-1 at worst. See :doc:`analytic_hessians`
7. **Wavefunction stability**: restricted references only, and only the
   real singlet (RHF to RHF) instability. Triplet (RHF to UHF) and complex
   instabilities are not looked for
8. **SCF convergence aids**: there is no damping and no Fermi smearing (xTB has
   its own electronic temperature). The second-order SCF runs restricted and
   unrestricted (the latter over the direct build only), and refuses a
   continuum solvent or a frozen-orbital projector rather than approximating
   either. All the aids are CPU-path: the
   cuEST backend refuses every accelerator but ``diis``, and refuses
   ``level_shift``, by name. See :doc:`scf_convergence`
9. **Embedded fragment methods** (FMO, EE-MBE): energies only and closed
   shell. Under FMO and EE-MBE a fragment can be solved with Hartree-Fock,
   restricted Kohn-Sham, or the MP2 family. Double hybrids and coupled cluster
   are refused there, as is MP2 across an AFO cut. PIEDA is FMO only. See :doc:`fmo`
10. **GPU backends**: cuEST covers Hartree-Fock and Kohn-Sham energies and
    gradients. terco covers Hartree-Fock and Kohn-Sham energies and gradients,
    density fitting, RI-MP2 and double-hybrid energies, with their gradients
    and analytic Hessians for a closed shell, closed-shell RI-CCSD
    and RI-CCSD(T) energies and gradients, analytic Hartree-Fock and Kohn-Sham
    Hessians with infrared intensities and Raman activities, excited states
    (singlets, triplets, unrestricted roots, spin-flip TDA), shieldings,
    Fermi-contact couplings, the static polarizability in Cartesian shells,
    continuum solvation and Fukui indices. Exact MP2, conventional coupled
    cluster, an open-shell RI-MP2 gradient, spin-orbit
    coupling of excited states and ECPs are CPU only. See `Ab Initio (GPU)`_ above

..
   Hidden until the feature is announced:

   11. **EFP**: an EFP run covers systems made entirely of effective fragments. A
       mixed quantum/EFP system is refused. The gradient is analytic;
       Hessians and optimizations are refused

11. **Periodic boundaries**: a plain many-body expansion with a dimer cutoff, or xTB
    on the whole cell; energies, gradients and dynamics only. No k-points, and no
    lattice sums under the expansion
12. **Dynamics**: barostats scale the cell without changing its shape; no
    constraints on bonds to hydrogen, no biasing potential, and no isotopes -- every atom has its
    standard atomic mass
13. **Polarizabilities**: the static one is a deck property for closed-shell
    Hartree-Fock and Kohn-Sham (:doc:`polarizability`). The dynamic one, at
    imaginary frequencies, is computed internally and no deck can ask for it;
    at real frequencies it is not implemented

Planned Features
----------------

1. **Additional QC methods**:

   - Coupled-cluster gradients over conventional integrals
   - Density-fitted unrestricted coupled cluster. The conventional path takes an
     unrestricted reference; the fitted one does not, because its three-index
     block carries no spin blocks, and a deck asking for both is refused rather
     than given the restricted answer built from the alpha orbitals
   - The unrestricted gradient of conventional MP2, of RI-MP2 over a fitted
     reference, and of a double hybrid. RI-MP2 over an exact unrestricted
     reference has one
   - Quasi-degenerate NEVPT2 on a state average, and a NEVPT2 gradient.
     Single-state SC-NEVPT2 energies exist; CASPT2 is the other candidate
   - Excited-state gradients. The Z-vector pieces mostly exist; the assembly
     does not
   - Gradients and open shells for the F12 methods

2. **Second derivatives beyond a restricted reference**: unrestricted
   Hessians, and correlated ones over a density-fitted reference. The
   Kohn-Sham, MP2 and double-hybrid ones are built and wired to
   ``driver: Hessian``, as are fitted Hartree-Fock and fitted Kohn-Sham; what
   remains is an open shell, a fitted range-separated hybrid, and a fitted
   reference under conventional MP2 or coupled cluster. RI-MP2 and a double
   hybrid with a fitted perturbative term are analytic over a fitted
   reference. See :doc:`analytic_hessians` for the table and for the four
   double-hybrid cases that still fall back

3. **Fragment methods**: gradients and open-shell fragments under FMO and
   EE-MBE, and coupled cluster as a fragment method

4. **Advanced dynamics**:

   - Bond constraints
   - Barostats that change the shape of the cell
   - Trajectory analysis

5. **Property calculations**:

   - Frequency-dependent polarizabilities as a deck property
   - NMR chemical shifts

Performance Notes
=================

**Fragment screening impact:**

For a 20-water cluster with cutoffs ``2=5.0, 3=4.0``:

- Without screening: ~8,000+ fragments
- With screening: ~500-1,000 fragments (depends on geometry)
- Speedup: 5-10x reduction in compute time

**Scaling characteristics:**

- MBE(2): O(N²) fragments
- MBE(3): O(N³) fragments
- GMBE: Intersection enumeration can be expensive for large max_intersection_level
- Distance screening: Linear cost, high benefit

**Best practices:**

1. Use distance screening for systems but check for convergence of correction energies
2. Start with lower fragmentation levels (MBE(2) or MBE(3))
3. For overlapping systems, use GMBE(2) with controlled intersection depth
4. Profile with small test systems before production runs

Acknowledgements
================

Metalquicha builds on several external projects, without which much of the above
would not exist:

- **cuEST** -- the GPU quantum chemistry engine behind the ``cuest`` backend,
  `NVIDIA cuEST <https://developer.nvidia.com/cuda/cuda-x-libraries/cuest>`_.
  All GPU Hartree-Fock and Kohn-Sham energies, gradients and the PCM continuum
  are assembled from its APIs.
- **tblite** -- the semi-empirical engine behind the XTB methods,
  `tblite <https://github.com/tblite/tblite>`_, providing GFN1-xTB and GFN2-xTB.
- **DL-FIND** -- the geometry optimizer behind the ``Optimize`` driver,
  `DL-FIND <https://www.chemshell.org/dl-find>`_, reached through
  `libdlfind <https://github.com/digital-chemistry-laboratory/libdlfind>`_.

We are grateful to their authors and maintainers.
