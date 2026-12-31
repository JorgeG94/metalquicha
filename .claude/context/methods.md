# Methods: what each one is, and what it refuses

Semi-empirical through coupled cluster, the terco backend, effective core
potentials, analytic derivatives, and continuum solvation. Read from `AGENTS.md`, which says when.

## Semi-empirical

Semi-empirical, via tblite:

- `GFN1` - GFN1-xTB (faster, older parametrization)
- `GFN2` - GFN2-xTB (recommended, more accurate)

## Cenzontle, the CPU ab initio backend

Ab initio on the CPU is **cenzontle** (`backends/cenzontle/`, modules `mqc_czt_*`,
built by `-DMQC_ENABLE_CZT=ON`) -- named for the bird of four hundred voices,
because one backend speaks HF, DFT, MP2, CC, MCSCF, EFP and SAPT.

It is **not** a wrapper around an integral library, which is why it stopped
being called `libcint`. The integrals come from **libfint**, an all-Fortran port
of libcint, so there is no C compiler and no second integral backend. libfint
exports the `libcint_fortran` module and the `libcint_*`/`LIBCINT_*` symbols
under libcint's own spelling, and sources under `backends/cenzontle/` `use` it
directly. Those spellings are libfint's export names and are left alone; only our
own names are `czt`. libfint's own test suite checks it against libcint value for
value, so this repository does not build against libcint. ECP integrals exist
only in libfint. `mqc_czt_ecp` calls the whole-molecule ones
(`libcint_ecp_mol_*`), 30 to 160 times faster than libfint's shell-pair ones;
they take r exponents 0 to 4 as a file tabulates them, and the molecule builder
refuses the rest.

**A libcint shell is not one contraction.** Consecutive columns of a basis over
the same exponents become one shell with `NCTR_OF` > 1, and `shell_dim` counts
all of them. Code that acts on the components of one `l` loops over
`subshell_layout`, not over `nbas`. The EFP rotation and its AO-order maps did
not, and refused cc-pVDZ (p) and cc-pVTZ (d) while every Pople set passed.

## Effective core potentials

**A valence-only basis without its ECP is refused where molecules are built**
(`check_basis_has_its_ecp`), so a new path that builds its own molecule gets the
check for free if it goes through `build_czt_molecule`. The mark is the
`ecp_electrons` entry beside the shells, and Basis Set Exchange leaves it out of
def2-mTZVP and def2-mTZVPP: their heavy elements are the same def2 valence
shells, so `element_needs_ecp` names those two sets itself. A set added to the
bundle later needs the same look.

**An ECP has an analytic gradient and no analytic Hessian.** Its first
derivative enters every gradient through `mqc_czt_gradient` and nowhere
else, in one of two ways that must not be mixed. With matrices,
`one_electron_deriv` with `DERIV_NUC` adds `<nabla mu|U|nu>` over every
centre, and `nuclear_attraction_deriv_at` adds one atom's potential to that
atom's `-Z/r`. Rows of functions on the potential's own atom are missing from
both, and cancel when a derivative is put together from the two; neither is
right alone. Contracted, `core_potential_gradient` adds everything for a
density, and goes with `DERIV_CHARGES` and `hellmann_feynman_gradient`, which
know no potential. A gradient that calls `iprinv_deriv_at` directly carries
none. The Hessian's
first-order pieces go through them too (`add_hcore_deriv` in
`mqc_czt_hessian`), and `nuclear_repulsion_hessian` takes the molecule's
charges, not atomic numbers. libfint has second derivatives
(`libcint_ecp_mol_hessian`) and no Hessian here calls them yet, so every analytic
Hessian is skipped when `mol%necpbas > 0` and the semi-numerical path
differences the gradient instead; `ecp_refuses_derivatives` is the backstop
inside each Hessian routine. MCSCF, SAPT, EFP, MakeFP, FMO and EFMO refuse a
potential in the schema (`check_ecp_supported`): only `run_czt_hf` passes one
to the molecule builder, and a new entry point that builds its own molecules
belongs on that list until it does too.
**Test with the heavy atom late in the atom list**: `LIBCINT_ATOM_OF` indexes a
`bas` row directly while the `env` slots want `+ 1`, and confusing the two made
`ecp_on_atom` right for the first three atoms only, which every molecule with
its heavy atom first passes.

## Scalar relativity (sf-X2C-1e)

**It is a stored core Hamiltonian and nothing else.** `apply_sfx2c1e`
(`mqc_czt_x2c`) puts the matrix on `mol%relativistic_hcore`, and
`molecule_core_hamiltonian` returns it whenever it is allocated, so every
consumer of `core_hamiltonian` -- SCF, MP2, CC, the SCF inside an MBE fragment --
is relativistic with no change of its own. `molecule_kinetic` stays
non-relativistic; anything that splits `core - T` into a potential with it (the
RHF energy breakdown) is wrong under X2C, so it is skipped or refused.
**The kinetic part of the X2C matrix is `mol%relativistic_kinetic`**, set with
it: `L^T T S + S^T T L - S^T T S` over the large and small components of the
electronic solutions, through the same renormalisation, so `relativistic_hcore`
less it is `L^T V L + S^T W S / 4c^2`. These are the Dirac kinetic energy (rest
energy removed) and the nuclear attraction: on the 1s of Zn 29+ they give the
closed forms `c^2 (g - 1) + Z^2/g` and `-Z^2/g`, where `molecule_kinetic` on the
same state is 26 hartree high. The kinetic bond orders use it, which is what
let the bonding tables run under X2C. The energy resolution still does not: it
needs the attraction to each nucleus separately, `R^T (V_A + X^T W_A X / 4c^2)
R`, and neither `W_A` nor `X` and `R` are kept. `atom_subset` builds fresh molecules, so the SAD guess and the
projection guesses are non-relativistic, which only costs SCF iterations.
`run_czt_hf` is the only caller of `apply_sfx2c1e`; the schema
(`check_relativistic`) refuses every path that builds its own molecules, on the
same list as the ECP one, and a new such path belongs there too. **Decide on
the parsed value, not the spelling**: the first version matched `"fmo",
"efmo"` and let EE-MBE (which also solves fragments in `mqc_czt_fmo`) through,
matched `"gfn2"` and let `"xtb-gfn2"` through, and never looked at
`keywords.neo`; all three ran non-relativistic without a word. The fragment
check now goes through `parse_fragmentation_method` and allows MBE and GMBE
only, and `is_semiempirical` asks both method parsers, because each misses a
spelling the other takes.

The construction is PySCF's `x2c._x2c1e_get_hcore` with `xuncontract=True`,
step for step, through its metric-inverse-root fallback because pic has no
`sygv`. **The speed of light is the one surprise**: PySCF's
`lib.param.LIGHT_SPEED` is 137.03599967994, not CODATA 2018's 1/alpha, which is
4.4e-9 relatively and moves HI/STO-3G by 9.6e-7 Eh; a reference must set
`lib.param.LIGHT_SPEED = 1/7.2973525693e-3` (`gen_cpu_validation.py` does).
With that, HBr/cc-pVDZ agrees to 4e-11 from HF through CCSD(T), and HI/STO-3G
to 5e-10. W = <p.Vp> is libfint's `libcint_1e_pnucp_*`, exported for this in
JorgeG94/libfint#28 and first released in libfint v0.10.0.

**The gradient replaces both halves of dh/dR.** `sfx2c1e_hcore_gradient`
returns the whole `sum D dh_X2C/dR` -- Hellmann-Feynman and basis-function
terms together -- so `core_hamiltonian_gradient` (`mqc_czt_gradient`) calls it
alone when `relativistic_hcore` is allocated, and the Hellmann-Feynman and
`dT + dV` terms otherwise. **Every gradient contracts its density with dh/dR
through that one routine**, reference and relaxed alike; a new one must too,
or it is silently non-relativistic (the MCSCF gradients still assemble their
own, and are refused under X2C). It is the derivative of PySCF's
`sfx2c1e_grad.gen_sf_hfw` taken in reverse: the density goes back through the
decoupling once, giving one weight matrix each for dS, dT, dV and dW, and the
integrals are contracted shell pair by shell pair. The matrix work is then
O(n^3) whatever the atom count, and the coupling's degenerate denominators
never arise: only the positronic rows contribute. It needs libfint's
`ippnucp` and `ipprinvp`, exported for it in the same libfint PR. MP2
gradients (conventional, RI, unrestricted RI), RI-CCSD, RI-CCSD(T) and double
hybrids carry it, each pinned on HBr. **A fitted route is 4e-7 to 1e-6 from its
reference with or without X2C** (the program fits the Z-vector operator, the
reference does not), so do not hold one to the exact-integral bound. **An MPI run takes any Hessian as displaced gradients** without
telling the bridge, so a gradient allowed there allows its Hessian: pin both.
**Do not difference X2C total energies for a reference**: rounding in a heavy
atom's X2C energy scatters HBr's differenced gradient by 6e-9 to 4e-8 at any
step. Difference the correlation energy alone (good to 2e-10) on top of an
analytic mean-field gradient. Measured: HF, PBE,
B3LYP, UHF and CH3I gradients within 2e-10 of PySCF. **A DF reference is not
in the suite** because the non-relativistic DF-HF gradient of HBr is already
2.2e-8 from PySCF (with nothing relativistic in it), past the 1e-8 bound.

**Properties: far from the nucleus is fine, at the nucleus is not.** The dipole
carries no picture change, and against PySCF's `picture_change=True` that is
9e-7 au on HBr and less on HI, CH3I and TeH2; ChElPG and PCM take the potential
as far out. An electric field gradient, contact density or hyperfine coupling
needs the transformed operator before it may be reported. The other trap is a
non-relativistic *reference*: Hirshfeld's free atoms, refused for the charges
and, since they are reached by a second road, for the Fukui indices.

TDA and RPA excited states run on X2C orbitals unchanged. PySCF's `.sfx2c1e()`
response pins closed-shell TDA (the TeH2 spin-orbit deck), RPA singlets (HBr)
and unrestricted TDA (TeH2+); spin-flip TDA has no X2C reference and the
bridge refuses it by name. Lifting a refusal for one response method lifts it
for all of them, so add a reference per method, not per Hamiltonian. The
transition moments, like the spin-orbit operator, are the non-relativistic
operators (no picture change), as in PySCF.

## Method by method

The methods:

- `HF` - restricted and unrestricted; direct, in-core, or density-fitted
  **Apply `J^-1` as `J^-1/2` twice; never form it.** The product carries the
  metric's whole condition number into the answer: HI in def2-sv(p)-jkfit had a
  gradient off by up to 7e-9 hartree/bohr, a different amount for each BLAS
  kernel, which looked like a bad reference. Applied twice it is 2e-11.
  The unrestricted fitted build is `build_fock_df_uhf`: the restricted
  `build_fock_df` called once for J on the total density and once per spin
  for K, with each spin density's eigenvectors standing in for orbitals, so
  it is right for a guess or a mixed density too. Always the dense tensor.
  Coupled cluster and a double hybrid over a fitted unrestricted reference
  are refused by name; a range-separated open-shell gradient is refused
  fitted or not.
  **ROHF and ROKS are `model.restricted_open`, and run inside `run_czt_uhf`**
  (`restricted_open=`): the two spin Fock matrices are built as for UHF, then
  replaced by Roothaan's effective matrix (`roothaan_fock`), diagonalised
  once, with the DIIS error taken against the total density. After
  convergence each spin's orbitals are rotated to diagonalise that spin's own
  Fock matrix within its occupied and virtual blocks. **That rotation is why
  nothing downstream knows about ROHF**: the result is shaped as an
  unrestricted one, and `C_occ eps C_occ^T` is then `D F D` per spin, whose
  sum is the ROHF energy-weighted density, so the UHF gradient is the ROHF
  gradient unchanged. It also means **alpha's first `n_beta` orbitals are not
  the doubly occupied ones** -- alpha's occupied block mixes closed and open
  -- so project with `D_b` and `D_a - D_b`, never by orbital index. Anything
  that assumes a diagonal Fock matrix across occupied and virtual (MP2, CC,
  double hybrids, TDDFT) is refused in the bridge; GDM and the second-order
  SCF are refused in the driver. OH under a pure functional does not
  converge, here or in PySCF: its open orbital is one of a degenerate pair.
- `DFT` - restricted and unrestricted Kohn-Sham over libxc, through
  `model.functional`. LDA through double hybrid, including range-separated
  hybrids, whose long-range exchange needs the direct build
- `MP2`, `SCS-MP2`, `SOS-MP2`, `RI-MP2` - restricted, or unrestricted as an
  energy only (`run_czt_ump2`, `run_czt_uri_mp2`, exact or fitted reference;
  frozen orbitals are counted per spin). Gradients and Hessians are RHF only,
  with one exception: **RI-MP2 over an exact UHF reference has an analytic
  gradient**, `czt_uri_mp2_gradient` in `mqc_czt_uri_mp2_gradient`, and its
  Hessian is that gradient differenced. It is written from the Hylleraas
  functional per spin, not translated from the closed-shell routine, and its
  header states the functional. Three things to know: the coupled-perturbed
  operator is `response_product_uhf`, exact and integral-direct, so a fitted
  reference is refused rather than given the wrong operator; the Z-vector
  solve is a Galerkin Krylov one and not conjugate gradients, because **an
  unrestricted reference is often a saddle** (triplet water in 6-31G is) and
  its gradient is still defined; and the reference's two-electron term and
  the cross term come from one `two_electron_gradient` call, the relaxed
  density going in as `response` (RI-MP2 over exact RHF does the same).
  PySCF has no analytic gradient for its fitted unrestricted MP2, so the
  validation references are its energy differenced and extrapolated
  (`pyscf_uri_mp2_gradient` in the generator), good to 1e-9. **Central
  differences at 1e-3 bohr are 3e-7 off on a stiff bond**: extrapolate
  before concluding a gradient is wrong.
  Analytic Hessians: MP2 and RI-MP2 over an exact RHF reference (frozen core
  allowed), and a double hybrid's perturbative term, fitted when
  `model.aux_basis` is named (`mqc_czt_ri_mp2_hessian`, no four-index array).
  RI-MP2 also over a density-fitted reference (`ref_aux` to
  `ri_mp2_correlation_hessian`, added to `df_rhf_hessian`): the block reaches
  the reference's operator in five places -- `t1_batch`, `t1x_stack`,
  `skeleton_matrices`, `solve_response` and `pass1_reference_share` -- and
  each has a fitted branch through `df_operator_t`. **A sixth use of the
  reference's integrals needs a fitted branch too**, or the Hessian is that of
  no energy. A double hybrid over a fitted Kohn-Sham reference takes the
  same branches with `xc`. SCS/SOS, conventional MP2 over a fitted reference,
  and a frozen-core double hybrid take the semi-numerical path. See
  `mqc_docs/source/analytic_hessians.rst`.
  **A double hybrid's Hessian spends its time on the functional, not on
  MP2**, and three of its kernel routines ran one perturbation at a time or
  on one thread: `ks_dl_pair_kernel` made two passes over the grid per
  Cartesian coordinate per density, `xc_kernel_deriv` and
  `xc_potential_hessian` were serial. On 1,3,5-trifluorobenzene, B2PLYP in
  6-31G, ladder A was 195 s of a 343 s run on four threads, and 75 s on
  fifty-two. `ks_dl_pair_kernel_many` takes every perturbation in two passes
  (`xc_kernel_apply_many`, `xc_kernel2_apply_many`), and the other two are
  threaded over grid blocks as their siblings `xc_potential_deriv` and
  `xc_hessian` already were: 47 s and 164 s, the Hessian the same to 1e-11.
  The conventional (not RI) double-hybrid Hessian still calls
  `ks_dl_pair_kernel` in a loop. **The nuclear responses are solved once**: the
  reference's Hessian returns its first-order orbitals (`mo1=`) and
  `ri_mp2_correlation_hessian` takes them (`mo1_in=`) in place of its own
  solve, for RI-MP2 and for a fitted double hybrid alike. That is right only
  because both solves had the same equations, operator and tolerance; the
  conventional MP2 block solves at 1e-13 where the reference solves at the
  deck's tolerance, so it does not share; a range-separated double hybrid
  never reaches the analytic path. `test_mqc_ri_mp2_hessian_dh` holds the
  shared block to the block's own solve, and `test_mqc_xc_hessian` holds the
  threaded kernel routines to one thread -- **ctest and the validation runner
  both run one thread**, so nothing else exercises a parallel region. **Read the phase lines before assuming
  which method a slow Hessian is**: plain RI-MP2 on the same molecule has a
  ladder A of 3 s.
  **Density-fitted Hartree-Fock and Kohn-Sham have their own analytic
  Hessian** (`df_rhf_hessian`, which takes an optional `xc`, with the fitted
  terms in `mqc_czt_df_hessian`): it differentiates the fitted energy as
  written, shares `rhf_hessian`'s one-electron terms and assembly, and reaches
  the response solver through one optional argument, `fit`. Under a functional
  the fitted terms take its exchange fraction and the kernel is added by
  `response_xc_kernel`, the same routine the unfitted operator calls; a
  range-separated hybrid is declined. **Do not check a Kohn-Sham Hessian
  against differenced gradients**: the gradient carries the grid's response
  and the Hessian holds the grid fixed, which is 4e-4 on water and looks like
  a bug. The reference is PySCF's
  `df.hessian` with `auxbasis_response = 2`; at 1 the fit's second-order
  response is missing and it is 1e-4 off. The fitted terms are written
  twice: `df_two_electron_derivatives` in the module is what runs, and
  `dense_two_electron_derivatives` in `test_mqc_czt_df_hessian` is the
  formulas as written, one full array per perturbation. **Change the dense
  one first and make the other agree** -- the test holds them to 1e-9, which
  is every sign and index convention at once. The solver's operator is `df_response_mo`, in the MO
  basis, and only the virtual-occupied block of what it returns is read by
  the solve and only the occupied-occupied block by the assembly.
- `DLPNO-MP2` - closed-shell energy only, `run_czt_dlpno_mp2` in
  `mqc_czt_dlpno_mp2`, also the PT2 of a double hybrid with a
  `keywords.correlation.local` block. It is `METHOD_TYPE_MP2` with
  `corr%local%enabled`, not a method type of its own. Four things to know:
  - **`accuracy: exact` is the test that matters.** With every threshold at
    zero the energy is canonical RI-MP2 to 1e-12, through all of the local
    machinery. A change that breaks this is wrong, however small the change.
  - **The reference at finite thresholds is
    `tools/cpu_validation/dlpno_mp2_reference.py`**, the same choices written
    again in dense arrays. Another program's DLPNO-MP2 agrees to the error of
    the approximation and no better. Change the script with the method.
  - **PySCF's Boys localisation is not a reference for ours.** `pyscf.lo.Boys`
    stopped 2.8 bohr^2 above the minimum on methanol from every start, and the
    truncated energy moved 3e-6; it looked like a bug here. The
    script has its own Jacobi rotations.
  - A pair's domains are sets of atoms, so they jump: a deck whose overlap or
    charge sits beside a threshold has two energies. The generator refuses to
    write a case with a margin under 1e-3.
  A correlation fitting set of its own (`keywords.correlation.aux_basis`) over
  a fitted reference is an energy only: the relaxed density is written for one
  set. See `mqc_docs/source/dlpno_mp2.rst`.
- `NEO-HF` - nuclear-electronic orbital Hartree-Fock: `keywords.neo` with
  `quantum_nuclei` (0-based indices or symbols) and `nuclear_basis` (default
  `pb4-d`, from `basis_sets/neo/`) gives the named protons orbitals of their
  own; closed-shell HF or DFT, with `epc` (`17-1`/`17-2`) adding the
  electron-proton correlation functional. Validated against PySCF-NEO
  (github.com/theorychemyang/pyscf); see `mqc_docs/source/neo.rst`
- `CCSD`, `CCSD(T)`, `RI-CCSD`, `RI-CCSD(T)` over an open shell - UHF
  reference, exact integrals, energy only. Fitted, `mqc_czt_ucc`: spatial
  orbitals of each spin, the singles absorbed into the integrals (T1-dressed),
  so the terms do not line up one for one with PySCF's `uccsd`. Conventional,
  the spin-orbital `mqc_czt_cc`, which itself still refuses `aux` with beta
  orbitals. **Check a term against
  `tools/cpu_validation/uri_ccsd_reference.py`**, brute-force spin orbitals
  over the same fitted integrals, and not against conventional UCCSD, which is
  1e-4 away. `gemm_tiled` opens a parallel region a call, so batch before
  calling it: one virtual at a time, the ladder spent its time in barriers.
- `CCSD`, `CCSD(T)`, `RI-CCSD`, `RI-CCSD(T)` - RHF reference, spin-adapted
  (spatial orbitals) by default. `keywords.cc.spin_adapted: false` selects the
  spin-orbital formulation instead; the two are exact for a closed shell and
  agree to machine precision, so that flag chooses how a number is computed and
  not which number. Spatial is the default because it is roughly sixteen times
  smaller and several times faster.
  **Analytic gradient: RI-CCSD and RI-CCSD(T) only**, closed shell over an
  exact reference, frozen core allowed (`mqc_czt_ri_ccsd_gradient`). The Lambda equations
  (`mqc_czt_rcc_lambda`) and the densities (`mqc_czt_rcc_density`) are PySCF's
  term for term, written with `contract` from `mqc_tensor_contract` so each
  line carries the reference's index string. The two places that dominated
  have been rewritten by hand and the rest left readable: the all-virtual
  block of the two-particle density, and the triples' terms. The gradient
  prints its phases; **read them before optimising anything else** -- a Lambda
  iteration already costs what an amplitude iteration does.
  The relaxation and assembly are `relaxed_fitted_gradient`, shared with
  the RI-MP2 gradient. PySCF has no fitted CCSD gradient, so the reference is
  `tools/cpu_validation/ri_ccsd_gradient.py`, itself held to finite
  differences. Conventional integrals, open shells and a fitted reference are
  refused by name. (T) enters as three sets of terms from
  `mqc_czt_rcc_triples_terms` -- sources in the Lambda equations, a diagonal
  on the one-particle density, additions to the two-particle density -- built
  one set of three virtuals at a time, as the energy is, at two and a half
  to four and a half times the energy's cost (a water tetramer and adenine,
  both in cc-pVDZ). **(T) is not invariant to a
  rotation among the occupied orbitals or among the virtuals**, so the
  gradient takes the off-diagonal relaxed density in those blocks from the
  Lagrangian, divided by the orbital-energy gap, and skips degenerate pairs;
  using the amplitudes' value there is right for CCSD and wrong for (T).
- **Conical intersection search** (`optimization.target:
  "conical_intersection"`, SA-CASSCF only): DL-FIND's `imultistate` 1 and 2,
  through `evaluate_state_pair` in `mqc_geometry_optimizer`.
  - **It carries the CASSCF orbitals from step to step; an ordinary
    optimization does not.** From a fresh RHF each time, two geometries 0.001
    Bohr apart gave energies 8 mHartree apart, alternating, and L-BFGS never
    converged. PySCF from its own fresh start stayed on one solution, so this
    does not show up in a single-point comparison.
  - `h_IJ` is taken without its CSF term, which is proportional to the gap and
    is not translationally invariant. `divide=.false.` skips the refusal of a
    degenerate pair, which stays for anyone asking for `d_IJ`.
  - DL-FIND's own `gp_c3 = 1`, `gp_c4 = 0.9` scale the seam part of the
    gradient by 0.1, so a tolerance on it means ten times that. The bridge sets
    `c3 = 10`.
  - For the penalty, DL-FIND passes a coupling array of **one** element with
    `nvar` as its length. Writing to it corrupts the heap.
  - DL-FIND ends the process, rather than returning, for damped dynamics and
    for a declared `nzero`; the adapter refuses both first.
  - The reference is `tools/sa_casscf/meci_ref.py`. Without `--optimize` it
    evaluates the conditions at a geometry we found, from its own fresh start.
- `NEVPT2` - `keywords.mcscf.pt2: "nevpt2"`, strongly contracted, single
  state, energy only (`mqc_czt_nevpt2`, densities in `mqc_nevpt_densities`).
  It transliterates PySCF's `mrpt/nevpt2.py` class by class, and every class
  agrees with it to 1e-10 on water CASCI(4,4)/6-31G. **Its densities are raw
  operator products**, `dm2 = <E_pq E_rs>` and `dm3 = <E_pq E_rs E_tu>`:
  `mqc_rdm`'s `d` has `delta_qr D_ps` taken off, and mixing the two
  conventions is wrong by terms that look like a small, plausible number.
  The four-particle density enters only contracted with `(pq|rs)` (`f3ca`,
  `f3ac`), so the eighth-rank array is never formed; `test_mqc_czt_nevpt2`
  checks all of them through `sum_t E_tt = N` against an unsymmetric made-up
  tensor, which is what catches a transposed index. PySCF's own
  `fci.direct_spin1.contract_1e` symmetrises its operator, so it is not
  `E_pq |Psi>` and cannot serve as a reference for one. The orbitals are
  canonicalised (generalised Fock over core and virtuals, natural active)
  before anything else, since the class denominators assume orbital
  energies on the diagonal. **The CI is rotated into those orbitals, never
  re-solved** (`mqc_ci_transform`, from the caller's `cas_reference_t`):
  exact, and a Davidson seeded with the already-converged vector took 364 s
  at N2 CAS(12,12) against 37 s from nothing. (That was measured before the
  Davidson's sums were compensated; a seeded solve stalling is what the
  uncompensated length of its starting vector did --
  `.claude/context/performance.md` -- and it has not been timed again.)
  **SC-NEVPT2 is not invariant to a
  rotation inside a degenerate block of core or virtual orbitals** (one
  contracted function per pair), and with no point-group symmetry here the
  eigensolver picks that basis arbitrarily: N2 CASCI moved by 2e-8 between
  thread counts, all in S_rs, and PySCF by 4e-8 between CI tolerances. A
  CASSCF reference is worse, since the correction is first order in the
  orbitals: N2 CASSCF differed from PySCF by 8.5e-7 with the CAS energies
  equal to 1e-11. Validate on molecules without degenerate orbitals. Refused by name: CASPT2, PC- and QD-NEVPT2, `n_states > 1`,
  ORMAS, a gradient.
- **An ORMAS-SCF whose windows let electrons change subspace needs the CI
  vector's response in its Hessian.** The gradient was right all along (it
  equals the finite difference, active-active pairs across subspaces included);
  the curvature was not. The excitation a window allows does nearly what the
  rotation between the subspaces does, so the Hessian at fixed CI sees nothing
  (-5e-6 at water's Hartree-Fock orbitals in 6-31G, one lone-pair hole) where
  the energy with its CI solved again has -0.24. The two-step optimiser sat
  1500 iterations on a saddle at -76.037569 and took 2300 to -76.038635.
  `run_czt_casscf` minimises over the orbitals and the CI vector together when
  any window is open (`mqc_ormas_coupled`, below). Fixed windows and complete
  spaces go
  the old way. **Before this it could also be silently wrong**: water in STO-3G
  with one electron let into the upper two of four active orbitals converged in
  one iteration on the Hartree-Fock orbitals, at -74.962007, which are a saddle
  26 millihartree above the minimum (`test_mqc_mcscf_gradient` was differencing
  that energy). Three things that mattered:
  - `MIN_CURVATURE` (1e-3) as the shift's floor holds back the real soft modes
    of such a surface (1e-5) and brings the creeping back; the floor is 1e-6.
  - A step cut to the trust radius keeps the direction of its softest mode. The
    shift is raised until the step fits instead (`step_restrict`).
- **The CI's half of the step is solved for one rotation, not for every one
  tried.** Solving `(H - E) x = -(V - <V>) c` to convergence for each product
  with the orbital Hessian costs ten to thirty CI products every time.
  `mqc_ormas_coupled` keeps the orbital Hessian at a fixed CI vector `A` whole
  (it costs no CI product), and minimises the second-order energy over a few CI
  changes `X` exactly: `S_X = A - 2 (W^T X)(X^T (H - E) X)^-1 (X^T W)`, dense,
  diagonalised every round. `W^T x` is the orbital gradient of one transition
  density, for all rotations at once. The step on `S_X` leaves a residual in the
  CI equations only, which over the diagonal is the next vector. Two products
  and one density a round, about ten rounds a step. What it saved is in
  `performance.md`. `ormas_response_t%respond` is left for the unit tests, which
  hold the search to a Hessian built from it a column at a time.
  - `S_X` is above `S` whatever `X` is, so a negative eigenvalue of it is a way
    down for certain, and nothing else about it is certain.
  - **What hides a way down is a rotation `X` has not met**, and those are the
    rotations between two subspaces and no others. At a fixed CI vector they
    have curvatures of 0.1 to 1 and in truth 0 to 0.1: in six molecules the CI
    took 0.8 to all of the curvature of exactly as many modes as there are such
    pairs, and no more than 0.65 of any other. A search that took the lowest
    modes of `S_X` and generic rotations settled at 2.2e-5 for 1.0e-5 on two-hole
    water at every tolerance. `ci_basis_t`'s family is the cure: `P K c` for every
    such pair `K = E_pq - E_qp`, which is what the CI undoes the rotation with,
    never stored but made again (it is one one-electron operator on the vector,
    whatever the combination). One product and one density for each pair, once
    per check.
  - The lowest curvature is looked for where the gradient is under the threshold
    and nowhere else. A CI on the way there is solved to 1e-3 of the gradient or
    0.02 of the square root of what the step should gain, from the vector the
    step predicts, and to 1e-11 before a gradient is called converged.
  - The first step also follows the softest modes for four rounds. Without it a
    run goes to the nearest saddle first, more often than not (N2, C2, B2,
    H2CO), and leaves it from there: a third more products, and for H2O2 a
    minimum 65 microhartree higher.
  - The model is good: gains come within a few per cent of what it says up to
    the 0.2 radian a step may have. Water with one hole still takes thirty
    steps, because the way is long.
  - `S_X` is diagonalised every round, 0.2 s for 1000 rotations and 1.6 s for
    2000 on one thread. Past a few thousand that is what a small CI would wait
    for.
- **Whether it is a minimum rests on one eigenvalue, and that is hard to get.**
  The soft modes come 3e-6 apart, and one that is missed looks like none.
  `softest_rotation` converges three together and then shows the basis three
  generic rotations before it believes them. At 80 points along five
  optimisations it was right about the sign against the whole Hessian every
  time but one, at -1.02e-5 for a threshold of -1.0e-5.
  A curvature that is not established, or rests on a CI response that did not
  converge (`ormas_response_t%unsolved`), is never called a minimum: the run
  ends unconverged and the message carries the energy.
- **A curvature down to -1e-5 passes as a minimum** (`SADDLE_CURVATURE`), but
  one under -3e-7 is walked along both ways first (`FLAT_CURVATURE`). One
  stationary point of two-hole water at -6.3e-6 lies 8 microhartree up, and is
  left that way.
- **The CI inside needs more than 200 iterations now and then.** A long first
  step can leave the last vector with an overlap of 1e-6 with the new lowest
  state; stretched N2 took 252, and at a limit of 200 one optimisation in twenty
  to fifty died of it. `ormas_solve` allows 600, whoever calls it and penalised
  or not; `mqc_czt_casci`'s 400 is a complete space's. The loose solve that
  looks for a spin has 200, since it need not settle.
- **The minimum need not have the core inactive**, which is what
  `keywords.mcscf.freeze_core` is for. Water with one hole ends with
  its out-of-plane lone pair inactive and the oxygen 1s in the lone pairs'
  subspace, and the bonding analysis refuses that. In F2 and HF the core comes
  out mixed with lone pairs that never have the hole, which are as inactive as
  it is: curvature zero, a different mixture every run, and refused as well
  (`mqc_czt_core_space`; `properties.md`). Held out of
  the lone pairs, the core gives a stationary point 1.0e-4 hartree higher that
  is a saddle of the energy as posed (relaxed curvature -2.6e-3).
  `freeze_core` leaves out every rotation of the lowest orbitals, not only those
  with the lone pairs, which core-bond and bond-lone pair rotations combine to.
  Water is then a minimum at -76.038532517672, 0.10 millihartree up.
  It is for runs with a hole and not a default: the energy is then not
  variational in the core, and T and V of an energy of formation move by tens of
  millihartree for hundredths in E (ethane; `properties.md`).
- **`keywords.mcscf.checkpoint` keeps the orbitals and not the CI vector**
  (`mqc_czt_orbital_file`), which is found again in some thirty products and
  would be 23 GB for C2F4 with four holes. They are written on the first line of
  the macro-iteration, before anything that can `cycle` or `exit`, and once more
  after `canonicalize_closed`. The file has no fingerprint: orbitals that are not
  orthonormal under the run's own overlap are another geometry's or another
  basis's, which a list of what must be equal would have to name one by one. Three
  things that does not catch. Orbitals of a complete CASSCF of the same size were
  taken for an ORMAS run, whose lone pairs are whichever come first: the file has
  where each subspace starts and another division is refused. It has the
  `lone_pair_partition` as well, and the other kind is taken with a note: atomic
  hybrids are made of the valence space, whichever run left it. But lone pairs the
  energy chose may be spread evenly over like atoms, and `seat` gives each to the
  atom with the most of it, so a file whose count for an atom is not the reference
  SCF's is refused (`expect`). While hybrids are tried nothing is written, since
  the run may stop there and the file has the state it would go back to. The windows may
  differ, so that more holes can start from fewer, and that is logged, since two
  holes in water from the file of one ended 1.6e-6 hartree below a fresh start. And
  a NaN is under no threshold and over none, and `maxval` skips it: it is looked
  for first.
  C2F4 with no hole and its core held was killed in its bonding analysis and run
  again: same energy to the last digit printed, after one CI and its check.
- **A state of another spin costs the search 84 vectors**, eight roots followed
  at once (`ormas_solve_of_spin`), where a solve has 37. A large space that meets one
  is refused by name when that does not fit. With a guess there is no such search, and
  the solve is given the caller's guess and no copy of it: the plan does not count
  one, and it was 23 GB of C2F4's 39 to spare with four holes. Counted from live
  allocations, FCN in 6-31G with the penalty on and the least memory its plan allows
  holds the 19 vectors that are planned, and held 20.
- **A complete space stops at 2,147,483,647 determinants**, and CAS(18,18) has
  2,363,904,400. `cas_operator_t` and `mqc_rdm` number them in default integers;
  the count used to wrap to a negative number on the way to the allocation.
- **With one hole in one sigma lone pair the lone pair is not unique**, frozen
  core or no. HF is the plain case. Four electrons in its three sigma orbitals
  are two holes, a singlet pair of them is a symmetric matrix `M`, and at most
  one hole in the lone pair `l` is `l.M l = 0`: no constraint on the wave
  function where `M` is indefinite, and met by a whole cone of `l`. The lowest
  curvature is then zero (1e-11) at the minimum, and runs stop anywhere on the
  cone. The wave function is the same one: its AO density repeats to 1e-9 and
  its kinetic energy to 5e-11 hartree where the lone pair's occupation goes from
  1.744 to 1.766. So the optimiser has nothing to fix; the bonding analysis,
  which confines orbitals to the subspaces, chooses the lone pair itself
  (`mqc_czt_lone_pair_space`; `properties.md`). Cl2, HCl and ClF are the same.
  Water, whose two lone pairs have three such conditions to meet, has a lowest
  curvature of 4e-3 and one partition, and so had 13 molecules with 23
  partitions between them.
- **A lowest curvature of zero is not always that.** HCN with one hole has 4e-9
  and BF with two 9e-9 with no rotation that leaves the wave function in its
  space: the lone pair tilts off the axis, and turning the whole about the axis
  is free.
- **`lone_pair_partition: "atomic"` holds each lone pair to one atom**
  (`mqc_czt_atomic_partition`), for the bonding analysis. It is an equality
  constraint and not a list of rotations left out. A valence space in which every
  orbital is on an atom has quasi-atomic orbitals where `c_ij = M^A_ij - M^B_ij`
  is zero for `i` on A and `j` on B, `M^A = T_A T_A^T` and `T_A` the overlaps with
  A's free-atom orbitals. So how the atoms follow a rotation out of the valence
  space is one linear solve (`tangent`), and its curvature is a trace with the
  multipliers (`bend`). Leaving the lone pair/other atom rotations out and
  alternating instead stops where the partial derivative vanishes, not the
  derivative along what a step really does.
  - `mqc_ormas_coupled` sees fewer parameters and knows nothing else of it:
    `orbital_hessian_operator_t` maps them through `tangent`. The CI vector is
    also told of the rotations within a subspace that go with a step
    (`follow_with_ci`); without that its guess is wrong to first order.
  - **Which hybrids of an atom are its lone pairs is not the energy's to say.** It
    can be (`natural_hybrids = .false.`), and was measured: 0 to 4.4 millihartree
    over the unconstrained energy with one hole, against 0.8 to 6.2 for natural
    orbitals. But equivalent atoms come apart (H2O2 8.2226 and 8.2299 electrons,
    F2 8.9963 and 9.0037, and H2O, NH3, N2H2, N2H4), and the end depends on the
    start: two minima each in H2O2, N2H2 and F2, and in HF two different
    hybrids at one energy, which is where the cone of the note above meets the
    plane of fluorine's two sigma orbitals. The fullest natural orbitals of each atom's
    density block came out the same from six starts in seven molecules, to 2e-10
    hartree, with equivalent atoms equal to 1e-8.
  - **That is two conditions and no functional.** `keep` carries the hybrids along
    rigidly during a step and `turn_hybrids` resets them between steps. Letting
    them follow the density at every valence space gives an energy with a minimum
    of its own, only 0.0004, 0.0018 and 0.0056 mEh lower in NH3, H2O and HF (6-31G),
    whose rows differ by up to 1.3, 2.5 and 6.7 mEh in E and 3.0, 6.7 and 15.6 in T.
    So the rows depend on the convention at that level, and more digits of
    convergence say nothing about it.
  - **A fixed point of the rule can be one it leads away from, and nothing in the
    energy says so.** Stretched F2: the bonding orbital of one fluorine a pi
    orbital, stationary by symmetry, curvature +1, 2 to 25 mEh too high. With `f`
    the turn asked for and the rest relaxed, the eigenvalues of `df/dangle` are
    -0.75 to -1.05 where hybrids rest and one is +2 to +7 there. Anderson's
    extrapolation is a quasi-Newton step and goes to either kind. So the run
    turns all hybrids a little at convergence and has to see them return
    (`nudge_hybrids`), and extrapolates only from turns that were followed by
    less asked for.
    - *The way back is slow, and how slow turns on the last digits.* F2 at
      2.55 A with one hole, over 41 lengths 1e-7 A apart on one thread: 61 to 88
      macro-iterations stepped with the CI vector, 68 to 128 at a fixed one, and
      43 to 67 at 2.35 A. All 123 end on the right state. Forty runs of one
      length on four threads took 59 to 72. The energy rises and falls on the
      way, between the nudge and the second one that confirms. Capped at 100,
      `stretched_fluorine_is_stable` ended unsettled in two CI jobs of five,
      1.5e-2 and 1.7e-2 radians off, and in none of 21 runs here; nothing was
      seen to go round, but no CI run was followed past 100. The test has 300 and
      names the run that fails; a deck's `max_macro_iter` defaults to 100.
    - *The nudge has to be in natural orbitals and lopsided.* In whatever basis
      the hybrids had, it happened to have none of the direction that grows; with
      angles alike on both atoms it had little of the gerade one, and F2 at 2.6 A
      passed on a state 17 microhartree up.
    - *Asking for nothing is not having come back.* Along a valley the density
      follows the hybrids wherever they are, so the distance is measured too
      (`shadow`). About an axis they stay as well, at one energy: F2 at 2.6 A.
    - *The CI has to be converged against the gap.* With another state 0.5 mEh up a
      residual of 1e-3 of the angle asked for made the next angle wrong by twice
      itself, and runs hung at 1e-4 (`LESS_SLACK`).
    - *A degenerate density on the way is no error.* Only at convergence.
    - The energy as a guide does not work: at F2's fixed point it still falls by
      0.13 mEh as the hybrids turn by 0.1.
    - From lone pairs turned by up to 0.6 radian at random, 48 of 102 runs of F2
      over 17 lengths converge, always on the lowest state, and the others end
      without a result. From the deck's own start all 17 do.
  - **`run_czt_mcscf` starts from the `gwh` guess where the deck names none**, not
    from the `sad` of a Hartree-Fock run (`guess_set`; `scf.md`). From
    1.95 A F2's determinant there is an excited one (pi* emptied into sigma*),
    and that is why the fixed point above was met: from the lowest one, which
    `sad` finds, no run up to 2.55 A comes near it.
  - **Steps at a fixed CI vector reach the same place, and cannot tell whether it is
    a minimum.** `coupled_steps: false`, or 45 vectors that do not fit
    (`run_czt_casscf`'s `apart`), takes `level_shifted_step` on the Hessian at a
    fixed CI vector. The rotations it has too stiff by most, lone pair into bond,
    are no parameters here, so it converges by a factor of 0.7 a step where an
    unconstrained run creeps. Three things that mattered:
    - *The curvature at a fixed vector lies.* CH2O with two holes in
      6-311++G(2d,2p), and in cc-pVDZ, comes to rest on a point of its own symmetry
      with +0.040 there and -0.0196 with the CI solved again, 1.8 mEh too high, and
      was reported as converged. 52 runs in 6-31G had no such point, and five of six
      in 6-311++G(2d,2p), so a table of agreement is not a proof of the route.
      `relaxed_hessian_t` takes the second curvature from gradients at turned
      orbitals, one CI solve each and no vector beside the solve's.
    - *Its Davidson has to converge three modes and tightly* (`softest_curvature`).
      Told to stop when the lowest had 2 per cent left to fall it stopped on
      modes of the molecule's symmetry, 0.0972 for 0.0676 in CF2 and 0.0544 for
      0.0473 in water, with a residual that looked small. Held to the whole Hessian
      by the same differences in nine cases, up to 620 rotations, it was within
      0.2 per cent. **That is no promise for the value, only for its sign**: where
      two modes lie close it can end on the upper one, 0.0455 for 0.0442 in NH2F
      with two holes in cc-pVDZ. Turns one way end early on a mode they find going
      down, so their own value has to be well above zero as well before the one both
      ways is believed (`softest_by_turns`).
    - *What short steps show of the CI's part of the Hessian is worth keeping*
      (`lowering_t`): CF2 38 macro-iterations to 27, CH2O 41 to 18. Steps over
      0.03 radian have too much third order in them: they made a Hessian too soft,
      and a run stopped with no step downhill. The first step refused drops them.
    A product by differences is symmetric only to the slope of the hybrids times how
    `keep` depends on the way taken, up to 0.02 in CF2 with one hole. The projected
    Hessian is averaged, and its eigenvalues are right.
  - That rule raises the energy, so it cannot be part of a step: the hybrids are
    turned between steps, when the gradient is a tenth of what they lack. Run
    to convergence before each turn it took three times the products (H2CO 1707
    for 467). Now it costs no more than the unconstrained run, and trying the
    hybrids at the end 40 to 90 per cent on top in small molecules.
  - **With no hole the density cannot choose**: every lone pair is full whatever it
    is. The energy does then, has one minimum in the six molecules tried, and
    keeps their symmetry.
  - **The core has to be frozen.** Left free, F2 stopped with a lone pair off its
    atom, H2O and HF went 300 iterations without converging, and H2O2 ended with
    a Coulombic row of -1653 millihartree for -125.
  - **The cost is per lone pair and hole, not per molecule.** A lone pair on its
    atom delocalizes by excitation alone, and one hole serves one at a time: CF2,
    its six fluorine pairs (carbon's has a share of 0.893 and is not counted),
    in STO-3G 73.7, 20.4, 2.6 and 0.2 millihartree with none to three holes, in
    6-31G 11.5 with two, C2F4 with twelve lone pairs and one hole 93. Few pairs
    are no guarantee: one hole costs N2 6.5, CO 12, BF 25 and O3 11 in STO-3G, and
    singlet CH2 10 in 6-31G.
  - The reference is `AtomicLonePairs` in `ormas_scf_reference.py`: Jacobi sweeps
    for the atoms and their response by finite differences. BFGS on the energy
    leaves a gradient of 4e-8, and with it 7e-4 millihartree in a row; the
    Newton steps on the gradient after it bring the whole table to 4e-6.
- **The minimum found is a local one**, and there are several more often than not.
  Water with one hole ended at -76.038635064088 in every run made, but BFGS from
  the unrotated Hartree-Fock orbitals once ended at -76.037611027046, 1.0
  millihartree higher, where the lowest curvature is +1.3e-3. Beside the optimiser
  that solved a response for every product, the coupled step ends elsewhere for 18
  of 54 small molecules and windows: higher for nine (CO in 6-31G by 12
  millihartree, NH3 in STO-3G by 0.7, singlet CH2 by 0.5, the rest under 0.4) and
  lower for nine (CO at 1.6 A by 49). All are minima. None is a reason to change a
  constant: another set of molecules would ask for another. The order of the atoms
  and the orientation decide too, through the signs and the generic directions: CO
  in 6-31G at 1.13 A, six electrons in six orbitals with one hole in three of them,
  ends at -112.747822810 with C first and at -112.759657310 with O first, and one
  of nine random orientations with C first found the lower as well.
- **An eigenvector's sign must not reach a decision.** The search for the softest
  modes adds a fixed direction to each, so that it leaves the symmetry, and mode
  plus direction is not mode minus direction. The sign is the diagonaliser's, from
  the last bits of the matrix: NH3 in STO-3G had its second mode one way up on one
  thread and the other on two, explored other rotations in the first step, and
  ended 0.7 millihartree apart. In CN- it was the pi orbitals of the Hartree-Fock
  start, mixed differently by thread count, that the same fixed directions were
  added to. `settle_vectors` (`mqc_settled_vectors`) gives a sign to each vector and
  a basis to each degenerate set by what they hold of fixed directions. It is
  applied to the modes of `S_X`, to the closed-shell reference in the bridge
  (degenerate orbitals need the energies, which `run_czt_casscf` has not) and to
  the signs of the orbitals that `run_czt_casscf` is given. A mode going down with
  no slope is followed the settled way. Both ways are not tried: where symmetry
  makes them equal the lower one is rounding's choice again, and where it does not
  the lower first step need not lead to the lower minimum.
  A restricted open-shell reference is given signs only, so a degenerate pair in it
  still comes as the diagonaliser left it.
- **Near the end a step gains less than the energy resolves**, and one refused for
  that stops the run. 64 units in the last place may be noise (`energy_noise`):
  C2F4 in cc-pVDZ lost a step worth 28 of them. A small gain is no excuse for a
  rise by more than that, though: `goes_down` asks for both.
  - *With lone pairs held to their atoms the energy is known less well.* The
    angles that hold them are found to `REFINE_ANGLE_TOL`, 1e-10 radian, and it has
    a slope along each, 0.04 to 0.09 hartree per radian at the most with one hole.
    Judged by rounding alone, steps to gain 4e-13 were refused for a rise of up to
    2.3e-11, and one or two of those end a run: at `orbital_convergence` 1e-8 with
    one hole, CF4, CHF3, FCN and NF3 stopped in 12 of 18 runs at gradients of 1e-8
    to 1e-7. So the noise is `REFINE_ANGLE_TOL` times the sum of those slopes
    (`held_slope`) where that is more, 4e-11 to 4e-10. What a late step's energy
    missed the model by was at most 0.17 of it over those 18.
    Whether one run ends so is a matter of its last bits: FCN and NF3 do or do not by
    the SCF threshold. CF4 in 6-31G by coupled steps did at all three tried, so that
    is the validation case.
  - *Two runs of one binary do not end on the same last digits.* That CF4 deck on
    two threads gave -435.537710354290 and -435.537710354273, parting at the fifth
    macro-iteration; one thread differs again. A change of 4e-11 between two commits
    is therefore no sign that the second changed anything: compare the first
    iterations of the logs, which are the same to the last digit where the code is,
    or run on one thread. A merge that changed the SCF before the active space (12
    iterations, then 11) moved the one-thread energy by as much.
- **Nearly complete windows have many minima.** Water with two holes is within
  1.5e-6 hartree of the CASSCF, and ends between -76.0392270 and -76.0392284 by
  the start: distinct shallow minima, not one badly converged.
- **The response needs `H - E` positive, and three things take that away.**
  - *A state of another spin below this one.* The diagonal that preconditions
    the solve mixes spins, so it is met every time. Triplet B2 in STO-3G at 1.6 A
    with one hole has a quintet below it, and stopped at a gradient of 2e-6 on a
    curvature of -0.04 that is not there. No change made of integrals changes
    the spin, so the penalty on spin leaves the response what it was. It is on
    from the start where the CI needed it, and otherwise from the first solve
    that fails. Not always: it costs 5 to 20 per cent more products and up to
    half as much again in time (O2 in 6-31G, 640,332 determinants, six
    responses: 22.9 s and 34.8), and most states are the lowest of their space.
  - *A degenerate partner of the same spin.* The first singlet of O2 has two
    components at one energy to 1e-14. No orbital rotation couples them but by
    what the orbitals lack of the symmetry, and dividing that by zero gave
    curvatures of -0.02 to -50, and no result from 8 runs in 40.
    `find_partner` takes the partner by inverse iteration from what a solve
    could not reduce, or from the lowest vector of `H - E` over the basis where
    that is within a millihartree of zero:
    the two energies differ by rounding, and divided by that a coupling of
    rounding passes for solved (one run in seventy).
    The response is then taken without it; coupled by more than 1e-5 hartree per
    radian the pair splits, and the response counts as unsolved.
  - *The state itself*, where a change moves the vector by nothing. One
    projection leaves rounding of `V c`, which is then the whole right-hand
    side, and water in STO-3G was at a saddle of curvature -1e14 in 9 runs of 12.
    It is projected twice, and dropped below 1e-13 of `V c`.
- **An open window needs the spin control as much as a complete space.** C2 in
  STO-3G, CAS(8,8) with one hole, converged on triplets for a singlet deck: at
  2.9 bohr -74.626216964 for a singlet at -74.616937870, at 3.4 bohr
  -74.550014571 for one at -74.527385674. That one is a flat minimum (lowest
  curvature 1e-7) and has another singlet above it, -74.526241438, where BFGS
  from the Hartree-Fock orbitals and the optimiser before this one ended.
- The reference for all of it is `tools/ormas_reference/ormas_scf_reference.py`,
  BFGS on the energy with PySCF's full CI, which knows no Hessian.

## CASCI and CASSCF: which state

**One root is the lowest state of spin `S = (multiplicity - 1)/2`, or an
error.** `M_S = S` holds every higher spin and the sigma product cannot tell
them apart: N + He as a doublet returned the quartet, 80 millihartree down, and
B2 a quintet for a singlet and, at 2.3 bohr, for a triplet. `run_czt_casci`
solves, reads `<S^2>` off the two-particle density it builds anyway
(`spin_square_of_density`, no cost), and only then solves again with
`davidson_lowest_of_spin`. `spin_penalised` comes back set and `solve_ci` keeps
the penalty for the rest of the CASSCF, continuing from the last vector.

- **The penalty from the start costs twice the time**, which is why it is not
  the default: N2 cc-pVDZ, 3 threads, CAS(10,10) 0.12-0.14 s and 20 products
  against 0.24-0.28 s and 28; CAS(12,12) warm-started 2.8-3.3 s and 20 against
  5.0-5.3 s and 26. The product is slower (it loses a symmetry of the tensor)
  and the preconditioner worse. **That "twice" is with a guess.** The first
  penalised solve has none and follows guard roots: B2's singlet in CAS(6,8)
  takes 26 products plain and 208 in all. It was 277 with seven guard roots.
  Three, on the same sixteen starting vectors, gave the same energy on 227
  small diatomics and atoms with the penalty forced on every one, for 21413
  products against 34797; so did one, and none. The transition-metal oxides
  are where it is close: singlet FeO with none ran out of iterations, and with
  one or three did not.
- **The penalty alone does not find the state.** From one determinant B2's
  penalised solve stopped at -49.08442, a higher singlet of that determinant's
  symmetry, with the lowest at -49.12137.
- **Nor does the right spin mean the lowest state.** C2 CAS(8,8) from one
  determinant is a singlet 64 millihartree above the lowest one, and B2 lands
  on a quintet or a singlet by how its degenerate pi orbitals are rotated. So a
  solve without a guess starts from the lowest determinant plus a little of
  every other (`starting_vectors`). It costs two to five products, 13 of 62 on
  stretched N2, and is not a proof: a root can still converge before a lower
  one shows, and the guard roots that watch for it are only in the second
  solve. For a restricted space it was held to a dense CI on 192 cases (N2, C2,
  B2 and O2 in STO-3G with one hole, orbitals turned by up to 5 radians, singlets
  and triplets): 190 ended on the lowest state of their spin to 1e-6 hartree,
  and C2 at 6 bohr twice did not converge, which is an error. From the lowest
  determinant alone, as before, 31 ended above the space's lowest root, by up to
  72 millihartree, 18 of them on the lowest state of the spin asked for and 13 on
  neither.
- **That start broke the Davidson where the Hamiltonian is nearly its
  diagonal.** `(H - theta) x` over `(theta - D)` is then `-x` itself, the
  correction adds nothing, and the solve ended 2.6 millihartree up on a space
  of ten determinants, and spoiled the CI vector of H2+, which has two.
  `davidson_flat` falls back on the
  bare residual, which is orthogonal to the subspace by construction. Starting
  from determinant and mixture as two vectors is not the way round it: a
  determinant alone in its symmetry is an eigenvector, has no residual, and
  the solve stops on it at once.
- **A restricted space goes the same way without a change to `ormas_solve`**:
  `S^2` is a constant less the two-electron operator with one at `(pq|qp)`, so
  the penalty goes into the integrals (`ormas_solve_of_spin`), and the start is
  the same determinant and mixture. The tensor is then not symmetric under
  `p <-> q` alone. Over antisymmetric orbital pairs the penalty is diagonal,
  which `ormas_product` carries beside its symmetric pairs; only a tensor that
  couples those pairs to one another falls back on `ormas_sigma_tiled`. Every
  vector of an equal-count solve is even to the bit, so triplets are out before
  any penalty. Before, the
  start was the lowest determinant alone, and a root of another spin was
  refused. Against a dense CI over the same determinants, 6-31G: C2 CAS(8,8)
  found a triplet at -75.456374 for a singlet at -75.520319 that is the lowest
  state of the space, O2 a triplet at -149.579657 for the singlet at
  -149.553999, and B2 as a *triplet* a triplet 25 millihartree above the
  lowest one, which nothing noticed.
- **An unconverged CI is a flag from `run_czt_casci` and not an error**, with
  the penalty or without it. Whoever reports a number looks: the bridge for a
  CASCI, `run_czt_casscf` for its last CI, `check_valence_ci`, NEVPT2.
- **The right spin is not the lowest CASSCF solution either**, and near
  dissociation it often is not. Full valence 6-31G at 8 bohr: C2 ends at
  -75.389729997 after four macro-iterations with a singlet solution at
  -75.391518789 (PySCF from Hartree-Fock orbitals finds a third, -75.391347574)
  and B2 at -49.105758740 with one at -49.106168915; the lower ones were
  reached from a CI state that lay higher at the starting orbitals. At both
  the final CI vector *is* the lowest singlet of the final orbitals, so solving
  the CI from nothing again at the end finds nothing. B2's is a minimum, down
  to a gradient of 3e-11. C2's is a saddle: asked for 1e-8, its gradient falls
  to 2e-8, then grows a factor of seven an iteration, and the run goes down to
  the lower solution, slowly (-75.391517705 after 400). The curvature test
  misses it because the Hessian it diagonalises is the orbitals' own, at a
  fixed CI vector, and the coupling to the CI only lowers it.
  The test that would see it is the lowest eigenvalue of the coupled
  Hessian, a dozen or more CI solves at every convergence.
- **A singlet pulled far apart can crawl.** N-H at 10 bohr sits at a gradient of
  1.2e-6 against 1e-6 on a rotation of curvature 1.3e-7, and takes 1517
  macro-iterations; O2's triplet at 8 bohr takes 691. The energies they gain
  after the 300th are 2e-9 and 4e-9. Neither is stuck: raise `max_macro_iter`
  or loosen `orbital_convergence`.
- A state average keeps whatever roots it finds and warns about a spin that is
  not `S`. Symmetrisation excludes triplets and lets quintets in.
- PySCF needs `fix_spin_` for all of this, over `direct_spin1`; `direct_spin0`
  can stop with "State not singlet". Tighten it before believing the last
  digits: B2's singlet CASSCF was first quoted as -49.171126357 and is
  -49.171127239984 from six starts and from here. A 2D nitrogen at 5 bohr from
  He has three CASSCF solutions within 2e-5 hartree and pins nothing; at 3
  bohr there is one.

**AVAS takes a restricted open shell**, doublets included. The singly occupied
orbitals are active and stay out of both projections (PySCF's
`openshell_option=3`; its default 2 gave the same energies on O2, NH, OH and
NO). It was handed alpha's orbitals and alpha's count as doubly occupied, so O2
had eighteen electrons, or, from a closed shell, was the singlet.

## Composite energies

`src/composite/` runs above `run_calculation`, like the optimizer; the user's
view is `mqc_docs/source/composite.rst`.

- An open shell runs over UHF throughout: `czt_uri_mp2_gradient`, its Hessian
  differenced, `run_czt_uri_mp2` and `run_czt_uccsd`. A hydrogen atom has no
  beta electron, which the MP2 transforms take as an empty block.
- The default recipe put the atomization energies (0 K, unscaled frequencies) of
  H2O, N2, OH, O2 and CH3 within 2 kcal/mol of experiment. CN, whose UHF has
  <S^2> 1.03 for 0.75, gets a stretch of 2843 cm-1 where 2069 is measured.
- aug-cc-pwCVTZ and its fitting set ship without H and He, and without Li, Be,
  Na and Mg. The basis reader takes H and He from the valence set of the same
  size (`element_file`), for any driver; the other four are refused.
- The composite energy is not stationary at the RI-MP2 minimum, so it moves to
  first order with whatever gradient the optimizer leaves.
- One MPI rank, with threads; more are refused, because every step is one molecule
  taken whole; only the Hessian of an open shell could be shared. The optimizer leaves the optimized geometry on rank 0 alone, so
  anything that follows it on several ranks has to broadcast the geometry first.
- `frequency_scale` defaults to one because no published factor for
  MP2(FC)/cc-pVTZ was at hand to check a default against.

## Effective fragment potentials

An `efp2` run is rigid fragments only, on rank zero, and takes neither the
fragmented nor the unfragmented path, so `check_efp_support` is what refuses a
driver it cannot answer.

- **The gradient is analytic.** Electrostatics and polarization are in
  `mqc_czt_efp_multipole_gradient`. The other three share the integrals of
  `mqc_czt_efp_orbital_pair`: each is differentiated with respect to the overlap
  and kinetic matrices first, and only then the geometry, by moving one fragment
  of the pair. Charge transfer moves the *donor*, so that the acceptor's
  multipoles stay put; its potential needs `libcint_1e_ipipiprinv_*` and
  `libcint_1e_ipiprinvip_*`, exported for this in JorgeG94/libfint#29
  and first released in libfint v0.11.0.
- `efp_numerical_gradient` differences the whole energy, term by term, and is
  what each analytic term is tested against. Everything is `dE/dx`; force and
  torque are minus it.
- **The per-atom `gradient` is a spreading** of a fragment's six numbers, not a
  derivative per atom. Its reference point is the centre of mass; inside the
  backend it is the image of the potential's origin.
- The stored polarizabilities are not symmetric, so `-1/2 mu.F` is not
  variational in the induced dipoles, and the gradient needs a second solve with
  the transposed ones. With `mu` alone it is wrong in the second figure.
- **Nor are the dipole-quadrupole and quadrupole-quadrupole ones**, and a sum over
  the orbitals hides it. The original GAMESS shifts them to the centroids as if
  they were, and matching its files copied the error here. Check a shift
  against operators taken about the centroid (`test_mqc_czt_efp_potential`).
- Hold an analytic term to 1e-10, and test it on a close cluster: the dimer in
  the decks has gradients of only 1e-4.
- **Exchange repulsion is not smooth**: `S^2 sqrt(-ln|S|)` has no third
  derivative where an orbital overlap crosses zero, and the dispersion damping
  has the same trouble more faintly. Differences converge slowly near a crossing
  and stop at first order on one. At a step of 1e-3 a tight trimer's torque is
  off by 2e-10; in a cluster of eight waters one pair sits on a crossing and is
  off by several 1e-9 at a step of 5e-4. Neither is a bug: the analytic gradient
  has no such limit, and on that pair the differences do reach it, to 1e-12, but
  only from a step of 1e-4 down. Compare at more than one step.

### The `.efp` format past ninety-nine orbitals

Water cannot show any of this: every field below is wide enough until it is not.

- **The index on an orbital row wraps.** `PROJECTION WAVEFUNCTION` and `CTVEC`
  give it two columns, and orbital 100 is written `0`, 127 is `27`. That is how
  GAMESS documents the same rows in `$VEC`; no MAKEFP output that large has been
  compared. So the index checks the order and never names the orbital. Files
  written here before it wrapped carry `**` there and are still read.
- **`CT  2` is two tokens and `CT100` is one**, in the dynamic sections only.
- A block with fewer coefficients than its header declares is refused. It used
  to read as zeros, which is a charge-transfer energy missing a few orbitals.

## The terco backend

**The terco backend runs RI-CCSD and RI-CCSD(T) too** (`trc_run_rccsd`,
through `run_coupled_cluster` in `mqc_terco_driver`): closed shell over
Hartree-Fock, energies and gradients. The correlation energy comes back as the CPU
backend's two parts, `t1 t1` and `t2`, through `trc_rccsd_energy_parts`
(terco ABI 1.29), so `energy%cc` reads the same from either backend.
**The gradient is `trc_run_gradient` after `trc_run_rccsd`**, which
differentiates whatever total terco holds; run before it, the same call is the
Hartree-Fock gradient, with nothing to say so. `refuse_rccsd_gradient` answers
before the SCF: in the deck's words where the deck can be changed, then from
`trc_check_rccsd_gradient` (ABI 1.39, (T) from 1.41). terco's Z-vector is
exact, so this gradient is 1e-10 from the numpy reference on water where the
CPU backend's fitted one is 3e-6 off by design: **do not hold the two
backends' gradients to each other**, hold terco's to the reference or to its
own energy differenced. The driver tightens the amplitudes for a gradient and
leaves the SCF at the deck's tolerance, which is then the larger error: 2e-7
hartree/bohr on water at the default 1e-8, and 4e-5 hartree/bohr^2 (0.35 cm^-1)
in the Hessian differenced from it.
**RI-MP2 and double-hybrid gradients run on terco the same way**, after
`trc_run_rimp2`; `refuse_rimp2_gradient` names an open shell, a continuum
and every orbital frozen, then asks `trc_check_rimp2_gradient`. **Plain
RI-MP2 with spin-component scaling is refused for a gradient**: the scaling
is applied to the two parts on this side and terco differentiates the
unscaled energy it holds, so the gradient would not be the energy's. A
double hybrid's weights terco has itself. Measured on water in cc-pVDZ
against its own energies differenced: 2e-9 for RI-MP2, core frozen or not,
1.5e-8 for B2PLYP (the grid); over a fitted reference it is 3e-10 from the
CPU backend's, and over an exact one 3.4e-6, which is the CPU backend's
fitted Z-vector again. The analytic RI-MP2 and all-electron B2PLYP Hessians
are 2e-9 and 4e-9 from the CPU backend's. **No dipole derivatives come with
a correlated Hessian**: terco's are the reference's, so the driver leaves
the intensities out and logs why. The CPU backend refuses a frozen-core
double-hybrid gradient; terco runs it. **Do not tell a refused deck to ask
for backend 'libcint' unless that backend runs it**: of what this refusal
names the CPU backend has the unrestricted RI-MP2 gradient and nothing else
(no spin-scaled MP2 gradient, no continuum gradient, no open-shell
double-hybrid one). Over a fitted reference terco declines the analytic
RI-MP2 Hessian and gradients are differenced, 7e-6 from the analytic one.
Conventional coupled cluster on that backend is
refused by name. **A Hessian request asks terco for its analytic one**
(`trc_set_hessian_method`, whose default is finite differences, then
`trc_run_hessian` after the gradient): Hartree-Fock, Kohn-Sham, and RI-MP2
or a double hybrid over a closed shell with exact integrals. There is
no check function for it, so what terco does not cover comes back
`TRC_ERR_UNSUPPORTED` after the SCF and is **declined, not failed**:
`has_hessian` stays false, terco's message goes to the log, and the dispatch
differences gradients as it did before, which is what an RI-CCSD Hessian
still is. terco continues an SCF that stopped above a commutator of 1e-7
before its Hessian, replacing the state the energy was read from, so the
driver converges to 1e-8 for a Hessian up front. A functional's grid is held
fixed in it. The driver names entry points up to terco's C ABI 1.47 and CMake
refuses an older checkout by number (`MQC_TERCO_ABI_MINOR`): Hessian 1.42,
triplets and couplings 1.44, open-shell and spin-flip roots 1.45, field
derivatives 1.46, shieldings 1.47. **The terco bridge is not built in CI or in a default
build**: compile it with `-DMQC_ENABLE_TERCO=ON -DTERCO_ROOT=<checkout>`; with
`-DTERCO_LIBRARY` pointed at any file the library target compiles without a
terco build, which checks the interface and nothing else.

## Method names and prefixes

An `RI-`/`DF-` prefix parses to the same method type as the bare name, so the
intent is recovered in the reader by `method_wants_density_fitting` while the
spelling still exists. `ccsd` and `ccsd(t)` are separate method types, so the
triples survive the parse.

## Solvation Models

Through tblite, for xTB only:

- `ALPB` - Analytical Linearized Poisson-Boltzmann
- `GBSA` - Generalized Born with Solvent-Accessible Surface Area

Continuum solvation on the CPU ab initio path (`mqc_czt_pcm.f90`):

- `CPCM` - conductor-like, the scaled-conductor approximation
- `IEFPCM` - the integral-equation formalism

Both work with Hartree-Fock and DFT, restricted and unrestricted; see
`mqc_docs/source/continuum_solvation.rst`. 40+ solvents.

**MP2 in a continuum needs `keywords.pcm.correlation`**, and without it is
refused: `"pte"` solvates the reference and runs any MP2 on its orbitals;
`"ptd"` runs the reference and closed-shell `ri-mp2` in the gas phase, then
solves the continuum once against the relaxed MP2 density and adds that as
`energy%solvation` (`solvation_energy` in the output). The context is built
and then switched off for the SCF (`pcm_ctx%enabled = .false.`), so anything
else that reads it under PTD sees the gas phase. The relaxed density is
`czt_ri_mp2_gradient(..., relaxed_density=)`, which returns before any
derivative integral, with `fit_response` following the reference: **the
gradient's default fitted response is 2.4e-7 hartree off here** and is why an
exact-reference case would miss PySCF. `test_mqc_czt_mp2` holds the density to
a finite-field derivative. PTED needs the surface-charge response in the
Z-vector and is not implemented.
