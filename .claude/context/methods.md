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
