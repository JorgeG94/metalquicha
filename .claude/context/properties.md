# Properties and analyses

Excited states, NMR shieldings and couplings, Raman activities, and the
analyses run on a converged wave function. Read from `AGENTS.md`, which says when.

## Excited states

Excited states are not a method name and not a driver. `keywords.excited_states`
on an ordinary energy deck gives linear-response excitation energies -- `tda`
or `rpa`, singlets, triplets or `both` out of a closed shell, and unrestricted
roots out of an open one -- over Hartree-Fock or Kohn-Sham up to a
range-separated hybrid, with transition dipoles and oscillator strengths in
both gauges and natural transition orbital weights. Amplitudes come back at
`sum X^2 - sum Y^2 = 1/2` restricted and `sum_sigma (...) = 1` unrestricted,
and the factor in a transition moment moves with that convention rather than
separately. meta-GGA, VV10, density fitting, PCM, capped fragments, a
correlated reference and cuEST are refused by name rather than approximated.
See `mqc_docs/source/excited_states.rst`.

**terco has them too** (`set_excited_states` and `run_excited_states` in
`mqc_terco_driver`): TDA and RPA singlets, triplets or `both` of a closed
shell, the roots of an unrestricted reference, and spin-flip TDA, over HF,
LDA, GGA and global hybrids; the closed-shell ones over a density-fitted
reference as well (`trc_check_tddft` is asked for the functional and the f
shells before the SCF, so its rules are not copied). `terco_spin_manifold` is
the one place a deck's `method` and `spin` meet terco's `singlet` argument: 1
singlets, 0 triplets, 2 both, -2 spin flip, and 1 again for an open shell,
which has one spectrum and no manifolds. The rules about `spin_set` are the
CPU backend's, word for word in effect: a `spin` named over an open shell or
beside `sf-tda` is refused. `trc_tddft_spins` labels each root (1, 3, -1
unrestricted, -2 spin flip) and the driver refuses a code it does not know.
A spin-flip root gets `<S^2>` from `trc_tddft_spin_squares` and **no
transition moment is stored**, as on the CPU. `both` is `n_states` of each
manifold on either backend. terco normalises to `X.X - Y.Y = 1` with
`sqrt(2)` in the transition dipole where we have 1/2 and 2: the dipoles and
strengths are the same numbers and **must not be rescaled**. No velocity
gauge and no NTO weights come back; those arrays stay unallocated and the
writer leaves the keys out. terco's own default stops iterating a root its
guesses may have missed, and returned formaldehyde 6-31+G's fourth root as
its third: the driver asks for 24 cycles. **After `trc_run_tddft`,
`trc_run_gradient` is the excited state's**, so a gradient beside the block
is refused. On a host build of terco, water against the CPU backend: 1e-12
hartree on TDA triplets, 3e-10 on UHF TDA, 8e-11 on spin-flip roots.
**The CPU backend's paired RPA solver stagnates on the bent water cation**
(UHF/cc-pVDZ, worst residual 1.5e-2) though the reference is stable and
PySCF converges it, so terco's open-shell RPA is held to PySCF in
`test_mqc_terco_backend`, not to the CPU path.

**A Davidson can converge cleanly onto the wrong roots.** Every root it returns
is a true, converged eigenpair; a missing lower one leaves no trace in the
output. Two ways in, both met on real molecules: a guess too narrow to reach a
root (F2, which is why `GUESS_PER_ROOT` is 4), and a collapse that throws a
root away with the rest of the subspace because its Ritz value had not yet
come down past the last root solved for (bromobenzene/cc-pVDZ: a 0.2878
hartree singlet came back by rounding noise fifteen iterations late, and was
never found at all once the collapse kept ten vectors but still solved for
five). The TDA and Casida routes therefore track `ROOT_PADDING` roots past the
ones they converge. The paired RPA solver does not yet.

**Spin-flip is `keywords.excited_states.method: "sf-tda"`**, in its own
module, `mqc_czt_sf_tda`: collinear spin-flip TDA out of a high-spin
unrestricted reference (`molecular_multiplicity` 3 or more), alpha-occupied to
beta-virtual, `A = delta (e_a - e_i) - c_x (ij|ab)`. No Coulomb term and **no
exchange-correlation kernel**, so every functional class runs, a pure one
returns orbital-energy gaps (and warns), and `bhhlyp` is the usual choice.
The exchange matrix of the transition density, which is neither symmetric nor
antisymmetric, is two `response_mean_field` calls added: the symmetric half
with `triplet=.true.` and the antisymmetric half with `minus=.true.`.
**Reversing the sign of the antisymmetric half is 0.83 hartree off on
methylene and still gives a symmetric matrix**; `test_mqc_czt_sf_tda` holds
the operator to the matrix written out from four-index integrals, which is
the only thing that sees it. Each root carries `<S^2>` (`sf_spin_square`,
`result%excited_spin_square`, `spin_square` in the output): near 0 a singlet,
near 2 the reference's own `M_S - 1` component, near 1 a mixture to discard.
The label is `STATE_SPIN_SPIN_FLIP`, and an unset `spin` is stored as
"spin-flip" by the reader; a deck that sets `spin` is refused. Roots are
relative to the reference and are **not** dropped when negative. No transition
moments. References: `tools/cpu_validation/sf_tda_reference.py` (dense, PySCF
integrals; its `<S^2>` also by brute force over determinants) and pyscf-forge's
`pyscf.sftda`, which agree to 1e-14 hartree. The new result array travels
through both MPI sends and both receives after `nto_leading_weight`.

**Spin-orbit coupling is `keywords.excited_states.spin_orbit`** (`somf`,
`one_electron`, `koseki`): a state interaction over the ground state and TDA
singlets and triplets of a closed shell. Two modules: `mqc_czt_spin_orbit`
(integrals/) builds `hso` with `H_SO = sum_k i hso_k s_k`, `alpha^2/2` folded
in, from libfint's `pnucxp`, `prinvxp` (Koseki) and `p1vxp1` (SOMF, contracted
`J - 3/2 (K + K')` exactly as `pyscf.prop.zfs.uhf.make_soc2e`); the prefactor
was checked on the Li2+ 2p splitting (29.5835 cm^-1, exact). `mqc_czt_soc_tda`
evaluates the one-body matrix element over each state's spin channels and
diagonalises the Hermitian matrix with `pic_heev` (pic-blas v0.4.0 on).
PySCF has no such module (`prop.zfs` is experimental and does not run), so the
reference is `tools/cpu_validation/soc_tda_reference.py`, whose formula is
checked against Slater determinants (2e-19). It diagonalises TDA densely:
**PySCF's Davidson flags H2S/cc-pVDZ roots unconverged at `conv_tol` 1e-10**
while the energies have stopped. Only phase-free numbers are pinned (coupling
summed over M_S, levels) -- and **not on a linear molecule**: a degenerate
pair's orientation is arbitrary, so HBr matched its levels to 5e-9 and missed
a singlet-triplet coupling by 7 cm^-1. Our spherical shells come in the basis
file's order, not PySCF's s-first order, so element indices in a unit test are
ours, not PySCF's.

**Phosphorescence rides on the same basis**: the dipole is spin-free, so it is
the same one-body formula with the spin factor the identity (S-T0 cancels,
T+/T- are diagonal), rotated into the levels with `pic_heev`'s vectors and
taken from level 1. `<0|mu|0>` is left out of the matrix -- a multiple of the
identity, invisible to any moment between orthogonal levels -- which also makes
it origin-free. The independent check that matters is the reference with the
coupling **switched off**: the singlet levels' strengths must be PySCF's own
`td.oscillator_strength()` (1e-15), which pins normalisation (|X|^2 = 1/2 there,
1 here) and the sqrt(2) of the singlet's ground element. Validation's runner has
absolute tolerances only, so the rates and lifetime are pinned at 1e-6 times
the largest rate or the lifetime; the sublevel strengths (1e-7..1e-5) are below
the strength tolerance, so it is the rates that pin them. The lowest triplet's
sublevels are picked by weight on its three components, averaged over
degenerate levels like everything else.

The SOMF pass is the expensive part: on bromobenzene/cc-pVDZ it costs about
what the whole SCF does. It uses both of `p1vxp1`'s symmetries (one quartet in
four) and is **not Schwarz-screened on purpose**: cc-pVDZ's shells are
generally contracted, few and wide, and only 3% of bromobenzene's quartets fall
below 1e-11 even by their exact largest element.

## NMR shieldings

NMR shieldings are `properties.nmr` on an energy deck: the shielding tensor
of every nucleus over gauge-including (London) orbitals, closed-shell
Hartree-Fock or Kohn-Sham (LDA, GGA, global hybrids) with exact integrals,
everything else refused by name. Two
modules. `mqc_czt_giao` is the integrals, through the field-derivative
entry points `libcint_fortran` exports from libfint v0.9.0 on
(`libcint_1e_igovlp_*` through `libcint_2e_ig1_*`). `mqc_czt_nmr` is the physics, term
for term `pyscf.prop.nmr.rhf`: the field is an imaginary antisymmetric
perturbation, so the coupled-perturbed operator is exchange only
(`response_mean_field` with `minus`), and the occupied-occupied block of the
first-order coefficients is fixed at `-s1/2`. **The tensor is not
symmetric**, first index the field and second the nuclear moment, and a
transposed result passes any symmetric check. The reference is
`pyscf.prop.nmr.RHF` from the separate `pyscf-properties` package, whose
packaged response callback assumes three vectors a call and fails under
current PySCF; pass it one that reshapes to any count.
**The two-electron field derivative is folded and screened**
(`giao_coulomb_exchange`): the gauge factor of a pair is `(1/2)(R_i - R_j) x r`,
so the integral vanishes on one centre, changes sign under `i <-> j` and keeps
the ordinary symmetry in `k, l` -- a quarter of the quartets at most, each put
in the four places the full sum would. The screen's estimate of that factor
grows with the distance from the origin, so **test it with the molecule moved
off the origin**; `test_folding` holds the routine to the full sum written
out, to 1e-11, and `test_screen` does the same on three waters seven
angstroms apart, where the screen skips quartets and says how many -- on one
water it skips none, and a test there guards nothing. **The field response builds its coupling matrix once**
(`exchange_coupling`, through `build_hessian_mo`): the operator's two-electron
part is `(A-B)` less its diagonal, scaled by the exact-exchange fraction, and
`mo_transform_fits` decides whether it fits, per process, against a
budget that `set_memory_sharers` divides among the ranks on the node; otherwise every pass recomputes
the integrals (`integral_direct` forces that, and a test holds the two routes
together). A profile of a pass is all libfint -- the digestion is a tenth of
it -- so nothing in the direct route is left to tune but the pass count. Two
things that did not work: one Krylov subspace shared by the three directions
took the same fourteen passes as three separate ones, and applying the
operator to each new vector at its own shrinking length so the build could
screen on it saved a third and then **failed to converge** on triglycine,
its noise sitting at the 1e-10 tolerance. Measured on four threads, the
shielding step of a water hexamer in cc-pVDZ went from 27.7 s to 8.8 s and
triglycine's in 6-31G* from 78.8 s to 39.5 s direct, 28.9 s stored.
**Under a functional the potential does not respond to the field**, so a
pure functional has no coupled equations at all and `exchange_response`
returns zero without touching an integral; a hybrid scales exchange by
`xc%exx_fraction` in the first-order Fock matrix and the response alike.
What the functional adds is `giao_xc_potential`: the potential between a
function and the gauge derivative of another, `(1/2)(R x r) chi`, less its
transpose, on the grid, with that derivative's gradient for a GGA.
`pyscf.prop.nmr.rks`'s own `get_vxc_giao` fails under current PySCF (a block
size that is not a multiple of the grid's), so the reference is the same
formulas in one pass, held to the two numbers in that module's self-test --
and those were made with the old B3LYP, `b3lyp5` now, which is 0.02 ppm from
today's. **In a continuum the surface charges do not respond either**, to
the field or to a nucleus's contact field, so the couplings need nothing but
the solvated orbitals and the shieldings need one term: the gauge derivative
of the charges' potential, `giao_smeared_charges`. The charges are Gaussians,
and `int1e_ignuc` sums integer charges over every atom it is told of, so each
charge is put first in the atom list as a unit Gaussian nucleus and the
integral told there is one atom -- it still finds each shell's centre further
down the list. One pass over the shell pairs per surface point. No other
program here does a shielding in a continuum, so **the check is translation**:
6e-8 ppm with the term, 87 ppm without.
**In a fragmented run the shieldings are assembled like a gradient**:
`compute_mbe` notices that every term carries `nmr_shielding`, and
`accumulate_fragment_derivatives` folds each term's tensors onto the system
atoms with the expansion's collapsed weights, dropping caps. Nothing asks for
it -- the caller allocates nothing, unlike the gradient. The tensors travel
over MPI flattened to `(9, n_atoms)` after the dipole derivatives, in both
`send` routines and through `recv_shielding` in both receives; **the four have
to stay in step**. On four ranks the result is the serial one to 1e-11 ppm. The check that
needs no reference: at the level that reaches the whole system the result is
the unfragmented one, 1e-11 ppm on a water trimer. **Overlapping fragments
(GMBE) assemble them too, and are the way to cut through covalent bonds**:
`assemble_pie_shieldings` in `mqc_gmbe_fragment_distribution_scheme`, called
by the serial processor and the MPI coordinator alike, sums each atom over
the inclusion-exclusion terms that contain it. An intersection carries its
caps where its two fragments carry theirs, so a cap's disturbance enters
with both signs; measured on decane, six-carbon windows advancing two leave
carbon 0.41 ppm off, where disjoint two-carbon fragments at MBE(2) leave
18. **Reading each atom from the one fragment where it is furthest from a
cap was tried and is worse** -- 5.5 ppm on the same windows -- because a cap
two bonds away is still worth ppm to a carbon and nothing cancels it. A
window that overlaps its neighbour by one atom leaves that atom beside a cap
in every term. Couplings, counterpoise and embedding are not assembled,
and **a fragmented Hessian deck with `properties.nmr` is refused**: its terms
are displaced gradients, which lost the tensors and computed them 6N+1
times over. The validation manifest can pin shieldings
(`expected_nmr_isotropic`), because the energy does not notice whether they
were assembled. See
`mqc_docs/source/nmr_shielding.rst`.

**terco's shieldings** (`run_shieldings` in `mqc_terco_driver`) come back
from `trc_nmr_shieldings` as `(field, moment, atom)` in Fortran order, which
is `result%nmr_shielding`'s own, so nothing is transposed; in C the same
array reads `[atom][moment][field]`. `trc_check_nmr` answers before the SCF
and its message is passed on, but **it cannot know of a correlated method**,
which terco only refuses once that method's result is held: the driver names
that one itself, as it does for the couplings and the Raman activities.
2e-6 ppm from the CPU backend on water, every tensor element.

## Shieldings at points with no nucleus

`properties.nmr.probes` takes the shielding tensor at points in space, in
the unit and frame of the geometry (`schema.units` can make that Bohr, and
the probes then are too: `deck_in_bohr` in the adapter serves both); `nics`
in the output is the negative of its isotropic part. **json-fortran reads a
null as NaN, a logical as one or zero and a string as whatever it parses to
when asked for a real array**, so the reader checks each entry's type. **A probe is a nucleus to the shielding code**: the
field response is the molecule's and is solved once, and the nucleus enters
only as the origin of the last three integrals (`GIAO_A11`, `GIAO_A01GP`,
`GIAO_PRINVXP`), so the routine loops over atoms and then probes and a probe
on a nucleus returns that nucleus's tensor to the last digit. The frame the
backend works in is the deck's: nothing reorients the molecule, which the
benzene validation case would show as a probe that missed its carbon.
**PySCF refuses a ghost atom with no basis functions**, so the reference
(`tools/cpu_validation/nmr_probe_reference.py`) subclasses `Mole` to answer
`atom_coord` for an index past the last atom and lists that index in
`shielding_nuc`; its `dia` and `para` ask the molecule for nothing else.
Hartree-Fock only: `pyscf.prop.nmr.rks` does not run under the current
PySCF. Probes are refused in a fragmented run, where a point belongs to no
fragment. `nics_zz` is the zz component of the frame as written, so it is
the out-of-plane one only for a ring in the xy plane.

## Electric field gradients

`properties.electric_field_gradient` is the field gradient at each nucleus
(`mqc_czt_efg`), an expectation value of the closed-shell density, and the
quadrupole coupling constant `e Q Vzz / h` read from it. The electrons' part
is `ddrinv_matrices` about the nucleus with its trace removed: **that
derivative carries the density at the nucleus in its trace** (`-4 pi delta`),
which is the contact interaction's and not this one's, so removing the trace
does what PySCF does by adding `4 pi/3` of the orbital values there. Sign:
nuclei less electrons, positive where a positive charge's potential curves
upward, the convention of `pyscf.prop.efg`. **PySCF's table of quadrupole
moments has no signs** (17O, 7Li, 33S and 35Cl are negative), so its coupling
constants are not a reference; its tensors are, to 6e-9 at Hartree-Fock.
B3LYP agrees to 4e-6 only, the two quadratures under a `1/r^3` weight. The
isotope is the quadrupolar one (`quadrupolar_isotope` in
`mqc_nmr_isotopes`): the deuteron and 14N, not the 1H and 15N that the
couplings in hertz are quoted for. The twelve moments there carry a
`TODO(mqc)`: they were typed without the paper to hand. Open shells are
refused only because the property is wired on the closed-shell path; the
formula needs nothing but the total density. **A double hybrid never sets
`run_mp2`**, so a guard on that flag lets it through with its hybrid part's
density: the test is `xc%pt2_fraction`. **Only the Energy and Gradient
drivers carry a property like this to the output**: the semi-numerical
Hessian keeps energy, gradient and dipole from its displaced results, and
the multi-rank unfragmented Hessian copies none of them, so the reader
refuses other drivers (shieldings have the same hole and no such guard).
Under PCM the tensor is the solute's nuclei and polarised density; the
surface charges' own gradient, 0.005 a.u. on water, is not added, and the
documentation says so.

## Spin-spin couplings

Spin-spin couplings are `properties.spin_spin_coupling`, a separate request
from the shieldings: a deck may want either without the other.
`mqc_czt_spin_coupling` computes **all four of Ramsey's terms**, each the
isotropic part of its tensor, chosen by `properties.spin_spin_coupling.terms`
and all four by default; `result%spin_spin_coupling` is their sum and
`spin_spin_terms` each one. **terco has the contact term alone** and fills
only the sum, which the writer then labels `fermi_contact`; since the default
request is for four, its driver warns, and refuses a `terms` without the
contact term. The Fermi-contact term is term for
term `pyscf.prop.ssc`'s `make_fc`: the right-hand side for nucleus `A` is
`(4 pi / 3) phi_a(R_A) phi_i(R_A)`, from `eval_ao_block` at the nuclei, and
the response is a *triplet* one, through `cphf_solve(..., triplet=.true.)`.
**That flag has to reach `xc_kernel_cache_fill` as well as the operator**: a
cache filled for singlets is refused by the triplet kernel, which is how it
was found. A triplet-unstable reference makes the operator indefinite and the
solve says so; at Hartree-Fock that is common and is the method's failure,
not a bug. What is stored is the reduced coupling in atomic units;
`mqc_nmr_isotopes` holds the observed isotope and g factor per element (13C,
not 12C) and turns it into hertz in the writer. **The contact term is the
property most sensitive to the basis**: `pcj-0` to `pcj-2` (couplings) and
`pcsseg-0` to `pcsseg-2` (shieldings) are in `MQC_BASIS_SETS`, hydrogen to
argon, and water's H-H coupling at B3LYP/pcJ-1 is -5.2 Hz against about -7
measured. See
`mqc_docs/source/spin_spin_coupling.rst`.

**The contact and dipolar terms are one operator per nucleus**, the symmetric
tensor `dd(1/r) + 4 pi delta I`, which is `ddrinv_matrices` plus the orbital
values at the nucleus and reproduces PySCF's `int1e_sa01sp` combination to
1e-13: libfint has no `sa01sp`. Six triplet solves give both, the contact
part being the trace taken of the right-hand sides and of the responses, and
the two do not mix in the isotropic coupling. **The spin-dipole term is small
and is a difference in either program** (`make_fcsd` less `make_fc`), so it
agrees to 8e-6 of itself where the others agree to 1e-7. The paramagnetic
term is the imaginary response `solve_field_response` in `mqc_czt_nmr` solves
for a shielding, with `s1 = 0` and `int1e_prinvxp` about each nucleus; that
routine takes any number of perturbations, and the caller batches them so
that its Krylov subspaces stay within a fixed 500 MB, **each batch a call of
its own that transforms the coupling matrix again** (marked `TODO(mqc)`).
Its sign and the
bra-ket order of the integral do not need knowing: the term is bilinear in
the operator. Exact exchange is all it couples through, so a pure functional
solves it in one step. **Whether the deck named `terms` travels with the
mask** (`spin_spin_terms_named`): a range-separated functional has no
paramagnetic term, which is left out of the default four with a warning and
refused when named, and terco refuses any named list but the contact term
alone. A meta-GGA has no triplet kernel either, so only the diamagnetic term
is left to it. **libfint has no three-centre one-electron integral**, which is what
PySCF's diamagnetic term is built from, so that term is a quadrature of
`rho (r_A . r_B) / (r_A^3 r_B^3)` on a level-5 molecular grid: 2e-7 from
PySCF's own quadrature. Between hydrogens the two orbital terms are a few
hertz each and nearly cancel; that is physics, and a sign error in one shows
as their sum, not as either.

**terco's couplings** (`run_spin_coupling`) are the Fermi-contact term
and nothing else: never label them the full `J`. `trc_spin_coupling_matrices`
returns hertz and the reduced coupling in 10^19 T^2/J; the driver stores the
reduced one in atomic units, through `reduced_to_si`, because the writer
makes the hertz from this program's own isotope table. Where terco has an
isotope for both atoms its hertz are compared with ours and a difference
warns: that is two isotope tables, not two couplings. Caps and ghosts are
refused as on the CPU; terco gives a ghost centre no isotope. 3e-9 relative
from the CPU backend on water.

## NMR spectra from the outputs

`python/mqc/spectra.py` draws the one- and two-dimensional NMR spectra from
`nmr_shielding` and `spin_spin_coupling` alone; it runs no calculation, and
only the Overhauser pair needs anything else, a geometry, which **the output
file does not carry**. `cosy` and `tocsy` share `_coherence_transfer`: the
lowering operator after the first pulse, a mixer (a pulse, or
`exp(-i H_J t)`), the raising operator at detection, in the eigenstates
`_hamiltonian_blocks` gives the one-dimensional `_exact_lines` too. The work
is the square of the number of transitions, sixteenfold a nucleus, hence
`MAX_2D_SPINS = 8` and networks cut by `min_coupling_hz`. **A line put on its
nearest grid point makes two antiphase lines closer than a step cancel to
exactly nothing**, where the truth is small and goes as `J^2`; on the surface
lines are shared between two points in proportion. **A peak's strength is
not read off the surface, or off any grid a line was moved to**: off the
surface it carries the dispersive tail of every other peak and moves 10 per
cent between 1024 and 2048 points, and off a window binned at a quarter of
the line width an unresolved antiphase peak came out a third low
(`(J/fwhm)^2` is the closed form for two weakly coupled spins). Each pair of
places is therefore summed from its own lines' exact complex Lorentzians on
points an eighth of a width apart, which gives the closed form to 6e-6.
**Averaging a coupling over a set of carbons before the transfer function is
none of their couplings**: `hsqc` and `hmbc` sum over the carbons of a set,
each with its own couplings and its own count of attached hydrogens, as
`dept` does. `noesy` and `roesy`
are `exp(-R t)` of the full relaxation matrix with the tumbling time and the
mixing time as inputs; their check is the two-spin closed form, the sign
change at `omega tau = sqrt(5)/2`, and 120.12 kHz for two protons an angstrom
apart. In the slow limit the volumes add up to the nuclei only as `1/tau`:
0.9 per cent short at 100 ns and 400 MHz, which is physics and not an error.
`hsqc` and `hmbc` are transfer efficiencies of the computed couplings and do
use the couplings to carbon, which `nmr` leaves out.

## Static polarizability

`properties.polarizability` on an energy deck: `static_polarizability` in
`mqc_czt_cphf`, called from the bridge beside the spin-spin couplings, written
as a top-level `polarizability` section (`write_polarizability_section`).
Closed-shell HF and KS, exact integrals, gas phase; open shells, MP2/CC,
density fitting, PCM and ECPs are refused in the bridge and any fragmented run
in the adapter. **`static_polarizability` reads its `xc` on `present()`
alone**, so the bridge calls it without the argument for Hartree-Fock; passing
the inactive context would drop exchange from the response. The reference is
PySCF's dipole in a finite field, differenced at 1e-3 and 2e-3 a.u. and
extrapolated, which shares no formula with the solve: 1e-6 Bohr^3 or better
on water in cc-pVDZ for HF, PBE, B3LYP, wB97X, TPSS and wB97X-V. Only HF and
B3LYP are kept as decks. A Raman run fills the same `result%polarizability`,
so its output carries the section too.

terco's (`run_polarizability` in `mqc_terco_driver`) is HF, restricted or
unrestricted, and closed-shell LDA, GGA and global hybrids, **in Cartesian
shells only**: `trc_run_polarizability` refuses a spherical basis, and only
after the SCF. There is no check function in its ABI for this one, so
`refuse_polarizability` repeats terco's rules and has to follow them. A basis
with nothing above p counts as spherical here, so the driver hands it over as
Cartesian for a polarizability; the two are the same functions.

## Raman activities

Raman activities are `properties.raman` on a Hessian deck, closed-shell HF or
KS with exact integrals. `mqc_czt_raman` has three routes to the polarizability's
Cartesian derivatives. The default, `polarizability_derivatives_analytic`, is
Hartree-Fock only and differences nothing: the gradient formula holds in a
field, so its second field derivative is the same contraction at `D^kl` and
`W^kl`, plus `Tr(D^k G^x[D^l])`. `D^kl` is six more `cphf_solve`s through
`mo_rhs`, with its diagonal blocks fixed by idempotency; `W^kl` is the product
rule on `(1/2) D F D`. **The two-electron terms pair two different
densities**, `D^kl` with `D` and `D^k` with `D^l`, and come from one
`two_electron_deriv_many` pass over a stack of all ten: each pairing is then
two traces over an atom's functions, *both orders*, because the sum over an
atom is on the first index alone (`add_pairing`). It used to be eighteen
`two_electron_gradient` calls, a product of two densities taken as the
difference of the gradient at their sum and at each -- ten times the time,
and a subtraction of nearly equal numbers. **The nine response solves share
one `(A+B)`**: `cphf_solve` iterates one right-hand side at a time with an
integral pass per iteration, about a hundred passes for nine, so where
`mo_transform_fits` allows the matrix is built once by `build_hessian_mo`,
factorized, and each solve is a back-substitution (`integral_direct` forces
the iteration; a test holds the two to 1e-9, where they land 2e-11 apart,
and asserts each call took the route it was meant to). The factorized route
refuses what the iterated one does: a reference with no gap, and one where
`b . (A+B)^-1 b` is not positive, which proves a saddle. The LU goes through
`factorize_response` in `mqc_czt_cphf`, which is where `MQC_SEQUENTIAL_BLAS`
is visible. The derivative pass over the ten-density stack holds two
potentials per density per thread, so it is taken in pieces against
`memory_budget`. Measured on four threads,
the Raman step of a Hessian run went from 24.8 s to 2.2 s on propane in
cc-pVDZ and from 55.2 s to 5.5 s on a water hexamer in 6-31G*. Its
check is the translational sum rule, 1e-13, and PySCF's differences
*extrapolated to zero step*; the plain ones are 3e-5 off, their own error. **A
Kohn-Sham reference takes the same route**, LDA, GGA and global hybrids
(`xc=` to `polarizability_derivatives_analytic`); a meta-GGA, a
range-separated hybrid and VV10 take the next one. Three additions, each a
derivative of the functional further: the kernel in every response solve,
`xc_kernel2_apply(D; D^k, D^l)` in the second-order Fock matrix -- there
whatever `D^kl` is, because the potential is not linear in the density -- and
in the gradient `xc_potential_gradient(D, D^kl)` plus `xc_kernel_gradient(D;
D^k, D^l)`, the derivative of `Tr(P_a f_xc P_b)` with all three densities
held and the grid moving. Both are threaded over grid blocks with a private
gradient per thread; **an internal procedure called from the parallel region
reaches the host's variable, not the thread's private copy**, so the block's
error is passed to `report_failure` as an argument. The exchange term is
`two_electron_deriv_many(..., exx_fraction=)`. **A context that was never
created is present, inactive, and says its exchange fraction is zero**: it is
what the bridge holds for Hartree-Fock, and passing it down made the mean
field one with no exchange, activities of 33.8 for 45.8 on water with every
test green. The routine forwards the context only when it is active, and
`has_functional` in `mqc_czt_response_product` is the test everywhere there
-- never `present(xc)` alone. No other program gives a
Kohn-Sham reference number here, so the check is the finite-field route,
which shares no formula with it, *extrapolated over two field strengths*:
1e-7 for an LDA and a GGA, 2e-7 for B3LYP at fields of 4e-3 and 2e-3.
**Unextrapolated it is 1e-4 off and hides a missing term; at smaller fields
the hybrid's reference is the noisy one** (7e-6 at 2e-3 and 1e-3), the
exchange build's noise divided by the field squared. The KS solves are
iterated, since the factorized matrix has no kernel, and **`cphf_solve` now
advances its right-hand sides in lockstep**, `LOCKSTEP_GROUP` at a time, one
`response_product` per iteration for every member still unconverged: each
member's iterates are the ones it would have had alone, and nine solves cost
two solves' passes. Every caller of `cphf_solve` gets that. On four
threads at B3LYP the Raman step is 22 s against the field route's 56 on
propane in cc-pVDZ, and 50 against 157 on a water hexamer in 6-31G*. `polarizability_derivatives_field`
differences the analytic gradient twice over twelve electric fields --
thirteen SCFs and gradients whatever the molecule's size, the field entering
through `run_czt_rhf`'s `h_extra` and its own gradient term added by hand,
since `czt_scf_gradient` does not know about it. The other,
`polarizability_derivatives`, differences `static_polarizability`
over `6N` displaced geometries, each a fresh molecule, SCF and response solve.
**The mixed second difference does not vanish where symmetry says the
derivative does**: its error carries `F_k^2 F_l^2` terms, which are even, so
a small nonzero `xy` component is truncation and not noise -- it falls by
four when the field is halved. **A fragmented Hessian run assembles them
too**: `compute_mbe` sets `compute_raman` when the dipole derivatives are
being assembled and every term carries `polarizability_derivatives`, and they
go through `redistribute_cap_dipole_derivatives`, which moves whole columns
and so takes six rows as it takes three. Over MPI they follow the dipole
derivatives in both sends and both receives. **The MPI coordinator ordinarily
flattens a fragmented Hessian into displaced gradients, and a queue of
gradients never computes a polarizability derivative**: the activities were
silently absent on more than one rank until `expand_displacements` learned to
stand down for `properties%raman`, leaving each fragment whole on one rank.
Found by running it under `mpirun`, not by reading it. The full expansion of a water
trimer reproduces the unfragmented activities to 8e-10; at the pair level a
*band's* total is within a per cent while single modes are off by half,
because the assembled Hessian mixes near-degenerate stretches differently --
compare bands. The bridge calls any route on the analytic-Hessian branch,
and the analytic and finite-field ones on a declined Hessian too
(`raman_derivatives`, contained in `run_czt_hf`): a capped fragment has no
analytic Hessian, and `hf_calc_hessian` carries the derivatives across the
`result%destroy()` that precedes the differenced one. **That capped path runs
and is unvalidated** -- caps change the fragments, so no expansion order
reproduces the whole molecule to check against;
`compute_raman_activities` in `mqc_vibrational_analysis` projects the result
on the modes beside the IR intensities. Two things cost time to find. **The
displaced SCFs need an orbital gradient of 1e-10**: at 1e-8 the derivatives
were 3e-6 off, the noise divided by the step. **A reference built from
another program's Hessian has to project out rotations too**, or a mode that
mixes with one differs by 0.1 cm-1 and 0.1 in its activity at a geometry
that is not a stationary point, which every sample geometry is not. The
reference is PySCF's Hessian with PySCF's own coupled-perturbed
polarizability differenced, through `cphf.solve`.

**On terco the activities come with terco's analytic Hessian or not at
all** (`set_hessian`, `run_hessian`, `run_field_derivatives`).
`trc_run_field_derivatives(raman)` gives `(3, 3N)` dipole and `(6, 3N)`
polarizability derivatives in the result's own layouts, xx, yy, zz, xy, xz,
yz. `trc_check_field_derivatives` answers before the SCF: a refusal is an
error when `properties.raman` asked, and otherwise only costs the infrared
intensities, with a line in the log. A Raman request that reaches the driver
without `want_hessian` -- another `keywords.hessian.method`, or a dispersion
correction, whose Hessian the dispatch differences without asking -- is
refused by name, where the CPU backend skips with a warning. 3e-10 bohr^2
from the CPU backend's analytic derivatives on water. **terco's dipole
derivatives move a functional's grid with the nuclei and the CPU backend's
hold it fixed**, so B3LYP infrared intensities differ by the grid's error and
not by a bug: 1.4e-3 km/mol on water at grid level 3, 8e-5 at 5, 1.5e-5 at 7,
with the Hessians within 1e-8 throughout. Hartree-Fock has no such gap. **Compare the last
`3N - 6` modes only**: the six in front are translations and rotations in a
mixture the diagonaliser chose, and their "intensities" differ by 100 km/mol
between two backends whose vibrations agree to 1e-4.

## Analyses on a converged wave function

Under `properties`, beside `keywords`: `bonding_analysis` (the quasi-atomic
analysis), `charges`, `bond_orders`, `fukui` and `natural_orbitals`. None
changes an energy, and a failure in one *that only the converged wave function
decides* is a warning, not an error.

**What the deck decides about the bonding analysis is an error before the
SCF.** `check_quao_request` in `mqc_czt_bonding` holds every refusal that
needs the molecule and the request and no orbital: an effective core
potential, a set that does not exist or lacks an element, a set of another
Hamiltonian than the molecule's, an energy table under X2C, a charge without
`atom_charges` for the two no-sharing tables, and for `adaptation_split` a
ghost centre and Cartesian d. `run_czt_hf` and
`run_czt_mcscf` call it through `check_bonding_request` right after the
molecule is built, which is the first point where the potential and the
Cartesian shells are facts, and `run_quao_analysis` calls it again for a
caller without a deck. Before this, all of them surfaced in
`run_czt_bonding_analysis` as "the bonding analysis could not run" after a
converged SCF, on a run that exited 0 -- and on main any bonding analysis
under X2C had been a hard error, so the minimal-basis work had made it
weaker. Three things found on the way: **`no_sharing` alone got past the PCM
and the chain-of-spheres refusals**, which tested `energy_decomposition` and
`adaptation_split` while the analysis switches the tables on for all three;
**a triplet with an even electron count was analysed as a closed shell**,
since the counting refuses an odd count and nothing else, and the bridge now
refuses an open shell it has two sets of orbitals for; and **an effective core
potential was not refused at all unless the count happened to go negative**
-- a molecule with enough light atoms beside one heavy one has more occupied
orbitals than all-electron cores, and would have had orbitals that are not
there counted as core. A refusal test should assert `result%has_error` *and*
`.not. result%has_energy`: the first alone passes for a refusal made too late.

**An open-shell term of an expansion is skipped with a warning, not refused.**
main did that for an odd electron count, kept the energy, and had
`decide_pair_properties` say that the bond index is not assembled; the refusal
above, reached from inside an expansion, stopped a run after other terms had
finished. An up-front refusal would have failed decks that ran on main, for an
analysis that is optional beside the energy. `is_expansion_term` tells a term
from a molecule by `local_to_global`, which only a fragment cut from a system
has. `model.unrestricted` on a closed shell is not the deck's to decide
either: the analysis runs when the two spins' densities came out the same.

**An open shell is analysed on one set of orbitals: restricted open-shell
Hartree-Fock, or a full valence CASSCF started from it.** `run_quao_analysis`
takes `multiplicity`, and without `occupations` reads `orbitals` as the doubly
occupied ones, then `multiplicity - 1` singly occupied. The definitions and the
choices behind them are in `bonding_analysis.rst` ("Open shells and ions").
What cost time or would have:

- *the orbitals `run_czt_uhf` returns for a restricted open shell are not that
  list.* Each spin's set diagonalises its own Fock matrix, which mixes the
  doubly and singly occupied ones among alpha's. `restricted_open_orbitals`
  separates the three blocks and makes each canonical in the spin-averaged Fock
  matrix, read off the two sets of energies without a Fock build. That average
  is PySCF's, so the core/valence division and a CASCI over counts agree with it.
- *`mcscf.full_valence` split its electrons in halves whatever the
  multiplicity*, so a triplet deck was solved as a singlet and said nothing.
  `n_alpha - n_beta` comes from the multiplicity now, and `valence_select`
  counts singly occupied orbitals as occupied.
- *`no_sharing` on a charged molecule solved for the neutral one's electron
  count.* The count was the sum of the atoms' neutral valences and nothing
  compared it with the molecule's; a cation of charge two got a table of
  another molecule. `atom_charges` settles it, and without it a charge is
  refused.
- *an ROHF determinant's two-particle density is the closed-shell expression
  plus a cumulant*, `-d_ps d_qr/2` over the singly occupied orbitals
  (`high_spin_cumulant`), so the atom and atom-pair tables go through the
  correlated route and sum to the SCF energy.
- *a non-full-valence `casscf` or `casci` of an open shell now counts its
  singly occupied natural orbitals as occupied when it builds the valence
  space.* It took the lower half, `N/2`, which for a triplet left one of two
  equivalent orbitals to be recovered by projection.
- *`M_S` does not matter* and was checked rather than assumed: every density is
  spin-summed, and the projection on electron counts commutes with spin.
- *H2+ has a residue at long range that is not an error*: 0.50 millihartree of
  kinetic energy in 6-31G in orbital modification and minus that in
  interference, 0.14 in cc-pVTZ. The empty odd orbital comes from the minimal
  basis's 1s, not the basis set's. A CASSCF does not touch it, having nothing
  in it.
- *a stretched H2+ is the one case where the SCF guess decides*: PySCF from
  `minao` localised the electron at 40 bohr, and on the proton. The reference
  diagonalises the core Hamiltonian for one electron.

`davidson_lowest_of_spin` is `davidson_lowest_singlet` for unequal counts: no
exchange of the two spins' strings to symmetrise under, and none needed, since
`M_S = S` holds no lower spin; the penalty is taken off the eigenvalue again.
An odd-electron CASSCF has an energy alone. Its gradient, NEVPT2 and ORMAS
are refused by name because nobody has compared them, not for a known defect.

**`energy_decomposition` alone on an ion has no energy of formation** unless
`atom_charges` says which atom is the ion: `ieda_free_atom` comes back
unallocated, which is what the writer reads for "no such number". It used to
subtract neutral atoms and print H2+ as unbound by 0.41 hartree. Not refused,
as `no_sharing` is: the atoms and pairs are right without it, and an anion has
no `atom_charges` that would be accepted.

**The chemical core is chosen by projection, not by counting from the
bottom** (`select_core_orbitals`): of the first `n_occupied` orbitals, the
`n_core` with the most weight in the atoms' core minimal-basis shells, read
off the `< MO | A#a >` matrix the valence-virtual step already has. It was
`orbitals(:, 1:n_core)` in five places, and that is the order of orbital
energies, or of occupations: in KF the fluorine 2s (-1.26 hartree) lies below
the potassium 3p (-0.93, -0.91), so a fluorine 2s was core and a potassium 3p
valence. The ordinary tables were wrong with it -- four fluorine "p lone
pairs" and no donation -- and `adaptation_split` turned it into rows of +17.2
and -18.4 hartree for KF and +36.4 and -38.8 for GaF that summed to the right
total; main has the same count. Chosen by weight the rows are +1.02 and -0.83,
and they agree with the reference script to 1e-6, **which had the same bug
and a second one behind it**: PySCF lays an atom's shells out s before p, the
set file lists the core first, and the script's core and valence ranges
assumed the file's order -- true for hydrogen to neon, which is all it had
been run on. `minimal_file_order` matches shells by exponents and
coefficients, since every s shell of an atom shares its primitives. It is a
*choice among the orbitals as given*, so everything whose core already came
first is unchanged to the bit, and a correlated density stays diagonal in its
natural orbitals; orbitals that are neither (under 0.75 for a core one, over
0.25 for a valence one; 0.96 and 0.03 are the worst met) are refused.
**A weight of 0.5 as the dividing line does not catch a 45-degree mixture**:
its two orbitals come out at 0.65 and 0.37, because the cross term adds to
one and takes from the other. `free_atom_hybrids` also refuses below 0.5 now
(`MIN_CORRESPONDENCE`); 0.1 let KF through at 0.103, and the lowest sensible
value seen is CaO's 0.84.

**An inactive orbital is not a core orbital, and the weight test above cannot
say so** (`mqc_czt_core_space`, `check_core_space`). F2 in 6-31G with one
lone-pair hole was analysed as if it were: orbital modification 37204 mEh,
Coulombic -36576, the total right and nothing flagged. What it cost to find out:

- *It is a mixture there and not a swap.* The hole goes to one combination of
  the pairs along the axis; the five others are full in every determinant
  (occupation 2 to 1e-15). The core and those are one closed space, any
  division of it is the same wave function, and the optimiser leaves it where
  rounding took it. **Six runs of one deck at one energy (to 1e-12) gave 1937,
  2554, 5964, 11133, 16348 and 37204 mEh.** HF, which looked sound at 175,
  gave 175 to 184. A second run of a deck is a test worth making.
- *Each inactive orbital held 0.02 to 0.25 of a lone pair, so each passed the
  0.75 line.* Water was caught because its core is exchanged outright: the
  orbital with the weight was not the inactive one.
- *The measure is the Hartree-Fock core, not the atoms'.* Canonical core
  orbitals already have 0.04 of themselves outside the atoms' core shells in
  KF and GaF and 0.16 in CaO; over them F2's 0.02 does not show. What is
  asked is the most any combination of the Hartree-Fock core orbitals has
  outside the core (one less the smallest squared singular value), so neither
  basis nor choice of orbitals enters.
- *Two lines, because there are two faults.* In orbitals that are also full
  (the wave function does not say): over 0.001, or anything at all where an
  optimisation over the valence shell left one full. Anywhere: over 0.035.
  The second is not a wide gap. Full valence CASSCFs go up to 0.015, but
  0.021 in BF and 0.025 in AlF in cc-pVTZ; one-hole NH2F is 0.052 to 0.106;
  water, H2S and HOF 1.0. A CASSCF's core does mix with its fullest valence
  orbital, and a few thousandths put 100 mEh in the core shell of the orbital
  modification, which PySCF agrees with.
- **"Orbital modification, core" in the table by shell shows it at once**:
  under 3 mEh for a core that stayed, 38 at 0.0014, hartrees at 0.1.
- *AVAS had the same fault.* Its projector has the rank of the reference
  functions, so the other occupied orbitals are degenerate at zero and come
  back mixed: 0.18 of the 1s in HF, 0.42 in NaCl. Only the second was refused.
- F2's uneven atoms (8.99 and 9.01 electrons, up to 8.97 and 9.03) had two
  causes, the division of the core and that of the lone pairs from the bond, and
  holding the core removed only the first: 8.96 and 9.04 were still there with
  `freeze_core` (next paragraph). The wave function breaks no symmetry: Mulliken
  populations of its whole density are 9 to 1e-9.
- *Judge every direction that left, not the worst of either space.* A core that
  lies better in the atoms' shells than Hartree-Fock's was improved, and is
  taken; but compared by the least character of each space, a calcium 3p the
  optimisation freed of the oxygen 2s covered for 0.15 of an oxygen 1s put into
  a lone pair. `core_was_lost` pairs the two spaces by singular vectors and asks
  for a gain that is positive over all the directions past the line. **One
  direction can hide it as well**: with the 1s and the 3p both in it the 3p's
  gain covered for 0.109 of the 1s, so each atom's core functions are asked too,
  and before anything else: CaO's canonical 3p with 0.010 of itself in the oxygen
  2s crosses no line and has cost a calcium function 0.07.
  CaO's RI-MP2 density passes at 0.40 and should: no atom's core function loses
  more than 0.029, the 3p along the bond goes from 0.851 to 0.892 of its
  function, and no core orbital has less than 0.89 of itself in the core shells. GaF's
  CASSCF still passes at 0.067: one direction left, the 3d/2s mixture of its
  canonical orbitals, and it gained. **Two directions that lost equal shares have
  arbitrary singular vectors**, so it is the smallest eigenvalue of the gain
  over them that is asked and not each vector's own.
- *Advice in a refusal has to work for the route that hit it.* A relaxed density
  is not told a frozen count (every one from 5 to 10 is refused for KF), and an
  AVAS space is sent to `full_valence`, having neither lone pairs to close nor
  `freeze_core`. That is named for a core left open and no other; it counts nine
  orbitals for gallium where the minimal basis has fourteen, so the count is
  given where the two differ.
- **A frozen core is the remedy for a core left open and not an improvement.** It
  is not variational in the core. Ethane in the paper's basis: 0.012 mEh in the
  energy, 22 in T and in V of formation, T + E of formation 26.5 against 4.3
  relaxed (both on `mcscf_cartesian` atoms), and the exclusion row 3746.9 where
  the paper has 3801.5 and the relaxed core 3802.7. So the owner freezes only
  runs with lone-pair holes; full valence CASSCFs and zero-hole ORMAS relax it,
  and rows with the core in them do not compare across the two.
- **`-V/T` of formation is not 2 at a minimum in the paper's basis, and how far off
  depends on the molecule and the free atom.** C2F4 with no hole at its own
  minimum in 6-311++G(3df,3pd) (C-C 1.33076, C-F 1.31811 Angstrom, 123.554
  degrees, gradient 8e-7): 2.0551 from `mcscf_cartesian` atoms, 2.1214 from
  `mcscf`, 2.1282 from `uhf`, which is T + E of formation of -39.9, -83.9 and
  -87.9 mEh, and 2.0160 with the core held. Ethane's 4.3 was no measure of the
  basis. An estimate of 2 mEh for C2F4, made from ethane and from F2 and CH3F
  away from their minima, was in the run kit as a check before it was run. A
  virial figure is a check only against the same number measured at a converged
  minimum in the same basis.

**The subspaces need not be a property of the wave function, and then the
confined table is not either** (`mqc_ormas_partition`,
`mqc_czt_lone_pair_space`). F2 with one hole and its core held read 1466 to 4978
mEh of orbital modification at one energy, HF 330 to 510, with each atom's claims
taken of one subspace at a time. What it cost to find out:

- *It is the representation and not the state.* Runs half a hartree apart in a
  row had one AO density (1e-9), one kinetic energy (5e-11) and one set of natural
  occupations. Turning the orbitals at random inside each subspace moves no row
  in the ninth decimal, so orientation, localization and string rotations are
  sound. What differs is the span of the lone pairs: the free rotation is
  between the one that carries the hole and the bond.
- *Five of F2's six lone pairs are full in every determinant*, which was
  computed: the natural occupations are 2 to 1e-16 for five orbitals, and the
  holes are a 3 by 3 matrix with eigenvalues of both signs, a closed curve of
  lone pairs. The atoms are alike at two points of it.
- *Thousands of mEh are how far that is from atoms.* The mean atomic character
  goes from 0.83 to 0.97 over the curve in STO-3G and a run stopped at 0.90, and
  with that much of one atom's orbitals on the other the intra-atomic rows and
  the Coulombic one move by hartrees, opposite ways.
- *The rule is the character itself.* `settle_partition` takes the highest. In
  HF and HCl the maximum is the free localization's own value to 1e-16, so the
  orbitals are the free ones and the table is the free table to the last row. It
  is reached twice, with different orbitals called the bond, and the fuller lone
  pairs (1.97 against 1.89 electrons) decide the names. Until the claims were
  taken from the whole space there, those two gave 337.8 and 525.4 for the free
  478.4, so the tie-break decided a row.
- *Write the partitions down, do not follow them.* Two holes and two bond orbitals
  are a matrix `M` with two eigenvalues of either sign or fewer, its lone pairs
  the null vectors and a plane over which it vanishes, and such planes come in
  **two families that do not meet** (a quadric's rulings). They run into one
  where an eigenvalue vanishes, which is near equilibrium. Following one curve
  by Newton steps from the partition given misses the other: stretched Cl2 (3.6 A
  in STO-3G) then reads one of two tables by its starting orbitals, and orbitals
  converged to 1e-6 are refused, since five null vectors of the leak that are no
  curve stop being null.
- *Take the angle from the side with the smallest eigenvalue* (`plane_at`), or two
  vectors of length 1e12 cancel. And with two small eigenvalues nearly all of a
  family is one partition and the rest passes in a small angle about the
  quarters, so the points looked at crowd there.
- *A secant search that ends returns its best point, not its last.* One returned
  the last, 2e-3 radian off, and only the test of two starts saw it.
- *Isolated partitions.* O2's triplet with one hole allowed in one orbital is the
  complete space's state in STO-3G, in a partition leaning to one atom (7.986 and
  8.014); in 6-31G it is not, by 4.3e-6 hartree. `leaves_the_space` asks that of
  the Hamiltonian, and frees the localization.
- *What it leaves outside is first order in the orbitals, so the line is above
  their convergence and not at rounding.* States of the complete space: up to
  5.7e-5 at a gradient of 1e-6, 4.7e-7 at 1e-8 (water, three holes). States the
  windows took something from: 7.8e-4 or more. The line is 2e-4, and a confined
  analysis converges to 1e-8 whether or not the energy of formation is asked for
  (`needs_tight_orbitals`); at 1e-6 with a line of 1e-6 the same water was refused
  without `adaptation_split` and free with it.
- *For other isolated partitions* `find_images` finds the sign changes of natural
  orbitals that leave the two-particle density alone, a linear system over two
  elements, and the partitions they lead to. That is reflections and inversions,
  not a rotation that mixes degenerate orbitals (a threefold axis). A descent from
  every exchange of a lone pair with a bond orbital finds nothing in 13 molecules,
  O2's included.
- *Uneven atoms in a symmetric state may be a tie and not a partition.* O2 with
  three lone pairs, 7.54 and 8.46, has a symmetric partition; both atoms claim
  the third pair equally and rounding chose. `select_atomic_claims` refuses.
- *Windows that exclude nothing* (two holes in any single-bonded diatomic) hold
  the wave function whatever the partition, and the localization is freed.
- **A polyatomic molecule has one partition, and the energy chooses it.** Its
  softest rotation takes 1e-5 to 1e-3 of the norm out. Against the partition made
  of atomic orbitals the optimised one gains 2.1 mEh in water, 6.2 in H2O2, 3.7 in
  N2H2 (one hole) and 2.55 in CF2 (two), so it is not a matter of microhartrees
  and no convergence brings the atoms back. The lone pairs tilt into the bonds:
  water's hydrogens have 0.619 and 0.660 electrons. Zero-hole runs tilt too. All of
  it repeats, and none of it is a fault of the analysis.
- **The tilt goes into exclusion and the Coulombic row, not into orbital
  modification**, whose orbitals are claimed of the whole valence space: H2O2 one
  hole 376 mEh against 364 free, but exclusion 2183 against 1230 and Coulombic
  -1242 against -129; CF2 two holes 534 against 425, 7241 against 1308, -6814
  against -349. So those two rows do not compare across partitions, and a sound
  orbital modification says nothing about the partition. The warning on atomic
  character (0.05) misses H2O2 (0.041).
- **On a partition of atomic orbitals the confined table is the free one**, every
  row to rounding, in H2O2, N2H2, water, CF2, F2, HF and HCl with zero to two
  holes. `mcscf.ormas.lone_pair_partition: "atomic"` (`methods.md`) optimises on
  such a partition: 19 molecules, basis sets and hole counts agree to 1e-6 mEh in
  E, T and V of all seven rows, where the energy's lone pairs have them up to 6500
  apart. So there `restrict_localization` only saves the size of the complete
  space, and a gap between the two tables is a fault. The two `_atomic` decks
  pin all seven rows to PySCF's orbitals and resolution; a second script, written
  from the paper's definitions for a review, gave water's first three to 2e-6 mEh
  and H2O2's to 5e-4. For rows one to three the agreement takes precursors claimed
  of the whole valence space (`claim_the_whole_space`), the paper's definition
  (section 3.2, step i: "the set of all molecular orbitals"; the union over atoms
  "spans the full molecular valence space"). Claimed of a subspace at a time, water
  in 6-31G has 215 of orbital modification for the free 315.
- **With whole-space precursors the free atom always corresponds** (0.99), so
  `free_atom_hybrids` cannot see quasi-atomic orbitals that are not the atom's.
  `adapted_atomic_orbitals` asks it of their overlap with the claims, at the same
  0.5: BF 0.46, CO 0.37 and N2 0.32 with one hole in STO-3G, refused, and 0.88 to
  0.92 localized freely. CO with two holes passes at 0.504, a table nobody should
  read (Coulombic -1507 for -185). With atomic lone pairs all four pass and are
  the free table, and cost 25, 12, 6.5 and (two holes) 0.3 mEh over the energy's.
- *The rest is the optimiser's threshold*, and more so where the fourth eigenvalue
  of `M` is small. At 1e-8 a row of F2 or Cl2 spreads by 1e-4 mEh near equilibrium
  and by up to 0.14 (Cl2, 3.475 A) and 0.37 (F2, 2.455 A) in STO-3G where the second
  family appears; exclusion, Coulombic and interference, never orbital
  modification. The eigenvalue goes as the square of the error in the orbitals
  until it is one: over 1e-10 the spread is 0.01 mEh or more, and past 5e-4 it is
  under that again, which are the two ends of the warning. Atomic lone pairs are
  not warned of (`rests_on_convergence`): their partition is the free one by the
  constraint and not by a family's maximum, and F2 in 6-31G, eigenvalue 2.7e-4 to
  3.7e-4, has its rows within 0.012 mEh from 1e-5 to 1e-8 at ten lengths. Holding
  the free orbitals is not reason enough by itself. The character is second
  order in the orbitals, so agreeing to 1e-9 is 3e-5 in them and in the rows; and
  the warning was right about an atomic run while one could still end on hybrids
  that would not stay. Exclusion steps there by 8 to 9 mEh in 0.005 to 0.01 A.
- **A stretched bond's wave function is itself one of several**, by the starting
  orbitals: F2 at 2.60 A, Cl2 at 3.65 and ClF at 2.60 end 1.5e-4 to 1.6e-4 hartree
  apart, with different rows. That is the optimiser's, and a scan can jump by it.
- The wave function is carried by the string rotations of the complete space, exact
  to rounding for the vector given, which is itself converged to that threshold.

**A relaxed density's core does not hold two electrons per orbital.** The
atoms table added `2*core` to each atom whatever the occupations said: NaF at
RI-MP2/cc-pVTZ on `caambs` totalled 19.8379 where the correlating table of
the same run had 19.8944 in the same orbitals, the difference being a core
natural orbital at 2.0565. With `occupations` present the core's own density
goes to atoms through core quasi-atomic orbitals; `atom_populations` returns
the table, which was only ever printed, so a test can hold the two totals
together.

**That same NaF density is now refused, and the refusal is the right answer.**
Its natural orbital at 2.0565 is not a core orbital: it has 0.70 of itself in
the atoms' core shells, and its partner 0.29. The default frozen core takes
sodium's 2p, which lies beside fluorine's 2s, and the relaxed density's
frozen-active block divides by that gap. Natural orbitals carry their
occupations with them, so they can be selected but not rotated apart, and the
core test refuses the mixture by name. With `n_frozen_core: 2` the core is
separable and the two totals agree at 19.891057. Hartree-Fock on NaF is
unaffected: its canonical orbitals are not mixed.

**Three bonding refusals live in the config adapter, because no backend can
make them** (`check_bonding_analysis_support`): an energy table beside
`"type": "none"`, which reaches no analysis; the whole analysis on cuEST,
whose driver never reads a bonding keyword and so dropped the request without
the warning even `bond_orders` gets; and the energy tables under
`keywords.pcm` on terco, which converges solvated orbitals and calls
`run_czt_bonding_analysis` after its own SCF, past the CPU bridge's refusal.
Neither GPU driver compiles without its library, so a refusal written there
is one nobody on a CPU build has run; the adapter's are tested on the type,
as `check_counterpoise_support`'s cuEST refusal is. `run_czt_bonding_analysis`
repeats the continuum and open-shell checks as a warning, for a caller that
reaches it without the adapter.

**Bond orders and the QUAO bond index are assembled over an MBE** (any driver
but `InteractionEnergy`, disjoint fragments only; GMBE and the embedded
schemes refuse in `check_bond_order_support`). `compute_mbe` folds each term's
`bond_orders` and `quao_rows%atom_bond_index` in with the same collapsed
weights as the Hessian, a pair with a cap in it dropped
(`accumulate_fragment_pair_matrix`). At MBE(N) it is the unfragmented matrix to
1e-14, capped or not, which is what the two validation decks pin against
PySCF. Until this was added a fragmented deck computed every term's matrix,
printed nothing, wrote nothing and said nothing; and `result_send` never sent
`bond_orders`, so a worker's were lost even had anything summed them. The QUAO
kinetic bond order is not expanded: its per-term interaction tables are what
`InteractionEnergy` reports instead.

**The free-atom minimal basis is chosen by name**,
`properties.bonding_analysis.minimal_basis`, a file stem under
`basis_sets/aambs/`; absent is `aambs`, the table transcribed from GAMESS, and
that default must not move. `mqc_aambs` takes the set as a trailing optional
argument everywhere and reads three things from a generated file beyond the
shells: the top-level `relativistic` (`none` or `sfx2c1e`), the top-level
`correlating_basis` (the stem of a companion file of atomic correlating
shells), and each element's `free_atom` block. Three facts the code leans on:
**the chemical core count is the same in every shipped set and the valence
count is not** (`aambs-x2c` is full valence: 28 elements, lithium to cadmium,
carry more valence orbitals than the transcribed table gives them). Every
count is read from the set in use -- the populations, the screened-nucleus
split, the no-sharing analysis, `resolve_formation` and `uhf_free_atom_t`,
which carries the name as a component because a provider's `solve` has no
argument for it. They read the default set until review of the pull request;
no shipped combination moved, because only the core count was read where
`aambs-x2c` can run and the energy resolution is refused under X2C, but a
set that stops at argon answered for potassium from another table, and a
generated full-valence set would have met free atoms with fewer orbitals than
its own atoms. On such a set the unrestricted free atom is refused by name
where it leaves a valence shell empty (lithium's 2p);
**a set and the molecule must share a Hamiltonian**
(`check_minimal_basis_hamiltonian` refuses a mismatch either way, since a
relativistic core projected on a non-relativistic one reads as deformation);
and **correlating shells are never in `electron_shells`**, because every reader
counts the minimal basis from that list. The generator is
`tools/aambs/`, in Python on PySCF, by the owner's decision; the design and the
decisions taken are in `mqc_docs/source/developer_aambs_generation.rst`.

**A correlated density's remainder is assigned to atoms by
`mqc_czt_correlating`** when the set names a correlating basis: the external
space (the orbital space less core and valence-internal) is projected on all
atoms' correlating shells by SVD, each atom claims its share, and the claims
are orthogonalised symmetrically. It reports electrons in the quasi-atomic
orbitals, in the correlating ones and in neither, which add up to the trace.
Called from `run_quao_analysis` whenever `occupations` is present; a molecular
basis with fewer external orbitals than the shells have functions is a
warning, not an error. What the report prints is `quao_correlating_t`
(`src/core/mqc_quao_correlating_types.f90`), built by `summarize_correlating`
and printed from it, so the table and the file cannot disagree: it is
`result%quao_correlating`, the `bonding_correlating` section of the output and
`Result.bonding_correlating` in Python, and the two RI-MP2 water decks pin it.
Until review of the pull request the result never left `run_quao_analysis`:
no caller passed `correlating=`, and the table printed only when verbose.
**It is not sent between ranks and not assembled over fragments**, like
`formation_resolution` and the `ieda_*` arrays, so `check_bonding_analysis_support`
refuses the fragmented run that would build it in every term -- fragments, a
relaxed density or an MCSCF method, and a set whose file names a
`correlating_basis` -- rather than leave the output without it. That check
reads the set's file from the adapter, and lets a set it cannot read pass:
the backend refuses that with the molecule in hand. `properties.density: "relaxed"` now points the
bonding analysis at the relaxed RI-MP2 density's natural orbitals as well as
the charges and bond orders (`relaxed_bonding_analysis` in `run_czt_hf`); it
has no two-particle density, so the energy tables are refused with it.
`test_mqc_correlating` holds the construction to what is true for any shells,
on STO-3G standing in for them: an exact-capture case is the only one with a
known answer and no reference program.

**The energy of formation is resolved by `properties.bonding_analysis.adaptation_split`**
(`mqc_czt_ieda_formation`, Section 5 of Del Angel Cruz, Gordon and Ruedenberg,
JACS 147, 42262 (2025)): the paper's seven rows with E, T and V, and per atom
the three steps free atom -> promoted free atom -> molecule-adapted orbitals
(MAAO, the paper's QUAO*) -> quasi-atom of `Psi0`. All four atomic energies
are one expression, `intra_atomic_parts`, with `Psi0`'s density matrices; only
the orbitals change. It runs the no-sharing analysis and **not** the dense
atom-pair tables: it needs the packed integrals only. Ethane in the paper's
basis (186 functions, CAS(14,14)) runs in 5.5 minutes on four cores, nearly
all of it the CI; `energy_decomposition` at that size wants a
9.6 GB array and a copy of it. Unfragmented, neutral, all-electron, gas phase, spherical d and f;
everything else refused by name. The result is `result%formation_resolution`
and the `bonding_formation` section of the output, which the two validation
decks pin against PySCF.

**A restricted (ORMAS) wave function is analysed in its own space when the
localization is confined to its subspaces** (`restrict_localization`), and
only then. `transform_restricted_ci` rotates it by one minor matrix per
subspace, `project_no_sharing_restricted` projects the flat vector, and
`ormas_density_matrices` gives the densities and the spin; nothing has the size
of the rectangle. The reference for that route is the other one: hand
`run_quao_analysis` the same vector as a rectangle in `ci` with the partition
beside it and the localization is confined just the same. The two agree to
2e-13 hartree in every row on ethane in STO-3G with the C-C pair cut apart from
the C-H bonds (4,669,632 determinants of 11,778,624).
What it cost to find out:

- **The partition decides whether the table means anything.** Occupied against
  virtual -- what a deck's `subspaces` by energy usually is -- leaves ethane's
  carbons with closed shells and its hydrogens empty; the expanded route then
  reported E(Psi0) -73.73 hartree out of a neutral part of 0.00%, which was
  renormalised rounding. `ormas.lone_pair_holes`
  makes the partition that works.
- **A wave function that lies in a second partition is carried there, and past
  `MAX_RECTANGLE` determinants of the complete space not by projection.** That
  used to end a run after its CI with no table. A table on the partition given
  is not the way out: two partitions of one F2 wave function are thousands of
  millihartree apart in a row, so it would be of wherever the optimiser stopped.
  None is needed. In a space that large the other partition is always the image
  of the one given under sign changes `S` of natural orbitals (the pairs of holes
  that have a continuum of them have `n` squared determinants), and `S psi = psi`
  has in the orbitals `S phi` the coefficients `psi` has in `phi`: the same
  vector. That `S` leaves `psi` alone is only known from its densities there, so
  `solve_in_partition` starts the CI over the new orbitals from that vector, a few
  products if it is right, and refuses the table where the energy or the density
  come out different.
- **The norm `Psi0` keeps cannot say whether it does**, and `NEUTRAL_FLOOR`
  catches only a norm of nothing. Water cut that way with windows of two keeps
  0.30% and printed an orbital modification of 4707 mEh; ethane's right answer
  keeps 2%. `mqc_czt_confinement` asks one atom at a time instead: the chance
  that independent electrons with its density block leave it neutral, confined
  over free, refused under a tenth. Over 73 molecule and basis pairs the sound
  partitions gave 0.41 or more and the others 0.017 or less. The bridge asks it
  of the reference determinant before the CI and `run_quao_analysis` of the
  converged density.
- **That does not catch a partition that only makes the orbitals less atomic.**
  N2 with its two lowest orbitals apart keeps 43% of the norm and neutral atoms,
  and its Coulombic row reads -3280 mEh in 6-31G against -369 with the lone pairs
  apart. The mean atomic character shows it (0.78 against 0.92 free; sound
  partitions lose 0.04 at most), but the damage comes by degrees, so it warns
  above 0.05 and refuses nothing.
- **A share threshold makes the energy surface discontinuous.** BH2F's B-F bond
  crosses 0.9 between 1.30 and 1.32 A and the energy jumps 9 mEh. Al-F, Be-F,
  Mg-F and Na-O are above it at equilibrium. `ormas.lone_pairs` counts the pairs
  per atom, and a scan needs it. In a linear molecule fluorine localizes into
  one lone pair and three bent bonds, so BeHF's count is one, not three; it then
  keeps 2.77% of the norm against the complete space's 2.82%.
- **Jacobi sweeps do not converge lone pairs about a bond.** NH2F was short of
  its Boys maximum after 3000, and `boys_localize` says nothing at its limit:
  E(Psi) was 5.5e-7 off and a row 3.7e-4. `boys_maximum` finishes with Newton
  steps on the full Hessian, and errors where it does not reach a maximum. The
  other callers of `boys_localize` still take what the sweeps leave.
- `no_sharing_ci: "resolve"` solves the complete space, so beside a restriction
  it resolved another wave function than the one reported. Refused.
- **Pick lone pairs by their share over quasi-atomic orbitals, not by overlap
  with the free atoms' orbitals.** Those of different atoms overlap, so 0.91 of
  water's O-H bond is "on" the oxygen; over the orthonormal set it is 0.68
  against 0.998 for a lone pair.
- **A subspace held full is inactive, everywhere.** Taken out of the CI
  (`split_closed_subspaces`), C2F4 with closed lone pairs is a CAS(12,12) and a
  two-minute run, where the closure excited out of every pair and one sigma was
  12 Tflop. Taken as a parameter in the orbital optimisation, the core/lone
  pair rotation had no curvature and mixed the two: 7 hartree in the core shell
  of the orbital modification, minus 7 in the valence, and a total that showed
  nothing. In the natural orbitals it was degenerate with the core and the
  analysis refused the result. What the optimisation leaves in the two is still
  the path's, so the closed orbitals are canonicalised at the end
  (`canonicalize_closed`): without it the Coulombic and interference sharing
  rows sat 1.4e-6 from the reference, opposite ways.
- **Holes in the lone pairs move the rows by up to 40 mEh, on fixed orbitals.**
  C2F4 on Hartree-Fock orbitals, one hole (18.4 million determinants) against
  none, STO-3G: promotion, modification and exclusion together 7126.7 from
  7165.2, Coulombic -2665.7 from -2653.6, interference -6274.5 from -6239.2. In
  6-31G: 7484.5 from 7505.8, -2829.3 from -2826.7, -5979.9 from -5946.9.
- **Geometry moves a table more than rounding does.** Repeats over 1, 2 and 3
  threads agree to 3e-6 millihartree; displacing every atom by up to 1e-7 A moves T
  and V by up to 1e-3, linearly (plus and minus average back to 3e-6). A
  "nudge" test has to take that out before it calls a table unstable.
- An ORMAS-SCF through the bridge reported an energy of **zero**, swallowed the
  optimiser's errors and accepted it unconverged, since the branch that took the
  result was the complete space's alone.
- With no hole the ORMAS-SCF is the CASSCF of the bonds with the lone pairs
  inactive, so PySCF checks it: water in 6-31G, CASSCF(4,4), to 3e-12.
- One or more holes on optimised orbitals converges, but the core is then
  seldom the inactive orbitals, and the analysis refuses it unless
  `mcscf.freeze_core` holds it.

**The MAAOs need each atom's precursors**, the per-atom singular vectors
`quasi_atomic_orbitals` used to discard after orthogonalising them; they are
`quao_result_t%precursors` now, and only each atom's *span* of them means
anything (orientation rotates `orbitals` and leaves them alone). An atom's
MAAOs are `B c (c^T c)^(-1/2)` with `B` an orthonormal basis of that span and
`c = B^T S Q`: the orthogonal polar factor again. Every atom-level number is a
trace over one atom's orbitals, so **none of it depends on the orientation**
-- the reference script does not orient at all and agrees to 5e-8.

**The free atom is behind `free_atom_provider_t`** (`mqc_czt_free_atom`), and
`run_quao_analysis` is the one place that picks it (`free_atom_provider=`,
default `uhf_free_atom_t`), or by name from `free_atom=`, which is the deck's
`properties.bonding_analysis.free_atom`. A provider returns the energy by part and shell,
a minimal set of whole shells in the atom's own slice of the molecular basis,
and the integrals over them. **An unrestricted determinant has no such set**
-- a spatial orbital per spin, and none for the empty component of an open
shell -- so the UHF provider takes the leading natural orbitals of the
*spherically averaged* spin-summed density and separates 1s from 2s with the
Fock operator of that density, because both occupations are 2 and the
natural orbitals cannot. Its promotion row therefore carries the atom's spin
polarisation (oxygen's core "promotes" by -0.2 mh), and it is not the paper's
MCSCF atom: rows one and two and the total depend on the provider, **rows
three to seven do not**, which is what makes them comparable with the paper
whatever the free atom. The free atom's orbitals get the molecule's
hybridisation from the orthogonal factor of `<free | MAAO>`, core and valence
blocks separately; where the QUAOs were built against the same free-atom
orbitals that is exactly the rotation taking an atom's precursors to its
MAAOs.

**The paper's free atom is, inferred from its Table 2, a CAS(4,4) averaged over
the three components of 3P in Cartesian d and f functions, beside a molecule in
spherical ones** (`mcscf_free_atom_t`, `free_atom: "mcscf_cartesian"`). The
paper's text does not say; it defers to an SI nobody here has read, so word it
as an inference. The evidence is Table 2, whose E, V and T of carbon *and
hydrogen* that atom has to 0.1 and 0.001 millihartree, and for the molecule
that E(Psi) in spherical functions is the paper's to its last digit. **The
energy alone does not decide it**: -37703.0 is within half a millihartree of the spherical
atom (-37702.5) and to the digit also the one with 1s active (-37703.004);
T = 37694.9 against 37709.0 is what rules out the spherical one, and V the other.
Hydrogen's V and T, off in the third decimal in spherical functions, are the
independent confirmation. The Cartesian atom's T is 14 millihartree lower than
the spherical one's in the same shells, so ethane's kinetic energy of formation
moves by 28 with the angular form where the energy moves by 1: `"mcscf"`, in
the molecule's own functions, is the consistent choice for anything but this
comparison. Its orbitals are in another basis than the molecule's
(`free_atom_t%cartesian`), and `cartesian_form` in `mqc_czt_angular_form`
carries the molecule's into it.

**The paper's promotion row is, inferred from its Table 5, not the one its text
defines.** With that atom the total is -1005.0 and the first two rows sum to
the paper's 1459 within 0.4 in E, T and V, but divide 534.6 / 925.0 against 621.8 / 837.4. Section 5.2.3
says the free orbitals are "symmetry adapted to the hybridization of the
QUAOs"; Tables 4 to 6 are what the density matrices over the oriented QUAOs
give on the free atom's *unhybridised* 2s and 2p, the 2s in the place of a C-H
hybrid: 310.9, -179.2, 490.1, 546.7, -56.5 per carbon against the printed
310.9, -179.2, 490.1, 546.7, -56.6. What gave it away is that the differences
in V(n-e) and in T stood in the ratio of the 2s-2p differences of those
integrals, -3.05, so both computations had the same orbitals and another 2s
population: 0.93 here, 1.00 there. That is a numerical match and no more:
section 6.2.1 says promotion is "without changes in the free-atom orbitals",
and further on that the hybridisations "are accounted for in the
configurational promotion", so the text can be quoted for either. It is not
implemented as an option: it depends on the orientation and on which hybrid
the 2s replaces. `ethane_casscf_table.py` prints both.

**An ns pair that stays full cannot be told from the core by the energy.**
From three p electrons on, no component of the ground term excites it, so the
rotation of core s into ns has zero gradient and zero curvature and the MCSCF
stops on any mixture: water's first two rows came out +10.8 and -10.1 hartree
with every energy right and every identity satisfied, and the reference script
did the same. The pair is optimised as inactive -- which also
removes the null direction the optimiser stalled along in phosphorus -- and
`separate_closed_shells` tells it from the core with a Fock operator. **A test
of a free atom has to look at its core's kinetic energy, not only its energy.**
The element sweep pins T(valence) and T(core) of every MCSCF atom in both forms;
`ieda_formation_reference.py --atom-tables` prints the tables it holds.
Two more from the element sweep (`test_mqc_free_atoms`): `run_czt_rhf` ignores
`guess_density` unless `guess` names a kind that takes one, and magnesium went
to an excited closed shell 0.27 hartree up without it; and `run_czt_casscf`'s
test for a step too small to judge was an absolute 1e-12 hartree, below what
gallium's energy resolves, and scales with the energy now.

**`run_czt_casscf` averages states of any spin, and only selects them for a
singlet.** With `n_alpha /= n_beta` the roots are the lowest of that `M_S`
whatever their spin; the free atom checks `result%spins` and that the three
energies are one. A deck's `mcscf.n_states` is still refused for an open shell,
in the bridge.

**Ethane on Hartree-Fock orbitals has the paper's signs and not its numbers;
on CASSCF orbitals it has the numbers.** On a Hartree-Fock deck the CI is
over the Hartree-Fock valence and valence-virtual orbitals, not the MCSCF's;
rows three to seven, which no free atom enters, come out at 2489 / -252 / 786
/ -5438 millihartree against the paper's 3801.5 / -887.6 / 914.0 / -6292.0.
With the full valence CASSCF, E(Psi) -79.409909, they are 3802.7 / -888.0 /
913.8 / -6293.1, within 1.2 of the paper in E and 1.9 in any T or V, and the
energy of formation counted from the paper's MCSCF carbon is its -1005.0. So
do not read a Hartree-Fock deck's table as the paper's. The millihartree left
is not convergence (metalquicha and PySCF, both at a gradient below 1e-9, agree
to 0.001). It may be the geometry, which Table 3 gives to 0.001 A: not checked.
The count of neutral determinants, 75,720,
is the paper's.

**metalquicha and the PySCF reference,
`tools/cpu_validation/ethane_casscf_table.py`, give that table alike, and only
at a tight orbital threshold.** At 1e-6 metalquicha's `casscf` deck stops at a
gradient of 5e-7 after about 15 minutes on four cores, with the energy right and
rows up to 0.11 millihartree off; at 1e-9 it takes about 25, stops at 6e-10 on
-79.409908942828 (PySCF -79.409908942827) and has every entry to 0.001. One
direction does it, the 1s/2s rotation. The reference does not finish at this
size as it stands. Its three-root CI held to a residual of 1e-8 ran past ninety minutes
on four cores inside the first step of the orbital polish; one root, checked
for `<S^2>`, takes a minute, and the polish then converges in two or three steps.
PySCF's own CASSCF has the energy by macro iteration four and stalls at a
gradient of 6e-7 for as many iterations as it is given, so the driver stops
it at six. **The CI is the same size in every basis** -- a trial in STO-3G
costs what the paper's basis does in the CI and saves only the integrals.
With `free_atom: "mcscf_cartesian"` metalquicha's deck has a total of
-1005.019 / 1009.343 / -2014.362. Output to a file is buffered, so the
iteration table does not show until the buffer fills; `"level": "Verbose"` is
not enough to watch a run this long.

**One starting guess does not find a free atom's ground state.** From
Wolfsberg-Helmholz, unrestricted carbon in STO-3G converges -- aufbau and
self-consistently -- on 2s2p^3 at -36.905632 hartree, 0.29 above the
-37.198393 PySCF reaches; 6-31G and cc-pVDZ land right. It showed as ethane's
promotion row at -54 millihartree where the reference had +532, with rows
three to seven already agreeing to 1e-6. `uhf_free_atom_t` starts from
`minao`, Wolfsberg-Helmholz, the core Hamiltonian and SAP and keeps the
lowest. **`free_atom_energies` in `mqc_czt_atomic_guess` still starts from
one**, so the older energy-of-formation table is 0.29 hartree out per carbon
in STO-3G; recorded there as a TODO, not fixed here.

**Four guesses do not find it either, for an open d shell, and neither does a
stability analysis.** `lowest_unrestricted_atom` is what the free atom is now,
and each of its parts is there because an atom was wrong without it:

- *the multiplicity is the ground term's* (`ground_term_multiplicity`), not
  `hund_multiplicity`'s, which fills in Madelung order: chromium came out a
  quintet 45.4 millihartree above its septet in def2-SVP. Only chromium,
  niobium, molybdenum and palladium differ in *spin* to xenon; copper,
  silver, ruthenium and rhodium leave the Madelung order and keep its spin.
- *occupied valence orbitals are exchanged for empty ones, singly and in
  pairs, and the search restarts from every lower solution.* Two d electrons
  of one spin in real orbitals have a self-consistent solution for every
  pair of orbitals -- `(z2, x2-y2)` is the pure 3F at `A - 8B` and
  `(xy, x2-y2)` sits at `A + 4B` -- so cobalt, whose beta d electrons are
  such a pair, converges from every guess 84.0 millihartree too high in
  def2-SVP (59.3 in cc-pVDZ; iron 67.4, nickel 49.3). **That solution is a
  minimum in every orbital rotation**: PySCF's stability analysis, followed
  from eleven starts, does not leave it. Pairs are needed because one
  exchange cannot reach every pair from every other.
- *the empty valence orbitals are found by angular character, not by
  counting up from the highest occupied one.* In cc-pVDZ vanadium's lowest
  virtual orbitals are its 4p, below the two empty 3d; exchanging with those
  left it 12.3 millihartree up, and the PySCF reference, which made the same
  mistake at first, left iron 67 up.
- *a pair's two electrons are let lean apart*: the highest doubly occupied
  orbital mixed half and half with an empty one, oppositely for the two
  spins. Beryllium's spin-broken solution is 0.60 millihartree below the
  restricted one in def2-SVP (`<S^2>` 0.17), calcium's 0.09 in cc-pVDZ; and
  under an open shell, into the next angular momentum, scandium's 4s pair
  gives 0.26 in cc-pVDZ, which PySCF finds by following its stability
  analysis and nothing else here did.
- *orbitals mixed half and half* as well as exchanged, since an exchange is
  a rotation by a right angle.

The energy goes straight into the energy of formation: CoH at 1.54 A read
-44.7 millihartree and is +39.3; CrO at 1.62 A read -48.2 and is -2.8. (All of
triplets, from before the analysis resolved the lowest singlet: CoH is +95.1
now and CrO +42.7.)
`tools/cpu_validation/free_atom_reference.py` makes the same search with
PySCF's SCF, plus its stability analysis, and the two agree to 1e-10 on
hydrogen to krypton in def2-SVP and cc-pVDZ, seventy-one atoms
(`test_mqc_free_atoms`, LONG, eight minutes). **Past krypton the atom is
refused by name** (`FREE_ATOM_LAST_VERIFIED`), in the bridge before the SCF:
no all-electron basis here has been checked there. Two things about the
reference that cost time: PySCF throws away an SCF it does not call
converged, and manganese, iron and nickel stall at an orbital gradient
between 1e-8 and 1e-6 with the energy settled, so its threshold is 1e-5; and
several PySCF processes at once each take every core unless
`OMP_NUM_THREADS=1`, which made a ten-minute scan take an hour.

**Along a bond the interference and the total are smooth and the first four
rows need not be, because the core of a full valence CASSCF is only as
defined as its softest rotation** (`tools/bond_scan`, whose `examples/` hold
the curves). Once a 2s is doubly occupied in all but name, exchanging it with
the inactive 1s costs nothing, and the program prints that curvature as the
last column of its macro-iterations:

- *near 1e-3 hartree and below, rows one to four move by hundreds of
  millihartree while the energy, the interference and the sum stay put.* F2
  in cc-pVDZ at 2.40 A has orbital modification at +69.0 and Coulombic at
  -85.3 where both should be near zero. The free atom's core against the
  adapted one is +1.34 hartree of kinetic energy per fluorine at 1.5 A,
  against -0.02 on the fluorine of the Hartree-Fock deck of HF.
- *at zero it does not converge*: F2 at 1.65 A and from 2.45 A out, HF from
  3.2 A, 200 macro-iterations at a lowest curvature of zero to 1e-5 either
  side, the gradient stalled anywhere from 1e-3 to 2e-8.
- *or it converges on the wrong core, or on a triplet.* The analysis refuses
  the first by name. With an `orbital_convergence` of 1e-6 F2 at 4, 5 and
  6 A converges on a triplet; the analysis warns, solves for the singlet over
  those orbitals, and gives orbital modification +5648 and Coulombic -5608 at
  6 A, with every sum closed and an energy of formation that is right. So the
  sums say nothing here; look at the curvature, or at the two rows
  cancelling.
- *N2 has the same warning at 4.0 A (a triplet) and from 4.4 A (the septet)*,
  with a singlet between: the CI's single starting determinant again (the
  `TODO(mqc)` in `solve_ci`). The energy is smooth to 1e-6 hartree and
  orbital modification steps by 2.5 millihartree at each change of state. The
  septet's core is the good one: -0.1 there, against +4.9 for the singlet at
  3.6 A where the curvature is 5e-4.

The CASSCF's reference SCF always starts from its own guess: `scf.guess`,
`scf.second_order` and `scf.stability` are accepted beside `casscf` and do
nothing. HF at 4.2 A, whose DIIS does not converge, does with
`scf.level_shift` 0.3, and then meets the core mixing above.

**H2+ along its bond** (`h2_cation_hf`, cc-pVTZ, H and H+): the interference's
kinetic part is negative at every distance from 0.5 to 8 A, its potential part
negative inside 1.36 A and positive outside, and larger in size than the
kinetic one only inside 0.69 A. The formation's kinetic part changes sign at
1.44 A and its potential part at 1.95 A. No kinks.

**The limit of a CASSCF scan is not zero: it is minus the free atoms'
spin polarisation.** N2 goes to E +5.40, T -27.0, V +32.4 millihartree and F2
to +6.8, -16.8, +23.6, which is restricted open-shell less unrestricted for
two atoms in PySCF, to the digits given. H2 goes to zero.

**A Hartree-Fock deck does not dissociate in T and V, whatever its E does.**
The CI repairs the energy (E +20 to +30 for N2, F2 and HF) over orbitals
that restricted Hartree-Fock has spoilt, and orbital modification keeps the
damage: formation T and V stay at -907 and +927 for HF at 6 A, and -467 and
+496 for N2 at 5 A. Two kinds of jump also appear there, neither a defect of
the table. **The lowest singlet changes state**: F2 is a doubly degenerate one
with a hole in the pi shell from 3.00 to 3.35 A, which moves the formation T
by 172 and back by 179 with a continuous energy; PySCF's roots cross the same
way. **The SCF changes solution**: HF at 3.6 A by DIIS stops 18.9
millihartree above the one `scf.second_order` finds, and does not converge at
five of the points beyond.

**Which exchange is Coulombic is a convention, and the older tables use the
other one.** The paper files a term by the atoms of its *density-matrix
element*, so the exchange between one atom's valence and another's core is
Coulombic (eqs 4.23, 4.24); `two_electron_decomposition` files by the atoms
of the *integral's* two distributions and calls the same term interference.
The totals agree; the classical/interference split of the atom-pair tables
and the Coulombic/interference rows of the formation table differ by the
interatomic core exchange. For `Psi0` the valence two-centre exchange
`[AB|BA]` is all the interatomic exchange there is and goes with the Coulombic
row, as the paper says; for `Psi` it is interference (eq 4.28). It is kept in
its own array (`state_resolution_t%exchange`) so either reading can be taken.

**The rows are first order in the orbitals, the energy is second, and on a
CASSCF deck that shows.** The inactive-active rotation that trades the core's
1s for 2s character has a curvature of 0.02 hartree on water and moves the
kinetic energy by shell at order one, so a CASSCF converged to the default
orbital gradient reports an energy good to 1e-12 and rows 5e-6 from where
they settle (per-shell entries 9e-6). **So a deck that asks for
`adaptation_split` and names no `mcscf.orbital_convergence` gets 1e-8**
(`orbital_threshold` in the bridge, `FORMATION_ORBITAL_TOL`), with a line in the
log; one it names is kept, with a warning if looser. Whether it was named is
`mcscf%orbital_convergence_set`, carried from the reader. Not reaching it is
the usual error, on purpose: F2 at 6 A at 1e-6 had rows of +5648 and -5608
millihartree with every sum closed. The validation deck sets
1e-9, and anyone comparing the table between
two programs has to do the same on both. **The same trap caught the
reference, twice**: PySCF's CASSCF stalls at an orbital gradient near 1e-7,
and the gradient it then reports is built from a CI vector its Davidson
stopped on the *energy* for -- a residual of 7e-7 -- so it read 1e-11 at a
point that finite differences of the energy put at 6e-7. Two analytic
gradients agreed with each other and both were wrong, because both took the
same vector. `ground_state` in the reference script holds the vector to a
residual instead; with it the CASSCF route agrees to 4e-8, from 2e-4.

**The no-sharing CI is the lowest singlet of the space, and one starting
determinant does not find it.** Proved by diagonalising C2's whole CI matrix
(HF/def2-SVP, 1.243 A, 4900 determinants): the lowest diagonal element belongs
to an open-shell determinant, `H` connects it to 1216 others, and the lowest
eigenvalue of that block is the -75.496700438 hartree the default route
returned, a triplet, against -75.541410625 for the space. The Davidson never
leaves the starting determinant's symmetry except through rounding, which is
also why NiO changed with the thread count (-1581.283641, a higher
singlet, or -1581.318114, a triplet; the lowest singlet of that space is
-1581.293905). `davidson_lowest_singlet` differs from `davidson_lowest` in
three ways and each was needed:

- *spin*: the alpha/beta symmetrisation `davidson_lowest` already had for
  SA-CASSCF, **which leaves the quintets in** -- CrO and FeO given as singlets
  have one below -- so `add_spin_penalty` puts `S^2` on top. `S^2` is a sum of
  `E_pq E_qp`, so it goes into the folded tensor and costs nothing;
- *symmetry*: every starting vector carries a pseudo-random part of all
  determinants, from a fixed generator;
- *stopping*: three roots above the wanted one are followed (seven at first;
  "CASCI and CASSCF: which state" in `methods.md` has the comparison) until
  each has settled above it. A root can
  converge to 1e-10 while a lower one is still coming down. The settings
  past a million determinants, forced on the small cases, gave the same
  energies for C2, BN, O2 and Si2 and no converged answer for NiO, which is
  then refused: sixteen vectors are few for a dense spectrum.

It costs several times the sigma products: ethane's CAS(14,14) took 95
against 26 for one root (141 against 24 before a collapse kept half the
subspace, with 5.4 GB against 4.0), and the Hartree-Fock deck in the paper's
basis 5.5 minutes on four cores, E(Psi) -79.392640021094 as before.
**Neither
`transform` against `resolve` nor the residual catches a wrong root by
itself**, and a 200-iteration solve that had not converged was being used without a word:
`check_valence_ci` refuses it now. When comparing with PySCF the *reference*
has to be the same determinant first: NiO from `minao` alone settles on an
unstable RHF solution 15 millihartree up, whose valence space has another
spectrum, and C2 from Wolfsberg-Helmholz does the like here.
A `casscf` or `casci` deck has its own, cheaper way to the state its
multiplicity names (`.claude/context/methods.md`, "CASCI and CASSCF: which
state"); its wave function is inherited when it has the molecule's spin,
without asking whether it is the lowest one.

**The pair arrays hold the whole pair energy in both `(A,B)` and `(B,A)`, so
every term is deposited in full and the total is half the sum.** It is
tempting to halve a term because the loop reaches the pair in both orders;
that is the halving `state_energy` already does, and doing it twice leaves
every interatomic row a factor of two short while the table still looks
reasonable. `resolution_files_terms_by_atom` switches on one integral at a
time and reads the bin it lands in, which is what pins it.

`properties.natural_orbitals` diagonalises the most complete one-particle
density the method has (`mqc_czt_natural_orbitals`, density in the AO basis,
overlap orthogonalised canonically): the spin-summed density of an
unrestricted reference, or the relaxed density of closed-shell `ri-mp2` --
the same `relaxed_density` PTD uses, fetched once when both ask. The name of
the density is stored beside the occupations because occupations of different
densities are not comparable. **A relaxed density's occupations are not bound
to [0, 2]**; the summary clamps them for the unpaired-electron counts and the
report says when one strays. Conventional, spin-scaled and unrestricted MP2,
coupled cluster, and MP2 under PCM `pte` are refused by name. CASSCF reports
its own active-space occupations and does not go through this.

`properties.intrinsic_orbitals` is Knizia's IAO/IBO (`mqc_czt_iao`): IAO
charges and the occupied orbitals localised by Jacobi rotations on
`sum_i sum_A (Q_A^i)^p`, `p` 4 or 2, HF or KS only. Its formulas
are `pyscf.lo.iao` and `pyscf.lo.ibo`'s and its tests are pinned to them.
**An unrestricted reference is two separate analyses**, one per spin
(`intrinsic_one_spin` in the bridge): the IAOs depend on the occupied space,
so alpha's and beta's differ, and there is no one set to take a spin density
into. Charges are the two populations added, spin populations their
difference.
**Its minimal basis is `basis_sets/minao/iao.json` (Knizia's MINAO, cc-pVTZ
contractions), not `minao/minao.json`** (ANO-RCC, the initial guess's): two
bases share the name upstream and give intrinsic charges 0.03 apart on water.
**Two orbitals on one atom are indistinguishable to the functional**, so the
sweep skips a pair whose `A^2 + B^2` vanishes and converges on the gradient;
converging on the rotation angle never terminates.

Charge schemes are `mulliken`, `lowdin`, `chelpg`, `hirshfeld`, `mbis`; bond
order schemes are `mayer` and `wiberg_lowdin`. **Lowdin and Wiberg are Mulliken and
Mayer in the symmetrically orthogonalised basis**: `lowdin_density` in
`mqc_population_analysis` returns `S^1/2 D S^1/2`, and the existing routines
are called with it and `identity_overlap`. **The bare `wiberg` is refused by
the schema, by name**: an NBO analysis means the natural-atomic-orbital index
by it, which is a different number and is not implemented, so the scheme
here carries its basis in its name and the bare word is left for that one.

`properties.density: "relaxed"` points `charges` and `bond_orders` at that
same relaxed density; the default, `"scf"`, is the reference's whatever runs
on top, and `result%analysis_density` (the `density` field of both output
sections) says which. **The reference's dipole is withheld after a correlated
method on purpose**; the relaxed density's is published whenever that density
is built, through `publish_dipole` in the bridge.
