# RI-MP2-F12

Closed-shell energy, ansatz 3C(FIX): amplitudes fixed at 1/2 (singlet) and 1/4
(triplet), the coupling term C, CABS singles, frozen core. `model.method`
`ri-mp2-f12`; `keywords.correlation.cabs_basis` and `.f12_exponent`.

| Piece | Where |
|---|---|
| three- and two-index geminal integrals | `integrals/mqc_czt_f12_integrals.F90` |
| CABS, union Fock matrix, V, X, B, C | `correlation/mqc_czt_ri_f12.f90` |
| what is refused, and the default CABS (`<basis>-optri`) | `f12_decline_reason`, `add_f12_correction` in the bridge |
| reference | `tools/cpu_validation/ri_f12_reference.py` |

Refused by name: a build without the integrals, gradients, Hessians, open
shells, spin scaling, Cartesian functions, ECPs, relativistic references,
continuum solvent.

## Integrals

- **`MQC_ENABLE_F12` is off by default**: libfint's `WITH_F12` compiles a 108 MB
  table (3.5 GB of compiler memory). The energies exist only in such a build;
  the validation cases carry `"requires": "f12"` and skip elsewhere, so read the
  skip count before believing a green suite says anything about F12.
- libfint has the exact kernels, `int2e_stg_sph` and `int2e_yp_sph` in module
  `cint_gen_f12`. The exponent goes in `env(PTR_F12_ZETA)`. No Gaussian fit.
- f = -exp(-zr)/z, f/r12 is the Yukawa kernel, and f^2 and the double commutator
  are both the Slater kernel at 2z.
- Only four-index spherical entry points exist. **A shell equal to one everywhere
  (l = 0, exponent zero) gives the three- and two-index integrals.** Normalise it
  by hand: the usual s normalisation of a zero exponent is a NaN.
- **The table also ends in distance**, at rho R^2 = 3^9. Up to libfint v0.11.0 the
  integral kept its last value beyond that: all-electron Ar2 at 40 bohr was off by
  8e-6 hartree at z = 1 and 2e-2 at z = 0.5, with exit 0. Only tight cores reach
  it, so single small molecules and frozen-core runs do not show it.
- The quadrature table stops at 13 roots, total angular momentum 24, and the
  library does not check. `check_f12_basis` does.

## Fitting

The metric is Coulomb and f is not, so every kernel needs the robust form
(pq|f|rs) = (pq|f|P)D + D(P|f|rs) - D(P|f|Q)D. What is left on water in
cc-pVDZ-F12: 8e-5 hartree with aug-cc-pVDZ-RIFIT, 9e-6 with aug-cc-pVTZ-RIFIT.
J and K over the union of orbital and complementary basis are exact.

## Cost

Ethanol, cc-pVDZ-F12, four threads: 15 s, of which 14 s is the exact Fock matrix
over the union (Psi4: 52 s on two). Everything else is under 0.5 s a stage, so
fitting J and K is the only optimisation worth making.

## References, and how each misleads

- **Psi4 `mp2-f12` is comparable at `f12_beta` 1.0 only.** Its fitted factor is
  -exp(-br), without the 1/b, so any other exponent gives another amplitude.
- At 1.0 it still differs from an exact Slater factor by its six-Gaussian fit:
  4e-5 hartree on water with a frozen core, 1.9e-4 without. Do not hold the
  implementation to Psi4 more tightly than that.
- `ri_f12_reference.py` matches Psi4 to 1e-9 when given the same Gaussian factor
  (H4, s functions, closed-form integrals; both spins and C). With libfint's
  exact factor it is the reference to pin against.
- PySCF's `mp2f12_slow` has no C term, calls itself in testing, and its wheels
  are built without the Slater integrals. It gave a positive energy here.
- The auxiliary centres carry no charge. Give them one and the nuclear
  attraction doubles.

Water, r(OH) from the validation geometry O (0, 0, 0.1173), H (0, +-0.7572,
-0.4692) angstrom, cc-pVDZ-F12 with its OptRI, z = 1.0, exact integrals:

| | hartree |
|---|---|
| CABS singles | -0.003248149 |
| MP2, frozen core | -0.241169493 |
| F12 correction, frozen core | -0.055369893 |
| MP2, all electrons | -0.264947781 |
| F12 correction, all electrons | -0.077149878 |
