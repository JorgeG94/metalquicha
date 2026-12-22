# RI-MP2-F12: scope

Not implemented. This is what was established before starting, and the order to
build it in. Replace it with what is true of the code as stages land.

## Target

Closed-shell RI-MP2-F12, ansatz 3C(FIX): fixed amplitudes (1/2 singlet, 1/4
triplet), the coupling term C, CABS singles, frozen core. Energy only.

Water, frozen core, correlation energy in hartree (Psi4, fitted):

| | plain MP2 | MP2-F12 |
|---|---|---|
| aug-cc-pVTZ | -0.26835 | |
| aug-cc-pVQZ | -0.28594 | |
| aug-cc-pV5Z | -0.29294 | |
| cc-pVDZ-F12 | | -0.29650 |
| cc-pVTZ-F12 | | -0.29924 |

## Integrals

- libfint has the exact Slater kernels, `int2e_stg_sph` and `int2e_yp_sph`
  (module `cint_gen_f12`), behind its own `WITH_F12`, off by default. The
  exponent goes in `env(PTR_F12_ZETA)`. No Gaussian fit is needed.
- They cover everything: f = -exp(-zr)/z, f/r12 from the Yukawa kernel, f^2 and
  the double commutator from the Slater kernel at 2z.
- Only four-index entry points exist, and only spherical. **A shell equal to one
  everywhere (l = 0, exponent zero) gives the three- and two-index integrals.**
  At z = 0 it reproduces `int3c2e` to 1e-13. Normalise it by hand: the usual
  s normalisation of a zero exponent is a NaN.
- s functions agree with one-dimensional quadrature to 1e-12.
- The quadrature table stops at 13 roots, so total angular momentum 24, and the
  library does not check. cc-pVQZ-F12 with its CABS and fitting sets needs 15.
- They are not in the public `libcint_fortran` module. That is a small libfint
  change, and a new pin.
- `WITH_F12` compiles a 108 MB table: libfint's notes say 106 s and 3.5 GB, and
  the archive grows to about 100 MB.

## Fitting

The metric is Coulomb and f is not, so f and f/r12 need the robust form
(pq|f|rs) = (pq|f|P)D + D(P|f|rs) - D(P|f|Q)D. It changes water's F12
correction by 1e-5 hartree against exact integrals in Psi4, cc-pVDZ-F12.

## References, and how each misleads

- **Psi4 `mp2-f12` is comparable at `f12_beta` 1.0 only.** Its fitted factor is
  -exp(-br), without the 1/b, so any other exponent gives another amplitude.
- At 1.0 it still differs from an exact Slater factor by its six-Gaussian fit:
  4e-5 hartree on water with a frozen core, 1.9e-4 without. Do not hold the
  implementation to Psi4 more tightly than that.
- A NumPy prototype of the equations matches Psi4 to 1e-9 when given the same
  Gaussian factor (H4, s functions, closed-form integrals; both spins and C).
  With libfint's exact factor it is the reference to pin against.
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

## Stages

1. **Reference and basis sets.** The prototype as a script under
   `tools/cpu_validation/`; cc-pVnZ-F12, their OptRI and the missing fitting
   sets (n = D, T, Q) as basis JSON.
2. **libfint.** Export the kernels publicly, move the pin, and add an option
   here that turns `WITH_F12` on. A build without it refuses the method by name.
3. **CABS and singles.** The complementary space by projection with a linear
   dependence cutoff; Fock, J and K over the union of the two bases, fitted.
   The singles alone are a checkable, useful result.
4. **V, X, B, C from three-index intermediates.** Correct first, against the
   reference table.
5. **Deck, bridge, validation, docs.** `"method": "ri-mp2-f12"`;
   `keywords.correlation.f12` with `cabs_basis` and `exponent`; output split into
   singles, MP2 and F12. Refused by name: gradients, open shells, Cartesian
   functions, a GPU backend, and any reference it has not been checked on.
6. **Speed.** B is the cost. Psi4 takes 52 s on ethanol (cc-pVDZ-F12, two
   threads) against 2 s for its plain fitted MP2 and 20 s for aug-cc-pVQZ.

Fragments come after: MBE of closed-shell energies should need only that the
CABS follow each fragment, but the caps and the ghosts of a counterpoise
correction both need a test first.

## Depends on

`keywords.correlation.aux_basis`, a fitting set for the correlation apart from
the reference's, comes with `feat/dlpno-mp2`. Without it stage 5 would add the
same keyword twice.
