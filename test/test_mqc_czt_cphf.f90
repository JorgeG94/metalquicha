!! Coupled-perturbed Hartree-Fock
module test_mqc_czt_cphf
   !! The analytical polarizability against the field it is the derivative of.
   !!
   !! This is the rare response property that can be checked to convergence
   !! without any external reference, because the derivative it computes is one
   !! the SCF can be made to take numerically: apply a field, converge, read off
   !! the dipole, difference. So these tests are here rather than in
   !! `validation/`, which needs PySCF -- an agreement between an analytical
   !! derivative and a numerical one is worth as much as an agreement with
   !! another program, and it runs on every commit.
   !!
   !! **The dipole is differenced, not the energy.** Both would work, but
   !! `alpha = -d2E/dF2` needs a second difference, whose error grows as the SCF
   !! threshold over the step squared -- forcing a large step, whose truncation
   !! error is then the limit. Differencing the dipole is one derivative instead
   !! of two, so a 1e-3 field and an SCF converged to 1e-12 leave the check
   !! limited by the 1e-6 truncation of the central difference, which is six
   !! digits of agreement rather than three.
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use pic_types, only: dp
   use mqc_czt_integrals, only: czt_molecule_t, build_czt_molecule
   use mqc_czt_rhf, only: rhf_result_t, run_czt_rhf
   use mqc_czt_multipole, only: multipole_matrices
   use mqc_czt_direct, only: build_fock_direct, build_fock_direct_many, &
                             schwarz_bounds, direct_stats_t
   use mqc_czt_cphf, only: cphf_solve, static_polarizability, distributed_polarizability, &
                           build_hessian, build_hessian_mo, static_response_dense, &
                           dynamic_polarizability, dynamic_response_iterative, &
                           casimir_polder_frequencies, distributed_dynamic_cross, &
                           fitted_response_t, build_fitted_response
   use mqc_czt_response_product, only: response_product
   use mqc_czt_xc, only: xc_context_t, xc_context_create, xc_available, &
                         xc_kernel_cache_t, xc_kernel_cache_fill
   use mqc_calculation_defaults, only: EFP_RESPONSE_DENSE, EFP_RESPONSE_MATRIX_FREE
   use mqc_memory, only: set_memory_budget
   use omp_lib, only: omp_get_max_threads, omp_set_num_threads
   use pic_blas_interfaces, only: pic_gemm
   use mqc_error, only: error_t
   implicit none
   private

   public :: collect_mqc_czt_cphf_tests

   real(dp), parameter :: ANG = 1.8897261254578281_dp

   !! Field strength for the numerical derivative, atomic units.
   !!
   !! Small enough that the cubic term (the hyperpolarizability) contributes
   !! below the tolerance, large enough that the SCF threshold does not. Water
   !! has a first hyperpolarizability of order 10 a.u., so at 1e-3 the cubic
   !! contamination of a central difference is around 1e-5 relative -- and it
   !! cancels to leading order anyway, being an even-order effect in a central
   !! difference of the dipole.
   real(dp), parameter :: FIELD_STRENGTH = 1.0e-3_dp

   !! A memory budget of one byte, in the gigabytes `set_memory_budget` takes.
   !!
   !! Every cache weighed against `memory_budget` declines at this, which is
   !! how `test_cached_kernel_solve` reaches the uncached path without a
   !! switch that exists only for the test.
   real(dp), parameter :: BUDGET_OF_ONE_BYTE = 1.0e-9_dp

   !! CAM-B3LYP/STO-3G static polarizability of the water below, in Bohr^3,
   !! from PySCF 2.14 fed this repository's own basis JSON through
   !! `bse_to_pyscf` at `grids.level = 5`, libxc `HYB_GGA_XC_CAM_B3LYP` on both
   !! sides. The reference is a **dense** solve of `(A+B) U = -h`, with `(A+B)`
   !! probed column by column out of PySCF's own `gen_response`: its
   !! `Polarizability` class reaches the same tensor through
   !! `pyscf.scf.cphf.solve`, which carries about 5e-7 that its `tol` does not
   !! control. The two agree to 1e-10, and a finite field of the PySCF dipole
   !! at 1e-3 a.u. reproduces the dense number to 1.1e-6, which is the
   !! truncation of that difference.
   real(dp), parameter :: CAM_ALPHA_XX = 3.240594827159_dp
   real(dp), parameter :: CAM_ALPHA_YY = 0.040692221111_dp
   real(dp), parameter :: CAM_ALPHA_ZZ = 3.958111590589_dp
   real(dp), parameter :: CAM_ALPHA_XZ = -1.369143492781_dp
   ! **`water` converges to 1e-14, not the 1e-12 it used to.** What is
   ! differenced here is a *dipole*, which comes from the density, and the
   ! convergence test no longer looks at the density at all -- so the SCF has to
   ! be asked for the tightness this needs rather than getting it from a term
   ! that happened to be in the gate.
   !
   ! The energy tolerance is the lever, and measurably so. Holding it at 1e-12
   ! and tightening the commutator instead barely moves the comparison: 1e-7
   ! gives 9.6e-6 against the 2e-6 bound, 1e-8 gives 2.1e-6, and only 1e-9
   ! passes -- three times the OpenMP reduction-order noise floor, which is
   ! where a threshold stops measuring anything. At 1e-14, with the commutator
   ! left derived, the disagreement is 1.236e-6 and **identical at 1, 2, 4, 8
   ! and 16 threads**, which says the SCF has stopped being what limits it and
   ! the O(h^2) truncation is -- which is what the bound below measures.

contains

   subroutine collect_mqc_czt_cphf_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      testsuite = [ &
                  new_unittest("polarizability_matches_a_finite_field", &
                               test_finite_field), &
                  new_unittest("polarizability_is_symmetric", test_symmetry), &
                  new_unittest("coupling_shifts_the_polarizability", &
                               test_coupling_matters), &
                  new_unittest("response_is_orthogonal_to_the_occupied_space", &
                               test_origin_independence), &
                  new_unittest("cphf_refuses_a_closed_shell_it_cannot_solve", &
                               test_refusals), &
                  new_unittest("distributed_tensors_sum_to_the_total", &
                               test_distributed_sum_rule), &
                  new_unittest("distributed_tensors_are_individually_asymmetric", &
                               test_distributed_asymmetry), &
                  new_unittest("direct_and_stored_integrals_agree", test_direct), &
                  new_unittest("a_batch_of_densities_equals_one_at_a_time", &
                               test_density_batch), &
                  new_unittest("the_transformed_hessian_equals_the_probed_one", &
                               test_hessian_transform), &
                  new_unittest("the_dense_static_solve_equals_the_iterative_one", &
                               test_static_dense), &
                  new_unittest("the_fitted_matrix_free_solve_equals_the_fitted_dense_one", &
                               test_dynamic_matrix_free_fitted), &
                  new_unittest("the_fitted_route_refuses_a_kernel_it_cannot_apply", &
                               test_fitted_kernel_refusal), &
                  new_unittest("the_dense_dynamic_solve_equals_the_matrix_free_one", &
                               test_dynamic_matrix_free), &
                  new_unittest("the_static_response_rides_with_the_dynamic_solve", &
                               test_static_rides_along), &
                  new_unittest("the_shared_product_reproduces_the_assembled_hessian", &
                               test_shared_product), &
                  new_unittest("a_range_separated_polarizability_keeps_its_long_range_exchange", &
                               test_range_separated_polarizability), &
                  new_unittest("a_cached_kernel_leaves_the_solve_where_it_was", &
                               test_cached_kernel_solve), &
                  new_unittest("a_breakdown_on_the_first_step_is_not_convergence", &
                               test_breakdown_no_step), &
                  new_unittest("a_breakdown_on_the_second_step_is_not_convergence", &
                               test_breakdown_no_direction) &
                  ]
   end subroutine collect_mqc_czt_cphf_tests

   subroutine test_breakdown_no_step(error)
      !! `r0 . A r0 = 0` on the first iteration, so no step can be taken
      !!
      !! `(A+B) = [[0, 1], [1, 0]]` against a right-hand side along the first
      !! pair. The solver used to call this converged and return a zero response.
      type(error_type), allocatable, intent(out) :: error

      call check_breakdown(1.0_dp, error)
   end subroutine test_breakdown_no_step

   subroutine test_breakdown_no_direction(error)
      !! `t . s = 0` with a residual left over, so the next direction is undefined
      !!
      !! `(A+B) = [[1, 1], [1, 0]]`. The first half step leaves the residual
      !! `(0, 2)`, which the operator maps orthogonal to itself.
      type(error_type), allocatable, intent(out) :: error

      call check_breakdown(0.0_dp, error)
   end subroutine test_breakdown_no_direction

   subroutine check_breakdown(j_11, error)
      !! A two-pair system built to break down exactly, refused unless tolerated
      !!
      !! One occupied and two virtual orbitals over three functions with unit
      !! coefficients, unit gaps and only `(ab|ii)` integrals, so the static
      !! operator is `delta_ab - (ab|ii)` in small integers and the breakdown is
      !! an exact zero rather than a rounding accident. Neither operator is
      !! singular: a solution exists, and the solver did not reach it.
      real(dp), intent(in) :: j_11
         !! `(aa|ii)` for the first virtual
      type(error_type), allocatable, intent(out) :: error

      type(czt_molecule_t) :: mol
      type(error_t) :: err
      real(dp) :: eri(3, 3, 3, 3), c_occ(3, 1), c_vir(3, 2), gaps(2, 1), h(2, 1, 1)
      real(dp) :: zero_h(3, 3), bounds(0, 0)
      real(dp), allocatable :: alpha(:, :, :)

      call build_czt_molecule([1, 1, 1], ["H ", "H ", "H "], &
                              reshape([0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 2.0_dp, &
                                       0.0_dp, 2.0_dp, 0.0_dp], [3, 3]), &
                              "sto-3g", mol, err)
      call check(error,.not. err%has_error(), "building the molecule failed")
      if (allocated(error)) return

      eri = 0.0_dp
      eri(2, 2, 1, 1) = j_11
      eri(1, 1, 2, 2) = j_11
      eri(3, 3, 1, 1) = 1.0_dp
      eri(1, 1, 3, 3) = 1.0_dp
      eri(2, 3, 1, 1) = -1.0_dp
      eri(3, 2, 1, 1) = -1.0_dp
      eri(1, 1, 2, 3) = -1.0_dp
      eri(1, 1, 3, 2) = -1.0_dp
      c_occ = reshape([1.0_dp, 0.0_dp, 0.0_dp], [3, 1])
      c_vir = reshape([0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp], [3, 2])
      gaps = 1.0_dp
      zero_h = 0.0_dp
      h = reshape([1.0_dp, 0.0_dp], [2, 1, 1])

      call dynamic_response_iterative(mol, .false., eri, bounds, zero_h, c_occ, c_vir, &
                                      gaps, h, [0.0_dp], alpha, err)
      call check(error, err%has_error(), "a breakdown was reported as converged")
      if (allocated(error)) return

      call err%clear()
      call dynamic_response_iterative(mol, .false., eri, bounds, zero_h, c_occ, c_vir, &
                                      gaps, h, [0.0_dp], alpha, err, &
                                      allow_unconverged=.true.)
      call check(error,.not. err%has_error(), &
                 "a breakdown was refused although unconverged answers were allowed")
      call mol%destroy()
   end subroutine check_breakdown

   subroutine water(mol, scf, err, field)
      !! Water in STO-3G, optionally in a uniform electric field
      type(czt_molecule_t), intent(out) :: mol
      type(rhf_result_t), intent(out) :: scf
      type(error_t), intent(inout) :: err
      real(dp), intent(in), optional :: field(3)

      real(dp) :: c(3, 3)
      real(dp), allocatable :: dip(:, :, :), h_field(:, :)
      integer :: k

      c = reshape([0.0_dp, 0.0_dp, 0.0_dp, &
                   0.0_dp, 0.0_dp, 0.9584_dp*ANG, &
                   0.9268_dp*ANG, 0.0_dp, -0.2400_dp*ANG], [3, 3])
      call build_czt_molecule([8, 1, 1], ["O ", "H ", "H "], c, "sto-3g", mol, err)
      if (err%has_error()) return

      if (present(field)) then
         call multipole_matrices(mol, [0.0_dp, 0.0_dp, 0.0_dp], 1, dip, err)
         if (err%has_error()) return
         ! The electronic dipole operator is -r, so a field F perturbs the
         ! Hamiltonian by +r.F. Getting this sign wrong would flip the numerical
         ! derivative and turn the test into a mirror of itself, which is why the
         ! sign of alpha is also asserted below: a positive definite result is
         ! not something a sign error can fake.
         allocate (h_field(mol%nao, mol%nao))
         h_field = 0.0_dp
         do k = 1, 3
            h_field = h_field + field(k)*dip(:, :, k)
         end do
         call run_czt_rhf(mol, 10, 200, 1.0e-14_dp, 1.0e-10_dp, .false., scf, err, &
                          in_core=.true., h_extra=h_field)
         deallocate (dip, h_field)
      else
         call run_czt_rhf(mol, 10, 200, 1.0e-14_dp, 1.0e-10_dp, .false., scf, err, &
                          in_core=.true.)
      end if
   end subroutine water

   subroutine dipole_in_field(field, mu, err)
      !! Converge water in a field and return its total dipole, in a.u.
      real(dp), intent(in) :: field(3)
      real(dp), intent(out) :: mu(3)
      type(error_t), intent(inout) :: err

      type(czt_molecule_t) :: mol
      type(rhf_result_t) :: scf
      real(dp), allocatable :: dip(:, :, :)
      integer :: k, iatom

      mu = 0.0_dp
      call water(mol, scf, err, field=field)
      if (err%has_error()) return
      call multipole_matrices(mol, [0.0_dp, 0.0_dp, 0.0_dp], 1, dip, err)
      if (err%has_error()) return

      do k = 1, 3
         mu(k) = -sum(scf%density*dip(:, :, k))
         do iatom = 1, mol%natm
            mu(k) = mu(k) + mol%charges(iatom)*mol%coords(k, iatom)
         end do
      end do
      call mol%destroy()
      deallocate (dip)
   end subroutine dipole_in_field

   subroutine test_finite_field(error)
      !! alpha_kl = d mu_k / d F_l, by central difference
      type(error_type), allocatable, intent(out) :: error

      type(czt_molecule_t) :: mol
      type(rhf_result_t) :: scf
      type(error_t) :: err
      real(dp) :: alpha(3, 3), numeric(3, 3), field(3), plus(3), minus(3)
      integer :: k, l

      call water(mol, scf, err)
      if (err%has_error() .or. .not. scf%converged) then
         call check(error, .false., "the reference SCF failed")
         return
      end if
      call static_polarizability(mol, scf%orbitals, scf%orbital_energies, &
                                 scf%n_occupied, alpha, err)
      call mol%destroy()
      if (err%has_error()) then
         call check(error, .false., "CPHF failed: "//err%get_message())
         return
      end if

      do l = 1, 3
         field = 0.0_dp
         field(l) = FIELD_STRENGTH
         call dipole_in_field(field, plus, err)
         field(l) = -FIELD_STRENGTH
         call dipole_in_field(field, minus, err)
         if (err%has_error()) then
            call check(error, .false., "a field SCF failed: "//err%get_message())
            return
         end if
         do k = 1, 3
            numeric(k, l) = (plus(k) - minus(k))/(2.0_dp*FIELD_STRENGTH)
         end do
      end do

      ! 1e-6 absolute on numbers of order 1 to 10: the central difference is
      ! O(FIELD_STRENGTH^2) truncated, so this is the truncation error and not slack.
      do l = 1, 3
         do k = 1, 3
            call check(error, alpha(k, l), numeric(k, l), &
                       "analytical and finite-field polarizabilities disagree", &
                       thr=2.0e-6_dp)
            if (allocated(error)) return
         end do
      end do

      ! And a polarizability is positive definite, so no sign convention can
      ! have cancelled between the two calculations above.
      do k = 1, 3
         call check(error, alpha(k, k) > 0.0_dp, &
                    "a diagonal polarizability came out negative")
         if (allocated(error)) return
      end do
   end subroutine test_finite_field

   subroutine test_symmetry(error)
      !! alpha is a second derivative of one scalar, so it is symmetric
      !!
      !! Not automatic: it comes out of contracting three separate CG solutions
      !! against three separate perturbation matrices, and a transposed dipole
      !! block or a mismatched index in that contraction would break it while
      !! leaving the diagonal -- and therefore the isotropic average that a user
      !! looks at -- entirely plausible.
      type(error_type), allocatable, intent(out) :: error

      type(czt_molecule_t) :: mol
      type(rhf_result_t) :: scf
      type(error_t) :: err
      real(dp) :: alpha(3, 3)

      call water(mol, scf, err)
      if (err%has_error() .or. .not. scf%converged) then
         call check(error, .false., "the reference SCF failed")
         return
      end if
      call static_polarizability(mol, scf%orbitals, scf%orbital_energies, &
                                 scf%n_occupied, alpha, err)
      call mol%destroy()
      if (err%has_error()) then
         call check(error, .false., "CPHF failed: "//err%get_message())
         return
      end if

      call check(error, alpha(1, 2), alpha(2, 1), "alpha is not symmetric", thr=1.0e-9_dp)
      if (allocated(error)) return
      call check(error, alpha(1, 3), alpha(3, 1), "alpha is not symmetric", thr=1.0e-9_dp)
      if (allocated(error)) return
      call check(error, alpha(2, 3), alpha(3, 2), "alpha is not symmetric", thr=1.0e-9_dp)
      if (allocated(error)) return

      ! Water lies in the xz plane here, so y is the out-of-plane direction and
      ! must be the least polarizable. A tensor that came back in the wrong
      ! frame would pass every symmetry check above and fail this.
      call check(error, alpha(2, 2) < alpha(1, 1), &
                 "the out-of-plane direction is not the least polarizable")
      if (allocated(error)) return
      call check(error, alpha(2, 2) < alpha(3, 3), &
                 "the out-of-plane direction is not the least polarizable")
   end subroutine test_symmetry

   subroutine test_coupling_matters(error)
      !! The coupling moves the polarizability by tens of percent
      !!
      !! The uncoupled polarizability is the sum-over-states expression with bare
      !! orbital-energy denominators, `4 sum_ai h_ai^2 / (eps_a - eps_i)`, which
      !! is what solving nothing at all would give. Comparing against it is the
      !! only way to show the CG solve does work: a solver that returned its
      !! preconditioned right-hand side would pass symmetry, pass origin
      !! independence, and be wrong by tens of percent. So the assertion is on the
      !! *size* of the difference.
      !!
      !! **The direction is asserted too, but it is a property of this system and
      !! not a law.** Coupling raises the polarizability here -- by 20% in x, 29%
      !! in z and 90% in the nearly rigid out-of-plane direction. The reason is
      !! visible in the diagonal of the response operator,
      !!
      !!     A_ai,ai = (eps_a - eps_i) + 3(ai|ai) - (aa|ii)
      !!
      !! where `(aa|ii)`, the Coulomb repulsion between the occupied and virtual
      !! densities, is the largest of the three and enters negatively. The
      !! operator therefore sits *below* its own uncoupled diagonal, its inverse
      !! above, and the polarizability above -- which is the familiar statement
      !! that uncoupled Hartree-Fock underestimates polarizabilities. Whether the
      !! exchange or the Coulomb term wins is basis dependent, so this inequality
      !! is a regression guard on water in STO-3G rather than something to expect
      !! everywhere. What fixes the *sign* of the two-electron term for good is
      !! the finite-field test, not this one.
      type(error_type), allocatable, intent(out) :: error

      type(czt_molecule_t) :: mol
      type(rhf_result_t) :: scf
      type(error_t) :: err
      real(dp), allocatable :: dip(:, :, :), h(:, :, :), work(:, :)
      real(dp) :: coupled(3, 3), uncoupled, shift, gap
      integer :: k, a, i, n_occ, n_vir

      call water(mol, scf, err)
      if (err%has_error() .or. .not. scf%converged) then
         call check(error, .false., "the reference SCF failed")
         return
      end if
      n_occ = scf%n_occupied
      n_vir = size(scf%orbitals, 2) - n_occ

      call static_polarizability(mol, scf%orbitals, scf%orbital_energies, &
                                 n_occ, coupled, err)
      if (.not. err%has_error()) then
         call multipole_matrices(mol, [0.0_dp, 0.0_dp, 0.0_dp], 1, dip, err)
      end if
      if (err%has_error()) then
         call check(error, .false., "CPHF failed: "//err%get_message())
         call mol%destroy()
         return
      end if

      ! The occupied-virtual dipole blocks, for the uncoupled sum.
      allocate (h(n_vir, n_occ, 3), work(mol%nao, n_occ))
      do k = 1, 3
         work = matmul(dip(:, :, k), scf%orbitals(:, 1:n_occ))
         h(:, :, k) = matmul(transpose(scf%orbitals(:, n_occ + 1:)), work)
      end do
      call mol%destroy()

      shift = 0.0_dp
      do k = 1, 3
         uncoupled = 0.0_dp
         do i = 1, n_occ
            do a = 1, n_vir
               gap = scf%orbital_energies(n_occ + a) - scf%orbital_energies(i)
               uncoupled = uncoupled + 4.0_dp*h(a, i, k)**2/gap
            end do
         end do
         call check(error, coupled(k, k) > uncoupled, &
                    "coupling did not raise the polarizability on this system, so "// &
                    "the two-electron response has changed sign or scale")
         if (allocated(error)) return
         shift = max(shift, (coupled(k, k) - uncoupled)/uncoupled)
      end do

      call check(error, shift > 0.05_dp, &
                 "the coupled and uncoupled polarizabilities are suspiciously "// &
                 "close, so the CG solve may not be doing anything")

      deallocate (dip, h, work)
   end subroutine test_coupling_matters

   subroutine test_origin_independence(error)
      !! Shifting the dipole origin cannot move the polarizability
      !!
      !! Because the perturbation changes by a multiple of the overlap and the
      !! occupied-virtual block of the overlap vanishes. Testing it tests that
      !! claim, and it is the cheapest available check that the occupied-virtual
      !! transform is really occupied against virtual: if the block were built
      !! from overlapping index ranges, the overlap contribution would survive
      !! and a shifted origin would change the answer.
      type(error_type), allocatable, intent(out) :: error

      type(czt_molecule_t) :: mol
      type(rhf_result_t) :: scf
      type(error_t) :: err
      real(dp), allocatable :: dip(:, :, :), shifted(:, :, :), u(:, :, :), v(:, :, :)
      real(dp), allocatable :: ovl(:, :)
      real(dp) :: worst
      integer :: k

      call water(mol, scf, err)
      if (err%has_error() .or. .not. scf%converged) then
         call check(error, .false., "the reference SCF failed")
         return
      end if

      call multipole_matrices(mol, [0.0_dp, 0.0_dp, 0.0_dp], 1, dip, err)
      call mol%overlap(ovl)
      allocate (shifted(mol%nao, mol%nao, 3))
      ! r - R for a displacement R, which is what a shifted origin produces.
      do k = 1, 3
         shifted(:, :, k) = dip(:, :, k) - real(k, dp)*ovl
      end do

      call cphf_solve(mol, scf%orbitals, scf%orbital_energies, scf%n_occupied, &
                      dip, u, err)
      if (.not. err%has_error()) then
         call cphf_solve(mol, scf%orbitals, scf%orbital_energies, scf%n_occupied, &
                         shifted, v, err)
      end if
      call mol%destroy()
      if (err%has_error()) then
         call check(error, .false., "CPHF failed: "//err%get_message())
         return
      end if

      worst = maxval(abs(u - v))
      call check(error, worst < 1.0e-9_dp, &
                 "shifting the dipole origin changed the orbital response, so the "// &
                 "occupied-virtual block is not what it claims to be")

      deallocate (dip, shifted, u, v, ovl)
   end subroutine test_origin_independence

   subroutine test_distributed_sum_rule(error)
      !! The per-orbital tensors add up to the molecule's total polarizability
      !!
      !! Exact by construction rather than approximately true, because the
      !! decomposition only inserts `W W^T` into a sum that was already there. So
      !! this is asserted at solver precision, not at chemical precision -- and
      !! that sharpness is the point: it catches a transposed `W`, a mismatched
      !! occupied index, or a localization that quietly dropped an orbital, none
      !! of which would move the total enough to notice any other way.
      type(error_type), allocatable, intent(out) :: error

      type(czt_molecule_t) :: mol
      type(rhf_result_t) :: scf
      type(error_t) :: err
      real(dp), allocatable :: tensors(:, :, :), centroids(:, :)
      real(dp) :: total(3, 3), alpha(3, 3)
      integer :: i, k, l

      call water(mol, scf, err)
      if (err%has_error() .or. .not. scf%converged) then
         call check(error, .false., "the reference SCF failed")
         return
      end if

      call static_polarizability(mol, scf%orbitals, scf%orbital_energies, &
                                 scf%n_occupied, alpha, err)
      if (.not. err%has_error()) then
         call distributed_polarizability(mol, scf%orbitals, scf%orbital_energies, &
                                         scf%n_occupied, tensors, centroids, err)
      end if
      call mol%destroy()
      if (err%has_error()) then
         call check(error, .false., "failed: "//err%get_message())
         return
      end if

      call check(error, size(tensors, 3), scf%n_occupied, &
                 "one tensor per occupied orbital was expected with no core excluded")
      if (allocated(error)) return

      total = 0.0_dp
      do i = 1, size(tensors, 3)
         total = total + tensors(:, :, i)
      end do
      do l = 1, 3
         do k = 1, 3
            call check(error, total(k, l), alpha(k, l), &
                       "the distributed tensors do not sum to the total "// &
                       "polarizability", thr=1.0e-10_dp)
            if (allocated(error)) return
         end do
      end do

      ! And with the core excluded the sum must fall *short* of the total, by the
      ! core's own contribution -- small, and diagonal, since a 1s is spherical.
      ! GAMESS's water potential excludes it, so this is the arrangement a
      ! reference comparison actually uses.
      deallocate (tensors, centroids)
      call water(mol, scf, err)
      call distributed_polarizability(mol, scf%orbitals, scf%orbital_energies, &
                                      scf%n_occupied, tensors, centroids, err, &
                                      n_core=1)
      call mol%destroy()
      if (err%has_error()) then
         call check(error, .false., "failed with a core: "//err%get_message())
         return
      end if
      call check(error, size(tensors, 3), scf%n_occupied - 1, &
                 "excluding one core orbital did not remove one tensor")
      if (allocated(error)) return

      total = 0.0_dp
      do i = 1, size(tensors, 3)
         total = total + tensors(:, :, i)
      end do

      ! Per component the core can only lower a diagonal or leave it be, so assert
      ! that none *grows*. Not a strict `total < alpha`: water's 1s is spherical
      ! and, for this orientation, decoupled from y, so it contributes nothing to
      ! alpha_yy and that diagonal returns equal to the total to the last bit. A
      ! strict comparison there is deciding a one-ULP difference on the sign of the
      ! summation error, which flips between toolchains -- the flake this once was.
      do k = 1, 3
         call check(error, total(k, k) <= alpha(k, k) + 1.0e-10_dp, &
                    "excluding the core increased a diagonal polarizability")
         if (allocated(error)) return
      end do

      ! The reduction still has to appear somewhere, or n_core did nothing. It
      ! lands in the trace, which falls by the core's whole contribution -- about
      ! 6e-4 here, far above the per-component rounding -- so assert that robustly.
      call check(error, total(1, 1) + total(2, 2) + total(3, 3) < &
                 alpha(1, 1) + alpha(2, 2) + alpha(3, 3), &
                 "excluding the core did not reduce the total polarizability")
      if (allocated(error)) return
      call check(error, abs(total(1, 2) - alpha(1, 2)) < 1.0e-4_dp, &
                 "excluding the core moved an off-diagonal component, but a "// &
                 "spherical core should contribute only to the diagonal")

      deallocate (tensors, centroids)
   end subroutine test_distributed_sum_rule

   subroutine test_distributed_asymmetry(error)
      !! Each tensor is asymmetric; the *complete* sum is symmetric
      !!
      !! The contraction pairs perturbation `k` with response `l`, which for one
      !! orbital are different objects. GAMESS's water reference shows the same
      !! thing -- 0.17 per O-H bond tensor -- so a well-meaning
      !! `0.5*(a + transpose(a))` here would agree with the total and disagree with
      !! every reference file. This test exists to make that temptation fail.
      !!
      !! **Which sum is symmetric matters, and only the complete one is.** Writing
      !! the partial sum over retained orbitals as `4 h^k P A^-1 h^l` with `P` the
      !! projector onto them, `P` and `A^-1` do not commute, so excluding the core
      !! leaves a small genuine asymmetry -- 3e-7 here. It is not an error and
      !! cannot be tightened away: GAMESS's own water potential carries 4.6e-6 in
      !! the same place. Only `P = 1` gives back the exactly symmetric total, so
      !! that is where the sharp assertion goes.
      type(error_type), allocatable, intent(out) :: error

      type(czt_molecule_t) :: mol
      type(rhf_result_t) :: scf
      type(error_t) :: err
      real(dp), allocatable :: tensors(:, :, :), centroids(:, :)
      real(dp) :: total(3, 3), worst_single, sum_asym, valence_asym
      integer :: i

      call water(mol, scf, err)
      if (err%has_error() .or. .not. scf%converged) then
         call check(error, .false., "the reference SCF failed")
         return
      end if
      call distributed_polarizability(mol, scf%orbitals, scf%orbital_energies, &
                                      scf%n_occupied, tensors, centroids, err)
      if (err%has_error()) then
         call check(error, .false., "failed: "//err%get_message())
         call mol%destroy()
         return
      end if

      total = 0.0_dp
      worst_single = 0.0_dp
      do i = 1, size(tensors, 3)
         total = total + tensors(:, :, i)
         worst_single = max(worst_single, &
                            maxval(abs(tensors(:, :, i) - transpose(tensors(:, :, i)))))
      end do
      sum_asym = maxval(abs(total - transpose(total)))

      call check(error, worst_single > 1.0e-3_dp, &
                 "the per-orbital tensors came back symmetric, so either they "// &
                 "were averaged or the occupied index was contracted wrongly")
      if (allocated(error)) then
         call mol%destroy()
         return
      end if
      call check(error, sum_asym < 1.0e-10_dp, &
                 "the sum over every occupied orbital is not symmetric, and that "// &
                 "one must be exactly so")
      if (allocated(error)) then
         call mol%destroy()
         return
      end if

      ! Excluding the core leaves a small asymmetry, by the projector argument
      ! above. Bounded rather than required to vanish -- and required to be *there*,
      ! since a zero would mean the core had been frozen out of the response too,
      ! which is a different convention from GAMESS's and would shift every tensor.
      deallocate (tensors, centroids)
      call distributed_polarizability(mol, scf%orbitals, scf%orbital_energies, &
                                      scf%n_occupied, tensors, centroids, err, &
                                      n_core=1)
      call mol%destroy()
      if (err%has_error()) then
         call check(error, .false., "failed with a core: "//err%get_message())
         return
      end if
      total = 0.0_dp
      do i = 1, size(tensors, 3)
         total = total + tensors(:, :, i)
      end do
      valence_asym = maxval(abs(total - transpose(total)))
      call check(error, valence_asym < 1.0e-5_dp, &
                 "the valence-only sum is more asymmetric than a projector "// &
                 "artefact can explain")
      if (allocated(error)) return
      call check(error, valence_asym > 1.0e-12_dp, &
                 "the valence-only sum is exactly symmetric, which means the core "// &
                 "was frozen out of the response rather than only out of the "// &
                 "distribution -- not the convention GAMESS uses")
      if (allocated(error)) return

      ! Every centroid must sit inside the molecule -- a crude bound, but it
      ! catches a centroid array that got out of step with its tensors.
      do i = 1, size(centroids, 2)
         call check(error, norm2(centroids(:, i)) < 5.0_dp, &
                    "a localized orbital centroid is nowhere near the molecule")
         if (allocated(error)) return
      end do

      deallocate (tensors, centroids)
   end subroutine test_distributed_asymmetry

   subroutine test_direct(error)
      !! Recomputing the integrals gives the same response as storing them
      !!
      !! The direct build is what will actually run: the stored tensor is `n_ao^4`,
      !! 2 GB for uracil in 6-31G* where the response equations want tens of MB, so
      !! storage and not the solver is what decides how large a fragment can be
      !! done. The in-core path stays because it is the one checked against a dense
      !! exact solve, which makes it the reference for this comparison -- the same
      !! arrangement `run_czt_rhf` uses.
      !!
      !! Screening is why this is not a formality. The direct build drops shell
      !! quartets by a Schwarz bound computed from the basis, and a response density
      !! is not a converged SCF density -- it has a different magnitude and a
      !! different sparsity -- so a screening threshold that is invisible in an SCF
      !! can be visible here.
      type(error_type), allocatable, intent(out) :: error

      type(czt_molecule_t) :: mol
      type(rhf_result_t) :: scf
      type(error_t) :: err
      real(dp) :: stored(3, 3), recomputed(3, 3)
      integer :: k, l

      call water(mol, scf, err)
      if (err%has_error() .or. .not. scf%converged) then
         call check(error, .false., "the reference SCF failed")
         return
      end if

      call static_polarizability(mol, scf%orbitals, scf%orbital_energies, &
                                 scf%n_occupied, stored, err, in_core=.true.)
      if (.not. err%has_error()) then
         call static_polarizability(mol, scf%orbitals, scf%orbital_energies, &
                                    scf%n_occupied, recomputed, err, in_core=.false.)
      end if
      call mol%destroy()
      if (err%has_error()) then
         call check(error, .false., "CPHF failed: "//err%get_message())
         return
      end if

      do l = 1, 3
         do k = 1, 3
            call check(error, recomputed(k, l), stored(k, l), &
                       "the direct and stored integral paths disagree", &
                       thr=1.0e-9_dp)
            if (allocated(error)) return
         end do
      end do
   end subroutine test_direct

   subroutine test_density_batch(error)
      !! Contracting many densities in one integral pass matches doing them singly
      !!
      !! The amortization the frequency-dependent equations need: an integral is
      !! computed once and reused across every density in hand. The risk is that
      !! batching changes an answer -- through a screening decision that depended on
      !! the density, or an accumulator indexed with the set offset wrong -- and
      !! both would be invisible in an SCF, which only ever passes one.
      !!
      !! Screening here is a Schwarz bound over the basis and so is density
      !! independent, which is what makes the two routes comparable at all; this test
      !! is what would notice if that ever stopped being true.
      !!
      !! Agreement is to 1e-12 rather than exact because the threads reduce into the
      !! accumulator in whatever order they finish, so the sums are differently
      !! ordered in the two routes -- the same reason the SCF has an OpenMP-order
      !! sensitivity at the last digits.
      type(error_type), allocatable, intent(out) :: error

      type(czt_molecule_t) :: mol
      type(rhf_result_t) :: scf
      type(error_t) :: err
      type(direct_stats_t) :: stats
      real(dp), allocatable :: bounds(:, :), zero_h(:, :), dens(:, :, :)
      real(dp), allocatable :: batched(:, :, :), single(:, :)
      real(dp) :: worst
      integer :: n, i, nset

      nset = 4
      call water(mol, scf, err)
      if (err%has_error() .or. .not. scf%converged) then
         call check(error, .false., "the reference SCF failed")
         return
      end if
      n = mol%nao
      call schwarz_bounds(mol, bounds, err)
      if (err%has_error()) then
         call check(error, .false., "Schwarz bounds failed")
         call mol%destroy()
         return
      end if

      allocate (zero_h(n, n), dens(n, n, nset), single(n, n))
      zero_h = 0.0_dp
      ! A converged density, then progressively scaled and shifted copies, so the
      ! sets are genuinely different and none is a multiple of another.
      do i = 1, nset
         dens(:, :, i) = scf%density/real(i, dp)
         dens(1, 1, i) = dens(1, 1, i) + 0.1_dp*real(i, dp)
         dens(:, :, i) = 0.5_dp*(dens(:, :, i) + transpose(dens(:, :, i)))
      end do

      call build_fock_direct_many(mol, zero_h, dens, bounds, batched, stats, err)
      if (err%has_error()) then
         call check(error, .false., "the batched build failed: "//err%get_message())
         call mol%destroy()
         return
      end if

      worst = 0.0_dp
      do i = 1, nset
         call build_fock_direct(mol, zero_h, dens(:, :, i), bounds, single, stats, err)
         if (err%has_error()) then
            call check(error, .false., "a single build failed: "//err%get_message())
            call mol%destroy()
            return
         end if
         worst = max(worst, maxval(abs(single - batched(:, :, i))))
      end do
      call mol%destroy()

      call check(error, worst < 1.0e-12_dp, &
                 "a batch of densities does not reproduce the same densities "// &
                 "contracted one at a time")
      if (allocated(error)) return

      ! And the batch must not have quietly collapsed to one set.
      call check(error, size(batched, 3), nset, "the batch lost a density")

      deallocate (bounds, zero_h, dens, batched, single)
   end subroutine test_density_batch

   subroutine test_refusals(error)
      !! Bad input is refused rather than answered
      type(error_type), allocatable, intent(out) :: error

      type(czt_molecule_t) :: mol
      type(rhf_result_t) :: scf
      type(error_t) :: err
      real(dp), allocatable :: dip(:, :, :), u(:, :, :)

      call water(mol, scf, err)
      if (err%has_error() .or. .not. scf%converged) then
         call check(error, .false., "the reference SCF failed")
         return
      end if
      call multipole_matrices(mol, [0.0_dp, 0.0_dp, 0.0_dp], 1, dip, err)

      ! No virtual space to rotate into.
      call cphf_solve(mol, scf%orbitals, scf%orbital_energies, &
                      size(scf%orbitals, 2), dip, u, err)
      call check(error, err%has_error(), "CPHF accepted a fully occupied basis")
      if (allocated(error)) then
         call mol%destroy()
         return
      end if
      err = error_t()

      ! Too few iterations to converge, with a threshold that means it.
      call cphf_solve(mol, scf%orbitals, scf%orbital_energies, scf%n_occupied, &
                      dip, u, err, max_iter=1, tol=1.0e-14_dp)
      call check(error, err%has_error(), &
                 "CPHF returned an unconverged response without saying so")

      call mol%destroy()
      deallocate (dip)
   end subroutine test_refusals

   subroutine test_hessian_transform(error)
      !! The transformed Hessian is the one the column build probes for
      !!
      !! `build_hessian` gets column `j` by applying the operator to the unit
      !! vector `e_j` -- one Fock build per column, `n_ov` of them. `build_hessian_mo`
      !! never forms a column: it transforms the integrals into the two MO blocks
      !! the operators are made of and assembles them. Same operator, and on a
      !! ten-atom fragment the difference between thirty-four seconds and two.
      !!
      !! What makes that substitution safe is only that the two agree, so this is
      !! the test that has to exist for it. Nothing downstream would catch a
      !! disagreement cheaply: the Hessian is reached through a makefp run, where
      !! it reappears as a dynamic polarizability with no independent value to
      !! check against.
      !!
      !! Element by element rather than by any norm, because the failure this
      !! guards against is a permuted index -- `(aj|ib)` read where `(ab|ij)`
      !! belongs -- which moves a few entries a long way and leaves a norm over
      !! four thousand of them looking respectable.
      type(error_type), allocatable, intent(out) :: error

      type(czt_molecule_t) :: mol
      type(rhf_result_t) :: scf
      type(error_t) :: err
      real(dp), allocatable :: eri(:, :, :, :), bounds(:, :), zero_h(:, :)
      real(dp), allocatable :: c_occ(:, :), c_vir(:, :), gaps(:, :)
      real(dp), allocatable :: plus_col(:, :), minus_col(:, :)
      real(dp), allocatable :: plus_mo(:, :), minus_mo(:, :)
      integer :: n_ao, n_mo, n_occ, n_vir, a, i

      call water(mol, scf, err)
      if (err%has_error() .or. .not. scf%converged) then
         call check(error, .false., "the reference SCF failed")
         return
      end if

      n_ao = mol%nao
      n_mo = size(scf%orbitals, 2)
      n_occ = scf%n_occupied
      n_vir = n_mo - n_occ
      allocate (c_occ(n_ao, n_occ), c_vir(n_ao, n_vir), gaps(n_vir, n_occ))
      c_occ = scf%orbitals(:, 1:n_occ)
      c_vir = scf%orbitals(:, n_occ + 1:n_mo)
      do i = 1, n_occ
         do a = 1, n_vir
            gaps(a, i) = scf%orbital_energies(n_occ + a) - scf%orbital_energies(i)
         end do
      end do

      call mol%eris(eri)
      allocate (zero_h(n_ao, n_ao), bounds(0, 0))
      zero_h = 0.0_dp

      ! The column build, on the stored tensor so that neither route involves the
      ! direct build's thread-order reduction and any difference found is the
      ! transformation's own.
      call build_hessian(mol, .false., eri, bounds, zero_h, c_occ, c_vir, gaps, &
                         plus_col, minus_col, 8, err)
      call check(error,.not. err%has_error(), "the column build failed: "//err%get_message())
      if (allocated(error)) return

      call build_hessian_mo(mol, eri, c_occ, c_vir, gaps, plus_mo, minus_mo, err)
      call check(error,.not. err%has_error(), "the transform failed: "//err%get_message())
      if (allocated(error)) return

      call check(error, size(plus_mo, 1) == size(plus_col, 1) .and. &
                 size(plus_mo, 2) == size(plus_col, 2), "the operators are different shapes")
      if (allocated(error)) return

      call check(error, maxval(abs(plus_mo - plus_col)) < 1.0e-10_dp, &
                 "(A+B) disagrees between the transform and the column build")
      if (allocated(error)) return
      call check(error, maxval(abs(minus_mo - minus_col)) < 1.0e-10_dp, &
                 "(A-B) disagrees between the transform and the column build")
      if (allocated(error)) return

      ! `(A-B)` is diagonal-dominant and symmetric, and the transform reads it out
      ! of a permuted index; a transpose slipped in there would still match the
      ! column build only if the column build had the same slip.
      call check(error, maxval(abs(minus_mo - transpose(minus_mo))) < 1.0e-12_dp, &
                 "(A-B) should be symmetric")
      if (allocated(error)) return

      ! And again without the tensor. Handed a zero-sized `eri`, the transform
      ! contracts the ket as the quartets come out instead of storing them --
      ! which is the only reason a fragment past about twenty atoms can take this
      ! path, since `n_ao^4` is 16.5 GB at 217 orbitals. That route gives up the
      ! bra-ket permutation to keep its accumulation race-free, so it is genuinely
      ! different arithmetic reaching the same matrix, and worth its own check.
      deallocate (plus_mo, minus_mo)
      block
         real(dp) :: empty(0, 0, 0, 0)
         call build_hessian_mo(mol, empty, c_occ, c_vir, gaps, plus_mo, minus_mo, err)
      end block
      call check(error,.not. err%has_error(), &
                 "the integral-direct transform failed: "//err%get_message())
      if (allocated(error)) return
      call check(error, maxval(abs(plus_mo - plus_col)) < 1.0e-10_dp, &
                 "(A+B) disagrees between the direct transform and the column build")
      if (allocated(error)) return
      call check(error, maxval(abs(minus_mo - minus_col)) < 1.0e-10_dp, &
                 "(A-B) disagrees between the direct transform and the column build")

      call mol%destroy()
   end subroutine test_hessian_transform

   subroutine test_dynamic_matrix_free_fitted(error)
      !! The fitted operator applied to a vector equals the fitted operator formed
      !!
      !! `build_hessian_df` contracts the three fitted MO blocks into `(A+B)` and
      !! `(A-B)` and the dense route factorizes them; `apply_fitted_batch`
      !! contracts the same three blocks with a vector instead and BiCGSTAB
      !! iterates on that. Same integrals, same fit, two contractions that share
      !! no code -- a sign or an index slipped in either the Coulomb or the two
      !! exchange terms of the applied form moves this and nothing else.
      type(error_type), allocatable, intent(out) :: error

      type(czt_molecule_t) :: mol, aux
      type(rhf_result_t) :: scf
      type(error_t) :: err
      type(fitted_response_t) :: fit
      real(dp), allocatable :: dip(:, :, :), alpha_dense(:, :, :), alpha_free(:, :, :)
      real(dp), allocatable :: c_occ(:, :), c_vir(:, :), gaps(:, :), h(:, :, :), work(:, :)
      real(dp), allocatable :: eri(:, :, :, :), zero_h(:, :), bounds(:, :), nu(:)
      real(dp) :: c(3, 3), worst, scale
      integer :: n_ao, n_mo, n_occ, n_vir, a, i, k

      call water(mol, scf, err)
      if (err%has_error() .or. .not. scf%converged) then
         call check(error, .false., "the reference SCF failed")
         return
      end if
      c = reshape([0.0_dp, 0.0_dp, 0.0_dp, &
                   0.0_dp, 0.0_dp, 0.9584_dp*ANG, &
                   0.9268_dp*ANG, 0.0_dp, -0.2400_dp*ANG], [3, 3])
      call build_czt_molecule([8, 1, 1], ["O ", "H ", "H "], c, "cc-pvdz-rifit", aux, err)
      call check(error,.not. err%has_error(), "the auxiliary basis failed")
      if (allocated(error)) return
      n_ao = mol%nao
      n_mo = size(scf%orbitals, 2)
      n_occ = scf%n_occupied
      n_vir = n_mo - n_occ
      nu = casimir_polder_frequencies()

      call multipole_matrices(mol, [0.0_dp, 0.0_dp, 0.0_dp], 1, dip, err)
      call check(error,.not. err%has_error(), "the dipole matrices failed")
      if (allocated(error)) return

      call dynamic_polarizability(mol, scf%orbitals, scf%orbital_energies, n_occ, &
                                  nu, alpha_dense, err, perturbations=dip, in_core=.true., &
                                  aux=aux)
      call check(error,.not. err%has_error(), "the fitted dense solve failed: "//err%get_message())
      if (allocated(error)) return

      allocate (c_occ(n_ao, n_occ), c_vir(n_ao, n_vir), gaps(n_vir, n_occ))
      allocate (zero_h(n_ao, n_ao), work(n_ao, n_occ), h(n_vir, n_occ, size(dip, 3)))
      c_occ = scf%orbitals(:, 1:n_occ)
      c_vir = scf%orbitals(:, n_occ + 1:n_mo)
      zero_h = 0.0_dp
      do i = 1, n_occ
         do a = 1, n_vir
            gaps(a, i) = scf%orbital_energies(n_occ + a) - scf%orbital_energies(i)
         end do
      end do
      do k = 1, size(dip, 3)
         call pic_gemm(dip(:, :, k), c_occ, work)
         call pic_gemm(c_vir, work, h(:, :, k), transa="T")
      end do
      ! Never read on the fitted path; sized to nothing so that a read would fail.
      allocate (eri(0, 0, 0, 0), bounds(0, 0))

      call build_fitted_response(mol, aux, c_occ, c_vir, fit, err)
      call check(error,.not. err%has_error(), "the fitted blocks failed: "//err%get_message())
      if (allocated(error)) return
      call dynamic_response_iterative(mol, .true., eri, bounds, zero_h, c_occ, c_vir, &
                                      gaps, h, nu, alpha_free, err, tol=1.0e-11_dp, fit=fit)
      call check(error,.not. err%has_error(), "the fitted matrix-free solve failed: "// &
                 err%get_message())
      if (allocated(error)) return

      worst = maxval(abs(alpha_dense - alpha_free))
      scale = maxval(abs(alpha_dense))
      call check(error, scale > 1.0_dp, "the polarizability is empty")
      if (allocated(error)) return
      call check(error, worst < 1.0e-7_dp*scale, &
                 "the fitted matrix-free response disagrees with the fitted dense one")
      call mol%destroy()
      call aux%destroy()
   end subroutine test_dynamic_matrix_free_fitted

   subroutine test_fitted_kernel_refusal(error)
      !! The fitted frequency-dependent route refuses a functional's kernel
      !!
      !! `apply_fitted_batch` contracts the three fitted molecular-orbital
      !! blocks and nothing else; there is nowhere in it for a kernel to go.
      !! Given both, the chunking used to forward `xc` and then call the fitted
      !! application anyway, which answers the Hartree-Fock response of
      !! Kohn-Sham orbitals and says nothing about it -- the silence this whole
      !! route was rewritten to remove. `dynamic_polarizability` never asks for
      !! the pair, but `dynamic_response_iterative` is public and can.
      type(error_type), allocatable, intent(out) :: error

      type(czt_molecule_t) :: mol, aux
      type(rhf_result_t) :: scf
      type(xc_context_t) :: ctx
      type(error_t) :: err
      type(fitted_response_t) :: fit
      real(dp), allocatable :: c_occ(:, :), c_vir(:, :), gaps(:, :), h(:, :, :)
      real(dp), allocatable :: eri(:, :, :, :), zero_h(:, :), bounds(:, :)
      real(dp), allocatable :: alpha(:, :, :)
      real(dp) :: c(3, 3)
      integer :: n_ao, n_mo, n_occ, n_vir, a, i

      if (.not. xc_available()) return

      call water(mol, scf, err)
      if (err%has_error() .or. .not. scf%converged) then
         call check(error, .false., "the reference SCF failed")
         return
      end if
      c = reshape([0.0_dp, 0.0_dp, 0.0_dp, &
                   0.0_dp, 0.0_dp, 0.9584_dp*ANG, &
                   0.9268_dp*ANG, 0.0_dp, -0.2400_dp*ANG], [3, 3])
      call build_czt_molecule([8, 1, 1], ["O ", "H ", "H "], c, "cc-pvdz-rifit", aux, err)
      if (.not. err%has_error()) call xc_context_create(mol, "b3lyp", ctx, err, level=1)
      call check(error,.not. err%has_error(), "the auxiliary basis or the "// &
                 "exchange-correlation context failed: "//err%get_message())
      if (allocated(error)) then
         call mol%destroy()
         return
      end if

      n_ao = mol%nao
      n_mo = size(scf%orbitals, 2)
      n_occ = scf%n_occupied
      n_vir = n_mo - n_occ
      allocate (c_occ(n_ao, n_occ), c_vir(n_ao, n_vir), gaps(n_vir, n_occ))
      allocate (zero_h(n_ao, n_ao), h(n_vir, n_occ, 1))
      c_occ = scf%orbitals(:, 1:n_occ)
      c_vir = scf%orbitals(:, n_occ + 1:n_mo)
      zero_h = 0.0_dp
      h = 1.0_dp
      do i = 1, n_occ
         do a = 1, n_vir
            gaps(a, i) = scf%orbital_energies(n_occ + a) - scf%orbital_energies(i)
         end do
      end do
      ! Never read: the refusal comes before the first application.
      allocate (eri(0, 0, 0, 0), bounds(0, 0))

      call build_fitted_response(mol, aux, c_occ, c_vir, fit, err)
      call check(error,.not. err%has_error(), "the fitted blocks failed: "//err%get_message())
      if (allocated(error)) then
         call mol%destroy()
         call aux%destroy()
         return
      end if

      call dynamic_response_iterative(mol, .true., eri, bounds, zero_h, c_occ, c_vir, &
                                      gaps, h, [0.1_dp], alpha, err, tol=1.0e-8_dp, &
                                      fit=fit, xc=ctx, reference=scf%density)
      call mol%destroy()
      call aux%destroy()
      call check(error, err%has_error(), "the fitted route accepted an "// &
                 "exchange-correlation kernel it cannot apply")
   end subroutine test_fitted_kernel_refusal

   subroutine test_dynamic_matrix_free(error)
      !! The frequency-dependent response, built two ways that share no code
      !!
      !! `dynamic_polarizability` materialises `(A+B)` and `(A-B)`, forms their
      !! product and factorises it once per frequency.
      !! `dynamic_response_iterative` never forms any of the three and reaches
      !! the same solution by BiCGSTAB against Fock builds. The only thing they
      !! have in common is the physics, which is what makes the comparison
      !! worth anything: an error in the operator, the right-hand side, the
      !! shift or the zero-frequency special case moves one and not the other.
      !!
      !! **Both are exercised at every Casimir-Polder frequency**, including
      !! the zero one, which the two paths reach by different equations -- the
      !! dense route special-cases it out of the product form and the iterative
      !! route drops it out of the `(A-B)` mask. That is precisely the kind of
      !! agreement-by-construction that is not construction at all, so it is
      !! checked rather than assumed.
      type(error_type), allocatable, intent(out) :: error

      type(czt_molecule_t) :: mol
      type(rhf_result_t) :: scf
      type(error_t) :: err
      real(dp), allocatable :: dip(:, :, :), alpha_dense(:, :, :), alpha_free(:, :, :)
      real(dp), allocatable :: eri(:, :, :, :), c_occ(:, :), c_vir(:, :), gaps(:, :)
      real(dp), allocatable :: h(:, :, :), work(:, :), zero_h(:, :), bounds(:, :)
      real(dp), allocatable :: nu(:)
      integer :: n_ao, n_mo, n_occ, n_vir, a, i, k
      real(dp) :: worst, scale

      call water(mol, scf, err)
      if (err%has_error() .or. .not. scf%converged) then
         call check(error, .false., "the reference SCF failed")
         return
      end if
      n_ao = mol%nao
      n_mo = size(scf%orbitals, 2)
      n_occ = scf%n_occupied
      n_vir = n_mo - n_occ
      nu = casimir_polder_frequencies()

      call multipole_matrices(mol, [0.0_dp, 0.0_dp, 0.0_dp], 1, dip, err)
      call check(error,.not. err%has_error(), "the dipole matrices failed")
      if (allocated(error)) return

      call dynamic_polarizability(mol, scf%orbitals, scf%orbital_energies, n_occ, &
                                  nu, alpha_dense, err, perturbations=dip, in_core=.true.)
      call check(error,.not. err%has_error(), "the dense solve failed: "//err%get_message())
      if (allocated(error)) return

      ! The matrix-free route wants the pieces the dense one assembles for
      ! itself, so they are built here rather than reached through it.
      allocate (c_occ(n_ao, n_occ), c_vir(n_ao, n_vir), gaps(n_vir, n_occ))
      allocate (zero_h(n_ao, n_ao), work(n_ao, n_occ), h(n_vir, n_occ, size(dip, 3)))
      c_occ = scf%orbitals(:, 1:n_occ)
      c_vir = scf%orbitals(:, n_occ + 1:n_mo)
      zero_h = 0.0_dp
      do i = 1, n_occ
         do a = 1, n_vir
            gaps(a, i) = scf%orbital_energies(n_occ + a) - scf%orbital_energies(i)
         end do
      end do
      do k = 1, size(dip, 3)
         call pic_gemm(dip(:, :, k), c_occ, work)
         call pic_gemm(c_vir, work, h(:, :, k), transa="T")
      end do
      call mol%eris(eri)
      allocate (bounds(0, 0))

      call dynamic_response_iterative(mol, .false., eri, bounds, zero_h, c_occ, c_vir, &
                                      gaps, h, nu, alpha_free, err, tol=1.0e-11_dp)
      call check(error,.not. err%has_error(), "the matrix-free solve failed: "//err%get_message())
      if (allocated(error)) return

      worst = maxval(abs(alpha_dense - alpha_free))
      scale = maxval(abs(alpha_dense))
      call check(error, scale > 1.0_dp, "the polarizability is empty")
      if (allocated(error)) return
      call check(error, worst < 1.0e-7_dp*scale, &
                 "the matrix-free response disagrees with the dense one")
      call mol%destroy()
   end subroutine test_dynamic_matrix_free

   subroutine test_static_dense(error)
      !! Factorizing (A+B) gives what iterating against it gives
      !!
      !! The static response is `(A+B) U = -h`, and `cphf_solve` reaches it by
      !! conjugate gradients -- a Fock build per iteration per perturbation. Once
      !! the dynamic blocks have built `(A+B)` for their own solves the same
      !! equation is one factorization away, which is forty seconds of a hundred
      !! on a tripeptide.
      !!
      !! Worth a test because the substitution is safe only if the two really are
      !! the same equation, and there is a nearby one that is not: the
      !! zero-frequency member of the dynamic family is reached by multiplying
      !! through by `(A-B)`, and agrees with this only to about 1e-4. Confusing
      !! the two would move every static polarizability in a potential without
      !! anything failing.
      type(error_type), allocatable, intent(out) :: error

      type(czt_molecule_t) :: mol
      type(rhf_result_t) :: scf
      type(error_t) :: err
      real(dp), allocatable :: dip(:, :, :), u_iter(:, :, :), u_dense(:, :, :)
      real(dp), allocatable :: eri(:, :, :, :), c_occ(:, :), c_vir(:, :), gaps(:, :)
      real(dp), allocatable :: aplus(:, :), aminus(:, :)
      integer :: n_ao, n_mo, n_occ, n_vir, a, i
      real(dp) :: worst, scale

      call water(mol, scf, err)
      if (err%has_error() .or. .not. scf%converged) then
         call check(error, .false., "the reference SCF failed")
         return
      end if
      n_ao = mol%nao
      n_mo = size(scf%orbitals, 2)
      n_occ = scf%n_occupied
      n_vir = n_mo - n_occ

      call multipole_matrices(mol, [0.0_dp, 0.0_dp, 0.0_dp], 1, dip, err)
      call cphf_solve(mol, scf%orbitals, scf%orbital_energies, n_occ, dip, u_iter, &
                      err, tol=1.0e-13_dp, in_core=.true.)
      call check(error,.not. err%has_error(), "the iterative solve failed: "//err%get_message())
      if (allocated(error)) return

      allocate (c_occ(n_ao, n_occ), c_vir(n_ao, n_vir), gaps(n_vir, n_occ))
      c_occ = scf%orbitals(:, 1:n_occ)
      c_vir = scf%orbitals(:, n_occ + 1:n_mo)
      do i = 1, n_occ
         do a = 1, n_vir
            gaps(a, i) = scf%orbital_energies(n_occ + a) - scf%orbital_energies(i)
         end do
      end do
      call mol%eris(eri)
      call build_hessian_mo(mol, eri, c_occ, c_vir, gaps, aplus, aminus, err)
      call check(error,.not. err%has_error(), "the Hessian build failed: "//err%get_message())
      if (allocated(error)) return

      call static_response_dense(aplus, dip, c_occ, c_vir, u_dense, err)
      call check(error,.not. err%has_error(), "the dense solve failed: "//err%get_message())
      if (allocated(error)) return

      worst = maxval(abs(u_iter - u_dense))
      scale = maxval(abs(u_iter))
      call check(error, worst <= 1.0e-9_dp*max(scale, 1.0_dp), &
                 "the dense and iterative static responses disagree")

      call mol%destroy()
   end subroutine test_static_dense

   subroutine test_static_rides_along(error)
      !! The static block of a potential, solved as the zero frequency of the
      !! dynamic batch rather than on its own
      !!
      !! `make_efp_potential` used to solve the static response twice: once as
      !! the zero-frequency member of the Casimir-Polder batch, and once more in
      !! `distributed_polarizability`, which on the matrix-free route meant a
      !! second conjugate-gradient run at the solver's own defaults rather
      !! than at the deck's. Now `distributed_dynamic_cross` hands the
      !! zero-frequency block out as `static_response`, in `cphf_solve`'s
      !! convention, and `distributed_polarizability` takes it in place of a
      !! solve. Three things are checked: the block agrees with `cphf_solve`
      !! on both routes, since the dense one takes it off `(A+B)` and the
      !! matrix-free one out of BiCGSTAB, and the halving between the two
      !! conventions is the kind of factor that passes every internal check;
      !! the distributed tensors built from it equal the ones built from an
      !! independent solve, with no iterations spent; and asking for the block
      !! without a zero frequency is refused rather than answered with the
      !! wrong slice.
      type(error_type), allocatable, intent(out) :: error
      type(czt_molecule_t) :: mol
      type(rhf_result_t) :: scf
      type(error_t) :: err
      real(dp), allocatable :: dip(:, :, :), u_ref(:, :, :), u_dense(:, :, :)
      real(dp), allocatable :: u_free(:, :, :), u_none(:, :, :)
      real(dp), allocatable :: tensors(:, :, :, :), centroids(:, :)
      real(dp), allocatable :: pol_ref(:, :, :), pol_from(:, :, :), cen(:, :)
      real(dp), allocatable :: nu(:), with_zero(:)
      integer :: n_occ, iterations
      real(dp) :: scale

      call water(mol, scf, err)
      if (err%has_error() .or. .not. scf%converged) then
         call check(error, .false., "the reference SCF failed")
         return
      end if
      n_occ = scf%n_occupied
      nu = casimir_polder_frequencies()
      allocate (with_zero(size(nu) + 1))
      with_zero(1:size(nu)) = nu
      with_zero(size(nu) + 1) = 0.0_dp

      call multipole_matrices(mol, [0.0_dp, 0.0_dp, 0.0_dp], 1, dip, err)
      call check(error,.not. err%has_error(), "the dipole matrices failed")
      if (allocated(error)) return
      call cphf_solve(mol, scf%orbitals, scf%orbital_energies, n_occ, dip, u_ref, &
                      err, tol=1.0e-13_dp, in_core=.true.)
      call check(error,.not. err%has_error(), "the reference solve failed: "//err%get_message())
      if (allocated(error)) return
      scale = max(maxval(abs(u_ref)), 1.0_dp)

      ! The dense route: the zero frequency is one factorization of `(A+B)`.
      call distributed_dynamic_cross(mol, scf%orbitals, scf%orbital_energies, n_occ, &
                                     with_zero, dip, dip, tensors, centroids, err, &
                                     route=EFP_RESPONSE_DENSE, static_response=u_dense)
      call check(error,.not. err%has_error(), "the dense cross solve failed: "//err%get_message())
      if (allocated(error)) return
      call check(error, allocated(u_dense), "the dense route handed nothing out")
      if (allocated(error)) return
      call check(error, all(shape(u_dense) == shape(u_ref)), &
                 "the dense route's static block is the wrong shape")
      if (allocated(error)) return
      call check(error, maxval(abs(u_dense - u_ref)) <= 1.0e-9_dp*scale, &
                 "the dense route's static block disagrees with cphf_solve")
      if (allocated(error)) return

      ! The matrix-free route: the zero frequency is in the BiCGSTAB batch.
      call distributed_dynamic_cross(mol, scf%orbitals, scf%orbital_energies, n_occ, &
                                     with_zero, dip, dip, tensors, centroids, err, &
                                     route=EFP_RESPONSE_MATRIX_FREE, tol=1.0e-11_dp, &
                                     static_response=u_free)
      call check(error,.not. err%has_error(), "the matrix-free cross solve failed: "//err%get_message())
      if (allocated(error)) return
      call check(error, maxval(abs(u_free - u_ref)) <= 1.0e-7_dp*scale, &
                 "the matrix-free route's static block disagrees with cphf_solve")
      if (allocated(error)) return

      ! The distributed tensors from the handed-out block, against the ones the
      ! routine solves for itself, and with no solve spent on them.
      call distributed_polarizability(mol, scf%orbitals, scf%orbital_energies, n_occ, &
                                      pol_ref, cen, err, tol=1.0e-13_dp, in_core=.true.)
      call check(error,.not. err%has_error(), "the distributed solve failed: "//err%get_message())
      if (allocated(error)) return
      iterations = -1
      call distributed_polarizability(mol, scf%orbitals, scf%orbital_energies, n_occ, &
                                      pol_from, cen, err, response=u_free, &
                                      iterations=iterations)
      call check(error,.not. err%has_error(), "the distribution of the handed-out block failed: "// &
                 err%get_message())
      if (allocated(error)) return
      call check(error, iterations == 0, "a supplied response was solved for again")
      if (allocated(error)) return
      call check(error, maxval(abs(pol_from - pol_ref)) <= 1.0e-7_dp*max(maxval(abs(pol_ref)), 1.0_dp), &
                 "the distributed tensors from the handed-out block disagree")
      if (allocated(error)) return

      ! Without a zero frequency there is no static block to hand out.
      call distributed_dynamic_cross(mol, scf%orbitals, scf%orbital_energies, n_occ, &
                                     nu, dip, dip, tensors, centroids, err, &
                                     route=EFP_RESPONSE_DENSE, static_response=u_none)
      call check(error, err%has_error(), &
                 "a static block was handed out with no zero frequency to take it from")
      if (allocated(error)) return

      call mol%destroy()
   end subroutine test_static_rides_along

   subroutine test_shared_product(error)
      !! `response_product` on unit vectors is the assembled Hessian
      !!
      !! One routine now applies `(A+B)` and `(A-B)` for the static solve, the
      !! frequency-dependent one and the analytic Hessian's fixed point, so the
      !! thing worth pinning is the routine itself rather than any one caller:
      !! its image of `e_j` is column `j` of the operator, and
      !! `build_hessian_mo` assembles the same two matrices from transformed
      !! integrals through no shared code at all.
      !!
      !! Both integral sources, because `minus` picks a different accumulation
      !! in each -- the folded build announced antisymmetric on the direct
      !! route, the plain four-index contraction on the stored one -- and only
      !! the second is obviously right by construction.
      type(error_type), allocatable, intent(out) :: error

      type(czt_molecule_t) :: mol
      type(rhf_result_t) :: scf
      type(error_t) :: err
      real(dp), allocatable :: eri(:, :, :, :), bounds(:, :), zero_h(:, :)
      real(dp), allocatable :: c_occ(:, :), c_vir(:, :), gaps(:, :)
      real(dp), allocatable :: plus_mo(:, :), minus_mo(:, :)
      real(dp), allocatable :: u(:, :, :), au(:, :, :)
      real(dp), allocatable :: plus_p(:, :), minus_p(:, :)
      integer, allocatable :: idx(:)
      integer :: n_ao, n_mo, n_occ, n_vir, n_ov, j, a, i, pass
      logical :: direct

      call water(mol, scf, err)
      if (err%has_error() .or. .not. scf%converged) then
         call check(error, .false., "the reference SCF failed")
         return
      end if

      n_ao = mol%nao
      n_mo = size(scf%orbitals, 2)
      n_occ = scf%n_occupied
      n_vir = n_mo - n_occ
      n_ov = n_vir*n_occ
      allocate (c_occ(n_ao, n_occ), c_vir(n_ao, n_vir), gaps(n_vir, n_occ))
      c_occ = scf%orbitals(:, 1:n_occ)
      c_vir = scf%orbitals(:, n_occ + 1:n_mo)
      do i = 1, n_occ
         do a = 1, n_vir
            gaps(a, i) = scf%orbital_energies(n_occ + a) - scf%orbital_energies(i)
         end do
      end do

      call mol%eris(eri)
      call schwarz_bounds(mol, bounds, err)
      allocate (zero_h(n_ao, n_ao))
      zero_h = 0.0_dp
      call build_hessian_mo(mol, eri, c_occ, c_vir, gaps, plus_mo, minus_mo, err)
      call check(error,.not. err%has_error(), "the transform failed: "//err%get_message())
      if (allocated(error)) then
         call mol%destroy()
         return
      end if

      ! Every column at once: `idx` is the identity and `nact` the whole set,
      ! which is also the widest batch the routine will be handed here.
      allocate (u(n_vir, n_occ, n_ov), au(n_vir, n_occ, n_ov), idx(n_ov))
      allocate (plus_p(n_ov, n_ov), minus_p(n_ov, n_ov))
      u = 0.0_dp
      do j = 1, n_ov
         a = mod(j - 1, n_vir) + 1
         i = (j - 1)/n_vir + 1
         u(a, i, j) = 1.0_dp
         idx(j) = j
      end do

      do pass = 1, 2
         direct = pass == 1
         au = 0.0_dp
         call response_product(mol, c_occ, c_vir, gaps, zero_h, u, idx, n_ov, .false., &
                               au, err, direct=direct, eri=eri, bounds=bounds)
         if (err%has_error()) exit
         do j = 1, n_ov
            plus_p(:, j) = reshape(au(:, :, j), [n_ov])
         end do
         au = 0.0_dp
         call response_product(mol, c_occ, c_vir, gaps, zero_h, u, idx, n_ov, .true., &
                               au, err, direct=direct, eri=eri, bounds=bounds)
         if (err%has_error()) exit
         do j = 1, n_ov
            minus_p(:, j) = reshape(au(:, :, j), [n_ov])
         end do

         call check(error, maxval(abs(plus_p - plus_mo)) < 1.0e-10_dp, &
                    "(A+B) from the shared product disagrees with the assembled one")
         if (allocated(error)) exit
         call check(error, maxval(abs(minus_p - minus_mo)) < 1.0e-10_dp, &
                    "(A-B) from the shared product disagrees with the assembled one")
         if (allocated(error)) exit
      end do
      call mol%destroy()
      if (allocated(error)) return
      call check(error,.not. err%has_error(), "the shared product failed: "// &
                 err%get_message())
   end subroutine test_shared_product

   subroutine test_range_separated_polarizability(error)
      !! A CAM-B3LYP polarizability carries the attenuated exchange pass
      !!
      !! The coupled-perturbed operator of a range-separated hybrid has two
      !! exchange terms: `exx_fraction` of the full-range matrix and `rs_k_lr`
      !! of the one built against `erf(omega r)/r`. Until the response product
      !! was shared with the analytic Hessian the second one was simply absent
      !! here -- `rs_k_lr` appeared nowhere in this module -- so a CAM-B3LYP
      !! polarizability was the response of a plain 0.19-hybrid over
      !! CAM-B3LYP orbitals, converged, plausible and wrong.
      !!
      !! The second half of the test reinstates exactly that fault, by telling
      !! the context it is not range separated, and requires the answer to move
      !! far more than the tolerance. Without it the first half would still
      !! pass on a build that had quietly dropped the long-range pass again, as
      !! long as it dropped it by enough less than the agreement demanded --
      !! and here the fault is worth 2e-2, which is seven orders above the bound.
      type(error_type), allocatable, intent(out) :: error

      !! Measured agreement is 5.4e-9 on the worst of the four components
      !! (4.2e-9 xx, 5.8e-11 yy, 5.4e-9 zz, 1.9e-9 xz), which is the
      !! quadrature and not either solver: both sides are converged far past
      !! that, and what differs is that mqc integrates the functional on its
      !! own level-5 grid and PySCF on its own -- the same prescription, not
      !! the same points. Two orders over that leaves room for the spread
      !! between compilers without going anywhere near the fault below, which
      !! is worth 5.4e-1: eight orders above the agreement, so there is no
      !! tolerance in between that could confuse the two.
      real(dp), parameter :: TOL = 1.0e-7_dp

      type(czt_molecule_t) :: mol
      type(rhf_result_t) :: scf
      type(xc_context_t) :: ctx
      type(error_t) :: err
      real(dp) :: c(3, 3), alpha(3, 3), broken(3, 3)

      if (.not. xc_available()) return

      c = reshape([0.0_dp, 0.0_dp, 0.0_dp, &
                   0.0_dp, 0.0_dp, 0.9584_dp*ANG, &
                   0.9268_dp*ANG, 0.0_dp, -0.2400_dp*ANG], [3, 3])
      call build_czt_molecule([8, 1, 1], ["O ", "H ", "H "], c, "sto-3g", mol, err)
      if (.not. err%has_error()) &
         call xc_context_create(mol, "cam-b3lyp", ctx, err, level=5)
      if (.not. err%has_error()) &
         call run_czt_rhf(mol, 10, 200, 1.0e-13_dp, 1.0e-10_dp, .false., scf, err, xc=ctx)
      call check(error,.not. err%has_error(), "the Kohn-Sham reference failed: "// &
                 err%get_message())
      if (allocated(error)) then
         call mol%destroy()
         return
      end if

      call check(error, ctx%range_separated, "cam-b3lyp did not resolve to a "// &
                 "range-separated functional, so this test measures nothing")
      if (allocated(error)) then
         call mol%destroy()
         return
      end if

      call static_polarizability(mol, scf%orbitals, scf%orbital_energies, &
                                 scf%n_occupied, alpha, err, tol=1.0e-10_dp, &
                                 xc=ctx, density=scf%density)
      call check(error,.not. err%has_error(), "the polarizability failed: "// &
                 err%get_message())
      if (allocated(error)) then
         call mol%destroy()
         return
      end if

      call check(error, abs(alpha(1, 1) - CAM_ALPHA_XX) < TOL, &
                 "alpha_xx disagrees with PySCF for cam-b3lyp")
      if (.not. allocated(error)) &
         call check(error, abs(alpha(2, 2) - CAM_ALPHA_YY) < TOL, &
                    "alpha_yy disagrees with PySCF for cam-b3lyp")
      if (.not. allocated(error)) &
         call check(error, abs(alpha(3, 3) - CAM_ALPHA_ZZ) < TOL, &
                    "alpha_zz disagrees with PySCF for cam-b3lyp")
      if (.not. allocated(error)) &
         call check(error, abs(alpha(1, 3) - CAM_ALPHA_XZ) < TOL, &
                    "alpha_xz disagrees with PySCF for cam-b3lyp")
      if (allocated(error)) then
         call mol%destroy()
         return
      end if

      ! The fault, put back deliberately. Nothing else about the context
      ! changes: the reference orbitals, the grid and the kernel are the ones
      ! just used, and only the second exchange pass stops being made.
      ctx%range_separated = .false.
      call static_polarizability(mol, scf%orbitals, scf%orbital_energies, &
                                 scf%n_occupied, broken, err, tol=1.0e-10_dp, &
                                 xc=ctx, density=scf%density)
      ctx%range_separated = .true.
      call mol%destroy()
      call check(error,.not. err%has_error(), "the long-range-free polarizability "// &
                 "failed: "//err%get_message())
      if (allocated(error)) return
      call check(error, maxval(abs(broken - alpha)) > 1.0e3_dp*TOL, &
                 "dropping the long-range exchange pass left the polarizability "// &
                 "where it was, so this comparison cannot see it")
   end subroutine test_range_separated_polarizability

   subroutine test_cached_kernel_solve(error)
      !! A coupled-perturbed solve is the same solve whether the kernel is cached
      !!
      !! `cphf_solve` evaluates the exchange-correlation kernel over the grid
      !! once and hands the coefficients to every application, where it used to
      !! re-evaluate the reference density and run libxc over it on each of
      !! them. That is an optimisation, so the number it produces has to be the
      !! number the uncached path produces -- **exactly**, not to a tolerance:
      !! the cached and uncached contractions read the same blocks, the same
      !! screen and the same coefficients, so any difference at all is a
      !! difference in what was cached.
      !!
      !! The uncached path is reached the way a large system reaches it, by
      !! leaving the cache no memory to fit in: `xc_kernel_cache_fill` weighs
      !! itself against `memory_budget` and declines rather than allocating
      !! over it, and a declined cache comes back unfilled and is ignored. So
      !! this also covers the decline itself, and the test asserts that the
      !! budget really did turn the cache off -- otherwise it would be
      !! comparing the cached path with itself and could not fail.
      !!
      !! **One thread.** The comparison is for bit equality and the Fock build
      !! underneath merges its thread-private accumulators in whatever order
      !! they arrive, which moves the last digits run to run for reasons that
      !! have nothing to do with the cache.
      type(error_type), allocatable, intent(out) :: error

      type(czt_molecule_t) :: mol
      type(rhf_result_t) :: scf
      type(xc_context_t) :: ctx
      type(xc_kernel_cache_t) :: probe
      type(error_t) :: err
      real(dp) :: c(3, 3), cached(3, 3), uncached(3, 3)
      logical :: declined, filled
      integer :: threads

      if (.not. xc_available()) return
      threads = omp_get_max_threads()
      call omp_set_num_threads(1)

      c = reshape([0.0_dp, 0.0_dp, 0.0_dp, &
                   0.0_dp, 0.0_dp, 0.9584_dp*ANG, &
                   0.9268_dp*ANG, 0.0_dp, -0.2400_dp*ANG], [3, 3])
      call build_czt_molecule([8, 1, 1], ["O ", "H ", "H "], c, "sto-3g", mol, err)
      if (.not. err%has_error()) &
         call xc_context_create(mol, "b3lyp", ctx, err, level=3)
      if (.not. err%has_error()) &
         call run_czt_rhf(mol, 10, 200, 1.0e-13_dp, 1.0e-10_dp, .false., scf, err, xc=ctx)
      call check(error,.not. err%has_error(), "the Kohn-Sham reference failed: "// &
                 err%get_message())
      if (allocated(error)) then
         call mol%destroy()
         call omp_set_num_threads(threads)
         return
      end if

      ! What the two halves below will actually run on, asked directly rather
      ! than inferred: one byte of budget declines, the machine's own answer
      ! does not.
      call set_memory_budget(BUDGET_OF_ONE_BYTE)
      call xc_kernel_cache_fill(ctx, mol, scf%density, probe, err)
      declined = .not. probe%filled
      call probe%destroy()
      call set_memory_budget(-1.0_dp)
      call xc_kernel_cache_fill(ctx, mol, scf%density, probe, err)
      filled = probe%filled
      call probe%destroy()
      call check(error,.not. err%has_error(), "the kernel cache failed to fill: "// &
                 err%get_message())
      if (.not. allocated(error)) &
         call check(error, declined .and. filled, "the memory budget did not decide "// &
                    "whether the kernel is cached, so the two solves below are the "// &
                    "same solve and the comparison cannot fail")
      if (allocated(error)) then
         call mol%destroy()
         call omp_set_num_threads(threads)
         return
      end if

      call set_memory_budget(BUDGET_OF_ONE_BYTE)
      call static_polarizability(mol, scf%orbitals, scf%orbital_energies, &
                                 scf%n_occupied, uncached, err, tol=1.0e-10_dp, &
                                 xc=ctx, density=scf%density)
      call set_memory_budget(-1.0_dp)
      if (.not. err%has_error()) &
         call static_polarizability(mol, scf%orbitals, scf%orbital_energies, &
                                    scf%n_occupied, cached, err, tol=1.0e-10_dp, &
                                    xc=ctx, density=scf%density)
      call mol%destroy()
      call omp_set_num_threads(threads)
      call check(error,.not. err%has_error(), "a coupled-perturbed solve failed: "// &
                 err%get_message())
      if (allocated(error)) return

      call check(error, maxval(abs(cached - uncached)) == 0.0_dp, &
                 "the cached kernel moved the coupled-perturbed solution, which it "// &
                 "cannot do by construction: the cache holds the same coefficients "// &
                 "the uncached path evaluates, over the same blocks")
   end subroutine test_cached_kernel_solve

end module test_mqc_czt_cphf

program tester
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite, new_testsuite, testsuite_type
   use test_mqc_czt_cphf, only: collect_mqc_czt_cphf_tests
   implicit none
   integer :: stat, is
   type(testsuite_type), allocatable :: testsuites(:)
   character(len=*), parameter :: fmt = '("#", *(1x, a))'

   stat = 0
   testsuites = [new_testsuite("mqc_czt_cphf", collect_mqc_czt_cphf_tests)]

   do is = 1, size(testsuites)
      write (error_unit, fmt) "Testing:", testsuites(is)%name
      call run_testsuite(testsuites(is)%collect, error_unit, stat)
   end do

   if (stat > 0) then
      write (error_unit, "(i0, 1x, a)") stat, "test(s) failed!"
      error stop
   end if
end program tester
