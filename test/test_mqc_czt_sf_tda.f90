!! Spin-flip Tamm-Dancoff excitations out of a high-spin reference
module test_mqc_czt_sf_tda
   !! What is held here, and against what
   !!
   !! **The operator against the matrix written out.** `sf_tda_operator_t`
   !! never forms `A`; it builds an exchange matrix from a density that is
   !! neither symmetric nor antisymmetric, as the sum of two builds that each
   !! take one of those. Which way round the density's two indices go, and
   !! what sign the antisymmetric half carries, cannot be read off either
   !! build. So `A` is also assembled here from the four-index integrals,
   !! `delta_ij delta_ab (e_a - e_i) - c_x (ij|ab)`, and the operator applied
   !! to every unit vector has to reproduce it. With the sign of the
   !! antisymmetric half reversed the operator misses by 0.83 hartree here,
   !! and is still exactly symmetric: no check on the operator alone sees it.
   !!
   !! **The roots and their `<S^2>` against another program's integrals.**
   !! The pinned numbers were made with PySCF: its UHF triplet, its
   !! four-index integrals over this repository's STO-3G, the matrix above
   !! diagonalised with NumPy. `<S^2>` was made twice there, from the closed
   !! formula and from the state written out over Slater determinants with
   !! `S_+` applied to it, and the two agreed to 1e-8 on every root -- which
   !! is the check on the formula, since the formula is what runs here.
   !!
   !! Methylene, because it is the smallest molecule where every kind of
   !! root appears: the `M_S = 0` partner of the triplet at almost zero
   !! energy, three singlets, and mixed states with `<S^2>` near one.
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use pic_types, only: dp
   use pic_lapack_interfaces, only: pic_syev
   use mqc_error, only: error_t
   use mqc_czt_integrals, only: czt_molecule_t, build_czt_molecule
   use mqc_czt_rhf, only: rhf_result_t, run_czt_uhf, run_czt_rhf
   use mqc_czt_sf_tda, only: sf_tda_operator_t, build_sf_tda_operator, &
                             sf_tda_dense_matrix, spin_flip_excitations
   implicit none
   private

   public :: collect_mqc_czt_sf_tda_tests

   real(dp), parameter :: ANG = 1.0_dp/0.529177210903_dp
   real(dp), parameter :: CH2(3, 3) = reshape( &
                          [0.0_dp, 0.0_dp, 0.102_dp*ANG, &
                           0.0_dp, 0.990_dp*ANG, -0.306_dp*ANG, &
                           0.0_dp, -0.990_dp*ANG, -0.306_dp*ANG], [3, 3])
      !! Methylene near its triplet geometry, Bohr
   real(dp), parameter :: PYSCF_REFERENCE_ENERGY = -38.43423802464646_dp
      !! The UHF triplet both programs have to be standing on
   real(dp), parameter :: PYSCF_ROOTS(4) = [0.0061093203_dp, 0.0837330033_dp, &
                                            0.1091507341_dp, 0.2118764414_dp]
      !! Hartree above the triplet: its own `M_S = 0` component, then singlets
   real(dp), parameter :: PYSCF_SPIN_SQUARE(4) = [2.04838733_dp, 0.01954005_dp, &
                                                  0.03150550_dp, 0.05259100_dp]
   real(dp), parameter :: MATRIX_TOL = 1.0e-9_dp
      !! Operator against the written-out matrix: measured 4e-16, the two
      !! sharing orbitals and differing only in how the integrals are summed
   real(dp), parameter :: ROOT_TOL = 5.0e-8_dp
      !! Against PySCF's roots, which are printed to ten places and agree to all of them
   real(dp), parameter :: SPIN_TOL = 5.0e-7_dp
      !! Against PySCF's `<S^2>`, printed to eight places

contains

   subroutine collect_mqc_czt_sf_tda_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      testsuite = [ &
                  new_unittest("operator_is_the_matrix_written_out", test_dense), &
                  new_unittest("half_exchange_scales_the_coupling_alone", test_hybrid), &
                  new_unittest("no_exchange_leaves_the_orbital_gaps", test_pure), &
                  new_unittest("roots_and_spin_match_pyscf", test_roots), &
                  new_unittest("a_closed_shell_reference_is_refused", test_closed_shell) &
                  ]
   end subroutine collect_mqc_czt_sf_tda_tests

   subroutine triplet_methylene(mol, scf, err)
      !! The UHF triplet of methylene in STO-3G, converged hard
      !!
      !! The operator is built from the orbitals, so its error goes as the
      !! orbital gradient and not as its square.
      type(czt_molecule_t), intent(out) :: mol
      type(rhf_result_t), intent(out) :: scf
      type(error_t), intent(inout) :: err

      call build_czt_molecule([6, 1, 1], ["C ", "H ", "H "], CH2, "sto-3g", mol, err)
      if (err%has_error()) return
      call run_czt_uhf(mol, 8, 3, 400, 1.0e-13_dp, 1.0e-11_dp, .false., scf, err, &
                       grad_tol=1.0e-10_dp)
   end subroutine triplet_methylene

   subroutine written_out(mol, scf, c_x, a)
      !! `A` from four-index integrals: `delta (e^b_a - e^a_i) - c_x (ij|ab)`
      !!
      !! Rows and columns are the `(a, i)` rectangle flattened, virtual
      !! fastest, as the operator's trial vectors are. The transformation is
      !! four plain loops over the AO tensor, one index at a time; nothing is
      !! shared with the operator but the orbitals.
      type(czt_molecule_t), intent(in) :: mol
      type(rhf_result_t), intent(in) :: scf
      real(dp), intent(in) :: c_x
      real(dp), allocatable, intent(out) :: a(:, :)

      real(dp), allocatable :: eri(:, :, :, :), t1(:, :, :, :), t2(:, :, :, :)
      real(dp), allocatable :: t3(:, :, :, :), ijab(:, :, :, :)
      integer :: n, no, nv, nb, i, j, p, q, va, vb, row, col

      n = size(scf%orbitals, 1)
      no = scf%n_occupied
      nb = scf%n_occupied_beta
      nv = size(scf%orbitals_beta, 2) - nb
      call mol%eris(eri)

      ! (mu nu|la si) -> (i nu|la si) -> (i j|la si) -> (i j|a si) -> (i j|a b)
      allocate (t1(no, n, n, n), t2(no, no, n, n), t3(no, no, nv, n), ijab(no, no, nv, nv))
      t1 = 0.0_dp
      do i = 1, no
         do p = 1, n
            t1(i, :, :, :) = t1(i, :, :, :) + scf%orbitals(p, i)*eri(p, :, :, :)
         end do
      end do
      t2 = 0.0_dp
      do j = 1, no
         do q = 1, n
            t2(:, j, :, :) = t2(:, j, :, :) + scf%orbitals(q, j)*t1(:, q, :, :)
         end do
      end do
      t3 = 0.0_dp
      do va = 1, nv
         do p = 1, n
            t3(:, :, va, :) = t3(:, :, va, :) + scf%orbitals_beta(p, nb + va)*t2(:, :, p, :)
         end do
      end do
      ijab = 0.0_dp
      do vb = 1, nv
         do q = 1, n
            ijab(:, :, :, vb) = ijab(:, :, :, vb) + scf%orbitals_beta(q, nb + vb)*t3(:, :, :, q)
         end do
      end do

      allocate (a(no*nv, no*nv))
      do j = 1, no
         do vb = 1, nv
            col = vb + (j - 1)*nv
            do i = 1, no
               do va = 1, nv
                  row = va + (i - 1)*nv
                  a(row, col) = -c_x*ijab(i, j, va, vb)
               end do
            end do
            a(col, col) = a(col, col) + scf%orbital_energies_beta(nb + vb) &
                          - scf%orbital_energies(j)
         end do
      end do
   end subroutine written_out

   subroutine compare_dense(c_x, label, error)
      !! The operator applied to every unit vector, against `written_out`
      real(dp), intent(in) :: c_x
      character(len=*), intent(in) :: label
      type(error_type), allocatable, intent(out) :: error

      type(czt_molecule_t) :: mol
      type(rhf_result_t) :: scf
      type(sf_tda_operator_t) :: op
      type(error_t) :: err
      real(dp), allocatable :: a(:, :), ref(:, :)

      call triplet_methylene(mol, scf, err)
      call check(error,.not. err%has_error() .and. scf%converged, &
                 "triplet methylene must converge: "//err%get_full_trace())
      if (allocated(error)) return

      call build_sf_tda_operator(mol, scf%orbitals, scf%orbital_energies, scf%n_occupied, &
                                 scf%orbitals_beta, scf%orbital_energies_beta, &
                                 scf%n_occupied_beta, op, err, k_scale=c_x)
      call sf_tda_dense_matrix(op, a, err)
      call check(error,.not. err%has_error(), "the operator failed: "//err%get_full_trace())
      if (allocated(error)) return
      call written_out(mol, scf, c_x, ref)

      write (*, "(4x,a,2es10.2)") label//": operator against the matrix written out, "// &
         "and its asymmetry ", maxval(abs(a - ref)), maxval(abs(a - transpose(a)))
      call check(error, size(a, 1) == scf%n_occupied*(size(scf%orbitals_beta, 2) &
                                                      - scf%n_occupied_beta), &
                 "the operator is not over the alpha-occupied to beta-virtual block")
      if (allocated(error)) return
      call check(error, maxval(abs(ref)) > 0.1_dp, "the reference matrix is empty")
      if (allocated(error)) return
      call check(error, maxval(abs(a - ref)) < MATRIX_TOL, &
                 label//": the spin-flip operator is not delta (e_a - e_i) - c_x (ij|ab)")
      call op%destroy()
      call mol%destroy()
   end subroutine compare_dense

   subroutine test_dense(error)
      !! Hartree-Fock: full exchange
      type(error_type), allocatable, intent(out) :: error

      call compare_dense(1.0_dp, "full exchange", error)
   end subroutine test_dense

   subroutine test_hybrid(error)
      !! A hybrid's fraction scales the coupling and leaves the gaps alone
      !!
      !! The same orbitals with half the exchange. A fraction applied to the
      !! whole image, gaps included, would pass the full-exchange case and
      !! fail this one.
      type(error_type), allocatable, intent(out) :: error

      call compare_dense(0.5_dp, "half exchange", error)
   end subroutine test_hybrid

   subroutine test_pure(error)
      !! With no exact exchange the roots are the orbital-energy gaps
      !!
      !! Collinear spin-flip has no exchange-correlation kernel, so a pure
      !! functional leaves nothing to couple the flips. The operator must then
      !! return its gaps without touching an integral, which is what
      !! `k_scale = 0` asks of it here over Hartree-Fock orbitals.
      type(error_type), allocatable, intent(out) :: error

      type(czt_molecule_t) :: mol
      type(rhf_result_t) :: scf
      type(error_t) :: err
      real(dp), allocatable :: w(:), x(:, :), s2(:), gaps(:)
      integer :: nb, i, a, k

      call triplet_methylene(mol, scf, err)
      call check(error,.not. err%has_error(), "triplet methylene must converge")
      if (allocated(error)) return
      call spin_flip_excitations(mol, scf%orbitals, scf%orbital_energies, scf%n_occupied, &
                                 scf%orbitals_beta, scf%orbital_energies_beta, &
                                 scf%n_occupied_beta, 3, w, x, s2, err, k_scale=0.0_dp)
      call check(error,.not. err%has_error(), "the solve failed: "//err%get_full_trace())
      if (allocated(error)) return

      nb = scf%n_occupied_beta
      allocate (gaps(scf%n_occupied*(size(scf%orbitals_beta, 2) - nb)))
      k = 0
      do i = 1, scf%n_occupied
         do a = nb + 1, size(scf%orbitals_beta, 2)
            k = k + 1
            gaps(k) = scf%orbital_energies_beta(a) - scf%orbital_energies(i)
         end do
      end do
      do k = 1, 3
         i = minloc(gaps, dim=1)
         call check(error, abs(w(k) - gaps(i)) < 1.0e-10_dp, &
                    "a root without exchange is not an orbital-energy gap")
         if (allocated(error)) return
         gaps(i) = huge(1.0_dp)
      end do
      call mol%destroy()
   end subroutine test_pure

   subroutine test_roots(error)
      !! The four lowest roots and their `<S^2>`, against PySCF
      type(error_type), allocatable, intent(out) :: error

      type(czt_molecule_t) :: mol
      type(rhf_result_t) :: scf
      type(error_t) :: err
      real(dp), allocatable :: w(:), x(:, :), s2(:)
      integer :: k

      call triplet_methylene(mol, scf, err)
      call check(error,.not. err%has_error() .and. scf%converged, &
                 "triplet methylene must converge: "//err%get_full_trace())
      if (allocated(error)) return
      ! Both programs have to be on the same UHF solution before their
      ! excitations can be compared at all.
      call check(error, abs(scf%energy - PYSCF_REFERENCE_ENERGY) < 1.0e-8_dp, &
                 "the triplet reference is not the one the roots were pinned on")
      if (allocated(error)) return

      call spin_flip_excitations(mol, scf%orbitals, scf%orbital_energies, scf%n_occupied, &
                                 scf%orbitals_beta, scf%orbital_energies_beta, &
                                 scf%n_occupied_beta, 4, w, x, s2, err, &
                                 tolerance=1.0e-9_dp)
      call check(error,.not. err%has_error(), "the solve failed: "//err%get_full_trace())
      if (allocated(error)) return

      do k = 1, 4
         write (*, "(4x,a,i2,2f15.10,2f12.8)") "root", k, w(k), PYSCF_ROOTS(k), s2(k), &
            PYSCF_SPIN_SQUARE(k)
      end do
      call check(error, maxval(abs(w - PYSCF_ROOTS)) < ROOT_TOL, &
                 "the spin-flip roots are not PySCF's")
      if (allocated(error)) return
      call check(error, maxval(abs(s2 - PYSCF_SPIN_SQUARE)) < SPIN_TOL, &
                 "<S^2> of the spin-flip states is not PySCF's")
      if (allocated(error)) return
      do k = 1, 4
         call check(error, abs(sum(x(:, k)**2) - 1.0_dp) < 1.0e-10_dp, &
                    "an amplitude vector is not normalised")
         if (allocated(error)) return
      end do
      call mol%destroy()
   end subroutine test_roots

   subroutine test_closed_shell(error)
      !! A reference with as many beta electrons as alpha has nothing to flip
      !!
      !! Water, closed shell: the alpha-occupied to beta-virtual block exists
      !! and the operator would return numbers for it -- the triplet
      !! excitations of a closed shell, under the name of something else. It
      !! is refused instead.
      type(error_type), allocatable, intent(out) :: error

      type(czt_molecule_t) :: mol
      type(rhf_result_t) :: scf
      type(sf_tda_operator_t) :: op
      type(error_t) :: err

      call build_czt_molecule([8, 1, 1], ["O ", "H ", "H "], CH2, "sto-3g", mol, err)
      call run_czt_rhf(mol, 10, 200, 1.0e-10_dp, 1.0e-8_dp, .false., scf, err)
      call check(error,.not. err%has_error(), "water must converge")
      if (allocated(error)) return
      call build_sf_tda_operator(mol, scf%orbitals, scf%orbital_energies, scf%n_occupied, &
                                 scf%orbitals, scf%orbital_energies, scf%n_occupied, op, err)
      call check(error, err%has_error(), &
                 "a closed-shell reference was accepted for spin-flip excitations")
      call mol%destroy()
   end subroutine test_closed_shell

end module test_mqc_czt_sf_tda

program tester
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite, new_testsuite, testsuite_type
   use test_mqc_czt_sf_tda, only: collect_mqc_czt_sf_tda_tests
   implicit none
   integer :: stat, is
   type(testsuite_type), allocatable :: testsuites(:)
   character(len=*), parameter :: fmt = '("#", *(1x, a))'

   stat = 0
   testsuites = [new_testsuite("mqc_czt_sf_tda", collect_mqc_czt_sf_tda_tests)]
   do is = 1, size(testsuites)
      write (error_unit, fmt) "Testing:", testsuites(is)%name
      call run_testsuite(testsuites(is)%collect, error_unit, stat)
   end do
   if (stat > 0) then
      write (error_unit, '(i0, 1x, a)') stat, "test(s) failed!"
      error stop
   end if
end program tester
