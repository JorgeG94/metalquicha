!! Strongly contracted NEVPT2: its densities and its energy against PySCF
module test_mqc_czt_nevpt2
   !! Two kinds of check.
   !!
   !! The densities are tested by identities that hold for any wave function,
   !! so a wrong index order fails them whatever the molecule:
   !!
   !! - the number operator `sum_t E_tt = N` folds the three-particle density
   !!   onto the two-particle one, and the contracted four-particle ones onto
   !!   the three-particle one contracted with the same integrals;
   !! - the raw two-particle density, with `delta_qr D_ps` taken off, is the
   !!   normal-ordered one `mqc_rdm` already computes and the CASSCF gradient
   !!   is tested against.
   !!
   !! The integrals in that second identity need no symmetry, so they are a
   !! deliberately unsymmetric made-up tensor: a transposition the real
   !! integrals' eightfold symmetry would hide shows up as a failure.
   !!
   !! The energy is the end-to-end check: water CASCI(4,4)/6-31G, each of the
   !! eight classes and their sum against PySCF's `mrpt.NEVPT` fed this
   !! repository's 6-31G (`tools/cpu_validation/gen_cpu_validation.py`'s
   !! `bse_to_pyscf`), same geometry, RHF to 1e-12, CASCI to 1e-12. PySCF
   !! reports the CASCI energy -75.985099806024, the correlation
   !! -0.125628904762, and the classes
   !!
   !!     Sr    -0.00420668915633    Srsi  -0.03487741532570
   !!     Si    -0.00321292693968    Srs   -0.02539636498568
   !!     Sijrs -0.01764916820143    Sij   -0.00453597395478
   !!     Sijr  -0.01157599792412    Sir   -0.02417436827392
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use pic_types, only: dp
   use mqc_error, only: error_t
   use mqc_czt_integrals, only: czt_molecule_t, build_czt_molecule
   use mqc_czt_rhf, only: rhf_result_t, run_czt_rhf
   use mqc_czt_casci, only: run_czt_casci, casci_result_t
   use mqc_czt_nevpt2, only: nevpt2_result_t, run_czt_nevpt2, cas_reference_t
   use mqc_determinants, only: link_table_t, build_link_table
   use mqc_rdm, only: active_space_rdms
   use mqc_nevpt_densities, only: nevpt_density_matrices
   implicit none
   private

   public :: collect_mqc_czt_nevpt2_tests

   real(dp), parameter :: WATER(3, 3) = reshape( &
                          [0.0_dp, 0.0_dp, 0.0_dp, &
                           0.0_dp, -1.4308_dp, 1.1078_dp, &
                           0.0_dp, 1.4308_dp, 1.1078_dp], [3, 3])
      !! Bohr
   integer, parameter :: WATER_Z(3) = [8, 1, 1]
   character(len=2), parameter :: WATER_SYM(3) = ["O ", "H ", "H "]

   real(dp), parameter :: PYSCF_CASCI = -75.985099806024_dp
   real(dp), parameter :: PYSCF_CORRELATION = -0.125628904762_dp
   real(dp), parameter :: PYSCF_CLASSES(8) = [ &
                          -0.00420668915633_dp, -0.00321292693968_dp, &
                          -0.01764916820143_dp, -0.01157599792412_dp, &
                          -0.03487741532570_dp, -0.02539636498568_dp, &
                          -0.00453597395478_dp, -0.02417436827392_dp]
      !! In `NEVPT2_CLASS_NAMES` order

contains

   subroutine collect_mqc_czt_nevpt2_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      testsuite = [ &
                  new_unittest("density identities", test_density_identities), &
                  new_unittest("water CASCI(4,4) against PySCF", test_water_casci), &
                  new_unittest("a handed-over CAS state against PySCF", test_reference_state), &
                  new_unittest("a reference without a CI vector is refused", test_empty_reference) &
                  ]
   end subroutine collect_mqc_czt_nevpt2_tests

   subroutine water_casci(mol, scf, cas, err)
      !! The water CASCI(4,4)/6-31G both tests start from
      type(czt_molecule_t), intent(out) :: mol
      type(rhf_result_t), intent(out) :: scf
      type(casci_result_t), intent(out) :: cas
      type(error_t), intent(inout) :: err

      call build_czt_molecule(WATER_Z, WATER_SYM, WATER, "6-31g", mol, err)
      if (err%has_error()) return
      call run_czt_rhf(mol, 10, 300, 1.0e-12_dp, 1.0e-10_dp, .false., scf, err)
      if (err%has_error()) return
      call run_czt_casci(mol, scf%orbitals, 3, 4, 2, 2, cas, err, verbose=.false., &
                         tolerance=1.0e-12_dp)
   end subroutine water_casci

   subroutine test_density_identities(error)
      !! `sum_t E_tt = N` and the normal-ordered two-particle density
      type(error_type), allocatable, intent(out) :: error

      type(czt_molecule_t) :: mol
      type(rhf_result_t) :: scf
      type(casci_result_t) :: cas
      type(link_table_t) :: alpha, beta
      type(error_t) :: err
      real(dp), allocatable :: eri(:, :, :, :), dm1(:, :), dm2(:, :, :, :)
      real(dp), allocatable :: dm3(:, :, :, :, :, :), f3ca(:, :, :, :, :, :)
      real(dp), allocatable :: f3ac(:, :, :, :, :, :), d1(:, :), d2(:, :, :, :)
      real(dp) :: worst, folded, expected
      integer, parameter :: n = 4
      integer :: p, q, r, s, t, i, j, a, c, d, e, f
      real(dp), parameter :: n_electrons = 4.0_dp

      call water_casci(mol, scf, cas, err)
      call check(error,.not. err%has_error(), "the water CASCI should run")
      if (allocated(error)) return

      allocate (eri(n, n, n, n))
      do s = 1, n
         do r = 1, n
            do q = 1, n
               do p = 1, n
                  eri(p, q, r, s) = 1.0_dp/real(1 + p + 2*q + 3*r + 5*s, dp) &
                                    + 0.01_dp*real(p - s, dp)
               end do
            end do
         end do
      end do

      call build_link_table(n, 2, alpha, err)
      call build_link_table(n, 2, beta, err)
      call nevpt_density_matrices(cas%ci_vector, alpha, beta, eri, dm1, dm2, dm3, &
                                  f3ca, f3ac, err)
      call active_space_rdms(cas%ci_vector, alpha, beta, d1, d2, err)
      call check(error,.not. err%has_error(), "the densities should build")
      if (allocated(error)) return

      worst = maxval(abs(dm1 - d1))
      call check(error, worst < 1.0e-12_dp, &
                 "dm1 should be mqc_rdm's one-particle density")
      if (allocated(error)) return

      ! dm2(p,q,r,s) - delta_qr dm1(p,s) = <E_pq E_rs> - delta_qr <E_ps>
      worst = 0.0_dp
      do s = 1, n
         do r = 1, n
            do q = 1, n
               do p = 1, n
                  expected = d2(p, q, r, s)
                  if (q == r) expected = expected + dm1(p, s)
                  worst = max(worst, abs(dm2(p, q, r, s) - expected))
               end do
            end do
         end do
      end do
      call check(error, worst < 1.0e-12_dp, &
                 "the raw dm2 should be mqc_rdm's plus delta_qr dm1(p,s)")
      if (allocated(error)) return

      ! sum_t dm3(p,q,r,s,t,t) = N dm2(p,q,r,s)
      worst = 0.0_dp
      do s = 1, n
         do r = 1, n
            do q = 1, n
               do p = 1, n
                  folded = 0.0_dp
                  do t = 1, n
                     folded = folded + dm3(p, q, r, s, t, t)
                  end do
                  worst = max(worst, abs(folded - n_electrons*dm2(p, q, r, s)))
               end do
            end do
         end do
      end do
      call check(error, worst < 1.0e-11_dp, "sum_t dm3(:,:,:,:,t,t) should be N dm2")
      if (allocated(error)) return

      ! sum_k f3ca(i,j,k,k,a,c) = N sum_edf (ce|df) dm3(i,j,a,e,d,f)
      ! sum_k f3ac(i,j,k,k,a,c) = N sum_edf (df|ea) dm3(i,j,e,c,d,f)
      worst = 0.0_dp
      do c = 1, n
         do a = 1, n
            do j = 1, n
               do i = 1, n
                  folded = 0.0_dp
                  expected = 0.0_dp
                  do t = 1, n
                     folded = folded + f3ca(i, j, t, t, a, c)
                  end do
                  do f = 1, n
                     do d = 1, n
                        do e = 1, n
                           expected = expected + eri(c, e, d, f)*dm3(i, j, a, e, d, f)
                        end do
                     end do
                  end do
                  worst = max(worst, abs(folded - n_electrons*expected))

                  folded = 0.0_dp
                  expected = 0.0_dp
                  do t = 1, n
                     folded = folded + f3ac(i, j, t, t, a, c)
                  end do
                  do f = 1, n
                     do d = 1, n
                        do e = 1, n
                           expected = expected + eri(d, f, e, a)*dm3(i, j, e, c, d, f)
                        end do
                     end do
                  end do
                  worst = max(worst, abs(folded - n_electrons*expected))
               end do
            end do
         end do
      end do
      call check(error, worst < 1.0e-11_dp, &
                 "the contracted four-particle densities should fold onto dm3")

      call alpha%destroy()
      call beta%destroy()
      call mol%destroy()
   end subroutine test_density_identities

   subroutine test_water_casci(error)
      !! The correlation energy and every class, against PySCF
      type(error_type), allocatable, intent(out) :: error

      type(czt_molecule_t) :: mol
      type(rhf_result_t) :: scf
      type(casci_result_t) :: cas
      type(nevpt2_result_t) :: pt2
      type(error_t) :: err
      integer :: k

      call water_casci(mol, scf, cas, err)
      call check(error,.not. err%has_error(), "the water CASCI should run")
      if (allocated(error)) return

      call run_czt_nevpt2(mol, scf%orbitals, 3, 4, 2, 2, pt2, err, verbose=.false.)
      call check(error,.not. err%has_error(), "NEVPT2 should run")
      if (allocated(error)) return

      call check(error, abs(pt2%reference_energy - PYSCF_CASCI) < 1.0e-9_dp, &
                 "the canonical-orbital CASCI should be PySCF's")
      if (allocated(error)) return
      do k = 1, 8
         call check(error, abs(pt2%classes(k) - PYSCF_CLASSES(k)) < 1.0e-9_dp, &
                    "every class should be PySCF's")
         if (allocated(error)) return
      end do
      call check(error, abs(pt2%correlation - PYSCF_CORRELATION) < 1.0e-9_dp, &
                 "the NEVPT2 correlation energy should be PySCF's")

      call mol%destroy()
   end subroutine test_water_casci

   subroutine test_reference_state(error)
      !! The path the bridge takes: the converged CASCI is handed over, rotated
      !! into the canonical orbitals and never solved again. Its energy must come
      !! through unchanged, and every class must match both PySCF and the run
      !! that solves its own CASCI.
      type(error_type), allocatable, intent(out) :: error

      type(czt_molecule_t) :: mol
      type(rhf_result_t) :: scf
      type(casci_result_t) :: cas
      type(cas_reference_t) :: reference
      type(nevpt2_result_t) :: handed, solved
      type(error_t) :: err
      integer :: k

      call water_casci(mol, scf, cas, err)
      call check(error,.not. err%has_error(), "the water CASCI should run")
      if (allocated(error)) return

      reference%ci = cas%ci_vector
      reference%energy = cas%energy
      call run_czt_nevpt2(mol, scf%orbitals, 3, 4, 2, 2, handed, err, verbose=.false., &
                          reference=reference)
      call check(error,.not. err%has_error(), "NEVPT2 from a handed-over state should run")
      if (allocated(error)) return
      call run_czt_nevpt2(mol, scf%orbitals, 3, 4, 2, 2, solved, err, verbose=.false.)
      call check(error,.not. err%has_error(), "NEVPT2 solving its own CASCI should run")
      if (allocated(error)) return

      call check(error, handed%reference_energy == cas%energy, &
                 "the handed-over energy should be reported unchanged")
      if (allocated(error)) return
      do k = 1, 8
         call check(error, abs(handed%classes(k) - PYSCF_CLASSES(k)) < 1.0e-9_dp, &
                    "every class from the handed-over state should be PySCF's")
         if (allocated(error)) return
         call check(error, abs(handed%classes(k) - solved%classes(k)) < 1.0e-10_dp, &
                    "every class should not depend on who solved the CASCI")
         if (allocated(error)) return
      end do
      call check(error, abs(handed%correlation - PYSCF_CORRELATION) < 1.0e-9_dp, &
                 "the correlation from the handed-over state should be PySCF's")

      call reference%destroy()
      call mol%destroy()
   end subroutine test_reference_state

   subroutine test_empty_reference(error)
      !! A reference with no CI vector is an error, not a cue to solve the CASCI
      type(error_type), allocatable, intent(out) :: error

      type(czt_molecule_t) :: mol
      type(rhf_result_t) :: scf
      type(cas_reference_t) :: reference
      type(nevpt2_result_t) :: pt2
      type(error_t) :: err

      call build_czt_molecule(WATER_Z, WATER_SYM, WATER, "6-31g", mol, err)
      if (.not. err%has_error()) then
         call run_czt_rhf(mol, 10, 300, 1.0e-12_dp, 1.0e-10_dp, .false., scf, err)
      end if
      call check(error,.not. err%has_error(), "the water RHF should run")
      if (allocated(error)) return

      reference%energy = -75.0_dp
      call run_czt_nevpt2(mol, scf%orbitals, 3, 4, 2, 2, pt2, err, verbose=.false., &
                          reference=reference)
      call check(error, err%has_error(), "a reference without a CI vector should be refused")

      call mol%destroy()
   end subroutine test_empty_reference

end module test_mqc_czt_nevpt2

program tester
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite, new_testsuite, testsuite_type
   use test_mqc_czt_nevpt2, only: collect_mqc_czt_nevpt2_tests
   implicit none
   integer :: stat, is
   type(testsuite_type), allocatable :: testsuites(:)
   character(len=*), parameter :: fmt = '("#", *(1x, a))'

   stat = 0
   testsuites = [new_testsuite("mqc_czt_nevpt2", collect_mqc_czt_nevpt2_tests)]
   do is = 1, size(testsuites)
      write (error_unit, fmt) "Testing:", testsuites(is)%name
      call run_testsuite(testsuites(is)%collect, error_unit, stat)
   end do
   if (stat > 0) then
      write (error_unit, '(i0, 1x, a)') stat, "test(s) failed!"
      error stop
   end if
end program tester
