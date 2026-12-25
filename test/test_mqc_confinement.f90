!! What confining quasi-atomic orbitals to subspaces costs the atoms
module test_mqc_confinement
   !! The two counts the refusal of a partition rests on, against numbers small
   !! enough to work out by hand. What they say about molecules, and the refusal
   !! itself, is tested through the bridge in `test_mqc_ieda_formation`.
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use pic_types, only: dp
   use mqc_error, only: error_t
   use mqc_czt_confinement, only: neutral_probability, windows_allow_neutral
   implicit none
   private

   public :: collect_mqc_confinement_tests

   real(dp), parameter :: TOL = 1.0e-14_dp

contains

   subroutine collect_mqc_confinement_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      testsuite = [ &
                  new_unittest("a_shared_pair_is_neutral_half_the_time", shared_pair), &
                  new_unittest("probabilities_add_up_to_one", probabilities_add_up), &
                  new_unittest("windows_that_forbid_neutral_atoms", windows_by_hand) &
                  ]
   end subroutine collect_mqc_confinement_tests

   subroutine shared_pair(error)
      !! One orbital holding half of a bonding pair, and one holding `x` of it
      !!
      !! Each spin is there with chance `x`, so one electron is found with
      !! `2 x (1 - x)`: a half for hydrogen in H2, nothing for a closed or an
      !! empty orbital. Two bonds on one atom give the convolution of two.
      type(error_type), allocatable, intent(out) :: error

      type(error_t) :: err
      real(dp), parameter :: X(4) = [0.5_dp, 0.2_dp, 1.0_dp, 0.0_dp]
      real(dp) :: density(1, 1), two(2, 2), probability
      integer :: k

      do k = 1, size(X)
         density = 2.0_dp*X(k)
         call neutral_probability(density, 1, probability, err)
         call check(error, probability, 2.0_dp*X(k)*(1.0_dp - X(k)), thr=TOL)
         if (allocated(error)) return
      end do

      ! Two half-filled orbitals mixed by a rotation, which the count must not
      ! see: four chances of a half, two electrons in 6 of 16.
      two = reshape([1.0_dp, 0.0_dp, 0.0_dp, 1.0_dp], [2, 2])
      call neutral_probability(two, 2, probability, err)
      call check(error, probability, 0.375_dp, thr=TOL)
      if (allocated(error)) return
      ! Eigenvalues two and zero: a closed shell written in mixed orbitals.
      two = 1.0_dp
      call neutral_probability(two, 2, probability, err)
      call check(error, probability, 1.0_dp, thr=TOL)
      if (allocated(error)) return
      call neutral_probability(two, 5, probability, err)
      call check(error, probability, 0.0_dp, thr=TOL)
   end subroutine shared_pair

   subroutine probabilities_add_up(error)
      !! Every number of electrons an atom can hold, for a density of no symmetry
      type(error_type), allocatable, intent(out) :: error

      type(error_t) :: err
      real(dp) :: density(3, 3), probability, total, mean
      integer :: n

      density = reshape([1.7_dp, 0.2_dp, -0.1_dp, &
                         0.2_dp, 0.9_dp, 0.3_dp, &
                         -0.1_dp, 0.3_dp, 0.4_dp], [3, 3])
      total = 0.0_dp
      mean = 0.0_dp
      do n = 0, 6
         call neutral_probability(density, n, probability, err)
         total = total + probability
         mean = mean + real(n, dp)*probability
      end do
      call check(error, total, 1.0_dp, thr=1.0e-13_dp)
      if (allocated(error)) return
      call check(error, mean, 3.0_dp, thr=1.0e-13_dp, more="the mean is not the trace")
   end subroutine probabilities_add_up

   subroutine windows_by_hand(error)
      !! Which windows leave a neutral occupation at all
      type(error_type), allocatable, intent(out) :: error

      !! Water with oxygen's four orbitals in the first subspace and the
      !! hydrogens in the second. Neutral is six electrons and two.
      integer, parameter :: APART(3, 2) = reshape([4, 0, 0, 0, 1, 1], [3, 2])
      !! Water with two lone pairs apart
      integer, parameter :: PAIRS(3, 2) = reshape([2, 0, 0, 2, 1, 1], [3, 2])
      !! BeHF with all four of fluorine's orbitals taken for lone pairs
      integer, parameter :: TAKEN(3, 2) = reshape([0, 0, 4, 1, 1, 0], [3, 2])
      !! Two atoms over three subspaces, the middle one shared: neither
      !! outer subspace nor the middle one is short alone, the outer two are
      !! together.
      integer, parameter :: THREE(2, 3) = reshape([1, 0, 1, 1, 0, 1], [2, 3])

      call check(error,.not. windows_allow_neutral(APART, [6, 1, 1], [8, 0], [8, 0]), &
                 "oxygen closed has eight electrons")
      if (allocated(error)) return
      call check(error, windows_allow_neutral(APART, [6, 1, 1], [6, 0], [8, 2]), &
                 "two electrons may leave oxygen")
      if (allocated(error)) return
      call check(error, windows_allow_neutral(PAIRS, [6, 1, 1], [4, 4], [4, 4]), &
                 "water's lone pairs closed leave its atoms neutral")
      if (allocated(error)) return
      call check(error,.not. windows_allow_neutral(TAKEN, [2, 1, 7], [8, 2], [8, 2]), &
                 "fluorine with four closed pairs is an anion")
      if (allocated(error)) return
      call check(error,.not. windows_allow_neutral(THREE, [1, 1], [2, 0, 1], [2, 0, 1]), &
                 "three electrons asked of two")
      if (allocated(error)) return
      call check(error, windows_allow_neutral(THREE, [2, 2], [1, 1, 1], [1, 2, 1]), &
                 "the middle subspace takes what the outer ones leave")
   end subroutine windows_by_hand

end module test_mqc_confinement

program tester
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite, new_testsuite, testsuite_type
   use test_mqc_confinement, only: collect_mqc_confinement_tests
   implicit none
   integer :: stat, is
   type(testsuite_type), allocatable :: testsuites(:)
   character(len=*), parameter :: fmt = '("#", *(1x, a))'

   stat = 0
   testsuites = [new_testsuite("mqc_confinement", collect_mqc_confinement_tests)]

   do is = 1, size(testsuites)
      write (error_unit, fmt) "Testing:", testsuites(is)%name
      call run_testsuite(testsuites(is)%collect, error_unit, stat)
   end do

   if (stat > 0) then
      write (error_unit, "(i0, 1x, a)") stat, "test(s) failed!"
      error stop
   end if
end program tester
