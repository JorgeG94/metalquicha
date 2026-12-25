!! What a restricted CI is said to need, before it takes it
module test_mqc_ormas_memory
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use pic_types, only: dp
   use mqc_error, only: error_t
   use mqc_memory, only: set_memory_budget
   use mqc_ormas_space, only: ormas_space_t, build_ormas_space
   use mqc_ormas_memory, only: ormas_memory_t, plan_ormas_memory, coupled_room, &
                               SUBSPACE_FULL, SUBSPACE_LEAST, LEAST_ROOM
   use omp_lib, only: omp_get_max_threads, omp_set_num_threads
   implicit none
   private

   public :: collect_mqc_ormas_memory_tests

contains

   subroutine collect_mqc_ormas_memory_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      testsuite = [ &
                  new_unittest("a_budget_decides_the_subspace", test_budget), &
                  new_unittest("what_does_not_fit_is_refused", test_refused), &
                  new_unittest("every_thread_has_a_buffer", test_threads) &
                  ]
   end subroutine collect_mqc_ormas_memory_tests

   subroutine lone_pairs_with_holes(holes, space, error)
      !! Twelve lone pairs beside twelve electrons in twelve orbitals, the
      !! valence space of tetrafluoroethylene
      integer, intent(in) :: holes
      type(ormas_space_t), intent(out) :: space
      type(error_type), allocatable, intent(out) :: error

      type(error_t) :: err

      call build_ormas_space([1, 13], 24, 18, 18, [24 - holes, 0], [24, 24], space, err)
      call check(error,.not. err%has_error(), err%get_message())
   end subroutine lone_pairs_with_holes

   subroutine test_budget(error)
      !! All sixteen vectors where they fit, and as many as do where they do not
      !!
      !! A solve holds the subspace twice and five vectors more. Four holes are
      !! 23.4 GB a vector: 37 of them pass 480 GB, and so do the 21 of eight in
      !! the subspace, and the 19 of seven do not.
      type(error_type), allocatable, intent(out) :: error

      type(ormas_space_t) :: space
      type(ormas_memory_t) :: plan
      type(error_t) :: err
      integer, parameter :: HOLES(3) = [2, 3, 4]
      real(dp), parameter :: VECTOR(3) = 8.0_dp*[169117344.0_dp, 879551904.0_dp, 2927242164.0_dp]
      integer :: k, threads

      threads = omp_get_max_threads()
      call omp_set_num_threads(4)
      do k = 1, 3
         call lone_pairs_with_holes(HOLES(k), space, error)
         if (allocated(error)) exit
         call set_memory_budget(480.0_dp)
         call plan_ormas_memory(space, .false., plan, err)
         call check(error,.not. err%has_error(), err%get_message())
         if (allocated(error)) exit
         call check(error, plan%vector, VECTOR(k), thr=1.0_dp)
         if (allocated(error)) exit
         call check(error, plan%subspace, merge(SUBSPACE_FULL, 7, k < 3))
         if (allocated(error)) exit
         call check(error, plan%peak(), plan%workspace + real(2*plan%subspace + 5, dp)*VECTOR(k), &
                    thr=1.0_dp)
         if (allocated(error)) exit
         call check(error, plan%workspace > 0.0_dp .and. plan%workspace < 5.0e9_dp, &
                    "the buffers of four threads are a few gigabytes at the most")
         if (allocated(error)) exit
         call space%destroy()
      end do
      call omp_set_num_threads(threads)
      call set_memory_budget(-1.0_dp)
   end subroutine test_budget

   subroutine test_refused(error)
      !! Too little for the fewest vectors is an error with the numbers in it
      type(error_type), allocatable, intent(out) :: error

      type(ormas_space_t) :: space
      type(ormas_memory_t) :: plan
      type(error_t) :: err

      call lone_pairs_with_holes(4, space, error)
      if (allocated(error)) return
      call set_memory_budget(300.0_dp)
      call plan_ormas_memory(space, .false., plan, err)
      call check(error, plan%subspace, SUBSPACE_LEAST)
      if (allocated(error)) return
      call check(error, index(err%get_message(), "2927242164 determinants") > 0 .and. &
                 index(err%get_message(), "300.00 GB") > 0 .and. &
                 index(err%get_message(), "system.memory_gb") > 0, err%get_message())
      if (allocated(error)) return

      ! A coupled step holds more: 35 vectors at the least, 820 GB.
      call err%clear()
      call set_memory_budget(500.0_dp)
      call plan_ormas_memory(space, .true., plan, err)
      call check(error, index(err%get_message(), "optimise the orbitals") > 0, err%get_message())
      if (allocated(error)) return
      call check(error, coupled_room(space), LEAST_ROOM)
      if (allocated(error)) return
      call space%destroy()

      ! What the deck gives is a step's to fill and not to pass.
      call err%clear()
      call lone_pairs_with_holes(3, space, error)
      if (allocated(error)) return
      call plan_ormas_memory(space, .true., plan, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call check(error, plan%peak() <= 500.0e9_dp .and. plan%step > 450.0e9_dp, &
                 "a step of three holes should fill 500 GB and no more")
      call space%destroy()
      call set_memory_budget(-1.0_dp)
   end subroutine test_refused

   subroutine test_threads(error)
      !! The part that grows with the threads grows in proportion to them
      type(error_type), allocatable, intent(out) :: error

      type(ormas_space_t) :: space
      type(ormas_memory_t) :: plan
      type(error_t) :: err
      real(dp) :: bytes(3)
      integer :: k, threads

      threads = omp_get_max_threads()
      call lone_pairs_with_holes(2, space, error)
      if (allocated(error)) return
      call set_memory_budget(480.0_dp)
      do k = 1, 3
         call omp_set_num_threads(2*k)
         call plan_ormas_memory(space, .false., plan, err)
         bytes(k) = plan%workspace
      end do
      call omp_set_num_threads(threads)
      call set_memory_budget(-1.0_dp)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call check(error, bytes(2) - bytes(1), bytes(3) - bytes(2), thr=1.0_dp)
      if (allocated(error)) return
      ! 256 strings at the most by every string of the other spin, twice.
      call check(error, bytes(2) - bytes(1) > 1.0e7_dp .and. bytes(2) - bytes(1) < 1.0e9_dp, &
                 "two threads' buffers")
      call space%destroy()
   end subroutine test_threads

end module test_mqc_ormas_memory

program tester
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite, new_testsuite, testsuite_type
   use test_mqc_ormas_memory, only: collect_mqc_ormas_memory_tests
   implicit none
   integer :: stat, is
   type(testsuite_type), allocatable :: testsuites(:)
   character(len=*), parameter :: fmt = '("#", *(1x, a))'

   stat = 0
   testsuites = [new_testsuite("mqc_ormas_memory", collect_mqc_ormas_memory_tests)]

   do is = 1, size(testsuites)
      write (error_unit, fmt) "Testing:", testsuites(is)%name
      call run_testsuite(testsuites(is)%collect, error_unit, stat)
   end do

   if (stat > 0) then
      write (error_unit, "(i0, 1x, a)") stat, "test(s) failed!"
      error stop
   end if
end program tester
