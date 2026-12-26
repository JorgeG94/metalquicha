!! What a restricted CI is said to need, before it takes it
module test_mqc_ormas_memory
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use pic_types, only: dp
   use mqc_error, only: error_t
   use mqc_memory, only: set_memory_budget
   use mqc_ormas_space, only: ormas_space_t, build_ormas_space
   use mqc_ormas_product, only: ormas_workspace_bytes
   use mqc_ormas_memory, only: ormas_memory_t, plan_ormas_memory, coupled_room, &
                               keep_ormas_plan, drop_ormas_plan, plan_in_force, &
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
                  new_unittest("every_thread_has_a_buffer", test_threads), &
                  new_unittest("bytes_of_a_small_space_by_hand", test_by_hand), &
                  new_unittest("a_plan_holds_until_it_is_dropped", test_kept_plan) &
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

      ! A coupled step holds more: 44 vectors at the least, 1030 GB.
      call err%clear()
      call set_memory_budget(500.0_dp)
      call plan_ormas_memory(space, .true., plan, err)
      call check(error, index(err%get_message(), "optimise the orbitals") > 0, err%get_message())
      if (allocated(error)) return
      call check(error, coupled_room(space), LEAST_ROOM)
      if (allocated(error)) return
      call space%destroy()

      ! What the deck gives is a limit, and no more room is planned for it than
      ! for as much free memory: half, and twelve vectors where that is less.
      ! Three holes at 500 GB are the least, two holes at 200 GB fill 100.
      call err%clear()
      call lone_pairs_with_holes(3, space, error)
      if (allocated(error)) return
      call plan_ormas_memory(space, .true., plan, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call check(error, plan%room, LEAST_ROOM, "three holes were given more than half of 500 GB")
      if (allocated(error)) return
      call space%destroy()
      call lone_pairs_with_holes(2, space, error)
      if (allocated(error)) return
      call set_memory_budget(200.0_dp)
      call plan_ormas_memory(space, .true., plan, err)
      call check(error, plan%step <= 100.0e9_dp .and. &
                 plan%step + 2.0_dp*plan%vector > 100.0e9_dp, &
                 "a step of two holes should take half of 200 GB")
      if (allocated(error)) return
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

   subroutine ten_in_ten(space, error)
      !! Ten electrons in ten orbitals, one subspace: 252 strings of either
      !! spin, 63504 determinants
      type(ormas_space_t), intent(out) :: space
      type(error_type), allocatable, intent(out) :: error

      type(error_t) :: err

      call build_ormas_space([1], 10, 5, 5, [10], [10], space, err)
      call check(error,.not. err%has_error(), err%get_message())
   end subroutine ten_in_ten

   subroutine test_by_hand(error)
      !! Every byte of a space small enough to count
      !!
      !! A string of five electrons in ten orbitals has 5 x (5 + 1) = 30
      !! excitations, and all 252 beta strings are one run.
      !!
      !! - Tables: 44 bytes a row for 504 strings of 30 rows, 665280.
      !! - For each thread, the entries of a run: 36 x 252 x 30, 272160.
      !! - For each thread, `spill`: 252 reals and an integer for each of 252
      !!   alpha strings, 2020 x 252, 509040.
      !! - For each thread, three blocks of a run by 55 orbital pairs and one of
      !!   the pairs squared: 8 x (3 x 252 x 55 + 55 x 55), 356840.
      !!
      !! A vector is 8 x 63504 = 508032. A solve holds twice the subspace, five
      !! beside it and four of the optimiser's. A step holds twice its room and
      !! twenty: the state twice, a starting vector, the response's two, three
      !! residuals waiting and one in work, the suspected partner, four partners,
      !! and six to look for one with.
      type(error_type), allocatable, intent(out) :: error

      real(dp), parameter :: ONE_THREAD = 665280.0_dp + 272160.0_dp + 509040.0_dp + 356840.0_dp
      real(dp), parameter :: TWO_THREADS = 665280.0_dp &
                             + 2.0_dp*(272160.0_dp + 509040.0_dp + 356840.0_dp)
      real(dp), parameter :: VECTOR = 508032.0_dp
      type(ormas_space_t) :: space
      type(ormas_memory_t) :: plan
      type(error_t) :: err
      integer :: threads

      call ten_in_ten(space, error)
      if (allocated(error)) return
      threads = omp_get_max_threads()
      call omp_set_num_threads(2)
      call check(error, ormas_workspace_bytes(space), TWO_THREADS, thr=0.5_dp, &
                 more="the workspace of two threads")
      call omp_set_num_threads(1)
      if (.not. allocated(error)) then
         call check(error, ormas_workspace_bytes(space), ONE_THREAD, thr=0.5_dp, &
                    more="the workspace of one thread")
      end if

      ! Half of what there is for sixty vectors and the twenty beside them: a room
      ! of thirty.
      if (.not. allocated(error)) then
         call budget_of(2.0_dp*(ONE_THREAD + 80.0_dp*VECTOR + 8.0_dp))
         call plan_ormas_memory(space, .true., plan, err)
         call check(error,.not. err%has_error(), err%get_message())
      end if
      if (.not. allocated(error)) call check(error, plan%room, 30, "the room of a step")
      if (.not. allocated(error)) then
         call check(error, plan%subspace, SUBSPACE_FULL, "the subspace fits")
      end if
      if (.not. allocated(error)) then
         call check(error, plan%solve, ONE_THREAD + (2.0_dp*16.0_dp + 9.0_dp)*VECTOR, &
                    thr=0.5_dp, more="a solve within an optimisation")
      end if
      if (.not. allocated(error)) then
         call check(error, plan%step, ONE_THREAD + (2.0_dp*30.0_dp + 20.0_dp)*VECTOR, &
                    thr=0.5_dp, more="a coupled step")
      end if
      if (.not. allocated(error)) then
         call check(error, plan%peak(), plan%step, thr=0.0_dp, more="the larger of the two")
      end if

      ! A solve alone, and one of a caller that holds three vectors.
      if (.not. allocated(error)) then
         call plan_ormas_memory(space, .false., plan, err)
         call check(error, plan%peak(), ONE_THREAD + 37.0_dp*VECTOR, thr=0.5_dp, &
                    more="a solve alone")
      end if
      ! What it could do with is told apart from what it takes: a subspace of six
      ! and the five beside it.
      if (.not. allocated(error)) then
         call check(error, plan%least, ONE_THREAD + 17.0_dp*VECTOR, thr=0.5_dp, &
                    more="the least a solve can have")
      end if
      if (.not. allocated(error)) then
         call plan_ormas_memory(space, .false., plan, err, beside=3)
         call check(error, plan%peak(), ONE_THREAD + 40.0_dp*VECTOR, thr=0.5_dp, &
                    more="a solve beside three vectors")
      end if

      ! Lone pairs held to their atoms keep the state they are tried from, one
      ! vector, through the solves and the steps of the trial.
      if (.not. allocated(error)) then
         call budget_of(2.0_dp*(ONE_THREAD + 81.0_dp*VECTOR + 8.0_dp))
         call plan_ormas_memory(space, .true., plan, err, beside=1)
         call check(error, plan%room, 30, "the room of a step beside a vector")
      end if
      if (.not. allocated(error)) then
         call check(error, plan%solve, ONE_THREAD + 42.0_dp*VECTOR, thr=0.5_dp, &
                    more="a solve within an optimisation, beside a vector")
      end if
      if (.not. allocated(error)) then
         call check(error, plan%step, ONE_THREAD + 81.0_dp*VECTOR, thr=0.5_dp, &
                    more="a coupled step beside a vector")
      end if
      if (.not. allocated(error)) then
         call budget_of(ONE_THREAD + 45.0_dp*VECTOR - 8.0_dp)
         call plan_ormas_memory(space, .true., plan, err, beside=1)
         call check(error, err%has_error(), "a step beside a vector that does not fit was let begin")
         call err%clear()
      end if

      ! The least a coupled run is let begin with is a step's: 24 and 20.
      if (.not. allocated(error)) then
         call budget_of(ONE_THREAD + 44.0_dp*VECTOR + 8.0_dp)
         call plan_ormas_memory(space, .true., plan, err)
         call check(error,.not. err%has_error(), "44 vectors are enough: "//err%get_message())
      end if
      if (.not. allocated(error)) then
         call check(error, plan%least, ONE_THREAD + 44.0_dp*VECTOR, thr=0.5_dp, &
                    more="the least a coupled run can have")
      end if
      if (.not. allocated(error)) call check(error, plan%room, LEAST_ROOM, "the least room")
      if (.not. allocated(error)) then
         call budget_of(ONE_THREAD + 44.0_dp*VECTOR - 8.0_dp)
         call plan_ormas_memory(space, .true., plan, err)
         call check(error, err%has_error(), "a step that does not fit was let begin")
      end if
      call omp_set_num_threads(threads)
      call set_memory_budget(-1.0_dp)
   end subroutine test_by_hand

   subroutine budget_of(bytes)
      !! `system.memory_gb` for so many bytes
      real(dp), intent(in) :: bytes

      call set_memory_budget(bytes*1.0e-9_dp)
   end subroutine budget_of

   subroutine test_kept_plan(error)
      !! A plan in force is what a later solve gets, whatever is free by then
      type(error_type), allocatable, intent(out) :: error

      type(ormas_space_t) :: space, other
      type(ormas_memory_t) :: plan, later
      type(error_t) :: err
      logical :: found

      call ten_in_ten(space, error)
      if (allocated(error)) return
      call build_ormas_space([1], 10, 5, 4, [9], [9], other, err)
      call drop_ormas_plan()
      call plan_in_force(space, later, found)
      call check(error,.not. found, "there is no plan yet")
      if (allocated(error)) return

      call budget_of(2.0_dp*(ormas_workspace_bytes(space) + 50.0_dp*8.0_dp*63504.0_dp + 8.0_dp))
      call plan_ormas_memory(space, .true., plan, err)
      call keep_ormas_plan(plan)
      call budget_of(1.0e12_dp)
      call plan_in_force(space, later, found)
      call check(error, found .and. later%subspace == plan%subspace, "the plan was not kept")
      if (.not. allocated(error)) then
         call check(error, coupled_room(space), 15, "a step made its own room")
      end if
      if (.not. allocated(error)) then
         call plan_in_force(other, later, found)
         call check(error,.not. found, "another space was given the plan")
      end if
      call drop_ormas_plan()
      if (.not. allocated(error)) then
         call check(error, coupled_room(space) > 15, "a dropped plan is still in force")
      end if
      call set_memory_budget(-1.0_dp)
   end subroutine test_kept_plan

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
