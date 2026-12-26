!! What a process may still allocate, with a control group's limit counted in
module test_mqc_memory
   !! The files are made here, in both versions of the kernel's interface: the
   !! machine the tests run on need not have a limit, or a control group at all.
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use pic_types, only: dp
   use mqc_memory, only: cgroup_memory_bytes, memory_budget, memory_budget_source, &
                         available_memory_bytes, set_memory_budget
   implicit none
   private

   public :: collect_mqc_memory_tests

   character(len=*), parameter :: ROOT = "test_memory_scratch"
   character(len=*), parameter :: NEWLINE = new_line("a")

contains

   subroutine collect_mqc_memory_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      testsuite = [ &
                  new_unittest("the_tightest_group_above_binds", test_second_version), &
                  new_unittest("the_first_interface_is_read_too", test_first_version), &
                  new_unittest("no_limit_is_no_figure", test_unlimited), &
                  new_unittest("the_source_is_named", test_source) &
                  ]
   end subroutine collect_mqc_memory_tests

   subroutine put(path, text)
      !! A file under `ROOT`, with the directories it needs
      character(len=*), intent(in) :: path, text

      integer :: unit

      call execute_command_line("mkdir -p "//ROOT//"/"//path(:index(path, "/", back=.true.)))
      open (newunit=unit, file=ROOT//"/"//path, status="replace", action="write")
      write (unit, "(a)") text
      close (unit)
   end subroutine put

   subroutine clean()
      call execute_command_line("rm -rf "//ROOT)
   end subroutine clean

   function left() result(bytes)
      !! By the files that were made
      real(dp) :: bytes

      bytes = cgroup_memory_bytes(ROOT//"/membership", ROOT//"/fs")
   end function left

   subroutine test_second_version(error)
      !! A job held to 64 GB and a step in it to none: the job's limit is the
      !! step's too, less what is in use, and file cache is not
      type(error_type), allocatable, intent(out) :: error

      call clean()
      call put("fs/memory.stat", "anon 1")
      call put("membership", "0::/slurm/job_7/step_0")
      call put("fs/slurm/job_7/step_0/memory.max", "max")
      call put("fs/slurm/job_7/memory.max", "64000000000")
      call put("fs/slurm/job_7/memory.current", "5000000000")
      call put("fs/slurm/job_7/memory.stat", "anon 1000000000"//NEWLINE// &
               "inactive_file 4000000000"//NEWLINE//"active_file 7")
      call check(error, left(), 63.0e9_dp, thr=0.5_dp, more="the job's 64 GB less one in use")
      if (.not. allocated(error)) then
         ! A tighter one further down.
         call put("fs/slurm/job_7/step_0/memory.max", "8000000000")
         call check(error, left(), 8.0e9_dp, thr=0.5_dp, more="the step's own limit")
      end if
      if (.not. allocated(error)) then
         ! In use past the limit is next to nothing, and not "unknown".
         call put("fs/slurm/job_7/step_0/memory.current", "9000000000")
         call check(error, left(), 1.0_dp, thr=0.0_dp, more="a limit that is used up")
      end if
      if (.not. allocated(error)) then
         ! A container is told where it is on its host, and has its limit on top.
         call put("membership", "0::/kubepods/pod9")
         call put("fs/memory.max", "2000000000")
         call check(error, left(), 2.0e9_dp, thr=0.5_dp, more="the container's limit")
      end if
      call clean()
   end subroutine test_second_version

   subroutine test_first_version(error)
      !! One hierarchy to a controller, among them one for memory
      type(error_type), allocatable, intent(out) :: error

      call clean()
      call put("membership", "9:cpu,cpuacct:/elsewhere"//NEWLINE// &
               "4:hugetlb,memory:/slurm/uid_1/job_7"//NEWLINE//"0::/")
      call put("fs/elsewhere/memory.max", "1")
      call put("fs/memory/memory.limit_in_bytes", "9223372036854771712")
      call put("fs/memory/slurm/uid_1/job_7/memory.limit_in_bytes", "32000000000")
      call put("fs/memory/slurm/uid_1/job_7/memory.usage_in_bytes", "3000000000")
      call put("fs/memory/slurm/uid_1/job_7/memory.stat", "inactive_file 5"//NEWLINE// &
               "total_inactive_file 1000000000")
      call check(error, left(), 30.0e9_dp, thr=0.5_dp, more="32 GB less two in use")
      call clean()
   end subroutine test_first_version

   subroutine test_unlimited(error)
      !! No limit written in either way, and no files at all
      type(error_type), allocatable, intent(out) :: error

      call clean()
      call put("membership", "4:memory:/a"//NEWLINE//"0::/b")
      call put("fs/memory/a/memory.limit_in_bytes", "9223372036854771712")
      call put("fs/b/memory.max", "max")
      call check(error, left(), 0.0_dp, thr=0.0_dp, more="there is no limit")
      call clean()
      if (allocated(error)) return
      call check(error, left(), 0.0_dp, thr=0.0_dp, more="there is no control group")
   end subroutine test_unlimited

   subroutine test_source(error)
      !! The deck's figure by its key, and otherwise whichever of the two bound
      type(error_type), allocatable, intent(out) :: error

      real(dp) :: group

      call set_memory_budget(3.0_dp)
      call check(error, memory_budget_source(), "system.memory_gb")
      call set_memory_budget(-1.0_dp)
      if (allocated(error)) return
      group = cgroup_memory_bytes()
      if (group > 0.0_dp) then
         call check(error, available_memory_bytes() <= 1.05_dp*group, &
                    "the machine's figure was taken over a limit below it")
         if (allocated(error)) return
      end if
      if (available_memory_bytes() > 0.0_dp) then
         call check(error, index(memory_budget_source(), "what the ") == 1, &
                    "a figure was had and not said from where")
      else
         call check(error, memory_budget(7.0_dp, 0.5_dp), 7.0_dp, thr=0.0_dp)
      end if
   end subroutine test_source

end module test_mqc_memory

program tester
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite, new_testsuite, testsuite_type
   use test_mqc_memory, only: collect_mqc_memory_tests
   implicit none
   integer :: stat, is
   type(testsuite_type), allocatable :: testsuites(:)
   character(len=*), parameter :: fmt = '("#", *(1x, a))'

   stat = 0
   testsuites = [new_testsuite("mqc_memory", collect_mqc_memory_tests)]

   do is = 1, size(testsuites)
      write (error_unit, fmt) "Testing:", testsuites(is)%name
      call run_testsuite(testsuites(is)%collect, error_unit, stat)
   end do

   if (stat > 0) then
      write (error_unit, "(i0, 1x, a)") stat, "test(s) failed!"
      error stop
   end if
end program tester
