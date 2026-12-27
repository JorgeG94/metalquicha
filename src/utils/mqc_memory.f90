module mqc_memory
   !! What the machine has room for, asked of the kernel rather than assumed
   !!
   !! Every memory decision in the program used to be a constant sized for a
   !! laptop, and on a node with five hundred gigabytes those constants sent a
   !! 545-function MakeFP down a fourteen-hour column build when the transform
   !! it refused would have taken a hundred gigabytes and a minute. A budget
   !! read from the machine is right on both.
   use pic_types, only: dp, int64
   use mqc_program_limits, only: MAX_LINE_LENGTH
   implicit none
   private

   public :: available_memory_bytes
   public :: set_memory_budget
   public :: set_memory_sharers
   public :: memory_budget
   public :: memory_budget_source
   public :: cgroup_memory_bytes

   real(dp), parameter :: NO_LIMIT = 1.0e18_dp
      !! Bytes from which a control group's limit is none. The first version of
      !! the interface writes nearly two to the 63 for that and the second `max`.

   real(dp), save :: budget_override = -1.0_dp
      !! Bytes the deck said this run may plan on, `system.memory_gb`; negative
      !! is unset, and the machine decides.

   integer, save :: sharers = 1
      !! Processes of this run on this node. What the machine reports is free
      !! for all of them together, so each plans on its share.

contains

   subroutine set_memory_sharers(n_processes)
      !! Say how many processes of this run share this node's memory
      integer, intent(in) :: n_processes
      sharers = max(1, n_processes)
   end subroutine set_memory_sharers

   subroutine set_memory_budget(gigabytes)
      !! Fix the budget from the deck; a non-positive value hands it back to the machine
      real(dp), intent(in) :: gigabytes
      if (gigabytes > 0.0_dp) then
         budget_override = gigabytes*1.0e9_dp
      else
         budget_override = -1.0_dp
      end if
   end subroutine set_memory_budget

   function memory_budget(blind, share) result(budget)
      !! Bytes one memory decision may plan on
      !!
      !! The deck's figure when it gave one, otherwise `share` of what the
      !! machine reports available divided among the processes sharing the
      !! node (`set_memory_sharers`), otherwise `blind` -- the caller's own
      !! constant for a machine that reports nothing. The deck's figure is
      !! per process and taken whole: it is what the user has decided each
      !! rank may have, and sharing it again would second-guess that.
      real(dp), intent(in) :: blind
      real(dp), intent(in) :: share
      real(dp) :: budget

      real(dp) :: available

      if (budget_override > 0.0_dp) then
         budget = budget_override
         return
      end if
      available = available_memory_bytes()
      if (available > 0.0_dp) then
         budget = share*available/real(sharers, dp)
      else
         budget = blind
      end if
   end function memory_budget

   function memory_budget_source() result(source)
      !! Where `memory_budget` has its figure from, for a message
      character(len=:), allocatable :: source

      real(dp) :: machine, group

      if (budget_override > 0.0_dp) then
         source = "system.memory_gb"
         return
      end if
      machine = machine_memory_bytes()
      group = cgroup_memory_bytes()
      if (group > 0.0_dp .and. (group < machine .or. machine <= 0.0_dp)) then
         source = "what the control group (cgroup) of this job has left"
      else if (machine > 0.0_dp) then
         source = "what the machine has free"
      else
         source = "a default, since the machine does not say what it has free"
      end if
   end function memory_budget_source

   function available_memory_bytes() result(bytes)
      !! What this process may still allocate: the machine's free memory or what
      !! its control group has left, whichever is less. Zero is "unknown", and
      !! every caller has a blind default for it.
      real(dp) :: bytes

      real(dp) :: group

      bytes = machine_memory_bytes()
      group = cgroup_memory_bytes()
      if (group > 0.0_dp .and. (group < bytes .or. bytes <= 0.0_dp)) bytes = group
   end function available_memory_bytes

   function machine_memory_bytes() result(bytes)
      !! MemAvailable from /proc/meminfo, or zero where that does not exist
      !!
      !! MemAvailable rather than MemFree: free memory on a warm machine is
      !! almost nothing, because the kernel has spent it on page cache it will
      !! hand back on demand. Linux is the only platform that answers. Not
      !! `pure`: it reads the machine.
      real(dp) :: bytes
      integer :: unit, stat
      character(len=MAX_LINE_LENGTH) :: line
      real(dp) :: kb

      bytes = 0.0_dp
      open (newunit=unit, file="/proc/meminfo", status="old", action="read", iostat=stat)
      if (stat /= 0) return
      do
         read (unit, "(a)", iostat=stat) line
         if (stat /= 0) exit
         if (line(1:13) == "MemAvailable:") then
            read (line(14:), *, iostat=stat) kb
            if (stat == 0) bytes = kb*1024.0_dp
            exit
         end if
      end do
      close (unit)
   end function machine_memory_bytes

   function cgroup_memory_bytes(membership, root) result(bytes)
      !! What the control groups this process is in have left, or zero where no
      !! limit can be read
      !!
      !! Both versions of the interface are read. A limit binds everything below
      !! it, so every group from the process's own up to the root is asked. What
      !! a group has left is its limit less what it uses, file cache that the
      !! kernel would drop first not counted.
      ! A batch system that holds a job to its memory does it with one, and
      ! `MemAvailable` knows nothing of it.
      !
      ! A container is often told its path on the host, which is not there; its
      ! own limit is then at the root, which is the last place asked.
      character(len=*), intent(in), optional :: membership, root
         !! For the unit tests: a file and a directory in place of
         !! `/proc/self/cgroup` and `/sys/fs/cgroup`
      real(dp) :: bytes

      character(len=MAX_LINE_LENGTH) :: line
      character(len=:), allocatable :: list, top
      integer :: unit, stat, first, second

      list = "/proc/self/cgroup"
      if (present(membership)) list = membership
      top = "/sys/fs/cgroup"
      if (present(root)) top = root
      bytes = 0.0_dp
      open (newunit=unit, file=list, status="old", action="read", iostat=stat)
      if (stat /= 0) return
      do
         ! `number:controllers:/path`, with no controllers in the second version
         read (unit, "(a)", iostat=stat) line
         if (stat /= 0) exit
         first = index(line, ":")
         second = first + index(line(first + 1:), ":")
         if (first == 0 .or. second == first) cycle
         if (second == first + 1) then
            call ask_groups(top, trim(line(second + 1:)), "memory.max", "memory.current", &
                            "inactive_file ", bytes)
         else if (index(","//line(first + 1:second - 1)//",", ",memory,") > 0) then
            call ask_groups(top//"/memory", trim(line(second + 1:)), "memory.limit_in_bytes", &
                            "memory.usage_in_bytes", "total_inactive_file ", bytes)
         end if
      end do
      close (unit)
   end function cgroup_memory_bytes

   subroutine ask_groups(top, path, limit_file, usage_file, cache_key, bytes)
      !! The least that a control group and those above it have left
      character(len=*), intent(in) :: top, path        !! `path` starts with a slash
      character(len=*), intent(in) :: limit_file, usage_file
      character(len=*), intent(in) :: cache_key
         !! What `memory.stat` calls the file cache that goes first
      real(dp), intent(inout) :: bytes                 !! Lowered, or set if zero

      character(len=:), allocatable :: at
      real(dp) :: limit, used, cache, left

      at = path
      do
         if (len(at) > 0) then
            if (at(len(at):) == "/") at = at(:len(at) - 1)
         end if
         limit = number_in(top//at//"/"//limit_file, "")
         if (limit > 0.0_dp .and. limit < NO_LIMIT) then
            used = max(0.0_dp, number_in(top//at//"/"//usage_file, ""))
            cache = max(0.0_dp, number_in(top//at//"/memory.stat", cache_key))
            ! Used up is one byte left and not zero, which says "no limit".
            left = max(1.0_dp, limit - max(0.0_dp, used - cache))
            if (bytes <= 0.0_dp .or. left < bytes) bytes = left
         end if
         if (len(at) == 0) exit
         at = at(:index(at, "/", back=.true.) - 1)
      end do
   end subroutine ask_groups

   function number_in(path, key) result(number)
      !! The number after `key` in a file, on the line that starts with it;
      !! negative if there is none
      character(len=*), intent(in) :: path, key
      real(dp) :: number

      character(len=MAX_LINE_LENGTH) :: line
      integer(int64) :: whole
      integer :: unit, stat

      number = -1.0_dp
      open (newunit=unit, file=path, status="old", action="read", iostat=stat)
      if (stat /= 0) return
      do
         read (unit, "(a)", iostat=stat) line
         if (stat /= 0) exit
         if (line(:len(key)) /= key) cycle
         read (line(len(key) + 1:), *, iostat=stat) whole
         if (stat == 0) number = real(whole, dp)
         exit
      end do
      close (unit)
   end function number_in

end module mqc_memory
