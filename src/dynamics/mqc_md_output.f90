!! The files a dynamics run leaves behind
module mqc_md_output
   !! `output_<name>_trajectory.xyz`, written as the run goes, and
   !! `output_<name>_dynamics.json`, written at the end.
   use pic_types, only: dp
   use pic_io, only: to_char
   use json_module, only: json_core, json_value
   use mqc_elements, only: element_number_to_symbol
   use mqc_error, only: error_t, ERROR_IO
   use mqc_md_integrator, only: md_state_t, md_kinetic_energy, md_temperature, &
                                md_conserved_energy
   use mqc_physical_constants, only: BOHR_TO_ANGSTROM, AU_TIME_S
   implicit none
   private

   public :: md_summary_t
   public :: open_md_trajectory, write_md_frame
   public :: write_md_json
   public :: md_output_path
   public :: AU_TIME_TO_FS

   real(dp), parameter :: AU_TIME_TO_FS = AU_TIME_S*1.0e15_dp
      !! Atomic units of time to femtoseconds

   type :: md_summary_t
      !! What the steps this process took amounted to
      !!
      !! A restarted trajectory starts these afresh: they cover the steps after
      !! `first_step` and not the whole of it. `conserved_start` is the
      !! exception, and is the energy step 0 had.
      integer :: first_step = 0
      real(dp) :: timestep_fs = 0.0_dp
      character(len=:), allocatable :: thermostat
      real(dp) :: conserved_start = 0.0_dp         !! Hartree
      real(dp) :: largest_deviation = 0.0_dp
         !! Largest distance of the conserved energy from `conserved_start`, Hartree
      integer :: n_sampled = 0                     !! Steps in the two sums below
      real(dp) :: temperature_sum = 0.0_dp         !! Kelvin
      real(dp) :: temperature_square_sum = 0.0_dp  !! Kelvin squared
   contains
      procedure :: sample => summary_sample
      procedure :: mean_temperature => summary_mean_temperature
      procedure :: temperature_deviation => summary_temperature_deviation
   end type md_summary_t

contains

   function md_output_path(suffix) result(path)
      !! Beside the output document: its name with `suffix` for its extension
      use mqc_io_helpers, only: get_output_json_filename
      character(len=*), intent(in) :: suffix
      character(len=:), allocatable :: path

      character(len=:), allocatable :: json_name
      integer :: dot

      json_name = trim(get_output_json_filename())
      dot = index(json_name, ".", back=.true.)
      if (dot > 1) then
         path = json_name(1:dot - 1)//suffix
      else
         path = json_name//suffix
      end if
   end function md_output_path

   subroutine summary_sample(this, state)
      !! Count one step
      class(md_summary_t), intent(inout) :: this
      type(md_state_t), intent(in) :: state

      real(dp) :: temperature

      temperature = md_temperature(state)
      this%n_sampled = this%n_sampled + 1
      this%temperature_sum = this%temperature_sum + temperature
      this%temperature_square_sum = this%temperature_square_sum + temperature**2
      this%largest_deviation = max(this%largest_deviation, &
                                   abs(md_conserved_energy(state) - this%conserved_start))
   end subroutine summary_sample

   pure function summary_mean_temperature(this) result(mean)
      class(md_summary_t), intent(in) :: this
      real(dp) :: mean

      mean = 0.0_dp
      if (this%n_sampled > 0) mean = this%temperature_sum/real(this%n_sampled, dp)
   end function summary_mean_temperature

   pure function summary_temperature_deviation(this) result(deviation)
      !! Standard deviation of the instantaneous temperature, Kelvin
      class(md_summary_t), intent(in) :: this
      real(dp) :: deviation

      deviation = 0.0_dp
      if (this%n_sampled > 0) then
         deviation = sqrt(max(0.0_dp, this%temperature_square_sum/real(this%n_sampled, dp) &
                              - this%mean_temperature()**2))
      end if
   end function summary_temperature_deviation

   subroutine open_md_trajectory(path, resumed_step, unit, error)
      !! Open the trajectory, ready for the frame after `resumed_step`
      !!
      !! A negative `resumed_step` starts a new file. Otherwise an existing one
      !! is continued, and frames past that step are dropped: a job killed
      !! between two restart files leaves some, and the run is about to write
      !! them again.
      character(len=*), intent(in) :: path
      integer, intent(in) :: resumed_step
      integer, intent(out) :: unit
      type(error_t), intent(inout) :: error

      character(len=512) :: line
      integer :: stat, n_atoms, step, i, mark
      logical :: exists

      inquire (file=path, exist=exists)
      if (resumed_step < 0 .or. .not. exists) then
         open (newunit=unit, file=path, status="replace", action="write", iostat=stat)
         if (stat /= 0) call error%set(ERROR_IO, "Could not write the trajectory to "//path)
         return
      end if

      open (newunit=unit, file=path, status="old", action="readwrite", iostat=stat)
      if (stat /= 0) then
         call error%set(ERROR_IO, "Could not continue the trajectory in "//path)
         return
      end if

      do
         read (unit, *, iostat=stat) n_atoms
         if (stat < 0) then
            ! The clean end. Reading it left the file past its end marker,
            ! where a write is not allowed.
            backspace (unit)
            return
         end if
         if (stat == 0) read (unit, "(a)", iostat=stat) line
         mark = 0
         if (stat == 0) mark = index(line, "step=")
         if (mark > 0) then
            read (line(mark + 5:), *, iostat=stat) step
         else
            stat = 1
         end if
         if (stat /= 0) exit

         if (step > resumed_step) then
            backspace (unit)
            backspace (unit)
            endfile (unit)
            backspace (unit)
            return
         end if

         do i = 1, n_atoms
            read (unit, "(a)", iostat=stat) line
            if (stat /= 0) exit
         end do
         if (stat /= 0) exit
      end do

      close (unit)
      call error%set(ERROR_IO, "The run is a restart and "//path//" is there to be "// &
                     "continued, but it is not a trajectory this program wrote in full. "// &
                     "Move it away to start a new one.")

   end subroutine open_md_trajectory

   subroutine write_md_frame(unit, state, element_numbers, error)
      !! One frame, on disk by the time this returns
      !!
      !! Extended xyz: the comment line is `key=value` pairs and names its
      !! columns, which is what lets other programs read the energies back.
      !! Coordinates in Angstrom, energies in Hartree.
      integer, intent(in) :: unit
      type(md_state_t), intent(in) :: state
      integer, intent(in) :: element_numbers(:)
      type(error_t), intent(inout) :: error

      character(len=512) :: comment
      integer :: i, stat

      write (comment, "(a,i0,a,f20.4,4(a,es22.14e3),a,f20.3)") &
         "Properties=species:S:1:pos:R:3 step=", state%step, &
         " time_fs=", state%time*AU_TIME_TO_FS, &
         " potential_hartree=", state%potential, &
         " kinetic_hartree=", md_kinetic_energy(state), &
         " conserved_hartree=", md_conserved_energy(state), &
         " thermostat_work_hartree=", state%thermostat_work, &
         " temperature_kelvin=", md_temperature(state)

      write (unit, "(i0)", iostat=stat) size(element_numbers)
      if (stat == 0) write (unit, "(a)", iostat=stat) without_blanks_after_equals(comment)
      do i = 1, size(element_numbers)
         if (stat /= 0) exit
         write (unit, "(a4,3f20.12)", iostat=stat) element_number_to_symbol(element_numbers(i)), &
            state%coordinates(:, i)*BOHR_TO_ANGSTROM
      end do
      if (stat == 0) flush (unit, iostat=stat)
      if (stat /= 0) then
         call error%set(ERROR_IO, "Could not write step "//to_char(state%step)// &
                        " to the trajectory. Is the disk full?")
      end if
   end subroutine write_md_frame

   pure function without_blanks_after_equals(text) result(packed)
      !! `key= value` as `key=value`: a fixed-width number pads on the left
      character(len=*), intent(in) :: text
      character(len=:), allocatable :: packed

      integer :: i

      packed = ""
      do i = 1, len_trim(text)
         if (text(i:i) == " " .and. len(packed) > 0) then
            if (packed(len(packed):) == "=") cycle
         end if
         packed = packed//text(i:i)
      end do
   end function without_blanks_after_equals

   subroutine write_md_json(path, summary, state, element_numbers, error)
      !! What the run did, for a reader that is not a person
      character(len=*), intent(in) :: path
      type(md_summary_t), intent(in) :: summary
      type(md_state_t), intent(in) :: state   !! As the run left it
      integer, intent(in) :: element_numbers(:)
      type(error_t), intent(inout) :: error

      type(json_core) :: json
      type(json_value), pointer :: root, main_obj, geom_obj, symbols_arr
      integer :: i, n_atoms
      logical :: status_ok

      n_atoms = size(element_numbers)

      call json%initialize()
      call json%create_object(root, "")
      call json%create_object(main_obj, "dynamics")
      call json%add(root, main_obj)

      call json%add(main_obj, "first_step", summary%first_step)
      call json%add(main_obj, "final_step", state%step)
      call json%add(main_obj, "timestep_fs", summary%timestep_fs)
      call json%add(main_obj, "final_time_fs", state%time*AU_TIME_TO_FS)
      call json%add(main_obj, "thermostat", summary%thermostat)
      call json%add(main_obj, "final_potential_energy", state%potential)
      call json%add(main_obj, "final_kinetic_energy", md_kinetic_energy(state))
      call json%add(main_obj, "final_temperature", md_temperature(state))
      call json%add(main_obj, "mean_temperature", summary%mean_temperature())
      call json%add(main_obj, "temperature_standard_deviation", summary%temperature_deviation())
      call json%add(main_obj, "initial_conserved_energy", summary%conserved_start)
      call json%add(main_obj, "final_conserved_energy", md_conserved_energy(state))
      call json%add(main_obj, "largest_conserved_deviation", summary%largest_deviation)

      call json%create_object(geom_obj, "final_geometry")
      call json%add(main_obj, geom_obj)
      call json%add(geom_obj, "units", "angstrom")
      call json%add(geom_obj, "n_atoms", n_atoms)
      ! One at a time: a character array constructor pads every element to the
      ! longest, and "H " is not "H" to a reader comparing them.
      call json%create_array(symbols_arr, "symbols")
      call json%add(geom_obj, symbols_arr)
      do i = 1, n_atoms
         call json%add(symbols_arr, "", trim(element_number_to_symbol(element_numbers(i))))
      end do
      call json%add(geom_obj, "coordinates", &
                    reshape(state%coordinates, [3*n_atoms])*BOHR_TO_ANGSTROM)

      call json%print(root, path)
      status_ok = .not. json%failed()
      call json%destroy(root)

      if (.not. status_ok) then
         call error%set(ERROR_IO, "Could not write the dynamics record to "//path)
      end if
   end subroutine write_md_json

end module mqc_md_output
