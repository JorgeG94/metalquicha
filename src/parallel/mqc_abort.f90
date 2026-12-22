!! Ending a run on every rank without losing what was already printed
module mqc_abort
   !! Holds the one call to `abort_comm`. Everything else ends a run through
   !! `abort_run`.
   use, intrinsic :: iso_fortran_env, only: output_unit, error_unit
   use pic_types, only: int32
   use pic_mpi_lib, only: comm_t, abort_comm
   implicit none
   private

   public :: abort_run

contains

   subroutine abort_run(comm, errorcode)
      !! Flush standard output and standard error, then abort every rank of `comm`
      !!
      !! Does not return. Not collective: any one rank may call it, and only
      !! the calling rank's units are flushed.
      type(comm_t), intent(in) :: comm
      integer(int32), intent(in) :: errorcode
      !! Exit status handed to the launcher; non-zero

      ! MPI_ABORT ends the process without closing its units, and standard
      ! output is block-buffered whenever it is not a terminal, so an unflushed
      ! refusal is lost from exactly the runs that are logged to a file.
      flush (output_unit)
      flush (error_unit)
      call abort_comm(comm, errorcode)
   end subroutine abort_run

end module mqc_abort
