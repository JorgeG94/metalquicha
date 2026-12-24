!! Random numbers a dynamics run can stop in the middle of
module mqc_md_random
   !! L'Ecuyer's MRG32k3a, with its whole state in six integers.
   !!
   !! Not `random_number`: its state is the compiler's own, so a restart file
   !! would not survive a rebuild, and it is shared with everything else in the
   !! process, so a trajectory would depend on what else drew from it.
   !!
   !! P. L'Ecuyer, Oper. Res. 47, 159 (1999).
   use pic_types, only: dp, int64
   use mqc_physical_constants, only: PI
   implicit none
   private

   public :: md_random_t

   integer, parameter :: N_WORDS = 6
   integer(int64), parameter :: M1 = 4294967087_int64
   integer(int64), parameter :: M2 = 4294944443_int64
   integer(int64), parameter :: A12 = 1403580_int64
   integer(int64), parameter :: A13 = 810728_int64
   integer(int64), parameter :: A21 = 527612_int64
   integer(int64), parameter :: A23 = 1370589_int64

   type :: md_random_t
      !! One stream
      integer(int64) :: state(N_WORDS) = 12345_int64
         !! The two recurrences' last three values, oldest first: the first
         !! three modulo `M1`, the last three modulo `M2`. Copying this out and
         !! back resumes the stream exactly.
   contains
      procedure :: seed => random_seed_stream
      procedure :: is_valid => random_is_valid
      procedure :: uniform => random_uniform
      procedure :: normal => random_normal
   end type md_random_t

contains

   subroutine random_seed_stream(this, seed)
      !! Start the stream an integer names. Any integer, zero included.
      class(md_random_t), intent(inout) :: this
      integer, intent(in) :: seed

      integer(int64) :: x
      integer :: i, burn
      real(dp) :: discard

      ! A small linear congruential generator spreads the seed over the six
      ! words. Each is kept at least one, since three zeros in either half
      ! would be a fixed point.
      x = modulo(int(seed, int64), 2147483647_int64) + 1_int64
      do i = 1, N_WORDS
         x = modulo(48271_int64*x + 11_int64, 2147483647_int64)
         this%state(i) = x + 1_int64
      end do

      ! Neighbouring seeds start neighbouring streams; a few draws separate them.
      do burn = 1, 32
         discard = this%uniform()
      end do

   end subroutine random_seed_stream

   pure function random_is_valid(this) result(valid)
      !! Whether the state is one the recurrences can be in
      class(md_random_t), intent(in) :: this
      logical :: valid

      valid = all(this%state >= 0_int64) .and. &
              all(this%state(1:3) < M1) .and. all(this%state(4:6) < M2) .and. &
              any(this%state(1:3) > 0_int64) .and. any(this%state(4:6) > 0_int64)
   end function random_is_valid

   function random_uniform(this) result(u)
      !! Uniform on (0, 1), neither end included
      class(md_random_t), intent(inout) :: this
      real(dp) :: u

      integer(int64) :: p1, p2, diff

      p1 = modulo(A12*this%state(2) - A13*this%state(1), M1)
      this%state(1:3) = [this%state(2), this%state(3), p1]
      p2 = modulo(A21*this%state(6) - A23*this%state(4), M2)
      this%state(4:6) = [this%state(5), this%state(6), p2]

      diff = p1 - p2
      if (diff <= 0_int64) diff = diff + M1
      u = real(diff, dp)/real(M1 + 1_int64, dp)

   end function random_uniform

   function random_normal(this) result(z)
      !! Normal, zero mean and unit variance
      !!
      !! Box-Muller, and the second value of the pair is thrown away: keeping
      !! it would be a seventh word of state.
      class(md_random_t), intent(inout) :: this
      real(dp) :: z

      real(dp) :: u1, u2

      u1 = this%uniform()
      u2 = this%uniform()
      z = sqrt(-2.0_dp*log(u1))*cos(2.0_dp*PI*u2)

   end function random_normal

end module mqc_md_random
