!! Which copy of each monomer a many-body expansion puts beside another
module mqc_periodic_images
   !! In a periodic system every term of the expansion is still a small cluster:
   !! its monomers are the copies nearest to each other. The choice is made for
   !! pairs, and is good for a larger term only when the pairs agree.
   use pic_types, only: dp, int64
   use pic_io, only: to_char
   use mqc_error, only: error_t, ERROR_VALIDATION
   use mqc_physical_fragment, only: system_geometry_t, get_monomer_atom_list, &
                                    nearest_monomer_image, to_bohr
   implicit none
   private

   public :: freeze_images
   public :: check_periodic_terms
   public :: check_whole_monomers
   public :: check_single_copies

   real(dp), parameter :: BOND_REACH = 2.5_dp
      !! Angstrom. Atoms of one monomer closer than this through the boundary
      !! are taken for a molecule the boundary splits.
   real(dp), parameter :: WIDTH_TOLERANCE = 1.0e-8_dp
      !! Bohr, so that rounding does not decide about a cutoff of exactly half
      !! the width

contains

   subroutine freeze_images(sys_geom)
      !! Settle every pair's image now, for as long as the table is kept
      !!
      !! Without it a pair is given its nearest image at each geometry, and the
      !! energy jumps when another copy becomes the nearer one.
      type(system_geometry_t), intent(inout) :: sys_geom

      integer :: a, b
      real(dp) :: distance

      if (allocated(sys_geom%monomer_images)) deallocate (sys_geom%monomer_images)
      if (.not. sys_geom%cell%active) return
      allocate (sys_geom%monomer_images(3, sys_geom%n_monomers, sys_geom%n_monomers), source=0)
      do b = 2, sys_geom%n_monomers
         do a = 1, b - 1
            call nearest_monomer_image(sys_geom, a, b, sys_geom%monomer_images(:, b, a), distance)
            sys_geom%monomer_images(:, a, b) = -sys_geom%monomer_images(:, b, a)
         end do
      end do
   end subroutine freeze_images

   subroutine check_periodic_terms(polymers, n_terms, sys_geom, pair_cutoff, error)
      !! Refuse a cell too small for the cutoff, or a term with no one shape
      !!
      !! Three things go wrong as a cell shrinks. A molecule split by the
      !! boundary is not a molecule. A monomer within the cutoff of two copies of
      !! another, or of its own copy, has interactions the expansion holds no term
      !! for. And three monomers can each be nearest to the next right round the
      !! cell, so that no cluster has all three pairs in it.
      integer, intent(in) :: polymers(:, :)        !! 1-based monomers, zero-padded
      integer(int64), intent(in) :: n_terms
      type(system_geometry_t), intent(in) :: sys_geom
      real(dp), intent(in) :: pair_cutoff          !! Angstrom
      type(error_t), intent(inout) :: error

      integer, allocatable :: images(:, :, :)
      real(dp) :: distance
      integer(int64) :: t
      integer :: a, b, n, i, j

      if (.not. sys_geom%cell%active) return

      call check_single_copies(sys_geom, pair_cutoff, error)
      if (error%has_error()) return

      if (size(polymers, 2) < 3) return
      allocate (images(3, sys_geom%n_monomers, sys_geom%n_monomers), source=0)
      do b = 2, sys_geom%n_monomers
         do a = 1, b - 1
            call nearest_monomer_image(sys_geom, a, b, images(:, b, a), distance)
            images(:, a, b) = -images(:, b, a)
         end do
      end do
      do t = 1_int64, n_terms
         n = count(polymers(t, :) /= 0)
         do i = 2, n - 1
            do j = i + 1, n
               associate (first => polymers(t, 1), p => polymers(t, i), q => polymers(t, j))
                  if (any(images(:, p, first) + images(:, q, p) /= images(:, q, first))) then
                     call error%set(ERROR_VALIDATION, "fragments "//to_char(first - 1)//", "// &
                                    to_char(p - 1)//" and "//to_char(q - 1)//" (0-based) are "// &
                                    "neighbours only right round the cell, so no cluster holds "// &
                                    "all three pairs. Use a larger cell or a shorter cutoff.")
                     return
                  end if
               end associate
            end do
         end do
      end do
   end subroutine check_periodic_terms

   subroutine check_single_copies(sys_geom, pair_cutoff, error)
      !! Refuse a cell in which a monomer reaches two copies of another
      !!
      !! A cutoff of at most half the width is not enough for that: a monomer has
      !! a size, and its ends can reach different copies.
      type(system_geometry_t), intent(in) :: sys_geom
      real(dp), intent(in) :: pair_cutoff   !! Angstrom
      type(error_t), intent(inout) :: error

      integer :: a, b

      if (.not. sys_geom%cell%active) return
      if (to_bohr(pair_cutoff) > 0.5_dp*sys_geom%cell%smallest_width() + WIDTH_TOLERANCE) then
         call error%set(ERROR_VALIDATION, "the dimer cutoff is more than half the width of "// &
                        "the cell, so a fragment would interact with two copies of another. "// &
                        "Use a larger cell or a shorter cutoff.")
         return
      end if
      do a = 1, sys_geom%n_monomers
         do b = a, sys_geom%n_monomers
            call check_pair(sys_geom, a, b, to_bohr(pair_cutoff), error)
            if (error%has_error()) return
         end do
      end do
   end subroutine check_single_copies

   subroutine check_whole_monomers(sys_geom, error)
      !! Refuse a molecule split by the boundary, where no cutoff finds it
      !!
      !! For an expansion of single monomers. `check_periodic_terms` does the same
      !! and more, but needs a dimer cutoff.
      type(system_geometry_t), intent(in) :: sys_geom
      type(error_t), intent(inout) :: error

      integer :: a

      if (.not. sys_geom%cell%active) return
      do a = 1, sys_geom%n_monomers
         call check_pair(sys_geom, a, a, to_bohr(BOND_REACH), error)
         if (error%has_error()) return
      end do
   end subroutine check_whole_monomers

   subroutine check_pair(sys_geom, a, b, cutoff, error)
      !! One copy of `b` at most within the cutoff of `a`
      type(system_geometry_t), intent(in) :: sys_geom
      integer, intent(in) :: a, b
      real(dp), intent(in) :: cutoff   !! Bohr
      type(error_t), intent(inout) :: error

      integer, allocatable :: atoms_a(:), atoms_b(:)
      integer :: n_a, n_b, i, j
      integer :: image(3), seen(3)
      real(dp) :: separation(3)
      logical :: found

      call get_monomer_atom_list(sys_geom, a, atoms_a, n_a)
      call get_monomer_atom_list(sys_geom, b, atoms_b, n_b)
      seen = 0
      found = a == b
      do i = 1, n_a
         do j = 1, n_b
            separation = sys_geom%coordinates(:, atoms_b(j) + 1) &
                         - sys_geom%coordinates(:, atoms_a(i) + 1)
            image = sys_geom%cell%nearest_image(separation)
            if (norm2(separation + sys_geom%cell%shift(image)) > cutoff) cycle
            if (found .and. any(image /= seen)) then
               if (a == b) then
                  call error%set(ERROR_VALIDATION, "fragment "//to_char(a - 1)//" (0-based) is "// &
                                 "split by the cell boundary, or too near its own periodic "// &
                                 "copy. Give every molecule whole, and use a larger cell or a "// &
                                 "shorter cutoff.")
               else
                  call error%set(ERROR_VALIDATION, "fragments "//to_char(a - 1)//" and "// &
                                 to_char(b - 1)//" (0-based) are within the dimer cutoff of each "// &
                                 "other in two places. Use a larger cell or a shorter cutoff.")
               end if
               return
            end if
            seen = image
            found = .true.
         end do
      end do
   end subroutine check_pair

end module mqc_periodic_images
