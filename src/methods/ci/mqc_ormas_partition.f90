!! Whether a restricted wave function lies in more than one partition
module mqc_ormas_partition
   !! An occupation-restricted space is made of the orbitals each subspace
   !! spans, and a wave function in it can lie in the space of other subspaces
   !! as well. Hydrogen fluoride with at most one hole in its lone pairs is the
   !! plain case. The four sigma electrons in three orbitals are a pair of
   !! holes, a symmetric matrix `M`, and at most one hole in the lone pair `l`
   !! is `l.M l = 0`, which a whole cone of `l` meets.
   !!
   !! `partition_leak` says which rotations between two subspaces leave the wave
   !! function in the space to first order, and `carry_to_partition` expands it
   !! in another partition known to hold it.
   use, intrinsic :: iso_fortran_env, only: int64
   use pic_types, only: dp
   use pic_io, only: to_char
   use pic_lapack_interfaces, only: pic_getrf, pic_getrs
   use mqc_error, only: error_t, ERROR_VALIDATION
   use mqc_determinants, only: link_table_t
   use mqc_ci_transform, only: expand_restricted_ci
   use mqc_ormas_space, only: ormas_space_t, ormas_strings
   use mqc_ormas_ci, only: build_ormas_links, ormas_density_matrices
   use mqc_ormas_product, only: ormas_one_electron
   implicit none
   private

   public :: partition_leak
   public :: carry_to_partition

   real(dp), parameter :: NORM_LOST_MAX = 1.0e-10_dp
      !! Squared norm the new partition may fail to hold

contains

   subroutine partition_leak(space, ci, first, second, leak, error)
      !! What rotations between two subspaces take out of a restricted space
      !!
      !! `leak` is a quadratic form over the rotations `kappa_bl`, orbital `l`
      !! of subspace `first` towards orbital `b` of `second` and `b` towards
      !! `-l`: `kappa . leak kappa` is the squared norm, to second order, of the
      !! part of the rotated wave function outside the space. A null vector is a
      !! rotation that leaves it inside, to first order.
      type(ormas_space_t), intent(in) :: space
      real(dp), intent(in) :: ci(:)               !! (space%n_determinants)
      integer, intent(in) :: first, second        !! Two subspaces
      real(dp), allocatable, intent(out) :: leak(:, :)
         !! (n, n), `n` the orbitals of `first` times those of `second`, the
         !! ones of `second` running fastest
      type(error_t), intent(inout) :: error

      integer :: n

      if (error%has_error()) return
      n = space%n_orbitals(first)*space%n_orbitals(second)
      allocate (leak(n, n), source=0.0_dp)
      ! The two ways an electron can go end in different numbers of electrons
      ! per subspace, so their parts are orthogonal and add.
      call add_leak(space, ci, first, second, .false., leak, error)
      call add_leak(space, ci, second, first, .true., leak, error)
   end subroutine partition_leak

   subroutine add_leak(space, ci, from, to, swapped, leak, error)
      !! The part of `partition_leak` that moves an electron out of `from`
      type(ormas_space_t), intent(in) :: space
      real(dp), intent(in) :: ci(:)
      integer, intent(in) :: from, to
      logical, intent(in) :: swapped   !! `to` is `partition_leak`'s `first`
      real(dp), intent(inout) :: leak(:, :)
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: edge(:), dm1(:, :), dm2(:, :, :, :)
      real(dp) :: overlap
      integer :: p, q, a, b, row, column

      if (error%has_error()) return
      call at_the_edge(space, ci, from, to, edge)
      if (all(abs(edge) <= 0.0_dp)) return
      call ormas_density_matrices(space, edge, dm1, dm2, error)
      if (error%has_error()) return

      associate (o => space%first_orbital(from) - 1, t => space%first_orbital(to) - 1, &
                 n_from => space%n_orbitals(from), n_to => space%n_orbitals(to))
         do q = 1, n_from
            do b = 1, n_to
               column = merge(q + (b - 1)*n_from, b + (q - 1)*n_to, swapped)
               do p = 1, n_from
                  do a = 1, n_to
                     row = merge(p + (a - 1)*n_from, a + (p - 1)*n_to, swapped)
                     ! <E_ap c|E_bq c> = <c|E_pa E_bq|c>
                     overlap = dm2(o + p, t + a, t + b, o + q)
                     if (a == b) overlap = overlap + dm1(o + p, o + q)
                     leak(row, column) = leak(row, column) + overlap
                  end do
               end do
            end do
         end do
      end associate
   end subroutine add_leak

   subroutine at_the_edge(space, ci, from, to, edge)
      !! The determinants one electron moved from `from` to `to` takes outside
      type(ormas_space_t), intent(in) :: space
      real(dp), intent(in) :: ci(:)
      integer, intent(in) :: from, to
      real(dp), allocatable, intent(out) :: edge(:)

      integer(int64) :: start, width
      integer :: ga, gb, ia

      allocate (edge(size(ci)), source=0.0_dp)
      do ga = 1, space%n_alpha_classes
         do gb = 1, space%n_beta_classes
            if (.not. space%compatible(gb, ga)) cycle
            if (space%alpha_class(from, ga) + space%beta_class(from, gb) &
                > space%min_electrons(from) .and. &
                space%alpha_class(to, ga) + space%beta_class(to, gb) &
                < space%max_electrons(to)) cycle
            width = space%beta_class_size(gb)
            do ia = int(space%alpha_offset(ga)) + 1, int(space%alpha_offset(ga + 1))
               start = space%alpha_base(ia) + space%block_offset(gb, ga)
               edge(start + 1:start + width) = ci(start + 1:start + width)
            end do
         end do
      end do
   end subroutine at_the_edge

   subroutine carry_to_partition(space, rotation, ci, carried, error)
      !! Expand a restricted wave function in another partition that holds it
      !!
      !! For two subspaces, the first able to be full. The rotation is taken
      !! apart into three: electrons moved into the first subspace, a
      !! transformation inside each, electrons moved out of the first. The first
      !! only closes holes and the last only opens them, so what the space cuts
      !! off on the way never comes back, and the result is exact when the new
      !! partition holds the wave function. That it does is checked by the norm.
      type(ormas_space_t), intent(in) :: space   !! Counts and windows of both partitions
      real(dp), intent(in) :: rotation(:, :)
         !! (n_active, n_active) orthogonal, a new orbital in each column. Its
         !! block within the first subspace has to be well away from singular.
      real(dp), intent(in) :: ci(:)              !! (space%n_determinants)
      real(dp), allocatable, intent(out) :: carried(:)
      type(error_t), intent(inout) :: error

      type(link_table_t) :: alpha_table, beta_table
      integer(int64), allocatable :: alpha(:), beta(:)
      real(dp), allocatable :: filling(:, :), emptying(:, :), within(:, :), moved(:)
      real(dp), allocatable :: solved(:, :), factors(:, :)
      real(dp) :: before, after
      integer, allocatable :: pivots(:)
      integer :: n, n1, info

      if (error%has_error()) return
      n = space%n_active_orbitals
      if (space%n_subspaces /= 2 .or. size(rotation, 1) /= n .or. size(rotation, 2) /= n) then
         call error%set(ERROR_VALIDATION, "a wave function is carried from one "// &
                        "partition to another only between two subspaces of the same "// &
                        "orbitals.")
         return
      end if
      if (space%max_electrons(1) /= 2*space%n_orbitals(1)) then
         call error%set(ERROR_VALIDATION, "a wave function is carried to another "// &
                        "partition only where the first subspace may be full.")
         return
      end if
      n1 = space%n_orbitals(1)
      allocate (filling(n, n), emptying(n, n), within(n, n), source=0.0_dp)

      ! With U the rotation, lone block l and bond block b, coefficients go by
      !   U^T = [1, 0; Z, 1] [U_ll^T, 0; 0, U_bb^-1] [1, Y; 0, 1],
      ! Y = U_ll^-T U_bl^T and Z = U_lb^T U_ll^-T.
      factors = transpose(rotation(:n1, :n1))
      allocate (pivots(n1))
      call pic_getrf(factors, pivots, info)
      if (info == 0) then
         solved = transpose(rotation(n1 + 1:, :n1))
         call pic_getrs(factors, pivots, solved, info=info)
         filling(:n1, n1 + 1:) = solved
         factors = rotation(:n1, :n1)
         call pic_getrf(factors, pivots, info)
      end if
      if (info == 0) then
         solved = rotation(:n1, n1 + 1:)
         call pic_getrs(factors, pivots, solved, info=info)
         emptying(n1 + 1:, :n1) = transpose(solved)
      end if
      if (info == 0) then
         within(:n1, :n1) = rotation(:n1, :n1)
         ! Handed over as its transpose: U_bb^-T
         deallocate (pivots)
         allocate (pivots(n - n1))
         factors = transpose(rotation(n1 + 1:, n1 + 1:))
         call pic_getrf(factors, pivots, info)
      end if
      if (info == 0) then
         solved = identity(n - n1)
         call pic_getrs(factors, pivots, solved, info=info)
         within(n1 + 1:, n1 + 1:) = solved
      end if
      if (info /= 0) then
         call error%set(ERROR_VALIDATION, "two partitions share no orbital in one "// &
                        "direction, so a wave function is not carried between them in "// &
                        "one step.")
         return
      end if

      call ormas_strings(space, alpha, beta, error)
      call build_ormas_links(space, alpha, .true., alpha_table, error)
      call build_ormas_links(space, beta, .false., beta_table, error)
      if (error%has_error()) return
      moved = ci
      call exponentiate(filling, moved)
      call expand_restricted_ci(space, within, moved, carried, error)
      if (error%has_error()) return
      call exponentiate(emptying, carried)
      call alpha_table%destroy()
      call beta_table%destroy()

      before = sum(ci**2)
      after = sum(carried**2)
      if (abs(after - before) > NORM_LOST_MAX*before) then
         call error%set(ERROR_VALIDATION, "the partition the wave function was to be "// &
                        "carried to does not hold it: its norm changes by "// &
                        to_char(after - before)//".")
      end if

   contains

      subroutine exponentiate(generator, vector)
         !! `exp(sum_pq g_pq E_pq)` on a vector, for a `g` that moves electrons
         !! one way between the subspaces, so that the series ends
         real(dp), intent(in) :: generator(:, :)
         real(dp), intent(inout) :: vector(:)

         real(dp), allocatable :: term(:), next(:)
         integer :: k

         term = vector
         allocate (next(size(vector)))
         do k = 1, space%max_electrons(1) - space%min_electrons(1)
            call ormas_one_electron(space, alpha_table, beta_table, generator, term, next)
            term = next/real(k, dp)
            vector = vector + term
         end do
      end subroutine exponentiate

   end subroutine carry_to_partition

   pure function identity(n) result(unit)
      !! The unit matrix
      integer, intent(in) :: n
      real(dp) :: unit(n, n)

      integer :: i

      unit = 0.0_dp
      do i = 1, n
         unit(i, i) = 1.0_dp
      end do
   end function identity

end module mqc_ormas_partition
