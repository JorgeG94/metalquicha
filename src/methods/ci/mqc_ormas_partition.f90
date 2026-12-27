!! Whether a restricted wave function lies in more than one partition
module mqc_ormas_partition
   !! An occupation-restricted space is made of the orbitals each subspace
   !! spans, and a wave function in it can lie in the space of other subspaces
   !! as well.
   !!
   !! `partition_leak` says which rotations between two subspaces leave the wave
   !! function in the space to first order, `leaves_the_space` whether the
   !! windows took anything from it at all, and `carry_to_partition` expands it
   !! in another partition that holds it.
   ! Hydrogen fluoride with at most one hole in its lone pairs is the plain
   ! case. The four sigma electrons in three orbitals are a pair of holes, a
   ! symmetric matrix `M`, and at most one hole in the lone pair `l` is
   ! `l.M l = 0`, which a whole cone of `l` meets.
   use, intrinsic :: iso_fortran_env, only: int64
   use pic_types, only: dp
   use pic_io, only: to_char
   use mqc_error, only: error_t, ERROR_VALIDATION
   use mqc_ci, only: absorb_one_electron, sigma_vector
   use mqc_ci_transform, only: string_rotation_matrix, transform_ci_vector, &
                               scatter_restricted_ci, gather_restricted_ci
   use mqc_determinants, only: link_table_t, build_link_table
   use mqc_davidson, only: tall_fill
   use mqc_ormas_space, only: ormas_space_t
   use mqc_ormas_ci, only: ormas_density_matrices
   implicit none
   private

   public :: partition_leak
   public :: leaves_the_space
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

      allocate (edge(space%n_determinants))
      call tall_fill(0.0_dp, edge)
      do ga = 1, space%n_alpha_classes
         do gb = 1, space%n_beta_classes
            if (.not. space%compatible(gb, ga)) cycle
            if (space%alpha_class(from, ga) + space%beta_class(from, gb) &
                > space%min_electrons(from) .and. &
                space%alpha_class(to, ga) + space%beta_class(to, gb) &
                < space%max_electrons(to)) cycle
            width = space%beta_class_size(gb)
            !$omp parallel do default(shared) schedule(static) private(ia, start)
            do ia = int(space%alpha_offset(ga)) + 1, int(space%alpha_offset(ga + 1))
               start = space%alpha_base(ia) + space%block_offset(gb, ga)
               edge(start + 1:start + width) = ci(start + 1:start + width)
            end do
            !$omp end parallel do
         end do
      end do
   end subroutine at_the_edge

   subroutine leaves_the_space(space, ci, h1e, eri, outside, error)
      !! How far a restricted state is from one of the complete space
      !!
      !! The norm of what the complete space's Hamiltonian puts outside the
      !! restricted one. Zero for a state the windows took nothing from, which
      !! then belongs to the complete space and to no partition of it.
      type(ormas_space_t), intent(in) :: space
      real(dp), intent(in) :: ci(:)              !! (space%n_determinants), an eigenvector
      real(dp), intent(in) :: h1e(:, :)          !! (n_active, n_active)
      real(dp), intent(in) :: eri(:, :, :, :)    !! `(pq|rs)`, active
      real(dp), intent(out) :: outside           !! Hartree
      type(error_t), intent(inout) :: error

      type(link_table_t) :: alpha, beta
      real(dp), allocatable :: whole(:, :), image(:, :), folded(:, :), inside(:)

      outside = huge(1.0_dp)
      if (error%has_error()) return
      call scatter_restricted_ci(space, ci, whole, error)
      call absorb_one_electron(h1e, eri, space%n_alpha + space%n_beta, folded, error)
      call build_link_table(space%n_active_orbitals, space%n_alpha, alpha, error)
      call build_link_table(space%n_active_orbitals, space%n_beta, beta, error)
      if (error%has_error()) return
      allocate (image, mold=whole)
      call sigma_vector(folded, whole, alpha, beta, image, error)
      call gather_restricted_ci(space, image, inside, error)
      if (error%has_error()) return
      ! The part inside taken out before anything is squared: it is the energy.
      call scatter_restricted_ci(space, inside, whole, error)
      outside = norm2(image - whole)
      call alpha%destroy()
      call beta%destroy()
   end subroutine leaves_the_space

   subroutine carry_to_partition(space, rotation, ci, carried, error)
      !! Expand a restricted wave function in another partition that holds it
      !!
      !! By way of the complete space, which has to fit. That the partition
      !! holds the wave function is checked by the norm.
      type(ormas_space_t), intent(in) :: space   !! Counts and windows of both partitions
      real(dp), intent(in) :: rotation(:, :)
         !! (n_active, n_active) orthogonal, a new orbital in each column
      real(dp), intent(in) :: ci(:)              !! (space%n_determinants)
      real(dp), allocatable, intent(out) :: carried(:)
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: whole(:, :), turned(:, :), alpha(:, :), beta(:, :)
      real(dp) :: before, after

      if (error%has_error()) return
      call scatter_restricted_ci(space, ci, whole, error)
      call string_rotation_matrix(rotation, space%n_alpha, alpha, error)
      call string_rotation_matrix(rotation, space%n_beta, beta, error)
      call transform_ci_vector(alpha, beta, whole, turned, error)
      call gather_restricted_ci(space, turned, carried, error)
      if (error%has_error()) return
      before = sum(ci**2)
      after = sum(carried**2)
      if (abs(after - before) > NORM_LOST_MAX*before) then
         call error%set(ERROR_VALIDATION, "the partition the wave function was to be "// &
                        "carried to does not hold it: its norm changes by "// &
                        to_char(after - before)//".")
      end if
   end subroutine carry_to_partition

end module mqc_ormas_partition
