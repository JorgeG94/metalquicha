!! Fixed-radius neighbour search on a uniform grid.
module frg_spatial
   !! All pairs of points closer than a cutoff, in time linear in the number of
   !! points for a roughly uniform density.
   !!
   !! Nothing here knows about chemistry: the module is written to be lifted
   !! into pic unchanged.
   use pic_types, only: dp, default_int
   implicit none
   private

   public :: neighbour_pairs

   integer(default_int), parameter :: MAX_CELLS_PER_AXIS = 512
      !! Upper bound on the grid along one axis; cells grow past the cutoff to respect it

   integer(default_int), parameter :: CELLS_PER_POINT = 8
      !! Grid cells allowed per point before the cells are made larger
   integer(default_int), parameter :: MIN_CELLS = 4096
      !! Grid cells allowed whatever the number of points

contains

   subroutine neighbour_pairs(xyz, cutoff, pair_i, pair_j, distance)
      !! Every pair `i < j` with `|xyz(:, i) - xyz(:, j)| < cutoff`.
      !!
      !! Pairs come out sorted by `i` and then by `j`, so the result does not
      !! depend on how the points fall into cells.
      real(dp), intent(in) :: xyz(:, :)
         !! Point coordinates, shape `(3, n)`
      real(dp), intent(in) :: cutoff
         !! Pair distance limit, same unit as `xyz`
      integer(default_int), allocatable, intent(out) :: pair_i(:)
         !! Lower index of each pair
      integer(default_int), allocatable, intent(out) :: pair_j(:)
         !! Higher index of each pair
      real(dp), allocatable, intent(out) :: distance(:)
         !! Distance of each pair

      integer(default_int) :: n, i, j, k, pass, n_pairs, c, cx, cy, cz, dx, dy, dz
      integer(default_int) :: row_start, n_row
      integer(default_int) :: ncell(3), idx(3)
      integer(default_int), allocatable :: head(:, :, :), next(:), cell_of(:, :)
      integer(default_int), allocatable :: row_j(:)
      real(dp), allocatable :: row_d(:)
      real(dp) :: width, r2, cut2
      real(dp) :: lo(3), hi(3), d(3)

      n = int(size(xyz, 2), default_int)
      if (n < 2 .or. cutoff <= 0.0_dp) then
         allocate (pair_i(0), pair_j(0), distance(0))
         return
      end if

      lo = minval(xyz, dim=2)
      hi = maxval(xyz, dim=2)
      ! Cells no smaller than the cutoff, and no more of them than a few per
      ! point: a handful of points spread far apart must not buy a huge grid.
      width = max(cutoff, maxval(hi - lo)/real(MAX_CELLS_PER_AXIS - 1, dp))
      do
         do c = 1, 3
            ncell(c) = max(1_default_int, int((hi(c) - lo(c))/width, default_int) + 1_default_int)
         end do
         if (real(ncell(1), dp)*real(ncell(2), dp)*real(ncell(3), dp) <= real(CELLS_PER_POINT, dp)*real(n, dp) &
             + real(MIN_CELLS, dp)) exit
         width = 2.0_dp*width
      end do

      allocate (head(ncell(1), ncell(2), ncell(3)), next(n), cell_of(3, n))
      head = 0
      ! Filled from the last point down so each cell's list ascends.
      do i = n, 1, -1
         idx = min(ncell, int((xyz(:, i) - lo)/width, default_int) + 1_default_int)
         cell_of(:, i) = idx
         next(i) = head(idx(1), idx(2), idx(3))
         head(idx(1), idx(2), idx(3)) = i
      end do

      cut2 = cutoff*cutoff
      allocate (row_j(64), row_d(64))
      do pass = 1, 2
         n_pairs = 0
         do i = 1, n
            row_start = n_pairs
            n_row = 0
            do dz = -1, 1
               cz = cell_of(3, i) + dz
               if (cz < 1 .or. cz > ncell(3)) cycle
               do dy = -1, 1
                  cy = cell_of(2, i) + dy
                  if (cy < 1 .or. cy > ncell(2)) cycle
                  do dx = -1, 1
                     cx = cell_of(1, i) + dx
                     if (cx < 1 .or. cx > ncell(1)) cycle
                     j = head(cx, cy, cz)
                     do while (j /= 0)
                        if (j > i) then
                           d = xyz(:, j) - xyz(:, i)
                           r2 = dot_product(d, d)
                           if (r2 < cut2) then
                              n_row = n_row + 1
                              if (pass == 2) then
                                 if (n_row > size(row_j)) call grow(row_j, row_d)
                                 row_j(n_row) = j
                                 row_d(n_row) = sqrt(r2)
                              end if
                           end if
                        end if
                        j = next(j)
                     end do
                  end do
               end do
            end do
            n_pairs = n_pairs + n_row
            if (pass == 2 .and. n_row > 0) then
               call insertion_sort(row_j(1:n_row), row_d(1:n_row))
               do k = 1, n_row
                  pair_i(row_start + k) = i
                  pair_j(row_start + k) = row_j(k)
                  distance(row_start + k) = row_d(k)
               end do
            end if
         end do
         if (pass == 1) allocate (pair_i(n_pairs), pair_j(n_pairs), distance(n_pairs))
      end do
   end subroutine neighbour_pairs

   pure subroutine grow(row_j, row_d)
      !! Double the capacity of one point's scratch neighbour list.
      integer(default_int), allocatable, intent(inout) :: row_j(:)
      real(dp), allocatable, intent(inout) :: row_d(:)

      integer(default_int), allocatable :: new_j(:)
      real(dp), allocatable :: new_d(:)

      allocate (new_j(2*size(row_j)), new_d(2*size(row_d)))
      new_j(1:size(row_j)) = row_j
      new_d(1:size(row_d)) = row_d
      call move_alloc(new_j, row_j)
      call move_alloc(new_d, row_d)
   end subroutine grow

   pure subroutine insertion_sort(keys, vals)
      !! Sort a short list ascending by key, carrying a value along.
      integer(default_int), intent(inout) :: keys(:)
      real(dp), intent(inout) :: vals(:)

      integer(default_int) :: a, b, key
      real(dp) :: val

      do a = 2, int(size(keys), default_int)
         key = keys(a)
         val = vals(a)
         b = a - 1
         do while (b >= 1)
            if (keys(b) <= key) exit
            keys(b + 1) = keys(b)
            vals(b + 1) = vals(b)
            b = b - 1
         end do
         keys(b + 1) = key
         vals(b + 1) = val
      end do
   end subroutine insertion_sort

end module frg_spatial
