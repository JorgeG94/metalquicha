!! Disjoint-set forest (union-find).
module frg_disjoint_set
   !! Merge sets and ask which set an element is in, in near-constant time.
   !!
   !! Nothing here knows about chemistry: the module is written to be lifted
   !! into pic unchanged.
   use pic_types, only: default_int
   implicit none
   private

   public :: disjoint_set_t

   type :: disjoint_set_t
      !! A partition of `1:n` into sets, each named by its smallest element.
      integer(default_int), allocatable, private :: parent(:)
         !! Parent of each element; a root is its own parent
   contains
      procedure :: init => dset_init
      procedure :: find => dset_find
      procedure :: merge => dset_merge
      procedure :: labels => dset_labels
   end type disjoint_set_t

contains

   pure subroutine dset_init(self, n)
      !! Start with `n` singleton sets.
      class(disjoint_set_t), intent(inout) :: self
      integer(default_int), intent(in) :: n
      integer(default_int) :: i

      if (allocated(self%parent)) deallocate (self%parent)
      allocate (self%parent(n))
      do i = 1, n
         self%parent(i) = i
      end do
   end subroutine dset_init

   function dset_find(self, i) result(root)
      !! The smallest element of the set holding `i`.
      class(disjoint_set_t), intent(inout) :: self
      integer(default_int), intent(in) :: i
      integer(default_int) :: root
      integer(default_int) :: k, up

      root = i
      do while (self%parent(root) /= root)
         root = self%parent(root)
      end do
      k = i
      do while (self%parent(k) /= root)
         up = self%parent(k)
         self%parent(k) = root
         k = up
      end do
   end function dset_find

   subroutine dset_merge(self, i, j)
      !! Join the sets holding `i` and `j`.
      class(disjoint_set_t), intent(inout) :: self
      integer(default_int), intent(in) :: i, j
      integer(default_int) :: ri, rj

      ri = self%find(i)
      rj = self%find(j)
      if (ri == rj) return
      ! The smaller root wins, which is what makes a set's name its smallest
      ! element and the labelling independent of the order of the merges.
      self%parent(max(ri, rj)) = min(ri, rj)
   end subroutine dset_merge

   subroutine dset_labels(self, label, n_sets)
      !! Dense labels `1:n_sets`, numbered by each set's smallest element.
      class(disjoint_set_t), intent(inout) :: self
      integer(default_int), allocatable, intent(out) :: label(:)
         !! Set label of each element
      integer(default_int), intent(out) :: n_sets
      integer(default_int) :: i, n, root

      n = int(size(self%parent), default_int)
      allocate (label(n))
      n_sets = 0
      do i = 1, n
         root = self%find(i)
         if (root == i) then
            n_sets = n_sets + 1
            label(i) = n_sets
         else
            ! root < i, so it is already labelled.
            label(i) = label(root)
         end if
      end do
   end subroutine dset_labels

end module frg_disjoint_set
