!! Size-bounded partitioning of a weighted graph.
module frg_partition
   !! Split a connected graph into connected parts no heavier than a bound,
   !! cutting as little edge cost as possible.
   !!
   !! A tree is solved exactly by dynamic programming. A graph with cycles is
   !! solved by merging parts greedily and, given coordinates, by slicing with
   !! planes; the result whose parts neighbour each other most like a tree is kept. Costs
   !! are whole numbers throughout, so equal inputs give equal partitions and
   !! no choice turns on rounding.
   !!
   !! Nothing here knows about chemistry.
   use pic_types, only: dp, default_int, int32, int64, int_index
   use pic_csr, only: csr_t
   use pic_heap, only: heap_t
   use pic_graph, only: dijkstra
   use pic_sorting, only: sort_index
   implicit none
   private

   public :: partition_graph, partition_tree, partition_greedy, partition_inertial, partition_slabs
   public :: cut_cost, adjacent_pairs, part_cycles

   integer(int64), parameter :: INFINITE = huge(1_int64)/4
      !! Cost of a state that cannot be reached
   real(dp), parameter :: SLAB_FILL = 0.9_dp
      !! Share of the bound a slab's pieces may reach before stragglers are absorbed
   real(dp), parameter :: TREE_WORK_LIMIT = 2.0e9_dp
      !! Above this many table updates the exact solver hands over to the greedy one

contains

   subroutine partition_graph(graph, weight, max_weight, part, n_parts, exact, position)
      !! Partition a connected graph, exactly when it is a tree of manageable size.
      type(csr_t), intent(in) :: graph
         !! Symmetric adjacency; the value of an entry is the cost of cutting that edge
      integer(default_int), intent(in) :: weight(:)
         !! Weight of each node
      integer(default_int), intent(in) :: max_weight
         !! Bound on the weight of a part; a single node heavier than it stands alone
      integer(default_int), allocatable, intent(out) :: part(:)
         !! Part of each node, in `1:n_parts`, numbered by each part's lowest node
      integer(default_int), intent(out) :: n_parts
      logical, intent(out) :: exact
         !! Whether the cut is provably the cheapest
      real(dp), intent(in), optional :: position(:, :)
         !! Coordinates of each node, shape `(3, n)`; lets a graph with cycles be sliced by planes

      integer(default_int), allocatable :: other(:)
      real(dp), allocatable :: along(:)
      integer(default_int) :: n, n_other
      real(dp) :: work
      logical :: feasible

      n = graph%n_rows()
      work = real(n, dp)*real(max_weight, dp)*real(min(max_weight, sum(weight)), dp)
      exact = graph%nnz() == 2*(n - 1) .and. work <= TREE_WORK_LIMIT
      if (exact) then
         call partition_tree(graph, weight, max_weight, part, n_parts)
      else
         call partition_greedy(graph, weight, max_weight, part, n_parts)
         call refine(graph, weight, max_weight, part)
         call relabel(part, n_parts)
         ! With coordinates, two geometric partitions compete with the greedy
         ! one. The winner is the one whose parts neighbour each other most like
         ! a tree, and among equals the one that cuts least.
         if (present(position)) then
            along = axis_coordinate(weight, position)
            call partition_slabs(graph, weight, along, max_weight, other, n_other, feasible)
            if (feasible) call keep_better(other, n_other)
            ! The same slicing, by distance along the edges from one end: it
            ! follows a bent or closed shape that a straight axis cuts across.
            along = geodesic_coordinate(graph, position, along)
            call partition_slabs(graph, weight, along, max_weight, other, n_other, feasible)
            if (feasible) call keep_better(other, n_other)
            call partition_inertial(graph, weight, position, max_weight, other, n_other)
            call keep_better(other, n_other)
         end if
      end if

   contains

      subroutine keep_better(candidate, n_candidate)
         !! Replace the current partition by `candidate` if that one is better.
         integer(default_int), allocatable, intent(inout) :: candidate(:)
         integer(default_int), intent(in) :: n_candidate
         integer(default_int) :: cycles_now, cycles_new

         cycles_now = part_cycles(graph, part)
         cycles_new = part_cycles(graph, candidate)
         if (cycles_new < cycles_now .or. &
             (cycles_new == cycles_now .and. cut_cost(graph, candidate) < cut_cost(graph, part))) then
            call move_alloc(candidate, part)
            n_parts = n_candidate
         end if
      end subroutine keep_better

   end subroutine partition_graph

   function part_cycles(graph, part) result(n_cycles)
      !! Independent cycles in the graph whose nodes are the parts: zero when they form a tree.
      type(csr_t), intent(in) :: graph
         !! Connected
      integer(default_int), intent(in) :: part(:)
      integer(default_int) :: n_cycles

      n_cycles = adjacent_pairs(graph, part) - maxval(part) + 1
   end function part_cycles

   function adjacent_pairs(graph, part) result(n_pairs)
      !! Number of pairs of parts that share at least one edge.
      type(csr_t), intent(in) :: graph
      integer(default_int), intent(in) :: part(:)
      integer(default_int) :: n_pairs

      integer(default_int), allocatable :: start(:), members(:), fill(:), seen_from(:)
      integer(default_int) :: n, n_parts, u, k, p, a, b

      n = graph%n_rows()
      n_parts = maxval(part)
      allocate (start(n_parts + 1), members(n), seen_from(n_parts))
      start = 0
      do u = 1, n
         start(part(u) + 1) = start(part(u) + 1) + 1
      end do
      start(1) = 1
      do a = 1, n_parts
         start(a + 1) = start(a) + start(a + 1)
      end do
      fill = start(1:n_parts)
      do u = 1, n
         members(fill(part(u))) = u
         fill(part(u)) = fill(part(u)) + 1
      end do

      seen_from = 0
      n_pairs = 0
      do a = 1, n_parts
         do k = start(a), start(a + 1) - 1
            u = members(k)
            do p = graph%row_ptr(u), graph%row_ptr(u + 1) - 1
               b = part(graph%col_idx(p))
               ! Each pair is counted from its lower-numbered part.
               if (b <= a .or. seen_from(b) == a) cycle
               seen_from(b) = a
               n_pairs = n_pairs + 1
            end do
         end do
      end do
   end function adjacent_pairs

   subroutine partition_inertial(graph, weight, position, max_weight, part, n_parts)
      !! Split by planes: each piece too heavy is cut across its longest axis.
      !!
      !! A piece is divided into as many shares as the bound requires, half on
      !! each side of a plane perpendicular to the axis its nodes spread along
      !! most. On a rod or a ring that gives cross-section slices, each touching
      !! only the slice before and after. The connected pieces of each share
      !! are the parts, merged greedily afterwards to take up stragglers.
      type(csr_t), intent(in) :: graph
      integer(default_int), intent(in) :: weight(:)
      real(dp), intent(in) :: position(:, :)
         !! Coordinates of each node, shape `(3, n)`; only relative positions matter
      integer(default_int), intent(in) :: max_weight
      integer(default_int), allocatable, intent(out) :: part(:)
      integer(default_int), intent(out) :: n_parts

      real(dp), parameter :: FILL = 0.9_dp
         !! Share of the bound a slice is aimed at, leaving room for stragglers
      integer(default_int), allocatable :: nodes(:), parent(:)
      integer(default_int) :: n, u, v, p, ru, rv

      n = graph%n_rows()
      allocate (part(n), nodes(n))
      do u = 1, n
         nodes(u) = u
      end do
      n_parts = 0
      call split(nodes)

      ! A plane can leave a share in several pieces; each piece is a part.
      allocate (parent(n))
      do u = 1, n
         parent(u) = u
      end do
      do u = 1, n
         do p = graph%row_ptr(u), graph%row_ptr(u + 1) - 1
            v = graph%col_idx(p)
            if (part(v) /= part(u)) cycle
            ru = find(u)
            rv = find(v)
            if (ru /= rv) parent(max(ru, rv)) = min(ru, rv)
         end do
      end do
      do u = 1, n
         part(u) = find(u)
      end do
      call relabel(part, n_parts)
      call merge_parts(graph, weight, max_weight, part, n_parts)

   contains

      recursive subroutine split(piece)
         !! Label `piece` as one part, or divide it in two and split each.
         integer(default_int), intent(in) :: piece(:)

         integer(int_index), allocatable :: order(:)
         real(dp), allocatable :: along(:)
         real(dp) :: total, target, running
         real(dp) :: centre(3), axis(3), covariance(3, 3)
         integer(default_int) :: k, m, shares, cut

         m = int(size(piece), default_int)
         total = real(sum(weight(piece)), dp)
         if (total <= real(max_weight, dp) .or. m == 1) then
            n_parts = n_parts + 1
            part(piece) = n_parts
            return
         end if

         centre = 0.0_dp
         do k = 1, m
            centre = centre + real(weight(piece(k)), dp)*position(:, piece(k))
         end do
         centre = centre/total
         covariance = 0.0_dp
         do k = 1, m
            axis = position(:, piece(k)) - centre
            covariance = covariance + real(weight(piece(k)), dp)*spread(axis, 1, 3)*spread(axis, 2, 3)
         end do
         axis = longest_axis(covariance)

         allocate (along(m), order(m))
         do k = 1, m
            along(k) = dot_product(position(:, piece(k)) - centre, axis)
         end do
         call sort_index(along, order)

         ! As many shares as the bound asks for, the lower half of them on this side.
         shares = max(2_default_int, ceiling(total/(FILL*real(max_weight, dp)), default_int))
         target = total*real(shares/2, dp)/real(shares, dp)
         running = 0.0_dp
         cut = m - 1
         do k = 1, m - 1
            running = running + real(weight(piece(order(k))), dp)
            if (running >= target) then
               cut = k
               exit
            end if
         end do
         call split(piece(order(1:cut)))
         call split(piece(order(cut + 1:m)))
      end subroutine split

      function find(node) result(top)
         !! Root of the piece holding `node`, shortening the path on the way.
         integer(default_int), intent(in) :: node
         integer(default_int) :: top
         integer(default_int) :: a, up

         top = node
         do while (parent(top) /= top)
            top = parent(top)
         end do
         a = node
         do while (parent(a) /= top)
            up = parent(a)
            parent(a) = top
            a = up
         end do
      end function find

   end subroutine partition_inertial

   subroutine partition_slabs(graph, weight, coordinate, max_weight, part, n_parts, feasible)
      !! Slice a connected graph into slabs along one coordinate.
      !!
      !! Every boundary is a level of `coordinate`, so a part shares edges only
      !! with parts of the slabs before and after it. The parts are the
      !! connected pieces of each slab, and the boundaries are placed where the
      !! edges crossing them cost least.
      type(csr_t), intent(in) :: graph
      integer(default_int), intent(in) :: weight(:)
      real(dp), intent(in) :: coordinate(:)
         !! Where each node lies along the slicing direction
      integer(default_int), intent(in) :: max_weight
      integer(default_int), allocatable, intent(out) :: part(:)
      integer(default_int), intent(out) :: n_parts
      logical, intent(out) :: feasible
         !! False when no slab, however thin, keeps every piece within the bound; `part` is then unset

      integer(int_index), allocatable :: order(:)
      integer(default_int), allocatable :: rank(:), parent(:), piece_weight(:), slab_start(:), slab_of(:)
      integer(int64), allocatable :: crossing(:), best(:)
      real(dp), allocatable :: along(:)
      integer(default_int) :: n, u, v, p, k, i, j, ru, rv, slab_bound
      logical :: fits

      n = graph%n_rows()
      ! Slabs are filled short of the bound, so a part has room to take up the
      ! stragglers its boundaries leave.
      slab_bound = max(1_default_int, int(SLAB_FILL*real(max_weight, dp), default_int))
      allocate (order(n), rank(n))
      along = coordinate
      call sort_index(along, order)
      do k = 1, n
         rank (order(k)) = k
      end do

      ! crossing(k): cost of the edges from the first k nodes to the rest.
      allocate (crossing(0:n))
      crossing = 0
      do u = 1, n
         do p = graph%row_ptr(u), graph%row_ptr(u + 1) - 1
            v = graph%col_idx(p)
            if (rank(v) <= rank(u)) cycle
            crossing(rank(u)) = crossing(rank(u)) + nint(graph%values(p), int64)
            crossing(rank(v)) = crossing(rank(v)) - nint(graph%values(p), int64)
         end do
      end do
      do k = 1, n
         crossing(k) = crossing(k) + crossing(k - 1)
      end do

      ! best(j): cheapest way to end a slab after the first j nodes;
      ! slab_start(j) is the first node, in rank, of that slab.
      allocate (best(0:n), slab_start(n), parent(n), piece_weight(n))
      best = INFINITE
      best(0) = 0
      slab_start = 0
      do i = 0, n - 1
         if (best(i) >= INFINITE) cycle
         fits = .true.
         do j = i + 1, n
            ! Add the node of rank j to the slab begun at rank i + 1.
            u = int(order(j), default_int)
            parent(u) = u
            piece_weight(u) = weight(u)
            do p = graph%row_ptr(u), graph%row_ptr(u + 1) - 1
               v = graph%col_idx(p)
               if (rank(v) <= i .or. rank(v) >= j) cycle
               ru = find(u)
               rv = find(v)
               if (ru == rv) cycle
               parent(ru) = rv
               piece_weight(rv) = piece_weight(rv) + piece_weight(ru)
               if (piece_weight(rv) > slab_bound) fits = .false.
            end do
            ! A lone node above the bound may still stand as a slab by itself.
            if (.not. fits .or. (weight(u) > slab_bound .and. j > i + 1)) exit
            if (best(i) + crossing(j) < best(j)) then
               best(j) = best(i) + crossing(j)
               slab_start(j) = i + 1
            end if
            if (weight(u) > slab_bound) exit
         end do
      end do

      feasible = best(n) < INFINITE
      n_parts = 0
      if (.not. feasible) return

      allocate (slab_of(n))
      j = n
      do while (j > 0)
         do k = slab_start(j), j
            slab_of(order(k)) = j
         end do
         j = slab_start(j) - 1
      end do

      do u = 1, n
         parent(u) = u
      end do
      do u = 1, n
         do p = graph%row_ptr(u), graph%row_ptr(u + 1) - 1
            v = graph%col_idx(p)
            if (slab_of(v) /= slab_of(u)) cycle
            ru = find(u)
            rv = find(v)
            if (ru /= rv) parent(max(ru, rv)) = min(ru, rv)
         end do
      end do
      allocate (part(n))
      do u = 1, n
         part(u) = find(u)
      end do
      call relabel(part, n_parts)
      call absorb_small(graph, weight, max_weight, part, n_parts)

   contains

      function find(node) result(top)
         !! Root of the piece holding `node`, shortening the path on the way.
         integer(default_int), intent(in) :: node
         integer(default_int) :: top
         integer(default_int) :: a, up

         top = node
         do while (parent(top) /= top)
            top = parent(top)
         end do
         a = node
         do while (parent(a) /= top)
            up = parent(a)
            parent(a) = top
            a = up
         end do
      end function find

   end subroutine partition_slabs

   function axis_coordinate(weight, position) result(along)
      !! Each node's position along the axis the nodes spread along most.
      integer(default_int), intent(in) :: weight(:)
      real(dp), intent(in) :: position(:, :)
         !! Coordinates of each node, shape `(3, n)`
      real(dp), allocatable :: along(:)

      real(dp) :: centre(3), axis(3), covariance(3, 3)
      integer(default_int) :: u, n

      n = int(size(weight), default_int)
      centre = matmul(position, real(weight, dp))/real(sum(weight), dp)
      covariance = 0.0_dp
      do u = 1, n
         axis = position(:, u) - centre
         covariance = covariance + real(weight(u), dp)*spread(axis, 1, 3)*spread(axis, 2, 3)
      end do
      axis = longest_axis(covariance)
      allocate (along(n))
      do u = 1, n
         along(u) = dot_product(position(:, u) - centre, axis)
      end do
   end function axis_coordinate

   function geodesic_coordinate(graph, position, along) result(distance)
      !! Each node's distance, measured along the edges, from one end of the graph.
      !!
      !! The end is every node within `END_DEPTH` of the lowest value of
      !! `along`, so the distance grows from a flat face rather than a point
      !! and its levels follow the graph around a bend.
      type(csr_t), intent(in) :: graph
      real(dp), intent(in) :: position(:, :)
         !! Coordinates of each node, shape `(3, n)`; an edge is as long as its ends are apart
      real(dp), intent(in) :: along(:)
         !! A coordinate whose low end marks where to start from
      real(dp), allocatable :: distance(:)

      real(dp), parameter :: END_DEPTH = 3.0_dp
         !! Thickness of the starting face, in the unit of `position`
      type(csr_t) :: lengths
      integer(default_int), allocatable :: rows(:), cols(:), prev(:)
      real(dp), allocatable :: vals(:), from_source(:)
      integer(default_int) :: n, u, p, k, n_edges

      ! One extra node, joined at no cost to the whole starting face, turns a
      ! search from many sources into a search from one.
      n = graph%n_rows()
      n_edges = graph%nnz() + 2*n
      allocate (rows(n_edges), cols(n_edges), vals(n_edges))
      k = 0
      do u = 1, n
         do p = graph%row_ptr(u), graph%row_ptr(u + 1) - 1
            k = k + 1
            rows(k) = u
            cols(k) = graph%col_idx(p)
            vals(k) = norm2(position(:, u) - position(:, graph%col_idx(p)))
         end do
         if (along(u) <= minval(along) + END_DEPTH) then
            rows(k + 1:k + 2) = [u, n + 1]
            cols(k + 1:k + 2) = [n + 1, u]
            vals(k + 1:k + 2) = 0.0_dp
            k = k + 2
         end if
      end do
      call lengths%build_from_coo(n + 1, n + 1, rows(1:k), cols(1:k), vals(1:k))
      call dijkstra(lengths, n + 1, from_source, prev)
      distance = from_source(1:n)
   end function geodesic_coordinate

   subroutine absorb_small(graph, weight, max_weight, part, n_parts)
      !! Merge each light part into the neighbour it is most strongly joined to.
      !!
      !! A slab boundary strands nodes whose only neighbours fell on its other
      !! side. A part lighter than an eighth of the bound joins the part it
      !! shares the most edge cost with, where the bound allows.
      type(csr_t), intent(in) :: graph
      integer(default_int), intent(in) :: weight(:)
      integer(default_int), intent(in) :: max_weight
      integer(default_int), intent(inout) :: part(:)
      integer(default_int), intent(inout) :: n_parts

      integer(default_int), parameter :: SMALL_SHARE = 8
      integer(default_int), allocatable :: part_weight(:)
      integer(int64), allocatable :: joined(:)
      integer(default_int) :: n, u, p, a, b, target
      logical :: changed

      n = graph%n_rows()
      allocate (part_weight(n_parts), joined(n_parts))
      part_weight = 0
      do u = 1, n
         part_weight(part(u)) = part_weight(part(u)) + weight(u)
      end do
      changed = .true.
      do while (changed)
         changed = .false.
         do a = 1, n_parts
            if (part_weight(a) == 0 .or. part_weight(a)*SMALL_SHARE >= max_weight) cycle
            joined = 0
            do u = 1, n
               if (part(u) /= a) cycle
               do p = graph%row_ptr(u), graph%row_ptr(u + 1) - 1
                  b = part(graph%col_idx(p))
                  if (b /= a) joined(b) = joined(b) + nint(graph%values(p), int64)
               end do
            end do
            target = 0
            do b = 1, n_parts
               if (joined(b) == 0 .or. part_weight(a) + part_weight(b) > max_weight) cycle
               if (target == 0) then
                  target = b
               else if (joined(b) > joined(target)) then
                  target = b
               end if
            end do
            if (target == 0) cycle
            where (part == a) part = target
            part_weight(target) = part_weight(target) + part_weight(a)
            part_weight(a) = 0
            changed = .true.
         end do
      end do
      call relabel(part, n_parts)
   end subroutine absorb_small

   pure function longest_axis(covariance) result(axis)
      !! Unit vector along the largest spread of a 3 by 3 covariance matrix.
      real(dp), intent(in) :: covariance(3, 3)
      real(dp) :: axis(3)

      integer(default_int), parameter :: ITERATIONS = 200
      integer(default_int) :: k
      real(dp) :: length

      ! Power iteration, started along the coordinate axis of largest variance
      ! so the start is never orthogonal to the answer.
      axis = 0.0_dp
      axis(maxloc([covariance(1, 1), covariance(2, 2), covariance(3, 3)], dim=1)) = 1.0_dp
      do k = 1, ITERATIONS
         axis = matmul(covariance, axis)
         length = norm2(axis)
         if (length <= tiny(1.0_dp)) then
            axis = [1.0_dp, 0.0_dp, 0.0_dp]
            return
         end if
         axis = axis/length
      end do
   end function longest_axis

   pure function cut_cost(graph, part) result(cost)
      !! Total cost of the edges whose ends lie in different parts.
      type(csr_t), intent(in) :: graph
      integer(default_int), intent(in) :: part(:)
      integer(int64) :: cost
      integer(default_int) :: u, p

      cost = 0
      do u = 1, graph%n_rows()
         do p = graph%row_ptr(u), graph%row_ptr(u + 1) - 1
            if (graph%col_idx(p) > u .and. part(graph%col_idx(p)) /= part(u)) then
               cost = cost + nint(graph%values(p), int64)
            end if
         end do
      end do
   end function cut_cost

   subroutine partition_tree(graph, weight, max_weight, part, n_parts)
      !! The cheapest partition of a tree into connected parts within the bound.
      !!
      !! Among partitions of equal cut cost the one with the smallest sum of
      !! squared part weights is taken, which is the most even one.
      type(csr_t), intent(in) :: graph
      integer(default_int), intent(in) :: weight(:)
      integer(default_int), intent(in) :: max_weight
      integer(default_int), allocatable, intent(out) :: part(:)
      integer(default_int), intent(out) :: n_parts

      integer(default_int) :: n, m, u, v, p, k, w, wc, head, tail, top, w_lo
      integer(default_int), allocatable :: order(:), parent(:), w_eff(:), reach(:), best_w(:)
      integer(default_int), allocatable :: choice(:, :), stack_node(:), stack_w(:)
      integer(int64), allocatable :: cost(:, :), square(:, :), new_cost(:), new_square(:)
      integer(int64), allocatable :: closed_cost(:), closed_square(:), edge_up(:)
      integer(int64) :: c, s

      n = graph%n_rows()
      m = max_weight
      allocate (order(n), parent(n), w_eff(n), reach(n), best_w(n), edge_up(n))
      ! A node heavier than the bound is given exactly the bound, so that it
      ! fills a part by itself.
      w_eff = min(weight, m)

      ! Breadth-first order from node 1; reversed, it visits children first.
      parent = 0
      order(1) = 1
      parent(1) = -1
      head = 1
      tail = 1
      do while (head <= tail)
         u = order(head)
         do p = graph%row_ptr(u), graph%row_ptr(u + 1) - 1
            v = graph%col_idx(p)
            if (parent(v) /= 0) cycle
            parent(v) = u
            edge_up(v) = nint(graph%values(p), int64)
            tail = tail + 1
            order(tail) = v
         end do
         head = head + 1
      end do

      ! cost(w, v), square(w, v): the best partition of the subtree under v in
      ! which v's own part weighs w and is still open towards v's parent; the
      ! square sum leaves that open part out.
      allocate (cost(m, n), square(m, n), choice(m, n), new_cost(m), new_square(m))
      allocate (closed_cost(n), closed_square(n))
      cost = INFINITE
      square = 0
      choice = 0

      do k = n, 1, -1
         v = order(k)
         cost(w_eff(v), v) = 0
         reach(v) = w_eff(v)
         do p = graph%row_ptr(v), graph%row_ptr(v + 1) - 1
            u = graph%col_idx(p)
            if (parent(u) /= v) cycle
            new_cost = INFINITE
            new_square = 0
            do w = w_eff(v), min(m, reach(v) + reach(u))
               ! Cut the edge to this child: its part closes at its best weight.
               if (w <= reach(v)) then
                  if (cost(w, v) < INFINITE) then
                     new_cost(w) = cost(w, v) + edge_up(u) + closed_cost(u)
                     new_square(w) = square(w, v) + closed_square(u)
                     choice(w, u) = 0
                  end if
               end if
               ! Or keep it: the child's open part of weight wc joins this one.
               w_lo = max(w_eff(u), w - reach(v))
               do wc = w_lo, min(reach(u), w - w_eff(v))
                  if (cost(w - wc, v) >= INFINITE .or. cost(wc, u) >= INFINITE) cycle
                  c = cost(w - wc, v) + cost(wc, u)
                  s = square(w - wc, v) + square(wc, u)
                  if (c < new_cost(w) .or. (c == new_cost(w) .and. s < new_square(w))) then
                     new_cost(w) = c
                     new_square(w) = s
                     choice(w, u) = wc
                  end if
               end do
            end do
            reach(v) = min(m, reach(v) + reach(u))
            cost(:, v) = new_cost
            square(:, v) = new_square
         end do

         closed_cost(v) = INFINITE
         closed_square(v) = 0
         best_w(v) = w_eff(v)
         do w = w_eff(v), reach(v)
            if (cost(w, v) >= INFINITE) cycle
            s = square(w, v) + int(w, int64)*int(w, int64)
            if (cost(w, v) < closed_cost(v) .or. (cost(w, v) == closed_cost(v) .and. s < closed_square(v))) then
               closed_cost(v) = cost(w, v)
               closed_square(v) = s
               best_w(v) = w
            end if
         end do
      end do

      ! Walk back down. Each child was folded into its parent's table in row
      ! order, so undoing them in reverse row order recovers each decision.
      allocate (part(n), stack_node(n), stack_w(n))
      part = 0
      n_parts = 1
      part(1) = 1
      top = 1
      stack_node(1) = 1
      stack_w(1) = best_w(1)
      do while (top > 0)
         v = stack_node(top)
         w = stack_w(top)
         top = top - 1
         do p = graph%row_ptr(v + 1) - 1, graph%row_ptr(v), -1
            u = graph%col_idx(p)
            if (parent(u) /= v) cycle
            wc = choice(w, u)
            top = top + 1
            stack_node(top) = u
            if (wc == 0) then
               n_parts = n_parts + 1
               part(u) = n_parts
               stack_w(top) = best_w(u)
            else
               part(u) = part(v)
               stack_w(top) = wc
               w = w - wc
            end if
         end do
      end do
      call relabel(part, n_parts)
   end subroutine partition_tree

   subroutine partition_greedy(graph, weight, max_weight, part, n_parts)
      !! Merge parts, most strongly joined first, while the bound allows.
      !!
      !! Two parts are scored by the cost of the edges between them divided by
      !! the weight of the lighter one, so a small part is absorbed before two
      !! large ones are joined. Equal scores are taken in the order they arose.
      type(csr_t), intent(in) :: graph
      integer(default_int), intent(in) :: weight(:)
      integer(default_int), intent(in) :: max_weight
      integer(default_int), allocatable, intent(out) :: part(:)
      integer(default_int), intent(out) :: n_parts

      type(heap_t) :: heap
      integer(default_int) :: n, u, v, p, a, b, n_rec, k, n_touched
      integer(default_int), allocatable :: part_weight(:), version(:), next_member(:), last_member(:)
      integer(default_int), allocatable :: rec_a(:), rec_b(:), rec_va(:), rec_vb(:), touched(:)
      integer(int64), allocatable :: joined(:)
      integer(int64) :: key
      integer(int32) :: payload

      n = graph%n_rows()
      allocate (part(n), part_weight(n), version(n), next_member(n), last_member(n))
      allocate (joined(n), touched(n))
      allocate (rec_a(max(16, graph%nnz())), rec_b(max(16, graph%nnz())))
      allocate (rec_va(size(rec_a)), rec_vb(size(rec_a)))
      do u = 1, n
         part(u) = u
         last_member(u) = u
      end do
      part_weight = weight
      version = 0
      next_member = 0
      joined = 0
      n_rec = 0

      call heap%init(max_heap=.true.)
      do u = 1, n
         call push_neighbours(u)
      end do

      do while (.not. heap%is_empty())
         call heap%pop(key, payload)
         k = int(payload, default_int)
         a = rec_a(k)
         b = rec_b(k)
         ! A record is stale once either part has changed since it was made.
         if (version(a) /= rec_va(k) .or. version(b) /= rec_vb(k)) cycle
         if (part_weight(a) + part_weight(b) > max_weight) cycle
         ! The lower-numbered part absorbs the other.
         u = b
         do while (u /= 0)
            part(u) = a
            u = next_member(u)
         end do
         next_member(last_member(a)) = b
         last_member(a) = last_member(b)
         part_weight(a) = part_weight(a) + part_weight(b)
         part_weight(b) = 0
         version(a) = version(a) + 1
         version(b) = version(b) + 1
         call push_neighbours(a)
      end do

      call relabel(part, n_parts)

   contains

      subroutine push_neighbours(root)
         !! Queue a merge of part `root` with every part it shares an edge with.
         integer(default_int), intent(in) :: root
         integer(default_int) :: member, other, t

         n_touched = 0
         member = root
         do while (member /= 0)
            do p = graph%row_ptr(member), graph%row_ptr(member + 1) - 1
               v = graph%col_idx(p)
               other = part(v)
               if (other == root) cycle
               if (joined(other) == 0) then
                  n_touched = n_touched + 1
                  touched(n_touched) = other
               end if
               joined(other) = joined(other) + max(1_int64, nint(graph%values(p), int64))
            end do
            member = next_member(member)
         end do
         do t = 1, n_touched
            other = touched(t)
            ! At the start every pair is seen from both sides; one record is enough.
            if (version(root) > 0 .or. other > root) then
               if (part_weight(root) + part_weight(other) <= max_weight) then
                  if (n_rec == size(rec_a)) call grow_records()
                  n_rec = n_rec + 1
                  rec_a(n_rec) = min(root, other)
                  rec_b(n_rec) = max(root, other)
                  rec_va(n_rec) = version(rec_a(n_rec))
                  rec_vb(n_rec) = version(rec_b(n_rec))
                  key = (joined(other)*1000_int64)/int(min(part_weight(root), part_weight(other)), int64)
                  call heap%push(key, int(n_rec, int32))
               end if
            end if
            joined(other) = 0
         end do
      end subroutine push_neighbours

      subroutine grow_records()
         !! Double the capacity of the merge-record arrays.
         call grow(rec_a)
         call grow(rec_b)
         call grow(rec_va)
         call grow(rec_vb)
      end subroutine grow_records

   end subroutine partition_greedy

   subroutine merge_parts(graph, weight, max_weight, part, n_parts)
      !! Merge the parts of a partition greedily while the bound allows.
      type(csr_t), intent(in) :: graph
      integer(default_int), intent(in) :: weight(:)
      integer(default_int), intent(in) :: max_weight
      integer(default_int), intent(inout) :: part(:)
      integer(default_int), intent(inout) :: n_parts

      type(csr_t) :: quotient
      integer(default_int), allocatable :: rows(:), cols(:), part_weight(:), merged(:)
      real(dp), allocatable :: vals(:)
      integer(default_int) :: u, p, n_edges, n_merged

      allocate (rows(graph%nnz()), cols(graph%nnz()), vals(graph%nnz()), part_weight(n_parts))
      part_weight = 0
      n_edges = 0
      do u = 1, graph%n_rows()
         part_weight(part(u)) = part_weight(part(u)) + weight(u)
         do p = graph%row_ptr(u), graph%row_ptr(u + 1) - 1
            if (part(graph%col_idx(p)) == part(u)) cycle
            n_edges = n_edges + 1
            rows(n_edges) = part(u)
            cols(n_edges) = part(graph%col_idx(p))
            vals(n_edges) = graph%values(p)
         end do
      end do
      call quotient%build_from_coo(n_parts, n_parts, rows(1:n_edges), cols(1:n_edges), vals(1:n_edges))
      call partition_greedy(quotient, part_weight, max_weight, merged, n_merged)
      do u = 1, graph%n_rows()
         part(u) = merged(part(u))
      end do
      call relabel(part, n_parts)
   end subroutine merge_parts

   pure subroutine grow(array)
      !! Double the capacity of an integer array, keeping its contents.
      integer(default_int), allocatable, intent(inout) :: array(:)
      integer(default_int), allocatable :: bigger(:)

      allocate (bigger(2*size(array)))
      bigger(1:size(array)) = array
      call move_alloc(bigger, array)
   end subroutine grow

   subroutine refine(graph, weight, max_weight, part)
      !! Move a boundary node to a neighbouring part whenever that lowers the cut.
      !!
      !! A move is taken only if the receiving part stays within the bound and
      !! the part left behind stays connected and non-empty. Each move lowers
      !! the cut cost, so the passes terminate.
      type(csr_t), intent(in) :: graph
      integer(default_int), intent(in) :: weight(:)
      integer(default_int), intent(in) :: max_weight
      integer(default_int), intent(inout) :: part(:)

      integer(default_int), parameter :: MAX_PASSES = 20
      integer(default_int) :: n, u, v, p, q, pass, home, target, best
      integer(default_int), allocatable :: part_weight(:), part_count(:)
      integer(int64) :: to_home, to_target, to_best
      logical :: moved

      n = graph%n_rows()
      allocate (part_weight(n), part_count(n))
      part_weight = 0
      part_count = 0
      do u = 1, n
         part_weight(part(u)) = part_weight(part(u)) + weight(u)
         part_count(part(u)) = part_count(part(u)) + 1
      end do

      do pass = 1, MAX_PASSES
         moved = .false.
         do u = 1, n
            home = part(u)
            if (part_count(home) < 2) cycle
            to_home = 0
            do p = graph%row_ptr(u), graph%row_ptr(u + 1) - 1
               if (part(graph%col_idx(p)) == home) to_home = to_home + nint(graph%values(p), int64)
            end do
            best = 0
            to_best = to_home
            do p = graph%row_ptr(u), graph%row_ptr(u + 1) - 1
               target = part(graph%col_idx(p))
               if (target == home) cycle
               if (part_weight(target) + weight(u) > max_weight) cycle
               to_target = 0
               do q = graph%row_ptr(u), graph%row_ptr(u + 1) - 1
                  v = graph%col_idx(q)
                  if (part(v) == target) to_target = to_target + nint(graph%values(q), int64)
               end do
               if (to_target > to_best) then
                  to_best = to_target
                  best = target
               end if
            end do
            if (best == 0) cycle
            if (.not. connected_without(graph, part, u, part_count(home))) cycle
            part(u) = best
            part_weight(home) = part_weight(home) - weight(u)
            part_weight(best) = part_weight(best) + weight(u)
            part_count(home) = part_count(home) - 1
            part_count(best) = part_count(best) + 1
            moved = .true.
         end do
         if (.not. moved) exit
      end do
   end subroutine refine

   function connected_without(graph, part, node, n_members) result(connected)
      !! Whether the part holding `node` is still connected once `node` leaves it.
      type(csr_t), intent(in) :: graph
      integer(default_int), intent(in) :: part(:)
      integer(default_int), intent(in) :: node
      integer(default_int), intent(in) :: n_members
         !! Number of nodes in that part, `node` included
      logical :: connected

      integer(default_int), allocatable :: queue(:)
      integer(default_int) :: head, tail, u, v, p, home

      home = part(node)
      allocate (queue(n_members))
      tail = 0
      do p = graph%row_ptr(node), graph%row_ptr(node + 1) - 1
         if (part(graph%col_idx(p)) == home) then
            tail = 1
            queue(1) = graph%col_idx(p)
            exit
         end if
      end do
      head = 1
      do while (head <= tail)
         u = queue(head)
         do p = graph%row_ptr(u), graph%row_ptr(u + 1) - 1
            v = graph%col_idx(p)
            if (v == node .or. part(v) /= home) cycle
            if (any(queue(1:tail) == v)) cycle
            tail = tail + 1
            queue(tail) = v
         end do
         head = head + 1
      end do
      connected = tail == n_members - 1
   end function connected_without

   pure subroutine relabel(part, n_parts)
      !! Renumber parts densely, in the order of each part's lowest node.
      integer(default_int), intent(inout) :: part(:)
      integer(default_int), intent(out) :: n_parts
      integer(default_int), allocatable :: new_label(:)
      integer(default_int) :: u

      allocate (new_label(maxval(part)))
      new_label = 0
      n_parts = 0
      do u = 1, int(size(part), default_int)
         if (new_label(part(u)) == 0) then
            n_parts = n_parts + 1
            new_label(part(u)) = n_parts
         end if
         part(u) = new_label(part(u))
      end do
   end subroutine relabel

end module frg_partition
