!! Lone pairs that each lie on one atom, through an orbital optimisation
module mqc_czt_atomic_partition
   !! The first subspace of an occupation-restricted valence space held to
   !! orbitals of single atoms: every lone pair is a combination of the
   !! quasi-atomic orbitals of its own atom, and the quasi-atomic orbitals are
   !! those of the valence space the optimisation has reached.
   !!
   !! The quasi-atomic orbitals of a valence space `V` are the orthonormal set
   !! that makes the sum of their projections on their own atoms' free-atom
   !! orbitals largest (`mqc_czt_quao`). With `M^A = T_A T_A^T`, `T_A` the
   !! overlaps of the molecular orbitals with the free-atom orbitals of `A`, a
   !! basis of `V` with every orbital on an atom is such a set where
   !!
   !!     c_ij = M^A_ij - M^B_ij = 0       i on A, j on B, all pairs of atoms
   !!
   !! which is the constraint the energy is minimised under. It says nothing
   !! about rotations within an atom. Which of an atom's orbitals are its lone
   !! pairs is decided there: where the lone pairs may lose electrons, they are
   !! the fullest natural orbitals of the atom's block of the density matrix
   !! (`asked_turn`) and their rotations into the atom's bonding orbitals are
   !! no parameters of the energy. Where they may not, every choice has them
   !! full and the energy makes it. To first order a rotation out of `V`, or
   !! of the core with it, takes the quasi-atomic orbitals with it by the
   !! rotations between atoms that keep `c` zero. Those are no parameters of
   !! their own: they follow the free ones (`tangent`). To second order the
   !! constraint adds the curvature of `-sum_ij lambda_ij c_ij`, `lambda` being
   !! its multipliers (`bend`).
   use pic_types, only: dp, default_int
   use pic_blas_interfaces, only: pic_gemm
   use pic_lapack_interfaces, only: pic_syev, pic_getrf, pic_getrs
   use pic_io, only: to_char
   use mqc_error, only: error_t, ERROR_VALIDATION
   use mqc_orbital_rotation, only: rotation_matrix
   use mqc_czt_integrals, only: czt_molecule_t, mixed_basis_overlap
   use mqc_czt_quao, only: quasi_atomic_orbitals, quao_result_t, build_aambs_molecule, &
                           aambs_atom_ranges
   use mqc_czt_lone_pair_space, only: atomic_claims_t
   implicit none
   private

   public :: atomic_partition_t
   public :: open_atomic_partition
   public :: excluded_gradient

   real(dp), parameter :: LEAST_GAP = 1.0e-4_dp
      !! Electrons between an atom's least full lone pair and its fullest
      !! bonding orbital, under which its density does not tell them apart
   integer, parameter :: REMEMBERED = 6
      !! Turns of the hybrids the next one is told from
   real(dp), parameter :: SAME_ANSWER = 1.0e-10_dp
      !! Eigenvalue of the overlaps of what was asked for, over the largest,
      !! under which two turns said the same thing
   real(dp), parameter :: MOST_AHEAD = 4.0_dp
      !! Times what is asked for a turn may be. More starts the memory again.
   real(dp), parameter :: NOT_ON_THE_ATOM = 1.0e-3_dp
      !! Squared length a lone pair keeps, projected on its atom, under which
      !! it is not that atom's

   type :: atomic_partition_t
      !! The lone pairs' atoms, and what the constraint is at some orbitals
      type(atomic_claims_t) :: atoms
      integer :: n_inactive = 0, n_active = 0
      integer :: n_lone = 0   !! Lone pairs, the first of the active orbitals
      logical :: natural_hybrids = .true.
         !! An atom's lone pairs are its fullest natural orbitals. False, the
         !! rotations of them into its bonding orbitals are parameters.
      integer, allocatable :: home(:)
         !! (n_active), the atom each active orbital is on. Allocated by `seat`.
      integer, allocatable :: free(:)
         !! Of the rotations handed to `linearise`, those that are parameters
      real(dp), allocatable :: tangent(:, :)
         !! (rotations handed to `linearise`, size(free)): what each parameter
         !! rotates, itself and what follows it
      real(dp), allocatable :: follow(:, :, :)
         !! (n_active, n_active, size(free)), antisymmetric: the rotations within
         !! a subspace that go with each parameter
      real(dp), allocatable :: bend(:, :)
         !! (size(free), size(free)), the constraint's part of the Hessian
      real(dp) :: violation = 0.0_dp
         !! Largest `c_ij` at the orbitals of the last `linearise`
      integer, private :: n_turns = 0
      real(dp), allocatable, private :: turns(:, :), answers(:, :)
         !! (n_active**2, REMEMBERED), the last turns `turn_hybrids` made and
         !! what had been asked for before each
   contains
      procedure :: asked_turn
      procedure :: turn_hybrids
      procedure :: seat
      procedure :: keep
      procedure :: linearise
   end type atomic_partition_t

contains

   subroutine open_atomic_partition(partition, mol, atomic_numbers, element_symbols, &
                                    coordinates, n_inactive, n_active, n_lone, &
                                    natural_hybrids, error)
      !! A partition with its atoms' free orbitals and no molecular ones yet
      type(atomic_partition_t), intent(out) :: partition
      type(czt_molecule_t), intent(in) :: mol
      integer, intent(in) :: atomic_numbers(:)
      character(len=*), intent(in) :: element_symbols(:)
      real(dp), intent(in) :: coordinates(:, :)   !! (3, n_atoms), Bohr
      integer, intent(in) :: n_inactive, n_active
         !! The active space is the full valence space
      integer, intent(in) :: n_lone   !! Lone pairs, first among the active orbitals
      logical, intent(in) :: natural_hybrids   !! As `atomic_partition_t`
      type(error_t), intent(inout) :: error

      type(czt_molecule_t) :: aambs
      integer, allocatable :: core_offset(:), core_count(:)

      if (error%has_error()) return
      partition%n_inactive = n_inactive
      partition%n_active = n_active
      partition%n_lone = n_lone
      partition%natural_hybrids = natural_hybrids
      partition%atoms%atomic_numbers = atomic_numbers
      call build_aambs_molecule(atomic_numbers, element_symbols, coordinates, aambs, error)
      call aambs_atom_ranges(atomic_numbers, aambs, core_offset, core_count, &
                             partition%atoms%offset, partition%atoms%count, error)
      if (error%has_error()) return
      call mixed_basis_overlap(mol, aambs, partition%atoms%mixed, error)
      call aambs%destroy()
   end subroutine open_atomic_partition

   subroutine seat(this, orbitals, error)
      !! Move lone pairs that are nearly atomic onto their atoms
      !!
      !! Each goes to the atom that has the most of it, and an atom's become the
      !! orthonormal orbitals closest to them there. What an atom has left is
      !! its bonding orbitals.
      class(atomic_partition_t), intent(inout) :: this
      real(dp), intent(inout) :: orbitals(:, :)   !! (n_ao, n_mo)
      type(error_t), intent(inout) :: error

      type(quao_result_t) :: quao
      real(dp) :: weight, most
      integer :: i, a, at, n_atoms
      integer, allocatable :: lone_home(:)

      if (error%has_error()) return
      call find_quasi_atoms(this, orbitals, quao, error)
      if (error%has_error()) return
      n_atoms = size(this%atoms%atomic_numbers)
      allocate (lone_home(this%n_lone))
      do i = 1, this%n_lone
         most = -1.0_dp
         do a = 1, n_atoms
            weight = sum(quao%to_valence_internal(i, :)**2, mask=quao%atom_of == a)
            if (weight <= most) cycle
            most = weight
            lone_home(i) = a
         end do
      end do
      do a = 1, n_atoms
         if (count(lone_home == a) <= count(quao%atom_of == a)) cycle
         call error%set(ERROR_VALIDATION, "atom "//to_char(a)//" has "// &
                        to_char(count(lone_home == a))//" lone pairs and "// &
                        to_char(count(quao%atom_of == a))//" valence orbitals to put them in")
         return
      end do

      ! Atom by atom, the lone pairs first and then the rest.
      if (allocated(this%home)) deallocate (this%home)
      this%n_turns = 0
      allocate (this%home(this%n_active))
      at = 0
      do a = 1, n_atoms
         do i = 1, count(lone_home == a)
            at = at + 1
            this%home(at) = a
         end do
      end do
      do a = 1, n_atoms
         do i = 1, count(quao%atom_of == a) - count(lone_home == a)
            at = at + 1
            this%home(at) = a
         end do
      end do
      call place(this, quao, orbitals, error, lone_home)
   end subroutine seat

   subroutine keep(this, orbitals, error)
      !! Move orbitals that were on their atoms, and were rotated, back
      class(atomic_partition_t), intent(in) :: this   !! After `seat`
      real(dp), intent(inout) :: orbitals(:, :)       !! (n_ao, n_mo)
      type(error_t), intent(inout) :: error

      type(quao_result_t) :: quao

      if (error%has_error()) return
      call find_quasi_atoms(this, orbitals, quao, error)
      call place(this, quao, orbitals, error)
   end subroutine keep

   subroutine find_quasi_atoms(this, orbitals, quao, error)
      !! The quasi-atomic orbitals of the active space
      class(atomic_partition_t), intent(in) :: this
      real(dp), intent(in) :: orbitals(:, :)
      type(quao_result_t), intent(out) :: quao
      type(error_t), intent(inout) :: error

      associate (first => this%n_inactive + 1, last => this%n_inactive + this%n_active)
         call quasi_atomic_orbitals(this%atoms%atomic_numbers, orbitals(:, first:last), &
                                    this%n_lone, this%atoms%mixed, this%atoms%offset, &
                                    this%atoms%count, quao, error)
      end associate
   end subroutine find_quasi_atoms

   subroutine place(this, quao, orbitals, error, lone_home)
      !! The lone pairs, then the bonding orbitals, of each atom as the
      !! orthonormal orbitals of it closest to those there are
      class(atomic_partition_t), intent(in) :: this
      type(quao_result_t), intent(in) :: quao   !! Of `orbitals`
      real(dp), intent(inout) :: orbitals(:, :)
      type(error_t), intent(inout) :: error
      integer, intent(in), optional :: lone_home(:)
         !! (n_lone) the atoms of the lone pairs as they come, in any order. The
         !! bonding orbitals as they come are then of no atom, and each atom's
         !! are chosen by its free-atom orbitals.

      real(dp), allocatable :: claims(:, :), lone(:, :), bond(:, :), moved(:, :), turn(:, :)
      real(dp), allocatable :: free_atom(:, :), seen(:, :), gram(:, :), values(:)
      integer, allocatable :: mine(:), from(:), to(:)
      integer :: a, i, j, m

      if (error%has_error()) return
      allocate (turn(this%n_active, this%n_active), source=0.0_dp)
      do a = 1, size(this%atoms%atomic_numbers)
         mine = pack([(i, i=1, this%n_active)], quao%atom_of == a)
         m = size(mine)
         if (m == 0) cycle
         claims = quao%to_valence_internal(:, mine)

         ! ---- lone pairs ----
         to = pack([(i, i=1, this%n_lone)], this%home(:this%n_lone) == a)
         from = to
         if (present(lone_home)) from = pack([(i, i=1, this%n_lone)], lone_home == a)
         lone = transpose(claims(from, :))
         call orthonormalize(lone, NOT_ON_THE_ATOM, error)
         if (error%has_error()) return
         turn(:, to) = matmul(claims, lone)

         ! ---- the rest of the atom ----
         to = pack([(i, i=1, this%n_active)], [(i > this%n_lone, i=1, this%n_active)] &
                   .and. this%home == a)
         if (size(to) == 0) cycle
         if (present(lone_home)) then
            ! Any basis of it is as good, so one that only the atom's free
            ! orbitals decide: its projection on them made diagonal against a
            ! ladder of weights.
            associate (first => this%n_inactive + 1, last => this%n_inactive + this%n_active, &
                       o => this%atoms%offset(a), n => this%atoms%count(a))
               free_atom = matmul(transpose(this%atoms%mixed(:, o + 1:o + n)), &
                                  matmul(orbitals(:, first:last), claims))
            end associate
            gram = -matmul(lone, transpose(lone))
            do i = 1, m
               gram(i, i) = gram(i, i) + 1.0_dp
            end do
            allocate (values(m))
            call eigen(gram, values, error)
            if (error%has_error()) return
            bond = gram(:, m - size(to) + 1:)
            deallocate (values)
            seen = matmul(free_atom, bond)
            gram = matmul(transpose(seen), spread([(real(i, dp), i=1, size(seen, 1))], 2, &
                                                  size(seen, 2))*seen)
            allocate (values(size(to)))
            call eigen(gram, values, error)
            if (error%has_error()) return
            deallocate (values)
            bond = matmul(bond, gram)
            seen = matmul(seen, gram)
            do j = 1, size(to)
               if (dot_product([(real(i, dp), i=1, size(seen, 1))], seen(:, j)) < 0.0_dp) then
                  bond(:, j) = -bond(:, j)
               end if
            end do
         else
            bond = transpose(claims(to, :))
            bond = bond - matmul(lone, matmul(transpose(lone), bond))
         end if
         call orthonormalize(bond, NOT_ON_THE_ATOM, error)
         if (error%has_error()) return
         turn(:, to) = matmul(claims, bond)
      end do

      associate (first => this%n_inactive + 1, last => this%n_inactive + this%n_active)
         allocate (moved(size(orbitals, 1), this%n_active))
         call pic_gemm(orbitals(:, first:last), turn, moved)
         orbitals(:, first:last) = moved
      end associate
   end subroutine place

   subroutine orthonormalize(vectors, least, error)
      !! The orthonormal set closest to a set of vectors
      real(dp), intent(inout) :: vectors(:, :)
      real(dp), intent(in) :: least
         !! Eigenvalue of their overlap under which they span too little
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: gram(:, :), values(:), half(:, :)
      integer :: k, n

      n = size(vectors, 2)
      if (error%has_error() .or. n == 0) return
      gram = matmul(transpose(vectors), vectors)
      allocate (values(n))
      call eigen(gram, values, error)
      if (error%has_error()) return
      if (values(1) < least) then
         call error%set(ERROR_VALIDATION, "a lone pair or a bonding orbital has left the "// &
                        "atom it was on")
         return
      end if
      half = gram
      do k = 1, n
         half(:, k) = half(:, k)/sqrt(values(k))
      end do
      vectors = matmul(vectors, matmul(half, transpose(gram)))
   end subroutine orthonormalize

   subroutine asked_turn(this, density, turn, largest, error)
      !! What would make each atom's lone pairs its fullest natural orbitals
      class(atomic_partition_t), intent(in) :: this   !! After `seat`
      real(dp), intent(in) :: density(:, :)           !! (n_active, n_active)
      real(dp), allocatable, intent(out) :: turn(:, :)
         !! (n_active, n_active), antisymmetric: the rotation that turns them
         !! there, as `rotation_matrix` takes it. Between lone pairs and
         !! bonding orbitals of one atom, in radians.
      real(dp), intent(out) :: largest   !! Its largest element
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: block(:, :), values(:), out_of(:, :), into(:, :), along(:)
      integer, allocatable :: mine(:)
      real(dp) :: length
      integer :: a, i, k, m, n

      largest = 0.0_dp
      allocate (turn(this%n_active, this%n_active), source=0.0_dp)
      if (error%has_error()) return
      do a = 1, size(this%atoms%atomic_numbers)
         ! Its lone pairs come first in this list.
         mine = pack([(i, i=1, this%n_active)], this%home == a)
         n = size(mine)
         m = count(mine <= this%n_lone)
         if (m == 0 .or. m == n) cycle
         block = -density(mine, mine)
         allocate (values(n))
         call eigen(block, values, error)
         if (error%has_error()) return
         if (values(m + 1) - values(m) < LEAST_GAP) then
            call error%set(ERROR_VALIDATION, "the density on atom "//to_char(a)//" does "// &
                           "not tell its "//to_char(m)//" lone pairs from its bonding "// &
                           "orbitals: two of them hold the same number of electrons")
            return
         end if
         deallocate (values)
         ! The new space against the old one by its principal angles, each of
         ! which turns one lone pair into one bonding orbital.
         out_of = block(:m, :m)
         out_of = matmul(out_of, transpose(out_of))
         allocate (values(m))
         call eigen(out_of, values, error)
         if (error%has_error()) return
         into = matmul(block(m + 1:, :m), transpose(block(:m, :m)))
         ! Allocated for each atom. Assigned a product of another length and left
         ! to be reallocated, gfortran 13 kept the length of the atom before.
         allocate (along(n - m))
         do k = 1, m
            ! `block block^T` over the old lone pair is cos^2, and its part
            ! among the bonding orbitals is sin cos times their direction.
            along(:) = matmul(into, out_of(:, k))
            length = norm2(along)
            if (length <= tiny(1.0_dp)) cycle
            along(:) = along*(atan2(length, max(values(k), 0.0_dp))/length)
            do i = 1, m
               turn(mine(m + 1:), mine(i)) = turn(mine(m + 1:), mine(i)) + along*out_of(i, k)
            end do
         end do
         deallocate (values, along)
      end do
      turn = turn - transpose(turn)
      largest = maxval(abs(turn))
   end subroutine asked_turn

   subroutine turn_hybrids(this, orbitals, asked, error)
      !! Turn the lone pairs, by what is asked for now or by what the turns
      !! before say it will come to
      !!
      !! The density follows the lone pairs, so a turn changes what is asked for
      !! next: by a tenth to a third in small molecules, always in the same way.
      !! What is asked for is taken to be linear in the turns there have been,
      !! and the next one is where it would vanish (D. G. Anderson, J. ACM 12, 547
      !! (1965)).
      class(atomic_partition_t), intent(inout) :: this
      real(dp), intent(inout) :: orbitals(:, :)    !! (n_ao, n_mo)
      real(dp), intent(in) :: asked(:, :)          !! From `asked_turn`
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: rotation(:, :), moved(:, :), flat(:), step(:), changes(:, :)
      real(dp), allocatable :: gram(:, :), values(:), slope(:), weights(:)
      integer :: n, k, used

      if (error%has_error()) return
      n = size(asked)
      flat = reshape(asked, [n])
      if (.not. allocated(this%turns)) then
         allocate (this%turns(n, REMEMBERED), this%answers(n, REMEMBERED))
         this%n_turns = 0
      end if
      step = flat
      if (this%n_turns > 0) then
         ! `answers(:, k)` was asked for before `turns(:, k)` was made.
         used = this%n_turns
         allocate (changes(n, used), gram(used, used), values(used))
         do k = 1, used - 1
            changes(:, k) = this%answers(:, k + 1) - this%answers(:, k)
         end do
         changes(:, used) = flat - this%answers(:, used)
         gram = matmul(transpose(changes), changes)
         call eigen(gram, values, error)
         if (error%has_error()) return
         slope = matmul(matmul(flat, changes), gram)
         where (values > SAME_ANSWER*values(used))
            slope = slope/values
         else where
            slope = 0.0_dp
         end where
         weights = matmul(gram, slope)
         step = flat - matmul(this%turns(:, :used) + changes, weights)
         if (maxval(abs(step)) > MOST_AHEAD*maxval(abs(flat))) then
            step = flat
            this%n_turns = 0
         end if
      end if
      if (this%n_turns == REMEMBERED) then
         this%turns(:, :REMEMBERED - 1) = this%turns(:, 2:)
         this%answers(:, :REMEMBERED - 1) = this%answers(:, 2:)
         this%n_turns = REMEMBERED - 1
      end if
      this%n_turns = this%n_turns + 1
      this%turns(:, this%n_turns) = step
      this%answers(:, this%n_turns) = flat

      call rotation_matrix(reshape(step, shape(asked)), rotation)
      associate (first => this%n_inactive + 1, last => this%n_inactive + this%n_active)
         allocate (moved(size(orbitals, 1), this%n_active))
         call pic_gemm(orbitals(:, first:last), rotation, moved)
         orbitals(:, first:last) = moved
      end associate
   end subroutine turn_hybrids

   pure function excluded_gradient(this, rows, cols, gradient) result(largest)
      !! Largest slope of the energy along a rotation between a lone pair and a
      !! bonding orbital that is no parameter
      type(atomic_partition_t), intent(in) :: this   !! After `linearise`
      integer, intent(in) :: rows(:), cols(:)        !! As it was given
      real(dp), intent(in) :: gradient(:, :)         !! (n_mo, n_mo)
      real(dp) :: largest

      integer :: k

      largest = 0.0_dp
      do k = 1, size(rows)
         if (any(this%free == k)) cycle
         largest = max(largest, abs(gradient(rows(k), cols(k))))
      end do
   end function excluded_gradient

   subroutine linearise(this, orbitals, rows, cols, gradient, error)
      !! The constraint at some orbitals: `free`, `tangent`, `follow`, `bend`
      class(atomic_partition_t), intent(inout) :: this   !! After `seat`
      real(dp), intent(in) :: orbitals(:, :)     !! (n_ao, n_mo), as `keep` leaves them
      integer, intent(in) :: rows(:), cols(:)
         !! The rotations the energy depends on; parameter `k` is
         !! `kappa(rows(k), cols(k)) = 1 = -kappa(cols(k), rows(k))`
      real(dp), intent(in) :: gradient(:, :)
         !! (n_mo, n_mo), the energy's along each `kappa`
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: t(:, :), m(:, :, :), jacobian(:, :), drive(:, :), lambda(:, :)
      real(dp), allocatable :: w(:, :, :), one(:, :), two(:, :), h1(:, :), h2(:, :), half(:, :)
      real(dp), allocatable :: kappa(:, :)
      real(dp), allocatable :: cross(:, :)
      integer(default_int), allocatable :: pivots(:)
      integer(default_int) :: info
      integer, allocatable :: left(:), right(:), column(:), slaved(:)
      integer :: n_mo, n_atoms, n_pairs, n_free, a, i, j, k, l, x, y

      if (error%has_error()) return
      n_mo = size(orbitals, 2)
      n_atoms = size(this%atoms%atomic_numbers)
      allocate (t(n_mo, size(this%atoms%mixed, 2)), m(n_mo, n_mo, n_atoms))
      call pic_gemm(orbitals, this%atoms%mixed, t, transa="T")
      do a = 1, n_atoms
         associate (o => this%atoms%offset(a), n => this%atoms%count(a))
            if (n == 0) then
               m(:, :, a) = 0.0_dp
            else
               call pic_gemm(t(:, o + 1:o + n), t(:, o + 1:o + n), m(:, :, a), transb="T")
            end if
         end associate
      end do

      ! ---- pairs of active orbitals on two atoms, the constrained ones ----
      allocate (left(this%n_active**2), right(this%n_active**2))
      n_pairs = 0
      do j = 1, this%n_active
         do i = j + 1, this%n_active
            if (this%home(i) == this%home(j)) cycle
            n_pairs = n_pairs + 1
            left(n_pairs) = i + this%n_inactive
            right(n_pairs) = j + this%n_inactive
         end do
      end do
      left = left(:n_pairs)
      right = right(:n_pairs)
      this%violation = 0.0_dp
      do k = 1, n_pairs
         this%violation = max(this%violation, abs( &
                              m(left(k), right(k), this%home(left(k) - this%n_inactive)) - &
                              m(left(k), right(k), this%home(right(k) - this%n_inactive))))
      end do

      ! ---- which rotations are parameters, and which follow ----
      allocate (column(size(rows)), slaved(size(rows)))
      column = 0
      slaved = 0
      n_free = 0
      do k = 1, size(rows)
         i = rows(k) - this%n_inactive
         j = cols(k) - this%n_inactive
         if (min(i, j) >= 1 .and. max(i, j) <= this%n_active) then
            if (this%home(i) /= this%home(j)) then
               slaved(k) = findloc(left == max(i, j) + this%n_inactive .and. &
                                   right == min(i, j) + this%n_inactive, .true., 1)
               cycle
            end if
            if (this%natural_hybrids) cycle
         end if
         n_free = n_free + 1
         column(k) = n_free
      end do
      this%free = pack([(k, k=1, size(rows))], column > 0)

      ! ---- how the constrained pairs follow each parameter ----
      allocate (jacobian(n_pairs, n_pairs), drive(n_pairs, n_free), pivots(n_pairs))
      do l = 1, n_pairs
         do k = 1, n_pairs
            jacobian(k, l) = slope(k, left(l), right(l))
         end do
      end do
      do l = 1, n_free
         do k = 1, n_pairs
            drive(k, l) = -slope(k, rows(this%free(l)), cols(this%free(l)))
         end do
      end do
      call pic_getrf(jacobian, pivots, info)
      if (info /= 0) then
         call error%set(ERROR_VALIDATION, "the quasi-atomic orbitals of the active space "// &
                        "are not determined by it (info = "//to_char(int(info))//")")
         return
      end if
      if (n_free > 0) call pic_getrs(jacobian, pivots, drive, info=info)
      if (allocated(this%tangent)) deallocate (this%tangent)
      if (allocated(this%follow)) deallocate (this%follow)
      if (allocated(this%bend)) deallocate (this%bend)
      allocate (this%tangent(size(rows), n_free), source=0.0_dp)
      allocate (this%follow(this%n_active, this%n_active, n_free), source=0.0_dp)
      allocate (lambda(n_pairs, 1), source=0.0_dp)
      do k = 1, size(rows)
         if (column(k) > 0) this%tangent(k, column(k)) = 1.0_dp
         if (slaved(k) > 0) then
            x = 1
            if (rows(k) < cols(k)) x = -1
            this%tangent(k, :) = x*drive(slaved(k), :)
            lambda(slaved(k), 1) = x*gradient(rows(k), cols(k))
         end if
      end do
      do l = 1, n_free
         do k = 1, n_pairs
            i = left(k) - this%n_inactive
            j = right(k) - this%n_inactive
            if ((i <= this%n_lone) .neqv. (j <= this%n_lone)) cycle
            this%follow(i, j, l) = drive(k, l)
            this%follow(j, i, l) = -drive(k, l)
         end do
      end do

      ! ---- the curvature of the constraint ----
      call pic_getrs(jacobian, pivots, lambda, trans="T", info=info)
      allocate (w(n_mo, n_mo, n_atoms), source=0.0_dp)
      do k = 1, n_pairs
         i = left(k)
         j = right(k)
         x = this%home(i - this%n_inactive)
         y = this%home(j - this%n_inactive)
         w(i, j, x) = w(i, j, x) + 0.5_dp*lambda(k, 1)
         w(j, i, x) = w(j, i, x) + 0.5_dp*lambda(k, 1)
         w(i, j, y) = w(i, j, y) - 0.5_dp*lambda(k, 1)
         w(j, i, y) = w(j, i, y) - 0.5_dp*lambda(k, 1)
      end do
      ! `sum_A tr W^A R^T M^A R`, with `R = exp(k1) exp(k2)`, `k1` the rotations
      ! the energy depends on and `k2` those within subspaces, has the second
      ! order `[[M,k1],k1]/2 + [[M,k1],k2] + [[M,k2],k2]/2` inside the trace.
      allocate (h1(size(rows), n_free), h2(n_pairs, n_free), cross(n_pairs, n_free))
      allocate (half(n_free, n_free), this%bend(n_free, n_free))
      cross = 0.0_dp
      !$omp parallel do default(shared) schedule(dynamic) private(l, k, kappa, one, two)
      do l = 1, n_free
         allocate (kappa(n_mo, n_mo), one(n_mo, n_mo), two(n_mo, n_mo))
         kappa = 0.0_dp
         do k = 1, size(rows)
            kappa(rows(k), cols(k)) = this%tangent(k, l)
            kappa(cols(k), rows(k)) = -this%tangent(k, l)
         end do
         call bracket(kappa, one)
         kappa = 0.0_dp
         associate (first => this%n_inactive + 1, last => this%n_inactive + this%n_active)
            kappa(first:last, first:last) = this%follow(:, :, l)
         end associate
         call bracket(kappa, two)
         do k = 1, size(rows)
            h1(k, l) = one(cols(k), rows(k)) - one(rows(k), cols(k))
         end do
         do k = 1, n_pairs
            if ((left(k) - this%n_inactive <= this%n_lone) .neqv. &
                (right(k) - this%n_inactive <= this%n_lone)) then
               h2(k, l) = 0.0_dp
               cycle
            end if
            ! Both what the first set does with the second and half of what the
            ! second does with itself, whose transpose is the other half.
            h2(k, l) = one(right(k), left(k)) - one(left(k), right(k)) + &
                       0.5_dp*(two(right(k), left(k)) - two(left(k), right(k)))
         end do
         deallocate (kappa, one, two)
      end do
      !$omp end parallel do
      if (n_free == 0) return
      call pic_gemm(h1, this%tangent, half, transa="T", alpha=0.5_dp, beta=0.0_dp)
      call pic_gemm(h2, drive, half, transa="T", alpha=1.0_dp, beta=1.0_dp)
      this%bend = -(half + transpose(half))

   contains

      pure function slope(pair, p, q) result(derivative)
         !! `c` of one pair along `kappa(p, q) = 1 = -kappa(q, p)`
         integer, intent(in) :: pair, p, q
         real(dp) :: derivative

         integer :: row, col, mine, other

         row = left(pair)
         col = right(pair)
         mine = this%home(row - this%n_inactive)
         other = this%home(col - this%n_inactive)
         derivative = 0.0_dp
         if (q == col) derivative = derivative + m(row, p, mine) - m(row, p, other)
         if (p == col) derivative = derivative - m(row, q, mine) + m(row, q, other)
         if (row == p) derivative = derivative - m(q, col, mine) + m(q, col, other)
         if (row == q) derivative = derivative + m(p, col, mine) - m(p, col, other)
      end function slope

      subroutine bracket(rotation, commutator)
         !! `sum_A [W^A, [M^A, rotation]]`
         real(dp), intent(in) :: rotation(:, :)
         real(dp), intent(out) :: commutator(:, :)

         real(dp), allocatable :: inner(:, :), outer(:, :)
         integer :: atom

         allocate (inner(n_mo, n_mo), outer(n_mo, n_mo))
         commutator = 0.0_dp
         do atom = 1, n_atoms
            call pic_gemm(m(:, :, atom), rotation, inner)
            inner = inner + transpose(inner)
            call pic_gemm(w(:, :, atom), inner, outer)
            commutator = commutator + outer - transpose(outer)
         end do
      end subroutine bracket

   end subroutine linearise

   subroutine eigen(matrix, values, error)
      !! Eigenvectors in place of a symmetric matrix, and its eigenvalues,
      !! ascending
      real(dp), intent(inout) :: matrix(:, :)
      real(dp), intent(out) :: values(:)
      type(error_t), intent(inout) :: error

      integer :: info

      call pic_syev(matrix, values, jobz="V", uplo="U", info=info)
      if (info /= 0) then
         call error%set(ERROR_VALIDATION, "an atom's orbitals could not be diagonalized "// &
                        "(info = "//to_char(info)//")")
      end if
   end subroutine eigen

end module mqc_czt_atomic_partition
