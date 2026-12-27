!! Which lone pairs a restricted wave function has, where it does not say
module mqc_czt_lone_pair_space
   !! A wave function can lie in the spaces of several partitions into
   !! occupation-restricted subspaces, at one energy, and quasi-atomic orbitals
   !! confined to the subspaces depend on which is used.
   !!
   !! `settle_partition` takes the partition whose confined quasi-atomic
   !! orbitals are the most atomic. Where one holds the freely localized
   !! orbitals it is the one found, and the orbitals are those.
   !!
   !! What it can list is this:
   !!
   !! - *two holes, two bond orbitals, one hole in the lone pairs*, which is a
   !!   single bond between two atoms: one or two closed families of partitions,
   !!   each followed all round.
   !! - *images of the partition under sign changes of natural orbitals*, whatever
   !!   its windows and however many subspaces it has. Reflections and an
   !!   inversion are of this kind. A rotation that mixes degenerate natural
   !!   orbitals, as a threefold axis has, is not.
   !!
   !! Any other freedom is refused by name, and so are two partitions that are
   !! as atomic as each other and give the atoms different electrons.
   ! The rows of the energy of formation can be hartrees apart from one partition
   ! to another. The atomic character is the function the quasi-atomic orbitals
   ! themselves maximise.
   !
   ! With two holes the wave function is a symmetric matrix `M` over pairs of
   ! holes, and a partition holds it where `l.M l' = 0` for all its lone pairs.
   ! `M` has two eigenvalues of either sign, or fewer, and the lone pairs are its
   ! null vectors and a plane in the rest: one of the two closed families of
   ! planes a quadric has. Both are followed, and they run into one where an
   ! eigenvalue vanishes.
   !
   ! A sign change that leaves the two-particle density as it is takes a
   ! partition that holds the wave function to another. So the mirror image of
   ! lone pairs that lean to one side is found.
   !
   ! TODO(mqc): an isolated partition no such sign change leads to is not found,
   ! and the table is then that of the one given, without a word.
   use pic_types, only: dp, int64
   use pic_blas_interfaces, only: pic_gemm
   use pic_lapack_interfaces, only: pic_syev
   use pic_io, only: to_char
   use mqc_error, only: error_t, ERROR_VALIDATION
   use mqc_physical_constants, only: PI
   use mqc_ci_transform, only: scatter_restricted_ci, MAX_RECTANGLE
   use mqc_davidson, only: tall_store
   use mqc_determinants, only: n_strings
   use mqc_czt_quao, only: quasi_atomic_orbitals, quao_result_t
   use mqc_ormas_ci, only: ormas_density_matrices
   use mqc_ormas_partition, only: partition_leak, carry_to_partition
   use mqc_ormas_space, only: ormas_space_t
   implicit none
   private

   public :: atomic_claims_t
   public :: settled_partition_t
   public :: settle_partition
   public :: rests_on_convergence

   real(dp), parameter :: NO_LEAK = 1.0e-12_dp
      !! Squared norm per radian squared under which a rotation is said to leave
      !! the wave function in its space, and squared norm outside a partition
      !! under which that is said to hold it.
   ! Rounding leaves 1e-15; in 23 partitions of 13 molecules the softest
   ! rotation takes out 3e-7.
   real(dp), parameter :: SYMMETRIC = 1.0e-6_dp
      !! How far a matrix of two holes may be from a singlet's
   real(dp), parameter :: FAINT = 1.0e-8_dp
      !! An eigenvalue of that matrix whose sign may be rounding's
   real(dp), parameter :: SMALLEST = 1.0e-24_dp
      !! What a vanishing one is raised to, for its root to be divided by
   integer, parameter :: EVEN_POINTS = 128
      !! Partitions looked at around each closed family
   integer, parameter :: HALVINGS = 40
      !! How often the distance to a quarter turn is halved for more of them.
   ! Where two eigenvalues are small, nearly all of the family is one
   ! partition and the rest passes in a small angle about these.
   integer, parameter :: MAX_BISECTIONS = 200
   real(dp), parameter :: FLAT = 1.0e-15_dp
      !! Slope of the character, per radian, that is rounding's
   real(dp), parameter :: EXACTLY = 1.0e-10_dp
      !! How far an occupation may be from two, or from none, and be that
   real(dp), parameter :: NOT_ZERO = 1.0e-6_dp
      !! An element of the two-particle density a symmetry has to respect.
   ! What convergence leaves of one that should vanish is under 1e-8; water
   ! with one hole, whose wave function leans to one side, has 1e-4.
   integer, parameter :: MAX_SIGNS = 31       !! Orbitals whose signs fit an integer
   integer, parameter :: MAX_PATTERNS = 256   !! Symmetries looked at, or twice that
   real(dp), parameter :: SAME = 1.0e-9_dp
      !! Under this two characters, or two occupations, are equal
   real(dp), parameter :: SAME_POPULATION = 1.0e-4_dp
      !! Electrons on an atom under which two partitions describe one atom.
   ! The two families of a pair of holes all but meet where an eigenvalue is
   ! small, and orbitals converged to 1e-6 hold the point apart by 1e-5.
   real(dp), parameter :: SAME_PARTITION = 1.0e-4_dp
      !! Distance of two projectors on the lone pairs under which they are one

   real(dp), parameter :: FAINT_LOW = 1.0e-10_dp, FAINT_HIGH = 5.0e-4_dp
      !! Between these the fourth eigenvalue of a normalised pair of holes makes
      !! the rows depend on how the orbitals were converged.
   ! F2 and Cl2 in STO-3G from five starts at 1e-8: 0.01 to 0.4 millihartree
   ! between them, and under 0.01 on either side of it.

   character(len=*), parameter :: LOCALIZE_FREELY = "Localize over the complete "// &
                                  "valence space with properties.bonding_analysis."// &
                                  "restrict_localization: false, where that space is "// &
                                  "small enough, or close the lone pairs with "// &
                                  "keywords.mcscf.ormas.lone_pair_holes: 0."
      !! The two analyses that do not depend on the partition

   type :: atomic_claims_t
      !! What `quasi_atomic_orbitals` needs to know of the atoms
      integer, allocatable :: atomic_numbers(:)   !! (n_atoms)
      real(dp), allocatable :: mixed(:, :)        !! `< AO | A#a >`, (n_ao, n_mbs)
      integer, allocatable :: offset(:), count(:)
         !! (n_atoms), each atom's valence functions in the minimal basis
   contains
      procedure :: destroy => atomic_claims_destroy
   end type atomic_claims_t

   type :: settled_partition_t
      !! What became of a partition
      logical :: moved = .false.
         !! The wave function lies in others as well, and one was chosen
      real(dp) :: faint = 0.0_dp
         !! Modulus of the fourth eigenvalue of a normalised pair of holes, on
         !! which a second family of partitions rests; zero for any other state
      logical :: holds_free = .false.
         !! The one chosen holds the freely localized orbitals
      real(dp) :: character_given = 0.0_dp, character = 0.0_dp
         !! Mean atomic character confined to the partition given, and to the
         !! one chosen
      real(dp), allocatable :: rotation(:, :)
         !! (n_active, n_active), the chosen partition's orbitals in the ones
         !! given, one per column; allocated when `moved`
      real(dp), allocatable :: ci(:)
         !! (n_determinants), the wave function in them; allocated when `moved`
      logical :: unproven = .false.
         !! `ci` is the vector given, because the complete space was too large
         !! to expand the wave function by, and is the wave function only if the
         !! sign change that leads to the partition leaves it alone. The one- and
         !! two-particle densities say so. That the vector solves the CI over the
         !! orbitals chosen is for the caller to see.
   contains
      procedure :: destroy => settled_partition_destroy
   end type settled_partition_t

   type :: judge_t
      !! What a partition's orbitals are judged by
      integer :: n_lone = 0                       !! Orbitals of the first subspace
      integer, allocatable :: first(:)            !! Where each subspace starts
      real(dp), allocatable :: dm1(:, :)          !! In the orbitals given
      real(dp), allocatable :: orbitals(:, :)     !! (n_ao, n_active), them
      type(atomic_claims_t) :: atoms
      real(dp) :: free = 0.0_dp                   !! Atomic character, not confined
   contains
      procedure :: destroy => judge_destroy
   end type judge_t

   type :: point_t
      !! One partition
      real(dp), allocatable :: rotation(:, :)     !! As `settled_partition_t`
      real(dp) :: character = 0.0_dp
         !! Zero where the partition cannot be divided among the atoms
      real(dp) :: filled = 0.0_dp                 !! Electrons in its lone pairs
      real(dp), allocatable :: population(:)      !! (n_atoms), valence electrons
      real(dp), allocatable :: pull(:, :)
         !! (bond orbitals, lone pairs), the character's gradient over the
         !! rotations of a lone pair towards a bond orbital
   contains
      procedure :: destroy => point_destroy
   end type point_t

   type :: planes_t
      !! The lone pairs a matrix of two holes allows
      real(dp), allocatable :: null_space(:, :)   !! (n, n - 4), in all of them
      real(dp) :: p(2) = 0.0_dp, q(2) = 0.0_dp
         !! Moduli of the eigenvalues of one sign, and of the other, which has
         !! the smallest of the four
      real(dp), allocatable :: vp(:, :), vq(:, :)   !! (n, 2), their vectors
      real(dp) :: faint = 0.0_dp   !! The smallest of the four, as it was read
   contains
      procedure :: destroy => planes_destroy
   end type planes_t

contains

   subroutine atomic_claims_destroy(this)
      !! Give back what is held of the atoms
      class(atomic_claims_t), intent(inout) :: this

      if (allocated(this%atomic_numbers)) deallocate (this%atomic_numbers)
      if (allocated(this%mixed)) deallocate (this%mixed)
      if (allocated(this%offset)) deallocate (this%offset)
      if (allocated(this%count)) deallocate (this%count)
   end subroutine atomic_claims_destroy

   subroutine settled_partition_destroy(this)
      !! Give back the chosen partition; it counts as not `moved` after it
      class(settled_partition_t), intent(inout) :: this

      if (allocated(this%rotation)) deallocate (this%rotation)
      if (allocated(this%ci)) deallocate (this%ci)
      this%moved = .false.
   end subroutine settled_partition_destroy

   subroutine judge_destroy(this)
      !! Give back the orbitals and densities held to judge by
      class(judge_t), intent(inout) :: this

      if (allocated(this%first)) deallocate (this%first)
      if (allocated(this%dm1)) deallocate (this%dm1)
      if (allocated(this%orbitals)) deallocate (this%orbitals)
      call this%atoms%destroy()
      this%n_lone = 0
   end subroutine judge_destroy

   subroutine point_destroy(this)
      !! Give back what one partition holds
      class(point_t), intent(inout) :: this

      if (allocated(this%rotation)) deallocate (this%rotation)
      if (allocated(this%population)) deallocate (this%population)
      if (allocated(this%pull)) deallocate (this%pull)
   end subroutine point_destroy

   subroutine planes_destroy(this)
      !! Give back the vectors
      class(planes_t), intent(inout) :: this

      if (allocated(this%null_space)) deallocate (this%null_space)
      if (allocated(this%vp)) deallocate (this%vp)
      if (allocated(this%vq)) deallocate (this%vq)
   end subroutine planes_destroy

   subroutine settle_partition(space, ci, orbitals, atoms, settled, error, largest)
      !! The partition an analysis confined to subspaces is to use
      !!
      !! `moved` comes back false where the wave function is not known to have
      !! another partition, or the one given is the most atomic already.
      type(ormas_space_t), intent(in) :: space
      real(dp), intent(in) :: ci(:)            !! (space%n_determinants)
      real(dp), intent(in) :: orbitals(:, :)   !! (n_ao, n_active)
      type(atomic_claims_t), intent(in) :: atoms
      type(settled_partition_t), intent(out) :: settled
      type(error_t), intent(inout) :: error
      integer(int64), intent(in), optional :: largest
         !! Determinants of a complete space the wave function may be written
         !! out over; `MAX_RECTANGLE` if absent, and less in the unit tests

      type(judge_t) :: judge
      type(planes_t) :: planes
      type(point_t) :: given
      type(point_t), allocatable :: candidates(:)
      real(dp), allocatable :: dm2(:, :, :, :), leak(:, :), values(:)
      logical :: is_family, one_hole, too_large
      integer(int64) :: most
      integer :: i, k, n_free

      if (error%has_error()) return
      one_hole = space%n_subspaces == 2 .and. &
                 space%max_electrons(1) == 2*space%n_orbitals(1) .and. &
                 space%min_electrons(1) == 2*space%n_orbitals(1) - 1
      is_family = .false.
      if (one_hole) call open_planes(space, ci, planes, is_family, error)
      if (error%has_error()) return

      if (.not. is_family) then
         n_free = 0
         do i = 1, space%n_subspaces
            do k = i + 1, space%n_subspaces
               call partition_leak(space, ci, i, k, leak, error)
               call eigen(leak, values, error)
               if (error%has_error()) return
               n_free = n_free + count(values < NO_LEAK)
            end do
         end do
         if (n_free > 0) then
            call error%set(ERROR_VALIDATION, "the wave function does not determine its "// &
                           "occupation-restricted subspaces: "//to_char(n_free)// &
                           " rotations between orbitals of two of them leave it, and its "// &
                           "energy, as they are. Quasi-atomic orbitals confined to the "// &
                           "subspaces, and every row of the energy of formation, would "// &
                           "depend on where the calculation happened to stop. "// &
                           LOCALIZE_FREELY)
            return
         end if
      end if

      call ormas_density_matrices(space, ci, judge%dm1, dm2, error)
      if (error%has_error()) return
      judge%n_lone = space%n_orbitals(1)
      judge%first = space%first_orbital
      judge%orbitals = orbitals
      judge%atoms = atoms
      given%rotation = identity(space%n_active_orbitals)
      call measure(judge, given)
      call measure_free(judge)
      if (is_family) then
         settled%faint = planes%faint
         call follow_planes(judge, planes, candidates, error)
      else
         call find_images(judge, dm2, candidates, error)
      end if
      if (error%has_error()) return
      most = MAX_RECTANGLE
      if (present(largest)) most = largest
      ! In floating point: the product of two counts of strings overflows.
      too_large = real(n_strings(space%n_active_orbitals, space%n_alpha), dp)* &
                  real(n_strings(space%n_active_orbitals, space%n_beta), dp) > real(most, dp)
      call take_the_most_atomic(space, ci, judge, given,.not. is_family, candidates, &
                                too_large .and. .not. is_family, settled, error)
      call judge%destroy()
      call planes%destroy()
      call given%destroy()
   end subroutine settle_partition

   pure function rests_on_convergence(settled, atomic_lone_pairs) result(rests)
      !! Whether the rows of a chosen partition move with the convergence of the
      !! orbitals by more than that itself, for its nearness to a second family
      type(settled_partition_t), intent(in) :: settled
      logical, intent(in) :: atomic_lone_pairs
         !! The orbitals were optimised with every lone pair held to one atom
      logical :: rests

      rests = settled%faint > FAINT_LOW .and. settled%faint < FAINT_HIGH
      ! What moves the rows is which partition of a family is the most atomic.
      ! Held to their atoms, the orbitals given are the freely localized ones to
      ! first order: the constraint says so, and nothing is left to choose. The
      ! character alone does not tell. It is second order in the orbitals, so
      ! one that agrees to 1e-9 leaves them, and the rows, 3e-5 apart. Nor would
      ! the constraint be enough if the state could be one the hybrids leave;
      ! `run_czt_casscf` tries that before it calls them converged. F2 in 6-31G
      ! from 1.41 to 2.50 Angstrom: 0.012 millihartree at the most between
      ! thresholds of 1e-5 and 1e-8, confined or free.
      if (atomic_lone_pairs .and. settled%holds_free) rests = .false.
   end function rests_on_convergence

   subroutine open_planes(space, ci, planes, is_family, error)
      !! Whether a wave function is a singlet pair of holes, and its matrix
      type(ormas_space_t), intent(in) :: space   !! With one hole at most in the first
      real(dp), intent(in) :: ci(:)
      type(planes_t), intent(out) :: planes
      logical, intent(out) :: is_family
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: whole(:, :), pair(:, :), values(:), vectors(:, :)
      integer, allocatable :: order(:), positive(:), negative(:)
      logical, allocatable :: left(:)
      integer :: n, p, q, k

      is_family = .false.
      n = space%n_active_orbitals
      if (n < 4 .or. n - space%n_orbitals(1) /= 2 .or. space%n_alpha /= n - 1 .or. &
          space%n_beta /= n - 1) return
      call scatter_restricted_ci(space, ci, whole, error)
      if (error%has_error()) return
      ! The string without orbital p is number n + 1 - p in ascending order, and
      ! taking the electron out of the full shell has the sign (-1)^p.
      allocate (pair(n, n))
      do q = 1, n
         do p = 1, n
            pair(p, q) = whole(n + 1 - p, n + 1 - q)*(-1.0_dp)**(p + q)
         end do
      end do
      if (maxval(abs(pair - transpose(pair))) > SYMMETRIC) return
      vectors = 0.5_dp*(pair + transpose(pair))
      call eigen(vectors, values, error)
      if (error%has_error()) return

      allocate (order(n), left(n))
      left = .true.
      do k = 1, n
         order(k) = maxloc(abs(values), 1, mask=left)
         left(order(k)) = .false.
      end do
      ! Two of either sign, for a plane over which the matrix vanishes to
      ! exist. That one does is known, so a sign too faint to read is the one
      ! that is missing.
      allocate (positive(0), negative(0))
      do k = 1, 4
         associate (at => order(k))
            if (abs(values(at)) > FAINT) then
               if (values(at) > 0.0_dp) positive = [positive, at]
               if (values(at) < 0.0_dp) negative = [negative, at]
            end if
         end associate
      end do
      do k = 1, 4
         if (abs(values(order(k))) > FAINT) cycle
         if (size(positive) < 2) then
            positive = [positive, order(k)]
         else
            negative = [negative, order(k)]
         end if
      end do
      if (size(positive) /= 2 .or. size(negative) /= 2) return
      if (any(positive == order(4))) then
         call swap(positive, negative)
      end if
      planes%p = max(abs(values(positive)), SMALLEST)
      planes%q = max(abs(values(negative)), SMALLEST)
      planes%vp = vectors(:, positive)
      planes%vq = vectors(:, negative)
      planes%null_space = vectors(:, order(5:))
      planes%faint = abs(values(order(4)))
      is_family = .true.

   contains

      subroutine swap(one, other)
         !! Each list in the other's place
         integer, allocatable, intent(inout) :: one(:), other(:)

         integer, allocatable :: held(:)

         held = one
         one = other
         other = held
      end subroutine swap

   end subroutine open_planes

   subroutine plane_at(planes, family, angle, rotation, turning, error)
      !! One partition of a family, and how its lone pairs move with the angle
      !!
      !! With `y_j = v_j/sqrt(q_j) + sum_a R_ja u_a/sqrt(p_a)` for the two
      !! eigenvectors `v` of one sign and `u` of the other, `y_i.M y_j = 0` for
      !! every orthogonal `R`: the rotations are one family of planes and the
      !! reflections the other.
      ! Written from the side that has the smallest eigenvalue nothing cancels
      ! when that vanishes.
      type(planes_t), intent(in) :: planes
      integer, intent(in) :: family            !! 1 or -1, the determinant of `R`
      real(dp), intent(in) :: angle
      real(dp), allocatable, intent(out) :: rotation(:, :)
         !! (n, n), lone pairs first
      real(dp), allocatable, intent(out) :: turning(:, :)
         !! (bond orbitals, lone pairs), the rotation of the one towards the
         !! other per radian of `angle`
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: y(:, :), dy(:, :), projector(:, :), values(:), held(:, :)
      real(dp) :: r(2, 2), dr(2, 2), metric(2, 2), inverse(2, 2)
      real(dp) :: length
      integer :: n, n_lone, j, a

      n = size(planes%vp, 1)
      n_lone = n - 2
      r = reshape([cos(angle), family*sin(angle), -sin(angle), family*cos(angle)], [2, 2])
      dr = reshape([-sin(angle), family*cos(angle), -cos(angle), -family*sin(angle)], [2, 2])
      allocate (y(n, 2), dy(n, 2))
      do j = 1, 2
         y(:, j) = planes%vq(:, j)/sqrt(planes%q(j))
         dy(:, j) = 0.0_dp
         do a = 1, 2
            y(:, j) = y(:, j) + r(j, a)*planes%vp(:, a)/sqrt(planes%p(a))
            dy(:, j) = dy(:, j) + dr(j, a)*planes%vp(:, a)/sqrt(planes%p(a))
         end do
         length = norm2(y(:, j))
         y(:, j) = y(:, j)/length
         dy(:, j) = dy(:, j)/length
      end do
      metric = matmul(transpose(y), y)
      inverse = reshape([metric(2, 2), -metric(2, 1), -metric(1, 2), metric(1, 1)], [2, 2])/ &
                (metric(1, 1)*metric(2, 2) - metric(1, 2)*metric(2, 1))

      projector = -matmul(matmul(y, inverse), transpose(y)) &
                  - matmul(planes%null_space, transpose(planes%null_space))
      call eigen(projector, values, error)
      if (error%has_error()) return
      call move_alloc(projector, rotation)
      held = matmul(transpose(y), rotation(:, :n_lone))
      turning = matmul(matmul(matmul(transpose(rotation(:, n_lone + 1:)), dy), inverse), held)
   end subroutine plane_at

   subroutine follow_planes(judge, planes, candidates, error)
      !! The maxima of the atomic character over both families of partitions
      type(judge_t), intent(in) :: judge
      type(planes_t), intent(in) :: planes
      type(point_t), allocatable, intent(out) :: candidates(:)
      type(error_t), intent(inout) :: error

      type(point_t) :: point
      real(dp), allocatable :: angle(:), height(:), slope(:)
      integer :: family, k, n, before, after

      if (error%has_error()) return
      allocate (candidates(0))
      angle = angles_to_look_at()
      n = size(angle)
      allocate (height(n), slope(n))
      do family = 1, -1, -2
         do k = 1, n
            call look(family, angle(k), point, slope(k))
            if (error%has_error()) return
            height(k) = point%character
         end do
         do k = 1, n
            before = modulo(k - 2, n) + 1
            after = modulo(k, n) + 1
            if (height(k) <= 0.0_dp .or. height(k) < height(before) .or. &
                height(k) < height(after)) cycle
            call climb(family, angle(k) - modulo(angle(k) - angle(before), 2.0_dp*PI), &
                       angle(k), angle(k) + modulo(angle(after) - angle(k), 2.0_dp*PI), &
                       slope(k), point)
            if (error%has_error()) return
            candidates = [candidates, point]
         end do
      end do

   contains

      subroutine look(family, angle, point, slope)
         !! The partition at an angle, judged
         integer, intent(in) :: family
         real(dp), intent(in) :: angle
         type(point_t), intent(out) :: point
         real(dp), intent(out) :: slope   !! Of the character, per radian

         real(dp), allocatable :: turning(:, :)

         slope = 0.0_dp
         call plane_at(planes, family, angle, point%rotation, turning, error)
         if (error%has_error()) return
         call measure(judge, point)
         if (allocated(point%pull)) slope = sum(point%pull*turning)
      end subroutine look

      subroutine climb(family, before, at, after, slope_at, point)
         !! The maximum between two points on either side of a higher one
         integer, intent(in) :: family
         real(dp), intent(in) :: before, at, after, slope_at
         type(point_t), intent(out) :: point

         real(dp) :: low, high, slope_low, slope_high, middle, slope
         integer :: k

         ! The slope at the highest point says on which side the top is.
         low = merge(at, before, slope_at > 0.0_dp)
         high = merge(after, at, slope_at > 0.0_dp)
         call look(family, low, point, slope_low)
         call look(family, high, point, slope_high)
         call look(family, at, point, slope)
         if (error%has_error()) return
         if (.not. (slope_low > 0.0_dp .and. slope_high < 0.0_dp)) return
         do k = 1, MAX_BISECTIONS
            ! The secant's guess, or half the interval where it is no guess
            middle = low + (high - low)*slope_low/(slope_low - slope_high)
            if (modulo(k, 3) == 0 .or. middle <= low .or. middle >= high) then
               middle = 0.5_dp*(low + high)
            end if
            if (middle <= low .or. middle >= high) exit
            call look(family, middle, point, slope)
            if (error%has_error()) return
            if (slope > 0.0_dp) then
               low = middle
               slope_low = slope
            else
               high = middle
               slope_high = slope
            end if
            if (min(slope_low, -slope_high) < FLAT) exit
         end do
         call look(family, merge(low, high, slope_low < -slope_high), point, slope)
      end subroutine climb

   end subroutine follow_planes

   function angles_to_look_at() result(angle)
      !! Even steps around the circle, and ever smaller ones about each quarter
      real(dp), allocatable :: angle(:)   !! Ascending, in [0, 2 pi)

      real(dp) :: held, offset
      integer :: k, quarter, i, j

      angle = [(2.0_dp*PI*k/EVEN_POINTS, k=0, EVEN_POINTS - 1)]
      do quarter = 0, 3
         offset = 2.0_dp*PI/EVEN_POINTS
         do k = 1, HALVINGS
            offset = 0.5_dp*offset
            angle = [angle, modulo(0.5_dp*PI*quarter + offset, 2.0_dp*PI), &
                     modulo(0.5_dp*PI*quarter - offset, 2.0_dp*PI)]
         end do
      end do
      do i = 2, size(angle)
         held = angle(i)
         j = i - 1
         do while (j >= 1)
            if (angle(j) <= held) exit
            angle(j + 1) = angle(j)
            j = j - 1
         end do
         angle(j + 1) = held
      end do
   end function angles_to_look_at

   subroutine find_images(judge, dm2, candidates, error)
      !! The partition given under the sign changes that leave the wave function
      !!
      !! Over natural orbitals, a sign for each. Every element of the
      !! two-particle density that is not zero says that the product of its four
      !! signs is one: a system of equations over two elements. A symmetry that
      !! mixes natural orbitals is not among its solutions.
      type(judge_t), intent(in) :: judge
      real(dp), intent(in) :: dm2(:, :, :, :)   !! In the orbitals given
      type(point_t), allocatable, intent(out) :: candidates(:)
      type(error_t), intent(inout) :: error

      type(point_t) :: point
      real(dp), allocatable :: natural(:, :), occupation(:), d(:, :, :, :), sign_of(:)
      integer, allocatable :: equation(:), solutions(:)
      logical, allocatable :: moves(:)
      integer :: n, p, q, r, t, k, i, bit, row

      allocate (candidates(0))
      if (error%has_error()) return
      n = size(judge%dm1, 1)
      if (n > MAX_SIGNS) return
      natural = judge%dm1
      call eigen(natural, occupation, error)
      if (error%has_error()) return
      ! A full or an empty orbital changes sign for nothing.
      moves = occupation > EXACTLY .and. occupation < 2.0_dp - EXACTLY
      call rotated_tensor(dm2, natural, d)

      ! Gauss elimination, a row for each leading bit
      allocate (equation(0:n - 1), source=0)
      do t = 1, n
         do r = 1, n
            do q = 1, n
               do p = 1, n
                  if (abs(d(p, q, r, t)) < NOT_ZERO) cycle
                  row = 0
                  do i = 1, 4
                     k = merge(merge(p, q, i == 1), merge(r, t, i == 3), i <= 2)
                     if (moves(k)) row = ieor(row, ibset(0, k - 1))
                  end do
                  do bit = n - 1, 0, -1
                     if (.not. btest(row, bit)) cycle
                     if (equation(bit) == 0) then
                        equation(bit) = row
                        exit
                     end if
                     row = ieor(row, equation(bit))
                  end do
               end do
            end do
         end do
      end do
      solutions = solved()

      allocate (sign_of(n))
      do k = 1, size(solutions)
         do i = 1, n
            sign_of(i) = merge(-1.0_dp, 1.0_dp, btest(solutions(k), i - 1))
         end do
         point%rotation = matmul(natural*spread(sign_of, 1, n), transpose(natural))
         if (is_known(point%rotation)) cycle
         call measure(judge, point)
         candidates = [candidates, point]
      end do

   contains

      function solved() result(patterns)
         !! The patterns of changed signs that satisfy every equation
         integer, allocatable :: patterns(:)

         integer :: bit, k, held

         patterns = [0]
         ! A bit no equation leads with is free, and one that leads is settled
         ! by the bits below it.
         do bit = 0, n - 1
            if (.not. moves(bit + 1)) cycle
            if (equation(bit) == 0) then
               if (size(patterns) >= MAX_PATTERNS) cycle
               patterns = [patterns, ibset(patterns, bit)]
            else
               do k = 1, size(patterns)
                  held = iand(patterns(k), equation(bit))
                  if (mod(popcnt(held), 2) == 1) patterns(k) = ibset(patterns(k), bit)
               end do
            end if
         end do
      end function solved

      logical function is_known(rotation) result(known)
         !! Whether this is the partition given, or one of those already found
         real(dp), intent(in) :: rotation(:, :)

         integer :: k

         known = distance(rotation, identity(n), judge%first) < SAME_PARTITION
         do k = 1, size(candidates)
            if (known) return
            known = distance(rotation, candidates(k)%rotation, judge%first) < SAME_PARTITION
         end do
      end function is_known

   end subroutine find_images

   subroutine rotated_tensor(tensor, rotation, rotated)
      !! A two-particle density in other orbitals
      real(dp), intent(in) :: tensor(:, :, :, :)
      real(dp), intent(in) :: rotation(:, :)   !! The other orbitals, one per column
      real(dp), allocatable, intent(out) :: rotated(:, :, :, :)

      real(dp), allocatable :: before(:, :), after(:, :)
      integer :: n, turn

      n = size(tensor, 1)
      before = reshape(tensor, [n, n**3])
      allocate (after(n**3, n))
      ! Each product turns the index it acted on to the back.
      do turn = 1, 4
         call pic_gemm(before, rotation, after, transa="T")
         before = reshape(after, [n, n**3])
      end do
      rotated = reshape(before, [n, n, n, n])
   end subroutine rotated_tensor

   pure function distance(one, other, first) result(length)
      !! Between the projectors on the subspaces of two partitions, the largest
      real(dp), intent(in) :: one(:, :), other(:, :)   !! Their rotations
      integer, intent(in) :: first(:)                  !! Where each subspace starts
      real(dp) :: length

      integer :: k, lo, hi

      length = 0.0_dp
      do k = 1, size(first)
         lo = first(k)
         hi = size(one, 2)
         if (k < size(first)) hi = first(k + 1) - 1
         length = max(length, norm2(matmul(one(:, lo:hi), transpose(one(:, lo:hi))) - &
                                    matmul(other(:, lo:hi), transpose(other(:, lo:hi)))))
      end do
   end function distance

   subroutine measure(judge, point)
      !! The atomic character of the orbitals confined to a partition, its
      !! gradient over the rotations out of it, and the atoms' populations
      type(judge_t), intent(in) :: judge
      type(point_t), intent(inout) :: point   !! `rotation` in, the rest out

      type(quao_result_t) :: quao
      type(error_t) :: not_divided
      real(dp), allocatable :: rotated(:, :), projection(:, :), pull(:, :), own(:), density(:, :)
      logical :: starved
      integer :: i, a, l, n, m

      n = size(point%rotation, 1)
      m = judge%n_lone
      point%character = 0.0_dp
      point%population = [(0.0_dp, a=1, size(judge%atoms%count))]
      if (allocated(point%pull)) deallocate (point%pull)
      allocate (rotated(size(judge%orbitals, 1), n))
      call pic_gemm(judge%orbitals, point%rotation, rotated)
      density = matmul(transpose(point%rotation), matmul(judge%dm1, point%rotation))
      point%filled = sum([(density(i, i), i=1, m)])
      call quasi_atomic_orbitals(judge%atoms%atomic_numbers, rotated, m, judge%atoms%mixed, &
                                 judge%atoms%offset, judge%atoms%count, quao, not_divided, &
                                 valence_density=density, subspaces=judge%first, &
                                 starved=starved)
      ! A partition that cannot be divided among the atoms is no candidate.
      if (not_divided%has_error() .or. starved) return
      point%character = quao%atomic_character
      do i = 1, n
         associate (at => point%population(quao%atom_of(i)))
            at = at + quao%population_bond_order(i, i)
         end associate
      end do

      ! A maximum already of every rotation inside a subspace, so towards
      ! another partition the character changes as if the orbitals went rigidly.
      allocate (projection(n, size(judge%atoms%mixed, 2)), pull(n, n), own(n))
      call pic_gemm(rotated, judge%atoms%mixed, projection, transa="T")
      pull = 0.0_dp
      do i = 1, n
         associate (x => quao%to_valence_internal(:, i), &
                    s => projection(:, judge%atoms%offset(quao%atom_of(i)) + 1: &
                                    judge%atoms%offset(quao%atom_of(i)) &
                                    + judge%atoms%count(quao%atom_of(i))))
            own = matmul(s, matmul(x, s))
            do l = 1, n
               pull(:, l) = pull(:, l) + own*x(l)
            end do
         end associate
      end do
      point%pull = 2.0_dp/real(n, dp)*(pull(m + 1:, :m) - transpose(pull(:m, m + 1:)))
   end subroutine measure

   subroutine measure_free(judge)
      !! The atomic character with nothing confined, which no partition exceeds
      type(judge_t), intent(inout) :: judge

      type(quao_result_t) :: quao
      type(error_t) :: not_divided

      call quasi_atomic_orbitals(judge%atoms%atomic_numbers, judge%orbitals, judge%n_lone, &
                                 judge%atoms%mixed, judge%atoms%offset, judge%atoms%count, &
                                 quao, not_divided)
      if (.not. not_divided%has_error()) judge%free = quao%atomic_character
   end subroutine measure_free

   subroutine take_the_most_atomic(space, ci, judge, given, is_candidate, candidates, &
                                   by_sign_change, settled, error)
      !! The highest of the candidates, and the wave function carried there
      !!
      !! Several are equally high where they hold the freely localized orbitals
      !! and differ in which of an atom's they call its bond. The orbitals are
      !! the same ones then, and the fuller lone pairs are taken, as they are
      !! where two partitions that do not hold them happen to be level.
      type(ormas_space_t), intent(in) :: space
      real(dp), intent(in) :: ci(:)
      type(judge_t), intent(in) :: judge
      type(point_t), intent(in) :: given
      logical, intent(in) :: is_candidate
         !! `given` is one of them. Not where the candidates are the maxima of a
         !! family it is somewhere on.
      type(point_t), intent(in) :: candidates(:)
      logical, intent(in) :: by_sign_change
         !! The complete space is too large, and the candidates are images of the
         !! partition given under sign changes
      type(settled_partition_t), intent(inout) :: settled
      type(error_t), intent(inout) :: error

      type(point_t) :: best
      real(dp) :: height, filled
      integer :: k
      logical :: tied

      settled%character_given = given%character
      settled%character = given%character
      settled%holds_free = given%character > judge%free - SAME
      if (size(candidates) == 0) return
      height = maxval(candidates%character)
      if (is_candidate) height = max(height, given%character)
      if (height <= 0.0_dp) return
      filled = maxval(candidates%filled, mask=candidates%character > height - SAME)
      if (is_candidate .and. given%character > height - SAME) filled = max(filled, given%filled)

      ! The one given, where it is as good as any.
      if (is_candidate .and. fits(given)) then
         best = given
      else
         do k = 1, size(candidates)
            if (fits(candidates(k))) exit
         end do
         best = candidates(k)
      end if
      tied = .false.
      do k = 1, size(candidates)
         if (.not. fits(candidates(k))) cycle
         tied = tied .or. any(abs(candidates(k)%population - best%population) > SAME_POPULATION)
      end do
      if (tied) then
         call error%set(ERROR_VALIDATION, "this wave function lies in several partitions, "// &
                        "and two of them are the most atomic alike and give the atoms "// &
                        "different electrons, so the lone pairs are not determined. "// &
                        LOCALIZE_FREELY//" Orbitals converged loosely can make two of "// &
                        "one: a tighter keywords.mcscf.orbital_convergence tells.")
         return
      end if
      settled%character = best%character
      settled%holds_free = best%character > judge%free - SAME
      if (is_candidate .and. fits(given)) return

      if (by_sign_change) then
         ! `S` changes the signs, `S psi` is `psi` or its negative, and the
         ! orbitals `S phi` have `S psi` for the coefficients that `phi` has
         ! `psi` for. So those are the coefficients there too.
         allocate (settled%ci, mold=ci)
         call tall_store(ci, settled%ci)
         settled%unproven = .true.
      else
         call carry_to_partition(space, best%rotation, ci, settled%ci, error)
      end if
      if (error%has_error()) then
         call error%add_context("a tighter keywords.mcscf.orbital_convergence may help")
         return
      end if
      settled%moved = .true.
      settled%rotation = best%rotation

   contains

      pure function fits(point) result(good)
         !! As atomic as any, and as full as any of those
         type(point_t), intent(in) :: point
         logical :: good

         good = point%character > height - SAME .and. point%filled > filled - SAME
      end function fits

   end subroutine take_the_most_atomic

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

   subroutine eigen(matrix, values, error)
      !! Eigenvalues, ascending, and the vectors in place of the matrix
      real(dp), allocatable, intent(inout) :: matrix(:, :)
      real(dp), allocatable, intent(out) :: values(:)
      type(error_t), intent(inout) :: error

      integer :: info

      if (error%has_error()) return
      allocate (values(size(matrix, 1)))
      if (size(values) == 0) return
      call pic_syev(matrix, values, jobz="V", uplo="U", info=info)
      if (info /= 0) then
         call error%set(ERROR_VALIDATION, "a matrix of the restricted wave function's "// &
                        "partitions could not be diagonalized (info = "//to_char(info)//")")
      end if
   end subroutine eigen

end module mqc_czt_lone_pair_space
