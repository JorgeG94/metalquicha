!! Which lone pairs a restricted wave function has, where it does not say
module mqc_czt_lone_pair_space
   !! Quasi-atomic orbitals confined to occupation-restricted subspaces depend
   !! on the orbitals each subspace spans, and those need not be a property of
   !! the wave function. With at most one hole in the lone pairs of a diatomic
   !! molecule with a single bond, the same wave function lies in the spaces of
   !! a closed curve of partitions (`mqc_ormas_partition`). An orbital
   !! optimisation stops anywhere on it, at one energy, and the rows of the
   !! energy of formation differ by hartrees from one point to another.
   !!
   !! Of the partitions that hold the wave function, `settle_partition` takes
   !! the one whose confined quasi-atomic orbitals are the most atomic. That is
   !! the function the quasi-atomic orbitals themselves maximise, so the
   !! partition is chosen by what defines them, and where one of the partitions
   !! holds the freely localized orbitals it is the one found and the table is
   !! that of the free localization. A complete space holds every partition, and
   !! there the confinement has nothing to keep.
   !!
   !! A freedom of another kind is refused by name.
   use pic_types, only: dp
   use pic_blas_interfaces, only: pic_gemm
   use pic_lapack_interfaces, only: pic_syev
   use pic_io, only: to_char
   use mqc_error, only: error_t, ERROR_VALIDATION
   use mqc_czt_quao, only: quasi_atomic_orbitals, quao_result_t
   use mqc_ormas_ci, only: ormas_density_matrices
   use mqc_ormas_partition, only: partition_leak, carry_to_partition
   use mqc_ormas_space, only: ormas_space_t, describes_a_cas
   implicit none
   private

   public :: atomic_claims_t
   public :: settled_partition_t
   public :: settle_partition

   real(dp), parameter :: NO_LEAK = 1.0e-12_dp
      !! Squared norm per radian squared under which a rotation is said to leave
      !! the wave function in its space, and what an orbital may lack of two
      !! electrons and count as full. Rounding leaves 1e-15; in 23 partitions
      !! of 13 molecules that hold their wave function alone, the softest
      !! rotation takes out 3e-7.
   real(dp), parameter :: BLOCKED = 1.0e-8_dp
      !! Weight of a pair of holes in one orbital above which a full lone pair
      !! cannot turn towards it
   real(dp), parameter :: ARC_STEP = 0.05_dp
      !! Radians between two points looked at on the curve
   integer, parameter :: MAX_ARC_STEPS = 1000
   integer, parameter :: MAX_RESTORE = 30
      !! Newton steps back onto the curve. Three or four do.
   integer, parameter :: MAX_REFINE = 60
      !! Newton steps to the top of a maximum. Four or five do.
   real(dp), parameter :: ON_THE_CURVE = 1.0e-10_dp
      !! Radians the last step back onto the curve may have
   real(dp), parameter :: AT_THE_TOP = 1.0e-9_dp
      !! Slope of the atomic character, per radian, that is a maximum's
   real(dp), parameter :: SAME = 1.0e-9_dp
      !! Under this two characters, or two occupations, are equal
   real(dp), parameter :: SAME_POPULATION = 1.0e-6_dp
      !! Electrons on an atom under which two partitions describe one atom
   real(dp), parameter :: SHARED_ENOUGH = 0.7_dp
      !! Least squared overlap of the lone pairs of two partitions a wave
      !! function is carried between in one step

   character(len=*), parameter :: LOCALIZE_FREELY = "Localize over the complete "// &
                                  "valence space with properties.bonding_analysis."// &
                                  "restrict_localization: false, or close the lone "// &
                                  "pairs with keywords.mcscf.ormas.lone_pair_holes: 0."
      !! The two analyses that do not depend on the partition

   type :: atomic_claims_t
      !! What `quasi_atomic_orbitals` needs to know of the atoms
      integer, allocatable :: atomic_numbers(:)   !! (n_atoms)
      real(dp), allocatable :: mixed(:, :)        !! `< AO | A#a >`, (n_ao, n_mbs)
      integer, allocatable :: offset(:), count(:)
         !! (n_atoms), each atom's valence functions in the minimal basis
   end type atomic_claims_t

   type :: settled_partition_t
      !! What became of a partition
      logical :: complete = .false.
         !! The windows exclude no determinant: there is no partition to keep
      logical :: moved = .false.
         !! The wave function lies in others as well, and one was chosen
      real(dp) :: character_given = 0.0_dp, character = 0.0_dp
         !! Mean atomic character confined to the partition given, and to the
         !! one chosen
      real(dp), allocatable :: rotation(:, :)
         !! (n_active, n_active), the chosen partition's orbitals in the ones
         !! given, one per column; allocated when `moved`
      real(dp), allocatable :: ci(:)
         !! (n_determinants), the wave function in them; allocated when `moved`
   end type settled_partition_t

   type :: family_t
      !! The partitions of two subspaces with at most one hole in the first
      integer :: n_lone = 0, n_closed = 0, n_orbitals = 0
         !! Orbitals of the first subspace, those of them full in every
         !! determinant, which come first, and all
      real(dp), allocatable :: dm1(:, :)          !! In the orbitals given
      real(dp), allocatable :: holes(:, :, :, :)
         !! `sum_st <a_qt a_ps a+_rs a+_st>` at `(p, q, r, s)`, in them: the
         !! squared norm of the wave function with two electrons added. Zero
         !! over the lone pairs.
      real(dp), allocatable :: orbitals(:, :)     !! (n_ao, n_orbitals), them
   end type family_t

   type :: point_t
      !! One partition of the family
      real(dp), allocatable :: rotation(:, :)     !! As `settled_partition_t`
      real(dp), allocatable :: tangent(:, :)
         !! (bond orbitals, open lone pairs), where the curve goes, of norm one
      real(dp) :: character = 0.0_dp
      real(dp) :: slope = 0.0_dp                  !! Of `character` along `tangent`
      real(dp), allocatable :: population(:)      !! (n_atoms), valence electrons
   end type point_t

contains

   subroutine settle_partition(space, ci, orbitals, atoms, settled, error)
      !! The partition an analysis confined to subspaces is to use
      !!
      !! Neither `complete` nor `moved` comes back where the wave function has
      !! the partition given and no other near it, and nothing is changed.
      type(ormas_space_t), intent(in) :: space
      real(dp), intent(in) :: ci(:)            !! (space%n_determinants)
      real(dp), intent(in) :: orbitals(:, :)   !! (n_ao, n_active)
      type(atomic_claims_t), intent(in) :: atoms
      type(settled_partition_t), intent(out) :: settled
      type(error_t), intent(inout) :: error

      type(family_t) :: family
      type(point_t) :: start
      type(point_t), allocatable :: curve(:)
      real(dp), allocatable :: leak(:, :), values(:)
      integer :: i, k, n_free, n_curves

      if (error%has_error()) return
      if (describes_a_cas(space)) then
         settled%complete = .true.
         return
      end if

      n_free = 0
      do i = 1, space%n_subspaces
         do k = i + 1, space%n_subspaces
            call partition_leak(space, ci, i, k, leak, error)
            call eigen(leak, values, error)
            if (error%has_error()) return
            n_free = n_free + count(values < NO_LEAK)
         end do
      end do
      if (n_free == 0) return

      if (space%n_subspaces /= 2 .or. &
          space%max_electrons(1) /= 2*space%n_orbitals(1) .or. &
          space%min_electrons(1) /= 2*space%n_orbitals(1) - 1) then
         call refuse(n_free, error)
         return
      end if
      call open_family(space, ci, orbitals, family, start, error)
      call count_curves(family, start, n_free, n_curves, error)
      if (error%has_error() .or. n_curves == 0) return

      call trace_curve(family, atoms, start, curve, error)
      if (error%has_error()) return
      settled%character_given = curve(1)%character
      call take_the_most_atomic(family, atoms, space, ci, curve, settled, error)
   end subroutine settle_partition

   subroutine refuse(n_free, error)
      !! A wave function that lies in partitions there is no choosing between
      integer, intent(in) :: n_free   !! Rotations that leave it in its space
      type(error_t), intent(inout) :: error

      if (error%has_error()) return
      call error%set(ERROR_VALIDATION, "the wave function does not determine its "// &
                     "occupation-restricted subspaces: "//to_char(n_free)//" rotations "// &
                     "between orbitals of two of them leave it, and its energy, as they "// &
                     "are. Quasi-atomic orbitals confined to the subspaces, and every row "// &
                     "of the energy of formation, would depend on where the calculation "// &
                     "happened to stop. Localize over the complete valence space with "// &
                     "properties.bonding_analysis.restrict_localization: false, where "// &
                     "that space is small enough, or close the lone pairs with "// &
                     "keywords.mcscf.ormas.lone_pair_holes: 0.")
   end subroutine refuse

   subroutine open_family(space, ci, orbitals, family, start, error)
      !! The density matrices that say which partitions hold a wave function
      type(ormas_space_t), intent(in) :: space
      real(dp), intent(in) :: ci(:)
      real(dp), intent(in) :: orbitals(:, :)
      type(family_t), intent(out) :: family
      type(point_t), intent(out) :: start
         !! The partition given, its full lone pairs turned to the front
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: dm2(:, :, :, :), block(:, :), values(:)
      integer :: p, q, r, s, n

      if (error%has_error()) return
      call ormas_density_matrices(space, ci, family%dm1, dm2, error)
      if (error%has_error()) return
      n = space%n_active_orbitals
      family%n_orbitals = n
      family%n_lone = space%n_orbitals(1)
      family%orbitals = orbitals

      ! Normal ordering of a_qt a_ps a+_rs a+_st, summed over both spins.
      allocate (family%holes(n, n, n, n))
      associate (d => family%dm1, w => family%holes)
         do s = 1, n
            do r = 1, n
               do q = 1, n
                  do p = 1, n
                     w(p, q, r, s) = dm2(s, q, r, p)
                     if (p == r) w(p, q, r, s) = w(p, q, r, s) - 2.0_dp*d(s, q)
                     if (q == s) w(p, q, r, s) = w(p, q, r, s) - 2.0_dp*d(r, p)
                     if (p == s) w(p, q, r, s) = w(p, q, r, s) + d(r, q)
                     if (q == r) w(p, q, r, s) = w(p, q, r, s) + d(s, p)
                     if (p == r .and. q == s) w(p, q, r, s) = w(p, q, r, s) + 4.0_dp
                     if (p == s .and. q == r) w(p, q, r, s) = w(p, q, r, s) - 2.0_dp
                  end do
               end do
            end do
         end do
      end associate

      ! Fullest first
      block = -family%dm1(:family%n_lone, :family%n_lone)
      call eigen(block, values, error)
      if (error%has_error()) return
      family%n_closed = count(2.0_dp + values < NO_LEAK)
      allocate (start%rotation(n, n), source=0.0_dp)
      do p = 1, n
         start%rotation(p, p) = 1.0_dp
      end do
      start%rotation(:family%n_lone, :family%n_lone) = block
   end subroutine open_family

   subroutine count_curves(family, start, n_free, n_curves, error)
      !! Sort the free rotations, and refuse those there is no following
      !!
      !! A rotation of an open lone pair that costs nothing starts a curve. One
      !! of a full lone pair towards a bond orbital does not where that orbital
      !! can hold both holes: the lone pair would then have two, which shows in
      !! second order only.
      type(family_t), intent(in) :: family
      type(point_t), intent(in) :: start
      integer, intent(in) :: n_free
      integer, intent(out) :: n_curves   !! Zero or one
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: w(:, :, :, :), leak(:, :), values(:), towards(:, :)
      real(dp), allocatable :: bonds(:, :)
      real(dp) :: both
      integer :: a, b, c, d, y, n_bond, n_compatible

      n_curves = 0
      if (error%has_error()) return
      n_bond = family%n_orbitals - family%n_lone
      call rotated_holes(family, start%rotation, w)
      leak = open_leak(family, w)
      call eigen(leak, values, error)
      if (error%has_error()) return
      n_curves = count(values < NO_LEAK)

      allocate (towards(n_bond, n_bond), source=0.0_dp)
      do b = 1, n_bond
         do a = 1, n_bond
            do y = 1, family%n_lone
               towards(a, b) = towards(a, b) + &
                               w(family%n_lone + a, y, family%n_lone + b, y) + &
                               w(y, family%n_lone + a, y, family%n_lone + b)
            end do
         end do
      end do
      call eigen(towards, values, error)
      bonds = -family%dm1(family%n_lone + 1:, family%n_lone + 1:)
      n_compatible = count(values < NO_LEAK)
      both = 1.0_dp
      if (n_compatible > 0) then
         both = 0.0_dp
         associate (v => towards(:, 1), m => family%n_lone)
            do d = 1, n_bond
               do c = 1, n_bond
                  do b = 1, n_bond
                     do a = 1, n_bond
                        both = both + v(a)*v(b)*v(c)*v(d)*w(m + a, m + b, m + c, m + d)
                     end do
                  end do
               end do
            end do
         end associate
      end if
      call eigen(bonds, values, error)
      if (error%has_error()) return

      if (n_curves > 1 .or. any(2.0_dp + values < NO_LEAK) .or. &
          (family%n_closed > 0 .and. (n_compatible > 1 .or. both < BLOCKED)) .or. &
          n_free /= n_curves + family%n_closed*n_compatible) call refuse(n_free, error)
   end subroutine count_curves

   subroutine rotated_holes(family, rotation, w)
      !! `family%holes` in the orbitals of a partition
      type(family_t), intent(in) :: family
      real(dp), intent(in) :: rotation(:, :)
      real(dp), allocatable, intent(out) :: w(:, :, :, :)

      real(dp), allocatable :: before(:, :), after(:, :)
      integer :: n, turn

      n = family%n_orbitals
      before = reshape(family%holes, [n, n**3])
      allocate (after(n**3, n))
      ! Each product turns the index it acted on to the back.
      do turn = 1, 4
         call pic_gemm(before, rotation, after, transa="T")
         before = reshape(after, [n, n**3])
      end do
      w = reshape(before, [n, n, n, n])
   end subroutine rotated_holes

   pure function open_leak(family, w) result(leak)
      !! `partition_leak` over the open lone pairs, from the pairs of holes
      type(family_t), intent(in) :: family
      real(dp), intent(in) :: w(:, :, :, :)   !! From `rotated_holes`
      real(dp), allocatable :: leak(:, :)
         !! Bond orbitals times open lone pairs, bond orbitals fastest

      integer :: l, m, b, c, y, n_bond, n_open, row, column, lone

      lone = family%n_lone
      n_bond = family%n_orbitals - lone
      n_open = lone - family%n_closed
      allocate (leak(n_bond*n_open, n_bond*n_open), source=0.0_dp)
      do m = family%n_closed + 1, lone
         do c = 1, n_bond
            column = c + (m - family%n_closed - 1)*n_bond
            do l = family%n_closed + 1, lone
               do b = 1, n_bond
                  row = b + (l - family%n_closed - 1)*n_bond
                  leak(row, column) = w(lone + b, m, l, lone + c) + w(m, lone + b, lone + c, l)
                  if (l /= m) cycle
                  do y = 1, lone
                     leak(row, column) = leak(row, column) + &
                                         w(lone + b, y, lone + c, y) + w(y, lone + b, y, lone + c)
                  end do
               end do
            end do
         end do
      end do
      leak = 0.5_dp*(leak + transpose(leak))
   end function open_leak

   subroutine turn(family, rotation, kappa)
      !! Rotate the open lone pairs towards the bond orbitals by `kappa`
      type(family_t), intent(in) :: family
      real(dp), intent(inout) :: rotation(:, :)
      real(dp), intent(in) :: kappa(:, :)   !! (bond orbitals, open lone pairs)

      real(dp), allocatable :: generator(:, :), term(:, :), next(:, :), overlap(:, :)
      integer :: k, i, n

      n = family%n_orbitals
      allocate (generator(n, n), source=0.0_dp)
      associate (c => family%n_closed, m => family%n_lone)
         generator(m + 1:, c + 1:m) = kappa
         generator(c + 1:m, m + 1:) = -transpose(kappa)
      end associate
      term = rotation
      allocate (next(n, n), overlap(n, n))
      do k = 1, 30
         call pic_gemm(term, generator, next)
         term = next/real(k, dp)
         rotation = rotation + term
         if (maxval(abs(term)) < epsilon(1.0_dp)) exit
      end do
      ! What rounding took of the orthogonality, given back
      call pic_gemm(rotation, rotation, overlap, transa="T")
      overlap = -0.5_dp*overlap
      do i = 1, n
         overlap(i, i) = overlap(i, i) + 1.5_dp
      end do
      call pic_gemm(rotation, overlap, next)
      rotation = next
   end subroutine turn

   subroutine land(family, point, along, error)
      !! Bring a partition onto the curve, and find where that goes from there
      type(family_t), intent(in) :: family
      type(point_t), intent(inout) :: point   !! `rotation` in, and `tangent` out
      real(dp), intent(in), optional :: along(:, :)
         !! (n_orbitals, n_orbitals), a direction from `ambient` that `tangent`
         !! is not to go against
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: w(:, :, :, :), leak(:, :), values(:), slope(:), step(:)
      integer :: attempt, b, l, y, i, n_bond, n_open

      if (error%has_error()) return
      associate (lone => family%n_lone, closed => family%n_closed)
         n_bond = family%n_orbitals - lone
         n_open = lone - closed
         allocate (slope(n_bond*n_open))
         do attempt = 1, MAX_RESTORE
            call rotated_holes(family, point%rotation, w)
            leak = open_leak(family, w)
            call eigen(leak, values, error)
            if (error%has_error()) return
            slope = 0.0_dp
            do l = 1, n_open
               do b = 1, n_bond
                  i = b + (l - 1)*n_bond
                  do y = 1, lone
                     slope(i) = slope(i) + w(closed + l, y, lone + b, y) + &
                                w(y, closed + l, y, lone + b)
                  end do
               end do
            end do
            ! Across the curve only: along it, which is the first, is free.
            step = 0.0_dp*slope
            do i = 2, size(values)
               step = step - leak(:, i)*dot_product(leak(:, i), slope)/values(i)
            end do
            point%tangent = reshape(leak(:, 1), [n_bond, n_open])
            if (maxval(abs(step)) < 1.0e-13_dp) exit
            call turn(family, point%rotation, reshape(step, [n_bond, n_open]))
         end do
      end associate
      if (maxval(abs(step)) > ON_THE_CURVE) then
         call error%set(ERROR_VALIDATION, "the partitions that hold this wave function "// &
                        "could not be followed: a step along them does not come back to "// &
                        "one. "//LOCALIZE_FREELY)
         return
      end if
      if (.not. present(along)) return
      if (sum(along*ambient(family, point)) < 0.0_dp) point%tangent = -point%tangent
   end subroutine land

   function ambient(family, point) result(direction)
      !! A point's tangent in the orbitals given, `sum_bl |b> t_bl <l|`
      type(family_t), intent(in) :: family
      type(point_t), intent(in) :: point
      real(dp), allocatable :: direction(:, :)

      associate (u => point%rotation, c => family%n_closed, m => family%n_lone)
         direction = matmul(matmul(u(:, m + 1:), point%tangent), transpose(u(:, c + 1:m)))
      end associate
   end function ambient

   function lone_projector(family, point) result(projector)
      !! The projector on a point's open lone pairs, in the orbitals given
      type(family_t), intent(in) :: family
      type(point_t), intent(in) :: point
      real(dp), allocatable :: projector(:, :)

      associate (l => point%rotation(:, family%n_closed + 1:family%n_lone))
         projector = matmul(l, transpose(l))
      end associate
   end function lone_projector

   subroutine measure(family, atoms, point, error)
      !! The atomic character of the orbitals confined to a point's partition,
      !! its slope along the curve and the atoms' populations
      type(family_t), intent(in) :: family
      type(atomic_claims_t), intent(in) :: atoms
      type(point_t), intent(inout) :: point
      type(error_t), intent(inout) :: error

      type(quao_result_t) :: quao
      type(error_t) :: not_divided
      real(dp), allocatable :: rotated(:, :), projection(:, :), pull(:, :), own(:), density(:, :)
      logical :: starved
      integer :: i, a, b, l, n

      if (error%has_error()) return
      n = family%n_orbitals
      point%character = 0.0_dp
      point%slope = 0.0_dp
      point%population = [(0.0_dp, a=1, size(atoms%count))]
      allocate (rotated(size(family%orbitals, 1), n), density(n, n))
      call pic_gemm(family%orbitals, point%rotation, rotated)
      density = matmul(transpose(point%rotation), matmul(family%dm1, point%rotation))
      call quasi_atomic_orbitals(atoms%atomic_numbers, rotated, family%n_lone, atoms%mixed, &
                                 atoms%offset, atoms%count, quao, not_divided, &
                                 valence_density=density, &
                                 subspaces=[1, family%n_lone + 1], starved=starved)
      ! A partition that cannot be divided among the atoms is no candidate.
      if (not_divided%has_error() .or. starved) return
      point%character = quao%atomic_character
      do i = 1, n
         associate (at => point%population(quao%atom_of(i)))
            at = at + quao%population_bond_order(i, i)
         end associate
      end do

      ! A maximum already of every rotation inside a subspace, so along the
      ! curve the character changes as if the orbitals went with it rigidly.
      allocate (projection(n, size(atoms%mixed, 2)), pull(n, n), own(n))
      call pic_gemm(rotated, atoms%mixed, projection, transa="T")
      pull = 0.0_dp
      do i = 1, n
         associate (x => quao%to_valence_internal(:, i), &
                    s => projection(:, atoms%offset(quao%atom_of(i)) + 1: &
                                    atoms%offset(quao%atom_of(i)) &
                                    + atoms%count(quao%atom_of(i))))
            own = matmul(s, matmul(x, s))
            do l = 1, n
               pull(:, l) = pull(:, l) + own*x(l)
            end do
         end associate
      end do
      do l = 1, size(point%tangent, 2)
         do b = 1, size(point%tangent, 1)
            point%slope = point%slope + 2.0_dp/real(n, dp)*point%tangent(b, l)* &
                          (pull(family%n_lone + b, family%n_closed + l) - &
                           pull(family%n_closed + l, family%n_lone + b))
         end do
      end do
   end subroutine measure

   subroutine trace_curve(family, atoms, start, curve, error)
      !! The partitions that hold the wave function, at even steps all the way round
      type(family_t), intent(in) :: family
      type(atomic_claims_t), intent(in) :: atoms
      type(point_t), intent(in) :: start
      type(point_t), allocatable, intent(out) :: curve(:)   !! The first is `start`
      type(error_t), intent(inout) :: error

      type(point_t), allocatable :: seen(:)
      type(point_t) :: point
      real(dp), allocatable :: first_direction(:, :), first_projector(:, :), away(:, :)
      real(dp), allocatable :: along(:, :)
      real(dp) :: ahead, was_ahead
      integer :: k

      if (error%has_error()) return
      allocate (seen(MAX_ARC_STEPS))
      point = start
      call land(family, point, error=error)
      call measure(family, atoms, point, error)
      if (error%has_error()) return
      seen(1) = point
      first_direction = ambient(family, point)
      first_projector = lone_projector(family, point)
      was_ahead = 0.0_dp
      do k = 2, MAX_ARC_STEPS
         along = ambient(family, point)
         call turn(family, point%rotation, ARC_STEP*point%tangent)
         call land(family, point, along, error)
         if (error%has_error()) return
         away = lone_projector(family, point) - first_projector
         ahead = sum(away*first_direction)
         if (was_ahead < 0.0_dp .and. ahead >= 0.0_dp .and. &
             norm2(away) < 3.0_dp*ARC_STEP) then
            curve = seen(1:k - 1)
            return
         end if
         was_ahead = ahead
         call measure(family, atoms, point, error)
         if (error%has_error()) return
         seen(k) = point
      end do
      call error%set(ERROR_VALIDATION, "the partitions that hold this wave function do "// &
                     "not close to a curve in "//to_char(MAX_ARC_STEPS)//" steps, so the "// &
                     "most atomic of them is not known. "//LOCALIZE_FREELY)
   end subroutine trace_curve

   subroutine climb(family, atoms, point, curvature, error)
      !! From a point of the curve to the maximum of the character beside it
      type(family_t), intent(in) :: family
      type(atomic_claims_t), intent(in) :: atoms
      type(point_t), intent(inout) :: point
      real(dp), intent(in) :: curvature   !! An estimate of it there, negative
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: along(:, :)
      real(dp) :: step, slope, bend
      integer :: k

      if (error%has_error()) return
      bend = min(curvature, -1.0e-4_dp)
      do k = 1, MAX_REFINE
         step = -point%slope/bend
         step = sign(min(abs(step), 0.5_dp*ARC_STEP), step)
         if (abs(step) < 1.0e-13_dp) exit
         slope = point%slope
         along = ambient(family, point)
         call turn(family, point%rotation, step*point%tangent)
         call land(family, point, along, error)
         call measure(family, atoms, point, error)
         if (error%has_error()) return
         if (abs(step) > 1.0e-6_dp) bend = min((point%slope - slope)/step, -1.0e-4_dp)
      end do
      if (abs(point%slope) > AT_THE_TOP) then
         call error%set(ERROR_VALIDATION, "of the partitions that hold this wave "// &
                        "function the most atomic could not be found: the atoms' "// &
                        "claims on the orbitals change where it should be. "// &
                        LOCALIZE_FREELY)
      end if
   end subroutine climb

   subroutine take_the_most_atomic(family, atoms, space, ci, curve, settled, error)
      !! The highest maximum on the curve, and the wave function carried there
      !!
      !! Two maxima are equally high where both hold the freely localized
      !! orbitals and differ in which of an atom's they call its bond. The one
      !! with the fuller lone pairs is taken then.
      type(family_t), intent(in) :: family
      type(atomic_claims_t), intent(in) :: atoms
      type(ormas_space_t), intent(in) :: space
      real(dp), intent(in) :: ci(:)
      type(point_t), intent(in) :: curve(:)
      type(settled_partition_t), intent(inout) :: settled
      type(error_t), intent(inout) :: error

      type(point_t) :: point, best
      real(dp) :: filled, best_filled, curvature
      integer :: k, before, after, best_at
      logical :: tied

      if (error%has_error()) return
      best_at = 0
      best_filled = 0.0_dp
      tied = .false.
      do k = 1, size(curve)
         before = modulo(k - 2, size(curve)) + 1
         after = modulo(k, size(curve)) + 1
         if (curve(k)%character < curve(before)%character .or. &
             curve(k)%character < curve(after)%character) cycle
         if (curve(k)%character <= 0.0_dp) cycle
         point = curve(k)
         curvature = (curve(after)%character + curve(before)%character &
                      - 2.0_dp*point%character)/ARC_STEP**2
         call climb(family, atoms, point, curvature, error)
         if (error%has_error()) return
         filled = lone_occupation(family, point)
         if (best_at > 0) then
            if (point%character < best%character - SAME) cycle
            if (point%character < best%character + SAME) then
               if (filled < best_filled - SAME) cycle
               if (filled < best_filled + SAME) then
                  ! The same maximum met from two points, or its mirror image
                  tied = tied .or. any(abs(point%population - best%population) &
                                       > SAME_POPULATION)
                  cycle
               end if
            end if
         end if
         best = point
         best_filled = filled
         best_at = k
         tied = .false.
      end do
      if (best_at == 0 .or. tied) then
         call error%set(ERROR_VALIDATION, "this wave function lies in many partitions, "// &
                        "and two of them are the most atomic alike and give the atoms "// &
                        "different electrons, so the lone pairs are not determined. "// &
                        LOCALIZE_FREELY)
         return
      end if

      call carry_along(space, ci, curve, best_at, best, settled%ci, error)
      if (error%has_error()) return
      settled%moved = .true.
      settled%character = best%character
      settled%rotation = best%rotation
   end subroutine take_the_most_atomic

   function lone_occupation(family, point) result(occupation)
      !! The electrons in a point's lone pairs
      type(family_t), intent(in) :: family
      type(point_t), intent(in) :: point
      real(dp) :: occupation

      associate (l => point%rotation(:, :family%n_lone))
         occupation = sum(l*matmul(family%dm1, l))
      end associate
   end function lone_occupation

   subroutine carry_along(space, ci, curve, at, last, carried, error)
      !! The wave function at `last`, beside `curve(at)`, by way of the curve
      !!
      !! In as few steps as have lone pairs enough in common: every point on
      !! the way holds the wave function, so every step is exact.
      type(ormas_space_t), intent(in) :: space
      real(dp), intent(in) :: ci(:)
      type(point_t), intent(in) :: curve(:)
      integer, intent(in) :: at
      type(point_t), intent(in) :: last
      real(dp), allocatable, intent(out) :: carried(:)
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: here(:, :), there(:, :), moved(:)
      integer :: k, i, step, n_steps, n

      if (error%has_error()) return
      n = space%n_active_orbitals
      carried = ci
      allocate (here(n, n), source=0.0_dp)
      do i = 1, n
         here(i, i) = 1.0_dp
      end do
      ! The shorter way round
      step = 1
      n_steps = at - 1
      if (2*n_steps > size(curve)) then
         step = -1
         n_steps = size(curve) - n_steps
      end if
      do k = 1, n_steps + 1
         if (k <= n_steps) then
            there = curve(modulo(step*k, size(curve)) + 1)%rotation
         else
            there = last%rotation
         end if
         if (k <= n_steps) then
            if (shared(here, there) > SHARED_ENOUGH) cycle
         end if
         call carry_to_partition(space, matmul(transpose(here), there), carried, moved, error)
         if (error%has_error()) return
         call move_alloc(moved, carried)
         here = there
      end do

   contains

      function shared(one, other) result(least)
         !! The least any lone pair of one partition has in the other's
         real(dp), intent(in) :: one(:, :), other(:, :)
         real(dp) :: least

         real(dp), allocatable :: cross(:, :), values(:)

         associate (m => space%n_orbitals(1))
            cross = matmul(transpose(one(:, :m)), other(:, :m))
         end associate
         cross = matmul(transpose(cross), cross)
         call eigen(cross, values, error)
         least = 0.0_dp
         if (.not. error%has_error()) least = values(1)
      end function shared

   end subroutine carry_along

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
                        "lone pairs could not be diagonalized (info = "//to_char(info)//")")
      end if
   end subroutine eigen

end module mqc_czt_lone_pair_space
