!! A restricted wave function in more than one partition
module test_mqc_ormas_partition
   !! `mqc_ormas_partition` against the complete space, where a rotation is a
   !! product of matrices of minors and an orbital outside a window is there to
   !! be seen.
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use pic_types, only: dp, int64
   use mqc_error, only: error_t
   use mqc_ormas_space, only: ormas_space_t, build_ormas_space
   use mqc_ormas_partition, only: partition_leak, carry_to_partition
   use mqc_ci_transform, only: string_rotation_matrix, transform_ci_vector, &
                               scatter_restricted_ci, gather_restricted_ci
   use mqc_czt_lone_pair_space, only: atomic_claims_t, settled_partition_t, settle_partition
   use mqc_czt_integrals, only: czt_molecule_t, build_czt_molecule
   use mqc_czt_rhf, only: rhf_result_t, run_czt_rhf
   use mqc_czt_bonding, only: choose_partition, valence_wavefunction_t
   implicit none
   private

   public :: collect_mqc_ormas_partition_tests

   real(dp), parameter :: TOL = 1.0e-12_dp

contains

   subroutine collect_mqc_ormas_partition_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      testsuite = [ &
                  new_unittest("leak_is_what_leaves_the_space", leak_is_what_leaves_the_space), &
                  new_unittest("hole_pair_moves_along_its_cone", hole_pair_moves_along_its_cone), &
                  new_unittest("other_partition_is_refused", other_partition_is_refused), &
                  new_unittest("both_families_lead_to_one_partition", &
                               both_families_lead_to_one_partition), &
                  new_unittest("mirror_image_is_refused", mirror_image_is_refused), &
                  new_unittest("a_sign_change_needs_no_complete_space", &
                               a_sign_change_needs_no_complete_space), &
                  new_unittest("full_bond_orbital_is_refused", full_bond_orbital_is_refused), &
                  new_unittest("what_is_not_proven_is_solved_again", &
                               what_is_not_proven_is_solved_again) &
                  ]
   end subroutine collect_mqc_ormas_partition_tests

   function scrambled(n, seed) result(vector)
      !! Numbers with no pattern in them, normalised, the same on every machine
      integer, intent(in) :: n
      real(dp), intent(in) :: seed
      real(dp) :: vector(n)

      integer :: i

      vector = [(sin(seed*real(i, dp)**2 + real(i, dp)), i=1, n)]
      vector = vector/norm2(vector)
   end function scrambled

   function rotation_by(kappa) result(rotation)
      !! `exp(kappa)` of an antisymmetric matrix
      real(dp), intent(in) :: kappa(:, :)
      real(dp), allocatable :: rotation(:, :)

      real(dp), allocatable :: term(:, :)
      integer :: k, i

      allocate (rotation(size(kappa, 1), size(kappa, 1)), source=0.0_dp)
      do i = 1, size(kappa, 1)
         rotation(i, i) = 1.0_dp
      end do
      term = rotation
      do k = 1, 60
         term = matmul(term, kappa)/real(k, dp)
         rotation = rotation + term
      end do
   end function rotation_by

   subroutine in_the_complete_space(space, rotation, flat, rectangle, err)
      !! A restricted vector over rotated orbitals, with nothing cut off
      type(ormas_space_t), intent(in) :: space
      real(dp), intent(in) :: rotation(:, :), flat(:)
      real(dp), allocatable, intent(out) :: rectangle(:, :)
      type(error_t), intent(inout) :: err

      real(dp), allocatable :: whole(:, :), alpha(:, :), beta(:, :)

      call scatter_restricted_ci(space, flat, whole, err)
      call string_rotation_matrix(rotation, space%n_alpha, alpha, err)
      call string_rotation_matrix(rotation, space%n_beta, beta, err)
      call transform_ci_vector(alpha, beta, whole, rectangle, err)
   end subroutine in_the_complete_space

   subroutine leak_is_what_leaves_the_space(error)
      !! The quadratic form against a small rotation made in the complete space
      type(error_type), allocatable, intent(out) :: error

      real(dp), parameter :: STEP = 1.0e-3_dp
      integer, parameter :: SIZES(3) = [2, 2, 1], FIRST(3) = [1, 3, 5]
      type(ormas_space_t) :: space
      type(error_t) :: err
      real(dp), allocatable :: flat(:), leak(:, :), kappa(:, :), rectangle(:, :), kept(:), x(:)
      real(dp) :: outside
      integer :: i, k, l, b, way

      ! A window with an edge on either side
      call build_ormas_space(FIRST, 5, 3, 3, [2, 1, 0], [4, 3, 1], space, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      flat = scrambled(int(space%n_determinants), 0.37_dp)
      do i = 1, 2
         do k = i + 1, 3
            call partition_leak(space, flat, i, k, leak, err)
            call check(error,.not. err%has_error(), err%get_message())
            if (allocated(error)) return
            x = scrambled(size(leak, 1), 0.71_dp)
            allocate (kappa(5, 5), source=0.0_dp)
            do l = 1, SIZES(i)
               do b = 1, SIZES(k)
                  associate (p => FIRST(k) + b - 1, q => FIRST(i) + l - 1, &
                             value => x(b + (l - 1)*SIZES(k)))
                     kappa(p, q) = value
                     kappa(q, p) = -value
                  end associate
               end do
            end do
            ! Both ways, which leaves an error of the fourth order.
            outside = 0.0_dp
            do way = -1, 1, 2
               call in_the_complete_space(space, rotation_by(way*STEP*kappa), flat, &
                                          rectangle, err)
               call gather_restricted_ci(space, rectangle, kept, err)
               call check(error,.not. err%has_error(), err%get_message())
               if (allocated(error)) return
               outside = outside + 0.5_dp*(sum(rectangle**2) - sum(kept**2))/STEP**2
            end do
            call check(error, dot_product(x, matmul(leak, x)), outside, thr=1.0e-5_dp, &
                       more="what a rotation takes out of the space")
            if (allocated(error)) return
            deallocate (kappa)
         end do
      end do
   end subroutine leak_is_what_leaves_the_space

   subroutine pair_of_holes(space, flat, partners, err)
      !! Four electrons in three orbitals, at most one hole in the first
      !!
      !! `M = [0, a, 0; a, b, 0; 0, 0, c]` as the matrix of the two holes.
      !! `partners` is a rotation to another orbital with `l.M l = 0`.
      type(ormas_space_t), intent(out) :: space
      real(dp), allocatable, intent(out) :: flat(:)
      real(dp), intent(out) :: partners(3, 3)
      type(error_t), intent(inout) :: err

      real(dp), parameter :: A = 0.2_dp, B = -0.1_dp, C = 0.9_dp
      real(dp) :: holes(3, 3), ci(3, 3), l(3), v(3)
      integer :: p, q

      call build_ormas_space([1, 2], 3, 2, 2, [1, 2], [2, 3], space, err)
      if (err%has_error()) return
      holes = reshape([0.0_dp, A, 0.0_dp, A, B, 0.0_dp, 0.0_dp, 0.0_dp, C], [3, 3])
      holes = holes/norm2(holes)
      ! The string without orbital p is number 4 - p in ascending order, and
      ! taking the electron out of the full shell has the sign (-1)^p.
      do q = 1, 3
         do p = 1, 3
            ci(4 - p, 4 - q) = holes(p, q)*(-1.0_dp)**(p + q)
         end do
      end do
      call gather_restricted_ci(space, ci, flat, err)

      ! 2 a x y + b y^2 + c z^2 = 0 at y = -0.3, z = 0.2
      l = [(-B*0.09_dp - C*0.04_dp)/(2.0_dp*A*(-0.3_dp)), -0.3_dp, 0.2_dp]
      l = l/norm2(l)
      ! The reflection that takes the first orbital there
      v = l
      v(1) = v(1) - 1.0_dp
      do q = 1, 3
         do p = 1, 3
            partners(p, q) = -2.0_dp*v(p)*v(q)/dot_product(v, v)
            if (p == q) partners(p, q) = partners(p, q) + 1.0_dp
         end do
      end do
   end subroutine pair_of_holes

   subroutine hole_pair_moves_along_its_cone(error)
      !! Hydrogen fluoride's sigma electrons in the abstract
      type(error_type), allocatable, intent(out) :: error

      type(ormas_space_t) :: space
      type(error_t) :: err
      real(dp), allocatable :: flat(:), carried(:), rectangle(:, :), kept(:), leak(:, :)
      real(dp) :: rotation(3, 3), along(2)

      call pair_of_holes(space, flat, rotation, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      ! To first order the lone pair is free to turn towards the orbital
      ! `M l` has nothing of, here the third.
      call partition_leak(space, flat, 1, 2, leak, err)
      along = [0.0_dp, 1.0_dp]
      call check(error, dot_product(along, matmul(leak, along)), 0.0_dp, thr=TOL, &
                 more="the free rotation takes something out")
      if (allocated(error)) return
      call check(error, leak(1, 1) > 1.0e-3_dp, "the other rotation takes nothing out")
      if (allocated(error)) return

      call carry_to_partition(space, rotation, flat, carried, err)
      call in_the_complete_space(space, rotation, flat, rectangle, err)
      call gather_restricted_ci(space, rectangle, kept, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call check(error, sum(kept**2), 1.0_dp, thr=TOL, more="the other partition does not hold it")
      if (allocated(error)) return
      call check(error, maxval(abs(carried - kept)), 0.0_dp, thr=TOL, more="a coefficient")
   end subroutine hole_pair_moves_along_its_cone

   subroutine other_partition_is_refused(error)
      !! A partition that does not hold the wave function is noticed
      type(error_type), allocatable, intent(out) :: error

      type(ormas_space_t) :: space
      type(error_t) :: err
      real(dp), allocatable :: flat(:), carried(:)
      real(dp) :: rotation(3, 3), kappa(3, 3)

      call pair_of_holes(space, flat, rotation, err)
      kappa = 0.0_dp
      kappa(2, 1) = 0.01_dp
      kappa(1, 2) = -0.01_dp
      call carry_to_partition(space, rotation_by(kappa), flat, carried, err)
      call check(error, err%has_error(), "a wave function was cut to fit a partition")
      if (allocated(error)) return
      call check(error, index(err%get_message(), "does not hold it") > 0, err%get_message())
   end subroutine other_partition_is_refused

   subroutine both_families_lead_to_one_partition(error)
      !! A stretched single bond: two families of partitions, one wave function
      !!
      !! `M` has two eigenvalues of either sign, and the lone pairs that hold
      !! the wave function are planes of two families with no way from one to
      !! the other through a third. A reflection in the metric of `M` leads
      !! across. Whichever family a calculation ended in, and wherever on it,
      !! the answer is one, and none it could have ended on is more atomic.
      type(error_type), allocatable, intent(out) :: error

      integer, parameter :: N = 8, LONE = 6, STARTS = 24
      type(ormas_space_t) :: space
      type(atomic_claims_t) :: atoms
      type(settled_partition_t) :: settled
      type(error_t) :: err
      real(dp), allocatable :: flat(:), chosen(:, :)
      real(dp) :: pair(N, N), over(N, N), ci(N, N), start(N, N), v(N), first(N, N), height
      integer :: way, turn, p, q

      call build_ormas_space([1, LONE + 1], N, N - 1, N - 1, [2*LONE - 1, 2], [2*LONE, 3], &
                             space, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      pair = 0.0_dp
      pair(1, 7) = 0.35_dp
      pair(1, 8) = 0.10_dp
      pair(2, 7) = -0.08_dp
      pair(2, 8) = 0.30_dp
      pair(7, 7) = 0.55_dp
      pair(7, 8) = 0.07_dp
      pair(8, 8) = -0.45_dp
      do p = 1, N
         pair(p, :p - 1) = pair(:p - 1, p)
      end do
      pair = pair/norm2(pair)

      ! Two atoms of four functions, a little off any partition there is
      allocate (atoms%atomic_numbers, source=[9, 9])
      allocate (atoms%offset, source=[0, 4])
      allocate (atoms%count, source=[4, 4])
      atoms%mixed = rotation_by(antisymmetric())
      atoms%mixed = atoms%mixed(:, [1, 3, 4, 7, 2, 5, 6, 8])

      height = 0.0_dp
      do way = 1, STARTS
         start = 0.0_dp
         do p = 1, N
            start(p, p) = 1.0_dp
         end do
         ! One reflection leads to the other family, and two back again.
         do turn = 1, modulo(way - 1, 3)
            v = scrambled(N, 0.29_dp*real(way + STARTS*turn, dp))
            do p = 1, N
               start(:, p) = start(:, p) - 2.0_dp*v*dot_product(matmul(pair, v), start(:, p))/ &
                             dot_product(v, matmul(pair, v))
            end do
            call orthonormal(start)
         end do
         over = matmul(transpose(start), matmul(pair, start))
         call check(error, maxval(abs(over(:LONE, :LONE))), 0.0_dp, thr=TOL, &
                    more="the partition to start from does not hold the wave function")
         if (allocated(error)) return
         do q = 1, N
            do p = 1, N
               ci(N + 1 - p, N + 1 - q) = over(p, q)*(-1.0_dp)**(p + q)
            end do
         end do
         call gather_restricted_ci(space, ci, flat, err)
         call settle_partition(space, flat, start, atoms, settled, err)
         call check(error,.not. err%has_error(), err%get_message())
         if (allocated(error)) return
         call check(error, settled%moved, "nothing was chosen")
         if (allocated(error)) return
         call check(error, settled%character > settled%character_given - TOL, &
                    "a partition more atomic than the one chosen was given")
         if (allocated(error)) return
         chosen = matmul(start, settled%rotation(:, :LONE))
         if (way == 1) then
            height = settled%character
            first = matmul(chosen, transpose(chosen))
            cycle
         end if
         call check(error, settled%character, height, thr=TOL, more="how atomic it is")
         if (allocated(error)) return
         call check(error, maxval(abs(matmul(chosen, transpose(chosen)) - first)), 0.0_dp, &
                    thr=1.0e-8_dp, more="the lone pairs depend on where the search began")
      end do

   contains

      function antisymmetric() result(kappa)
         !! How the atoms' functions lie to the orbitals
         real(dp) :: kappa(N, N)

         integer :: i, j

         kappa = 0.0_dp
         do j = 1, N
            do i = j + 1, N
               kappa(i, j) = 0.35_dp*sin(real(3*i + 5*j, dp))
               kappa(j, i) = -kappa(i, j)
            end do
         end do
      end function antisymmetric

      subroutine orthonormal(columns)
         !! Each subspace's columns, the lone pairs' span kept
         real(dp), intent(inout) :: columns(:, :)

         integer :: i, pass

         ! The bonds are what the lone pairs leave, from the unit vectors.
         columns(:, LONE + 1:) = 0.0_dp
         columns(7, LONE + 1) = 1.0_dp
         columns(8, LONE + 2) = 1.0_dp
         do i = 1, size(columns, 2)
            do pass = 1, 2
               columns(:, i) = columns(:, i) - matmul(columns(:, :i - 1), &
                                                      matmul(columns(:, i), columns(:, :i - 1)))
            end do
            columns(:, i) = columns(:, i)/norm2(columns(:, i))
         end do
      end subroutine orthonormal

   end subroutine both_families_lead_to_one_partition

   subroutine leaning_state(space, flat, lean, error)
      !! Three holes in four orbitals, one of them of the other spin, in a
      !! partition whose lone pair is `(0.8, 0.6)` of the first two
      !!
      !! Changing the sign of the second orbital leaves the wave function alone
      !! and takes that lone pair, which has one hole at most, to `(0.8, -0.6)`,
      !! which has too.
      type(ormas_space_t), intent(out) :: space
      real(dp), allocatable, intent(out) :: flat(:)
      real(dp), intent(out) :: lean(4, 4)   !! The orbitals of the partition
      type(error_type), allocatable, intent(out) :: error

      type(error_t) :: err
      real(dp), allocatable :: ci(:, :), turned(:, :), alpha(:, :), beta(:, :)

      allocate (ci(4, 6), source=0.0_dp)
      ! 0.64 of the first and 0.36 of the second cancel in either lone pair.
      call put(1, 1, 3, 0.36_dp*0.5_dp)
      call put(2, 2, 3, -0.64_dp*0.5_dp)
      call put(1, 1, 4, 0.36_dp*0.3_dp)
      call put(2, 2, 4, -0.64_dp*0.3_dp)
      call put(1, 3, 4, 0.6_dp)
      call put(3, 1, 3, 0.25_dp)
      call put(3, 1, 4, -0.35_dp)
      call put(3, 3, 4, 0.2_dp)
      call put(4, 1, 3, 0.4_dp)
      call put(4, 1, 4, 0.15_dp)
      call put(4, 3, 4, -0.3_dp)
      ci = ci/norm2(ci)
      lean = reshape([0.8_dp, 0.6_dp, 0.0_dp, 0.0_dp, -0.6_dp, 0.8_dp, 0.0_dp, 0.0_dp, &
                      0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp], [4, 4])
      call string_rotation_matrix(lean, 3, alpha, err)
      call string_rotation_matrix(lean, 2, beta, err)
      call transform_ci_vector(alpha, beta, ci, turned, err)
      call build_ormas_space([1, 2], 4, 3, 2, [1, 3], [2, 4], space, err)
      call gather_restricted_ci(space, turned, flat, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      call check(error, sum(flat**2), 1.0_dp, thr=TOL, more="the lone pair has two holes")

   contains

      subroutine put(p, q, r, amplitude)
         !! The determinant without `p` of one spin, and `q < r` of the other
         integer, intent(in) :: p, q, r
         real(dp), intent(in) :: amplitude

         integer, parameter :: OF_PAIR(4, 4) = reshape([0, 6, 5, 3, 6, 0, 4, 2, &
                                                        5, 4, 0, 1, 3, 2, 1, 0], [4, 4])
            !! The string without two orbitals, in ascending order

         ci(5 - p, OF_PAIR(q, r)) = amplitude*(-1.0_dp)**(p + q + r)
      end subroutine put

   end subroutine leaning_state

   subroutine mirror_image_is_refused(error)
      !! A symmetric wave function in a partition that leans to one side
      !!
      !! One lone pair of `leaning_state` lies on the first atom and its image on
      !! the second, and nothing says which is meant.
      type(error_type), allocatable, intent(out) :: error

      type(ormas_space_t) :: space
      type(atomic_claims_t) :: atoms
      type(settled_partition_t) :: settled
      type(error_t) :: err
      real(dp), allocatable :: flat(:)
      real(dp) :: lean(4, 4)
      real(dp), parameter :: H = 1.0_dp/sqrt(2.0_dp)

      call leaning_state(space, flat, lean, error)
      if (allocated(error)) return
      allocate (atoms%atomic_numbers, source=[9, 9])
      allocate (atoms%offset, source=[0, 2])
      allocate (atoms%count, source=[2, 2])
      atoms%mixed = reshape([H, H, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, H, H, &
                             H, -H, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, H, -H], [4, 4])
      call settle_partition(space, flat, lean, atoms, settled, err)
      call check(error, err%has_error(), "one of two mirror images was used")
      if (allocated(error)) return
      call check(error, index(err%get_message(), "are the most atomic alike") > 0, &
                 "refused for another reason: "//err%get_message())
   end subroutine mirror_image_is_refused

   subroutine a_sign_change_needs_no_complete_space(error)
      !! The more atomic of two images, with the complete space and without
      !!
      !! The atoms of `mirror_image_is_refused` with their functions along the
      !! image's orbitals. Written out over the complete space and projected, or
      !! taken over as it is because that space is said to be too large, it is
      !! one wave function up to its sign.
      type(error_type), allocatable, intent(out) :: error

      type(ormas_space_t) :: space
      type(atomic_claims_t) :: atoms
      type(settled_partition_t) :: carried, taken
      type(error_t) :: err
      real(dp), allocatable :: flat(:)
      real(dp) :: lean(4, 4)
      real(dp), parameter :: H = 1.0_dp/sqrt(2.0_dp)

      call leaning_state(space, flat, lean, error)
      if (allocated(error)) return
      allocate (atoms%atomic_numbers, source=[9, 9])
      allocate (atoms%offset, source=[0, 2])
      allocate (atoms%count, source=[2, 2])
      atoms%mixed = reshape([0.8_dp, -0.6_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, H, H, &
                             0.6_dp, 0.8_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, H, -H], [4, 4])
      call settle_partition(space, flat, lean, atoms, carried, err)
      call check(error, carried%moved .and. .not. (carried%unproven .or. err%has_error()), &
                 "the image is the more atomic one: "//err%get_message())
      if (allocated(error)) return
      call settle_partition(space, flat, lean, atoms, taken, err, largest=23_int64)
      call check(error, taken%moved .and. taken%unproven .and. .not. err%has_error(), &
                 "no way was found without the complete space's 24 determinants: "// &
                 err%get_message())
      if (allocated(error)) return
      call check(error, maxval(abs(taken%rotation - carried%rotation)), 0.0_dp, thr=0.0_dp, &
                 more="another partition was chosen")
      if (allocated(error)) return
      call check(error, abs(dot_product(taken%ci, carried%ci)), 1.0_dp, thr=TOL, &
                 more="the two are not one wave function")
   end subroutine a_sign_change_needs_no_complete_space

   subroutine what_is_not_proven_is_solved_again(error)
      !! An image taken over without the complete space has its CI solved again in
      !! the new partition, and is refused where that is another state
      !!
      !! The state and the atoms of `a_sign_change_needs_no_complete_space`, over
      !! the orbitals of four hydrogens. It solves no Hamiltonian, so what the CI
      !! finds in the image cannot be it. Written out over the complete space it
      !! is proven, and nobody asks.
      type(error_type), allocatable, intent(out) :: error

      real(dp), parameter :: H = 1.0_dp/sqrt(2.0_dp)
      real(dp), parameter :: AT(3, 4) = reshape( &
                             [0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.5_dp, &
                              0.3_dp, 0.0_dp, 3.9_dp, 0.0_dp, 0.8_dp, 5.6_dp], [3, 4])
      type(ormas_space_t) :: space
      type(atomic_claims_t) :: atoms
      type(valence_wavefunction_t) :: offered, adapted
      type(czt_molecule_t) :: mol
      type(rhf_result_t) :: scf
      type(error_t) :: err
      real(dp), allocatable :: flat(:), overlap(:, :), core(:, :)
      integer, allocatable :: restriction(:)
      real(dp) :: lean(4, 4)
      logical :: moved
      integer :: k

      call leaning_state(space, flat, lean, error)
      if (allocated(error)) return
      call build_czt_molecule([1, 1, 1, 1], ["H ", "H ", "H ", "H "], AT, "sto-3g", mol, err)
      call run_czt_rhf(mol, 4, 200, 1.0e-10_dp, 1.0e-8_dp, .false., scf, err)
      call check(error,.not. err%has_error(), err%get_message())
      if (allocated(error)) return
      allocate (overlap(4, 4), core(4, 0))
      call mol%overlap(overlap)

      allocate (atoms%atomic_numbers, source=[9, 9])
      allocate (atoms%offset, source=[0, 2])
      allocate (atoms%count, source=[2, 2])
      atoms%mixed = matmul(matmul(overlap, scf%orbitals), reshape( &
                           [0.8_dp, -0.6_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, H, H, &
                            0.6_dp, 0.8_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, H, -H], [4, 4]))
      offered%n_inactive = 0
      offered%n_active = 4
      offered%n_alpha = space%n_alpha
      offered%n_beta = space%n_beta
      offered%orbitals = matmul(scf%orbitals, lean)
      offered%ci_flat = flat
      offered%ormas = space
      do k = 1, 2
         if (k == 1) then
            call choose_partition(mol, core, offered, atoms, .false., adapted, moved, &
                                  restriction, err)
            call check(error, moved .and. .not. err%has_error(), &
                       "the image was to be taken: "//err%get_message())
         else
            call choose_partition(mol, core, offered, atoms, .false., adapted, moved, &
                                  restriction, err, largest=23_int64)
            call check(error, index(err%get_message(), "is another state") > 0, &
                       "taken without its CI being solved: "//err%get_message())
         end if
         if (allocated(error)) return
      end do
      call mol%destroy()
   end subroutine what_is_not_proven_is_solved_again

   subroutine full_bond_orbital_is_refused(error)
      !! An orbital of the bonds that is full in every determinant is as much a
      !! lone pair as the lone pairs are, and no curve joins the choices
      type(error_type), allocatable, intent(out) :: error

      type(ormas_space_t) :: space
      type(atomic_claims_t) :: atoms
      type(settled_partition_t) :: settled
      type(error_t) :: err
      real(dp), allocatable :: flat(:)
      real(dp) :: ci(4, 4), orbitals(4, 4)
      integer :: holes, i

      do holes = 0, 1
         call err%clear()
         call build_ormas_space([1, 2], 4, 3, 3, [2 - holes, 4], [2, 4 + holes], space, err)
         call check(error,.not. err%has_error(), err%get_message())
         if (allocated(error)) return
         ! Orbitals one and two full, a pair in three and four: strings 1110,
         ! 1101, 1011 and 0111 in ascending order.
         ci = 0.0_dp
         ci(1, 1) = 0.8_dp
         ci(2, 2) = -0.6_dp
         call gather_restricted_ci(space, ci, flat, err)
         orbitals = 0.0_dp
         do i = 1, 4
            orbitals(i, i) = 1.0_dp
         end do
         call settle_partition(space, flat, orbitals, atoms, settled, err)
         call check(error, err%has_error(), "a partition nothing determines was used")
         if (allocated(error)) return
         call check(error, index(err%get_message(), "does not determine") > 0 .and. &
                    index(err%get_message(), "restrict_localization: false") > 0, &
                    "the refusal does not say why, or what to do: "//err%get_message())
         if (allocated(error)) return
         call check(error,.not. settled%moved, "a refused partition was moved")
         if (allocated(error)) return
      end do
   end subroutine full_bond_orbital_is_refused

end module test_mqc_ormas_partition

program tester
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite, new_testsuite, testsuite_type
   use test_mqc_ormas_partition, only: collect_mqc_ormas_partition_tests
   implicit none
   integer :: stat, is
   type(testsuite_type), allocatable :: testsuites(:)
   character(len=*), parameter :: fmt = '("#", *(1x, a))'

   stat = 0
   testsuites = [new_testsuite("mqc_ormas_partition", collect_mqc_ormas_partition_tests)]

   do is = 1, size(testsuites)
      write (error_unit, fmt) "Testing:", testsuites(is)%name
      call run_testsuite(testsuites(is)%collect, error_unit, stat)
   end do

   if (stat > 0) then
      write (error_unit, "(i0, 1x, a)") stat, "test(s) failed!"
      error stop
   end if
end program tester
