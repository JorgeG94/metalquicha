!! Interaction energies between effective fragments
module mqc_czt_efp_interaction
   !! What a fragment potential is *for*: given several of them placed in space,
   !! the energy of their interaction.
   !!
   !! Of the five EFP2 terms this carries electrostatics, polarization and the
   !! undamped dispersion `E6`. Exchange repulsion and charge transfer need
   !! integrals between *two fragments' basis sets*, which means building a
   !! combined molecule, and are absent.
   !!
   !! Every fragment's expansion points are concatenated into one set of arrays
   !! with a fragment index per point, so an energy is one loop over point pairs
   !! that skips same-fragment pairs.
   !!
   !! The signs and component orders were pinned against GAMESS rank by rank
   !! with `tools/efp_validation/zero_sections.py`, which zeroes all the
   !! multipoles but one and compares a dimer energy.
   use pic_types, only: dp
   use mqc_physical_constants, only: PI
   use pic_logger, only: logger => global_logger, verbose_level
   use pic_io, only: to_char
   use mqc_error, only: error_t, ERROR_VALIDATION
   use mqc_czt_efp_read, only: efp_fragment_t
   use mqc_czt_cphf, only: casimir_polder_weights, N_CASIMIR_POLDER
   implicit none
   private

   public :: efp_system_t
   public :: build_efp_system
   public :: electrostatic_energy
   public :: dispersion_energy_e6
   public :: polarization_energy
   public :: induction_damping_factor
   ! What the gradient of these two energies is built from.
   public :: induction_t
   public :: build_induction
   public :: solve_induced_dipoles
   public :: induced_field
   public :: induction_damping_slope
   public :: penetration_slope

   integer, parameter :: N_DIPOLE = 3
   integer, parameter :: N_QUADRUPOLE = 6
   integer, parameter :: N_OCTUPOLE = 10
      !! Components of each stored multipole, in the file's own order.

   integer, parameter :: QUAD_I(N_QUADRUPOLE) = [1, 2, 3, 1, 1, 2]
   integer, parameter :: QUAD_J(N_QUADRUPOLE) = [1, 2, 3, 2, 3, 3]
      !! Row and column of each stored quadrupole component. The file carries
      !! six numbers for a symmetric 3x3, ordered xx, yy, zz, xy, xz, yz.

   integer, parameter :: OCT_I(N_OCTUPOLE) = [1, 2, 3, 1, 1, 1, 2, 1, 2, 1]
   integer, parameter :: OCT_J(N_OCTUPOLE) = [1, 2, 3, 1, 1, 2, 2, 3, 3, 2]
   integer, parameter :: OCT_K(N_OCTUPOLE) = [1, 2, 3, 2, 3, 2, 3, 3, 3, 3]
      !! Indices of each stored octupole component. Ten numbers for a fully
      !! symmetric 3x3x3, ordered xxx, yyy, zzz, xxy, xxz, xyy, yyz, xzz, yzz,
      !! xyz, which is the order GAMESS writes them in.

   real(dp), parameter :: CLOSE_EXPONENTS = 1.0e-5_dp
      !! Absolute gap, Bohr^-1, below which two screening exponents are treated
      !! as equal; the published threshold (Sattasathuchana et al., JCTC 20, 2445
      !! (2024)). `penetration` then uses the first point's exponent for both.

   integer, parameter :: INDUCTION_ITER = 200
   real(dp), parameter :: INDUCTION_TOL = 1.0e-12_dp
      !! Sweeps allowed and largest change in an induced dipole, atomic units

   real(dp), parameter :: LARGEST_DAMPING = 2.0_dp
      !! Bohr^-2; a larger induction damping exponent is read as no damping

   type :: induction_t
      !! The polarizable points of a system and the static field they sit in
      integer :: n_pol = 0
      integer, allocatable :: owner(:)         !! (n_pol), which fragment
      real(dp), allocatable :: centres(:, :)   !! (3, n_pol), Bohr
      real(dp), allocatable :: pol(:, :, :)
         !! (3, 3, n_pol), (dipole, field) and not symmetric
      real(dp), allocatable :: fstat(:, :)
         !! (3, n_pol), the damped field of the other fragments' multipoles
      real(dp) :: damp = 0.0_dp                !! Damping exponent, Bohr^-2; zero for none
   end type induction_t

   type :: efp_system_t
      !! Several placed fragments, flattened into one set of point arrays
      integer :: n_fragments = 0
      integer :: n_points = 0
      integer, allocatable :: fragment_of(:)     !! (n_points), which fragment
      real(dp), allocatable :: points(:, :)      !! (3, n_points), Bohr
      real(dp), allocatable :: charge(:)         !! Total monopole per point
      real(dp), allocatable :: q_elec(:)         !! Electronic part, for screening
      real(dp), allocatable :: q_nuc(:)          !! Nuclear part, for screening
      real(dp), allocatable :: alpha(:)          !! Exponential damping exponent
      logical :: has_screening = .false.
      real(dp), allocatable :: offset(:, :)      !! (3, n_fragments), how each was placed
      real(dp), allocatable :: dipole(:, :)      !! (3, n_points)
      real(dp), allocatable :: quad(:, :, :)     !! (3, 3, n_points), symmetric
      real(dp), allocatable :: oct(:, :, :, :)   !! (3, 3, 3, n_points), symmetric
   contains
      procedure :: destroy => system_destroy
   end type efp_system_t

contains

   subroutine system_destroy(self)
      class(efp_system_t), intent(inout) :: self

      if (allocated(self%fragment_of)) deallocate (self%fragment_of)
      if (allocated(self%points)) deallocate (self%points)
      if (allocated(self%charge)) deallocate (self%charge)
      if (allocated(self%q_elec)) deallocate (self%q_elec)
      if (allocated(self%q_nuc)) deallocate (self%q_nuc)
      if (allocated(self%alpha)) deallocate (self%alpha)
      if (allocated(self%offset)) deallocate (self%offset)
      self%has_screening = .false.
      if (allocated(self%dipole)) deallocate (self%dipole)
      if (allocated(self%quad)) deallocate (self%quad)
      if (allocated(self%oct)) deallocate (self%oct)
      self%n_fragments = 0
      self%n_points = 0
   end subroutine system_destroy

   subroutine build_efp_system(fragments, translations, system, error)
      !! Flatten placed fragments into one point set
      !!
      !! **Translation only.** A fragment placed by rotation needs its multipoles
      !! rotated with it -- the dipole as a vector, the quadrupole and octupole
      !! as tensors of their rank -- which is not done here, so no rotation is
      !! accepted rather than one silently ignored.
      type(efp_fragment_t), intent(in) :: fragments(:)
      real(dp), intent(in) :: translations(:, :)   !! (3, n_fragments), Bohr
      type(efp_system_t), intent(out) :: system
      type(error_t), intent(inout) :: error

      integer :: n_frag, total, f, i, at, k

      n_frag = size(fragments)
      if (size(translations, 1) /= 3 .or. size(translations, 2) /= n_frag) then
         call error%set(ERROR_VALIDATION, "efp: translations must be (3, n_fragments)")
         return
      end if

      total = 0
      do f = 1, n_frag
         total = total + fragments(f)%n_points
      end do
      if (total == 0) then
         call error%set(ERROR_VALIDATION, "efp: no expansion points in any fragment")
         return
      end if

      system%n_fragments = n_frag
      system%n_points = total
      allocate (system%offset(3, n_frag))
      system%offset = translations
      allocate (system%fragment_of(total), system%points(3, total), &
                system%charge(total), system%q_elec(total), &
                system%q_nuc(total), system%alpha(total), &
                system%dipole(N_DIPOLE, total), &
                system%quad(3, 3, total), &
                system%oct(3, 3, 3, total))
      system%dipole = 0.0_dp
      system%alpha = 0.0_dp
      system%has_screening = .true.
      system%quad = 0.0_dp
      system%oct = 0.0_dp

      at = 0
      do f = 1, n_frag
         do i = 1, fragments(f)%n_points
            at = at + 1
            system%fragment_of(at) = f
            system%points(:, at) = fragments(f)%points(:, i) + translations(:, f)
            ! The monopole a multipole expansion sees is the total at the point.
            system%charge(at) = fragments(f)%q_elec(i) + fragments(f)%q_nuc(i)
            ! Kept apart as well as summed: the penetration correction screens
            ! the electronic cloud against the other point's electrons and
            ! nucleus by different amounts, so their sum is not enough there.
            system%q_elec(at) = fragments(f)%q_elec(i)
            system%q_nuc(at) = fragments(f)%q_nuc(i)
            if (fragments(f)%has_screen2) then
               system%alpha(at) = fragments(f)%screen2(i)
            else
               system%has_screening = .false.
            end if
            if (allocated(fragments(f)%dipole)) then
               system%dipole(:, at) = fragments(f)%dipole(:, i)
            end if
            if (allocated(fragments(f)%quadrupole)) then
               ! The file packs a symmetric 3x3 as six numbers, xx yy zz xy xz
               ! yz. Unpacked here so the inner loop sees plain matrix-vector
               ! products.
               do k = 1, N_QUADRUPOLE
                  system%quad(QUAD_I(k), QUAD_J(k), at) = fragments(f)%quadrupole(k, i)
                  system%quad(QUAD_J(k), QUAD_I(k), at) = fragments(f)%quadrupole(k, i)
               end do
            end if
            if (allocated(fragments(f)%octopole)) then
               ! Every permutation of each index triple carries the same
               ! value: the moment is fully symmetric and the file stores one of
               ! each set.
               do k = 1, N_OCTUPOLE
                  call spread_octupole(system%oct(:, :, :, at), OCT_I(k), OCT_J(k), &
                                       OCT_K(k), fragments(f)%octopole(k, i))
               end do
            end if
         end do
      end do
   end subroutine build_efp_system

   function electrostatic_energy(system, max_rank, screen) result(energy)
      !! The multipole interaction energy between different fragments
      !!
      !! `max_rank` truncates the expansion: 0 for charges only, 1 through the
      !! dipole, 2 the quadrupole, 3 the octupole.
      type(efp_system_t), intent(in) :: system
      integer, intent(in) :: max_rank
      logical, intent(in), optional :: screen
         !! Add the charge-penetration correction. Off by default, so the bare
         !! multipole sum -- what each rank was validated against -- stays
         !! reachable.
      real(dp) :: energy

      real(dp) :: r(3)
      real(dp) :: pair
      integer :: a, b
      logical :: screening

      screening = .false.
      if (present(screen)) screening = screen

      energy = 0.0_dp
      ! One loop over ordered pairs of points on different fragments. Each
      ! unordered pair is visited once, so nothing is double counted and no
      ! factor of a half appears anywhere.
      !
      ! Threaded over the outer index with a reduction on the one scalar. The
      ! pair count is triangular, so a static schedule would leave the threads
      ! that drew the high indices idle -- hence `guided`.
      !$omp parallel do default(none) private(a, b, r, pair) &
      !$omp shared(system, max_rank, screening) schedule(guided) &
      !$omp reduction(+:energy) if(system%n_points >= 64)
      do a = 1, system%n_points - 1
         do b = a + 1, system%n_points
            if (system%fragment_of(a) == system%fragment_of(b)) cycle
            r = system%points(:, b) - system%points(:, a)
            pair = pair_energy(system, a, b, r, max_rank)
            if (screening .and. system%has_screening) then
               pair = pair + penetration(system, a, b, r)
            end if
            energy = energy + pair
         end do
      end do
      !$omp end parallel do
   end function electrostatic_energy

   pure function pair_energy(system, a, b, r, max_rank) result(e)
      !! One point pair, through the requested rank
      !!
      !! `r` points from `a` to `b`, and every term is written in terms of that
      !! direction, so the antisymmetry between the two points -- a dipole on
      !! `a` sees the opposite field to one on `b` -- appears as the sign of `r`
      !! and nowhere else.
      type(efp_system_t), intent(in) :: system
      integer, intent(in) :: a, b
      real(dp), intent(in) :: r(3)
      integer, intent(in) :: max_rank
      real(dp) :: e

      real(dp) :: qa_r(3), qb_r(3)
      real(dp) :: dist, inv, inv3, inv5, inv7, inv9, r2
      real(dp) :: r_qa_r, r_qb_r, tr_qa, tr_qb
      real(dp) :: oa_tr(3), ob_tr(3)
      real(dp) :: oa_rrr, ob_rrr
      real(dp) :: da(3), db(3)
      real(dp) :: qa, qb
      real(dp) :: ra_dot_da, rb_dot_db

      dist = sqrt(r(1)*r(1) + r(2)*r(2) + r(3)*r(3))
      inv = 1.0_dp/dist
      e = 0.0_dp

      qa = system%charge(a)
      qb = system%charge(b)

      ! --- charge-charge, rank 0 ------------------------------------------------
      e = e + qa*qb*inv
      if (max_rank < 1) return

      inv3 = inv*inv*inv
      da = system%dipole(:, a)
      db = system%dipole(:, b)
      ra_dot_da = dot_product(r, da)
      rb_dot_db = dot_product(r, db)

      ! --- charge-dipole -------------------------------------------------------
      !
      ! A dipole in a potential has energy `mu . grad phi`, so for a charge at
      ! `a` and a dipole at `b` that is `-q_a (mu_b . r) / R^3`, and the other
      ! way round it is `+q_b (mu_a . r) / R^3` because the separation is `-r`
      ! seen from `b`. GAMESS's stored dipoles are in the ordinary convention,
      ! so there is nothing to undo on the way in.
      e = e - qa*rb_dot_db*inv3 + qb*ra_dot_da*inv3

      ! --- dipole-dipole -------------------------------------------------------
      inv5 = inv3*inv*inv
      e = e + dot_product(da, db)*inv3 - 3.0_dp*ra_dot_da*rb_dot_db*inv5
      if (max_rank < 2) return

      ! --- rank two ------------------------------------------------------------
      !
      ! Written as closed-form contractions of the derivative tensors rather
      ! than as loops over their components.
      qa_r = matmul(system%quad(:, :, a), r)
      qb_r = matmul(system%quad(:, :, b), r)
      r_qa_r = dot_product(r, qa_r)
      r_qb_r = dot_product(r, qb_r)
      tr_qa = system%quad(1, 1, a) + system%quad(2, 2, a) + system%quad(3, 3, a)
      tr_qb = system%quad(1, 1, b) + system%quad(2, 2, b) + system%quad(3, 3, b)
      r2 = dist*dist
      inv7 = inv5*inv*inv
      inv9 = inv7*inv*inv

      ! charge-quadrupole, `Q : T2` against each charge
      e = e + 0.5_dp*(qa*(3.0_dp*r_qb_r - r2*tr_qb) &
                      + qb*(3.0_dp*r_qa_r - r2*tr_qa))*inv5

      ! dipole-quadrupole, `mu . (Q : T3)`, antisymmetric between the two points
      ! because the tensor is of odd rank
      e = e + 0.5_dp*((15.0_dp*ra_dot_da*r_qb_r &
                       - 3.0_dp*r2*(ra_dot_da*tr_qb + 2.0_dp*dot_product(da, qb_r))) &
                      - (15.0_dp*rb_dot_db*r_qa_r &
                         - 3.0_dp*r2*(rb_dot_db*tr_qa + 2.0_dp*dot_product(db, qa_r)))) &
          *inv7

      ! quadrupole-quadrupole, `Q : T4 : Q`
      e = e + 0.25_dp*(105.0_dp*r_qa_r*r_qb_r &
                       - 15.0_dp*r2*(r_qa_r*tr_qb + tr_qa*r_qb_r &
                                     + 4.0_dp*dot_product(qa_r, qb_r)) &
                       + 3.0_dp*r2*r2*(tr_qa*tr_qb &
                                       + 2.0_dp*sum(system%quad(:, :, a) &
                                                    *system%quad(:, :, b))))*inv9
      if (max_rank < 3) return

      ! --- rank three: charge-octupole, and nothing else ------------------------
      !
      ! GAMESS's electrostatic total is charge-charge, charge-dipole,
      ! dipole-dipole, charge-quadrupole, charge-octupole, dipole-quadrupole and
      ! quadrupole-quadrupole, with no dipole-octupole, quadrupole-octupole or
      ! octupole-octupole term. That truncation is matched here.
      !
      ! The raw file values serve with a single factor and no traceless
      ! projection: `T3` is itself traceless in any index pair. GAMESS projects
      ! and carries a fifteenth, which arrives here as a sixth on the
      ! unprojected moment.
      oa_rrr = triple_contract(system%oct(:, :, :, a), r)
      ob_rrr = triple_contract(system%oct(:, :, :, b), r)
      oa_tr = octupole_trace(system%oct(:, :, :, a))
      ob_tr = octupole_trace(system%oct(:, :, :, b))
      e = e + (1.0_dp/6.0_dp) &
          *(-qa*(15.0_dp*ob_rrr - 9.0_dp*r2*dot_product(r, ob_tr)) &
            + qb*(15.0_dp*oa_rrr - 9.0_dp*r2*dot_product(r, oa_tr)))*inv7
   end function pair_energy

   function polarization_energy(system, fragments, error, max_iter, tol, damping) result(energy)
      !! Polarization: induced dipoles at the orbital centroids, solved together
      !!
      !! Each polarizable point carries a static polarizability tensor and sits in
      !! the field of every *other* fragment's multipoles. Its induced dipole is
      !! `mu = alpha F`, and because each induced dipole adds to the field the others
      !! see, the set is solved self-consistently. The energy is
      !!
      !!     E = -(1/2) sum_k mu_k . F_k
      !!
      !! against the **static** field -- from the permanent multipoles only, not
      !! including the induced dipoles' own contribution, which is what makes the
      !! half correct rather than double counting.
      !!
      !! **The field runs to the quadrupole and stops**, as GAMESS's does:
      !! charges, dipoles and quadrupoles contribute, octupoles do not.
      !!
      !! The polarizability tensor is not symmetric -- a localized-orbital
      !! polarizability has an antisymmetric part -- so `alpha F` is a genuine
      !! matrix-vector product and the order matters.
      !!
      !! **`damping` is GAMESS's polarization screening**, the one physics gap
      !! Phase 3 measured against it. Every field contribution between two
      !! fragments -- the static one from the permanent multipoles *and* the
      !! one from the other induced dipoles -- is multiplied by the
      !! Tang-Toennies-like factor
      !!
      !!     1 - exp(-a R^2) (1 + a R^2)
      !!
      !! with `a = sqrt(a_I a_J)` per fragment pair, which for one number over
      !! the whole system is just `a`. GAMESS applies it to both fields, at
      !! `a = 0.6` for a cluster and `0.1` where a fragment was cut across a
      !! bond. Absent or at or below
      !! zero the field is undamped, which is what every reference pinned
      !! before this argument existed was computed with.
      type(efp_system_t), intent(in) :: system
      type(efp_fragment_t), intent(in) :: fragments(:)
      type(error_t), intent(inout) :: error
      integer, intent(in), optional :: max_iter
      real(dp), intent(in), optional :: tol
      real(dp), intent(in), optional :: damping
      real(dp) :: energy

      type(induction_t) :: ind
      real(dp), allocatable :: mu(:, :)
      real(dp) :: use_tol
      integer :: i, limit

      energy = 0.0_dp
      limit = INDUCTION_ITER
      if (present(max_iter)) limit = max_iter
      use_tol = INDUCTION_TOL
      if (present(tol)) use_tol = tol

      call build_induction(system, fragments, ind, damping)
      if (ind%n_pol == 0) return
      call solve_induced_dipoles(ind, .false., mu, error, limit, use_tol)
      if (error%has_error()) return

      do i = 1, ind%n_pol
         energy = energy - 0.5_dp*dot_product(mu(:, i), ind%fstat(:, i))
      end do
   end function polarization_energy

   subroutine build_induction(system, fragments, ind, damping)
      !! Gather the polarizable points and the static field at each
      !!
      !! `ind%n_pol` is zero, and nothing is allocated, when no fragment
      !! carries a static polarizability.
      type(efp_system_t), intent(in) :: system
      type(efp_fragment_t), intent(in) :: fragments(:)
      type(induction_t), intent(out) :: ind
      real(dp), intent(in), optional :: damping
         !! See `polarization_energy`

      real(dp) :: r(3), field(3)
      real(dp) :: dist, inv3, inv5
      integer :: f, i, k, at

      ! One number for the whole system, so `sqrt(a_I a_J)` of GAMESS reduces
      ! to it. Zero means the factor below is identically one.
      if (present(damping)) ind%damp = max(damping, 0.0_dp)

      do f = 1, size(fragments)
         if (fragments(f)%has_static_pol) ind%n_pol = ind%n_pol + fragments(f)%n_pol
      end do
      if (ind%n_pol == 0) return

      ! Flattened exactly as the multipole points are, so the induction loop is
      ! over pairs of polarizable points with a fragment index to skip on.
      allocate (ind%centres(3, ind%n_pol), ind%pol(3, 3, ind%n_pol))
      allocate (ind%owner(ind%n_pol), ind%fstat(3, ind%n_pol))
      at = 0
      do f = 1, size(fragments)
         if (.not. fragments(f)%has_static_pol) cycle
         do i = 1, fragments(f)%n_pol
            at = at + 1
            ind%centres(:, at) = fragments(f)%pol_points(:, i) + system%offset(:, f)
            ind%pol(:, :, at) = fragments(f)%static_pol(:, :, i)
            ind%owner(at) = f
         end do
      end do

      ! Each polarizable point writes only its own column, so no reduction is
      ! needed here.
      !$omp parallel do default(none) private(i, k, r, dist, inv3, inv5, field) &
      !$omp shared(system, ind) schedule(static) if(ind%n_pol >= 32)
      do i = 1, ind%n_pol
         field = 0.0_dp
         do k = 1, system%n_points
            if (system%fragment_of(k) == ind%owner(i)) cycle
            r = ind%centres(:, i) - system%points(:, k)
            dist = sqrt(r(1)*r(1) + r(2)*r(2) + r(3)*r(3))
            inv3 = 1.0_dp/(dist*dist*dist)
            inv5 = inv3/(dist*dist)
            ! One damping factor over the whole contribution of this point:
            ! charge, then dipole, then quadrupole -- the quadrupole carrying
            ! the same half the charge-quadrupole energy does.
            field = field + induction_damping_factor(ind%damp, dist) &
                    *(system%charge(k)*r*inv3 &
                      + 3.0_dp*r*dot_product(system%dipole(:, k), r)*inv5 &
                      - system%dipole(:, k)*inv3 &
                      - 0.5_dp*quadrupole_field(system%quad(:, :, k), r))
         end do
         ind%fstat(:, i) = field
      end do
      !$omp end parallel do
   end subroutine build_induction

   pure function induced_field(ind, dipoles, i) result(field)
      !! The field at point `i`: the static one and that of the other
      !! fragments' `dipoles`
      type(induction_t), intent(in) :: ind
      real(dp), intent(in) :: dipoles(:, :)    !! (3, n_pol)
      integer, intent(in) :: i
      real(dp) :: field(3)

      real(dp) :: r(3)
      real(dp) :: dist, inv3, inv5
      integer :: j

      field = ind%fstat(:, i)
      do j = 1, ind%n_pol
         if (ind%owner(j) == ind%owner(i)) cycle
         r = ind%centres(:, i) - ind%centres(:, j)
         dist = sqrt(r(1)*r(1) + r(2)*r(2) + r(3)*r(3))
         inv3 = 1.0_dp/(dist*dist*dist)
         inv5 = inv3/(dist*dist)
         field = field + induction_damping_factor(ind%damp, dist) &
                 *(3.0_dp*r*dot_product(dipoles(:, j), r)*inv5 - dipoles(:, j)*inv3)
      end do
   end function induced_field

   subroutine solve_induced_dipoles(ind, transposed, dipoles, error, max_iter, tol)
      !! The dipoles consistent with the field they add to
      !!
      !! `dipoles = pol (F + T dipoles)`, or with each `pol` transposed. The
      !! transposed set has no energy of its own: it is what makes the gradient
      !! exact when `pol` is not symmetric. Both iterations have the same
      !! eigenvalues, so where one converges the other does.
      type(induction_t), intent(in) :: ind
      logical, intent(in) :: transposed
      real(dp), allocatable, intent(out) :: dipoles(:, :)   !! (3, n_pol)
      type(error_t), intent(inout) :: error
      integer, intent(in), optional :: max_iter
      real(dp), intent(in), optional :: tol

      real(dp), allocatable :: updated(:, :)
      real(dp) :: field(3)
      real(dp) :: change, use_tol
      integer :: i, iter, limit, log_level
      logical :: show_iter

      limit = INDUCTION_ITER
      if (present(max_iter)) limit = max_iter
      use_tol = INDUCTION_TOL
      if (present(tol)) use_tol = tol

      ! The caller (`run_efp`) is already rank-0 only, so no leader guard is
      ! needed around the per-iteration logging.
      call logger%configuration(level=log_level)
      show_iter = log_level >= verbose_level

      allocate (dipoles(3, ind%n_pol), updated(3, ind%n_pol))
      dipoles = 0.0_dp
      change = huge(1.0_dp)
      do iter = 1, limit
         ! A Jacobi sweep: every new dipole is built from the previous
         ! iteration's set, so the points are independent within a sweep.
         change = 0.0_dp
         !$omp parallel do default(none) private(i, field) &
         !$omp shared(ind, dipoles, updated, transposed) &
         !$omp schedule(static) reduction(max:change) if(ind%n_pol >= 32)
         do i = 1, ind%n_pol
            field = induced_field(ind, dipoles, i)
            if (transposed) then
               updated(:, i) = matmul(field, ind%pol(:, :, i))
            else
               updated(:, i) = matmul(ind%pol(:, :, i), field)
            end if
            ! Convergence measured inside the same loop, as a max reduction,
            ! rather than by a serial pass over the whole array afterwards.
            change = max(change, maxval(abs(updated(:, i) - dipoles(:, i))))
         end do
         !$omp end parallel do
         dipoles = updated
         if (show_iter) then
            call logger%verbose("  efp induction "//to_char(iter)//": max change "// &
                                to_char(change))
         end if
         if (change < use_tol) exit
      end do
      if (change >= use_tol) then
         call error%set(ERROR_VALIDATION, "efp: the induced dipoles did not converge")
      end if
   end subroutine solve_induced_dipoles

   pure function induction_damping_factor(a, dist) result(factor)
      !! Short-range damping of an induction field between two fragments
      !!
      !!     f(R) = 1 - exp(-a R^2) (1 + a R^2)
      !!
      !! Gaussian in `R` -- the argument is `a R^2`, not `a R` -- so it is the
      !! first two terms of a Tang-Toennies-like sum in `a R^2` rather than the
      !! Tang-Toennies incomplete gamma in `R`. It runs from zero at contact to
      !! one at long range, with `1 - f` of order `exp(-a R^2)`.
      !!
      !! One at `a <= 0` (damping off), and also at `a > 2`: such an `a` puts
      !! the damping inside `1/sqrt(a) < 0.71` Bohr, well within one atom and
      !! short of any separation between polarizable points on two fragments,
      !! so it is read as an input that does not describe damping rather than
      !! as a damping. This matches the window GAMESS accepts, so the two
      !! agree on such input, and `test_mqc_czt_efmo_pieces` holds it.
      real(dp), intent(in) :: a       !! Exponent, Bohr^-2
      real(dp), intent(in) :: dist    !! `R`, Bohr
      real(dp) :: factor

      real(dp) :: x

      factor = 1.0_dp
      if (a <= 0.0_dp .or. a > LARGEST_DAMPING) return
      x = a*dist**2
      factor = 1.0_dp - (1.0_dp + x)*exp(-x)
   end function induction_damping_factor

   pure function induction_damping_slope(a, dist) result(slope)
      !! `(df/dR)/R` of `induction_damping_factor`, `2 a (a R^2) exp(-a R^2)`
      !!
      !! Over `R`, so that times the separation vector it is the gradient.
      real(dp), intent(in) :: a       !! Exponent, Bohr^-2
      real(dp), intent(in) :: dist    !! `R`, Bohr
      real(dp) :: slope

      real(dp) :: x

      slope = 0.0_dp
      if (a <= 0.0_dp .or. a > LARGEST_DAMPING) return
      x = a*dist**2
      slope = 2.0_dp*a*x*exp(-x)
   end function induction_damping_slope

   pure function quadrupole_field(quad, r) result(f)
      !! `Q_jk T3_ijk`, the shape the quadrupole's field takes
      real(dp), intent(in) :: quad(3, 3), r(3)
      real(dp) :: f(3)

      real(dp) :: qr(3)
      real(dp) :: dist, r2, r_q_r, tr_q, inv7

      dist = sqrt(r(1)*r(1) + r(2)*r(2) + r(3)*r(3))
      r2 = dist*dist
      inv7 = 1.0_dp/(r2*r2*r2*dist)
      qr = matmul(quad, r)
      r_q_r = dot_product(r, qr)
      tr_q = quad(1, 1) + quad(2, 2) + quad(3, 3)
      f = -(15.0_dp*r*r_q_r - 3.0_dp*r2*(r*tr_q + 2.0_dp*qr))*inv7
   end function quadrupole_field

   function dispersion_energy_e6(system, fragments) result(energy)
      !! The `E6` dispersion energy, undamped
      !!
      !!     E6 = - sum_ij C6_ij / R_ij^6,   C6_ij = (3/pi) sum_k w_k a_i(k) a_j(k)
      !!
      !! summed over localized orbitals on different fragments, with `a` the
      !! isotropic dynamic polarizability -- a third of the tensor trace -- at
      !! each of the twelve Casimir-Polder frequencies, `w_k` the quadrature
      !! weights over them. The `3/pi` is the Casimir-Polder integral
      !! `C6 = (3/pi) int_0^inf a_i(i nu) a_j(i nu) dnu` for isotropic orbitals.
      !!
      !! **Undamped, where GAMESS reports a damped number.** Its damping is
      !! built from overlaps between the two fragments' localized orbitals,
      !! which needs integrals over both fragments' basis sets and is not
      !! present here, so this runs about two parts in a thousand larger in
      !! magnitude than GAMESS's E6.
      !!
      !! Takes the fragments rather than the flattened system: dispersion sits
      !! on the localized orbital centroids, a different set of points from the
      !! multipole expansion.
      ! TODO(mqc): the quadrature index runs to the smaller of the two
      ! fragments' `n_freq`, which `mqc_czt_efp_read` takes from the file without
      ! checking it against `N_CASIMIR_POLDER`. A potential written with more than
      ! twelve frequency blocks reads past the end of `weight`.
      type(efp_system_t), intent(in) :: system
      type(efp_fragment_t), intent(in) :: fragments(:)
      real(dp) :: energy

      real(dp) :: sep(3), weight(N_CASIMIR_POLDER)
      real(dp) :: c6, r6, dist
      integer :: fa, fb, ia, ib, k

      energy = 0.0_dp
      weight = casimir_polder_weights()
      ! Threaded over the first fragment with a reduction, `guided` because the
      ! pair set is triangular.
      !$omp parallel do default(none) private(fa, fb, ia, ib, k, c6, sep, dist, r6) &
      !$omp shared(fragments, system, weight) schedule(guided) reduction(+:energy) &
      !$omp if(size(fragments) >= 8)
      do fa = 1, size(fragments) - 1
         if (.not. fragments(fa)%has_dynamic) cycle
         do fb = fa + 1, size(fragments)
            if (.not. fragments(fb)%has_dynamic) cycle
            do ia = 1, fragments(fa)%n_lmo
               do ib = 1, fragments(fb)%n_lmo
                  c6 = 0.0_dp
                  do k = 1, min(fragments(fa)%n_freq, fragments(fb)%n_freq)
                     c6 = c6 + weight(k) &
                          *isotropic(fragments(fa)%dyn_pol(:, :, ia, k)) &
                          *isotropic(fragments(fb)%dyn_pol(:, :, ib, k))
                  end do
                  c6 = c6*3.0_dp/PI
                  sep = fragments(fb)%centroids(:, ib) + system%offset(:, fb) &
                        - fragments(fa)%centroids(:, ia) - system%offset(:, fa)
                  dist = sqrt(sep(1)*sep(1) + sep(2)*sep(2) + sep(3)*sep(3))
                  r6 = dist**6
                  energy = energy - c6/r6
               end do
            end do
         end do
      end do
      !$omp end parallel do
   end function dispersion_energy_e6

   pure function isotropic(tensor) result(a)
      !! A third of the trace, which is what the isotropic `C6` is built from
      real(dp), intent(in) :: tensor(3, 3)
      real(dp) :: a

      a = (tensor(1, 1) + tensor(2, 2) + tensor(3, 3))/3.0_dp
   end function isotropic

   pure function penetration(system, a, b, r) result(e)
      !! Charge-penetration correction to the charge-charge energy of two points
      !!
      !! Slipchenko and Gordon, J. Comput. Chem. 28, 276 (2007). A point
      !! multipole overstates the repulsion where two charge clouds overlap.
      !! Each point's electronic monopole `q` is smeared into the density whose
      !! potential is `(1 - exp(-alpha r))/r`, that is
      !! `rho(r) = q alpha^2 exp(-alpha r)/(4 pi r)`; its nuclear part `Z` stays
      !! a point. The correction is the smeared energy less the point one,
      !!
      !!     E R = q_a q_b g(alpha_a, alpha_b)
      !!           - q_a Z_b exp(-alpha_a R) - Z_a q_b exp(-alpha_b R)
      !!
      !! where `g` comes from the product of the two densities' Fourier
      !! transforms, `alpha^2/(k^2 + alpha^2)`, split by partial fractions:
      !!
      !!     g(x, y) = -( y^2 exp(-x R) - x^2 exp(-y R) ) / (y^2 - x^2)
      !!     g(x, x) = -(1 + x R/2) exp(-x R)
      !!
      !! Only the charge-charge term; corrections to higher multipoles are a
      !! separate option that a default GAMESS run does not use.
      !!
      !! The screening *coefficient* is not read: every potential this program
      !! writes carries a coefficient of one at every point.
      type(efp_system_t), intent(in) :: system
      integer, intent(in) :: a, b
      real(dp), intent(in) :: r(3)
      real(dp) :: e

      real(dp) :: dist, alpha_a, alpha_b

      dist = norm2(r)
      alpha_a = system%alpha(a)
      alpha_b = system%alpha(b)
      ! Equal within `CLOSE_EXPONENTS`: both points, nuclear terms included,
      ! carry `a`'s exponent, and `smeared_pair` takes its equal-exponent limit.
      if (abs(alpha_a - alpha_b) < CLOSE_EXPONENTS) alpha_b = alpha_a

      e = (system%q_elec(a)*system%q_elec(b)*smeared_pair(alpha_a, alpha_b, dist) &
           - system%q_elec(a)*system%q_nuc(b)*exp(-alpha_a*dist) &
           - system%q_nuc(a)*system%q_elec(b)*exp(-alpha_b*dist))/dist
   end function penetration

   pure function penetration_slope(system, a, b, dist) result(slope)
      !! `(dE/dR)/R` of `penetration`
      !!
      !! Over `R`, so that times the separation vector it is the gradient.
      type(efp_system_t), intent(in) :: system
      integer, intent(in) :: a, b
      real(dp), intent(in) :: dist    !! `R`, Bohr
      real(dp) :: slope

      real(dp) :: alpha_a, alpha_b, decay_a, decay_b, smeared, dsmeared
      real(dp) :: numerator, dnumerator

      alpha_a = system%alpha(a)
      alpha_b = system%alpha(b)
      if (abs(alpha_a - alpha_b) < CLOSE_EXPONENTS) alpha_b = alpha_a
      decay_a = exp(-alpha_a*dist)
      decay_b = exp(-alpha_b*dist)

      ! `penetration` is `numerator/R`; the derivative of `smeared_pair` is
      ! taken on the branch it takes.
      smeared = smeared_pair(alpha_a, alpha_b, dist)
      if (alpha_a == alpha_b) then
         dsmeared = 0.5_dp*alpha_a*(1.0_dp + alpha_a*dist)*decay_a
      else
         dsmeared = alpha_a*alpha_b*(alpha_b*decay_a - alpha_a*decay_b) &
                    /(alpha_b*alpha_b - alpha_a*alpha_a)
      end if
      numerator = system%q_elec(a)*system%q_elec(b)*smeared &
                  - system%q_elec(a)*system%q_nuc(b)*decay_a &
                  - system%q_nuc(a)*system%q_elec(b)*decay_b
      dnumerator = system%q_elec(a)*system%q_elec(b)*dsmeared &
                   + system%q_elec(a)*system%q_nuc(b)*alpha_a*decay_a &
                   + system%q_nuc(a)*system%q_elec(b)*alpha_b*decay_b
      slope = (dnumerator - numerator/dist)/(dist*dist)
   end function penetration_slope

   pure function smeared_pair(x, y, dist) result(g)
      !! `g(x, y)` of `penetration`: `R` times the change in the energy of two
      !! unit smeared charges from that of two point charges
      real(dp), intent(in) :: x, y    !! The two exponents, Bohr^-1
      real(dp), intent(in) :: dist    !! `R`, Bohr
      real(dp) :: g

      real(dp) :: x2, y2

      if (abs(x - y) < CLOSE_EXPONENTS) then
         g = -(1.0_dp + 0.5_dp*x*dist)*exp(-x*dist)
      else
         x2 = x*x
         y2 = y*y
         g = -(y2*exp(-x*dist) - x2*exp(-y*dist))/(y2 - x2)
      end if
   end function smeared_pair

   pure subroutine spread_octupole(oct, i, j, k, value)
      !! One stored component written into every permutation of its indices
      real(dp), intent(inout) :: oct(3, 3, 3)
      integer, intent(in) :: i, j, k
      real(dp), intent(in) :: value

      oct(i, j, k) = value
      oct(i, k, j) = value
      oct(j, i, k) = value
      oct(j, k, i) = value
      oct(k, i, j) = value
      oct(k, j, i) = value
   end subroutine spread_octupole

   pure function triple_contract(oct, r) result(v)
      !! `Omega_ijk r_i r_j r_k`
      real(dp), intent(in) :: oct(3, 3, 3), r(3)
      real(dp) :: v

      integer :: i, j, k

      v = 0.0_dp
      do k = 1, 3
         do j = 1, 3
            do i = 1, 3
               v = v + oct(i, j, k)*r(i)*r(j)*r(k)
            end do
         end do
      end do
   end function triple_contract

   pure function octupole_trace(oct) result(t)
      !! `Omega_ijj`, the vector left by tracing the last two indices
      real(dp), intent(in) :: oct(3, 3, 3)
      real(dp) :: t(3)

      integer :: i, j

      t = 0.0_dp
      do i = 1, 3
         do j = 1, 3
            t(i) = t(i) + oct(i, j, j)
         end do
      end do
   end function octupole_trace

end module mqc_czt_efp_interaction
