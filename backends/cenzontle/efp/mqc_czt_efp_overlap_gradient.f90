!! Analytic gradients of the EFP2 exchange repulsion and dispersion
module mqc_czt_efp_overlap_gradient
   !! Two terms that see a pair of fragments through the overlap `S` and the
   !! kinetic energy `T` between their localized orbitals, and through the
   !! distances between their centroids.
   !!
   !! Each is differentiated with respect to the matrices first and the geometry
   !! last. A term leaves its explicit distance dependence as forces at points,
   !! and `dE/dS` and `dE/dT`, which `matrix_pull` turns into a force and a
   !! torque; so the derivative integrals are made once a pair, whatever the
   !! number of terms.
   !!
   !! Only the first fragment is moved. The energy of a pair does not change
   !! when both move together, which gives the caller the other half.
   !!
   !! Everything is `dE/dx`, not a force, and a turn is about the point the
   !! first fragment's translation puts its potential's origin at.
   use pic_types, only: dp
   use pic_blas_interfaces, only: pic_gemm
   use mqc_physical_constants, only: PI
   use mqc_error, only: error_t, ERROR_VALIDATION
   use mqc_math_utils, only: cross_product
   use mqc_czt_integrals, only: czt_molecule_t
   use mqc_czt_gradient, only: one_electron_deriv, DERIV_OVLP, DERIV_KIN
   use mqc_czt_cphf, only: casimir_polder_weights, N_CASIMIR_POLDER
   use mqc_czt_efp_read, only: efp_fragment_t
   use mqc_czt_efp_pair, only: two_fragment_molecule, padded_lmo, overlap_damping, &
                               valence_charges, fragment_potential, isotropic_alpha, &
                               isotropic_quadquad, dq_pairs, t_tensors, LOG_MIN_OVERLAP, &
                               N_QUAD_PAIR, N_DQ_SLOTS, N_QQ_SLOTS
   use mqc_czt_efp_rotate, only: turned_coefficients
   implicit none
   private

   public :: overlap_term_gradients

   type :: pull_t
      !! What the first fragment feels
      real(dp) :: shift(3) = 0.0_dp    !! `dE/dX`, Hartree/Bohr
      real(dp) :: turn(3) = 0.0_dp     !! `dE/dw`, Hartree/radian
      real(dp) :: origin(3) = 0.0_dp   !! The point turned about, Bohr
   contains
      procedure :: add_at => pull_add_at
   end type pull_t

   type :: orbital_pair_t
      !! The localized orbitals of two fragments and the integrals between them
      real(dp), allocatable :: s(:, :), t(:, :)       !! (n_lmo_a, n_lmo_b)
      real(dp), allocatable :: orbitals_a(:, :)
         !! (n_ao_a, n_lmo_a), over the first fragment's own functions
      real(dp), allocatable :: turned_a(:, :, :)
         !! (n_ao_a, n_lmo_a, 3), `d orbitals_a / dw`
      real(dp), allocatable :: s_half(:, :), t_half(:, :)
         !! (n_ao_a, n_lmo_b), the functions of `a` against the orbitals of `b`
      real(dp), allocatable :: ds_half(:, :, :), dt_half(:, :, :)
         !! (n_ao_a, n_lmo_b, 3), the same with each function moved
      real(dp), allocatable :: arm(:, :)
         !! (3, n_ao_a), each function's atom from the first fragment's origin
   end type orbital_pair_t

contains

   pure subroutine pull_add_at(self, point, slope)
      !! Add an energy's derivative with respect to a point that `a` carries
      class(pull_t), intent(inout) :: self
      real(dp), intent(in) :: point(3), slope(3)

      self%shift = self%shift + slope
      self%turn = self%turn + cross_product(point - self%origin, slope)
   end subroutine pull_add_at

   subroutine overlap_term_gradients(frag_a, frag_b, offset_a, offset_b, exchange_shift, &
                                     exchange_turn, dispersion_shift, dispersion_turn, error)
      !! The gradient of a pair's exchange repulsion and of its damped dispersion,
      !! with respect to the first fragment
      !!
      !! A term whose data either potential lacks is zero, as its energy is in
      !! `efp_interaction_energy`.
      type(efp_fragment_t), intent(in) :: frag_a, frag_b
      real(dp), intent(in) :: offset_a(3), offset_b(3)   !! Bohr
      real(dp), intent(out) :: exchange_shift(3), dispersion_shift(3)
         !! Hartree/Bohr
      real(dp), intent(out) :: exchange_turn(3), dispersion_turn(3)
         !! Hartree/radian, about `offset_a`
      type(error_t), intent(inout) :: error

      type(orbital_pair_t) :: pair
      type(pull_t) :: exchange, dispersion

      exchange_shift = 0.0_dp
      exchange_turn = 0.0_dp
      dispersion_shift = 0.0_dp
      dispersion_turn = 0.0_dp
      if (.not. (frag_a%has_lmo .and. frag_b%has_lmo)) return

      call build_orbital_pair(frag_a, frag_b, offset_a, offset_b, pair, error)
      if (error%has_error()) return

      exchange%origin = offset_a
      call add_exchange(frag_a, frag_b, offset_a, offset_b, pair, exchange, error)
      if (error%has_error()) return
      exchange_shift = exchange%shift
      exchange_turn = exchange%turn

      if (.not. (frag_a%has_dynamic .and. frag_b%has_dynamic)) return
      dispersion%origin = offset_a
      call add_dispersion(frag_a, frag_b, offset_a, offset_b, pair, dispersion, error)
      if (error%has_error()) return
      dispersion_shift = dispersion%shift
      dispersion_turn = dispersion%turn
   end subroutine overlap_term_gradients

   subroutine build_orbital_pair(frag_a, frag_b, offset_a, offset_b, pair, error)
      !! The integrals between two fragments, and their derivatives
      type(efp_fragment_t), intent(in) :: frag_a, frag_b
      real(dp), intent(in) :: offset_a(3), offset_b(3)   !! Bohr
      type(orbital_pair_t), intent(out) :: pair
      type(error_t), intent(inout) :: error

      type(czt_molecule_t) :: mol
      real(dp), allocatable :: ao(:, :), dao(:, :, :), lmo_a(:, :), lmo_b(:, :)
      real(dp), allocatable :: turned(:, :, :)
      integer :: n_atom_ao(frag_a%n_atoms)
      integer :: n_a, sh, at, mu

      call two_fragment_molecule(frag_a, frag_b, offset_a, offset_b, mol, n_a, error)
      if (error%has_error()) return
      call padded_lmo(frag_a, mol, 0, n_a, lmo_a, error)
      if (error%has_error()) return
      call padded_lmo(frag_b, mol, n_a, mol%nao - n_a, lmo_b, error)
      if (error%has_error()) return
      call turned_coefficients(mol, lmo_a, turned, error)
      if (error%has_error()) return
      pair%orbitals_a = lmo_a(1:n_a, :)
      pair%turned_a = turned(1:n_a, :, :)

      call mol%overlap(ao)
      call one_electron_deriv(mol, dao, DERIV_OVLP)
      call halves(ao, dao, pair%s_half, pair%ds_half)
      deallocate (ao)
      call mol%kinetic(ao)
      call one_electron_deriv(mol, dao, DERIV_KIN)
      call halves(ao, dao, pair%t_half, pair%dt_half)
      pair%s = matmul(transpose(pair%orbitals_a), pair%s_half)
      pair%t = matmul(transpose(pair%orbitals_a), pair%t_half)

      ! Which atom each function of `a` sits on: the basis lists them atom by
      ! atom, shell by shell.
      n_atom_ao = 0
      do sh = 1, frag_a%n_shells
         at = frag_a%shell_atom(sh)
         n_atom_ao(at) = n_atom_ao(at) + (frag_a%shell_l(sh) + 1)*(frag_a%shell_l(sh) + 2)/2
      end do
      allocate (pair%arm(3, n_a))
      mu = 0
      do at = 1, frag_a%n_atoms
         pair%arm(:, mu + 1:mu + n_atom_ao(at)) = spread(frag_a%points(:, at), 2, n_atom_ao(at))
         mu = mu + n_atom_ao(at)
      end do
      call mol%destroy()

   contains

      subroutine halves(matrix, slopes, half, dhalf)
         !! The off-diagonal block, with `b`'s orbitals put in
         real(dp), intent(in) :: matrix(:, :), slopes(:, :, :)
         real(dp), allocatable, intent(out) :: half(:, :), dhalf(:, :, :)

         integer :: x

         half = matmul(matrix(1:n_a, n_a + 1:), lmo_b(n_a + 1:, :))
         allocate (dhalf(n_a, size(lmo_b, 2), 3))
         do x = 1, 3
            ! The integral differentiates the function in the electron's
            ! coordinate, which is minus moving its centre.
            dhalf(:, :, x) = -matmul(slopes(1:n_a, n_a + 1:, x), lmo_b(n_a + 1:, :))
         end do
      end subroutine halves

   end subroutine build_orbital_pair

   subroutine matrix_pull(pair, weight, half, dhalf, pull)
      !! What `a` feels through one of the matrices, given `dE/d(matrix)`
      !!
      !! `M_ij = C_a^T <mu|O|j>`. Moving `a` moves its functions, which is a
      !! force on each at its atom; turning it also turns `C_a`.
      type(orbital_pair_t), intent(in) :: pair
      real(dp), intent(in) :: weight(:, :)      !! (n_lmo_a, n_lmo_b)
      real(dp), intent(in) :: half(:, :)        !! `s_half` or `t_half`
      real(dp), intent(in) :: dhalf(:, :, :)    !! Its derivative, to match
      type(pull_t), intent(inout) :: pull

      real(dp) :: back(size(half, 1), size(half, 2)), slope(3)
      integer :: mu, x

      back = matmul(pair%orbitals_a, weight)
      do mu = 1, size(half, 1)
         slope = [(dot_product(back(mu, :), dhalf(mu, :, x)), x=1, 3)]
         pull%shift = pull%shift + slope
         pull%turn = pull%turn + cross_product(pair%arm(:, mu), slope)
      end do
      do x = 1, 3
         pull%turn(x) = pull%turn(x) + sum(matmul(pair%turned_a(:, :, x), weight)*half)
      end do
   end subroutine matrix_pull

   subroutine add_exchange(frag_a, frag_b, offset_a, offset_b, pair, pull, error)
      !! The gradient of `exchange_repulsion`, whose three sums these follow
      type(efp_fragment_t), intent(in) :: frag_a, frag_b
      real(dp), intent(in) :: offset_a(3), offset_b(3)   !! Bohr
      type(orbital_pair_t), intent(in) :: pair
      type(pull_t), intent(inout) :: pull
      type(error_t), intent(inout) :: error

      real(dp), parameter :: LOG_FACTOR = -4.0_dp*sqrt(2.0_dp/PI)
      real(dp), allocatable :: w_s(:, :), fock_a(:, :), fock_b(:, :), cen_a(:, :), cen_b(:, :)
      real(dp), allocatable :: v_at_a(:), v_at_b(:)
      real(dp) :: valence_a(frag_a%n_atoms), valence_b(frag_b%n_atoms)
      real(dp) :: sep(3), atom(3)
      real(dp) :: dist, s, root, weight
      integer :: n_a, n_b, i, j, at, k

      if (.not. (frag_a%has_fock .and. frag_b%has_fock)) then
         call error%set(ERROR_VALIDATION, "efp: exchange repulsion needs the LMO Fock "// &
                        "matrix of both fragments")
         return
      end if

      n_a = frag_a%n_lmo_proj
      n_b = frag_b%n_lmo_proj
      cen_a = frag_a%pol_points(:, 1:n_a) + spread(offset_a, 2, n_a)
      cen_b = frag_b%pol_points(:, 1:n_b) + spread(offset_b, 2, n_b)
      v_at_a = [(fragment_potential(cen_a(:, i), frag_b, offset_b, cen_b), i=1, n_a)]
      v_at_b = [(fragment_potential(cen_b(:, j), frag_a, offset_a, cen_a), j=1, n_b)]
      valence_a = valence_charges(frag_a)
      valence_b = valence_charges(frag_b)

      ! -2 S (F^A S + S F^B^T - 2 T)
      fock_a = frag_a%fock_lmo(1:n_a, 1:n_a)
      fock_b = frag_b%fock_lmo(1:n_b, 1:n_b)
      w_s = -2.0_dp*(matmul(fock_a + transpose(fock_a), pair%s) &
                     + matmul(pair%s, fock_b + transpose(fock_b)) - 2.0_dp*pair%t)
      call matrix_pull(pair, 4.0_dp*pair%s, pair%t_half, pair%dt_half, pull)

      do j = 1, n_b
         do i = 1, n_a
            s = pair%s(i, j)
            sep = cen_a(:, i) - cen_b(:, j)
            dist = norm2(sep)
            ! 2 S^2 (V^B_i + V^A_j - 1/R), the two potentials' own slopes below.
            w_s(i, j) = w_s(i, j) + 4.0_dp*s*(v_at_a(i) + v_at_b(j) - 1.0_dp/dist)
            weight = 2.0_dp*s*s
            ! -4 sqrt(2/pi) S^2 sqrt(-ln|S|)/R
            if (abs(s) > LOG_MIN_OVERLAP) then
               root = sqrt(-log(abs(s)))
               w_s(i, j) = w_s(i, j) + LOG_FACTOR*(2.0_dp*s*root - 0.5_dp*s/root)/dist
               weight = weight - LOG_FACTOR*s*s*root
            end if
            call pull%add_at(cen_a(:, i), weight*sep/dist**3)
         end do
      end do
      call matrix_pull(pair, w_s, pair%s_half, pair%ds_half, pull)

      ! The potential of `b` at the centroids of `a`.
      do i = 1, n_a
         weight = 2.0_dp*sum(pair%s(i, :)**2)
         do at = 1, frag_b%n_atoms
            sep = cen_a(:, i) - frag_b%points(:, at) - offset_b
            call pull%add_at(cen_a(:, i), weight*valence_b(at)*sep/norm2(sep)**3)
         end do
         do k = 1, n_b
            sep = cen_a(:, i) - cen_b(:, k)
            call pull%add_at(cen_a(:, i), -2.0_dp*weight*sep/norm2(sep)**3)
         end do
      end do

      ! The potential of `a` at the centroids of `b`: `a`'s charges move, and
      ! they sit on its atoms as well as on its centroids.
      do j = 1, n_b
         weight = 2.0_dp*sum(pair%s(:, j)**2)
         do at = 1, frag_a%n_atoms
            atom = frag_a%points(:, at) + offset_a
            sep = atom - cen_b(:, j)
            call pull%add_at(atom, weight*valence_a(at)*sep/norm2(sep)**3)
         end do
         do k = 1, n_a
            sep = cen_a(:, k) - cen_b(:, j)
            call pull%add_at(cen_a(:, k), -2.0_dp*weight*sep/norm2(sep)**3)
         end do
      end do
   end subroutine add_exchange

   subroutine add_dispersion(frag_a, frag_b, offset_a, offset_b, pair, pull, error)
      !! The gradient of the damped `E6`, `E7` and `E8` together
      !!
      !! `E6` and `E8` see the orientation of a fragment through the damping
      !! alone, their polarizabilities being isotropic averages. `E7` contracts
      !! whole tensors, so turning `a`'s is a torque of its own (`cross_term`).
      type(efp_fragment_t), intent(in) :: frag_a, frag_b
      real(dp), intent(in) :: offset_a(3), offset_b(3)   !! Bohr
      type(orbital_pair_t), intent(in) :: pair
      type(pull_t), intent(inout) :: pull
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: w_s(:, :), iso_a(:, :), iso_b(:, :), qq_a(:, :), qq_b(:, :)
      real(dp) :: weight(N_CASIMIR_POLDER), at(3), sep(3), slope(3), turn(3)
      real(dp) :: r2, c6, c8, e7, f6, f7, f8, df6, df7, df8
      integer :: i, j, k, n_freq
      logical :: with_e7, with_e8

      with_e7 = frag_a%has_dipquad .and. frag_b%has_dipquad
      with_e8 = frag_a%has_quadquad .and. frag_b%has_quadquad
      if (with_e7) then
         if (frag_a%n_dipquad /= N_DQ_SLOTS .or. frag_b%n_dipquad /= N_DQ_SLOTS) then
            call error%set(ERROR_VALIDATION, "efp: a dipole-quadrupole record does "// &
                           "not carry 27 values")
            return
         end if
      end if
      if (with_e8) then
         if (frag_a%n_quadquad /= N_QQ_SLOTS .or. frag_b%n_quadquad /= N_QQ_SLOTS) then
            call error%set(ERROR_VALIDATION, "efp: a quadrupole-quadrupole record "// &
                           "does not carry 81 values")
            return
         end if
      end if

      weight = casimir_polder_weights()
      n_freq = min(frag_a%n_freq, frag_b%n_freq)
      allocate (w_s(size(pair%s, 1), size(pair%s, 2)))
      w_s = 0.0_dp
      call averages(frag_a, iso_a, qq_a)
      call averages(frag_b, iso_b, qq_b)

      do j = 1, frag_b%n_lmo
         do i = 1, frag_a%n_lmo
            at = frag_a%centroids(:, i) + offset_a
            sep = at - frag_b%centroids(:, j) - offset_b
            r2 = dot_product(sep, sep)
            call overlap_damping(pair%s(i, j), f6, f7, f8, df6, df7, df8)

            c6 = 3.0_dp/PI*sum(weight(1:n_freq)*iso_a(:, i)*iso_b(:, j))
            w_s(i, j) = w_s(i, j) - c6*df6/r2**3
            call pull%add_at(at, 6.0_dp*c6*f6/r2**4*sep)

            if (with_e8) then
               c8 = 15.0_dp/PI*sum(weight(1:n_freq)*(iso_a(:, i)*qq_b(:, j) &
                                                     + qq_a(:, i)*iso_b(:, j)))
               w_s(i, j) = w_s(i, j) - c8*df8/r2**4
               call pull%add_at(at, 8.0_dp*c8*f8/r2**5*sep)
            end if

            if (with_e7) then
               call cross_term(frag_a%dyn_pol(:, :, i, 1:n_freq), &
                               frag_a%dipquad(:, i, 1:n_freq), &
                               frag_b%dyn_pol(:, :, j, 1:n_freq), &
                               frag_b%dipquad(:, j, 1:n_freq), weight(1:n_freq), sep, &
                               e7, slope, turn)
               w_s(i, j) = w_s(i, j) + e7*df7
               call pull%add_at(at, f7*slope)
               pull%turn = pull%turn + f7*turn
            end if
         end do
      end do
      call matrix_pull(pair, w_s, pair%s_half, pair%ds_half, pull)

   contains

      subroutine averages(frag, iso, qq)
         !! The isotropic polarizabilities, `(n_freq, n_lmo)`; `qq` only for `E8`
         type(efp_fragment_t), intent(in) :: frag
         real(dp), allocatable, intent(out) :: iso(:, :), qq(:, :)

         integer :: orbital

         allocate (iso(n_freq, frag%n_lmo), qq(n_freq, frag%n_lmo))
         qq = 0.0_dp
         do orbital = 1, frag%n_lmo
            do k = 1, n_freq
               iso(k, orbital) = isotropic_alpha(frag%dyn_pol(:, :, orbital, k))
               if (with_e8) qq(k, orbital) = isotropic_quadquad(frag%quadquad(:, orbital, k))
            end do
         end do
      end subroutine averages

   end subroutine add_dispersion

   pure subroutine cross_term(alpha_a, dq_a, alpha_b, dq_b, weight, sep, energy, slope, turn)
      !! One orbital pair's undamped `E7` and its derivatives
      !!
      !! In the notation of `dispersion_e7_damped`,
      !!
      !!     E7 = -1/(3 pi) sum_abcde T2_ab T3_cde G_abcde
      !!     G  = sum_k w_k [ alpha^A_ca A^B_b,de - alpha^B_eb A^A_a,cd ]
      !!
      !! `G` holds everything about the orbitals, so the frequencies are summed
      !! once. `T2` and `T3` are successive derivatives of `1/R`, `T3` with its
      !! sign reversed, so `dT2 = -T3` and `dT3 = -T4`.
      real(dp), intent(in) :: alpha_a(:, :, :), alpha_b(:, :, :)   !! (3, 3, n_freq)
      real(dp), intent(in) :: dq_a(:, :), dq_b(:, :)               !! (27, n_freq)
      real(dp), intent(in) :: weight(:)                            !! (n_freq)
      real(dp), intent(in) :: sep(3)        !! From `b`'s orbital to `a`'s, Bohr
      real(dp), intent(out) :: energy
      real(dp), intent(out) :: slope(3)     !! `dE/d(sep)`
      real(dp), intent(out) :: turn(3)      !! `dE/dw`, turning `a`'s tensors in place

      real(dp), parameter :: FACTOR = -1.0_dp/(3.0_dp*PI)
      real(dp) :: t2(3, 3), t3(3, 3, 3), t4(3, 3, 3, 3)
      real(dp) :: from_a(3, 3, 3, N_QUAD_PAIR)   !! `sum_k w alpha^A_ca A^B_b,de`
      real(dp) :: from_b(3, 3, 3, N_QUAD_PAIR)   !! `sum_k w alpha^B_eb A^A_a,cd`
      real(dp) :: pairs_a(3, N_QUAD_PAIR), pairs_b(3, N_QUAD_PAIR)
      real(dp) :: mixed(3, 3), g(3)
      real(dp) :: t
      integer :: a, b, c, d, e, k, x, q

      from_a = 0.0_dp
      from_b = 0.0_dp
      do k = 1, size(weight)
         pairs_a = dq_pairs(dq_a(:, k))
         pairs_b = dq_pairs(dq_b(:, k))
         do q = 1, N_QUAD_PAIR
            do b = 1, 3
               ! from_a(c, a, b, de) and from_b(e, b, a, cd)
               from_a(:, :, b, q) = from_a(:, :, b, q) + weight(k)*alpha_a(:, :, k)*pairs_b(b, q)
               from_b(:, :, b, q) = from_b(:, :, b, q) + weight(k)*alpha_b(:, :, k)*pairs_a(b, q)
            end do
         end do
      end do

      call t_tensors(sep, t2, t3)
      call t4_tensor(sep, t4)
      energy = 0.0_dp
      slope = 0.0_dp
      mixed = 0.0_dp
      do e = 1, 3
         do d = 1, 3
            do c = 1, 3
               do b = 1, 3
                  do a = 1, 3
                     t = from_a(c, a, b, d + 3*(e - 1)) - from_b(e, b, a, c + 3*(d - 1))
                     energy = energy + t2(a, b)*t3(c, d, e)*t
                     do x = 1, 3
                        slope(x) = slope(x) - (t3(a, b, x)*t3(c, d, e) &
                                               + t2(a, b)*t4(c, d, e, x))*t
                     end do
                     ! mixed(u, v): the energy with one index of an `a` tensor
                     ! read at `v` where the interaction reads `u`, over every
                     ! index in turn.
                     g = t2(a, b)*t3(c, d, e)*[(from_a(c, x, b, d + 3*(e - 1)) &
                                                - from_b(e, b, x, c + 3*(d - 1)), x=1, 3)]
                     mixed(a, :) = mixed(a, :) + g
                     g = t2(a, b)*t3(c, d, e)*[(from_a(x, a, b, d + 3*(e - 1)) &
                                                - from_b(e, b, a, x + 3*(d - 1)), x=1, 3)]
                     mixed(c, :) = mixed(c, :) + g
                     g = -t2(a, b)*t3(c, d, e)*[(from_b(e, b, a, c + 3*(x - 1)), x=1, 3)]
                     mixed(d, :) = mixed(d, :) + g
                  end do
               end do
            end do
         end do
      end do
      energy = FACTOR*energy
      slope = FACTOR*slope
      turn = FACTOR*[mixed(3, 2) - mixed(2, 3), mixed(1, 3) - mixed(3, 1), &
                     mixed(2, 1) - mixed(1, 2)]
   end subroutine cross_term

   pure subroutine t4_tensor(sep, t4)
      !! `T4_ijkl = d_i d_j d_k d_l (1/R)`
      real(dp), intent(in) :: sep(3)          !! Bohr
      real(dp), intent(out) :: t4(3, 3, 3, 3)

      real(dp) :: r2, r9
      integer :: i, j, k, l

      r2 = dot_product(sep, sep)
      r9 = r2**4*sqrt(r2)
      do l = 1, 3
         do k = 1, 3
            do j = 1, 3
               do i = 1, 3
                  t4(i, j, k, l) = &
                     (105.0_dp*sep(i)*sep(j)*sep(k)*sep(l) &
                      - 15.0_dp*r2*(same(i, j)*sep(k)*sep(l) + same(i, k)*sep(j)*sep(l) &
                                    + same(i, l)*sep(j)*sep(k) + same(j, k)*sep(i)*sep(l) &
                                    + same(j, l)*sep(i)*sep(k) + same(k, l)*sep(i)*sep(j)) &
                      + 3.0_dp*r2*r2*(same(i, j)*same(k, l) + same(i, k)*same(j, l) &
                                      + same(i, l)*same(j, k)))/r9
               end do
            end do
         end do
      end do
   end subroutine t4_tensor

   pure function same(i, j) result(delta)
      !! The Kronecker delta
      integer, intent(in) :: i, j
      real(dp) :: delta

      delta = merge(1.0_dp, 0.0_dp, i == j)
   end function same

end module mqc_czt_efp_overlap_gradient
