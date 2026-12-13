!! Spin-orbit coupling between Tamm-Dancoff singlets and triplets
module mqc_czt_soc_tda
   !! Spin-orbit state interaction over a closed-shell reference and its TDA
   !! roots: the matrix elements of the one-electron operator from
   !! `mqc_czt_spin_orbit` between the ground state, every singlet and every
   !! component `M_S = +1, 0, -1` of every triplet, and the levels of the
   !! spin-free energies plus that coupling, diagonalised together.
   !!
   !! The states are configuration-interaction-singles-like: a singlet is
   !! `sum_ia X_ia (a+_a,alpha i_alpha + a+_a,beta i_beta)/sqrt(2) |0>`, the
   !! triplet components `(a+_a,alpha i_alpha - a+_a,beta i_beta)/sqrt(2)`,
   !! `a+_a,alpha i_beta` and `a+_a,beta i_alpha`, each with `X` normalised to
   !! one. The phase of each component is a convention and none of the
   !! reported numbers depends on it: a coupling is reported as
   !! `sqrt(sum_M |<S|H_SO|T,M>|^2)`, and the levels are eigenvalues.
   !!
   !! Every matrix element is the one-body formula over spin orbitals,
   !! `<D_i^a|O|D_j^b> = delta_ij o_ab - delta_ab o_ji` and
   !! `<0|O|D_j^b> = o_jb`, summed over the spin channels of the two states;
   !! `<0|O|0>` vanishes because the operator is traceless in spin.
   !!
   !! Given the dipole integrals it also reports phosphorescence: the dipole,
   !! spin-free, in the same basis by the same formula with the spin factor
   !! the identity, rotated into the levels. The transition moment of a level
   !! is taken from the lowest level, its oscillator strength is
   !! `(2/3) dE |mu|^2`, and its radiative rate the Einstein coefficient in
   !! vacuum, `(4/3) alpha^3 dE^3 |mu|^2`. `<0|mu|0>` is left out of the
   !! matrix: that shifts it by a multiple of the identity and changes no
   !! moment between two different levels.
   use pic_types, only: dp
   use pic_lapack_interfaces, only: pic_heev
   use mqc_error, only: error_t, ERROR_VALIDATION, ERROR_GENERIC
   use mqc_calculation_defaults, only: STATE_SPIN_SINGLET, STATE_SPIN_TRIPLET
   use mqc_physical_constants, only: FINE_STRUCTURE, AU_TIME_S
   implicit none
   private

   public :: spin_orbit_states_t
   public :: spin_orbit_states

   integer, parameter :: KIND_GROUND = 0
   integer, parameter :: KIND_SINGLET = 1
   integer, parameter :: KIND_TRIPLET_PLUS = 2
   integer, parameter :: KIND_TRIPLET_ZERO = 3
   integer, parameter :: KIND_TRIPLET_MINUS = 4
   integer, parameter :: ALPHA = 1
   integer, parameter :: BETA = 2
   integer, parameter :: N_COMP = 3
   integer, parameter :: N_SUBLEVELS = 3
   real(dp), parameter :: DEGENERATE_LEVELS = 1.0e-10_dp
      !! Hartree. Levels closer than this share one averaged singlet weight,
      !! since the eigenvectors within a degenerate set are not unique.
   real(dp), parameter :: DEGENERATE_ROOTS = 1.0e-8_dp
      !! Hartree. Spin-free triplet roots this close to the lowest are one
      !! spatially degenerate manifold with it (a 3-Pi, a 3-E): the solver's
      !! roots converge far tighter than this, and a real splitting is far wider.

   type :: spin_orbit_states_t
      !! What a spin-orbit state interaction reports
      integer, allocatable :: singlet_states(:)
         !! (n_singlets) where each singlet sits in the spin-free spectrum, 1-based
      integer, allocatable :: triplet_states(:)
         !! (n_triplets) where each triplet sits in the spin-free spectrum, 1-based
      real(dp), allocatable :: ground_triplet(:)
         !! (n_triplets) `sqrt(sum_M |<S_0|H_SO|T_n,M>|^2)`, Hartree
      real(dp), allocatable :: singlet_triplet(:, :)
         !! (n_singlets, n_triplets) `sqrt(sum_M |<S_m|H_SO|T_n,M>|^2)`, Hartree
      real(dp), allocatable :: level_energies(:)
         !! (1 + n_singlets + 3 n_triplets) the spin-orbit levels, ascending, in
         !! Hartree relative to the spin-free ground state: the first is the
         !! ground state's own (negative) shift.
      real(dp), allocatable :: level_singlet_weight(:)
         !! (1 + n_singlets + 3 n_triplets) the weight of the ground state and
         !! the singlets in each level, 0 to 1; the rest is triplet
      real(dp), allocatable :: level_oscillator_strength(:)
         !! (1 + n_singlets + 3 n_triplets) length gauge, from the lowest level;
         !! zero for the lowest itself. Allocated only when the dipole
         !! integrals were given, as is everything below.
      integer :: lowest_triplet = 0
         !! Where the lowest triplet sits in the spin-free spectrum, 1-based;
         !! the first of them when it is spatially degenerate
      integer, allocatable :: phosphorescence_levels(:)
         !! (3g) the levels with the most lowest-triplet character, ascending,
         !! for a lowest triplet of spatial degeneracy g (1 unless it is a
         !! 3-Pi or 3-E, whose g partner roots are counted together)
      real(dp), allocatable :: phosphorescence_triplet_weight(:)
         !! (3g) the lowest triplet manifold's weight in each of those levels,
         !! 0 to 1
      real(dp), allocatable :: phosphorescence_rates(:)
         !! (3g) radiative rate of each to the lowest level, s^-1, in vacuum
      real(dp) :: phosphorescence_lifetime = 0.0_dp
         !! Seconds, `3g / sum(phosphorescence_rates)`: the 3g sublevels
         !! equally populated, the high-temperature limit. Zero when every
         !! rate is.
   end type spin_orbit_states_t

contains

   subroutine spin_orbit_states(hso_ao, orbitals, n_occ, excitations, state_spin, &
                                x_amplitudes, so, error, dipole_ao)
      !! Couple the ground state and the TDA roots through `hso_ao`
      real(dp), intent(in) :: hso_ao(:, :, :)
         !! (n_ao, n_ao, 3) from `spin_orbit_operator`: the operator is
         !! `sum_k i hso_ao(:, :, k) s_k`
      real(dp), intent(in) :: orbitals(:, :)   !! (n_ao, n_mo) the reference's
      integer, intent(in) :: n_occ             !! Doubly occupied orbitals
      real(dp), intent(in) :: excitations(:)   !! (n_states) Hartree
      integer, intent(in) :: state_spin(:)
         !! (n_states) `STATE_SPIN_SINGLET` or `STATE_SPIN_TRIPLET`
      real(dp), intent(in) :: x_amplitudes(:, :)
         !! (n_occ n_vir, n_states) flat `(i - 1) n_vir + a`, any normalisation
      type(spin_orbit_states_t), intent(out) :: so
      type(error_t), intent(inout) :: error
      real(dp), intent(in), optional :: dipole_ao(:, :, :)
         !! (n_ao, n_ao, 3) `<u|r|v>`, any origin; present, phosphorescence is
         !! computed too

      real(dp), allocatable :: a_mo(:, :, :), u(:, :, :), pv(:, :, :, :), po(:, :, :, :)
      real(dp), allocatable :: g(:, :), w(:), weight(:)
      complex(dp), allocatable :: h(:, :), vectors(:, :)
      integer, allocatable :: basis_kind(:), basis_vector(:)
      complex(dp) :: spin(2, 2, N_COMP)
      integer :: n_mo, n_vir, n_states, ns, nt, n_basis, st, comp, p, q, m, t, first, last, info

      if (error%has_error()) return
      n_mo = size(orbitals, 2)
      n_vir = n_mo - n_occ
      n_states = size(excitations)
      if (size(x_amplitudes, 1) /= n_occ*n_vir .or. size(x_amplitudes, 2) /= n_states &
          .or. size(state_spin) /= n_states) then
         call error%set(ERROR_VALIDATION, "spin-orbit coupling was handed amplitudes "// &
                        "that do not match the reference's occupied and virtual orbitals")
         return
      end if
      ns = count(state_spin == STATE_SPIN_SINGLET)
      nt = count(state_spin == STATE_SPIN_TRIPLET)
      if (ns + nt /= n_states .or. nt == 0) then
         call error%set(ERROR_VALIDATION, "spin-orbit coupling needs singlet and "// &
                        "triplet roots of a closed-shell reference")
         return
      end if

      ! The operator over the molecular orbitals.
      allocate (a_mo(n_mo, n_mo, N_COMP))
      do comp = 1, N_COMP
         a_mo(:, :, comp) = matmul(transpose(orbitals), matmul(hso_ao(:, :, comp), orbitals))
      end do

      ! Each root's amplitudes as an (occupied, virtual) matrix of unit norm,
      ! and the two contractions every pair of roots reuses:
      ! `pv = X A_vv^T` and `po = A_oo^T X`, and `g = sum X A_ov`.
      allocate (u(n_occ, n_vir, n_states), pv(n_occ, n_vir, N_COMP, n_states), &
                po(n_occ, n_vir, N_COMP, n_states), g(N_COMP, n_states))
      do st = 1, n_states
         u(:, :, st) = transpose(reshape(x_amplitudes(:, st), [n_vir, n_occ]))
         u(:, :, st) = u(:, :, st)/norm2(u(:, :, st))
         do comp = 1, N_COMP
            pv(:, :, comp, st) = matmul(u(:, :, st), &
                                        transpose(a_mo(n_occ + 1:, n_occ + 1:, comp)))
            po(:, :, comp, st) = matmul(transpose(a_mo(1:n_occ, 1:n_occ, comp)), u(:, :, st))
            g(comp, st) = sum(u(:, :, st)*a_mo(1:n_occ, n_occ + 1:, comp))
         end do
      end do

      ! The basis: the ground state, the singlets in spectrum order, then
      ! M_S = +1, 0, -1 of each triplet.
      n_basis = 1 + ns + 3*nt
      allocate (basis_kind(n_basis), basis_vector(n_basis))
      allocate (so%singlet_states(ns), so%triplet_states(nt))
      basis_kind(1) = KIND_GROUND
      basis_vector(1) = 0
      p = 1
      m = 0
      t = 0
      do st = 1, n_states
         if (state_spin(st) /= STATE_SPIN_SINGLET) cycle
         p = p + 1
         m = m + 1
         basis_kind(p) = KIND_SINGLET
         basis_vector(p) = st
         so%singlet_states(m) = st
      end do
      do st = 1, n_states
         if (state_spin(st) /= STATE_SPIN_TRIPLET) cycle
         t = t + 1
         so%triplet_states(t) = st
         basis_kind(p + 1:p + 3) = [KIND_TRIPLET_PLUS, KIND_TRIPLET_ZERO, KIND_TRIPLET_MINUS]
         basis_vector(p + 1:p + 3) = st
         p = p + 3
      end do

      spin = spin_matrices()
      allocate (h(n_basis, n_basis))
      h = (0.0_dp, 0.0_dp)
      do q = 2, n_basis
         h(1, q) = ground_element(basis_kind(q), g(:, basis_vector(q)), spin)
         h(q, 1) = conjg(h(1, q))
         do p = 2, n_basis
            h(p, q) = excited_element(basis_kind(p), basis_kind(q), &
                                      u(:, :, basis_vector(p)), &
                                      pv(:, :, :, basis_vector(q)), &
                                      po(:, :, :, basis_vector(q)), spin)
         end do
         h(q, q) = h(q, q) + cmplx(excitations(basis_vector(q)), 0.0_dp, kind=dp)
      end do

      ! The couplings, summed over the triplet's three components.
      allocate (so%ground_triplet(nt), so%singlet_triplet(ns, nt))
      do t = 1, nt
         first = 1 + ns + 3*(t - 1) + 1
         last = first + 2
         so%ground_triplet(t) = sqrt(sum(abs(h(1, first:last))**2))
         do m = 1, ns
            so%singlet_triplet(m, t) = sqrt(sum(abs(h(1 + m, first:last))**2))
         end do
      end do

      allocate (vectors, source=h)
      allocate (w(n_basis))
      call pic_heev(vectors, w, jobz="V", uplo="U", info=info)
      if (info /= 0) then
         call error%set(ERROR_GENERIC, "the spin-orbit state-interaction matrix could "// &
                        "not be diagonalised")
         return
      end if
      allocate (weight(n_basis))
      do p = 1, n_basis
         weight(p) = sum(abs(vectors(1:1 + ns, p))**2)
      end do
      call average_degenerate(w, weight)
      if (present(dipole_ao)) then
         call phosphorescence(dipole_ao, orbitals, n_occ, excitations, u, basis_kind, &
                              basis_vector, ns, vectors, w, so)
      end if
      call move_alloc(w, so%level_energies)
      call move_alloc(weight, so%level_singlet_weight)
   end subroutine spin_orbit_states

   subroutine phosphorescence(dipole_ao, orbitals, n_occ, excitations, u, basis_kind, &
                              basis_vector, ns, vectors, w, so)
      !! Oscillator strengths from the lowest level, and the lowest triplet's
      !! three sublevels with their radiative rates
      real(dp), intent(in) :: dipole_ao(:, :, :)    !! (n_ao, n_ao, 3)
      real(dp), intent(in) :: orbitals(:, :)        !! (n_ao, n_mo)
      integer, intent(in) :: n_occ
      real(dp), intent(in) :: excitations(:)        !! (n_states) Hartree
      real(dp), intent(in) :: u(:, :, :)            !! (n_occ, n_vir, n_states) unit norm
      integer, intent(in) :: basis_kind(:), basis_vector(:)   !! (n_basis)
      integer, intent(in) :: ns                     !! Singlets in the basis
      complex(dp), intent(in) :: vectors(:, :)      !! (n_basis, n_basis) the levels
      real(dp), intent(in) :: w(:)                  !! (n_basis) Hartree, ascending
      type(spin_orbit_states_t), intent(inout) :: so

      real(dp), allocatable :: d_mo(:, :, :), pv(:, :, :, :), po(:, :, :, :), gd(:, :)
      real(dp), allocatable :: dmat(:, :, :), mu2(:), t1_weight(:), rate(:), de(:)
      complex(dp), allocatable :: row(:), moment(:)
      logical, allocatable :: taken(:)
      integer :: n_mo, n_vir, n_states, n_basis, st, comp, p, q, k, t, t1, first, n_sub

      n_mo = size(orbitals, 2)
      n_vir = n_mo - n_occ
      n_states = size(u, 3)
      n_basis = size(w)

      allocate (d_mo(n_mo, n_mo, N_COMP))
      do comp = 1, N_COMP
         d_mo(:, :, comp) = -matmul(transpose(orbitals), matmul(dipole_ao(:, :, comp), orbitals))
      end do
      allocate (pv(n_occ, n_vir, N_COMP, n_states), po(n_occ, n_vir, N_COMP, n_states), &
                gd(N_COMP, n_states))
      do st = 1, n_states
         do comp = 1, N_COMP
            pv(:, :, comp, st) = matmul(u(:, :, st), transpose(d_mo(n_occ + 1:, n_occ + 1:, comp)))
            po(:, :, comp, st) = matmul(transpose(d_mo(1:n_occ, 1:n_occ, comp)), u(:, :, st))
            gd(comp, st) = sum(u(:, :, st)*d_mo(1:n_occ, n_occ + 1:, comp))
         end do
      end do

      allocate (dmat(n_basis, n_basis, N_COMP))
      dmat = 0.0_dp
      do q = 2, n_basis
         dmat(1, q, :) = spin_free_ground(basis_kind(q))*gd(:, basis_vector(q))
         dmat(q, 1, :) = dmat(1, q, :)
         do p = 2, n_basis
            do comp = 1, N_COMP
               dmat(p, q, comp) = spin_free_element(basis_kind(p), basis_kind(q), &
                                                    u(:, :, basis_vector(p)), &
                                                    pv(:, :, comp, basis_vector(q)), &
                                                    po(:, :, comp, basis_vector(q)))
            end do
         end do
      end do

      ! `<1|mu_c|K>` for every level K, summed over components as |mu|^2.
      allocate (mu2(n_basis), row(n_basis), moment(n_basis))
      mu2 = 0.0_dp
      do comp = 1, N_COMP
         row = matmul(conjg(vectors(:, 1)), cmplx(dmat(:, :, comp), 0.0_dp, kind=dp))
         moment = matmul(row, vectors)
         mu2 = mu2 + abs(moment)**2
      end do
      call average_degenerate(w, mu2)

      allocate (de(n_basis))
      de = w - w(1)
      so%level_oscillator_strength = 2.0_dp/3.0_dp*de*mu2
      so%level_oscillator_strength(1) = 0.0_dp
      rate = 4.0_dp/3.0_dp*FINE_STRUCTURE**3*de**3*mu2/AU_TIME_S

      ! The lowest triplet's components, and the levels they went to. A
      ! spatially degenerate one is g roots of one manifold: spin-orbit mixes
      ! the partners, so its 3g sublevels share their triplet character
      ! between all g roots, and keeping three of them would pick half a
      ! 3-Pi by rounding.
      t1 = minloc(excitations(so%triplet_states), dim=1)
      so%lowest_triplet = so%triplet_states(t1)
      allocate (t1_weight(n_basis))
      t1_weight = 0.0_dp
      n_sub = 0
      do t = 1, size(so%triplet_states)
         if (excitations(so%triplet_states(t)) - excitations(so%lowest_triplet) &
             > DEGENERATE_ROOTS) cycle
         first = 1 + ns + 3*(t - 1) + 1
         do k = 1, n_basis
            t1_weight(k) = t1_weight(k) + sum(abs(vectors(first:first + 2, k))**2)
         end do
         n_sub = n_sub + N_SUBLEVELS
      end do
      call average_degenerate(w, t1_weight)
      allocate (taken(n_basis))
      taken = .false.
      do k = 1, n_sub
         taken(maxloc(t1_weight, dim=1, mask=.not. taken)) = .true.
      end do
      so%phosphorescence_levels = pack([(k, k=1, n_basis)], taken)
      so%phosphorescence_triplet_weight = t1_weight(so%phosphorescence_levels)
      so%phosphorescence_rates = rate(so%phosphorescence_levels)
      if (sum(so%phosphorescence_rates) > 0.0_dp) then
         so%phosphorescence_lifetime = real(n_sub, dp)/sum(so%phosphorescence_rates)
      end if
   end subroutine phosphorescence

   pure function spin_free_ground(kind) result(factor)
      !! `<0|O|V> / sum_jb X_jb o_jb` for a spin-free `O`
      integer, intent(in) :: kind
      real(dp) :: factor

      integer :: n, c
      integer :: occ_spin(2), vir_spin(2)
      real(dp) :: coef(2)

      call channels(kind, n, occ_spin, vir_spin, coef)
      factor = 0.0_dp
      do c = 1, n
         if (occ_spin(c) == vir_spin(c)) factor = factor + coef(c)
      end do
   end function spin_free_ground

   pure function spin_free_element(kind_p, kind_q, u_p, pv_q, po_q) result(element)
      !! `<P|O|Q>` between two excited basis states for a spin-free `O`,
      !! without `<0|O|0>`
      integer, intent(in) :: kind_p, kind_q
      real(dp), intent(in) :: u_p(:, :)    !! (n_occ, n_vir) the bra's amplitudes
      real(dp), intent(in) :: pv_q(:, :)   !! (n_occ, n_vir) `X_q O_vv^T`
      real(dp), intent(in) :: po_q(:, :)   !! (n_occ, n_vir) `O_oo^T X_q`
      real(dp) :: element

      integer :: n_p, n_q, cp, cq
      integer :: occ_p(2), vir_p(2), occ_q(2), vir_q(2)
      real(dp) :: coef_p(2), coef_q(2)
      real(dp) :: overlap

      call channels(kind_p, n_p, occ_p, vir_p, coef_p)
      call channels(kind_q, n_q, occ_q, vir_q, coef_q)
      overlap = 0.0_dp
      do cp = 1, n_p
         do cq = 1, n_q
            if (occ_p(cp) == occ_q(cq) .and. vir_p(cp) == vir_q(cq)) then
               overlap = overlap + coef_p(cp)*coef_q(cq)
            end if
         end do
      end do
      element = 0.0_dp
      if (overlap /= 0.0_dp) element = overlap*(sum(u_p*pv_q) - sum(u_p*po_q))
   end function spin_free_element

   pure function spin_matrices() result(s)
      !! `s_x`, `s_y`, `s_z` of one electron, rows and columns alpha then beta
      complex(dp) :: s(2, 2, N_COMP)

      s = (0.0_dp, 0.0_dp)
      s(ALPHA, BETA, 1) = (0.5_dp, 0.0_dp)
      s(BETA, ALPHA, 1) = (0.5_dp, 0.0_dp)
      s(ALPHA, BETA, 2) = (0.0_dp, -0.5_dp)
      s(BETA, ALPHA, 2) = (0.0_dp, 0.5_dp)
      s(ALPHA, ALPHA, 3) = (0.5_dp, 0.0_dp)
      s(BETA, BETA, 3) = (-0.5_dp, 0.0_dp)
   end function spin_matrices

   pure subroutine channels(kind, n, occ_spin, vir_spin, coef)
      !! The spin-orbital excitations one basis state is made of
      integer, intent(in) :: kind   !! One of the `KIND_*` constants, not the ground state
      integer, intent(out) :: n     !! How many channels, one or two
      integer, intent(out) :: occ_spin(2), vir_spin(2)
         !! The spin of the orbital vacated and of the one filled
      real(dp), intent(out) :: coef(2)

      real(dp), parameter :: HALF_ROOT = 0.70710678118654752440_dp

      occ_spin = ALPHA
      vir_spin = ALPHA
      coef = 0.0_dp
      select case (kind)
      case (KIND_SINGLET)
         n = 2
         occ_spin = [ALPHA, BETA]
         vir_spin = [ALPHA, BETA]
         coef = [HALF_ROOT, HALF_ROOT]
      case (KIND_TRIPLET_ZERO)
         n = 2
         occ_spin = [ALPHA, BETA]
         vir_spin = [ALPHA, BETA]
         coef = [HALF_ROOT, -HALF_ROOT]
      case (KIND_TRIPLET_PLUS)
         n = 1
         occ_spin(1) = BETA
         vir_spin(1) = ALPHA
         coef(1) = 1.0_dp
      case default
         n = 1
         occ_spin(1) = ALPHA
         vir_spin(1) = BETA
         coef(1) = 1.0_dp
      end select
   end subroutine channels

   pure function ground_element(kind, g, spin) result(element)
      !! `<0|H_SO|V>`, from `g(k) = sum_jb X_jb A^k_jb`
      integer, intent(in) :: kind
      real(dp), intent(in) :: g(N_COMP)
      complex(dp), intent(in) :: spin(2, 2, N_COMP)
      complex(dp) :: element

      integer :: n, c, comp
      integer :: occ_spin(2), vir_spin(2)
      real(dp) :: coef(2)

      call channels(kind, n, occ_spin, vir_spin, coef)
      element = (0.0_dp, 0.0_dp)
      do c = 1, n
         do comp = 1, N_COMP
            element = element + coef(c)*spin(occ_spin(c), vir_spin(c), comp) &
                      *cmplx(0.0_dp, g(comp), kind=dp)
         end do
      end do
   end function ground_element

   pure function excited_element(kind_p, kind_q, u_p, pv_q, po_q, spin) result(element)
      !! `<P|H_SO|Q>` between two excited basis states
      integer, intent(in) :: kind_p, kind_q
      real(dp), intent(in) :: u_p(:, :)      !! (n_occ, n_vir) the bra's amplitudes
      real(dp), intent(in) :: pv_q(:, :, :)  !! (n_occ, n_vir, 3) `X_q A_vv^T`
      real(dp), intent(in) :: po_q(:, :, :)  !! (n_occ, n_vir, 3) `A_oo^T X_q`
      complex(dp), intent(in) :: spin(2, 2, N_COMP)
      complex(dp) :: element

      integer :: n_p, n_q, cp, cq, comp
      integer :: occ_p(2), vir_p(2), occ_q(2), vir_q(2)
      real(dp) :: coef_p(2), coef_q(2), tv(N_COMP), to(N_COMP)

      do comp = 1, N_COMP
         tv(comp) = sum(u_p*pv_q(:, :, comp))
         to(comp) = sum(u_p*po_q(:, :, comp))
      end do
      call channels(kind_p, n_p, occ_p, vir_p, coef_p)
      call channels(kind_q, n_q, occ_q, vir_q, coef_q)
      element = (0.0_dp, 0.0_dp)
      do cp = 1, n_p
         do cq = 1, n_q
            do comp = 1, N_COMP
               if (occ_p(cp) == occ_q(cq)) then
                  element = element + coef_p(cp)*coef_q(cq) &
                            *spin(vir_p(cp), vir_q(cq), comp)*cmplx(0.0_dp, tv(comp), kind=dp)
               end if
               if (vir_p(cp) == vir_q(cq)) then
                  element = element - coef_p(cp)*coef_q(cq) &
                            *spin(occ_q(cq), occ_p(cp), comp)*cmplx(0.0_dp, to(comp), kind=dp)
               end if
            end do
         end do
      end do
   end function excited_element

   pure subroutine average_degenerate(w, weight)
      !! Replace each weight by its mean over the levels degenerate with it
      real(dp), intent(in) :: w(:)          !! Ascending
      real(dp), intent(inout) :: weight(:)

      integer :: first, last

      first = 1
      do while (first <= size(w))
         last = first
         do while (last < size(w))
            if (w(last + 1) - w(first) > DEGENERATE_LEVELS) exit
            last = last + 1
         end do
         weight(first:last) = sum(weight(first:last))/real(last - first + 1, dp)
         first = last + 1
      end do
   end subroutine average_degenerate

end module mqc_czt_soc_tda
