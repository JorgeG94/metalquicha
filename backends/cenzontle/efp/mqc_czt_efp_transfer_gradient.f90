!! Analytic gradient of the EFP2 charge transfer
module mqc_czt_efp_transfer_gradient
   !! The charge transfer from a donor to an acceptor is a function of four
   !! matrices over their canonical orbitals: the overlap and the kinetic energy
   !! between the two, and the potential of the acceptor's multipoles over the
   !! donor's orbitals and between the two sets. `one_direction_weights` gives the
   !! derivative with respect to each; the rest is the chain rule to a geometry.
   !!
   !! **The potential is differentiated by moving the donor.** Its multipoles are
   !! the acceptor's, so they stay where they are and only basis functions move.
   !! For the transfer from the second fragment to the first that gives what the
   !! *second* feels, which is turned into the first's half afterwards; each
   !! matrix is unchanged when both fragments move together, so this may be done
   !! for the potential alone.
   !!
   !! Conventions as in `mqc_czt_efp_orbital_pair`.
   use pic_types, only: dp
   use mqc_error, only: error_t
   use mqc_math_utils, only: cross_product
   use mqc_czt_esp, only: multipole_bra_slopes
   use mqc_czt_efp_read, only: efp_fragment_t
   use mqc_czt_efp_pair, only: padded_ctvec, project, multipole_potential, &
                               traceless_quadrupole
   use mqc_czt_efp_rotate, only: turned_coefficients
   use mqc_czt_efp_orbital_pair, only: ao_pair_t, orbital_pair_t, pull_t, project_pair, &
                                       matrix_pull
   implicit none
   private

   public :: transfer_gradient

contains

   subroutine transfer_gradient(ao, frag_a, frag_b, offset_a, offset_b, shift, turn, error)
      !! The gradient of a pair's `charge_transfer` with respect to the first
      !! fragment, zero if either potential lacks the orbitals or their energies
      type(ao_pair_t), intent(in) :: ao                  !! Of these two, so placed
      type(efp_fragment_t), intent(in) :: frag_a, frag_b
      real(dp), intent(in) :: offset_a(3), offset_b(3)   !! Bohr
      real(dp), intent(out) :: shift(3)                  !! `dE/dX`, Hartree/Bohr
      real(dp), intent(out) :: turn(3)
         !! `dE/dw`, Hartree/radian, about `offset_a`
      type(error_t), intent(inout) :: error

      type(orbital_pair_t) :: pair
      type(pull_t) :: on_a, on_b
      real(dp), allocatable :: ct_a(:, :), ct_b(:, :)
      real(dp), allocatable :: s_bar(:, :), t_bar(:, :), s_back(:, :), t_back(:, :)

      shift = 0.0_dp
      turn = 0.0_dp
      if (.not. (frag_a%has_ctvec .and. frag_b%has_ctvec .and. &
                 frag_a%has_ctfok .and. frag_b%has_ctfok)) return

      call padded_ctvec(frag_a, ao%mol, 0, ao%n_a, ct_a, error)
      if (error%has_error()) return
      call padded_ctvec(frag_b, ao%mol, ao%n_a, ao%mol%nao - ao%n_a, ct_b, error)
      if (error%has_error()) return
      call project_pair(ao, ct_a, ct_b, pair, error)
      if (error%has_error()) return

      on_a%origin = offset_a
      call one_direction(ao, frag_a, frag_b, offset_b, 1, ao%n_a, ct_a, ct_b, pair%s, pair%t, &
                         s_bar, t_bar, on_a, error)
      if (error%has_error()) return
      on_b%origin = offset_b
      call one_direction(ao, frag_b, frag_a, offset_a, ao%n_a + 1, ao%mol%nao, ct_b, ct_a, &
                         transpose(pair%s), transpose(pair%t), s_back, t_back, on_b, error)
      if (error%has_error()) return

      call matrix_pull(pair, s_bar + transpose(s_back), pair%s_half, pair%ds_half, on_a)
      call matrix_pull(pair, t_bar + transpose(t_back), pair%t_half, pair%dt_half, on_a)

      shift = on_a%shift - on_b%shift
      turn = on_a%turn - on_b%turn - cross_product(offset_b - offset_a, on_b%shift)
   end subroutine transfer_gradient

   subroutine one_direction(ao, donor, acceptor, offset_acceptor, first, last, ct_d, ct_c, &
                            s, t, s_bar, t_bar, pull, error)
      !! Twice `E(donor -> acceptor)`: its derivatives with respect to `s` and `t`,
      !! and what the donor feels through the acceptor's potential
      type(ao_pair_t), intent(in) :: ao
      type(efp_fragment_t), intent(in) :: donor, acceptor
      real(dp), intent(in) :: offset_acceptor(3)      !! Bohr
      integer, intent(in) :: first, last              !! The donor's functions
      real(dp), intent(in) :: ct_d(:, :), ct_c(:, :)  !! Donor and acceptor, (nao, n_mo)
      real(dp), intent(in) :: s(:, :), t(:, :)        !! (n_mo_d, n_mo_c)
      real(dp), allocatable, intent(out) :: s_bar(:, :), t_bar(:, :)   !! As `s`
      type(pull_t), intent(inout) :: pull
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: v_ao(:, :), v_dc_bar(:, :), v_dd_bar(:, :)
      real(dp), allocatable :: partner(:, :), back(:, :), turned(:, :, :), weight(:, :)
      real(dp), allocatable :: slopes(:, :), centres(:, :), quad(:, :, :)
      integer :: k, x

      call multipole_potential(ao%mol, acceptor, offset_acceptor, v_ao, error)
      if (error%has_error()) return
      call one_direction_weights(donor%n_occ_ct, acceptor%n_occ_ct, donor%eps_occ, s, t, &
                                 project(ct_c, ao%t, ct_c), project(ct_d, v_ao, ct_c), &
                                 project(ct_d, v_ao, ct_d), s_bar, t_bar, v_dc_bar, v_dd_bar)

      ! Both matrices have a donor orbital on the left, and `V_dd` has one on the
      ! right as well, so what stands opposite each donor orbital is one vector.
      partner = matmul(ct_c, transpose(v_dc_bar)) + matmul(ct_d, v_dd_bar + transpose(v_dd_bar))

      ! The donor's orbitals turning in place.
      call turned_coefficients(ao%mol, ct_d, turned, error)
      if (error%has_error()) return
      back = matmul(v_ao, partner)
      do x = 1, 3
         pull%turn(x) = pull%turn(x) + sum(turned(:, :, x)*back)
      end do

      ! The donor's functions moving. The signs and the third are those of
      ! `multipole_potential`.
      allocate (centres(3, acceptor%n_points), quad(3, 3, acceptor%n_points))
      do k = 1, acceptor%n_points
         centres(:, k) = acceptor%points(:, k) + offset_acceptor
         quad(:, :, k) = -traceless_quadrupole(acceptor%quadrupole(:, k))/3.0_dp
      end do
      weight = matmul(ct_d(first:last, :), transpose(partner))
      call multipole_bra_slopes(ao%mol, centres, -(acceptor%q_elec + acceptor%q_nuc), &
                                -acceptor%dipole, quad, first, last, weight, slopes, error)
      if (error%has_error()) return
      do k = first, last
         ! Minus: the integral differentiates in the electron's coordinate.
         pull%shift = pull%shift - slopes(:, k - first + 1)
         pull%turn = pull%turn - cross_product(ao%arm(:, k), slopes(:, k - first + 1))
      end do
   end subroutine one_direction

   pure subroutine one_direction_weights(n_occ_d, n_occ_c, eps, s, t, t_cc, v_dc, v_dd, &
                                         s_bar, t_bar, v_dc_bar, v_dd_bar)
      !! The derivative of twice `E(donor -> acceptor)` with respect to each matrix
      !!
      !! The names are those of `one_direction` in `mqc_czt_efp_pair`. With `K`
      !! the coupling, `L` the kinetic sum it is multiplied by, `N` the norm of
      !! each virtual and `D = N (e_i - T_nn)`, the energy is
      !! `2 sum_in K (K + L)/D`, and what follows is that differentiated from the
      !! result backwards. `T_nn` and `t_cc` belong to the acceptor alone and do
      !! not change with the geometry.
      integer, intent(in) :: n_occ_d, n_occ_c             !! Occupied orbitals
      real(dp), intent(in) :: eps(:)                      !! Donor's occupied energies
      real(dp), intent(in) :: s(:, :), t(:, :)            !! (n_mo_d, n_mo_c)
      real(dp), intent(in) :: t_cc(:, :)                  !! (n_mo_c, n_mo_c)
      real(dp), intent(in) :: v_dc(:, :), v_dd(:, :)
         !! (n_mo_d, n_mo_c) and (n_mo_d, n_mo_d)
      real(dp), allocatable, intent(out) :: s_bar(:, :), t_bar(:, :), v_dc_bar(:, :)
         !! (n_mo_d, n_mo_c)
      real(dp), allocatable, intent(out) :: v_dd_bar(:, :)
         !! (n_mo_d, n_mo_d), not symmetrised

      real(dp), allocatable :: s_vir(:, :), coupling(:, :), t_vir_occ(:, :), kinetic(:, :)
      real(dp), allocatable :: norm(:), k_bar(:, :), l_bar(:, :), norm_bar(:), x(:, :)
      real(dp) :: denominator
      integer :: n_d, n_c, i, n

      n_d = size(s, 1)
      n_c = size(s, 2)
      s_vir = s(:, n_occ_c + 1:)
      coupling = v_dc(1:n_occ_d, n_occ_c + 1:) - matmul(v_dd(1:n_occ_d, :), s_vir)
      t_vir_occ = t_cc(n_occ_c + 1:, 1:n_occ_c) &
                  - matmul(transpose(s_vir), t(:, 1:n_occ_c))
      kinetic = matmul(s(1:n_occ_d, 1:n_occ_c), transpose(t_vir_occ))
      norm = 1.0_dp - sum(s_vir**2, dim=1)

      allocate (k_bar(n_occ_d, n_c - n_occ_c), l_bar(n_occ_d, n_c - n_occ_c))
      allocate (norm_bar(n_c - n_occ_c))
      norm_bar = 0.0_dp
      do n = 1, n_c - n_occ_c
         do i = 1, n_occ_d
            denominator = norm(n)*(eps(i) - t_cc(n_occ_c + n, n_occ_c + n))
            k_bar(i, n) = 2.0_dp*(2.0_dp*coupling(i, n) + kinetic(i, n))/denominator
            l_bar(i, n) = 2.0_dp*coupling(i, n)/denominator
            norm_bar(n) = norm_bar(n) - 2.0_dp*coupling(i, n) &
                          *(coupling(i, n) + kinetic(i, n))/(denominator*norm(n))
         end do
      end do

      allocate (s_bar(n_d, n_c), t_bar(n_d, n_c), v_dc_bar(n_d, n_c), v_dd_bar(n_d, n_d))
      v_dc_bar = 0.0_dp
      v_dc_bar(1:n_occ_d, n_occ_c + 1:) = k_bar
      v_dd_bar = 0.0_dp
      v_dd_bar(1:n_occ_d, :) = -matmul(k_bar, transpose(s_vir))

      x = matmul(transpose(s(1:n_occ_d, 1:n_occ_c)), l_bar)
      t_bar = 0.0_dp
      t_bar(:, 1:n_occ_c) = -matmul(s_vir, transpose(x))

      s_bar = 0.0_dp
      s_bar(1:n_occ_d, 1:n_occ_c) = matmul(l_bar, t_vir_occ)
      s_bar(:, n_occ_c + 1:) = -matmul(transpose(v_dd(1:n_occ_d, :)), k_bar) &
                               - matmul(t(:, 1:n_occ_c), x) &
                               - 2.0_dp*s_vir*spread(norm_bar, 1, n_d)
   end subroutine one_direction_weights

end module mqc_czt_efp_transfer_gradient
