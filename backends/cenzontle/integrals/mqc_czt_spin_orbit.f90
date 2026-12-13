!! The Breit-Pauli spin-orbit operator over the atomic-orbital basis
module mqc_czt_spin_orbit
   !! The one-electron spin-orbit operator a state-interaction calculation
   !! couples spin-free states through, in one of three approximations:
   !!
   !! - `SO_ONE_ELECTRON`: the bare one-electron Breit-Pauli term,
   !!   `(alpha^2/2) sum_A Z_A (r_A x p)/r_A^3 . s`. It overestimates
   !!   couplings, by tens of percent for second-row atoms, because nothing
   !!   screens the nuclei.
   !! - `SO_KOSEKI`: the same term with each nucleus's charge replaced by
   !!   Koseki's fitted effective charge, which stands in for the two-electron
   !!   screening (J. Phys. Chem. 96, 10768 (1992)). Fitted for H to Ar only.
   !! - `SO_SOMF`: the spin-orbit mean field of Hess et al. (Chem. Phys. Lett.
   !!   251, 365 (1996)) in the form of Neese (J. Chem. Phys. 122, 034107
   !!   (2005)): the one-electron term plus the two-electron spin-same-orbit
   !!   and spin-other-orbit terms averaged over the closed-shell reference
   !!   density, `J - 3/2 (K + K')` of the `(p x V p | )` integrals.
   !!
   !! Each returns three real antisymmetric matrices `h(:, :, k)`, one per
   !! Cartesian component, such that the operator is
   !! `H_SO = sum_k i h(:, :, k) s_k`, in Hartree, with `s` the spin of one
   !! electron. The matrix is real because the operator is imaginary and
   !! Hermitian over a real basis.
   use pic_types, only: dp
   use pic_io, only: to_char
   use mqc_error, only: error_t, ERROR_VALIDATION
   use mqc_physical_constants, only: FINE_STRUCTURE
   use mqc_czt_integrals, only: czt_molecule_t, shell_dim
   use mqc_czt_giao, only: giao_one_electron, GIAO_PRINVXP
   use libcint_fortran, only: LIBCINT_CHARGE_OF, &
                              libcint_1e_pnucxp_sph, libcint_1e_pnucxp_cart, &
                              libcint_2e_p1vxp1_sph, libcint_2e_p1vxp1_cart
   implicit none
   private

   public :: spin_orbit_operator
   public :: spin_orbit_kind
   public :: spin_orbit_decline
   public :: koseki_charge
   public :: SO_ONE_ELECTRON, SO_KOSEKI, SO_SOMF
   public :: KOSEKI_MAX_Z

   integer, parameter :: SO_ONE_ELECTRON = 1
      !! The bare one-electron Breit-Pauli operator
   integer, parameter :: SO_KOSEKI = 2
      !! The one-electron operator over Koseki's effective nuclear charges
   integer, parameter :: SO_SOMF = 3
      !! The one-electron operator plus the spin-orbit mean field
   integer, parameter :: KOSEKI_MAX_Z = 18
      !! The heaviest element Koseki's all-electron effective charges were fitted for
   integer, parameter :: N_COMP = 3
      !! Cartesian components of the operator
   real(dp), parameter :: SOMF_EXCHANGE = 1.5_dp
      !! Weight of each exchange-like term of the mean field, `J - 3/2 (K + K')`

contains

   pure function koseki_charge(z) result(z_eff)
      !! Koseki's effective nuclear charge for the one-electron operator
      !!
      !! J. Phys. Chem. 96, 10768 (1992), the all-electron fit: the charge
      !! itself for H and He, `Z (0.3 + 0.05 Z)` for Li to Ne and
      !! `Z (1.05 - 0.0125 Z)` for Na to Ar. Undefined above `KOSEKI_MAX_Z`,
      !! where the caller refuses.
      integer, intent(in) :: z   !! Atomic number
      real(dp) :: z_eff

      if (z <= 2) then
         z_eff = real(z, dp)
      else if (z <= 10) then
         z_eff = real(z, dp)*(0.3_dp + 0.05_dp*real(z, dp))
      else
         z_eff = real(z, dp)*(1.05_dp - 0.0125_dp*real(z, dp))
      end if
   end function koseki_charge

   pure function spin_orbit_kind(name) result(kind)
      !! The `SO_*` constant a deck's `spin_orbit` word names; zero for none
      character(len=*), intent(in) :: name
         !! "somf", "one_electron" or "koseki"; anything else is zero
      integer :: kind

      select case (trim(name))
      case ("one_electron")
         kind = SO_ONE_ELECTRON
      case ("koseki")
         kind = SO_KOSEKI
      case ("somf")
         kind = SO_SOMF
      case default
         kind = 0
      end select
   end function spin_orbit_kind

   function spin_orbit_decline(mol, kind) result(reason)
      !! Why `spin_orbit_operator` would refuse `mol`; empty when it would not
      !!
      !! A molecule with an effective core potential is refused for every
      !! operator: it would see the reduced core charge and no spin-orbit
      !! term of the potential, and libfint has no spin-orbit ECP integrals.
      !! Koseki's charges are refused above argon, where they were not fitted.
      type(czt_molecule_t), intent(in) :: mol
      integer, intent(in) :: kind   !! One of the `SO_*` constants
      character(len=:), allocatable :: reason

      integer :: atom, z

      reason = ""
      if (mol%necpbas > 0) then
         reason = "a spin-orbit operator with an effective core potential: the "// &
                  "potential's own spin-orbit term is not implemented, and the "// &
                  "one-electron term would see only the reduced core charge. Use an "// &
                  "all-electron basis"
         return
      end if
      if (kind /= SO_KOSEKI) return
      do atom = 1, mol%natm
         z = mol%atm(LIBCINT_CHARGE_OF, atom)
         if (z > KOSEKI_MAX_Z) then
            reason = "Koseki's effective charges are fitted for hydrogen to argon, and "// &
                     "this molecule has an atom of atomic number "//to_char(z)// &
                     ". Use 'somf'"
            return
         end if
      end do
   end function spin_orbit_decline

   subroutine spin_orbit_operator(mol, kind, hso, error, density)
      !! The spin-orbit operator over `mol`'s basis
      !!
      !! Refuses what `spin_orbit_decline` names.
      type(czt_molecule_t), intent(in) :: mol
      integer, intent(in) :: kind
         !! `SO_ONE_ELECTRON`, `SO_KOSEKI` or `SO_SOMF`
      real(dp), allocatable, intent(out) :: hso(:, :, :)
         !! (n_ao, n_ao, 3), antisymmetric in its first two indices, Hartree.
         !! The operator is `sum_k i hso(:, :, k) s_k`.
      type(error_t), intent(inout) :: error
      real(dp), intent(in), optional :: density(:, :)
         !! (n_ao, n_ao) the reference's spin-summed density, `2 C_occ C_occ^T`
         !! for a closed shell. Required by `SO_SOMF`, ignored otherwise.

      real(dp), allocatable :: vj(:, :, :), vk(:, :, :), at_atom(:, :, :)
      character(len=:), allocatable :: reason
      integer :: atom

      if (error%has_error()) return
      reason = spin_orbit_decline(mol, kind)
      if (len(reason) > 0) then
         call error%set(ERROR_VALIDATION, reason)
         return
      end if

      select case (kind)
      case (SO_ONE_ELECTRON)
         call nuclear_term(mol, hso)
      case (SO_KOSEKI)
         allocate (hso(mol%nao, mol%nao, N_COMP))
         hso = 0.0_dp
         do atom = 1, mol%natm
            call giao_one_electron(mol, GIAO_PRINVXP, at_atom, error, &
                                   origin=mol%coords(:, atom))
            if (error%has_error()) return
            hso = hso - koseki_charge(mol%atm(LIBCINT_CHARGE_OF, atom))*at_atom
         end do
      case (SO_SOMF)
         if (.not. present(density)) then
            call error%set(ERROR_VALIDATION, "the spin-orbit mean field was asked for "// &
                           "without the reference density it averages over")
            return
         end if
         call nuclear_term(mol, hso)
         call mean_field_term(mol, density, vj, vk)
         hso = hso + vj - SOMF_EXCHANGE*vk
      case default
         call error%set(ERROR_VALIDATION, "unknown spin-orbit operator")
         return
      end select

      ! `i sigma . (p V x p) / (4 c^2)` is Neese's Eq. 2, and `sigma = 2 s`.
      hso = 0.5_dp*FINE_STRUCTURE**2*hso
   end subroutine spin_orbit_operator

   subroutine nuclear_term(mol, matrix)
      !! `(p_i | V_nuc x | p_j)`, libcint's `int1e_pnucxp`, every ordered shell pair
      type(czt_molecule_t), intent(in) :: mol
      real(dp), allocatable, intent(out) :: matrix(:, :, :)
         !! (n_ao, n_ao, 3), antisymmetric, without the `alpha^2/2` prefactor

      real(dp), allocatable :: buf(:)
      integer :: shls(2)
      integer :: ish, jsh, di, dj, io, jo, i, j, comp, mx, ret

      allocate (matrix(mol%nao, mol%nao, N_COMP))
      matrix = 0.0_dp
      mx = largest_shell(mol)

      !$omp parallel default(none) &
      !$omp    shared(mol, matrix, mx) &
      !$omp    private(ish, jsh, di, dj, io, jo, i, j, comp, shls, buf, ret)
      allocate (buf(mx*mx*N_COMP))
      !$omp do schedule(dynamic)
      do ish = 1, mol%nbas
         di = shell_dim(mol%cartesian, ish - 1, mol%bas)
         io = mol%shell_offset(ish)
         do jsh = 1, mol%nbas
            dj = shell_dim(mol%cartesian, jsh - 1, mol%bas)
            jo = mol%shell_offset(jsh)
            shls = [ish - 1, jsh - 1]
            if (mol%cartesian) then
               ret = libcint_1e_pnucxp_cart(buf, shls, mol%atm, mol%natm, mol%bas, &
                                            mol%nbas, mol%env)
            else
               ret = libcint_1e_pnucxp_sph(buf, shls, mol%atm, mol%natm, mol%bas, &
                                           mol%nbas, mol%env)
            end if
            if (ret == 0) cycle
            do comp = 1, N_COMP
               do j = 1, dj
                  do i = 1, di
                     matrix(io + i, jo + j, comp) = buf(i + di*(j - 1 + dj*(comp - 1)))
                  end do
               end do
            end do
         end do
      end do
      !$omp end do
      deallocate (buf)
      !$omp end parallel
   end subroutine nuclear_term

   subroutine mean_field_term(mol, density, vj, vk)
      !! The two-electron mean field of `(p_i x V p_j | k l)`, libcint's `int2e_p1vxp1`
      !!
      !! `vj(i, j) = sum_kl g(i,j,k,l) D(l,k)` and
      !! `vk(i, l) + vk(k, j) = sum g(i,j,k,l) (D(j,k) + D(l,i))`, which is
      !! the contraction `pyscf.prop.zfs.uhf.make_soc2e` writes. The integral
      !! is antisymmetric in its first pair and symmetric in its second, and
      !! both are used: one quartet in four is computed.
      type(czt_molecule_t), intent(in) :: mol
      real(dp), intent(in) :: density(:, :)   !! (n_ao, n_ao) spin-summed
      real(dp), allocatable, intent(out) :: vj(:, :, :)
         !! (n_ao, n_ao, 3), without the `alpha^2/2` prefactor
      real(dp), allocatable, intent(out) :: vk(:, :, :)
         !! (n_ao, n_ao, 3), the sum of both exchange-like terms

      ! No Schwarz screening: the shells of a generally contracted basis are
      ! few and wide, and on bromobenzene/cc-pVDZ (31 shells) only 3% of the
      ! quartets fall below 1e-11 even by their exact largest element, so a
      ! bound -- which would need int2e_ipvip1ipvip2 -- could not buy more.
      real(dp), allocatable :: buf(:), vj_t(:, :, :), vk_t(:, :, :)
      integer, allocatable :: pair_i(:), pair_j(:)
      real(dp) :: val, dlk, dkl
      integer :: n, mx, ish, jsh, ksh, lsh, di, dj, dk, dl, io, jo, ko, lo
      integer :: i, j, k, l, comp, idx, ret, pair, n_pairs
      integer :: shls(4)
      logical :: mirror_ij, mirror_kl

      n = mol%nao
      allocate (vj(n, n, N_COMP), vk(n, n, N_COMP))
      vj = 0.0_dp
      vk = 0.0_dp
      mx = largest_shell(mol)

      ! One task per bra pair jsh <= ish, so the work divides finer than one
      ! task per shell. Largest shells first, so the heavy atom's pairs do not
      ! land last on one thread.
      n_pairs = mol%nbas*(mol%nbas + 1)/2
      allocate (pair_i(n_pairs), pair_j(n_pairs))
      call bra_pairs_by_cost(mol, pair_i, pair_j)

      !$omp parallel default(none) &
      !$omp    shared(mol, density, vj, vk, mx, n, n_pairs, pair_i, pair_j) &
      !$omp    private(pair, ish, jsh, ksh, lsh, di, dj, dk, dl, io, jo, ko, lo, i, j, k, &
      !$omp            l, comp, idx, val, dlk, dkl, shls, buf, ret, vj_t, vk_t, mirror_ij, &
      !$omp            mirror_kl)
      allocate (buf(N_COMP*mx**4), vj_t(n, n, N_COMP), vk_t(n, n, N_COMP))
      vj_t = 0.0_dp
      vk_t = 0.0_dp
      !$omp do schedule(dynamic)
      do pair = 1, n_pairs
         ish = pair_i(pair)
         jsh = pair_j(pair)
         mirror_ij = ish /= jsh
         di = shell_dim(mol%cartesian, ish - 1, mol%bas)
         io = mol%shell_offset(ish)
         dj = shell_dim(mol%cartesian, jsh - 1, mol%bas)
         jo = mol%shell_offset(jsh)
         do ksh = 1, mol%nbas
            dk = shell_dim(mol%cartesian, ksh - 1, mol%bas)
            ko = mol%shell_offset(ksh)
            do lsh = 1, ksh
               mirror_kl = ksh /= lsh
               dl = shell_dim(mol%cartesian, lsh - 1, mol%bas)
               lo = mol%shell_offset(lsh)
               shls = [ish - 1, jsh - 1, ksh - 1, lsh - 1]
               if (mol%cartesian) then
                  ret = libcint_2e_p1vxp1_cart(buf, shls, mol%atm, mol%natm, &
                                               mol%bas, mol%nbas, mol%env)
               else
                  ret = libcint_2e_p1vxp1_sph(buf, shls, mol%atm, mol%natm, &
                                              mol%bas, mol%nbas, mol%env)
               end if
               if (ret == 0) cycle
               idx = 0
               do comp = 1, N_COMP
                  do l = lo + 1, lo + dl
                     do k = ko + 1, ko + dk
                        dlk = density(l, k)
                        dkl = density(k, l)
                        do j = jo + 1, jo + dj
                           do i = io + 1, io + di
                              idx = idx + 1
                              val = buf(idx)
                              vj_t(i, j, comp) = vj_t(i, j, comp) + val*dlk
                              vk_t(i, l, comp) = vk_t(i, l, comp) + val*density(j, k)
                              vk_t(k, j, comp) = vk_t(k, j, comp) + val*density(l, i)
                              ! (i j | l k) is the same number.
                              if (mirror_kl) then
                                 vj_t(i, j, comp) = vj_t(i, j, comp) + val*dkl
                                 vk_t(i, k, comp) = vk_t(i, k, comp) + val*density(j, l)
                                 vk_t(l, j, comp) = vk_t(l, j, comp) + val*density(k, i)
                              end if
                              ! (j i | k l) and (j i | l k) are minus it.
                              if (mirror_ij) then
                                 vj_t(j, i, comp) = vj_t(j, i, comp) - val*dlk
                                 vk_t(j, l, comp) = vk_t(j, l, comp) - val*density(i, k)
                                 vk_t(k, i, comp) = vk_t(k, i, comp) - val*density(l, j)
                                 if (mirror_kl) then
                                    vj_t(j, i, comp) = vj_t(j, i, comp) - val*dkl
                                    vk_t(j, k, comp) = vk_t(j, k, comp) - val*density(i, l)
                                    vk_t(l, i, comp) = vk_t(l, i, comp) - val*density(k, j)
                                 end if
                              end if
                           end do
                        end do
                     end do
                  end do
               end do
            end do
         end do
      end do
      !$omp end do
      !$omp critical
      vj = vj + vj_t
      vk = vk + vk_t
      !$omp end critical
      deallocate (buf, vj_t, vk_t)
      !$omp end parallel
   end subroutine mean_field_term

   subroutine bra_pairs_by_cost(mol, pair_i, pair_j)
      !! Every shell pair `jsh <= ish`, largest product of shell sizes first
      !!
      !! `schedule(dynamic)` hands tasks out in order, so the most expensive
      !! pairs go first and the cheap ones fill in behind them.
      type(czt_molecule_t), intent(in) :: mol
      integer, intent(out) :: pair_i(:), pair_j(:)   !! (nbas (nbas + 1) / 2)

      integer, allocatable :: cost(:), order(:)
      integer :: ish, jsh, pair, best, k

      allocate (cost(size(pair_i)), order(size(pair_i)))
      pair = 0
      do ish = 1, mol%nbas
         do jsh = 1, ish
            pair = pair + 1
            pair_i(pair) = ish
            pair_j(pair) = jsh
            cost(pair) = shell_dim(mol%cartesian, ish - 1, mol%bas)* &
                         shell_dim(mol%cartesian, jsh - 1, mol%bas)
         end do
      end do
      ! A selection sort: a few hundred pairs, once per run.
      order = [(k, k=1, size(cost))]
      do k = 1, size(cost) - 1
         best = k - 1 + maxloc(cost(order(k:)), dim=1)
         order([k, best]) = order([best, k])
      end do
      pair_i = pair_i(order)
      pair_j = pair_j(order)
   end subroutine bra_pairs_by_cost

   function largest_shell(mol) result(mx)
      !! The most functions any one shell of `mol` has
      type(czt_molecule_t), intent(in) :: mol
      integer :: mx

      integer :: ish

      mx = 1
      do ish = 1, mol%nbas
         mx = max(mx, shell_dim(mol%cartesian, ish - 1, mol%bas))
      end do
   end function largest_shell

end module mqc_czt_spin_orbit
