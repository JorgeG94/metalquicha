!! Indirect nuclear spin-spin couplings
module mqc_czt_spin_coupling
   !! What splits an NMR line into a multiplet. Two nuclear moments are
   !! coupled through the electrons, by four routes that add (Ramsey):
   !!
   !! * **Fermi contact.** A moment polarises the electron spin density at
   !!   its nucleus and the other feels it there. Most of a coupling between
   !!   hydrogens or between a hydrogen and a carbon.
   !! * **Spin dipole.** The same through the electron spins around the
   !!   nucleus, not at it.
   !! * **Paramagnetic spin-orbit.** A moment drives an orbital current and
   !!   the other feels its field. It matters where there are lone pairs or
   !!   multiple bonds: fluorine, and carbon to carbon.
   !! * **Diamagnetic spin-orbit.** Both moments against the unperturbed
   !!   density. Small, and the only one with nothing to solve.
   !!
   !! The contact operator of nucleus `A` acts on the two spins with opposite
   !! signs, so the response to it is a triplet one: the coupled-perturbed
   !! equations are solved against the triplet operator, one right-hand side
   !! per nucleus, and
   !!
   !!     K_AB = 4 alpha^4 sum_ai h^A_ai U^B_ai,
   !!     h^A_ai = (4 pi / 3) phi_a(R_A) phi_i(R_A)
   !!
   !! term for term `pyscf.prop.ssc`'s `make_fc`. The dipolar term is the
   !! same response to five more components, and the orbital one a response
   !! to an imaginary operator, which a shielding's equations solve; each
   !! routine has its own formula. Hartree-Fock or Kohn-Sham, closed shell.
   !! What is returned for each term is the isotropic part of its tensor.
   use pic_types, only: dp
   use pic_blas_interfaces, only: pic_gemm
   use pic_logger, only: logger => global_logger
   use mqc_error, only: error_t, ERROR_VALIDATION
   use mqc_physical_constants, only: PI, FINE_STRUCTURE
   use mqc_calculation_defaults, only: PROPERTY_RESPONSE_TOL, N_COUPLING_TERMS, COUPLING_FC, &
                                       COUPLING_SD, COUPLING_PSO, COUPLING_DSO
   use mqc_czt_integrals, only: czt_molecule_t
   use mqc_czt_ao, only: eval_ao_block
   use mqc_czt_cphf, only: cphf_solve
   use mqc_czt_xc, only: xc_context_t
   use mqc_czt_esp, only: ddrinv_matrices
   use mqc_czt_giao, only: giao_one_electron, GIAO_PRINVXP
   use mqc_czt_nmr, only: solve_field_response, CP_MAX_ITER
   use mqc_czt_direct, only: schwarz_bounds
   use mqc_dft_grid, only: dft_grid_t, build_dft_grid
   use mqc_nmr_isotopes, only: nmr_isotope, reduced_to_hertz, ISOTOPE_LABEL_LEN
   implicit none
   private

   public :: czt_fermi_contact
   public :: czt_spin_spin_coupling
   public :: print_coupling_report

   integer, parameter :: RESPONSE_MAX_ITER = 200
      !! Krylov cycles the triplet response may take
   integer, parameter :: LINE_LEN = 160
      !! Length of a formatted report line
   integer, parameter :: DSO_GRID_LEVEL = 5
      !! Level of the molecular grid the diamagnetic term is integrated on
   integer, parameter :: DSO_BLOCK = 4096
      !! Grid points whose orbital values are held at once
   real(dp), parameter :: SUBSPACE_BYTES = 5.0e8_dp
      !! Memory the orbital term's solver may spend on its subspaces

contains

   subroutine czt_fermi_contact(mol, orbitals, orbital_energies, n_occ, coupling, error, &
                                xc, density)
      !! The Fermi-contact reduced coupling between every pair of nuclei
      type(czt_molecule_t), intent(in) :: mol
      real(dp), intent(in) :: orbitals(:, :)          !! Canonical, (n_ao, n_mo)
      real(dp), intent(in) :: orbital_energies(:)
      integer, intent(in) :: n_occ
      real(dp), allocatable, intent(out) :: coupling(:, :)
         !! (n_atoms, n_atoms), symmetric, zero on the diagonal. The reduced
         !! coupling in atomic units: the second derivative of the energy
         !! with respect to the two nuclear moments, each in units of the
         !! nuclear magneton times its g factor. `reduced_to_hertz` turns an
         !! element into `J` for a pair of isotopes.
      type(error_t), intent(inout) :: error
      type(xc_context_t), intent(inout), optional :: xc
         !! The reference's functional. Absent or inactive is Hartree-Fock.
      real(dp), intent(in), optional :: density(:, :)
         !! The reference density. Required with an active `xc`.

      real(dp), allocatable :: ao(:, :), mo(:, :), rhs(:, :, :), u(:, :, :)
      integer :: natm, n_mo, n_vir, a, i, ia, ib
      logical :: kohn_sham

      if (error%has_error()) return
      natm = mol%natm
      n_mo = size(orbitals, 2)
      n_vir = n_mo - n_occ
      if (n_occ < 1 .or. n_vir < 1) then
         call error%set(ERROR_VALIDATION, "a spin-spin coupling needs both occupied "// &
                        "and virtual orbitals")
         return
      end if
      kohn_sham = .false.
      if (present(xc)) kohn_sham = xc%active

      ! Every orbital at every nucleus.
      call eval_ao_block(mol, mol%coords, ao, error)
      if (error%has_error()) return
      allocate (mo(natm, n_mo))
      call pic_gemm(ao, orbitals, mo)

      allocate (rhs(n_vir, n_occ, natm))
      do ia = 1, natm
         do i = 1, n_occ
            do a = 1, n_vir
               rhs(a, i, ia) = 4.0_dp*PI/3.0_dp*mo(ia, n_occ + a)*mo(ia, i)
            end do
         end do
      end do

      if (kohn_sham) then
         call cphf_solve(mol, orbitals, orbital_energies, n_occ, response=u, error=error, &
                         max_iter=RESPONSE_MAX_ITER, tol=PROPERTY_RESPONSE_TOL, mo_rhs=rhs, &
                         xc=xc, density=density, triplet=.true.)
      else
         call cphf_solve(mol, orbitals, orbital_energies, n_occ, response=u, error=error, &
                         max_iter=RESPONSE_MAX_ITER, tol=PROPERTY_RESPONSE_TOL, mo_rhs=rhs, &
                         triplet=.true.)
      end if
      if (error%has_error()) then
         call error%add_context("spin-spin coupling: the triplet response to a "// &
                                "nucleus's contact field")
         return
      end if

      allocate (coupling(natm, natm))
      coupling = 0.0_dp
      do ib = 1, natm
         do ia = 1, natm
            if (ia == ib) cycle
            coupling(ia, ib) = 4.0_dp*FINE_STRUCTURE**4*sum(rhs(:, :, ia)*u(:, :, ib))
         end do
      end do
      ! Symmetric by the operator's symmetry; the two triangles differ by
      ! the solves' residual and are averaged.
      coupling = 0.5_dp*(coupling + transpose(coupling))
   end subroutine czt_fermi_contact

   subroutine czt_spin_spin_coupling(mol, orbitals, orbital_energies, n_occ, wanted, terms, &
                                     error, xc, density, named, computed)
      !! Ramsey's four terms of the reduced coupling between every pair of nuclei
      !!
      !! Each is the isotropic part, a third of the trace of that term's
      !! tensor. The Fermi-contact and spin-dipole terms mix in the tensor
      !! and not in its trace, so the two are separate numbers here.
      type(czt_molecule_t), intent(in) :: mol
      real(dp), intent(in) :: orbitals(:, :)          !! Canonical, (n_ao, n_mo)
      real(dp), intent(in) :: orbital_energies(:)
      integer, intent(in) :: n_occ
      logical, intent(in) :: wanted(N_COUPLING_TERMS)   !! Indexed by `COUPLING_*`
      real(dp), allocatable, intent(out) :: terms(:, :, :)
         !! (n_atoms, n_atoms, N_COUPLING_TERMS), each term symmetric with a
         !! zero diagonal, in the atomic units of `czt_fermi_contact`. A term
         !! that was not wanted is zero.
      type(error_t), intent(inout) :: error
      type(xc_context_t), intent(inout), optional :: xc
         !! The reference's functional. Absent or inactive is Hartree-Fock.
      real(dp), intent(in), optional :: density(:, :)
         !! The reference density. Required with an active `xc`.
      logical, intent(in), optional :: named
         !! The caller named `wanted` term by term. A term that cannot be
         !! built for this reference is then an error; when absent or false
         !! it is left out and `computed` says so.
      logical, intent(out), optional :: computed(N_COUPLING_TERMS)
         !! The terms `terms` holds: `wanted`, less any left out.

      real(dp), allocatable :: contact(:, :)
      real(dp) :: exchange
      integer :: n_mo
      logical :: kohn_sham, insist
      logical :: ask(N_COUPLING_TERMS)

      if (error%has_error()) return
      n_mo = size(orbitals, 2)
      if (n_occ < 1 .or. n_mo - n_occ < 1) then
         call error%set(ERROR_VALIDATION, "a spin-spin coupling needs both occupied "// &
                        "and virtual orbitals")
         return
      end if
      kohn_sham = .false.
      if (present(xc)) kohn_sham = xc%active
      exchange = 1.0_dp
      if (kohn_sham) exchange = xc%exx_fraction
      ask = wanted
      insist = .false.
      if (present(named)) insist = named
      ! The current a nuclear moment drives is seen by exact exchange alone,
      ! and only the whole of it or a fixed fraction is built.
      if (ask(COUPLING_PSO) .and. kohn_sham) then
         if (xc%range_separated .and. .not. xc%any_mgga) then
            if (insist) then
               call error%set(ERROR_VALIDATION, "the paramagnetic spin-orbit term of a "// &
                              "coupling is built for Hartree-Fock, LDA, GGA and global "// &
                              "hybrids, not for a range-separated functional. "// &
                              "properties.spin_spin_coupling.terms without "// &
                              "'paramagnetic_spin_orbit' gives the other three")
               return
            end if
            ask(COUPLING_PSO) = .false.
         else if (xc%any_mgga) then
            ! The contact and dipolar terms fail on a meta-GGA too, in the
            ! triplet kernel, so naming the other three would send the deck
            ! round again for nothing.
            if (insist) then
               call error%set(ERROR_VALIDATION, "the paramagnetic spin-orbit term of a "// &
                              "coupling is not built for a meta-GGA, and neither is "// &
                              "the triplet response its contact and dipolar terms "// &
                              "need: 'diamagnetic_spin_orbit' is the one term available")
               return
            end if
            ask(COUPLING_PSO) = .false.
         end if
      end if
      if (present(computed)) computed = ask

      allocate (terms(mol%natm, mol%natm, N_COUPLING_TERMS))
      terms = 0.0_dp
      if (ask(COUPLING_SD)) then
         call contact_and_dipolar(mol, orbitals, orbital_energies, n_occ, &
                                  terms(:, :, COUPLING_FC), terms(:, :, COUPLING_SD), error, &
                                  xc, density)
         if (.not. ask(COUPLING_FC)) terms(:, :, COUPLING_FC) = 0.0_dp
      else if (ask(COUPLING_FC)) then
         call czt_fermi_contact(mol, orbitals, orbital_energies, n_occ, contact, error, &
                                xc, density)
         if (.not. error%has_error()) terms(:, :, COUPLING_FC) = contact
      end if
      if (error%has_error()) return
      if (ask(COUPLING_PSO)) then
         call orbital_paramagnetic(mol, orbitals, orbital_energies, n_occ, exchange, &
                                   terms(:, :, COUPLING_PSO), error)
         if (error%has_error()) return
      end if
      if (ask(COUPLING_DSO)) then
         call orbital_diamagnetic(mol, orbitals, n_occ, terms(:, :, COUPLING_DSO), error, &
                                  density)
      end if
   end subroutine czt_spin_spin_coupling

   subroutine contact_and_dipolar(mol, orbitals, orbital_energies, n_occ, contact, dipolar, &
                                  error, xc, density)
      !! The Fermi-contact and spin-dipole terms, from one set of triplet solves
      !!
      !! Both are the electron spin against a nuclear moment, and together
      !! they are one operator per nucleus, a symmetric tensor
      !!
      !!     T_xw = d2(1/r)/dx dw + 4 pi delta_xw delta(r)
      !!
      !! whose trace is the contact term and whose traceless part the dipolar
      !! one. Six triplet responses per nucleus, one per component, and
      !!
      !!     K_AB = (4/3) alpha^4 sum_xw sum_ai h^A_xw,ai U^B_xw,ai,
      !!     h^A_xw = T_xw / 2
      !!
      !! term for term `pyscf.prop.ssc`'s `make_fcsd`. The contact part of
      !! that sum is the same trace taken of `h` and of `U` first.
      type(czt_molecule_t), intent(in) :: mol
      real(dp), intent(in) :: orbitals(:, :)
      real(dp), intent(in) :: orbital_energies(:)
      integer, intent(in) :: n_occ
      real(dp), intent(out) :: contact(:, :), dipolar(:, :)   !! (n_atoms, n_atoms)
      type(error_t), intent(inout) :: error
      type(xc_context_t), intent(inout), optional :: xc
      real(dp), intent(in), optional :: density(:, :)

      integer, parameter :: N_PAIRS = 6
      integer, parameter :: FIRST(N_PAIRS) = [1, 2, 3, 1, 1, 2]
      integer, parameter :: SECOND(N_PAIRS) = [1, 2, 3, 2, 3, 3]
      real(dp), parameter :: WEIGHT(N_PAIRS) = [1.0_dp, 1.0_dp, 1.0_dp, 2.0_dp, 2.0_dp, 2.0_dp]
      ! xx, yy, zz, xy, xz, yz: a symmetric tensor's six components, the
      ! off-diagonal ones standing for two each.
      real(dp), allocatable :: ao(:, :), dd(:, :, :, :, :), op(:, :), half(:, :)
      real(dp), allocatable :: rhs(:, :, :), u(:, :, :), trace_h(:, :, :), trace_u(:, :, :)
      real(dp) :: both
      integer :: natm, n_ao, n_mo, n_vir, ia, ib, c, mu, nu
      logical :: kohn_sham

      natm = mol%natm
      n_ao = size(orbitals, 1)
      n_mo = size(orbitals, 2)
      n_vir = n_mo - n_occ
      kohn_sham = .false.
      if (present(xc)) kohn_sham = xc%active

      call eval_ao_block(mol, mol%coords, ao, error)
      if (error%has_error()) return
      allocate (rhs(n_vir, n_occ, N_PAIRS*natm), op(n_ao, n_ao), half(n_ao, n_occ))
      do ia = 1, natm
         ! One nucleus at a time: nine matrices each, and no need of them all.
         call ddrinv_matrices(mol, mol%coords(:, ia:ia), dd, error)
         if (error%has_error()) return
         do c = 1, N_PAIRS
            op = dd(:, :, FIRST(c), SECOND(c), 1)
            if (FIRST(c) == SECOND(c)) then
               do nu = 1, n_ao
                  do mu = 1, n_ao
                     op(mu, nu) = op(mu, nu) + 4.0_dp*PI*ao(ia, mu)*ao(ia, nu)
                  end do
               end do
            end if
            call pic_gemm(op, orbitals(:, 1:n_occ), half, alpha=0.5_dp, beta=0.0_dp)
            call pic_gemm(orbitals(:, n_occ + 1:), half, rhs(:, :, N_PAIRS*(ia - 1) + c), &
                          transa="T", beta=0.0_dp)
         end do
      end do
      deallocate (dd, op, half)

      if (kohn_sham) then
         call cphf_solve(mol, orbitals, orbital_energies, n_occ, response=u, error=error, &
                         max_iter=RESPONSE_MAX_ITER, tol=PROPERTY_RESPONSE_TOL, mo_rhs=rhs, &
                         xc=xc, density=density, triplet=.true.)
      else
         call cphf_solve(mol, orbitals, orbital_energies, n_occ, response=u, error=error, &
                         max_iter=RESPONSE_MAX_ITER, tol=PROPERTY_RESPONSE_TOL, mo_rhs=rhs, &
                         triplet=.true.)
      end if
      if (error%has_error()) then
         call error%add_context("spin-spin coupling: the triplet response to a "// &
                                "nucleus's contact and dipolar fields")
         return
      end if

      allocate (trace_h(n_vir, n_occ, natm), trace_u(n_vir, n_occ, natm))
      do ia = 1, natm
         c = N_PAIRS*(ia - 1)
         trace_h(:, :, ia) = (rhs(:, :, c + 1) + rhs(:, :, c + 2) + rhs(:, :, c + 3))/3.0_dp
         trace_u(:, :, ia) = (u(:, :, c + 1) + u(:, :, c + 2) + u(:, :, c + 3))/3.0_dp
      end do
      contact = 0.0_dp
      dipolar = 0.0_dp
      do ib = 1, natm
         do ia = 1, natm
            if (ia == ib) cycle
            both = 0.0_dp
            do c = 1, N_PAIRS
               both = both + WEIGHT(c)*sum(rhs(:, :, N_PAIRS*(ia - 1) + c) &
                                           *u(:, :, N_PAIRS*(ib - 1) + c))
            end do
            contact(ia, ib) = 4.0_dp*FINE_STRUCTURE**4*sum(trace_h(:, :, ia)*trace_u(:, :, ib))
            dipolar(ia, ib) = 4.0_dp*FINE_STRUCTURE**4*both/3.0_dp - contact(ia, ib)
         end do
      end do
      contact = 0.5_dp*(contact + transpose(contact))
      dipolar = 0.5_dp*(dipolar + transpose(dipolar))
   end subroutine contact_and_dipolar

   subroutine orbital_paramagnetic(mol, orbitals, orbital_energies, n_occ, exchange, &
                                   coupling, error)
      !! The paramagnetic spin-orbit term
      !!
      !! A nuclear moment acts on the orbital motion through
      !! `(r x p) / r^3`, an imaginary and antisymmetric operator, so what it
      !! induces is a current and no change of density: the response has no
      !! Coulomb term and no kernel of a functional, only exact exchange, the
      !! equations a shielding solves for the field. Three per nucleus, and
      !!
      !!     K_AB = (4/3) alpha^4 sum_x sum_ai h^A_x,ai U^B_x,ai
      !!
      !! term for term `pyscf.prop.ssc`'s `make_pso`.
      type(czt_molecule_t), intent(in) :: mol
      real(dp), intent(in) :: orbitals(:, :)
      real(dp), intent(in) :: orbital_energies(:)
      integer, intent(in) :: n_occ
      real(dp), intent(in) :: exchange   !! Fraction of exact exchange the reference keeps
      real(dp), intent(out) :: coupling(:, :)   !! (n_atoms, n_atoms)
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: bounds(:, :), h_ao(:, :, :), h1(:, :, :), s1(:, :, :)
      real(dp), allocatable :: mo1(:, :, :), h_all(:, :, :), u_all(:, :, :), half(:, :)
      integer :: natm, n_ao, n_mo, n_vir, ia, ib, x, first, last, per_batch, n_here

      natm = mol%natm
      n_ao = size(orbitals, 1)
      n_mo = size(orbitals, 2)
      n_vir = n_mo - n_occ
      call schwarz_bounds(mol, bounds, error)
      if (error%has_error()) return

      allocate (h_all(n_vir, n_occ, 3*natm), u_all(n_vir, n_occ, 3*natm), half(n_ao, n_occ))
      ! As many nuclei at a time as keep the solver's subspace within budget:
      ! it holds two vectors per iteration for each perturbation.
      ! TODO(mqc): the budget is a fixed 500 MB and not the machine's or the
      ! deck's, and every batch is its own call, so the solver's coupling
      ! matrix is transformed again for each: three times for 120 nuclei's
      ! worth of perturbations that one transformation would serve.
      per_batch = max(1, int(SUBSPACE_BYTES/(48.0_dp*real(n_vir, dp)*real(n_occ, dp) &
                                             *real(CP_MAX_ITER, dp))))
      do first = 1, natm, per_batch
         last = min(first + per_batch - 1, natm)
         n_here = last - first + 1
         allocate (h1(n_mo, n_occ, 3*n_here), s1(n_mo, n_occ, 3*n_here))
         s1 = 0.0_dp
         do ia = first, last
            call giao_one_electron(mol, GIAO_PRINVXP, h_ao, error, origin=mol%coords(:, ia))
            if (error%has_error()) return
            do x = 1, 3
               call pic_gemm(h_ao(:, :, x), orbitals(:, 1:n_occ), half, beta=0.0_dp)
               call pic_gemm(orbitals, half, h1(:, :, 3*(ia - first) + x), transa="T", &
                             beta=0.0_dp)
            end do
         end do
         call solve_field_response(mol, orbitals, orbital_energies, n_occ, bounds, h1, s1, &
                                   exchange, mo1, error)
         if (error%has_error()) then
            call error%add_context("spin-spin coupling: the response to a nucleus's "// &
                                   "orbital field")
            return
         end if
         h_all(:, :, 3*first - 2:3*last) = h1(n_occ + 1:, :, :)
         u_all(:, :, 3*first - 2:3*last) = mo1(n_occ + 1:, :, :)
         deallocate (h1, s1, mo1)
      end do

      coupling = 0.0_dp
      do ib = 1, natm
         do ia = 1, natm
            if (ia == ib) cycle
            coupling(ia, ib) = 4.0_dp*FINE_STRUCTURE**4/3.0_dp &
                               *sum(h_all(:, :, 3*ia - 2:3*ia)*u_all(:, :, 3*ib - 2:3*ib))
         end do
      end do
      coupling = 0.5_dp*(coupling + transpose(coupling))
   end subroutine orbital_paramagnetic

   subroutine orbital_diamagnetic(mol, orbitals, n_occ, coupling, error, density)
      !! The diamagnetic spin-orbit term
      !!
      !! First order in the density, with nothing to solve:
      !!
      !!     K_AB = (2/3) alpha^4 integral rho(r) (r_A . r_B) / (r_A^3 r_B^3) dr
      !!
      !! `r_A` being `r` from nucleus `A`, by quadrature on a molecular grid.
      type(czt_molecule_t), intent(in) :: mol
      real(dp), intent(in) :: orbitals(:, :)
      integer, intent(in) :: n_occ
      real(dp), intent(out) :: coupling(:, :)   !! (n_atoms, n_atoms)
      type(error_t), intent(inout) :: error
      real(dp), intent(in), optional :: density(:, :)
         !! The reference density; built from the occupied orbitals when absent.

      ! Two centres with an inverse cube each have no closed form over
      ! Gaussians, and libfint has no three-centre one-electron integral. A
      ! molecular grid's spheres about each nucleus are what the two
      ! singularities need. `pyscf.prop.ssc`'s `make_dso` takes a quadrature
      ! too, of a Laplace transform.
      type(dft_grid_t) :: grid
      real(dp), allocatable :: dens(:, :), ao(:, :), weighted(:, :), field(:, :)
      real(dp) :: r(3)
      real(dp) :: rho, distance
      integer :: natm, n_ao, g0, g1, g, ia, ib

      natm = mol%natm
      n_ao = size(orbitals, 1)
      if (present(density)) then
         dens = density
      else
         allocate (dens(n_ao, n_ao))
         call pic_gemm(orbitals(:, 1:n_occ), orbitals(:, 1:n_occ), dens, transb="T", &
                       alpha=2.0_dp, beta=0.0_dp)
      end if
      call build_dft_grid(mol%coords, mol%atomic_numbers, grid, error, level=DSO_GRID_LEVEL)
      if (error%has_error()) return

      coupling = 0.0_dp
      allocate (field(3, natm))
      do g0 = 1, grid%n_points, DSO_BLOCK
         g1 = min(g0 + DSO_BLOCK - 1, grid%n_points)
         call eval_ao_block(mol, grid%coords(:, g0:g1), ao, error)
         if (error%has_error()) return
         if (allocated(weighted)) deallocate (weighted)
         allocate (weighted(size(ao, 1), n_ao))
         call pic_gemm(ao, dens, weighted, beta=0.0_dp)
         do g = g0, g1
            rho = sum(weighted(g - g0 + 1, :)*ao(g - g0 + 1, :))
            do ia = 1, natm
               r = grid%coords(:, g) - mol%coords(:, ia)
               distance = sqrt(sum(r*r))
               field(:, ia) = r/distance**3
            end do
            do ib = 1, natm
               do ia = 1, natm
                  coupling(ia, ib) = coupling(ia, ib) + grid%weights(g)*rho &
                                     *sum(field(:, ia)*field(:, ib))
               end do
            end do
         end do
      end do
      coupling = 2.0_dp*FINE_STRUCTURE**4/3.0_dp*coupling
      do ia = 1, natm
         coupling(ia, ia) = 0.0_dp
      end do
      call grid%destroy()
   end subroutine orbital_diamagnetic

   subroutine print_coupling_report(coupling, element_numbers, symbols, terms, computed)
      !! The couplings in Hz, one line per pair, for the observed isotopes
      !!
      !! With `terms` each line also has the terms that were computed, in the
      !! order of `COUPLING_*`, and `coupling` is their sum.
      real(dp), intent(in) :: coupling(:, :)        !! Reduced, atomic units
      integer, intent(in) :: element_numbers(:)
      character(len=*), intent(in) :: symbols(:)
      real(dp), intent(in), optional :: terms(:, :, :)
         !! (n_atoms, n_atoms, N_COUPLING_TERMS), reduced, atomic units
      logical, intent(in), optional :: computed(N_COUPLING_TERMS)
         !! Which of `terms` to print. Given with `terms` or not at all.

      character(len=4), parameter :: SHORT(N_COUPLING_TERMS) = ["FC  ", "SD  ", "PSO ", "DSO "]
      character(len=LINE_LEN) :: line
      character(len=ISOTOPE_LABEL_LEN) :: iso_a, iso_b
      real(dp) :: g_a, g_b
      integer :: ia, ib, term, column
      logical :: by_term

      by_term = present(terms) .and. present(computed)
      call logger%info("")
      if (by_term) then
         call logger%info("  Spin-spin couplings (Hz)")
         line = ""
         column = 46
         do term = 1, N_COUPLING_TERMS
            if (.not. computed(term)) cycle
            line(column + 8:column + 11) = SHORT(term)
            column = column + 12
         end do
         line(column + 7:column + 11) = "total"
         call logger%info(trim(line))
         call logger%info("  "//repeat("-", column + 9))
      else
         call logger%info("  Spin-spin couplings, Fermi-contact term (Hz)")
         call logger%info("  ----------------------------------------------------")
      end if
      do ia = 1, size(coupling, 1)
         call nmr_isotope(element_numbers(ia), iso_a, g_a)
         do ib = ia + 1, size(coupling, 1)
            call nmr_isotope(element_numbers(ib), iso_b, g_b)
            if (len_trim(iso_a) == 0 .or. len_trim(iso_b) == 0) cycle
            write (line, "(4x,a,1x,i0,t16,a,1x,i0,t30,a,a,a)") &
               trim(symbols(ia)), ia, trim(symbols(ib)), ib, trim(iso_a), "-", trim(iso_b)
            column = 46
            if (by_term) then
               do term = 1, N_COUPLING_TERMS
                  if (.not. computed(term)) cycle
                  write (line(column:column + 11), "(f12.4)") &
                     reduced_to_hertz(terms(ia, ib, term), g_a, g_b)
                  column = column + 12
               end do
            end if
            write (line(column:column + 11), "(f12.4)") reduced_to_hertz(coupling(ia, ib), g_a, g_b)
            call logger%info(trim(line))
         end do
      end do
      call logger%info("")
   end subroutine print_coupling_report

end module mqc_czt_spin_coupling
