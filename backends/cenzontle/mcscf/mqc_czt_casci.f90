!! CASCI: the CI problem for a chosen active space, in a molecule's orbitals
module mqc_czt_casci
   !! Everything between a converged set of molecular orbitals and a CI energy.
   !! The CI machinery itself -- `mqc_determinants`, `mqc_ci`, `mqc_davidson` --
   !! knows nothing about molecules and takes a one- and two-electron integral
   !! set over some orbitals. This is what produces that set.
   !!
   !! The orbitals are partitioned into three groups. **Inactive** orbitals are
   !! doubly occupied in every determinant and contribute a fixed energy and a
   !! mean field the active electrons move in. **Active** orbitals are the ones
   !! the CI distributes electrons over. **Virtual** orbitals are empty in every
   !! determinant and contribute nothing, so the basis past the active space
   !! reaches this calculation only through the orbitals themselves.
   !!
   !! So the active-space Hamiltonian is
   !!
   !!     h_tu^eff = h_tu + sum_i [2 (tu|ii) - (ti|iu)]
   !!
   !! -- the bare one-electron integral plus the inactive mean field, which is
   !! the closed-shell Fock matrix built from the inactive density and projected
   !! onto the active orbitals. So no separate Coulomb-exchange assembly appears
   !! below: `build_fock_direct` computes `H + J - K/2`, and fed an inactive
   !! density it is the inactive Fock.
   !!
   !! The constant is the energy of the inactive electrons in their own field
   !! plus nuclear repulsion, and it is not a detail -- it is most of the total
   !! energy. Only the difference from it is variational here.
   use pic_types, only: dp, int64
   use pic_blas_interfaces, only: pic_gemm
   use pic_io, only: to_char
   use pic_logger, only: logger => global_logger
   use mqc_error, only: error_t, ERROR_VALIDATION
   use mqc_czt_integrals, only: czt_molecule_t
   use mqc_czt_direct, only: schwarz_bounds, build_fock_direct, direct_stats_t
   use mqc_czt_mp2, only: transform_block
   use mqc_determinants, only: link_table_t, build_link_table, n_strings
   use mqc_ci, only: absorb_one_electron, ci_diagonal
   use mqc_rdm, only: active_space_rdms, spin_square_of_density
   use mqc_ormas_space, only: ormas_space_t, build_ormas_space, ormas_strings
   use mqc_ormas_ci, only: ormas_solve, ormas_density_matrices, ormas_diagonal, &
                           penalise_spin
   use mqc_ormas_product, only: average_exchange
   use mqc_ormas_memory, only: ormas_memory_t, plan_ormas_memory, plan_in_force, WATCHED
   use mqc_memory, only: memory_budget
   use mqc_davidson, only: davidson_lowest, davidson_lowest_of_spin, davidson_result_t, &
                           starting_vectors, flat_starting_vectors, tall_store, &
                           SPIN_PENALTY
   use mqc_timing, only: timing_report_t
   implicit none
   private

   public :: active_space_integrals
   public :: fock_from_packed
   public :: run_czt_casci
   public :: run_czt_ormas_ci
   public :: casci_result_t
   public :: SPIN_TOL
   public :: report_spin_square

   real(dp), parameter :: SPIN_TOL = 1.0e-4_dp
      !! On `<S^2>`, for a root to be the spin asked for
   ! Two spins are two apart at least, and what a converged residual leaves
   ! of another spin goes as its square over the gap's.

   integer, parameter :: MAX_CI_ITERATIONS = 400
      !! Of a Davidson over a complete space, plain or penalised. Past
      !! dissociation a root can sit on one state for a hundred of them before
      !! it finds the next. A restricted space has `ormas_solve`'s own limit.

   type :: casci_result_t
      !! What a CASCI leaves behind
      real(dp) :: energy = 0.0_dp          !! Total, including the inactive constant
      real(dp) :: core_energy = 0.0_dp     !! Inactive electrons plus nuclear repulsion
      real(dp) :: active_energy = 0.0_dp   !! The CI eigenvalue alone
      real(dp), allocatable :: energies(:)     !! (n_roots) totals, ascending
      real(dp), allocatable :: ci_vector(:, :)
         !! (n_alpha_strings, n_beta_strings), the ground root. Left unallocated
         !! by a restricted space, whose determinants are not a rectangle --
         !! `ci_flat` carries it there instead.
      real(dp), allocatable :: ci_flat(:)
         !! (n_determinants), the ground root of a restricted space
      type(ormas_space_t) :: ormas
         !! The partition `ci_flat` is addressed by -- a flat list of
         !! coefficients means nothing without it. Populated only by a restricted
         !! solve; `ormas%n_determinants` is zero otherwise, which is how a
         !! caller tells.
      real(dp), allocatable :: vectors(:, :, :)   !! All roots
      real(dp), allocatable :: dm1(:, :)
         !! (n_active, n_active) one-particle density of the ground root, in the
         !! active orbital basis. Built here because rebuilding it outside means
         !! rebuilding the excitation tables this routine has already thrown
         !! away.
      real(dp), allocatable :: dm2(:, :, :, :)
         !! Active two-particle density, spin-traced, in the convention of
         !! `mqc_rdm`. Kept for the same reason as `dm1`, and because it cannot
         !! be rebuilt from `dm1`: the single-determinant
         !! `Gamma = gamma gamma - (1/2) gamma gamma` is exactly what correlation
         !! makes false.
      real(dp) :: spin_square = 0.0_dp
         !! `<S^2>` of the ground root, from `dm2`
      logical :: spin_penalised = .false.
         !! The ground root needed a penalty on `S^2` to have the spin asked
         !! for, so a re-solve at nearby orbitals should ask for it from the
         !! start (`run_czt_casci`'s `spin_penalty`)
      integer(int64) :: n_determinants = 0_int64
      integer :: iterations = 0
      integer :: sigma_products = 0
      logical :: converged = .false.
   end type casci_result_t

contains

   subroutine active_space_integrals(mol, orbitals, n_inactive, n_active, &
                                     h_eff, eri_act, core_energy, error, eri_packed)
      !! The Hamiltonian the active electrons see
      !!
      !! Returns the effective one-electron integrals over active orbitals, the
      !! two-electron integrals over active orbitals, and the constant.
      !!
      !! Costs one packed AO integral build, `n_ao^4 / 4`, which is the memory
      !! ceiling on this routine rather than anything about the active space.
      type(czt_molecule_t), intent(in) :: mol
      real(dp), intent(in) :: orbitals(:, :)      !! (n_ao, n_mo), the SCF's
      integer, intent(in) :: n_inactive           !! Doubly occupied, frozen
      integer, intent(in) :: n_active
      real(dp), allocatable, intent(out) :: h_eff(:, :)        !! (n_active, n_active)
      real(dp), allocatable, intent(out) :: eri_act(:, :, :, :)
      real(dp), intent(out) :: core_energy
      type(error_t), intent(inout) :: error
      real(dp), intent(in), optional :: eri_packed(:, :)
         !! `mol%eris_packed`, when the caller already holds it; the inactive
         !! Fock matrix is then built from it rather than directly

      real(dp), allocatable :: h_ao(:, :), density(:, :), fock(:, :), bounds(:, :)
      real(dp), allocatable :: own(:, :), work(:, :)
      real(dp), allocatable :: c_inactive(:, :), c_active(:, :)
      type(direct_stats_t) :: stats
      integer :: n_ao, n_mo, p, q

      if (error%has_error()) return
      n_ao = size(orbitals, 1)
      n_mo = size(orbitals, 2)
      core_energy = 0.0_dp

      if (n_inactive < 0 .or. n_active < 0) then
         call error%set(ERROR_VALIDATION, "an active space cannot have "// &
                        to_char(n_inactive)//" inactive and "//to_char(n_active)// &
                        " active orbitals.")
         return
      end if
      if (n_inactive + n_active > n_mo) then
         call error%set(ERROR_VALIDATION, to_char(n_inactive)//" inactive plus "// &
                        to_char(n_active)//" active orbitals is more than the "// &
                        to_char(n_mo)//" the basis provides.")
         return
      end if

      allocate (c_active(n_ao, n_active))
      c_active = orbitals(:, n_inactive + 1:n_inactive + n_active)

      call mol%core_hamiltonian(h_ao)

      ! The inactive mean field. With no inactive orbitals the density is zero,
      ! the Fock build returns the bare core Hamiltonian, and the constant is
      ! nuclear repulsion alone -- which is the full-CI case and needs no
      ! special path.
      allocate (density(n_ao, n_ao), fock(n_ao, n_ao))
      density = 0.0_dp
      if (n_inactive > 0) then
         allocate (c_inactive(n_ao, n_inactive))
         c_inactive = orbitals(:, 1:n_inactive)
         call pic_gemm(c_inactive, c_inactive, density, transb="T", &
                       alpha=2.0_dp, beta=0.0_dp)
         deallocate (c_inactive)
      end if

      if (present(eri_packed)) then
         call fock_from_packed(eri_packed, h_ao, density, fock)
      else
         call schwarz_bounds(mol, bounds, error)
         if (error%has_error()) return
         call build_fock_direct(mol, h_ao, density, bounds, fock, stats, error)
         if (error%has_error()) return
      end if

      ! E_core = E_nuc + (1/2) sum_pq D_pq (h_pq + F_pq). The half is because
      ! the two-electron part of F double counts the interaction it describes.
      core_energy = mol%nuclear_repulsion()
      do q = 1, n_ao
         do p = 1, n_ao
            core_energy = core_energy + 0.5_dp*density(p, q)*(h_ao(p, q) + fock(p, q))
         end do
      end do

      allocate (h_eff(n_active, n_active), work(n_ao, n_active))
      call pic_gemm(fock, c_active, work)
      call pic_gemm(c_active, work, h_eff, transa="T")
      deallocate (work)

      if (present(eri_packed)) then
         call transform_block(eri_packed, c_active, c_active, c_active, c_active, eri_act)
      else
         call mol%eris_packed(own)
         call transform_block(own, c_active, c_active, c_active, c_active, eri_act)
      end if
   end subroutine active_space_integrals

   subroutine fock_from_packed(eri, h_ao, density, fock)
      !! `h + J(D) - K(D)/2` from the packed AO integrals held in memory,
      !! the same matrix `build_fock_direct` returns for a closed-shell `D`
      !!
      !! J is one product with the packed matrix. K walks the ket pairs: each
      !! column `(r s)`, unpacked to `(p q|r s)` over `p q`, adds `M D(:, s)`
      !! to column `r` of K and, off the diagonal, `M D(:, r)` to column `s`.
      real(dp), intent(in) :: eri(:, :)          !! (n_pair, n_pair), `pair_index` order
      real(dp), intent(in) :: h_ao(:, :)         !! (n_ao, n_ao)
      real(dp), intent(in) :: density(:, :)      !! (n_ao, n_ao), symmetric
      real(dp), allocatable, intent(out) :: fock(:, :)   !! (n_ao, n_ao)

      real(dp), allocatable :: d_packed(:), j_packed(:), exchange(:, :), m(:, :)
      integer :: n_ao, n_pair, p, q, r, s, k, rs

      n_ao = size(h_ao, 1)
      n_pair = n_ao*(n_ao + 1)/2
      allocate (d_packed(n_pair), j_packed(n_pair))
      k = 0
      do p = 1, n_ao
         do q = 1, p
            k = k + 1
            d_packed(k) = merge(1.0_dp, 2.0_dp, p == q)*density(p, q)
         end do
      end do
      j_packed = matmul(d_packed, eri)

      allocate (exchange(n_ao, n_ao))
      exchange = 0.0_dp
      !$omp parallel default(none) shared(eri, density, n_ao) private(m, rs, r, s, p, q, k) &
      !$omp    reduction(+:exchange)
      allocate (m(n_ao, n_ao))
      !$omp do schedule(dynamic)
      do r = 1, n_ao
         do s = 1, r
            rs = r*(r - 1)/2 + s
            k = 0
            do p = 1, n_ao
               do q = 1, p
                  k = k + 1
                  m(p, q) = eri(k, rs)
                  m(q, p) = eri(k, rs)
               end do
            end do
            exchange(:, r) = exchange(:, r) + matmul(m, density(:, s))
            if (r /= s) exchange(:, s) = exchange(:, s) + matmul(m, density(:, r))
         end do
      end do
      !$omp end do
      deallocate (m)
      !$omp end parallel

      fock = h_ao - 0.5_dp*exchange
      k = 0
      do p = 1, n_ao
         do q = 1, p
            k = k + 1
            fock(p, q) = fock(p, q) + j_packed(k)
            if (p /= q) fock(q, p) = fock(q, p) + j_packed(k)
         end do
      end do
   end subroutine fock_from_packed

   subroutine run_czt_casci(mol, orbitals, n_inactive, n_active, &
                            n_alpha, n_beta, result, error, n_roots, verbose, &
                            tolerance, guess, symmetrize_singlet, eri_packed, &
                            lowest_of_spin, spin_penalty)
      !! A complete-active-space CI on converged orbitals
      !!
      !! **One root is the lowest of spin `S = |n_alpha - n_beta|/2`**, or an
      !! error. The component `M_S = S` also holds every higher spin, and one
      !! of those can lie below: a nitrogen atom's doublet has the quartet
      !! under it. The first solve does not look at the spin beyond what
      !! `symmetrize_singlet` says; its `<S^2>` is then read off `dm2`, and a
      !! root of another spin is solved for again with a penalty on `S^2`:
      !! about twice a plain solve's products where `guess` is given and up to
      !! ten times without, when guard roots are followed as well.
      !! Several roots (`n_roots`) are the lowest whatever their spin, and
      !! nothing here checks it.
      !!
      !! **A solve that ran out of iterations is not an error here**: it comes
      !! back with `converged` false and its spin unchecked, for the caller to
      !! refuse or, in the middle of an orbital optimisation, to go on from.
      ! Not penalised from the start: every CI would pay for it, and most have
      ! the right spin without.
      type(czt_molecule_t), intent(in) :: mol
      real(dp), intent(in) :: orbitals(:, :)
      integer, intent(in) :: n_inactive, n_active
      integer, intent(in) :: n_alpha, n_beta      !! Active electrons, per spin
      type(casci_result_t), intent(out) :: result
      type(error_t), intent(inout) :: error
      integer, intent(in), optional :: n_roots
      logical, intent(in), optional :: verbose
      real(dp), intent(in), optional :: tolerance
      real(dp), intent(in), optional :: guess(:, :, :)
         !! Absent, one root starts from the determinant of lowest energy and
         !! a little of every other, so that a state of another spatial
         !! symmetry is not out of its reach
      logical, intent(in), optional :: symmetrize_singlet
         !! Restrict every root to even spin by alpha/beta symmetrisation of
         !! the Davidson (`davidson_lowest`): singlets, and quintets where
         !! there are any, and no triplet. On by default for one root with
         !! `n_alpha == n_beta`, which is what a multiplicity of one asks for;
         !! off by default for several roots, which are then every state of
         !! the space, and for unequal counts, where it is refused.
      real(dp), intent(in), optional :: eri_packed(:, :)
         !! `mol%eris_packed`, when the caller already holds it
      logical, intent(in), optional :: lowest_of_spin
         !! One root, and the lowest state of spin `(n_alpha - n_beta)/2` in
         !! the whole space rather than the lowest root the starting
         !! determinant's symmetry reaches (`davidson_lowest_of_spin`).
         !! `n_roots`, `guess` and `symmetrize_singlet` are not used then.
      logical, intent(in), optional :: spin_penalty
         !! One root: penalise other spins from the start instead of looking
         !! first, for a caller that has seen `spin_penalised` come back set

      real(dp), allocatable :: h_eff(:, :), eri_act(:, :, :, :)
      real(dp), allocatable :: folded(:, :), diagonal(:, :)
      type(link_table_t) :: alpha, beta
      type(davidson_result_t) :: davidson
      type(timing_report_t) :: clk
      character(len=160) :: line
      real(dp), allocatable :: start(:, :, :)
      real(dp) :: spin_wanted
      integer :: roots, i, products, solve_iterations
      logical :: loud, whole_space, even_spin, penalised

      if (error%has_error()) return
      whole_space = .false.
      if (present(lowest_of_spin)) whole_space = lowest_of_spin
      ! Decided here and not left to what the starting determinant happens to
      ! be. An open-shell determinant has no parity under exchanging the two
      ! spins' strings; a solve begun on one settles on a triplet or a singlet
      ! by rounding, and a CASSCF seeded with it follows.
      even_spin = n_alpha == n_beta
      if (present(n_roots)) even_spin = even_spin .and. n_roots == 1
      if (present(symmetrize_singlet)) even_spin = symmetrize_singlet
      roots = 1
      if (present(n_roots) .and. .not. whole_space) roots = n_roots
      penalised = whole_space
      if (present(spin_penalty)) penalised = penalised .or. (spin_penalty .and. roots == 1)
      spin_wanted = 0.5_dp*real(abs(n_alpha - n_beta), dp)
      spin_wanted = spin_wanted*(spin_wanted + 1.0_dp)
      loud = .false.
      if (present(verbose)) loud = verbose

      if (n_alpha < 0 .or. n_beta < 0 .or. n_alpha > n_active .or. n_beta > n_active) then
         call error%set(ERROR_VALIDATION, "an active space of "//to_char(n_active)// &
                        " orbitals cannot hold "//to_char(n_alpha)//" alpha and "// &
                        to_char(n_beta)//" beta electrons.")
         return
      end if

      ! Timed from here: everything between the reference energy and the first
      ! CI iteration is silent and some of it is slow.
      call clk%start()

      call active_space_integrals(mol, orbitals, n_inactive, n_active, h_eff, &
                                  eri_act, result%core_energy, error, eri_packed)
      if (error%has_error()) return
      call clk%lap("active space integrals")

      call build_link_table(n_active, n_alpha, alpha, error)
      call build_link_table(n_active, n_beta, beta, error)
      if (error%has_error()) return
      call clk%lap("excitation tables")
      result%n_determinants = int(alpha%n_strings, int64)*beta%n_strings
      ! `cas_operator_t` and the density matrices number them so.
      if (result%n_determinants > int(huge(1), int64)) then
         call error%set(ERROR_VALIDATION, "CAS("//to_char(n_alpha + n_beta)//","// &
                        to_char(n_active)//") has "//to_char(result%n_determinants)// &
                        " determinants, past the "//to_char(huge(1))//" a complete "// &
                        "active space may have here. An occupation-restricted one "// &
                        "(keywords.mcscf.ormas) may have more.")
         return
      end if

      if (n_alpha + n_beta == 0) then
         ! No active electrons: the CI is one determinant with no electrons in
         ! it and the energy is the constant. Worth handling rather than
         ! dividing by zero in the folding.
         result%active_energy = 0.0_dp
         result%energy = result%core_energy
         result%converged = .true.
         allocate (result%energies(1))
         result%energies(1) = result%energy
         call alpha%destroy()
         call beta%destroy()
         return
      end if

      call absorb_one_electron(h_eff, eri_act, n_alpha + n_beta, folded, error)
      call ci_diagonal(h_eff, eri_act, alpha, beta, diagonal, error)
      if (error%has_error()) return
      call clk%lap("CI diagonal")

      ! Announced before the solve rather than after it: a full valence CI is
      ! silent for as long as it takes, and a caller staring at the last line of
      ! the SCF has no way to tell what is being attempted.
      if (loud) then
         call logger%large_info("")
         call logger%large_info("  complete active space CI")
         write (line, "(a,i0,a,i0,a)") "    active space                CAS(", &
            n_alpha + n_beta, ",", n_active, ")"
         call logger%large_info(trim(line))
         write (line, "(a,i0)") "    inactive orbitals           ", n_inactive
         call logger%large_info(trim(line))
         write (line, "(a,i0)") "    determinants                ", result%n_determinants
         call logger%large_info(trim(line))
      end if

      if (whole_space) then
         call davidson_lowest_of_spin(folded, diagonal, alpha, beta, davidson, error, &
                                      tolerance=tolerance, verbose=loud, &
                                      energy_offset=result%core_energy)
      else if (penalised) then
         call davidson_lowest_of_spin(folded, diagonal, alpha, beta, davidson, error, &
                                      tolerance=tolerance, verbose=loud, &
                                      energy_offset=result%core_energy, guess=guess)
      else if (roots == 1 .and. .not. present(guess)) then
         call starting_vectors(diagonal, 1, even_spin, start)
         call davidson_lowest(folded, diagonal, alpha, beta, 1, davidson, error, &
                              tolerance=tolerance, guess=start, verbose=loud, &
                              max_iterations=MAX_CI_ITERATIONS, &
                              energy_offset=result%core_energy, &
                              symmetrize_singlet=even_spin)
      else
         call davidson_lowest(folded, diagonal, alpha, beta, roots, davidson, error, &
                              tolerance=tolerance, guess=guess, verbose=loud, &
                              max_iterations=MAX_CI_ITERATIONS, &
                              energy_offset=result%core_energy, &
                              symmetrize_singlet=even_spin)
      end if
      if (error%has_error()) return
      call clk%lap("Davidson")
      products = davidson%sigma_products
      solve_iterations = davidson%iterations

      if (roots == 1) then
         call active_space_rdms(davidson%vectors(:, :, 1), alpha, beta, result%dm1, &
                                result%dm2, error)
         if (error%has_error()) return
         result%spin_square = spin_square_of_density(result%dm2, n_alpha + n_beta)
         call clk%lap("density matrices")

         if (.not. penalised .and. abs(result%spin_square - spin_wanted) > SPIN_TOL) then
            if (loud) call report_wrong_spin(result%spin_square, spin_wanted)
            penalised = .true.
            call davidson_lowest_of_spin(folded, diagonal, alpha, beta, davidson, error, &
                                         tolerance=tolerance, verbose=loud, &
                                         energy_offset=result%core_energy, guess=guess)
            if (error%has_error()) return
            products = products + davidson%sigma_products
            solve_iterations = solve_iterations + davidson%iterations
            call clk%lap("Davidson, spin penalised")
            call active_space_rdms(davidson%vectors(:, :, 1), alpha, beta, result%dm1, &
                                   result%dm2, error)
            if (error%has_error()) return
            result%spin_square = spin_square_of_density(result%dm2, n_alpha + n_beta)
            call clk%lap("density matrices")
         end if

         if (.not. whole_space .and. davidson%converged) then
            call check_spin(result%spin_square, spin_wanted, "the active-space CI", error)
            if (error%has_error()) return
         end if
      end if

      result%spin_penalised = penalised
      result%converged = davidson%converged
      result%iterations = solve_iterations
      result%sigma_products = products
      result%active_energy = davidson%values(1)
      result%energy = result%core_energy + davidson%values(1)
      allocate (result%energies(roots))
      do i = 1, roots
         result%energies(i) = result%core_energy + davidson%values(i)
      end do
      call move_alloc(davidson%vectors, result%vectors)
      allocate (result%ci_vector(alpha%n_strings, beta%n_strings))
      result%ci_vector = result%vectors(:, :, 1)
      if (roots > 1) then
         call active_space_rdms(result%ci_vector, alpha, beta, result%dm1, result%dm2, error)
         if (error%has_error()) return
         result%spin_square = spin_square_of_density(result%dm2, n_alpha + n_beta)
         call clk%lap("density matrices")
      end if
      call clk%finish()

      if (loud) then
         write (line, "(a,i0,a,i0,a)") "    iterations                  ", &
            result%iterations, " (", result%sigma_products, " sigma products)"
         call logger%large_info(trim(line))
         write (line, "(a,f22.10)") "    inactive plus nuclear       ", result%core_energy
         call logger%large_info(trim(line))
         write (line, "(a,f22.10)") "    active                      ", &
            result%active_energy
         call logger%large_info(trim(line))
         write (line, "(a,f22.10)") "    total                       ", result%energy
         call logger%info(trim(line))
         call report_spin_square(result%spin_square)
         if (.not. result%converged) then
            call logger%warning("    the CI did not converge to the requested residual")
         end if
      end if
      call clk%report("CASCI", loud)

      call alpha%destroy()
      call beta%destroy()
      deallocate (h_eff, eri_act, folded, diagonal)
   end subroutine run_czt_casci

   subroutine check_spin(spin_square, wanted, what, error)
      !! Refuse a CI root that is not a state of the spin asked for
      real(dp), intent(in) :: spin_square   !! `<S^2>` of the root
      real(dp), intent(in) :: wanted        !! `S(S+1)`
      character(len=*), intent(in) :: what  !! The solve, to open the message with
      type(error_t), intent(inout) :: error

      character(len=12) :: found, asked

      if (error%has_error()) return
      if (abs(spin_square - wanted) <= SPIN_TOL) return
      write (found, "(f10.4)") spin_square
      write (asked, "(f10.4)") wanted
      call error%set(ERROR_VALIDATION, what//" found a state with <S^2> = "// &
                     trim(adjustl(found))//" where molecular_multiplicity asks for "// &
                     trim(adjustl(asked))//". Its energy is another spin state's and is "// &
                     "not reported.")
   end subroutine check_spin

   subroutine report_spin_square(spin_square)
      !! The `<S^2>` line of a CI, a CASCI's and a CASSCF's alike
      real(dp), intent(in) :: spin_square

      character(len=80) :: line

      ! `abs`, so that rounding below zero does not print as -0.00000000.
      write (line, "(a,f22.8)") "    <S^2> of the CI state       ", abs(spin_square)
      call logger%info(trim(line))
   end subroutine report_spin_square

   subroutine report_wrong_spin(spin_square, wanted)
      !! Say that the first solve found another spin and a second one follows
      real(dp), intent(in) :: spin_square, wanted   !! `<S^2>` found and asked for

      character(len=160) :: line

      write (line, "(a,f8.4,a,f8.4)") "    the lowest root has <S^2> = ", spin_square, &
         "; solving again with a penalty on spin, for ", wanted
      call logger%info(trim(line))
   end subroutine report_wrong_spin

   subroutine ormas_starting_vectors(space, h_eff, eri_act, n_start, guess, error)
      !! `starting_vectors` over a restricted space
      !!
      !! With as many alpha as beta electrons every vector is even, to the bit,
      !! under the exchange of the two spins' strings, as a singlet is. The
      !! solve keeps it so, which leaves the triplets out.
      type(ormas_space_t), intent(in) :: space
      real(dp), intent(in) :: h_eff(:, :), eri_act(:, :, :, :)
      integer, intent(in) :: n_start            !! No more than the determinants
      real(dp), allocatable, intent(out) :: guess(:, :)   !! (n_determinants, n_start)
      type(error_t), intent(inout) :: error

      integer(int64), allocatable :: alpha(:), beta(:)
      real(dp), allocatable :: diagonal(:)
      integer :: k

      if (error%has_error()) return
      call ormas_strings(space, alpha, beta, error)
      call ormas_diagonal(space, alpha, beta, h_eff, eri_act, diagonal, error)
      if (error%has_error()) return
      allocate (guess(space%n_determinants, n_start))
      call flat_starting_vectors(space%n_determinants, diagonal, n_start, guess)
      if (space%n_alpha /= space%n_beta) return
      do k = 1, n_start
         call average_exchange(space, guess(:, k))
      end do
   end subroutine ormas_starting_vectors

   subroutine ormas_solve_of_spin(space, h_eff, eri_act, spin_wanted, energies, vectors, &
                                  error, tolerance, guess, verbose, energy_offset, products, &
                                  max_subspace)
      !! The lowest state of one spin in a restricted space
      !!
      !! `penalise_spin` puts a multiple of `S^2` in the integrals and
      !! `ormas_solve` is unchanged. Without a guess, a loose solve for several
      !! roots finds the state and a tight one finishes it.
      type(ormas_space_t), intent(in) :: space
      real(dp), intent(in) :: h_eff(:, :), eri_act(:, :, :, :)
      real(dp), intent(in) :: spin_wanted       !! `S(S+1)`
      real(dp), allocatable, intent(out) :: energies(:)     !! (1), penalty taken off
      real(dp), allocatable, intent(out) :: vectors(:, :)   !! (n_determinants, 1)
      type(error_t), intent(inout) :: error
      real(dp), intent(in), optional :: tolerance
      real(dp), intent(in), optional :: guess(:, :)
         !! (n_determinants, 1), a vector already near the state wanted
      logical, intent(in) :: verbose
      real(dp), intent(in) :: energy_offset     !! Added to what is printed
      integer, intent(inout) :: products        !! As `ormas_solve`
      integer, intent(in), optional :: max_subspace   !! Of the tight solve

      integer, parameter :: FOLLOWED = 8
         !! Roots of the loose solve
      integer, parameter :: LOOSE_VECTORS = 84
         !! Vectors it holds: the subspace of 24 and its images, the Ritz
         !! vectors and theirs, the starting ones and a few of work
      real(dp), parameter :: LOOSE = 1.0e-3_dp
         !! Its residual norm
      real(dp), parameter :: LOOSE_SHARE = 0.95_dp
         !! Of the memory there is, for them
      integer, parameter :: LOOSE_ITERATIONS = 200
         !! And how long it may look, since it need not settle
      real(dp), allocatable :: penalised(:, :, :, :), start(:, :), found(:, :)
      type(error_t) :: unsettled
      real(dp) :: lift
      integer :: n_electrons, few

      if (error%has_error()) return
      penalised = eri_act
      call penalise_spin(penalised)
      n_electrons = space%n_alpha + space%n_beta
      lift = SPIN_PENALTY*(spin_wanted + 0.25_dp*real(n_electrons*(n_electrons - 4), dp))

      if (.not. present(guess)) then
         if (real(LOOSE_VECTORS, dp)*8.0_dp*real(space%n_determinants, dp) > &
             memory_budget(huge(1.0_dp), LOOSE_SHARE)) then
            call error%set(ERROR_VALIDATION, "the lowest state of the occupation-"// &
                           "restricted space has another spin than the one asked for, "// &
                           "and the search for that one follows "//to_char(FOLLOWED)// &
                           " roots at once: "//to_char(LOOSE_VECTORS)//" vectors of "// &
                           to_char(space%n_determinants)//" determinants, more than "// &
                           "the memory there is.")
            return
         end if
         few = int(min(int(2*FOLLOWED, int64), space%n_determinants))
         call ormas_starting_vectors(space, h_eff, penalised, few, found, error)
         if (error%has_error()) return
         few = int(min(int(FOLLOWED, int64), space%n_determinants))
         call ormas_solve(space, h_eff, penalised, few, energies, &
                          start, unsettled, tolerance=LOOSE, guess=found, verbose=verbose, &
                          max_iterations=LOOSE_ITERATIONS, &
                          energy_offset=energy_offset - lift, products=products)
         ! Most often one of the higher roots that has not settled, of a
         ! dissociated molecule's many near one energy. The solve below has to
         ! converge whatever this one did.
         if (unsettled%has_error()) then
            if (.not. allocated(start)) then
               error = unsettled
               return
            end if
         end if
         deallocate (found)
         call ormas_solve(space, h_eff, penalised, 1, energies, vectors, error, &
                          tolerance=tolerance, guess=start(:, 1:1), verbose=verbose, &
                          energy_offset=energy_offset - lift, products=products, &
                          max_subspace=max_subspace)
      else
         ! The caller's own and no copy, which `plan_ormas_memory` does not count.
         call ormas_solve(space, h_eff, penalised, 1, energies, vectors, error, &
                          tolerance=tolerance, guess=guess, verbose=verbose, &
                          energy_offset=energy_offset - lift, products=products, &
                          max_subspace=max_subspace)
      end if
      if (error%has_error()) return
      energies = energies - lift
   end subroutine ormas_solve_of_spin

   subroutine run_czt_ormas_ci(mol, orbitals, n_inactive, n_active, n_alpha, n_beta, &
                               subspaces, min_electrons, max_electrons, result, &
                               error, n_roots, verbose, tolerance, guess, eri_packed, &
                               spin_penalty, max_subspace)
      !! A CI over an occupation-restricted active space, on converged orbitals
      !!
      !! The same integrals as a CASCI -- a restricted space changes which
      !! determinants are kept, not what the Hamiltonian over them is -- and
      !! then `ormas_solve` instead of a Davidson over the rectangle.
      !!
      !! Fixed orbitals only. Rotating one active orbital into another stops
      !! being redundant the moment the space is not complete, so the orbital
      !! gradient acquires a block a CASSCF is entitled to ignore; the caller is
      !! refused rather than converged to the wrong answer.
      !!
      !! One root is of spin `S = |n_alpha - n_beta|/2`, found as
      !! `run_czt_casci` finds it, or an error.
      type(czt_molecule_t), intent(in) :: mol
      real(dp), intent(in) :: orbitals(:, :)
      integer, intent(in) :: n_inactive, n_active
      integer, intent(in) :: n_alpha, n_beta
      integer, intent(in) :: subspaces(:), min_electrons(:), max_electrons(:)
      type(casci_result_t), intent(out) :: result
      type(error_t), intent(inout) :: error
      integer, intent(in), optional :: n_roots
      logical, intent(in), optional :: verbose
         !! Report the solve. Left out, one of `WATCHED` determinants or more
         !! still prints its iterations, which can be minutes apart.
      real(dp), intent(in), optional :: tolerance
      real(dp), intent(in), optional :: guess(:, :)   !! (n_determinants, n_roots)
      real(dp), intent(in), optional :: eri_packed(:, :)
         !! `mol%eris_packed`, when the caller already holds it
      logical, intent(in), optional :: spin_penalty
         !! One root: penalise other spins from the start instead of looking
         !! first, for a caller that has seen `spin_penalised` come back set
      integer, intent(in), optional :: max_subspace
         !! One root: vectors the Davidson may keep, from a caller that has
         !! planned its memory anew. Absent, the plan in force is gone by, and
         !! where there is none it is made here.

      real(dp), allocatable :: h_eff(:, :), eri_act(:, :, :, :)
      real(dp), allocatable :: energies(:), vectors(:, :), start(:, :)
      type(ormas_memory_t) :: memory
      type(ormas_space_t) :: space
      type(timing_report_t) :: clk
      character(len=128) :: line
      real(dp) :: spin_wanted
      integer :: roots, i
      integer, allocatable :: subspace   !! Unallocated is an absent argument
      logical :: loud, watch, penalised, planned

      if (error%has_error()) return
      roots = 1
      if (present(n_roots)) roots = n_roots
      penalised = .false.
      if (present(spin_penalty)) penalised = spin_penalty .and. roots == 1
      spin_wanted = 0.5_dp*real(abs(n_alpha - n_beta), dp)
      spin_wanted = spin_wanted*(spin_wanted + 1.0_dp)
      loud = .false.
      if (present(verbose)) loud = verbose

      call clk%start()
      call build_ormas_space(subspaces, n_active, n_alpha, n_beta, min_electrons, &
                             max_electrons, space, error)
      if (error%has_error()) return
      watch = loud
      if (.not. present(verbose)) watch = space%n_determinants >= WATCHED
      if (roots == 1) then
         if (present(max_subspace)) then
            subspace = max_subspace
         else
            call plan_in_force(space, memory, planned)
            if (.not. planned) call plan_ormas_memory(space, .false., memory, error, loud)
            if (error%has_error()) return
            subspace = memory%subspace
         end if
      end if

      call clk%lap("restricted space")
      call active_space_integrals(mol, orbitals, n_inactive, n_active, h_eff, &
                                  eri_act, result%core_energy, error, eri_packed)
      if (error%has_error()) return
      call clk%lap("active space integrals")

      result%n_determinants = space%n_determinants
      if (n_alpha + n_beta == 0) then
         result%active_energy = 0.0_dp
         result%energy = result%core_energy
         result%converged = .true.
         allocate (result%energies(1))
         result%energies(1) = result%energy
         call space%destroy()
         return
      end if

      if (penalised) then
         call ormas_solve_of_spin(space, h_eff, eri_act, spin_wanted, energies, vectors, &
                                  error, tolerance, guess, watch, result%core_energy, &
                                  result%sigma_products, subspace)
      else if (roots == 1 .and. .not. present(guess)) then
         call ormas_starting_vectors(space, h_eff, eri_act, 1, start, error)
         call ormas_solve(space, h_eff, eri_act, roots, energies, vectors, error, &
                          tolerance=tolerance, guess=start, verbose=watch, &
                          energy_offset=result%core_energy, products=result%sigma_products, &
                          max_subspace=subspace)
         if (allocated(start)) deallocate (start)
      else
         call ormas_solve(space, h_eff, eri_act, roots, energies, vectors, error, &
                          tolerance=tolerance, guess=guess, verbose=watch, &
                          energy_offset=result%core_energy, products=result%sigma_products, &
                          max_subspace=subspace)
      end if
      if (error%has_error()) return
      call clk%lap("Davidson")

      call ormas_density_matrices(space, vectors(:, 1), result%dm1, result%dm2, error)
      if (error%has_error()) return
      result%spin_square = spin_square_of_density(result%dm2, n_alpha + n_beta)
      if (roots == 1 .and. .not. penalised .and. &
          abs(result%spin_square - spin_wanted) > SPIN_TOL) then
         if (loud) call report_wrong_spin(result%spin_square, spin_wanted)
         penalised = .true.
         call ormas_solve_of_spin(space, h_eff, eri_act, spin_wanted, energies, vectors, &
                                  error, tolerance, guess, watch, result%core_energy, &
                                  result%sigma_products, subspace)
         if (error%has_error()) return
         call ormas_density_matrices(space, vectors(:, 1), result%dm1, result%dm2, error)
         if (error%has_error()) return
         result%spin_square = spin_square_of_density(result%dm2, n_alpha + n_beta)
      end if
      if (roots == 1) then
         call check_spin(result%spin_square, spin_wanted, &
                         "the occupation-restricted CI (keywords.mcscf.ormas)", error)
         if (error%has_error()) return
      end if
      call clk%lap("density matrices")

      result%converged = .true.
      result%spin_penalised = penalised
      result%active_energy = energies(1)
      result%energy = result%core_energy + energies(1)
      allocate (result%energies(roots))
      do i = 1, roots
         result%energies(i) = result%core_energy + energies(i)
      end do
      allocate (result%ci_flat(space%n_determinants))
      call tall_store(vectors(:, 1), result%ci_flat)
      ! Deep-copied rather than referenced: the flat coefficients are unreadable
      ! without the addressing that produced them.
      result%ormas = space
      call clk%finish()

      if (loud) then
         call logger%large_info("")
         call logger%large_info("  occupation-restricted active space CI")
         write (line, "(a,i0,a,i0,a)") "    active space                ORMAS(", &
            n_alpha + n_beta, ",", n_active, ")"
         call logger%large_info(trim(line))
         write (line, "(a,i0)") "    inactive orbitals           ", n_inactive
         call logger%large_info(trim(line))
         write (line, "(a,i0)") "    subspaces                   ", size(subspaces)
         call logger%large_info(trim(line))
         do i = 1, size(subspaces)
            write (line, "(a,i0,a,i0,a,i0,a,i0)") "      space ", i, ": orbitals from ", &
               subspaces(i), ", electrons ", space%min_electrons(i), " to ", &
               space%max_electrons(i)
            call logger%large_info(trim(line))
         end do
         write (line, "(a,i0)") "    determinants                ", result%n_determinants
         call logger%large_info(trim(line))
         write (line, "(a,f22.10)") "    inactive plus nuclear       ", result%core_energy
         call logger%large_info(trim(line))
         write (line, "(a,f22.10)") "    active                      ", &
            result%active_energy
         call logger%large_info(trim(line))
         write (line, "(a,f22.10)") "    total                       ", result%energy
         call logger%info(trim(line))
         call report_spin_square(result%spin_square)
      end if

      call clk%report("ORMAS-CI", loud)

      call space%destroy()
      deallocate (h_eff, eri_act)
   end subroutine run_czt_ormas_ci

end module mqc_czt_casci
