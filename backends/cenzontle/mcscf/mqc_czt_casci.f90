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
   use pic_types, only: dp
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
   use mqc_ormas_space, only: ormas_space_t, build_ormas_space
   use mqc_ormas_ci, only: ormas_solve, ormas_density_matrices
   use mqc_davidson, only: davidson_lowest, davidson_lowest_of_spin, davidson_result_t, &
                           starting_vectors
   use mqc_timing, only: timing_report_t
   implicit none
   private

   public :: active_space_integrals
   public :: fock_from_packed
   public :: run_czt_casci
   public :: run_czt_ormas_ci
   public :: casci_result_t

   real(dp), parameter :: SPIN_TOL = 1.0e-4_dp
      !! On `<S^2>`, for a root to be the spin asked for. Two spins are two
      !! apart at least, and what a converged residual leaves of another spin
      !! goes as its square over the gap's.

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
      integer :: n_determinants = 0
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
      !! root of another spin is solved for again with a penalty on `S^2`.
      !! The penalty from the start would cost every CI about twice the time.
      !! Several roots (`n_roots`) are the lowest whatever their spin, and
      !! nothing here checks it.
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
      result%n_determinants = alpha%n_strings*beta%n_strings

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
                              energy_offset=result%core_energy, &
                              symmetrize_singlet=even_spin)
      else
         call davidson_lowest(folded, diagonal, alpha, beta, roots, davidson, error, &
                              tolerance=tolerance, guess=guess, verbose=loud, &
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
            if (loud) then
               write (line, "(a,f8.4,a,f8.4)") "    the lowest root has <S^2> = ", &
                  result%spin_square, "; solving again with a penalty on spin, for ", spin_wanted
               call logger%info(trim(line))
            end if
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

         if (.not. whole_space) then
            call check_spin(result%spin_square, spin_wanted, "the active-space CI", error)
            if (error%has_error()) return
            if (penalised .and. .not. davidson%converged) then
               call error%set(ERROR_VALIDATION, "the active-space CI did not converge on "// &
                              "the lowest state with <S^2> = "//to_char(spin_wanted)// &
                              ", the spin molecular_multiplicity asks for. A state of "// &
                              "higher spin lies below it, so its energy is not reported "// &
                              "in its place.")
               return
            end if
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
         write (line, "(a,f12.8)") "    <S^2> of the CI state       ", abs(result%spin_square)
         call logger%info(trim(line))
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

   subroutine run_czt_ormas_ci(mol, orbitals, n_inactive, n_active, n_alpha, n_beta, &
                               subspaces, min_electrons, max_electrons, result, &
                               error, n_roots, verbose, tolerance, guess, eri_packed)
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
      !! One root has the spin `S = |n_alpha - n_beta|/2` or is an error:
      !! `ormas_solve` has no way to ask for a spin, so its root is looked at.
      type(czt_molecule_t), intent(in) :: mol
      real(dp), intent(in) :: orbitals(:, :)
      integer, intent(in) :: n_inactive, n_active
      integer, intent(in) :: n_alpha, n_beta
      integer, intent(in) :: subspaces(:), min_electrons(:), max_electrons(:)
      type(casci_result_t), intent(out) :: result
      type(error_t), intent(inout) :: error
      integer, intent(in), optional :: n_roots
      logical, intent(in), optional :: verbose
      real(dp), intent(in), optional :: tolerance
      real(dp), intent(in), optional :: guess(:, :)   !! (n_determinants, n_roots)
      real(dp), intent(in), optional :: eri_packed(:, :)
         !! `mol%eris_packed`, when the caller already holds it

      real(dp), allocatable :: h_eff(:, :), eri_act(:, :, :, :)
      real(dp), allocatable :: energies(:), vectors(:, :)
      type(ormas_space_t) :: space
      type(timing_report_t) :: clk
      character(len=128) :: line
      real(dp) :: spin_wanted
      integer :: roots, i
      logical :: loud

      if (error%has_error()) return
      roots = 1
      if (present(n_roots)) roots = n_roots
      loud = .false.
      if (present(verbose)) loud = verbose

      call clk%start()
      call build_ormas_space(subspaces, n_active, n_alpha, n_beta, min_electrons, &
                             max_electrons, space, error)
      if (error%has_error()) return

      call clk%lap("restricted space")
      call active_space_integrals(mol, orbitals, n_inactive, n_active, h_eff, &
                                  eri_act, result%core_energy, error, eri_packed)
      if (error%has_error()) return
      call clk%lap("active space integrals")

      result%n_determinants = int(space%n_determinants)
      if (n_alpha + n_beta == 0) then
         result%active_energy = 0.0_dp
         result%energy = result%core_energy
         result%converged = .true.
         allocate (result%energies(1))
         result%energies(1) = result%energy
         call space%destroy()
         return
      end if

      if (present(guess)) then
         call ormas_solve(space, h_eff, eri_act, roots, energies, vectors, error, &
                          tolerance=tolerance, guess=guess, verbose=loud, &
                          energy_offset=result%core_energy)
      else
         call ormas_solve(space, h_eff, eri_act, roots, energies, vectors, error, &
                          tolerance=tolerance, verbose=loud, &
                          energy_offset=result%core_energy)
      end if
      if (error%has_error()) return
      call clk%lap("Davidson")

      result%converged = .true.
      result%active_energy = energies(1)
      result%energy = result%core_energy + energies(1)
      allocate (result%energies(roots))
      do i = 1, roots
         result%energies(i) = result%core_energy + energies(i)
      end do
      result%ci_flat = vectors(:, 1)
      ! Deep-copied rather than referenced: the flat coefficients are unreadable
      ! without the addressing that produced them.
      result%ormas = space

      call ormas_density_matrices(space, result%ci_flat, result%dm1, result%dm2, error)
      if (error%has_error()) return
      ! A restriction on how many electrons a set of orbitals holds commutes
      ! with spin, so the eigenvectors have one.
      ! TODO(mqc): refused, not solved for. `weight*S^2` is a constant plus
      ! `eri(p,q,q,p) - weight` in the integrals handed to `ormas_solve`, which
      ! would give it the penalty `run_czt_casci` uses.
      result%spin_square = spin_square_of_density(result%dm2, n_alpha + n_beta)
      if (roots == 1) then
         spin_wanted = 0.5_dp*real(abs(n_alpha - n_beta), dp)
         call check_spin(result%spin_square, spin_wanted*(spin_wanted + 1.0_dp), &
                         "the occupation-restricted CI (keywords.mcscf.ormas)", error)
         if (error%has_error()) return
      end if
      call clk%lap("density matrices")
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
         write (line, "(a,f12.8)") "    <S^2> of the CI state       ", abs(result%spin_square)
         call logger%info(trim(line))
      end if

      call clk%report("ORMAS-CI", loud)

      call space%destroy()
      deallocate (h_eff, eri_act)
   end subroutine run_czt_ormas_ci

end module mqc_czt_casci
