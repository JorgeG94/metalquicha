!! The free atom a molecule's atoms are measured against
module mqc_czt_free_atom
   !! The intrinsic energy decomposition of Del Angel Cruz, Gordon and
   !! Ruedenberg, J. Am. Chem. Soc. 147, 42262 (2025), measures each atom in a
   !! molecule against the same atom on its own, and needs three things of that
   !! free atom: its energy with the kinetic and potential parts, a minimal set
   !! of orbitals to carry the quasi-atom's density matrices (eq 5.20), and the
   !! integrals over them.
   !!
   !! Those come from a **provider**, `free_atom_provider_t`, so the wave
   !! function the free atom is given is one swappable piece: extend the type,
   !! implement `solve` and `describe`, and hand the object to
   !! `resolve_formation`. Nothing else in the decomposition knows which free
   !! atom it was handed, and the report prints `describe()` so a reader does.
   !!
   !! The one provider here, `uhf_free_atom_t`, is unrestricted Hartree-Fock at
   !! the Hund multiplicity in the functions the atom brings to the molecule.
   !! It is not the paper's free atom, which is a full valence MCSCF of the
   !! ground term, and it differs from it in two ways that show in the numbers:
   !! it has no near-degeneracy correlation, and its wave function is neither
   !! spherical nor expressible over one set of spatial orbitals.
   use pic_types, only: dp
   use pic_blas_interfaces, only: pic_gemm
   use pic_lapack_interfaces, only: pic_syev
   use pic_io, only: to_char
   use mqc_error, only: error_t, ERROR_VALIDATION
   use mqc_aambs, only: aambs_element_counts, aambs_shell_labels, AAMBS_MAX_SET_NAME
   use mqc_atomic_guess_common, only: hund_multiplicity
   use mqc_czt_integrals, only: czt_molecule_t, subshell_layout
   use mqc_czt_rhf, only: rhf_result_t, run_czt_uhf, SCF_GUESS_GWH, SCF_GUESS_CORE, &
                          SCF_GUESS_SAP, SCF_GUESS_MINAO
   use mqc_czt_minao, only: build_minao_guess
   use mqc_czt_atomic_guess, only: spherical_average
   use mqc_czt_casci, only: fock_from_packed
   use mqc_czt_mp2, only: transform_block
   use mqc_ieda_formation_types, only: IEDA_N_PARTS, IEDA_N_SHELLS, IEDA_KINETIC, &
                                       IEDA_NUCLEAR, IEDA_REPULSION, IEDA_VALENCE, &
                                       IEDA_CORE_VALENCE, IEDA_CORE
   implicit none
   private

   public :: free_atom_t
   public :: free_atom_provider_t
   public :: uhf_free_atom_t
   public :: free_atom_integrals
   public :: minimal_shells

   integer, parameter :: ATOM_MAX_ITER = 400
   real(dp), parameter :: ATOM_ENERGY_TOL = 1.0e-12_dp
   real(dp), parameter :: ATOM_DENSITY_TOL = 1.0e-9_dp
   real(dp), parameter :: ATOM_GRAD_TOL = 1.0e-8_dp
      !! The free atom's convergence. Tighter than the atomic guess's, which
      !! shares the method and not the purpose: the kinetic and potential
      !! parts read here are first order in the density's error, where the
      !! energy is second.
   integer, parameter :: ATOM_INCORE_MAX = 50
      !! Functions above which the atomic SCF runs direct
   real(dp), parameter :: PARTS_TOL = 1.0e-8_dp
      !! Hartree. How far the shell-resolved parts may sit from the energy the
      !! SCF reported before the free atom is refused.
   real(dp), parameter :: OCCUPATION_FLOOR = 1.0e-3_dp
      !! Electrons per orbital. A minimal shell the free atom's density holds
      !! less than this in is one the density does not define.
   real(dp), parameter :: ORTHONORMAL_TOL = 1.0e-9_dp
   integer, parameter :: START_GUESSES(4) = [SCF_GUESS_MINAO, SCF_GUESS_GWH, &
                                             SCF_GUESS_CORE, SCF_GUESS_SAP]
      !! Where the atomic SCF is started from, in turn; the lowest solution
      !! reached is the free atom.
   ! One guess is not enough: from Wolfsberg-Helmholz carbon in STO-3G
   ! converges, self-consistently and aufbau, on the 2s2p^3 configuration
   ! 0.29 hartree above its ground state.
   real(dp), parameter :: SAME_STATE_TOL = 1.0e-9_dp
      !! Hartree. Two solutions closer than this are one, and the first is kept.
   integer, parameter :: ATOM_DIIS_VECTORS = 8
      !! Error vectors the atomic SCF extrapolates over
   real(dp), parameter :: OVERLAP_FLOOR = 1.0e-12_dp
      !! Smallest eigenvalue a radial overlap may have before the atom's
      !! functions of that angular momentum count as linearly dependent

   type :: free_atom_t
      !! One free atom, as the decomposition needs it
      integer :: atomic_number = 0
      integer :: n_core = 0
         !! Chemical-core orbitals, the first `n_core` columns of `orbitals`
      integer :: n_valence = 0
         !! Valence orbitals of the minimal basis, the columns after them
      real(dp) :: energy = 0.0_dp
         !! Hartree
      real(dp) :: parts(IEDA_N_PARTS, IEDA_N_SHELLS) = 0.0_dp
         !! The energy as (kinetic, nucleus-electron, electron-electron) by
         !! (valence, core-valence, core), summing to `energy`. The valence
         !! electrons' attraction to the nucleus is divided between valence
         !! and core-valence in the ratio of the valence and core charges, as
         !! it is for an atom in the molecule.
      real(dp), allocatable :: orbitals(:, :)
         !! (n_ao_atom, n_core + n_valence), orthonormal, in the functions the
         !! atom brings to the molecule and in their order. Whole shells: the
         !! `2l+1` components of one share a radial function, so the set can
         !! be rotated into any hybridisation.
      integer, allocatable :: angular(:)
         !! (n_core + n_valence) the angular momentum of each orbital
      real(dp), allocatable :: kinetic(:, :)
         !! (n_core + n_valence, n_core + n_valence), over `orbitals`
      real(dp), allocatable :: attraction(:, :)
         !! The same shape: attraction to the atom's own nucleus
      real(dp), allocatable :: repulsion(:, :, :, :)
         !! `(pq|rs)` over `orbitals`
      real(dp), allocatable :: dm1(:, :)
         !! (n_valence, n_valence) the free atom's own spin-summed valence
         !! density matrix over `orbitals`, **allocated only when its wave
         !! function is one of those orbitals**, as a spin-restricted or
         !! multiconfigurational one is. `uhf_free_atom_t` leaves it and `dm2`
         !! unallocated: an unrestricted determinant has a spatial orbital per
         !! spin and no density matrix over one set.
      real(dp), allocatable :: dm2(:, :, :, :)
         !! (n_valence^4), `<E_pq E_rs - delta_qr E_ps>`, with `dm1`
   end type free_atom_t

   type, abstract :: free_atom_provider_t
      !! Where a free atom comes from
   contains
      procedure(solve_interface), deferred :: solve
      procedure(describe_interface), deferred :: describe
   end type free_atom_provider_t

   abstract interface
      subroutine solve_interface(this, atom_mol, atomic_number, atom, error)
         !! Solve one free atom in the functions it brings to the molecule
         import :: free_atom_provider_t, czt_molecule_t, free_atom_t, error_t
         implicit none
         class(free_atom_provider_t), intent(in) :: this
         type(czt_molecule_t), intent(in) :: atom_mol
            !! The atom alone, from `czt_molecule_t%atom_subset`
         integer, intent(in) :: atomic_number
         type(free_atom_t), intent(out) :: atom
            !! Every component filled but `dm1` and `dm2`, which are filled
            !! when the wave function has them
         type(error_t), intent(inout) :: error
      end subroutine solve_interface

      function describe_interface(this) result(text)
         !! One line naming the free atom, for the report and the output file
         import :: free_atom_provider_t
         implicit none
         class(free_atom_provider_t), intent(in) :: this
         character(len=:), allocatable :: text
      end function describe_interface
   end interface

   type, extends(free_atom_provider_t) :: uhf_free_atom_t
      !! Unrestricted Hartree-Fock at the Hund multiplicity
      !!
      !! The lowest of the solutions reached from each of `START_GUESSES`. The
      !! energy and its parts are the determinant's own, the shells told
      !! apart by spin orbital: the `n_core` lowest of each spin are core.
      !! The minimal orbitals are not the determinant's, which has none that
      !! would do -- two spatial orbitals per shell, one per spin, and no
      !! orbital at all for an empty component of an open shell. They are the
      !! leading natural orbitals of the **spherically averaged** spin-summed
      !! density, one radial function per shell, with the shells of one
      !! angular momentum told apart by the Fock operator of that averaged
      !! density.
      character(len=AAMBS_MAX_SET_NAME) :: minimal_basis = ""
         !! The atomic minimal basis whose shells the free atom's orbitals are
         !! counted by, a file stem under `basis_sets/aambs/`. It has to be
         !! the set the molecule's quasi-atomic orbitals were built on, or the
         !! two have different numbers of orbitals. Empty is the default set.
   contains
      procedure :: solve => uhf_solve
      procedure :: describe => uhf_describe
   end type uhf_free_atom_t

contains

   function uhf_describe(this) result(text)
      !! What `uhf_free_atom_t` is, in one line
      class(uhf_free_atom_t), intent(in) :: this
      character(len=:), allocatable :: text

      text = "unrestricted Hartree-Fock at the Hund multiplicity, each atom in its "// &
             "own basis functions; orbitals from its spherically averaged density"
   end function uhf_describe

   subroutine uhf_solve(this, atom_mol, atomic_number, atom, error)
      !! Converge the atom and read the energy parts and minimal orbitals off it
      class(uhf_free_atom_t), intent(in) :: this
      type(czt_molecule_t), intent(in) :: atom_mol
      integer, intent(in) :: atomic_number
      type(free_atom_t), intent(out) :: atom
      type(error_t), intent(inout) :: error

      type(rhf_result_t) :: scf, trial
      type(error_t) :: trial_error
      real(dp), allocatable :: kinetic(:, :), core_h(:, :), attraction(:, :)
      real(dp), allocatable :: overlap(:, :), packed(:, :), total(:, :), half(:, :)
      integer :: multiplicity, k
      logical :: found

      if (error%has_error()) return
      if (atomic_number < 1) then
         call error%set(ERROR_VALIDATION, "a free atom needs a nucleus; a centre of "// &
                        "charge "//to_char(atomic_number)//" has none.")
         return
      end if
      if (atom_mol%necpbas > 0) then
         call error%set(ERROR_VALIDATION, "the free atom Z="//to_char(atomic_number)// &
                        " carries an effective core potential. The decomposition "// &
                        "resolves the all-electron energy and has no core to resolve "// &
                        "behind one.")
         return
      end if

      multiplicity = hund_multiplicity(atomic_number)
      found = .false.
      do k = 1, size(START_GUESSES)
         ! A guess that cannot be built for this atom, or an SCF that does not
         ! converge from it, is one starting point fewer and not a failure.
         call trial_error%clear()
         if (START_GUESSES(k) == SCF_GUESS_MINAO) then
            call build_minao_guess(atom_mol, total, trial_error)
            if (trial_error%has_error()) cycle
            half = 0.5_dp*total
            ! mqc: scf-subset -- one atom, converged for its density rather
            ! than as a starting guess, so the thresholds are this module's own.
            call run_czt_uhf(atom_mol, atomic_number, multiplicity, ATOM_MAX_ITER, &
                             ATOM_ENERGY_TOL, ATOM_DENSITY_TOL, .false., trial, &
                             trial_error, diis_vectors=ATOM_DIIS_VECTORS, &
                             in_core=(atom_mol%nao <= ATOM_INCORE_MAX), &
                             guess=SCF_GUESS_MINAO, guess_density_alpha=half, &
                             guess_density_beta=half, grad_tol=ATOM_GRAD_TOL)
         else
            ! mqc: scf-subset -- as above.
            call run_czt_uhf(atom_mol, atomic_number, multiplicity, ATOM_MAX_ITER, &
                             ATOM_ENERGY_TOL, ATOM_DENSITY_TOL, .false., trial, &
                             trial_error, diis_vectors=ATOM_DIIS_VECTORS, &
                             in_core=(atom_mol%nao <= ATOM_INCORE_MAX), &
                             guess=START_GUESSES(k), grad_tol=ATOM_GRAD_TOL)
         end if
         if (trial_error%has_error()) cycle
         if (.not. trial%converged) cycle
         if (found) then
            if (trial%energy > scf%energy - SAME_STATE_TOL) cycle
         end if
         scf = trial
         found = .true.
      end do
      if (.not. found) then
         call error%set(ERROR_VALIDATION, "the free atom Z="//to_char(atomic_number)// &
                        " did not converge from any starting guess in "// &
                        to_char(ATOM_MAX_ITER)//" cycles.")
         return
      end if
      if (allocated(total)) deallocate (total)

      atom%atomic_number = atomic_number
      atom%energy = scf%energy
      call aambs_element_counts(atomic_number, atom%n_core, atom%n_valence, error, &
                                trim(this%minimal_basis))
      if (error%has_error()) return

      call atom_mol%kinetic(kinetic)
      call atom_mol%core_hamiltonian(core_h)
      call atom_mol%overlap(overlap)
      attraction = core_h - kinetic
      call atom_mol%eris_packed(packed, screen_tol=0.0_dp)

      call spin_orbital_parts(scf, atomic_number, atom%n_core, kinetic, attraction, &
                              packed, atom%parts, error)
      if (error%has_error()) return
      if (abs(sum(atom%parts) - scf%energy) > PARTS_TOL) then
         call error%set(ERROR_VALIDATION, "the free atom Z="//to_char(atomic_number)// &
                        " has shell-resolved parts that miss its energy by "// &
                        to_char(sum(atom%parts) - scf%energy)//" hartree. They are a "// &
                        "regrouping of that energy.")
         return
      end if

      allocate (total(atom_mol%nao, atom_mol%nao))
      total = scf%density
      if (allocated(scf%density_beta)) total = total + scf%density_beta
      call natural_minimal_orbitals(atom_mol, atomic_number, total, packed, core_h, &
                                    overlap, atom%orbitals, atom%angular, error, &
                                    trim(this%minimal_basis))
      if (error%has_error()) return
      if (size(atom%orbitals, 2) /= atom%n_core + atom%n_valence) then
         call error%set(ERROR_VALIDATION, "the free atom Z="//to_char(atomic_number)// &
                        " came back with "//to_char(size(atom%orbitals, 2))// &
                        " minimal orbitals where its counts say "// &
                        to_char(atom%n_core + atom%n_valence)//".")
         return
      end if

      call integrals_over(atom%orbitals, kinetic, attraction, packed, atom%kinetic, &
                          atom%attraction, atom%repulsion)
   end subroutine uhf_solve

   subroutine spin_orbital_parts(scf, atomic_number, n_core, kinetic, attraction, &
                                 packed, parts, error)
      !! An unrestricted determinant's energy, shell by shell
      !!
      !! Over the occupied spin orbitals `i`, with `J_ij = (ii|jj)` and
      !! `K_ij = (ij|ji)`:
      !!
      !!     E = sum_i (T_i + V_i) + sum_{i<j} (J_ij - [same spin] K_ij)
      !!
      !! A one-electron term belongs to its orbital's shell, a two-electron
      !! term to core when both orbitals are core, to valence when neither is,
      !! and to core-valence otherwise.
      type(rhf_result_t), intent(in) :: scf
      integer, intent(in) :: atomic_number, n_core
      real(dp), intent(in) :: kinetic(:, :), attraction(:, :)   !! (n_ao, n_ao)
      real(dp), intent(in) :: packed(:, :)                      !! `eris_packed`
      real(dp), intent(out) :: parts(IEDA_N_PARTS, IEDA_N_SHELLS)
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: occupied(:, :), work(:, :), t_mo(:, :), v_mo(:, :)
      real(dp), allocatable :: eri(:, :, :, :)
      logical, allocatable :: is_core(:), is_alpha(:)
      real(dp) :: pair, core_share, valence_attraction
      integer :: n_ao, n_alpha, n_beta, n, i, j, shell

      parts = 0.0_dp
      if (error%has_error()) return
      n_ao = size(kinetic, 1)
      n_alpha = scf%n_occupied
      n_beta = scf%n_occupied_beta
      n = n_alpha + n_beta
      if (n_core > n_beta) then
         call error%set(ERROR_VALIDATION, "the free atom Z="//to_char(atomic_number)// &
                        " has "//to_char(n_core)//" core orbitals and only "// &
                        to_char(n_beta)//" beta electrons, so its core is not closed.")
         return
      end if

      allocate (occupied(n_ao, n), is_core(n), is_alpha(n))
      occupied(:, 1:n_alpha) = scf%orbitals(:, 1:n_alpha)
      is_alpha(1:n_alpha) = .true.
      is_core(1:n_alpha) = [(i <= n_core, i=1, n_alpha)]
      if (n_beta > 0) then
         occupied(:, n_alpha + 1:n) = scf%orbitals_beta(:, 1:n_beta)
         is_alpha(n_alpha + 1:n) = .false.
         is_core(n_alpha + 1:n) = [(i <= n_core, i=1, n_beta)]
      end if

      allocate (work(n_ao, n), t_mo(n, n), v_mo(n, n))
      call pic_gemm(kinetic, occupied, work)
      call pic_gemm(occupied, work, t_mo, transa="T")
      call pic_gemm(attraction, occupied, work)
      call pic_gemm(occupied, work, v_mo, transa="T")
      call transform_block(packed, occupied, occupied, occupied, occupied, eri)

      core_share = 2.0_dp*real(n_core, dp)/real(atomic_number, dp)
      valence_attraction = 0.0_dp
      do i = 1, n
         if (is_core(i)) then
            parts(IEDA_KINETIC, IEDA_CORE) = parts(IEDA_KINETIC, IEDA_CORE) + t_mo(i, i)
            parts(IEDA_NUCLEAR, IEDA_CORE) = parts(IEDA_NUCLEAR, IEDA_CORE) + v_mo(i, i)
         else
            parts(IEDA_KINETIC, IEDA_VALENCE) = parts(IEDA_KINETIC, IEDA_VALENCE) + t_mo(i, i)
            valence_attraction = valence_attraction + v_mo(i, i)
         end if
         do j = i + 1, n
            pair = eri(i, i, j, j)
            if (is_alpha(i) .eqv. is_alpha(j)) pair = pair - eri(i, j, j, i)
            if (is_core(i) .and. is_core(j)) then
               shell = IEDA_CORE
            else if (is_core(i) .or. is_core(j)) then
               shell = IEDA_CORE_VALENCE
            else
               shell = IEDA_VALENCE
            end if
            parts(IEDA_REPULSION, shell) = parts(IEDA_REPULSION, shell) + pair
         end do
      end do
      parts(IEDA_NUCLEAR, IEDA_CORE_VALENCE) = core_share*valence_attraction
      parts(IEDA_NUCLEAR, IEDA_VALENCE) = (1.0_dp - core_share)*valence_attraction
   end subroutine spin_orbital_parts

   subroutine minimal_shells(atomic_number, shell_l, error, set)
      !! The angular momentum of each shell of an element's minimal basis
      !!
      !! In the order the atomic minimal basis lists them, which puts the
      !! chemical core first and, within one angular momentum, the shells in
      !! ascending energy.
      integer, intent(in) :: atomic_number
      integer, allocatable, intent(out) :: shell_l(:)
      type(error_t), intent(inout) :: error
      character(len=*), intent(in), optional :: set
         !! Which minimal basis; absent is the default set

      integer, allocatable :: atom_of(:), principal(:), angular(:), buffer(:)
      integer :: i, n_shells

      if (error%has_error()) return
      call aambs_shell_labels([atomic_number], atom_of, principal, angular, error, set)
      if (error%has_error()) return
      allocate (buffer(size(angular)))
      n_shells = 0
      i = 1
      do while (i <= size(angular))
         n_shells = n_shells + 1
         buffer(n_shells) = angular(i)
         i = i + 2*angular(i) + 1
      end do
      shell_l = buffer(1:n_shells)
   end subroutine minimal_shells

   subroutine natural_minimal_orbitals(atom_mol, atomic_number, density, packed, &
                                       core_h, overlap, orbitals, angular, error, set)
      !! A minimal set of whole shells from a density that need not be spherical
      !!
      !! The density is averaged over rotations, which leaves one radial
      !! density matrix per angular momentum. Its leading natural orbitals --
      !! as many as the minimal basis has shells of that angular momentum --
      !! span the occupied radial space, and the Fock operator of the averaged
      !! density, diagonalised inside that span, tells its shells apart: 1s
      !! from 2s, which the occupations cannot, both being two.
      type(czt_molecule_t), intent(in) :: atom_mol
      integer, intent(in) :: atomic_number
      real(dp), intent(in) :: density(:, :)     !! Spin-summed, (n_ao, n_ao)
      real(dp), intent(in) :: packed(:, :)      !! `eris_packed`
      real(dp), intent(in) :: core_h(:, :), overlap(:, :)
      real(dp), allocatable, intent(out) :: orbitals(:, :)
         !! (n_ao, n_minimal), shell by shell in the minimal basis's order
      integer, allocatable, intent(out) :: angular(:)
      type(error_t), intent(inout) :: error
      character(len=*), intent(in), optional :: set
         !! Which minimal basis the shells are counted in; absent is the
         !! default set

      real(dp), allocatable :: averaged(:, :), fock(:, :), gram(:, :)
      real(dp), allocatable :: s_r(:, :), d_r(:, :), f_r(:, :), half(:, :), inv_half(:, :)
      real(dp), allocatable :: work(:, :), vectors(:, :), values(:), natural(:, :)
      real(dp), allocatable :: small(:, :), radial(:, :, :)
      integer, allocatable :: shell_l(:), ang(:), first(:), ncomp(:), subs(:), used(:)
      integer :: n_ao, n_sub, n_minimal, l, l_max, wanted, n_r, i, j, k, m, info
      integer :: column, ishell
      logical :: exact

      if (error%has_error()) return
      n_ao = atom_mol%nao

      allocate (averaged(n_ao, n_ao))
      call spherical_average(atom_mol, density, averaged, exact)
      if (.not. exact) then
         call error%set(ERROR_VALIDATION, "the free atom Z="//to_char(atomic_number)// &
                        " is in a basis with Cartesian d or higher functions, whose "// &
                        "density cannot be spherically averaged shell by shell: six "// &
                        "Cartesian d functions hold an s. Use a basis of spherical "// &
                        "harmonics.")
         return
      end if
      call fock_from_packed(packed, core_h, averaged, fock)

      call minimal_shells(atomic_number, shell_l, error, set)
      if (error%has_error()) return
      call subshell_layout(atom_mol, ang, first, ncomp, n_sub)
      n_minimal = sum(2*shell_l + 1)
      l_max = maxval(shell_l)
      allocate (orbitals(n_ao, n_minimal), angular(n_minimal))
      orbitals = 0.0_dp
      ! radial(:, k, l) holds the k-th shell of angular momentum l over that
      ! angular momentum's contraction columns, padded to the widest.
      allocate (radial(n_sub, size(shell_l), 0:l_max), used(0:l_max))
      radial = 0.0_dp

      do l = 0, l_max
         wanted = count(shell_l == l)
         if (wanted == 0) cycle
         subs = pack([(i, i=1, n_sub)], ang(1:n_sub) == l)
         n_r = size(subs)
         if (n_r < wanted) then
            call error%set(ERROR_VALIDATION, "the free atom Z="//to_char(atomic_number)// &
                           " has "//to_char(n_r)//" radial functions of angular "// &
                           "momentum "//to_char(l)//" and its minimal basis has "// &
                           to_char(wanted)//" shells of it.")
            return
         end if

         ! One component stands for the shell: after the average every
         ! component carries the same radial matrix.
         allocate (s_r(n_r, n_r), d_r(n_r, n_r), f_r(n_r, n_r))
         do j = 1, n_r
            do i = 1, n_r
               s_r(i, j) = overlap(first(subs(i)) + 1, first(subs(j)) + 1)
               d_r(i, j) = averaged(first(subs(i)) + 1, first(subs(j)) + 1)
               f_r(i, j) = fock(first(subs(i)) + 1, first(subs(j)) + 1)
            end do
         end do

         call symmetric_powers(s_r, half, inv_half, error)
         if (error%has_error()) return
         allocate (work(n_r, n_r), vectors(n_r, n_r), values(n_r))
         call pic_gemm(d_r, half, work)
         call pic_gemm(half, work, vectors)
         call pic_syev(vectors, values, jobz="V", uplo="U", info=info)
         if (info /= 0) then
            call error%set(ERROR_VALIDATION, "the free atom's radial density could "// &
                           "not be diagonalized (info = "//to_char(info)//").")
            return
         end if
         ! Ascending, so the leading natural orbitals are the last columns.
         if (values(n_r - wanted + 1) < OCCUPATION_FLOOR) then
            call error%set(ERROR_VALIDATION, "the free atom Z="//to_char(atomic_number)// &
                           " holds "//to_char(values(n_r - wanted + 1))//" electrons "// &
                           "per orbital in one of its minimal shells of angular "// &
                           "momentum "//to_char(l)//", so its density defines no "// &
                           "orbital for that shell. A Hartree-Fock free atom leaves "// &
                           "an unoccupied valence shell undetermined; this needs a "// &
                           "free atom that optimises every minimal shell.")
            return
         end if
         allocate (natural(n_r, wanted))
         call pic_gemm(inv_half, vectors(:, n_r - wanted + 1:n_r), natural)

         deallocate (work)
         allocate (work(n_r, wanted), small(wanted, wanted))
         call pic_gemm(f_r, natural, work)
         call pic_gemm(natural, work, small, transa="T")
         deallocate (values)
         allocate (values(wanted))
         call pic_syev(small, values, jobz="V", uplo="U", info=info)
         if (info /= 0) then
            call error%set(ERROR_VALIDATION, "the free atom's radial Fock operator "// &
                           "could not be diagonalized (info = "//to_char(info)//").")
            return
         end if
         call pic_gemm(natural, small, work)
         do k = 1, wanted
            do i = 1, n_r
               radial(subs(i), k, l) = work(i, k)
            end do
         end do
         deallocate (s_r, d_r, f_r, half, inv_half, work, vectors, values, natural, small)
      end do

      used = 0
      column = 0
      do ishell = 1, size(shell_l)
         l = shell_l(ishell)
         used(l) = used(l) + 1
         do m = 1, 2*l + 1
            column = column + 1
            angular(column) = l
            do i = 1, n_sub
               if (ang(i) /= l) cycle
               orbitals(first(i) + m, column) = radial(i, used(l), l)
            end do
         end do
      end do

      allocate (work(n_ao, n_minimal), gram(n_minimal, n_minimal))
      call pic_gemm(overlap, orbitals, work)
      call pic_gemm(orbitals, work, gram, transa="T")
      do i = 1, n_minimal
         gram(i, i) = gram(i, i) - 1.0_dp
      end do
      if (maxval(abs(gram)) > ORTHONORMAL_TOL) then
         call error%set(ERROR_VALIDATION, "the free atom Z="//to_char(atomic_number)// &
                        " gave minimal orbitals that are not orthonormal, by "// &
                        to_char(maxval(abs(gram)))//".")
         return
      end if
   end subroutine natural_minimal_orbitals

   subroutine symmetric_powers(matrix, half, inv_half, error)
      !! `A^(1/2)` and `A^(-1/2)` of a symmetric positive definite matrix
      real(dp), intent(in) :: matrix(:, :)
      real(dp), allocatable, intent(out) :: half(:, :), inv_half(:, :)
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: vectors(:, :), values(:), scaled(:, :)
      integer :: n, i, info

      if (error%has_error()) return
      n = size(matrix, 1)
      allocate (vectors(n, n), values(n), scaled(n, n), half(n, n), inv_half(n, n))
      vectors = matrix
      call pic_syev(vectors, values, jobz="V", uplo="U", info=info)
      if (info /= 0 .or. values(1) < OVERLAP_FLOOR) then
         call error%set(ERROR_VALIDATION, "a radial overlap of the free atom is not "// &
                        "positive definite, so its basis is linearly dependent.")
         return
      end if
      do i = 1, n
         scaled(:, i) = vectors(:, i)*sqrt(values(i))
      end do
      call pic_gemm(scaled, vectors, half, transb="T")
      do i = 1, n
         scaled(:, i) = vectors(:, i)/sqrt(values(i))
      end do
      call pic_gemm(scaled, vectors, inv_half, transb="T")
   end subroutine symmetric_powers

   subroutine free_atom_integrals(atom_mol, atom, error)
      !! Fill a free atom's integrals from its orbitals
      !!
      !! For a provider that has set `atom%orbitals` and nothing after them.
      type(czt_molecule_t), intent(in) :: atom_mol
      type(free_atom_t), intent(inout) :: atom
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: kinetic(:, :), core_h(:, :), packed(:, :)

      if (error%has_error()) return
      if (.not. allocated(atom%orbitals)) then
         call error%set(ERROR_VALIDATION, "a free atom has no orbitals to take "// &
                        "integrals over.")
         return
      end if
      if (size(atom%orbitals, 1) /= atom_mol%nao) then
         call error%set(ERROR_VALIDATION, "a free atom's orbitals are not in the "// &
                        "functions the atom brings to the molecule.")
         return
      end if
      call atom_mol%kinetic(kinetic)
      call atom_mol%core_hamiltonian(core_h)
      call atom_mol%eris_packed(packed, screen_tol=0.0_dp)
      call integrals_over(atom%orbitals, kinetic, core_h - kinetic, packed, &
                          atom%kinetic, atom%attraction, atom%repulsion)
   end subroutine free_atom_integrals

   subroutine integrals_over(orbitals, kinetic_ao, attraction_ao, packed, kinetic, &
                             attraction, repulsion)
      !! One- and two-electron integrals carried from the functions to orbitals
      real(dp), intent(in) :: orbitals(:, :)       !! (n_ao, n)
      real(dp), intent(in) :: kinetic_ao(:, :), attraction_ao(:, :)
      real(dp), intent(in) :: packed(:, :)         !! `eris_packed`
      real(dp), allocatable, intent(out) :: kinetic(:, :), attraction(:, :)
      real(dp), allocatable, intent(out) :: repulsion(:, :, :, :)

      real(dp), allocatable :: work(:, :)
      integer :: n

      n = size(orbitals, 2)
      allocate (work(size(orbitals, 1), n), kinetic(n, n), attraction(n, n))
      call pic_gemm(kinetic_ao, orbitals, work)
      call pic_gemm(orbitals, work, kinetic, transa="T")
      call pic_gemm(attraction_ao, orbitals, work)
      call pic_gemm(orbitals, work, attraction, transa="T")
      call transform_block(packed, orbitals, orbitals, orbitals, orbitals, repulsion)
   end subroutine integrals_over

end module mqc_czt_free_atom
