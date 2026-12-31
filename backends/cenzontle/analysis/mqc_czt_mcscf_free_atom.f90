!! The multiconfigurational free atom, and choosing a free atom by name
module mqc_czt_mcscf_free_atom
   !! Del Angel Cruz, Gordon and Ruedenberg, J. Am. Chem. Soc. 147, 42262
   !! (2025), count their energy of formation from atoms given the molecule's
   !! kind of wave function: a full valence MCSCF. `mcscf_free_atom_t` is that
   !! atom, a second provider beside `uhf_free_atom_t`.
   !!
   !! The active space is the ns and np orbitals of the atomic minimal basis,
   !! the core below it is inactive and optimised too, and the energy
   !! minimised is the equal-weight average over the `2L+1` orbital components
   !! of the ground term. Averaged, the density is spherical, so the optimised
   !! orbitals are whole shells and are themselves the atom's minimal set.
   !!
   !! With `cartesian` the atom is solved in Cartesian d and f functions, which
   !! reproduces the paper's Table 2. **That the paper's atoms are Cartesian is
   !! inferred from that table** and not stated in its text.
   ! From three p electrons on, the ns pair is filled in every component by
   ! symmetry. The pair and the core are then one closed shell: the energy does
   ! not change when core s is rotated into ns, so the pair is optimised as
   ! inactive and `separate_closed_shells` tells the two apart.
   !
   ! The text of the paper defers to a supporting information not consulted
   ! here. Of the calculations tried, only the Cartesian one has E, V and T of
   ! both atoms to the digits printed; its ethane is spherical by the same
   ! inference.
   use pic_types, only: dp
   use pic_blas_interfaces, only: pic_gemm
   use pic_lapack_interfaces, only: pic_syev
   use pic_io, only: to_char
   use mqc_error, only: error_t, ERROR_VALIDATION
   use mqc_aambs, only: aambs_element_counts, AAMBS_MAX_SET_NAME
   use mqc_czt_integrals, only: czt_molecule_t, subshell_layout
   use mqc_czt_ao_data, only: C2S_LMAX
   use mqc_czt_angular_form, only: cartesian_form
   use mqc_czt_rhf, only: rhf_result_t, run_czt_rhf, SCF_GUESS_PROJ
   use mqc_czt_casci, only: fock_from_packed
   use mqc_czt_mcscf, only: run_czt_casscf, casscf_result_t
   use mqc_czt_free_atom, only: free_atom_t, free_atom_provider_t, uhf_free_atom_t, &
                                free_atom_integrals, minimal_shells, &
                                ground_term_multiplicity, lowest_unrestricted_atom, &
                                atom_search_t, natural_minimal_orbitals, &
                                FREE_ATOM_LAST_VERIFIED
   use mqc_czt_ieda_formation, only: intra_atomic_parts
   implicit none
   private

   public :: mcscf_free_atom_t
   public :: free_atom_kind
   public :: make_free_atom_provider
   public :: check_mcscf_free_atoms
   public :: FREE_ATOM_UHF, FREE_ATOM_MCSCF, FREE_ATOM_MCSCF_CARTESIAN

   integer, parameter :: FREE_ATOM_UHF = 1
      !! `properties.bonding_analysis.free_atom: "uhf"`, the default
   integer, parameter :: FREE_ATOM_MCSCF = 2
      !! `"mcscf"`: the full valence MCSCF in the atom's own functions
   integer, parameter :: FREE_ATOM_MCSCF_CARTESIAN = 3
      !! `"mcscf_cartesian"`: the same in their Cartesian form

   integer, parameter :: MACRO_ITERATIONS = 200
   real(dp), parameter :: GRADIENT_TOL = 1.0e-9_dp
      !! Largest element of the orbital gradient. The rows are first order in
      !! the orbitals, where the energy is second.
   real(dp), parameter :: ATOM_ENERGY_TOL = 1.0e-12_dp
   real(dp), parameter :: ATOM_DENSITY_TOL = 1.0e-9_dp
   real(dp), parameter :: ATOM_GRAD_TOL = 1.0e-8_dp
      !! Of a closed-shell atom, which needs no MCSCF
   real(dp), parameter :: SAME_TERM_TOL = 1.0e-8_dp
      !! Hartree. How far apart the averaged states may end before they are
      !! not the components of one term.
   real(dp), parameter :: SPIN_TOL = 1.0e-6_dp
      !! On `<S^2>`
   real(dp), parameter :: PARTS_TOL = 1.0e-8_dp
      !! Hartree. How far the shell-resolved parts may sit from the energy
   real(dp), parameter :: OVERLAP_FLOOR = 1.0e-10_dp
      !! Smallest eigenvalue of the atom's overlap matrix before its functions
      !! count as linearly dependent

   type, extends(free_atom_provider_t) :: mcscf_free_atom_t
      !! Full valence MCSCF of the ground term, averaged over its components
      character(len=AAMBS_MAX_SET_NAME) :: minimal_basis = ""
         !! The atomic minimal basis that says which shells are core and which
         !! valence, as in `uhf_free_atom_t`. Empty is the default set.
      logical :: cartesian = .false.
         !! Solve the atom in the Cartesian form of its functions, six d and
         !! ten f to a shell, whatever form the molecule is in
   contains
      procedure :: solve => mcscf_solve
      procedure :: describe => mcscf_describe
   end type mcscf_free_atom_t

contains

   pure function free_atom_kind(name) result(kind)
      !! The free atom a deck's name asks for, or -1 for none of them
      character(len=*), intent(in) :: name
         !! Lower case; blank is the default
      integer :: kind

      select case (trim(adjustl(name)))
      case ("", "uhf")
         kind = FREE_ATOM_UHF
      case ("mcscf")
         kind = FREE_ATOM_MCSCF
      case ("mcscf_cartesian")
         kind = FREE_ATOM_MCSCF_CARTESIAN
      case default
         kind = -1
      end select
   end function free_atom_kind

   subroutine make_free_atom_provider(name, minimal_basis, provider, error)
      !! The provider a deck's name asks for, counting shells in one minimal basis
      character(len=*), intent(in) :: name
      character(len=*), intent(in) :: minimal_basis   !! Blank is the default set
      class(free_atom_provider_t), allocatable, intent(out) :: provider
      type(error_t), intent(inout) :: error

      type(uhf_free_atom_t) :: unrestricted
      type(mcscf_free_atom_t) :: averaged
      integer :: kind

      if (error%has_error()) return
      kind = free_atom_kind(name)
      select case (kind)
      case (FREE_ATOM_UHF)
         unrestricted%minimal_basis = minimal_basis
         allocate (provider, source=unrestricted)
      case (FREE_ATOM_MCSCF, FREE_ATOM_MCSCF_CARTESIAN)
         averaged%minimal_basis = minimal_basis
         averaged%cartesian = kind == FREE_ATOM_MCSCF_CARTESIAN
         allocate (provider, source=averaged)
      case default
         call error%set(ERROR_VALIDATION, "properties.bonding_analysis.free_atom is '"// &
                        trim(name)//"'. It is 'uhf', 'mcscf' or 'mcscf_cartesian'.")
      end select
   end subroutine make_free_atom_provider

   subroutine check_mcscf_free_atoms(mol, atomic_numbers, error, minimal_basis, name)
      !! Refuse what the multiconfigurational free atom is not implemented for
      !!
      !! Decided by the elements, the basis and the minimal basis alone, so
      !! that a deck can be refused before its SCF.
      type(czt_molecule_t), intent(in) :: mol
         !! In its orbital basis; the atom alone will do
      integer, intent(in) :: atomic_numbers(:)
      type(error_t), intent(inout) :: error
      character(len=*), intent(in), optional :: minimal_basis
      character(len=*), intent(in), optional :: name
         !! The free atom asked for, as `free_atom_kind` reads it, for the
         !! refusals to name. Absent is "mcscf".

      integer, allocatable :: shells(:), ang(:), first(:), ncomp(:)
      integer :: n_sub
      integer :: a, z, n_core, n_valence, first_valence
      character(len=:), allocatable :: asked

      if (error%has_error()) return
      asked = "'mcscf'"
      if (present(name)) asked = "'"//trim(adjustl(name))//"'"
      if (asked == "'mcscf_cartesian'") then
         call subshell_layout(mol, ang, first, ncomp, n_sub)
         if (maxval(ang(1:n_sub)) > C2S_LMAX) then
            call error%set(ERROR_VALIDATION, "properties.bonding_analysis.free_atom "// &
                           asked//" in a basis with functions of angular "// &
                           "momentum "//to_char(maxval(ang(1:n_sub)))//": their "// &
                           "Cartesian form is held up to "//to_char(C2S_LMAX)// &
                           ". Ask for free_atom 'mcscf'.")
            return
         end if
      end if
      do a = 1, size(atomic_numbers)
         if (error%has_error()) return
         z = atomic_numbers(a)
         if (z > FREE_ATOM_LAST_VERIFIED .or. z < 1) then
            call error%set(ERROR_VALIDATION, "properties.bonding_analysis.free_atom "// &
                           asked//" with element Z="//to_char(z)//": the atom has been "// &
                           "held to an independent calculation for hydrogen to "// &
                           "calcium and gallium to krypton only.")
            return
         end if
         call valence_shells(z, shells, n_core, n_valence, first_valence, error, &
                             minimal_basis)
         if (error%has_error()) return
         if (any(shells(first_valence:) > 1)) then
            call error%set(ERROR_VALIDATION, "properties.bonding_analysis.free_atom "// &
                           asked//" with element Z="//to_char(z)//", whose valence "// &
                           "holds a d shell: a term of an open d shell is averaged "// &
                           "over more components than this implements, and the ns "// &
                           "and (n-1)d configurations compete. Ask for free_atom "// &
                           "'uhf'.")
            return
         end if
         if (any(shells(first_valence:) == 1) .and. z - 2*n_core < 3) then
            call error%set(ERROR_VALIDATION, "properties.bonding_analysis.free_atom "// &
                           asked//" with element Z="//to_char(z)//" in a minimal "// &
                           "basis that gives it a valence p shell its ground "// &
                           "configuration leaves empty: nothing optimises that shell. "// &
                           "Use a minimal basis without it, such as 'aambs'.")
            return
         end if
      end do
   end subroutine check_mcscf_free_atoms

   function mcscf_describe(this) result(text)
      !! What `mcscf_free_atom_t` is, in one line
      class(mcscf_free_atom_t), intent(in) :: this
      character(len=:), allocatable :: text

      text = "full valence MCSCF of the ground term, averaged over its orbital components, "
      if (this%cartesian) then
         text = text//"each atom in the Cartesian form of its own basis functions; "// &
                "reproduces the free atoms of Table 2 of J. Am. Chem. Soc. 147, 42262 (2025)"
      else
         text = text//"each atom in its own basis functions"
      end if
   end function mcscf_describe

   subroutine mcscf_solve(this, atom_mol, atomic_number, atom, error)
      !! Optimise the atom's orbitals for the average over its ground term
      class(mcscf_free_atom_t), intent(in) :: this
      type(czt_molecule_t), intent(in) :: atom_mol
      integer, intent(in) :: atomic_number
      type(free_atom_t), intent(out) :: atom
      type(error_t), intent(inout) :: error

      type(czt_molecule_t) :: wide
      type(casscf_result_t) :: optimised
      real(dp), allocatable :: start(:, :), to_wide(:, :), carried(:, :), full(:, :)
      real(dp), allocatable :: weights(:)
      integer, allocatable :: start_angular(:)
      real(dp) :: spin, spread
      integer :: n_minimal, n_electrons, n_alpha, n_beta, unpaired, n_components
      integer :: n_p, n_filled

      if (error%has_error()) return
      if (atom_mol%necpbas > 0 .or. allocated(atom_mol%relativistic_hcore)) then
         call error%set(ERROR_VALIDATION, "the multiconfigurational free atom Z="// &
                        to_char(atomic_number)//" is all-electron and "// &
                        "non-relativistic: neither an effective core potential nor "// &
                        "sf-X2C-1e is implemented for it.")
         return
      end if
      call check_mcscf_free_atoms(atom_mol, [atomic_number], error, &
                                  trim(this%minimal_basis), &
                                  trim(merge("mcscf_cartesian", "mcscf          ", &
                                             this%cartesian)))
      if (error%has_error()) return

      atom%atomic_number = atomic_number
      call aambs_element_counts(atomic_number, atom%n_core, atom%n_valence, error, &
                                trim(this%minimal_basis))
      if (error%has_error()) return
      n_minimal = atom%n_core + atom%n_valence

      call unrestricted_start(atom_mol, atomic_number, trim(this%minimal_basis), start, &
                              start_angular, error)
      if (error%has_error()) return
      atom%cartesian = this%cartesian .or. atom_mol%cartesian
      if (this%cartesian) then
         call cartesian_form(atom_mol, wide, to_wide, error)
         if (error%has_error()) return
         allocate (carried(wide%nao, n_minimal))
         call pic_gemm(to_wide, start, carried)
         call move_alloc(carried, start)
      else
         wide = atom_mol
      end if
      call completed(wide, start, full, error)
      if (error%has_error()) return

      unpaired = ground_term_multiplicity(atomic_number) - 1
      n_electrons = atomic_number - 2*atom%n_core
      n_alpha = (n_electrons + unpaired)/2
      n_beta = n_electrons - n_alpha
      n_p = 0
      if (atom%n_valence == 4) n_p = n_electrons - 2
      ! Exciting one s electron into p changes the parity, and exciting the
      ! pair needs two empty p places of opposite spin.
      n_filled = merge(1, 0, n_p >= 3 .or. (atom%n_valence == 1 .and. n_electrons == 2))
      if (n_p == 6) n_filled = 4
      if (n_filled == atom%n_valence) then
         call closed_shell_orbitals(wide, atomic_number, start, atom, error)
         if (error%has_error()) return
         ! Nothing is left active: `fill_shells` makes the whole of both.
         allocate (atom%dm1(0, 0), atom%dm2(0, 0, 0, 0))
      else
         ! One, two, four or five p electrons make a P term, three an S term.
         n_components = merge(3, 1, any(n_p == [1, 2, 4, 5]))
         allocate (weights(n_components))
         weights = 1.0_dp/real(n_components, dp)
         call run_czt_casscf(wide, full, atom%n_core + n_filled, atom%n_valence - n_filled, &
                             n_alpha - n_filled, n_beta - n_filled, optimised, error, &
                             max_iterations=MACRO_ITERATIONS, gradient_tol=GRADIENT_TOL, &
                             verbose=.false., n_states=n_components, weights=weights)
         if (error%has_error()) then
            call error%add_context("the free atom Z="//to_char(atomic_number))
            return
         end if
         if (.not. optimised%converged) then
            call error%set(ERROR_VALIDATION, "the MCSCF of the free atom Z="// &
                           to_char(atomic_number)//" did not converge: its orbital "// &
                           "gradient stopped at "//to_char(optimised%gradient_norm)//".")
            return
         end if
         if (n_components > 1) then
            spin = 0.25_dp*real(unpaired*(unpaired + 2), dp)
            spread = maxval(optimised%energies) - minval(optimised%energies)
            if (spread > SAME_TERM_TOL .or. maxval(abs(optimised%spins - spin)) > SPIN_TOL) then
               call error%set(ERROR_VALIDATION, "the states averaged for the free atom "// &
                              "Z="//to_char(atomic_number)//" are not the components of "// &
                              "its ground term: their energies are "//to_char(spread)// &
                              " hartree apart.")
               return
            end if
         end if
         atom%energy = optimised%energy
         atom%orbitals = optimised%orbitals(:, 1:n_minimal)
         atom%dm1 = optimised%dm1
         atom%dm2 = optimised%dm2
      end if
      call fill_shells(n_filled, atom%dm1, atom%dm2)
      if (n_filled > 0 .and. atom%n_core > 0) then
         call separate_closed_shells(wide, atom, n_filled, error)
         if (error%has_error()) return
      end if
      call orbital_momenta(wide, atom%orbitals, atom%angular)
      call free_atom_integrals(wide, atom, error)
      if (error%has_error()) return
      atom%parts = intra_atomic_parts(atom%kinetic, atom%attraction, atom%repulsion, &
                                      atom%n_core, real(atomic_number, dp), atom%dm1, &
                                      atom%dm2)
      if (abs(sum(atom%parts) - atom%energy) > PARTS_TOL) then
         call error%set(ERROR_VALIDATION, "the free atom Z="//to_char(atomic_number)// &
                        " has shell-resolved parts that miss its energy by "// &
                        to_char(sum(atom%parts) - atom%energy)//" hartree. They are a "// &
                        "regrouping of that energy.")
         return
      end if
      call wide%destroy()
   end subroutine mcscf_solve

   subroutine closed_shell_orbitals(mol, atomic_number, start, atom, error)
      !! An atom whose whole valence is filled: its MCSCF is Hartree-Fock
      type(czt_molecule_t), intent(in) :: mol
      integer, intent(in) :: atomic_number
      real(dp), intent(in) :: start(:, :)           !! (n_ao, n_minimal), all occupied
      type(free_atom_t), intent(inout) :: atom
         !! `energy` and `orbitals` are set
      type(error_t), intent(inout) :: error

      type(rhf_result_t) :: scf
      real(dp), allocatable :: density(:, :)

      if (error%has_error()) return
      allocate (density(mol%nao, mol%nao))
      call pic_gemm(start, start, density, transb="T", alpha=2.0_dp, beta=0.0_dp)
      ! A starting density is read only under a guess that takes one: without
      ! it magnesium converges on an excited closed shell 0.27 hartree up.
      ! mqc: scf-subset -- one closed-shell atom, converged for its orbitals,
      ! so the thresholds are this module's own.
      call run_czt_rhf(mol, atomic_number, MACRO_ITERATIONS, ATOM_ENERGY_TOL, &
                       ATOM_DENSITY_TOL, .false., scf, error, guess=SCF_GUESS_PROJ, &
                       guess_density=density, grad_tol=ATOM_GRAD_TOL)
      if (error%has_error()) return
      if (.not. scf%converged) then
         call error%set(ERROR_VALIDATION, "the SCF of the closed-shell free atom Z="// &
                        to_char(atomic_number)//" did not converge.")
         return
      end if
      atom%energy = scf%energy
      atom%orbitals = scf%orbitals(:, 1:size(start, 2))
   end subroutine closed_shell_orbitals

   pure subroutine fill_shells(n_filled, dm1, dm2)
      !! Density matrices over an active space, extended by orbitals two electrons fill
      !!
      !! With `s` a filled orbital and `D` the density matrix, the elements of
      !! `<E_pq E_rs - delta_qr E_ps>` that name `s` are `2 D_qr` for
      !! `(ss|qr)` and `(qr|ss)` and `-D_qr` for `(sq|rs)` and `(qs|sr)`,
      !! which for `q = r = s` add to the pair's own 2.
      integer, intent(in) :: n_filled
      real(dp), allocatable, intent(inout) :: dm1(:, :)
         !! In: (n, n). Out: (n_filled + n, n_filled + n), the filled first
      real(dp), allocatable, intent(inout) :: dm2(:, :, :, :)

      real(dp), allocatable :: one(:, :), two(:, :, :, :)
      integer :: n, i, q, r, f

      if (n_filled == 0) return
      f = n_filled
      n = f + size(dm1, 1)
      allocate (one(n, n), two(n, n, n, n))
      one = 0.0_dp
      two = 0.0_dp
      one(f + 1:, f + 1:) = dm1
      two(f + 1:, f + 1:, f + 1:, f + 1:) = dm2
      ! One filled orbital at a time, against everything counted so far.
      do i = f, 1, -1
         do r = i + 1, n
            do q = i + 1, n
               two(i, i, q, r) = 2.0_dp*one(q, r)
               two(q, r, i, i) = 2.0_dp*one(q, r)
               two(i, q, r, i) = -one(q, r)
               two(q, i, i, r) = -one(q, r)
            end do
         end do
         one(i, i) = 2.0_dp
         two(i, i, i, i) = 2.0_dp
      end do
      call move_alloc(one, dm1)
      call move_alloc(two, dm2)
   end subroutine fill_shells

   subroutine separate_closed_shells(mol, atom, n_filled, error)
      !! Tell the core from the valence orbitals that are filled in every state
      !!
      !! Rotates the core and the first `n_filled` valence orbitals into the
      !! eigenvectors of the averaged density's Fock operator among
      !! themselves; the lowest `n_core` are the core. All of them hold two
      !! electrons, so the wave function does not change.
      ! The rows see the rotation at first order though the energy does not:
      ! with the ns pair active, water's promotion and orbital modification
      ! came out as +10.8 and -10.1 hartree.
      type(czt_molecule_t), intent(in) :: mol
      type(free_atom_t), intent(inout) :: atom
      integer, intent(in) :: n_filled
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: density(:, :), half(:, :), minimal_dm(:, :)
      real(dp), allocatable :: packed(:, :), core_h(:, :), fock(:, :)
      real(dp), allocatable :: work(:, :), small(:, :), values(:)
      integer :: n, n_ao, n_minimal, i, info

      if (error%has_error()) return
      n_ao = mol%nao
      n_minimal = atom%n_core + atom%n_valence
      n = atom%n_core + n_filled

      allocate (minimal_dm(n_minimal, n_minimal), half(n_ao, n_minimal), density(n_ao, n_ao))
      minimal_dm = 0.0_dp
      do i = 1, atom%n_core
         minimal_dm(i, i) = 2.0_dp
      end do
      minimal_dm(atom%n_core + 1:, atom%n_core + 1:) = atom%dm1
      call pic_gemm(atom%orbitals, minimal_dm, half)
      call pic_gemm(half, atom%orbitals, density, transb="T")
      call mol%core_hamiltonian(core_h)
      call mol%eris_packed(packed, screen_tol=0.0_dp)
      call fock_from_packed(packed, core_h, density, fock)

      allocate (work(n_ao, n), small(n, n), values(n))
      call pic_gemm(fock, atom%orbitals(:, 1:n), work)
      call pic_gemm(atom%orbitals(:, 1:n), work, small, transa="T")
      call pic_syev(small, values, jobz="V", uplo="U", info=info)
      if (info /= 0) then
         call error%set(ERROR_VALIDATION, "a free atom's closed shells could not be "// &
                        "told apart (info = "//to_char(info)//").")
         return
      end if
      call pic_gemm(atom%orbitals(:, 1:n), small, work)
      atom%orbitals(:, 1:n) = work
   end subroutine separate_closed_shells

   subroutine orbital_momenta(mol, orbitals, angular)
      !! The angular momentum each orbital is mostly made of
      type(czt_molecule_t), intent(in) :: mol
      real(dp), intent(in) :: orbitals(:, :)               !! (n_ao, n)
      integer, allocatable, intent(out) :: angular(:)      !! (n)

      real(dp), allocatable :: overlap(:, :), carried(:, :), weight(:)
      integer, allocatable :: ang(:), first(:), ncomp(:)
      integer :: n_sub, i, k

      call mol%overlap(overlap)
      call subshell_layout(mol, ang, first, ncomp, n_sub)
      allocate (carried, mold=orbitals)
      allocate (angular(size(orbitals, 2)), weight(0:maxval(ang(1:n_sub))))
      call pic_gemm(overlap, orbitals, carried)
      do i = 1, size(orbitals, 2)
         weight = 0.0_dp
         do k = 1, n_sub
            weight(ang(k)) = weight(ang(k)) &
                             + sum(orbitals(first(k) + 1:first(k) + ncomp(k), i) &
                                   *carried(first(k) + 1:first(k) + ncomp(k), i))
         end do
         angular(i) = maxloc(weight, dim=1) - 1
      end do
   end subroutine orbital_momenta

   subroutine valence_shells(atomic_number, shells, n_core, n_valence, first_valence, &
                             error, minimal_basis)
      !! An element's minimal shells, and which of them is the first valence one
      integer, intent(in) :: atomic_number
      integer, allocatable, intent(out) :: shells(:)   !! Angular momentum of each
      integer, intent(out) :: n_core, n_valence        !! Orbitals
      integer, intent(out) :: first_valence            !! Position in `shells`
      type(error_t), intent(inout) :: error
      character(len=*), intent(in), optional :: minimal_basis

      integer :: seen

      n_core = 0
      n_valence = 0
      first_valence = 1
      call aambs_element_counts(atomic_number, n_core, n_valence, error, minimal_basis)
      call minimal_shells(atomic_number, shells, error, minimal_basis)
      if (error%has_error()) return
      seen = 0
      do while (seen < n_core)
         seen = seen + 2*shells(first_valence) + 1
         first_valence = first_valence + 1
      end do
   end subroutine valence_shells

   subroutine unrestricted_start(atom_mol, atomic_number, minimal_basis, orbitals, &
                                 angular, error)
      !! Whole shells to start the optimisation from: the unrestricted atom's
      !!
      !! Shells that are spherical at the start stay spherical, the average
      !! being invariant under rotations of the atom.
      type(czt_molecule_t), intent(in) :: atom_mol
      integer, intent(in) :: atomic_number
      character(len=*), intent(in) :: minimal_basis
      real(dp), allocatable, intent(out) :: orbitals(:, :)   !! (n_ao, n_minimal)
      integer, allocatable, intent(out) :: angular(:)        !! (n_minimal)
      type(error_t), intent(inout) :: error

      type(rhf_result_t) :: scf
      type(atom_search_t) :: search
      real(dp), allocatable :: total(:, :), packed(:, :), core_h(:, :), overlap(:, :)

      call lowest_unrestricted_atom(atom_mol, atomic_number, &
                                    ground_term_multiplicity(atomic_number), scf, &
                                    search, error)
      if (error%has_error()) return
      total = scf%density
      if (allocated(scf%density_beta)) total = total + scf%density_beta
      call atom_mol%core_hamiltonian(core_h)
      call atom_mol%overlap(overlap)
      call atom_mol%eris_packed(packed, screen_tol=0.0_dp)
      call natural_minimal_orbitals(atom_mol, atomic_number, total, packed, core_h, &
                                    overlap, orbitals, angular, error, minimal_basis)
   end subroutine unrestricted_start

   subroutine completed(mol, occupied, full, error)
      !! An orthonormal set over all of a molecule's functions, `occupied` first
      type(czt_molecule_t), intent(in) :: mol
      real(dp), intent(in) :: occupied(:, :)            !! (n_ao, n), orthonormal
      real(dp), allocatable, intent(out) :: full(:, :)  !! (n_ao, n_ao)
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: overlap(:, :), vectors(:, :), values(:), scaled(:, :)
      real(dp), allocatable :: half(:, :), inverse(:, :), inside(:, :), projector(:, :)
      integer :: n_ao, n, i, info

      if (error%has_error()) return
      n_ao = mol%nao
      n = size(occupied, 2)
      call mol%overlap(overlap)
      vectors = overlap
      allocate (values(n_ao), scaled(n_ao, n_ao), half(n_ao, n_ao), inverse(n_ao, n_ao))
      call pic_syev(vectors, values, jobz="V", uplo="U", info=info)
      if (info /= 0 .or. values(1) < OVERLAP_FLOOR) then
         call error%set(ERROR_VALIDATION, "the overlap of a free atom's functions is "// &
                        "not positive definite: its smallest eigenvalue is "// &
                        to_char(values(1))//", so the basis is linearly dependent on "// &
                        "the atom alone.")
         return
      end if
      do i = 1, n_ao
         scaled(:, i) = vectors(:, i)*sqrt(values(i))
      end do
      call pic_gemm(scaled, vectors, half, transb="T")
      do i = 1, n_ao
         scaled(:, i) = vectors(:, i)/sqrt(values(i))
      end do
      call pic_gemm(scaled, vectors, inverse, transb="T")

      ! In the orthogonalised functions the projector on `occupied` has
      ! eigenvalue one for them and zero for everything else.
      allocate (inside(n_ao, n), projector(n_ao, n_ao), full(n_ao, n_ao))
      call pic_gemm(half, occupied, inside)
      call pic_gemm(inside, inside, projector, transb="T", alpha=-1.0_dp, beta=0.0_dp)
      call pic_syev(projector, values, jobz="V", uplo="U", info=info)
      if (info /= 0) then
         call error%set(ERROR_VALIDATION, "the complement of a free atom's orbitals "// &
                        "could not be found (info = "//to_char(info)//").")
         return
      end if
      call pic_gemm(inverse, projector, full)
      full(:, 1:n) = occupied
   end subroutine completed

end module mqc_czt_mcscf_free_atom
