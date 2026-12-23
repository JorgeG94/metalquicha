!! Which virtuals, fitting functions and pairs a local correlation method keeps
module mqc_czt_local_domains
   !! Turns localised orbitals into domains of whole atoms, and drops the pairs
   !! of orbitals too far apart to matter.
   !!
   !! - A projected atomic orbital `u` belongs to orbital `i` when their
   !!   differential overlap `sqrt(int |i|^2 |u|^2)` exceeds a threshold, and
   !!   it brings the rest of its atom's with it.
   !! - A fitting atom belongs to `i` when the magnitude of `i`'s Mulliken
   !!   population there exceeds another.
   !! - A pair is dropped when its orbitals' own differential overlap and its
   !!   energy from the dipole-dipole interaction are both small, and that
   !!   energy is kept in place of the correlation left out.
   !!
   !! A threshold of zero keeps everything it governs.
   use pic_types, only: dp
   use pic_blas_interfaces, only: pic_gemm
   use mqc_error, only: error_t
   use mqc_czt_integrals, only: czt_molecule_t, atom_ao_blocks
   use mqc_czt_ao, only: shell_extents, block_significant_aos, eval_ao_block
   use mqc_czt_multipole, only: multipole_matrices
   use mqc_czt_pao, only: pao_set_t, domain_orbitals
   use mqc_dft_grid, only: dft_grid_t, build_dft_grid
   use mqc_dft_prune, only: PRUNE_NONE
   implicit none
   private

   public :: local_domains_t
   public :: domain_thresholds_t
   public :: build_local_domains
   public :: differential_overlaps
   public :: dipole_pair_energy
   public :: atoms_to_functions

   ! The overlap integrals only decide which side of a threshold an orbital
   ! falls on, so the grid is far smaller than one an energy is taken from.
   integer, parameter :: OVERLAP_RADIAL = 25
   integer, parameter :: OVERLAP_ANGULAR = 50
   integer, parameter :: OVERLAP_BLOCK = 128
      !! Grid points handled together
   real(dp), parameter :: AO_TOLERANCE = 1.0e-9_dp
      !! Basis functions below this over a whole block of points are left out
   real(dp), parameter :: ORBITAL_TOLERANCE = 1.0e-7_dp
      !! And orbitals

   type :: domain_thresholds_t
      !! What decides a domain, all pure numbers but the last
      real(dp) :: virtual_overlap = 0.0_dp   !! Orbital with projected atomic orbital
      real(dp) :: fitting_charge = 0.0_dp    !! Mulliken population, electrons per spin
      real(dp) :: pair_overlap = 0.0_dp      !! Orbital with orbital
      real(dp) :: pair_energy = 0.0_dp       !! Dipole-dipole estimate, hartree
   end type domain_thresholds_t

   type :: local_domains_t
      !! The domains of every localised orbital and the pairs that survive
      integer :: n_pairs = 0
      integer, allocatable :: pair_i(:), pair_j(:)
         !! (n_pairs), 1-based orbitals with `pair_i >= pair_j`
      logical, allocatable :: virtual_atoms(:, :)   !! (natm, n_occ)
      logical, allocatable :: fitting_atoms(:, :)   !! (natm, n_occ)
      integer :: n_dropped = 0
      real(dp) :: dropped_energy = 0.0_dp
         !! The dipole-dipole energy of the dropped pairs, hartree, each
         !! counted for both orders of its orbitals
   contains
      procedure :: destroy => domains_destroy
   end type local_domains_t

contains

   subroutine build_local_domains(mol, aux_atoms_used, orbitals, fock_occ, s_ao, paos, &
                                  thresholds, domains, error)
      !! Every orbital's domains, and the list of pairs to correlate
      type(czt_molecule_t), intent(in) :: mol
      logical, intent(in) :: aux_atoms_used(:)   !! (natm) atoms with fitting functions
      real(dp), intent(in) :: orbitals(:, :)     !! (nao, n_occ), localised
      real(dp), intent(in) :: fock_occ(:, :)     !! (n_occ, n_occ), hartree
      real(dp), intent(in) :: s_ao(:, :)         !! (nao, nao)
      type(pao_set_t), intent(in) :: paos
      type(domain_thresholds_t), intent(in) :: thresholds
      type(local_domains_t), intent(out) :: domains
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: with_pao(:, :), with_orbital(:, :)
      integer, allocatable :: ao_first(:), ao_count(:)
      integer :: n_occ, i, iatom, u
      logical :: need_overlaps

      n_occ = size(orbitals, 2)
      allocate (ao_first(mol%natm), ao_count(mol%natm))
      call atom_ao_blocks(mol, ao_first, ao_count)

      need_overlaps = thresholds%virtual_overlap > 0.0_dp .or. &
                      (thresholds%pair_overlap > 0.0_dp .and. thresholds%pair_energy > 0.0_dp)
      if (need_overlaps) then
         call differential_overlaps(mol, orbitals, paos%coeff, with_pao, with_orbital, error)
         if (error%has_error()) return
      end if

      allocate (domains%virtual_atoms(mol%natm, n_occ), domains%fitting_atoms(mol%natm, n_occ))
      if (thresholds%virtual_overlap > 0.0_dp) then
         do i = 1, n_occ
            do iatom = 1, mol%natm
               domains%virtual_atoms(iatom, i) = &
                  any(with_pao(i, ao_first(iatom) + 1:ao_first(iatom) + ao_count(iatom)) &
                      > thresholds%virtual_overlap)
            end do
         end do
      else
         ! An atom with no basis functions has no projected ones either.
         do i = 1, n_occ
            domains%virtual_atoms(:, i) = ao_count > 0
         end do
      end if
      if (allocated(with_pao)) deallocate (with_pao)

      if (thresholds%fitting_charge > 0.0_dp) then
         call fitting_domains()
      else
         do i = 1, n_occ
            domains%fitting_atoms(:, i) = aux_atoms_used
         end do
      end if

      ! An orbital that reaches nothing at all keeps the atom it is largest on,
      ! so no pair is left without a virtual space or a fitting set.
      do i = 1, n_occ
         u = maxloc(abs(orbitals(:, i)), dim=1)
         do iatom = 1, mol%natm
            if (u <= ao_first(iatom) .or. u > ao_first(iatom) + ao_count(iatom)) cycle
            if (.not. any(domains%virtual_atoms(:, i))) domains%virtual_atoms(iatom, i) = .true.
            if (.not. any(domains%fitting_atoms(:, i))) domains%fitting_atoms(iatom, i) = .true.
         end do
      end do

      call choose_pairs(mol, orbitals, fock_occ, paos, thresholds, with_orbital, domains, error)

   contains

      subroutine fitting_domains()
         !! The atoms each orbital's Mulliken population reaches
         real(dp), allocatable :: sc(:, :)
         real(dp) :: population

         allocate (sc(mol%nao, n_occ))
         call pic_gemm(s_ao, orbitals, sc)
         do i = 1, n_occ
            do iatom = 1, mol%natm
               population = sum(orbitals(ao_first(iatom) + 1:ao_first(iatom) + ao_count(iatom), i) &
                                *sc(ao_first(iatom) + 1:ao_first(iatom) + ao_count(iatom), i))
               domains%fitting_atoms(iatom, i) = aux_atoms_used(iatom) .and. &
                                                 abs(population) > thresholds%fitting_charge
            end do
         end do
      end subroutine fitting_domains

   end subroutine build_local_domains

   subroutine choose_pairs(mol, orbitals, fock_occ, paos, thresholds, with_orbital, domains, error)
      !! Drop the pairs whose overlap and dipole energy are both negligible
      type(czt_molecule_t), intent(in) :: mol
      real(dp), intent(in) :: orbitals(:, :), fock_occ(:, :)
      type(pao_set_t), intent(in) :: paos
      type(domain_thresholds_t), intent(in) :: thresholds
      real(dp), allocatable, intent(in) :: with_orbital(:, :)
         !! (n_occ, n_occ), allocated only when pairs are to be screened
      type(local_domains_t), intent(inout) :: domains
      type(error_t), intent(inout) :: error

      type :: transition_t
         !! One orbital's semicanonical excitations and their dipoles
         real(dp), allocatable :: eps(:)          !! (n), virtual energies, hartree
         real(dp), allocatable :: dipole(:, :)    !! (n, 3), `<i|r|a>`, atomic units
      end type transition_t

      type(transition_t), allocatable :: excitation(:)
      type(error_t), allocatable :: orbital_error(:)
      real(dp), allocatable :: dip(:, :, :), work(:, :), io(:, :), iu(:, :, :), x(:, :)
      real(dp), allocatable :: centre(:, :), estimate(:, :)
      integer, allocatable :: list(:)
      logical, allocatable :: keep(:, :)
      integer :: n_occ, i, j, k, p
      logical :: screening

      n_occ = size(orbitals, 2)
      allocate (keep(n_occ, n_occ), source=.true.)
      screening = thresholds%pair_overlap > 0.0_dp .and. thresholds%pair_energy > 0.0_dp
      if (screening) then
         call multipole_matrices(mol, [0.0_dp, 0.0_dp, 0.0_dp], 1, dip, error)
         if (error%has_error()) return
         allocate (work(mol%nao, n_occ), io(n_occ, n_occ), iu(mol%nao, n_occ, 3), centre(3, n_occ))
         do k = 1, 3
            call pic_gemm(dip(:, :, k), orbitals, work)
            call pic_gemm(orbitals, work, io, transa="T")
            call pic_gemm(paos%coeff, work, iu(:, :, k), transa="T")
            do i = 1, n_occ
               centre(k, i) = io(i, i)
            end do
         end do
         deallocate (dip, work, io)

         allocate (excitation(n_occ), orbital_error(n_occ), estimate(n_occ, n_occ))
         estimate = 0.0_dp
         !$omp parallel default(none) &
         !$omp    shared(mol, paos, domains, iu, excitation, orbital_error, n_occ, thresholds, &
         !$omp           with_orbital, fock_occ, centre, estimate, keep) &
         !$omp    private(i, j, k, list, x)
         !$omp do schedule(dynamic)
         do i = 1, n_occ
            call atoms_to_functions(mol, domains%virtual_atoms(:, i), list)
            call domain_orbitals(paos, list, x, excitation(i)%eps, orbital_error(i))
            if (orbital_error(i)%has_error()) cycle
            allocate (excitation(i)%dipole(size(x, 2), 3))
            do k = 1, 3
               excitation(i)%dipole(:, k) = matmul(iu(list, i, k), x)
            end do
         end do
         !$omp end do
         !$omp do schedule(dynamic)
         do i = 1, n_occ
            if (orbital_error(i)%has_error()) cycle
            do j = 1, i - 1
               if (orbital_error(j)%has_error()) cycle
               if (with_orbital(i, j) >= thresholds%pair_overlap) cycle
               estimate(i, j) = dipole_pair_energy( &
                                centre(:, i) - centre(:, j), excitation(i)%dipole, &
                                excitation(j)%dipole, excitation(i)%eps - fock_occ(i, i), &
                                excitation(j)%eps - fock_occ(j, j))
               keep(i, j) = abs(estimate(i, j)) >= thresholds%pair_energy
            end do
         end do
         !$omp end do
         !$omp end parallel
         do i = 1, n_occ
            if (orbital_error(i)%has_error()) then
               error = orbital_error(i)
               return
            end if
         end do
      end if

      do i = 1, n_occ
         domains%n_pairs = domains%n_pairs + count(keep(i, 1:i))
      end do
      allocate (domains%pair_i(domains%n_pairs), domains%pair_j(domains%n_pairs))
      p = 0
      do i = 1, n_occ
         do j = 1, i
            if (keep(i, j)) then
               p = p + 1
               domains%pair_i(p) = i
               domains%pair_j(p) = j
            else
               domains%n_dropped = domains%n_dropped + 1
               domains%dropped_energy = domains%dropped_energy + estimate(i, j)
            end if
         end do
      end do
   end subroutine choose_pairs

   pure function dipole_pair_energy(separation, dipole_i, dipole_j, gap_i, gap_j) result(energy)
      !! The leading long-range correlation energy of two orbitals, hartree
      !!
      !!     -4/R^6 sum_ab [d_a.d_b - 3 (d_a.R^)(d_b.R^)]^2 / (gap_a + gap_b)
      !!
      !! `(ia|jb)` replaced by the interaction of two dipoles, its exchange
      !! partner by nothing. Counts the pair for both orders of its orbitals.
      !! Half of it is opposite-spin and half same-spin: without exchange the
      !! two components are the same sum.
      real(dp), intent(in) :: separation(3)                  !! Bohr
      real(dp), intent(in) :: dipole_i(:, :), dipole_j(:, :)
         !! (n, 3), transition dipoles `<i|r|a>`, atomic units
      real(dp), intent(in) :: gap_i(:), gap_j(:)
         !! (n), `e_a - f_ii`, hartree
      real(dp) :: energy

      real(dp) :: unit(3)
      real(dp) :: r, along_b, coupling
      integer :: a, b

      r = norm2(separation)
      unit = separation/r
      energy = 0.0_dp
      do b = 1, size(gap_j)
         along_b = dot_product(dipole_j(b, :), unit)
         do a = 1, size(gap_i)
            coupling = dipole_i(a, 1)*(dipole_j(b, 1) - 3.0_dp*along_b*unit(1)) &
                       + dipole_i(a, 2)*(dipole_j(b, 2) - 3.0_dp*along_b*unit(2)) &
                       + dipole_i(a, 3)*(dipole_j(b, 3) - 3.0_dp*along_b*unit(3))
            energy = energy + coupling*coupling/(gap_i(a) + gap_j(b))
         end do
      end do
      energy = -4.0_dp*energy/r**6
   end function dipole_pair_energy

   subroutine differential_overlaps(mol, orbitals, pao_coeff, with_pao, with_orbital, error)
      !! `sqrt(int |i|^2 |u|^2)` for every orbital with every PAO, and with every orbital
      type(czt_molecule_t), intent(in) :: mol
      real(dp), intent(in) :: orbitals(:, :)    !! (nao, n_occ)
      real(dp), intent(in) :: pao_coeff(:, :)   !! (nao, nao)
      real(dp), allocatable, intent(out) :: with_pao(:, :)       !! (n_occ, nao)
      real(dp), allocatable, intent(out) :: with_orbital(:, :)   !! (n_occ, n_occ)
      type(error_t), intent(inout) :: error

      type(dft_grid_t) :: grid
      type(error_t) :: block_error
      real(dp), allocatable :: radius(:), ao(:, :), phi(:, :), psi(:, :), weighted(:, :)
      real(dp), allocatable :: mine_pao(:, :), mine_orbital(:, :), corner(:, :)
      integer, allocatable :: ao_list(:), ao_offset(:), near_orbital(:), near_pao(:)
      logical, allocatable :: shell_mask(:)
      real(dp) :: largest
      integer :: n_occ, n_blocks, ib, g0, g1, n_sig, i, u, n_i, n_u

      n_occ = size(orbitals, 2)
      call build_dft_grid(mol%coords, mol%atomic_numbers, grid, error, n_radial=OVERLAP_RADIAL, &
                          n_angular=OVERLAP_ANGULAR, prune=PRUNE_NONE)
      if (error%has_error()) return
      call shell_extents(mol, AO_TOLERANCE, radius)
      allocate (with_pao(n_occ, mol%nao), with_orbital(n_occ, n_occ), source=0.0_dp)
      n_blocks = (grid%n_points + OVERLAP_BLOCK - 1)/OVERLAP_BLOCK

      !$omp parallel default(none) &
      !$omp    shared(mol, orbitals, pao_coeff, grid, radius, with_pao, with_orbital, n_blocks, &
      !$omp           n_occ, error) &
      !$omp    private(ib, g0, g1, n_sig, i, u, n_i, n_u, ao, phi, psi, weighted, mine_pao, &
      !$omp            mine_orbital, corner, ao_list, ao_offset, near_orbital, near_pao, &
      !$omp            shell_mask, largest, block_error)
      call block_error%clear()
      allocate (mine_pao(n_occ, mol%nao), mine_orbital(n_occ, n_occ), source=0.0_dp)
      allocate (ao_list(mol%nao), ao_offset(mol%nbas), shell_mask(mol%nbas))
      allocate (near_orbital(n_occ), near_pao(mol%nao))
      !$omp do schedule(dynamic)
      do ib = 1, n_blocks
         if (block_error%has_error()) cycle
         g0 = (ib - 1)*OVERLAP_BLOCK + 1
         g1 = min(ib*OVERLAP_BLOCK, grid%n_points)
         call block_significant_aos(mol, grid%coords(:, g0:g1), radius, shell_mask, ao_list, &
                                    ao_offset, n_sig)
         if (n_sig == 0) cycle
         call eval_ao_block(mol, grid%coords(:, g0:g1), ao, block_error, shell_mask=shell_mask, &
                            ao_offset=ao_offset, n_ao_out=n_sig)
         if (block_error%has_error()) cycle

         allocate (phi(g1 - g0 + 1, n_occ))
         call pic_gemm(ao, orbitals(ao_list(1:n_sig), :), phi)
         n_i = 0
         do i = 1, n_occ
            if (maxval(abs(phi(:, i))) < ORBITAL_TOLERANCE) cycle
            n_i = n_i + 1
            near_orbital(n_i) = i
            phi(:, n_i) = phi(:, i)**2
         end do
         if (n_i == 0) then
            deallocate (phi)
            cycle
         end if
         allocate (weighted(g1 - g0 + 1, n_i))
         do i = 1, n_i
            weighted(:, i) = grid%weights(g0:g1)*phi(:, i)
         end do
         allocate (corner(n_i, n_i))
         call pic_gemm(weighted, phi(:, 1:n_i), corner, transa="T")
         mine_orbital(near_orbital(1:n_i), near_orbital(1:n_i)) = &
            mine_orbital(near_orbital(1:n_i), near_orbital(1:n_i)) + corner
         deallocate (corner, phi)

         ! A bound on the PAO over the block, so the ones nowhere near it are
         ! not evaluated.
         largest = maxval(abs(ao))
         n_u = 0
         do u = 1, mol%nao
            if (largest*sum(abs(pao_coeff(ao_list(1:n_sig), u))) < ORBITAL_TOLERANCE) cycle
            n_u = n_u + 1
            near_pao(n_u) = u
         end do
         allocate (psi(g1 - g0 + 1, n_u), corner(n_i, n_u))
         call pic_gemm(ao, pao_coeff(ao_list(1:n_sig), near_pao(1:n_u)), psi)
         psi = psi**2
         call pic_gemm(weighted, psi, corner, transa="T")
         mine_pao(near_orbital(1:n_i), near_pao(1:n_u)) = &
            mine_pao(near_orbital(1:n_i), near_pao(1:n_u)) + corner
         deallocate (weighted, psi, corner)
      end do
      !$omp end do
      !$omp critical (differential_overlap_sum)
      with_pao = with_pao + mine_pao
      with_orbital = with_orbital + mine_orbital
      if (block_error%has_error()) error = block_error
      !$omp end critical (differential_overlap_sum)
      !$omp end parallel
      call grid%destroy()
      if (error%has_error()) return

      with_pao = sqrt(max(with_pao, 0.0_dp))
      with_orbital = sqrt(max(with_orbital, 0.0_dp))
   end subroutine differential_overlaps

   subroutine atoms_to_functions(mol, atoms, list)
      !! The basis functions of a set of atoms, 1-based and ascending
      type(czt_molecule_t), intent(in) :: mol
      logical, intent(in) :: atoms(:)   !! (natm)
      integer, allocatable, intent(out) :: list(:)

      integer, allocatable :: first(:), counts(:)
      integer :: iatom, i, n

      allocate (first(mol%natm), counts(mol%natm))
      call atom_ao_blocks(mol, first, counts)
      allocate (list(sum(counts, mask=atoms)))
      n = 0
      do iatom = 1, mol%natm
         if (.not. atoms(iatom)) cycle
         do i = 1, counts(iatom)
            n = n + 1
            list(n) = first(iatom) + i
         end do
      end do
   end subroutine atoms_to_functions

   subroutine domains_destroy(this)
      !! Release the pair list and the domains
      class(local_domains_t), intent(inout) :: this

      if (allocated(this%pair_i)) deallocate (this%pair_i)
      if (allocated(this%pair_j)) deallocate (this%pair_j)
      if (allocated(this%virtual_atoms)) deallocate (this%virtual_atoms)
      if (allocated(this%fitting_atoms)) deallocate (this%fitting_atoms)
      this%n_pairs = 0
      this%n_dropped = 0
      this%dropped_energy = 0.0_dp
   end subroutine domains_destroy

end module mqc_czt_local_domains
