!! Closed-shell MP2 with domains of localised pair natural orbitals
module mqc_czt_dlpno_mp2
   !! DLPNO-MP2: the correlation energy as a sum over pairs of localised
   !! orbitals, each with a virtual space and a fitting set of its own.
   !!
   !!     localise the occupied orbitals           Boys or intrinsic bond orbitals
   !!     projected atomic orbitals, domains       `mqc_czt_pao`, `mqc_czt_local_domains`
   !!     (iu|P) where some pair needs it          `mqc_czt_sparse_df`
   !!     per pair: fit, semicanonical amplitudes, natural orbitals   `mqc_czt_pno`
   !!     iterate the coupled amplitudes           `mqc_czt_lmp2`
   !!
   !! With every threshold at zero this is `run_czt_ri_mp2` by another road:
   !! the same fitted integrals and the same energy, whatever the localisation.
   !!
   !! The spin components are kept apart throughout, so a spin-scaled total or
   !! a double hybrid's second-order term is formed as it is from canonical MP2.
   !! The energy left out by truncation enters each component: exactly for the
   !! natural orbitals' estimate, and half to each for a distant pair, whose
   !! exchange part vanishes with distance.
   use pic_types, only: dp, int64, int_index
   use pic_sorting, only: sort_index
   use pic_blas_interfaces, only: pic_gemm
   use pic_logger, only: logger => global_logger
   use mqc_error, only: error_t, ERROR_VALIDATION
   use mqc_local_correlation, only: local_correlation_t
   use mqc_program_limits, only: MAX_LINE_LENGTH
   use mqc_timing, only: timing_report_t
   use mqc_czt_integrals, only: czt_molecule_t, two_centre
   use mqc_czt_mp2, only: mp2_result_t
   use mqc_czt_localize, only: boys_localize
   use mqc_czt_iao, only: build_iao, ibo_localize
   use mqc_czt_pao, only: pao_set_t, build_paos, domain_orbitals
   use mqc_czt_lmp2, only: local_pair_t, lmp2_controls_t, lmp2_result_t, solve_lmp2
   use mqc_czt_pno, only: build_pair_pnos
   use mqc_czt_local_domains, only: local_domains_t, domain_thresholds_t, build_local_domains, &
                                    atoms_to_functions
   use mqc_czt_sparse_df, only: sparse_integrals_t, local_metric_t, build_sparse_integrals
   implicit none
   private

   public :: dlpno_reference_t
   public :: dlpno_detail_t
   public :: run_czt_dlpno_mp2

   integer, parameter :: BOYS_SWEEPS = 1000
      !! Jacobi sweeps allowed before the localisation is reported unconverged
   integer, parameter :: BATCH_PAIRS = 8
      !! Most pairs of equal domains one thread takes at once
   real(dp), parameter :: CORE_PNO_SCALE = 1.0e-2_dp
      !! Factor on the natural-orbital threshold of a pair with a core orbital,
      !! whose correlation is spread over natural orbitals of low occupation

   type :: dlpno_reference_t
      !! The closed-shell determinant to correlate
      real(dp), allocatable :: coeff(:, :)   !! (nao, n_mo), canonical
      real(dp), allocatable :: eps(:)        !! (n_mo), hartree
      integer :: n_occ = 0                   !! Doubly occupied orbitals
      integer :: n_frozen = 0                !! Lowest orbitals left uncorrelated
      integer :: n_core = 0
         !! Lowest orbitals that are core, frozen or not. Correlated core and
         !! valence orbitals are localised apart from one another.
      real(dp) :: scf_energy = 0.0_dp
   end type dlpno_reference_t

   type :: dlpno_detail_t
      !! What the approximations came to
      integer :: n_pairs = 0          !! Pairs correlated
      integer :: n_dropped = 0        !! Pairs left to the dipole estimate
      real(dp) :: mean_pnos = 0.0_dp      !! Natural orbitals per pair
      real(dp) :: mean_paos = 0.0_dp      !! Projected atomic orbitals per pair
      real(dp) :: mean_fitting = 0.0_dp   !! Fitting functions per pair
      real(dp) :: pno_correction = 0.0_dp      !! Hartree, inside the total
      real(dp) :: dropped_energy = 0.0_dp      !! Hartree, inside the total
      integer :: iterations = 0
      real(dp) :: residual = 0.0_dp            !! Largest, hartree
      real(dp) :: integral_megabytes = 0.0_dp  !! Stored three-centre integrals
      logical :: localization_converged = .true.
   end type dlpno_detail_t

   type :: pair_workspace_t
      !! What one thread keeps from a pair to the next with the same domains
      logical, allocatable :: virtual(:)   !! (natm), the atoms `x` is for
      integer, allocatable :: list(:)      !! Their PAOs
      real(dp), allocatable :: x(:, :)     !! (size(list), n), orthonormal over them
      real(dp), allocatable :: eps(:)      !! (n), hartree
      type(local_metric_t) :: fit
   end type pair_workspace_t

contains

   subroutine run_czt_dlpno_mp2(mol, aux, reference, settings, result, error, detail)
      !! The local MP2 energy of a closed-shell determinant
      type(czt_molecule_t), intent(in) :: mol
      type(czt_molecule_t), intent(in) :: aux   !! Correlation fitting basis, same atoms
      type(dlpno_reference_t), intent(in) :: reference
      type(local_correlation_t), intent(in) :: settings
      type(mp2_result_t), intent(out) :: result
      type(error_t), intent(inout) :: error
      type(dlpno_detail_t), intent(out), optional :: detail

      type(dlpno_detail_t) :: info
      type(pao_set_t) :: paos
      type(local_domains_t) :: domains
      type(sparse_integrals_t) :: ints
      type(local_pair_t), allocatable :: pairs(:)
      type(lmp2_result_t) :: solved
      type(timing_report_t) :: clk
      real(dp), allocatable :: s_ao(:, :), orbitals(:, :), fock_occ(:, :), metric(:, :)
      real(dp) :: os_correction, ss_correction
      integer :: n_o, n_v

      call check_request(mol, aux, reference, settings, error)
      if (error%has_error()) return
      n_o = reference%n_occ - reference%n_frozen
      n_v = size(reference%coeff, 2) - reference%n_occ

      call clk%start()
      call clk%begin("localisation")
      call mol%overlap(s_ao)
      call localise(mol, reference, settings%localization, s_ao, orbitals, fock_occ, &
                    info%localization_converged, error)
      if (error%has_error()) return
      call clk%lap()

      call clk%begin("PAOs and domains")
      call build_paos(reference%coeff(:, reference%n_occ + 1:), &
                      reference%eps(reference%n_occ + 1:), s_ao, paos)
      call find_domains(mol, aux, orbitals, fock_occ, s_ao, paos, settings, domains, error)
      if (error%has_error()) return
      deallocate (s_ao)
      call clk%lap()

      call clk%begin("(iu|P) integrals")
      call two_centre(aux, metric)
      call build_sparse_integrals(mol, aux, orbitals, paos%coeff, domains, metric, &
                                  settings%integral_threshold, ints)
      info%integral_megabytes = real(ints%bytes(), dp)/1.0e6_dp
      call clk%lap()

      call clk%begin("pair natural orbitals")
      call make_pairs(mol, paos, domains, ints, metric, fock_occ, &
                      reference%n_core - reference%n_frozen, settings%pno_threshold, pairs, &
                      os_correction, ss_correction, info, error)
      if (error%has_error()) return
      call ints%destroy()
      deallocate (metric)
      call clk%lap()

      call clk%begin("local MP2 iterations")
      call solve_lmp2(pairs, fock_occ, paos%overlap, &
                      lmp2_controls_t(fock_threshold=settings%fock_threshold, &
                                      tolerance=settings%convergence, &
                                      max_iter=settings%max_iter, verbose=.true.), &
                      solved, error)
      if (error%has_error()) return
      call clk%lap()

      info%n_pairs = domains%n_pairs
      info%n_dropped = domains%n_dropped
      info%dropped_energy = domains%dropped_energy
      info%pno_correction = os_correction + ss_correction
      info%iterations = solved%iterations
      info%residual = solved%residual

      result%opposite_spin = solved%opposite_spin + os_correction + 0.5_dp*domains%dropped_energy
      result%same_spin = solved%same_spin + ss_correction + 0.5_dp*domains%dropped_energy
      result%correlation = result%opposite_spin + result%same_spin
      result%scf_energy = reference%scf_energy
      result%total = reference%scf_energy + result%correlation
      result%n_frozen = reference%n_frozen
      result%n_occupied = n_o
      result%n_virtual = n_v
      call report(settings, info, result)
      call clk%finish()
      call clk%report("DLPNO-MP2")
      if (present(detail)) detail = info
   end subroutine run_czt_dlpno_mp2

   subroutine check_request(mol, aux, reference, settings, error)
      !! Refuse what this has no equations or no integrals for
      type(czt_molecule_t), intent(in) :: mol, aux
      type(dlpno_reference_t), intent(in) :: reference
      type(local_correlation_t), intent(in) :: settings
      type(error_t), intent(inout) :: error

      call settings%validate(error)
      if (error%has_error()) return
      if (reference%n_frozen < 0 .or. reference%n_frozen >= reference%n_occ) then
         call error%set(ERROR_VALIDATION, "DLPNO-MP2: the frozen core must leave at "// &
                        "least one occupied orbital to correlate")
      else if (size(reference%coeff, 2) <= reference%n_occ) then
         call error%set(ERROR_VALIDATION, "DLPNO-MP2: no virtual orbitals")
      else if (mol%natm /= aux%natm) then
         call error%set(ERROR_VALIDATION, "DLPNO-MP2: the fitting basis is on a different "// &
                        "set of atoms from the orbital basis")
      else if (mol%cartesian .neqv. aux%cartesian) then
         ! All three centres of a fitting integral are built in the orbital
         ! basis's form, into a block sized by the fitting basis's own.
         call error%set(ERROR_VALIDATION, "DLPNO-MP2: the orbital basis is "// &
                        merge("Cartesian", "spherical", mol%cartesian)// &
                        " and the auxiliary basis is "// &
                        merge("Cartesian", "spherical", aux%cartesian)// &
                        ". The two must agree; choose an auxiliary basis of the same kind.")
      end if
   end subroutine check_request

   subroutine localise(mol, reference, scheme, s_ao, orbitals, fock_occ, converged, error)
      !! The correlated occupied orbitals, localised, and their Fock matrix
      type(czt_molecule_t), intent(in) :: mol
      type(dlpno_reference_t), intent(in) :: reference
      character(len=*), intent(in) :: scheme            !! `boys` or `ibo`
      real(dp), intent(in) :: s_ao(:, :)
      real(dp), allocatable, intent(out) :: orbitals(:, :)   !! (nao, n_o)
      real(dp), allocatable, intent(out) :: fock_occ(:, :)   !! (n_o, n_o), hartree
      logical, intent(out) :: converged
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: iao(:, :), part(:, :), sc(:, :), u(:, :), eu(:, :)
      integer, allocatable :: owner(:)
      integer :: nao, n_o, first, split, i

      nao = mol%nao
      n_o = reference%n_occ - reference%n_frozen
      converged = .true.
      ! The intrinsic atomic orbitals are those of the whole determinant, frozen
      ! orbitals included: that is the space they are built to hold.
      if (scheme == "ibo") then
         call build_iao(mol, reference%coeff(:, 1:reference%n_occ), iao, owner, error)
         if (error%has_error()) return
      end if

      allocate (orbitals(nao, n_o))
      first = reference%n_frozen + 1
      split = max(reference%n_frozen, min(reference%n_core, reference%n_occ))
      if (split >= first) call localise_block(first, split)
      if (error%has_error()) return
      if (reference%n_occ > split) call localise_block(split + 1, reference%n_occ)
      if (error%has_error()) return

      ! U = C^t S L, and with it the Fock matrix from the orbital energies, which
      ! holds for a Kohn-Sham reference as for a Hartree-Fock one.
      allocate (sc(nao, n_o), u(n_o, n_o), eu(n_o, n_o), fock_occ(n_o, n_o))
      call pic_gemm(s_ao, orbitals, sc)
      call pic_gemm(reference%coeff(:, first:reference%n_occ), sc, u, transa="T")
      do i = 1, n_o
         eu(:, i) = reference%eps(first:reference%n_occ)*u(:, i)
      end do
      call pic_gemm(u, eu, fock_occ, transa="T")
      ! Symmetric to the bit: the amplitude equations compare each triangle with
      ! a threshold, and a coupling seen from one side only has no partner.
      fock_occ = 0.5_dp*(fock_occ + transpose(fock_occ))

   contains

      subroutine localise_block(from, to)
         !! Localise canonical orbitals `from` to `to` among themselves
         integer, intent(in) :: from, to

         real(dp), allocatable :: centroids(:, :)
         character(len=MAX_LINE_LENGTH) :: line
         integer :: sweeps

         if (scheme == "ibo") then
            call ibo_localize(mol, reference%coeff(:, from:to), iao, owner, part, error)
         else
            call boys_localize(mol, reference%coeff(:, from:to), to - from + 1, part, centroids, &
                               error, max_sweeps=BOYS_SWEEPS, sweeps_taken=sweeps)
            if (sweeps >= BOYS_SWEEPS .and. .not. error%has_error()) then
               converged = .false.
               write (line, "(a,i0,a)") "DLPNO-MP2: the Boys localisation did not converge in ", &
                  BOYS_SWEEPS, " sweeps. The orbitals still span the occupied space, but the"
               call logger%warning(trim(line))
               call logger%warning("  domains, and so the truncated energy, depend on where "// &
                                   "they stopped; keywords.correlation.local.localization ibo "// &
                                   "is an alternative")
            end if
         end if
         if (error%has_error()) return
         orbitals(:, from - first + 1:to - first + 1) = part
      end subroutine localise_block

   end subroutine localise

   subroutine find_domains(mol, aux, orbitals, fock_occ, s_ao, paos, settings, domains, error)
      !! Domains and pairs under the thresholds a deck set
      type(czt_molecule_t), intent(in) :: mol, aux
      real(dp), intent(in) :: orbitals(:, :), fock_occ(:, :), s_ao(:, :)
      type(pao_set_t), intent(in) :: paos
      type(local_correlation_t), intent(in) :: settings
      type(local_domains_t), intent(out) :: domains
      type(error_t), intent(inout) :: error

      logical, allocatable :: fits(:), one(:)
      integer, allocatable :: list(:)
      integer :: iatom

      allocate (fits(mol%natm), one(mol%natm))
      do iatom = 1, mol%natm
         one = .false.
         one(iatom) = .true.
         call atoms_to_functions(aux, one, list)
         fits(iatom) = size(list) > 0
      end do
      call build_local_domains(mol, fits, orbitals, fock_occ, s_ao, paos, &
                               domain_thresholds_t(virtual_overlap=settings%domain_threshold, &
                                                   fitting_charge=settings%fitting_threshold, &
                                                   pair_overlap=settings%pair_overlap_threshold, &
                                                   pair_energy=settings%pair_threshold), &
                               domains, error)
   end subroutine find_domains

   subroutine make_pairs(mol, paos, domains, ints, metric, fock_occ, n_core, pno_threshold, pairs, &
                         os_correction, ss_correction, info, error)
      !! Every pair's integrals, natural orbitals and first amplitudes
      type(czt_molecule_t), intent(in) :: mol
      type(pao_set_t), intent(in) :: paos
      type(local_domains_t), intent(in) :: domains
      type(sparse_integrals_t), intent(in) :: ints
      real(dp), intent(in) :: metric(:, :), fock_occ(:, :)
      integer, intent(in) :: n_core
         !! Localised orbitals that are core, the first ones; none when zero or less
      real(dp), intent(in) :: pno_threshold
      type(local_pair_t), allocatable, intent(out) :: pairs(:)
      real(dp), intent(out) :: os_correction, ss_correction   !! Hartree
      type(dlpno_detail_t), intent(inout) :: info
      type(error_t), intent(inout) :: error

      type(pair_workspace_t) :: held
      type(error_t) :: pair_error
      real(dp), allocatable :: os(:), ss(:)
      integer, allocatable :: n_fit(:), first(:)
      integer(int_index), allocatable :: order(:)
      real(dp) :: threshold
      integer :: p, ibatch, at

      call group_by_domain(domains, order, first)
      allocate (pairs(domains%n_pairs), os(domains%n_pairs), ss(domains%n_pairs))
      allocate (n_fit(domains%n_pairs), source=0)
      os = 0.0_dp
      ss = 0.0_dp

      !$omp parallel default(none) &
      !$omp    shared(mol, paos, domains, ints, metric, fock_occ, n_core, pno_threshold, pairs, &
      !$omp           os, ss, n_fit, error, order, first) &
      !$omp    private(p, ibatch, at, held, pair_error, threshold)
      call pair_error%clear()
      !$omp do schedule(dynamic)
      do ibatch = 1, size(first) - 1
         do at = first(ibatch), first(ibatch + 1) - 1
            if (pair_error%has_error()) cycle
            p = int(order(at))
            pairs(p)%i = domains%pair_i(p)
            pairs(p)%j = domains%pair_j(p)
            threshold = pno_threshold
            if (min(pairs(p)%i, pairs(p)%j) <= n_core) threshold = threshold*CORE_PNO_SCALE
            call make_pair(mol, paos, domains, ints, metric, fock_occ, threshold, held, &
                           pairs(p), n_fit(p), os(p), ss(p), pair_error)
         end do
      end do
      !$omp end do
      if (pair_error%has_error()) then
         !$omp critical (dlpno_pair_failed)
         error = pair_error
         !$omp end critical (dlpno_pair_failed)
      end if
      !$omp end parallel
      if (error%has_error()) return

      os_correction = sum(os)
      ss_correction = sum(ss)
      info%mean_fitting = sum(real(n_fit, dp))/real(domains%n_pairs, dp)
      do p = 1, domains%n_pairs
         info%mean_pnos = info%mean_pnos + real(pairs(p)%n_virtual, dp)
         info%mean_paos = info%mean_paos + real(size(pairs(p)%domain), dp)
      end do
      info%mean_pnos = info%mean_pnos/real(domains%n_pairs, dp)
      info%mean_paos = info%mean_paos/real(domains%n_pairs, dp)
   end subroutine make_pairs

   subroutine make_pair(mol, paos, domains, ints, metric, fock_occ, threshold, held, pair, &
                        n_fit, os_correction, ss_correction, error)
      !! One pair's integrals, natural orbitals and first amplitudes
      type(czt_molecule_t), intent(in) :: mol
      type(pao_set_t), intent(in) :: paos
      type(local_domains_t), intent(in) :: domains
      type(sparse_integrals_t), intent(in) :: ints
      real(dp), intent(in) :: metric(:, :), fock_occ(:, :)
      real(dp), intent(in) :: threshold            !! On a natural orbital's occupation
      type(pair_workspace_t), intent(inout) :: held
      type(local_pair_t), intent(inout) :: pair    !! `i` and `j` are set
      integer, intent(out) :: n_fit                !! Fitting functions it took
      real(dp), intent(out) :: os_correction, ss_correction   !! Hartree
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: bi(:, :), bj(:, :), k(:, :)
      logical, allocatable :: fitting(:), virtual(:)
      logical :: same

      n_fit = 0
      os_correction = 0.0_dp
      ss_correction = 0.0_dp
      virtual = domains%virtual_atoms(:, pair%i) .or. domains%virtual_atoms(:, pair%j)
      fitting = domains%fitting_atoms(:, pair%i) .or. domains%fitting_atoms(:, pair%j)

      same = allocated(held%virtual)
      if (same) same = all(held%virtual .eqv. virtual)
      if (.not. same) then
         if (allocated(held%virtual)) deallocate (held%virtual)
         call atoms_to_functions(mol, virtual, held%list)
         call domain_orbitals(paos, held%list, held%x, held%eps, error)
         if (error%has_error()) return
         held%virtual = virtual
      end if
      call held%fit%prepare(metric, ints, fitting, error)
      if (error%has_error()) return

      allocate (k(size(held%eps), size(held%eps)))
      call fitted_block(ints, held%fit, pair%i, fitting, virtual, held%x, bi)
      if (pair%i == pair%j) then
         call pic_gemm(bi, bi, k, transa="T")
      else
         call fitted_block(ints, held%fit, pair%j, fitting, virtual, held%x, bj)
         call pic_gemm(bi, bj, k, transa="T")
      end if
      n_fit = size(bi, 1)
      pair%domain = held%list
      call build_pair_pnos(held%x, held%eps, k, fock_occ(pair%i, pair%i) &
                           + fock_occ(pair%j, pair%j), threshold, pair, os_correction, &
                           ss_correction, error)
   end subroutine make_pair

   subroutine group_by_domain(domains, order, first)
      !! Order the pairs so that those with equal domains follow one another
      !!
      !! Two orbitals with the same two domains are one class, and pairs of the
      !! same two classes have the same domains.
      type(local_domains_t), intent(in) :: domains
      integer(int_index), allocatable, intent(out) :: order(:)   !! (n_pairs)
      integer, allocatable, intent(out) :: first(:)
         !! Where each batch starts in `order`, with one more past the end. A
         !! batch has one set of domains and at most `BATCH_PAIRS` pairs.

      integer, allocatable :: class(:)
      integer(int64), allocatable :: key(:)
      integer :: n_occ, i, j, p, n, start

      n_occ = size(domains%virtual_atoms, 2)
      allocate (class(n_occ))
      do i = 1, n_occ
         class(i) = i
         do j = 1, i - 1
            if (any(domains%virtual_atoms(:, i) .neqv. domains%virtual_atoms(:, j))) cycle
            if (any(domains%fitting_atoms(:, i) .neqv. domains%fitting_atoms(:, j))) cycle
            class(i) = class(j)
            exit
         end do
      end do

      allocate (key(domains%n_pairs), order(domains%n_pairs), first(domains%n_pairs + 1))
      do p = 1, domains%n_pairs
         i = class(domains%pair_i(p))
         j = class(domains%pair_j(p))
         key(p) = int(max(i, j) - 1, int64)*int(n_occ, int64) + int(min(i, j), int64)
      end do
      order(1) = 1
      if (domains%n_pairs > 1) call sort_index(key, order)

      n = 0
      start = 1
      do p = 1, domains%n_pairs
         if (p > 1) then
            if (key(p) == key(p - 1) .and. p - start < BATCH_PAIRS) cycle
         end if
         n = n + 1
         first(n) = p
         start = p
      end do
      first(n + 1) = domains%n_pairs + 1
      first = first(1:n + 1)
   end subroutine group_by_domain

   subroutine fitted_block(ints, fit, orbital, fitting, virtual, x, b)
      !! `B` with `(ia|jb) = sum_P B_Pia B_Pjb`, `a` over one pair's orthonormal virtuals
      type(sparse_integrals_t), intent(in) :: ints
      type(local_metric_t), intent(in) :: fit
      integer, intent(in) :: orbital
      logical, intent(in) :: fitting(:), virtual(:)
      real(dp), intent(in) :: x(:, :)
      real(dp), allocatable, intent(out) :: b(:, :)   !! (fitting functions, n)

      real(dp), allocatable :: raw(:, :)

      call ints%gather(orbital, fitting, virtual, raw)
      allocate (b(size(raw, 1), size(x, 2)))
      call pic_gemm(raw, x, b)
      call fit%fit(b)
   end subroutine fitted_block

   subroutine report(settings, info, result)
      !! What was kept, what was left out, and the energy
      type(local_correlation_t), intent(in) :: settings
      type(dlpno_detail_t), intent(in) :: info
      type(mp2_result_t), intent(in) :: result

      character(len=MAX_LINE_LENGTH) :: line

      call logger%info("  DLPNO-MP2: "//trim(settings%accuracy)//" thresholds, "// &
                       trim(settings%localization)//" orbitals")
      write (line, "(a,3es10.1)") "    PNO, domain, fitting thresholds   ", &
         settings%pno_threshold, settings%domain_threshold, settings%fitting_threshold
      call logger%info(trim(line))
      write (line, "(a,i0,a,i0)") "    pairs correlated                  ", info%n_pairs, &
         ", left to the dipole estimate ", info%n_dropped
      call logger%info(trim(line))
      write (line, "(a,f0.1,a,f0.1,a,f0.1)") "    per pair                          ", &
         info%mean_pnos, " PNOs from ", info%mean_paos, " PAOs, fitted with ", info%mean_fitting
      call logger%info(trim(line))
      write (line, "(a,f0.1,a)") "    three-centre integrals held       ", &
         info%integral_megabytes, " MB"
      call logger%info(trim(line))
      write (line, "(a,f18.10)") "    PNO truncation correction   ", info%pno_correction
      call logger%info(trim(line))
      write (line, "(a,f18.10)") "    dropped pairs, dipole       ", info%dropped_energy
      call logger%info(trim(line))
      write (line, "(a,f18.10)") "    DLPNO-MP2 correlation       ", result%correlation
      call logger%info(trim(line))
   end subroutine report

end module mqc_czt_dlpno_mp2
