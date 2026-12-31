!! Strongly contracted NEVPT2 on a CASSCF or CASCI wave function
module mqc_czt_nevpt2
   !! Second-order n-electron valence state perturbation theory (Angeli,
   !! Cimiraglia, Evangelisti, Leininger and Malrieu, J. Chem. Phys. 114, 10252
   !! (2001)) in its strongly contracted form (Angeli, Cimiraglia and Malrieu,
   !! J. Chem. Phys. 117, 9138 (2002)).
   !!
   !! The zeroth-order Hamiltonian is Dyall's: the active electrons keep their
   !! full two-electron interaction and the inactive and virtual ones see a
   !! Fock operator. Each first-order perturber class is contracted to one
   !! function per set of inactive and virtual labels, so a class contributes
   !!
   !!     E_k = - N_k / (Delta_k + H_k / N_k)
   !!
   !! with `N_k` the norm of the contracted function, `H_k / N_k` its active
   !! energy relative to the reference and `Delta_k` the orbital energies of
   !! its inactive and virtual labels. There are eight classes, named by those
   !! labels: `S_r` (one virtual), `S_i` (one core), `S_ijrs`, `S_ijr`,
   !! `S_rsi`, `S_rs`, `S_ij` and `S_ir`.
   !!
   !! The expressions for `N_k` and `H_k` are those of PySCF's `mrpt.nevpt2`,
   !! array for array, so that every class can be compared with it on its own.
   !! Array names (`a16`, `a22`, ...) are the equation numbers of the 2002
   !! paper's appendix, as they are there.
   !!
   !! Orbitals are canonicalised first: inactive and virtual blocks of the
   !! generalised Fock matrix diagonalised, active orbitals made natural. The
   !! energy is invariant to the active rotation, not to the other two, so the
   !! orbitals an optimisation left behind are not the ones to use.
   use pic_types, only: dp
   use pic_blas_interfaces, only: pic_gemm, pic_dgemm_x
   use pic_lapack_interfaces, only: pic_syev
   use pic_io, only: to_char
   use pic_logger, only: logger => global_logger
   use mqc_error, only: error_t, ERROR_VALIDATION
   use mqc_czt_integrals, only: czt_molecule_t
   use mqc_czt_mp2, only: transform_block
   use mqc_czt_casci, only: run_czt_casci, casci_result_t, fock_from_packed
   use mqc_determinants, only: link_table_t, build_link_table
   use mqc_rdm, only: active_space_rdms
   use mqc_ci_transform, only: string_rotation_matrix, transform_ci_vector
   use mqc_nevpt_densities, only: nevpt_density_matrices
   implicit none
   private

   public :: nevpt2_result_t
   public :: cas_reference_t
   public :: run_czt_nevpt2
   public :: NEVPT2_CLASS_NAMES

   integer, parameter :: N_CLASSES = 8
   character(len=6), parameter :: NEVPT2_CLASS_NAMES(N_CLASSES) = &
                                  ["S_r   ", "S_i   ", "S_ijrs", "S_ijr ", &
                                   "S_rsi ", "S_rs  ", "S_ij  ", "S_ir  "]
      !! The order `classes` is reported in

   real(dp), parameter :: SELF_SOLVE_TOLERANCE = 1.0e-11_dp
      !! Residual norm the CI is solved to when the caller gives no reference
      !! vector: the bridge's own CASCI threshold

   real(dp), parameter :: NUMERICAL_ZERO = 1.0e-14_dp
      !! A contracted function whose norm is below this is absent, and its
      !! class term is skipped rather than divided by

   type :: nevpt2_result_t
      !! The correction and where it came from
      real(dp) :: correlation = 0.0_dp      !! Sum of the eight classes, Hartree
      real(dp) :: reference_energy = 0.0_dp
         !! The CASCI energy in the canonical orbitals: the reference the
         !! correction is added to
      real(dp) :: classes(N_CLASSES) = 0.0_dp
         !! Each class's contribution, in `NEVPT2_CLASS_NAMES` order
   end type nevpt2_result_t

   type :: cas_reference_t
      !! A converged CAS ground state, handed over so that it is not solved again
      real(dp), allocatable :: ci(:, :)
         !! (n_alpha_strings, n_beta_strings), in the orbitals it was solved in
      real(dp) :: energy = 0.0_dp   !! Its total energy, Hartree
   contains
      procedure :: destroy => cas_reference_destroy
   end type cas_reference_t

contains

   subroutine run_czt_nevpt2(mol, orbitals, n_inactive, n_active, n_alpha, n_beta, &
                             result, error, verbose, reference)
      !! SC-NEVPT2 on the CAS wave function the orbitals define
      !!
      !! `orbitals` are a converged CASSCF's, or the reference SCF's for a
      !! CASCI. The ground state in them is `reference` when the caller has
      !! it, and is solved for here otherwise, to `SELF_SOLVE_TOLERANCE`;
      !! either way it is carried into the canonical orbitals by rotation, not
      !! solved for again.
      type(czt_molecule_t), intent(in) :: mol
      real(dp), intent(in) :: orbitals(:, :)        !! (n_ao, n_mo)
      integer, intent(in) :: n_inactive, n_active
      integer, intent(in) :: n_alpha, n_beta        !! Active electrons, per spin
      type(nevpt2_result_t), intent(out) :: result
      type(error_t), intent(inout) :: error
      logical, intent(in), optional :: verbose
      type(cas_reference_t), intent(in), optional :: reference
         !! The ground state in `orbitals`, converged as tightly as the CI
         !! should be

      real(dp), allocatable :: eri(:, :), canonical(:, :), energies(:)
      real(dp), allocatable :: active_rotation(:, :), m_alpha(:, :), m_beta(:, :)
      real(dp), allocatable :: ci(:, :), rotated(:, :)
      real(dp), allocatable :: rdm2(:, :, :, :)
      real(dp), allocatable :: h1eff(:, :), aapp(:, :, :, :), apap(:, :, :, :)
      real(dp), allocatable :: cvpa(:, :, :, :), cvcv(:, :, :, :)
      real(dp), allocatable :: h1(:, :), h2(:, :, :, :), aaaa(:, :, :, :)
      real(dp), allocatable :: dm1(:, :), dm2(:, :, :, :), dm3(:, :, :, :, :, :)
      real(dp), allocatable :: f3ca(:, :, :, :, :, :), f3ac(:, :, :, :, :, :)
      type(casci_result_t) :: casci
      type(link_table_t) :: alpha, beta
      character(len=128) :: line
      integer :: n_mo, n_occ, n_virtual, p, q, r, s, k
      logical :: loud

      if (error%has_error()) return
      loud = .false.
      if (present(verbose)) loud = verbose
      n_mo = size(orbitals, 2)
      n_occ = n_inactive + n_active
      n_virtual = n_mo - n_occ
      if (n_active < 1 .or. n_occ > n_mo .or. n_inactive < 0) then
         call error%set(ERROR_VALIDATION, "NEVPT2 needs an active space inside the "// &
                        "basis: "//to_char(n_inactive)//" inactive and "// &
                        to_char(n_active)//" active orbitals out of "//to_char(n_mo)//".")
         return
      end if

      call mol%eris_packed(eri)

      call build_link_table(n_active, n_alpha, alpha, error)
      call build_link_table(n_active, n_beta, beta, error)
      if (error%has_error()) return

      ! The reference's own CI and density, for the Fock matrix the orbitals
      ! are canonicalised against.
      if (present(reference)) then
         if (.not. allocated(reference%ci)) then
            call error%set(ERROR_VALIDATION, "NEVPT2 was handed a reference with no "// &
                           "CI vector.")
            return
         end if
         ci = reference%ci
         result%reference_energy = reference%energy
         call active_space_rdms(ci, alpha, beta, dm1, rdm2, error)
         if (error%has_error()) return
         deallocate (rdm2)
      else
         call run_czt_casci(mol, orbitals, n_inactive, n_active, n_alpha, n_beta, casci, &
                            error, tolerance=SELF_SOLVE_TOLERANCE, eri_packed=eri)
         if (error%has_error()) return
         if (.not. casci%converged) then
            call error%set(ERROR_VALIDATION, "the CI behind NEVPT2 did not converge in "// &
                           to_char(casci%iterations)//" iterations.")
            return
         end if
         ci = casci%ci_vector
         dm1 = casci%dm1
         result%reference_energy = casci%energy
      end if
      call canonicalize(mol, eri, orbitals, n_inactive, n_active, dm1, canonical, &
                        energies, active_rotation, error)
      if (error%has_error()) return
      deallocate (dm1)

      ! The same wave function in the canonical orbitals. Rotating within the
      ! inactive and virtual blocks changes nothing, and rotating the active
      ! orbitals changes the CI vector but neither the state nor its energy.
      ! Solving again is not merely redundant: started from the rotated
      ! vector, which is already converged, the CAS(12,12) Davidson of N2
      ! took 364 s where a solve from nothing takes 37.
      call string_rotation_matrix(active_rotation, n_alpha, m_alpha, error)
      call string_rotation_matrix(active_rotation, n_beta, m_beta, error)
      if (error%has_error()) return
      call transform_ci_vector(m_alpha, m_beta, ci, rotated, error)
      if (error%has_error()) return
      deallocate (m_alpha, m_beta, ci)

      call integral_blocks(mol, eri, canonical, n_inactive, n_active, h1eff, aapp, apap, &
                           cvpa, cvcv)
      deallocate (eri)

      ! The active-space Hamiltonian in the two layouts the formulas use:
      ! chemists' `aaaa(p,q,r,s) = (pq|rs)` and `h2(p,q,r,s) = (pr|qs)`.
      allocate (h1(n_active, n_active), aaaa(n_active, n_active, n_active, n_active))
      allocate (h2(n_active, n_active, n_active, n_active))
      h1 = h1eff(n_inactive + 1:n_occ, n_inactive + 1:n_occ)
      do s = 1, n_active
         do r = 1, n_active
            do q = 1, n_active
               do p = 1, n_active
                  aaaa(p, q, r, s) = aapp(r, s, n_inactive + p, n_inactive + q)
               end do
            end do
         end do
      end do
      do s = 1, n_active
         do r = 1, n_active
            do q = 1, n_active
               do p = 1, n_active
                  h2(p, q, r, s) = aaaa(p, r, q, s)
               end do
            end do
         end do
      end do

      call nevpt_density_matrices(rotated, alpha, beta, aaaa, dm1, dm2, dm3, &
                                  f3ca, f3ac, error)
      if (error%has_error()) return

      result%classes(1) = class_sr(h1, h2, dm1, dm2, dm3, f3ca, f3ac, h1eff, aapp, &
                                   energies, n_inactive, n_active)
      result%classes(2) = class_si(h1, h2, dm1, dm2, dm3, f3ca, f3ac, h1eff, aapp, &
                                   energies, n_inactive, n_active)
      result%classes(3) = class_sijrs(cvcv, energies, n_inactive, n_active)
      result%classes(4) = class_sijr(h1, h2, dm1, dm2, cvpa, energies, n_inactive, &
                                     n_active)
      result%classes(5) = class_srsi(h1, h2, dm1, dm2, cvpa, energies, n_inactive, &
                                     n_active)
      result%classes(6) = class_srs(h1, h2, dm1, dm2, dm3, apap, energies, n_inactive, &
                                    n_active)
      result%classes(7) = class_sij(h1, h2, dm1, dm2, dm3, apap, energies, n_inactive, &
                                    n_active)
      result%classes(8) = class_sir(h1, h2, dm1, dm2, dm3, h1eff, aapp, apap, energies, &
                                    n_inactive, n_active)
      result%correlation = sum(result%classes)

      if (loud) then
         call logger%info("  SC-NEVPT2, by perturber class")
         do k = 1, N_CLASSES
            write (line, "(4x,a,f20.12)") NEVPT2_CLASS_NAMES(k), result%classes(k)
            call logger%info(trim(line))
         end do
         write (line, "(4x,a,f20.12)") "total ", result%correlation
         call logger%info(trim(line))
      end if
      call alpha%destroy()
      call beta%destroy()
   end subroutine run_czt_nevpt2

   subroutine canonicalize(mol, eri, orbitals, n_inactive, n_active, dm1, canonical, &
                           energies, active_rotation, error)
      !! Semicanonical inactive and virtual orbitals, natural active ones
      !!
      !! The Fock matrix is the generalised one, `h + J(D) - K(D)/2` with `D`
      !! the inactive density plus the active one-particle density. `energies`
      !! is its diagonal in the new orbitals.
      type(czt_molecule_t), intent(in) :: mol
      real(dp), intent(in) :: eri(:, :)
      real(dp), intent(in) :: orbitals(:, :)
      integer, intent(in) :: n_inactive, n_active
      real(dp), intent(in) :: dm1(:, :)
      real(dp), allocatable, intent(out) :: canonical(:, :)
      real(dp), allocatable, intent(out) :: energies(:)
      real(dp), allocatable, intent(out) :: active_rotation(:, :)
         !! (n_active, n_active): new active orbital `q` is
         !! `sum_p orbitals(:, n_inactive + p) active_rotation(p, q)`
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: h_ao(:, :), density(:, :), fock(:, :), work(:, :)
      real(dp), allocatable :: fock_mo(:, :), rotation(:, :), block(:, :), values(:)
      real(dp), allocatable :: c_active(:, :), weighted(:, :)
      integer :: n_ao, n_mo, n_occ, lo, hi, i, info, n

      n_ao = size(orbitals, 1)
      n_mo = size(orbitals, 2)
      n_occ = n_inactive + n_active

      call mol%core_hamiltonian(h_ao)
      allocate (density(n_ao, n_ao), c_active(n_ao, n_active), weighted(n_ao, n_active))
      density = 0.0_dp
      if (n_inactive > 0) then
         call pic_dgemm_x("N", "T", n_ao, n_ao, n_inactive, 2.0_dp, orbitals, n_ao, &
                          orbitals, n_ao, 0.0_dp, density, n_ao)
      end if
      c_active = orbitals(:, n_inactive + 1:n_occ)
      call pic_gemm(c_active, dm1, weighted)
      call pic_gemm(weighted, c_active, density, transb="T", alpha=1.0_dp, beta=1.0_dp)
      call fock_from_packed(eri, h_ao, density, fock)

      allocate (fock_mo(n_mo, n_mo), work(n_ao, n_mo))
      call pic_gemm(fock, orbitals, work)
      call pic_gemm(orbitals, work, fock_mo, transa="T")

      allocate (rotation(n_mo, n_mo))
      rotation = 0.0_dp
      ! Inactive and virtual: eigenvectors of their Fock blocks, ascending.
      do i = 1, 2
         if (i == 1) then
            lo = 1
            hi = n_inactive
         else
            lo = n_occ + 1
            hi = n_mo
         end if
         n = hi - lo + 1
         if (n < 1) cycle
         allocate (block(n, n), values(n))
         block = fock_mo(lo:hi, lo:hi)
         ! TODO(mqc): SC-NEVPT2 is not invariant to a rotation inside a
         ! degenerate block of these orbitals, and the eigenvectors of one are
         ! arbitrary, so a linear molecule reproduces only to about 1e-8
         ! (N2: 2e-8 between thread counts). A fixed convention for degenerate
         ! eigenvectors, or point-group symmetry, would make it deterministic.
         call pic_syev(block, values, jobz="V", uplo="U", info=info)
         if (info /= 0) then
            call error%set(ERROR_VALIDATION, "a block of the generalised Fock matrix "// &
                           "could not be diagonalised (info = "//to_char(info)//")")
            return
         end if
         rotation(lo:hi, lo:hi) = block
         deallocate (block, values)
      end do
      ! Active: natural orbitals, most occupied first.
      allocate (block(n_active, n_active), values(n_active))
      block = dm1
      call pic_syev(block, values, jobz="V", uplo="U", info=info)
      if (info /= 0) then
         call error%set(ERROR_VALIDATION, "the active one-particle density could not "// &
                        "be diagonalised (info = "//to_char(info)//")")
         return
      end if
      do i = 1, n_active
         rotation(n_inactive + 1:n_occ, n_inactive + i) = block(:, n_active - i + 1)
      end do
      active_rotation = rotation(n_inactive + 1:n_occ, n_inactive + 1:n_occ)

      allocate (canonical(n_ao, n_mo), energies(n_mo))
      call pic_gemm(orbitals, rotation, canonical)
      call pic_gemm(fock, canonical, work)
      do i = 1, n_mo
         energies(i) = dot_product(canonical(:, i), work(:, i))
      end do
   end subroutine canonicalize

   subroutine integral_blocks(mol, eri, orbitals, n_inactive, n_active, h1eff, aapp, &
                              apap, cvpa, cvcv)
      !! The MO integrals NEVPT2 reads, each from one transformation
      type(czt_molecule_t), intent(in) :: mol
      real(dp), intent(in) :: eri(:, :)
      real(dp), intent(in) :: orbitals(:, :)
      integer, intent(in) :: n_inactive, n_active
      real(dp), allocatable, intent(out) :: h1eff(:, :)
         !! (n_mo, n_mo): `h` plus the inactive mean field, `h + J(Dc) - K(Dc)/2`
      real(dp), allocatable, intent(out) :: aapp(:, :, :, :)
         !! (n_act, n_act, n_mo, n_mo): `(t u|p q)`
      real(dp), allocatable, intent(out) :: apap(:, :, :, :)
         !! (n_act, n_mo, n_act, n_mo): `(t p|u q)`
      real(dp), allocatable, intent(out) :: cvpa(:, :, :, :)
         !! (n_inactive, n_virtual, n_mo, n_act): `(i r|p t)`
      real(dp), allocatable, intent(out) :: cvcv(:, :, :, :)
         !! (n_inactive, n_virtual, n_inactive, n_virtual): `(i r|j s)`

      real(dp), allocatable :: h_ao(:, :), density(:, :), fock(:, :), work(:, :)
      real(dp), allocatable :: c_core(:, :), c_active(:, :), c_virtual(:, :)
      integer :: n_ao, n_mo, n_occ

      n_ao = size(orbitals, 1)
      n_mo = size(orbitals, 2)
      n_occ = n_inactive + n_active
      c_core = orbitals(:, 1:n_inactive)
      c_active = orbitals(:, n_inactive + 1:n_occ)
      c_virtual = orbitals(:, n_occ + 1:n_mo)

      call mol%core_hamiltonian(h_ao)
      allocate (density(n_ao, n_ao))
      density = 0.0_dp
      if (n_inactive > 0) then
         call pic_gemm(c_core, c_core, density, transb="T", alpha=2.0_dp, beta=0.0_dp)
      end if
      call fock_from_packed(eri, h_ao, density, fock)
      allocate (h1eff(n_mo, n_mo), work(n_ao, n_mo))
      call pic_gemm(fock, orbitals, work)
      call pic_gemm(orbitals, work, h1eff, transa="T")

      call transform_block(eri, c_active, c_active, orbitals, orbitals, aapp)
      call transform_block(eri, c_active, orbitals, c_active, orbitals, apap)
      if (n_inactive > 0 .and. n_mo > n_occ) then
         call transform_block(eri, c_core, c_virtual, orbitals, c_active, cvpa)
         call transform_block(eri, c_core, c_virtual, c_core, c_virtual, cvcv)
      else
         allocate (cvpa(n_inactive, n_mo - n_occ, n_mo, n_active))
         allocate (cvcv(n_inactive, n_mo - n_occ, n_inactive, n_mo - n_occ))
      end if
   end subroutine integral_blocks

   subroutine bilinear(n_rows, k1, k2, x, m, y, scale, v)
      !! `v(i) += scale * sum_PQ x(i,P) m(P,Q) y(i,Q)`, one product for every row
      integer, intent(in) :: n_rows, k1, k2
      real(dp), intent(in) :: x(n_rows, k1), m(k1, k2), y(n_rows, k2)
      real(dp), intent(in) :: scale
      real(dp), intent(inout) :: v(n_rows)

      real(dp), allocatable :: xm(:, :)

      if (n_rows < 1 .or. k1 < 1 .or. k2 < 1) return
      allocate (xm(n_rows, k2))
      call pic_dgemm_x("N", "N", n_rows, k2, k1, 1.0_dp, x, n_rows, m, k1, 0.0_dp, xm, &
                       n_rows)
      v = v + scale*sum(xm*y, dim=2)
   end subroutine bilinear

   pure function class_energy(norm, h, diff) result(energy)
      !! `- sum_k N_k / (Delta_k + H_k / N_k)` over the functions that exist
      real(dp), intent(in) :: norm(:), h(:), diff(:)
      real(dp) :: energy

      integer :: k

      energy = 0.0_dp
      do k = 1, size(norm)
         if (abs(norm(k)) > NUMERICAL_ZERO) then
            energy = energy - norm(k)/(diff(k) + h(k)/norm(k))
         end if
      end do
   end function class_energy

   pure function trace_coupling(h2) result(g)
      !! `g(x,i) = sum_j h2(j,x,i,j)`, a contraction several classes share
      real(dp), intent(in) :: h2(:, :, :, :)
      real(dp), allocatable :: g(:, :)

      integer :: n, x, i, j

      n = size(h2, 1)
      allocate (g(n, n))
      g = 0.0_dp
      do i = 1, n
         do x = 1, n
            do j = 1, n
               g(x, i) = g(x, i) + h2(j, x, i, j)
            end do
         end do
      end do
   end function trace_coupling

   ! ---- S_r: one virtual, an electron added to the active space ------------

   function class_sr(h1, h2, dm1, dm2, dm3, f3ca, f3ac, h1eff, aapp, energies, &
                     n_inactive, n_active) result(energy)
      !! `S_r^(-1)`
      real(dp), intent(in) :: h1(:, :), h2(:, :, :, :), dm1(:, :), dm2(:, :, :, :)
      real(dp), intent(in) :: dm3(:, :, :, :, :, :), f3ca(:, :, :, :, :, :)
      real(dp), intent(in) :: f3ac(:, :, :, :, :, :), h1eff(:, :), aapp(:, :, :, :)
      real(dp), intent(in) :: energies(:)
      integer, intent(in) :: n_inactive, n_active
      real(dp) :: energy

      real(dp), allocatable :: a16(:, :, :, :, :, :), a17(:, :, :, :), a19(:, :)
      real(dp), allocatable :: n3(:, :, :, :, :, :), n2(:, :, :, :)
      real(dp), allocatable :: x(:, :, :, :), u(:, :), norm(:), h(:)
      integer :: n, n_occ, n_virtual, n_mo, i, p, q, r, a, b, c

      n = n_active
      n_mo = size(energies)
      n_occ = n_inactive + n_active
      n_virtual = n_mo - n_occ
      energy = 0.0_dp
      if (n_virtual < 1) return

      call make_a16(h1, h2, dm3, f3ca, f3ac, a16)
      call make_a17(h1, h2, dm2, dm3, a17)
      call make_a19(h1, h2, dm1, dm2, a19)

      ! x(i,p,q,r) = (r_i q|p r) and u(i,a) = h_eff(r_i,a) - sum_b (r_i b|b a)
      allocate (x(n_virtual, n, n, n), u(n_virtual, n))
      do r = 1, n
         do q = 1, n
            do p = 1, n
               do i = 1, n_virtual
                  x(i, p, q, r) = aapp(p, r, n_occ + i, n_inactive + q)
               end do
            end do
         end do
      end do
      do a = 1, n
         do i = 1, n_virtual
            u(i, a) = h1eff(n_occ + i, n_inactive + a)
            do b = 1, n
               u(i, a) = u(i, a) - x(i, b, b, a)
            end do
         end do
      end do

      allocate (n3(n, n, n, n, n, n), n2(n, n, n, n))
      do c = 1, n
         do b = 1, n
            do a = 1, n
               do r = 1, n
                  do q = 1, n
                     do p = 1, n
                        n3(p, q, r, a, b, c) = dm3(r, p, q, b, a, c)
                     end do
                  end do
               end do
            end do
         end do
      end do
      do a = 1, n
         do r = 1, n
            do q = 1, n
               do p = 1, n
                  n2(p, q, r, a) = dm2(r, p, q, a)
               end do
            end do
         end do
      end do

      allocate (norm(n_virtual), h(n_virtual))
      norm = 0.0_dp
      h = 0.0_dp
      call bilinear(n_virtual, n**3, n**3, x, a16, x, 1.0_dp, h)
      call bilinear(n_virtual, n**3, n, x, a17, u, 2.0_dp, h)
      call bilinear(n_virtual, n, n, u, a19, u, 1.0_dp, h)
      call bilinear(n_virtual, n**3, n**3, x, n3, x, 1.0_dp, norm)
      call bilinear(n_virtual, n**3, n, x, n2, u, 2.0_dp, norm)
      call bilinear(n_virtual, n, n, u, dm1, u, 1.0_dp, norm)
      energy = class_energy(norm, h, energies(n_occ + 1:n_mo))
   end function class_sr

   subroutine make_a16(h1, h2, dm3, f3ca, f3ac, a16)
      !! The active energy of the `S_r` functions, `a16(p,q,r,a,b,c)`
      real(dp), intent(in) :: h1(:, :), h2(:, :, :, :), dm3(:, :, :, :, :, :)
      real(dp), intent(in) :: f3ca(:, :, :, :, :, :), f3ac(:, :, :, :, :, :)
      real(dp), allocatable, intent(out) :: a16(:, :, :, :, :, :)

      real(dp), allocatable :: gg(:, :), fdm2(:, :, :, :), d(:, :, :)
      real(dp) :: val
      integer :: n, p, q, r, a, b, c, i, j, k, pqr

      n = size(h1, 1)
      gg = trace_coupling(h2)

      ! fdm2(p,r,a,b) = sum_kij h2(k,b,i,j) dm3(r,p,a,j,k,i)
      allocate (fdm2(n, n, n, n))
      !$omp parallel do default(shared) private(p, r, a, b, i, j, k, val) collapse(2)
      do b = 1, n
         do a = 1, n
            do r = 1, n
               do p = 1, n
                  val = 0.0_dp
                  do i = 1, n
                     do j = 1, n
                        do k = 1, n
                           val = val + h2(k, b, i, j)*dm3(r, p, a, j, k, i)
                        end do
                     end do
                  end do
                  fdm2(p, r, a, b) = val
               end do
            end do
         end do
      end do
      !$omp end parallel do

      allocate (a16(n, n, n, n, n, n))
      !$omp parallel default(shared) private(pqr, p, q, r, a, b, c, i, j, k, val, d)
      allocate (d(n, n, n))
      !$omp do schedule(dynamic)
      do pqr = 0, n**3 - 1
         p = mod(pqr, n) + 1
         q = mod(pqr/n, n) + 1
         r = pqr/(n*n) + 1
         d = dm3(r, p, q, :, :, :)
         do c = 1, n
            do b = 1, n
               do a = 1, n
                  val = 0.0_dp
                  do i = 1, n
                     val = val - h1(i, b)*d(i, a, c) + h1(i, a)*d(b, i, c) &
                           - h1(c, i)*d(b, a, i) + gg(b, i)*d(i, a, c) &
                           + gg(c, i)*d(b, a, i)
                  end do
                  do i = 1, n
                     do k = 1, n
                        val = val - h2(k, b, i, a)*d(c, k, i) &
                              - h2(k, b, a, i)*d(i, k, c) &
                              + h2(c, b, k, i)*d(i, a, k) &
                              - h2(c, i, k, a)*d(b, i, k)
                     end do
                  end do
                  val = val + f3ac(r, p, q, b, a, c) - f3ca(r, p, q, b, a, c) &
                        - f3ca(r, p, a, c, q, b)
                  if (q == c) val = val + fdm2(p, r, a, b)
                  a16(p, q, r, a, b, c) = val
               end do
            end do
         end do
      end do
      !$omp end do
      deallocate (d)
      !$omp end parallel
   end subroutine make_a16

   subroutine make_a17(h1, h2, dm2, dm3, a17)
      !! `a17(a,b,c,p)`, the coupling of the two parts of an `S_r` function
      real(dp), intent(in) :: h1(:, :), h2(:, :, :, :), dm2(:, :, :, :)
      real(dp), intent(in) :: dm3(:, :, :, :, :, :)
      real(dp), allocatable, intent(out) :: a17(:, :, :, :)

      real(dp), allocatable :: h1p(:, :)
      real(dp) :: val
      integer :: n, a, b, c, p, i, j, k

      n = size(h1, 1)
      h1p = shifted_h1(h1, h2)
      allocate (a17(n, n, n, n))
      !$omp parallel do default(shared) private(a, b, c, i, j, k, val) collapse(2)
      do p = 1, n
         do c = 1, n
            do b = 1, n
               do a = 1, n
                  val = 0.0_dp
                  do i = 1, n
                     val = val - h1p(p, i)*dm2(c, a, b, i)
                     do j = 1, n
                        do k = 1, n
                           val = val - h2(k, p, i, j)*dm3(c, a, b, j, k, i)
                        end do
                     end do
                  end do
                  a17(a, b, c, p) = val
               end do
            end do
         end do
      end do
      !$omp end parallel do
   end subroutine make_a17

   subroutine make_a19(h1, h2, dm1, dm2, a19)
      !! `a19(a,p)`, the one-body part of an `S_r` function
      real(dp), intent(in) :: h1(:, :), h2(:, :, :, :), dm1(:, :), dm2(:, :, :, :)
      real(dp), allocatable, intent(out) :: a19(:, :)

      real(dp), allocatable :: h1p(:, :)
      integer :: n, a, p, i, j, k

      n = size(h1, 1)
      h1p = shifted_h1(h1, h2)
      allocate (a19(n, n))
      a19 = 0.0_dp
      do p = 1, n
         do a = 1, n
            do i = 1, n
               a19(a, p) = a19(a, p) - h1p(p, i)*dm1(a, i)
               do j = 1, n
                  do k = 1, n
                     a19(a, p) = a19(a, p) - h2(k, p, i, j)*dm2(a, j, k, i)
                  end do
               end do
            end do
         end do
      end do
   end subroutine make_a19

   pure function shifted_h1(h1, h2) result(h1p)
      !! `h1(m,n) - sum_j h2(m,j,j,n)`
      real(dp), intent(in) :: h1(:, :), h2(:, :, :, :)
      real(dp), allocatable :: h1p(:, :)

      integer :: n, m, l, j

      n = size(h1, 1)
      h1p = h1
      do l = 1, n
         do m = 1, n
            do j = 1, n
               h1p(m, l) = h1p(m, l) - h2(m, j, j, l)
            end do
         end do
      end do
   end function shifted_h1

   ! ---- S_i: one core orbital, an electron removed from the active space ----

   function class_si(h1, h2, dm1, dm2, dm3, f3ca, f3ac, h1eff, aapp, energies, &
                     n_inactive, n_active) result(energy)
      !! `S_i^(+1)`
      real(dp), intent(in) :: h1(:, :), h2(:, :, :, :), dm1(:, :), dm2(:, :, :, :)
      real(dp), intent(in) :: dm3(:, :, :, :, :, :), f3ca(:, :, :, :, :, :)
      real(dp), intent(in) :: f3ac(:, :, :, :, :, :), h1eff(:, :), aapp(:, :, :, :)
      real(dp), intent(in) :: energies(:)
      integer, intent(in) :: n_inactive, n_active
      real(dp) :: energy

      real(dp), allocatable :: a22(:, :, :, :, :, :), a23(:, :, :, :), a25(:, :)
      real(dp), allocatable :: n3(:, :, :, :, :, :), n2(:, :, :, :), n1(:, :)
      real(dp), allocatable :: x(:, :, :, :), u(:, :), norm(:), h(:)
      integer :: n, n_occ, i, p, q, r, a, b, c

      n = n_active
      n_occ = n_inactive + n_active
      energy = 0.0_dp
      if (n_inactive < 1) return

      call make_a22(h1, h2, dm2, dm3, f3ca, f3ac, a22)
      call make_a23(h1, h2, dm1, dm2, dm3, a23)
      call make_a25(h1, h2, dm1, dm2, a25)

      ! x(i,p,q,r) = (q i|p r) and u(i,a) = h_eff(a,i)
      allocate (x(n_inactive, n, n, n), u(n_inactive, n))
      do r = 1, n
         do q = 1, n
            do p = 1, n
               do i = 1, n_inactive
                  x(i, p, q, r) = aapp(p, r, n_inactive + q, i)
               end do
            end do
         end do
      end do
      do a = 1, n
         do i = 1, n_inactive
            u(i, a) = h1eff(n_inactive + a, i)
         end do
      end do

      ! The hole densities: dm3_h(r,p,q,b,a,c), dm2_h(r,p,q,a) and dm1_h(p,a)
      ! of the `S_i` norm, laid out for the same products as `a22`, `a23`, `a25`.
      allocate (n3(n, n, n, n, n, n), n2(n, n, n, n), n1(n, n))
      do c = 1, n
         do b = 1, n
            do a = 1, n
               do r = 1, n
                  do q = 1, n
                     do p = 1, n
                        n3(p, q, r, a, b, c) = -dm3(r, p, b, q, a, c)
                        if (q == b) n3(p, q, r, a, b, c) = n3(p, q, r, a, b, c) &
                                                           + 2.0_dp*dm2(r, p, a, c)
                     end do
                  end do
               end do
            end do
         end do
      end do
      do a = 1, n
         do r = 1, n
            do q = 1, n
               do p = 1, n
                  n2(p, q, r, a) = -dm2(r, p, a, q)
                  if (q == a) n2(p, q, r, a) = n2(p, q, r, a) + 2.0_dp*dm1(r, p)
               end do
            end do
         end do
      end do
      do a = 1, n
         do p = 1, n
            n1(p, a) = -dm1(a, p)
         end do
         n1(a, a) = n1(a, a) + 2.0_dp
      end do

      allocate (norm(n_inactive), h(n_inactive))
      norm = 0.0_dp
      h = 0.0_dp
      call bilinear(n_inactive, n**3, n**3, x, a22, x, 1.0_dp, h)
      call bilinear(n_inactive, n**3, n, x, a23, u, 2.0_dp, h)
      call bilinear(n_inactive, n, n, u, a25, u, 1.0_dp, h)
      call bilinear(n_inactive, n**3, n**3, x, n3, x, 1.0_dp, norm)
      call bilinear(n_inactive, n**3, n, x, n2, u, 2.0_dp, norm)
      call bilinear(n_inactive, n, n, u, n1, u, 1.0_dp, norm)
      energy = class_energy(norm, h, -energies(1:n_inactive))
   end function class_si

   subroutine make_a22(h1, h2, dm2, dm3, f3ca, f3ac, a22)
      !! The active energy of the `S_i` functions, `a22(i,j,k,a,b,c)`
      real(dp), intent(in) :: h1(:, :), h2(:, :, :, :), dm2(:, :, :, :)
      real(dp), intent(in) :: dm3(:, :, :, :, :, :), f3ca(:, :, :, :, :, :)
      real(dp), intent(in) :: f3ac(:, :, :, :, :, :)
      real(dp), allocatable, intent(out) :: a22(:, :, :, :, :, :)

      real(dp), allocatable :: gg(:, :), d(:, :, :, :), fa(:, :), fb(:, :)
      real(dp) :: val
      integer :: n, ii, kk, ik, j, a, b, c, p, q, r

      n = size(h1, 1)
      gg = trace_coupling(h2)
      allocate (a22(n, n, n, n, n, n))

      !$omp parallel default(shared) &
      !$omp    private(ik, ii, kk, j, a, b, c, p, q, r, val, d, fa, fb)
      allocate (d(n, n, n, n), fa(n, n), fb(n, n))
      !$omp do schedule(dynamic)
      do ik = 0, n*n - 1
         ii = mod(ik, n) + 1
         kk = ik/n + 1
         d = dm3(kk, ii, :, :, :, :)

         ! fa(b,c) = sum_pqr h2(p,q,r,b) d(q,c,p,r)
         ! fb(a,c) = sum_p h1(p,a) dm2(k,i,p,c) - sum_p h1(c,p) dm2(k,i,a,p)
         !         - sum_qr h2(c,q,r,a) dm2(k,i,q,r) + sum_p gg(c,p) dm2(k,i,a,p)
         !         + sum_pqr h2(p,q,r,a) d(q,c,p,r) - sum_pqr h2(r,c,p,q) d(a,q,r,p)
         do c = 1, n
            do b = 1, n
               val = 0.0_dp
               do r = 1, n
                  do q = 1, n
                     do p = 1, n
                        val = val + h2(p, q, r, b)*d(q, c, p, r)
                     end do
                  end do
               end do
               fa(b, c) = val
            end do
         end do
         do c = 1, n
            do a = 1, n
               val = 0.0_dp
               do p = 1, n
                  val = val + h1(p, a)*dm2(kk, ii, p, c) - h1(c, p)*dm2(kk, ii, a, p) &
                        + gg(c, p)*dm2(kk, ii, a, p)
                  do q = 1, n
                     val = val - h2(c, p, q, a)*dm2(kk, ii, p, q)
                     do r = 1, n
                        val = val + h2(p, q, r, a)*d(q, c, p, r) &
                              - h2(r, c, p, q)*d(a, q, r, p)
                     end do
                  end do
               end do
               fb(a, c) = val
            end do
         end do

         do c = 1, n
            do b = 1, n
               do a = 1, n
                  do j = 1, n
                     val = 2.0_dp*h1(j, b)*dm2(kk, ii, a, c)
                     do p = 1, n
                        val = val - h1(p, b)*d(p, j, a, c) - h1(p, a)*d(b, j, p, c) &
                              + h1(c, p)*d(b, j, a, p) - gg(c, p)*d(b, j, a, p)
                        do q = 1, n
                           val = val + h2(c, p, q, a)*d(b, j, p, q) &
                                 - h2(q, p, a, b)*d(p, j, q, c) &
                                 + h2(p, c, q, b)*d(a, j, p, q) &
                                 + h2(c, p, q, b)*d(p, j, a, q) &
                                 + 2.0_dp*h2(p, j, q, b)*d(p, q, a, c)
                        end do
                     end do
                     val = val - f3ac(kk, ii, a, c, b, j) - f3ac(kk, ii, b, j, a, c) &
                           + f3ca(kk, ii, b, j, a, c)
                     if (j == a) val = val - fa(b, c)
                     if (j == b) val = val + 2.0_dp*fb(a, c)
                     a22(ii, j, kk, a, b, c) = val
                  end do
               end do
            end do
         end do
      end do
      !$omp end do
      deallocate (d, fa, fb)
      !$omp end parallel
   end subroutine make_a22

   subroutine make_a23(h1, h2, dm1, dm2, dm3, a23)
      !! `a23(a,b,c,p)`, the coupling of the two parts of an `S_i` function
      real(dp), intent(in) :: h1(:, :), h2(:, :, :, :), dm1(:, :), dm2(:, :, :, :)
      real(dp), intent(in) :: dm3(:, :, :, :, :, :)
      real(dp), allocatable, intent(out) :: a23(:, :, :, :)

      real(dp) :: val
      integer :: n, a, b, c, p, i, j, k

      n = size(h1, 1)
      allocate (a23(n, n, n, n))
      !$omp parallel do default(shared) private(a, b, c, i, j, k, val) collapse(2)
      do p = 1, n
         do c = 1, n
            do b = 1, n
               do a = 1, n
                  val = 2.0_dp*h1(b, p)*dm1(c, a)
                  do i = 1, n
                     val = val - h1(i, p)*dm2(c, a, i, b)
                     do k = 1, n
                        val = val + 2.0_dp*h2(p, i, b, k)*dm2(c, a, i, k)
                        do j = 1, n
                           val = val - h2(p, i, j, k)*dm3(c, a, j, b, i, k)
                        end do
                     end do
                  end do
                  a23(a, b, c, p) = val
               end do
            end do
         end do
      end do
      !$omp end parallel do
   end subroutine make_a23

   subroutine make_a25(h1, h2, dm1, dm2, a25)
      !! `a25(a,p)`, the one-body part of an `S_i` function
      real(dp), intent(in) :: h1(:, :), h2(:, :, :, :), dm1(:, :), dm2(:, :, :, :)
      real(dp), allocatable, intent(out) :: a25(:, :)

      integer :: n, a, p, i, j, k

      n = size(h1, 1)
      allocate (a25(n, n))
      do p = 1, n
         do a = 1, n
            a25(a, p) = 2.0_dp*h1(p, a)
            do i = 1, n
               a25(a, p) = a25(a, p) - h1(p, i)*dm1(a, i)
               do j = 1, n
                  a25(a, p) = a25(a, p) + 2.0_dp*h2(p, i, a, j)*dm1(i, j)
                  do k = 1, n
                     a25(a, p) = a25(a, p) - h2(p, i, j, k)*dm2(j, a, i, k)
                  end do
               end do
            end do
         end do
      end do
   end subroutine make_a25

   ! ---- S_ijrs: two core, two virtual, the active space untouched ----------

   function class_sijrs(cvcv, energies, n_inactive, n_active) result(energy)
      !! `S_ijrs^(0)`, which is MP2 over the inactive and virtual orbitals
      real(dp), intent(in) :: cvcv(:, :, :, :)       !! (i r|j s)
      real(dp), intent(in) :: energies(:)
      integer, intent(in) :: n_inactive, n_active
      real(dp) :: energy

      integer :: n_occ, n_virtual, i, j, a, b
      real(dp) :: iajb, ibja

      n_occ = n_inactive + n_active
      n_virtual = size(energies) - n_occ
      energy = 0.0_dp
      !$omp parallel do default(shared) private(i, j, a, b, iajb, ibja) &
      !$omp    reduction(+:energy) collapse(2)
      do b = 1, n_virtual
         do j = 1, n_inactive
            do a = 1, n_virtual
               do i = 1, n_inactive
                  iajb = cvcv(i, a, j, b)
                  ibja = cvcv(i, b, j, a)
                  energy = energy + iajb*(2.0_dp*iajb - ibja) &
                           /(energies(i) + energies(j) - energies(n_occ + a) &
                             - energies(n_occ + b))
               end do
            end do
         end do
      end do
      !$omp end parallel do
   end function class_sijrs

   ! ---- S_ijr: two core, one virtual ---------------------------------------

   function class_sijr(h1, h2, dm1, dm2, cvpa, energies, n_inactive, n_active) &
      result(energy)
      !! `S_ijr^(+1)`, summed over `i <= j`
      real(dp), intent(in) :: h1(:, :), h2(:, :, :, :), dm1(:, :), dm2(:, :, :, :)
      real(dp), intent(in) :: cvpa(:, :, :, :)       !! (i r|p t)
      real(dp), intent(in) :: energies(:)
      integer, intent(in) :: n_inactive, n_active
      real(dp) :: energy

      real(dp), allocatable :: hdm1(:, :), a3(:, :), norm(:), h(:), diff(:)
      real(dp) :: nij, nji, hij, hji
      integer :: n, n_occ, n_virtual, i, j, r, p, a, m, n_pairs

      n = n_active
      n_occ = n_inactive + n_active
      n_virtual = size(energies) - n_occ
      energy = 0.0_dp
      if (n_inactive < 1 .or. n_virtual < 1) return

      allocate (hdm1(n, n))
      do a = 1, n
         do p = 1, n
            hdm1(p, a) = -dm1(a, p)
         end do
         hdm1(a, a) = hdm1(a, a) + 2.0_dp
      end do
      call make_a3(h1, h2, dm1, dm2, hdm1, a3)

      ! With x(r,p,j,i) = (i p|j r): norm(r,j,i) = sum_pa x(r,p,j,i) hdm1(p,a)
      ! (2 x(r,a,j,i) - x(r,a,i,j)), and the same with a3 for the energy. The
      ! function for (i,j) is the sum of the two orders, the diagonal once.
      n_pairs = n_virtual*n_inactive*(n_inactive + 1)/2
      allocate (norm(n_pairs), h(n_pairs), diff(n_pairs))
      m = 0
      do r = 1, n_virtual
         do i = 1, n_inactive
            do j = 1, i
               m = m + 1
               call pair_terms(j, i, nij, hij)
               if (i == j) then
                  norm(m) = nij
                  h(m) = hij
               else
                  call pair_terms(i, j, nji, hji)
                  norm(m) = nij + nji
                  h(m) = hij + hji
               end if
               diff(m) = energies(n_occ + r) - energies(i) - energies(j)
            end do
         end do
      end do
      energy = class_energy(norm, h, diff)

   contains

      subroutine pair_terms(jj, ii, nv, hv)
         integer, intent(in) :: jj, ii
         real(dp), intent(out) :: nv, hv
         integer :: pp, aa
         real(dp) :: xp, w

         nv = 0.0_dp
         hv = 0.0_dp
         ! x(r,p,j,i) = (i p|j r) = cvpa(j, r, i, p)
         do aa = 1, n
            w = 2.0_dp*cvpa(jj, r, ii, aa) - cvpa(ii, r, jj, aa)
            do pp = 1, n
               xp = cvpa(jj, r, ii, pp)
               nv = nv + xp*hdm1(pp, aa)*w
               hv = hv + xp*a3(pp, aa)*w
            end do
         end do
      end subroutine pair_terms

   end function class_sijr

   subroutine make_a3(h1, h2, dm1, dm2, hdm1, a3)
      !! `a3(p,a)`, the active energy of an `S_ijr` function
      real(dp), intent(in) :: h1(:, :), h2(:, :, :, :), dm1(:, :), dm2(:, :, :, :)
      real(dp), intent(in) :: hdm1(:, :)
      real(dp), allocatable, intent(out) :: a3(:, :)

      integer :: n, p, a, i, j, k

      n = size(h1, 1)
      allocate (a3(n, n))
      a3 = 0.0_dp
      do a = 1, n
         do p = 1, n
            do i = 1, n
               a3(p, a) = a3(p, a) + h1(i, a)*hdm1(i, p)
               do k = 1, n
                  a3(p, a) = a3(p, a) + 2.0_dp*h2(i, p, k, a)*dm1(i, k)
                  do j = 1, n
                     a3(p, a) = a3(p, a) - h2(i, j, k, a)*dm2(j, p, i, k)
                  end do
               end do
            end do
         end do
      end do
   end subroutine make_a3

   ! ---- S_rsi: one core, two virtual ---------------------------------------

   function class_srsi(h1, h2, dm1, dm2, cvpa, energies, n_inactive, n_active) &
      result(energy)
      !! `S_rsi^(-1)`, summed over `r <= s`
      real(dp), intent(in) :: h1(:, :), h2(:, :, :, :), dm1(:, :), dm2(:, :, :, :)
      real(dp), intent(in) :: cvpa(:, :, :, :)       !! (i r|p t)
      real(dp), intent(in) :: energies(:)
      integer, intent(in) :: n_inactive, n_active
      real(dp) :: energy

      real(dp), allocatable :: k27(:, :), norm(:), h(:), diff(:)
      real(dp) :: nrs, nsr, hrs, hsr
      integer :: n, n_occ, n_virtual, i, r, s, m, n_pairs

      n = n_active
      n_occ = n_inactive + n_active
      n_virtual = size(energies) - n_occ
      energy = 0.0_dp
      if (n_inactive < 1 .or. n_virtual < 1) return

      call make_k27(h1, h2, dm1, dm2, k27)

      ! With x(r,s,i,p) = (s p|i r): norm(r,s,i) = sum_pa x(r,s,i,p) dm1(p,a)
      ! (2 x(r,s,i,a) - x(s,r,i,a)).
      n_pairs = n_inactive*n_virtual*(n_virtual + 1)/2
      allocate (norm(n_pairs), h(n_pairs), diff(n_pairs))
      m = 0
      do i = 1, n_inactive
         do s = 1, n_virtual
            do r = 1, s
               m = m + 1
               call pair_terms(r, s, nrs, hrs)
               if (r == s) then
                  norm(m) = nrs
                  h(m) = hrs
               else
                  call pair_terms(s, r, nsr, hsr)
                  norm(m) = nrs + nsr
                  h(m) = hrs + hsr
               end if
               diff(m) = energies(n_occ + r) + energies(n_occ + s) - energies(i)
            end do
         end do
      end do
      energy = class_energy(norm, h, diff)

   contains

      subroutine pair_terms(rr, ss, nv, hv)
         integer, intent(in) :: rr, ss
         real(dp), intent(out) :: nv, hv
         integer :: pp, aa
         real(dp) :: xp, w

         nv = 0.0_dp
         hv = 0.0_dp
         do aa = 1, n
            ! x(r,s,i,a) = (s a|i r) = cvpa(i, r, n_occ + s, a)
            w = 2.0_dp*cvpa(i, rr, n_occ + ss, aa) - cvpa(i, ss, n_occ + rr, aa)
            do pp = 1, n
               xp = cvpa(i, rr, n_occ + ss, pp)
               nv = nv + xp*dm1(pp, aa)*w
               hv = hv + xp*k27(pp, aa)*w
            end do
         end do
      end subroutine pair_terms

   end function class_srsi

   subroutine make_k27(h1, h2, dm1, dm2, k27)
      !! `k27(p,a)`, the active energy of an `S_rsi` function
      real(dp), intent(in) :: h1(:, :), h2(:, :, :, :), dm1(:, :), dm2(:, :, :, :)
      real(dp), allocatable, intent(out) :: k27(:, :)

      integer :: n, p, a, i, j, k

      n = size(h1, 1)
      allocate (k27(n, n))
      k27 = 0.0_dp
      do a = 1, n
         do p = 1, n
            do i = 1, n
               k27(p, a) = k27(p, a) - h1(a, i)*dm1(p, i)
               do j = 1, n
                  k27(p, a) = k27(p, a) + h2(i, a, j, i)*dm1(p, j)
                  do k = 1, n
                     k27(p, a) = k27(p, a) - h2(i, a, j, k)*dm2(p, k, i, j)
                  end do
               end do
            end do
         end do
      end do
   end subroutine make_k27

   ! ---- S_rs: two virtual, two electrons added to the active space ---------

   function class_srs(h1, h2, dm1, dm2, dm3, apap, energies, n_inactive, n_active) &
      result(energy)
      !! `S_rs^(-2)`
      real(dp), intent(in) :: h1(:, :), h2(:, :, :, :), dm1(:, :), dm2(:, :, :, :)
      real(dp), intent(in) :: dm3(:, :, :, :, :, :)
      real(dp), intent(in) :: apap(:, :, :, :)       !! (t p|u q)
      real(dp), intent(in) :: energies(:)
      integer, intent(in) :: n_inactive, n_active
      real(dp) :: energy

      real(dp), allocatable :: rm2(:, :, :, :), a7(:, :, :, :), mn(:, :, :, :)
      real(dp), allocatable :: mh(:, :, :, :), z(:, :, :), norm(:), h(:), diff(:)
      integer :: n, n_occ, n_virtual, r, s, p, q, a, b, rs

      n = n_active
      n_occ = n_inactive + n_active
      n_virtual = size(energies) - n_occ
      energy = 0.0_dp
      if (n_virtual < 1) return

      call make_a7(h1, h2, dm1, dm2, dm3, rm2, a7)

      ! z(rs,p,q) = (r q|s p); norm = z(p,q) rm2(p,q,b,a) z(a,b) / 2 and the
      ! energy the same with a7(p,q,a,b).
      allocate (z(n_virtual*n_virtual, n, n), mn(n, n, n, n), mh(n, n, n, n))
      do q = 1, n
         do p = 1, n
            do s = 1, n_virtual
               do r = 1, n_virtual
                  rs = r + (s - 1)*n_virtual
                  z(rs, p, q) = apap(q, n_occ + r, p, n_occ + s)
               end do
            end do
         end do
      end do
      do b = 1, n
         do a = 1, n
            do q = 1, n
               do p = 1, n
                  mn(p, q, a, b) = rm2(p, q, b, a)
                  mh(p, q, a, b) = a7(p, q, a, b)
               end do
            end do
         end do
      end do
      allocate (norm(n_virtual*n_virtual), h(n_virtual*n_virtual))
      allocate (diff(n_virtual*n_virtual))
      norm = 0.0_dp
      h = 0.0_dp
      call bilinear(n_virtual*n_virtual, n*n, n*n, z, mn, z, 0.5_dp, norm)
      call bilinear(n_virtual*n_virtual, n*n, n*n, z, mh, z, 0.5_dp, h)
      do s = 1, n_virtual
         do r = 1, n_virtual
            diff(r + (s - 1)*n_virtual) = energies(n_occ + r) + energies(n_occ + s)
         end do
      end do
      energy = class_energy(norm, h, diff)
   end function class_srs

   subroutine make_a7(h1, h2, dm1, dm2, dm3, rm2, a7)
      !! `rm2(i,j,k,l)`, the normal-ordered pair density, and `a7(p,q,a,b)`
      real(dp), intent(in) :: h1(:, :), h2(:, :, :, :), dm1(:, :), dm2(:, :, :, :)
      real(dp), intent(in) :: dm3(:, :, :, :, :, :)
      real(dp), allocatable, intent(out) :: rm2(:, :, :, :), a7(:, :, :, :)

      real(dp), allocatable :: rm3(:, :, :, :, :, :)
      real(dp) :: val
      integer :: n, i, j, k, l, m, mm, p, q, a, b

      n = size(h1, 1)
      allocate (rm2(n, n, n, n), rm3(n, n, n, n, n, n), a7(n, n, n, n))
      ! rm2(i,j,k,l) = dm2(i,l,j,k) - dm1(i,k) delta(j,l)
      do l = 1, n
         do k = 1, n
            do j = 1, n
               do i = 1, n
                  rm2(i, j, k, l) = dm2(i, l, j, k)
                  if (j == l) rm2(i, j, k, l) = rm2(i, j, k, l) - dm1(i, k)
               end do
            end do
         end do
      end do
      ! rm3(i,j,k,l,m,n) = dm3(i,n,j,m,k,l) - delta(j,n) dm2(i,m,k,l)
      !                  - delta(k,m) rm2(i,j,l,n) - delta(k,n) rm2(i,j,m,l)
      do mm = 1, n
         do m = 1, n
            do l = 1, n
               do k = 1, n
                  do j = 1, n
                     do i = 1, n
                        val = dm3(i, mm, j, m, k, l)
                        if (j == mm) val = val - dm2(i, m, k, l)
                        if (k == m) val = val - rm2(i, j, l, mm)
                        if (k == mm) val = val - rm2(i, j, m, l)
                        rm3(i, j, k, l, m, mm) = val
                     end do
                  end do
               end do
            end do
         end do
      end do

      !$omp parallel do default(shared) private(p, q, a, i, j, k, val) collapse(2)
      do b = 1, n
         do a = 1, n
            do q = 1, n
               do p = 1, n
                  val = 0.0_dp
                  do i = 1, n
                     val = val - h1(b, i)*rm2(p, q, i, a) - h1(a, i)*rm2(p, q, b, i)
                     do j = 1, n
                        val = val - h2(b, a, i, j)*rm2(p, q, i, j)
                        do k = 1, n
                           val = val - h2(k, b, i, j)*rm3(p, q, k, i, j, a) &
                                 - h2(k, a, i, j)*rm3(p, q, k, i, b, j)
                        end do
                     end do
                  end do
                  a7(p, q, a, b) = val
               end do
            end do
         end do
      end do
      !$omp end parallel do
   end subroutine make_a7

   ! ---- S_ij: two core, two electrons removed from the active space --------

   function class_sij(h1, h2, dm1, dm2, dm3, apap, energies, n_inactive, n_active) &
      result(energy)
      !! `S_ij^(+2)`
      real(dp), intent(in) :: h1(:, :), h2(:, :, :, :), dm1(:, :), dm2(:, :, :, :)
      real(dp), intent(in) :: dm3(:, :, :, :, :, :)
      real(dp), intent(in) :: apap(:, :, :, :)       !! (t p|u q)
      real(dp), intent(in) :: energies(:)
      integer, intent(in) :: n_inactive, n_active
      real(dp) :: energy

      real(dp), allocatable :: hdm1(:, :), hdm2(:, :, :, :), hdm3(:, :, :, :, :, :)
      real(dp), allocatable :: a9(:, :, :, :), z(:, :, :), norm(:), h(:), diff(:)
      integer :: n, i, j, p, q, ij, a

      n = n_active
      energy = 0.0_dp
      if (n_inactive < 1) return

      allocate (hdm1(n, n))
      do a = 1, n
         do p = 1, n
            hdm1(p, a) = -dm1(a, p)
         end do
         hdm1(a, a) = hdm1(a, a) + 2.0_dp
      end do
      call make_hdm2(dm1, dm2, hdm2)
      call make_hdm3(dm1, dm2, dm3, hdm2, hdm3)
      call make_a9(h1, h2, hdm2, hdm3, a9)

      ! z(ij,p,q) = (i q|j p); norm = z(p,q) hdm2(p,q,a,b) z(a,b) / 2
      allocate (z(n_inactive*n_inactive, n, n))
      do q = 1, n
         do p = 1, n
            do j = 1, n_inactive
               do i = 1, n_inactive
                  ij = i + (j - 1)*n_inactive
                  z(ij, p, q) = apap(q, i, p, j)
               end do
            end do
         end do
      end do
      allocate (norm(n_inactive*n_inactive), h(n_inactive*n_inactive))
      allocate (diff(n_inactive*n_inactive))
      norm = 0.0_dp
      h = 0.0_dp
      call bilinear(n_inactive*n_inactive, n*n, n*n, z, hdm2, z, 0.5_dp, norm)
      call bilinear(n_inactive*n_inactive, n*n, n*n, z, a9, z, 0.5_dp, h)
      do j = 1, n_inactive
         do i = 1, n_inactive
            diff(i + (j - 1)*n_inactive) = -(energies(i) + energies(j))
         end do
      end do
      energy = class_energy(norm, h, diff)
   end function class_sij

   subroutine make_hdm2(dm1, dm2, hdm2)
      !! The two-hole density `hdm2(i,j,k,l)`
      real(dp), intent(in) :: dm1(:, :), dm2(:, :, :, :)
      real(dp), allocatable, intent(out) :: hdm2(:, :, :, :)

      real(dp) :: val
      integer :: n, i, j, k, l

      n = size(dm1, 1)
      allocate (hdm2(n, n, n, n))
      do l = 1, n
         do k = 1, n
            do j = 1, n
               do i = 1, n
                  ! dm2'(k,l,i,j) = dm2(k,i,l,j) - delta(l,i) dm1(k,j)
                  val = dm2(k, i, l, j)
                  if (l == i) val = val - dm1(k, j)
                  if (i == l) val = val + dm1(k, j)
                  if (j == k) val = val + dm1(l, i)
                  if (i == k) val = val - 2.0_dp*dm1(l, j)
                  if (j == l) val = val - 2.0_dp*dm1(k, i)
                  if (i == l .and. j == k) val = val - 2.0_dp
                  if (i == k .and. j == l) val = val + 4.0_dp
                  hdm2(i, j, k, l) = val
               end do
            end do
         end do
      end do
   end subroutine make_hdm2

   subroutine make_hdm3(dm1, dm2, dm3, hdm2, hdm3)
      !! The three-hole density `hdm3(p,q,r,a,b,c)`
      real(dp), intent(in) :: dm1(:, :), dm2(:, :, :, :), dm3(:, :, :, :, :, :)
      real(dp), intent(in) :: hdm2(:, :, :, :)
      real(dp), allocatable, intent(out) :: hdm3(:, :, :, :, :, :)

      real(dp) :: val
      integer :: n, p, q, r, a, b, c

      n = size(dm1, 1)
      allocate (hdm3(n, n, n, n, n, n))
      do c = 1, n
         do b = 1, n
            do a = 1, n
               do r = 1, n
                  do q = 1, n
                     do p = 1, n
                        val = -dm3(b, q, a, p, c, r)
                        if (p == b) val = val - hdm2(q, r, a, c)
                        if (b == r) val = val - hdm2(p, q, a, c)
                        if (b == q) val = val + 2.0_dp*hdm2(p, r, a, c)
                        if (a == p) val = val + 2.0_dp*dm2(b, q, c, r)
                        if (a == p .and. c == r) val = val - 4.0_dp*dm1(b, q)
                        if (c == r) val = val + 2.0_dp*dm2(b, q, a, p)
                        if (a == r .and. p == c) val = val + 2.0_dp*dm1(b, q)
                        if (a == r) val = val - dm2(b, q, c, p)
                        hdm3(p, q, r, a, b, c) = val
                     end do
                  end do
               end do
            end do
         end do
      end do
   end subroutine make_hdm3

   subroutine make_a9(h1, h2, hdm2, hdm3, a9)
      !! `a9(p,q,a,b)`, the active energy of an `S_ij` function
      real(dp), intent(in) :: h1(:, :), h2(:, :, :, :), hdm2(:, :, :, :)
      real(dp), intent(in) :: hdm3(:, :, :, :, :, :)
      real(dp), allocatable, intent(out) :: a9(:, :, :, :)

      real(dp), allocatable :: s1(:, :), s2(:, :)
      real(dp) :: val
      integer :: n, p, q, a, b, i, j, k

      n = size(h1, 1)
      ! s1(j,b) = sum_i h2(i,j,i,b), s2(i,b) = sum_j h2(i,j,j,b)
      allocate (s1(n, n), s2(n, n), a9(n, n, n, n))
      s1 = 0.0_dp
      s2 = 0.0_dp
      do b = 1, n
         do j = 1, n
            do i = 1, n
               s1(j, b) = s1(j, b) + h2(i, j, i, b)
               s2(j, b) = s2(j, b) + h2(j, i, i, b)
            end do
         end do
      end do

      !$omp parallel do default(shared) private(p, q, a, i, j, k, val) collapse(2)
      do b = 1, n
         do a = 1, n
            do q = 1, n
               do p = 1, n
                  val = 0.0_dp
                  do i = 1, n
                     val = val + h1(i, b)*hdm2(p, q, a, i) + h1(i, a)*hdm2(p, q, i, b) &
                           + 2.0_dp*s1(i, b)*hdm2(p, q, a, i) - s2(i, b)*hdm2(p, q, a, i) &
                           - s2(i, a)*hdm2(p, q, i, b) + 2.0_dp*s1(i, a)*hdm2(p, q, i, b)
                     do j = 1, n
                        val = val - h2(i, j, b, a)*hdm2(p, q, j, i)
                        do k = 1, n
                           val = val - h2(i, j, k, b)*hdm3(p, k, q, a, i, j) &
                                 - h2(i, j, k, a)*hdm3(p, q, k, j, b, i)
                        end do
                     end do
                  end do
                  a9(p, q, a, b) = val
               end do
            end do
         end do
      end do
      !$omp end parallel do
   end subroutine make_a9

   ! ---- S_ir: one core, one virtual, the active electron count unchanged ---

   function class_sir(h1, h2, dm1, dm2, dm3, h1eff, aapp, apap, energies, n_inactive, &
                      n_active) result(energy)
      !! `S_ir^(0)'`
      real(dp), intent(in) :: h1(:, :), h2(:, :, :, :), dm1(:, :), dm2(:, :, :, :)
      real(dp), intent(in) :: dm3(:, :, :, :, :, :), h1eff(:, :)
      real(dp), intent(in) :: aapp(:, :, :, :)       !! (t u|p q)
      real(dp), intent(in) :: apap(:, :, :, :)       !! (t p|u q)
      real(dp), intent(in) :: energies(:)
      integer, intent(in) :: n_inactive, n_active
      real(dp) :: energy

      real(dp), allocatable :: a12(:, :, :, :), a13(:, :, :, :), m2(:, :, :, :)
      real(dp), allocatable :: m5(:, :, :, :), x1(:, :, :), x2(:, :, :), hv(:)
      real(dp), allocatable :: norm(:), h(:), diff(:), tr(:)
      integer :: n, n_occ, n_virtual, n_rows, i, r, ir, p, q, a, b

      n = n_active
      n_occ = n_inactive + n_active
      n_virtual = size(energies) - n_occ
      energy = 0.0_dp
      if (n_inactive < 1 .or. n_virtual < 1) return

      call make_a12(h1, h2, dm2, dm3, a12)
      call make_a13(h1, h2, dm1, dm2, dm3, a13)

      ! Rows are (i,r) pairs. x1(ir,p,q) = (r i|p q), x2(ir,p,q) = (r q|i p),
      ! hv(ir) = h_eff(r,i).
      n_rows = n_inactive*n_virtual
      allocate (x1(n_rows, n, n), x2(n_rows, n, n), hv(n_rows), diff(n_rows))
      do q = 1, n
         do p = 1, n
            do r = 1, n_virtual
               do i = 1, n_inactive
                  ir = i + (r - 1)*n_inactive
                  x1(ir, p, q) = aapp(p, q, n_occ + r, i)
                  x2(ir, p, q) = apap(q, n_occ + r, p, i)
               end do
            end do
         end do
      end do
      do r = 1, n_virtual
         do i = 1, n_inactive
            ir = i + (r - 1)*n_inactive
            hv(ir) = h1eff(n_occ + r, i)
            diff(ir) = energies(n_occ + r) - energies(i)
         end do
      end do

      ! m2(p,q,a,b) = dm2(q,p,a,b), m5(p,q,a,b) = dm2(q,b,a,p)
      allocate (m2(n, n, n, n), m5(n, n, n, n))
      do b = 1, n
         do a = 1, n
            do q = 1, n
               do p = 1, n
                  m2(p, q, a, b) = dm2(q, p, a, b)
                  m5(p, q, a, b) = dm2(q, b, a, p)
               end do
            end do
         end do
      end do

      allocate (norm(n_rows), h(n_rows), tr(n_rows))
      norm = 0.0_dp
      h = 0.0_dp
      call bilinear(n_rows, n*n, n*n, x1, m2, x1, 2.0_dp, norm)
      call bilinear(n_rows, n*n, n*n, x1, m2, x2, -1.0_dp, norm)
      call bilinear(n_rows, n*n, n*n, x2, m2, x1, -1.0_dp, norm)
      call bilinear(n_rows, n*n, n*n, x2, m5, x2, -1.0_dp, norm)
      ! 2 sum_aqb x2(a,q) x2(a,b) dm1(q,b): a sum over the shared first index
      do a = 1, n
         call bilinear(n_rows, n, n, x2(:, a, :), dm1, x2(:, a, :), 2.0_dp, norm)
      end do
      ! sum_pq x2(p,q) dm1(q,p) (sum_a x2(a,a) + 4 x1-part) and the h_eff terms
      tr = 0.0_dp
      do a = 1, n
         tr = tr + x2(:, a, a)
      end do
      do q = 1, n
         do p = 1, n
            norm = norm + x2(:, p, q)*dm1(q, p)*tr &
                   + 4.0_dp*x1(:, p, q)*hv*dm1(q, p) &
                   - 2.0_dp*x2(:, p, q)*hv*dm1(q, p)
         end do
      end do
      norm = norm + 2.0_dp*hv*hv

      call bilinear(n_rows, n*n, n*n, x1, a12, x1, 2.0_dp, h)
      call bilinear(n_rows, n*n, n*n, x1, a12, x2, -1.0_dp, h)
      call bilinear(n_rows, n*n, n*n, x2, a12, x1, -1.0_dp, h)
      call bilinear(n_rows, n*n, n*n, x2, a13, x2, 1.0_dp, h)
      energy = class_energy(norm, h, diff)
   end function class_sir

   subroutine make_a12(h1, h2, dm2, dm3, a12)
      !! `a12(p,q,a,b)`
      real(dp), intent(in) :: h1(:, :), h2(:, :, :, :), dm2(:, :, :, :)
      real(dp), intent(in) :: dm3(:, :, :, :, :, :)
      real(dp), allocatable, intent(out) :: a12(:, :, :, :)

      real(dp), allocatable :: gg(:, :)
      real(dp) :: val
      integer :: n, p, q, a, b, i, j, k

      n = size(h1, 1)
      gg = trace_coupling(h2)
      allocate (a12(n, n, n, n))
      !$omp parallel do default(shared) private(p, q, a, i, j, k, val) collapse(2)
      do b = 1, n
         do a = 1, n
            do q = 1, n
               do p = 1, n
                  val = 0.0_dp
                  do i = 1, n
                     val = val + h1(i, a)*dm2(q, p, i, b) - h1(b, i)*dm2(q, p, a, i) &
                           + gg(b, i)*dm2(q, p, a, i)
                     do j = 1, n
                        val = val - h2(b, i, j, a)*dm2(q, p, i, j)
                        do k = 1, n
                           val = val + h2(i, j, k, a)*dm3(q, p, j, b, i, k) &
                                 - h2(k, b, i, j)*dm3(q, p, a, j, k, i)
                        end do
                     end do
                  end do
                  a12(p, q, a, b) = val
               end do
            end do
         end do
      end do
      !$omp end parallel do
   end subroutine make_a12

   subroutine make_a13(h1, h2, dm1, dm2, dm3, a13)
      !! `a13(p,q,a,b)`
      real(dp), intent(in) :: h1(:, :), h2(:, :, :, :), dm1(:, :), dm2(:, :, :, :)
      real(dp), intent(in) :: dm3(:, :, :, :, :, :)
      real(dp), allocatable, intent(out) :: a13(:, :, :, :)

      real(dp), allocatable :: gg(:, :), hd(:, :), gd(:, :), md(:, :)
      real(dp) :: val
      integer :: n, p, q, a, b, i, j, k

      n = size(h1, 1)
      gg = trace_coupling(h2)
      ! Contractions the delta(p,a) terms share:
      ! hd(b,q) = sum_i h1(b,i) dm1(q,i), gd(b,q) = sum_k gg(b,k) dm1(q,k),
      ! md(b,q) = sum_mkl h2(m,b,k,l) dm2(q,l,m,k)
      allocate (hd(n, n), gd(n, n), md(n, n))
      hd = 0.0_dp
      gd = 0.0_dp
      md = 0.0_dp
      do q = 1, n
         do b = 1, n
            do i = 1, n
               hd(b, q) = hd(b, q) + h1(b, i)*dm1(q, i)
               gd(b, q) = gd(b, q) + gg(b, i)*dm1(q, i)
               do j = 1, n
                  do k = 1, n
                     md(b, q) = md(b, q) + h2(i, b, j, k)*dm2(q, k, i, j)
                  end do
               end do
            end do
         end do
      end do

      allocate (a13(n, n, n, n))
      !$omp parallel do default(shared) private(p, q, a, i, j, k, val) collapse(2)
      do b = 1, n
         do a = 1, n
            do q = 1, n
               do p = 1, n
                  val = 2.0_dp*h1(p, a)*dm1(q, b)
                  if (p == a) val = val - 2.0_dp*hd(b, q) - 2.0_dp*md(b, q) &
                                    + 2.0_dp*gd(b, q)
                  do i = 1, n
                     val = val - h1(i, a)*dm2(q, b, i, p) + h1(b, i)*dm2(q, i, a, p) &
                           - 2.0_dp*h2(b, p, i, a)*dm1(q, i) &
                           - gg(b, i)*dm2(q, i, a, p)
                     do j = 1, n
                        val = val + h2(b, i, j, a)*dm2(q, j, i, p) &
                              + 2.0_dp*h2(i, p, j, a)*dm2(q, b, i, j)
                        do k = 1, n
                           val = val - h2(i, j, k, a)*dm3(q, b, j, p, i, k) &
                                 + h2(k, b, i, j)*dm3(q, j, a, p, k, i)
                        end do
                     end do
                  end do
                  a13(p, q, a, b) = val
               end do
            end do
         end do
      end do
      !$omp end parallel do
   end subroutine make_a13

   subroutine cas_reference_destroy(self)
      !! Release the CI vector
      class(cas_reference_t), intent(inout) :: self
      if (allocated(self%ci)) deallocate (self%ci)
      self%energy = 0.0_dp
   end subroutine cas_reference_destroy

end module mqc_czt_nevpt2
