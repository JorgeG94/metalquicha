!! Configuration interaction over an occupation-restricted active space
module mqc_ormas_ci
   !! What `mqc_ci` does for a complete active space, for a restricted one.
   !!
   !! ORMAS restricts which determinants exist, not what the Hamiltonian is, so
   !! every matrix element here is the same Slater rule it would be in a CAS.
   !! Only the bookkeeping differs: the determinants no longer form a rectangle,
   !! so a quantity indexed by one is a flat vector rather than a matrix, and
   !! reaching a determinant goes through `mqc_ormas_space`.
   !!
   !! **A subspace its window holds full is inactive, and one held empty is not
   !! there.** `ormas_solve` and `ormas_density_matrices` work over the other
   !! subspaces alone and put the closed ones back as the closed shell they are.
   !! It is exact, and it is what makes twelve frozen lone pairs beside six
   !! correlated bonds cost what the bonds do: otherwise the closure excites out
   !! of every closed pair, twenty times the determinants and four times the
   !! orbital pairs, for terms that a closed shell gives by formula.
   use pic_types, only: dp, int64
   use pic_io, only: to_char
   use pic_lapack_interfaces, only: pic_syev
   use mqc_error, only: error_t, ERROR_VALIDATION
   use mqc_determinants, only: link_table_t, string_address, build_link_table, &
                               excitation_phase, n_strings
   use mqc_ci, only: sigma_vector, absorb_one_electron
   use mqc_davidson, only: sigma_operator_t, davidson_flat, SPIN_PENALTY
   use pic_blas_interfaces, only: pic_gemm
   use mqc_ormas_space, only: ormas_space_t, ormas_closure_t, closure_address, &
                              build_ormas_closure, ormas_strings, ormas_string_address, &
                              build_ormas_space
   use mqc_ormas_product, only: ormas_plan_t, plan_ormas_product, ormas_product, &
                                ormas_pair_products, average_exchange, ormas_team_size
   implicit none
   private

   public :: ormas_diagonal
   public :: full_space_index
   public :: ormas_sigma
   public :: ormas_lowest
   public :: ormas_sigma_direct
   public :: ormas_sigma_tiled
   public :: ormas_solve
   public :: penalise_spin
   public :: ormas_gather
   public :: build_ormas_links

   integer(int64), parameter :: GATHER_BUDGET = 256_int64*1024_int64*1024_int64
      !! Bytes the excitation intermediate may occupy at once. It is built one
      !! run of alpha strings at a time and consumed before the next, so a
      !! larger space means more runs, not a larger array.
   integer, parameter :: SOLVE_ITERATIONS = 600
      !! Davidson iterations of an `ormas_solve` that is not told how many
   ! Converged in tens, unless the start is nearly another state. An orbital
   ! optimiser's is, when a long first step has carried the last vector to an
   ! excited state's side: the lowest root then grows out of an overlap of
   ! 1e-6, and N2 with one hole needed 252 where the solver's own 200 ended the
   ! whole optimisation, once in twenty to fifty runs.
   public :: ormas_density_matrices
   public :: ormas_transition_densities
   ! For `mqc_ormas_response`, which takes the closed subspaces out the same way.
   public :: closed_split_t
   public :: split_closed_subspaces
   public :: fold_closed_shell

   type, extends(sigma_operator_t) :: ormas_operator_t
      !! The restricted Hamiltonian, as something Davidson can multiply by
      !!
      !! Holds what `ormas_product` and, for a tensor that one does not take,
      !! `ormas_sigma_tiled` need, and nothing else. The vector it
      !! is handed is already flat: a restricted space has no rectangle to
      !! reshape into.
      type(ormas_space_t), pointer :: space => null()
      type(ormas_closure_t), pointer :: closure => null()
      real(dp), pointer :: folded(:, :) => null()
      type(link_table_t), pointer :: alpha_table => null(), beta_table => null()
      type(ormas_plan_t), pointer :: plan => null()
   contains
      procedure :: apply => ormas_apply
   end type ormas_operator_t

   type :: closed_split_t
      !! A partition with its closed subspaces taken out
      type(ormas_space_t) :: open
         !! What is left. Its determinants are the whole space's, in the same
         !! order: a closed subspace contributes one string to every class.
      integer, allocatable :: open_orbital(:)   !! Active orbital of each of `open`'s
      integer, allocatable :: full_orbital(:)   !! Active orbitals held doubly occupied
      real(dp), allocatable :: sign(:)
         !! (space%n_determinants) what a coefficient over `open` is multiplied
         !! by to be one over the whole space: the creation operators of a full
         !! subspace pass those of the open ones before it. Unallocated where
         !! every sign is plus.
      logical :: reduced = .false.
         !! Whether there was a closed subspace to take out
   contains
      procedure :: destroy => closed_split_destroy
   end type closed_split_t

contains

   subroutine split_closed_subspaces(space, split, error)
      !! Take out the subspaces the windows hold full or empty
      !!
      !! Leaves `split%reduced` false when there is none, or nothing else.
      type(ormas_space_t), intent(in) :: space
      type(closed_split_t), intent(out) :: split
      type(error_t), intent(inout) :: error

      logical :: full(space%n_subspaces), open (space%n_subspaces)
      integer, allocatable :: first(:), low(:), high(:)
      integer(int64) :: at, a
      integer :: k, p, n_open, n_full, ga, gb, hops_a, hops_b, n_here

      if (error%has_error()) return
      full = space%min_electrons == 2*space%n_orbitals
      open = .not. (full .or. space%max_electrons == 0)
      if (all(open) .or. .not. any(open)) return

      n_open = 0
      n_full = 0
      allocate (first(0))
      allocate (split%open_orbital(sum(space%n_orbitals, mask=open)))
      allocate (split%full_orbital(sum(space%n_orbitals, mask=full)))
      do k = 1, space%n_subspaces
         if (open (k)) first = [first, n_open + 1]
         do p = space%first_orbital(k), space%first_orbital(k) + space%n_orbitals(k) - 1
            if (open (k)) then
               n_open = n_open + 1
               split%open_orbital(n_open) = p
            else if (full(k)) then
               n_full = n_full + 1
               split%full_orbital(n_full) = p
            end if
         end do
      end do
      low = pack(space%min_electrons, open)
      high = pack(space%max_electrons, open)
      call build_ormas_space(first, n_open, space%n_alpha - n_full, &
                             space%n_beta - n_full, low, high, split%open, error)
      if (error%has_error()) return
      if (split%open%n_determinants /= space%n_determinants) then
         call error%set(ERROR_VALIDATION, "taking the closed subspaces out of the "// &
                        "partition changed its determinants from "// &
                        to_char(space%n_determinants)//" to "// &
                        to_char(split%open%n_determinants)//".")
         return
      end if
      split%reduced = .true.
      if (all(mod(space%n_orbitals, 2) == 0 .or. .not. full)) return

      allocate (split%sign(space%n_determinants))
      split%sign = 1.0_dp
      do ga = 1, space%n_alpha_classes
         hops_a = 0
         n_here = 0
         do k = 1, space%n_subspaces
            if (full(k)) hops_a = hops_a + space%n_orbitals(k)*n_here
            if (open (k)) n_here = n_here + space%alpha_class(k, ga)
         end do
         do gb = 1, space%n_beta_classes
            if (.not. space%compatible(gb, ga)) cycle
            hops_b = 0
            n_here = 0
            do k = 1, space%n_subspaces
               if (full(k)) hops_b = hops_b + space%n_orbitals(k)*n_here
               if (open (k)) n_here = n_here + space%beta_class(k, gb)
            end do
            if (mod(hops_a + hops_b, 2) == 0) cycle
            do a = space%alpha_offset(ga) + 1_int64, space%alpha_offset(ga + 1)
               at = space%alpha_base(a) + space%block_offset(gb, ga)
               split%sign(at + 1:at + space%beta_class_size(gb)) = -1.0_dp
            end do
         end do
      end do
   end subroutine split_closed_subspaces

   subroutine closed_split_destroy(this)
      !! Give back everything the split holds
      class(closed_split_t), intent(inout) :: this

      call this%open%destroy()
      if (allocated(this%open_orbital)) deallocate (this%open_orbital)
      if (allocated(this%full_orbital)) deallocate (this%full_orbital)
      if (allocated(this%sign)) deallocate (this%sign)
      this%reduced = .false.
   end subroutine closed_split_destroy

   subroutine fold_closed_shell(split, h1e, eri, h_open, eri_open, closed_energy)
      !! The integrals the open subspaces see, with the full ones' mean field in
      type(closed_split_t), intent(in) :: split
      real(dp), intent(in) :: h1e(:, :), eri(:, :, :, :)   !! chemist (pq|rs)
      real(dp), allocatable, intent(out) :: h_open(:, :), eri_open(:, :, :, :)
      real(dp), intent(out) :: closed_energy   !! Of the full subspaces alone

      integer :: i, j, p, q

      closed_energy = 0.0_dp
      associate (o => split%open_orbital, c => split%full_orbital)
         h_open = h1e(o, o)
         eri_open = eri(o, o, o, o)
         do i = 1, size(c)
            do q = 1, size(o)
               do p = 1, size(o)
                  h_open(p, q) = h_open(p, q) + 2.0_dp*eri(o(p), o(q), c(i), c(i)) &
                                 - eri(o(p), c(i), c(i), o(q))
               end do
            end do
            closed_energy = closed_energy + 2.0_dp*h1e(c(i), c(i))
            do j = 1, size(c)
               closed_energy = closed_energy + 2.0_dp*eri(c(i), c(i), c(j), c(j)) &
                               - eri(c(i), c(j), c(j), c(i))
            end do
         end do
      end associate
   end subroutine fold_closed_shell

   subroutine unfold_closed_shell(split, n_orbitals, dm1_open, dm2_open, dm1, dm2)
      !! The density matrices with the full subspaces' closed shell put back
      !!
      !! The wave function is a product, so an element with a closed index has
      !! no cumulant: it is `D_pq D_rs - D_ps D_rq/2`.
      type(closed_split_t), intent(in) :: split
      integer, intent(in) :: n_orbitals
      real(dp), intent(in) :: dm1_open(:, :), dm2_open(:, :, :, :)
      real(dp), allocatable, intent(out) :: dm1(:, :), dm2(:, :, :, :)

      integer :: i, p, q, r, s

      allocate (dm1(n_orbitals, n_orbitals))
      allocate (dm2(n_orbitals, n_orbitals, n_orbitals, n_orbitals))
      dm1 = 0.0_dp
      do i = 1, size(split%full_orbital)
         dm1(split%full_orbital(i), split%full_orbital(i)) = 2.0_dp
      end do
      dm1(split%open_orbital, split%open_orbital) = dm1_open
      do s = 1, n_orbitals
         do r = 1, n_orbitals
            do q = 1, n_orbitals
               do p = 1, n_orbitals
                  dm2(p, q, r, s) = dm1(p, q)*dm1(r, s) - 0.5_dp*dm1(p, s)*dm1(r, q)
               end do
            end do
         end do
      end do
      associate (o => split%open_orbital)
         dm2(o, o, o, o) = dm2_open
      end associate
   end subroutine unfold_closed_shell

   pure subroutine occupied_orbitals(string, n_orbitals, orbitals, n_found)
      !! The orbitals a string occupies, ascending
      integer(int64), intent(in) :: string
      integer, intent(in) :: n_orbitals
      integer, intent(out) :: orbitals(:)
      integer, intent(out) :: n_found

      integer :: p

      n_found = 0
      do p = 1, n_orbitals
         if (btest(string, p - 1)) then
            n_found = n_found + 1
            orbitals(n_found) = p
         end if
      end do
   end subroutine occupied_orbitals

   subroutine string_terms(strings, n_orbitals, n_electrons, h1e, coulomb, exchange, &
                           one_body, same_spin, screened, occupied)
      !! Everything about a diagonal element that one spin decides alone
      !!
      !! Three things per string: its one-electron sum, its own Coulomb and
      !! exchange, and the vector `screened(q) = sum over occupied p of
      !! (pp|qq)`, which turns the opposite-spin Coulomb term of a determinant
      !! into a single sum over the other spin's electrons.
      integer(int64), intent(in) :: strings(:)
      integer, intent(in) :: n_orbitals, n_electrons
      real(dp), intent(in) :: h1e(:, :), coulomb(:, :), exchange(:, :)
      real(dp), intent(out) :: one_body(:), same_spin(:)
      real(dp), intent(out) :: screened(:, :)
      integer, intent(out) :: occupied(:, :)

      integer :: s, ip, iq, p, q, n_found

      do s = 1, size(strings)
         call occupied_orbitals(strings(s), n_orbitals, occupied(:, s), n_found)

         one_body(s) = 0.0_dp
         same_spin(s) = 0.0_dp
         screened(:, s) = 0.0_dp

         do ip = 1, n_electrons
            p = occupied(ip, s)
            one_body(s) = one_body(s) + h1e(p, p)
            screened(:, s) = screened(:, s) + coulomb(p, :)
            ! Pairs once each, which is where the usual half goes.
            do iq = ip + 1, n_electrons
               q = occupied(iq, s)
               same_spin(s) = same_spin(s) + coulomb(p, q) - exchange(p, q)
            end do
         end do
      end do
   end subroutine string_terms

   subroutine ormas_diagonal(space, alpha, beta, h1e, eri, diagonal, error)
      !! `<D|H|D>` for every determinant of the space
      !!
      !! For a determinant occupying orbitals `A` with alpha spin and `B` with
      !! beta,
      !!
      !!     sum_{p in A} h_pp + sum_{p in B} h_pp
      !!       + sum_{p<q in A} [(pp|qq) - (pq|qp)]
      !!       + sum_{p<q in B} [(pp|qq) - (pq|qp)]
      !!       + sum_{p in A} sum_{q in B} (pp|qq)
      !!
      !! Coulomb and exchange within a spin, Coulomb only between the two,
      !! because electrons of opposite spin do not exchange.
      !!
      !! Takes the raw integrals, **not** the folded tensor: folding rearranges
      !! the Hamiltonian for `E_pq E_rs` and its diagonal is not the diagonal of
      !! anything physical.
      type(ormas_space_t), intent(in) :: space
      integer(int64), intent(in) :: alpha(:), beta(:)   !! As `ormas_strings` gives them
      real(dp), intent(in) :: h1e(:, :)                 !! (norb, norb), symmetric
      real(dp), intent(in) :: eri(:, :, :, :)           !! chemist (pq|rs)
      real(dp), allocatable, intent(out) :: diagonal(:)  !! (n_determinants)
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: coulomb(:, :), exchange(:, :)
      real(dp), allocatable :: one_a(:), same_a(:), screen_a(:, :)
      real(dp), allocatable :: one_b(:), same_b(:), screen_b(:, :)
      integer, allocatable :: occ_a(:, :), occ_b(:, :)
      real(dp) :: cross, alpha_part
      integer :: norb, na, nb, p, q, ga, gb, iq
      integer(int64) :: a, b, at

      if (error%has_error()) return

      norb = space%n_active_orbitals
      if (size(h1e, 1) /= norb .or. size(h1e, 2) /= norb .or. any(shape(eri) /= norb)) then
         call error%set(ERROR_VALIDATION, "the integrals are over "// &
                        to_char(size(h1e, 1))//" orbitals and the partition covers "// &
                        to_char(norb)//".")
         return
      end if

      na = size(alpha)
      nb = size(beta)

      ! The only integrals a diagonal element ever sees.
      allocate (coulomb(norb, norb), exchange(norb, norb))
      do q = 1, norb
         do p = 1, norb
            coulomb(p, q) = eri(p, p, q, q)
            exchange(p, q) = eri(p, q, q, p)
         end do
      end do

      allocate (one_a(na), same_a(na), screen_a(norb, na))
      allocate (one_b(nb), same_b(nb), screen_b(norb, nb))
      allocate (occ_a(max(space%n_alpha, 1), na), occ_b(max(space%n_beta, 1), nb))

      call string_terms(alpha, norb, space%n_alpha, h1e, coulomb, exchange, &
                        one_a, same_a, screen_a, occ_a)
      call string_terms(beta, norb, space%n_beta, h1e, coulomb, exchange, &
                        one_b, same_b, screen_b, occ_b)

      allocate (diagonal(space%n_determinants))

      !$omp parallel do default(shared) schedule(static) &
      !$omp   num_threads(ormas_team_size(space)) &
      !$omp   private(a, b, at, ga, gb, iq, alpha_part, cross)
      do a = 1_int64, size(alpha, kind=int64)
         ga = space%alpha_string_class(a)
         alpha_part = one_a(a) + same_a(a)
         do gb = 1, space%n_beta_classes
            if (.not. space%compatible(gb, ga)) cycle
            at = space%alpha_base(a) + space%block_offset(gb, ga)
            do b = space%beta_offset(gb) + 1_int64, space%beta_offset(gb + 1)
               cross = 0.0_dp
               do iq = 1, space%n_beta
                  cross = cross + screen_a(occ_b(iq, b), a)
               end do
               at = at + 1_int64
               diagonal(at) = alpha_part + one_b(b) + same_b(b) + cross
            end do
         end do
      end do
      !$omp end parallel do

      deallocate (coulomb, exchange, one_a, same_a, screen_a, one_b, same_b, screen_b)
      deallocate (occ_a, occ_b)
   end subroutine ormas_diagonal

   subroutine full_space_index(space, alpha, beta, in_alpha, in_beta, from_alpha, from_beta)
      !! Where each of the space's strings sits in the unrestricted list
      !!
      !! The restricted space groups its strings by occupation class; the
      !! complete space orders them by bit pattern. `in_*` maps class order to
      !! bit-pattern order and `from_*` inverts it.
      type(ormas_space_t), intent(in) :: space
      integer(int64), intent(in) :: alpha(:), beta(:)
      integer, allocatable, intent(out) :: in_alpha(:), in_beta(:)
      integer, allocatable, intent(out), optional :: from_alpha(:), from_beta(:)

      integer :: i

      allocate (in_alpha(size(alpha)), in_beta(size(beta)))
      do i = 1, size(alpha)
         in_alpha(i) = string_address(space%n_active_orbitals, space%n_alpha, alpha(i))
      end do
      do i = 1, size(beta)
         in_beta(i) = string_address(space%n_active_orbitals, space%n_beta, beta(i))
      end do

      ! The inverse is indexed by the *complete-space* address, which runs to
      ! `n_strings` whatever this space keeps -- so it is sized by that and not
      ! by the kept count. They coincide only when nothing was pruned; where
      ! `drop_unreachable_classes` removed a class, sizing by the kept count
      ! wrote past the end of the array. A dropped string keeps its zero, which
      ! is not a valid position and so reads as "not in this space".
      if (present(from_alpha)) then
         allocate (from_alpha(n_strings(space%n_active_orbitals, space%n_alpha)))
         from_alpha = 0
         do i = 1, size(alpha)
            from_alpha(in_alpha(i)) = i
         end do
      end if
      if (present(from_beta)) then
         allocate (from_beta(n_strings(space%n_active_orbitals, space%n_beta)))
         from_beta = 0
         do i = 1, size(beta)
            from_beta(in_beta(i)) = i
         end do
      end if
   end subroutine full_space_index

   subroutine ormas_sigma(space, folded, alpha_table, beta_table, in_alpha, in_beta, &
                          ci, sigma, error)
      !! `sigma = P H P c`, with `P` the projection onto the restricted space
      !!
      !! Spread the vector over the complete space, putting zero everywhere the
      !! restriction excludes; apply the complete-space Hamiltonian; keep only
      !! what lands back inside. Because the vector vanishes outside, the sum
      !! that reaches an in-space determinant runs only over in-space
      !! determinants, so this *is* the restricted Hamiltonian and not an
      !! approximation to it.
      !!
      !! The work is that of the complete space, so this is the reference the
      !! direct build is checked against rather than the route that makes a
      !! restricted space worth having.
      type(ormas_space_t), intent(in) :: space
      real(dp), intent(in) :: folded(:, :)
      type(link_table_t), intent(in) :: alpha_table, beta_table
      integer, intent(in) :: in_alpha(:), in_beta(:)
      real(dp), intent(in) :: ci(:)                  !! (n_determinants)
      real(dp), intent(out) :: sigma(:)              !! (n_determinants)
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: embedded(:, :), acted(:, :)
      integer :: ia, ib, ga, gb
      integer(int64) :: at

      if (error%has_error()) return

      allocate (embedded(alpha_table%n_strings, beta_table%n_strings))
      allocate (acted(alpha_table%n_strings, beta_table%n_strings))
      embedded = 0.0_dp

      do ia = 1, size(in_alpha)
         ga = space%alpha_string_class(ia)
         do ib = 1, size(in_beta)
            gb = space%beta_string_class(ib)
            if (.not. space%compatible(gb, ga)) cycle
            at = determinant_address_local(space, ia, ib)
            embedded(in_alpha(ia), in_beta(ib)) = ci(at)
         end do
      end do

      call sigma_vector(folded, embedded, alpha_table, beta_table, acted, error)
      if (error%has_error()) return

      do ia = 1, size(in_alpha)
         ga = space%alpha_string_class(ia)
         do ib = 1, size(in_beta)
            gb = space%beta_string_class(ib)
            if (.not. space%compatible(gb, ga)) cycle
            at = determinant_address_local(space, ia, ib)
            sigma(at) = acted(in_alpha(ia), in_beta(ib))
         end do
      end do

      deallocate (embedded, acted)
   end subroutine ormas_sigma

   pure function determinant_address_local(space, ia, ib) result(at)
      !! `determinant_address`, spelled out again
      ! TODO(mqc): a second copy of the address formula, free to drift from the
      ! one in `mqc_ormas_space`. That module is already used here and exports
      ! `determinant_address`, so there is no circular dependency to avoid.
      type(ormas_space_t), intent(in) :: space
      integer, intent(in) :: ia, ib
      integer(int64) :: at

      integer :: ga, gb

      ga = space%alpha_string_class(ia)
      gb = space%beta_string_class(ib)
      at = space%alpha_base(ia) + space%block_offset(gb, ga) &
           + (int(ib, int64) - space%beta_offset(gb))
   end function determinant_address_local

   subroutine ormas_lowest(space, folded, alpha_table, beta_table, in_alpha, in_beta, &
                           n_roots, energies, error)
      !! The lowest eigenvalues of the restricted Hamiltonian, densely
      !!
      !! Builds the matrix a column at a time by applying `ormas_sigma` to each
      !! unit vector, then diagonalises it: one sigma per determinant, so only
      !! sane while the space is small.
      type(ormas_space_t), intent(in) :: space
      real(dp), intent(in) :: folded(:, :)
      type(link_table_t), intent(in) :: alpha_table, beta_table
      integer, intent(in) :: in_alpha(:), in_beta(:)
      integer, intent(in) :: n_roots
      real(dp), allocatable, intent(out) :: energies(:)
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: matrix(:, :), unit(:), column(:), values(:)
      integer :: ndet, d, info

      if (error%has_error()) return

      ndet = int(space%n_determinants)
      if (n_roots < 1 .or. n_roots > ndet) then
         call error%set(ERROR_VALIDATION, "asked for "//to_char(n_roots)// &
                        " roots of a space holding "//to_char(ndet)//" determinants.")
         return
      end if

      allocate (matrix(ndet, ndet), unit(ndet), column(ndet), values(ndet))
      do d = 1, ndet
         unit = 0.0_dp
         unit(d) = 1.0_dp
         call ormas_sigma(space, folded, alpha_table, beta_table, in_alpha, in_beta, &
                          unit, column, error)
         if (error%has_error()) return
         matrix(:, d) = column
      end do

      call pic_syev(matrix, values, jobz="N", uplo="U", info=info)
      if (info /= 0) then
         call error%set(ERROR_VALIDATION, "diagonalising the restricted Hamiltonian "// &
                        "failed with LAPACK info "//to_char(info)//".")
         return
      end if

      allocate (energies(n_roots))
      energies = values(1:n_roots)
      deallocate (matrix, unit, column, values)
   end subroutine ormas_lowest

   subroutine ormas_sigma_direct(space, closure, folded, alpha_table, beta_table, &
                                 ci, sigma, error, max_columns)
      !! `sigma = H c` without ever visiting the complete space
      !!
      !! A tensor with the symmetries of a Hamiltonian over real orbitals goes
      !! to `ormas_product`, any other to `ormas_sigma_tiled`. The tables the
      !! first needs are built for this one product: a solver keeps them.
      type(ormas_space_t), intent(in) :: space
      type(ormas_closure_t), intent(in) :: closure
      real(dp), intent(in) :: folded(:, :)
      type(link_table_t), intent(in) :: alpha_table, beta_table
         !! From `build_ormas_links`
      real(dp), intent(in) :: ci(:)
      real(dp), intent(out) :: sigma(:)
      type(error_t), intent(inout) :: error
      integer(int64), intent(in), optional :: max_columns
         !! Testing only: the tiled route, in tiles of this many columns

      type(ormas_plan_t) :: plan

      if (error%has_error()) return
      if (.not. present(max_columns)) then
         call plan_ormas_product(space, alpha_table, beta_table, plan, error, folded)
         if (error%has_error()) return
         if (plan%usable) then
            call ormas_product(space, closure, plan, ci, sigma)
            return
         end if
      end if
      call ormas_sigma_tiled(space, closure, folded, alpha_table, beta_table, ci, sigma, &
                             error, max_columns)
   end subroutine ormas_sigma_direct

   subroutine ormas_sigma_tiled(space, closure, folded, alpha_table, beta_table, &
                                ci, sigma, error, max_columns)
      !! `ormas_sigma_direct` for any folded tensor, over ordered orbital pairs
      !!
      !! What `ormas_product` is checked against, and the route for a tensor it
      !! does not take. One thread.
      !!
      !! The same three passes as the unrestricted build -- apply an excitation
      !! to the vector for every orbital pair at once, contract that against the
      !! Hamiltonian, apply an excitation again -- with the intermediate living
      !! on the closure rather than on the whole rectangle.
      !!
      !! One excitation of width is exactly enough: an excitation can leave the
      !! space and a second bring it back, but nothing here reaches two away.
      type(ormas_space_t), intent(in) :: space
      type(ormas_closure_t), intent(in) :: closure
      real(dp), intent(in) :: folded(:, :)
      type(link_table_t), intent(in) :: alpha_table, beta_table
         !! From `build_ormas_links`
      real(dp), intent(in) :: ci(:)
      real(dp), intent(out) :: sigma(:)
      type(error_t), intent(inout) :: error
      integer(int64), intent(in), optional :: max_columns   !! Testing only

      real(dp), allocatable :: gathered(:, :), contracted(:, :)
      integer :: norb, npair, ia, ib, ia2, ib2, ga, gb, row, pair
      integer :: alpha_lo, alpha_hi
      integer(int64) :: base, ncols
      real(dp) :: weight

      if (error%has_error()) return

      norb = space%n_active_orbitals
      npair = norb*norb
      sigma = 0.0_dp

      alpha_lo = 1
      do while (alpha_lo <= alpha_table%n_strings)
         alpha_hi = tile_end(space, closure, alpha_lo, alpha_table%n_strings, max_columns)
         base = closure%alpha_base(alpha_lo)
         ncols = tile_columns(closure, alpha_lo, alpha_hi, space)

         allocate (gathered(npair, ncols), contracted(npair, ncols))
         call ormas_gather(space, closure, alpha_table, beta_table, ci, &
                           alpha_lo, alpha_hi, gathered)
         call pic_gemm(folded, gathered, contracted)

         ! Scatter: read the intermediate inside this run and write the sigma
         ! wherever the excitation lands back in the space. Both halves read at
         ! the run's own alpha strings, so no column outside it is touched.
         do ia = alpha_lo, alpha_hi
            ga = space%alpha_string_class(ia)
            do row = 1, alpha_table%n_rows
               ia2 = alpha_table%dest(row, ia)
               if (ia2 == 0) cycle
               pair = alpha_table%cre(row, ia) + (alpha_table%des(row, ia) - 1)*norb
               weight = real(alpha_table%phase(row, ia), dp)
               do ib = 1, beta_table%n_strings
                  gb = space%beta_string_class(ib)
                  if (.not. closure%present(gb, ga)) cycle
                  if (.not. space%compatible(gb, space%alpha_string_class(ia2))) cycle
                  sigma(determinant_address_local(space, ia2, ib)) = &
                     sigma(determinant_address_local(space, ia2, ib)) &
                     + weight*contracted(pair, closure_address(closure, space, ia, ib) - base)
               end do
            end do

            do ib = 1, beta_table%n_strings
               gb = space%beta_string_class(ib)
               if (.not. closure%present(gb, ga)) cycle
               do row = 1, beta_table%n_rows
                  ib2 = beta_table%dest(row, ib)
                  if (ib2 == 0) cycle
                  if (.not. space%compatible(space%beta_string_class(ib2), ga)) cycle
                  pair = beta_table%cre(row, ib) + (beta_table%des(row, ib) - 1)*norb
                  weight = real(beta_table%phase(row, ib), dp)
                  sigma(determinant_address_local(space, ia, ib2)) = &
                     sigma(determinant_address_local(space, ia, ib2)) &
                     + weight*contracted(pair, closure_address(closure, space, ia, ib) - base)
               end do
            end do
         end do

         deallocate (gathered, contracted)
         alpha_lo = alpha_hi + 1
      end do

   end subroutine ormas_sigma_tiled

   subroutine build_ormas_links(space, strings, alpha_spin, table, error)
      !! Every single excitation out of every string the space keeps
      !!
      !! The same table `mqc_determinants` builds for a complete space, over the
      !! pruned string list rather than all `C(norb, nelec)` of them, so its
      !! indices are the space's own.
      !!
      !! `dest` is zero where the excitation leaves the kept classes, which is
      !! normal at the edge of a restricted space and which the callers skip: a
      !! string outside the kept set is more than one excitation from the space
      !! and can carry no weight the sigma will read.
      type(ormas_space_t), intent(in) :: space
      integer(int64), intent(in) :: strings(:)
      logical, intent(in) :: alpha_spin
      type(link_table_t), intent(out) :: table
      type(error_t), intent(inout) :: error

      integer :: norb, nelec, n_strings, s, p, q, row
      integer(int64) :: excited, target_index

      if (error%has_error()) return

      norb = space%n_active_orbitals
      nelec = space%n_beta
      if (alpha_spin) nelec = space%n_alpha
      n_strings = size(strings)

      table%n_orbitals = norb
      table%n_electrons = nelec
      table%n_strings = n_strings
      table%n_rows = nelec*(norb - nelec) + nelec

      allocate (table%cre(table%n_rows, n_strings), table%des(table%n_rows, n_strings))
      allocate (table%dest(table%n_rows, n_strings), table%phase(table%n_rows, n_strings))
      table%cre = 1
      table%des = 1
      table%dest = 0
      table%phase = 0

      !$omp parallel do default(shared) schedule(static) &
      !$omp   private(s, p, q, row, excited, target_index)
      do s = 1, n_strings
         row = 0
         ! The diagonals first, matching the complete-space table's layout.
         do q = 1, norb
            if (.not. btest(strings(s), q - 1)) cycle
            row = row + 1
            table%cre(row, s) = q
            table%des(row, s) = q
            table%dest(row, s) = s
            table%phase(row, s) = 1
         end do
         do q = 1, norb
            if (.not. btest(strings(s), q - 1)) cycle
            do p = 1, norb
               if (btest(strings(s), p - 1)) cycle
               excited = ibset(ibclr(strings(s), q - 1), p - 1)
               target_index = ormas_string_address(space, excited, alpha_spin)
               row = row + 1
               table%cre(row, s) = p
               table%des(row, s) = q
               table%dest(row, s) = int(target_index)
               table%phase(row, s) = excitation_phase(p, q, strings(s))
            end do
         end do
      end do
      !$omp end parallel do
   end subroutine build_ormas_links

   pure function tile_end(space, closure, alpha_lo, n_alpha_strings, max_columns) result(alpha_hi)
      !! The longest run of alpha strings from here that stays inside the budget
      !!
      !! At least one string always, even where that one exceeds the budget by
      !! itself -- a single alpha string's row of the closure is the smallest
      !! unit this can work on.
      type(ormas_space_t), intent(in) :: space
      type(ormas_closure_t), intent(in) :: closure
      integer, intent(in) :: alpha_lo, n_alpha_strings
      integer(int64), intent(in), optional :: max_columns
         !! Overrides the budget; testing only
      integer :: alpha_hi

      integer(int64) :: limit
      integer :: norb

      norb = space%n_active_orbitals
      limit = max(1_int64, GATHER_BUDGET/(8_int64*int(norb, int64)*int(norb, int64)))
      if (present(max_columns)) limit = max(1_int64, max_columns)

      alpha_hi = alpha_lo
      do while (alpha_hi < n_alpha_strings)
         if (tile_columns(closure, alpha_lo, alpha_hi + 1, space) > limit) exit
         alpha_hi = alpha_hi + 1
      end do
   end function tile_end

   pure function tile_columns(closure, alpha_lo, alpha_hi, space) result(columns)
      !! How many closure determinants a run of alpha strings owns
      type(ormas_closure_t), intent(in) :: closure
      type(ormas_space_t), intent(in) :: space
      integer, intent(in) :: alpha_lo, alpha_hi
      integer(int64) :: columns

      columns = closure%alpha_base(alpha_hi) &
                + closure%row_length(space%alpha_string_class(alpha_hi)) &
                - closure%alpha_base(alpha_lo)
   end function tile_columns

   subroutine ormas_gather(space, closure, alpha_table, beta_table, ci, &
                           alpha_lo, alpha_hi, gathered)
      !! `E_pq |c>` for every orbital pair, over one run of alpha strings
      !!
      !! Column `d` and row `p + (q-1) n_orb` hold the component on closure
      !! determinant `alpha_base(alpha_lo) + d` of `E_pq |c>`.
      !!
      !! The whole intermediate is `n_orb^2` by the size of the closure. The
      !! contraction that consumes it treats each determinant column
      !! independently, so it is built a run of alpha strings at a time; the
      !! closure is alpha-major, so a run is a contiguous block of columns.
      !!
      !! **The alpha half is driven from the destination**, which is what makes
      !! a run self-contained: contributions to a column can come from an alpha
      !! string outside it. The row of `a2` leading back to `a` is the same
      !! excitation with the orbitals exchanged and carries the same phase,
      !! hence the swapped `des`/`cre` below, which is deliberate.
      !!
      !! The beta half needs no such trick: a beta excitation leaves the alpha
      !! string alone, so everything it writes is already in the run.
      type(ormas_space_t), intent(in) :: space
      type(ormas_closure_t), intent(in) :: closure
      type(link_table_t), intent(in) :: alpha_table, beta_table
      real(dp), intent(in) :: ci(:)
      integer, intent(in) :: alpha_lo, alpha_hi
      real(dp), intent(out) :: gathered(:, :)

      integer :: norb, ia, ib, ia2, ib2, ga, gb, row, pair
      integer(int64) :: base, column
      real(dp) :: weight

      norb = space%n_active_orbitals
      base = closure%alpha_base(alpha_lo)
      gathered = 0.0_dp

      do ia2 = alpha_lo, alpha_hi
         do row = 1, alpha_table%n_rows
            ia = alpha_table%dest(row, ia2)
            if (ia == 0) cycle
            ga = space%alpha_string_class(ia)
            pair = alpha_table%des(row, ia2) + (alpha_table%cre(row, ia2) - 1)*norb
            weight = real(alpha_table%phase(row, ia2), dp)
            do ib = 1, beta_table%n_strings
               gb = space%beta_string_class(ib)
               if (.not. space%compatible(gb, ga)) cycle
               column = closure_address(closure, space, ia2, ib) - base
               gathered(pair, column) = gathered(pair, column) &
                                        + weight*ci(determinant_address_local(space, ia, ib))
            end do
         end do
      end do

      do ia = alpha_lo, alpha_hi
         ga = space%alpha_string_class(ia)
         do ib = 1, beta_table%n_strings
            gb = space%beta_string_class(ib)
            if (.not. space%compatible(gb, ga)) cycle
            do row = 1, beta_table%n_rows
               ib2 = beta_table%dest(row, ib)
               if (ib2 == 0) cycle
               pair = beta_table%cre(row, ib) + (beta_table%des(row, ib) - 1)*norb
               weight = real(beta_table%phase(row, ib), dp)
               column = closure_address(closure, space, ia, ib2) - base
               gathered(pair, column) = gathered(pair, column) &
                                        + weight*ci(determinant_address_local(space, ia, ib))
            end do
         end do
      end do
   end subroutine ormas_gather

   subroutine ormas_density_matrices(space, ci, dm1, dm2, error, max_columns)
      !! Spin-traced one- and two-particle density matrices
      !!
      !! `D_pq = <Psi|E_pq|Psi>` and `d_pqrs = <Psi|E_pq E_rs|Psi> - delta_qr
      !! <Psi|E_ps|Psi>`, the second being what contracts with `(pq|rs)` to give
      !! the two-electron energy.
      !!
      !! The one-particle matrix needs nothing outside the space, since the
      !! vector is zero wherever the windows exclude. The two-particle one does:
      !! it is `<E_qp Psi|E_rs Psi>`, an inner product of two intermediates that
      !! both carry weight on determinants the space does not contain. Summing
      !! only over the space drops those products silently, for density matrices
      !! whose traces are correct and whose energy is not.
      type(ormas_space_t), intent(in), target :: space
      real(dp), intent(in) :: ci(:)
      real(dp), allocatable, intent(out) :: dm1(:, :), dm2(:, :, :, :)
      type(error_t), intent(inout) :: error
      integer(int64), intent(in), optional :: max_columns   !! Testing only

      type(closed_split_t) :: split
      real(dp), allocatable :: open_ci(:), dm1_open(:, :), dm2_open(:, :, :, :)

      if (error%has_error()) return
      call split_closed_subspaces(space, split, error)
      if (error%has_error()) return
      if (.not. split%reduced) then
         call densities_in_space(space, ci, dm1, dm2, error, max_columns)
         return
      end if
      open_ci = ci
      if (allocated(split%sign)) open_ci = split%sign*ci
      call densities_in_space(split%open, open_ci, dm1_open, dm2_open, error, max_columns)
      if (error%has_error()) return
      call unfold_closed_shell(split, space%n_active_orbitals, dm1_open, dm2_open, dm1, dm2)
   end subroutine ormas_density_matrices

   subroutine ormas_transition_densities(space, ci, other, dm1, dm2, error)
      !! `<c|..|x> + <x|..|c>`, laid out as `ormas_density_matrices` lays out
      !! the densities: what they change by to first order as `c` moves by `x`
      !!
      !! One build, exact in `x`. Every subspace takes part, so a space with
      !! closed ones costs what the whole of it does.
      type(ormas_space_t), intent(in) :: space
      real(dp), intent(in) :: ci(:), other(:)   !! (n_determinants) `c` and `x`
      real(dp), allocatable, intent(out) :: dm1(:, :), dm2(:, :, :, :)
      type(error_t), intent(inout) :: error

      call densities_in_space(space, ci, dm1, dm2, error, other=other)
   end subroutine ormas_transition_densities

   subroutine densities_in_space(space, ci, dm1, dm2, error, max_columns, other)
      !! `ormas_density_matrices` with every subspace of the partition in play
      type(ormas_space_t), intent(in) :: space
      real(dp), intent(in) :: ci(:)
      real(dp), allocatable, intent(out) :: dm1(:, :), dm2(:, :, :, :)
      type(error_t), intent(inout) :: error
      integer(int64), intent(in), optional :: max_columns
         !! Testing only: the tiled route, in tiles of this many columns
      real(dp), intent(in), optional :: other(:)
         !! As `ormas_transition_densities`; not by the tiled route

      type(ormas_closure_t) :: closure
      type(link_table_t) :: alpha_table, beta_table
      type(ormas_plan_t) :: plan
      integer(int64), allocatable :: alpha(:), beta(:)
      real(dp), allocatable :: paired(:, :)
      integer :: norb, p, q, r, s, qp, rs

      if (error%has_error()) return

      norb = space%n_active_orbitals

      call ormas_strings(space, alpha, beta, error)
      call build_ormas_closure(space, closure, error)
      call build_ormas_links(space, alpha, .true., alpha_table, error)
      call build_ormas_links(space, beta, .false., beta_table, error)
      if (error%has_error()) return

      allocate (dm1(norb, norb), paired(norb*norb, norb*norb))
      if (present(max_columns)) then
         call tiled_pair_products(space, closure, alpha_table, beta_table, ci, dm1, paired, &
                                  max_columns)
      else
         call plan_ormas_product(space, alpha_table, beta_table, plan, error)
         if (error%has_error()) return
         call ormas_pair_products(space, closure, plan, ci, dm1, paired, other)
      end if

      allocate (dm2(norb, norb, norb, norb))
      do s = 1, norb
         do r = 1, norb
            rs = r + (s - 1)*norb
            do q = 1, norb
               do p = 1, norb
                  qp = q + (p - 1)*norb
                  dm2(p, q, r, s) = paired(qp, rs)
               end do
            end do
         end do
      end do
      do s = 1, norb
         do r = 1, norb
            do p = 1, norb
               dm2(p, r, r, s) = dm2(p, r, r, s) - dm1(p, s)
            end do
         end do
      end do

      deallocate (paired)
      call plan%destroy()
      call closure%destroy()
      call alpha_table%destroy()
      call beta_table%destroy()
   end subroutine densities_in_space

   subroutine tiled_pair_products(space, closure, alpha_table, beta_table, ci, dm1, paired, &
                                  max_columns)
      !! What `ormas_pair_products` is checked against, by `ormas_gather`
      !!
      !! One thread, and a vector the length of the closure.
      type(ormas_space_t), intent(in) :: space
      type(ormas_closure_t), intent(in) :: closure
      type(link_table_t), intent(in) :: alpha_table, beta_table
      real(dp), intent(in) :: ci(:)
      real(dp), intent(out) :: dm1(:, :)      !! (norb, norb)
      real(dp), intent(out) :: paired(:, :)   !! (norb^2, norb^2)
      integer(int64), intent(in) :: max_columns

      real(dp), allocatable :: gathered(:, :), embedded(:), block_pair(:, :)
      integer :: norb, npair, p, q, pq, ia, ib, ga, gb, alpha_lo, alpha_hi
      integer(int64) :: base, ncols

      norb = space%n_active_orbitals
      npair = norb*norb

      ! The vector seen from the closure: itself where the space reaches, zero
      ! everywhere the closure went further.
      allocate (embedded(closure%n_determinants))
      embedded = 0.0_dp
      do ia = 1, alpha_table%n_strings
         ga = space%alpha_string_class(ia)
         do ib = 1, beta_table%n_strings
            gb = space%beta_string_class(ib)
            if (.not. space%compatible(gb, ga)) cycle
            embedded(closure_address(closure, space, ia, ib)) = &
               ci(determinant_address_local(space, ia, ib))
         end do
      end do

      ! Both quantities are sums over closure determinants, so both accumulate
      ! run by run and neither needs the whole intermediate at once.
      dm1 = 0.0_dp
      paired = 0.0_dp

      alpha_lo = 1
      do while (alpha_lo <= alpha_table%n_strings)
         alpha_hi = tile_end(space, closure, alpha_lo, alpha_table%n_strings, max_columns)
         base = closure%alpha_base(alpha_lo)
         ncols = tile_columns(closure, alpha_lo, alpha_hi, space)

         allocate (gathered(npair, ncols), block_pair(npair, npair))
         call ormas_gather(space, closure, alpha_table, beta_table, ci, &
                           alpha_lo, alpha_hi, gathered)

         do q = 1, norb
            do p = 1, norb
               pq = p + (q - 1)*norb
               dm1(p, q) = dm1(p, q) &
                           + dot_product(gathered(pq, :), embedded(base + 1:base + ncols))
            end do
         end do

         call pic_gemm(gathered, gathered, block_pair, transb="T")
         paired = paired + block_pair

         deallocate (gathered, block_pair)
         alpha_lo = alpha_hi + 1
      end do

      deallocate (embedded)
   end subroutine tiled_pair_products

   subroutine penalise_spin(eri)
      !! Add `SPIN_PENALTY` times `S^2`, less a constant, to the integrals
      !!
      !! `S^2` is `-N(N-4)/4` and the two-electron operator whose integrals are
      !! minus one at `(pq|qp)`. An eigenvalue of `N` electrons then lies above
      !! the state's energy by `SPIN_PENALTY` times `S(S+1) + N(N-4)/4`, closed
      !! subspaces included. **The tensor that comes out is symmetric under
      !! `(pq|rs) = (rs|pq) = (qp|sr)` and not under exchanging `p` and `q`
      !! alone.** Restrictions on the electrons of a subspace commute with
      !! `S^2`, so nothing leaves the space.
      real(dp), intent(inout) :: eri(:, :, :, :)   !! Active, chemist (pq|rs)

      integer :: p, q

      do q = 1, size(eri, 1)
         do p = 1, size(eri, 1)
            eri(p, q, q, p) = eri(p, q, q, p) - SPIN_PENALTY
         end do
      end do
   end subroutine penalise_spin

   subroutine ormas_apply(this, vector, image, error)
      !! One matrix-vector product over the restricted space
      class(ormas_operator_t), intent(inout) :: this
      real(dp), intent(in) :: vector(:)
      real(dp), intent(out) :: image(:)
      type(error_t), intent(inout) :: error

      if (this%plan%usable) then
         call ormas_product(this%space, this%closure, this%plan, vector, image)
      else
         call ormas_sigma_tiled(this%space, this%closure, this%folded, this%alpha_table, &
                                this%beta_table, vector, image, error)
      end if
   end subroutine ormas_apply

   subroutine ormas_solve(space, h1e, eri, n_roots, energies, vectors, error, &
                          tolerance, max_iterations, guess, verbose, energy_offset, products, &
                          max_subspace)
      !! The lowest states of a restricted active space, iteratively
      !!
      !! Everything from the partition and the integrals: the strings, the
      !! closure the sigma needs, the excitation tables, the folded Hamiltonian,
      !! the diagonal to precondition with, and then Davidson. One sigma per
      !! expansion vector, and no matrix is ever formed.
      type(ormas_space_t), intent(in), target :: space
      real(dp), intent(in) :: h1e(:, :), eri(:, :, :, :)
      integer, intent(in) :: n_roots
      real(dp), allocatable, intent(out) :: energies(:)
      real(dp), allocatable, intent(out) :: vectors(:, :)   !! (n_determinants, n_roots)
      type(error_t), intent(inout) :: error
      real(dp), intent(in), optional :: tolerance
      integer, intent(in), optional :: max_iterations
      real(dp), intent(in), optional :: guess(:, :)
         !! (n_determinants, n_roots) starting vectors, as an orbital optimiser
         !! has from the previous macro-iteration
      logical, intent(in), optional :: verbose
         !! Print a line per iteration, as the complete-space solver does
      real(dp), intent(in), optional :: energy_offset
         !! Added to the eigenvalue before printing, so the table shows the
         !! total rather than the active-space energy alone
      integer, intent(inout), optional :: products
         !! Hamiltonian products spent are added to it
      integer, intent(in), optional :: max_subspace
         !! Vectors the solver may keep, as `davidson_flat` has it

      type(closed_split_t) :: split
      real(dp), allocatable :: h_open(:, :), eri_open(:, :, :, :), open_guess(:, :)
      real(dp) :: closed_energy, offset
      integer :: i

      if (error%has_error()) return
      call split_closed_subspaces(space, split, error)
      if (error%has_error()) return
      ! Integrals over another number of orbitals go to where they are refused.
      if (.not. split%reduced .or. size(h1e, 1) /= space%n_active_orbitals .or. &
          size(eri, 1) /= space%n_active_orbitals) then
         call solve_in_space(space, h1e, eri, n_roots, energies, vectors, error, &
                             tolerance, max_iterations, guess, verbose, energy_offset, &
                             products, max_subspace)
         return
      end if

      call fold_closed_shell(split, h1e, eri, h_open, eri_open, closed_energy)
      offset = closed_energy
      if (present(energy_offset)) offset = offset + energy_offset
      if (present(guess)) then
         open_guess = guess
         if (allocated(split%sign)) then
            do i = 1, size(guess, 2)
               open_guess(:, i) = split%sign*guess(:, i)
            end do
         end if
         call solve_in_space(split%open, h_open, eri_open, n_roots, energies, vectors, &
                             error, tolerance, max_iterations, open_guess, verbose, offset, &
                             products, max_subspace)
      else
         call solve_in_space(split%open, h_open, eri_open, n_roots, energies, vectors, &
                             error, tolerance, max_iterations, verbose=verbose, &
                             energy_offset=offset, products=products, &
                             max_subspace=max_subspace)
      end if
      ! Unconverged is an error that leaves its vectors, for a caller that goes
      ! on from them: they are over the whole space like any others.
      if (.not. allocated(vectors)) return
      energies = energies + closed_energy
      if (allocated(split%sign)) then
         do i = 1, size(vectors, 2)
            vectors(:, i) = split%sign*vectors(:, i)
         end do
      end if
   end subroutine ormas_solve

   subroutine solve_in_space(space, h1e, eri, n_roots, energies, vectors, error, &
                             tolerance, max_iterations, guess, verbose, energy_offset, products, &
                             max_subspace)
      !! `ormas_solve` with every subspace of the partition in play
      type(ormas_space_t), intent(in), target :: space
      real(dp), intent(in) :: h1e(:, :), eri(:, :, :, :)
      integer, intent(in) :: n_roots
      real(dp), allocatable, intent(out) :: energies(:)
      real(dp), allocatable, intent(out) :: vectors(:, :)   !! (n_determinants, n_roots)
      type(error_t), intent(inout) :: error
      real(dp), intent(in), optional :: tolerance
      integer, intent(in), optional :: max_iterations
      real(dp), intent(in), optional :: guess(:, :)
      logical, intent(in), optional :: verbose
      real(dp), intent(in), optional :: energy_offset
      integer, intent(inout), optional :: products   !! As `ormas_solve`
      integer, intent(in), optional :: max_subspace

      type(ormas_operator_t) :: operator
      type(ormas_closure_t), target :: closure
      type(link_table_t), target :: alpha_table, beta_table
      type(ormas_plan_t), target :: plan
      real(dp), allocatable, target :: folded(:, :)
      real(dp), allocatable :: diagonal(:), residuals(:)
      integer(int64), allocatable :: alpha(:), beta(:)
      integer :: iterations_taken, sigma_products, limit
      logical :: converged

      if (error%has_error()) return

      call ormas_strings(space, alpha, beta, error)
      call build_ormas_closure(space, closure, error)
      call ormas_diagonal(space, alpha, beta, h1e, eri, diagonal, error)
      call absorb_one_electron(h1e, eri, space%n_alpha + space%n_beta, folded, error)
      call build_ormas_links(space, alpha, .true., alpha_table, error)
      call build_ormas_links(space, beta, .false., beta_table, error)
      call plan_ormas_product(space, alpha_table, beta_table, plan, error, folded)
      if (error%has_error()) return

      ! Even to the bit, where it is even to rounding as built. The solver
      ! divides by it, and an even vector has to stay exactly even: near
      ! convergence a residual is the difference of two long vectors, what is
      ! left of an odd rounding there is a large part of it, and
      ! `ormas_product` then works on the whole vector instead of half.
      if (space%n_alpha == space%n_beta) call average_exchange(space, diagonal)

      operator%space => space
      operator%closure => closure
      operator%folded => folded
      operator%alpha_table => alpha_table
      operator%beta_table => beta_table
      operator%plan => plan

      limit = SOLVE_ITERATIONS
      if (present(max_iterations)) limit = max_iterations
      if (present(guess)) then
         call davidson_flat(operator, diagonal, n_roots, energies, vectors, residuals, &
                            iterations_taken, sigma_products, converged, error, &
                            tolerance, limit, max_subspace, guess=guess, &
                            verbose=verbose, energy_offset=energy_offset)
      else
         call davidson_flat(operator, diagonal, n_roots, energies, vectors, residuals, &
                            iterations_taken, sigma_products, converged, error, &
                            tolerance, limit, max_subspace, verbose=verbose, &
                            energy_offset=energy_offset)
      end if
      if (present(products)) products = products + sigma_products
      if (error%has_error()) return

      if (.not. converged) then
         call error%set(ERROR_VALIDATION, "the restricted CI did not converge in "// &
                        to_char(iterations_taken)//" iterations; the largest residual "// &
                        "was "//to_char(maxval(residuals))//".")
      end if

      call plan%destroy()
      call closure%destroy()
      call alpha_table%destroy()
      call beta_table%destroy()
   end subroutine solve_in_space

end module mqc_ormas_ci
