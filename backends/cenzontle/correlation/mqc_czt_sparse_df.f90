!! Three-centre integrals for a local correlation method, stored where needed
module mqc_czt_sparse_df
   !! `(iu|P)` with `i` a localised orbital and `u` a projected atomic
   !! orbital, for the triples some pair will ask for and no others, and the
   !! fitting of one pair's `(iu|jv)` in that pair's own fitting functions.
   !!
   !! The unit of storage is an orbital and a fitting atom. A pair `ij` reads
   !! `(iu|P)` and `(ju|P)` with `u` in the pair's virtual domain and `P` in its
   !! fitting domain, so orbital `i` keeps on atom `A` the union of the virtual
   !! domains of the pairs that fit on `A`. In a large molecule that set stops
   !! growing, and the store grows with the molecule and not its cube.
   ! One pass per fitting atom. The AO integrals of a shell of `P` go into a
   ! slab that holds, for each shell, only its overlapping partners; the
   ! orbital index is contracted from that slab and the PAO index from the
   ! result. No array has two full AO indices and a fitting one.
   use, intrinsic :: iso_c_binding, only: c_ptr
   use pic_types, only: dp, int64
   use pic_blas_interfaces, only: pic_gemm, pic_trsm
   use mqc_error, only: error_t
   use mqc_program_limits, only: DF_PAIR_SCREEN
   use libcint_fortran, only: LIBCINT_ATOM_OF, libcint_del_optimizer
   use mqc_czt_integrals, only: czt_molecule_t, build_df_shell_table, aux_shell_bounds, &
                                screened_pair_list, df_three_centre_optimizer, &
                                df_three_centre_block, max_block, atom_ao_blocks, &
                                fit_metric_factor
   use mqc_czt_local_domains, only: local_domains_t
   implicit none
   private

   public :: sparse_integrals_t
   public :: local_metric_t
   public :: build_sparse_integrals

   type :: orbital_block_t
      !! `(iu|P)` for one orbital and one fitting atom's functions
      integer, allocatable :: atoms(:)   !! Atoms whose PAOs are held, ascending
      real(dp), allocatable :: b(:, :)
         !! (fitting functions of the atom, PAOs of `atoms` in order)
   end type orbital_block_t

   type :: atom_blocks_t
      !! Everything held for one fitting atom
      integer, allocatable :: slot(:)
         !! (n_occ) where in `of` an orbital's block is; zero when it has none
      type(orbital_block_t), allocatable :: of(:)
   end type atom_blocks_t

   type :: sparse_integrals_t
      !! The unfitted `(iu|P)` of a whole molecule
      type(atom_blocks_t), allocatable :: at(:)   !! (natm), by fitting atom
      integer, allocatable :: aux_first(:), aux_count(:)
         !! (natm), an atom's fitting functions; the first is 0-based
      integer, allocatable :: pao_count(:)        !! (natm)
   contains
      procedure :: gather => sparse_gather
      procedure :: bytes => sparse_bytes
      procedure :: destroy => sparse_destroy
   end type sparse_integrals_t

   type :: local_metric_t
      !! The factored fitting metric of one set of atoms
      logical, allocatable :: atoms(:)        !! (natm), whose functions it covers
      real(dp), allocatable :: factor(:, :)   !! As `fit_metric_factor` leaves it
      logical :: cholesky = .true.
   contains
      procedure :: prepare => metric_prepare
      procedure :: fit => metric_fit
   end type local_metric_t

   type :: pair_slab_t
      !! Where a shell's overlapping partners sit in the AO slab
      integer, allocatable :: first(:)      !! (nbas + 1), 0-based start of a shell's block
      integer, allocatable :: width(:)      !! (nbas) partner functions of a shell
      integer, allocatable :: start(:)      !! (nbas + 1), a shell's run in `partner`
      integer, allocatable :: partner(:)    !! Partner functions, all shells end to end
      integer, allocatable :: pair_i(:), pair_j(:)   !! Shell pairs, `i >= j`
      integer, allocatable :: at_i(:), at_j(:)
         !! Position of `j`'s functions among `i`'s partners and the reverse, 0-based
   end type pair_slab_t

contains

   subroutine build_sparse_integrals(mol, aux, orbitals, pao_coeff, domains, metric, &
                                     threshold, ints)
      !! Every `(iu|P)` that some pair needs
      type(czt_molecule_t), intent(in) :: mol, aux
      real(dp), intent(in) :: orbitals(:, :)     !! (nao, n_occ), localised
      real(dp), intent(in) :: pao_coeff(:, :)    !! (nao, nao)
      type(local_domains_t), intent(in) :: domains
      real(dp), intent(in) :: metric(:, :)       !! (naux, naux), `(P|Q)`
      real(dp), intent(in) :: threshold
         !! An AO block is skipped when its Schwarz bound times the largest
         !! orbital coefficient it could meet is below this. Zero screens as
         !! the canonical transform does, on the integrals alone.
      type(sparse_integrals_t), intent(out) :: ints

      integer, allocatable :: bas(:, :), pair_i(:), pair_j(:), ao_first(:), aux_shell(:)
      real(dp), allocatable :: env(:), aux_bound(:), q_pair(:, :)
      type(pair_slab_t) :: slab
      type(c_ptr) :: opt
      integer :: dummy, npair, iatom, ksh

      allocate (ints%at(mol%natm), ints%aux_first(mol%natm), ints%aux_count(mol%natm))
      allocate (ints%pao_count(mol%natm), ao_first(mol%natm))
      call atom_ao_blocks(mol, ao_first, ints%pao_count)
      call atom_ao_blocks(aux, ints%aux_first, ints%aux_count)

      ! Shells are packed atom by atom, so an atom's are one run.
      allocate (aux_shell(mol%natm + 1))
      aux_shell = aux%nbas + 1
      do ksh = aux%nbas, 1, -1
         aux_shell(aux%bas(LIBCINT_ATOM_OF, ksh) + 1) = ksh
      end do
      do iatom = mol%natm, 1, -1
         aux_shell(iatom) = min(aux_shell(iatom), aux_shell(iatom + 1))
      end do

      aux_bound = aux_shell_bounds(aux, metric)
      call build_df_shell_table(mol, aux, bas, env, dummy)
      call screened_pair_list(mol, aux_bound, pair_i, pair_j, npair, q_pair)
      call lay_out_slab(mol, pair_i(1:npair), pair_j(1:npair), slab)
      call df_three_centre_optimizer(mol, aux, bas, env, opt)

      !$omp parallel do default(none) &
      !$omp    shared(mol, aux, orbitals, pao_coeff, domains, threshold, ints, bas, env, dummy, &
      !$omp           opt, slab, q_pair, aux_bound, aux_shell, ao_first) &
      !$omp    private(iatom) schedule(dynamic)
      do iatom = 1, mol%natm
         call atom_integrals(iatom)
      end do
      !$omp end parallel do
      call libcint_del_optimizer(opt)

   contains

      subroutine atom_integrals(iatom)
         !! The blocks of one fitting atom
         !!
         !! Everything it writes is its own or `ints%at(iatom)`.
         integer, intent(in) :: iatom

         real(dp), allocatable :: half(:, :, :)
         logical, allocatable :: needed(:, :)
         integer, allocatable :: list(:)

         call orbitals_on_atom(domains, iatom, needed, list)
         allocate (ints%at(iatom)%slot(size(orbitals, 2)), source=0)
         allocate (ints%at(iatom)%of(size(list)))
         if (size(list) == 0) return
         allocate (half(ints%aux_count(iatom), mol%nao, size(list)))
         call half_transform(mol, aux, bas, env, dummy, opt, slab, q_pair, aux_bound, &
                             threshold, aux_shell(iatom), aux_shell(iatom + 1) - 1, &
                             orbitals(:, list), half)
         call pao_transform(half, list, needed, pao_coeff, ao_first, ints%pao_count, &
                            threshold, ints%at(iatom))
      end subroutine atom_integrals

   end subroutine build_sparse_integrals

   subroutine orbitals_on_atom(domains, iatom, needed, list)
      !! Which orbitals fit on an atom, and with which atoms' virtuals
      type(local_domains_t), intent(in) :: domains
      integer, intent(in) :: iatom
      logical, allocatable, intent(out) :: needed(:, :)   !! (natm, n_occ)
      integer, allocatable, intent(out) :: list(:)        !! Orbitals with any, ascending

      logical, allocatable :: some(:), both(:)
      integer :: p, i, j, n

      allocate (needed, source=domains%virtual_atoms)
      needed = .false.
      allocate (some(size(needed, 2)), source=.false.)
      do p = 1, domains%n_pairs
         i = domains%pair_i(p)
         j = domains%pair_j(p)
         if (.not. (domains%fitting_atoms(iatom, i) .or. domains%fitting_atoms(iatom, j))) cycle
         both = domains%virtual_atoms(:, i) .or. domains%virtual_atoms(:, j)
         needed(:, i) = needed(:, i) .or. both
         needed(:, j) = needed(:, j) .or. both
         some(i) = .true.
         some(j) = .true.
      end do
      list = pack([(n, n=1, size(some))], some)
   end subroutine orbitals_on_atom

   subroutine lay_out_slab(mol, pair_i, pair_j, slab)
      !! Give every overlapping shell pair its two places in the AO slab
      type(czt_molecule_t), intent(in) :: mol
      integer, intent(in) :: pair_i(:), pair_j(:)   !! `i >= j`
      type(pair_slab_t), intent(out) :: slab

      integer, allocatable :: filled(:)
      integer :: p, ish, k, di, dj

      allocate (slab%width(mol%nbas), slab%first(mol%nbas + 1), slab%start(mol%nbas + 1))
      allocate (slab%at_i(size(pair_i)), slab%at_j(size(pair_i)))
      slab%pair_i = pair_i
      slab%pair_j = pair_j
      slab%width = 0
      do p = 1, size(pair_i)
         di = mol%shell_offset(pair_i(p) + 1) - mol%shell_offset(pair_i(p))
         dj = mol%shell_offset(pair_j(p) + 1) - mol%shell_offset(pair_j(p))
         slab%width(pair_i(p)) = slab%width(pair_i(p)) + dj
         if (pair_i(p) /= pair_j(p)) slab%width(pair_j(p)) = slab%width(pair_j(p)) + di
      end do
      slab%first(1) = 0
      slab%start(1) = 0
      do ish = 1, mol%nbas
         di = mol%shell_offset(ish + 1) - mol%shell_offset(ish)
         slab%first(ish + 1) = slab%first(ish) + slab%width(ish)*di
         slab%start(ish + 1) = slab%start(ish) + slab%width(ish)
      end do

      allocate (slab%partner(slab%start(mol%nbas + 1)), filled(mol%nbas))
      filled = 0
      do p = 1, size(pair_i)
         slab%at_i(p) = filled(pair_i(p))
         call append(pair_i(p), pair_j(p))
         slab%at_j(p) = slab%at_i(p)
         if (pair_i(p) /= pair_j(p)) then
            slab%at_j(p) = filled(pair_j(p))
            call append(pair_j(p), pair_i(p))
         end if
      end do

   contains

      subroutine append(shell, other)
         !! Add one shell's functions to another's partners
         integer, intent(in) :: shell, other

         do k = mol%shell_offset(other) + 1, mol%shell_offset(other + 1)
            filled(shell) = filled(shell) + 1
            slab%partner(slab%start(shell) + filled(shell)) = k
         end do
      end subroutine append

   end subroutine lay_out_slab

   subroutine half_transform(mol, aux, bas, env, dummy, opt, slab, q_pair, aux_bound, &
                             threshold, ksh_first, ksh_last, c, half)
      !! `(mu i|P)` for one fitting atom's shells and the orbitals `c`
      type(czt_molecule_t), intent(in) :: mol, aux
      integer, intent(in) :: bas(:, :)
      integer, intent(in) :: dummy
      real(dp), intent(in) :: env(:)
      type(c_ptr), intent(in) :: opt
      type(pair_slab_t), intent(in) :: slab
      real(dp), intent(in) :: q_pair(:, :), aux_bound(:)
      real(dp), intent(in) :: threshold
      integer, intent(in) :: ksh_first, ksh_last
      real(dp), intent(in) :: c(:, :)               !! (nao, n)
      real(dp), intent(out) :: half(:, :, :)        !! (functions of the atom, nao, n)

      real(dp), allocatable :: buf(:), ao(:), c_shell(:), c_part(:, :), part(:, :)
      logical, allocatable :: touched(:)
      real(dp) :: bound, floor_value
      integer :: ksh, dk, p, ish, jsh, di, dj, i, j, k, io, jo, ret, at, k0, mu, n, wi, wj, bi, bj

      n = size(c, 2)
      half = 0.0_dp
      allocate (c_shell(mol%nbas), touched(mol%nbas))
      floor_value = threshold
      if (threshold > 0.0_dp) then
         do ish = 1, mol%nbas
            c_shell(ish) = maxval(abs(c(mol%shell_offset(ish) + 1:mol%shell_offset(ish + 1), :)))
         end do
      else
         c_shell = 1.0_dp
         floor_value = DF_PAIR_SCREEN
      end if

      allocate (buf(max_block(mol)**2*max_block(aux)))
      allocate (ao(slab%first(mol%nbas + 1)*max_block(aux)))
      k0 = aux%shell_offset(ksh_first)
      do ksh = ksh_first, ksh_last
         dk = aux%shell_offset(ksh + 1) - aux%shell_offset(ksh)
         ao(1:slab%first(mol%nbas + 1)*dk) = 0.0_dp
         touched = .false.
         do p = 1, size(slab%pair_i)
            ish = slab%pair_i(p)
            jsh = slab%pair_j(p)
            bound = q_pair(ish, jsh)*aux_bound(ksh)
            if (bound*max(c_shell(ish), c_shell(jsh)) < floor_value) cycle
            call df_three_centre_block(mol, aux, bas, env, dummy, opt, ish, jsh, ksh, buf, ret)
            if (ret == 0) cycle
            touched(ish) = touched(ish) .or. bound*c_shell(jsh) >= floor_value
            touched(jsh) = touched(jsh) .or. bound*c_shell(ish) >= floor_value
            di = mol%shell_offset(ish + 1) - mol%shell_offset(ish)
            dj = mol%shell_offset(jsh + 1) - mol%shell_offset(jsh)
            wi = slab%width(ish)
            wj = slab%width(jsh)
            bi = slab%first(ish)*dk + slab%at_i(p)
            bj = slab%first(jsh)*dk + slab%at_j(p)
            at = 0
            do k = 0, dk - 1
               do j = 0, dj - 1
                  do i = 0, di - 1
                     at = at + 1
                     ao(bi + 1 + j + wi*(i + di*k)) = buf(at)
                     ao(bj + 1 + i + wj*(j + dj*k)) = buf(at)
                  end do
               end do
            end do
         end do

         do ish = 1, mol%nbas
            if (.not. touched(ish)) cycle
            io = mol%shell_offset(ish)
            di = mol%shell_offset(ish + 1) - io
            wi = slab%width(ish)
            jo = aux%shell_offset(ksh) - k0
            allocate (c_part(wi, n), part(di*dk, n))
            c_part = c(slab%partner(slab%start(ish) + 1:slab%start(ish + 1)), :)
            call contract(ao(slab%first(ish)*dk + 1), wi, di*dk, c_part, part)
            do i = 1, n
               do k = 1, dk
                  do mu = 1, di
                     half(jo + k, io + mu, i) = part(mu + (k - 1)*di, i)
                  end do
               end do
            end do
            deallocate (c_part, part)
         end do
      end do
   end subroutine half_transform

   subroutine contract(block, rows, columns, c, product)
      !! `block^T c`, the block taken from its place in a flat array
      integer, intent(in) :: rows, columns
      real(dp), intent(in) :: block(rows, columns)
      real(dp), intent(in) :: c(:, :)
      real(dp), intent(inout) :: product(:, :)

      call pic_gemm(block, c, product, transa="T")
   end subroutine contract

   subroutine pao_transform(half, list, needed, pao_coeff, ao_first, ao_count, threshold, blocks)
      !! `(mu i|P)` to `(iu|P)`, each orbital with the PAOs asked of it
      real(dp), intent(in) :: half(:, :, :)       !! (functions of the atom, nao, n)
      integer, intent(in) :: list(:)              !! (n) the orbitals
      logical, intent(in) :: needed(:, :)         !! (natm, n_occ)
      real(dp), intent(in) :: pao_coeff(:, :)
      integer, intent(in) :: ao_first(:), ao_count(:)
      real(dp), intent(in) :: threshold
      type(atom_blocks_t), intent(inout) :: blocks

      integer, allocatable :: rows(:), columns(:)
      logical, allocatable :: live(:)
      integer :: n, mu, iatom, k

      allocate (live(size(pao_coeff, 1)))
      do n = 1, size(list)
         blocks%slot(list(n)) = n
         if (allocated(columns)) deallocate (columns)
         associate (out => blocks%of(n))
            out%atoms = pack([(iatom, iatom=1, size(ao_first))], needed(:, list(n)))
            allocate (columns(0))
            do iatom = 1, size(out%atoms)
               associate (first => ao_first(out%atoms(iatom)), many => ao_count(out%atoms(iatom)))
                  columns = [columns, [(first + k, k=1, many)]]
               end associate
            end do
            do mu = 1, size(live)
               live(mu) = maxval(abs(half(:, mu, n))) > threshold
            end do
            rows = pack([(mu, mu=1, size(live))], live)
            allocate (out%b(size(half, 1), size(columns)))
            if (size(rows) > 0) then
               call pic_gemm(half(:, rows, n), pao_coeff(rows, columns), out%b)
            else
               out%b = 0.0_dp
            end if
         end associate
      end do
   end subroutine pao_transform

   subroutine sparse_gather(this, orbital, fitting, virtual, b)
      !! One orbital's `(iu|P)` over a pair's fitting and virtual atoms
      class(sparse_integrals_t), intent(in) :: this
      integer, intent(in) :: orbital
      logical, intent(in) :: fitting(:), virtual(:)   !! (natm)
      real(dp), allocatable, intent(out) :: b(:, :)   !! (fitting functions, PAOs)

      integer :: p_atom, k, row, column, from, many, n_fit

      allocate (b(sum(this%aux_count, mask=fitting), sum(this%pao_count, mask=virtual)))
      row = 0
      do p_atom = 1, size(fitting)
         if (.not. fitting(p_atom)) cycle
         n_fit = this%aux_count(p_atom)
         associate (held => this%at(p_atom)%of(this%at(p_atom)%slot(orbital)))
            from = 0
            column = 0
            do k = 1, size(held%atoms)
               many = this%pao_count(held%atoms(k))
               if (virtual(held%atoms(k))) then
                  b(row + 1:row + n_fit, column + 1:column + many) = held%b(:, from + 1:from + many)
                  column = column + many
               end if
               from = from + many
            end do
         end associate
         row = row + n_fit
      end do
   end subroutine sparse_gather

   pure function sparse_bytes(this) result(bytes)
      !! What the stored blocks occupy
      class(sparse_integrals_t), intent(in) :: this
      integer(int64) :: bytes

      integer :: iatom, n

      bytes = 0_int64
      do iatom = 1, size(this%at)
         do n = 1, size(this%at(iatom)%of)
            bytes = bytes + 8_int64*size(this%at(iatom)%of(n)%b, kind=int64)
         end do
      end do
   end function sparse_bytes

   subroutine sparse_destroy(this)
      !! Release every block
      class(sparse_integrals_t), intent(inout) :: this

      if (allocated(this%at)) deallocate (this%at)
      if (allocated(this%aux_first)) deallocate (this%aux_first)
      if (allocated(this%aux_count)) deallocate (this%aux_count)
      if (allocated(this%pao_count)) deallocate (this%pao_count)
   end subroutine sparse_destroy

   subroutine metric_prepare(this, metric, ints, atoms, error)
      !! Factor the metric over a set of atoms' functions, unless it already is
      class(local_metric_t), intent(inout) :: this
      real(dp), intent(in) :: metric(:, :)          !! (naux, naux)
      type(sparse_integrals_t), intent(in) :: ints
      logical, intent(in) :: atoms(:)               !! (natm)
      type(error_t), intent(inout) :: error

      integer, allocatable :: list(:)
      integer :: iatom, k, n

      if (allocated(this%atoms)) then
         if (all(this%atoms .eqv. atoms)) return
         deallocate (this%atoms)
      end if
      allocate (list(sum(ints%aux_count, mask=atoms)))
      n = 0
      do iatom = 1, size(atoms)
         if (.not. atoms(iatom)) cycle
         do k = 1, ints%aux_count(iatom)
            n = n + 1
            list(n) = ints%aux_first(iatom) + k
         end do
      end do
      call fit_metric_factor(metric(list, list), this%factor, this%cholesky, error)
      if (error%has_error()) return
      ! Recorded last, so a failed factorisation is never taken for a good one.
      this%atoms = atoms
   end subroutine metric_prepare

   subroutine metric_fit(this, b)
      !! Fold the metric into `(P|iu)`, so that two of them multiply to `(iu|jv)`
      class(local_metric_t), intent(in) :: this
      real(dp), allocatable, intent(inout) :: b(:, :)   !! (fitting functions, anything)

      real(dp), allocatable :: fitted(:, :)

      if (this%cholesky) then
         call pic_trsm(this%factor, b, side="L", uplo="U", transa="T")
      else
         allocate (fitted(size(b, 1), size(b, 2)))
         call pic_gemm(this%factor, b, fitted)
         call move_alloc(fitted, b)
      end if
   end subroutine metric_fit

end module mqc_czt_sparse_df
