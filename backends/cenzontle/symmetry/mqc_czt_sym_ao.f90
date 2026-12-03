!! How the point-group operations act on the AO basis, and the SO basis
module mqc_czt_sym_ao
   !! AO representation of the operations of an Abelian point group, and the
   !! symmetry-adapted (SO) basis built from it.
   !!
   !! Every operation of the groups of `mqc_sym_group` is a diagonal sign matrix
   !! in the standard frame of `mqc_sym_geom`. Acting on an AO it gives the same
   !! component of the same shell on the image atom, times a sign:
   !!
   !!     R(g) |A, shell, comp> = sign(comp, g) |perm(A, g), shell, comp>
   !!
   !! which `ao_map` and `ao_sign` record per AO and operation.
   !!
   !! The work is split so that everything but one adapter runs on plain
   !! arrays: `sym_shells_t` is what the maps need to know about a basis, and
   !! `sym_ao_build` takes one with a group and an atom permutation table.
   !! `sym_shells_from_molecule` fills it from a `czt_molecule_t`, which must
   !! sit on the standard-frame coordinates (`sym_geom_t%r_std`).
   !!
   !! Conventions are libcint's: Cartesian components run `x^(l-i) y^(i-j) z^j`
   !! over `i = 0..l`, `j = 0..i`; spherical ones are the rows of `c2s_block`;
   !! a generally contracted shell lays its functions out with the contraction
   !! index outermost.
   use pic_types, only: dp
   use pic_strings, only: to_string
   use mqc_error, only: error_t, ERROR_VALIDATION
   use mqc_sym_group, only: sym_group_t
   use mqc_sym_geom, only: sym_geom_t
   use mqc_czt_ao_data, only: C2S_LMAX, c2s_block
   use mqc_czt_integrals, only: czt_molecule_t
   use libcint_fortran, only: LIBCINT_ATOM_OF, LIBCINT_ANG_OF, LIBCINT_NPRIM_OF, &
                              LIBCINT_NCTR_OF, LIBCINT_PTR_EXP, LIBCINT_PTR_COEFF
   implicit none
   private

   public :: sym_shells_t, sym_ao_t
   public :: sym_shells_from_molecule, sym_ao_build, sym_ao_from_molecule
   public :: sym_ao_symmetrize, sym_ao_component_signs, sym_ao_cartesian_powers

   real(dp), parameter :: PARITY_TOL = 1.0e-12_dp
      !! How close a signed harmonic must be to plus or minus itself.
   real(dp), parameter :: SHELL_TOL = 1.0e-13_dp
      !! Relative tolerance of equal exponents and coefficients.
   real(dp), parameter :: FRAME_TOL = 1.0e-8_dp
      !! Bohr: basis centres against their images in the standard frame.

   type :: sym_shells_t
      !! What the AO maps need to know about a basis, one entry per shell
      logical :: cartesian = .false.
         !! Cartesian components, else real spherical harmonics.
      integer :: nao = 0
      integer, allocatable :: atom(:)    !! Atom each shell sits on, 1-based
      integer, allocatable :: l(:)       !! Angular momentum
      integer, allocatable :: nctr(:)    !! Contractions sharing the primitives
      integer, allocatable :: first(:)   !! First AO of the shell, 1-based
      integer, allocatable :: radial(:)
         !! A label of the radial part: two shells carry the same one only when
         !! their exponents and contraction coefficients are identical.
   end type sym_shells_t

   type :: sym_ao_t
      !! The AO maps of a group and its SO basis
      type(sym_group_t) :: group
      integer :: nao = 0
      integer :: nop = 0       !! Operations, which is also the number of irreps
      logical :: standard_frame = .true.
         !! Whether the basis sits on the standard frame of the group. When it
         !! does not, `u` has been rotated to the frame the basis is in and the
         !! maps, which exist only in the standard frame, are deallocated.
      integer, allocatable :: ao_map(:, :)
         !! (nao, nop): the AO that operation g sends AO a to.
      integer, allocatable :: ao_sign(:, :)
         !! (nao, nop): +1 or -1, the sign that goes with `ao_map`.
      real(dp), allocatable :: u(:, :)
         !! (nao, nao) SO basis, columns grouped by irrep in the group's irrep
         !! order. `U^T U = 1` in the Euclidean sense; the columns are not
         !! orthonormal under the AO overlap, so `U^T S U` is block diagonal
         !! rather than the identity.
      integer, allocatable :: irrep_off(:)
         !! Columns of irrep i are irrep_off(i)+1 .. irrep_off(i)+irrep_dim(i).
      integer, allocatable :: irrep_dim(:)   !! SOs of each irrep
      integer, allocatable :: atom_images(:, :)
         !! (natm, nop): the atom operation g sends atom a to, 1-based. It
         !! does not depend on the frame.
      real(dp), allocatable :: atom_ops(:, :, :)
         !! (3, 3, nop): each operation as a Cartesian matrix, in the frame
         !! the basis is in. Every one is symmetric and its own inverse.
   end type sym_ao_t

contains

   pure function n_components(cartesian, l) result(n)
      !! Functions of one contraction of a shell
      logical, intent(in) :: cartesian
      integer, intent(in) :: l
      integer :: n

      n = merge((l + 1)*(l + 2)/2, 2*l + 1, cartesian)
   end function n_components

   pure subroutine sym_ao_cartesian_powers(l, c, px, py, pz)
      !! Powers of x, y and z in Cartesian component `c` (1-based) of a shell
      integer, intent(in) :: l, c
      integer, intent(out) :: px, py, pz

      integer :: i, j, k

      k = 0
      px = 0
      py = 0
      pz = 0
      do i = 0, l
         do j = 0, i
            k = k + 1
            if (k == c) then
               px = l - i
               py = i - j
               pz = j
               return
            end if
         end do
      end do
   end subroutine sym_ao_cartesian_powers

   pure function cartesian_sign(l, c, mask) result(sg)
      !! Sign the operation `mask` gives Cartesian component `c` (1-based)
      integer, intent(in) :: l, c, mask
      integer :: sg

      integer :: px, py, pz

      call sym_ao_cartesian_powers(l, c, px, py, pz)
      sg = 1
      if (btest(mask, 0) .and. mod(px, 2) == 1) sg = -sg
      if (btest(mask, 1) .and. mod(py, 2) == 1) sg = -sg
      if (btest(mask, 2) .and. mod(pz, 2) == 1) sg = -sg
   end function cartesian_sign

   subroutine sym_ao_component_signs(cartesian, l, mask, signs, error)
      !! Sign each component of an angular momentum takes under one operation
      !!
      !! A spherical component's sign is read off the transform table: its row,
      !! with every Cartesian coefficient signed, must be plus or minus the row
      !! itself. Anything else sets `error`.
      logical, intent(in) :: cartesian
      integer, intent(in) :: l
      integer, intent(in) :: mask       !! Bit 0 flips x, bit 1 y, bit 2 z
      integer, intent(out) :: signs(:)  !! At least the shell's component count
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: block(:, :), v(:)
      real(dp) :: p
      integer :: c, m, ncart

      ncart = (l + 1)*(l + 2)/2
      if (cartesian) then
         do c = 1, ncart
            signs(c) = cartesian_sign(l, c, mask)
         end do
         return
      end if
      if (l > C2S_LMAX) then
         call error%set(ERROR_VALIDATION, "point-group symmetry: a spherical shell of l = "//to_string(l)// &
                        " is beyond the transform tables (l <= "//to_string(C2S_LMAX)//")")
         return
      end if
      allocate (block(2*l + 1, ncart), v(ncart))
      call c2s_block(l, block)
      do m = 1, 2*l + 1
         do c = 1, ncart
            v(c) = real(cartesian_sign(l, c, mask), dp)*block(m, c)
         end do
         p = dot_product(v, block(m, :))/dot_product(block(m, :), block(m, :))
         if (maxval(abs(v - p*block(m, :))) > PARITY_TOL .or. abs(abs(p) - 1.0_dp) > PARITY_TOL) then
            call error%set(ERROR_VALIDATION, "point-group symmetry: a spherical harmonic is not mapped to "// &
                           "plus or minus itself by a sign operation")
            return
         end if
         signs(m) = nint(p)
      end do
   end subroutine sym_ao_component_signs

   subroutine sym_shells_from_molecule(mol, shells)
      !! The shell description of a molecule's orbital basis
      type(czt_molecule_t), intent(in) :: mol
      type(sym_shells_t), intent(out) :: shells

      integer, allocatable :: rep(:)
      integer :: s, j, nclass

      shells%cartesian = mol%cartesian
      shells%nao = mol%nao
      allocate (shells%atom(mol%nbas), shells%l(mol%nbas), shells%nctr(mol%nbas), &
                shells%first(mol%nbas), shells%radial(mol%nbas), rep(mol%nbas))
      nclass = 0
      do s = 1, mol%nbas
         shells%atom(s) = mol%bas(LIBCINT_ATOM_OF, s) + 1
         shells%l(s) = mol%bas(LIBCINT_ANG_OF, s)
         shells%nctr(s) = mol%bas(LIBCINT_NCTR_OF, s)
         shells%first(s) = mol%shell_offset(s) + 1
         shells%radial(s) = 0
         do j = 1, nclass
            if (same_radial(mol, rep(j), s)) then
               shells%radial(s) = j
               exit
            end if
         end do
         if (shells%radial(s) == 0) then
            nclass = nclass + 1
            rep(nclass) = s
            shells%radial(s) = nclass
         end if
      end do
   end subroutine sym_shells_from_molecule

   pure function same_radial(mol, s, t) result(same)
      !! Whether two shells have the same l, exponents and coefficients
      type(czt_molecule_t), intent(in) :: mol
      integer, intent(in) :: s, t
      logical :: same

      integer :: np, nc, es, et, cs, ct

      same = .false.
      np = mol%bas(LIBCINT_NPRIM_OF, s)
      nc = mol%bas(LIBCINT_NCTR_OF, s)
      if (mol%bas(LIBCINT_ANG_OF, t) /= mol%bas(LIBCINT_ANG_OF, s)) return
      if (mol%bas(LIBCINT_NPRIM_OF, t) /= np .or. mol%bas(LIBCINT_NCTR_OF, t) /= nc) return
      es = mol%bas(LIBCINT_PTR_EXP, s)
      et = mol%bas(LIBCINT_PTR_EXP, t)
      cs = mol%bas(LIBCINT_PTR_COEFF, s)
      ct = mol%bas(LIBCINT_PTR_COEFF, t)
      same = close_enough(mol%env(es + 1:es + np), mol%env(et + 1:et + np)) .and. &
             close_enough(mol%env(cs + 1:cs + np*nc), mol%env(ct + 1:ct + np*nc))
   end function same_radial

   pure function close_enough(a, b) result(ok)
      !! Whether `b` agrees with `a` within `SHELL_TOL`, relative to `a`
      real(dp), intent(in) :: a(:), b(:)
      logical :: ok

      ok = all(abs(b - a) <= SHELL_TOL*max(abs(a), tiny(1.0_dp)))
   end function close_enough

   subroutine sym_ao_from_molecule(mol, geom, ao, error)
      !! AO maps and SO basis of a molecule under a detected group
      !!
      !! Refuses a molecule whose centres are not the standard-frame ones of
      !! `geom`.
      type(czt_molecule_t), intent(in) :: mol
      type(sym_geom_t), intent(in) :: geom
      type(sym_ao_t), intent(out) :: ao
      type(error_t), intent(inout) :: error

      type(sym_shells_t) :: shells
      real(dp) :: x(3)
      integer :: k, ia, ic

      if (.not. allocated(geom%perm)) then
         call error%set(ERROR_VALIDATION, "point-group symmetry: the geometry carries no atom permutation table")
         return
      end if
      if (size(geom%perm, 1) /= mol%natm) then
         call error%set(ERROR_VALIDATION, "point-group symmetry: the atom permutation table does not match the molecule")
         return
      end if
      do k = 1, geom%group%order
         do ia = 1, mol%natm
            x = mol%coords(:, ia)
            do ic = 1, 3
               if (btest(geom%group%ops(k), ic - 1)) x(ic) = -x(ic)
            end do
            if (maxval(abs(x - mol%coords(:, geom%perm(ia, k)))) > FRAME_TOL) then
               call error%set(ERROR_VALIDATION, "point-group symmetry: the basis centres are not invariant under "// &
                              "the group; the molecule must be built on the standard-frame coordinates")
               return
            end if
         end do
      end do
      call sym_shells_from_molecule(mol, shells)
      call sym_ao_build(shells, geom%group, geom%perm, ao, error)
   end subroutine sym_ao_from_molecule

   subroutine sym_ao_build(shells, group, perm, ao, error)
      !! AO maps, signs and the SO basis from a shell description
      !!
      !! Equivalent atoms must carry the same shells in the same order: the
      !! shell map is positional within an atom. Anything else sets `error`.
      type(sym_shells_t), intent(in) :: shells
      type(sym_group_t), intent(in) :: group
      integer, intent(in) :: perm(:, :)
         !! (natm, nop): the atom operation k sends atom i to.
      type(sym_ao_t), intent(out) :: ao
      type(error_t), intent(inout) :: error

      integer :: g, d
      integer, allocatable :: shmap(:, :)

      if (group%order < 1 .or. size(perm, 2) /= group%order) then
         call error%set(ERROR_VALIDATION, "point-group symmetry: the atom permutation table does not match the group")
         return
      end if
      if (.not. allocated(shells%atom)) then
         call error%set(ERROR_VALIDATION, "point-group symmetry: the basis has no shells")
         return
      end if
      ao%group = group
      ao%atom_images = perm
      allocate (ao%atom_ops(3, 3, group%order))
      ao%atom_ops = 0.0_dp
      do g = 1, group%order
         do d = 1, 3
            ao%atom_ops(d, d, g) = merge(-1.0_dp, 1.0_dp, btest(group%ops(g), d - 1))
         end do
      end do
      ao%nao = shells%nao
      ao%nop = group%order

      call shell_map(shells, perm, shmap, error)
      if (error%has_error()) return
      call build_maps(shells, group, shmap, ao, error)
      if (error%has_error()) return
      call build_so(ao)
   end subroutine sym_ao_build

   subroutine shell_map(shells, perm, shmap, error)
      !! shmap(s, k): the shell operation k sends shell s to
      !!
      !! The n-th shell of an atom goes to the n-th shell of its image.
      type(sym_shells_t), intent(in) :: shells
      integer, intent(in) :: perm(:, :)
      integer, allocatable, intent(out) :: shmap(:, :)
      type(error_t), intent(inout) :: error

      integer, allocatable :: cnt(:), first(:, :), nth(:)
      integer :: s, t, ia, ja, k, nshell, natm

      nshell = size(shells%atom)
      natm = size(perm, 1)
      allocate (cnt(natm), nth(nshell))
      cnt = 0
      do s = 1, nshell
         ia = shells%atom(s)
         if (ia < 1 .or. ia > natm) then
            call error%set(ERROR_VALIDATION, "point-group symmetry: a shell sits on no atom, so it has no image")
            return
         end if
         cnt(ia) = cnt(ia) + 1
         nth(s) = cnt(ia)
      end do
      allocate (first(maxval(cnt), natm), shmap(nshell, size(perm, 2)))
      first = 0
      do s = 1, nshell
         first(nth(s), shells%atom(s)) = s
      end do

      do k = 1, size(perm, 2)
         do s = 1, nshell
            ia = shells%atom(s)
            ja = perm(ia, k)
            if (cnt(ja) /= cnt(ia)) then
               call error%set(ERROR_VALIDATION, "point-group symmetry: equivalent atoms "//to_string(ia)//" and "// &
                              to_string(ja)//" have different numbers of shells")
               return
            end if
            t = first(nth(s), ja)
            if (shells%l(t) /= shells%l(s) .or. shells%nctr(t) /= shells%nctr(s) .or. &
                shells%radial(t) /= shells%radial(s)) then
               call error%set(ERROR_VALIDATION, "point-group symmetry: equivalent atoms "//to_string(ia)//" and "// &
                              to_string(ja)//" do not carry identical shells in the same order")
               return
            end if
            shmap(s, k) = t
         end do
      end do
   end subroutine shell_map

   subroutine build_maps(shells, group, shmap, ao, error)
      !! Fill `ao_map` and `ao_sign` from the shell map and component signs
      type(sym_shells_t), intent(in) :: shells
      type(sym_group_t), intent(in) :: group
      integer, intent(in) :: shmap(:, :)
      type(sym_ao_t), intent(inout) :: ao
      type(error_t), intent(inout) :: error

      integer, allocatable :: signs(:)
      integer :: k, s, c, ic, ncomp, a, b

      allocate (ao%ao_map(ao%nao, ao%nop), ao%ao_sign(ao%nao, ao%nop))
      ao%ao_map = 0
      ao%ao_sign = 0
      do k = 1, ao%nop
         do s = 1, size(shells%atom)
            ncomp = n_components(shells%cartesian, shells%l(s))
            if (allocated(signs)) deallocate (signs)
            allocate (signs(ncomp))
            call sym_ao_component_signs(shells%cartesian, shells%l(s), group%ops(k), signs, error)
            if (error%has_error()) return
            do ic = 1, shells%nctr(s)
               do c = 1, ncomp
                  a = shells%first(s) + (ic - 1)*ncomp + c - 1
                  b = shells%first(shmap(s, k)) + (ic - 1)*ncomp + c - 1
                  if (a > ao%nao .or. b > ao%nao) then
                     call error%set(ERROR_VALIDATION, "point-group symmetry: the shells hold more functions than "// &
                                    "the basis has")
                     return
                  end if
                  ao%ao_map(a, k) = b
                  ao%ao_sign(a, k) = signs(c)
               end do
            end do
         end do
      end do
      if (any(ao%ao_map == 0)) then
         call error%set(ERROR_VALIDATION, "point-group symmetry: the shells do not cover every basis function")
      end if
   end subroutine build_maps

   subroutine build_so(ao)
      !! Project the first AO of each orbit onto each irrep
      !!
      !! The projections of the members of one orbit are proportional, so one
      !! member is enough, and a projection that vanishes adds no column.
      type(sym_ao_t), intent(inout) :: ao

      real(dp), allocatable :: v(:)
      integer :: ir, a, k, j, ncol

      allocate (ao%u(ao%nao, ao%nao), ao%irrep_off(ao%nop), ao%irrep_dim(ao%nop), v(ao%nao))
      ao%u = 0.0_dp
      ncol = 0
      do ir = 1, ao%nop
         ao%irrep_off(ir) = ncol
         do a = 1, ao%nao
            if (a /= minval(ao%ao_map(a, :))) cycle
            v = 0.0_dp
            do k = 1, ao%nop
               j = ao%ao_map(a, k)
               v(j) = v(j) + real(ao%group%chars(ir, k)*ao%ao_sign(a, k), dp)
            end do
            ! The entries are integer sums, so a vanishing projection is exactly zero.
            if (sum(v*v) < 0.25_dp) cycle
            ncol = ncol + 1
            ! `a` is the lowest AO of its orbit and its entry is positive, which
            ! fixes the sign of the column.
            ao%u(:, ncol) = v/sqrt(sum(v*v))
         end do
         ao%irrep_dim(ir) = ncol - ao%irrep_off(ir)
      end do
   end subroutine build_so

   subroutine sym_ao_symmetrize(ao, a)
      !! Replace a symmetric AO matrix by its average over the group
      !!
      !! `a <- (1/|G|) sum_g R(g) a R(g)^T`. A matrix that already has the
      !! symmetry of the molecule is left as it is.
      type(sym_ao_t), intent(in) :: ao
      real(dp), intent(inout) :: a(:, :)   !! (nao, nao)

      real(dp), allocatable :: w(:, :)
      integer :: i, j, g

      allocate (w(ao%nao, ao%nao))
      w = 0.0_dp
      ! Every operation is its own inverse, so R a R^T at (i, j) is the signed
      ! element at the images of i and j.
      do g = 1, ao%nop
         do j = 1, ao%nao
            do i = 1, ao%nao
               w(i, j) = w(i, j) + real(ao%ao_sign(i, g)*ao%ao_sign(j, g), dp)*a(ao%ao_map(i, g), ao%ao_map(j, g))
            end do
         end do
      end do
      a = w/real(ao%nop, dp)
   end subroutine sym_ao_symmetrize

end module mqc_czt_sym_ao
