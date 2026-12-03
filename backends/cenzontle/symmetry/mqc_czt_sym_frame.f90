!! The SO basis of a molecule that is not on the standard frame of its group
module mqc_czt_sym_frame
   !! The exact AO rotation between the standard frame of a point group and
   !! the frame a molecule was given in.
   !!
   !! Detection moves a molecule: `x_std = rot (x - shift)` (`sym_geom_t`). An
   !! AO of the standard frame, seen from the input frame, is the same shell
   !! on the same atom with its angular part turned, and a homogeneous
   !! polynomial of degree `l` turned by `rot` is again one. So, per shell and
   !! exactly,
   !!
   !!     chi_std(mu) = sum_nu D(nu, mu) chi_in(nu)
   !!
   !! Coefficient vectors follow as `C_in = D C_std`, and a matrix of integrals
   !! as `S_std = D^T S_in D`. `D` is orthogonal for spherical shells and not
   !! for Cartesian ones, whose components are not orthonormal.
   !!
   !! This is what lets an SCF stay in the frame the deck gave: the SO basis is
   !! built in the standard frame, where the operations are signed
   !! permutations, and its columns are rotated here.
   use pic_types, only: dp
   use pic_strings, only: to_string
   use mqc_error, only: error_t, ERROR_VALIDATION
   use mqc_sym_geom, only: sym_geom_t
   use mqc_czt_ao_data, only: C2S_LMAX, c2s_block
   use mqc_czt_integrals, only: czt_molecule_t
   use mqc_czt_sym_ao, only: sym_shells_t, sym_ao_t, sym_ao_build, sym_shells_from_molecule, &
                             sym_ao_cartesian_powers
   implicit none
   private

   public :: sym_frame_blocks, sym_frame_rotate_rows, sym_ao_in_input_frame

   real(dp), parameter :: FRAME_TOL = 1.0e-8_dp
      !! Bohr: a molecule's centres against the symmetrised input-frame ones.
   real(dp), parameter :: IDENTITY_TOL = 1.0e-14_dp
      !! A rotation this close to the identity is the identity.

contains

   subroutine cartesian_block(l, rot, d)
      !! D(nu, mu) of degree `l` in libcint's Cartesian component order
      !!
      !! Component mu, a monomial in `rot y`, expanded in the monomials in `y`.
      integer, intent(in) :: l
      real(dp), intent(in) :: rot(3, 3)
      real(dp), intent(out) :: d(:, :)

      real(dp), allocatable :: poly(:, :, :), nxt(:, :, :)
      integer, allocatable :: slot(:, :, :)
      integer :: nc, c, i, k, qx, qy, qz
      integer :: q(3)

      nc = (l + 1)*(l + 2)/2
      allocate (slot(0:l, 0:l, 0:l), poly(0:l, 0:l, 0:l), nxt(0:l, 0:l, 0:l))
      slot = 0
      do c = 1, nc
         call sym_ao_cartesian_powers(l, c, q(1), q(2), q(3))
         slot(q(1), q(2), q(3)) = c
      end do
      d(1:nc, 1:nc) = 0.0_dp
      do c = 1, nc
         call sym_ao_cartesian_powers(l, c, q(1), q(2), q(3))
         poly = 0.0_dp
         poly(0, 0, 0) = 1.0_dp
         ! prod_i (sum_j rot(i, j) y_j)^q_i, one linear factor at a time
         do i = 1, 3
            do k = 1, q(i)
               nxt = 0.0_dp
               do qz = 0, l
                  do qy = 0, l
                     do qx = 0, l
                        if (poly(qx, qy, qz) == 0.0_dp) cycle
                        if (qx < l) nxt(qx + 1, qy, qz) = nxt(qx + 1, qy, qz) + rot(i, 1)*poly(qx, qy, qz)
                        if (qy < l) nxt(qx, qy + 1, qz) = nxt(qx, qy + 1, qz) + rot(i, 2)*poly(qx, qy, qz)
                        if (qz < l) nxt(qx, qy, qz + 1) = nxt(qx, qy, qz + 1) + rot(i, 3)*poly(qx, qy, qz)
                     end do
                  end do
               end do
               poly = nxt
            end do
         end do
         do qz = 0, l
            do qy = 0, l
               do qx = 0, l
                  if (slot(qx, qy, qz) > 0) d(slot(qx, qy, qz), c) = poly(qx, qy, qz)
               end do
            end do
         end do
      end do
   end subroutine cartesian_block

   subroutine spherical_block(l, dc, x, error)
      !! The spherical block from the Cartesian one
      !!
      !! With `T` the (2l+1) by n_cart transform, a turned harmonic stays in its
      !! shell, so `T^T X = D T^T` has the exact solution
      !! `X = (T T^T)^-1 T D T^T`.
      integer, intent(in) :: l
      real(dp), intent(in) :: dc(:, :)
      real(dp), intent(out) :: x(:, :)
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: t(:, :), g(:, :), rhs(:, :)
      real(dp) :: piv, f
      integer :: nc, ns, i, k, p

      nc = (l + 1)*(l + 2)/2
      ns = 2*l + 1
      allocate (t(ns, nc), g(ns, ns), rhs(ns, ns))
      call c2s_block(l, t)
      g = matmul(t, transpose(t))
      rhs = matmul(t, matmul(dc(1:nc, 1:nc), transpose(t)))
      ! Gauss-Jordan with partial pivoting on the small Gram system
      do k = 1, ns
         p = k
         do i = k + 1, ns
            if (abs(g(i, k)) > abs(g(p, k))) p = i
         end do
         if (abs(g(p, k)) < 1.0e-12_dp) then
            call error%set(ERROR_VALIDATION, "point-group symmetry: singular spherical transform block")
            return
         end if
         if (p /= k) then
            g([k, p], :) = g([p, k], :)
            rhs([k, p], :) = rhs([p, k], :)
         end if
         piv = g(k, k)
         g(k, :) = g(k, :)/piv
         rhs(k, :) = rhs(k, :)/piv
         do i = 1, ns
            if (i == k) cycle
            f = g(i, k)
            g(i, :) = g(i, :) - f*g(k, :)
            rhs(i, :) = rhs(i, :) - f*rhs(k, :)
         end do
      end do
      x(1:ns, 1:ns) = rhs
      if (maxval(abs(matmul(dc(1:nc, 1:nc), transpose(t)) - matmul(transpose(t), rhs))) > 1.0e-10_dp) then
         call error%set(ERROR_VALIDATION, "point-group symmetry: a rotated spherical harmonic left its shell")
      end if
   end subroutine spherical_block

   subroutine sym_frame_blocks(rot, cartesian, lmax, dl, error)
      !! The per-shell rotation blocks for `l = 0..lmax`
      real(dp), intent(in) :: rot(3, 3)   !! Rows are the frame axes
      logical, intent(in) :: cartesian
      integer, intent(in) :: lmax
      real(dp), allocatable, intent(out) :: dl(:, :, :)
         !! (n, n, 0:lmax); the leading block of each l is its D, sized by the
         !! shell's Cartesian or spherical component count.
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: dc(:, :)
      integer :: l, nc, nb

      if (.not. cartesian .and. lmax > C2S_LMAX) then
         call error%set(ERROR_VALIDATION, "point-group symmetry: a spherical shell of l = "//to_string(lmax)// &
                        " is beyond the transform tables (l <= "//to_string(C2S_LMAX)//")")
         return
      end if
      nc = (lmax + 1)*(lmax + 2)/2
      nb = merge(nc, 2*lmax + 1, cartesian)
      allocate (dl(nb, nb, 0:lmax), dc(nc, nc))
      dl = 0.0_dp
      do l = 0, lmax
         nc = (l + 1)*(l + 2)/2
         call cartesian_block(l, rot, dc)
         if (cartesian) then
            dl(1:nc, 1:nc, l) = dc(1:nc, 1:nc)
         else
            call spherical_block(l, dc, dl(:, :, l), error)
            if (error%has_error()) return
         end if
      end do
   end subroutine sym_frame_blocks

   subroutine sym_frame_rotate_rows(shells, dl, a)
      !! `a <- D a`, one shell block of rows at a time
      type(sym_shells_t), intent(in) :: shells
      real(dp), intent(in) :: dl(:, :, 0:)
      real(dp), intent(inout) :: a(:, :)   !! (nao, m)

      integer :: s, ic, a0, nc, l

      do s = 1, size(shells%atom)
         l = shells%l(s)
         nc = merge((l + 1)*(l + 2)/2, 2*l + 1, shells%cartesian)
         do ic = 1, shells%nctr(s)
            a0 = shells%first(s) + (ic - 1)*nc
            a(a0:a0 + nc - 1, :) = matmul(dl(1:nc, 1:nc, l), a(a0:a0 + nc - 1, :))
         end do
      end do
   end subroutine sym_frame_rotate_rows

   subroutine sym_ao_in_input_frame(mol, geom, ao, error)
      !! The SO basis of a molecule that sits on the symmetrised input frame
      !!
      !! `mol` must be built on `geom%r_sym`. The result's `u` spans the irreps
      !! in the AO basis of `mol`; unless the two frames coincide its
      !! `ao_map` and `ao_sign` are released, since the operations are signed
      !! permutations only in the standard frame.
      type(czt_molecule_t), intent(in) :: mol
      type(sym_geom_t), intent(in) :: geom
      type(sym_ao_t), intent(out) :: ao
      type(error_t), intent(inout) :: error

      type(sym_shells_t) :: shells
      real(dp), allocatable :: dl(:, :, :)
      real(dp) :: eye(3, 3)
      integer :: i

      if (.not. allocated(geom%perm) .or. .not. allocated(geom%r_sym)) then
         call error%set(ERROR_VALIDATION, "point-group symmetry: the geometry carries no atom permutation table")
         return
      end if
      if (size(geom%r_sym, 2) /= mol%natm) then
         call error%set(ERROR_VALIDATION, "point-group symmetry: the detected geometry does not match the molecule")
         return
      end if
      if (maxval(abs(mol%coords - geom%r_sym)) > FRAME_TOL) then
         call error%set(ERROR_VALIDATION, "point-group symmetry: the molecule must be built on the symmetrised "// &
                        "coordinates of the detected geometry")
         return
      end if
      call sym_shells_from_molecule(mol, shells)
      call sym_ao_build(shells, geom%group, geom%perm, ao, error)
      if (error%has_error()) return

      eye = 0.0_dp
      do i = 1, 3
         eye(i, i) = 1.0_dp
      end do
      if (maxval(abs(geom%rot - eye)) <= IDENTITY_TOL) return

      call sym_frame_blocks(geom%rot, shells%cartesian, maxval(shells%l), dl, error)
      if (error%has_error()) return
      call sym_frame_rotate_rows(shells, dl, ao%u)
      do i = 1, ao%nop
         ao%atom_ops(:, :, i) = matmul(transpose(geom%rot), matmul(ao%atom_ops(:, :, i), geom%rot))
      end do
      ao%standard_frame = .false.
      deallocate (ao%ao_map, ao%ao_sign)
   end subroutine sym_ao_in_input_frame

end module mqc_czt_sym_frame
