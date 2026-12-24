!! Orbitals as a Molden file, for viewers that evaluate them from coefficients
module mqc_czt_molden
   !! A basis, a geometry and any set of orbitals over it in the Molden format.
   !!
   !! Nothing here knows what kind of orbital it was handed: coefficients,
   !! labels, occupations and energies are all that is written about one.
   !!
   !! **Every file is Cartesian**, whatever the basis of the calculation, so
   !! that readers without spherical harmonics can draw it. A spherical shell is
   !! rewritten over Cartesian functions with libcint's own transform, which
   !! changes no orbital. Each function in the file is normalised by itself --
   !! `xy` as well as `xx` -- and the contraction coefficients refer to
   !! normalised primitives and normalise the contracted function.
   !!
   !! Molden defines no ordering above g, so a basis beyond it is refused.
   use pic_types, only: dp
   use pic_io, only: to_char
   use mqc_error, only: error_t, ERROR_VALIDATION, ERROR_IO
   use mqc_elements, only: element_number_to_symbol
   use mqc_czt_integrals, only: czt_molecule_t, shell_dim
   use mqc_czt_ao, only: max_ao_l
   use mqc_czt_ao_data, only: c2s_block, common_fac_sp
   use libcint_fortran, only: libcint_gto_norm, LIBCINT_ATOM_OF, LIBCINT_ANG_OF, &
                              LIBCINT_NPRIM_OF, LIBCINT_NCTR_OF, LIBCINT_PTR_EXP, &
                              LIBCINT_PTR_COEFF
   implicit none
   private

   public :: write_molden
   public :: check_molden_basis

   integer, parameter :: MOLDEN_LMAX = 4
      !! Highest angular momentum the format has an ordering for, g.

   character(len=1), parameter :: SHELL_LETTERS(0:MOLDEN_LMAX) = &
                                  ["s", "p", "d", "f", "g"]

   integer, parameter :: MONOMIAL_OFFSET(0:MOLDEN_LMAX) = [0, 1, 4, 10, 20]
      !! Where each l starts in `MONOMIALS`, 0-based.

   integer, parameter :: N_MONOMIALS = 35
      !! One, three, six, ten and fifteen functions, s to g.

   character(len=4), parameter :: MONOMIALS(N_MONOMIALS) = [character(len=4) :: &
                                                            "", &
                                                            "x", "y", "z", &
                                                            "xx", "yy", "zz", "xy", "xz", "yz", &
                                                   "xxx", "yyy", "zzz", "xyy", "xxy", "xxz", "xzz", "yzz", "yyz", "xyz", &
                                                 "xxxx", "yyyy", "zzzz", "xxxy", "xxxz", "yyyx", "yyyz", "zzzx", "zzzy", &
                                                            "xxyy", "xxzz", "yyzz", "xxyz", "yyxz", "zzxy"]
      !! The Cartesian components of every shell, in the order Molden lists them.

contains

   subroutine check_molden_basis(mol, error)
      !! Refuse a basis the Molden format cannot hold
      type(czt_molecule_t), intent(in) :: mol
      type(error_t), intent(inout) :: error

      integer :: l_max

      if (error%has_error()) return
      l_max = max_ao_l(mol)
      if (l_max > MOLDEN_LMAX) then
         call error%set(ERROR_VALIDATION, "a Molden file cannot hold this basis: it has "// &
                        "shells of angular momentum "//to_char(l_max)//" (h or higher), "// &
                        "and the format defines no order of functions above g")
      end if
   end subroutine check_molden_basis

   subroutine write_molden(path, mol, coefficients, labels, occupations, energies, &
                           title, error)
      !! Write `mol`'s basis, its atoms and a set of orbitals to `path`
      !!
      !! `[Atoms]` is in Bohr and carries atomic numbers, also for an atom whose
      !! core an effective potential replaces. Every coefficient of every orbital
      !! is written, in the order the orbitals are given.
      character(len=*), intent(in) :: path
      type(czt_molecule_t), intent(in) :: mol
      real(dp), intent(in) :: coefficients(:, :)
         !! (mol%nao, n_orb), over the molecule's own basis functions
      character(len=*), intent(in) :: labels(:)
         !! (n_orb), written as `Sym=`; no blanks and no brackets
      real(dp), intent(in) :: occupations(:)   !! (n_orb)
      real(dp), intent(in) :: energies(:)      !! (n_orb), hartree
      character(len=*), intent(in) :: title    !! One line, no brackets
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: cartesian(:, :)
      integer :: unit, status, n_orb, i, row
      character(len=256) :: message

      if (error%has_error()) return
      call check_molden_basis(mol, error)
      if (error%has_error()) return
      n_orb = size(coefficients, 2)
      if (size(coefficients, 1) /= mol%nao) then
         call error%set(ERROR_VALIDATION, "orbital coefficients run over "// &
                        to_char(size(coefficients, 1))//" basis functions but the "// &
                        "molecule has "//to_char(mol%nao))
         return
      end if
      if (size(labels) /= n_orb .or. size(occupations) /= n_orb .or. &
          size(energies) /= n_orb) then
         call error%set(ERROR_VALIDATION, "a Molden file needs one label, occupation "// &
                        "and energy for each of its "//to_char(n_orb)//" orbitals")
         return
      end if

      open (newunit=unit, file=path, status="replace", action="write", &
            iostat=status, iomsg=message)
      if (status /= 0) then
         call error%set(ERROR_IO, "cannot write Molden file '"//path//"': "//trim(message))
         return
      end if

      write (unit, "(a)") "[Molden Format]"
      write (unit, "(a)") "[Title]"
      write (unit, "(a)") " "//title
      write (unit, "(a)") "[Atoms] AU"
      do i = 1, mol%natm
         write (unit, "(a,i6,i5,3f20.10)") &
            " "//trim(element_number_to_symbol(mol%atomic_numbers(i))), i, &
            mol%atomic_numbers(i), mol%coords(:, i)
      end do
      call write_basis(unit, mol, coefficients, cartesian)

      write (unit, "(a)") "[MO]"
      do i = 1, n_orb
         write (unit, "(a)") " Sym= "//trim(labels(i))
         write (unit, "(a,es20.12)") " Ene= ", energies(i)
         write (unit, "(a)") " Spin= Alpha"
         write (unit, "(a,f12.8)") " Occup= ", occupations(i)
         do row = 1, size(cartesian, 1)
            write (unit, "(i6,es22.12e3)", iostat=status, iomsg=message) row, cartesian(row, i)
            if (status /= 0) exit
         end do
         if (status /= 0) exit
      end do
      if (status == 0) then
         close (unit, iostat=status, iomsg=message)
      else
         close (unit)
      end if
      if (status /= 0) then
         call error%set(ERROR_IO, "writing Molden file '"//path//"' failed: "//trim(message))
      end if
   end subroutine write_molden

   subroutine write_basis(unit, mol, coefficients, cartesian)
      !! Write `[GTO]`, and give the orbitals over the functions it declares
      !!
      !! One block per shell and contraction column, atom by atom; `cartesian`
      !! is filled in that same order.
      integer, intent(in) :: unit
      type(czt_molecule_t), intent(in) :: mol
      real(dp), intent(in) :: coefficients(:, :)   !! (mol%nao, n_orb)
      real(dp), allocatable, intent(out) :: cartesian(:, :)
         !! (number of Cartesian functions, n_orb)

      real(dp), allocatable :: exponents(:), contraction(:), transform(:, :), block(:, :)
      real(dp) :: norm, factor
      integer :: iatom, ish, ic, l, nprim, nctr, n_cart, n_here, first, row, m, n_total

      n_total = 0
      do ish = 1, mol%nbas
         l = mol%bas(LIBCINT_ANG_OF, ish)
         n_total = n_total + mol%bas(LIBCINT_NCTR_OF, ish)*(l + 1)*(l + 2)/2
      end do
      allocate (cartesian(n_total, size(coefficients, 2)))

      write (unit, "(a)") "[GTO]"
      row = 0
      do iatom = 1, mol%natm
         write (unit, "(i4,a)") iatom, " 0"
         do ish = 1, mol%nbas
            if (mol%bas(LIBCINT_ATOM_OF, ish) + 1 /= iatom) cycle
            l = mol%bas(LIBCINT_ANG_OF, ish)
            nprim = mol%bas(LIBCINT_NPRIM_OF, ish)
            nctr = mol%bas(LIBCINT_NCTR_OF, ish)
            n_cart = (l + 1)*(l + 2)/2
            n_here = shell_dim(mol%cartesian, ish - 1, mol%bas)/nctr
            exponents = mol%env(mol%bas(LIBCINT_PTR_EXP, ish) + 1: &
                                mol%bas(LIBCINT_PTR_EXP, ish) + nprim)
            if (.not. mol%cartesian) then
               if (allocated(transform)) deallocate (transform)
               allocate (transform(2*l + 1, n_cart))
               call c2s_block(l, transform)
            end if

            do ic = 1, nctr
               call contraction_of(mol, ish, ic, exponents, contraction, norm)
               write (unit, "(1x,a1,i6,a)") SHELL_LETTERS(l), nprim, "  1.00"
               do m = 1, nprim
                  write (unit, "(2es24.14e3)") exponents(m), contraction(m)/norm
               end do

               ! This column's functions, over libcint's Cartesian monomials.
               first = mol%shell_offset(ish) + (ic - 1)*n_here
               if (mol%cartesian) then
                  block = coefficients(first + 1:first + n_here, :)
               else
                  block = matmul(transpose(transform), coefficients(first + 1:first + n_here, :))
               end if
               do m = 1, n_cart
                  ! libcint's function is `common_fac_sp` times the monomial times
                  ! the radial part; the file's is that monomial normalised.
                  factor = common_fac_sp(l)*norm*sqrt(angular_square(monomial_powers(l, m)))
                  cartesian(row + m, :) = factor*block(libcint_index(monomial_powers(l, m)), :)
               end do
               row = row + n_cart
            end do
         end do
         write (unit, "(a)") ""
      end do
   end subroutine write_basis

   subroutine contraction_of(mol, ish, ic, exponents, contraction, norm)
      !! One contraction column over normalised primitives, and its own norm
      type(czt_molecule_t), intent(in) :: mol
      integer, intent(in) :: ish   !! Shell, 1-based
      integer, intent(in) :: ic    !! Contraction column, 1-based
      real(dp), intent(in) :: exponents(:)
      real(dp), allocatable, intent(out) :: contraction(:)
         !! As `mol` holds them, with the primitive normalisation divided out
      real(dp), intent(out) :: norm
         !! `sqrt(<chi|chi>)` of the contracted radial function: one unless the
         !! molecule was built without contraction normalisation

      integer :: l, nprim, start, i, j
      real(dp) :: square

      l = mol%bas(LIBCINT_ANG_OF, ish)
      nprim = size(exponents)
      start = mol%bas(LIBCINT_PTR_COEFF, ish) + (ic - 1)*nprim
      allocate (contraction(nprim))
      do i = 1, nprim
         contraction(i) = mol%env(start + i)/libcint_gto_norm(l, exponents(i))
      end do
      square = 0.0_dp
      do i = 1, nprim
         do j = 1, nprim
            square = square + contraction(i)*contraction(j) &
                     *(2.0_dp*sqrt(exponents(i)*exponents(j))/(exponents(i) + exponents(j))) &
                     **(real(l, dp) + 1.5_dp)
         end do
      end do
      norm = sqrt(square)
   end subroutine contraction_of

   pure function monomial_powers(l, m) result(powers)
      !! The powers of x, y and z of Molden's `m`-th function of a shell
      integer, intent(in) :: l, m
      integer :: powers(3)

      integer :: i

      powers = 0
      associate (name => MONOMIALS(MONOMIAL_OFFSET(l) + m))
         do i = 1, l
            associate (axis => index("xyz", name(i:i)))
               powers(axis) = powers(axis) + 1
            end associate
         end do
      end associate
   end function monomial_powers

   pure function libcint_index(powers) result(position)
      !! Where `x^a y^b z^c` sits in libcint's order within its shell, 1-based
      integer, intent(in) :: powers(3)
      integer :: position

      integer :: i

      i = powers(2) + powers(3)
      position = i*(i + 1)/2 + powers(3) + 1
   end function libcint_index

   pure function angular_square(powers) result(value)
      !! The integral of `(x^a y^b z^c / r^l)^2` over the unit sphere
      integer, intent(in) :: powers(3)
      real(dp) :: value

      real(dp), parameter :: FOUR_PI = 16.0_dp*atan(1.0_dp)
      integer :: axis

      value = FOUR_PI/double_factorial(2*sum(powers) + 1)
      do axis = 1, 3
         value = value*double_factorial(2*powers(axis) - 1)
      end do
   end function angular_square

   pure function double_factorial(n) result(value)
      !! `n!!`, one for `n` below two
      integer, intent(in) :: n
      real(dp) :: value

      integer :: k

      value = 1.0_dp
      do k = n, 2, -2
         value = value*real(k, dp)
      end do
   end function double_factorial

end module mqc_czt_molden
