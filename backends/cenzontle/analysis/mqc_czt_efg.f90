!! The electric field gradient at each nucleus
module mqc_czt_efg
   !! The second derivative of the electrostatic potential at a nucleus,
   !! from the nuclei around it and the electron density. A nucleus with a
   !! quadrupole moment couples to it, and the coupling constant is what a
   !! spectrum of 2H, 14N or 17O measures.
   !!
   !! It is an expectation value: nothing is solved. The electrons' part is
   !! the density against the traceless second derivative of `1/r` about
   !! the nucleus, the nuclei's part a sum over the other point charges.
   use pic_types, only: dp
   use pic_logger, only: logger => global_logger
   use mqc_error, only: error_t, ERROR_VALIDATION
   use mqc_czt_integrals, only: czt_molecule_t
   use mqc_czt_esp, only: ddrinv_matrices
   use mqc_nmr_summary, only: field_gradient_summary
   use mqc_nmr_isotopes, only: quadrupolar_isotope, quadrupole_coupling_mhz, &
                               ISOTOPE_LABEL_LEN
   implicit none
   private

   public :: czt_field_gradient
   public :: print_field_gradient_report

   integer, parameter :: LINE_LEN = 160
      !! Length of a formatted report line
   integer, parameter :: LABEL_LEN = 16
      !! Length of an atom's label in the report

contains

   subroutine czt_field_gradient(mol, density, gradient, error)
      !! The field gradient tensor at every nucleus, in atomic units
      type(czt_molecule_t), intent(in) :: mol
      real(dp), intent(in) :: density(:, :)
         !! (n_ao, n_ao), both spins summed
      real(dp), allocatable, intent(out) :: gradient(:, :, :)
         !! (3, 3, n_atoms), symmetric and traceless. Positive where the
         !! potential of a positive charge curves upward: the nuclei's part
         !! less the electrons'.
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: dd(:, :, :, :, :)
      real(dp) :: electrons(3, 3), nuclei(3, 3), r(3)
      real(dp) :: trace, distance
      integer :: ia, ib, x, y

      if (error%has_error()) return
      if (size(density, 1) /= mol%nao .or. size(density, 2) /= mol%nao) then
         call error%set(ERROR_VALIDATION, "the field gradient was given a density "// &
                        "that is not the size of the basis")
         return
      end if
      allocate (gradient(3, 3, mol%natm))
      do ia = 1, mol%natm
         ! One nucleus at a time: nine matrices each, and no need of them all.
         call ddrinv_matrices(mol, mol%coords(:, ia:ia), dd, error)
         if (error%has_error()) return
         do y = 1, 3
            do x = 1, 3
               electrons(x, y) = sum(dd(:, :, x, y, 1)*density)
            end do
         end do
         ! The derivative carries the density at the nucleus in its trace,
         ! which belongs to the contact interaction and not to this one.
         trace = electrons(1, 1) + electrons(2, 2) + electrons(3, 3)
         do x = 1, 3
            electrons(x, x) = electrons(x, x) - trace/3.0_dp
         end do

         nuclei = 0.0_dp
         do ib = 1, mol%natm
            if (ib == ia) cycle
            r = mol%coords(:, ib) - mol%coords(:, ia)
            distance = norm2(r)
            do y = 1, 3
               do x = 1, 3
                  nuclei(x, y) = nuclei(x, y) + 3.0_dp*mol%charges(ib)*r(x)*r(y)/distance**5
               end do
               nuclei(y, y) = nuclei(y, y) - mol%charges(ib)/distance**3
            end do
         end do
         gradient(:, :, ia) = nuclei - electrons
      end do
   end subroutine czt_field_gradient

   subroutine print_field_gradient_report(gradient, element_numbers, symbols)
      !! Principal values, asymmetry and coupling constant per nucleus
      !!
      !! The coupling constant is for the element's quadrupolar isotope and
      !! is left blank where it has none. The tensors follow at the verbose
      !! level.
      real(dp), intent(in) :: gradient(:, :, :)   !! (3, 3, n_atoms), atomic units
      integer, intent(in) :: element_numbers(:)
      character(len=*), intent(in) :: symbols(:)

      character(len=LINE_LEN) :: line
      character(len=LABEL_LEN) :: label
      character(len=ISOTOPE_LABEL_LEN) :: isotope
      real(dp) :: principal(3)
      real(dp) :: asymmetry, moment
      integer :: ia, x

      call logger%info("")
      call logger%info("  ==== electric field gradient at the nuclei, atomic units ====")
      call logger%info("")
      call logger%info("     atom            Vxx           Vyy           Vzz     "// &
                       "asymmetry   isotope      C_Q (MHz)")
      do ia = 1, size(gradient, 3)
         call field_gradient_summary(gradient(:, :, ia), principal, asymmetry)
         call quadrupolar_isotope(element_numbers(ia), isotope, moment)
         write (label, "(a,i0)") trim(adjustl(symbols(ia)))//" ", ia
         if (len_trim(isotope) > 0) then
            write (line, "(4x,a8,3f14.6,f14.6,3x,a8,f14.4)") label, principal, asymmetry, &
               isotope, quadrupole_coupling_mhz(principal(3), moment)
         else
            write (line, "(4x,a8,3f14.6,f14.6)") label, principal, asymmetry
         end if
         call logger%info(trim(line))
      end do
      call logger%verbose("")
      do ia = 1, size(gradient, 3)
         write (label, "(a,i0)") trim(adjustl(symbols(ia)))//" ", ia
         call logger%verbose("    "//trim(label))
         do x = 1, 3
            write (line, "(6x,3f16.8)") gradient(x, :, ia)
            call logger%verbose(trim(line))
         end do
      end do
      call logger%info("")
   end subroutine print_field_gradient_report

end module mqc_czt_efg
