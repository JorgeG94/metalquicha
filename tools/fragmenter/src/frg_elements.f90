!! Per-element data the fragmenter's rules are written in terms of.
module frg_elements
   !! Symbols, covalent radii and the few classifications a bonding rule needs.
   use pic_types, only: dp, default_int
   use pic_ascii, only: to_lower
   implicit none
   private

   public :: MAX_Z
   public :: element_symbol, atomic_number, covalent_radius
   public :: valence_electrons, is_metal, is_ionic_metal

   integer(default_int), parameter :: MAX_Z = 86
      !! Heaviest element the tables cover

   character(len=2), parameter :: SYMBOLS(MAX_Z) = [character(len=2) :: &
                     "H", "He", "Li", "Be", "B", "C", "N", "O", "F", "Ne", "Na", "Mg", "Al", "Si", "P", "S", "Cl", "Ar", &
               "K", "Ca", "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn", "Ga", "Ge", "As", "Se", "Br", "Kr", &
               "Rb", "Sr", "Y", "Zr", "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd", "In", "Sn", "Sb", "Te", "I", "Xe", &
                   "Cs", "Ba", "La", "Ce", "Pr", "Nd", "Pm", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho", "Er", "Tm", "Yb", "Lu", &
                                  "Hf", "Ta", "W", "Re", "Os", "Ir", "Pt", "Au", "Hg", "Tl", "Pb", "Bi", "Po", "At", "Rn"]
      !! Element symbols by atomic number

   ! Single-bond covalent radii of Pyykko and Atsumi, Chem. Eur. J. 15, 186
   ! (2009), in picometres.
   integer(default_int), parameter :: RADII_PM(MAX_Z) = [integer(default_int) :: &
                                         32, 46, 133, 102, 85, 75, 71, 63, 64, 67, 155, 139, 126, 116, 111, 103, 99, 96, &
                               196, 171, 148, 136, 134, 122, 119, 116, 111, 110, 112, 118, 124, 121, 121, 116, 114, 117, &
                               210, 185, 163, 154, 147, 138, 128, 125, 125, 120, 128, 136, 142, 140, 140, 136, 133, 131, &
                                    232, 196, 180, 163, 176, 174, 173, 172, 168, 169, 168, 167, 166, 165, 164, 170, 162, &
                                                152, 146, 137, 131, 129, 122, 123, 124, 133, 144, 144, 151, 145, 147, 142]

   ! Valence electrons of the main-group elements the octet count is applied
   ! to; zero marks an element it is not applied to.
   integer(default_int), parameter :: VALENCE(MAX_Z) = [integer(default_int) :: &
                                                        1, 2, 0, 0, 3, 4, 5, 6, 7, 8, 0, 0, 3, 4, 5, 6, 7, 8, &
                                                        0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 4, 5, 6, 7, 8, &
                                                        0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 5, 6, 7, 8, &
                                                        0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, &
                                                        0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 7, 8]

contains

   pure function element_symbol(z) result(symbol)
      !! Symbol of element `z`, or `"X"` outside the table.
      integer(default_int), intent(in) :: z
      character(len=:), allocatable :: symbol

      if (z >= 1 .and. z <= MAX_Z) then
         symbol = trim(SYMBOLS(z))
      else
         symbol = "X"
      end if
   end function element_symbol

   pure function atomic_number(symbol) result(z)
      !! Atomic number for a symbol in any letter case; zero when unknown.
      character(len=*), intent(in) :: symbol
      integer(default_int) :: z
      integer(default_int) :: k
      character(len=:), allocatable :: wanted

      wanted = to_lower(trim(adjustl(symbol)))
      z = 0
      do k = 1, MAX_Z
         if (to_lower(trim(SYMBOLS(k))) == wanted) then
            z = k
            return
         end if
      end do
   end function atomic_number

   pure function covalent_radius(z) result(radius)
      !! Single-bond covalent radius in Angstrom.
      integer(default_int), intent(in) :: z
      real(dp) :: radius

      radius = 0.01_dp*real(RADII_PM(z), dp)
   end function covalent_radius

   pure function valence_electrons(z) result(n)
      !! Valence electrons of a main-group element; zero where the octet count does not apply.
      integer(default_int), intent(in) :: z
      integer(default_int) :: n

      n = VALENCE(z)
   end function valence_electrons

   pure function is_ionic_metal(z) result(ionic)
      !! Alkali and alkaline-earth metals, which are treated as bare ions and never bonded.
      integer(default_int), intent(in) :: z
      logical :: ionic

      ionic = any(z == [3, 11, 12, 19, 20, 37, 38, 55, 56])
   end function is_ionic_metal

   pure function is_metal(z) result(metal)
      !! Every element whose bonds the rules refuse to reason about.
      integer(default_int), intent(in) :: z
      logical :: metal

      metal = VALENCE(z) == 0
   end function is_metal

end module frg_elements
