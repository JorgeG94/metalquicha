!! The isotope an NMR experiment observes for each element, and its g factor
module mqc_nmr_isotopes
   !! A spin-spin coupling in hertz belongs to a pair of isotopes, not of
   !! elements: it is the reduced coupling times the two nuclear g factors.
   !! This is the table that turns one into the other, for the isotope a
   !! spectrometer is usually tuned to. Carbon is 13C, not the abundant and
   !! spinless 12C.
   use pic_types, only: dp
   use mqc_physical_constants, only: HARTREE_TO_HZ, HARTREE_TO_JOULE, &
                                     NUCLEAR_MAGNETON_AU, NUCLEAR_MAGNETON_SI, &
                                     BOHR_TO_ANGSTROM
   implicit none
   private

   public :: nmr_isotope
   public :: reduced_to_hertz
   public :: reduced_to_si
   public :: quadrupolar_isotope
   public :: quadrupole_coupling_mhz
   public :: ISOTOPE_LABEL_LEN

   integer, parameter :: N_TABLE = 17
   integer, parameter :: LABEL_LEN = 5
      !! Length of the longest label in the table
   integer, parameter :: ISOTOPE_LABEL_LEN = 8
      !! Length a caller should give the label `nmr_isotope` fills
   character(len=LABEL_LEN), parameter :: LABELS(N_TABLE) = &
                                          [character(len=LABEL_LEN) :: &
                                           "1H", "3He", "7Li", "9Be", "11B", "13C", &
                                           "15N", "17O", "19F", "21Ne", "23Na", "25Mg", &
                                           "27Al", "29Si", "31P", "33S", "35Cl"]
   real(dp), parameter :: G_FACTORS(N_TABLE) = [ &
                          5.5856946893_dp, -4.255250615_dp, 2.170951_dp, -0.784993_dp, &
                          1.792433_dp, 1.4048236_dp, -0.56637768_dp, -0.757516_dp, &
                          5.257736_dp, -0.441198_dp, 1.478348_dp, -0.34218_dp, &
                          1.4566028_dp, -1.11058_dp, 2.26320_dp, 0.429214_dp, 0.5479162_dp]
      !! Magnetic moment in nuclear magnetons over the spin, H through Cl

   real(dp), parameter :: SI_REPORT_SCALE = 1.0e-19_dp
      !! The reduced coupling is quoted in units of 10^19 T^2/J

   character(len=LABEL_LEN), parameter :: QUADRUPOLAR_LABELS(N_TABLE) = &
                                          [character(len=LABEL_LEN) :: &
                                           "2H", "", "7Li", "9Be", "11B", "", &
                                           "14N", "17O", "", "21Ne", "23Na", "25Mg", &
                                           "27Al", "", "", "33S", "35Cl"]
      !! The isotope with a quadrupole moment that an experiment observes,
      !! blank where the element has no stable one: a spin of a half or of
      !! zero has none. Hydrogen's is the deuteron and nitrogen's 14N, not
      !! the spin-half isotopes the couplings are quoted for.
   real(dp), parameter :: QUADRUPOLE_MOMENTS(N_TABLE) = [ &
                          2.85783e-3_dp, 0.0_dp, -40.0e-3_dp, 52.88e-3_dp, &
                          40.59e-3_dp, 0.0_dp, 20.44e-3_dp, -25.58e-3_dp, &
                          0.0_dp, 101.55e-3_dp, 104.0e-3_dp, 199.4e-3_dp, &
                          146.6e-3_dp, 0.0_dp, 0.0_dp, -69.4e-3_dp, -81.12e-3_dp]
      !! Their nuclear electric quadrupole moments in barn, H through Cl:
      !! P. Pyykko, Mol. Phys. 116, 1328 (2018). The sign is the nucleus's.
   ! TODO(mqc): the twelve moments above were entered without the paper to
   ! hand. The signs are not in doubt; 7Li (-40.0 here, -40.1 in the 2008
   ! table) and 35Cl (-81.12 here, -81.65 in 2008) are the two to check. A
   ! coupling constant scales with its moment, so a wrong entry is a wrong
   ! constant for that element; the output prints the moment it used.
   real(dp), parameter :: HZ_PER_MHZ = 1.0e6_dp
      !! Hertz in a megahertz
   real(dp), parameter :: BARN_IN_SQUARE_ANGSTROM = 1.0e-8_dp
      !! One barn, 1e-28 m^2, in square ångström

contains

   pure subroutine nmr_isotope(atomic_number, label, g_factor)
      !! The observed isotope of an element and its g factor
      !!
      !! `label` is blank and `g_factor` zero for an element beyond the
      !! table, whose couplings are then reported reduced only.
      integer, intent(in) :: atomic_number
      character(len=*), intent(out) :: label
      real(dp), intent(out) :: g_factor

      label = ""
      g_factor = 0.0_dp
      if (atomic_number < 1 .or. atomic_number > N_TABLE) return
      label = trim(LABELS(atomic_number))
      g_factor = G_FACTORS(atomic_number)
   end subroutine nmr_isotope

   pure function reduced_to_hertz(reduced, g_a, g_b) result(j)
      !! `J` in Hz from a reduced coupling in atomic units and two g factors
      real(dp), intent(in) :: reduced, g_a, g_b
      real(dp) :: j

      j = HARTREE_TO_HZ*NUCLEAR_MAGNETON_AU**2*g_a*g_b*reduced
   end function reduced_to_hertz

   pure function reduced_to_si(reduced) result(k)
      !! The reduced coupling `K` in 10^19 T^2/J, which no isotope enters
      real(dp), intent(in) :: reduced
      real(dp) :: k

      k = HARTREE_TO_JOULE*NUCLEAR_MAGNETON_AU**2*reduced/NUCLEAR_MAGNETON_SI**2*SI_REPORT_SCALE
   end function reduced_to_si

   pure subroutine quadrupolar_isotope(atomic_number, label, moment)
      !! The quadrupolar isotope of an element and its moment in barn
      !!
      !! `label` is blank and `moment` zero for an element with no stable
      !! quadrupolar isotope, or beyond the table.
      integer, intent(in) :: atomic_number
      character(len=*), intent(out) :: label
      real(dp), intent(out) :: moment

      label = ""
      moment = 0.0_dp
      if (atomic_number < 1 .or. atomic_number > N_TABLE) return
      label = trim(QUADRUPOLAR_LABELS(atomic_number))
      moment = QUADRUPOLE_MOMENTS(atomic_number)
   end subroutine quadrupolar_isotope

   pure function quadrupole_coupling_mhz(gradient, moment) result(coupling)
      !! The quadrupole coupling constant `e Q V / h` in MHz
      !!
      !! From a principal value of the field gradient in atomic units and a
      !! moment in barn: 234.9647 MHz for one of each.
      real(dp), intent(in) :: gradient, moment
      real(dp) :: coupling

      coupling = HARTREE_TO_HZ/HZ_PER_MHZ*moment*BARN_IN_SQUARE_ANGSTROM &
                 /BOHR_TO_ANGSTROM**2*gradient
   end function quadrupole_coupling_mhz

end module mqc_nmr_isotopes
