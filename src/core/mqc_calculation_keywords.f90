!! Calculation keyword types for structured configuration
module mqc_calculation_keywords
   !! Provides structured keyword types for calculation-specific settings
   !! These types are embedded in driver_config_t to organize keywords by category
   use pic_types, only: dp
   use pic_ascii, only: to_lower
   use mqc_calculation_defaults, only: DEFAULT_DISPLACEMENT, DEFAULT_TEMPERATURE, &
                                       DEFAULT_PRESSURE, DEFAULT_SCF_MAXITER, &
                                       DEFAULT_SCF_CONV, DEFAULT_USE_DIIS, &
                                       DEFAULT_AIMD_DT, DEFAULT_AIMD_NSTEPS, &
                                       DEFAULT_AIMD_TEMPERATURE, DEFAULT_AIMD_OUTPUT_FREQ, &
                                       DEFAULT_AIMD_RESTART_FREQ, DEFAULT_AIMD_SEED, &
                                       DEFAULT_AIMD_RELAXATION_TIME, &
                                       DEFAULT_AIMD_CHAIN_LENGTH, DEFAULT_AIMD_PRESSURE, &
                                       DEFAULT_AIMD_BAROSTAT_TIME, &
                                       DEFAULT_AIMD_COMPRESSIBILITY, DEFAULT_AIMD_CONFINEMENT
   implicit none
   private

   public :: hessian_keywords_t, aimd_keywords_t, scf_keywords_t
   public :: MD_THERMOSTAT_UNKNOWN, MD_THERMOSTAT_NONE
   public :: MD_THERMOSTAT_LANGEVIN, MD_THERMOSTAT_BUSSI
   public :: MD_THERMOSTAT_NOSE_HOOVER, MD_THERMOSTAT_ANDERSEN, MD_THERMOSTAT_BERENDSEN
   public :: MD_THERMOSTAT_NAMES
   public :: md_thermostat_from_string, md_thermostat_to_string
   public :: MD_BAROSTAT_UNKNOWN, MD_BAROSTAT_NONE
   public :: MD_BAROSTAT_CRESCALE, MD_BAROSTAT_MTTK, MD_BAROSTAT_BERENDSEN
   public :: MD_BAROSTAT_NAMES
   public :: md_barostat_from_string, md_barostat_to_string

   integer, parameter :: MD_THERMOSTAT_UNKNOWN = -1
   integer, parameter :: MD_THERMOSTAT_NONE = 0      !! Constant energy
   integer, parameter :: MD_THERMOSTAT_LANGEVIN = 1  !! Friction and noise on every atom
   integer, parameter :: MD_THERMOSTAT_BUSSI = 2     !! Stochastic velocity rescaling
   integer, parameter :: MD_THERMOSTAT_NOSE_HOOVER = 3  !! Deterministic, a chain of them
   integer, parameter :: MD_THERMOSTAT_ANDERSEN = 4  !! Atoms redrawn one at a time
   integer, parameter :: MD_THERMOSTAT_BERENDSEN = 5  !! Weak coupling; samples no ensemble
   character(len=*), parameter :: MD_THERMOSTAT_NAMES = &
                                  "none, langevin, bussi, nose-hoover, andersen or berendsen"

   integer, parameter :: MD_BAROSTAT_UNKNOWN = -1
   integer, parameter :: MD_BAROSTAT_NONE = 0       !! Constant volume
   integer, parameter :: MD_BAROSTAT_CRESCALE = 1   !! Stochastic cell rescaling
   integer, parameter :: MD_BAROSTAT_MTTK = 2       !! Martyna-Tobias-Klein piston
   integer, parameter :: MD_BAROSTAT_BERENDSEN = 3  !! Weak coupling; samples no ensemble
   character(len=*), parameter :: MD_BAROSTAT_NAMES = "none, crescale, mttk or berendsen"

   type :: hessian_keywords_t
      !! Hessian calculation keywords
      real(dp) :: displacement = DEFAULT_DISPLACEMENT  !! Finite difference displacement (Bohr)
      real(dp) :: temperature = DEFAULT_TEMPERATURE    !! Temperature for thermochemistry (K)
      real(dp) :: pressure = DEFAULT_PRESSURE          !! Pressure for thermochemistry (atm)
   end type hessian_keywords_t

   type :: aimd_keywords_t
      !! Ab initio molecular dynamics keywords
      real(dp) :: dt = DEFAULT_AIMD_DT                       !! Timestep (femtoseconds)
      integer :: nsteps = DEFAULT_AIMD_NSTEPS                !! Step the trajectory ends at
      real(dp) :: initial_temperature = DEFAULT_AIMD_TEMPERATURE  !! Initial temperature for velocity init (K)
      integer :: output_frequency = DEFAULT_AIMD_OUTPUT_FREQ  !! Write output every N steps
      integer :: thermostat = MD_THERMOSTAT_NONE             !! One of `MD_THERMOSTAT_*`
      real(dp) :: thermostat_temperature = DEFAULT_AIMD_TEMPERATURE  !! What the thermostat holds (K)
      real(dp) :: relaxation_time = DEFAULT_AIMD_RELAXATION_TIME  !! The thermostat's (femtoseconds)
      integer :: seed = DEFAULT_AIMD_SEED                    !! Names the random stream
      character(len=:), allocatable :: restart
         !! Restart file to continue from. Unallocated starts a new trajectory.
      integer :: restart_frequency = DEFAULT_AIMD_RESTART_FREQ  !! Write a restart every N steps
      logical :: freeze_terms = .true.
         !! Keep the starting geometry's MBE term list for the whole run
      integer :: refresh_terms = 0
         !! Choose the list again every so many steps. Zero: never.
      real(dp) :: final_temperature = DEFAULT_AIMD_TEMPERATURE
         !! The thermostat's at step `nsteps`, reached linearly (K)
      integer :: chain_length = DEFAULT_AIMD_CHAIN_LENGTH    !! Nose-Hoover thermostats
      integer :: barostat = MD_BAROSTAT_NONE                 !! One of `MD_BAROSTAT_*`
      real(dp) :: pressure = DEFAULT_AIMD_PRESSURE           !! What the barostat holds (bar)
      real(dp) :: barostat_time = DEFAULT_AIMD_BAROSTAT_TIME  !! Its relaxation time (femtoseconds)
      real(dp) :: compressibility = DEFAULT_AIMD_COMPRESSIBILITY  !! Isothermal (1/bar)
      real(dp) :: confinement_radius = 0.0_dp                !! Angstrom. Zero: no wall
      real(dp) :: confinement_force_constant = DEFAULT_AIMD_CONFINEMENT  !! kcal/mol/Angstrom^2
   end type aimd_keywords_t

   type :: scf_keywords_t
      !! SCF calculation keywords (placeholder for future use)
      logical :: use_diis = DEFAULT_USE_DIIS                   !! Use DIIS acceleration
      integer :: max_iterations = DEFAULT_SCF_MAXITER          !! Maximum SCF iterations
      real(dp) :: convergence_threshold = DEFAULT_SCF_CONV     !! Convergence threshold for SCF
   end type scf_keywords_t

contains

   pure function md_thermostat_from_string(text) result(thermostat)
      !! `MD_THERMOSTAT_UNKNOWN` for a name this program does not have
      character(len=*), intent(in) :: text   !! Any case
      integer :: thermostat

      select case (to_lower(trim(adjustl(text))))
      case ("none", "nve")
         thermostat = MD_THERMOSTAT_NONE
      case ("langevin", "baoab")
         thermostat = MD_THERMOSTAT_LANGEVIN
      case ("bussi", "csvr", "svr")
         thermostat = MD_THERMOSTAT_BUSSI
      case ("nose-hoover", "nhc")
         thermostat = MD_THERMOSTAT_NOSE_HOOVER
      case ("andersen")
         thermostat = MD_THERMOSTAT_ANDERSEN
      case ("berendsen")
         thermostat = MD_THERMOSTAT_BERENDSEN
      case default
         thermostat = MD_THERMOSTAT_UNKNOWN
      end select
   end function md_thermostat_from_string

   pure function md_thermostat_to_string(thermostat) result(text)
      integer, intent(in) :: thermostat
      character(len=:), allocatable :: text

      select case (thermostat)
      case (MD_THERMOSTAT_NONE)
         text = "none"
      case (MD_THERMOSTAT_LANGEVIN)
         text = "langevin"
      case (MD_THERMOSTAT_BUSSI)
         text = "bussi"
      case (MD_THERMOSTAT_NOSE_HOOVER)
         text = "nose-hoover"
      case (MD_THERMOSTAT_ANDERSEN)
         text = "andersen"
      case (MD_THERMOSTAT_BERENDSEN)
         text = "berendsen"
      case default
         text = "unknown"
      end select
   end function md_thermostat_to_string

   pure function md_barostat_from_string(text) result(barostat)
      !! `MD_BAROSTAT_UNKNOWN` for a name this program does not have
      character(len=*), intent(in) :: text   !! Any case
      integer :: barostat

      select case (to_lower(trim(adjustl(text))))
      case ("none")
         barostat = MD_BAROSTAT_NONE
      case ("crescale", "c-rescale", "bernetti-bussi")
         barostat = MD_BAROSTAT_CRESCALE
      case ("mttk")
         barostat = MD_BAROSTAT_MTTK
      case ("berendsen")
         barostat = MD_BAROSTAT_BERENDSEN
      case default
         barostat = MD_BAROSTAT_UNKNOWN
      end select
   end function md_barostat_from_string

   pure function md_barostat_to_string(barostat) result(text)
      integer, intent(in) :: barostat
      character(len=:), allocatable :: text

      select case (barostat)
      case (MD_BAROSTAT_NONE)
         text = "none"
      case (MD_BAROSTAT_CRESCALE)
         text = "crescale"
      case (MD_BAROSTAT_MTTK)
         text = "mttk"
      case (MD_BAROSTAT_BERENDSEN)
         text = "berendsen"
      case default
         text = "unknown"
      end select
   end function md_barostat_to_string

end module mqc_calculation_keywords
