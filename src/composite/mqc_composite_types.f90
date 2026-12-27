!! The recipe of a composite energy, and the formulas that put it together
module mqc_composite_types
   !! What `keywords.composite` holds, and the arithmetic on energies that
   !! turns single points in finite basis sets into one composite energy.
   !! Nothing here runs a calculation.
   use pic_types, only: dp
   use mqc_basis_utils, only: normalize_basis_name
   use mqc_error, only: error_t, ERROR_VALIDATION
   implicit none
   private

   public :: composite_settings_t
   public :: composite_energies_t
   public :: cardinal_number
   public :: fitting_set
   public :: extrapolate_hartree_fock
   public :: extrapolate_correlation

   integer, parameter, public :: BASIS_NAME_LEN = 32
      !! As long as the basis names of `method_config_t`, which these become

   type :: composite_settings_t
      !! `keywords.composite`
      logical :: optimize = .true.
         !! Optimize the geometry at the level of `model` first
      logical :: frequencies = .true.
         !! Take zero-point and thermal corrections from a Hessian at the level
         !! of `model`
      real(dp) :: frequency_scale = 1.0_dp
         !! Multiplies every harmonic frequency before the zero-point and
         !! thermal corrections are taken
      integer :: symmetry_number = 1
         !! Rotational symmetry number, for the entropy
      logical :: core_valence = .true.
         !! Add the RI-MP2 energy of correlating the core
      character(len=BASIS_NAME_LEN) :: cbs_basis(2) = [character(len=BASIS_NAME_LEN) :: &
                                                       "aug-cc-pvtz", "aug-cc-pvqz"]
         !! The pair extrapolated to the basis set limit, smaller first
      character(len=BASIS_NAME_LEN) :: cc_basis = "cc-pvtz"
         !! Where RI-CCSD(T) is compared with RI-MP2
      character(len=BASIS_NAME_LEN) :: core_valence_basis = "aug-cc-pwcvtz"
   contains
      procedure :: validate => composite_settings_validate
   end type composite_settings_t

   type :: composite_energies_t
      !! The terms of a composite energy, Hartree
      real(dp) :: hf(2) = 0.0_dp          !! Hartree-Fock in each `cbs_basis`
      real(dp) :: mp2(2) = 0.0_dp         !! RI-MP2 correlation in each `cbs_basis`
      real(dp) :: hf_cbs = 0.0_dp
      real(dp) :: mp2_cbs = 0.0_dp
      real(dp) :: ccsd_t_small = 0.0_dp   !! RI-CCSD(T) correlation in `cc_basis`
      real(dp) :: mp2_small = 0.0_dp      !! RI-MP2 correlation in `cc_basis`
      logical :: has_core_valence = .false.
      real(dp) :: mp2_all = 0.0_dp        !! RI-MP2, every electron, in `core_valence_basis`
      real(dp) :: mp2_valence = 0.0_dp    !! The same with the core frozen
   contains
      procedure :: extrapolate => composite_energies_extrapolate
      procedure :: delta_cc => composite_delta_cc
      procedure :: delta_core => composite_delta_core
      procedure :: total => composite_total
   end type composite_energies_t

contains

   pure function cardinal_number(basis_name) result(x)
      !! The cardinal number of a correlation consistent set, 2 for cc-pVDZ
      !!
      !! Zero for a name that is not `cc-pVXZ` or `aug-cc-pVXZ`.
      character(len=*), intent(in) :: basis_name
      integer :: x

      character(len=:), allocatable :: name

      x = 0
      name = normalize_basis_name(basis_name)
      if (index(name, "aug-") == 1) name = name(5:)
      if (len(name) /= len("cc-pvxz")) return
      if (name(1:5) /= "cc-pv" .or. name(7:7) /= "z") return
      select case (name(6:6))
      case ("d")
         x = 2
      case ("t")
         x = 3
      case ("q")
         x = 4
      case ("5")
         x = 5
      case ("6")
         x = 6
      case default
         x = 0
      end select
   end function cardinal_number

   pure function fitting_set(basis_name) result(name)
      !! The correlation fitting set made for an orbital basis
      character(len=*), intent(in) :: basis_name
      character(len=:), allocatable :: name

      name = normalize_basis_name(basis_name)//"-rifit"
   end function fitting_set

   pure function extrapolate_hartree_fock(x, e_x, y, e_y) result(limit)
      !! Hartree-Fock limit from two basis sets
      !!
      !! `E(L) = E_limit + A (L + 1) exp(-9 sqrt(L))`, Karton and Martin,
      !! Theor. Chem. Acc. 115, 330 (2006), arXiv:physics/0509216.
      integer, intent(in) :: x, y          !! Cardinal numbers, x < y
      real(dp), intent(in) :: e_x, e_y     !! Energies, Hartree
      real(dp) :: limit

      real(dp) :: ratio

      ratio = real(y + 1, dp)/real(x + 1, dp)*exp(-9.0_dp*(sqrt(real(y, dp)) - sqrt(real(x, dp))))
      limit = (e_y - ratio*e_x)/(1.0_dp - ratio)
   end function extrapolate_hartree_fock

   pure function extrapolate_correlation(x, e_x, y, e_y) result(limit)
      !! Correlation energy limit from two basis sets
      !!
      !! `E(L) = E_limit + A L^-3`, Halkier et al., Chem. Phys. Lett. 286, 243
      !! (1998).
      integer, intent(in) :: x, y          !! Cardinal numbers, x < y
      real(dp), intent(in) :: e_x, e_y     !! Correlation energies, Hartree
      real(dp) :: limit

      real(dp) :: x3, y3

      x3 = real(x, dp)**3
      y3 = real(y, dp)**3
      limit = (y3*e_y - x3*e_x)/(y3 - x3)
   end function extrapolate_correlation

   subroutine composite_settings_validate(this, error)
      !! Refuse a recipe the formulas do not describe
      class(composite_settings_t), intent(in) :: this
      type(error_t), intent(inout) :: error

      integer :: x, y
      logical :: augmented(2)

      x = cardinal_number(this%cbs_basis(1))
      y = cardinal_number(this%cbs_basis(2))
      augmented = [index(normalize_basis_name(this%cbs_basis(1)), "aug-") == 1, &
                   index(normalize_basis_name(this%cbs_basis(2)), "aug-") == 1]
      if (x == 0 .or. y /= x + 1 .or. (augmented(1) .neqv. augmented(2))) then
         call error%set(ERROR_VALIDATION, "keywords.composite.cbs_basis must be two "// &
                        "consecutive members of one family, cc-pVXZ or aug-cc-pVXZ, "// &
                        "smaller first, as in ['aug-cc-pvtz', 'aug-cc-pvqz']; this deck "// &
                        "has '"//trim(this%cbs_basis(1))//"' and '"// &
                        trim(this%cbs_basis(2))//"'")
      else if (len_trim(this%cc_basis) == 0) then
         call error%set(ERROR_VALIDATION, "keywords.composite.cc_basis is empty")
      else if (this%core_valence .and. len_trim(this%core_valence_basis) == 0) then
         call error%set(ERROR_VALIDATION, "keywords.composite.core_valence_basis is empty")
      else if (.not. this%frequency_scale > 0.0_dp) then
         call error%set(ERROR_VALIDATION, "keywords.composite.frequency_scale must be positive")
      else if (this%symmetry_number < 1) then
         call error%set(ERROR_VALIDATION, "keywords.composite.symmetry_number must be at least 1")
      end if
   end subroutine composite_settings_validate

   pure subroutine composite_energies_extrapolate(this, x, y)
      !! Fill `hf_cbs` and `mp2_cbs` from the two finite sets
      class(composite_energies_t), intent(inout) :: this
      integer, intent(in) :: x, y   !! Cardinal numbers, x < y

      this%hf_cbs = extrapolate_hartree_fock(x, this%hf(1), y, this%hf(2))
      this%mp2_cbs = extrapolate_correlation(x, this%mp2(1), y, this%mp2(2))
   end subroutine composite_energies_extrapolate

   pure function composite_delta_cc(this) result(delta)
      !! What RI-CCSD(T) adds to RI-MP2, in the small basis
      class(composite_energies_t), intent(in) :: this
      real(dp) :: delta

      delta = this%ccsd_t_small - this%mp2_small
   end function composite_delta_cc

   pure function composite_delta_core(this) result(delta)
      !! What correlating the core adds; zero when it was not computed
      class(composite_energies_t), intent(in) :: this
      real(dp) :: delta

      delta = 0.0_dp
      if (this%has_core_valence) delta = this%mp2_all - this%mp2_valence
   end function composite_delta_core

   pure function composite_total(this) result(total)
      !! The composite electronic energy, nuclear repulsion included
      class(composite_energies_t), intent(in) :: this
      real(dp) :: total

      total = this%hf_cbs + this%mp2_cbs + this%delta_cc() + this%delta_core()
   end function composite_total

end module mqc_composite_types
