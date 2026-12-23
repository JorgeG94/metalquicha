!! The settings of a local correlation treatment
module mqc_local_correlation
   !! What `keywords.correlation.local` says, carried whole from the deck to
   !! the method that uses it.
   !!
   !! Every threshold is zero at the exact limit, where nothing is left out
   !! and the energy is that of canonical MP2 with the same fitting basis.
   use pic_types, only: dp
   use mqc_error, only: error_t, ERROR_VALIDATION
   implicit none
   private

   public :: local_correlation_t
   public :: ACCURACY_NAMES
   public :: LOCALIZATION_NAMES

   integer, parameter :: NAME_LENGTH = 8

   character(len=NAME_LENGTH), parameter :: ACCURACY_NAMES(4) = &
                                            [character(len=NAME_LENGTH) :: "loose", "normal", "tight", "exact"]
      !! What `accuracy` may be
   character(len=NAME_LENGTH), parameter :: LOCALIZATION_NAMES(2) = &
                                            [character(len=NAME_LENGTH) :: "boys", "ibo"]
      !! What `localization` may be

   type :: local_correlation_t
      !! One local treatment; the thresholds default to `normal`
      logical :: enabled = .false.
      character(len=NAME_LENGTH) :: accuracy = "normal"
         !! The set the thresholds started from. For the report only: the
         !! thresholds below are what is used.
      character(len=NAME_LENGTH) :: localization = "boys"
      real(dp) :: pno_threshold = 1.0e-8_dp
         !! Occupation at or below which a pair natural orbital is dropped
      real(dp) :: domain_threshold = 1.0e-2_dp
         !! Differential overlap above which an orbital's domain takes in a
         !! projected atomic orbital, and with it the atom's others
      real(dp) :: fitting_threshold = 1.0e-3_dp
         !! Mulliken population, electrons per spin, above which an orbital's
         !! fitting domain takes in an atom
      real(dp) :: pair_threshold = 1.0e-6_dp
         !! Dipole-dipole energy, hartree, below which a pair may be dropped
      real(dp) :: pair_overlap_threshold = 1.0e-5_dp
         !! Differential overlap of its orbitals below which a pair may be
         !! dropped. Both have to be small.
      real(dp) :: fock_threshold = 1.0e-5_dp
         !! Occupied Fock elements at or below this couple no pairs, hartree
      real(dp) :: integral_threshold = 1.0e-10_dp
         !! Bound below which a half-transformed three-centre block is skipped
      real(dp) :: convergence = 1.0e-7_dp
         !! Largest residual element at convergence, hartree
      integer :: max_iter = 50
   contains
      procedure :: set_accuracy => local_set_accuracy
      procedure :: validate => local_validate
   end type local_correlation_t

contains

   subroutine local_set_accuracy(this, name, error)
      !! Set every threshold to a named set
      class(local_correlation_t), intent(inout) :: this
      character(len=*), intent(in) :: name   !! One of `ACCURACY_NAMES`, lower case
      type(error_t), intent(inout) :: error

      type(local_correlation_t) :: normal

      this%pno_threshold = normal%pno_threshold
      this%domain_threshold = normal%domain_threshold
      this%fitting_threshold = normal%fitting_threshold
      this%pair_threshold = normal%pair_threshold
      this%pair_overlap_threshold = normal%pair_overlap_threshold
      this%fock_threshold = normal%fock_threshold
      this%integral_threshold = normal%integral_threshold
      this%convergence = normal%convergence

      select case (trim(name))
      case ("loose")
         this%pno_threshold = 1.0e-7_dp
         this%domain_threshold = 2.0e-2_dp
      case ("normal")
         continue
      case ("tight")
         this%pno_threshold = 1.0e-9_dp
         this%domain_threshold = 5.0e-3_dp
         this%pair_threshold = 1.0e-7_dp
      case ("exact")
         this%pno_threshold = 0.0_dp
         this%domain_threshold = 0.0_dp
         this%fitting_threshold = 0.0_dp
         this%pair_threshold = 0.0_dp
         this%pair_overlap_threshold = 0.0_dp
         this%fock_threshold = 0.0_dp
         this%integral_threshold = 0.0_dp
      case default
         call error%set(ERROR_VALIDATION, "keywords.correlation.local.accuracy must be "// &
                        "loose, normal, tight or exact, not '"//trim(name)//"'")
         return
      end select
      this%accuracy = trim(name)
   end subroutine local_set_accuracy

   subroutine local_validate(this, error)
      !! Refuse a value that has no meaning, naming the key
      class(local_correlation_t), intent(in) :: this
      type(error_t), intent(inout) :: error

      if (.not. any(LOCALIZATION_NAMES == this%localization)) then
         call error%set(ERROR_VALIDATION, "keywords.correlation.local.localization must be "// &
                        "boys or ibo, not '"//trim(this%localization)//"'")
         return
      end if
      call not_negative(this%pno_threshold, "pno_threshold")
      call not_negative(this%domain_threshold, "domain_threshold")
      call not_negative(this%fitting_threshold, "fitting_threshold")
      call not_negative(this%pair_threshold, "pair_threshold")
      call not_negative(this%pair_overlap_threshold, "pair_overlap_threshold")
      call not_negative(this%fock_threshold, "fock_threshold")
      call not_negative(this%integral_threshold, "integral_threshold")
      if (error%has_error()) return
      if (.not. this%convergence > 0.0_dp) then
         call error%set(ERROR_VALIDATION, &
                        "keywords.correlation.local.convergence must be positive")
      else if (this%max_iter < 1) then
         call error%set(ERROR_VALIDATION, &
                        "keywords.correlation.local.max_iter must be at least one")
      end if

   contains

      subroutine not_negative(value, key)
         !! Record the first threshold that is below zero
         real(dp), intent(in) :: value
         character(len=*), intent(in) :: key

         if (error%has_error()) return
         ! Written so that a NaN, which is how a JSON null arrives, fails too.
         if (.not. value >= 0.0_dp) then
            call error%set(ERROR_VALIDATION, "keywords.correlation.local."//key// &
                           " must be a number, zero or above; zero is the exact limit")
         end if
      end subroutine not_negative

   end subroutine local_validate

end module mqc_local_correlation
