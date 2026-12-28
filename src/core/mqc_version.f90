!! Version information for metalquicha
module mqc_version
   use pic_logger, only: logger => global_logger
   use mqc_build_info, only: build_info_line
   implicit none
   private

   public :: MQC_VERSION_STR, print_version

   ! tools/lint/versions_agree.sh, a pre-commit hook, checks this against
   ! CMakeLists.txt, fpm.toml and the Sphinx conf; change all four together.
   character(len=*), parameter :: MQC_VERSION_STR = "0.4.0"
      !! The release this binary reports itself as

contains

   subroutine print_version()
      !! Version, and which optional backends this binary actually has
      !!
      !! The feature list lets something outside the program find out what this
      !! build can do without trying it and reading the failure;
      !! `run_validation.py` gates on it to skip rather than fail a deck whose
      !! backend was not configured in.
      !!
      !! Asked of the backends rather than of preprocessor symbols: each call
      !! resolves to a real module or to its stub at link time, so the answer
      !! describes the binary that exists.
      use mqc_czt_bridge, only: czt_backend_available, xc_backend_available, ecp_backend_available, &
                                f12_backend_available
      use mqc_method_factory, only: method_backend_built
      use mqc_method_types, only: METHOD_TYPE_GFN2
      use mqc_cuest_bridge, only: cuest_backend_available
      use mqc_terco_bridge, only: terco_backend_available
      use mqc_dlfind_bridge, only: dlfind_available
      use mqc_dispersion, only: dispersion_available
      use mqc_dispersion_d4, only: dispersion_d4_available

      call logger%info("metalquicha version "//MQC_VERSION_STR)
      ! tblite has no bridge of its own to ask, so the question goes to the
      ! factory, which is preprocessed and knows whether the xTB method type
      ! has a branch to reach.
      call logger%info("features: libcint="//available(czt_backend_available())// &
                       " libxc="//available(xc_backend_available())// &
                       " tblite="//available(method_backend_built(METHOD_TYPE_GFN2))// &
                       " cuest="//available(cuest_backend_available())// &
                       " terco="//available(terco_backend_available())// &
                       " dlfind="//available(dlfind_available())// &
                       " ecp="//available(ecp_backend_available())// &
                       " f12="//available(f12_backend_available())// &
                       " dftd3="//available(dispersion_available())// &
                       " dftd4="//available(dispersion_d4_available()))
      ! How it was built, on the line after what it can do. A timing is only
      ! reproducible alongside this: the BLAS choice alone moves a density
      ! functional run by a factor of five and cannot be seen from the outside.
      call logger%info(build_info_line())
   end subroutine print_version

   pure function available(is_available) result(text)
      !! "yes" or "no", in the shape a script can split on
      logical, intent(in) :: is_available
      character(len=:), allocatable :: text

      if (is_available) then
         text = "yes"
      else
         text = "no"
      end if
   end function available

end module mqc_version
