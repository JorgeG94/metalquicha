target_sources(
  ${main_lib}
  PRIVATE mqc_czt_effective_density.f90
          mqc_czt_gradient.f90
          mqc_czt_hessian.f90
          mqc_czt_df_hessian.f90
          mqc_czt_cphf.F90
          mqc_czt_response.f90
          mqc_czt_response_product.f90
          mqc_czt_rpa_solver.f90
          mqc_czt_tddft.f90
          mqc_czt_tddft_properties.f90
          mqc_czt_soc_tda.f90
          mqc_czt_sf_tda.f90
          mqc_czt_raman.f90
          mqc_czt_nmr.f90
          mqc_czt_spin_coupling.f90)
