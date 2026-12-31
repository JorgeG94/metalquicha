target_sources(
  ${main_lib}
  PRIVATE mqc_czt_ao.f90
          mqc_czt_ao_data.f90
          mqc_czt_angular_form.f90
          mqc_czt_integrals.F90
          mqc_czt_f12_integrals.F90
          mqc_czt_ecp.F90
          mqc_czt_screening.f90
          mqc_czt_direct.f90
          mqc_czt_hess_ints.f90
          mqc_czt_multipole.f90
          mqc_czt_esp.f90
          mqc_czt_esp_batch.f90
          mqc_czt_gemm_threads.f90
          mqc_czt_giao.f90
          mqc_czt_x2c.f90
          mqc_czt_spin_orbit.f90)
