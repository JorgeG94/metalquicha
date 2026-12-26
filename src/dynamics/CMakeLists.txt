target_sources(
  ${main_lib}
  PRIVATE mqc_md_random.f90
          mqc_md_rigid.f90
          mqc_md_integrator.f90
          mqc_md_confinement.f90
          mqc_md_restart.f90
          mqc_md_output.f90
          mqc_molecular_dynamics.f90)
