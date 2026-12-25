target_sources(
  ${main_lib}
  PRIVATE mqc_czt_rhf.f90
          mqc_czt_atomic_guess.f90
          mqc_czt_cosx.f90
          mqc_czt_projection.f90
          mqc_czt_minao.f90
          mqc_czt_pcm.f90
          mqc_czt_restricted_open.f90
          mqc_czt_soscf.f90
          mqc_czt_spherical_atom.f90)
