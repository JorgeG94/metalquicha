target_sources(
  ${main_lib}
  PRIVATE mqc_czt_charges.f90
          mqc_czt_bond_orders.f90
          mqc_czt_natural_orbitals.f90
          mqc_czt_iao.f90
          mqc_czt_dma.f90
          mqc_czt_localize.f90
          mqc_czt_quao.f90
          mqc_czt_quao_report.f90
          mqc_czt_cube.f90
          mqc_czt_bonding.f90
          mqc_czt_ieda.f90
          mqc_czt_free_atom.f90
          mqc_czt_ieda_formation.f90
          mqc_czt_fukui.f90
          mqc_czt_hirshfeld.f90
          mqc_czt_mbis.f90)
