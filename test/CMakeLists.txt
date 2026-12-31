# Unit testing

find_package(Threads REQUIRED)

# Link a test the fast way, which is the only thing separating a suite that
# builds in half a minute from one that takes an hour and a half.
#
# libfint compiles with `-flto=auto -ffat-lto-objects` and exports `-flto=auto`
# as a PUBLIC link option, so every consumer inherits it. That is right for
# `mqc`, where it is worth about 18 per cent on the integrals, and wrong for a
# test executable, which is built to be correct rather than fast: link-time
# optimisation over a 32 MB archive costs about 47 seconds *per binary*, and
# there are over a hundred of them.
#
# `-fno-lto` rather than trying to strip the inherited flag, for two reasons. A
# PUBLIC option cannot be removed by a consumer, and removing it from the
# command line would not work anyway -- the GNU plugin still finds the IR in the
# objects and optimises regardless, which measures 22 s rather than 47.
# `-fno-lto` instead tells the driver to use the machine code that
# `-ffat-lto-objects` already put in the archive beside the IR, so nothing is
# recompiled and the link is a plain one: 0.24 s, measured on the same target.
#
# The cost is that a test runs against un-inlined integrals. That is a property
# of how long the tests take, not of what they check.
function(mqc_test_link_fast target)
  include(CheckFortranCompilerFlag)
  CHECK_Fortran_COMPILER_FLAG("-fno-lto" MQC_HAVE_FNO_LTO)
  if(MQC_HAVE_FNO_LTO)
    target_link_options(${target} PRIVATE -fno-lto)
  endif()
endfunction()

# Macro to add a test executable for .f90 files
macro(ADDTEST name)
  add_executable(test_${name} test_${name}.f90)
  set_target_properties(
    test_${name} PROPERTIES Fortran_MODULE_DIRECTORY
                            "${CMAKE_BINARY_DIR}/tests/modules/${name}")
  target_include_directories(test_${name} PRIVATE "${CMAKE_BINARY_DIR}/modules")
  target_link_libraries(test_${name} PRIVATE "${main_lib}"
                                             "test-drive::test-drive")
  mqc_test_link_fast(test_${name})
  add_test(
    NAME ${project_name}/${name}
    COMMAND $<TARGET_FILE:test_${name}>
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
endmacro(ADDTEST)

# A test that is correct but slow, excluded from a routine run by `ctest -LE
# LONG` and included when the whole suite is wanted.
#
# Four tests are 80 per cent of this suite's wall time -- 1532 s of 1909 s
# measured, against 376 s for the other 124 together -- and every one of them
# earns it by converging a sequence of SCFs to difference something. They are
# not slow by accident and trimming them would cost the checks their reach, so
# the label separates *when* they run from *whether* they do.
#
# `LONG` rather than a name for what makes them slow: a reader running `ctest`
# needs to know the cost, and the cause is in each test's own header.
macro(ADDLONGTEST name)
  addtest(${name})
  set_tests_properties(${project_name}/${name} PROPERTIES LABELS "LONG")
endmacro(ADDLONGTEST)

# Macro to add a test executable for preprocessed .F90 files
macro(ADDTESTPP name)
  add_executable(test_${name} test_${name}.F90)
  set_target_properties(
    test_${name} PROPERTIES Fortran_MODULE_DIRECTORY
                            "${CMAKE_BINARY_DIR}/tests/modules/${name}")
  target_include_directories(test_${name} PRIVATE "${CMAKE_BINARY_DIR}/modules")
  target_link_libraries(test_${name} PRIVATE "${main_lib}"
                                             "test-drive::test-drive")
  mqc_test_link_fast(test_${name})
  add_test(
    NAME ${project_name}/${name}
    COMMAND $<TARGET_FILE:test_${name}>
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
endmacro(ADDTESTPP)

# Add individual test executables
message(STATUS "Adding individual test executables for ${project_name}...")

# Non-MPI tests
addtest(mqc_tensor_contract)
addtest(mqc_xyz_reader)
addtest(mqc_xyz_reader_detailed)
addtest(mqc_config_roundtrip)
addtest(mqc_rigid_gradient)
addtest(mqc_json_config)
addtest(mqc_json_reader)
addtest(mqc_terco_backend)
addtest(mqc_json_schema)
addtest(mqc_ecp_reader)
addtest(mqc_fraglist)
addtest(mqc_bond_perception)
addtest(mqc_fingerprint)
addtest(mqc_settled_vectors)

# The output document itself: every consumer of this program reads that file,
# and nothing checked its shape. Reached only by whole calculations before,
# which assert on energies rather than on which keys exist and what units they
# are in.
addtest(mqc_json_writer)

# What every backend is handed. `reset` restates the defaults the type already
# declares, so the two are a pair that can drift; the solvation summary is the
# only place a run says which continuum it used.
addtest(mqc_method_config)

# What each expansion context refuses to run without. A refusal is not a number,
# so no validation deck can express one: the case guarded against is a caller
# assembling a context and missing a field, not a deck missing a geometry.
addtest(mqc_mbe_contexts)
addtest(mqc_checkpoint)

# Parses basis_sets/*.json, which mqc_extract_basis_sets() unpacks from the BSE
# bundle. Only the CMake build does that, so the test compiles to a skip stub
# elsewhere (notably under fpm, where the files are absent and gitignored).
addtestpp(mqc_json_basis_reader)
target_compile_definitions(test_mqc_json_basis_reader
                           PRIVATE MQC_HAVE_BASIS_SETS)

# Which angular form the reader takes each basis to be in. Reads the same
# extracted files, so it is gated the same way.
addtestpp(mqc_basis_cartesian)
target_compile_definitions(test_mqc_basis_cartesian PRIVATE MQC_HAVE_BASIS_SETS)

# That the angular form reaches the integrals, counted in basis functions. Needs
# cenzontle, since czt_molecule_t is the thing it inspects.
if(MQC_ENABLE_CZT)
  # The overlap between two different bases on the same atoms, which is the one
  # new integral the quasi-atomic construction needs. Gated because
  # czt_molecule_t is what it builds.
  addtest(mqc_mixed_overlap)
  target_link_libraries(test_mqc_mixed_overlap PRIVATE ${MQC_INTEGRALS_LIBS})

  # The valence-virtual space: that the projection separates cleanly, and that
  # the count does not move with the orbital basis.
  addtest(mqc_quao_vvo)
  target_link_libraries(test_mqc_quao_vvo PRIVATE ${MQC_INTEGRALS_LIBS})

  # The quasi-atomic orbitals themselves, and the density in their basis.
  addtest(mqc_quao)
  target_link_libraries(test_mqc_quao PRIVATE ${MQC_INTEGRALS_LIBS})
  # What confining those orbitals to occupation-restricted subspaces costs the
  # atoms: the counts a partition is refused on.
  addtest(mqc_confinement)
  target_link_libraries(test_mqc_confinement PRIVATE ${MQC_INTEGRALS_LIBS})
  # The quasi-atomic correlating orbitals: the part of a correlated density
  # outside the minimal-basis span, assigned to atoms.
  addtest(mqc_correlating)
  target_link_libraries(test_mqc_correlating PRIVATE ${MQC_INTEGRALS_LIBS})
  # Every atom of every generated minimal basis, built as the analysis builds
  # it: orthonormal shells, correlating shells orthogonal to minimal ones.
  addtest(mqc_aambs_sets)
  target_link_libraries(test_mqc_aambs_sets PRIVATE ${MQC_INTEGRALS_LIBS})
  # The grid, the cube writer, and the quasi-atomic orbitals written through it.
  addtest(mqc_czt_cube)
  target_link_libraries(test_mqc_czt_cube PRIVATE ${MQC_INTEGRALS_LIBS})
  # The Molden writer, read back and evaluated from the format's definitions.
  addtest(mqc_czt_molden)
  target_link_libraries(test_mqc_czt_molden PRIVATE ${MQC_INTEGRALS_LIBS})
  # Second derivatives, the response solve and the assembled Hessian.
  addtest(mqc_hess_ints)
  target_link_libraries(test_mqc_hess_ints PRIVATE ${MQC_INTEGRALS_LIBS})
  # The second derivatives of the three- and two-centre fitting integrals,
  # contracted against a density, checked against differences of the first
  # derivatives the RI-MP2 gradient runs on.
  addtest(mqc_hess_ints_df)
  target_link_libraries(test_mqc_hess_ints_df PRIVATE ${MQC_INTEGRALS_LIBS})
  # The RI-MP2 correlation Hessian: against differences of the RI-MP2 gradient
  # and against the numpy prototype's numbers, frozen core and d shells
  # included.
  addtest(mqc_ri_mp2_hessian)
  target_link_libraries(test_mqc_ri_mp2_hessian PRIVATE ${MQC_INTEGRALS_LIBS})
  # A density-fitted Hartree-Fock reference's Hessian, against differences of
  # the fitted gradient.
  addtest(mqc_czt_df_hessian)
  target_link_libraries(test_mqc_czt_df_hessian PRIVATE ${MQC_INTEGRALS_LIBS})
  # The same for a double hybrid's perturbative term; skips itself without
  # libxc.
  addtest(mqc_ri_mp2_hessian_dh)
  target_link_libraries(test_mqc_ri_mp2_hessian_dh
                        PRIVATE ${MQC_INTEGRALS_LIBS})
  # The fitted correlation Hessian as a deck reaches it: a declined metric
  # taking the semi-numerical Hessian with the reason logged, and a double
  # hybrid's fitted Hessian and dipole derivatives against the conventional
  # ones. Runs from this directory, which is where its fixture is.
  addtest(mqc_czt_ri_hessian_bridge)
  target_link_libraries(test_mqc_czt_ri_hessian_bridge
                        PRIVATE ${MQC_INTEGRALS_LIBS})
  # The exchange-correlation Hessian, against differences of its own gradient.
  # The test skips itself when the build has no libxc, so it is registered
  # beside its neighbours rather than behind another condition.
  addlongtest(mqc_xc_hessian)
  target_link_libraries(test_mqc_xc_hessian PRIVATE ${MQC_INTEGRALS_LIBS})
  # The kernel cache against the per-block evaluation it replaces: exactly, at
  # one thread, on a GGA, a meta-GGA and a hybrid. Skips itself without libxc.
  addtest(mqc_xc_kernel_cache)
  target_link_libraries(test_mqc_xc_kernel_cache PRIVATE ${MQC_INTEGRALS_LIBS})
  # Small-density grid pruning: consistency of every per-point array, the
  # electron bookkeeping, and an SCF that starts on a pruned grid.
  addtest(mqc_xc_prune)
  target_link_libraries(test_mqc_xc_prune PRIVATE ${MQC_INTEGRALS_LIBS})
  # The second exchange derivative a range-separated functional needs, against a
  # difference of its own energy. Skips itself without libxc.
  addlongtest(mqc_rsh_gradient)
  target_link_libraries(test_mqc_rsh_gradient PRIVATE ${MQC_INTEGRALS_LIBS})
  # Fukui indices by difference in the electron count.
  addtest(mqc_fukui)
  target_link_libraries(test_mqc_fukui PRIVATE ${MQC_INTEGRALS_LIBS})
  # Hirshfeld charges, spin populations and Fukui indices against the PySCF
  # reference of tools/hirshfeld/hirshfeld_reference.py. Skips itself without
  # libxc, which its free atoms are solved with.
  addtest(mqc_hirshfeld)
  target_link_libraries(test_mqc_hirshfeld PRIVATE ${MQC_INTEGRALS_LIBS})
  # MBIS charges and spin populations against denspart, through
  # tools/mbis/mbis_reference.py.
  addtest(mqc_mbis)
  target_link_libraries(test_mqc_mbis PRIVATE ${MQC_INTEGRALS_LIBS})
  # Every field on the shared SCF options type reaches the backend's settings.
  # The refactor removed three hand-copied blocks; this is what keeps them gone.
  addtest(mqc_scf_options)

  # `fragment_refusal`'s table: which method runs under FMO, EE-MBE and EFMO,
  # and which combination -- a non-Energy driver, unrestricted, a cut, PIEDA --
  # each of those refuses. No SCF, so milliseconds like `mqc_fmo_partitions`.
  addtest(mqc_fragment_capabilities)

  # Unrestricted MP2, whose closed-shell limit is the restricted one.
  addtest(mqc_ump2)
  target_link_libraries(test_mqc_ump2 PRIVATE ${MQC_INTEGRALS_LIBS})
  # The MP2 correlation Hessian by difference of our own correlation gradient,
  # against pycc's analytic column on the basis we read.
  addtest(mqc_mp2_hessian_fd)
  target_link_libraries(test_mqc_mp2_hessian_fd PRIVATE ${MQC_INTEGRALS_LIBS})
  # The fixed-density second-derivative skeleton: its SCF reference block
  # against rhf_hessian, and the pair symmetry its deposit map has to earn.
  addtest(mqc_mp2_hessian_skeleton)
  target_link_libraries(test_mqc_mp2_hessian_skeleton
                        PRIVATE ${MQC_INTEGRALS_LIBS})
  # The first-order skeletons and orbital-response carriers: translational sum
  # rules, the derivative ERI's earned symmetries, and the Lagrangian against
  # the gradient's energy-weighted density.
  addtest(mqc_mp2_hessian_response)
  target_link_libraries(test_mqc_mp2_hessian_response
                        PRIVATE ${MQC_INTEGRALS_LIBS})
  # The assembled correlation Hessian: its reference block against rhf_hessian,
  # the symmetries it has to earn, and the frozen-core refusal.
  addtest(mqc_mp2_hessian_assembly)
  target_link_libraries(test_mqc_mp2_hessian_assembly
                        PRIVATE ${MQC_INTEGRALS_LIBS})
  # Regrouping the kinetic energy onto atoms and atom pairs.
  addtest(mqc_ieda)
  target_link_libraries(test_mqc_ieda PRIVATE ${MQC_INTEGRALS_LIBS})
  # The energy of formation resolved: molecule-adapted orbitals, the free atom,
  # and the seven-row table against an independent PySCF reference.
  addtest(mqc_ieda_formation)
  target_link_libraries(test_mqc_ieda_formation PRIVATE ${MQC_INTEGRALS_LIBS})
  # A restricted wave function that lies in more than one partition: following
  # and refusing them, against the complete space. No integrals.
  addtest(mqc_ormas_partition)
  # The same for doublets and triplets, on restricted open-shell orbitals and on
  # a full valence CASSCF, with H2+.
  addtest(mqc_open_shell_bonding)
  target_link_libraries(test_mqc_open_shell_bonding
                        PRIVATE ${MQC_INTEGRALS_LIBS})
  # Every free atom the adaptation split accepts, hydrogen to krypton in two
  # basis sets, against an independent search for its lowest solution. LONG:
  # seventy-one atoms, each some tens of SCFs.
  addlongtest(mqc_free_atoms)
  target_link_libraries(test_mqc_free_atoms PRIVATE ${MQC_INTEGRALS_LIBS})
  # CASCI on real molecules: the seam between the CI machinery and a basis set.
  addtest(mqc_casci)
  target_link_libraries(test_mqc_casci PRIVATE ${MQC_INTEGRALS_LIBS})
  # The state a multiplicity asks for where one of higher spin lies below, and
  # AVAS on restricted open-shell orbitals.
  addtest(mqc_cas_spin)
  target_link_libraries(test_mqc_cas_spin PRIVATE ${MQC_INTEGRALS_LIBS})

  addtest(mqc_mcscf)
  addtest(mqc_mcscf_iterative)
  # An ORMAS-SCF with its lone pairs held to single atoms.
  addtest(mqc_atomic_partition)
  target_link_libraries(test_mqc_atomic_partition PRIVATE ${MQC_INTEGRALS_LIBS})
  addtest(mqc_scf_level_shift)

  # SC-NEVPT2: density identities and the energy against PySCF.
  addtest(mqc_czt_nevpt2)
  target_link_libraries(test_mqc_czt_nevpt2 PRIVATE ${MQC_INTEGRALS_LIBS})

  # State-averaged CASSCF: energy, singlet selection, n_states = 1 unchanged.
  addtest(mqc_sa_casscf)
  target_link_libraries(test_mqc_sa_casscf PRIVATE ${MQC_INTEGRALS_LIBS})

  # Matrix-free SA-CASSCF Hessian-vector product (phase 3).
  addtest(mqc_sa_hessian)
  target_link_libraries(test_mqc_sa_hessian PRIVATE ${MQC_INTEGRALS_LIBS})

  # Same HVP, but on a CI space with more than one non-redundant direction per
  # state (LiH/6-31G CAS(4,4) SA-3), which the CAS(2,2) case above cannot
  # exercise.
  addtest(mqc_sa_hessian_multistate)
  target_link_libraries(test_mqc_sa_hessian_multistate
                        PRIVATE ${MQC_INTEGRALS_LIBS})

  # The same system's explicit dense Hessian and its eigenvalues -- correct, but
  # 136 unit-vector applies, slow enough next to the routine suite to be long
  # rather than routine.
  addlongtest(mqc_sa_hessian_redundancy_long)
  target_link_libraries(test_mqc_sa_hessian_redundancy_long
                        PRIVATE ${MQC_INTEGRALS_LIBS})

  # `incremental_fock` changes no number the SCF reports, so it is tested by the
  # count of full Fock builds rather than by timing -- see the module's own note
  # for the measurements that ruled timing out.
  addtest(mqc_incremental_fock)
  addtest(mqc_mcscf_gradient)
  target_link_libraries(test_mqc_mcscf PRIVATE ${MQC_INTEGRALS_LIBS})

  # Single-root SA-CASSCF gradient via the Z-vector (phase 4).
  addtest(mqc_sa_gradient)
  target_link_libraries(test_mqc_sa_gradient PRIVATE ${MQC_INTEGRALS_LIBS})
  addlongtest(mqc_sa_gradient_pyscf_long)
  target_link_libraries(test_mqc_sa_gradient_pyscf_long
                        PRIVATE ${MQC_INTEGRALS_LIBS})

  # Phase 5: every requested root's gradient built together.
  addtest(mqc_sa_gradient_fused)
  target_link_libraries(test_mqc_sa_gradient_fused
                        PRIVATE ${MQC_INTEGRALS_LIBS})

  # Phase 5: the benchmark/profiling harness for the fused multi-root gradient,
  # on PSB3 SA-N-CAS(6,6)/6-31G*.
  addlongtest(mqc_sa_gradient_psb3_bench)
  target_link_libraries(test_mqc_sa_gradient_psb3_bench
                        PRIVATE ${MQC_INTEGRALS_LIBS})

  # Phase 6: the driver path (`mqc_czt_bridge`'s `run_czt_mcscf`) a Gradient
  # driver deck actually reaches -- top-level gradient, per-root storage, and
  # the gradient_roots/unequal-weight refusals.
  addtest(mqc_sa_gradient_driver)
  target_link_libraries(test_mqc_sa_gradient_driver
                        PRIVATE ${MQC_INTEGRALS_LIBS})

  # Nonadiabatic couplings between two SA-CASSCF states.
  addtest(mqc_sa_nac)
  target_link_libraries(test_mqc_sa_nac PRIVATE ${MQC_INTEGRALS_LIBS})
  addlongtest(mqc_sa_nac_pyscf_long)
  target_link_libraries(test_mqc_sa_nac_pyscf_long
                        PRIVATE ${MQC_INTEGRALS_LIBS})

  # Choosing an active space from atomic orbital labels.
  addtest(mqc_avas)
  target_link_libraries(test_mqc_avas PRIVATE ${MQC_INTEGRALS_LIBS})

  addtest(mqc_czt_cartesian)
  target_link_libraries(test_mqc_czt_cartesian PRIVATE ${MQC_INTEGRALS_LIBS})

  # That a general contraction reaches libcint as one shell rather than one per
  # coefficient column, and that merging them moves no basis function.
  addtest(mqc_czt_contraction)
  target_link_libraries(test_mqc_czt_contraction PRIVATE ${MQC_INTEGRALS_LIBS})

  # The unrestricted SCF, against the properties a reference energy cannot see:
  # closed-shell UHF must equal RHF, direct must equal in-core.
  addtest(mqc_czt_uhf)
  target_link_libraries(test_mqc_czt_uhf PRIVATE ${MQC_INTEGRALS_LIBS})

  # Cartesian polarizability derivatives for Raman activities: PySCF's
  # differenced polarizability, and the translational sum rule.
  addtest(mqc_czt_raman)
  target_link_libraries(test_mqc_czt_raman PRIVATE ${MQC_INTEGRALS_LIBS})

  # Nuclear magnetic shielding tensors over gauge-including orbitals: PySCF's
  # tensors element by element, and invariance to moving the molecule.
  addtest(mqc_czt_nmr)
  target_link_libraries(test_mqc_czt_nmr PRIVATE ${MQC_INTEGRALS_LIBS})
  # Indirect spin-spin couplings, Fermi-contact term: PySCF's reduced couplings
  # at Hartree-Fock and at B3LYP, the latter skipped without libxc.
  addtest(mqc_czt_spin_coupling)
  target_link_libraries(test_mqc_czt_spin_coupling
                        PRIVATE ${MQC_INTEGRALS_LIBS})
  # Electric field gradients at the nuclei: PySCF's tensors at Hartree-Fock and
  # at B3LYP, the latter skipped without libxc.
  addtest(mqc_czt_efg)
  target_link_libraries(test_mqc_czt_efg PRIVATE ${MQC_INTEGRALS_LIBS})

  # The restricted open-shell SCF: PySCF's energies, the shared orbital spaces,
  # and the stationary conditions on the effective Fock matrix.
  addtest(mqc_czt_rohf)
  target_link_libraries(test_mqc_czt_rohf PRIVATE ${MQC_INTEGRALS_LIBS})

  # A fragment potential written and read back. The format is GAMESS's, so
  # writer and reader are two halves of one thing and a round trip is what pins
  # them.
  addtest(mqc_czt_efp_read)
  target_link_libraries(test_mqc_czt_efp_read PRIVATE ${MQC_INTEGRALS_LIBS})

  # The same round trip in a basis with an f shell, which the 6-31G* case above
  # cannot reach: wider records, ten coefficients a shell, and the f branch of
  # the AO ordering maps. Whether that map matches GAMESS is not testable from
  # inside the program -- see the module header -- and is what
  # tools/efp_validation/dimer_energy.py covers.
  addtest(mqc_czt_efp_f_functions)
  target_link_libraries(test_mqc_czt_efp_f_functions
                        PRIVATE ${MQC_INTEGRALS_LIBS})

  # A potential's quadrupole polarizabilities against the same response with its
  # operators taken about each orbital's centroid.
  addtest(mqc_czt_efp_potential)
  target_link_libraries(test_mqc_czt_efp_potential
                        PRIVATE ${MQC_INTEGRALS_LIBS})

  # That the deck's SCF settings reach the one SCF a MakeFP run performs. Six of
  # them used to be dropped between the config and the call, which no deck test
  # can see -- the symptom is that the numbers are a default run's.
  addtest(mqc_makefp_scf)
  target_link_libraries(test_mqc_makefp_scf PRIVATE ${MQC_INTEGRALS_LIBS})

  # The electrostatic interaction between two fragments, against the energy
  # GAMESS reports for the same dimer. Chiefly a guard on the charge-dipole
  # sign, which both ways round gives a plausible-looking answer.
  addtest(mqc_czt_efp_interaction)
  target_link_libraries(test_mqc_czt_efp_interaction
                        PRIVATE ${MQC_INTEGRALS_LIBS})

  # A molecule spanning two fragments, checked by the block structure of its own
  # overlap: the diagonal blocks must be each fragment's overlap exactly.
  addtest(mqc_czt_efp_pair)
  target_link_libraries(test_mqc_czt_efp_pair PRIVATE ${MQC_INTEGRALS_LIBS})

  # All five EFP2 terms assembled into one energy. Each was pinned against
  # GAMESS on its own, so what this checks is the bookkeeping: no term dropped,
  # none counted twice, dispersion totalled damped rather than undamped.
  addtest(mqc_czt_efp_energy)
  target_link_libraries(test_mqc_czt_efp_energy PRIVATE ${MQC_INTEGRALS_LIBS})

  # What each rigid fragment feels. The differences are held to the invariances
  # of the energy and a finite screw motion made independently of them, and each
  # analytic term to the differences.
  addtest(mqc_czt_efp_gradient)
  target_link_libraries(test_mqc_czt_efp_gradient PRIVATE ${MQC_INTEGRALS_LIBS})

  # The same as a caller gets it: a deck's atoms in, the gradient about each
  # centre of mass out, through the backend's entry point and through a live C
  # session. A program of its own because the session starts and ends MPI.
  addtest(mqc_czt_efp_run)

  # The five pieces EFMO is assembled from, each on its own: the SCF MAKEFP
  # hands back, a potential converted to a fragment in memory, the pair
  # induction that is subtracted from every near dimer, the vdW-scaled cutoff
  # that decides which dimers those are, and the EFP terms of a chosen pair
  # list. Nothing is wired together yet, and each of these fails silently -- as
  # a plausible shift in a total -- if it is only checked through one.
  addtest(mqc_czt_efmo_pieces)
  target_link_libraries(test_mqc_czt_efmo_pieces PRIVATE ${MQC_INTEGRALS_LIBS})

  # The orchestrator that assembles those pieces into an EFMO energy, at the
  # four limits where the total is known by construction: every pair quantum
  # (FMO2 in vacuo plus the many-body induction), no pair quantum (in-vacuo
  # monomers plus the EFP-EFP energy), two fragments (the dimer's own RHF), and
  # a trimer split one to two against a total assembled by hand. There is no
  # external EFMO reference yet, so identities are what can be asserted.
  addtest(mqc_czt_efmo)
  target_link_libraries(test_mqc_czt_efmo PRIVATE ${MQC_INTEGRALS_LIBS})

  # The fragment-solver interface FMO, EE-MBE and EFMO now go through: plain
  # Hartree-Fock against a direct `run_czt_rhf`, an embedded solve against the
  # same with `h_extra=`, MP2 from an already-converged reference against a
  # direct `run_czt_mp2`, and the internal-consistency refusal of a functional.
  addtest(mqc_czt_fragment_solver)
  target_link_libraries(test_mqc_czt_fragment_solver
                        PRIVATE ${MQC_INTEGRALS_LIBS})

  # EFMO across detached covalent bonds: at full level the expansion is the
  # molecule's own RHF energy whatever the partition cut, a bonded pair is
  # quantum at any cutoff, and every cut fragment's potential is neutral.
  addtest(mqc_czt_efmo_covalent)
  target_link_libraries(test_mqc_czt_efmo_covalent
                        PRIVATE ${MQC_INTEGRALS_LIBS})
  # And the far pairs measured at every separation, with the butane end pair:
  # each a pair run twice with a MAKEFP per monomer, which was most of the file
  # above's time. The routine file keeps every assertion.
  addlongtest(mqc_czt_efmo_covalent_long)
  target_link_libraries(test_mqc_czt_efmo_covalent_long
                        PRIVATE ${MQC_INTEGRALS_LIBS})

  # Placing a fragment in an arbitrary orientation, piece by piece: the frame
  # construction, the Cartesian shell rotation as a group representation, and
  # the invariants a rotated fragment must keep. The energy test asserts the
  # same thing end to end but cannot say which piece broke.
  addtest(mqc_czt_efp_rotate)
  target_link_libraries(test_mqc_czt_efp_rotate PRIVATE ${MQC_INTEGRALS_LIBS})

  # The free-atom initial guesses. Chiefly that every guess reaches the same
  # energy, and that SAD is spherically symmetric where SAC is not -- without
  # which the two would be one guess under two names.
  addtest(mqc_czt_guess)
  target_link_libraries(test_mqc_czt_guess PRIVATE ${MQC_INTEGRALS_LIBS})

  # The minao guess against PySCF's init_guess_by_minao, element by element,
  # with the reference numbers from tools/minao/minao_reference.py.
  addtest(mqc_czt_minao)
  target_link_libraries(test_mqc_czt_minao PRIVATE ${MQC_INTEGRALS_LIBS})

  # Spherically averaged free atoms with fractional occupations, against PySCF's
  # atom_hf and atom_ks, with the reference numbers from
  # tools/spherical_atom/spherical_atom_reference.py.
  addtest(mqc_czt_spherical_atom)
  target_link_libraries(test_mqc_czt_spherical_atom
                        PRIVATE ${MQC_INTEGRALS_LIBS})

  # Unrestricted Kohn-Sham, on the closed-shell limit: with equal spin densities
  # it must reproduce the restricted energy exactly, for every rung. That is
  # what catches libxc's interleaved arrays being read with the wrong stride and
  # the cross-spin gradient term being dropped -- both of which converge.
  addtest(mqc_czt_uks)
  target_link_libraries(test_mqc_czt_uks PRIVATE ${MQC_INTEGRALS_LIBS})

  # The papers libxc records for a functional, read through its own reference
  # API: each component's list walked to the end, and a shared paper listed
  # once.
  addtest(mqc_xc_references)
  target_link_libraries(test_mqc_xc_references PRIVATE ${MQC_INTEGRALS_LIBS})

  # The batched Fock build's decomposition, as three pure functions rather than
  # through an SCF. `pair_degeneracy` wrong by two is a Fock matrix wrong on its
  # diagonal blocks only; `pair_work_order` dropping a task is a missing block.
  # Both converge to something, which is why they are checked directly.
  addtest(mqc_czt_fock_blocking)
  target_link_libraries(test_mqc_czt_fock_blocking
                        PRIVATE ${MQC_INTEGRALS_LIBS})

  # Range separation, on the two limits of the erf kernel. The validation
  # manifest checks the energies; this checks that omega reaches libcint at all,
  # which is the part that failed silently -- an ignored parameter returns
  # full-range exchange from the long-range pass and still converges.
  addtest(mqc_czt_rsh)
  target_link_libraries(test_mqc_czt_rsh PRIVATE ${MQC_INTEGRALS_LIBS})

  # Basis-function values on the grid, against the identity that the overlap
  # matrix is an integral of them. libcint cannot check these -- it does not
  # evaluate basis functions -- so the quadrature is the check.
  addtest(mqc_czt_ao)
  target_link_libraries(test_mqc_czt_ao PRIVATE ${MQC_INTEGRALS_LIBS})

  # The potential integral against its own centre-gradient. This is what fixes
  # the sign of libcint's `nabla-rinv` for every caller, charge transfer's
  # dipole rank being the first.
  addtest(mqc_czt_esp)
  target_link_libraries(test_mqc_czt_esp PRIVATE ${MQC_INTEGRALS_LIBS})

  # Chain-of-spheres exchange against the direct four-index build: the exact
  # parts to rounding, and the quadrature by its convergence with the grid.
  addtest(mqc_czt_cosx)
  target_link_libraries(test_mqc_czt_cosx PRIVATE ${MQC_INTEGRALS_LIBS})

  # The same exchange through the SCF, beside a fitted Coulomb matrix: the grid
  # varied with the fit fixed, a pure functional as the exact no-op, and the
  # refusals.
  addtest(mqc_czt_cosx_scf)
  target_link_libraries(test_mqc_czt_cosx_scf PRIVATE ${MQC_INTEGRALS_LIBS})

  # The batch potential integral against the integral library's, shell form by
  # shell form up to g, and its Boys function against the defining series.
  addtest(mqc_czt_esp_batch)
  target_link_libraries(test_mqc_czt_esp_batch PRIVATE ${MQC_INTEGRALS_LIBS})
  # The continuum: cavity geometry, the Born ion in closed form, and one
  # solvated SCF pinned against PySCF.
  addtest(mqc_pcm)
  target_link_libraries(test_mqc_pcm PRIVATE ${MQC_INTEGRALS_LIBS})
  # SAPT0's molecules: ghosts in the dimer basis. Everything checkable before a
  # term is computed -- that ghosts keep their basis and lose their charge, and
  # that a monomer's AO ordering is the dimer's, which Tr(D S) catches.
  addtest(mqc_czt_sapt)
  target_link_libraries(test_mqc_czt_sapt PRIVATE ${MQC_INTEGRALS_LIBS})

  # Coupled cluster, against the identities a reference energy cannot see:
  # <pq||rs> antisymmetry, spin-forbidden integrals vanishing exactly, and the
  # spin-orbital MP2 equalling the conventional one. PySCF comparison lives in
  # validation/check_cc.f90, which needs the basis files.
  addtest(mqc_czt_cc)
  target_link_libraries(test_mqc_czt_cc PRIVATE ${MQC_INTEGRALS_LIBS})

  # Spin-adapted coupled cluster, tied to the spin-orbital path above. For a
  # closed shell the two are the same theory written twice and must agree to
  # machine precision, which catches the transposed index that a reference
  # energy alone would not -- see the module header for why that is the failure
  # mode worth designing against.
  addtest(mqc_czt_rcc)
  target_link_libraries(test_mqc_czt_rcc PRIVATE ${MQC_INTEGRALS_LIBS})

  # Unrestricted RI-CCSD(T) in spatial orbitals: against a brute-force
  # spin-orbital calculation over the same fitted integrals on open shells, and
  # against the spin-adapted module above on a closed one.
  addtest(mqc_czt_ucc)
  target_link_libraries(test_mqc_czt_ucc PRIVATE ${MQC_INTEGRALS_LIBS})

  # The Lambda amplitudes, by what does not depend on the sign of an orbital:
  # their norms and their overlaps with the amplitudes, against PySCF's.
  addtest(mqc_czt_rcc_lambda)
  target_link_libraries(test_mqc_czt_rcc_lambda PRIVATE ${MQC_INTEGRALS_LIBS})

  # The one-particle density built from the two sets of amplitudes.
  addtest(mqc_czt_rcc_density)
  target_link_libraries(test_mqc_czt_rcc_density PRIVATE ${MQC_INTEGRALS_LIBS})

  # The RI-CCSD gradient, against the numpy reference in tools/cpu_validation.
  addtest(mqc_czt_ri_ccsd_gradient)
  target_link_libraries(test_mqc_czt_ri_ccsd_gradient
                        PRIVATE ${MQC_INTEGRALS_LIBS})

  # Conventional MP2: the structural properties a reference energy cannot see,
  # chiefly that the four-index transform keeps (ia|jb) == (jb|ia).
  addtest(mqc_czt_mp2)
  target_link_libraries(test_mqc_czt_mp2 PRIVATE ${MQC_INTEGRALS_LIBS})

  # RI-MP2-F12 against tools/cpu_validation/ri_f12_reference.py. Without
  # MQC_ENABLE_F12 it checks that the method is refused by name.
  addtest(mqc_czt_ri_f12)
  target_link_libraries(test_mqc_czt_ri_f12 PRIVATE ${MQC_INTEGRALS_LIBS})

  # Local MP2 against canonical RI-MP2: equal with every threshold at zero, and
  # converging to it as each threshold is lowered by itself.
  addtest(mqc_czt_dlpno_mp2)
  target_link_libraries(test_mqc_czt_dlpno_mp2 PRIVATE ${MQC_INTEGRALS_LIBS})
  # The same as a deck reaches it: over each kind of reference, inside a double
  # hybrid, and refused by name where there are no equations for it.
  addtest(mqc_czt_dlpno_bridge)
  target_link_libraries(test_mqc_czt_dlpno_bridge PRIVATE ${MQC_INTEGRALS_LIBS})

  # The unrestricted RI-MP2 gradient, against central differences of the energy
  # it differentiates and against the restricted gradient.
  addtest(mqc_czt_uri_mp2_gradient)
  target_link_libraries(test_mqc_czt_uri_mp2_gradient
                        PRIVATE ${MQC_INTEGRALS_LIBS})

  # CPHF, which is the one response property needing no external reference: the
  # analytical polarizability is differenced out of the same SCF in a field, so
  # this belongs in the suite rather than in validation/.
  addtest(mqc_czt_cphf)
  target_link_libraries(test_mqc_czt_cphf PRIVATE ${MQC_INTEGRALS_LIBS})

  # The paired response solver on its own, against a dense reduction of a small
  # random problem. No integrals: the operator is two explicit matrices.
  addtest(mqc_czt_rpa_solver)
  target_link_libraries(test_mqc_czt_rpa_solver PRIVATE ${MQC_INTEGRALS_LIBS})

  # Tamm-Dancoff and full-RPA excitation energies, against the explicit matrices
  # and the H2O/cc-pVDZ tables PySCF and Psi4 agree on.
  addtest(mqc_czt_tddft)
  target_link_libraries(test_mqc_czt_tddft PRIVATE ${MQC_INTEGRALS_LIBS})

  # Spin-flip Tamm-Dancoff excitations out of a triplet: the operator against
  # the matrix written out from four-index integrals, and the roots and their
  # <S^2> against a dense diagonalisation made with PySCF's integrals.
  addtest(mqc_czt_sf_tda)
  target_link_libraries(test_mqc_czt_sf_tda PRIVATE ${MQC_INTEGRALS_LIBS})

  # Quantum protons: NEO-HF against the energies PySCF-NEO pins for HCN.
  addtest(mqc_czt_neo)
  target_link_libraries(test_mqc_czt_neo PRIVATE ${MQC_INTEGRALS_LIBS})

  # The wavefunction stability analysis. Needs no optional dependency: the
  # operator is this backend's and the eigensolver is this program's own
  # Davidson, so the case that asks whether the operator really is the
  # electronic Hessian and the case that asks whether the eigensolver agrees
  # with a dense diagonalisation both run on every build with CPU integrals.
  addtest(mqc_czt_stability)
  target_link_libraries(test_mqc_czt_stability PRIVATE ${MQC_INTEGRALS_LIBS})

  # The second-order SCF. Needs no optional dependency: the gradient, the
  # Hessian and the step are all this program's own, and the two cases that
  # matter most are finite differences of the energy, which settle the sign and
  # the factor of four that no amount of reading can.
  addtest(mqc_czt_soscf)
  target_link_libraries(test_mqc_czt_soscf PRIVATE ${MQC_INTEGRALS_LIBS})

  # Geometric direct minimisation as the SCF's second phase: the energy DIIS
  # reaches is the reference, and each case also checks the phase ran.
  addtest(mqc_czt_gdm)
  target_link_libraries(test_mqc_czt_gdm PRIVATE ${MQC_INTEGRALS_LIBS})

  # The Coulomb-only density fit, against the dense fitted tensor it replaces
  # for a functional with no exact exchange: the same J with and without the
  # screen removing pairs, and the same RKS energy.
  addtest(mqc_czt_jfit)
  target_link_libraries(test_mqc_czt_jfit PRIVATE ${MQC_INTEGRALS_LIBS})

  # The linear algebra threaded from outside the sequential BLAS -- the split
  # products and the blocked LU -- against the single BLAS call each replaces.
  addtest(mqc_czt_gemm_threads)

  # Ghost centres and the superposition error they expose. Everything a
  # counterpoise-corrected expansion rests on, checked before any expansion is
  # assembled: that a ghost drops its nucleus and keeps its functions, that the
  # AO space is untouched, and that a monomer really is lowered by its partner's
  # basis -- which is the quantity the correction removes. Which partitions FMO
  # refuses. A refusal is not a number, so no validation deck can express it --
  # and the refusals happen before any SCF, so this is milliseconds rather than
  # the seconds check_fmo spends on the physics.
  addtest(mqc_fmo_partitions)
  target_link_libraries(test_mqc_fmo_partitions PRIVATE ${MQC_INTEGRALS_LIBS})

  addtest(mqc_counterpoise)
  target_link_libraries(test_mqc_counterpoise PRIVATE ${MQC_INTEGRALS_LIBS})

  # Which density symmetry each direct two-electron build may be given. The fast
  # one folds permutations into a multiplicity factor and is valid only for a
  # symmetric density; asserting that it is genuinely wrong otherwise is what
  # stops the general build being deleted as redundant.
  addtest(mqc_czt_direct)
  target_link_libraries(test_mqc_czt_direct PRIVATE ${MQC_INTEGRALS_LIBS})

  # Atomic charges, against the arithmetic every population analysis owes: both
  # schemes sum to the molecular charge, every basis function belongs to exactly
  # one atom, and the CHELPG grid stays outside the molecule it fits. The
  # numbers themselves are compared against other programs in validation/; none
  # of that catches a constraint row assembled wrongly, which still fits.
  addtest(mqc_czt_charges)
  target_link_libraries(test_mqc_czt_charges PRIVATE ${MQC_INTEGRALS_LIBS})

  # The spin-free X2C core Hamiltonian and an RHF on top of it, against PySCF on
  # two hydrogen halides; and its refusal of an effective core potential.
  addtest(mqc_czt_x2c)
  target_link_libraries(test_mqc_czt_x2c PRIVATE ${MQC_INTEGRALS_LIBS})

  # The three spin-orbit operators against PySCF's integrals on H2S, and the TDA
  # state interaction built on the mean-field one: couplings and levels against
  # a reference that checks its own formula over Slater determinants.
  addtest(mqc_czt_spin_orbit)
  target_link_libraries(test_mqc_czt_spin_orbit PRIVATE ${MQC_INTEGRALS_LIBS})

  # Mayer bond orders, against PySCF and numpy over the same density and
  # overlap. Unlike a population charge these have a reference, so the numbers
  # themselves are pinned -- including the open-shell case, where the formula is
  # a sum over spins and not the closed-shell expression with the total density.
  # That mistake is invisible on every restricted test there is, so one test
  # computes both forms on triplet O2 and insists they differ.
  addtest(mqc_mayer_bond_orders)
  target_link_libraries(test_mqc_mayer_bond_orders
                        PRIVATE ${MQC_INTEGRALS_LIBS})

  # Natural orbitals of a one-particle density: occupations of two and zero for
  # a closed shell, one per unpaired electron for a high-spin determinant, and
  # orbitals that are orthonormal under the overlap and rebuild the density they
  # diagonalise. The occupations themselves are compared with PySCF end to end;
  # these are the properties that need no other program.
  addtest(mqc_czt_natural_orbitals)
  target_link_libraries(test_mqc_czt_natural_orbitals
                        PRIVATE ${MQC_INTEGRALS_LIBS})

  # Intrinsic atomic and bond orbitals. Charges, the localisation functional and
  # the bond orbitals' atomic shares are pinned to pyscf.lo.iao and
  # pyscf.lo.ibo; beside them, that the IAOs are orthonormal and span the
  # occupied space, and that localising leaves the density alone.
  addtest(mqc_czt_iao)
  target_link_libraries(test_mqc_czt_iao PRIVATE ${MQC_INTEGRALS_LIBS})

  # The multipole matrices every distributed multipole and every localization
  # centroid is built from. Origin shifts, symmetry, and the redundancy in the
  # full Cartesian tensor -- the three things a transposed component breaks
  # while leaving the reported dipole intact.
  addtest(mqc_czt_multipole)
  target_link_libraries(test_mqc_czt_multipole PRIVATE ${MQC_INTEGRALS_LIBS})

  # Foster-Boys localization, against what a rotation among occupied orbitals
  # cannot change: the density, orthonormality, and the direction its own
  # functional moves.
  addtest(mqc_czt_localize)
  target_link_libraries(test_mqc_czt_localize PRIVATE ${MQC_INTEGRALS_LIBS})

  # Distributed multipoles, against the molecular moments they are a
  # redistribution of: the site charges must account for every electron, and the
  # site charges and dipoles together must reproduce the molecular dipole.
  # Everything an effective fragment potential's electrostatics rests on.
  addtest(mqc_czt_dma)
  target_link_libraries(test_mqc_czt_dma PRIVATE ${MQC_INTEGRALS_LIBS})

  # Carrying a density between basis sets, which is what the projection guess
  # does one rung at a time. Checked against the properties that make the result
  # a density rather than a matrix of the right shape -- idempotency, the
  # electron count, and the identity when both bases are the same.
  addtest(mqc_czt_projection)
  target_link_libraries(test_mqc_czt_projection PRIVATE ${MQC_INTEGRALS_LIBS})

  # Adjusted frozen orbitals. Here rather than beside the constraint they feed
  # because a hybrid is taken off a model system that has to be solved and
  # localized, so all three need the integrals backend. `mqc_fock_projector`'s
  # own test does not -- the constraint is dense linear algebra over F, C and S
  # and knows nothing about integrals -- which is why it sits outside.
  addtest(mqc_afo_model)
  addtest(mqc_afo_orbital)
  # LONG: 3265 s on a coverage build, over half its 90-minute budget alone.
  # Twenty-one FMO runs, the GAMESS-parity butane- and glycine-tripeptide-
  # with-water cases among them.
  addlongtest(mqc_afo_fmo)

  # The pairs FMO exports, against the sums they were taken out of: every pair
  # adds up to the pair sum at level two, falls short by exactly the three-body
  # sum at level three, and on a peptide with a water the two pairs a detached
  # bond joins are flagged while every ligand row is present.
  addtest(mqc_fmo_pairs)

  # PIEDA: each near, unconnected pair's interaction energy split into
  # electrostatics, exchange and a charge-transfer-plus-mixing residual. Against
  # PySCF fed this repository's own basis JSON (water trimer, cyclic, and
  # glycine tripeptide with a water), against GAMESS's printed kcal/mol, and the
  # bookkeeping identities that hold whatever the numbers are: the sum closes
  # the pair term exactly, a separated pair's Ees is its whole energy, a
  # connected pair is reported undecomposed, and a pair next to a cut is refused
  # by name rather than given a number the projected or unprojected higher-level
  # state has not been taught to account for.
  addtest(mqc_fmo_pieda)
  addlongtest(mqc_fmo_pieda_long)

  # FMO2's interaction energy of one fragment: every monomer, then only the
  # pairs holding it. Each reference's rows -- pair energy, response and PIEDA
  # terms -- against the full run's, on the water trimer and on the glycine
  # tripeptide with a water cut at both C-alpha--C(=O) bonds; and the refusals
  # above level two. LONG: 2479 s on a coverage build.
  addlongtest(mqc_fmo_interaction)
  target_link_libraries(test_mqc_fmo_interaction PRIVATE ${MQC_INTEGRALS_LIBS})

  # Kohn-Sham fragments through the fragment solver: FMO2 and FMO3 water against
  # the supermolecule, an EE-MBE dimer, a range-separated hybrid, and propane
  # cut across one C-C bond -- the DFT counterpart of `mqc_afo_fmo`.
  addtest(mqc_fmo_dft)
  target_link_libraries(test_mqc_fmo_dft PRIVATE ${MQC_INTEGRALS_LIBS})
  # The glycine tripeptide and water cut at both peptide bonds, PBE: every model
  # system converges at the deck's functional, and full order is the molecule.
  # LONG: fifteen PBE n-mer SCFs over the tripeptide.
  addlongtest(mqc_fmo_dft_long)
  target_link_libraries(test_mqc_fmo_dft_long PRIVATE ${MQC_INTEGRALS_LIBS})

  # Empirical dispersion under FMO and EE-MBE, added to every fragment and n-mer
  # as GAMESS does: the full-level identity against the supermolecule plus its
  # D3(BJ), the per-group sum below full level (separated pairs included), and
  # PIEDA's Edi. Skips without libxc or the dispersion library.
  addtest(mqc_fmo_dispersion)
  target_link_libraries(test_mqc_fmo_dispersion PRIVATE ${MQC_INTEGRALS_LIBS})

  # MP2, RI-MP2 and SCS-MP2 as correlation on embedded Hartree-Fock, under FMO
  # and EE-MBE: the MP2-family counterpart of mqc_fmo_dft.
  addtest(mqc_fmo_mp2)
  target_link_libraries(test_mqc_fmo_mp2 PRIVATE ${MQC_INTEGRALS_LIBS})

  # PIEDA under Kohn-Sham and the MP2 family: the terms close every pair energy,
  # Eex is built from the reference's own energies, MP2's Edi is the correlation
  # interaction, and the union state's Kohn-Sham energy is the SCF's own
  # functional.
  addtest(mqc_fmo_pieda_methods)
  target_link_libraries(test_mqc_fmo_pieda_methods
                        PRIVATE ${MQC_INTEGRALS_LIBS})

  # The VV10 kernel. Inside this guard because mqc_czt_vv10 lives in
  # backends/cenzontle/, which is only added when an integrals backend is
  # enabled -- registering it beside the src/ tests built fine here and broke
  # every configuration that turns cenzontle off, because the test was
  # unconditional and the module it uses was not.
  addtest(mqc_vv10)

  # The two guards that keep an effective core potential out of code that cannot
  # carry it. Inside this guard for the same reason as mqc_vv10: mqc_czt_ecp
  # lives in backends/cenzontle/. The reader that parses the potential is
  # registered unconditionally above -- it reads JSON and needs no backend --
  # and these do not. Both predicates are plain Fortran over a per-atom
  # core-electron count and reach no integral. The identity the double-hybrid
  # Hessian's rewrite rests on: every kernel contraction in the MP2 Hessian is
  # the reference operator applied to a symmetric generalized density. Inside
  # this guard because it drives `mp2_mo_eri_physicist` and an
  # exchange-correlation context.
  addtest(mqc_mp2_hessian_ks_operator)

  # The double hybrid's perturbative Hessian differenced against its own
  # perturbative gradient, one column, on a grid held fixed across the stencil.
  # The only check that runs the whole assembly rather than one contraction, so
  # it is the gate on the analytic double-hybrid path. Skips itself without
  # libxc; ~2.5 min, which is what six converged SCF+gradient points cost.
  addlongtest(mqc_dh_hessian_fd)

  # `int1e_irp` against a difference of the dipole integrals it differentiates.
  # Pins the component layout, which is a measurement and not a convention.
  addtest(mqc_dipole_deriv)

  # The double hybrid's own contribution to the dipole derivative, differenced
  # against its dipole -- which is itself pinned to a field difference of
  # PySCF's B2PLYP energy. Skips itself without libxc.
  addlongtest(mqc_dh_dipole_deriv)

  # The whole dipole derivative, response included, against a difference of the
  # converged dipole. Hartree-Fock and Kohn-Sham; the KS case skips itself
  # without libxc.
  addtest(mqc_scf_dipole_deriv)

  # `f^(X)` against a difference of the Fock matrix it derives. Pins the
  # Hartree-Fock behaviour of a site the double-hybrid work has to change, so
  # that edit lands with a test either side of it.
  addtest(mqc_mp2_hessian_skeleton_fock)

  addtest(mqc_ecp_refusals)

  # The ECP matrix for a lanthanide, whose local channel is l = 5 -- the path
  # the l = 3 elements never reach. Here rather than in the validation manifest
  # because ytterbium's SCF runs for half a minute against the tenth of a second
  # that suite averages, and the one-electron integral settles the question on
  # its own.
  addtest(mqc_ecp_matrix)
  target_link_libraries(test_mqc_ecp_matrix PRIVATE ${MQC_INTEGRALS_LIBS})
endif()

# Only meaningful with the cuEST backend compiled in.
if(MQC_ENABLE_CUEST)
  addtestpp(mqc_cuest_spin)
  target_compile_definitions(test_mqc_cuest_spin PRIVATE MQC_WITH_CUEST)
endif()
# The continuum cavity radii. Unconditional: the table is ours, a wrong entry
# gives a wrong solvation energy with nothing to object, and neither cuEST nor
# libxc is needed to check it.
addtest(mqc_pcm_radii)
addtest(mqc_atomic_radii)
addtest(mqc_scf_common)

# The rule that stops an SCF, tested as the pure decision it is. The case worth
# having is an iterate whose energy has stopped moving while its commutator has
# not -- what an interpolating accelerator produces, and what an energy-only
# test gets wrong. Driving that through a real SCF would need a molecule, basis
# and accelerator that stall together; here it is two numbers.
addtest(mqc_scf_convergence)
# Unconditional on purpose: mqc_population_analysis lives in src/ and is
# compiled in every configuration, unlike the backend-gated tests above.
addtest(mqc_population_analysis)
addtest(mqc_shared_helpers)

# What a functional name means as a composition. Unconditional: the
# double-hybrid coefficients are ours, and libxc is not needed to check them.
addtest(mqc_xc_spec)

# Empirical dispersion. Unconditional, and half of it runs either way: the
# functional-name mapping and the refusals are compiled whether or not s-dftd3
# was linked, and on a build without it the remaining cases assert that the
# refusal names MQC_ENABLE_DFTD3 rather than returning a zero correction.
addtest(mqc_dispersion)

addtest(mqc_basis_utils)
addtest(mqc_elements)
addtest(mqc_cgto)
addtest(mqc_physical_fragment)
addtest(mqc_frag_utils)
addtest(mqc_gmbe_intersection)
addtest(mqc_fragment_from_atoms)
addtest(mqc_gmbe_energy)
addtest(mqc_mbe)
addtest(mqc_interaction_bonding)
addtest(mqc_geometry)
addtest(mqc_config_adapter)
addtest(mqc_cli_parser)
addtest(mqc_split_lines)
addtest(mqc_result_types)
addtest(mqc_finite_differences)
addtest(mqc_diis)
# The numerics of geometric direct minimisation, against dense linear algebra:
# no SCF, no integrals, so it runs on every build.
addtest(mqc_scf_gdm)
addtest(mqc_fock_projector)
addtest(mqc_lowest_curvature)
addtest(mqc_aambs)
addtest(mqc_determinants)
addtest(mqc_ci)
addtest(mqc_ci_transform)
addtest(mqc_davidson)
addtest(mqc_rdm)
addtest(mqc_transition_rdm)
addtest(mqc_ormas_space)
addtest(mqc_ormas_ci)
addtest(mqc_ormas_memory)
addtest(mqc_memory)
addtest(mqc_lebedev)
addtest(mqc_dft_radial)
addtest(mqc_dft_partition)
addtest(mqc_dft_grid)
addtest(mqc_dft_prune)
addtest(mqc_vibrational_analysis)
addtest(mqc_thermochemistry)
addtest(mqc_method_types)
addtest(mqc_method_placeholders)
# Which backend a run credits. Resolved from the method, the request and what
# linked, so this runs on any build -- with and without cuEST it just expects a
# different answer for `auto`.
addtest(mqc_acknowledgements)
# The optimizer's vocabulary, not the DL-FIND bridge: mqc_optimizer_types is
# compiled whether or not MQC_ENABLE_DLFIND is on, so this runs in CI, where the
# optimizer backend is off.
addtest(mqc_optimizer_types)
# The composite recipe's formulas and refusals. No quantum chemistry.
addtest(mqc_composite)
# The integrator on springs, and its files. No quantum chemistry.
addtest(mqc_molecular_dynamics)
addtest(mqc_md_rigid)
# Conical intersection search on a two-state model with a known answer. The pure
# functions run on any build; the searches themselves need DL-FIND.
addtest(mqc_conical_intersection)
# The term list a frozen optimization is built on. Fragment layer, so this runs
# regardless of MQC_ENABLE_DLFIND.
addtest(mqc_term_list)
# Periodic cells: nearest images, and an expansion with its virial against
# finite differences. Fragment layer, no integrals.
addtest(mqc_periodic_cell)
# Which counterpoise scheme a term list belongs to and which rows each sums.
# Fragment layer, no integrals: the energies are made up.
addtest(mqc_counterpoise_schemes)
# Term-list rows wider than the level: a counterpoise row ghosts the system.
addtest(mqc_wide_rows)
addtest(mqc_work_queue)

# C-API / external-interface layer. These call the bind(C) entry points the way
# a C or Python caller would; none of them needs MPI or a QC backend.
addtest(mqc_validate)
addtest(mqc_capi_system)
addtest(mqc_capi_fraglist)
addtest(mqc_capi_session)
addtest(mqc_capi_run)

# The checkpoint format only exists with HDF5 on, so the test that exercises its
# ragged packing and sort ordering follows the same guard the format does.
if(MQC_ENABLE_HDF5)
  addtest(mqc_hdf5_checkpoint)
  # The amplitude store is guarded the same way, and for a sharper reason: the
  # stub's every procedure declines, so a suite run against it would assert only
  # that refusals refuse.
  addtest(mqc_hdf5_amplitudes)
endif()

if(MQC_ENABLE_TBLITE)
  addtest(mqc_method_api)
  addtest(mqc_hessian_finite_diff)
endif()

# A refused deck has to say why in a redirected log, and exit non-zero. One deck
# is refused by the reader, in app/main.f90, the other in `run_calculation`;
# neither gets as far as a backend, so no build option gates them.
function(mqc_add_refusal_test name deck expected)
  add_test(
    NAME ${project_name}/${name}
    COMMAND
      ${CMAKE_COMMAND} -DMQC=$<TARGET_FILE:mqc>
      -DDECK=${CMAKE_CURRENT_SOURCE_DIR}/fixtures/${deck}
      -DLOG=${CMAKE_CURRENT_BINARY_DIR}/${name}.log -DEXPECTED=${expected} -P
      ${CMAKE_CURRENT_SOURCE_DIR}/refused_deck.cmake
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
endfunction()

mqc_add_refusal_test(
  mqc_refusal_reader refused_no_reference_fragment.json
  "Error reading input file: driver \"InteractionEnergy\" needs")
mqc_add_refusal_test(mqc_refusal_driver refused_coincident_atoms.json
                     "closer than any two nuclei can be")

# Whole runs of the program under MPI, for what only its last lines can show.
#
# An optimization's expression spans the energy, the stationary-point verdict
# and the last line the program prints: a Hessian that is computed but never
# reaches the optimizer loses the verdict, and a hang or an abort can come after
# either of the others. The dimer takes the fragmented route and the single
# water the distributed unfragmented one. The trimer has overlapping fragments,
# whose gradient the multi-rank route once dropped; its target is loose so that
# it converges in a few steps, so it asks for no Hessian. A hang fails on
# TIMEOUT; each run takes a few seconds.
#
# The frequencies are the analytic ones, to under 1 cm-1. Two ranks have to keep
# the analytic Hessian, which they once replaced by finite differences, and
# "semi-numerical" is what asks for those, collected from the workers. The
# doublet has no analytic Hessian and is there for its free energy: two ranks
# once left out the spin entropy, which is RT ln 2 or 0.00065 Hartree.
if(MQC_ENABLE_CZT AND MQC_ENABLE_MPI)
  find_program(MQC_MPIEXEC NAMES mpirun mpiexec)
endif()

function(mqc_add_mpi_run name ranks fixture expected)
  add_test(
    NAME ${project_name}/${name}
    COMMAND ${MQC_MPIEXEC} --oversubscribe -np ${ranks} $<TARGET_FILE:mqc>
            ${CMAKE_CURRENT_SOURCE_DIR}/fixtures/${fixture}.json
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
  # Runs of one deck write the same output files, so they take turns.
  set_tests_properties(
    ${project_name}/${name}
    PROPERTIES ENVIRONMENT
               "OMP_NUM_THREADS=1"
               PROCESSORS
               ${ranks}
               RESOURCE_LOCK
               ${fixture}
               TIMEOUT
               120
               PASS_REGULAR_EXPRESSION
               "${expected}")
endfunction()

if(MQC_ENABLE_CZT
   AND MQC_ENABLE_MPI
   AND MQC_MPIEXEC)
  set(water_modes
      "Frequencies --   199[89]\\.[0-9]+ +444[89]\\.[0-9]+ +477[67]\\.")
  mqc_add_mpi_run(mqc_hessian_one_rank 1 w1_hessian "${water_modes}")
  mqc_add_mpi_run(mqc_hessian_mpi 2 w1_hessian
                  "${water_modes}.*analytic Hessian computed by rank 0 alone")
  mqc_add_mpi_run(mqc_hessian_mpi_semi 2 w1_hessian_semi
                  "Distributed Hessian calculation completed.*${water_modes}")
  # Ethane cut at its C-C bond, and a water. The whole ethane and the water have
  # analytic Hessians and stay whole; the four terms with a cap are differenced.
  mqc_add_mpi_run(
    mqc_hessian_mpi_fragments 2 ethane_water_hessian
    "Kept whole, analytic: 2.*Schedulable tasks: +162.*Total processing time")
  mqc_add_mpi_run(mqc_hessian_mpi_doublet 2 oh_hessian
                  "thermal \\(G\\): +-74\\.37202")

  # Molecular dynamics, on one rank and two and then stopped and continued. The
  # first two have to agree, so they share an expression: the last row of the
  # table, whose potential is the whole trajectory's to seven figures. The third
  # stops at step 5, the fourth carries its restart file to step 10, and the
  # fifth goes to step 10 without stopping, under a thermostat so that the
  # random numbers have to be carried too.
  set(md_done
      "conserved energy.* 5\\.00 +-149\\.93992[0-9]+ +368\\.6.*Total processing time"
  )
  mqc_add_mpi_run(mqc_dynamics_one_rank 1 w2_md_nve "${md_done}")
  mqc_add_mpi_run(mqc_dynamics_mpi 2 w2_md_nve "${md_done}")
  # Starts with a compressed O-H bond that opens towards the other water, just
  # outside the cutoff. The pair comes inside and the frozen list lacks it.
  mqc_add_mpi_run(mqc_dynamics_stale_terms 1 w2_md_approach
                  "1 fragment pair.*now inside the cutoff.*stopped at step 8")
  set(md_continued
      " 5\\.00 +-149\\.93976[0-9]+ +399\\.3.*Total processing time")
  mqc_add_mpi_run(mqc_dynamics_stop 1 w2_md_nvt_first
                  "Dynamics stopped at step 5.*Total processing time")
  mqc_add_mpi_run(mqc_dynamics_continue 1 w2_md_nvt_resumed "${md_continued}")
  mqc_add_mpi_run(mqc_dynamics_whole 1 w2_md_nvt_whole "${md_continued}")
  set_tests_properties(${project_name}/mqc_dynamics_stop
                       PROPERTIES FIXTURES_SETUP md_restart)
  set_tests_properties(${project_name}/mqc_dynamics_continue
                       PROPERTIES FIXTURES_REQUIRED md_restart)

  # Two effective fragments, moving as rigid bodies: on one rank and two, and
  # stopped and continued. The first pins the conserved energy too, which began
  # at -0.00100497: a force or torque that is not the energy's would move it.
  set(md_efp
      "2 fragments, 9 degrees of freedom.* 50\\.00 +-0\\.0065426[0-9] +388\\.5[0-9] +-0\\.0010055[0-9].*Total processing time"
  )
  mqc_add_mpi_run(mqc_dynamics_efp_one_rank 1 w2_md_efp_nve "${md_efp}")
  mqc_add_mpi_run(mqc_dynamics_efp_mpi 2 w2_md_efp_nve "${md_efp}")
  set(md_efp_continued
      " 20\\.00 +-0\\.0062940[0-9] +572\\.0[0-9] +0\\.0004172[0-9].*Total processing time"
  )
  mqc_add_mpi_run(mqc_dynamics_efp_stop 1 w2_md_efp_first
                  "Dynamics stopped at step 10.*Total processing time")
  mqc_add_mpi_run(mqc_dynamics_efp_continue 1 w2_md_efp_resumed
                  "${md_efp_continued}")
  mqc_add_mpi_run(mqc_dynamics_efp_whole 1 w2_md_efp_whole
                  "${md_efp_continued}")
  set_tests_properties(${project_name}/mqc_dynamics_efp_stop
                       PROPERTIES FIXTURES_SETUP md_efp_restart)
  set_tests_properties(${project_name}/mqc_dynamics_efp_continue
                       PROPERTIES FIXTURES_REQUIRED md_efp_restart)

  # The same for a periodic cell that changes size, whose fragments are chosen
  # again on the way: on one rank and two under stochastic cell rescaling, then
  # stopped and continued under Nose-Hoover chains and an MTTK piston. That run
  # is hot, so that the fragments chosen again at the step it stops on are
  # different ones.
  set(md_npt
      " 5\\.00 +-299\\.82603[0-9]+ +399\\.6.*volume +527\\.41.*Total processing time"
  )
  mqc_add_mpi_run(mqc_dynamics_npt_one_rank 1 w4_md_npt "${md_npt}")
  mqc_add_mpi_run(mqc_dynamics_npt_mpi 2 w4_md_npt "${md_npt}")
  set(md_mttk
      " 5\\.00 +-299\\.82947[0-9]+ +1509\\.0.*volume +602\\.94.*Total processing time"
  )
  mqc_add_mpi_run(mqc_dynamics_mttk_stop 1 w4_md_mttk_first
                  "Dynamics stopped at step 5.*Total processing time")
  mqc_add_mpi_run(mqc_dynamics_mttk_continue 2 w4_md_mttk_resumed "${md_mttk}")
  mqc_add_mpi_run(mqc_dynamics_mttk_whole 1 w4_md_mttk_whole "${md_mttk}")
  set_tests_properties(${project_name}/mqc_dynamics_mttk_stop
                       PROPERTIES FIXTURES_SETUP mttk_restart)
  set_tests_properties(${project_name}/mqc_dynamics_mttk_continue
                       PROPERTIES FIXTURES_REQUIRED mttk_restart)
  # A barostat that takes the cell below twice the cutoff, and at constant
  # volume two waters that come to reach each other on both sides
  mqc_add_mpi_run(mqc_dynamics_squeezed 1 w4_md_squeezed
                  "more than half the width of the cell.*Total processing time")
  mqc_add_mpi_run(
    mqc_dynamics_two_copies 1 w4_md_two_copies
    "within the dimer cutoff of each other in two.*Total processing time")
  # Refused on every rank, and before the workers wait for a geometry.
  mqc_add_mpi_run(mqc_dynamics_barostat_vacuum 2 w4_md_barostat_vacuum
                  "barostat needs a periodic system")

  if(MQC_ENABLE_DLFIND)
    set(converged "Optimization converged.*Final energy: ")
    set(minimum "no imaginary frequencies: this is a minimum")
    set(finished "Total processing time")
    set(dimer_done "${converged}-149\\.941237.*${minimum}.*${finished}")
    set(water_done "${converged}-74\\.965901.*${minimum}.*${finished}")
    set(trimer_done "${converged}-224\\.90775.*${finished}")
    mqc_add_mpi_run(mqc_optimize_one_rank 1 w2_dimer_opt_hess_end
                    "${dimer_done}")
    mqc_add_mpi_run(mqc_optimize_mpi 2 w2_dimer_opt_hess_end "${dimer_done}")
    mqc_add_mpi_run(mqc_optimize_mpi_unfragmented 2 w1_opt_hess_end
                    "${water_done}")
    mqc_add_mpi_run(mqc_optimize_mpi_gmbe 2 w3_gmbe_opt "${trimer_done}")

    # The composite driver runs on threads. A second rank would have nothing to
    # do, so it is refused.
    mqc_add_mpi_run(
      mqc_composite_one_rank
      1
      w1_composite
      "analytic RI-MP2 Hessian.*Zero-point energy +0\\.020559[0-9]+.*${finished}"
    )
    mqc_add_mpi_run(mqc_composite_mpi_refused 2 w1_composite
                    "does not share its work between MPI ranks")
  endif()
endif()
