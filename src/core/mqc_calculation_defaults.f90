!! Centralized default values for calculation parameters
module mqc_calculation_defaults
   !! Compile-time constants for the values a deck gets when it names none,
   !! kept in one place so the serial and parallel paths cannot diverge.
   use pic_types, only: dp
   implicit none
   private

   ! =========================================================================
   ! Hessian / Finite Difference
   ! =========================================================================
   real(dp), parameter, public :: DEFAULT_DISPLACEMENT = 0.005_dp  !! Bohr
   ! TODO(mqc): the Angstrom equivalent given here read ~0.05, where 0.005 Bohr
   ! is 0.0026. `DEFAULT_FD_DISPLACEMENT` in `mqc_program_limits` is the same
   ! 0.005 Bohr declared a second time, correctly documented, and used by
   ! nothing.
   real(dp), parameter, public :: DEFAULT_TEMPERATURE = 298.15_dp  !! K (room temperature)
   real(dp), parameter, public :: DEFAULT_PRESSURE = 1.0_dp        !! atm (standard pressure)
   real(dp), parameter, public :: DEFAULT_RESPONSE_TOL = 1.0e-9_dp
   !! Largest residual at which an analytic Hessian's coupled-perturbed solve
   !! stops, on the orbital response scaled by the energy denominators. The
   !! Hessian is linear in that response, so its error tracks this number.
   integer, parameter, public :: DEFAULT_RESPONSE_MAX_ITER = 50
   !! Krylov cycles the solve may take before it reports non-convergence.

   ! =========================================================================
   ! Self-consistent fields that are differenced
   ! =========================================================================
   real(dp), parameter, public :: DIFFERENCED_SCF_ENERGY_TOL = 1.0e-12_dp
   !! Energy change at which an SCF whose result is differenced stops.
   real(dp), parameter, public :: DIFFERENCED_SCF_DENSITY_TOL = 1.0e-10_dp
   !! Density change at which it stops.
   real(dp), parameter, public :: DIFFERENCED_SCF_GRADIENT_TOL = 1.0e-10_dp
   !! Orbital gradient at which it stops. Far tighter than an energy needs: a
   !! finite difference divides the noise by the step, and 1e-8 left
   !! polarizability derivatives 3e-6 off.

   ! =========================================================================
   ! Response properties
   ! =========================================================================
   real(dp), parameter, public :: PROPERTY_RESPONSE_TOL = 1.0e-10_dp
   !! Largest residual at which a property's coupled-perturbed solve stops:
   !! shieldings, spin-spin couplings, polarizability derivatives. Tighter
   !! than `DEFAULT_RESPONSE_TOL` and not a deck setting.

   ! =========================================================================
   ! Excited states
   ! =========================================================================
   real(dp), parameter, public :: DEFAULT_EXCITED_TOL = 1.0e-6_dp
   !! Residual at which the linear-response eigensolver accepts an excitation.
   !!
   !! Looser than the Hessian's response solve because the answer is an
   !! eigenvalue rather than a quantity the response propagates linearly into,
   !! and because the exchange-correlation quadrature underneath it carries its
   !! own error well above this for any grid a production run uses.
   real(dp), parameter, public :: MIN_EXCITED_TOL = 1.0e-8_dp
   !! The tightest residual a deck may ask of that solver.
   !!
   !! Below roughly 1e-7 the reference implementations stop converging at all
   !! on a real grid, so a tighter request does not buy accuracy -- it buys
   !! iterations that never terminate. Refused in the reader by name rather
   !! than silently clamped, so a deck that asked for 1e-12 is told the number
   !! it asked for does not exist.
   integer, parameter, public :: DEFAULT_EXCITED_MAX_ITER = 100
   !! Davidson cycles the excitation solver may take before it gives up.
   integer, parameter, public :: DEFAULT_EXCITED_BATCH = 12
   !! Trial vectors contracted against one pass over the integrals.
   !!
   !! The same machine trade-off `DEFAULT_RESPONSE_BATCH` describes, and the
   !! same number today, but its own constant: the two solves batch different
   !! objects over different iteration counts, so retuning the
   !! frequency-dependent response for a machine must not silently retune the
   !! excitation solver with it.

   integer, parameter, public :: N_COUPLING_TERMS = 4
   !! Ramsey's four contributions to an indirect nuclear spin-spin coupling.
   integer, parameter, public :: COUPLING_FC = 1
   !! Fermi contact: a nuclear moment against the electron spin density at
   !! the nucleus.
   integer, parameter, public :: COUPLING_SD = 2
   !! Spin dipole: a nuclear moment against the electron spins around it.
   integer, parameter, public :: COUPLING_PSO = 3
   !! Paramagnetic spin-orbit: the orbital current one nuclear moment drives,
   !! felt by the other. Second order, an imaginary response.
   integer, parameter, public :: COUPLING_DSO = 4
   !! Diamagnetic spin-orbit: the same pair of moments against the
   !! unperturbed density. First order, an expectation value.
   character(len=24), parameter, public :: COUPLING_TERM_NAMES(N_COUPLING_TERMS) = &
                                           [character(len=24) :: "fermi_contact", &
                                                                  "spin_dipole", "paramagnetic_spin_orbit", &
                                                                  "diamagnetic_spin_orbit"]
   !! As the output file and `properties.spin_spin_coupling.terms` spell them.

   integer, parameter, public :: STATE_SPIN_UNKNOWN = 0
   !! The spin of an excited state was not assigned, by whatever produced it.
   !! Not a claim about the state.
   integer, parameter, public :: STATE_SPIN_SINGLET = 1
   !! Spin-conserving excitation out of a closed shell.
   integer, parameter, public :: STATE_SPIN_TRIPLET = 3
   !! Spin-flipped excitation out of a closed shell. Numbered as the spin
   !! multiplicity 2S+1, so the code reads as the thing it names.
   integer, parameter, public :: STATE_SPIN_SPIN_FLIP = -2
   !! A spin-flip state: one alpha electron of a high-spin reference moved to
   !! a beta orbital. Its multiplicity is not known from how it was made --
   !! some such states are singlets, one is a component of the reference's
   !! own multiplet, others are mixtures -- so it travels with an `<S^2>`
   !! and is labelled by its construction.
   integer, parameter, public :: STATE_SPIN_UNRESTRICTED = -1
   !! An excitation of an unrestricted reference, which is not a spin
   !! eigenstate and so has no multiplicity to report.
   !!
   !! **Negative on purpose.** The two codes above are the multiplicities
   !! they name, and this one is not a multiplicity at all -- a root of an
   !! unrestricted response operator is a mixture, and any positive number
   !! here would be read as the spin it was not. It is distinct from
   !! `STATE_SPIN_UNKNOWN`, which says nothing was assigned; this says the
   !! assignment does not exist.
   !!
   !! These four live here, beside the excitation solver's other constants,
   !! rather than in `mqc_result_types` where the container that carries them
   !! is: a backend has to write the label, and `mqc_result_types` pulls in
   !! `pic_mpi_lib` for the transfer of a result. Only the bridge should be
   !! carrying that. `mqc_result_types` re-exports them, so a consumer of
   !! `calculation_result_t%state_spin` still finds them where the field is.

   real(dp), parameter, public :: DEFAULT_STABILITY_TOL = 1.0e-6_dp
   !! Root-mean-square residual at which a wavefunction stability analysis
   !! accepts its lowest orbital-rotation eigenpair. Looser than the response
   !! solve above on purpose: that one's answer is a Hessian and the error
   !! propagates into it, while this one's answer is the *sign* of an
   !! eigenvalue, and every iteration spent tightening it is a Fock build.
   integer, parameter, public :: DEFAULT_STABILITY_MAX_ITER = 100
   !! Davidson iterations the stability analysis may take before it reports
   !! non-convergence.

   integer, parameter, public :: DEFAULT_COSX_GRID = 2
   !! Level of the chain-of-spheres exchange grids, 1 (smallest) to 3, when a
   !! deck does not say. Here and not in the backend so the deck reader, which
   !! is built without it, and the exchange kernel share one value.

   real(dp), parameter, public :: DEFAULT_GDM_START = 1.0e-1_dp
   !! Commutator below which geometric direct minimisation takes over from
   !! DIIS, as `max|FDS - SDF|` in the orthogonal basis. Ten times looser than
   !! the second-order SCF's: the stalls this is for sit between 1e-2 and 1e-1,
   !! and a quasi-Newton step that only ever accepts a decrease tolerates a
   !! worse starting point than a Newton step does. terco's default, so a deck
   !! behaves the same on either backend.

   real(dp), parameter, public :: DEFAULT_GDM_MAX_ROTATION = 0.2_dp
   !! Largest element of the orbital rotation of one direct-minimisation step,
   !! radians. A step that overshoots is rejected and retried at half the
   !! scale, so this bounds the first attempt and not the method.

   real(dp), parameter, public :: DEFAULT_SOSCF_START = 1.0e-2_dp
   !! Commutator below which a second-order SCF stops extrapolating and starts
   !! taking Newton steps, as `max|FDS - SDF|` in the orthogonal basis.
   !!
   !! **The switch is what makes the method robust, so the threshold is not a
   !! formality.** A Newton step from a poor density diverges: the quadratic
   !! model is only a model near the point it was built at, and an initial
   !! guess is not near the solution. 1e-2 is comfortably inside the basin on
   !! the systems this was measured on and still early enough that the
   !! second-order phase has iterations left to be worth anything. Raising it
   !! hands Newton a worse starting point; lowering it spends DIIS iterations
   !! the Newton steps would have done in fewer.

   ! =========================================================================
   ! SCF
   ! =========================================================================
   integer, parameter, public :: DEFAULT_SCF_MAXITER = 100
   real(dp), parameter, public :: DEFAULT_SCF_CONV = 1.0e-9_dp
   !! Convergence threshold a deck gets when it does not name
   !! `keywords.scf.tolerance`.
   real(dp), parameter, public :: DEFAULT_SCF_DENSITY_CONV = 1.0e-6_dp
   !! Density convergence a deck gets when it does not say.
   integer, parameter, public :: DEFAULT_RESPONSE_BATCH = 12
   !! Densities contracted against one pass over the integrals in the
   !! frequency-dependent response.
   !!
   !! A machine number, not a physical one: a pass evaluates the same quartets
   !! whatever it contracts against them, so wide batches amortise the
   !! integrals, while each thread scatters into an accumulator that grows with
   !! the batch and with the square of the basis. Where the accumulator starts
   !! to win back depends on the cache, which is why
   !! `keywords.efp.response_batch` exists rather than a second guess.
   logical, parameter, public :: DEFAULT_USE_DIIS = .true.

   ! =========================================================================
   ! AIMD
   ! =========================================================================
   real(dp), parameter, public :: DEFAULT_AIMD_DT = 1.0_dp         !! fs
   integer, parameter, public :: DEFAULT_AIMD_NSTEPS = 0
   real(dp), parameter, public :: DEFAULT_AIMD_TEMPERATURE = 300.0_dp  !! K
   integer, parameter, public :: DEFAULT_AIMD_OUTPUT_FREQ = 1
   integer, parameter, public :: DEFAULT_AIMD_RESTART_FREQ = 1
   !! Every step: the file is small next to a gradient, and a fragment that
   !! fails ends the program before the last step can be saved.
   integer, parameter, public :: DEFAULT_AIMD_SEED = 1
   !! Fixed, so that a deck run twice is the same trajectory.
   real(dp), parameter, public :: DEFAULT_AIMD_RELAXATION_TIME = 100.0_dp  !! fs
   integer, parameter, public :: DEFAULT_AIMD_CHAIN_LENGTH = 3
   real(dp), parameter, public :: DEFAULT_AIMD_PRESSURE = 1.0_dp           !! bar
   real(dp), parameter, public :: DEFAULT_AIMD_BAROSTAT_TIME = 500.0_dp    !! fs
   real(dp), parameter, public :: DEFAULT_AIMD_COMPRESSIBILITY = 4.5e-5_dp
   !! 1/bar, that of water at room temperature. It sets how fast the volume
   !! moves and not where it settles, so its order of magnitude is enough.
   real(dp), parameter, public :: DEFAULT_AIMD_CONFINEMENT = 1.0_dp        !! kcal/mol/Angstrom^2

   ! =========================================================================
   ! Geometry optimization
   ! =========================================================================
   integer, parameter, public :: DEFAULT_OPT_MAX_STEPS = 100

   real(dp), parameter, public :: DEFAULT_OPT_GRADIENT_TOLERANCE = 4.5e-4_dp
   !! Convergence on the largest gradient component, Hartree/Bohr. DL-FIND's
   !! own default, restated here so a deck that never mentions it still gets a
   !! number this program can print.

   real(dp), parameter, public :: DEFAULT_OPT_ENERGY_TOLERANCE = -1.0_dp
   !! Negative means "leave the engine's own default alone", which is what the
   !! settings below it use: the step cap and the curvature history depend on
   !! the coordinate system, so DL-FIND chooses them.
   real(dp), parameter, public :: DEFAULT_OPT_MAX_STEP = -1.0_dp
   integer, parameter, public :: DEFAULT_OPT_LBFGS_MEMORY = -1
   integer, parameter, public :: DEFAULT_OPT_PRINT_LEVEL = -1
   ! DL-FIND's own two values, written here because the convergence report
   ! rebuilds the objective they enter and has to use what the engine used.
   real(dp), parameter, public :: DEFAULT_CONICAL_PENALTY_STRENGTH = 5.0_dp
      !! 1/(kcal/mol)
   real(dp), parameter, public :: DEFAULT_CONICAL_PENALTY_WIDTH = 5.0_dp
      !! kcal/mol
   real(dp), parameter, public :: DEFAULT_CONICAL_GAP_TOLERANCE = 1.0e-3_dp
      !! Hartree. The penalty function's own residual gap, about 1e-4 Hartree at
      !! the default strength, passes; an avoided crossing does not.

   ! =========================================================================
   ! EFP / MAKEFP
   ! =========================================================================
   real(dp), parameter, public :: DEFAULT_VDW_SCALE = 0.7_dp
   !! Innermost layer of the EFP screening grid, as a fraction of a van der
   !! Waals radius. GAMESS's `VDWSCL`.
   !!
   !! The grid takes the scale the potential was built with, so the `VDWSCL`
   !! the SCREEN header reports is the one the fit was made against.

   real(dp), parameter, public :: DEFAULT_DYNAMIC_TOL = 1.0e-7_dp
   !! What the frequency-dependent response solve converges its residual to,
   !! relative to the right-hand side, when a deck does not name a tolerance.
   !!
   !! **The largest cheap lever on that solve.** Every iteration is four passes
   !! over the integrals, so the iteration count is the cost and this sets the
   !! count. The EFMO literature runs the equivalent CPHF and TDHF solves at
   !! `5e-5` -- Sattasathuchana et al., JCTC 20, 2445 (2024) -- for an error of
   !! about `3e-6` Hartree in the total interaction energy.
   !!
   !! Left at `1e-7` because what a potential built here does to an interaction
   !! energy has not been measured. `keywords.efp.dynamic_tolerance` is the one
   !! EFP key that changes the numbers a potential reports rather than only how
   !! they are arrived at.

   integer, parameter, public :: DEFAULT_DYNAMIC_MAXITER = 200
   !! Iterations that solve gets before it gives up, per system.

   integer, parameter, public :: EFP_RESPONSE_AUTO = 0
   !! How the frequency-dependent response is obtained: `keywords.efp.response`.
   !!
   !! `auto` builds `(A+B)` and `(A-B)` and factorises them, unless three
   !! `n_ov^2` matrices would pass `DENSE_OPERATOR_LIMIT`, and iterates
   !! matrix-free when they would. `dense` builds the operator however large it
   !! is and `matrix_free` never builds it however small; the crossover is a
   !! statement about memory rather than wall clock, and the two routes solve
   !! the same equations.
   integer, parameter, public :: EFP_RESPONSE_DENSE = 1
   integer, parameter, public :: EFP_RESPONSE_MATRIX_FREE = 2

   integer, parameter, public :: HESSIAN_METHOD_ANALYTIC = 0
   !! How a Hessian is obtained: `keywords.hessian.method`.
   !!
   !! `analytic` takes the analytic Hessian where the method has one and
   !! otherwise differences analytic gradients. `semi_numerical` skips every
   !! analytic Hessian and differences gradients. `numerical` differences
   !! energies alone, so it needs neither an analytic Hessian nor a gradient.
   integer, parameter, public :: HESSIAN_METHOD_SEMI_NUMERICAL = 1
   integer, parameter, public :: HESSIAN_METHOD_NUMERICAL = 2

   integer, parameter, public :: RAMAN_METHOD_ANALYTIC = 0
   !! How the polarizability's Cartesian derivatives are obtained:
   !! `properties.raman.method`.
   !!
   !! `analytic` differences nothing and is Hartree-Fock only; a Kohn-Sham
   !! reference takes `field` in its place. `field` differences the analytic
   !! gradient over electric fields. `displacements` differences the
   !! polarizability over nuclear positions.
   integer, parameter, public :: RAMAN_METHOD_FIELD = 1
   integer, parameter, public :: RAMAN_METHOD_DISPLACEMENTS = 2

   ! =========================================================================
   ! XTB
   ! =========================================================================
   real(dp), parameter, public :: DEFAULT_XTB_ACCURACY = 0.01_dp
   integer, parameter, public :: DEFAULT_CPCM_NANG = 110
   real(dp), parameter, public :: DEFAULT_CPCM_RSCALE = 1.0_dp

   integer, parameter, public :: DEFAULT_PCM_NANG = 302
   !! Angular points per atom on a continuum cavity, for the ab initio PCM.
   !!
   !! 302, matching what PySCF and most codes use for a cavity. A continuum
   !! surface is a two-dimensional integral of a function with a cusp where
   !! spheres intersect, so it is not the easy quadrature it looks like: at 110
   !! points per atom the dielectric energy comes out 21% short.

   real(dp), parameter, public :: DEFAULT_PCM_RSCALE = 1.2_dp
   !! Cavity radius scaling. See `mqc_pcm_radii` for why 1.2 and not 1.0.

   real(dp), parameter, public :: DEFAULT_PCM_ZETA = 2.0_dp
   !! Prefactor of the Gaussian switching exponent on a smooth cavity.
   !!
   !! Used as zeta_i = zeta * sqrt(n_angular) / R_i, since the exponent has to
   !! scale with the spacing between surface points, which on a sphere of radius
   !! R carrying n points goes as R/sqrt(n).
   !!
   !! **Calibrated, not derived.** Lange and Herbert [JCP 133, 244111 (2010)]
   !! fit 4.9 for Lebedev cavities, but cuEST takes the exponents themselves
   !! rather than a prefactor and its convention is undocumented, so this number
   !! absorbs whatever that definition is. Treat it as an empirical constant of
   !! this interface rather than a physical one.

   ! =========================================================================
   ! Fragmentation
   ! =========================================================================
   integer, parameter, public :: DEFAULT_FRAG_LEVEL = 1
   integer, parameter, public :: DEFAULT_MAX_INTERSECTION = 999

   ! Fragment type identifiers for MPI communication
   integer, parameter, public :: FRAGMENT_TYPE_MONOMERS = 0  !! Fragment specified by monomer indices (MBE)
   integer, parameter, public :: FRAGMENT_TYPE_ATOMS = 1     !! Fragment specified by atom list (GMBE/PIE)

   integer, parameter, public :: DISP_WHOLE_FRAGMENT = huge(0)
   !! Displacement code carried by every work task.
   !!
   !! DISP_WHOLE_FRAGMENT means "run the requested calc_type on the fragment as
   !! it stands", which is every energy/gradient run and an analytic Hessian.
   !! Any other value marks a task from a flattened Hessian queue: 0 is the
   !! undisplaced reference point and +/-k displaces coordinate k
   !! forward/backward (see `build_hessian_task_table`).

   integer, parameter, public :: TASK_WHOLE = -1
   !! In the place of an atom count, for a fragment or PIE term that a Hessian
   !! queue holds as one task and not as `6*n_atoms + 1` displacements.

end module mqc_calculation_defaults
