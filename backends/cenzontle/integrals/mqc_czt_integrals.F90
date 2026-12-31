!! Gaussian integrals on the CPU, through libcint
module mqc_czt_integrals
   !! Packs a molecule and its basis into libcint's arrays, and hands back the
   !! matrices an SCF needs: overlap, core Hamiltonian, and the two-electron
   !! integrals.
   !!
   !! Two of libcint's conventions are worth knowing before reading the packing,
   !! because both fail quietly:
   !!
   !!   * **Contraction coefficients must arrive pre-multiplied by each
   !!     primitive's normalisation.** libcint does not apply it. Without it
   !!     every integral is wrong by a constant per shell, nothing errors, and
   !!     the symptom is an overlap diagonal that is not 1.
   !!   * **The slot constants from `libcint_fortran` are already 1-based.**
   !!     The C header's are 0-based and the Fortran interface converts them;
   !!     adding one again writes into the neighbouring slot and leaves the
   !!     real one uninitialised, which surfaces as a crash inside libcint.
   !!
   !! `eris` holds all n^4 integrals in core, which suits a reference
   !! calculation and nothing larger. Direct and density-fitted assembly live in
   !! `mqc_czt_direct` and in `build_df_tensor` below.
   use pic_types, only: dp
   use pic_io, only: to_char
   use mqc_nuclear_repulsion, only: nuclear_repulsion
   use pic_blas_interfaces, only: pic_gemm, pic_gemv, pic_trsm
   use pic_logger, only: logger => global_logger
   use mqc_program_limits, only: DF_AUX_CHUNK, DF_METRIC_PANEL_BYTES, DF_PAIR_SCREEN, ERI_PACKED_SCREEN
   use mqc_timing, only: timing_report_t
   use mqc_error, only: error_t, ERROR_VALIDATION
   use mqc_cgto, only: molecular_basis_type, atomic_basis_type
   use mqc_ecp, only: molecular_ecp_type, ecp_shell_type
   use mqc_czt_ecp, only: ecp_matrix, ECP_MAX_RADIAL_POWER
   use mqc_json_ecp_reader, only: build_molecular_ecp_json
   use mqc_basis_utils, only: find_basis_file
   use mqc_elements, only: element_number_to_symbol
   use mqc_physical_constants, only: PI
   use mqc_json_basis_reader, only: build_molecular_basis_json, check_basis_has_its_ecp
   use pic_lapack_interfaces, only: pic_syevd, pic_potrf
   use libcint_fortran, only: libcint_1e_ovlp_sph, libcint_1e_kin_sph, &
                              libcint_3c2e_sph, libcint_2c2e_sph, &
                              libcint_1e_nuc_sph, libcint_2e_sph, &
                              libcint_2e_ip1_sph, libcint_2e_ip1_cart, &
                              libcint_cgto_sph, libcint_tot_cgto_sph, &
                              libcint_1e_ovlp_cart, libcint_1e_kin_cart, &
                              libcint_3c2e_cart, libcint_2c2e_cart, &
                              libcint_1e_nuc_cart, libcint_2e_cart, &
                              libcint_cgto_cart, libcint_tot_cgto_cart, &
                              libcint_2e_sph_optimizer, libcint_2e_cart_optimizer, &
                              libcint_3c2e_sph_optimizer, libcint_3c2e_cart_optimizer, &
                              libcint_2c2e_sph_optimizer, libcint_2c2e_cart_optimizer, &
                              libcint_gto_norm, libcint_del_optimizer, &
                              LIBCINT_PTR_RANGE_OMEGA, &
                              LIBCINT_ATM_SLOTS, LIBCINT_BAS_SLOTS, &
                              LIBCINT_CHARGE_OF, LIBCINT_PTR_COORD, &
                              LIBCINT_ATOM_OF, LIBCINT_ANG_OF, LIBCINT_NPRIM_OF, &
                              LIBCINT_NCTR_OF, LIBCINT_PTR_EXP, LIBCINT_PTR_COEFF, &
                              LIBCINT_PTR_ENV_START, LIBCINT_KAPPA_OF
   use libcint_fortran, only: libcint_2e_rotaxis_sph, libcint_2e_rotaxis_cart, &
                              libcint_rotaxis_supported, &
                              libcint_2e_hgp_sph, libcint_2e_hgp_cart, &
                              libcint_hgp_supported, &
                              libcint_pairs_t, libcint_pairs_init, &
                              libcint_2e_hgp_pairs_sph, libcint_2e_hgp_pairs_cart, &
                              libcint_2e_ip1_rotaxis_sph, libcint_2e_ip1_rotaxis_cart, &
                              libcint_rotaxis_grad_supported, &
                              libcint_2e_ip1_hgp_sph, libcint_2e_ip1_hgp_cart, &
                              libcint_hgp_grad_supported
   use, intrinsic :: iso_c_binding, only: c_ptr, c_null_ptr
   implicit none
   private

   integer, parameter :: KAPPA_SP_SHELL = 64
      !! What libfint reads in KAPPA_OF to mean "this shell holds s and p".
      !!
      !! A wire-format constant, defined at libfint's `src/cint_bas.f90:61`; if
      !! that number moves, this is the other end of the agreement. KAPPA_OF is
      !! the relativistic kappa, which a non-relativistic shell leaves at zero,
      !! and that is what frees the slot. Only libfint reads a 64 there as
      !! this marker; libcint would take it for a real kappa.

   real(dp), parameter :: FIT_METRIC_THRESHOLD = 1.0e-10_dp
      !! Eigenvalues of the auxiliary metric at or below this are dropped by
      !! `metric_inverse_sqrt`. One constant, so the fit and the derivative of the
      !! fit (`-J^-1 dJ J^-1`, exact only when nothing is dropped) cannot disagree
      !! about which modes survive.
   integer, parameter, public :: ERI_PATH_RYS = 1
      !! Every four-centre quartet through the Rys path, `libcint_2e_*`.
   integer, parameter, public :: ERI_PATH_ROTAXIS = 2
      !! Quartets of shells up to `ROTAXIS_MAX_L` through the rotated-axis
      !! McMurchie-Davidson path, `libcint_2e_rotaxis_*`; anything above
      !! stays on Rys, which is the only path that has it.
   integer, parameter, public :: ROTAXIS_MAX_L = 1
      !! The highest angular momentum sent down the rotated-axis path: s, p
      !! and L, which is also all libfint's kernels cover. A d set was
      !! generated once and measured on a 123-atom silica slice in 6-31G* at
      !! 16 threads: 2.5x what Rys costs for the same quartets (118 s against
      !! 47 s per Fock build), against 0.63x for the s/p/L classes, so it was
      !! dropped. May never exceed what `rotaxis_supported` covers, which
      !! `test_mqc_czt_direct` checks; if the kernels grow, raise this.
   integer, parameter, public :: ERI_PATH_HGP = 3
      !! Quartets of shells up to `HGP_MAX_L` through the Obara-Saika path
      !! with the Head-Gordon-Pople contract-then-transfer split,
      !! `libcint_2e_hgp_*`; anything above stays on Rys.
   integer, parameter, public :: ERI_PATH_HYBRID = 4
      !! The fastest path for each quartet: Head-Gordon-Pople up to d, Rys
      !! above. Gradients also take the rotated-axis path, see `HYBRID_ROTAXIS_MIN_PAIR`.
   integer, parameter, public :: HGP_MAX_L = 2
      !! The highest angular momentum sent down the Head-Gordon-Pople path:
      !! s, p, L and d, which is what libfint's kernels cover. Held to
      !! `hgp_supported` by `test_mqc_czt_direct`, the same way `ROTAXIS_MAX_L`
      !! is.
   integer, protected, public :: eri_path = ERI_PATH_HYBRID
      !! Which path `two_electron_block` takes, for the whole run. Set once
      !! by `set_eri_path`, before any quartet is evaluated, and read from
      !! inside the threaded quartet loops after; never written there.

   integer, parameter, public :: HYBRID_ROTAXIS_MIN_PAIR = 2
      !! Primitives in a bra pair below which the hybrid gradient does not take
      !! the rotated-axis path
      !!
      !! The rotated frame moves component work out one loop level, which is
      !! worth `43 n^2 + 549 n` against Head-Gordon-Pople's `402 n^2` for `n`
      !! primitive pairs a side -- so it wins from two up and loses at one,
      !! crossing near 1.5. libfint measured the gradient there, microseconds
      !! per quartet over s and p shells:
      !!
      !!     prims   rys     rotaxis   hgp      rot/rys
      !!       1       2.27     3.13     2.20     0.72
      !!       2      13.23     6.57    10.23     2.01
      !!       3      58.68    17.80    40.96     3.30
      !!       6     893.68   186.67   588.27     4.79
      !!
      !! Choosing on angular momentum alone made `hybrid` the *worst* of the
      !! three on adenine/6-311G -- 0.87x Rys -- since that basis carries
      !! single-primitive L shells the rotated-axis path cannot amortise.
      !! At one primitive neither specialised path is worth much (HGP 1.03x Rys,
      !! rotated-axis 0.72x), so the rule is to leave that case alone rather
      !! than to win it.
      !!
      !! The quantity is the *pair* product `nprim_i * nprim_j`, not a per-shell
      !! count, and only the bra pair: the derivative is on the first centre, so
      !! it is the bra whose work the frame moves.
   integer, parameter, public :: GRAD_KINDS = 4
      !! How many shell kinds a gradient class is keyed on: s, p, L and d.
   integer, parameter, public :: GRAD_CODES = GRAD_KINDS**4
      !! Every ordered quartet of those kinds, which is what a gradient class
      !! is named by and therefore how many distinct answers
      !! `eri_grad_dispatch_t` can ever need.

   type, public :: eri_grad_dispatch_t
      !! Which gradient path each quartet of a given molecule may take
      !!
      !! **Why this exists rather than a bound on the angular momentum.** The
      !! energy paths cover every quartet up to `ROTAXIS_MAX_L`/`HGP_MAX_L`, so
      !! a comparison against four `ANG_OF` values answers them. The gradient
      !! sets do not: they are generated per *ordered* combination of shell
      !! kinds, so `(sp|pp)` can be present while `(ps|pp)` is absent, and only
      !! libfint knows which. Its `libcint_*_grad_supported` is the authority
      !! and copies the whole shell table on every call, which is unaffordable
      !! four loops deep.
      !!
      !! What makes the cache exact is that the predicate reads nothing but
      !! `ANG_OF` and `KAPPA_OF` of each shell -- that is, its kind -- so two
      !! quartets of the same four kinds always get the same answer. There are
      !! `GRAD_CODES` of those, so libfint is asked at most that many times per
      !! molecule instead of once per quartet.
      integer, allocatable :: kind(:)
         !! (nbas), 0-based kind of each shell, or -1 for f and above, which no
         !! gradient path covers. Indexed by 1-based shell, as `bas` is.
      integer, allocatable :: nprim(:)
         !! (nbas), primitives per shell, `NPRIM_OF`. What the hybrid keys on
         !! besides the kind: see `HYBRID_ROTAXIS_MIN_PAIR`.
      logical :: rotaxis(0:GRAD_CODES - 1) = .false.
         !! Whether the rotated-axis gradient covers each ordered kind code
      logical :: hgp(0:GRAD_CODES - 1) = .false.
         !! Whether the Head-Gordon-Pople gradient covers each ordered kind code
   contains
      procedure :: destroy => grad_dispatch_destroy
   end type eri_grad_dispatch_t

   public :: czt_molecule_t
   public :: build_eri_grad_dispatch
   public :: two_electron_ip1_block
   public :: rotaxis_grad_cached
   public :: hgp_grad_cached
   public :: rotaxis_grad_libfint
   public :: hgp_grad_libfint
   public :: set_eri_path
   public :: eri_path_name
   public :: quartet_on_rotaxis
   public :: rotaxis_libfint_covers
   public :: quartet_on_hgp
   public :: hgp_libfint_covers
   public :: build_czt_molecule
   public :: build_df_tensor
   public :: df_jfit_t
   public :: build_df_jfit
   public :: df_jfit_coulomb
   public :: build_sap_potential
   public :: build_df_mo_tensor
   public :: build_df_mo_block
   ! The one place that maps "is this basis Cartesian?" onto libcint's two sets
   ! of entry points; the direct Fock build needs the same mapping.
   public :: shell_dim
   public :: angular_form_name
   public :: pair_index
   ! The shell set a four-centre integral loop should run over, and the Schwarz
   ! bounds re-blocked to match it. Two copies of that choice would be two
   ! chances to hand a fused shell to a driver that cannot read one.
   public :: eri_shell_table_t
   public :: eri_shell_table
   public :: eri_pair_table
   public :: eri_cutoff
   public :: eri_schwarz_collapse
   public :: two_electron_block
   public :: two_electron_optimizer
   public :: ket_transformed_pairs
   public :: max_block   !! Functions in the biggest shell, for sizing a scratch block
   ! Where an atom's functions live, and what angular momentum each carries.
   ! Both follow from the packing order in `molecule_build`, so they belong
   ! beside it rather than being re-derived by whatever needs them.
   public :: atom_ao_blocks
   public :: build_df_shell_table
   public :: mixed_basis_overlap
   ! The undifferentiated three- and two-centre integrals, and the metric's
   ! inverse square root. The gradient needs all three, and needs the metric
   ! from the *same* eigenvalue threshold: a pseudo-inverse that kept different
   ! modes than the SCF's would not differentiate the energy the SCF converged.
   public :: three_centre
   public :: two_centre
   public :: aux_shell_bounds
   public :: screened_pair_list
   public :: fit_metric_factor
   public :: df_three_centre_optimizer
   public :: df_three_centre_block
   public :: metric_inverse_sqrt
   public :: FIT_METRIC_THRESHOLD
   public :: subshell_layout

   type :: df_jfit_t
      !! What a Coulomb-only density fit keeps instead of the fitted tensor B
      !!
      !! `J_mn = sum_PQ (mn|P) [J^-1]_PQ sum_ls (Q|ls) D_ls` needs the raw
      !! three-centre integrals and the metric's factor, and nothing else: B,
      !! which folds `J^-1/2` into every row, is only wanted by exchange. So
      !! the `(mn|Q) J^-1/2` transform is not done, and the integrals are kept
      !! for the unique orbital pairs of the kept shell pairs rather than for
      !! the full `nao^2` square.
      !!
      !! Rows are the functions `mu >= nu` of every shell pair `ish >= jsh`
      !! that passed the same Schwarz screen `three_centre` applies, pair after
      !! pair; within a pair, off-diagonal shell pairs are `di x dj` with `i`
      !! fastest, and a diagonal one holds `mu >= nu` only, column by column.
      integer :: nao = 0
      integer :: naux = 0
      integer :: nrow = 0                         !! Rows of `raw`
      integer :: npair = 0                        !! Shell pairs kept
      integer, allocatable :: pair_i(:)           !! Shell `ish` of each kept pair, 1-based
      integer, allocatable :: pair_j(:)           !! Shell `jsh <= ish`, 1-based
      integer, allocatable :: pair_row(:)         !! Row before the first one of each pair, 0-based
      integer, allocatable :: row_mu(:)           !! Function `mu` of each row, 1-based
      integer, allocatable :: row_nu(:)           !! Function `nu <= mu` of each row
      real(dp), allocatable :: raw(:, :)          !! `(mu nu | P)`, `(nrow, naux)`
      real(dp), allocatable :: factor(:, :)       !! The metric's factor, as `fit_metric_factor` returns it
      logical :: cholesky = .true.                !! True: `factor` is `U` with `J = U^T U`; else `J^(-1/2)`
   contains
      procedure :: bytes => df_jfit_bytes
   end type df_jfit_t

   type :: czt_molecule_t
      !! One molecule, packed the way libcint wants it
      integer :: natm = 0
      integer :: nbas = 0
      integer :: nao = 0
      logical :: cartesian = .false.
         !! Whether every integral over this molecule must use libcint's
         !! Cartesian entry points rather than its spherical ones. One value for
         !! the whole molecule, from the basis file's `function_type`: libcint
         !! chooses the form per call, so a d shell cannot be Cartesian while an
         !! f shell beside it is spherical. It changes `nao` -- six functions per
         !! d shell instead of five -- so anything sized from `nao` follows it
         !! and anything calling `_sph` directly does not.
      integer, allocatable :: atm(:, :)
      integer, allocatable :: bas(:, :)
      real(dp), allocatable :: env(:)
      integer, allocatable :: shell_offset(:)  !! First AO of each shell, 0-based
      ! The fused-sp view of the same shells: every consecutive s/p pair on
      ! shared exponents -- an L shell, which is what every Pople basis is
      ! written in -- collapsed to one `bas` entry that libfint's `int2e`
      ! evaluates in a single pass. Built by `build_sp_view`, and empty
      ! (`nbas_sp` zero) whenever the molecule has no L shell. The AO order of the view
      ! is the split order, so anything indexed by AO needs no map.
      integer :: nbas_sp = 0
      integer, allocatable :: bas_sp(:, :)
      real(dp), allocatable :: env_sp(:)
         !! The split `env` with the fused coefficient blocks appended, so the
         !! atom coordinate pointers in `atm` stay valid against either table
      integer, allocatable :: shell_offset_sp(:)  !! First AO per view shell, 0-based
      integer, allocatable :: sp_split_first(:)
         !! First split shell of each view shell, 1-based, with an (nbas_sp+1)
         !! sentinel -- the map `eri_schwarz_collapse` re-blocks bounds through
      real(dp), allocatable :: charges(:)      !! Nuclear charges, for repulsion
      integer, allocatable :: atomic_numbers(:)  !! The elements, whatever charge they present
      real(dp), allocatable :: coords(:, :)    !! (3, natm), Bohr

      ! ---- effective core potentials ------------------------------------
      integer :: necpbas = 0
         !! ECP shells, appended to `bas_with_ecp` after the orbital ones.
         !! Zero for a molecule with no ECP, which every consumer reads as
         !! "skip the term" rather than needing a separate flag.
      integer, allocatable :: bas_with_ecp(:, :)
         !! `bas` with the ECP rows appended, (BAS_SLOTS, nbas + necpbas).
         !!
         !! A second table rather than a longer `bas`, because `nbas` must stay
         !! the orbital count: an ECP row handed to `int1e_ovlp` would be read as
         !! a basis shell with a nonsense angular momentum. The two share `env`,
         !! so pointers in either remain valid against it.
      integer, allocatable :: core_electrons(:)
         !! Electrons each atom's ECP replaces, zero where there is none.
         !! `charges` and `atm(CHARGE_OF)` already have this subtracted; this
         !! is kept so the electron count can be reduced by the same amount,
         !! which is the fragment's job rather than the molecule's.

      ! ---- scalar relativity ---------------------------------------------
      real(dp), allocatable :: relativistic_hcore(:, :)
         !! (nao, nao), hartree. The sf-X2C-1e core Hamiltonian, set by
         !! `mqc_czt_x2c:apply_sfx2c1e`; while allocated, `core_hamiltonian`
         !! returns it in place of T + V. `kinetic` stays non-relativistic.
      real(dp), allocatable :: relativistic_kinetic(:, :)
         !! (nao, nao), hartree. The kinetic part of `relativistic_hcore`: the
         !! Dirac kinetic energy, rest energy removed, carried to the same
         !! two-component picture, so that `relativistic_hcore` less this is
         !! the nuclear attraction in that picture. Set with it, by
         !! `apply_sfx2c1e`. It tends to `kinetic` as the speed of light grows.
   contains
      procedure :: build => molecule_build
      procedure :: overlap => molecule_overlap
      procedure :: core_hamiltonian => molecule_core_hamiltonian
      procedure :: kinetic => molecule_kinetic
      procedure :: eris => molecule_eris
      procedure :: eris_packed => molecule_eris_packed
      procedure :: nuclear_repulsion => molecule_nuclear_repulsion
      procedure :: atom_subset => molecule_atom_subset
      procedure :: destroy => molecule_destroy
   end type czt_molecule_t

   type :: eri_shell_table_t
      !! The shell table a four-centre integral loop runs over
      !!
      !! Either the molecule's own shells or its fused-sp view, chosen once in
      !! `eri_shell_table` so a loop body cannot mix the two. Widths and offsets
      !! are carried explicitly, so a shell's dimension is a table lookup rather
      !! than a `cgto` call per quartet.
      integer :: nbas = 0
      integer :: block_max = 1                 !! Largest shell width, for buffers
      integer, allocatable :: bas(:, :)
      real(dp), allocatable :: env(:)
      integer, allocatable :: offs(:)          !! (nbas+1) first AO per shell, 0-based
      integer, allocatable :: dims(:)          !! (nbas) functions per shell
      type(libcint_pairs_t) :: pairs           !! Shell-pair data, once `eri_pair_table` ran
   end type eri_shell_table_t

   ! Slots 18 and 19 are PySCF's extension to libcint's env layout, inside the
   ! reserved region below PTR_ENV_START that libcint itself never writes;
   ! libfint follows the same convention, which is what lets an env built here
   ! be read by either. 0-based like every other slot number here, so both are
   ! used as `+ 1`.
   integer, parameter :: LIBCINT_AS_ECPBAS_OFFSET = 18  !! Where the ECP rows start, in `env`
   integer, parameter :: LIBCINT_AS_NECPBAS = 19        !! How many ECP rows there are

contains

   ! ---------------------------------------------------------------------------
   ! Convention routing
   !
   ! libcint spells the two angular conventions as two families of entry points
   ! -- cint2e_sph and cint2e_cart, and so on -- with identical signatures, and
   ! the choice is per call. These four functions are the only places it is made;
   ! everything else asks for "this molecule's" integrals.
   ! ---------------------------------------------------------------------------

   function shell_dim(cartesian, bas_id, bas) result(dim)
      !! How many functions one shell contributes, in the given convention
      !!
      !! Six for a Cartesian d shell against five for a spherical one, and the
      !! gap widens with l. The basis function count comes from here, so getting
      !! it wrong gives a consistent SCF over the wrong basis rather than a
      !! slightly wrong energy.
      logical, intent(in) :: cartesian
      integer, intent(in) :: bas_id      !! 0-based, as libcint counts
      integer, intent(in) :: bas(:, :)
      integer :: dim

      if (cartesian) then
         dim = libcint_cgto_cart(bas_id, bas)
      else
         dim = libcint_cgto_sph(bas_id, bas)
      end if
   end function shell_dim

   function total_shell_dim(cartesian, bas, nbas) result(ntot)
      !! Total basis functions over all shells, in the given convention
      logical, intent(in) :: cartesian
      integer, intent(in) :: bas(:, :)
      integer, intent(in) :: nbas
      integer :: ntot

      if (cartesian) then
         ntot = libcint_tot_cgto_cart(bas, nbas)
      else
         ntot = libcint_tot_cgto_sph(bas, nbas)
      end if
   end function total_shell_dim

   function two_electron_block(cartesian, buf, shls, atm, natm, bas, nbas, env, opt, pairs, &
                               cutoff) result(ret)
      !! One (ij|kl) shell quartet, in the given convention
      !!
      !! `buf` is assumed-shape where the libcint interface declares
      !! assumed-size. Callers pass a whole contiguous scratch array sized for
      !! the largest quartet, so the two are interchangeable here.
      logical, intent(in) :: cartesian
      real(dp), intent(out) :: buf(:)
      integer, intent(in) :: shls(4)
      integer, intent(in) :: atm(:, :)
      integer, intent(in) :: natm
      integer, intent(in) :: bas(:, :)
      integer, intent(in) :: nbas
      real(dp), intent(in) :: env(:)
      type(c_ptr), intent(in), optional :: opt
      type(libcint_pairs_t), intent(in), optional :: pairs
         !! From `eri_pair_table`, for the same `atm`, `bas` and `env`
      real(dp), intent(in), optional :: cutoff
         !! With `pairs`: primitive integrals below `exp(-cutoff)` are left out,
         !! see `eri_cutoff`
      integer :: ret

      if (present(pairs) .and. (eri_path == ERI_PATH_HYBRID .or. eri_path == ERI_PATH_HGP)) then
         if (quartet_on_hgp(shls, bas)) then
            if (cartesian) then
               ret = libcint_2e_hgp_pairs_cart(buf, shls, atm, natm, bas, nbas, env, pairs, cutoff)
            else
               ret = libcint_2e_hgp_pairs_sph(buf, shls, atm, natm, bas, nbas, env, pairs, cutoff)
            end if
            return
         end if
      end if

      ! The rotated-axis path covers shells up to `ROTAXIS_MAX_L` and
      ! error-stops on anything else rather than falling back, so the choice
      ! is made here, per quartet, from the angular momenta alone. It ignores
      ! `opt`.
      select case (eri_path)
      case (ERI_PATH_ROTAXIS)
         if (quartet_on_rotaxis(shls, bas)) then
            if (cartesian) then
               ret = libcint_2e_rotaxis_cart(buf, shls, atm, natm, bas, nbas, env)
            else
               ret = libcint_2e_rotaxis_sph(buf, shls, atm, natm, bas, nbas, env)
            end if
            return
         end if
      case (ERI_PATH_HGP)
         if (quartet_on_hgp(shls, bas)) then
            if (cartesian) then
               ret = libcint_2e_hgp_cart(buf, shls, atm, natm, bas, nbas, env)
            else
               ret = libcint_2e_hgp_sph(buf, shls, atm, natm, bas, nbas, env)
            end if
            return
         end if
      case (ERI_PATH_HYBRID)
         if (quartet_on_hgp(shls, bas)) then
            if (cartesian) then
               ret = libcint_2e_hgp_cart(buf, shls, atm, natm, bas, nbas, env)
            else
               ret = libcint_2e_hgp_sph(buf, shls, atm, natm, bas, nbas, env)
            end if
            return
         end if
      case default
         ! ERI_PATH_RYS, and any quartet the cases above declined: both fall
         ! through to the Rys call below rather than being handled here.
      end select
      if (cartesian) then
         if (present(opt)) then
            ret = libcint_2e_cart(buf, shls, atm, natm, bas, nbas, env, opt)
         else
            ret = libcint_2e_cart(buf, shls, atm, natm, bas, nbas, env)
         end if
      else
         if (present(opt)) then
            ret = libcint_2e_sph(buf, shls, atm, natm, bas, nbas, env, opt)
         else
            ret = libcint_2e_sph(buf, shls, atm, natm, bas, nbas, env)
         end if
      end if
   end function two_electron_block

   pure function quartet_on_rotaxis(shls, bas) result(covered)
      !! Whether every shell of a quartet is within `ROTAXIS_MAX_L`
      !!
      !! What the rotated-axis path covers. An L shell carries `ANG_OF` 1 in
      !! the fused view (`build_sp_view`), so the test is the same for it.
      !! `shls` is 0-based, as libcint counts.
      integer, intent(in) :: shls(4)
      integer, intent(in) :: bas(:, :)
      logical :: covered

      covered = all(bas(LIBCINT_ANG_OF, shls + 1) <= ROTAXIS_MAX_L)
   end function quartet_on_rotaxis

   subroutine grad_dispatch_destroy(this)
      !! Release the per-shell kind map
      class(eri_grad_dispatch_t), intent(inout) :: this

      if (allocated(this%kind)) deallocate (this%kind)
      if (allocated(this%nprim)) deallocate (this%nprim)
      this%rotaxis = .false.
      this%hgp = .false.
   end subroutine grad_dispatch_destroy

   pure function grad_shell_kind(bas, ish) result(kind)
      !! The kind libfint keys a gradient class on: s, p, L or d
      !!
      !! 0, 1, 2 and 3 for s, p, L and d, matching the order libfint builds its
      !! class code in, and -1 for f and above, which neither gradient path
      !! covers. An L shell reports `ANG_OF` 1 like a p shell and is told apart
      !! by `KAPPA_OF`, which is where `build_sp_view` writes `KAPPA_SP_SHELL`.
      !! `ish` is 1-based, as `bas` is.
      integer, intent(in) :: bas(:, :)
      integer, intent(in) :: ish
      integer :: kind

      if (bas(LIBCINT_KAPPA_OF, ish) == KAPPA_SP_SHELL) then
         kind = 2
         return
      end if
      select case (bas(LIBCINT_ANG_OF, ish))
      case (0)
         kind = 0
      case (1)
         kind = 1
      case (2)
         kind = 3
      case default
         kind = -1
      end select
   end function grad_shell_kind

   pure function grad_code(kinds) result(code)
      !! The four shell kinds of a quartet packed into one index
      !!
      !! Base `GRAD_KINDS` with the first shell most significant, so the code is
      !! ordered the way libfint's class names are. Callers must have checked
      !! that no kind is -1 first.
      integer, intent(in) :: kinds(4)
      integer :: code

      code = ((kinds(1)*GRAD_KINDS + kinds(2))*GRAD_KINDS + kinds(3))*GRAD_KINDS + kinds(4)
   end function grad_code

   subroutine build_eri_grad_dispatch(bas, nbas, disp)
      !! Ask libfint once per kind combination which gradient paths cover it
      !!
      !! Built once per molecule and read from inside the threaded quartet
      !! loops; see `eri_grad_dispatch_t` for why the per-quartet query cannot
      !! be used directly. A code whose kinds are not all present in this
      !! molecule is left false and never asked about, since no quartet can
      !! reach it.
      integer, intent(in) :: bas(:, :)
      integer, intent(in) :: nbas
      type(eri_grad_dispatch_t), intent(out) :: disp

      integer :: ish, k, code
      integer :: kinds(4), shls(4)
      integer :: witness(0:GRAD_KINDS - 1)

      allocate (disp%kind(nbas), disp%nprim(nbas))
      do ish = 1, nbas
         disp%kind(ish) = grad_shell_kind(bas, ish)
         disp%nprim(ish) = bas(LIBCINT_NPRIM_OF, ish)
      end do

      ! One shell of each kind the molecule actually has, to ask libfint with.
      ! Which shell does not matter: the predicate reads only its kind.
      witness = -1
      do ish = nbas, 1, -1
         if (disp%kind(ish) >= 0) witness(disp%kind(ish)) = ish - 1
      end do

      do code = 0, GRAD_CODES - 1
         k = code
         do ish = 4, 1, -1
            kinds(ish) = mod(k, GRAD_KINDS)
            k = k/GRAD_KINDS
         end do
         if (any(witness(kinds) < 0)) cycle
         shls = witness(kinds)
         disp%rotaxis(code) = libcint_rotaxis_grad_supported(shls, bas, nbas)
         disp%hgp(code) = libcint_hgp_grad_supported(shls, bas, nbas)
      end do
   end subroutine build_eri_grad_dispatch

   pure function rotaxis_grad_cached(disp, shls) result(covered)
      !! Whether the rotated-axis gradient covers a quartet, from the cache
      !!
      !! What the dispatch itself asks. `shls` is 0-based, as libcint counts.
      type(eri_grad_dispatch_t), intent(in) :: disp
      integer, intent(in) :: shls(4)
      logical :: covered

      integer :: kinds(4)

      kinds = disp%kind(shls + 1)
      if (any(kinds < 0)) then
         covered = .false.
         return
      end if
      covered = disp%rotaxis(grad_code(kinds))
   end function rotaxis_grad_cached

   pure function hgp_grad_cached(disp, shls) result(covered)
      !! Whether the Head-Gordon-Pople gradient covers a quartet, from the cache
      type(eri_grad_dispatch_t), intent(in) :: disp
      integer, intent(in) :: shls(4)
      logical :: covered

      integer :: kinds(4)

      kinds = disp%kind(shls + 1)
      if (any(kinds < 0)) then
         covered = .false.
         return
      end if
      covered = disp%hgp(grad_code(kinds))
   end function hgp_grad_cached

   function rotaxis_grad_libfint(shls, bas, nbas) result(covered)
      !! libfint's own answer, which the cache must reproduce exactly
      !!
      !! For the test that holds the two together; the dispatch never asks,
      !! since this copies the whole shell table per call.
      integer, intent(in) :: shls(4)
      integer, intent(in) :: bas(:, :)
      integer, intent(in) :: nbas
      logical :: covered

      covered = libcint_rotaxis_grad_supported(shls, bas, nbas)
   end function rotaxis_grad_libfint

   function hgp_grad_libfint(shls, bas, nbas) result(covered)
      !! libfint's own answer for the Head-Gordon-Pople gradient
      integer, intent(in) :: shls(4)
      integer, intent(in) :: bas(:, :)
      integer, intent(in) :: nbas
      logical :: covered

      covered = libcint_hgp_grad_supported(shls, bas, nbas)
   end function hgp_grad_libfint

   function two_electron_ip1_block(cartesian, buf, shls, atm, natm, bas, nbas, env, opt, disp) &
      result(have)
      !! One `(nabla i j|kl)` shell quartet, by whichever path `eri_path` chose
      !!
      !! The gradient twin of `two_electron_block`, and the one place any
      !! four-centre first derivative is evaluated. The centre differentiated is
      !! whichever shell the caller put in slot 0, and no path permutes the
      !! quartet internally, so a caller that walks the three surviving
      !! permutations itself keeps doing exactly that.
      !!
      !! `disp` is what says which specialised path may take a quartet; absent,
      !! every quartet goes to Rys. False means
      !! libfint found the quartet zero, as `libcint_2e_ip1_*` reports it.
      logical, intent(in) :: cartesian
      real(dp), intent(inout), contiguous :: buf(:)
      integer, intent(in) :: shls(4)
      integer, intent(in), contiguous :: atm(:, :)
      integer, intent(in) :: natm
      integer, intent(in), contiguous :: bas(:, :)
      integer, intent(in) :: nbas
      real(dp), intent(in), contiguous :: env(:)
      type(c_ptr), intent(in) :: opt
      type(eri_grad_dispatch_t), intent(in), optional :: disp
      logical :: have

      integer :: ret

      if (present(disp) .and. eri_path /= ERI_PATH_RYS) then
         select case (eri_path)
         case (ERI_PATH_ROTAXIS)
            if (rotaxis_grad_cached(disp, shls)) then
               have = ip1_rotaxis(cartesian, buf, shls, atm, natm, bas, nbas, env)
               return
            end if
         case (ERI_PATH_HGP)
            if (hgp_grad_cached(disp, shls)) then
               have = ip1_hgp(cartesian, buf, shls, atm, natm, bas, nbas, env)
               return
            end if
         case (ERI_PATH_HYBRID)
            ! Contraction first, angular momentum second -- unlike the energy
            ! dispatch, which has only the second. A thinly contracted bra pair
            ! never reaches the rotated-axis path, which is behind even Rys
            ! there; see `HYBRID_ROTAXIS_MIN_PAIR`.
            if (disp%nprim(shls(1) + 1)*disp%nprim(shls(2) + 1) >= HYBRID_ROTAXIS_MIN_PAIR) then
               if (rotaxis_grad_cached(disp, shls)) then
                  have = ip1_rotaxis(cartesian, buf, shls, atm, natm, bas, nbas, env)
                  return
               end if
            end if
            if (hgp_grad_cached(disp, shls)) then
               have = ip1_hgp(cartesian, buf, shls, atm, natm, bas, nbas, env)
               return
            end if
         case default
            ! Rys, and anything the cases above declined: both fall through to
            ! the Rys call below.
         end select
      end if
      if (cartesian) then
         ret = libcint_2e_ip1_cart(buf, shls, atm, natm, bas, nbas, env, opt)
      else
         ret = libcint_2e_ip1_sph(buf, shls, atm, natm, bas, nbas, env, opt)
      end if
      have = ret /= 0
   end function two_electron_ip1_block

   function ip1_rotaxis(cartesian, buf, shls, atm, natm, bas, nbas, env) result(have)
      !! The rotated-axis gradient quartet, in whichever angular form is in force
      logical, intent(in) :: cartesian
      real(dp), intent(inout), contiguous :: buf(:)
      integer, intent(in) :: shls(4)
      integer, intent(in), contiguous :: atm(:, :)
      integer, intent(in) :: natm
      integer, intent(in), contiguous :: bas(:, :)
      integer, intent(in) :: nbas
      real(dp), intent(in), contiguous :: env(:)
      logical :: have

      integer :: ret

      if (cartesian) then
         ret = libcint_2e_ip1_rotaxis_cart(buf, shls, atm, natm, bas, nbas, env)
      else
         ret = libcint_2e_ip1_rotaxis_sph(buf, shls, atm, natm, bas, nbas, env)
      end if
      have = ret /= 0
   end function ip1_rotaxis

   function ip1_hgp(cartesian, buf, shls, atm, natm, bas, nbas, env) result(have)
      !! The Head-Gordon-Pople gradient quartet, in whichever angular form is in force
      logical, intent(in) :: cartesian
      real(dp), intent(inout), contiguous :: buf(:)
      integer, intent(in) :: shls(4)
      integer, intent(in), contiguous :: atm(:, :)
      integer, intent(in) :: natm
      integer, intent(in), contiguous :: bas(:, :)
      integer, intent(in) :: nbas
      real(dp), intent(in), contiguous :: env(:)
      logical :: have

      integer :: ret

      if (cartesian) then
         ret = libcint_2e_ip1_hgp_cart(buf, shls, atm, natm, bas, nbas, env)
      else
         ret = libcint_2e_ip1_hgp_sph(buf, shls, atm, natm, bas, nbas, env)
      end if
      have = ret /= 0
   end function ip1_hgp

   pure function quartet_on_hgp(shls, bas) result(covered)
      !! Whether every shell of a quartet is within `HGP_MAX_L`
      !!
      !! What the Head-Gordon-Pople path covers. `shls` is 0-based, as libcint
      !! counts.
      integer, intent(in) :: shls(4)
      integer, intent(in) :: bas(:, :)
      logical :: covered

      covered = all(bas(LIBCINT_ANG_OF, shls + 1) <= HGP_MAX_L)
   end function quartet_on_hgp

   function hgp_libfint_covers(shls, bas, nbas) result(covered)
      !! libfint's own answer to whether a quartet is on the Head-Gordon-Pople
      !! path
      !!
      !! For the test that holds `HGP_MAX_L` to it; the dispatch itself never
      !! asks.
      integer, intent(in) :: shls(4)
      integer, intent(in) :: bas(:, :)
      integer, intent(in) :: nbas
      logical :: covered

      covered = libcint_hgp_supported(shls, bas, nbas)
   end function hgp_libfint_covers

   function rotaxis_libfint_covers(shls, bas, nbas) result(covered)
      !! libfint's own answer to whether a quartet is on the rotated-axis path
      !!
      !! For the test that holds `ROTAXIS_MAX_L` to it; the dispatch itself
      !! never asks, since the per-call cost is a copy of the whole shell
      !! table.
      integer, intent(in) :: shls(4)
      integer, intent(in) :: bas(:, :)
      integer, intent(in) :: nbas
      logical :: covered

      covered = libcint_rotaxis_supported(shls, bas, nbas)
   end function rotaxis_libfint_covers

   subroutine set_eri_path(name, error)
      !! Choose the four-centre integral path for the run, by name
      !!
      !! 'hybrid', the default, takes Head-Gordon-Pople up to d and Rys above, with
      !! rotated-axis for part of the gradient quartets; 'rys' takes Rys
      !! on every quartet; 'rotaxis' takes the rotated-axis path on every quartet
      !! within `ROTAXIS_MAX_L` and Rys on the rest; 'hgp' takes the
      !! Head-Gordon-Pople path within `HGP_MAX_L` and Rys on the rest; 'auto' is
      !! 'rotaxis'. Case-insensitive.
      character(len=*), intent(in) :: name
      type(error_t), intent(inout) :: error

      character(len=:), allocatable :: lowered
      integer :: i

      lowered = trim(adjustl(name))
      do i = 1, len(lowered)
         if (lowered(i:i) >= "A" .and. lowered(i:i) <= "Z") then
            lowered(i:i) = achar(iachar(lowered(i:i)) + 32)
         end if
      end do

      select case (lowered)
      case ("rys")
         eri_path = ERI_PATH_RYS
      case ("rotaxis")
         eri_path = ERI_PATH_ROTAXIS
      case ("hgp")
         eri_path = ERI_PATH_HGP
      case ("hybrid")
         eri_path = ERI_PATH_HYBRID
      case ("auto")
         eri_path = ERI_PATH_ROTAXIS
      case default
         call error%set(ERROR_VALIDATION, "unknown keywords.scf.eri_path '"//trim(name)// &
                        "'. Accepted: rys, rotaxis, hgp, hybrid, auto")
      end select
   end subroutine set_eri_path

   pure function eri_path_name() result(name)
      !! The path in force, spelled as the keyword spells it
      character(len=:), allocatable :: name

      select case (eri_path)
      case (ERI_PATH_ROTAXIS)
         name = "rotaxis"
      case (ERI_PATH_HGP)
         name = "hgp"
      case (ERI_PATH_HYBRID)
         name = "hybrid"
      case default
         name = "rys"
      end select
   end function eri_path_name

   subroutine two_electron_optimizer(cartesian, opt, atm, natm, bas, nbas, env)
      !! The per-shell-pair precomputation, for the matching convention
      !!
      !! The optimizer is not interchangeable between the two families: it
      !! caches data laid out for the convention it was built for.
      logical, intent(in) :: cartesian
      type(c_ptr), intent(inout) :: opt
      integer, intent(in) :: atm(:, :)
      integer, intent(in) :: natm
      integer, intent(in) :: bas(:, :)
      integer, intent(in) :: nbas
      real(dp), intent(in) :: env(:)

      if (cartesian) then
         call libcint_2e_cart_optimizer(opt, atm, natm, bas, nbas, env)
      else
         call libcint_2e_sph_optimizer(opt, atm, natm, bas, nbas, env)
      end if
   end subroutine two_electron_optimizer

   subroutine build_czt_molecule(atomic_numbers, element_symbols, coordinates, &
                                 basis_name, mol, error, normalize_contractions, &
                                 force_cartesian, ghost, ecp_name, nuclear_charge)
      !! A molecule from a basis set *name*, through the ordinary reader
      !!
      !! **Two normalisations, and they are not the same thing.** The BSE files
      !! give contraction coefficients against normalised *primitives*, and
      !! `molecule_build` folds in `libcint_gto_norm`, which is the primitive
      !! convention libcint asks for. That leaves the *contracted* function
      !! normalised only to the precision the coefficients were published at --
      !! about 1e-6 for cc-pVDZ -- so `<chi|chi>` is 1.000001 until
      !! `normalize_contractions` applies the second, separate sum over
      !! primitive pairs.
      !!
      !! An SCF energy is **invariant** to either, since scaling a basis function
      !! does not change the space the basis spans and the orbital coefficients
      !! absorb it. Only per-AO quantities -- an overlap diagonal, a multipole
      !! matrix element, anything an effective fragment potential is made of --
      !! can see the difference.
      integer, intent(in) :: atomic_numbers(:)
      character(len=*), intent(in) :: element_symbols(:)
      real(dp), intent(in) :: coordinates(:, :)   !! (3, natm), Bohr
      character(len=*), intent(in) :: basis_name
      type(czt_molecule_t), intent(out) :: mol
      type(error_t), intent(inout) :: error
      character(len=*), intent(in), optional :: ecp_name
         !! Effective core potential set, by name, resolved through
         !! `find_basis_file` as the basis is. Absent or empty is an
         !! all-electron molecule, and so is an element the file does not cover
         !! -- def2-ECP carries nothing below krypton, and naming it for a light
         !! molecule runs all-electron rather than failing.
      logical, intent(in), optional :: ghost(:)
         !! Atoms keeping their basis and losing their nuclear charge; see
         !! `molecule_build`.
      integer, intent(in), optional :: nuclear_charge(:)
         !! The charge each centre presents, in place of its atomic number; see
         !! `molecule_build`.
      logical, intent(in), optional :: force_cartesian
         !! Read the basis in Cartesian form whatever the file declares. See the note
         !! in `build`: BSE is inconsistent about Pople sets and GAMESS assumes
         !! Cartesian for them.
      logical, intent(in), optional :: normalize_contractions
         !! Scale each contracted shell so `<chi|chi>` is exactly one. Default
         !! true, which is what PySCF does; false is kept so the effect on a
         !! given quantity can be measured.

      type(molecular_basis_type) :: basis
      character(len=:), allocatable :: path, ecp_path
      type(molecular_ecp_type) :: ecp
      logical :: have_ecp
      type(error_t) :: read_error

      call find_basis_file(basis_name, path, read_error)
      if (read_error%has_error()) then
         call error%set(ERROR_VALIDATION, "no basis set file for '"//trim(basis_name)// &
                        "': "//read_error%get_message())
         return
      end if

      call build_molecular_basis_json(path, element_symbols, basis, read_error)
      if (read_error%has_error()) then
         call error%set(ERROR_VALIDATION, "could not read "//trim(basis_name)//": "// &
                        read_error%get_message())
         return
      end if

      ! The potential, if one was named. An element the file does not carry
      ! comes back with no channels rather than as an error, so a set covering
      ! only the heavy atoms is the ordinary case.
      have_ecp = .false.
      if (present(ecp_name)) then
         if (len_trim(ecp_name) > 0) then
            call find_basis_file(ecp_name, ecp_path, read_error)
            if (read_error%has_error()) then
               call error%set(ERROR_VALIDATION, "no ECP file for '"//trim(ecp_name)// &
                              "': "//read_error%get_message())
               call basis%destroy()
               return
            end if
            call build_molecular_ecp_json(ecp_path, element_symbols, ecp, read_error)
            if (read_error%has_error()) then
               call error%set(ERROR_VALIDATION, "could not read "//trim(ecp_name)//": "// &
                              read_error%get_message())
               call basis%destroy()
               return
            end if
            have_ecp = .true.
         end if
      end if

      if (have_ecp) then
         call check_basis_has_its_ecp(basis_name, basis, error, ecp=ecp, ghost=ghost)
      else
         call check_basis_has_its_ecp(basis_name, basis, error, ghost=ghost)
      end if
      if (error%has_error()) then
         call basis%destroy()
         if (have_ecp) call ecp%destroy()
         return
      end if

      ! `ghost` and `nuclear_charge` are optional dummies here and optional
      ! dummies there, so an absent one travels as absent and needs no branch
      ! of its own. `ecp` is a local, which is why that one is still split.
      if (have_ecp) then
         call mol%build(atomic_numbers, coordinates, basis, error, &
                        normalize_contractions=normalize_contractions, &
                        force_cartesian=force_cartesian, ghost=ghost, &
                        nuclear_charge=nuclear_charge, ecp=ecp)
      else
         call mol%build(atomic_numbers, coordinates, basis, error, &
                        normalize_contractions=normalize_contractions, &
                        force_cartesian=force_cartesian, ghost=ghost, &
                        nuclear_charge=nuclear_charge)
      end if
      call basis%destroy()
      if (have_ecp) call ecp%destroy()
   end subroutine build_czt_molecule

   function contraction_group_size(atom_basis, first) result(nctr)
      !! How many consecutive shells from `first` are one general contraction
      !!
      !! The reader emits one shell per coefficient column, as a Basis Set
      !! Exchange entry lists them. Where those columns share one set of
      !! exponents libcint can take them as a single shell with `NCTR_OF` set to
      !! the column count, evaluating the primitives once.
      !!
      !! **Only *consecutive* shells merge**, and that is the whole safety
      !! argument: libcint lays a shell's functions out with the contraction
      !! index outermost, so merging already-adjacent columns reproduces the
      !! basis function order exactly. Merging across a gap would silently
      !! permute the AO basis and every matrix built on it.
      !!
      !! An SP shell never merges: its columns carry different angular momenta,
      !! which is the first thing tested here.
      type(atomic_basis_type), intent(in) :: atom_basis
      integer, intent(in) :: first
      integer :: nctr

      integer :: k

      nctr = 1
      do k = first + 1, atom_basis%nshells
         if (atom_basis%shells(k)%ang_mom /= atom_basis%shells(first)%ang_mom) exit
         if (atom_basis%shells(k)%nfunc /= atom_basis%shells(first)%nfunc) exit
         ! Bit-for-bit: both columns were parsed from the same exponent strings
         ! in the same file, so anything short of equality means they are not
         ! the same primitives and must not share a shell.
         if (any(atom_basis%shells(k)%exponents /= atom_basis%shells(first)%exponents)) exit
         nctr = nctr + 1
      end do
   end function contraction_group_size

   subroutine molecule_build(this, atomic_numbers, coordinates, basis, error, &
                             normalize_contractions, force_cartesian, ghost, ecp, &
                             nuclear_charge)
      !! Pack atoms and shells into libcint's atm/bas/env
      class(czt_molecule_t), intent(inout) :: this
      integer, intent(in) :: atomic_numbers(:)
      real(dp), intent(in) :: coordinates(:, :)   !! (3, natm), Bohr
      type(molecular_basis_type), intent(in) :: basis
      type(error_t), intent(inout) :: error
      logical, intent(in), optional :: force_cartesian  !! See the note below
      logical, intent(in), optional :: normalize_contractions
         !! See `build_czt_molecule`. Default true.
      type(molecular_ecp_type), intent(in), optional :: ecp
         !! Effective core potentials, one entry per atom.
         !!
         !! Present changes three things beyond adding a term to H: the ECP
         !! shells go into `bas_with_ecp`, two `env` slots say where they are,
         !! and every atom carrying one presents a *reduced* nuclear charge --
         !! Z minus the electrons its potential replaces -- to the nuclear
         !! attraction and the nuclear repulsion alike. Leaving the full charge
         !! in place converges and is wrong by hundreds of Hartree.
      logical, intent(in), optional :: ghost(:)
         !! Which atoms carry their basis functions but no nuclear charge, as a
         !! counterpoise-corrected monomer does. Ghosting changes the nuclear
         !! attraction and the nuclear repulsion and nothing else: the AO count
         !! and ordering are identical to the unghosted molecule's, which is what
         !! lets matrices from two of them be contracted together.
      integer, intent(in), optional :: nuclear_charge(:)
         !! The charge each centre presents to the nuclear attraction and the
         !! nuclear repulsion, one entry per atom, in place of the atomic
         !! number. **The last word on the charge**: it overrides the ECP
         !! reduction and a ghost's zero alike, so a caller combining it with
         !! either has already done that arithmetic.
         !!
         !! A *split nucleus* is what this exists for. Fragmentation across a
         !! covalent bond leaves the bond described by two fragments, and FMO
         !! divides the bond-detached atom's nucleus between them -- `Z-1` with
         !! the fragment that owns the atom and `+1` on a centre at the same
         !! coordinates carrying the same basis in its neighbour -- so that each
         !! fragment stays a neutral closed shell. The electron count follows
         !! the sum of these charges, which is what makes that neutrality
         !! automatic rather than asserted.
         !!
         !! Nothing here checks the entries against the atomic numbers. A
         !! centre presenting a charge its element does not have is the point,
         !! and the element itself stays in `atomic_numbers` for the grid, the
         !! van der Waals radius and everything else that wants it.

      logical :: do_normalize
      integer :: ecp_env, ncore, ecp_row
      integer :: jprim
      real(dp) :: norm2, scale, ai, aj

      integer :: iatom, ishell, iprim, nprim, off, env_size, ang
      integer :: shell_index, ictr, nctr, first, z_eff

      do_normalize = .true.
      if (present(normalize_contractions)) do_normalize = normalize_contractions

      this%natm = size(atomic_numbers)
      ! What the basis file said, carried through the reader. Every integral
      ! call below routes on it, and so does nao.
      !
      ! `force_cartesian` overrides it, and exists because the Basis Set Exchange
      ! is not consistent about Pople sets: 6-31G* declares its d Cartesian,
      ! while 6-31G(2df,p) and 6-311++G** declare theirs spherical. The Pople
      ! convention is Cartesian and is what GAMESS assumes. Not automatic: it
      ! changes the variational space, and for a Dunning set spherical is right,
      ! so which is correct depends on the basis and the caller has to say.
      this%cartesian = basis%is_cartesian()
      if (present(force_cartesian)) then
         if (force_cartesian) this%cartesian = .true.
      end if
      if (basis%nelements /= this%natm) then
         call error%set(ERROR_VALIDATION, "libcint: the basis covers a different "// &
                        "number of atoms than the geometry has")
         return
      end if
      if (present(nuclear_charge)) then
         if (size(nuclear_charge) /= this%natm) then
            call error%set(ERROR_VALIDATION, "libcint: the nuclear charges cover a "// &
                           "different number of atoms than the geometry has")
            return
         end if
      end if

      if (present(ecp)) then
         do iatom = 1, min(this%natm, ecp%natoms)
            if (.not. ecp%atoms(iatom)%has_ecp) cycle
            call refuse_radial_powers(ecp%atoms(iatom)%local, iatom, error)
            do ishell = 1, ecp%atoms(iatom)%n_projected
               call refuse_radial_powers(ecp%atoms(iatom)%projected(ishell), iatom, error)
            end do
         end do
         if (error%has_error()) return
      end if

      ! The ECP shells, and the env each needs: one exponent and one coefficient
      ! per primitive. Counted before the orbital shells only so `env_size` can
      ! be settled in one place.
      !
      ! One row per (channel, r exponent), not per channel, which is the only
      ! place the two data models disagree. `ecp_shell_type` tabulates a radial
      ! power per *primitive*, the way a BSE file lists them, where an ecpbas row
      ! carries one power for the whole row, so a channel mixing r^0, r^1 and r^2
      ! becomes three rows. The library groups them back together by (atom, l),
      ! so the split costs nothing; getting it wrong would put every primitive
      ! under the first primitive's power.
      this%necpbas = 0
      ecp_env = 0
      if (present(ecp)) then
         do iatom = 1, min(this%natm, ecp%natoms)
            if (.not. ecp%atoms(iatom)%has_ecp) cycle
            call count_ecp_rows(ecp%atoms(iatom)%local, this%necpbas, ecp_env)
            do ishell = 1, ecp%atoms(iatom)%n_projected
               call count_ecp_rows(ecp%atoms(iatom)%projected(ishell), &
                                   this%necpbas, ecp_env)
            end do
         end do
      end if

      ! Fewer shells than the reader produced, wherever a general contraction
      ! was split into one shell per coefficient column. See
      ! `contraction_group_size` for why they merge.
      this%nbas = 0
      env_size = LIBCINT_PTR_ENV_START + 3*this%natm + ecp_env
      do iatom = 1, this%natm
         ishell = 1
         do while (ishell <= basis%elements(iatom)%nshells)
            nctr = contraction_group_size(basis%elements(iatom), ishell)
            nprim = basis%elements(iatom)%shells(ishell)%nfunc
            this%nbas = this%nbas + 1
            ! One set of exponents for the group, one coefficient column each.
            env_size = env_size + nprim + nprim*nctr
            ishell = ishell + nctr
         end do
      end do

      allocate (this%atm(LIBCINT_ATM_SLOTS, this%natm))
      allocate (this%bas(LIBCINT_BAS_SLOTS, this%nbas))
      allocate (this%env(env_size))
      allocate (this%shell_offset(this%nbas + 1))
      allocate (this%charges(this%natm))
      if (allocated(this%atomic_numbers)) deallocate (this%atomic_numbers)
      this%atomic_numbers = atomic_numbers
      allocate (this%coords(3, this%natm))

      ! Zeroed rather than merely filled: libcint reads slots nothing here sets
      ! -- NUC_MOD_OF, PTR_ZETA, KAPPA_OF -- and garbage in a pointer slot
      ! crashes inside the library with nothing to say why.
      this%atm = 0
      this%bas = 0
      this%env = 0.0_dp

      allocate (this%core_electrons(this%natm))
      this%core_electrons = 0
      if (present(ecp)) then
         do iatom = 1, min(this%natm, ecp%natoms)
            if (ecp%atoms(iatom)%has_ecp) then
               this%core_electrons(iatom) = ecp%atoms(iatom)%core_electrons
            end if
         end do
      end if

      off = LIBCINT_PTR_ENV_START
      do iatom = 1, this%natm
         ! The charge every other integral sees. An ECP has already accounted
         ! for the core electrons, so leaving Z in place would attract them a
         ! second time. A ghost has no charge at all and takes precedence: its
         ! ECP is not there either. An explicit `nuclear_charge` takes
         ! precedence over both, because a split nucleus is not a thing either
         ! of the other two rules knows how to describe.
         ncore = this%core_electrons(iatom)
         z_eff = atomic_numbers(iatom) - ncore
         if (present(ghost)) then
            if (ghost(iatom)) then
               z_eff = 0
               this%core_electrons(iatom) = 0
            end if
         end if
         if (present(nuclear_charge)) z_eff = nuclear_charge(iatom)
         this%atm(LIBCINT_CHARGE_OF, iatom) = z_eff
         this%atm(LIBCINT_PTR_COORD, iatom) = off
         this%env(off + 1:off + 3) = coordinates(1:3, iatom)
         this%charges(iatom) = real(z_eff, dp)
         this%coords(:, iatom) = coordinates(1:3, iatom)
         off = off + 3
      end do

      shell_index = 0
      do iatom = 1, this%natm
         first = 1
         do while (first <= basis%elements(iatom)%nshells)
            nctr = contraction_group_size(basis%elements(iatom), first)
            shell_index = shell_index + 1
            ang = basis%elements(iatom)%shells(first)%ang_mom
            nprim = basis%elements(iatom)%shells(first)%nfunc

            this%bas(LIBCINT_ATOM_OF, shell_index) = iatom - 1   ! libcint counts from 0
            this%bas(LIBCINT_ANG_OF, shell_index) = ang
            this%bas(LIBCINT_NPRIM_OF, shell_index) = nprim
            this%bas(LIBCINT_NCTR_OF, shell_index) = nctr

            this%bas(LIBCINT_PTR_EXP, shell_index) = off
            this%env(off + 1:off + nprim) = basis%elements(iatom)%shells(first)%exponents
            off = off + nprim

            ! libcint reads the coefficients as an (nprim, nctr) matrix with
            ! stride nprim -- `coeff[nprim*ictr + iprim]` in g1e.c -- so the
            ! columns go down one after another in the order the reader produced
            ! them, which is what keeps the basis functions where they were.
            this%bas(LIBCINT_PTR_COEFF, shell_index) = off
            do ictr = 1, nctr
               do iprim = 1, nprim
                  ! The normalisation libcint expects to have been applied. It
                  ! depends on l and the exponent alone, so every column of a
                  ! group takes the same factor.
                  this%env(off + iprim) = &
                     basis%elements(iatom)%shells(first + ictr - 1)%coefficients(iprim) &
                     *libcint_gto_norm(ang, basis%elements(iatom)%shells(first)%exponents(iprim))
               end do

               ! And now the *contraction* normalisation, a different sum:
               ! <chi|chi> over primitive pairs, where two normalised primitives
               ! of the same l on the same centre overlap as
               !
               !     S_ij = (2 sqrt(a_i a_j) / (a_i + a_j))^(l + 3/2)
               !
               ! A single primitive gives S = 1 and a norm of exactly one, so
               ! only contracted shells move. Done per column, since each
               ! contraction has its own coefficients and its own norm.
               if (do_normalize) then
                  norm2 = 0.0_dp
                  do iprim = 1, nprim
                     do jprim = 1, nprim
                        ai = basis%elements(iatom)%shells(first)%exponents(iprim)
                        aj = basis%elements(iatom)%shells(first)%exponents(jprim)
                        norm2 = norm2 + this%env(off + iprim)*this%env(off + jprim) &
                                /(libcint_gto_norm(ang, ai)*libcint_gto_norm(ang, aj)) &
                                *(2.0_dp*sqrt(ai*aj)/(ai + aj))**(real(ang, dp) + 1.5_dp)
                     end do
                  end do
                  if (norm2 > 0.0_dp) then
                     scale = 1.0_dp/sqrt(norm2)
                     do iprim = 1, nprim
                        this%env(off + iprim) = this%env(off + iprim)*scale
                     end do
                  end if
               end if

               off = off + nprim
            end do

            first = first + nctr
         end do
      end do

      ! Where each shell's functions start, so a shell-pair block knows where
      ! it lands in the matrix.
      this%shell_offset(1) = 0
      do shell_index = 1, this%nbas
         this%shell_offset(shell_index + 1) = this%shell_offset(shell_index) &
                                              + shell_dim(this%cartesian, shell_index - 1, this%bas)
      end do
      this%nao = this%shell_offset(this%nbas + 1)

      if (this%nao /= total_shell_dim(this%cartesian, this%bas, this%nbas)) then
         call error%set(ERROR_VALIDATION, "libcint: shell offsets disagree with the "// &
                        "basis function count")
         return
      end if

      ! ---- the ECP shells, after the orbital ones ------------------------
      !
      ! `bas_with_ecp` always exists, so a consumer can hand it to the library
      ! without asking first; with necpbas zero it is a copy of `bas` and the
      ! entry point returns zero.
      allocate (this%bas_with_ecp(LIBCINT_BAS_SLOTS, this%nbas + this%necpbas))
      this%bas_with_ecp = 0
      this%bas_with_ecp(:, 1:this%nbas) = this%bas

      if (this%necpbas > 0) then
         ecp_row = this%nbas
         do iatom = 1, min(this%natm, ecp%natoms)
            if (.not. ecp%atoms(iatom)%has_ecp) cycle
            ! The local channel is l = -1, which is what tells the library to
            ! treat it as the type-1 term rather than a projector.
            call put_ecp_channel(this, ecp_row, iatom - 1, -1, &
                                 ecp%atoms(iatom)%local, off)
            do ishell = 1, ecp%atoms(iatom)%n_projected
               call put_ecp_channel(this, ecp_row, iatom - 1, &
                                    ecp%atoms(iatom)%projected(ishell)%ang_mom, &
                                    ecp%atoms(iatom)%projected(ishell), off)
            end do
         end do

         ! Where the ECP rows begin and how many, in the two env slots the
         ! library reads. 0-based row index, and env is 1-based here, which is
         ! why both are written with a `+ 1` on the slot and not on the value.
         this%env(LIBCINT_AS_ECPBAS_OFFSET + 1) = real(this%nbas, dp)
         this%env(LIBCINT_AS_NECPBAS + 1) = real(this%necpbas, dp)
      end if

      call build_sp_view(this)
   end subroutine molecule_build

   subroutine refuse_radial_powers(shell, iatom, error)
      !! Refuse an ECP channel with a power of r the integrals do not take
      type(ecp_shell_type), intent(in) :: shell
      integer, intent(in) :: iatom   !! 1-based
      type(error_t), intent(inout) :: error

      if (shell%nprim <= 0) return
      if (all(shell%radial_powers(1:shell%nprim) >= 0 .and. &
              shell%radial_powers(1:shell%nprim) <= ECP_MAX_RADIAL_POWER)) return
      call error%set(ERROR_VALIDATION, "the effective core potential of atom "// &
                     to_char(iatom)//" has an r exponent outside 0 to "// &
                     to_char(ECP_MAX_RADIAL_POWER)//", which is not implemented")
   end subroutine refuse_radial_powers

   pure subroutine count_ecp_rows(shell, nrows, nenv)
      !! How many ecpbas rows and env slots one channel needs
      !!
      !! Counted the same way `put_ecp_channel` emits. The allocation and the
      !! fill have to agree, and the way they stop agreeing is one of them
      !! learning about a case the other does not.
      type(ecp_shell_type), intent(in) :: shell
      integer, intent(inout) :: nrows, nenv

      integer :: k, p
      integer :: seen(0:ECP_MAX_RADIAL_POWER)

      if (shell%nprim <= 0) return
      seen = 0
      do k = 1, shell%nprim
         p = shell%radial_powers(k)
         seen(p) = seen(p) + 1
      end do
      do p = 0, ECP_MAX_RADIAL_POWER
         if (seen(p) == 0) cycle
         nrows = nrows + 1
         nenv = nenv + 2*seen(p)      ! exponents and coefficients, one each
      end do
   end subroutine count_ecp_rows

   subroutine put_ecp_channel(this, row, atom0, ang, shell, off)
      !! One ECP channel into as many `bas_with_ecp` rows as it has r powers
      !!
      !! **An ECP row reuses the basis-shell slot layout with NCTR_OF's position
      !! carrying the r exponent instead of a contraction count.** Reading that
      !! slot as a contraction count is the natural mistake and the arrays are
      !! shaped so it very nearly works; it is what libfint's own `ecp_env_len`
      !! got wrong.
      !!
      !! Coefficients are one per primitive: an ECP channel is never generally
      !! contracted, so there is no `nprim*nctr` block as there is for an
      !! orbital shell.
      type(czt_molecule_t), intent(inout) :: this
      integer, intent(inout) :: row      !! Rows used so far, 0-based; advanced
      integer, intent(in) :: atom0       !! Atom index, 0-based
      integer, intent(in) :: ang         !! l, or -1 for the local channel
      type(ecp_shell_type), intent(in) :: shell
      integer, intent(inout) :: off      !! Next free env slot, 0-based; advanced

      integer :: k, p, n

      if (shell%nprim <= 0) return

      do p = 0, ECP_MAX_RADIAL_POWER
         n = count(shell%radial_powers(1:shell%nprim) == p)
         if (n == 0) cycle

         row = row + 1
         this%bas_with_ecp(LIBCINT_ATOM_OF, row) = atom0
         this%bas_with_ecp(LIBCINT_ANG_OF, row) = ang
         this%bas_with_ecp(LIBCINT_NPRIM_OF, row) = n
         this%bas_with_ecp(LIBCINT_NCTR_OF, row) = p      ! RADI_POWER
         this%bas_with_ecp(LIBCINT_PTR_EXP, row) = off
         do k = 1, shell%nprim
            if (shell%radial_powers(k) /= p) cycle
            off = off + 1
            this%env(off) = shell%exponents(k)
         end do
         this%bas_with_ecp(LIBCINT_PTR_COEFF, row) = off
         do k = 1, shell%nprim
            if (shell%radial_powers(k) /= p) cycle
            off = off + 1
            this%env(off) = shell%coefficients(k)
         end do
      end do
   end subroutine put_ecp_channel

   subroutine build_sp_view(this)
      !! Fuse each s/p pair on shared exponents into one L shell, as a view
      !!
      !! The two halves of a Pople valence shell share exponents, and splitting
      !! them is an artefact of `bas` having one ANG_OF slot. libfint reads a
      !! marker in KAPPA_OF (see `KAPPA_SP_SHELL`) and evaluates both halves in
      !! one pass, worth 2-3x on a Pople basis.
      !!
      !! **A view, not the representation.** libfint carries an L shell through
      !! the four-centre drivers only -- `int2e_sph`/`int2e_cart` and
      !! `int2e_ip1`. Every other driver would read the fused entry as a plain p
      !! shell over the s coefficients: not an error, a silently wrong overlap.
      !! So the split `bas` stays the molecule's own, exactly one constructor
      !! (`eri_shell_table`) hands the fused table out, and only the four-centre
      !! loops consume it.
      type(czt_molecule_t), intent(inout) :: this

      integer :: ish, iview, nview, nprim, extra, off, ptr_s, ptr_p

      ! Count first, asking the same question in the same order as the fill
      ! below, so the two cannot disagree about what a shell is.
      nview = 0
      extra = 0
      ish = 1
      do while (ish <= this%nbas)
         nview = nview + 1
         if (fused_sp_pair(this, ish)) then
            extra = extra + 2*this%bas(LIBCINT_NPRIM_OF, ish)
            ish = ish + 2
         else
            ish = ish + 1
         end if
      end do

      ! No L shell anywhere -- cc-pVDZ, say -- keeps no view: `nbas_sp` stays
      ! zero and every consumer falls back to the split table.
      if (nview == this%nbas) return

      this%nbas_sp = nview
      allocate (this%bas_sp(LIBCINT_BAS_SLOTS, nview))
      allocate (this%shell_offset_sp(nview + 1))
      allocate (this%sp_split_first(nview + 1))
      allocate (this%env_sp(size(this%env) + extra))
      this%bas_sp = 0
      this%env_sp(1:size(this%env)) = this%env
      this%env_sp(size(this%env) + 1:) = 0.0_dp

      off = size(this%env)
      iview = 0
      ish = 1
      do while (ish <= this%nbas)
         iview = iview + 1
         this%sp_split_first(iview) = ish
         ! One s then three p is the split AO order, so the view shell starts
         ! where its first split shell did.
         this%shell_offset_sp(iview) = this%shell_offset(ish)
         if (fused_sp_pair(this, ish)) then
            nprim = this%bas(LIBCINT_NPRIM_OF, ish)
            this%bas_sp(LIBCINT_ATOM_OF, iview) = this%bas(LIBCINT_ATOM_OF, ish)
            ! The higher l present, so every ceiling, stride and Rys order
            ! libfint derives is the one the p sub-block needs. The s sub-block
            ! then runs with more roots than it needs, which is still exact.
            this%bas_sp(LIBCINT_ANG_OF, iview) = 1
            this%bas_sp(LIBCINT_NPRIM_OF, iview) = nprim
            ! NOT doubled. libfint's convention (src/cint_bas.f90:40) is one
            ! contraction whose coefficient block is nprim s coefficients then
            ! nprim p ones -- the block a plain shell with two contractions
            ! would have, but still one contraction. Writing 2 here gives a
            ! shell of two p contractions: it runs, and produces 139 basis
            ! functions where the molecule has 83.
            this%bas_sp(LIBCINT_NCTR_OF, iview) = 1
            this%bas_sp(LIBCINT_KAPPA_OF, iview) = KAPPA_SP_SHELL
            ! One set of exponents: the s shell's, which `fused_sp_pair` has
            ! checked is bit-for-bit the p shell's too.
            this%bas_sp(LIBCINT_PTR_EXP, iview) = this%bas(LIBCINT_PTR_EXP, ish)
            ! Copied, not renormalised. Each split column already carries its
            ! own l's normalisation, which is what the fused convention wants;
            ! recomputing it with the fused shell's ANG_OF would put the s column
            ! on a p normalisation -- a wrong basis that still converges.
            ptr_s = this%bas(LIBCINT_PTR_COEFF, ish)
            ptr_p = this%bas(LIBCINT_PTR_COEFF, ish + 1)
            this%bas_sp(LIBCINT_PTR_COEFF, iview) = off
            this%env_sp(off + 1:off + nprim) = this%env(ptr_s + 1:ptr_s + nprim)
            this%env_sp(off + nprim + 1:off + 2*nprim) = this%env(ptr_p + 1:ptr_p + nprim)
            off = off + 2*nprim
            ish = ish + 2
         else
            this%bas_sp(:, iview) = this%bas(:, ish)
            ish = ish + 1
         end if
      end do
      this%sp_split_first(nview + 1) = this%nbas + 1
      this%shell_offset_sp(nview + 1) = this%nao
   end subroutine build_sp_view

   function fused_sp_pair(this, ish) result(is_sp)
      !! Whether split shells `ish` and `ish+1` are the s and p of one L shell
      !!
      !! A basis entry with `"angular_momentum": [0, 1]` arrives from the reader
      !! as consecutive s and p shells sharing one set of exponents. That
      !! adjacency is detected on the packed table rather than the reader's, so a
      !! molecule assembled any other way -- an atom subset, a test fixture --
      !! gets the same answer from the same bytes.
      !!
      !! Only the k=1 case, one s column and one p column. A generally contracted
      !! sp block is left to the split path rather than guessed at.
      type(czt_molecule_t), intent(in) :: this
      integer, intent(in) :: ish
      logical :: is_sp

      integer :: nprim, ptr_s, ptr_p

      is_sp = .false.
      if (ish + 1 > this%nbas) return
      if (this%bas(LIBCINT_ATOM_OF, ish) /= this%bas(LIBCINT_ATOM_OF, ish + 1)) return
      if (this%bas(LIBCINT_ANG_OF, ish) /= 0) return
      if (this%bas(LIBCINT_ANG_OF, ish + 1) /= 1) return
      if (this%bas(LIBCINT_NCTR_OF, ish) /= 1) return
      if (this%bas(LIBCINT_NCTR_OF, ish + 1) /= 1) return
      nprim = this%bas(LIBCINT_NPRIM_OF, ish)
      if (this%bas(LIBCINT_NPRIM_OF, ish + 1) /= nprim) return
      ptr_s = this%bas(LIBCINT_PTR_EXP, ish)
      ptr_p = this%bas(LIBCINT_PTR_EXP, ish + 1)
      ! Bit-for-bit, like the contraction grouping in the packer: both blocks
      ! were copied from the same parsed strings, so anything short of
      ! equality means different primitives that must not share a shell.
      if (any(this%env(ptr_s + 1:ptr_s + nprim) /= this%env(ptr_p + 1:ptr_p + nprim))) return
      is_sp = .true.
   end function fused_sp_pair

   subroutine eri_shell_table(mol, tab)
      !! The shell set to hand libfint's `int2e` or `int2e_ip1`: fused where
      !! the view exists
      !!
      !! Everything else -- one-electron integrals, three-centre fitting
      !! integrals, AO evaluation on a grid -- keeps reading `mol%bas`, because
      !! the four-centre drivers are the only ones that understand an L shell.
      type(czt_molecule_t), intent(in) :: mol
      type(eri_shell_table_t), intent(out) :: tab

      integer :: ish

      if (mol%nbas_sp > 0) then
         tab%nbas = mol%nbas_sp
         tab%bas = mol%bas_sp
         tab%env = mol%env_sp
         tab%offs = mol%shell_offset_sp
      else
         tab%nbas = mol%nbas
         tab%bas = mol%bas
         tab%env = mol%env
         tab%offs = mol%shell_offset
      end if
      allocate (tab%dims(tab%nbas))
      tab%block_max = 1
      do ish = 1, tab%nbas
         ! Offset differences, not `cgto` calls: the offsets were built from
         ! the dimensions, and libfint already answers four for a fused shell,
         ! so the two agree by construction.
         tab%dims(ish) = tab%offs(ish + 1) - tab%offs(ish)
         tab%block_max = max(tab%block_max, tab%dims(ish))
      end do
   end subroutine eri_shell_table

   pure function eri_cutoff(weight, tol) result(cutoff)
      !! `ln(weight/tol)`, rounded up by at most 2 ln 2: the cutoff that drops
      !! the primitive integrals contributing less than `tol`
      real(dp), intent(in) :: weight  !! Largest density the quartet meets
      real(dp), intent(in) :: tol     !! Zero or less drops nothing
      real(dp) :: cutoff

      real(dp), parameter :: LN_2 = 0.6931471805599453_dp

      cutoff = huge(1.0_dp)
      ! The binary exponents rather than a logarithm, for once per quartet
      if (tol > 0.0_dp) cutoff = LN_2*real(exponent(weight) - exponent(tol) + 1, dp)
   end function eri_cutoff

   subroutine eri_pair_table(mol, tab)
      !! Fill the shell-pair data of `tab`, for the loops that visit every quartet
      type(czt_molecule_t), intent(in) :: mol
      type(eri_shell_table_t), intent(inout) :: tab

      if (eri_path /= ERI_PATH_HYBRID .and. eri_path /= ERI_PATH_HGP) return
      call libcint_pairs_init(tab%pairs, mol%atm, mol%natm, tab%bas, tab%nbas, tab%env)
   end subroutine eri_pair_table

   subroutine eri_schwarz_collapse(mol, bounds, collapsed)
      !! Schwarz bounds re-blocked onto the eri view's shells
      !!
      !! `schwarz_bounds` works per split shell and stays that way: loops on the
      !! view collapse its result through here, loops still on split shells index
      !! it directly. A fused shell's bound is the largest of its sub-shells',
      !! which bounds the fused quartet at least as tightly as the split bounds
      !! bounded the split ones.
      type(czt_molecule_t), intent(in) :: mol
      real(dp), intent(in) :: bounds(:, :)
      real(dp), allocatable, intent(out) :: collapsed(:, :)

      integer :: i, j, a0, a1, b0, b1

      if (mol%nbas_sp <= 0) then
         collapsed = bounds
         return
      end if

      allocate (collapsed(mol%nbas_sp, mol%nbas_sp))
      do j = 1, mol%nbas_sp
         b0 = mol%sp_split_first(j)
         b1 = mol%sp_split_first(j + 1) - 1
         do i = 1, mol%nbas_sp
            a0 = mol%sp_split_first(i)
            a1 = mol%sp_split_first(i + 1) - 1
            collapsed(i, j) = maxval(bounds(a0:a1, b0:b1))
         end do
      end do
   end subroutine eri_schwarz_collapse

   subroutine molecule_overlap(this, s)
      !! S, shell pair by shell pair
      class(czt_molecule_t), intent(in) :: this
      real(dp), allocatable, intent(out) :: s(:, :)

      call one_electron(this, s, 1)
   end subroutine molecule_overlap

   subroutine molecule_kinetic(this, t)
      !! T on its own
      !!
      !! Exchange repulsion between two fragments needs the kinetic energy
      !! separately; the core Hamiltonian folds the nuclear attraction in with it.
      class(czt_molecule_t), intent(in) :: this
      real(dp), allocatable, intent(out) :: t(:, :)

      call one_electron(this, t, 2)
   end subroutine molecule_kinetic

   subroutine molecule_core_hamiltonian(this, h)
      !! H = T + V + U_ECP, the one-electron part of the Fock matrix
      !!
      !! The ECP term is added here and unconditionally: `ecp_matrix` returns
      !! zeros for a molecule with no potential, so there is no flag to test and
      !! no caller that can forget. A missing ECP term is a converged wrong
      !! answer rather than a crash.
      class(czt_molecule_t), intent(in) :: this
      real(dp), allocatable, intent(out) :: h(:, :)

      real(dp), allocatable :: v(:, :)

      if (allocated(this%relativistic_hcore)) then
         ! No ECP term: `apply_sfx2c1e` refuses a molecule that has one.
         h = this%relativistic_hcore
         return
      end if
      call one_electron(this, h, 2)   ! kinetic
      call one_electron(this, v, 3)   ! nuclear attraction
      h = h + v
      call ecp_matrix(this%nao, this%nbas, this%natm, this%cartesian, &
                      this%atm, this%bas_with_ecp, this%env, this%necpbas, v)
      h = h + v
   end subroutine molecule_core_hamiltonian

   subroutine one_electron(this, matrix, which)
      !! Any of the three one-electron matrices, by the same loop
      !!
      !! All three are symmetric, so only the lower triangle of shell pairs runs
      !! and each block is written into both halves. Each shell pair owns its
      !! block and its transpose and no two pairs share either, so the threads
      !! need nothing but a private buffer.
      !!
      !! `schedule(dynamic)` because the inner loop runs to `ish`: the last shell
      !! does nbas times the work of the first.
      type(czt_molecule_t), intent(in) :: this
      real(dp), allocatable, intent(out) :: matrix(:, :)
      integer, intent(in) :: which   !! 1 overlap, 2 kinetic, 3 nuclear

      real(dp), allocatable :: buf(:)
      integer :: shls(2)
      integer :: ish, jsh, di, dj, i, j, ret, io, jo

      allocate (matrix(this%nao, this%nao))
      matrix = 0.0_dp
      ! A shell *pair* block is di*dj, so the buffer is the **square** of the
      ! largest shell. With s functions only the two are indistinguishable; the
      ! first p shell then writes nine doubles into three and corrupts the heap.
      !$omp parallel default(none) shared(this, matrix, which) &
      !$omp    private(ish, jsh, di, dj, io, jo, i, j, ret, shls, buf)
      allocate (buf(max_block(this)**2))
      !$omp do schedule(dynamic)
      do ish = 1, this%nbas
         di = shell_dim(this%cartesian, ish - 1, this%bas)
         io = this%shell_offset(ish)
         do jsh = 1, ish
            dj = shell_dim(this%cartesian, jsh - 1, this%bas)
            jo = this%shell_offset(jsh)
            shls = [ish - 1, jsh - 1]

            if (this%cartesian) then
               select case (which)
               case (1)
                  ret = libcint_1e_ovlp_cart(buf, shls, this%atm, this%natm, &
                                             this%bas, this%nbas, this%env)
               case (2)
                  ret = libcint_1e_kin_cart(buf, shls, this%atm, this%natm, &
                                            this%bas, this%nbas, this%env)
               case default
                  ret = libcint_1e_nuc_cart(buf, shls, this%atm, this%natm, &
                                            this%bas, this%nbas, this%env)
               end select
            else
               select case (which)
               case (1)
                  ret = libcint_1e_ovlp_sph(buf, shls, this%atm, this%natm, &
                                            this%bas, this%nbas, this%env)
               case (2)
                  ret = libcint_1e_kin_sph(buf, shls, this%atm, this%natm, &
                                           this%bas, this%nbas, this%env)
               case default
                  ret = libcint_1e_nuc_sph(buf, shls, this%atm, this%natm, &
                                           this%bas, this%nbas, this%env)
               end select
            end if
            if (ret == 0) cycle   ! screened away, leave the block zero

            ! Column-major, as Fortran wants: element (i,j) of the block is
            ! buf(i + (j-1)*di).
            do j = 1, dj
               do i = 1, di
                  matrix(io + i, jo + j) = buf(i + (j - 1)*di)
                  matrix(jo + j, io + i) = buf(i + (j - 1)*di)
               end do
            end do
         end do
      end do
      !$omp end do
      deallocate (buf)
      !$omp end parallel
   end subroutine one_electron

   subroutine build_sap_potential(orb, sap_basis, v, error)
      !! The screening potential a superposition of atomic potentials guess adds to H
      !!
      !! `V(mu,nu) = sum_A (mu nu | rho_A)`, where `rho_A` is one fitted
      !! spherical charge distribution per atom that has electrons, from a
      !! `sap_*` set on the Basis Set Exchange. Its Coulomb potential is what an electron sees from the
      !! *other* electrons of a free atom, so the guess Fock matrix is
      !! `H + V` -- the nuclear attraction is already in H and is not repeated
      !! here.
      !!
      !! **The fit is not a basis set and is not normalised like one.** The
      !! published coefficients expand `-Z(r)/r` directly, so turning them into
      !! charge distributions takes `c -> -c (alpha/pi)^(3/2)` over *unnormalised*
      !! primitives (Lehtola, doi:10.1063/5.0004046). The reader folds
      !! `libcint_gto_norm` into every coefficient it loads, as libcint requires,
      !! so that factor is divided back out here. Skipping either half leaves a
      !! potential wrong by an element-dependent constant, which looks like a bad
      !! guess rather than like a bug.
      type(czt_molecule_t), intent(in) :: orb
         !! The orbital basis the guess is being built in
      character(len=*), intent(in) :: sap_basis
         !! Which fit, e.g. 'sap_helfem_large'
      real(dp), allocatable, intent(out) :: v(:, :)
         !! (nao, nao), Hartree
      type(error_t), intent(inout) :: error

      type(czt_molecule_t) :: sap
      character(len=2), allocatable :: symbols(:)
      integer, allocatable :: elements(:)
      real(dp), allocatable :: three(:, :), coords(:, :)
      integer :: iatom, n_screening

      if (.not. allocated(orb%atomic_numbers)) then
         call error%set(ERROR_VALIDATION, "SAP guess: the molecule carries no elements")
         return
      end if

      ! Ghost atoms carry basis functions and no electrons, so they screen
      ! nothing: a counterpoise fragment must see the potential of the atoms
      ! that are really there and not of the basis it borrowed. `charges` is
      ! what knows -- it is zero exactly on a ghost.
      n_screening = count(orb%charges > 0.0_dp)
      if (n_screening == 0) then
         allocate (v(orb%nao, orb%nao))
         v = 0.0_dp
         return
      end if

      allocate (symbols(n_screening), elements(n_screening), coords(3, n_screening))
      n_screening = 0
      do iatom = 1, orb%natm
         if (orb%charges(iatom) <= 0.0_dp) cycle
         n_screening = n_screening + 1
         elements(n_screening) = orb%atomic_numbers(iatom)
         symbols(n_screening) = element_number_to_symbol(orb%atomic_numbers(iatom))
         coords(:, n_screening) = orb%coords(:, iatom)
      end do

      ! The same angular form as the orbital basis: one libcint call carries all
      ! three centres of (mu nu | P) in one convention, as `three_centre` says.
      call build_czt_molecule(elements, symbols, coords, sap_basis, sap, error, &
                              normalize_contractions=.false., force_cartesian=orb%cartesian)
      if (error%has_error()) then
         call error%set(ERROR_VALIDATION, "SAP guess: "//error%get_message())
         return
      end if

      call sap_charge_convention(sap)
      call three_centre(orb, sap, three)
      allocate (v(orb%nao, orb%nao))
      v = reshape(sum(three, dim=2), [orb%nao, orb%nao])
      call sap%destroy()
   end subroutine build_sap_potential

   subroutine sap_charge_convention(sap)
      !! Turn loaded SAP coefficients into the charge distributions they stand for
      !!
      !! In place, on the `env` the integrals read. See `build_sap_potential` for
      !! why the first two factors are needed. Every SAP shell is a single s
      !! function, so there is one contraction column and `libcint_gto_norm`
      !! takes `l = 0`.
      !!
      !! The third factor, `2 sqrt(pi)`, is libcint's and not the fit's: a
      !! three-centre integral carries `1/(2 sqrt(pi))` on its auxiliary index,
      !! from the unit shell that stands in for the missing fourth centre.
      !! **Density fitting never sees it** -- the two-centre metric carries the
      !! same factor squared, and `(mn|P) (P|Q)^-1 (Q|ls)` cancels it exactly --
      !! so this is the first caller here to use a three-centre integral on its
      !! own, and the first that has to put it back. Without it the potential is
      !! a uniform 3.54 times too weak, which still converges, just slowly, and
      !! so does not announce itself.
      type(czt_molecule_t), intent(inout) :: sap

      real(dp) :: alpha, raw
      integer :: ish, iprim, nprim, exp_at, coeff_at

      do ish = 1, sap%nbas
         nprim = sap%bas(LIBCINT_NPRIM_OF, ish)
         exp_at = sap%bas(LIBCINT_PTR_EXP, ish)
         coeff_at = sap%bas(LIBCINT_PTR_COEFF, ish)
         do iprim = 1, nprim
            alpha = sap%env(exp_at + iprim)
            raw = sap%env(coeff_at + iprim)/libcint_gto_norm(0, alpha)
            sap%env(coeff_at + iprim) = -raw*(alpha/PI)**1.5_dp*2.0_dp*sqrt(PI)
         end do
      end do
   end subroutine sap_charge_convention

   subroutine build_df_tensor(orb, aux, b, error, omega)
      !! B(mu nu, P) = sum_Q (mu nu | Q) [(P|Q)^(-1/2)]_QP
      !!
      !! (nao^2, naux). The fitted J and K are contractions of this one tensor,
      !! so it is formed once and kept rather than recomputed per iteration.
      !!
      !! The metric is factored by `fit_metric_factor`, which tries a Cholesky
      !! and falls back to the eigendecomposition where the auxiliary basis is
      !! too nearly linearly dependent for one.
      type(czt_molecule_t), intent(in) :: orb   !! Orbital basis
      type(czt_molecule_t), intent(in) :: aux   !! Auxiliary basis, same atoms
      real(dp), allocatable, intent(out) :: b(:, :)
      type(error_t), intent(inout) :: error
      real(dp), intent(in), optional :: omega
         !! Fit the *attenuated* kernel `erf(omega r)/r` instead of `1/r`, which
         !! is what a range-separated functional's long-range exchange needs.
         !!
         !! Both halves are attenuated, not just the three-centre one. The
         !! fitted approximation is
         !!
         !!     (mu nu|lam sig)_omega ~ sum_PQ (mu nu|P)_omega [J_omega]^-1_PQ (Q|lam sig)_omega
         !!
         !! so the metric has to be `(P|Q)_omega` as well. Mixing an attenuated
         !! three-centre tensor with a full-range metric is not a worse fit of
         !! the same thing -- it fits nothing, and the error does not shrink as
         !! the auxiliary basis grows, which is how it would be noticed.

      ! TODO(mqc): `vectors`, `values`, `nao`, `naux`, `i`, `j`, `kept` and
      ! `info` are never read -- leftovers from before the factorisation moved
      ! into `fit_metric_factor` and `metric_inverse_sqrt`.
      real(dp), allocatable :: metric(:, :), vectors(:, :), values(:), half(:, :)
      real(dp), allocatable :: three(:, :)
      logical :: cholesky
      real(dp), allocatable :: aux_bound(:)
      integer :: naux, nao, i, j, kept, info

      type(timing_report_t) :: clk

      ! One libcint call carries all three centres of (mu nu | P) and is
      ! spherical or Cartesian for all of them at once, so a Cartesian orbital
      ! basis fitted with a spherical auxiliary one cannot be expressed.
      if (orb%cartesian .neqv. aux%cartesian) then
         call error%set(ERROR_VALIDATION, "density fitting: the orbital basis is "// &
                        angular_form_name(orb%cartesian)//" and the auxiliary basis is "// &
                        angular_form_name(aux%cartesian)//". libcint builds all three "// &
                        "centres of a fitting integral in one form, so the two must "// &
                        "agree; choose an auxiliary basis of the same kind.")
         return
      end if

      nao = orb%nao
      naux = aux%nao

      call clk%start()
      call clk%begin("2-centre metric")
      if (present(omega)) then
         call two_centre(aux, metric, omega=omega)
      else
         call two_centre(aux, metric)
      end if
      call clk%lap()
      call clk%begin("3-centre integrals")
      ! The metric's diagonal is the auxiliary half of the Schwarz bound, and
      ! it is already in hand from the stage above.
      aux_bound = aux_shell_bounds(aux, metric)
      if (present(omega)) then
         call three_centre(orb, aux, three, omega=omega, aux_bound=aux_bound)
      else
         call three_centre(orb, aux, three, aux_bound=aux_bound)
      end if
      call clk%lap()

      call clk%begin("metric factor")
      call fit_metric_factor(metric, half, cholesky, error)
      call clk%lap()
      if (error%has_error()) return
      deallocate (metric)

      call clk%begin("B = (mn|Q) J^-1/2")
      call apply_fit(three, half, cholesky, b)
      call clk%lap()
      call clk%finish()
      call clk%report("density fitting")
   end subroutine build_df_tensor

   subroutine build_df_jfit(orb, aux, jfit, error, screen)
      !! The Coulomb-only density fit: raw `(mu nu|P)` for the kept pairs, and the metric factor
      !!
      !! The same two-centre metric, screen, shell pairs and libcint calls
      !! `build_df_tensor` makes, through the helpers it shares with
      !! `three_centre`; what it does not do is expand to the `nao^2` square or
      !! solve against the metric over every row. Fit the density instead with
      !! `df_jfit_coulomb`.
      type(czt_molecule_t), intent(in) :: orb   !! Orbital basis
      type(czt_molecule_t), intent(in) :: aux   !! Auxiliary basis, same atoms
      type(df_jfit_t), intent(out) :: jfit
      type(error_t), intent(inout) :: error
      logical, intent(in), optional :: screen
         !! Default true: the Schwarz screen of `three_centre`. False keeps every
         !! shell pair and triplet, which is what a test compares the screened
         !! build against.

      real(dp), allocatable :: metric(:, :), aux_bound(:), buf(:), q_pair(:, :)
      real(dp) :: q_bra
      logical :: screening
      integer, allocatable :: bas(:, :)
      real(dp), allocatable :: env(:)
      integer :: nbas_orb, nbas_aux, dummy, ipair, ish, jsh, ksh, di, dj, dk, io, jo, ko
      integer :: i, j, k, r, row0, kcol, ret, idx, npair
      type(c_ptr) :: opt
      type(timing_report_t) :: clk
      real(dp) :: dense_bytes
      character(len=160) :: line

      if (orb%cartesian .neqv. aux%cartesian) then
         call error%set(ERROR_VALIDATION, "density fitting: the orbital basis is "// &
                        angular_form_name(orb%cartesian)//" and the auxiliary basis is "// &
                        angular_form_name(aux%cartesian)//". libcint builds all three "// &
                        "centres of a fitting integral in one form, so the two must "// &
                        "agree; choose an auxiliary basis of the same kind.")
         return
      end if

      nbas_orb = orb%nbas
      nbas_aux = aux%nbas
      jfit%nao = orb%nao
      jfit%naux = aux%nao

      call clk%start()
      call clk%begin("2-centre metric")
      call two_centre(aux, metric)
      call clk%lap()

      call clk%begin("3-centre integrals (packed)")
      screening = .true.
      if (present(screen)) screening = screen
      if (screening) then
         aux_bound = aux_shell_bounds(aux, metric)
         call screened_pair_list(orb, aux_bound, jfit%pair_i, jfit%pair_j, npair, q_pair)
      else
         allocate (aux_bound(0), q_pair(0, 0))
         call screened_pair_list(orb, pair_i=jfit%pair_i, pair_j=jfit%pair_j, npair=npair)
      end if
      jfit%npair = npair

      ! Rows: one per function pair `mu >= nu` of each kept shell pair.
      allocate (jfit%pair_row(npair + 1))
      jfit%pair_row(1) = 0
      do ipair = 1, npair
         di = orb%shell_offset(jfit%pair_i(ipair) + 1) - orb%shell_offset(jfit%pair_i(ipair))
         dj = orb%shell_offset(jfit%pair_j(ipair) + 1) - orb%shell_offset(jfit%pair_j(ipair))
         if (jfit%pair_i(ipair) == jfit%pair_j(ipair)) then
            jfit%pair_row(ipair + 1) = jfit%pair_row(ipair) + di*(di + 1)/2
         else
            jfit%pair_row(ipair + 1) = jfit%pair_row(ipair) + di*dj
         end if
      end do
      jfit%nrow = jfit%pair_row(npair + 1)

      allocate (jfit%row_mu(jfit%nrow), jfit%row_nu(jfit%nrow))
      do ipair = 1, npair
         ish = jfit%pair_i(ipair)
         jsh = jfit%pair_j(ipair)
         di = orb%shell_offset(ish + 1) - orb%shell_offset(ish)
         dj = orb%shell_offset(jsh + 1) - orb%shell_offset(jsh)
         io = orb%shell_offset(ish)
         jo = orb%shell_offset(jsh)
         r = jfit%pair_row(ipair)
         do j = 1, dj
            do i = merge(j, 1, ish == jsh), di
               r = r + 1
               jfit%row_mu(r) = io + i
               jfit%row_nu(r) = jo + j
            end do
         end do
      end do

      allocate (jfit%raw(jfit%nrow, jfit%naux))
      ! First touch in parallel, for the reason `three_centre` gives.
      !$omp parallel do default(none) shared(jfit) private(kcol) schedule(static)
      do kcol = 1, jfit%naux
         jfit%raw(:, kcol) = 0.0_dp
      end do
      !$omp end parallel do

      call build_df_shell_table(orb, aux, bas, env, dummy)
      call df_three_centre_optimizer(orb, aux, bas, env, opt)

      !$omp parallel default(none) &
      !$omp    shared(orb, aux, bas, env, jfit, nbas_orb, nbas_aux, dummy, npair, opt, aux_bound, q_pair, &
      !$omp           screening) &
      !$omp    private(ipair, ish, jsh, ksh, di, dj, dk, io, jo, ko, i, j, k, r, row0, ret, idx, buf, q_bra)
      allocate (buf(max_block(orb)**2*max_block(aux)))
      !$omp do schedule(dynamic)
      do ipair = 1, npair
         ish = jfit%pair_i(ipair)
         jsh = jfit%pair_j(ipair)
         di = shell_dim(orb%cartesian, ish - 1, bas)
         dj = shell_dim(orb%cartesian, jsh - 1, bas)
         io = orb%shell_offset(ish)
         jo = orb%shell_offset(jsh)
         row0 = jfit%pair_row(ipair)
         q_bra = 0.0_dp
         if (screening) q_bra = q_pair(ish, jsh)
         do ksh = 1, nbas_aux
            ! The same per-triplet test `three_centre` applies.
            if (screening) then
               if (q_bra*aux_bound(ksh) < DF_PAIR_SCREEN) cycle
            end if
            dk = shell_dim(orb%cartesian, nbas_orb + ksh - 1, bas)
            ko = aux%shell_offset(ksh)
            call df_three_centre_block(orb, aux, bas, env, dummy, opt, ish, jsh, ksh, buf, ret)
            if (ret == 0) cycle
            do k = 1, dk
               r = row0
               do j = 1, dj
                  do i = merge(j, 1, ish == jsh), di
                     r = r + 1
                     idx = i + (j - 1)*di + (k - 1)*di*dj
                     jfit%raw(r, ko + k) = buf(idx)
                  end do
               end do
            end do
         end do
      end do
      !$omp end do
      deallocate (buf)
      !$omp end parallel
      call libcint_del_optimizer(opt)
      call clk%lap()

      call clk%begin("metric factor")
      call fit_metric_factor(metric, jfit%factor, jfit%cholesky, error)
      call clk%lap()
      if (error%has_error()) return
      call clk%finish()
      call clk%report("density fitting (J only)")

      dense_bytes = 8.0_dp*real(orb%nao, dp)**2*real(aux%nao, dp)
      write (line, "(a,i0,a,i0,a,f9.3,a,f9.3,a)") "    J fit: ", jfit%nrow, " of ", &
         orb%nao*(orb%nao + 1)/2, " function pairs kept, ", jfit%bytes()/1.0e9_dp, &
         " GB against ", dense_bytes/1.0e9_dp, " GB for the dense tensor"
      call logger%verbose(trim(line))
   end subroutine build_df_jfit

   subroutine df_jfit_coulomb(jfit, density, j_mat)
      !! The fitted Coulomb matrix `J_mn = sum_P (mn|P) c_P` for a symmetric density
      !!
      !! `d_P = sum_ls (P|ls) D_ls`, `c = J^-1 d` by the factor `build_df_jfit`
      !! kept (two triangular solves, or two products with `J^(-1/2)` where the
      !! metric was too nearly singular for a Cholesky), then back through the
      !! same integrals. Equal to `B (B^T D)` of the dense path.
      !!
      !! Off-diagonal function pairs stand for both `(mu nu)` and `(nu mu)`, so
      !! they enter `d` with `D_mn + D_nm`; the diagonal ones once. `j_mat` is
      !! filled in both triangles.
      type(df_jfit_t), intent(in) :: jfit
      real(dp), intent(in) :: density(:, :)   !! `(nao, nao)`
      real(dp), intent(out) :: j_mat(:, :)    !! `(nao, nao)`

      real(dp), allocatable :: dvec(:), d(:), c(:, :), tmp(:), jvec(:), j_local(:)
      integer :: p0, p1, r, mu, nu, naux

      naux = jfit%naux
      allocate (dvec(jfit%nrow), d(naux), c(naux, 1), tmp(naux), jvec(jfit%nrow))

      do r = 1, jfit%nrow
         mu = jfit%row_mu(r)
         nu = jfit%row_nu(r)
         if (mu == nu) then
            dvec(r) = density(mu, mu)
         else
            dvec(r) = density(mu, nu) + density(nu, mu)
         end if
      end do

      !$omp parallel do default(none) shared(jfit, dvec, d, naux) private(p0, p1) schedule(static)
      do p0 = 1, naux, DF_AUX_CHUNK
         p1 = min(p0 + DF_AUX_CHUNK - 1, naux)
         call pic_gemv(jfit%raw(:, p0:p1), dvec, d(p0:p1), trans_a="T")
      end do
      !$omp end parallel do

      if (jfit%cholesky) then
         ! J = U^T U, so c = U^-1 U^-T d.
         c(:, 1) = d
         call pic_trsm(jfit%factor, c, side="L", uplo="U", transa="T")
         call pic_trsm(jfit%factor, c, side="L", uplo="U", transa="N")
      else
         call pic_gemv(jfit%factor, d, tmp)
         call pic_gemv(jfit%factor, tmp, c(:, 1))
      end if

      jvec = 0.0_dp
      !$omp parallel default(none) shared(jfit, c, jvec, naux) private(p0, p1, j_local)
      allocate (j_local(jfit%nrow))
      j_local = 0.0_dp
      !$omp do schedule(static)
      do p0 = 1, naux, DF_AUX_CHUNK
         p1 = min(p0 + DF_AUX_CHUNK - 1, naux)
         call pic_gemv(jfit%raw(:, p0:p1), c(p0:p1, 1), j_local, beta=1.0_dp)
      end do
      !$omp end do
      !$omp critical(mqc_df_jfit_coulomb)
      jvec = jvec + j_local
      !$omp end critical(mqc_df_jfit_coulomb)
      deallocate (j_local)
      !$omp end parallel

      ! Pairs the screen removed have no row and their elements are zero.
      j_mat = 0.0_dp
      do r = 1, jfit%nrow
         j_mat(jfit%row_mu(r), jfit%row_nu(r)) = jvec(r)
         j_mat(jfit%row_nu(r), jfit%row_mu(r)) = jvec(r)
      end do
   end subroutine df_jfit_coulomb

   pure function df_jfit_bytes(this) result(n)
      !! Bytes held by the packed integrals, the factor and the row maps
      class(df_jfit_t), intent(in) :: this
      real(dp) :: n

      n = 0.0_dp
      if (allocated(this%raw)) n = n + 8.0_dp*real(size(this%raw), dp)
      if (allocated(this%factor)) n = n + 8.0_dp*real(size(this%factor), dp)
      if (allocated(this%row_mu)) n = n + 8.0_dp*real(size(this%row_mu), dp)
   end function df_jfit_bytes

   subroutine fit_metric_factor(metric, factor, cholesky, error)
      !! Factor the fitting metric, the cheap way if it will take one
      !!
      !! The inverse square root is an eigendecomposition, about 9 n^3, leaving a
      !! full matrix the fit multiplies by at 2 m n^2. A Cholesky is n^3/3 and
      !! leaves a triangle the fit *solves against* at m n^2.
      !!
      !! A fitting basis is close to linearly dependent by construction and a
      !! Cholesky of a near-singular matrix stops rather than degrading, so it is
      !! attempted and its `info` believed. **Which one ran changes how `factor`
      !! is applied**, so it is returned rather than inferred.
      real(dp), intent(in) :: metric(:, :)
      real(dp), allocatable, intent(out) :: factor(:, :)
      logical, intent(out) :: cholesky
         !! True: `factor` holds U with J = U^T U, upper triangle only.
         !! False: `factor` holds J^(-1/2) in full.
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: trial(:, :)
      integer :: info

      ! On a copy, because a failed factorisation leaves the matrix partly
      ! overwritten and the fallback needs it intact.
      trial = metric
      call pic_potrf(trial, uplo="U", info=info)
      cholesky = (info == 0)
      if (cholesky) then
         call move_alloc(trial, factor)
         return
      end if

      deallocate (trial)
      call metric_inverse_sqrt(metric, factor, error)
   end subroutine fit_metric_factor

   subroutine apply_fit(three, factor, cholesky, b)
      !! B = (mn|Q) J^(-1/2), however the metric was factored
      !!
      !! **Split over rows, not columns.** A block of the auxiliary index per
      !! thread needs *all* of the three-centre tensor for every block, which at
      !! 560 functions is eighty-odd passes over 6.7 GB. Splitting the pair index
      !! gives each thread its own slice, so the tensor is read once; a row panel
      !! is strided, so each is packed into BLAS and unpacked out of it.
      !!
      !! Correct whether or not the BLAS is itself threaded: OpenMP nesting is
      !! off by default, so a threaded MKL called from inside this region runs
      !! sequential.
      !!
      !! The Cholesky path solves **in place** and hands the tensor on, where the
      !! other needs a second array the size of the first.
      real(dp), allocatable, intent(inout) :: three(:, :)
         !! (npair, naux). Consumed either way: moved to `b` on the Cholesky
         !! path, deallocated on the other.
      real(dp), intent(in) :: factor(:, :)
      logical, intent(in) :: cholesky
      real(dp), allocatable, intent(out) :: b(:, :)

      integer :: r0, r1, npair, naux, rows

      npair = size(three, 1)
      naux = size(factor, 2)
      rows = metric_panel_rows(naux, npair)

      if (cholesky) then
         ! B U = (mn|Q), so B B^T = (mn|Q) (U^T U)^-1 (Q|rs) = (mn|Q) J^-1 (Q|rs),
         ! which is the fitted integral. Only the upper triangle is read, and
         ! `potrf` left the rest as the metric was.
         !$omp parallel do default(none) &
         !$omp    shared(three, factor, npair, rows) private(r0, r1) schedule(static)
         do r0 = 1, npair, rows
            r1 = min(r0 + rows - 1, npair)
            call pic_trsm(factor, three(r0:r1, :), side="R", uplo="U")
         end do
         !$omp end parallel do
         call move_alloc(three, b)
      else
         allocate (b(npair, naux))
         !$omp parallel do default(none) &
         !$omp    shared(three, factor, b, npair, rows) private(r0, r1) schedule(static)
         do r0 = 1, npair, rows
            r1 = min(r0 + rows - 1, npair)
            call pic_gemm(three(r0:r1, :), factor, b(r0:r1, :))
         end do
         !$omp end parallel do
         deallocate (three)
      end if
   end subroutine apply_fit

   pure function metric_panel_rows(naux, npair) result(rows)
      !! How many pair functions to fit the metric for at once
      !!
      !! A larger panel amortises its pack and unpack over more arithmetic, but
      !! the packed copy is per-thread and live for the whole call. The budget is
      !! per panel and deliberately small: the packing costs two passes over the
      !! tensor whatever the panel size, so all a larger one buys is the GEMM's
      !! shape.
      integer, intent(in) :: naux, npair
      integer :: rows

      rows = int(max(1.0_dp, DF_METRIC_PANEL_BYTES/(8.0_dp*real(max(naux, 1), dp))))
      rows = max(1, min(rows, npair))
   end function metric_panel_rows

   subroutine metric_inverse_sqrt(metric, half, error, n_dropped)
      !! J^(-1/2) = U s^(-1/2) U^T over the modes that survive the threshold
      !!
      !! **The fallback, not the usual path.** `fit_metric_factor` tries a
      !! Cholesky first; this is what happens when a near-singular metric stops
      !! it, and it degrades by dropping the offending modes instead.
      !!
      !! Divide-and-conquer rather than the QR iteration: the same eigenvectors
      !! to the tolerance that matters here, several times faster at the
      !! two-to-three thousand auxiliary functions this is reached with.
      real(dp), intent(in) :: metric(:, :)
      real(dp), allocatable, intent(out) :: half(:, :)
      type(error_t), intent(inout) :: error
      integer, intent(out), optional :: n_dropped
         !! Modes at or below `FIT_METRIC_THRESHOLD`, which are zeroed rather
         !! than inverted. A derivative of the fit taken as `-J^-1 dJ J^-1` is
         !! exact only when this is zero.

      real(dp), allocatable :: vectors(:, :), values(:), scaled(:, :)
      integer :: naux, i, kept, info

      naux = size(metric, 1)
      allocate (vectors(naux, naux), values(naux))
      vectors = metric
      call pic_syevd(vectors, values, jobz="V", uplo="U", info=info)
      if (info /= 0) then
         call error%set(ERROR_VALIDATION, "density fitting: the metric would not diagonalise")
         return
      end if

      kept = count(values > FIT_METRIC_THRESHOLD)
      if (present(n_dropped)) n_dropped = naux - kept
      if (kept == 0) then
         call error%set(ERROR_VALIDATION, "density fitting: the auxiliary metric is singular")
         return
      end if

      ! U s^(-1/2) U^T as one gemm rather than naux^2 strided vector updates.
      ! Dropped modes are zeroed in the scaled copy, which is how they stay out
      ! of the product.
      allocate (scaled(naux, naux))
      do i = 1, naux
         if (values(i) > FIT_METRIC_THRESHOLD) then
            scaled(:, i) = vectors(:, i)/sqrt(values(i))
         else
            scaled(:, i) = 0.0_dp
         end if
      end do

      allocate (half(naux, naux))
      call pic_gemm(scaled, vectors, half, transb="T")
      deallocate (scaled)
   end subroutine metric_inverse_sqrt

   subroutine build_df_mo_tensor(orb, aux, c_occ, c_vir, bia, error, fast_factor, b_ao_in)
      !! B^P_ia directly, transforming to MO before fitting rather than after
      !!
      !! `build_df_tensor` fits first and hands back B(mu nu, P), which is what a
      !! Fock build wants. A correlation treatment reads only the
      !! occupied-virtual block, so fitting the whole AO pair space to get there
      !! throws most of the work away: the metric contraction is nao^2 by naux by
      !! naux applied to the AO tensor and n_occ*n_vir by naux by naux applied
      !! after the transform.
      !!
      !! Laid out (n_vir, naux, n_occ) so one occupied orbital's block is
      !! contiguous, which is the shape the energy step hands to BLAS.
      type(czt_molecule_t), intent(in) :: orb, aux
      real(dp), intent(in) :: c_occ(:, :)   !! (nao, n_occ), correlated occupied only
      real(dp), intent(in) :: c_vir(:, :)   !! (nao, n_vir)
      real(dp), allocatable, intent(out) :: bia(:, :, :)
      type(error_t), intent(inout) :: error
      logical, intent(in), optional :: fast_factor
         !! Passed to `build_df_mo_block`; see there. Off by default.
      real(dp), intent(in), optional :: b_ao_in(:, :)
         !! Passed to `build_df_mo_block`; see there.

      real(dp), allocatable :: fitted(:, :)
      integer :: naux, n_o, n_v, p_index, i

      n_o = size(c_occ, 2)
      n_v = size(c_vir, 2)

      call build_df_mo_block(orb, aux, c_occ, c_vir, fitted, error, fast_factor=fast_factor, &
                             b_ao_in=b_ao_in)
      if (error%has_error()) return
      naux = size(fitted, 2)

      ! Threaded for the same reason the three-centre tensor's zeroing is: the
      ! first touch of a multi-gigabyte array is page faults rather than
      ! arithmetic, and on a multi-socket node it decides which socket each page
      ! lives on.
      allocate (bia(n_v, naux, n_o))
      !$omp parallel do default(none) shared(bia, fitted, naux, n_o) &
      !$omp    private(p_index, i) schedule(static)
      do p_index = 1, naux
         do i = 1, n_o
            ! `fitted` is flattened (i, a), so one occupied orbital's virtuals
            ! sit at stride n_o.
            bia(:, p_index, i) = fitted(i::n_o, p_index)
         end do
      end do
      !$omp end parallel do
      deallocate (fitted)
   end subroutine build_df_mo_tensor

   subroutine build_df_mo_block(orb, aux, c_left, c_right, b, error, fast_factor, b_ao_in)
      !! B^P_pq for any two coefficient blocks, laid out (pq, P)
      !!
      !! The general form of `build_df_mo_tensor`, which assumes
      !! occupied-virtual because MP2 wants nothing else; coupled cluster wants
      !! every block, so the choice is the caller's.
      !!
      !! The compound index runs left-fastest, `pq = (q-1) n_left + p`, which is
      !! the layout that makes `B B^T` the fitted `(pq|rs)` with no repacking.
      type(czt_molecule_t), intent(in) :: orb, aux
      real(dp), intent(in) :: c_left(:, :), c_right(:, :)   !! (nao, n_left), (nao, n_right)
      real(dp), allocatable, intent(out) :: b(:, :)         !! (n_left*n_right, naux)
      type(error_t), intent(inout) :: error
      real(dp), intent(in), optional :: b_ao_in(:, :)
         !! An AO-basis fitted tensor `B(mu nu, P)` already built for this
         !! orbital and auxiliary pair, from a fitted SCF.
         !!
         !! **The transform and the metric commute**, one acting on the pair
         !! index and the other on the auxiliary one:
         !!
         !!    sum_mn C_mi C_na [sum_Q (mn|Q) M_QP] = sum_Q (ia|Q) M_QP
         !!
         !! so transforming an already-fitted tensor gives what transforming and
         !! then fitting gives, and this reduces to the transform. Any factor `M`
         !! will do, Cholesky included: what the caller contracts is `B B^T`, and
         !! `M M^T = J^-1` either way.
      logical, intent(in), optional :: fast_factor
         !! Allow the Cholesky factor, which is much cheaper to form and to
         !! apply. **Off by default:** the two factors agree in `B B^T` and in
         !! nothing else, so a caller that only ever contracts B with another B
         !! may have it and one that pairs B with a separately built `J^(-1/2)`
         !! may not. The RI-MP2 gradient does the latter, and the fast factor
         !! there is wrong in the first figure while the energy stays right to
         !! 1e-11.

      real(dp), allocatable :: metric(:, :), half(:, :)
      logical :: cholesky, allow_fast
      real(dp), allocatable :: aux_bound(:)
      real(dp), allocatable :: ovl(:, :)
      integer :: nao, naux, n_l, n_r

      if (orb%cartesian .neqv. aux%cartesian) then
         call error%set(ERROR_VALIDATION, "density fitting: the orbital basis is "// &
                        angular_form_name(orb%cartesian)//" and the auxiliary basis is "// &
                        angular_form_name(aux%cartesian)//". libcint builds all three "// &
                        "centres of a fitting integral in one form, so the two must "// &
                        "agree; choose an auxiliary basis of the same kind.")
         return
      end if

      nao = orb%nao
      naux = aux%nao
      n_l = size(c_left, 2)
      n_r = size(c_right, 2)

      ! An open shell can have a spin with nothing to correlate.
      if (min(n_l, n_r) == 0) then
         allocate (b(n_l*n_r, naux))
         return
      end if

      if (present(b_ao_in)) then
         allocate (b(n_l*n_r, naux))
         call transform_pair_index(b_ao_in, c_left, c_right, b, nao, n_l, n_r)
         return
      end if

      call two_centre(aux, metric)
      ! Taken before the factorisation consumes it.
      aux_bound = aux_shell_bounds(aux, metric)
      allow_fast = .false.
      if (present(fast_factor)) allow_fast = fast_factor
      if (allow_fast) then
         call fit_metric_factor(metric, half, cholesky, error)
      else
         cholesky = .false.
         call metric_inverse_sqrt(metric, half, error)
      end if
      if (error%has_error()) return
      deallocate (metric)

      ! (mu nu|P) -> (pq|P). Transforming before fitting rather than after keeps
      ! the metric contraction off the AO pair space.
      call three_centre_mo(orb, aux, c_left, c_right, ovl, aux_bound)

      call apply_fit(ovl, half, cholesky, b)
      deallocate (half)
   end subroutine build_df_mo_block

   subroutine three_centre_mo(orb, aux, c_left, c_right, mo, aux_bound)
      !! (pq | P) straight from the integrals, never holding (mu nu | P)
      !!
      !! `three_centre` followed by `transform_pair_index`, one auxiliary shell
      !! at a time: the same integrals through the same two products, so the
      !! same numbers. What it does not have is the `nao^2 * naux` array
      !! between them, which outgrows the result by `nao^2/(n_left n_right)`.
      type(czt_molecule_t), intent(in) :: orb, aux
      real(dp), intent(in) :: c_left(:, :), c_right(:, :)   !! (nao, n_left), (nao, n_right)
      real(dp), allocatable, intent(out) :: mo(:, :)        !! (n_left*n_right, naux)
      real(dp), intent(in) :: aux_bound(:)                  !! As for `three_centre`

      integer, allocatable :: bas(:, :), pair_i(:), pair_j(:)
      real(dp), allocatable :: env(:), buf(:), q_pair(:, :), slab(:, :, :), tmp(:, :), full(:)
      type(c_ptr) :: opt
      integer :: dummy, npair, nao, n_l, n_r
      integer :: ipair, ish, jsh, ksh, di, dj, dk, i, j, k, io, jo, ko, ret, idx

      nao = orb%nao
      n_l = size(c_left, 2)
      n_r = size(c_right, 2)
      call build_df_shell_table(orb, aux, bas, env, dummy)
      call screened_pair_list(orb, aux_bound, pair_i, pair_j, npair, q_pair)
      call df_three_centre_optimizer(orb, aux, bas, env, opt)
      allocate (mo(n_l*n_r, aux%nao))

      ! Threaded over auxiliary shells, each of which owns its columns of `mo`.
      ! A thread holds one shell's worth of AO pairs, `nao^2` times the largest
      ! auxiliary shell.
      !$omp parallel default(none) &
      !$omp    shared(orb, aux, bas, env, dummy, opt, npair, pair_i, pair_j, q_pair, aux_bound, &
      !$omp           c_left, c_right, mo, nao, n_l, n_r) &
      !$omp    private(ipair, ish, jsh, ksh, di, dj, dk, i, j, k, io, jo, ko, ret, idx, &
      !$omp            buf, slab, tmp, full)
      allocate (buf(max_block(orb)**2*max_block(aux)))
      allocate (slab(nao, nao, max_block(aux)), tmp(n_l, nao), full(n_l*n_r))
      !$omp do schedule(dynamic)
      do ksh = 1, aux%nbas
         ko = aux%shell_offset(ksh)
         dk = aux%shell_offset(ksh + 1) - ko
         slab(:, :, 1:dk) = 0.0_dp
         do ipair = 1, npair
            ish = pair_i(ipair)
            jsh = pair_j(ipair)
            if (q_pair(ish, jsh)*aux_bound(ksh) < DF_PAIR_SCREEN) cycle
            call df_three_centre_block(orb, aux, bas, env, dummy, opt, ish, jsh, ksh, buf, ret)
            if (ret == 0) cycle
            io = orb%shell_offset(ish)
            di = orb%shell_offset(ish + 1) - io
            jo = orb%shell_offset(jsh)
            dj = orb%shell_offset(jsh + 1) - jo
            do k = 1, dk
               do j = 1, dj
                  do i = 1, di
                     idx = i + (j - 1)*di + (k - 1)*di*dj
                     slab(io + i, jo + j, k) = buf(idx)
                     slab(jo + j, io + i, k) = buf(idx)
                  end do
               end do
            end do
         end do
         do k = 1, dk
            call df_mo_slice(slab(:, :, k), c_left, c_right, tmp, full, nao, n_l, n_r)
            mo(:, ko + k) = full
         end do
      end do
      !$omp end do
      deallocate (buf, slab, tmp, full)
      !$omp end parallel

      call libcint_del_optimizer(opt)
   end subroutine three_centre_mo

   subroutine transform_pair_index(ao, c_left, c_right, mo, nao, n_l, n_r)
      !! (mu nu | P) -> (pq | P), for every auxiliary function
      !!
      !! Threaded over P, which needs no reduction: an auxiliary function owns
      !! its column of the result outright, and only the scratch is private.
      !!
      !! Indifferent to whether the input has been fitted, since the transform
      !! acts on the pair index and a metric on the auxiliary one.
      integer, intent(in) :: nao, n_l, n_r
      real(dp), intent(in) :: ao(:, :)        !! (nao*nao, naux)
      real(dp), intent(in) :: c_left(:, :), c_right(:, :)
      real(dp), intent(out) :: mo(:, :)       !! (n_l*n_r, naux)

      real(dp), allocatable :: tmp(:, :), full(:)
      integer :: p_index, naux

      naux = size(ao, 2)
      !$omp parallel default(none) &
      !$omp    shared(ao, c_left, c_right, mo, nao, n_l, n_r, naux) &
      !$omp    private(p_index, tmp, full)
      allocate (tmp(n_l, nao), full(n_l*n_r))
      !$omp do schedule(static)
      do p_index = 1, naux
         call df_mo_slice(ao(:, p_index), c_left, c_right, tmp, full, nao, n_l, n_r)
         mo(:, p_index) = full
      end do
      !$omp end do
      deallocate (tmp, full)
      !$omp end parallel
   end subroutine transform_pair_index

   subroutine df_mo_slice(three_p, c_left, c_right, tmp, full, nao, n_l, n_r)
      !! (mu nu|P) -> (pq|P) for one auxiliary function
      !!
      !! `three_p` is explicit-shape against a contiguous rank-1 actual argument
      !! -- sequence association -- so a column of the three-centre tensor is
      !! seen as the (nao, nao) matrix it already is, with no `reshape` copy.
      !! `full` runs the same trick in the other direction, shaped (n_l, n_r)
      !! here and flat in the caller's `ovl`.
      integer, intent(in) :: nao, n_l, n_r
      real(dp), intent(in) :: three_p(nao, nao)
      real(dp), intent(in) :: c_left(:, :), c_right(:, :)
      real(dp), intent(inout) :: tmp(:, :)
      real(dp), intent(inout) :: full(n_l, n_r)

      call pic_gemm(c_left, three_p, tmp, transa="T")
      call pic_gemm(tmp, c_right, full)
   end subroutine df_mo_slice

   function aux_shell_bounds(aux, metric) result(q)
      !! `sqrt(max_P (P|P))` within each auxiliary shell
      !!
      !! The auxiliary half of the Schwarz bound on `(mn|P)`, per shell so the
      !! screen can distinguish a tight fitting function from a diffuse one. The
      !! metric's diagonal is all it needs, and every caller has the metric
      !! already.
      type(czt_molecule_t), intent(in) :: aux
      real(dp), intent(in) :: metric(:, :)
      real(dp), allocatable :: q(:)

      integer :: ksh, k, k0, k1
      real(dp) :: largest

      allocate (q(aux%nbas))
      do ksh = 1, aux%nbas
         k0 = aux%shell_offset(ksh) + 1
         k1 = aux%shell_offset(ksh + 1)
         largest = 0.0_dp
         do k = k0, k1
            largest = max(largest, abs(metric(k, k)))
         end do
         q(ksh) = sqrt(largest)
      end do
   end function aux_shell_bounds

   subroutine shell_pair_bounds(mol, q)
      !! `Q_MN = sqrt(max |(MN|MN)|)` for every shell pair
      !!
      !! One number per shell pair, depending on the basis and the geometry and
      !! not on the density, so a whole calculation reuses one set.
      !!
      !! A near-duplicate of `schwarz_bounds` in `mqc_czt_direct` rather than
      !! a call to it, because that module depends on this one. Threaded, where
      !! that one is not.
      type(czt_molecule_t), intent(in) :: mol
      real(dp), allocatable, intent(out) :: q(:, :)

      real(dp), allocatable :: buf(:)
      integer :: shls(4)
      integer :: ish, jsh, di, dj, ret

      allocate (q(mol%nbas, mol%nbas))
      q = 0.0_dp

      !$omp parallel default(none) shared(mol, q) &
      !$omp    private(ish, jsh, di, dj, ret, shls, buf)
      allocate (buf(max_block(mol)**4))
      !$omp do schedule(dynamic)
      do ish = 1, mol%nbas
         di = shell_dim(mol%cartesian, ish - 1, mol%bas)
         do jsh = 1, ish
            dj = shell_dim(mol%cartesian, jsh - 1, mol%bas)
            shls = [ish - 1, jsh - 1, ish - 1, jsh - 1]
            ret = two_electron_block(mol%cartesian, buf, shls, mol%atm, mol%natm, &
                                     mol%bas, mol%nbas, mol%env)
            if (ret == 0) cycle
            q(ish, jsh) = sqrt(maxval(abs(buf(1:(di*dj)**2))))
            q(jsh, ish) = q(ish, jsh)
         end do
      end do
      !$omp end do
      deallocate (buf)
      !$omp end parallel
   end subroutine shell_pair_bounds

   subroutine two_centre(aux, metric, omega)
      !! (P|Q) over the auxiliary basis
      !!
      !! `omega` switches the kernel to `erf(omega r)/r`, for a range-separated
      !! functional's long-range exchange. libcint takes it through `env` rather
      !! than a different entry point, so the attenuated metric is the same loop
      !! over a modified copy.
      !!
      !! **The slot is one-based here and zero-based in libcint's headers**, so
      !! it is `LIBCINT_PTR_RANGE_OMEGA + 1`. Getting it wrong is silent: the
      !! neighbouring slot is ignored by a two-centre integral, so the
      !! "attenuated" metric comes back full-range.
      type(czt_molecule_t), intent(in) :: aux
      real(dp), allocatable, intent(out) :: metric(:, :)
      real(dp), intent(in), optional :: omega

      real(dp), allocatable :: buf(:), env_local(:)
      integer :: shls(2)
      integer :: ish, jsh, di, dj, i, j, io, jo, ret

      allocate (metric(aux%nao, aux%nao))
      metric = 0.0_dp
      allocate (buf(max_block(aux)**2))

      ! A copy, because `aux%env` is shared and an attenuated build must not
      ! leave the omega set behind for the next caller.
      env_local = aux%env
      if (present(omega)) env_local(LIBCINT_PTR_RANGE_OMEGA + 1) = omega

      do ish = 1, aux%nbas
         di = shell_dim(aux%cartesian, ish - 1, aux%bas)
         io = aux%shell_offset(ish)
         do jsh = 1, aux%nbas
            dj = shell_dim(aux%cartesian, jsh - 1, aux%bas)
            jo = aux%shell_offset(jsh)
            shls = [ish - 1, jsh - 1]
            if (aux%cartesian) then
               ret = libcint_2c2e_cart(buf, shls, aux%atm, aux%natm, aux%bas, aux%nbas, &
                                       env_local)
            else
               ret = libcint_2c2e_sph(buf, shls, aux%atm, aux%natm, aux%bas, aux%nbas, &
                                      env_local)
            end if
            if (ret == 0) cycle
            do j = 1, dj
               do i = 1, di
                  metric(io + i, jo + j) = buf(i + (j - 1)*di)
               end do
            end do
         end do
      end do
   end subroutine two_centre

   subroutine mixed_basis_overlap(orb, aux, overlap, error)
      !! The overlap between two different bases on the same atoms
      !!
      !!     S_mixed(mu, k) = < chi_mu | phi_k >
      !!
      !! with `chi` the orbital basis the SCF ran in and `phi` a second basis --
      !! for the quasi-atomic construction, the free-atom minimal basis the
      !! molecular orbitals are projected onto, every space of which is defined
      !! by an SVD of this matrix.
      !!
      !! Built on `build_df_shell_table` rather than concatenating the two bases
      !! again. The dummy shell that table appends for three-centre calls is not
      !! referenced here; a one-electron call names two centres and stops.
      type(czt_molecule_t), intent(in) :: orb   !! Orbital basis
      type(czt_molecule_t), intent(in) :: aux   !! Second basis, same atoms
      real(dp), allocatable, intent(out) :: overlap(:, :)  !! (orb%nao, aux%nao)
      type(error_t), intent(inout) :: error

      integer, allocatable :: bas(:, :)
      real(dp), allocatable :: env(:), buf(:)
      integer :: shls(2)
      integer :: nbas_orb, dummy, ish, jsh, di, dj, i, j, io, jo, ret

      if (error%has_error()) return

      ! One angular convention runs the whole call, as it does for the
      ! three-centre fit: the entry point is chosen once, so a mismatched pair
      ! would silently be integrated as whichever the branch below picked.
      if (orb%cartesian .neqv. aux%cartesian) then
         call error%set(ERROR_VALIDATION, "mixed-basis overlap: the two bases must "// &
                        "use the same angular form. libcint takes one convention "// &
                        "for the whole call, so a mismatch would integrate one of "// &
                        "them in a form it was not built in.")
         return
      end if

      if (orb%natm /= aux%natm) then
         call error%set(ERROR_VALIDATION, "mixed-basis overlap: the two bases are "// &
                        "on different numbers of atoms, so they do not describe "// &
                        "the same molecule.")
         return
      end if

      call build_df_shell_table(orb, aux, bas, env, dummy)
      nbas_orb = orb%nbas

      allocate (overlap(orb%nao, aux%nao))
      overlap = 0.0_dp
      allocate (buf(max(max_block(orb), max_block(aux))**2))

      do ish = 1, nbas_orb
         di = shell_dim(orb%cartesian, ish - 1, bas)
         io = orb%shell_offset(ish)
         do jsh = 1, aux%nbas
            dj = shell_dim(orb%cartesian, nbas_orb + jsh - 1, bas)
            jo = aux%shell_offset(jsh)
            shls = [ish - 1, nbas_orb + jsh - 1]

            if (orb%cartesian) then
               ret = libcint_1e_ovlp_cart(buf, shls, orb%atm, orb%natm, bas, &
                                          nbas_orb + aux%nbas, env)
            else
               ret = libcint_1e_ovlp_sph(buf, shls, orb%atm, orb%natm, bas, &
                                         nbas_orb + aux%nbas, env)
            end if
            if (ret == 0) cycle   ! screened away, leave the block zero

            do j = 1, dj
               do i = 1, di
                  overlap(io + i, jo + j) = buf(i + (j - 1)*di)
               end do
            end do
         end do
      end do

      deallocate (bas, env, buf)
   end subroutine mixed_basis_overlap

   subroutine build_df_shell_table(orb, aux, bas, env, dummy)
      !! Orbital and auxiliary shells in one table, as libcint needs them
      !!
      !! libcint addresses all four centres of a three-centre call by index into
      !! a single shell table, so the two bases are concatenated and the
      !! auxiliary env offsets shifted past the orbital env. The fourth index
      !! names a dummy s shell of zero exponent, which is how libcint spells
      !! "only three centres".
      !!
      !! Shared by the energy's `three_centre` and the gradient's derivative
      !! equivalents: two constructions would agree until one was edited, and the
      !! failure would be a fitted quantity differentiated in a basis it was not
      !! built in.
      type(czt_molecule_t), intent(in) :: orb, aux
      integer, allocatable, intent(out) :: bas(:, :)
      real(dp), allocatable, intent(out) :: env(:)
      integer, intent(out) :: dummy   !! 1-based index of the dummy shell

      integer :: nbas_orb, nbas_aux, n_env_orb, ish

      nbas_orb = orb%nbas
      nbas_aux = aux%nbas
      n_env_orb = size(orb%env)

      allocate (bas(LIBCINT_BAS_SLOTS, nbas_orb + nbas_aux + 1))
      allocate (env(n_env_orb + size(aux%env) + 1))
      bas = 0
      env = 0.0_dp
      env(1:n_env_orb) = orb%env
      env(n_env_orb + 1:n_env_orb + size(aux%env)) = aux%env

      bas(:, 1:nbas_orb) = orb%bas
      bas(:, nbas_orb + 1:nbas_orb + nbas_aux) = aux%bas
      do ish = 1, nbas_aux
         bas(LIBCINT_PTR_EXP, nbas_orb + ish) = aux%bas(LIBCINT_PTR_EXP, ish) + n_env_orb
         bas(LIBCINT_PTR_COEFF, nbas_orb + ish) = aux%bas(LIBCINT_PTR_COEFF, ish) + n_env_orb
      end do

      dummy = nbas_orb + nbas_aux + 1
      bas(LIBCINT_ATOM_OF, dummy) = 0
      bas(LIBCINT_ANG_OF, dummy) = 0
      bas(LIBCINT_NPRIM_OF, dummy) = 1
      bas(LIBCINT_NCTR_OF, dummy) = 1
      bas(LIBCINT_PTR_EXP, dummy) = size(env) - 1
      bas(LIBCINT_PTR_COEFF, dummy) = size(env) - 1
      env(size(env)) = 0.0_dp
   end subroutine build_df_shell_table

   subroutine three_centre(orb, aux, three, omega, aux_bound)
      !! (mu nu | P), flattened to (nao*nao, naux)
      !!
      !! One convention runs the whole call, `orb%cartesian`, auxiliary shells
      !! included. The callers have already refused the case where the two bases
      !! disagree, so that is not a choice made here.
      type(czt_molecule_t), intent(in) :: orb, aux
      real(dp), allocatable, intent(out) :: three(:, :)
      real(dp), intent(in), optional :: omega
         !! Attenuate the kernel to `erf(omega r)/r`, for the long-range
         !! exchange of a range-separated functional. See `two_centre` for why
         !! the slot index is what it is.
      real(dp), intent(in), optional :: aux_bound(:)
         !! `sqrt(max_P (P|P))` over each auxiliary *shell*, the other half of
         !! the Schwarz bound on `(mn|P)`. Per shell rather than one global
         !! maximum, which is where most of the screening is: the global maximum
         !! is set by the tightest core-like fitting function, and asks only
         !! whether a pair can reach *any* auxiliary function.
         !!
         !! **Absent means no screening**, so a caller that has not thought about
         !! it gets every triplet rather than a silently truncated tensor.

      integer, allocatable :: bas(:, :)
      real(dp), allocatable :: env(:), buf(:)
      integer :: nbas_orb, nbas_aux, dummy
      integer :: ish, jsh, ksh, di, dj, dk, i, j, k, io, jo, ko, ret, idx
      integer :: npair, ipair
      integer, allocatable :: pair_i(:), pair_j(:)
      real(dp), allocatable :: q_pair(:, :)
      real(dp) :: q_bra
      logical :: screening
      integer :: kcol
      type(c_ptr) :: opt

      nbas_orb = orb%nbas
      nbas_aux = aux%nbas
      call build_df_shell_table(orb, aux, bas, env, dummy)
      ! `env` is built fresh above, so this needs no copy of its own.
      if (present(omega)) env(LIBCINT_PTR_RANGE_OMEGA + 1) = omega

      allocate (three(orb%nao*orb%nao, aux%nao))
      ! Zeroed in parallel, and not only to go faster. This is the first touch of
      ! the largest array in the calculation, and on a multi-socket node first
      ! touch is what decides which socket's memory each page lives on. Zeroing
      ! from one thread puts every page on one socket, and every thread on the
      ! other then writes across the interconnect for the rest of the run.
      !$omp parallel do default(none) shared(three) private(kcol) schedule(static)
      do kcol = 1, size(three, 2)
         three(:, kcol) = 0.0_dp
      end do
      !$omp end parallel do

      ! (ij|K) is symmetric in i and j, so only the lower triangle of the
      ! orbital shell pairs is computed and each block is written into both
      ! halves.
      screening = present(aux_bound)
      if (screening) then
         call screened_pair_list(orb, aux_bound, pair_i, pair_j, npair, q_pair)
      else
         call screened_pair_list(orb, pair_i=pair_i, pair_j=pair_j, npair=npair)
      end if

      call df_three_centre_optimizer(orb, aux, bas, env, opt)

      ! No accumulator to reduce, unlike the Fock build: a shell pair owns its
      ! block of `three`, so no two iterations write the same element and the
      ! threads need nothing but a private buffer each. `opt` is shared and
      ! read-only.
      !$omp parallel default(none) &
      !$omp    shared(orb, aux, bas, env, three, nbas_orb, nbas_aux, dummy, npair, pair_i, pair_j, opt, &
      !$omp           screening, q_pair, aux_bound) &
      !$omp    private(ipair, ish, jsh, ksh, di, dj, dk, io, jo, ko, i, j, k, ret, idx, buf, q_bra)
      allocate (buf(max_block(orb)**2*max_block(aux)))

      !$omp do schedule(dynamic)
      do ipair = 1, npair
         ish = pair_i(ipair)
         jsh = pair_j(ipair)
         di = shell_dim(orb%cartesian, ish - 1, bas)
         io = orb%shell_offset(ish)
         dj = shell_dim(orb%cartesian, jsh - 1, bas)
         jo = orb%shell_offset(jsh)
         q_bra = 0.0_dp
         if (screening) q_bra = q_pair(ish, jsh)

         do ksh = 1, nbas_aux
            ! The auxiliary half of the bound, per shell. This is where most of
            ! the screening is: the pair-level test above only asks whether the
            ! pair reaches the *tightest* fitting function.
            if (screening) then
               if (q_bra*aux_bound(ksh) < DF_PAIR_SCREEN) cycle
            end if
            dk = shell_dim(orb%cartesian, nbas_orb + ksh - 1, bas)
            ko = aux%shell_offset(ksh)
            call df_three_centre_block(orb, aux, bas, env, dummy, opt, ish, jsh, ksh, buf, ret)
            if (ret == 0) cycle
            do k = 1, dk
               do j = 1, dj
                  do i = 1, di
                     idx = i + (j - 1)*di + (k - 1)*di*dj
                     three((jo + j - 1)*orb%nao + io + i, ko + k) = buf(idx)
                     ! The mirrored element. On a diagonal shell pair the loop
                     ! also visits this with i and j exchanged and the same
                     ! value, so it is a repeat rather than a conflict.
                     three((io + i - 1)*orb%nao + jo + j, ko + k) = buf(idx)
                  end do
               end do
            end do
         end do
      end do
      !$omp end do

      deallocate (buf)
      !$omp end parallel

      call libcint_del_optimizer(opt)
      deallocate (pair_i, pair_j)
   end subroutine three_centre

   subroutine screened_pair_list(orb, aux_bound, pair_i, pair_j, npair, q_pair)
      !! The orbital shell pairs `ish >= jsh` that can reach any auxiliary function
      !!
      !! Shared by `three_centre` and `build_df_jfit`, so the dense tensor and
      !! the packed one keep the same pairs by construction.
      !!
      !! Pairs that cannot contribute are dropped before the list is built.
      !! `|(mn|P)| <= sqrt((mn|mn)) sqrt((P|P))`, so one bound per pair decides it
      !! for every auxiliary function at once. The bounds cost nbas^2 quartets
      !! against the nbas^2 * nbas_aux triplets they screen.
      type(czt_molecule_t), intent(in) :: orb
      real(dp), intent(in), optional :: aux_bound(:)
         !! As for `three_centre`. Absent keeps every pair, and `q_pair` is then
         !! not allocated.
      integer, allocatable, intent(out) :: pair_i(:), pair_j(:)
         !! Shell indices, 1-based, `npair` of them
      integer, intent(out) :: npair
      real(dp), allocatable, intent(out), optional :: q_pair(:, :)
         !! `sqrt(max |(MN|MN)|)`, which the caller's per-triplet test needs too

      real(dp), allocatable :: q_loc(:, :)
      real(dp) :: q_aux_max
      integer :: ish, jsh
      logical :: screening

      allocate (pair_i(orb%nbas*(orb%nbas + 1)/2), pair_j(orb%nbas*(orb%nbas + 1)/2))
      screening = present(aux_bound)
      q_aux_max = 0.0_dp
      if (screening) then
         call shell_pair_bounds(orb, q_loc)
         q_aux_max = maxval(aux_bound)
      end if
      npair = 0
      do ish = 1, orb%nbas
         do jsh = 1, ish
            ! The pair level first, against the largest auxiliary shell: a pair
            ! that cannot reach even that one never enters the loop below.
            if (screening) then
               if (q_loc(ish, jsh)*q_aux_max < DF_PAIR_SCREEN) cycle
            end if
            npair = npair + 1
            pair_i(npair) = ish
            pair_j(npair) = jsh
         end do
      end do
      if (present(q_pair) .and. screening) call move_alloc(q_loc, q_pair)
   end subroutine screened_pair_list

   subroutine df_three_centre_optimizer(orb, aux, bas, env, opt)
      !! The libcint optimizer for the combined orbital + auxiliary shell table
      !!
      !! Built once and read by every thread. Without it libcint redoes the
      !! per-shell-pair setup -- `CINTinit_int3c2e_EnvVars`, `CINTset_pairdata`
      !! -- on every call. Release with `libcint_del_optimizer`.
      type(czt_molecule_t), intent(in) :: orb, aux
      integer, intent(in) :: bas(:, :)
      real(dp), intent(in) :: env(:)
      type(c_ptr), intent(out) :: opt

      opt = c_null_ptr
      if (orb%cartesian) then
         call libcint_3c2e_cart_optimizer(opt, orb%atm, orb%natm, bas, &
                                          orb%nbas + aux%nbas + 1, env)
      else
         call libcint_3c2e_sph_optimizer(opt, orb%atm, orb%natm, bas, &
                                         orb%nbas + aux%nbas + 1, env)
      end if
   end subroutine df_three_centre_optimizer

   subroutine df_three_centre_block(orb, aux, bas, env, dummy, opt, ish, jsh, ksh, buf, ret)
      !! One shell triplet `(ish jsh | ksh)` of the fitting integrals
      !!
      !! `buf` comes back as `(di, dj, dk)`, `di` fastest. `ret` is zero when
      !! libcint found the block to vanish, in which case `buf` is not written.
      type(czt_molecule_t), intent(in) :: orb, aux
      integer, intent(in) :: bas(:, :)
      integer, intent(in) :: dummy, ish, jsh, ksh
      real(dp), intent(in) :: env(:)
      type(c_ptr), intent(in) :: opt
      real(dp), intent(inout) :: buf(:)
      contiguous :: buf
      integer, intent(out) :: ret

      integer :: shls(4)

      shls = [ish - 1, jsh - 1, orb%nbas + ksh - 1, dummy - 1]
      if (orb%cartesian) then
         ret = libcint_3c2e_cart(buf, shls, orb%atm, orb%natm, bas, &
                                 orb%nbas + aux%nbas + 1, env, opt)
      else
         ret = libcint_3c2e_sph(buf, shls, orb%atm, orb%natm, bas, &
                                orb%nbas + aux%nbas + 1, env, opt)
      end if
   end subroutine df_three_centre_block

   subroutine molecule_eris(this, eri)
      !! Every two-electron integral, in core, as (ij|kl)
      !!
      !! A full n^4 array. The eightfold symmetry decides which integrals to
      !! *evaluate*, not how they are stored, so every consumer indexes it
      !! directly and needs no index map.
      !!
      !! Scattering all eight positions is safe because this **assigns** rather
      !! than accumulates: when shells coincide some permutations name the same
      !! element, and writing the same value twice is harmless. An accumulating
      !! version would have to know which had collapsed.
      class(czt_molecule_t), intent(in) :: this
      real(dp), allocatable, intent(out) :: eri(:, :, :, :)

      real(dp), allocatable :: buf(:)
      integer :: ish, jsh, ksh, lsh, di, dj, dk, dl, lsh_max
      ! nvfortran cannot compile a BLOCK construct in the scope of a parallel
      ! directive (NVFORTRAN-S-1219), so this is declared here and privatised
      ! with the rest rather than inside the region.
      integer :: ksh_local
      integer :: shls(4)
      integer :: i, j, k, l, io, jo, ko, lo, ret, idx
      integer :: p, q, r, t
      integer :: npair, ipair
      integer, allocatable :: pair_i(:), pair_j(:)
      real(dp) :: value
      type(c_ptr) :: opt
      type(eri_shell_table_t) :: tab

      allocate (eri(this%nao, this%nao, this%nao, this%nao))
      eri = 0.0_dp

      ! The fused-sp view where it exists, the split shells otherwise. The
      ! tensor is AO-indexed and the view's AO order is the split order, so
      ! nothing past the shell loops changes.
      call eri_shell_table(this, tab)

      opt = c_null_ptr
      call two_electron_optimizer(this%cartesian, opt, this%atm, this%natm, tab%bas, &
                                  tab%nbas, tab%env)

      ! Threaded over bra pairs with nothing to reduce: a canonical quartet owns
      ! the eight positions it scatters into and no other canonical quartet names
      ! any of them, so the threads write disjoint elements of a shared array.
      npair = tab%nbas*(tab%nbas + 1)/2
      allocate (pair_i(npair), pair_j(npair))
      ipair = 0
      do ish = 1, tab%nbas
         do jsh = 1, ish
            ipair = ipair + 1
            pair_i(ipair) = ish
            pair_j(ipair) = jsh
         end do
      end do

      !$omp parallel default(none) &
      !$omp    shared(this, tab, eri, opt, npair, pair_i, pair_j) &
      !$omp    private(ipair, ish, jsh, ksh, lsh, lsh_max, di, dj, dk, dl, io, jo, ko, lo, &
      !$omp            i, j, k, l, p, q, r, t, shls, ret, idx, value, buf, ksh_local)
      allocate (buf(tab%block_max**4))
      !$omp do schedule(dynamic)
      do ipair = 1, npair
         ish = pair_i(ipair)
         jsh = pair_j(ipair)
         di = tab%dims(ish)
         io = tab%offs(ish)
         dj = tab%dims(jsh)
         jo = tab%offs(jsh)
         do ksh_local = 1, ish
            ksh = ksh_local
            dk = tab%dims(ksh)
            ko = tab%offs(ksh)
            lsh_max = ksh
            if (ksh == ish) lsh_max = jsh
            do lsh = 1, lsh_max
               dl = tab%dims(lsh)
               lo = tab%offs(lsh)
               shls = [ish - 1, jsh - 1, ksh - 1, lsh - 1]
               ret = two_electron_block(this%cartesian, buf, shls, this%atm, &
                                        this%natm, tab%bas, tab%nbas, tab%env, opt)
               if (ret == 0) cycle

               do l = 1, dl
                  t = lo + l
                  do k = 1, dk
                     r = ko + k
                     do j = 1, dj
                        q = jo + j
                        do i = 1, di
                           p = io + i
                           idx = i + (j - 1)*di + (k - 1)*di*dj + (l - 1)*di*dj*dk
                           value = buf(idx)
                           eri(p, q, r, t) = value
                           eri(q, p, r, t) = value
                           eri(p, q, t, r) = value
                           eri(q, p, t, r) = value
                           eri(r, t, p, q) = value
                           eri(t, r, p, q) = value
                           eri(r, t, q, p) = value
                           eri(t, r, q, p) = value
                        end do
                     end do
                  end do
               end do
            end do
         end do
      end do
      !$omp end do
      deallocate (buf)
      !$omp end parallel

      call libcint_del_optimizer(opt)
      deallocate (pair_i, pair_j)
   end subroutine molecule_eris

   subroutine ket_transformed_pairs(this, c_vir, c_occ, pair_ov, pair_oo)
      !! `(mu nu | b j)` and `(mu nu | i j)` in one pass, without the AO tensor
      !!
      !! The four-index transform behind an exact response Hessian starts by
      !! contracting the ket pair. Doing that from a stored `eri` costs `n_ao^4`
      !! to hold for a tensor read once and dropped; contracting as the quartets
      !! come out needs only what is being built. Both blocks come out of one
      !! pass, sharing every integral and differing only in what the ket is
      !! contracted with.
      !!
      !! **Threaded over bra pairs so the accumulation needs no reduction.**
      !! `molecule_eris` can scatter all eight permutations of a canonical
      !! quartet because it *assigns*; a contraction accumulates, so that
      !! argument does not carry over. Giving each thread a bra pair makes it the
      !! sole writer of those rows, at the price of the bra-ket permutation:
      !! roughly twice the integral work of a symmetric pass. The
      !! `(lambda sigma)` symmetry is still used.
      class(czt_molecule_t), intent(in) :: this
      real(dp), intent(in) :: c_vir(:, :), c_occ(:, :)
      real(dp), intent(out) :: pair_ov(:, :)   !! `(n_ao^2, n_vir*n_occ)`, `b` fastest
      real(dp), intent(out) :: pair_oo(:, :)   !! `(n_ao^2, n_occ*n_occ)`, `i` fastest

      real(dp), allocatable :: buf(:), ket(:, :, :), tmp(:, :), slab(:, :)
      integer :: ish, jsh, ksh, lsh, di, dj, dk, dl, io, jo, ko, lo
      integer :: i, j, k, l, ret, idx, m, n_ao, n_vir, n_occ, row
      integer :: npair, ipair, nket, iket
      integer, allocatable :: pair_i(:), pair_j(:)
      real(dp) :: value
      type(c_ptr) :: opt
      type(eri_shell_table_t) :: tab

      n_ao = this%nao
      n_vir = size(c_vir, 2)
      n_occ = size(c_occ, 2)
      pair_ov = 0.0_dp
      pair_oo = 0.0_dp

      ! The fused-sp view where it exists; AO-indexed output, so only the
      ! shell loops feel it.
      call eri_shell_table(this, tab)

      opt = c_null_ptr
      call two_electron_optimizer(this%cartesian, opt, this%atm, this%natm, tab%bas, &
                                  tab%nbas, tab%env)

      npair = tab%nbas*tab%nbas
      nket = tab%nbas*(tab%nbas + 1)/2
      allocate (pair_i(npair), pair_j(npair))
      ipair = 0
      do ish = 1, tab%nbas
         do jsh = 1, tab%nbas
            ipair = ipair + 1
            pair_i(ipair) = ish
            pair_j(ipair) = jsh
         end do
      end do

      !$omp parallel default(none) &
      !$omp    shared(this, tab, c_vir, c_occ, pair_ov, pair_oo, opt, npair, pair_i, pair_j, &
      !$omp           n_ao, n_vir, n_occ) &
      !$omp    private(ipair, ish, jsh, ksh, lsh, di, dj, dk, dl, io, jo, ko, lo, &
      !$omp            i, j, k, l, m, ret, idx, value, buf, ket, tmp, slab, row, iket)
      allocate (buf(tab%block_max**4))
      allocate (ket(n_ao, n_ao, tab%block_max**2))
      allocate (tmp(n_ao, max(n_vir, n_occ)), slab(max(n_vir, n_occ), max(n_vir, n_occ)))
      !$omp do schedule(dynamic)
      do ipair = 1, npair
         ish = pair_i(ipair)
         jsh = pair_j(ipair)
         di = tab%dims(ish)
         io = tab%offs(ish)
         dj = tab%dims(jsh)
         jo = tab%offs(jsh)

         ! Every ket pair against this bra pair, filled both ways round so the
         ! contraction below can be a plain matrix product.
         ket(:, :, 1:di*dj) = 0.0_dp
         do ksh = 1, tab%nbas
            dk = tab%dims(ksh)
            ko = tab%offs(ksh)
            do lsh = 1, ksh
               dl = tab%dims(lsh)
               lo = tab%offs(lsh)
               ret = two_electron_block(this%cartesian, buf, &
                                        [ish - 1, jsh - 1, ksh - 1, lsh - 1], this%atm, &
                                        this%natm, tab%bas, tab%nbas, tab%env, opt)
               if (ret == 0) cycle
               do l = 1, dl
                  do k = 1, dk
                     do j = 1, dj
                        do i = 1, di
                           idx = i + (j - 1)*di + (k - 1)*di*dj + (l - 1)*di*dj*dk
                           value = buf(idx)
                           m = i + (j - 1)*di
                           ket(ko + k, lo + l, m) = value
                           ket(lo + l, ko + k, m) = value
                        end do
                     end do
                  end do
               end do
            end do
         end do

         ! Contract the ket pair. The rows written are this bra pair's own, so
         ! no two threads touch the same one.
         do j = 1, dj
            do i = 1, di
               m = i + (j - 1)*di
               row = (io + i) + n_ao*(jo + j - 1)

               call pic_gemm(ket(:, :, m), c_occ, tmp(:, 1:n_occ))
               call pic_gemm(c_vir, tmp(:, 1:n_occ), slab(1:n_vir, 1:n_occ), transa="T")
               pair_ov(row, :) = reshape(slab(1:n_vir, 1:n_occ), [n_vir*n_occ])

               call pic_gemm(c_occ, tmp(:, 1:n_occ), slab(1:n_occ, 1:n_occ), transa="T")
               pair_oo(row, :) = reshape(slab(1:n_occ, 1:n_occ), [n_occ*n_occ])
            end do
         end do
      end do
      !$omp end do
      deallocate (buf, ket, tmp, slab)
      !$omp end parallel

      call libcint_del_optimizer(opt)
      deallocate (pair_i, pair_j)
   end subroutine ket_transformed_pairs

   subroutine molecule_eris_packed(this, eri, screen_tol)
      !! Every unique two-electron integral, as (pq|rs) over packed AO pairs
      !!
      !! The dense n^4 form `eris` returns costs more to fill than to compute:
      !! eight stores per integral across eight stride patterns, which is
      !! bandwidth rather than arithmetic and does not improve with more cores.
      !! Packing the two AO pairs collapses (mu nu) with (nu mu), leaving only
      !! the bra-ket swap to write out, into an array a quarter the size.
      !!
      !! `eris` stays: the in-core SCF and `check_direct` read the dense form.
      !!
      !! Shell quartets whose Schwarz bound is below `screen_tol` are not
      !! evaluated and are left zero.
      class(czt_molecule_t), intent(in) :: this
      real(dp), allocatable, intent(out) :: eri(:, :)
      real(dp), intent(in), optional :: screen_tol
         !! Defaults to `ERI_PACKED_SCREEN`; zero evaluates every quartet

      real(dp), allocatable :: buf(:)
      integer :: ish, jsh, ksh, lsh, di, dj, dk, dl, lsh_max
      integer :: shls(4)
      integer :: i, j, k, l, io, jo, ko, lo, ret, idx
      integer :: p, qq, r, t, pq, rt, n_pair
      integer :: npair_sh, ipair
      integer, allocatable :: pair_i(:), pair_j(:)
      real(dp) :: value, tol, q_bra, q_max
      real(dp), allocatable :: q_split(:, :), q(:, :)
      type(c_ptr) :: opt
      type(eri_shell_table_t) :: tab

      tol = ERI_PACKED_SCREEN
      if (present(screen_tol)) tol = screen_tol

      n_pair = this%nao*(this%nao + 1)/2
      allocate (eri(n_pair, n_pair))
      ! Zeroed by every thread: this is the first touch of the whole array, and
      ! the page faults cost more than the stores.
      !$omp parallel do default(none) shared(eri, n_pair) private(rt) schedule(static)
      do rt = 1, n_pair
         eri(:, rt) = 0.0_dp
      end do
      !$omp end parallel do

      ! The fused-sp view where it exists; AO-indexed output, so only the
      ! shell loops feel it.
      call eri_shell_table(this, tab)
      ! Bounds on the split shells, re-blocked onto the view the loop runs on.
      ! libcint's optimizer already returns most of what this removes as zero;
      ! screening here saves the call, measured at five per cent of the fill on
      ! decane in cc-pVDZ, where the fill is bound by memory, not integrals.
      call shell_pair_bounds(this, q_split)
      call eri_schwarz_collapse(this, q_split, q)
      q_max = maxval(q)

      opt = c_null_ptr
      call two_electron_optimizer(this%cartesian, opt, this%atm, this%natm, tab%bas, &
                                  tab%nbas, tab%env)

      npair_sh = tab%nbas*(tab%nbas + 1)/2
      allocate (pair_i(npair_sh), pair_j(npair_sh))
      ipair = 0
      do ish = 1, tab%nbas
         do jsh = 1, ish
            ipair = ipair + 1
            pair_i(ipair) = ish
            pair_j(ipair) = jsh
         end do
      end do

      !$omp parallel default(none) &
      !$omp    shared(this, tab, eri, opt, npair_sh, pair_i, pair_j, q, q_max, tol) &
      !$omp    private(ipair, ish, jsh, ksh, lsh, lsh_max, di, dj, dk, dl, io, jo, ko, lo, &
      !$omp            i, j, k, l, p, qq, r, t, pq, rt, shls, ret, idx, value, buf, q_bra)
      allocate (buf(tab%block_max**4))
      !$omp do schedule(dynamic)
      do ipair = 1, npair_sh
         ish = pair_i(ipair)
         jsh = pair_j(ipair)
         q_bra = q(ish, jsh)
         if (q_bra*q_max < tol) cycle
         di = tab%dims(ish)
         io = tab%offs(ish)
         dj = tab%dims(jsh)
         jo = tab%offs(jsh)
         do ksh = 1, ish
            dk = tab%dims(ksh)
            ko = tab%offs(ksh)
            lsh_max = ksh
            if (ksh == ish) lsh_max = jsh
            do lsh = 1, lsh_max
               if (q_bra*q(ksh, lsh) < tol) cycle
               dl = tab%dims(lsh)
               lo = tab%offs(lsh)
               shls = [ish - 1, jsh - 1, ksh - 1, lsh - 1]
               ret = two_electron_block(this%cartesian, buf, shls, this%atm, &
                                        this%natm, tab%bas, tab%nbas, tab%env, opt)
               if (ret == 0) cycle

               do l = 1, dl
                  t = lo + l
                  do k = 1, dk
                     r = ko + k
                     rt = pair_index(r, t)
                     do j = 1, dj
                        qq = jo + j
                        do i = 1, di
                           p = io + i
                           idx = i + (j - 1)*di + (k - 1)*di*dj + (l - 1)*di*dj*dk
                           value = buf(idx)
                           ! One store, into the lower triangle, and the
                           ! bra-ket mirror afterwards in blocks. Storing both
                           ! here put every second store n_pair doubles from the
                           ! last -- a TLB miss each -- and cost 2.7x the fill
                           ! on four threads, more than the integrals.
                           pq = pair_index(p, qq)
                           if (pq >= rt) then
                              eri(pq, rt) = value
                           else
                              eri(rt, pq) = value
                           end if
                        end do
                     end do
                  end do
               end do
            end do
         end do
      end do
      !$omp end do
      deallocate (buf)
      !$omp end parallel

      call libcint_del_optimizer(opt)
      deallocate (pair_i, pair_j)
      call mirror_lower_triangle(eri)
   end subroutine molecule_eris_packed

   subroutine mirror_lower_triangle(a)
      !! Copy the strict lower triangle of a square matrix onto the upper one
      real(dp), intent(inout) :: a(:, :)    !! (n, n), lower triangle filled

      integer, parameter :: BLK = 64
         !! Tile edge; a 64 by 64 tile of doubles is 32 KiB, both sides of the
         !! transpose stay in cache
      integer :: n, ib, jb, i, j

      n = size(a, 1)
      !$omp parallel do default(none) shared(a, n) private(ib, jb, i, j) schedule(dynamic)
      do jb = 1, n, BLK
         do ib = 1, jb, BLK
            do j = jb, min(jb + BLK - 1, n)
               do i = ib, min(ib + BLK - 1, j - 1)
                  a(i, j) = a(j, i)
               end do
            end do
         end do
      end do
      !$omp end parallel do
   end subroutine mirror_lower_triangle

   pure function pair_index(p, q) result(pq)
      !! Where the AO pair (p,q) sits once the two orderings are collapsed
      !!
      !! Lower triangle, one-based: (1,1) is 1, (2,1) is 2, (2,2) is 3. The
      !! caller need not order its arguments.
      integer, intent(in) :: p, q
      integer :: pq

      if (p >= q) then
         pq = p*(p - 1)/2 + q
      else
         pq = q*(q - 1)/2 + p
      end if
   end function pair_index
   pure function molecule_nuclear_repulsion(this) result(energy)
      !! Sum of Z_a Z_b / R_ab over pairs
      class(czt_molecule_t), intent(in) :: this
      real(dp) :: energy

      energy = nuclear_repulsion(this%charges, this%coords)
   end function molecule_nuclear_repulsion

   subroutine molecule_atom_subset(this, iatom, atom_mol, error)
      !! One atom of this molecule, on its own, in the same basis
      !!
      !! Built by copying the parent's shell data rather than re-reading the
      !! basis file, so the free atom carries bit-identical exponents and
      !! contraction coefficients to the block it will be dropped back into. A
      !! re-read would usually agree and occasionally not -- a general
      !! contraction merged differently, a Cartesian/spherical flag from another
      !! file -- and the symptom would be a guess built in the wrong basis.
      !!
      !! The coefficients already carry `libcint_gto_norm`, so they are copied
      !! untouched; re-normalising here would apply it twice.
      !!
      !! Placed at the origin. Nothing downstream reads the coordinate except
      !! the nuclear repulsion, which is zero for one atom.
      class(czt_molecule_t), intent(in) :: this
      integer, intent(in) :: iatom                          !! 1-based
      type(czt_molecule_t), intent(out) :: atom_mol
      type(error_t), intent(inout) :: error

      integer :: ish, k, nprim, nctr, off, env_size, target_atom, ncoeff

      if (iatom < 1 .or. iatom > this%natm) then
         call error%set(ERROR_VALIDATION, "libcint: atom index outside the molecule")
         return
      end if

      target_atom = iatom - 1   ! libcint counts atoms from zero

      atom_mol%nbas = 0
      env_size = LIBCINT_PTR_ENV_START + 3
      do ish = 1, this%nbas
         if (this%bas(LIBCINT_ATOM_OF, ish) /= target_atom) cycle
         nprim = this%bas(LIBCINT_NPRIM_OF, ish)
         nctr = this%bas(LIBCINT_NCTR_OF, ish)
         atom_mol%nbas = atom_mol%nbas + 1
         env_size = env_size + nprim + nprim*nctr
      end do

      if (atom_mol%nbas == 0) then
         call error%set(ERROR_VALIDATION, "libcint: this atom carries no basis functions")
         return
      end if

      atom_mol%natm = 1
      atom_mol%cartesian = this%cartesian

      allocate (atom_mol%atm(LIBCINT_ATM_SLOTS, 1))
      allocate (atom_mol%bas(LIBCINT_BAS_SLOTS, atom_mol%nbas))
      allocate (atom_mol%env(env_size))
      allocate (atom_mol%shell_offset(atom_mol%nbas + 1))
      allocate (atom_mol%charges(1))
      allocate (atom_mol%coords(3, 1))

      ! Zeroed for the same reason `molecule_build` zeroes: libcint reads slots
      ! nothing here sets, and garbage in a pointer slot crashes inside the
      ! library with nothing to say why.
      atom_mol%atm = 0
      atom_mol%bas = 0
      atom_mol%env = 0.0_dp

      atom_mol%atm(LIBCINT_CHARGE_OF, 1) = this%atm(LIBCINT_CHARGE_OF, iatom)
      atom_mol%atm(LIBCINT_PTR_COORD, 1) = LIBCINT_PTR_ENV_START
      atom_mol%charges(1) = this%charges(iatom)
      if (allocated(this%atomic_numbers)) atom_mol%atomic_numbers = [this%atomic_numbers(iatom)]
      atom_mol%coords = 0.0_dp

      off = LIBCINT_PTR_ENV_START + 3
      k = 0
      do ish = 1, this%nbas
         if (this%bas(LIBCINT_ATOM_OF, ish) /= target_atom) cycle
         k = k + 1
         nprim = this%bas(LIBCINT_NPRIM_OF, ish)
         nctr = this%bas(LIBCINT_NCTR_OF, ish)
         ncoeff = nprim*nctr

         atom_mol%bas(LIBCINT_ATOM_OF, k) = 0
         atom_mol%bas(LIBCINT_ANG_OF, k) = this%bas(LIBCINT_ANG_OF, ish)
         atom_mol%bas(LIBCINT_NPRIM_OF, k) = nprim
         atom_mol%bas(LIBCINT_NCTR_OF, k) = nctr

         atom_mol%bas(LIBCINT_PTR_EXP, k) = off
         atom_mol%env(off + 1:off + nprim) = &
            this%env(this%bas(LIBCINT_PTR_EXP, ish) + 1:this%bas(LIBCINT_PTR_EXP, ish) + nprim)
         off = off + nprim

         atom_mol%bas(LIBCINT_PTR_COEFF, k) = off
         atom_mol%env(off + 1:off + ncoeff) = &
            this%env(this%bas(LIBCINT_PTR_COEFF, ish) + 1:this%bas(LIBCINT_PTR_COEFF, ish) + ncoeff)
         off = off + ncoeff
      end do

      atom_mol%shell_offset(1) = 0
      do k = 1, atom_mol%nbas
         atom_mol%shell_offset(k + 1) = atom_mol%shell_offset(k) &
                                        + shell_dim(atom_mol%cartesian, k - 1, atom_mol%bas)
      end do
      atom_mol%nao = atom_mol%shell_offset(atom_mol%nbas + 1)
   end subroutine molecule_atom_subset

   pure subroutine atom_ao_blocks(mol, offsets, counts)
      !! Where each atom's basis functions sit in the molecular matrices
      !!
      !! `molecule_build` walks atoms outermost when it packs shells, so every
      !! atom's functions are one contiguous run and an atomic block goes into a
      !! row range rather than being scattered. This is where that fact is
      !! recorded, and what would have to change with the packing order.
      type(czt_molecule_t), intent(in) :: mol
      integer, intent(out) :: offsets(:)   !! First AO of each atom, 0-based
      integer, intent(out) :: counts(:)    !! Functions on each atom

      integer :: ish, iatom

      counts = 0
      do ish = 1, mol%nbas
         iatom = mol%bas(LIBCINT_ATOM_OF, ish) + 1
         counts(iatom) = counts(iatom) + mol%shell_offset(ish + 1) - mol%shell_offset(ish)
      end do

      offsets(1) = 0
      do iatom = 2, mol%natm
         offsets(iatom) = offsets(iatom - 1) + counts(iatom - 1)
      end do
   end subroutine atom_ao_blocks

   subroutine subshell_layout(mol, ang, first, ncomp, n_sub)
      !! One entry per contraction column: its angular momentum and AO range
      !!
      !! A libcint shell with `NCTR_OF` columns lays its functions out with the
      !! contraction index outermost, so each column is a contiguous run of
      !! `2l+1` (or `(l+1)(l+2)/2`) functions. Those runs are the sets a
      !! spherical average has to act within.
      type(czt_molecule_t), intent(in) :: mol
      integer, allocatable, intent(out) :: ang(:)     !! Angular momentum per column
      integer, allocatable, intent(out) :: first(:)   !! First AO of the column, 0-based
      integer, allocatable, intent(out) :: ncomp(:)   !! Functions in the column
      integer, intent(out) :: n_sub

      integer :: ish, ictr, nctr, per, total

      n_sub = 0
      do ish = 1, mol%nbas
         n_sub = n_sub + mol%bas(LIBCINT_NCTR_OF, ish)
      end do

      allocate (ang(n_sub), first(n_sub), ncomp(n_sub))

      n_sub = 0
      do ish = 1, mol%nbas
         nctr = mol%bas(LIBCINT_NCTR_OF, ish)
         total = mol%shell_offset(ish + 1) - mol%shell_offset(ish)
         per = total/nctr
         do ictr = 1, nctr
            n_sub = n_sub + 1
            ang(n_sub) = mol%bas(LIBCINT_ANG_OF, ish)
            first(n_sub) = mol%shell_offset(ish) + (ictr - 1)*per
            ncomp(n_sub) = per
         end do
      end do
   end subroutine subshell_layout

   pure function angular_form_name(cartesian) result(name)
      !! "Cartesian" or "spherical", for an error message to say which is which
      logical, intent(in) :: cartesian
      character(len=:), allocatable :: name

      if (cartesian) then
         name = "Cartesian"
      else
         name = "spherical"
      end if
   end function angular_form_name

   pure function max_block(this) result(n)
      !! Largest number of functions any one shell contributes
      !!
      !! From the offsets rather than from `shell_dim`. The two agree only
      !! because `shell_offset` is sized `nbas + 1`, which is also what every
      !! buffer in this module already depends on.
      type(czt_molecule_t), intent(in) :: this
      integer :: n

      integer :: ish

      n = 1
      do ish = 1, this%nbas
         n = max(n, this%shell_offset(ish + 1) - this%shell_offset(ish))
      end do
   end function max_block

   subroutine molecule_destroy(this)
      !! Release the molecule's arrays
      ! TODO(mqc): `bas_with_ecp` and `core_electrons` are never deallocated and
      ! `necpbas` is never reset, so destroying a molecule with an ECP leaks both
      ! arrays and leaves a stale shell count on a reused object.
      class(czt_molecule_t), intent(inout) :: this

      if (allocated(this%atm)) deallocate (this%atm)
      if (allocated(this%bas)) deallocate (this%bas)
      if (allocated(this%env)) deallocate (this%env)
      if (allocated(this%shell_offset)) deallocate (this%shell_offset)
      if (allocated(this%bas_sp)) deallocate (this%bas_sp)
      if (allocated(this%env_sp)) deallocate (this%env_sp)
      if (allocated(this%shell_offset_sp)) deallocate (this%shell_offset_sp)
      if (allocated(this%sp_split_first)) deallocate (this%sp_split_first)
      if (allocated(this%charges)) deallocate (this%charges)
      if (allocated(this%atomic_numbers)) deallocate (this%atomic_numbers)
      if (allocated(this%coords)) deallocate (this%coords)
      if (allocated(this%bas_with_ecp)) deallocate (this%bas_with_ecp)
      if (allocated(this%core_electrons)) deallocate (this%core_electrons)
      if (allocated(this%relativistic_hcore)) deallocate (this%relativistic_hcore)
      if (allocated(this%relativistic_kinetic)) deallocate (this%relativistic_kinetic)
      this%natm = 0
      this%nbas = 0
      this%necpbas = 0
      this%nbas_sp = 0
      this%nao = 0
      this%cartesian = .false.
   end subroutine molecule_destroy

end module mqc_czt_integrals
