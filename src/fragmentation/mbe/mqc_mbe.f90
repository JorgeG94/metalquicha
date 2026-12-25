!! Many-Body Expansion (MBE) calculation module
module mqc_mbe
   !! Implements hierarchical many-body expansion for fragment-based quantum chemistry
   !! calculations with MPI parallelization and energy/gradient computation.
   use pic_types, only: int32, int64, dp
   use mqc_symmetric_tensor, only: N_SYMMETRIC
   use mqc_combinatorics, only: fragment_size_of, vmfc_row_subset_key, is_auxiliary_row, real_count_of, &
                                rows_match_counterpoise, counterpoise_scheme_name, COUNTERPOISE_NONE, &
                                COUNTERPOISE_VMFC, COUNTERPOISE_SSFC
   use pic_timer, only: timer_type
   use pic_mpi_lib, only: comm_t, send, recv, iprobe, MPI_Status, MPI_ANY_SOURCE, MPI_ANY_TAG
   use mqc_abort, only: abort_run
   use pic_logger, only: logger => global_logger, verbose_level, debug_level, info_level
   use pic_io, only: to_char
   use mqc_physical_constants, only: AU_TO_DEBYE
   use mqc_mbe_io, only: print_detailed_breakdown
   use mqc_json_output_types, only: json_output_data_t, OUTPUT_MODE_MBE, interaction_bonding_term_t
   use mqc_interaction_bonding, only: collect_interaction_bonding, print_interaction_bonding
   use mqc_result_types, only: SCF_UNKNOWN, SCF_NOT_CONVERGED, N_CORRELATION_PARTS, &
                               CORRELATION_PART_NAMES, correlation_parts
   use mqc_thermochemistry, only: thermochemistry_result_t, compute_thermochemistry
   use mqc_mpi_tags, only: TAG_WORKER_REQUEST, TAG_WORKER_FRAGMENT, TAG_WORKER_FINISH, &
                           TAG_WORKER_SCALAR_RESULT, &
                           TAG_NODE_REQUEST, TAG_NODE_FRAGMENT, TAG_NODE_FINISH, &
                           TAG_NODE_SCALAR_RESULT
   use mqc_physical_fragment, only: system_geometry_t, physical_fragment_t, build_fragment_from_indices, &
                                    fragment_charge_multiplicity, to_angstrom, severed_bond_pairs, &
                                    get_monomer_atom_list
   use mqc_frag_utils, only: get_next_combination, fragment_lookup_t
   use mqc_vibrational_analysis, only: compute_vibrational_analysis, print_vibrational_analysis
   use mqc_program_limits, only: MAX_MBE_LEVEL
   use mqc_gmbe_utils, only: print_gmbe_energy_breakdown, print_gmbe_gradient_info, print_gmbe_intersection_debug

   implicit none
   private

   ! Public interface
   public :: compute_mbe   !! MBE energy with optional gradient and hessian
   public :: compute_gmbe  !! GMBE energy with optional gradient and hessian
   public :: collect_unconverged
   public :: score_unconverged
      !! The fragments that failed, with what they were built from

contains

 function compute_mbe_delta(fragment_idx, fragment, lookup, energies, delta_energies, n, world_comm, scheme) result(delta_E)
      !! Bottom-up computation of n-body correction (non-recursive, uses pre-computed subset deltas)
      !! deltaE(i1,i2,...,in) = E(i1,i2,...,in) - sum of all subset deltaE values
      !! All subsets must have been computed already (guaranteed by processing fragments in order)
      integer(int64), intent(in) :: fragment_idx  !! Index of this fragment (already known)
      integer, intent(in) ::  n
      integer, intent(in) :: fragment(:)
      type(fragment_lookup_t), intent(in) :: lookup  !! Pre-built hash table for lookups
      real(dp), intent(in) :: energies(:), delta_energies(:)  !! Pre-computed delta values
      type(comm_t), intent(in), optional :: world_comm  !! MPI communicator for abort
      integer, intent(in), optional :: scheme
         !! A `COUNTERPOISE_*` constant. Under a counterpoise scheme each
         !! subset is subtracted *in this fragment's basis* rather than in its
         !! own. Absent means `COUNTERPOISE_NONE`, the ordinary expansion.
      real(dp) :: delta_E

      integer :: subset_size, i
      integer :: indices(MAX_MBE_LEVEL), subset(MAX_MBE_LEVEL)  ! Stack arrays to avoid heap contention
      integer(int64) :: subset_idx
      integer :: key(size(fragment))
      integer :: key_len
      logical :: has_next, counterpoise

      ! `indices` and `subset` pick among the real monomers, of which a row has
      ! at most the expansion level. `key` also carries every ghost the row
      ! has, and a full-cluster-basis row ghosts the whole system, so it is as
      ! wide as the row rather than as MAX_MBE_LEVEL.
      counterpoise = .false.
      if (present(scheme)) counterpoise = scheme /= COUNTERPOISE_NONE

      ! Start with the full n-mer energy
      delta_E = energies(fragment_idx)

      ! Subtract all proper subsets (size 1 to n-1)
      do subset_size = 1, n - 1
         ! Initialize first combination
         do i = 1, subset_size
            indices(i) = i
         end do

         ! Loop through all combinations
         do
            ! Build current subset. Under counterpoise the key names the chosen
            ! monomers real and the rest of *this* fragment ghosted, so the
            ! lookup finds the subset solved in the parent's basis rather than
            ! its own -- which is the whole of the correction. A row that is
            ! itself ghosted, such as [A,B,-C], keeps its ghosts: its subsets
            ! are [A,-B,-C] and [-A,B,-C], in the ABC basis it was solved in.
            if (counterpoise) then
               call vmfc_row_subset_key(fragment, indices(1:subset_size), subset_size, &
                                        key, key_len)
            else
               do i = 1, subset_size
                  subset(i) = fragment(indices(i))
               end do
               key(1:subset_size) = subset(1:subset_size)
               key_len = subset_size
            end if

            ! Look up subset index
            subset_idx = lookup%find(key(1:key_len), key_len)
            if (subset_idx < 0) then
               block
                  ! Built by concatenation: the key names every ghost of the row,
                  ! so it can be longer than any fixed buffer.
                  character(len=:), allocatable :: error_msg
                  integer :: j
                  error_msg = "Subset not found! Fragment idx="//to_char(fragment_idx)//" seeking subset:"
                  do j = 1, key_len
                     error_msg = error_msg//" "//to_char(key(j))
                  end do
                  call logger%error(error_msg)
                  error_msg = "  Full fragment:"
                  do j = 1, size(fragment)
                     error_msg = error_msg//" "//to_char(fragment(j))
                  end do
                  call logger%error(error_msg)
                  if (present(world_comm)) then
                     call abort_run(world_comm, 1)
                  else
                     error stop "Subset not found in bottom-up MBE!"
                  end if
               end block
            end if

            ! Subtract pre-computed delta energy
            delta_E = delta_E - delta_energies(subset_idx)

            ! Get next combination
            call get_next_combination(indices, subset_size, n, has_next)
            if (.not. has_next) exit
         end do
      end do

   end function compute_mbe_delta

   subroutine compute_mbe_coefficients(polymers, fragment_count, max_level, lookup, coeffs)
      !! Collapse the recursive MBE delta definition into one scalar weight per fragment
      !!
      !! The recursion  delta_i = X_i - sum_{S proper subset of i} delta_S  is
      !! linear in the fragment quantities X and depends only on which fragments
      !! survived screening, so the total can be written once as
      !!
      !!     X_total = sum_i coeffs(i) * X_i
      !!
      !! and each fragment folded straight into one system-sized array as it
      !! arrives, rather than materialising a system-sized delta per fragment.
      !!
      !! Fragments are expanded largest-first: a weight can only be modified by
      !! a strict superset, so every weight at level n is final by the time
      !! level n is reached.
      !!
      !! Run on scalars rather than using the closed form
      !! (-1)^(L-n) * C(N-n-1, L-n), which distance screening invalidates.
      integer, intent(in) :: polymers(:, :)
      integer(int64), intent(in) :: fragment_count
      integer, intent(in) :: max_level
      type(fragment_lookup_t), intent(in) :: lookup
      real(dp), intent(out) :: coeffs(:)  !! (fragment_count) MBE weight of each fragment

      real(dp), allocatable :: weights(:)
      integer :: indices(MAX_MBE_LEVEL), subset(MAX_MBE_LEVEL)  ! Stack arrays to avoid heap contention
      integer(int64) :: i, subset_idx
      integer :: nlevel, fragment_size, subset_size, k
      logical :: has_next

      allocate (weights(fragment_count))
      weights = 0.0_dp
      coeffs = 0.0_dp

      ! Every fragment in the expansion enters the total with unit weight
      do i = 1_int64, fragment_count
         fragment_size = fragment_size_of(polymers(i, :))
         if (fragment_size >= 1 .and. fragment_size <= max_level) weights(i) = 1.0_dp
      end do

      do nlevel = max_level, 1, -1
         do i = 1_int64, fragment_count
            fragment_size = fragment_size_of(polymers(i, :))
            if (fragment_size /= nlevel) cycle

            ! delta_i contributes X_i with this fragment's accumulated weight ...
            coeffs(i) = coeffs(i) + weights(i)
            if (nlevel < 2) cycle

            ! ... and hands -weight down to each proper subset's delta
            do subset_size = 1, nlevel - 1
               do k = 1, subset_size
                  indices(k) = k
               end do

               has_next = .true.
               do while (has_next)
                  do k = 1, subset_size
                     subset(k) = polymers(i, indices(k))
                  end do
                  subset_idx = lookup%find(subset(1:subset_size), subset_size)

                  ! A missing subset cannot reach here: the energy recursion walks the
                  ! identical enumeration first and aborts on any gap.
                  if (subset_idx > 0) weights(subset_idx) = weights(subset_idx) - weights(i)

                  call get_next_combination(indices, subset_size, nlevel, has_next)
               end do
            end do
         end do
      end do

      deallocate (weights)

   end subroutine compute_mbe_coefficients

   subroutine accumulate_fragment_derivatives(frag_result, monomers, sys_geom, coeff, mbe_result, &
                                              do_grad, do_hess, do_dipole_derivs, world_comm, &
                                              do_shielding, do_raman, do_bond_orders, do_bond_index)
      !! Fold coeff * (one fragment's derivatives) into the system-sized totals
      !!
      !! The fragment is rebuilt once and shared by all three quantities, each
      !! accumulated over that fragment's own atoms alone, with no system-sized
      !! temporary. Bond connectivity comes from `sys_geom%bonds`.
      use mqc_result_types, only: calculation_result_t, mbe_result_t
      use mqc_physical_fragment, only: build_fragment_from_indices, redistribute_cap_gradients, &
                                       redistribute_cap_hessian, redistribute_cap_dipole_derivatives, &
                                       accumulate_fragment_shielding, accumulate_fragment_pair_matrix
      use mqc_error, only: error_t
      type(calculation_result_t), intent(in) :: frag_result
      integer, intent(in) :: monomers(:)  !! Monomer indices making up this fragment
      type(system_geometry_t), intent(in) :: sys_geom
      real(dp), intent(in) :: coeff  !! MBE weight for this fragment
      type(mbe_result_t), intent(inout) :: mbe_result  !! Accumulation target
      logical, intent(in) :: do_grad, do_hess, do_dipole_derivs
      type(comm_t), intent(in), optional :: world_comm  !! MPI communicator for abort
      logical, intent(in), optional :: do_shielding
         !! Fold the fragment's shielding tensors in too. A property of one
         !! atom, so each lands on the system atom it belongs to and a cap's,
         !! which belongs to none, is dropped.

      logical, intent(in), optional :: do_raman
         !! Fold the polarizability derivatives in too, by the dipole
         !! derivatives' own rule: a column per Cartesian coordinate, a cap's
         !! shared between the two atoms that move it.
      logical, intent(in), optional :: do_bond_orders
         !! Fold the bond-order matrix in too, a pair with a cap in it dropped
      logical, intent(in), optional :: do_bond_index
         !! Fold the quasi-atomic atom-pair bond index in too, by the same rule

      type(physical_fragment_t) :: fragment
      type(error_t) :: error
      logical :: shielding

      logical :: raman, bond_orders, bond_index

      shielding = .false.
      if (present(do_shielding)) shielding = do_shielding
      raman = .false.
      if (present(do_raman)) raman = do_raman
      bond_orders = .false.
      if (present(do_bond_orders)) bond_orders = do_bond_orders
      bond_index = .false.
      if (present(do_bond_index)) bond_index = do_bond_index

      ! Each term in its own frame, its monomers at the copies it was computed
      ! with. A cap moves with the two atoms it lies between, so it counts too.
      if (do_grad .and. allocated(mbe_result%sigma)) then
         call build_fragment_from_indices(sys_geom, monomers, fragment, error, sys_geom%bonds)
         if (error%has_error()) then
            call logger%error(error%get_full_trace())
            if (present(world_comm)) then
               call abort_run(world_comm, 1)
            else
               error stop "Failed to build fragment while accumulating the virial"
            end if
         end if
         mbe_result%sigma = mbe_result%sigma + &
                            coeff*matmul(frag_result%gradient, transpose(fragment%coordinates))
         call fragment%destroy()
      end if

      if (allocated(sys_geom%bonds)) then
         ! Rebuild fragment to recover local->global mapping and cap information
         call build_fragment_from_indices(sys_geom, monomers, fragment, error, sys_geom%bonds)
         if (error%has_error()) then
            call logger%error(error%get_full_trace())
            if (present(world_comm)) then
               call abort_run(world_comm, 1)
            else
               error stop "Failed to build fragment while accumulating MBE derivatives"
            end if
         end if

         if (do_grad) then
            call redistribute_cap_gradients(fragment, frag_result%gradient, mbe_result%gradient, scale=coeff)
         end if
         if (do_hess) then
            call redistribute_cap_hessian(fragment, frag_result%hessian, mbe_result%hessian, scale=coeff)
         end if
         if (do_dipole_derivs) then
            call redistribute_cap_dipole_derivatives(fragment, frag_result%dipole_derivatives, &
                                                     mbe_result%dipole_derivatives, scale=coeff)
         end if
         if (raman) then
            ! The routine moves whole columns, so six rows go through it as
            ! three do.
            call redistribute_cap_dipole_derivatives(fragment, &
                                                     frag_result%polarizability_derivatives, &
                                                     mbe_result%polarizability_derivatives, &
                                                     scale=coeff)
         end if
         if (shielding) then
            call accumulate_fragment_shielding(fragment, frag_result%nmr_shielding, &
                                               mbe_result%nmr_shielding, scale=coeff)
         end if
         if (bond_orders) then
            call accumulate_fragment_pair_matrix(fragment, frag_result%bond_orders, &
                                                 mbe_result%bond_orders, scale=coeff)
         end if
         if (bond_index) then
            call accumulate_fragment_pair_matrix(fragment, frag_result%quao_rows%atom_bond_index, &
                                                 mbe_result%quao_bond_index, scale=coeff)
         end if

         call fragment%destroy()
      else
         call accumulate_uncapped(frag_result, monomers, sys_geom, coeff, mbe_result, &
                                  do_grad, do_hess, do_dipole_derivs, shielding, raman, &
                                  bond_orders, bond_index)
      end if

   end subroutine accumulate_fragment_derivatives

   subroutine accumulate_uncapped(frag_result, monomers, sys_geom, coeff, mbe_result, &
                                  do_grad, do_hess, do_dipole_derivs, do_shielding, do_raman, &
                                  do_bond_orders, do_bond_index)
      !! Accumulation path for systems without bond connectivity
      !!
      !! With no caps and fixed-size monomers the local->global map is pure
      !! arithmetic, so no fragment needs to be rebuilt.
      use mqc_result_types, only: calculation_result_t, mbe_result_t
      type(calculation_result_t), intent(in) :: frag_result
      integer, intent(in) :: monomers(:)
      type(system_geometry_t), intent(in) :: sys_geom
      real(dp), intent(in) :: coeff
      type(mbe_result_t), intent(inout) :: mbe_result
      logical, intent(in) :: do_grad, do_hess, do_dipole_derivs
      logical, intent(in) :: do_shielding
         !! Add this term's shielding tensors to `mbe_result%nmr_shielding`
      logical, intent(in) :: do_raman
      logical, intent(in) :: do_bond_orders  !! Add this term's bond-order matrix
      logical, intent(in) :: do_bond_index   !! Add this term's quasi-atomic bond index

      integer :: i_mon, i_atom, j_mon, j_atom, icart
      integer :: frag_atom_i, frag_atom_j, sys_atom_i, sys_atom_j
      integer :: n_monomers, per_monomer

      n_monomers = size(monomers)
      per_monomer = sys_geom%atoms_per_monomer

      frag_atom_i = 0
      do i_mon = 1, n_monomers
         do i_atom = 1, per_monomer
            frag_atom_i = frag_atom_i + 1
            sys_atom_i = (monomers(i_mon) - 1)*per_monomer + i_atom

            if (do_grad) then
               mbe_result%gradient(:, sys_atom_i) = mbe_result%gradient(:, sys_atom_i) + &
                                                    coeff*frag_result%gradient(:, frag_atom_i)
            end if

            if (do_shielding) then
               mbe_result%nmr_shielding(:, :, sys_atom_i) = &
                  mbe_result%nmr_shielding(:, :, sys_atom_i) &
                  + coeff*frag_result%nmr_shielding(:, :, frag_atom_i)
            end if

            if (do_dipole_derivs) then
               do icart = 1, 3
                  mbe_result%dipole_derivatives(:, (sys_atom_i - 1)*3 + icart) = &
                     mbe_result%dipole_derivatives(:, (sys_atom_i - 1)*3 + icart) + &
                     coeff*frag_result%dipole_derivatives(:, (frag_atom_i - 1)*3 + icart)
               end do
            end if

            if (do_raman) then
               do icart = 1, 3
                  mbe_result%polarizability_derivatives(:, (sys_atom_i - 1)*3 + icart) = &
                     mbe_result%polarizability_derivatives(:, (sys_atom_i - 1)*3 + icart) + &
                     coeff*frag_result%polarizability_derivatives(:, (frag_atom_i - 1)*3 + icart)
               end do
            end if

            if (do_hess .or. do_bond_orders .or. do_bond_index) then
               frag_atom_j = 0
               do j_mon = 1, n_monomers
                  do j_atom = 1, per_monomer
                     frag_atom_j = frag_atom_j + 1
                     sys_atom_j = (monomers(j_mon) - 1)*per_monomer + j_atom

                     if (do_bond_orders) then
                        mbe_result%bond_orders(sys_atom_i, sys_atom_j) = &
                           mbe_result%bond_orders(sys_atom_i, sys_atom_j) &
                           + coeff*frag_result%bond_orders(frag_atom_i, frag_atom_j)
                     end if
                     if (do_bond_index) then
                        mbe_result%quao_bond_index(sys_atom_i, sys_atom_j) = &
                           mbe_result%quao_bond_index(sys_atom_i, sys_atom_j) &
                           + coeff*frag_result%quao_rows%atom_bond_index(frag_atom_i, frag_atom_j)
                     end if
                     if (.not. do_hess) cycle

                     mbe_result%hessian(3*sys_atom_i - 2:3*sys_atom_i, 3*sys_atom_j - 2:3*sys_atom_j) = &
                        mbe_result%hessian(3*sys_atom_i - 2:3*sys_atom_i, 3*sys_atom_j - 2:3*sys_atom_j) + &
                        coeff*frag_result%hessian(3*frag_atom_i - 2:3*frag_atom_i, &
                                                  3*frag_atom_j - 2:3*frag_atom_j)
                  end do
               end do
            end if
         end do
      end do

   end subroutine accumulate_uncapped

   subroutine compute_mbe_dipole(fragment_idx, fragment, lookup, results, delta_dipoles, n, world_comm, scheme)
      !! Bottom-up computation of n-body dipole correction
      !!
      !! Mirrors the energy: deltaDipole = Dipole - sum(all subset deltaDipoles).
      !! Dipoles are additive vectors in the system frame, so no coordinate
      !! mapping is needed.
      use mqc_result_types, only: calculation_result_t
      integer(int64), intent(in) :: fragment_idx
      integer, intent(in) ::  n
      integer, intent(in) :: fragment(:)
      type(fragment_lookup_t), intent(in) :: lookup
      type(calculation_result_t), intent(in) :: results(:)
      real(dp), intent(inout) :: delta_dipoles(:, :)  !! (3, fragment_count)
      type(comm_t), intent(in), optional :: world_comm  !! MPI communicator for abort
      integer, intent(in), optional :: scheme
         !! A `COUNTERPOISE_*` constant, as in `compute_mbe_delta`. Absent
         !! means the ordinary expansion.

      integer :: subset_size, i
      integer :: indices(MAX_MBE_LEVEL), subset(MAX_MBE_LEVEL)  ! Stack arrays to avoid heap contention
      integer(int64) :: subset_idx
      integer :: key(size(fragment))  ! As wide as the row; see `compute_mbe_delta`
      integer :: key_len
      logical :: has_next, counterpoise

      ! Declared and branched on but never assigned until now: this routine had
      ! no scheme argument at all, so under counterpoise it took whichever
      ! branch an undefined flag selected and looked the subset up with the
      ! wrong key. Its sibling `compute_mbe_delta` has always taken one.
      counterpoise = .false.
      if (present(scheme)) counterpoise = scheme /= COUNTERPOISE_NONE

      ! Start with the full n-mer dipole
      delta_dipoles(:, fragment_idx) = results(fragment_idx)%dipole

      ! Subtract all proper subsets (size 1 to n-1)
      do subset_size = 1, n - 1
         ! Initialize first combination
         do i = 1, subset_size
            indices(i) = i
         end do

         ! Loop through all combinations
         do
            ! Build current subset, keeping a ghosted row's ghosts; see
            ! `compute_mbe_delta`.
            if (counterpoise) then
               call vmfc_row_subset_key(fragment, indices(1:subset_size), subset_size, &
                                        key, key_len)
            else
               do i = 1, subset_size
                  subset(i) = fragment(indices(i))
               end do
               key(1:subset_size) = subset(1:subset_size)
               key_len = subset_size
            end if

            ! Look up subset index
            subset_idx = lookup%find(key(1:key_len), key_len)
            if (subset_idx < 0) then
               call logger%error("Subset not found in MBE dipole computation")
               if (present(world_comm)) then
                  call abort_run(world_comm, 1)
               else
                  error stop "Subset not found in MBE dipole!"
               end if
            end if

            ! Subtract pre-computed delta dipole
            delta_dipoles(:, fragment_idx) = delta_dipoles(:, fragment_idx) - &
                                             delta_dipoles(:, subset_idx)

            ! Get next combination
            call get_next_combination(indices, subset_size, n, has_next)
            if (.not. has_next) exit
         end do
      end do

   end subroutine compute_mbe_dipole

   !---------------------------------------------------------------------------
   ! Helper subroutines for reducing code duplication
   !---------------------------------------------------------------------------

   subroutine build_mbe_lookup_table(polymers, fragment_count, max_level, lookup, error)
      !! Build hash table for fast fragment lookups
      use mqc_error, only: error_t
      integer, intent(in) :: polymers(:, :)
      integer(int64), intent(in) :: fragment_count
      integer, intent(in) :: max_level
      type(fragment_lookup_t), intent(inout) :: lookup
      type(error_t), intent(out), optional :: error

      integer(int64) :: i
      integer :: fragment_size
      type(timer_type) :: lookup_timer
      type(error_t) :: insert_error

      call lookup_timer%start()
      call lookup%init(fragment_count)
      do i = 1_int64, fragment_count
         fragment_size = fragment_size_of(polymers(i, :))
         call lookup%insert(polymers(i, :), fragment_size, i, insert_error)
         if (insert_error%has_error()) then
            if (present(error)) then
               error = insert_error
               call error%add_context("build_mbe_lookup_table")
            end if
            return
         end if
      end do
      call lookup_timer%stop()
      call logger%debug("Time to build lookup table: "//to_char(lookup_timer%get_elapsed_time())//" s")
      call logger%debug("Hash table size: "//to_char(lookup%table_size)// &
                        ", entries: "//to_char(lookup%n_entries))
   end subroutine build_mbe_lookup_table

   subroutine collect_unconverged(scf_status, polymers, fragment_count, ids, monomers)
      !! The fragments that failed, and which monomers each was built from
      !!
      !! **Three outcomes, and the caller tells them apart by allocation.** A
      !! method that reported returns a list, empty when nothing failed -- a
      !! `count` of zero is the statement that everything converged. A method
      !! that never reported returns *nothing allocated*, and the writer omits
      !! the section entirely, so a consumer reads its absence as "no
      !! information" rather than as success.
      !!
      !! `SCF_UNKNOWN` is not a failure and is never listed. The list is not
      !! truncated.
      integer, intent(in) :: scf_status(:)
      integer, intent(in) :: polymers(:, :)
      integer(int64), intent(in) :: fragment_count
      integer(int64), allocatable, intent(out) :: ids(:)
      integer, allocatable, intent(out) :: monomers(:, :)

      integer(int64) :: i, n_bad, k

      ! Nobody reported: leave both unallocated and say nothing, rather than
      ! claim that none of a million silent fragments failed.
      if (all(scf_status(1:fragment_count) == SCF_UNKNOWN)) return

      n_bad = count(scf_status(1:fragment_count) == SCF_NOT_CONVERGED, kind=int64)
      allocate (ids(n_bad), monomers(n_bad, size(polymers, 2)))
      if (n_bad == 0_int64) return

      k = 0_int64
      do i = 1_int64, fragment_count
         if (scf_status(i) /= SCF_NOT_CONVERGED) cycle
         k = k + 1_int64
         ids(k) = i
         monomers(k, :) = polymers(i, :)
      end do
   end subroutine collect_unconverged

   subroutine score_unconverged(ids, monomers, delta_energies, deltas, &
                                culprits, counts)
      !! What the failures cost, and which monomers keep turning up in them
      !!
      !! `deltas` is each failed fragment's own contribution to the total, so a
      !! run whose failures contribute almost nothing can be accepted rather
      !! than repeated.
      !!
      !! `culprits` and `counts` are the distinct monomers involved and how many
      !! failures each appears in, sorted by count, descending. A monomer with a
      !! wrecked geometry, a mis-assigned charge or an accidental radical drags
      !! down every fragment it belongs to, so failures cluster on their cause.
      integer(int64), intent(in) :: ids(:)
      integer, intent(in) :: monomers(:, :)
      real(dp), intent(in) :: delta_energies(:)
      real(dp), allocatable, intent(out) :: deltas(:)
      integer, allocatable, intent(out) :: culprits(:)
      integer(int64), allocatable, intent(out) :: counts(:)

      integer, allocatable :: seen(:)
      integer(int64), allocatable :: tally(:)
      integer :: n_seen, i, j, m, slot, pos
      integer :: swap_m
      integer(int64) :: swap_c

      allocate (deltas(size(ids)))
      do i = 1, size(ids)
         deltas(i) = delta_energies(ids(i))
      end do

      ! At most every slot of every failed fragment names a distinct monomer.
      allocate (seen(size(monomers, 1)*size(monomers, 2)))
      allocate (tally(size(seen)))
      n_seen = 0
      do i = 1, size(ids)
         do j = 1, size(monomers, 2)
            m = monomers(i, j)
            if (m <= 0) cycle
            slot = 0
            do pos = 1, n_seen
               if (seen(pos) == m) then
                  slot = pos
                  exit
               end if
            end do
            if (slot == 0) then
               n_seen = n_seen + 1
               seen(n_seen) = m
               tally(n_seen) = 0_int64
               slot = n_seen
            end if
            tally(slot) = tally(slot) + 1_int64
         end do
      end do

      allocate (culprits(n_seen), counts(n_seen))
      culprits = seen(1:n_seen)
      counts = tally(1:n_seen)
      deallocate (seen, tally)

      ! Descending by count. Selection sort: `n_seen` is the number of distinct
      ! monomers caught up in failures, which is small whenever this is worth
      ! reading.
      do i = 1, n_seen - 1
         slot = i
         do j = i + 1, n_seen
            if (counts(j) > counts(slot)) slot = j
         end do
         if (slot /= i) then
            swap_c = counts(i)
            counts(i) = counts(slot)
            counts(slot) = swap_c
            swap_m = culprits(i)
            culprits(i) = culprits(slot)
            culprits(slot) = swap_m
         end if
      end do
   end subroutine score_unconverged

   subroutine report_unconverged(scf_status, fragment_count, has_table)
      !! Say how many fragments did not converge, and name the first few
      integer, intent(in) :: scf_status(:)
      integer(int64), intent(in) :: fragment_count
      logical, intent(in) :: has_table
         !! Whether the run writes a fragment table to point at; a Hessian does not

      integer(int64) :: i, n_bad, n_unknown, shown
      character(len=256) :: line

      n_bad = count(scf_status(1:fragment_count) == SCF_NOT_CONVERGED, kind=int64)
      n_unknown = count(scf_status(1:fragment_count) == SCF_UNKNOWN, kind=int64)

      if (n_unknown == fragment_count) then
         ! Every fragment silent means the method does not report, not that a
         ! million SCFs each declined to answer.
         call logger%info("SCF convergence not reported by this method")
         return
      end if

      if (n_bad == 0_int64) then
         call logger%info("All "//to_char(fragment_count)//" fragments converged")
         return
      end if

      write (line, "(a,i0,a,i0,a)") "WARNING: ", n_bad, " of ", fragment_count, &
         " fragments did NOT converge -- this total is built from them"
      call logger%warning(trim(line))
      shown = 0_int64
      do i = 1_int64, fragment_count
         if (scf_status(i) /= SCF_NOT_CONVERGED) cycle
         shown = shown + 1_int64
         if (shown > 10_int64) exit
         call logger%warning("  fragment "//to_char(i))
      end do
      if (n_bad > 10_int64) then
         if (has_table) then
            call logger%warning("  ... and "//to_char(n_bad - 10_int64)// &
                                " more; see the scf column of the fragment table")
         else
            call logger%warning("  ... and "//to_char(n_bad - 10_int64)//" more")
         end if
      end if
   end subroutine report_unconverged

   subroutine expand_by_level(polymers, fragment_count, max_level, lookup, values, &
                              deltas, by_level, scheme, world_comm)
      !! The many-body recursion over one per-term quantity
      !!
      !! `deltas` (fragment_count) receives each term's correction and
      !! `by_level` (max_level) the sum of the corrections of each level's real
      !! terms. A counterpoise auxiliary row -- see `is_auxiliary_row` -- gets a
      !! delta, for its parent to subtract, and is never summed. Both must be
      !! zero on entry.
      integer, intent(in) :: polymers(:, :)
      integer(int64), intent(in) :: fragment_count
      integer, intent(in) :: max_level
      type(fragment_lookup_t), intent(in) :: lookup
      real(dp), intent(in) :: values(:)  !! (fragment_count) each term's own value
      real(dp), intent(inout) :: deltas(:)
      real(dp), intent(inout) :: by_level(:)
      integer, intent(in) :: scheme  !! A `COUNTERPOISE_*` constant
      type(comm_t), intent(in), optional :: world_comm

      integer(int64) :: i
      integer :: nlevel, fragment_size, row_width

      ! By n-mer level, so every subset is computed before it is needed and the
      ! result does not depend on the order the fragments arrived in.
      do nlevel = 1, max_level
         do i = 1_int64, fragment_count
            ! The *real* monomers set the level, so a counterpoise row like
            ! [1,-2] is a one-body term with no subsets to subtract, and it is
            ! computed at level 1 -- before the pair that needs it.
            fragment_size = int(real_count_of(polymers(i, :)))
            if (fragment_size /= nlevel) cycle
            row_width = fragment_size_of(polymers(i, :))

            if (fragment_size == 1) then
               deltas(i) = values(i)
            else
               deltas(i) = compute_mbe_delta(i, polymers(i, 1:row_width), lookup, values, &
                                             deltas, fragment_size, world_comm, scheme=scheme)
            end if

            ! An auxiliary row exists to be subtracted by its parent, never to
            ! be summed: the one-body term is each monomer in its *own* basis,
            ! so adding the ghosted one here would count it twice.
            if (.not. is_auxiliary_row(polymers(i, :), scheme)) then
               by_level(nlevel) = by_level(nlevel) + deltas(i)
            end if
         end do
      end do
   end subroutine expand_by_level

   subroutine print_mbe_energy_breakdown(sum_by_level, max_level, total_energy, correlation_by_level)
      !! Print MBE energy breakdown to logger
      !!
      !! With `correlation_by_level` (max_level) each level is also split into
      !! its SCF and correlation parts.
      real(dp), intent(in) :: sum_by_level(:)
      integer, intent(in) :: max_level
      real(dp), intent(in) :: total_energy
      real(dp), intent(in), optional :: correlation_by_level(:)

      integer :: nlevel
      character(len=256) :: energy_line
      real(dp) :: correlation

      call logger%info("MBE Energy breakdown:")
      do nlevel = 1, max_level
         if (abs(sum_by_level(nlevel)) > 1e-15_dp) then
            write (energy_line, "(a,i0,a,f20.10)") "  ", nlevel, "-body:  ", sum_by_level(nlevel)
            call logger%info(trim(energy_line))
         end if
      end do
      write (energy_line, "(a,f20.10)") "  Total:   ", total_energy
      call logger%info(trim(energy_line))

      if (.not. present(correlation_by_level)) return
      call logger%info("MBE Energy by component (Hartree):")
      write (energy_line, "(a,3a20)") "          ", "SCF", "correlation", "total"
      call logger%info(trim(energy_line))
      do nlevel = 1, max_level
         if (abs(sum_by_level(nlevel)) > 1e-15_dp) then
            write (energy_line, "(a,i0,a,3f20.10)") "  ", nlevel, "-body:  ", &
               sum_by_level(nlevel) - correlation_by_level(nlevel), &
               correlation_by_level(nlevel), sum_by_level(nlevel)
            call logger%info(trim(energy_line))
         end if
      end do
      correlation = sum(correlation_by_level(1:max_level))
      write (energy_line, "(a,3f20.10)") "  Total:   ", total_energy - correlation, &
         correlation, total_energy
      call logger%info(trim(energy_line))
   end subroutine print_mbe_energy_breakdown

   subroutine print_correlation_parts(mbe_result, max_level)
      !! Print the correlation energy of each level split into its parts
      !!
      !! One column per part some term had: the MP2 spin components, or the CC
      !! singles, doubles and triples. Nothing is printed for a method with only
      !! one part, whose column would repeat the correlation one.
      use mqc_result_types, only: mbe_result_t
      type(mbe_result_t), intent(in) :: mbe_result
      integer, intent(in) :: max_level

      integer :: nlevel, part, pos
      character(len=512) :: line

      if (count(mbe_result%correlation_part_present) < 2) return

      call logger%info("MBE Correlation energy by part (Hartree):")
      line = ""
      pos = 11
      do part = 1, N_CORRELATION_PARTS
         if (.not. mbe_result%correlation_part_present(part)) cycle
         write (line(pos:pos + 19), "(a20)") trim(CORRELATION_PART_NAMES(part))
         pos = pos + 20
      end do
      call logger%info(trim(line))
      do nlevel = 1, max_level
         line = ""
         write (line(1:10), "(a,i0,a)") "  ", nlevel, "-body:"
         pos = 11
         do part = 1, N_CORRELATION_PARTS
            if (.not. mbe_result%correlation_part_present(part)) cycle
            write (line(pos:pos + 19), "(f20.10)") mbe_result%correlation_parts_by_level(nlevel, part)
            pos = pos + 20
         end do
         call logger%info(trim(line))
      end do
      line = "  Total:"
      pos = 11
      do part = 1, N_CORRELATION_PARTS
         if (.not. mbe_result%correlation_part_present(part)) cycle
         write (line(pos:pos + 19), "(f20.10)") &
            sum(mbe_result%correlation_parts_by_level(1:max_level, part))
         pos = pos + 20
      end do
      call logger%info(trim(line))
   end subroutine print_correlation_parts

   subroutine print_mbe_gradient_info(total_gradient, sys_geom, current_log_level)
      !! Print MBE gradient information
      real(dp), intent(in) :: total_gradient(:, :)
      type(system_geometry_t), intent(in) :: sys_geom
      integer, intent(in) :: current_log_level

      integer :: iatom
      character(len=256) :: grad_line

      call logger%info("MBE gradient computation completed")
      call logger%info("  Total gradient norm: "//to_char(sqrt(sum(total_gradient**2))))

      if (sys_geom%total_atoms < 100) then
         call logger%large_info(" ")
         call logger%large_info("Total MBE Gradient (Hartree/Bohr):")
         do iatom = 1, sys_geom%total_atoms
            write (grad_line, "(a,i5,a,3f20.12)") "  Atom ", iatom, ": ", &
               total_gradient(1, iatom), total_gradient(2, iatom), total_gradient(3, iatom)
            call logger%large_info(trim(grad_line))
         end do
         call logger%large_info(" ")
      end if
   end subroutine print_mbe_gradient_info

   subroutine assemble_interaction(polymers, fragment_count, max_level, reference, scheme, &
                                   energies, delta_energies, mbe_result, world_comm)
      !! The reference fragment's energy, and every correction whose term holds it
      !!
      !! A term counts when it is a real row -- not a counterpoise auxiliary --
      !! of two or more monomers, one of which is the reference. Allocates the
      !! two per-level arrays of `mbe_result`, (max_level), element 1 zero.
      ! Each delta here is the one the ordinary expansion computes for the same
      ! term, because every subset it subtracts is in the reduced list too --
      ! which is what `apply_reference_closure` keeps, and why. The sum is the
      ! reference's share of the full expansion's many-body energy, term for
      ! term, and nothing else.
      use mqc_result_types, only: mbe_result_t
      integer, intent(in) :: polymers(:, :)
      integer(int64), intent(in) :: fragment_count
      integer, intent(in) :: max_level
      integer, intent(in) :: reference  !! Monomer number, 1-based
      integer, intent(in) :: scheme     !! A `COUNTERPOISE_*` constant
      real(dp), intent(in) :: energies(:), delta_energies(:)
      type(mbe_result_t), intent(inout) :: mbe_result
      type(comm_t), intent(in), optional :: world_comm

      integer(int64) :: i
      integer :: n
      logical :: found_reference

      if (allocated(mbe_result%interaction_by_level)) deallocate (mbe_result%interaction_by_level)
      if (allocated(mbe_result%interaction_count_by_level)) then
         deallocate (mbe_result%interaction_count_by_level)
      end if
      allocate (mbe_result%interaction_by_level(max_level))
      allocate (mbe_result%interaction_count_by_level(max_level))
      mbe_result%interaction_by_level = 0.0_dp
      mbe_result%interaction_count_by_level = 0_int64
      mbe_result%reference_fragment = reference
      found_reference = .false.

      do i = 1_int64, fragment_count
         if (is_auxiliary_row(polymers(i, :), scheme)) cycle
         if (.not. any(polymers(i, :) == reference)) cycle
         n = int(real_count_of(polymers(i, :)))
         if (n == 1) then
            mbe_result%reference_energy = energies(i)
            found_reference = .true.
         else if (n <= max_level) then
            mbe_result%interaction_by_level(n) = mbe_result%interaction_by_level(n) + delta_energies(i)
            mbe_result%interaction_count_by_level(n) = mbe_result%interaction_count_by_level(n) + 1_int64
         end if
      end do

      ! The closure keeps every term holding the reference, the reference
      ! alone among them, so this cannot fire on a list the driver built.
      if (.not. found_reference) then
         call logger%error("compute_mbe: reference fragment "//to_char(reference)// &
                           " has no one-body term in the list")
         if (present(world_comm)) call abort_run(world_comm, 1)
         error stop "reference fragment missing from the term list"
      end if

      mbe_result%interaction_energy = sum(mbe_result%interaction_by_level)
      mbe_result%has_interaction = .true.
   end subroutine assemble_interaction

   subroutine print_interaction_breakdown(mbe_result, max_level)
      !! Print the reference fragment's interaction energy, level by level
      !!
      !! The reference is named in both the deck's numbering and the fragment
      !! table's, and the line that says "Total" in an ordinary run says what
      !! this number is instead, so the log cannot be read as a total energy.
      use mqc_result_types, only: mbe_result_t
      type(mbe_result_t), intent(in) :: mbe_result
      integer, intent(in) :: max_level

      integer :: nlevel
      character(len=256) :: line

      write (line, "(a,i0,a,i0,a)") "Interaction energy of reference fragment ", &
         mbe_result%reference_fragment - 1, " (0-based, as in the deck; monomer ", &
         mbe_result%reference_fragment, " in the fragment table):"
      call logger%info(trim(line))
      write (line, "(a,f20.10)") "  Reference fragment energy:  ", mbe_result%reference_energy
      call logger%info(trim(line))
      do nlevel = 2, max_level
         write (line, "(a,i0,a,f20.10,a,i0,a)") "  ", nlevel, "-body terms:              ", &
            mbe_result%interaction_by_level(nlevel), "   (", &
            mbe_result%interaction_count_by_level(nlevel), " terms)"
         call logger%info(trim(line))
      end do
      write (line, "(a,f20.10)") "  Interaction energy:         ", mbe_result%interaction_energy
      call logger%info(trim(line))
      call logger%info("  (the sum of the many-body corrections that contain the reference;")
      call logger%info("   not a total energy, and no total energy is reported)")
   end subroutine print_interaction_breakdown

   subroutine compute_mbe(polymers, fragment_count, max_level, results, &
                          mbe_result, sys_geom, world_comm, json_data, reference, counterpoise_scheme)
      !! Compute many-body expansion (MBE) energy with optional gradient, hessian, and dipole
      !!
      !! What is computed follows what the caller pre-allocated in `mbe_result`:
      !!   - `gradient` allocated: compute gradient (requires `sys_geom`)
      !!   - `hessian` allocated: compute hessian (requires `sys_geom`)
      !!   - `dipole` allocated: compute the total dipole moment
      !!
      !! Bond connectivity comes from `sys_geom%bonds`, and `json_data`, when
      !! present, is filled for the JSON writer.
      !!
      !! With `reference` the list is the reduced one `apply_reference_closure`
      !! builds, and what is reported is that fragment's interaction energy --
      !! `mbe_result%has_interaction` -- rather than a total: `has_energy`
      !! stays false, and the dipole, which would be the reduced sum's, is not
      !! assembled. Energies only; a derivative is refused.
      !!
      !! The counterpoise scheme is the caller's to name, and `polymers` is
      !! checked against it by `rows_match_counterpoise` before anything is
      !! summed: a list that disagrees with the scheme aborts the run rather
      !! than returning a number. Derivatives are refused under any scheme
      !! but `COUNTERPOISE_NONE`.
      use mqc_result_types, only: calculation_result_t, mbe_result_t

      ! Required arguments
      integer(int64), intent(in) :: fragment_count
      integer, intent(in) ::  max_level
      integer, intent(in) :: polymers(:, :)
      type(calculation_result_t), intent(in) :: results(:)
      type(mbe_result_t), intent(inout) :: mbe_result  !! Pre-allocated by caller

      ! Optional arguments
      type(system_geometry_t), intent(in), optional :: sys_geom  !! Required for gradient/hessian
      type(comm_t), intent(in), optional :: world_comm           !! MPI communicator for abort
      type(json_output_data_t), intent(out), optional :: json_data  !! JSON output data
      integer, intent(in), optional :: reference
         !! The fragment whose interaction energy is wanted, as a monomer
         !! number, 1-based. Absent or 0 is the ordinary expansion.
      integer, intent(in), optional :: counterpoise_scheme
         !! A `COUNTERPOISE_*` constant naming how `polymers` was built. Absent
         !! means `COUNTERPOISE_NONE`.

      ! Local variables
      integer(int64) :: i
      integer :: fragment_size, row_width, nlevel, current_log_level, hess_dim
      integer :: scheme, n_monomers
      logical :: interaction, split_correlation
      real(dp), allocatable :: sum_by_level(:), delta_energies(:), energies(:)
      real(dp), allocatable :: correlation(:), correlation_deltas(:)
      real(dp), allocatable :: parts(:, :)  !! (fragment_count, N_CORRELATION_PARTS)
      real(dp), allocatable :: part_deltas(:)
      integer :: part
      real(dp), allocatable :: delta_dipoles(:, :)  !! (3, fragment_count)
      real(dp), allocatable :: coeffs(:)  !! (fragment_count) collapsed MBE weight per fragment
      real(dp), allocatable :: ir_intensities(:)  !! IR intensities in km/mol
      logical :: do_detailed_print, compute_grad, compute_hess, compute_dipole, compute_dipole_derivs
      logical :: compute_raman
      real(dp), allocatable :: raman_activities(:), raman_depolarization(:)
      logical :: compute_shielding
      logical :: compute_bond_orders, compute_bond_index
      type(fragment_lookup_t) :: lookup
      type(timer_type) :: assembly_timer
      logical, allocatable :: joined_pairs(:, :)
      integer, allocatable :: pair_members(:)
      type(interaction_bonding_term_t), allocatable :: bonding_terms(:)

      ! Determine what to compute based on allocated components in mbe_result
      compute_grad = allocated(mbe_result%gradient)
      compute_hess = allocated(mbe_result%hessian)
      compute_dipole = allocated(mbe_result%dipole)
      compute_dipole_derivs = .false.  ! Will be set true if all fragments have dipole_derivatives

      ! Validate inputs for gradient computation
      if (compute_grad) then
         do i = 1_int64, fragment_count
            if (.not. results(i)%has_gradient) then
               call logger%error("Fragment "//to_char(i)//" does not have gradient!")
               if (present(world_comm)) then
                  call abort_run(world_comm, 1)
               else
                  error stop "Missing gradient in compute_mbe_internal"
               end if
            end if
         end do
      end if

      ! Validate inputs for hessian computation
      if (compute_hess) then
         do i = 1_int64, fragment_count
            if (.not. results(i)%has_hessian) then
               call logger%error("Fragment "//to_char(i)//" does not have Hessian!")
               if (present(world_comm)) then
                  call abort_run(world_comm, 1)
               else
                  error stop "Missing Hessian in compute_mbe_internal"
               end if
            end if
         end do
         hess_dim = 3*sys_geom%total_atoms
      end if

      ! Validate inputs for dipole computation
      if (compute_dipole) then
         do i = 1_int64, fragment_count
            if (.not. results(i)%has_dipole) then
               call logger%warning("Fragment "//to_char(i)//" does not have dipole - skipping dipole MBE")
               compute_dipole = .false.
               exit
            end if
         end do
      end if

      interaction = .false.
      if (present(reference)) interaction = reference > 0
      if (interaction) then
         ! The terms that do not contain the reference were skipped, so a
         ! derivative assembled from what is left would be the gradient of no
         ! energy at all. The driver refuses the combination before any
         ! fragment runs; this is the backstop for a caller that did not.
         if (compute_grad .or. compute_hess) then
            call logger%error("compute_mbe: an interaction energy is an energy only; "// &
                              "no gradient or Hessian is assembled from a reduced "// &
                              "expansion")
            if (present(world_comm)) call abort_run(world_comm, 1)
            error stop "interaction energy derivatives are not implemented"
         end if
         ! Summed over a list missing terms, the dipole would be no molecule's.
         compute_dipole = .false.
      end if

      ! Check if dipole derivatives are available (for IR intensities)
      if (compute_hess) then
         compute_dipole_derivs = .true.
         do i = 1_int64, fragment_count
            if (.not. results(i)%has_dipole_derivatives) then
               compute_dipole_derivs = .false.
               exit
            end if
         end do
      end if

      ! Raman activities ride on the dipole derivatives: assembled when the
      ! Hessian and they are, and every term carries its polarizability
      ! derivatives as well.
      compute_raman = compute_dipole_derivs
      if (compute_raman) then
         do i = 1_int64, fragment_count
            if (.not. allocated(results(i)%polarizability_derivatives)) then
               compute_raman = .false.
               exit
            end if
         end do
      end if

      ! Shieldings are assembled when every term carries its own: a property
      ! of one atom, expanded as the gradient is, over the terms that hold
      ! the atom. It needs the geometry for the map from a term's atoms to
      ! the system's, and a reduced expansion has no system to report.
      compute_shielding = present(sys_geom)
      if (compute_shielding) then
         do i = 1_int64, fragment_count
            if (.not. allocated(results(i)%nmr_shielding)) then
               compute_shielding = .false.
               exit
            end if
         end do
      end if
      if (interaction) compute_shielding = .false.

      ! Bond orders and the quasi-atomic bond index are properties of an atom
      ! pair, expanded as the Hessian's atom-pair blocks are: each term's
      ! matrix mapped onto the system's atoms and weighted. Assembled when
      ! every term carries one; a reduced expansion has no system to report,
      ! and its reference's bonding is reported per term instead.
      call decide_pair_properties(results, fragment_count, present(sys_geom) .and. .not. interaction, &
                                  compute_bond_orders, compute_bond_index)

      ! Get logger configuration
      call logger%configuration(level=current_log_level)
      do_detailed_print = (current_log_level >= verbose_level)

      ! Allocate energy arrays (always needed)
      allocate (sum_by_level(max_level))
      allocate (delta_energies(fragment_count))
      allocate (energies(fragment_count))
      sum_by_level = 0.0_dp
      delta_energies = 0.0_dp

      ! Extract total energies from results
      do i = 1_int64, fragment_count
         energies(i) = results(i)%energy%total()
      end do

      ! The correlation part of each term, split out when any term has one. A
      ! term taken back from a checkpoint holds its total and nothing else, so
      ! one of those makes the split unknowable rather than zero.
      allocate (correlation(fragment_count))
      do i = 1_int64, fragment_count
         correlation(i) = results(i)%energy%mp2%total() + results(i)%energy%cc%total() &
                          + results(i)%energy%f12%total() + results(i)%energy%mrpt2
      end do
      split_correlation = .not. interaction .and. any(correlation /= 0.0_dp)
      if (split_correlation .and. any(results(1:fragment_count)%energy_total_only)) then
         call logger%info("Some fragments were taken from a checkpoint, which records "// &
                          "only their total energy; the correlation contributions "// &
                          "are not reported")
         split_correlation = .false.
      end if

      ! Derivatives are accumulated straight into the system-sized totals below, so
      ! no per-fragment delta arrays are needed for them -- only the zeroed targets.
      if (compute_grad) mbe_result%gradient = 0.0_dp
      if (compute_hess) mbe_result%hessian = 0.0_dp
      if (allocated(mbe_result%sigma)) deallocate (mbe_result%sigma)
      if (compute_grad .and. present(sys_geom)) then
         if (sys_geom%cell%active) allocate (mbe_result%sigma(3, 3), source=0.0_dp)
      end if

      ! Allocate dipole delta arrays if needed (O(fragment_count) scalars, kept as-is)
      if (compute_dipole) then
         allocate (delta_dipoles(3, fragment_count))
         delta_dipoles = 0.0_dp
         mbe_result%dipole = 0.0_dp
      end if

      if (compute_dipole_derivs) then
         allocate (mbe_result%dipole_derivatives(3, hess_dim))
         mbe_result%dipole_derivatives = 0.0_dp
      end if
      if (compute_raman) then
         allocate (mbe_result%polarizability_derivatives(N_SYMMETRIC, hess_dim))
         mbe_result%polarizability_derivatives = 0.0_dp
      end if

      ! Build hash table for fast fragment lookups
      block
         use mqc_error, only: error_t
         type(error_t) :: lookup_error
         call build_mbe_lookup_table(polymers, fragment_count, max_level, lookup, lookup_error)
         if (lookup_error%has_error()) then
            call logger%error("Failed to build lookup table: "//lookup_error%get_message())
            if (present(world_comm)) then
               call abort_run(world_comm, 1)
            else
               error stop "Failed to build lookup table"
            end if
         end if
      end block

      ! The scheme is named by the caller and the rows are held to it. Read off
      ! the rows it could not be told apart from the other scheme at L = N, and
      ! a flag alone could disagree with them, so the rows are checked against
      ! it and a mismatch stops the run before any sum is taken.
      scheme = COUNTERPOISE_NONE
      if (present(counterpoise_scheme)) scheme = counterpoise_scheme
      if (present(sys_geom)) then
         n_monomers = sys_geom%n_monomers
      else
         ! The full-basis rows of a scheme name every monomer, so the largest
         ! entry is the system size whenever there are any to check.
         n_monomers = maxval(abs(polymers(1:fragment_count, :)))
      end if
      if (.not. rows_match_counterpoise(polymers, fragment_count, n_monomers, scheme)) then
         call logger%error("compute_mbe: the term list does not match the counterpoise "// &
                           "scheme it was given ("//counterpoise_scheme_name(scheme)// &
                           "). The rows decide which terms are summed, so a list built "// &
                           "for another scheme would return a wrong energy.")
         if (present(world_comm)) call abort_run(world_comm, 1)
         error stop "term list does not match the counterpoise scheme"
      end if

      ! Said here and not where the scheme is read, so the line cannot name a
      ! scheme the rows above did not just confirm.
      select case (scheme)
      case (COUNTERPOISE_VMFC)
         call logger%info("Counterpoise: vmfc. Each subset of an n-mer is solved in that n-mer's "// &
                          "basis; the 1-body term keeps each monomer's own basis.")
      case (COUNTERPOISE_SSFC)
         call logger%info("Counterpoise: ssfc. Every term of order 2 and above is solved in the "// &
                          "basis of all "//to_char(n_monomers)//" monomers; the 1-body term keeps "// &
                          "each monomer's own basis.")
      case default
         ! No counterpoise: nothing to say, and a run without it is unchanged.
      end select

      call expand_by_level(polymers, fragment_count, max_level, lookup, energies, &
                           delta_energies, sum_by_level, scheme, world_comm)

      ! The correlation part runs through the same recursion on its own. The
      ! expansion is linear, so the reference part of any term or level is the
      ! total minus this one, and nothing is gained by expanding it as well.
      mbe_result%has_correlation = .false.
      if (allocated(mbe_result%correlation_by_level)) deallocate (mbe_result%correlation_by_level)
      if (split_correlation) then
         allocate (correlation_deltas(fragment_count))
         allocate (mbe_result%correlation_by_level(max_level))
         correlation_deltas = 0.0_dp
         mbe_result%correlation_by_level = 0.0_dp
         call expand_by_level(polymers, fragment_count, max_level, lookup, correlation, &
                              correlation_deltas, mbe_result%correlation_by_level, scheme, &
                              world_comm)
         mbe_result%correlation_energy = sum(mbe_result%correlation_by_level)

         ! And each piece of it on its own -- the MP2 spin components, or the
         ! CC singles, doubles and triples -- whose many-body behaviour need
         ! not match the total's. Only the pieces some term has are expanded.
         allocate (parts(fragment_count, N_CORRELATION_PARTS))
         do i = 1_int64, fragment_count
            parts(i, :) = correlation_parts(results(i)%energy)
         end do
         allocate (mbe_result%correlation_parts_by_level(max_level, N_CORRELATION_PARTS))
         allocate (part_deltas(fragment_count))
         mbe_result%correlation_parts_by_level = 0.0_dp
         do part = 1, N_CORRELATION_PARTS
            mbe_result%correlation_part_present(part) = any(parts(:, part) /= 0.0_dp)
            if (.not. mbe_result%correlation_part_present(part)) cycle
            part_deltas = 0.0_dp
            call expand_by_level(polymers, fragment_count, max_level, lookup, parts(:, part), &
                                 part_deltas, mbe_result%correlation_parts_by_level(:, part), &
                                 scheme, world_comm)
         end do
         mbe_result%has_correlation = .true.
      end if

      if (compute_dipole) then
         ! By n-mer level, for the reason `expand_by_level` gives.
         do nlevel = 1, max_level
            do i = 1_int64, fragment_count
               fragment_size = int(real_count_of(polymers(i, :)))
               row_width = fragment_size_of(polymers(i, :))
               if (fragment_size /= nlevel) cycle

               if (fragment_size == 1) then
                  ! For 1-body, delta dipole is just the fragment dipole
                  delta_dipoles(:, i) = results(i)%dipole
               else
                  ! `row_width`, not `fragment_size`: slicing to the real
                  ! monomers drops an auxiliary row's ghosts, so a row like
                  ! [1,2,-3] was looked up in the AB basis rather than the
                  ! parent ABC one -- the wrong number at VMFC(2), and the
                  ! wrong basis recursed at VMFC(3) and above.
                  call compute_mbe_dipole(i, polymers(i, 1:row_width), lookup, &
                                          results, delta_dipoles, fragment_size, world_comm, &
                                          scheme=scheme)
               end if
            end do
         end do
      end if

      ! Collapse the delta recursion into one weight per fragment while the lookup
      ! table is still alive. Only needed for the quantities that are mapped into
      ! system coordinates; energy and dipole stay on the O(fragment_count) path.
      if (scheme /= COUNTERPOISE_NONE .and. compute_shielding) then
         ! The same weights, with the same blindness to ghosted rows, so the
         ! shieldings are left out and the energy is still reported.
         call logger%warning("shieldings are not assembled under counterpoise: "// &
                             "the expansion's weights do not know a ghosted term "// &
                             "from an ordinary one")
         compute_shielding = .false.
      end if
      if (scheme /= COUNTERPOISE_NONE .and. (compute_bond_orders .or. compute_bond_index)) then
         call logger%warning("bond orders are not assembled under counterpoise: "// &
                             "the expansion's weights do not know a ghosted term "// &
                             "from an ordinary one")
         compute_bond_orders = .false.
         compute_bond_index = .false.
      end if
      if (scheme /= COUNTERPOISE_NONE .and. &
          (compute_grad .or. compute_hess .or. compute_dipole_derivs)) then
         ! `compute_mbe_coefficients` collapses the delta recursion with
         ! unghosted subset keys and cannot tell a ghosted row from an ordinary
         ! one, so under any counterpoise scheme it would assemble the weights
         ! from the wrong terms and return a derivative that was wrong without
         ! looking wrong. Refused until it learns the key rule
         ! `compute_mbe_delta` uses.
         call logger%error("counterpoise: energies only for now. The gradient, "// &
                           "Hessian and dipole-derivative path collapses the "// &
                           "expansion with uncorrected subset weights, so it "// &
                           "would return a wrong derivative rather than fail. "// &
                           "Run the energy, or drop counterpoise.")
         if (present(world_comm)) call abort_run(world_comm, 1)
         error stop "counterpoise gradients are not implemented"
      end if

      if (compute_shielding) then
         allocate (mbe_result%nmr_shielding(3, 3, sys_geom%total_atoms))
         mbe_result%nmr_shielding = 0.0_dp
      end if
      if (compute_bond_orders) then
         allocate (mbe_result%bond_orders(sys_geom%total_atoms, sys_geom%total_atoms))
         mbe_result%bond_orders = 0.0_dp
      end if
      if (compute_bond_index) then
         allocate (mbe_result%quao_bond_index(sys_geom%total_atoms, sys_geom%total_atoms))
         mbe_result%quao_bond_index = 0.0_dp
      end if
      if (compute_grad .or. compute_hess .or. compute_dipole_derivs .or. compute_shielding &
          .or. compute_bond_orders .or. compute_bond_index) then
         allocate (coeffs(fragment_count))
         call compute_mbe_coefficients(polymers, fragment_count, max_level, lookup, coeffs)
      end if

      ! Clean up lookup table
      call lookup%destroy()

      ! Compute totals and set status flags. A reduced expansion has no total
      ! to report, and its sum is not written anywhere a total would be read.
      if (interaction) then
         call assemble_interaction(polymers, fragment_count, max_level, reference, scheme, &
                                   energies, delta_energies, mbe_result, world_comm)
      else
         mbe_result%total_energy = sum(sum_by_level)
         mbe_result%has_energy = .true.
      end if

      ! Fold every fragment's derivatives into the system totals in one pass. The
      ! fragment is rebuilt once per fragment and shared by all three quantities.
      if (allocated(coeffs)) then
         call assembly_timer%start()
         do i = 1_int64, fragment_count
            fragment_size = fragment_size_of(polymers(i, :))
            if (fragment_size < 1 .or. fragment_size > max_level) cycle
            if (coeffs(i) == 0.0_dp) cycle  ! Fragment cancels out of the expansion

            call accumulate_fragment_derivatives(results(i), polymers(i, 1:fragment_size), sys_geom, coeffs(i), &
                                                 mbe_result, compute_grad, compute_hess, compute_dipole_derivs, &
                                                 world_comm, do_shielding=compute_shielding, &
                                                 do_raman=compute_raman, &
                                                 do_bond_orders=compute_bond_orders, &
                                                 do_bond_index=compute_bond_index)
         end do
         call assembly_timer%stop()
         call logger%debug("Time to assemble MBE derivatives: "// &
                           to_char(assembly_timer%get_elapsed_time())//" s")

         if (compute_grad) mbe_result%has_gradient = .true.
         if (compute_hess) mbe_result%has_hessian = .true.
         if (compute_dipole_derivs) mbe_result%has_dipole_derivatives = .true.
         if (compute_shielding) then
            call logger%info("MBE shieldings assembled for "// &
                             to_char(sys_geom%total_atoms)//" atoms")
         end if
         if (compute_bond_orders) then
            ! One scheme across the terms, which `decide_pair_properties` checked
            mbe_result%bond_order_scheme = results(1)%bond_order_scheme
            mbe_result%bond_order_density = results(1)%analysis_density
            call print_assembled_pair_matrix(mbe_result%bond_orders, sys_geom, &
                                             trim(bond_order_title(mbe_result%bond_order_scheme))// &
                                             " bond orders, MBE("//to_char(max_level)//")")
         end if
         if (compute_bond_index) then
            call print_assembled_pair_matrix(mbe_result%quao_bond_index, sys_geom, &
                                             "Quasi-atomic bond index, MBE("// &
                                             to_char(max_level)//")")
         end if
      end if

      if (compute_dipole) then
         do i = 1_int64, fragment_count
            ! An auxiliary row is a ghosted copy of a smaller fragment, present
            ! so the counterpoise recursion has a parent-basis value to
            ! subtract. It is not a term of the expansion, and the energy sum
            ! above excludes it for that reason -- adding its dipole here put
            ! the ghosted monomers back into the total.
            if (is_auxiliary_row(polymers(i, :), scheme)) cycle
            fragment_size = int(real_count_of(polymers(i, :)))
            if (fragment_size <= max_level) then
               mbe_result%dipole = mbe_result%dipole + delta_dipoles(:, i)
            end if
         end do
         mbe_result%has_dipole = .true.
      end if

      ! Print energy breakdown (always)
      if (interaction) then
         call print_interaction_breakdown(mbe_result, max_level)
         if (present(sys_geom)) then
            block
               use mqc_error, only: error_t
               type(error_t) :: bonding_error

               ! A failure here costs the bonding report and nothing else: the
               ! energy above is already assembled.
               call collect_interaction_bonding(polymers, fragment_count, reference, scheme, results, &
                                                sys_geom, bonding_terms, bonding_error)
               if (bonding_error%has_error()) then
                  call logger%warning("the reference fragment's bonding could not be "// &
                                      "reported: "//bonding_error%get_message())
                  if (allocated(bonding_terms)) deallocate (bonding_terms)
               else if (allocated(bonding_terms)) then
                  call print_interaction_bonding(bonding_terms, sys_geom, reference)
               end if
            end block
         end if
      else
         if (mbe_result%has_correlation) then
            call print_mbe_energy_breakdown(sum_by_level, max_level, mbe_result%total_energy, &
                                            mbe_result%correlation_by_level)
            call print_correlation_parts(mbe_result, max_level)
         else
            call print_mbe_energy_breakdown(sum_by_level, max_level, mbe_result%total_energy)
         end if
      end if

      ! Print gradient info if computed
      if (compute_grad) then
         call print_mbe_gradient_info(mbe_result%gradient, sys_geom, current_log_level)
      end if

      ! Print hessian info if computed
      if (compute_hess) then
         call logger%info("MBE Hessian computation completed")
         call logger%info("  Total Hessian Frobenius norm: "//to_char(sqrt(sum(mbe_result%hessian**2))))

         ! Compute and print full vibrational analysis with thermochemistry
         block
            real(dp), allocatable :: frequencies(:), reduced_masses(:), force_constants(:)
            real(dp), allocatable :: cart_disp(:, :), fc_mdyne(:)
            type(thermochemistry_result_t) :: thermo_result
            integer :: n_at, n_modes

            call logger%info("  Computing vibrational analysis (projecting trans/rot modes)...")
            ! An unallocated derivative array is an absent argument, so one
            ! call serves a run with neither, either or both.
            call compute_vibrational_analysis(mbe_result%hessian, sys_geom%element_numbers, frequencies, &
                                              reduced_masses, force_constants, cart_disp, &
                                              coordinates=sys_geom%coordinates, &
                                              project_trans_rot=.true., &
                                              force_constants_mdyne=fc_mdyne, &
                                              dipole_derivatives=mbe_result%dipole_derivatives, &
                                              ir_intensities=ir_intensities, &
                                              polarizability_derivatives= &
                                              mbe_result%polarizability_derivatives, &
                                              raman_activities=raman_activities, &
                                              raman_depolarization=raman_depolarization)

            if (allocated(frequencies)) then
               ! Compute thermochemistry
               n_at = size(sys_geom%element_numbers)
               n_modes = size(frequencies)
               call compute_thermochemistry(sys_geom%coordinates, sys_geom%element_numbers, &
                                            frequencies, n_at, n_modes, thermo_result, &
                                            spin_multiplicity=sys_geom%multiplicity)

               ! Print vibrational analysis to log
               call print_vibrational_analysis(frequencies, reduced_masses, force_constants, &
                                               cart_disp, sys_geom%element_numbers, &
                                               force_constants_mdyne=fc_mdyne, &
                                               ir_intensities=ir_intensities, &
                                               coordinates=sys_geom%coordinates, &
                                               electronic_energy=mbe_result%total_energy, &
                                               raman_activities=raman_activities, &
                                               raman_depolarization=raman_depolarization, &
                                               spin_multiplicity=sys_geom%multiplicity)

               ! Populate json_data for vibrational output if present
               if (present(json_data)) then
                  json_data%output_mode = OUTPUT_MODE_MBE
                  json_data%total_energy = mbe_result%total_energy
                  json_data%has_energy = mbe_result%has_energy
                  json_data%has_vibrational = .true.

                  ! Copy vibrational data
                  allocate (json_data%frequencies(n_modes))
                  allocate (json_data%reduced_masses(n_modes))
                  allocate (json_data%force_constants(n_modes))
                  json_data%frequencies = frequencies
                  json_data%reduced_masses = reduced_masses
                  json_data%force_constants = fc_mdyne
                  json_data%thermo = thermo_result

                  if (allocated(ir_intensities)) then
                     allocate (json_data%ir_intensities(n_modes))
                     json_data%ir_intensities = ir_intensities
                     json_data%has_ir_intensities = .true.
                  end if
                  if (allocated(raman_activities)) then
                     json_data%raman_activities = raman_activities
                     json_data%raman_depolarization = raman_depolarization
                  end if

                  ! Copy dipole if available
                  if (mbe_result%has_dipole) then
                     allocate (json_data%dipole(3))
                     json_data%dipole = mbe_result%dipole
                     json_data%has_dipole = .true.
                  end if

                  ! Copy gradient if available
                  if (mbe_result%has_gradient) then
                     allocate (json_data%gradient, source=mbe_result%gradient)
                     json_data%has_gradient = .true.
                     if (allocated(mbe_result%sigma)) json_data%sigma = mbe_result%sigma
                  end if

                  if (allocated(mbe_result%nmr_shielding)) then
                     json_data%nmr_shielding = mbe_result%nmr_shielding
                     json_data%atomic_numbers = sys_geom%element_numbers
                  end if
                  call copy_pair_properties(mbe_result, max_level, json_data)

                  ! Copy hessian if available
                  if (mbe_result%has_hessian) then
                     allocate (json_data%hessian, source=mbe_result%hessian)
                     json_data%has_hessian = .true.
                  end if
               end if

               if (allocated(ir_intensities)) deallocate (ir_intensities)
               deallocate (frequencies, reduced_masses, force_constants, cart_disp, fc_mdyne)
            end if
         end block
      end if

      ! Print dipole info if computed
      if (compute_dipole) then
         block
            character(len=256) :: dipole_line
            real(dp) :: dipole_magnitude
            dipole_magnitude = norm2(mbe_result%dipole)*AU_TO_DEBYE
            call logger%info("MBE Dipole moment:")
            write (dipole_line, "(a,3f15.8)") "  Dipole (e*Bohr): ", mbe_result%dipole
            call logger%info(trim(dipole_line))
            write (dipole_line, "(a,f15.8)") "  Dipole magnitude (Debye): ", dipole_magnitude
            call logger%info(trim(dipole_line))
         end block
      end if

      ! Print detailed breakdown if requested
      if (do_detailed_print) then
         call print_detailed_breakdown(polymers, fragment_count, max_level, energies, delta_energies)
      end if

      call report_unconverged(results(1:fragment_count)%scf_status, fragment_count, &
                              has_table=.not. compute_hess)

      ! Populate json_data for non-Hessian case if present
      ! (Hessian case already handled above in the vibrational block)
      if (present(json_data) .and. .not. compute_hess) then
         json_data%output_mode = OUTPUT_MODE_MBE
         json_data%total_energy = mbe_result%total_energy
         json_data%has_energy = mbe_result%has_energy
         json_data%max_level = max_level
         json_data%fragment_count = fragment_count
         if (scheme /= COUNTERPOISE_NONE) json_data%counterpoise = counterpoise_scheme_name(scheme)

         ! Copy fragment breakdown data
         ! The rows as they ran, at their own width: a counterpoise row carries
         ! ghosts and need not fit in `max_level` columns.
         allocate (json_data%polymers(fragment_count, size(polymers, 2)))
         json_data%polymers = polymers(1:fragment_count, :)

         allocate (json_data%fragment_energies(fragment_count))
         json_data%fragment_energies = energies

         allocate (json_data%delta_energies(fragment_count))
         json_data%delta_energies = delta_energies

         ! Which two-body rows are not interaction energies. A pair whose
         ! monomers are joined by a severed bond carries the energy of
         ! re-forming it, which is three orders of magnitude larger than the
         ! interactions the rest of the table holds and would be read as a
         ! result by anyone scanning the column. Marked rather than corrected:
         ! subtracting a cut-bond reference needs a model calculation per
         ! distinct bond, and a flag is what stops a wrong number now.
         allocate (json_data%fragment_connected(fragment_count), source=.false.)
         if (present(sys_geom)) then
            call severed_bond_pairs(sys_geom, joined_pairs)
            do i = 1_int64, fragment_count
               if (count(polymers(i, :) > 0) /= 2) cycle
               pair_members = pack(polymers(i, :), polymers(i, :) > 0)
               json_data%fragment_connected(i) = joined_pairs(pair_members(1), pair_members(2))
            end do
            if (any(json_data%fragment_connected)) then
               call logger%info("  "//to_char(count(json_data%fragment_connected))// &
                                " two-body terms join monomers across a severed covalent bond.")
               call logger%info("  Their delta energies include the energy of re-forming that "// &
                                "bond and are not interaction energies.")
            end if
         end if

         ! The per-level sums of a reduced list mix the reference's terms with
         ! the subsets they needed, and are no level's energy; the interaction
         ! block carries the per-level numbers that mean something instead.
         if (interaction) then
            json_data%has_interaction = .true.
            json_data%reference_fragment = mbe_result%reference_fragment
            json_data%reference_energy = mbe_result%reference_energy
            json_data%interaction_energy = mbe_result%interaction_energy
            allocate (json_data%interaction_by_level, source=mbe_result%interaction_by_level)
            allocate (json_data%interaction_count_by_level, &
                      source=mbe_result%interaction_count_by_level)
            if (allocated(bonding_terms)) then
               call move_alloc(bonding_terms, json_data%interaction_bonding)
               json_data%has_interaction_bonding = .true.
               json_data%atomic_numbers = sys_geom%element_numbers
            end if
         else
            allocate (json_data%sum_by_level(max_level))
            json_data%sum_by_level = sum_by_level
            if (mbe_result%has_correlation) then
               json_data%fragment_correlation = correlation
               json_data%correlation_deltas = correlation_deltas
               json_data%correlation_by_level = mbe_result%correlation_by_level
               json_data%correlation_parts_by_level = mbe_result%correlation_parts_by_level
               json_data%correlation_part_present = mbe_result%correlation_part_present
            end if
         end if

         ! Copy fragment distances if available
         allocate (json_data%fragment_distances(fragment_count))
         allocate (json_data%fragment_scf_status(fragment_count))
         allocate (json_data%fragment_homo(fragment_count))
         allocate (json_data%fragment_lumo(fragment_count))
         allocate (json_data%fragment_has_orbitals(fragment_count))
         allocate (json_data%fragment_charges(fragment_count))
         allocate (json_data%fragment_multiplicities(fragment_count))
         do i = 1_int64, fragment_count
            json_data%fragment_distances(i) = results(i)%distance
            json_data%fragment_scf_status(i) = results(i)%scf_status
            ! Same rule the fragment was built and run with, from the same
            ! helper, so the table cannot disagree with what the SCF saw.
            call fragment_charge_multiplicity(sys_geom, &
                                              pack(polymers(i, :), polymers(i, :) > 0), &
                                              json_data%fragment_charges(i), &
                                              json_data%fragment_multiplicities(i))
            ! Zero when the method did not report a pair, which the table
            ! writes as a blank rather than as a gap of zero.
            json_data%fragment_homo(i) = 0.0_dp
            json_data%fragment_lumo(i) = 0.0_dp
            json_data%fragment_has_orbitals(i) = results(i)%has_orbitals
            if (results(i)%has_orbitals) then
               json_data%fragment_homo(i) = results(i)%homo
               json_data%fragment_lumo(i) = results(i)%lumo
            end if
         end do

         ! The failures in a form a script can act on. `report_unconverged`
         ! names the first ten in the log, which is right for a reader and
         ! useless to a follow-up job; this is the list one is built from.
         call collect_unconverged(json_data%fragment_scf_status, &
                                  polymers(1:fragment_count, :), &
                                  fragment_count, json_data%unconverged_ids, &
                                  json_data%unconverged_monomers)
         ! Unallocated means the method never reported, and there is nothing
         ! to score. The dummies are not allocatable, so passing them through
         ! anyway is undefined rather than merely empty.
         if (allocated(json_data%unconverged_ids)) then
            call score_unconverged(json_data%unconverged_ids, &
                                   json_data%unconverged_monomers, delta_energies, &
                                   json_data%unconverged_deltas, &
                                   json_data%culprit_monomers, json_data%culprit_counts)
         end if

         ! Copy dipole if available
         if (mbe_result%has_dipole) then
            allocate (json_data%dipole(3))
            json_data%dipole = mbe_result%dipole
            json_data%has_dipole = .true.
         end if

         ! Copy gradient if available
         if (mbe_result%has_gradient) then
            allocate (json_data%gradient, source=mbe_result%gradient)
            json_data%has_gradient = .true.
            if (allocated(mbe_result%sigma)) json_data%sigma = mbe_result%sigma
         end if

         if (allocated(mbe_result%nmr_shielding)) then
            json_data%nmr_shielding = mbe_result%nmr_shielding
            json_data%atomic_numbers = sys_geom%element_numbers
         end if
         call copy_pair_properties(mbe_result, max_level, json_data)
      end if

      ! Cleanup
      deallocate (sum_by_level, delta_energies, energies)
      if (allocated(delta_dipoles)) deallocate (delta_dipoles)
      if (allocated(coeffs)) deallocate (coeffs)

   end subroutine compute_mbe

   subroutine decide_pair_properties(results, fragment_count, allowed, bond_orders, bond_index)
      !! Whether the terms' bond orders and quasi-atomic bond indices can be assembled
      !!
      !! Each is assembled when every term carries one, and the bond orders
      !! only when every term's are of one scheme: a Mayer order and an xTB
      !! one are different numbers, and their sum would be neither. Some terms
      !! with one and some without is a failed analysis, said once.
      use mqc_result_types, only: calculation_result_t
      type(calculation_result_t), intent(in) :: results(:)
      integer(int64), intent(in) :: fragment_count
      logical, intent(in) :: allowed  !! The expansion has a system to report them for
      logical, intent(out) :: bond_orders, bond_index

      integer(int64) :: i, with_orders, with_index
      logical :: one_scheme

      bond_orders = .false.
      bond_index = .false.
      if (.not. allowed .or. fragment_count < 1) return

      with_orders = 0
      with_index = 0
      one_scheme = .true.
      do i = 1_int64, fragment_count
         if (results(i)%has_bond_orders .and. allocated(results(i)%bond_orders)) then
            with_orders = with_orders + 1
            if (results(i)%bond_order_scheme /= results(1)%bond_order_scheme) one_scheme = .false.
         end if
         if (results(i)%has_quao_rows .and. allocated(results(i)%quao_rows%atom_bond_index)) then
            with_index = with_index + 1
         end if
      end do

      bond_orders = with_orders == fragment_count .and. one_scheme
      if (with_orders == fragment_count .and. .not. one_scheme) then
         call logger%warning("bond orders are not assembled: the terms computed them "// &
                             "under different schemes")
      else if (with_orders > 0 .and. with_orders < fragment_count) then
         call logger%warning("bond orders are not assembled: "// &
                             to_char(fragment_count - with_orders)//" of "// &
                             to_char(fragment_count)//" terms have none")
      end if

      bond_index = with_index == fragment_count
      if (with_index > 0 .and. with_index < fragment_count) then
         call logger%warning("the quasi-atomic bond index is not assembled: "// &
                             to_char(fragment_count - with_index)//" of "// &
                             to_char(fragment_count)//" terms have no bonding analysis")
      end if
   end subroutine decide_pair_properties

   subroutine copy_pair_properties(mbe_result, max_level, json_data)
      !! Hand the assembled atom-pair matrices to the JSON writer
      use mqc_result_types, only: mbe_result_t
      type(mbe_result_t), intent(in) :: mbe_result
      integer, intent(in) :: max_level
      type(json_output_data_t), intent(inout) :: json_data

      if (allocated(mbe_result%bond_orders)) then
         json_data%bond_orders = mbe_result%bond_orders
         json_data%bond_order_valences = sum(mbe_result%bond_orders, dim=2)
         json_data%bond_order_scheme = mbe_result%bond_order_scheme
         json_data%analysis_density = mbe_result%bond_order_density
         json_data%bond_orders_mbe_level = max_level
         json_data%has_bond_orders = .true.
      end if
      if (allocated(mbe_result%quao_bond_index)) then
         json_data%quao_bond_index = mbe_result%quao_bond_index
         json_data%quao_mbe_level = max_level
      end if
   end subroutine copy_pair_properties

   pure function bond_order_title(scheme) result(title)
      !! A scheme's name as the assembled report heads it
      character(len=*), intent(in) :: scheme
      character(len=:), allocatable :: title

      select case (trim(scheme))
      case ("mayer")
         title = "Mayer"
      case ("wiberg_lowdin")
         title = "Wiberg (Lowdin basis)"
      case ("xtb")
         title = "xTB Wiberg-Mayer"
      case default
         title = trim(scheme)
      end select
   end function bond_order_title

   subroutine print_assembled_pair_matrix(matrix, sys_geom, title)
      !! The pairs of an assembled atom-pair matrix above `PAIR_REPORT_THRESHOLD`, and each atom's valence
      !!
      !! Atoms are numbered from 1, as the unfragmented bond-order report
      !! numbers them, so the two tables can be read side by side.
      use mqc_elements, only: element_number_to_symbol
      real(dp), intent(in) :: matrix(:, :)  !! (total_atoms, total_atoms)
      type(system_geometry_t), intent(in) :: sys_geom
      character(len=*), intent(in) :: title

      real(dp), parameter :: PAIR_REPORT_THRESHOLD = 0.10_dp
         !! The unfragmented report's cut, so the two list the same pairs
      character(len=120) :: line
      integer :: a, b, n, shown

      n = size(matrix, 1)
      shown = 0
      call logger%info("")
      call logger%info("  ==== "//title//" ====")
      call logger%info("")
      write (line, "(a,f6.2,a)") "    pairs above ", PAIR_REPORT_THRESHOLD, ":"
      call logger%info(trim(line))
      do a = 1, n
         do b = a + 1, n
            if (abs(matrix(a, b)) < PAIR_REPORT_THRESHOLD) cycle
            write (line, "(6x,a9,'--',a9,f13.4)") atom_tag(a), atom_tag(b), matrix(a, b)
            call logger%info(trim(line))
            shown = shown + 1
         end do
      end do
      if (shown == 0) call logger%info("      none")
      call logger%info("")
      call logger%info("     atom         valence")
      do a = 1, n
         write (line, "(6x,a9,f13.4)") atom_tag(a), sum(matrix(a, :))
         call logger%info(trim(line))
      end do

   contains

      function atom_tag(atom) result(tag)
         !! "O 1": the element and the 1-based atom number
         integer, intent(in) :: atom
         character(len=9) :: tag

         tag = trim(element_number_to_symbol(sys_geom%element_numbers(atom)))//" "//to_char(atom)
      end function atom_tag
   end subroutine print_assembled_pair_matrix

   subroutine compute_gmbe(monomers, n_monomers, monomer_results, &
                           n_intersections, intersection_results, &
                           intersection_sets, intersection_levels, &
                           total_energy, &
                           sys_geom, total_gradient, total_hessian, bonds, world_comm)
      !! Compute generalized many-body expansion (GMBE) energy with optional gradient and/or hessian
      !!
      !! Inclusion-exclusion over overlapping fragments. The optional arguments
      !! decide what is computed: `sys_geom` with `total_gradient` gives the
      !! gradient, and `total_hessian` alongside them gives the Hessian.
      use mqc_result_types, only: calculation_result_t
      use mqc_physical_fragment, only: build_fragment_from_indices, build_fragment_from_atom_list, &
                                       redistribute_cap_gradients, redistribute_cap_hessian
      use mqc_gmbe_utils, only: find_fragment_intersection
      use mqc_config_types, only: bond_t
      use mqc_error, only: error_t

      ! Required arguments
      integer, intent(in) :: monomers(:)
      integer, intent(in) :: n_monomers
      type(calculation_result_t), intent(in) :: monomer_results(:)
      integer, intent(in) :: n_intersections
      type(calculation_result_t), intent(in), optional :: intersection_results(:)
      integer, intent(in), optional :: intersection_sets(:, :)
      integer, intent(in), optional :: intersection_levels(:)
      real(dp), intent(out) :: total_energy

      ! Optional arguments for gradient computation
      type(system_geometry_t), intent(in), optional :: sys_geom
      real(dp), intent(out), optional :: total_gradient(:, :)

      ! Optional arguments for hessian computation
      real(dp), intent(out), optional :: total_hessian(:, :)

      ! Optional bond information for hydrogen cap handling
      type(bond_t), intent(in), optional :: bonds(:)

      ! Optional MPI communicator for abort
      type(comm_t), intent(in), optional :: world_comm

      ! Local variables
      integer :: i, k, max_level, current_log_level, hess_dim
      real(dp) :: monomer_energy, sign_factor
      real(dp), allocatable :: level_energies(:)
      integer, allocatable :: level_counts(:)
      type(physical_fragment_t) :: fragment
      type(error_t) :: error
      integer, allocatable :: monomer_idx(:)
      logical :: compute_grad, compute_hess, has_intersections

      ! Determine what to compute based on optional arguments
      compute_grad = present(sys_geom) .and. present(total_gradient)
      compute_hess = compute_grad .and. present(total_hessian)
      has_intersections = n_intersections > 0 .and. present(intersection_results) .and. &
                          present(intersection_sets) .and. present(intersection_levels)

      ! Initialize outputs
      if (compute_grad) then
         total_gradient = 0.0_dp
      end if
      if (compute_hess) then
         total_hessian = 0.0_dp
         hess_dim = 3*sys_geom%total_atoms
      end if

      ! Sum monomer energies (and gradients/hessians if requested)
      monomer_energy = 0.0_dp
      do i = 1, n_monomers
         monomer_energy = monomer_energy + monomer_results(i)%energy%total()

         ! Accumulate monomer derivatives if requested
         if (compute_grad .and. monomer_results(i)%has_gradient) then
            allocate (monomer_idx(1))
            monomer_idx(1) = monomers(i)
            call build_fragment_from_indices(sys_geom, monomer_idx, fragment, error, bonds)
            if (error%has_error()) then
               call logger%error(error%get_full_trace())
               if (present(world_comm)) then
                  call abort_run(world_comm, 1)
               else
                  error stop "Failed to build monomer fragment in GMBE"
               end if
            end if
            call redistribute_cap_gradients(fragment, monomer_results(i)%gradient, total_gradient)
            if (compute_hess .and. monomer_results(i)%has_hessian) then
               call redistribute_cap_hessian(fragment, monomer_results(i)%hessian, total_hessian)
            end if
            call fragment%destroy()
            deallocate (monomer_idx)
         end if
      end do

      ! Start with monomer contribution
      total_energy = monomer_energy

      ! Handle intersections with inclusion-exclusion
      if (has_intersections) then
         max_level = maxval(intersection_levels)

         allocate (level_energies(max_level))
         allocate (level_counts(max_level))
         level_energies = 0.0_dp
         level_counts = 0

         ! Process intersection energies and derivatives
         do i = 1, n_intersections
            k = intersection_levels(i)
            sign_factor = real((-1)**(k + 1), dp)
            level_energies(k) = level_energies(k) + intersection_results(i)%energy%total()
            level_counts(k) = level_counts(k) + 1

            ! Handle intersection derivatives if requested
            if (compute_grad .and. (intersection_results(i)%has_gradient .or. &
                                    (compute_hess .and. intersection_results(i)%has_hessian))) then
               call process_intersection_derivatives(i, k, sign_factor, intersection_results, &
                                                     intersection_sets, sys_geom, total_gradient, total_hessian, bonds, &
                                                     compute_grad, compute_hess, hess_dim, world_comm)
            end if
         end do

         ! Apply inclusion-exclusion to energy
         do k = 2, max_level
            if (level_counts(k) > 0) then
               sign_factor = real((-1)**(k + 1), dp)
               total_energy = total_energy + sign_factor*level_energies(k)
            end if
         end do

         ! Print energy breakdown
         call print_gmbe_energy_breakdown(monomer_energy, n_monomers, level_energies, level_counts, &
                                          max_level, total_energy, .true.)

         ! Print debug info for intersections
         call print_gmbe_intersection_debug(n_intersections, n_monomers, intersection_sets, &
                                            intersection_levels, intersection_results)

         deallocate (level_energies, level_counts)
      else
         ! No intersections - just print monomer sum
         call print_gmbe_energy_breakdown(monomer_energy, n_monomers, level_energies, level_counts, &
                                          0, total_energy, .false.)
      end if

      ! Print gradient/hessian info
      if (compute_grad) then
         call logger%configuration(level=current_log_level)
         call print_gmbe_gradient_info(total_gradient, sys_geom, current_log_level)
      end if

      if (compute_hess) then
         call logger%info("GMBE Hessian computation completed")
         call logger%info("  Total Hessian Frobenius norm: "//to_char(sqrt(sum(total_hessian**2))))

         ! Compute and print full vibrational analysis
         block
            real(dp), allocatable :: frequencies(:), reduced_masses(:), force_constants(:)
            real(dp), allocatable :: cart_disp(:, :), fc_mdyne(:)

            call logger%info("  Computing vibrational analysis (projecting trans/rot modes)...")
            call compute_vibrational_analysis(total_hessian, sys_geom%element_numbers, frequencies, &
                                              reduced_masses, force_constants, cart_disp, &
                                              coordinates=sys_geom%coordinates, &
                                              project_trans_rot=.true., &
                                              force_constants_mdyne=fc_mdyne)

            if (allocated(frequencies)) then
               call print_vibrational_analysis(frequencies, reduced_masses, force_constants, &
                                               cart_disp, sys_geom%element_numbers, &
                                               force_constants_mdyne=fc_mdyne, &
                                               coordinates=sys_geom%coordinates, &
                                               electronic_energy=total_energy, &
                                               spin_multiplicity=sys_geom%multiplicity)
               deallocate (frequencies, reduced_masses, force_constants, cart_disp, fc_mdyne)
            end if
         end block
      end if

   end subroutine compute_gmbe

   subroutine process_intersection_derivatives(inter_idx, k, sign_factor, intersection_results, &
                                               intersection_sets, sys_geom, total_gradient, &
                                               total_hessian, bonds, compute_grad, compute_hess, hess_dim, world_comm)
      !! Process derivatives for a single intersection fragment
      use mqc_result_types, only: calculation_result_t
      use mqc_physical_fragment, only: build_fragment_from_atom_list, &
                                       redistribute_cap_gradients, redistribute_cap_hessian
      use mqc_gmbe_utils, only: find_fragment_intersection
      use mqc_config_types, only: bond_t
      use mqc_error, only: error_t

      integer, intent(in) :: inter_idx, k
      real(dp), intent(in) :: sign_factor
      type(calculation_result_t), intent(in) :: intersection_results(:)
      integer, intent(in) :: intersection_sets(:, :)
      type(system_geometry_t), intent(in) :: sys_geom
      real(dp), intent(inout) :: total_gradient(:, :)
      real(dp), intent(inout), optional :: total_hessian(:, :)
      type(bond_t), intent(in), optional :: bonds(:)
      logical, intent(in) :: compute_grad, compute_hess
      integer, intent(in) :: hess_dim
      type(comm_t), intent(in), optional :: world_comm

      integer :: j, current_n, next_n, n_intersect
      integer, allocatable :: current_atoms(:), next_atoms(:), intersect_atoms(:)
      real(dp), allocatable :: term_gradient(:, :), term_hessian(:, :)
      logical :: has_intersection
      type(physical_fragment_t) :: inter_fragment
      type(error_t) :: inter_error

      ! Build the intersection atom list
      call get_monomer_atom_list(sys_geom, intersection_sets(1, inter_idx), current_atoms, current_n)

      if (current_n > 0) then
         do j = 2, k
            call get_monomer_atom_list(sys_geom, intersection_sets(j, inter_idx), next_atoms, next_n)
            has_intersection = find_fragment_intersection(current_atoms, current_n, &
                                                          next_atoms, next_n, &
                                                          intersect_atoms, n_intersect)
            deallocate (current_atoms, next_atoms)

            if (.not. has_intersection) then
               current_n = 0
               exit
            end if

            current_n = n_intersect
            allocate (current_atoms(current_n))
            current_atoms = intersect_atoms
            deallocate (intersect_atoms)
         end do
      end if

      if (current_n > 0) then
         call build_fragment_from_atom_list(sys_geom, current_atoms, current_n, &
                                            inter_fragment, inter_error, bonds)
         if (inter_error%has_error()) then
            call logger%error(inter_error%get_full_trace())
            if (present(world_comm)) then
               call abort_run(world_comm, 1)
            else
               error stop "Failed to build intersection fragment in GMBE"
            end if
         end if

         if (compute_grad .and. intersection_results(inter_idx)%has_gradient) then
            allocate (term_gradient(3, sys_geom%total_atoms))
            term_gradient = 0.0_dp
            call redistribute_cap_gradients(inter_fragment, intersection_results(inter_idx)%gradient, &
                                            term_gradient)
            total_gradient = total_gradient + sign_factor*term_gradient
            deallocate (term_gradient)
         end if

         if (compute_hess .and. intersection_results(inter_idx)%has_hessian) then
            allocate (term_hessian(hess_dim, hess_dim))
            term_hessian = 0.0_dp
            call redistribute_cap_hessian(inter_fragment, intersection_results(inter_idx)%hessian, &
                                          term_hessian)
            total_hessian = total_hessian + sign_factor*term_hessian
            deallocate (term_hessian)
         end if

         call inter_fragment%destroy()
      else
         call logger%warning("GMBE intersection has no atoms; skipping derivatives")
      end if

      if (allocated(current_atoms)) deallocate (current_atoms)
   end subroutine process_intersection_derivatives

end module mqc_mbe
