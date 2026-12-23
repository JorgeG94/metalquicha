module test_mqc_periodic_cell
   !! The cell, the nearest images, and what an expansion makes of them
   !!
   !! The terms' energies here are sums of exponentials between atoms, so a
   !! whole expansion with its gradient and strain derivative can be checked
   !! against differences of itself without any quantum chemistry.
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use pic_types, only: dp, int64
   use mqc_calc_types, only: CALC_TYPE_GRADIENT, CALC_TYPE_HESSIAN, CALC_TYPE_OPTIMIZE
   use mqc_config_adapter, only: driver_config_t, check_periodic_support
   use mqc_config_types, only: bond_t
   use mqc_error, only: error_t
   use mqc_frag_utils, only: generate_mbe_term_list
   use mqc_mbe, only: compute_mbe
   use mqc_method_types, only: METHOD_TYPE_HF, METHOD_TYPE_GFN2, METHOD_TYPE_EFP2
   use mqc_periodic_cell, only: periodic_cell_t
   use mqc_periodic_images, only: freeze_images, check_periodic_terms, check_whole_monomers, &
                                  check_single_copies
   use mqc_physical_fragment, only: system_geometry_t, physical_fragment_t, &
                                    build_fragment_from_indices, calculate_monomer_distance, &
                                    to_bohr, to_angstrom
   use mqc_result_types, only: calculation_result_t, mbe_result_t
   implicit none
   private
   public :: collect_mqc_periodic_cell_tests

   integer, parameter :: N_MOLECULES = 5
   real(dp), parameter :: CUTOFF = 5.5_dp   !! Bohr

contains

   subroutine collect_mqc_periodic_cell_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      testsuite = [ &
                  new_unittest("cell_from_edges_and_angles", test_cell_numbers), &
                  new_unittest("cell_refuses_nonsense", test_cell_refusals), &
                  new_unittest("nearest_image_against_a_search", test_nearest_image), &
                  new_unittest("fragments_come_together", test_fragment), &
                  new_unittest("expansion_gradient_and_virial", test_derivatives), &
                  new_unittest("expansion_ignores_the_boundary", test_translation), &
                  new_unittest("large_cell_is_no_cell", test_large_cell), &
                  new_unittest("frozen_images_stay", test_frozen), &
                  new_unittest("terms_that_do_not_fit", test_terms), &
                  new_unittest("calculations_that_would_ignore_it", test_support) &
                  ]
   end subroutine collect_mqc_periodic_cell_tests

   subroutine test_cell_numbers(error)
      type(error_type), allocatable, intent(out) :: error
      type(periodic_cell_t) :: cell, other
      type(error_t) :: refusal
      real(dp), parameter :: SIZES(6) = [10.0_dp, 12.0_dp, 15.0_dp, 80.0_dp, 95.0_dp, 110.0_dp]
      real(dp) :: identity(3, 3), c(3)
      integer :: i

      call cell%set_from_numbers(SIZES, 2.0_dp, refusal)
      call check(error,.not. refusal%has_error(), "a triclinic cell should be accepted")
      if (allocated(error)) return
      do i = 1, 3
         call check(error, norm2(cell%vectors(:, i)), 2.0_dp*SIZES(i), thr=1.0e-12_dp)
         if (allocated(error)) return
      end do
      c = cos(SIZES(4:6)*acos(-1.0_dp)/180.0_dp)
      call check(error, dot_product(cell%vectors(:, 2), cell%vectors(:, 3)), &
                 4.0_dp*SIZES(2)*SIZES(3)*c(1), thr=1.0e-10_dp, message="alpha")
      if (allocated(error)) return
      call check(error, dot_product(cell%vectors(:, 1), cell%vectors(:, 3)), &
                 4.0_dp*SIZES(1)*SIZES(3)*c(2), thr=1.0e-10_dp, message="beta")
      if (allocated(error)) return
      call check(error, dot_product(cell%vectors(:, 1), cell%vectors(:, 2)), &
                 4.0_dp*SIZES(1)*SIZES(2)*c(3), thr=1.0e-10_dp, message="gamma")
      if (allocated(error)) return
      call check(error, cell%volume(), 8.0_dp*product(SIZES(1:3))* &
                 sqrt(1.0_dp - sum(c**2) + 2.0_dp*product(c)), thr=1.0e-9_dp, message="volume")
      if (allocated(error)) return

      identity = matmul(cell%inverse, cell%vectors)
      do i = 1, 3
         identity(i, i) = identity(i, i) - 1.0_dp
      end do
      call check(error, maxval(abs(identity)) < 1.0e-13_dp, "the inverse should be one")
      if (allocated(error)) return

      call other%set_from_numbers(reshape(cell%vectors, [9]), 1.0_dp, refusal)
      call check(error, maxval(abs(other%inverse - cell%inverse)) < 1.0e-15_dp, &
                 "nine numbers are the vectors")
      if (allocated(error)) return

      call other%scale(1.5_dp)
      call check(error, other%volume()/cell%volume(), 1.5_dp**3, thr=1.0e-12_dp)
      if (allocated(error)) return
      call other%set_from_numbers([4.0_dp, 9.0_dp, 5.0_dp], 1.0_dp, refusal)
      call check(error, other%smallest_width(), 4.0_dp, thr=1.0e-13_dp)
   end subroutine test_cell_numbers

   subroutine test_cell_refusals(error)
      type(error_type), allocatable, intent(out) :: error
      type(error_t) :: refusal

      call try([10.0_dp, 10.0_dp])
      call check(error, refusal%has_error(), "two numbers")
      if (allocated(error)) return
      call try([10.0_dp, -10.0_dp, 10.0_dp])
      call check(error, refusal%has_error(), "a negative edge")
      if (allocated(error)) return
      call try([10.0_dp, 10.0_dp, 10.0_dp, 30.0_dp, 30.0_dp, 90.0_dp])
      call check(error, refusal%has_error(), "angles that do not close")
      if (allocated(error)) return
      call try([1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 1.0_dp, 1.0_dp, 0.0_dp])
      call check(error, refusal%has_error(), "three vectors in a plane")

   contains

      subroutine try(values)
         real(dp), intent(in) :: values(:)
         type(periodic_cell_t) :: cell

         call refusal%clear()
         call cell%set_from_numbers(values, 1.0_dp, refusal)
      end subroutine try

   end subroutine test_cell_refusals

   subroutine test_nearest_image(error)
      !! Wherever the nearest copy is within half the width, against 343 copies
      type(error_type), allocatable, intent(out) :: error
      type(periodic_cell_t) :: cell
      type(error_t) :: refusal
      real(dp) :: separation(3), best
      integer :: trial, i, j, k, seen

      call cell%set_from_numbers([10.0_dp, 12.0_dp, 15.0_dp, 80.0_dp, 95.0_dp, 110.0_dp], &
                                 1.0_dp, refusal)
      seen = 0
      do trial = 1, 300
         separation = 14.0_dp*[sin(1.7_dp*trial), sin(2.3_dp*trial), sin(3.1_dp*trial)]
         best = huge(1.0_dp)
         do i = -3, 3
            do j = -3, 3
               do k = -3, 3
                  best = min(best, norm2(separation + cell%shift([i, j, k])))
               end do
            end do
         end do
         if (best > 0.5_dp*cell%smallest_width()) cycle
         seen = seen + 1
         call check(error, norm2(separation + cell%shift(cell%nearest_image(separation))), best, &
                    thr=1.0e-12_dp)
         if (allocated(error)) return
      end do
      call check(error, seen > 50, "the sample should have had some to look at")
   end subroutine test_nearest_image

   ! --- an expansion ---------------------------------------------------------

   subroutine molecules(sys_geom, scale)
      !! Five diatomics in a skewed cell, some of them put in a neighbouring one
      type(system_geometry_t), intent(out) :: sys_geom
      real(dp), intent(in), optional :: scale   !! Of the cell alone

      type(error_t) :: refusal
      real(dp), parameter :: PLACE(3, N_MOLECULES) = reshape([ &
                                                             0.5_dp, 0.6_dp, 0.4_dp, &
                                                             11.0_dp, 0.2_dp, 1.0_dp, &
                                                             1.0_dp, 11.2_dp, 11.5_dp, &
                                                             4.6_dp, 1.0_dp, 0.0_dp, &
                                                             6.0_dp, 6.5_dp, 6.0_dp], [3, N_MOLECULES])
      real(dp) :: stretch
      integer :: i

      stretch = 1.0_dp
      if (present(scale)) stretch = scale
      sys_geom%n_monomers = N_MOLECULES
      sys_geom%atoms_per_monomer = 2
      sys_geom%total_atoms = 2*N_MOLECULES
      allocate (sys_geom%element_numbers(2*N_MOLECULES), source=1)
      allocate (sys_geom%coordinates(3, 2*N_MOLECULES))
      do i = 1, N_MOLECULES
         sys_geom%coordinates(:, 2*i - 1) = PLACE(:, i)
         sys_geom%coordinates(:, 2*i) = PLACE(:, i) + &
                                        1.4_dp*[cos(real(i, dp)), sin(real(i, dp)), 0.2_dp]
      end do
      call sys_geom%cell%set_from_numbers(stretch*[12.0_dp, 12.5_dp, 13.0_dp], 1.0_dp, refusal)
      call sys_geom%cell%set(sys_geom%cell%vectors + stretch*reshape( &
                             [0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, -0.7_dp, 0.8_dp, 0.0_dp], &
                             [3, 3]), refusal)
   end subroutine molecules

   subroutine term_list(sys_geom, polymers, n_terms)
      type(system_geometry_t), intent(in) :: sys_geom
      integer, allocatable, intent(out) :: polymers(:, :)
      integer(int64), intent(out) :: n_terms
      type(driver_config_t) :: config

      config%nlevel = 3
      config%fragment_cutoffs = [0.0_dp, to_angstrom(CUTOFF), to_angstrom(CUTOFF)]
      call generate_mbe_term_list(sys_geom, config, 3, polymers, n_terms)
   end subroutine term_list

   subroutine expand(sys_geom, polymers, n_terms, total)
      !! Two- and three-body energies, through the program's own assembly
      type(system_geometry_t), intent(in) :: sys_geom
      integer, intent(in) :: polymers(:, :)
      integer(int64), intent(in) :: n_terms
      type(mbe_result_t), intent(out) :: total

      type(calculation_result_t), allocatable :: results(:)
      type(physical_fragment_t) :: fragment
      type(error_t) :: refusal
      integer(int64) :: t
      integer :: i, j
      real(dp) :: r(3), length, pair, sum_pairs

      allocate (results(n_terms))
      do t = 1_int64, n_terms
         call build_fragment_from_indices(sys_geom, pack(polymers(t, :), polymers(t, :) /= 0), &
                                          fragment, refusal)
         allocate (results(t)%gradient(3, fragment%n_atoms), source=0.0_dp)
         sum_pairs = 0.0_dp
         do i = 1, fragment%n_atoms
            do j = i + 1, fragment%n_atoms
               r = fragment%coordinates(:, j) - fragment%coordinates(:, i)
               length = norm2(r)
               pair = exp(-0.5_dp*length)
               sum_pairs = sum_pairs + pair
               results(t)%gradient(:, j) = results(t)%gradient(:, j) - 0.5_dp*pair*r/length
               results(t)%gradient(:, i) = results(t)%gradient(:, i) + 0.5_dp*pair*r/length
            end do
         end do
         ! Not a sum over pairs, so that every order of the expansion counts.
         results(t)%energy%scf = sum_pairs + 0.05_dp*sum_pairs**3
         results(t)%gradient = results(t)%gradient*(1.0_dp + 0.15_dp*sum_pairs**2)
         results(t)%has_energy = .true.
         results(t)%has_gradient = .true.
         call fragment%destroy()
      end do
      allocate (total%gradient(3, sys_geom%total_atoms))
      call compute_mbe(polymers, n_terms, 3, results, total, sys_geom=sys_geom)
   end subroutine expand

   subroutine test_fragment(error)
      !! A pair is built touching, whichever cells its molecules are in
      type(error_type), allocatable, intent(out) :: error
      type(system_geometry_t) :: sys_geom
      type(physical_fragment_t) :: fragment, turned
      type(error_t) :: refusal
      real(dp) :: closest
      integer :: i, j

      call molecules(sys_geom)
      call build_fragment_from_indices(sys_geom, [1, 3], fragment, refusal)
      closest = huge(1.0_dp)
      do i = 1, 2
         do j = 3, 4
            closest = min(closest, norm2(fragment%coordinates(:, i) - fragment%coordinates(:, j)))
         end do
      end do
      call check(error, closest < CUTOFF, "the two should be neighbours")
      if (allocated(error)) return
      call check(error, to_bohr(calculate_monomer_distance(sys_geom, [1, 3])), closest, &
                 thr=1.0e-12_dp, message="and screening should measure the same distance")
      if (allocated(error)) return
      call check(error, norm2(fragment%coordinates(:, 1) - sys_geom%coordinates(:, 1)) <= 0.0_dp, &
                 "the first stays where it was")
      if (allocated(error)) return
      call check(error, norm2(fragment%coordinates(:, 4) - fragment%coordinates(:, 3) - &
                              sys_geom%coordinates(:, 6) + sys_geom%coordinates(:, 5)) < 1.0e-13_dp, &
                 "a molecule moves whole")
      if (allocated(error)) return
      call build_fragment_from_indices(sys_geom, [3, 1], turned, refusal)
      call check(error, norm2(turned%coordinates(:, 1) - fragment%coordinates(:, 3)) <= 0.0_dp, &
                 "the order of the monomers must not matter")
   end subroutine test_fragment

   subroutine test_derivatives(error)
      !! Every gradient component, and every component of the strain derivative
      type(error_type), allocatable, intent(out) :: error
      type(system_geometry_t) :: sys_geom, moved
      type(mbe_result_t) :: total, displaced
      integer, allocatable :: polymers(:, :)
      integer(int64) :: n_terms, i_term
      type(error_t) :: refusal
      ! Fourth order: the second-order difference is itself only good to 1e-8
      ! of a strain derivative this large.
      real(dp), parameter :: H = 1.0e-3_dp
      real(dp), parameter :: STEPS(4) = [-2.0_dp, -1.0_dp, 1.0_dp, 2.0_dp]
      real(dp), parameter :: WEIGHTS(4) = [1.0_dp, -8.0_dp, 8.0_dp, -1.0_dp]/12.0_dp
      real(dp) :: strain(3, 3), energy(4)
      integer :: i, c, d, k, trimers

      call molecules(sys_geom)
      call term_list(sys_geom, polymers, n_terms)
      call check_periodic_terms(polymers, n_terms, sys_geom, to_angstrom(CUTOFF), refusal)
      call check(error,.not. refusal%has_error(), "the terms should fit the cell")
      if (allocated(error)) return
      trimers = 0
      do i_term = 1_int64, n_terms
         if (all(polymers(i_term, :) /= 0)) trimers = trimers + 1
      end do
      call check(error, trimers > 0, "there should be a trimer among the terms")
      if (allocated(error)) return

      call freeze_images(sys_geom)
      call expand(sys_geom, polymers, n_terms, total)
      call check(error, allocated(total%sigma), "a periodic gradient should bring a virial")
      if (allocated(error)) return

      do i = 1, sys_geom%total_atoms
         do c = 1, 3
            do k = 1, 4
               moved = sys_geom
               moved%coordinates(c, i) = moved%coordinates(c, i) + STEPS(k)*H
               call expand(moved, polymers, n_terms, displaced)
               energy(k) = displaced%total_energy
            end do
            call check(error, total%gradient(c, i), dot_product(WEIGHTS, energy)/H, thr=1.0e-9_dp)
            if (allocated(error)) return
         end do
      end do
      do c = 1, 3
         do d = 1, 3
            do k = 1, 4
               strain = 0.0_dp
               strain(c, d) = STEPS(k)*H
               call deform(sys_geom, strain, moved)
               call expand(moved, polymers, n_terms, displaced)
               energy(k) = displaced%total_energy
            end do
            call check(error, total%sigma(c, d), dot_product(WEIGHTS, energy)/H, thr=1.0e-9_dp)
            if (allocated(error)) return
         end do
      end do
   end subroutine test_derivatives

   subroutine deform(sys_geom, strain, moved)
      !! Cell and atoms through `1 + strain`
      type(system_geometry_t), intent(in) :: sys_geom
      real(dp), intent(in) :: strain(3, 3)
      type(system_geometry_t), intent(out) :: moved
      type(error_t) :: refusal

      moved = sys_geom
      moved%coordinates = moved%coordinates + matmul(strain, moved%coordinates)
      call moved%cell%set(sys_geom%cell%vectors + matmul(strain, sys_geom%cell%vectors), refusal)
   end subroutine deform

   subroutine test_translation(error)
      !! Molecules carried off by whole cells, and the origin moved
      type(error_type), allocatable, intent(out) :: error
      type(system_geometry_t) :: sys_geom, moved
      type(mbe_result_t) :: here, there
      integer, allocatable :: polymers(:, :)
      integer(int64) :: n_terms, n_moved
      integer :: i

      call molecules(sys_geom)
      call term_list(sys_geom, polymers, n_terms)
      call expand(sys_geom, polymers, n_terms, here)

      moved = sys_geom
      do i = 1, N_MOLECULES
         moved%coordinates(:, 2*i - 1:2*i) = moved%coordinates(:, 2*i - 1:2*i) + 3.3_dp + &
                                             spread(moved%cell%shift([i - 3, 2, -i]), 2, 2)
      end do
      call term_list(moved, polymers, n_moved)
      call check(error, n_moved == n_terms, "the same terms")
      if (allocated(error)) return
      call expand(moved, polymers, n_moved, there)
      call check(error, there%total_energy, here%total_energy, thr=1.0e-13_dp)
      if (allocated(error)) return
      call check(error, maxval(abs(there%gradient - here%gradient)) < 1.0e-13_dp, "gradient")
      if (allocated(error)) return
      call check(error, maxval(abs(there%sigma - here%sigma)) < 1.0e-12_dp, "strain derivative")
   end subroutine test_translation

   subroutine test_large_cell(error)
      type(error_type), allocatable, intent(out) :: error
      type(system_geometry_t) :: sys_geom, cluster
      type(mbe_result_t) :: periodic, free
      integer, allocatable :: polymers(:, :)
      integer(int64) :: n_terms

      call molecules(sys_geom, scale=10.0_dp)
      call term_list(sys_geom, polymers, n_terms)
      call expand(sys_geom, polymers, n_terms, periodic)
      cluster = sys_geom
      cluster%cell = periodic_cell_t()
      call term_list(cluster, polymers, n_terms)
      call expand(cluster, polymers, n_terms, free)
      call check(error, periodic%total_energy, free%total_energy, thr=0.0_dp)
      if (allocated(error)) return
      call check(error, maxval(abs(periodic%gradient - free%gradient)) <= 0.0_dp, "gradient")
      if (allocated(error)) return
      call check(error,.not. allocated(free%sigma), "a cluster has no strain derivative to report")
   end subroutine test_large_cell

   subroutine test_frozen(error)
      !! A molecule that walks half way round keeps the partner it had
      type(error_type), allocatable, intent(out) :: error
      type(system_geometry_t) :: sys_geom
      type(physical_fragment_t) :: before, after
      type(error_t) :: refusal
      real(dp) :: walk(3)

      call molecules(sys_geom)
      call freeze_images(sys_geom)
      call build_fragment_from_indices(sys_geom, [1, 2], before, refusal)
      walk = [-7.0_dp, 0.0_dp, 0.0_dp]
      sys_geom%coordinates(:, 3:4) = sys_geom%coordinates(:, 3:4) + spread(walk, 2, 2)
      call build_fragment_from_indices(sys_geom, [1, 2], after, refusal)
      call check(error, norm2(after%coordinates(:, 3) - before%coordinates(:, 3) - walk) &
                 < 1.0e-12_dp, "the pair should have moved smoothly")
      if (allocated(error)) return
      call freeze_images(sys_geom)
      call build_fragment_from_indices(sys_geom, [1, 2], after, refusal)
      call check(error, norm2(after%coordinates(:, 3) - before%coordinates(:, 3) - walk) &
                 > 10.0_dp, "until the images are chosen again")
   end subroutine test_frozen

   subroutine test_terms(error)
      !! Too long a cutoff, a molecule cut in two, a ring round the cell
      type(error_type), allocatable, intent(out) :: error
      type(system_geometry_t) :: sys_geom
      integer, allocatable :: polymers(:, :)
      integer(int64) :: n_terms
      type(error_t) :: refusal
      integer :: i

      call molecules(sys_geom)
      call term_list(sys_geom, polymers, n_terms)
      call check_periodic_terms(polymers, n_terms, sys_geom, to_angstrom(6.5_dp), refusal)
      call check(error, refusal%has_error(), "a cutoff past half the cell must be refused")
      if (allocated(error)) return
      call refusal%clear()

      sys_geom%coordinates(:, 2) = sys_geom%coordinates(:, 2) + sys_geom%cell%vectors(:, 1)
      call check_periodic_terms(polymers, n_terms, sys_geom, to_angstrom(CUTOFF), refusal)
      call check(error, refusal%has_error(), "a molecule cut by the boundary must be refused")
      if (allocated(error)) return
      call refusal%clear()
      ! And with no dimer cutoff to find it, in an expansion of monomers alone
      call check_whole_monomers(sys_geom, refusal)
      call check(error, refusal%has_error(), "nor may level 1 take a molecule cut in two")
      if (allocated(error)) return
      call refusal%clear()

      ! Three atoms evenly round a cell of 12: each 4 from the next.
      call sys_geom%destroy()
      sys_geom%n_monomers = 3
      sys_geom%atoms_per_monomer = 1
      sys_geom%total_atoms = 3
      allocate (sys_geom%element_numbers(3), source=10)
      allocate (sys_geom%coordinates(3, 3), source=0.0_dp)
      do i = 1, 3
         sys_geom%coordinates(1, i) = 4.0_dp*i
      end do
      call sys_geom%cell%set_from_numbers([12.0_dp, 30.0_dp, 30.0_dp], 1.0_dp, refusal)
      call term_list(sys_geom, polymers, n_terms)
      call check_periodic_terms(polymers, n_terms, sys_geom, to_angstrom(CUTOFF), refusal)
      call check(error, refusal%has_error(), "a trimer right round the cell must be refused")
      if (allocated(error)) return
      call refusal%clear()
      call check_periodic_terms(polymers(:, 1:2), n_terms - 1, sys_geom, to_angstrom(CUTOFF), refusal)
      call check(error,.not. refusal%has_error(), "its pairs alone are fine")
      if (allocated(error)) return

      ! Two atoms half a cell of 10 apart touch on both sides.
      sys_geom%coordinates(1, :) = [0.0_dp, 5.2_dp, 0.0_dp]
      sys_geom%coordinates(2, 3) = 15.0_dp
      call sys_geom%cell%set_from_numbers([11.0_dp, 30.0_dp, 30.0_dp], 1.0_dp, refusal)
      sys_geom%element_numbers = 10
      call check_periodic_terms(polymers(:, 1:2), 0_int64, sys_geom, to_angstrom(5.49_dp), refusal)
      call check(error,.not. refusal%has_error(), "one copy within the cutoff is fine")
      if (allocated(error)) return

      ! Exactly half the width, whichever way the two conversions round
      do i = 1, 40
         call sys_geom%cell%set_from_numbers(spread(8.0_dp + 0.1_dp*i, 1, 3), to_bohr(1.0_dp), refusal)
         sys_geom%coordinates = 0.0_dp
         sys_geom%coordinates(1, 2) = 5.0_dp
         sys_geom%coordinates(2, 3) = 5.0_dp
         call check_single_copies(sys_geom, 4.0_dp + 0.05_dp*i, refusal)
         call check(error,.not. refusal%has_error(), "a cutoff of half the width is allowed")
         if (allocated(error)) return
      end do

      ! Two rods along a cell of 12, whose ends reach each other both ways round
      ! with a cutoff well under half of it
      call sys_geom%destroy()
      sys_geom%n_monomers = 2
      sys_geom%atoms_per_monomer = 2
      sys_geom%total_atoms = 4
      allocate (sys_geom%element_numbers(4), source=10)
      allocate (sys_geom%coordinates(3, 4), source=0.0_dp)
      sys_geom%coordinates(1, :) = [0.0_dp, 3.0_dp, 6.0_dp, 9.0_dp]
      call sys_geom%cell%set_from_numbers([12.0_dp, 30.0_dp, 30.0_dp], 1.0_dp, refusal)
      call check_single_copies(sys_geom, to_angstrom(3.5_dp), refusal)
      call check(error, refusal%has_error(), "two copies within the cutoff must be refused")
   end subroutine test_terms

   subroutine test_support(error)
      type(error_type), allocatable, intent(out) :: error
      type(system_geometry_t) :: sys_geom
      type(driver_config_t) :: good, config
      type(error_t) :: refusal
      type(bond_t) :: bonds(1)

      call molecules(sys_geom)
      good%calc_type = CALC_TYPE_GRADIENT
      good%nlevel = 2
      good%fragment_cutoffs = [0.0_dp, 2.0_dp]
      good%method_config%method_type = METHOD_TYPE_HF
      call check_periodic_support(good, sys_geom, error=refusal)
      call check(error,.not. refusal%has_error(), "a plain expansion with a cutoff should run")
      if (allocated(error)) return

      config = good
      config%calc_type = CALC_TYPE_HESSIAN
      call refused("a Hessian")
      if (allocated(error)) return
      config = good
      config%calc_type = CALC_TYPE_OPTIMIZE
      call refused("an optimization")
      if (allocated(error)) return
      config = good
      deallocate (config%fragment_cutoffs)
      call refused("no cutoff")
      if (allocated(error)) return
      config = good
      config%expansion_kind = "fmo"
      call refused("FMO")
      if (allocated(error)) return
      config = good
      config%allow_overlapping_fragments = .true.
      call refused("GMBE")
      if (allocated(error)) return
      config = good
      config%counterpoise = "vmfc"
      call refused("counterpoise")
      if (allocated(error)) return
      config = good
      config%method_config%pcm%enabled = .true.
      call refused("a continuum solvent around each fragment")
      if (allocated(error)) return
      config = good
      config%method_config%method_type = METHOD_TYPE_GFN2
      config%method_config%xtb%solvent = "water"
      call refused("the same through xTB")
      if (allocated(error)) return
      config = good
      config%method_config%method_type = METHOD_TYPE_EFP2
      call refused("EFP2")
      if (allocated(error)) return
      config = good
      config%nlevel = 0
      call refused("Hartree-Fock on the whole system")
      if (allocated(error)) return
      config%method_config%method_type = METHOD_TYPE_GFN2
      call refusal%clear()
      call check_periodic_support(config, sys_geom, error=refusal)
      ! tblite before 0.8.0 gets a cell's electrostatics wrong, so which of the
      ! two is right depends on the version this was built with.
      if (refusal%has_error()) then
         call check(error, index(refusal%get_message(), "need tblite 0.8.0") > 0, &
                    "only an old tblite may refuse xTB on the whole system")
      end if
      if (allocated(error)) return
      config%method_config%xtb%solvent = "water"
      call refused("xTB in a solvent")
      if (allocated(error)) return

      bonds(1)%is_broken = .true.
      call refusal%clear()
      call check_periodic_support(good, sys_geom, bonds, refusal)
      call check(error, refusal%has_error(), "a cut bond must be refused")

   contains

      subroutine refused(what)
         character(len=*), intent(in) :: what

         call refusal%clear()
         call check_periodic_support(config, sys_geom, error=refusal)
         call check(error, refusal%has_error(), what//" must be refused")
      end subroutine refused

   end subroutine test_support

end module test_mqc_periodic_cell

program tester
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite, new_testsuite, testsuite_type
   use test_mqc_periodic_cell, only: collect_mqc_periodic_cell_tests
   implicit none
   integer :: stat, is
   type(testsuite_type), allocatable :: testsuites(:)
   character(len=*), parameter :: fmt = '("#", *(1x, a))'

   stat = 0
   testsuites = [new_testsuite("mqc_periodic_cell", collect_mqc_periodic_cell_tests)]
   do is = 1, size(testsuites)
      write (*, fmt) "Testing:", testsuites(is)%name
      call run_testsuite(testsuites(is)%collect, error_unit, stat)
   end do

   if (stat > 0) then
      write (error_unit, "(i0, 1x, a)") stat, "test(s) failed!"
      error stop
   end if
end program tester
