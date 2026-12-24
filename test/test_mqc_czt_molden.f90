!! The Molden writer, read back and evaluated independently
module test_mqc_czt_molden
   !! Every file is parsed here and its functions evaluated from their
   !! definitions -- Cartesian Gaussians normalised one by one, in Molden's
   !! order -- and compared with what `eval_ao_block` gives for the molecule.
   !! Nothing below calls a helper of the writer.
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use pic_types, only: dp
   use pic_io, only: to_char
   use mqc_error, only: error_t
   use mqc_czt_integrals, only: czt_molecule_t, build_czt_molecule
   use mqc_czt_ao, only: eval_ao_block
   use mqc_czt_rhf, only: rhf_result_t, run_czt_rhf
   use mqc_czt_bonding, only: run_quao_analysis
   use mqc_quao_rows, only: quao_rows_t
   use mqc_czt_molden, only: write_molden, check_molden_basis
   use libcint_fortran, only: LIBCINT_ANG_OF, LIBCINT_NCTR_OF
   implicit none
   private

   public :: collect_mqc_czt_molden_tests

   integer, parameter :: WATER_Z(3) = [8, 1, 1]
   character(len=2), parameter :: WATER_SYM(3) = ["O ", "H ", "H "]
   real(dp), parameter :: WATER(3, 3) = reshape( &
                          [0.0_dp, 0.0_dp, 0.0_dp, &
                           0.0_dp, -1.4308_dp, 1.1078_dp, &
                           0.0_dp, 1.4308_dp, 1.1078_dp], [3, 3])

   real(dp), parameter :: VALUE_TOL = 1.0e-8_dp
   integer, parameter :: MAX_PRIM = 40

   type :: shell_t
      integer :: atom = 0
      integer :: l = 0
      integer :: n_prim = 0
      real(dp) :: exponent(MAX_PRIM) = 0.0_dp
      real(dp) :: coefficient(MAX_PRIM) = 0.0_dp
   end type shell_t

   type :: molden_t
      !! A parsed file
      integer :: n_atoms = 0
      integer :: atomic_number(16) = 0
      real(dp) :: xyz(3, 16) = 0.0_dp
      type(shell_t), allocatable :: shells(:)
      character(len=64), allocatable :: labels(:)
      real(dp), allocatable :: occupations(:)
      real(dp), allocatable :: coefficients(:, :)   !! (n_cart, n_orb)
      logical :: says_spherical = .false.
   end type molden_t

contains

   subroutine collect_mqc_czt_molden_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      testsuite = [ &
                  new_unittest("spherical_d_f_g", test_spherical), &
                  new_unittest("cartesian_d", test_cartesian), &
                  new_unittest("general_contraction", test_general_contraction), &
                  new_unittest("unnormalised_contractions", test_unnormalised), &
                  new_unittest("above_g_is_refused", test_above_g), &
                  new_unittest("quao_file_labels_and_order", test_quao_file), &
                  new_unittest("quao_file_core_is_the_selected_core", test_quao_core) &
                  ]
   end subroutine collect_mqc_czt_molden_tests

   subroutine test_spherical(error)
      type(error_type), allocatable, intent(out) :: error

      call round_trip("cc-pvqz", .true., 4, error)
   end subroutine test_spherical

   subroutine test_cartesian(error)
      type(error_type), allocatable, intent(out) :: error

      call round_trip("6-31g*", .true., 2, error)
   end subroutine test_cartesian

   subroutine test_general_contraction(error)
      !! cc-pVDZ's oxygen s shells share their exponents, so libcint holds them
      !! as one shell of several contractions
      type(error_type), allocatable, intent(out) :: error
      type(czt_molecule_t) :: mol
      type(error_t) :: err

      call build_czt_molecule(WATER_Z, WATER_SYM, WATER, "cc-pvdz", mol, err)
      call check(error,.not. err%has_error(), "the molecule should build")
      if (allocated(error)) return
      call check(error, any(mol%bas(LIBCINT_NCTR_OF, :) > 1), &
                 "the basis should have a general contraction, or this tests nothing")
      if (allocated(error)) return
      call round_trip("cc-pvdz", .true., 2, error)
   end subroutine test_general_contraction

   subroutine test_unnormalised(error)
      !! A molecule whose contracted functions are not normalised still has a
      !! file of normalised functions describing the same orbitals
      type(error_type), allocatable, intent(out) :: error

      call round_trip("cc-pvdz", .false., 2, error)
   end subroutine test_unnormalised

   subroutine round_trip(basis, normalize, l_max, error)
      !! Every basis function of water, written as an orbital of its own and
      !! read back
      character(len=*), intent(in) :: basis
      logical, intent(in) :: normalize
      integer, intent(in) :: l_max
      type(error_type), allocatable, intent(out) :: error

      character(len=*), parameter :: PATH = "test_mqc_czt_molden_round.molden"
      integer, parameter :: N_POINTS = 60
      type(czt_molecule_t) :: mol
      type(molden_t) :: parsed
      type(error_t) :: err
      real(dp), allocatable :: identity(:, :), zeros(:), ao(:, :), from_file(:, :)
      real(dp) :: points(3, N_POINTS), worst
      character(len=16), allocatable :: labels(:)
      integer :: i

      call build_czt_molecule(WATER_Z, WATER_SYM, WATER, basis, mol, err, &
                              normalize_contractions=normalize)
      call check(error,.not. err%has_error(), "the molecule should build")
      if (allocated(error)) return
      call check(error, maxval(mol%bas(LIBCINT_ANG_OF, :)) == l_max, &
                 "the basis does not reach the angular momentum this case is for")
      if (allocated(error)) return

      allocate (identity(mol%nao, mol%nao), zeros(mol%nao), labels(mol%nao))
      identity = 0.0_dp
      zeros = 0.0_dp
      do i = 1, mol%nao
         identity(i, i) = 1.0_dp
         labels(i) = "f"//to_char(i)
      end do
      call write_molden(PATH, mol, identity, labels, zeros, zeros, "round trip", err)
      call check(error,.not. err%has_error(), "the file should be written")
      if (allocated(error)) return
      call parse_molden(PATH, parsed, error)
      call remove_file(PATH)
      if (allocated(error)) return

      call check(error,.not. parsed%says_spherical, "no spherical keyword may be written")
      if (allocated(error)) return
      call check(error, parsed%n_atoms == 3 .and. all(parsed%atomic_number(1:3) == WATER_Z) &
                 .and. maxval(abs(parsed%xyz(:, 1:3) - WATER)) < 1.0e-9_dp, &
                 "the atoms should come back in bohr")
      if (allocated(error)) return
      call check(error, size(parsed%coefficients, 2) == mol%nao, "one orbital per column")
      if (allocated(error)) return
      call check_contractions_normalised(parsed, error)
      if (allocated(error)) return

      ! Points scattered about the molecule, some close to a nucleus.
      do i = 1, N_POINTS
         points(:, i) = WATER(:, 1 + mod(i, 3)) + [sin(1.7_dp*i), sin(2.9_dp*i + 1.0_dp), &
                                                   sin(4.3_dp*i + 2.0_dp)]*(0.05_dp*i)
      end do
      call eval_ao_block(mol, points, ao, err)
      call check(error,.not. err%has_error(), "the basis should evaluate")
      if (allocated(error)) return
      call evaluate(parsed, points, from_file)

      worst = maxval(abs(from_file - ao))
      call check(error, worst < VALUE_TOL, &
                 "the file's orbitals differ from the molecule's by "//to_char(worst))
      call mol%destroy()
   end subroutine round_trip

   subroutine check_contractions_normalised(parsed, error)
      !! Coefficients refer to normalised primitives and normalise the whole
      type(molden_t), intent(in) :: parsed
      type(error_type), allocatable, intent(out) :: error

      integer :: ish, i, j
      real(dp) :: norm

      do ish = 1, size(parsed%shells)
         associate (shell => parsed%shells(ish))
            norm = 0.0_dp
            do i = 1, shell%n_prim
               do j = 1, shell%n_prim
                  norm = norm + shell%coefficient(i)*shell%coefficient(j) &
                         *(2.0_dp*sqrt(shell%exponent(i)*shell%exponent(j)) &
                           /(shell%exponent(i) + shell%exponent(j))) &
                         **(real(shell%l, dp) + 1.5_dp)
               end do
            end do
         end associate
         call check(error, abs(norm - 1.0_dp) < 1.0e-10_dp, &
                    "a contracted shell in the file is not normalised")
         if (allocated(error)) return
      end do
   end subroutine check_contractions_normalised

   subroutine test_above_g(error)
      type(error_type), allocatable, intent(out) :: error
      character(len=*), parameter :: PATH = "test_mqc_czt_molden_h.molden"
      type(czt_molecule_t) :: mol
      type(error_t) :: err
      real(dp), allocatable :: column(:, :)
      logical :: exists

      call build_czt_molecule([10], ["Ne"], reshape([0.0_dp, 0.0_dp, 0.0_dp], [3, 1]), &
                              "aug-cc-pv5z-rifit", mol, err)
      call check(error,.not. err%has_error(), "the molecule should build")
      if (allocated(error)) return
      call check(error, maxval(mol%bas(LIBCINT_ANG_OF, :)) > 4, "the basis should reach h")
      if (allocated(error)) return

      call check_molden_basis(mol, err)
      call check(error, err%has_error(), "a basis above g should be refused")
      if (allocated(error)) return
      call check(error, index(err%get_message(), "above g") > 0, &
                 "the refusal should say why: "//err%get_message())
      if (allocated(error)) return
      call err%clear()

      allocate (column(mol%nao, 1))
      column = 0.0_dp
      call write_molden(PATH, mol, column, ["x"], [0.0_dp], [0.0_dp], "h shells", err)
      call check(error, err%has_error(), "the writer should refuse it too")
      if (allocated(error)) return
      inquire (file=PATH, exist=exists)
      call check(error,.not. exists, "and write no file")
      call mol%destroy()
   end subroutine test_above_g

   subroutine test_quao_file(error)
      !! Core orbitals first, then the quasi-atomic ones, numbered as the
      !! report's rows number them and labelled by atom, partner and type
      type(error_type), allocatable, intent(out) :: error
      character(len=*), parameter :: STEM = "test_mqc_czt_molden_quao"
      type(czt_molecule_t) :: mol
      type(rhf_result_t) :: scf
      type(error_t) :: err
      type(molden_t) :: parsed
      type(quao_rows_t) :: rows
      integer :: i, k, side, orbital, atom, n_sigma, n_lone
      character(len=64) :: prefix

      call build_czt_molecule(WATER_Z, WATER_SYM, WATER, "6-31g", mol, err)
      call run_czt_rhf(mol, 10, 200, 1.0e-10_dp, 1.0e-8_dp, .false., scf, err)
      call check(error,.not. err%has_error() .and. scf%converged, "water should converge")
      if (allocated(error)) return

      call run_quao_analysis(mol, WATER_Z, WATER_SYM, WATER, scf%orbitals, 10, err, &
                             verbose=.false., rows=rows, molden=.true., cube_stem=STEM)
      call check(error,.not. err%has_error(), "the analysis should run")
      if (allocated(error)) return
      call parse_molden(STEM//".molden", parsed, error)
      call remove_file(STEM//".molden")
      if (allocated(error)) return

      ! One oxygen core and six quasi-atomic orbitals.
      call check(error, size(parsed%labels) == 7, "expected seven orbitals")
      if (allocated(error)) return
      call check(error, trim(parsed%labels(1)) == "core" .and. &
                 count(parsed%labels == "core") == 1, "the core orbital comes first")
      if (allocated(error)) return
      call check(error, abs(parsed%occupations(1) - 2.0_dp) < 1.0e-8_dp, &
                 "a core orbital is doubly occupied")
      if (allocated(error)) return
      call check(error, abs(sum(parsed%occupations) - 10.0_dp) < 1.0e-5_dp, &
                 "the occupations should add to the electron count")
      if (allocated(error)) return

      n_sigma = 0
      n_lone = 0
      do i = 2, size(parsed%labels)
         call check(error, len_trim(parsed%labels(i)) <= 31 .and. &
                    index(trim(parsed%labels(i)), " ") == 0 .and. &
                    index(parsed%labels(i), "/") == 0, "bad label "//parsed%labels(i))
         if (allocated(error)) return
         if (index(parsed%labels(i), "O1-H2_sigma") == 1 .or. &
             index(parsed%labels(i), "O1-H3_sigma") == 1 .or. &
             index(parsed%labels(i), "H2-O1_sigma") == 1 .or. &
             index(parsed%labels(i), "H3-O1_sigma") == 1) n_sigma = n_sigma + 1
         if (index(parsed%labels(i), "O1_") == 1 .and. &
             index(parsed%labels(i), "-lone") > 0) n_lone = n_lone + 1
      end do
      call check(error, n_sigma == 4, "water has two O-H bonds, two orbitals each")
      if (allocated(error)) return
      call check(error, n_lone == 2, "and two lone pairs on the oxygen")
      if (allocated(error)) return

      ! The n-th orbital of the file is the report's orbital n.
      call check(error, rows%n > 0, "the analysis should report pairs")
      if (allocated(error)) return
      do k = 1, rows%n
         do side = 1, 2
            orbital = rows%orbital(side, k)
            atom = rows%atom(side, k)
            prefix = trim(WATER_SYM(atom))//to_char(atom)
            call check(error, abs(parsed%occupations(orbital) - rows%occupation(side, k)) &
                       < 1.0e-7_dp .and. &
                       index(parsed%labels(orbital), trim(prefix)) == 1, &
                       "orbital "//to_char(orbital)//" of the file is not the report's")
            if (allocated(error)) return
         end do
      end do
      call mol%destroy()
   end subroutine test_quao_file

   subroutine test_quao_core(error)
      !! In KF an occupied orbital beyond the first `n_core` is core and one
      !! within them is valence: the file's core orbitals must be the chosen
      !! ones, and carry what the density puts in them
      type(error_type), allocatable, intent(out) :: error

      character(len=*), parameter :: STEM = "test_mqc_czt_molden_kf"
      integer, parameter :: KF_Z(2) = [19, 9]
      character(len=2), parameter :: KF_SYM(2) = ["K ", "F "]
      real(dp), parameter :: ANGSTROM = 1.8897261254578281_dp
      real(dp), parameter :: KF(3, 2) = reshape( &
                             [0.0_dp, 0.0_dp, 0.0_dp, &
                              0.0_dp, 0.0_dp, 2.17_dp*ANGSTROM], [3, 2])
      integer, parameter :: N_CORE = 10, N_OCC = 14
      integer, parameter :: CORE(N_CORE) = [1, 2, 3, 4, 5, 6, 7, 9, 10, 11]
      type(czt_molecule_t) :: mol
      type(rhf_result_t) :: scf
      type(error_t) :: err
      type(molden_t) :: parsed
      real(dp), allocatable :: occupations(:), overlap(:, :)
      integer :: i

      call build_czt_molecule(KF_Z, KF_SYM, KF, "def2-svp", mol, err)
      call run_czt_rhf(mol, 2*N_OCC, 200, 1.0e-10_dp, 1.0e-8_dp, .false., scf, err)
      call check(error,.not. err%has_error() .and. scf%converged, "KF should converge")
      if (allocated(error)) return

      call run_quao_analysis(mol, KF_Z, KF_SYM, KF, scf%orbitals, 2*N_OCC, err, &
                             verbose=.false., molden=.true., cube_stem=STEM)
      call check(error,.not. err%has_error(), "the analysis should run")
      if (allocated(error)) return
      call parse_molden(STEM//".molden", parsed, error)
      call remove_file(STEM//".molden")
      if (allocated(error)) return
      call check(error, count(parsed%labels == "core") == N_CORE .and. &
                 all(parsed%labels(1:N_CORE) == "core"), "ten core orbitals, first")
      if (allocated(error)) return

      call file_overlap(KF_Z, KF_SYM, KF, "def2-svp", parsed, overlap, error)
      if (allocated(error)) return
      call check(error, maxval(abs(overlap(1:N_CORE, N_CORE + 1:))) < 1.0e-6_dp, &
                 "a core orbital overlaps a quasi-atomic one by "// &
                 to_char(maxval(abs(overlap(1:N_CORE, N_CORE + 1:)))))
      if (allocated(error)) return

      ! A different occupation for each orbital says which ones reached the file.
      allocate (occupations(size(scf%orbitals, 2)))
      occupations = 0.0_dp
      do i = 1, N_OCC
         occupations(i) = 2.0_dp - 1.0e-3_dp*i
      end do
      call run_quao_analysis(mol, KF_Z, KF_SYM, KF, scf%orbitals, 2*N_OCC, err, &
                             verbose=.false., molden=.true., cube_stem=STEM, &
                             occupations=occupations)
      call check(error,.not. err%has_error(), "the analysis should run with occupations")
      if (allocated(error)) return
      call parse_molden(STEM//".molden", parsed, error)
      call remove_file(STEM//".molden")
      if (allocated(error)) return
      call check(error, maxval(abs(parsed%occupations(1:N_CORE) - occupations(CORE))) &
                 < 1.0e-8_dp, "a core orbital's occupation is not the density's")
      call mol%destroy()
   end subroutine test_quao_core

   subroutine file_overlap(atomic_numbers, symbols, coordinates, basis, parsed, &
                           overlap, error)
      !! The overlaps among a file's orbitals, over the same basis made Cartesian
      integer, intent(in) :: atomic_numbers(:)
      character(len=*), intent(in) :: symbols(:)
      real(dp), intent(in) :: coordinates(:, :)
      character(len=*), intent(in) :: basis
      type(molden_t), intent(in) :: parsed
      real(dp), allocatable, intent(out) :: overlap(:, :)
      type(error_type), allocatable, intent(out) :: error

      character(len=*), parameter :: PATH = "test_mqc_czt_molden_cart.molden"
      type(czt_molecule_t) :: cart
      type(molden_t) :: units
      type(error_t) :: err
      real(dp), allocatable :: identity(:, :), zeros(:), s(:, :), coefficients(:, :)
      character(len=16), allocatable :: labels(:)
      integer :: i

      call build_czt_molecule(atomic_numbers, symbols, coordinates, basis, cart, err, &
                              force_cartesian=.true.)
      call check(error,.not. err%has_error(), "the Cartesian molecule should build")
      if (allocated(error)) return

      ! The file of the basis functions themselves gives each one's place and
      ! scale in the file's convention: one non-zero per column.
      allocate (identity(cart%nao, cart%nao), zeros(cart%nao), labels(cart%nao))
      identity = 0.0_dp
      zeros = 0.0_dp
      do i = 1, cart%nao
         identity(i, i) = 1.0_dp
         labels(i) = "f"//to_char(i)
      end do
      call write_molden(PATH, cart, identity, labels, zeros, zeros, "basis", err)
      call check(error,.not. err%has_error(), "the basis file should be written")
      if (allocated(error)) return
      call parse_molden(PATH, units, error)
      call remove_file(PATH)
      if (allocated(error)) return

      coefficients = matmul(transpose(units%coefficients), parsed%coefficients)
      do i = 1, cart%nao
         coefficients(i, :) = coefficients(i, :) &
                              /dot_product(units%coefficients(:, i), units%coefficients(:, i))
      end do
      call cart%overlap(s)
      overlap = matmul(transpose(coefficients), matmul(s, coefficients))

      ! Every orbital of the file is normalised, or this measures nothing.
      do i = 1, size(overlap, 1)
         call check(error, abs(overlap(i, i) - 1.0_dp) < 1.0e-6_dp, &
                    "orbital "//to_char(i)//" of the file is not normalised")
         if (allocated(error)) return
      end do
      call cart%destroy()
   end subroutine file_overlap

   subroutine parse_molden(path, parsed, error)
      !! Read back what the writer wrote
      character(len=*), intent(in) :: path
      type(molden_t), intent(out) :: parsed
      type(error_type), allocatable, intent(out) :: error

      integer, parameter :: MAX_SHELL = 200, MAX_ORB = 200
      type(shell_t) :: shells(MAX_SHELL)
      character(len=256) :: line
      character(len=8) :: symbol
      character(len=1) :: letter
      integer :: unit, status, n_shell, n_orb, n_cart, number, atom, i, row
      real(dp) :: value, scale

      open (newunit=unit, file=path, status="old", action="read", iostat=status)
      call check(error, status == 0, "the Molden file should exist")
      if (allocated(error)) return
      read (unit, "(a)") line
      call check(error, trim(line) == "[Molden Format]", "the first line names the format")
      if (allocated(error)) return

      do
         read (unit, "(a)", iostat=status) line
         if (status /= 0) exit
         if (index(line, "[5D") > 0 .or. index(line, "[7F") > 0 .or. &
             index(line, "[9G") > 0) parsed%says_spherical = .true.
         if (index(line, "[Atoms] AU") == 1) exit
      end do
      call check(error, status == 0, "no [Atoms] AU section")
      if (allocated(error)) return

      do
         read (unit, "(a)") line
         if (line(1:1) == "[") exit
         i = parsed%n_atoms + 1
         read (line, *) symbol, number, parsed%atomic_number(i), parsed%xyz(:, i)
         parsed%n_atoms = i
      end do
      call check(error, trim(line) == "[GTO]", "[GTO] should follow the atoms")
      if (allocated(error)) return

      n_shell = 0
      do atom = 1, parsed%n_atoms
         read (unit, *) number
         call check(error, number == atom, "atom blocks should be in order")
         if (allocated(error)) return
         do
            read (unit, "(a)") line
            if (len_trim(line) == 0) exit
            n_shell = n_shell + 1
            associate (shell => shells(n_shell))
               shell%atom = atom
               read (line, *) letter, shell%n_prim, scale
               shell%l = index("spdfg", letter) - 1
               do i = 1, shell%n_prim
                  read (unit, *) shell%exponent(i), shell%coefficient(i)
               end do
            end associate
         end do
      end do
      parsed%shells = shells(1:n_shell)

      read (unit, "(a)") line
      call check(error, trim(line) == "[MO]", "[MO] should follow the basis")
      if (allocated(error)) return
      n_cart = 0
      do i = 1, n_shell
         n_cart = n_cart + (shells(i)%l + 1)*(shells(i)%l + 2)/2
      end do

      allocate (parsed%labels(MAX_ORB), parsed%occupations(MAX_ORB))
      allocate (parsed%coefficients(n_cart, MAX_ORB))
      n_orb = 0
      do
         read (unit, "(a)", iostat=status) line
         if (status /= 0) exit
         n_orb = n_orb + 1
         parsed%labels(n_orb) = adjustl(line(index(line, "=") + 1:))
         read (unit, "(a)") line   ! Ene
         read (unit, "(a)") line   ! Spin
         read (unit, "(a)") line
         read (line(index(line, "=") + 1:), *) parsed%occupations(n_orb)
         do i = 1, n_cart
            read (unit, *) row, value
            call check(error, row == i, "every coefficient should be written, in order")
            if (allocated(error)) return
            parsed%coefficients(i, n_orb) = value
         end do
      end do
      close (unit)
      parsed%labels = parsed%labels(1:n_orb)
      parsed%occupations = parsed%occupations(1:n_orb)
      parsed%coefficients = parsed%coefficients(:, 1:n_orb)
   end subroutine parse_molden

   subroutine evaluate(parsed, points, values)
      !! `sum_mu C(mu, i) chi_mu(r)` from the file alone
      type(molden_t), intent(in) :: parsed
      real(dp), intent(in) :: points(:, :)
      real(dp), allocatable, intent(out) :: values(:, :)

      real(dp), allocatable :: basis(:, :)
      character(len=4) :: names(15)
      real(dp) :: r(3), r2, radial, pi, norm, a
      integer :: p, ish, ic, n_cart, column, i, axis, powers(3), l

      pi = acos(-1.0_dp)
      allocate (basis(size(points, 2), size(parsed%coefficients, 1)))
      column = 0
      do ish = 1, size(parsed%shells)
         associate (shell => parsed%shells(ish))
            l = shell%l
            call molden_order(l, names, n_cart)
            do ic = 1, n_cart
               column = column + 1
               powers = 0
               do i = 1, len_trim(names(ic))
                  axis = index("xyz", names(ic) (i:i))
                  if (axis > 0) powers(axis) = powers(axis) + 1
               end do
               do p = 1, size(points, 2)
                  r = points(:, p) - parsed%xyz(:, shell%atom)
                  r2 = dot_product(r, r)
                  radial = 0.0_dp
                  do i = 1, shell%n_prim
                     a = shell%exponent(i)
                     norm = (2.0_dp*a/pi)**0.75_dp*sqrt((4.0_dp*a)**l &
                                                        /(odd_product(powers(1))*odd_product(powers(2)) &
                                                          *odd_product(powers(3))))
                     radial = radial + shell%coefficient(i)*norm*exp(-a*r2)
                  end do
                  basis(p, column) = radial*product(r**powers)
               end do
            end do
         end associate
      end do
      values = matmul(basis, parsed%coefficients)
   end subroutine evaluate

   pure function odd_product(n) result(value)
      !! `(2n - 1)!!`
      integer, intent(in) :: n
      real(dp) :: value

      integer :: k

      value = 1.0_dp
      do k = 1, n
         value = value*real(2*k - 1, dp)
      end do
   end function odd_product

   subroutine molden_order(l, names, count)
      !! The Cartesian functions of a shell as the Molden format lists them
      integer, intent(in) :: l
      character(len=4), intent(out) :: names(15)
      integer, intent(out) :: count

      character(len=80) :: list

      select case (l)
      case (0)
         list = "s"
      case (1)
         list = "x y z"
      case (2)
         list = "xx yy zz xy xz yz"
      case (3)
         list = "xxx yyy zzz xyy xxy xxz xzz yzz yyz xyz"
      case default
         list = "xxxx yyyy zzzz xxxy xxxz yyyx yyyz zzzx zzzy xxyy xxzz yyzz xxyz yyxz zzxy"
      end select
      count = (l + 1)*(l + 2)/2
      names = ""
      read (list, *) names(1:count)
   end subroutine molden_order

   subroutine remove_file(path)
      character(len=*), intent(in) :: path

      integer :: unit, status

      open (newunit=unit, file=path, status="old", iostat=status)
      if (status == 0) close (unit, status="delete")
   end subroutine remove_file

end module test_mqc_czt_molden

program tester
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite, new_testsuite, testsuite_type
   use test_mqc_czt_molden, only: collect_mqc_czt_molden_tests
   implicit none
   integer :: stat, is
   type(testsuite_type), allocatable :: testsuites(:)
   character(len=*), parameter :: fmt = '("#", *(1x, a))'

   stat = 0
   testsuites = [new_testsuite("mqc_czt_molden", collect_mqc_czt_molden_tests)]

   do is = 1, size(testsuites)
      write (error_unit, fmt) "Testing:", testsuites(is)%name
      call run_testsuite(testsuites(is)%collect, error_unit, stat)
   end do

   if (stat > 0) then
      write (error_unit, "(i0, 1x, a)") stat, "test(s) failed!"
      error stop
   end if
end program tester
