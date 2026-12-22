!! That a written fragment potential reads back as the parameters that went in
module test_mqc_czt_efp_read
   !! The writer and the reader are two halves of one format, and the format is
   !! GAMESS's rather than one chosen here -- labels, fixed columns, records
   !! continued with a trailing `>`. That makes a round trip the test worth having:
   !! compute a potential, write it, read it back, and require the parameters to
   !! survive.
   !!
   !! **Why a round trip rather than a committed reference file.** A stored `.efp`
   !! to parse would test the reader against a snapshot, and the snapshot would
   !! quietly stop matching the writer the first time either changed. Going through
   !! both means neither can drift without this failing.
   !!
   !! It does mean the two could agree on something GAMESS would reject, which a
   !! round trip cannot see. That is what the GAMESS comparison in
   !! `tools/efp_validation/dimer_energy.py` is for, and it needs GAMESS installed,
   !! so it cannot live here.
   !!
   !! The tolerance is the writer's own precision, not the arithmetic's: the file
   !! carries ten decimal places, so a value that survives to 1e-9 survives exactly
   !! as far as the format allows.
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use pic_types, only: dp
   use mqc_czt_efp_potential, only: efp_potential_t, make_efp_potential, &
                                    write_efp_potential, projection_basis_lines
   use mqc_czt_efp_read, only: efp_fragment_t, read_efp_potential, &
                               read_projection_basis
   use mqc_error, only: error_t
   use mqc_cgto, only: molecular_basis_type
   use mqc_basis_utils, only: find_basis_file
   use mqc_json_basis_reader, only: build_molecular_basis_json
   implicit none
   private

   public :: collect_mqc_czt_efp_read_tests

   !! GAMESS's Bohr, matching the emitter.
   real(dp), parameter :: ANG = 1.0_dp/0.52917724924_dp

   !! The file carries ten decimals, so this is what a round trip can preserve.
   real(dp), parameter :: FORMAT_TOL = 1.0e-9_dp

contains

   subroutine collect_mqc_czt_efp_read_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      testsuite = [ &
                  new_unittest("efp_round_trip", test_round_trip), &
                  new_unittest("efp_net_charge", test_net_charge), &
                  new_unittest("efp_polarizabilities", test_polarizabilities), &
                  new_unittest("efp_projection_basis", test_projection_basis), &
                  new_unittest("efp_many_orbitals", test_many_orbitals), &
                  new_unittest("efp_large_projection_basis", test_large_projection_basis), &
                  new_unittest("efp_missing_file", test_missing_file) &
                  ]
   end subroutine collect_mqc_czt_efp_read_tests

   subroutine water(pot, err)
      !! One water potential, in the basis the emitter can write
      type(efp_potential_t), intent(out) :: pot
      type(error_t), intent(inout) :: err

      real(dp) :: c(3, 3)
      integer :: z(3)
      character(len=2) :: symbols(3)

      z = [8, 1, 1]
      symbols = ["O ", "H ", "H "]
      c = reshape([0.0_dp, 0.0_dp, 0.0_dp, &
                   0.0_dp, 0.0_dp, 0.9584_dp*ANG, &
                   0.9268_dp*ANG, 0.0_dp, -0.2400_dp*ANG], [3, 3])
      call make_efp_potential(z, symbols, c, "6-31g*", "WATER", pot, err)
   end subroutine water

   subroutine test_many_orbitals(error)
      !! More orbitals than two digits can number, through the file and back
      !!
      !! Water's potential with its orbital blocks replaced by made-up ones over
      !! 105 localized orbitals and 107 functions: a real molecule that size is
      !! hours of response, and nothing here depends on the numbers being
      !! physical. Every value differs, so an orbital read into another's place
      !! shows.
      !!
      !! The same file is then read twice more: with the `**` indices this
      !! program used to write, which must still give the same orbitals, and
      !! with its last `CTVEC` row missing, which must be refused.
      type(error_type), allocatable, intent(out) :: error

      integer, parameter :: N_LMO = 105, N_AO = 107
      character(len=*), parameter :: path = "test_efp_many.efp"
      character(len=*), parameter :: edited = "test_efp_many_edited.efp"
      type(efp_potential_t) :: pot
      type(efp_fragment_t) :: frag, old, short
      type(error_t) :: err
      integer :: n_freq, i

      call water(pot, err)
      call check(error,.not. err%has_error(), "building the potential failed: "//err%get_full_trace())
      if (allocated(error)) return

      n_freq = size(pot%frequencies)
      pot%n_lmo = N_LMO
      pot%n_occ = N_LMO
      pot%nao = N_AO
      pot%centroids = reshape(ramp(3*N_LMO), [3, N_LMO])
      pot%static_pol = reshape(ramp(9*N_LMO), [3, 3, N_LMO])
      pot%dynamic_pol = reshape(ramp(9*N_LMO*n_freq), [3, 3, N_LMO, n_freq])
      pot%dipquad = reshape(ramp(27*N_LMO*n_freq), [3, 3, 3, N_LMO, n_freq])
      pot%quadquad = reshape(ramp(81*N_LMO*n_freq), [3, 3, 3, 3, N_LMO, n_freq])
      pot%orbitals = reshape(ramp(N_AO*N_LMO), [N_AO, N_LMO])
      pot%canonical = -reshape(ramp(N_AO*N_AO), [N_AO, N_AO])
      pot%fock_lmo = reshape(ramp(N_LMO*N_LMO), [N_LMO, N_LMO])
      pot%eps_occ = -ramp(N_LMO)

      call write_efp_potential(pot, path, err)
      call read_efp_potential(path, frag, err)
      call check(error,.not. err%has_error(), "reading it back failed: "//err%get_full_trace())
      if (allocated(error)) return

      call check(error, frag%n_lmo == N_LMO .and. frag%n_lmo_proj == N_LMO &
                 .and. frag%n_mo_ct == N_AO, "an orbital count changed")
      if (allocated(error)) return
      call check(error, maxval(abs(frag%centroids - pot%centroids)) < FORMAT_TOL, &
                 "a centroid changed")
      if (allocated(error)) return
      call check(error, maxval(abs(frag%static_pol - pot%static_pol)) < FORMAT_TOL, &
                 "a static polarizability changed")
      if (allocated(error)) return
      call check(error, maxval(abs(frag%dyn_pol - pot%dynamic_pol)) < FORMAT_TOL, &
                 "a dynamic polarizability changed")
      if (allocated(error)) return
      call check(error, frag%has_dipquad .and. frag%has_quadquad, "a tensor block is missing")
      if (allocated(error)) return
      ! The slot order the writer documents: the last index of the four fastest.
      call check(error, maxval(abs(frag%quadquad(2, :, :) - pot%quadquad(1, 1, 1, 2, :, :))) &
                 < FORMAT_TOL, "a quadrupole-quadrupole value changed")
      if (allocated(error)) return
      call check(error, maxval(abs(frag%dipquad(2, :, :) - pot%dipquad(1, 2, 1, :, :))) &
                 < FORMAT_TOL, "a dipole-quadrupole value changed")
      if (allocated(error)) return
      call check(error, maxval(abs(frag%lmo_gamess - pot%orbitals)) < 1.0e-7_dp, &
                 "a localized orbital changed")
      if (allocated(error)) return
      call check(error, maxval(abs(frag%ctvec_gamess - pot%canonical)) < 1.0e-7_dp, &
                 "a charge-transfer orbital changed")
      if (allocated(error)) return

      do i = 1, N_LMO
         call check(error, has_centroid_label(path, i), "a centroid label was cut off")
         if (allocated(error)) return
      end do

      call edit_ctvec(path, edited, N_AO, stars=.true., drop_last=.false.)
      call read_efp_potential(edited, old, err)
      call check(error,.not. err%has_error(), "a file with ** indices was refused: "// &
                 err%get_full_trace())
      if (allocated(error)) return
      call check(error, all(old%ctvec_gamess == frag%ctvec_gamess), &
                 "a file with ** indices gave different orbitals")
      if (allocated(error)) return

      call edit_ctvec(path, edited, N_AO, stars=.false., drop_last=.true.)
      call read_efp_potential(edited, short, err)
      call check(error, err%has_error(), "a CTVEC missing its last row was accepted")
      call delete(path)
      call delete(edited)
   end subroutine test_many_orbitals

   pure function ramp(n) result(values)
      !! `n` distinct values that ten decimals and eight digits hold exactly
      integer, intent(in) :: n
      real(dp) :: values(n)
      integer :: i

      values = [(1.0_dp + 1.0e-5_dp*real(i, dp), i=1, n)]
   end function ramp

   function has_centroid_label(path, k) result(found)
      !! Whether `LMO CENTROIDS` holds orbital `k` on its own row, by name
      character(len=*), intent(in) :: path
      integer, intent(in) :: k
      logical :: found

      character(len=160) :: text
      character(len=8) :: label, want
      integer :: unit, stat, row

      found = .false.
      write (want, "(A,I0)") "CT", k
      open (newunit=unit, file=path, status="old", action="read")
      do
         read (unit, "(A)", iostat=stat) text
         if (stat /= 0) exit
         if (adjustl(text) == "LMO CENTROIDS") then
            do row = 1, k
               read (unit, "(A)") text
            end do
            read (text, *) label
            found = label == want
            exit
         end if
      end do
      close (unit)
   end function has_centroid_label

   subroutine edit_ctvec(from, to, nao, stars, drop_last)
      !! A copy of a potential with its square `CTVEC` block altered
      character(len=*), intent(in) :: from, to
      integer, intent(in) :: nao
      logical, intent(in) :: stars       !! Index orbitals past 99 as `**`
      logical, intent(in) :: drop_last   !! Leave the block's last row out

      character(len=160) :: text
      integer :: in, out, stat, row, per_orbital

      per_orbital = (nao + 4)/5
      row = 0
      open (newunit=in, file=from, status="old", action="read")
      open (newunit=out, file=to, status="replace", action="write")
      do
         read (in, "(A)", iostat=stat) text
         if (stat /= 0) exit
         if (row > 0 .and. row <= per_orbital*nao) then
            if (stars .and. (row - 1)/per_orbital + 1 > 99) text(1:2) = "**"
            row = row + 1
            if (drop_last .and. row > per_orbital*nao) cycle
         end if
         if (index(adjustl(text), "CTVEC") == 1) row = 1
         write (out, "(A)") trim(text)
      end do
      close (in)
      close (out)
   end subroutine edit_ctvec

   subroutine test_large_projection_basis(error)
      !! A basis longer than any fixed table, written and read back
      !!
      !! Six hundred hydrogens in 6-31G* are 4800 lines and 1200 shells. The
      !! writer held 4096 lines and ran off the end; the reader stopped at 512
      !! shells.
      type(error_type), allocatable, intent(out) :: error

      integer, parameter :: N_ATOMS = 600
      type(efp_fragment_t) :: frag
      type(error_t) :: err
      real(dp) :: points(3, N_ATOMS), valence(N_ATOMS)
      character(len=8) :: labels(N_ATOMS)
      character(len=2) :: symbols(N_ATOMS)
      character(len=160), allocatable :: lines(:)

      points = 0.0_dp
      valence = 1.0_dp
      labels = "A01H"
      symbols = "H "
      call projection_basis_lines(valence, labels, points, symbols, "6-31g*", lines, err)
      call check(error,.not. err%has_error(), "writing the basis failed: "//err%get_full_trace())
      if (allocated(error)) return
      call check(error, size(lines) == 8*N_ATOMS, "the basis has the wrong line count")
      if (allocated(error)) return

      lines = [character(len=160) :: " PROJECTION BASIS SET", lines, " STOP"]
      call read_projection_basis(lines, size(lines), frag, err)
      call check(error,.not. err%has_error(), "reading the basis failed: "//err%get_full_trace())
      if (allocated(error)) return
      call check(error, frag%n_shells == 2*N_ATOMS, "a shell was lost")
      if (allocated(error)) return
      call check(error, frag%shell_atom(2*N_ATOMS) == N_ATOMS, &
                 "the last shell is on the wrong atom")
      if (allocated(error)) return
      call check(error, size(frag%prim_expo) == 4*N_ATOMS, "a primitive was lost")
      if (allocated(error)) return
      call check(error, all(frag%prim_expo(4*N_ATOMS - 3:) == frag%prim_expo(1:4)), &
                 "the last atom's exponents are not the first's")
   end subroutine test_large_projection_basis

   subroutine test_round_trip(error)
      type(error_type), allocatable, intent(out) :: error

      type(efp_potential_t) :: pot
      type(efp_fragment_t) :: frag
      type(error_t) :: err
      character(len=*), parameter :: path = "test_efp_round_trip.efp"
      integer :: i, k

      call water(pot, err)
      call check(error,.not. err%has_error(), "building the potential failed: "//err%get_full_trace())
      if (allocated(error)) return
      call write_efp_potential(pot, path, err)
      call check(error,.not. err%has_error(), "writing the potential failed: "//err%get_full_trace())
      if (allocated(error)) return

      call read_efp_potential(path, frag, err)
      call check(error,.not. err%has_error(), "reading it back failed: "//err%get_full_trace())
      if (allocated(error)) return

      call check(error, frag%n_points == pot%n_points, "point count changed")
      if (allocated(error)) return
      call check(error, frag%n_atoms == pot%n_atoms, "atom count changed")
      if (allocated(error)) return
      call check(error, frag%multiplicity == pot%multiplicity, "multiplicity changed")
      if (allocated(error)) return

      do i = 1, frag%n_points
         do k = 1, 3
            call check(error, frag%points(k, i), pot%points(k, i), thr=FORMAT_TOL, &
                       message="an expansion point moved")
            if (allocated(error)) return
         end do
         call check(error, frag%q_elec(i), pot%q_elec(i), thr=FORMAT_TOL, &
                    message="an electronic monopole changed")
         if (allocated(error)) return
         call check(error, frag%q_nuc(i), pot%q_nuc(i), thr=FORMAT_TOL, &
                    message="a nuclear monopole changed")
         if (allocated(error)) return
         do k = 1, 3
            call check(error, frag%dipole(k, i), pot%dipole(k, i), thr=FORMAT_TOL, &
                       message="a dipole component changed")
            if (allocated(error)) return
         end do
         do k = 1, 6
            call check(error, frag%quadrupole(k, i), pot%quadrupole(k, i), &
                       thr=FORMAT_TOL, message="a quadrupole component changed")
            if (allocated(error)) return
         end do
         do k = 1, 10
            call check(error, frag%octopole(k, i), pot%octopole(k, i), &
                       thr=FORMAT_TOL, message="an octupole component changed")
            if (allocated(error)) return
         end do
      end do

      ! Both damping fits are written, so both must come back. A potential read
      ! without them would silently lose the charge-penetration term rather than
      ! fail, which is the kind of thing that shows up as a small energy error.
      call check(error, frag%has_screen, "the Gaussian screening fit was not read")
      if (allocated(error)) return
      call check(error, frag%has_screen2, "the exponential screening fit was not read")
      if (allocated(error)) return
      do i = 1, frag%n_points
         call check(error, frag%screen(i), pot%screen(i), thr=FORMAT_TOL, &
                    message="a Gaussian screening exponent changed")
         if (allocated(error)) return
         call check(error, frag%screen2(i), pot%screen2(i), thr=FORMAT_TOL, &
                    message="an exponential screening exponent changed")
         if (allocated(error)) return
      end do

      call frag%destroy()
      call pot%destroy()
      call delete(path)
   end subroutine test_round_trip

   subroutine test_net_charge(error)
      !! The monopoles must sum to the charge the fragment was computed for
      !!
      !! Neutral water here, so they must sum to zero. This is the cheapest check
      !! that records were split correctly: a monopole record carries two numbers
      !! and reading the wrong one, or reading them in the wrong order, leaves a
      !! fragment with a net charge of eight.
      type(error_type), allocatable, intent(out) :: error

      type(efp_potential_t) :: pot
      type(efp_fragment_t) :: frag
      type(error_t) :: err
      character(len=*), parameter :: path = "test_efp_charge.efp"

      call water(pot, err)
      call check(error,.not. err%has_error(), "building the potential failed: "//err%get_full_trace())
      if (allocated(error)) return
      call write_efp_potential(pot, path, err)
      call check(error,.not. err%has_error(), "writing the potential failed: "//err%get_full_trace())
      if (allocated(error)) return
      call read_efp_potential(path, frag, err)
      call check(error,.not. err%has_error(), "reading it back failed: "//err%get_full_trace())
      if (allocated(error)) return

      call check(error, frag%net_charge(), 0.0_dp, thr=1.0e-8_dp, &
                 message="a neutral fragment did not read back neutral")
      if (allocated(error)) return

      call frag%destroy()
      call pot%destroy()
      call delete(path)
   end subroutine test_net_charge

   subroutine test_polarizabilities(error)
      !! The static and dynamic polarizabilities, checked against each other
      !!
      !! The lowest tabulated frequency is 0.0028 a.u., which is nearly zero, so the
      !! dynamic tensor there must nearly equal the static one. That is the check
      !! that both sections were read into the same slots -- and they are read by
      !! separate code, because their records differ: the static labels are one token
      !! and the dynamic two, and the nine tensor numbers are not row-major but
      !! GAMESS's own slot order, diagonal first with the off-diagonals transposed.
      !!
      !! Reading either wrongly gives a tensor whose trace is negative, so the trace
      !! is asserted positive as well: a polarizability cannot be.
      type(error_type), allocatable, intent(out) :: error

      type(efp_potential_t) :: pot
      type(efp_fragment_t) :: frag
      type(error_t) :: err
      character(len=*), parameter :: path = "test_efp_pol.efp"
      real(dp) :: static_iso, dynamic_iso
      integer :: i

      call water(pot, err)
      call check(error,.not. err%has_error(), "building the potential failed: "//err%get_full_trace())
      if (allocated(error)) return
      call write_efp_potential(pot, path, err)
      call read_efp_potential(path, frag, err)
      call check(error,.not. err%has_error(), "reading the potential failed: "//err%get_full_trace())
      if (allocated(error)) return

      call check(error, frag%has_static_pol, "the static polarizabilities were not read")
      if (allocated(error)) return
      call check(error, frag%has_dynamic, "the dynamic polarizabilities were not read")
      if (allocated(error)) return
      call check(error, frag%n_pol == frag%n_lmo, &
                 "the two polarizability sections disagree on the orbital count")
      if (allocated(error)) return
      call check(error, frag%n_freq == 12, "expected twelve frequencies")
      if (allocated(error)) return

      ! The two higher dispersion tensor sets, read flat. Only their extents are
      ! asserted: the slot order is not established, so there is nothing else here
      ! that could be checked without assuming the answer.
      call check(error, frag%has_dipquad, "the dipole-quadrupole tensors were not read")
      if (allocated(error)) return
      call check(error, frag%n_dipquad == 27, "expected 27 dipole-quadrupole values")
      if (allocated(error)) return
      call check(error, frag%has_quadquad, "the quadrupole-quadrupole tensors were not read")
      if (allocated(error)) return
      call check(error, frag%n_quadquad == 81, "expected 81 quadrupole-quadrupole values")
      if (allocated(error)) return
      call check(error, size(frag%dipquad, 2) == frag%n_lmo .and. &
                 size(frag%dipquad, 3) == frag%n_freq, &
                 "the dipole-quadrupole extents disagree with the dipole section")
      if (allocated(error)) return
      ! Not all zero: a section that parsed into nothing would still have the right
      ! shape, and that is the failure this catches.
      call check(error, maxval(abs(frag%quadquad)) > 1.0e-6_dp, &
                 "the quadrupole-quadrupole tensors read as all zero")
      if (allocated(error)) return

      do i = 1, frag%n_pol
         static_iso = (frag%static_pol(1, 1, i) + frag%static_pol(2, 2, i) &
                       + frag%static_pol(3, 3, i))/3.0_dp
         dynamic_iso = (frag%dyn_pol(1, 1, i, 1) + frag%dyn_pol(2, 2, i, 1) &
                        + frag%dyn_pol(3, 3, i, 1))/3.0_dp
         call check(error, static_iso > 0.0_dp, &
                    "a static polarizability came back with a negative trace")
         if (allocated(error)) return
         call check(error, dynamic_iso, static_iso, thr=1.0e-3_dp, &
                    message="the dynamic polarizability at the lowest frequency "// &
                    "does not match the static one")
         if (allocated(error)) return
         ! And the centroids the two sections carry are the same points.
         call check(error, maxval(abs(frag%pol_points(:, i) - frag%centroids(:, i))) &
                    < 1.0e-9_dp, "the two sections disagree on a centroid")
         if (allocated(error)) return
      end do

      call frag%destroy()
      call pot%destroy()
      call delete(path)
   end subroutine test_polarizabilities

   subroutine test_projection_basis(error)
      !! The projection basis, recovered against the basis it was written from
      !!
      !! GAMESS folds primitive normalization into the coefficients it prints, so the
      !! reader divides `gamess_primitive_norm` back out. This checks that the result
      !! is the *original* 6-31G* contraction -- exponents and coefficients both --
      !! by comparing against the same JSON the writer read.
      !!
      !! That is the test that matters for the inter-fragment overlaps to come: a
      !! basis rebuilt with the normalization still folded in would produce overlaps
      !! that are wrong by a smooth factor per primitive, which is exactly the kind
      !! of error that yields plausible energies.
      !!
      !! Shell counts differ by construction: an `L` in the file is one shell there
      !! and two here, matching how the basis file itself holds a shared-exponent sp
      !! pair, so the two sets line up shell for shell.
      type(error_type), allocatable, intent(out) :: error

      type(efp_potential_t) :: pot
      type(efp_fragment_t) :: frag
      type(error_t) :: err
      type(molecular_basis_type) :: basis
      character(len=:), allocatable :: path_json
      character(len=*), parameter :: path = "test_efp_basis.efp"
      character(len=2) :: symbols(3)
      integer :: sh, k, at, want, first
      real(dp) :: worst_e, worst_c

      symbols = ["O ", "H ", "H "]
      call water(pot, err)
      call check(error,.not. err%has_error(), "building the potential failed: "//err%get_full_trace())
      if (allocated(error)) return
      call write_efp_potential(pot, path, err)
      call read_efp_potential(path, frag, err)
      call check(error,.not. err%has_error(), "reading the potential failed: "//err%get_full_trace())
      if (allocated(error)) return
      call check(error, frag%has_basis, "the projection basis was not read")
      if (allocated(error)) return

      call find_basis_file("6-31g*", path_json, err)
      call check(error,.not. err%has_error(), "cannot find the basis file: "//err%get_full_trace())
      if (allocated(error)) return
      call build_molecular_basis_json(path_json, symbols, basis, err)
      call check(error,.not. err%has_error(), "cannot read the basis file: "//err%get_full_trace())
      if (allocated(error)) return

      want = 0
      do at = 1, 3
         want = want + basis%elements(at)%nshells
      end do
      call check(error, frag%n_shells == want, &
                 "the recovered shell count does not match the basis")
      if (allocated(error)) return

      worst_e = 0.0_dp
      worst_c = 0.0_dp
      sh = 0
      do at = 1, 3
         do k = 1, basis%elements(at)%nshells
            sh = sh + 1
            call check(error, frag%shell_l(sh) == basis%elements(at)%shells(k)%ang_mom, &
                       "a recovered shell has the wrong angular momentum")
            if (allocated(error)) return
            call check(error, frag%shell_nprim(sh) == &
                       size(basis%elements(at)%shells(k)%exponents), &
                       "a recovered shell has the wrong primitive count")
            if (allocated(error)) return
            first = frag%shell_first(sh)
            worst_e = max(worst_e, maxval(abs( &
                                          frag%prim_expo(first:first + frag%shell_nprim(sh) - 1) &
                                          - basis%elements(at)%shells(k)%exponents)))
            worst_c = max(worst_c, maxval(abs( &
                                          frag%prim_coef(first:first + frag%shell_nprim(sh) - 1) &
                                          - basis%elements(at)%shells(k)%coefficients)))
         end do
      end do
      ! The file carries ten decimals on an exponent and eight on a coefficient, so
      ! this is the format's precision rather than the arithmetic's.
      call check(error, worst_e < 1.0e-6_dp, "a recovered exponent does not match")
      if (allocated(error)) return
      call check(error, worst_c < 1.0e-6_dp, "a recovered coefficient does not match")
      if (allocated(error)) return

      ! The localized orbitals, still in GAMESS's AO order. Only what can be checked
      ! without converting them: the declared shape, the first coefficient against the
      ! file, and that every orbital carries something. The conversion needs a molecule
      ! and belongs with `mqc_czt_efp_pair`.
      call check(error, frag%has_lmo, "the projection wavefunction was not read")
      if (allocated(error)) return
      call check(error, frag%n_lmo_proj == 4, "expected four localized orbitals")
      if (allocated(error)) return
      call check(error, frag%nao_proj == 19, "expected nineteen basis functions")
      if (allocated(error)) return
      do sh = 1, frag%n_lmo_proj
         call check(error, maxval(abs(frag%lmo_gamess(:, sh))) > 1.0e-3_dp, &
                    "a localized orbital came back empty")
         if (allocated(error)) return
      end do

      ! The LMO Fock matrix, unpacked from the file's lower triangle. Symmetric by
      ! construction, and its diagonal must be negative -- these are occupied orbital
      ! energies, so a positive one means the triangle was unpacked wrongly.
      call check(error, frag%has_fock, "the LMO Fock matrix was not read")
      if (allocated(error)) return
      do sh = 1, frag%n_lmo_proj
         call check(error, frag%fock_lmo(sh, sh) < 0.0_dp, &
                    "an LMO Fock diagonal element is not negative")
         if (allocated(error)) return
      end do
      call check(error, maxval(abs(frag%fock_lmo - transpose(frag%fock_lmo))) < 1.0e-12_dp, &
                 "the LMO Fock matrix is not symmetric")
      if (allocated(error)) return

      call frag%destroy()
      call pot%destroy()
      call delete(path)
   end subroutine test_projection_basis

   subroutine test_missing_file(error)
      !! A path that is not there is an error, not a fragment full of zeros
      type(error_type), allocatable, intent(out) :: error

      type(efp_fragment_t) :: frag
      type(error_t) :: err

      call read_efp_potential("no_such_potential_exists.efp", frag, err)
      call check(error, err%has_error(), "a missing file was read without complaint")
   end subroutine test_missing_file

   subroutine delete(path)
      character(len=*), intent(in) :: path

      integer :: unit, stat

      open (newunit=unit, file=path, status="old", iostat=stat)
      if (stat == 0) close (unit, status="delete")
   end subroutine delete

end module test_mqc_czt_efp_read

program tester
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite, new_testsuite, testsuite_type
   use test_mqc_czt_efp_read, only: collect_mqc_czt_efp_read_tests
   implicit none
   integer :: stat, is
   type(testsuite_type), allocatable :: testsuites(:)
   character(len=*), parameter :: fmt = '("#", *(1x, a))'

   stat = 0
   testsuites = [new_testsuite("mqc_czt_efp_read", collect_mqc_czt_efp_read_tests)]

   do is = 1, size(testsuites)
      write (error_unit, fmt) "Testing:", testsuites(is)%name
      call run_testsuite(testsuites(is)%collect, error_unit, stat)
   end do

   if (stat > 0) then
      write (error_unit, "(i0, 1x, a)") stat, "test(s) failed!"
      error stop
   end if
end program tester
