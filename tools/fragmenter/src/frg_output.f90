!! Writing the result: a metalquicha deck and a summary for the terminal.
module frg_output
   !! The fragmenter's two outputs.
   use pic_types, only: dp, default_int
   use pic_error, only: error_t, ERROR_IO
   use pic_strings, only: to_string
   use pic_logger, only: global_logger
   use frg_elements, only: element_symbol
   use frg_structure, only: structure_t
   use frg_bonding, only: bond_graph_t, chemistry_t, bond_class_name, N_BOND_CLASSES
   use frg_fragmenter, only: fragmentation_t
   implicit none
   private

   public :: deck_settings_t, write_deck, log_summary, log_formal_charges

   type :: deck_settings_t
      !! The parts of a deck the fragmenter does not decide.
      character(len=:), allocatable :: xyz_path
         !! Geometry file as the deck should name it, relative to the deck
      character(len=:), allocatable :: method
         !! `model.method`
      character(len=:), allocatable :: basis
         !! `model.basis`; left out of the deck when empty
      integer(default_int) :: level = 2
         !! Order of the many-body expansion
      integer(default_int) :: total_charge = 0
         !! Charge of the whole system
   end type deck_settings_t

contains

   subroutine write_deck(path, settings, graph, frag, err)
      !! Write a metalquicha input deck holding the fragments.
      !!
      !! Atom indices are 0-based, as the deck wants them. `connectivity` lists
      !! only the bonds that were cut.
      character(len=*), intent(in) :: path
      type(deck_settings_t), intent(in) :: settings
      type(bond_graph_t), intent(in) :: graph
      type(fragmentation_t), intent(in) :: frag
      type(error_t), intent(inout) :: err

      integer :: unit, ios, ios_close
      integer(default_int) :: f, i, k, b, n_cuts, n_open
      logical :: first

      open (newunit=unit, file=path, status="replace", action="write", iostat=ios)
      if (ios /= 0) then
         call err%set(ERROR_IO, "cannot write '"//path//"'")
         return
      end if

      n_cuts = int(size(frag%cut_bonds), default_int)
      write (unit, "(a)") "{"
      write (unit, "(a)") '  "schema": {"name": "mqc-frag", "version": "1.0"},'
      if (len(settings%basis) > 0) then
         write (unit, "(a)") '  "model": {"method": "'//escaped(settings%method)// &
            '", "basis": "'//escaped(settings%basis)//'"},'
      else
         write (unit, "(a)") '  "model": {"method": "'//escaped(settings%method)//'"},'
      end if
      write (unit, "(a)") '  "driver": "Energy",'
      write (unit, "(a)") '  "molecules": [{'
      write (unit, "(a)") '    "xyz": "'//escaped(settings%xyz_path)//'",'
      write (unit, "(a)") '    "molecular_charge": '//to_string(settings%total_charge)//","
      ! Unpaired electrons of the fragments, taken as all parallel.
      n_open = sum(frag%multiplicity - 1)
      write (unit, "(a)") '    "molecular_multiplicity": '//to_string(1 + n_open)//","
      if (n_cuts > 0) then
         write (unit, "(a)") '    "connectivity": ['
         do k = 1, n_cuts
            b = frag%cut_bonds(k)
            write (unit, "(a)") "      ["//to_string(graph%bond(1, b) - 1)//", "// &
               to_string(graph%bond(2, b) - 1)//", 1]"//merge(",", " ", k < n_cuts)
         end do
         write (unit, "(a)") "    ],"
      end if
      write (unit, "(a)") '    "fragments": ['
      do f = 1, frag%n_fragments
         write (unit, "(a)", advance="no") "      ["
         first = .true.
         do i = 1, graph%n_atoms
            if (frag%fragment(i) /= f) cycle
            if (.not. first) write (unit, "(a)", advance="no") ", "
            write (unit, "(a)", advance="no") to_string(i - 1)
            first = .false.
         end do
         write (unit, "(a)") "]"//merge(",", " ", f < frag%n_fragments)
      end do
      write (unit, "(a)") "    ],"
      call write_list('    "fragment_charges": ', frag%charge, ",")
      call write_list('    "fragment_multiplicities": ', frag%multiplicity, "")
      write (unit, "(a)") "  }],"
      write (unit, "(a)") '  "keywords": {'
      write (unit, "(a)") '    "fragmentation": {'
      write (unit, "(a)") '      "method": "MBE",'
      if (n_cuts > 0) write (unit, "(a)") '      "bond_breaking": "caps",'
      write (unit, "(a)") '      "level": '//to_string(settings%level)
      write (unit, "(a)") "    }"
      write (unit, "(a)") "  }"
      write (unit, "(a)") "}"
      ! A full disk shows only when the buffer is pushed out.
      flush (unit, iostat=ios)
      close (unit, iostat=ios_close)
      if (ios /= 0 .or. ios_close /= 0) call err%set(ERROR_IO, "could not finish writing '"//path//"'")

   contains

      subroutine write_list(key, values, tail)
         !! One JSON array of integers on a line.
         character(len=*), intent(in) :: key, tail
         integer(default_int), intent(in) :: values(:)
         integer(default_int) :: j

         write (unit, "(a)", advance="no") key//"["
         do j = 1, int(size(values), default_int)
            if (j > 1) write (unit, "(a)", advance="no") ", "
            write (unit, "(a)", advance="no") to_string(values(j))
         end do
         write (unit, "(a)") "]"//tail
      end subroutine write_list

   end subroutine write_deck

   subroutine log_bond_orders(chem)
      !! Report the range of computed bond orders in each cuttable class.
      type(chemistry_t), intent(in) :: chem
      integer(default_int) :: bond_kind, n
      logical, allocatable :: in_class(:)

      do bond_kind = 1, N_BOND_CLASSES
         in_class = chem%bond_class == bond_kind
         n = int(count(in_class), default_int)
         if (n == 0) cycle
         call global_logger%info("xTB bond order, "//bond_class_name(bond_kind)//" ("//to_string(n)//"): "// &
                                 to_string(minval(chem%bond_order, mask=in_class), "(f0.2)")//" to "// &
                                 to_string(maxval(chem%bond_order, mask=in_class), "(f0.2)")//", mean "// &
                                 to_string(sum(chem%bond_order, mask=in_class)/real(n, dp), "(f0.2)"))
      end do
   end subroutine log_bond_orders

   pure function escaped(text) result(json)
      !! `text` with the characters a JSON string may not hold written as escapes.
      character(len=*), intent(in) :: text
      character(len=:), allocatable :: json
      integer(default_int) :: k

      json = ""
      do k = 1, len(text)
         if (text(k:k) == achar(34) .or. text(k:k) == achar(92)) then
            json = json//achar(92)//text(k:k)
         else if (iachar(text(k:k)) < 32) then
            json = json//" "
         else
            json = json//text(k:k)
         end if
      end do
   end function escaped

   subroutine log_formal_charges(structure, graph, chem)
      !! List, at the verbose level, every atom the Lewis structure left charged.
      type(structure_t), intent(in) :: structure
      type(bond_graph_t), intent(in) :: graph
      type(chemistry_t), intent(in) :: chem
      integer(default_int) :: i

      do i = 1, graph%n_atoms
         if (chem%formal_charge(i) == 0) cycle
         call global_logger%verbose("formal charge "//to_string(chem%formal_charge(i))//" on "// &
                                    element_symbol(structure%z(i))//to_string(i - 1)//" ("// &
                                    to_string(graph%degree(i))//" neighbours, "// &
                                    to_string(chem%n_pi(i))//" pi)")
      end do
   end subroutine log_formal_charges

   subroutine log_summary(structure, graph, chem, frag)
      !! Report what was found and what was cut.
      type(structure_t), intent(in) :: structure
      type(bond_graph_t), intent(in) :: graph
      type(chemistry_t), intent(in) :: chem
      type(fragmentation_t), intent(in) :: frag

      integer(default_int) :: bond_kind, f, n_charged, b, k, i, j
      character(len=:), allocatable :: line

      call global_logger%info("atoms: "//to_string(graph%n_atoms)//", bonds: "//to_string(graph%n_bonds)// &
                              ", molecules: "//to_string(graph%n_molecules))
      call global_logger%info("cuttable bonds: "//to_string(int(count(chem%bond_cost > 0), default_int)))
      call global_logger%info("fragments: "//to_string(frag%n_fragments)//", atoms per fragment: "// &
                              to_string(minval(frag%n_atoms))//" to "//to_string(maxval(frag%n_atoms))// &
                              ", mean "//to_string(real(graph%n_atoms, dp)/real(frag%n_fragments, dp), "(f0.1)"))
      if (frag%n_wanted > 0) then
         call global_logger%info("size bound found for "//to_string(frag%n_wanted)//" fragments: "// &
                                 to_string(frag%max_atoms_used)//" atoms")
      else if (frag%max_atoms_used > 0) then
         call global_logger%info("size bound: "//to_string(frag%max_atoms_used)//" atoms")
      end if
      if (frag%n_molecules_cut > 0) then
         call global_logger%info("molecules cut: "//to_string(frag%n_molecules_cut)//" ("// &
                                 to_string(frag%n_molecules_exact)//" at provably lowest cost)")
         call global_logger%info("bonds cut: "//to_string(int(size(frag%cut_bonds), default_int))// &
                                 ", total cost "//to_string(real(frag%cut_cost, dp)/1000.0_dp, "(f0.1)"))
         do bond_kind = 1, N_BOND_CLASSES
            if (frag%cuts_by_class(bond_kind) == 0) cycle
            call global_logger%info("  "//bond_class_name(bond_kind)//": "//to_string(frag%cuts_by_class(bond_kind)))
         end do
      end if
      do k = 1, int(size(frag%cut_bonds), default_int)
         b = frag%cut_bonds(k)
         i = graph%bond(1, b)
         j = graph%bond(2, b)
         call global_logger%verbose("cut "//element_symbol(structure%z(i))//to_string(i - 1)//" - "// &
                                    element_symbol(structure%z(j))//to_string(j - 1)//"  "// &
                                    bond_class_name(chem%bond_class(b))//"  "// &
                                    to_string(graph%length(b), "(f0.3)")//" A  cost "// &
                                    to_string(real(chem%bond_cost(b), dp)/1000.0_dp, "(f0.2)"))
      end do
      if (frag%n_oversized > 0) then
         call global_logger%warning(to_string(frag%n_oversized)//" fragments exceed the size bound: "// &
                                    "no allowed cut makes them smaller, or keeping one cut bond per atom grew them")
      end if

      if (frag%n_wanted > 0 .and. frag%n_fragments > frag%n_wanted) then
         call global_logger%warning(to_string(frag%n_wanted)//" fragments were asked for but "// &
                                    to_string(frag%n_fragments)//" remain: molecules are grouped only "// &
                                    "when they touch, and fragments cannot outgrow the whole system")
      end if
      if (frag%n_assumed_singlet > 0) then
         call global_logger%warning(to_string(frag%n_assumed_singlet)//" fragments hold a transition metal or "// &
                                    "are O2 and were written as singlets; state otherwise with "// &
                                    "--fragment-multiplicity")
      end if

      n_charged = int(count(frag%charge /= 0), default_int)
      if (n_charged > 0) then
         line = "charged fragments: "//to_string(n_charged)//" (sum "//to_string(sum(frag%charge))//")"
         call global_logger%info(line)
      end if
      if (allocated(chem%bond_order)) call log_bond_orders(chem)
      if (frag%n_charges_computed > 0) then
         call global_logger%info(to_string(frag%n_charges_computed)//" fragment charges were taken from xTB "// &
                                 "atomic charges; the sums lie within "// &
                                 to_string(frag%worst_rounding, "(f0.2)")//" of a whole number")
      end if
      if (allocated(frag%computed_charge)) then
         do f = 1, frag%n_fragments
            if (abs(frag%computed_charge(f) - real(frag%charge(f), dp)) < 0.5_dp) cycle
            call global_logger%verbose("fragment "//to_string(f - 1)//": charge "//to_string(frag%charge(f))// &
                                       ", xTB atomic charges sum to "// &
                                       to_string(frag%computed_charge(f), "(f0.2)"))
         end do
      end if
      if (frag%n_charges_unrounded > 0) then
         call global_logger%warning(to_string(frag%n_charges_unrounded)//" fragments of unknown charge have xTB "// &
                                    "atomic charges summing too far from a whole number to be used")
      end if
      if (frag%n_charges_disputed > 0) then
         call global_logger%warning(to_string(frag%n_charges_disputed)//" fragments have a formal charge far "// &
                                    "from the sum of their xTB atomic charges; the formal one was kept")
      end if
      if (frag%charge_by_difference > 0) then
         f = frag%charge_by_difference
         call global_logger%warning("the charge of fragment "//to_string(f - 1)//" cannot be told from "// &
                                    "the geometry; "//to_string(frag%charge(f))//" is what the system charge "// &
                                    "leaves over when the others add up to "// &
                                    to_string(frag%charge_of_the_rest)//", so an error in those lands here")
      end if
      if (any(frag%multiplicity /= 1)) then
         call global_logger%warning(to_string(int(count(frag%multiplicity /= 1), default_int))// &
                                    " fragments are not singlets")
      end if
   end subroutine log_summary

end module frg_output
