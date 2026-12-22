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

      integer :: unit, ios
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
         write (unit, "(a)") '  "model": {"method": "'//settings%method//'", "basis": "'//settings%basis//'"},'
      else
         write (unit, "(a)") '  "model": {"method": "'//settings%method//'"},'
      end if
      write (unit, "(a)") '  "driver": "Energy",'
      write (unit, "(a)") '  "molecules": [{'
      write (unit, "(a)") '    "xyz": "'//settings%xyz_path//'",'
      write (unit, "(a)") '    "molecular_charge": '//to_string(settings%total_charge)//","
      n_open = int(count(frag%multiplicity /= 1), default_int)
      write (unit, "(a)") '    "molecular_multiplicity": '//to_string(1 + mod(n_open, 2))//","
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
      close (unit)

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
      if (frag%max_atoms_used > 0) then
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
                                    to_string(graph%length(b), "(f0.3)")//" A")
      end do
      if (frag%n_oversized > 0) then
         call global_logger%warning(to_string(frag%n_oversized)//" fragments exceed the size bound: "// &
                                    "the rules allow no cut that would make them smaller")
      end if

      if (frag%n_shared_caps > 0) then
         call global_logger%warning(to_string(frag%n_shared_caps)//" atoms carry more than one cut bond; "// &
                                    "their caps will sit close together where both neighbours meet")
      end if

      n_charged = int(count(frag%charge /= 0), default_int)
      if (n_charged > 0) then
         line = "charged fragments: "//to_string(n_charged)//" (sum "//to_string(sum(frag%charge))//")"
         call global_logger%info(line)
      end if
      if (frag%charge_by_difference > 0) then
         f = frag%charge_by_difference
         call global_logger%warning("the charge of fragment "//to_string(f - 1)//" cannot be told from "// &
                                    "the geometry; "//to_string(frag%charge(f))// &
                                    " is what the system charge leaves over")
      end if
      if (any(frag%multiplicity /= 1)) then
         call global_logger%warning(to_string(int(count(frag%multiplicity /= 1), default_int))// &
                                    " fragments have an odd electron count and were made doublets")
      end if
   end subroutine log_summary

end module frg_output
