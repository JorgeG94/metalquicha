!! Command line entry point of the fragmenter.
program mqc_fragmenter
   !! Read a geometry, fragment it, write a metalquicha deck.
   use pic_types, only: dp, default_int
   use pic_error, only: error_t, ERROR_PARSE
   use pic_cli, only: cli_t
   use pic_logger, only: global_logger, verbose_level
   use pic_string_type, only: string_type, char
   use frg_structure, only: structure_t, read_xyz
   use frg_bonding, only: bond_graph_t, chemistry_t, build_bond_graph, assign_chemistry
   use frg_fragmenter, only: options_t, fragmentation_t, fragment_structure
   use frg_output, only: deck_settings_t, write_deck, log_summary, log_formal_charges
   implicit none

   type(cli_t) :: cli
   type(error_t) :: err
   type(string_type) :: text
   type(structure_t) :: structure
   type(bond_graph_t) :: graph
   type(chemistry_t) :: chem
   type(options_t) :: options
   type(fragmentation_t) :: frag
   type(deck_settings_t) :: settings
   character(len=:), allocatable :: xyz_path, deck_path
   real(dp) :: bond_scale

   call cli%set_program("mqc-fragmenter", "Fragment a structure and write a metalquicha deck")
   call cli%add_positional("structure", "Geometry to fragment, an xyz file", required=.true.)
   call cli%add_option("output", "Deck to write", short="o", default="fragments.json")
   call cli%add_option("max-atoms", "Largest fragment in atoms; 0 cuts no covalent bond", short="m", default="0")
   call cli%add_option("fragments", "Wanted number of fragments, instead of --max-atoms", short="n", default="0")
   call cli%add_option("group-atoms", "Merge whole neighbouring molecules up to this many atoms", &
                       short="g", default="0")
   call cli%add_option("charge", "Charge of the whole system", short="c", default="0")
   call cli%add_option("fragment-charge", "Stated charges, as atom:charge[,atom:charge...] with 0-based atoms", &
                       default="")
   call cli%add_option("fragment-multiplicity", "Stated multiplicities, as atom:multiplicity[,...]", default="")
   call cli%add_option("bond-scale", "Bonded below this multiple of the summed covalent radii", default="1.25")
   call cli%add_option("contact-cutoff", "Molecules closer than this, in Angstrom, are neighbours", default="4.0")
   call cli%add_option("method", "model.method written to the deck", default="gfn2")
   call cli%add_option("basis", "model.basis written to the deck", default="")
   call cli%add_option("level", "Order of the many-body expansion written to the deck", default="2")
   call cli%add_flag("afo", "Write the deck for adjusted frozen orbitals (FMO) and not hydrogen caps")
   call cli%add_option("embedding", "With --afo, the field: exact, ptc or none", default="exact")
   call cli%add_flag("allow-polar-cuts", "Also cut sp3 C-N, C-O and C-S bonds, at a higher cost")
   call cli%add_flag("allow-open-shell", "Make a fragment with an odd electron count a doublet; "// &
                     "a radical may need --fragment-charge too")
   call cli%add_flag("verbose", "List every bond cut", short="v")
   call cli%parse(err)
   if (cli%help_requested()) then
      write (*, "(a)") cli%help_text()
      stop 0
   end if
   if (err%has_error()) call fail()

   call cli%get("structure", text, err)
   xyz_path = char(text)
   call cli%get("output", text, err)
   deck_path = char(text)
   call cli%get("max-atoms", options%max_atoms, err)
   call cli%get("fragments", options%n_fragments, err)
   call cli%get("group-atoms", options%group_atoms, err)
   call cli%get("charge", options%total_charge, err)
   call cli%get("bond-scale", bond_scale, err)
   call cli%get("contact-cutoff", options%contact_cutoff, err)
   call cli%get("method", text, err)
   settings%method = char(text)
   call cli%get("basis", text, err)
   settings%basis = char(text)
   call cli%get("level", settings%level, err)
   call cli%get("fragment-charge", text, err)
   call parse_pairs("--fragment-charge", char(text), options%charge_atoms, options%charge_values, err)
   call cli%get("fragment-multiplicity", text, err)
   call parse_pairs("--fragment-multiplicity", char(text), options%multiplicity_atoms, &
                    options%multiplicity_values, err)
   if (err%has_error()) call fail()
   if (options%max_atoms < 0 .or. options%n_fragments < 0 .or. options%group_atoms < 0 .or. &
       settings%level < 1 .or. options%contact_cutoff <= 0.0_dp .or. bond_scale <= 0.0_dp) then
      call err%set(ERROR_PARSE, "--max-atoms, --fragments and --group-atoms must not be negative, and "// &
                   "--level, --contact-cutoff and --bond-scale must be positive")
      call fail()
   end if
   if (plain(xyz_path) == plain(deck_path)) then
      call err%set(ERROR_PARSE, "the deck would overwrite the geometry '"//xyz_path//"'")
      call fail()
   end if
   settings%xyz_path = path_from_deck(plain(xyz_path), plain(deck_path), err)
   if (err%has_error()) call fail()
   options%allow_open_shell = cli%is_set("allow-open-shell")
   options%frozen_orbitals = cli%is_set("afo")
   call cli%get("embedding", text, err)
   settings%embedding = char(text)
   if (options%frozen_orbitals) then
      ! Frozen orbitals are built by the ab initio engine; xTB has none.
      if (cli%occurrences("method") == 0) then
         settings%method = "hf"
         if (cli%occurrences("basis") == 0) settings%basis = "sto-3g"
      else if (index(settings%method, "gfn") > 0 .or. index(settings%method, "xtb") > 0) then
         call err%set(ERROR_PARSE, "--afo needs an ab initio method; '"//settings%method//"' is tight binding")
         call fail()
      end if
      if (.not. any(settings%embedding == [character(len=5) :: "exact", "ptc", "none"])) then
         call err%set(ERROR_PARSE, "--embedding is exact, ptc or none, not '"//settings%embedding//"'")
         call fail()
      end if
   end if
   if (cli%is_set("verbose")) call global_logger%configure(verbose_level)

   call read_xyz(xyz_path, structure, err)
   if (err%has_error()) call fail()
   call build_bond_graph(structure, bond_scale, graph, err)
   if (err%has_error()) call fail()
   call assign_chemistry(structure, graph, cli%is_set("allow-polar-cuts"), chem, options%frozen_orbitals)
   call log_formal_charges(structure, graph, chem)
   call fragment_structure(structure, graph, chem, options, frag, err)
   if (err%has_error()) call fail()

   settings%total_charge = options%total_charge

   call log_summary(structure, graph, chem, frag)
   call write_deck(deck_path, settings, graph, frag, err)
   if (err%has_error()) call fail()
   call global_logger%info("wrote "//deck_path)

contains

   subroutine parse_pairs(option, spec, atoms, values, error)
      !! Read `atom:value[,atom:value...]`, atoms 0-based, into 1-based atoms and their values.
      character(len=*), intent(in) :: option
         !! Name of the option, for the error message
      character(len=*), intent(in) :: spec
      integer(default_int), allocatable, intent(out) :: atoms(:), values(:)
      type(error_t), intent(inout) :: error
      integer(default_int) :: n, k, first, comma, colon, ios_atom, ios_value

      n = 0
      if (len_trim(spec) > 0) n = 1 + int(count([(spec(k:k) == ",", k=1, len(spec))]), default_int)
      allocate (atoms(n), values(n))
      first = 1
      do k = 1, n
         comma = int(index(spec(first:), ","), default_int)
         if (comma == 0) comma = len(spec) - first + 2
         colon = int(index(spec(first:first + comma - 2), ":"), default_int)
         ios_atom = 1
         ios_value = 1
         if (colon > 1) then
            read (spec(first:first + colon - 2), *, iostat=ios_atom) atoms(k)
            read (spec(first + colon:first + comma - 2), *, iostat=ios_value) values(k)
         end if
         if (ios_atom /= 0 .or. ios_value /= 0) then
            call error%set(ERROR_PARSE, option//" wants atom:value pairs, got '"//spec//"'")
            return
         end if
         atoms(k) = atoms(k) + 1
         first = first + comma
      end do
   end subroutine parse_pairs

   pure function plain(path) result(cleaned)
      !! `path` without any leading `./`.
      character(len=*), intent(in) :: path
      character(len=:), allocatable :: cleaned

      cleaned = path
      do while (len(cleaned) > 2)
         if (cleaned(1:2) /= "./") exit
         cleaned = cleaned(3:)
      end do
   end function plain

   function path_from_deck(xyz, deck, error) result(path)
      !! How the deck must name the geometry, which it resolves relative to itself.
      character(len=*), intent(in) :: xyz, deck
      type(error_t), intent(inout) :: error
      character(len=:), allocatable :: path
      integer(default_int) :: xyz_slash, deck_slash, k

      path = xyz
      if (xyz(1:1) == "/") return
      xyz_slash = int(index(xyz, "/", back=.true.), default_int)
      deck_slash = int(index(deck, "/", back=.true.), default_int)
      ! Beside each other: the file name alone.
      if (xyz(1:xyz_slash) == deck(1:deck_slash)) then
         path = xyz(xyz_slash + 1:)
         return
      end if
      ! Otherwise climb out of the deck's directory, which only works when
      ! that directory is a plain path below the working directory.
      if (deck(1:1) == "/" .or. index("/"//deck(1:deck_slash), "/../") > 0) then
         call error%set(ERROR_PARSE, "the deck is written outside the working directory; "// &
                        "give the geometry as an absolute path so the deck can name it")
         return
      end if
      do k = 1, deck_slash
         if (deck(k:k) == "/") path = "../"//path
      end do
   end function path_from_deck

   subroutine fail()
      !! Report the error and stop with a failing status.
      call global_logger%error(err%get_message())
      stop 1
   end subroutine fail

end program mqc_fragmenter
