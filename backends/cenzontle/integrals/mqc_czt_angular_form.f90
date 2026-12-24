!! A spherical-harmonic molecule rewritten in the Cartesian form of its shells
module mqc_czt_angular_form
   !! The Cartesian form of a shell spans its spherical functions and, from d
   !! up, more: six Cartesian d functions are the five d and one s, ten f the
   !! seven f and three p. So whatever is expanded in a spherical basis can be
   !! written exactly in the Cartesian one, and not the other way round.
   use pic_types, only: dp
   use pic_io, only: to_char
   use mqc_error, only: error_t, ERROR_VALIDATION
   use mqc_czt_integrals, only: czt_molecule_t, subshell_layout
   use mqc_czt_ao_data, only: C2S_LMAX, c2s_block
   implicit none
   private

   public :: cartesian_form

contains

   subroutine cartesian_form(mol, wide, to_wide, error)
      !! The same shells with every integral taken over Cartesian functions
      type(czt_molecule_t), intent(in) :: mol
      type(czt_molecule_t), intent(out) :: wide
         !! `mol` with `cartesian` set: the same exponents and coefficients on
         !! the same atoms, and more functions wherever there is a d shell
      real(dp), allocatable, intent(out) :: to_wide(:, :)
         !! (wide%nao, mol%nao): column `mu` is function `mu` of `mol` in the
         !! functions of `wide`, so orbitals carry over as `to_wide C`. The
         !! identity when `mol` is Cartesian already.
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: block(:, :)
      integer, allocatable :: ang(:), first(:), ncomp(:), first_wide(:)
      integer :: n_sub, k, l, m, c, ish, i, n_shell, l_max

      if (error%has_error()) return
      if (mol%necpbas > 0 .or. allocated(mol%relativistic_hcore)) then
         call error%set(ERROR_VALIDATION, "the Cartesian form of a molecule with an "// &
                        "effective core potential or an sf-X2C-1e Hamiltonian is not "// &
                        "implemented: both are held as they were built, over the "// &
                        "spherical functions.")
         return
      end if

      wide = mol
      if (mol%cartesian) then
         allocate (to_wide(mol%nao, mol%nao))
         to_wide = 0.0_dp
         do i = 1, mol%nao
            to_wide(i, i) = 1.0_dp
         end do
         return
      end if

      call subshell_layout(mol, ang, first, ncomp, n_sub)
      l_max = maxval(ang(1:n_sub))
      if (l_max > C2S_LMAX) then
         call error%set(ERROR_VALIDATION, "a shell of angular momentum "// &
                        to_char(l_max)//" has no Cartesian form here; the "// &
                        "transformation is held up to "//to_char(C2S_LMAX)//".")
         return
      end if

      wide%cartesian = .true.
      ! The fused s/p view carries offsets of its own. Without it the integrals
      ! run over the split shells, which is what an atom subset does too.
      wide%nbas_sp = 0
      if (allocated(wide%bas_sp)) deallocate (wide%bas_sp)
      if (allocated(wide%env_sp)) deallocate (wide%env_sp)
      if (allocated(wide%shell_offset_sp)) deallocate (wide%shell_offset_sp)
      if (allocated(wide%sp_split_first)) deallocate (wide%sp_split_first)

      ! Columns are laid out in shell order, so a shell's functions are those
      ! of its columns: counted off against the spherical offsets.
      allocate (first_wide(n_sub))
      wide%nao = 0
      k = 0
      do ish = 1, mol%nbas
         wide%shell_offset(ish) = wide%nao
         n_shell = 0
         do while (n_shell < mol%shell_offset(ish + 1) - mol%shell_offset(ish))
            k = k + 1
            n_shell = n_shell + ncomp(k)
            first_wide(k) = wide%nao
            wide%nao = wide%nao + (ang(k) + 1)*(ang(k) + 2)/2
         end do
      end do
      wide%shell_offset(mol%nbas + 1) = wide%nao

      allocate (to_wide(wide%nao, mol%nao))
      to_wide = 0.0_dp
      do k = 1, n_sub
         l = ang(k)
         allocate (block(2*l + 1, (l + 1)*(l + 2)/2))
         call c2s_block(l, block)
         do m = 1, 2*l + 1
            do c = 1, size(block, 2)
               to_wide(first_wide(k) + c, first(k) + m) = block(m, c)
            end do
         end do
         deallocate (block)
      end do
   end subroutine cartesian_form

end module mqc_czt_angular_form
