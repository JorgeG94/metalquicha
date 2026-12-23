!! What the geminals of an F12 method add to the closed-shell CCSD equations
module mqc_czt_rcc_f12
   !! CCSD-F12a, CCSD-F12b and CCSD(F12*), over fixed geminal amplitudes
   !!
   !! The geminals are doubles into the space the orbital basis lacks. Their
   !! amplitudes are fixed, so all they do to the CCSD residuals is add terms
   !! that are linear in them. Most of those are the same in every iteration
   !! and are held here whole; the rest need two small intermediates and the
   !! current amplitudes.
   !!
   !! Which terms each approximation keeps is Table 3 of Kesharwani, Sylvetsky,
   !! Koehn, Tew and Martin, arXiv:1807.06058, and the labels in the comments
   !! are that table's. F12a and F12b are Adler, Knizia and Werner, J. Chem.
   !! Phys. 127, 221106 (2007); (F12*) is Haettig, Tew and Koehn, J. Chem. Phys.
   !! 132, 231102 (2010).
   use pic_types, only: dp
   use pic_blas_interfaces, only: pic_gemm, pic_dgemm_x
   implicit none
   private

   public :: rcc_f12_t
   public :: f12_variant_from_name, f12_variant_label
   public :: F12_PERTURBATIVE, F12_A, F12_B, F12_STAR

   integer, parameter :: F12_PERTURBATIVE = 1   !! (2): nothing enters the residuals
   integer, parameter :: F12_A = 2
   integer, parameter :: F12_B = 3
   integer, parameter :: F12_STAR = 4           !! (F12*), also called F12c

   type :: rcc_f12_t
      !! The geminals' part of the residuals, with their amplitudes in it
      !!
      !! Over the active occupied and the virtual orbitals. "Ladder" is
      !! `<pq|1/r12 Q12 f12|ij>`, where both electrons of the geminal meet the
      !! same Coulomb operator.
      integer :: variant = F12_STAR
      real(dp), allocatable :: coupling(:, :, :, :)
         !! (no, no, nv, nv) through the Fock matrix; for (F12*) the terms with
         !! one complementary orbital contracted as well
      real(dp), allocatable :: ladder_vv(:, :, :, :)   !! (no, no, nv, nv), as (i, j, a, b)
      real(dp), allocatable :: ladder_vo(:, :, :, :)   !! (no, no, nv, no), as (i, j, b, k) of `<kb|..|ij>`
      real(dp), allocatable :: ladder_oo(:, :, :, :)   !! (no, no, no, no), as (i, j, k, l); (F12*) only
      real(dp), allocatable :: singles(:, :)           !! (no, nv) as the residual has them
      real(dp), allocatable :: singles_energy(:, :)    !! (no, nv) as the energy has them
      real(dp), allocatable :: hole(:, :)              !! (no, no), as (i, k); (F12*) only
   contains
      procedure :: add_to_step => rcc_f12_add_to_step
      procedure :: energy => rcc_f12_energy
      procedure :: destroy => rcc_f12_destroy
   end type rcc_f12_t

contains

   pure function f12_variant_from_name(name) result(variant)
      !! `keywords.cc.f12_variant` as one of `F12_*`, or 0
      character(len=*), intent(in) :: name
      integer :: variant

      select case (trim(name))
      case ("(2)")
         variant = F12_PERTURBATIVE
      case ("f12a")
         variant = F12_A
      case ("f12b")
         variant = F12_B
      case ("f12c")
         variant = F12_STAR
      case default
         variant = 0
      end select
   end function f12_variant_from_name

   pure function f12_variant_label(variant) result(label)
      !! The method one of `F12_*` stands for, for the log
      integer, intent(in) :: variant
      character(len=:), allocatable :: label

      select case (variant)
      case (F12_PERTURBATIVE)
         label = "CCSD(2)_F12, perturbative"
      case (F12_A)
         label = "CCSD-F12a"
      case (F12_B)
         label = "CCSD-F12b"
      case (F12_STAR)
         label = "CCSD(F12*)"
      case default
         label = "unknown variant"
      end select
   end function f12_variant_label

   subroutine rcc_f12_add_to_step(this, t1, t2, eps_o, eps_v, t1n, t2n)
      !! Add the geminal terms to amplitudes already divided by the denominators
      class(rcc_f12_t), intent(in) :: this
      real(dp), intent(in) :: t1(:, :), t2(:, :, :, :)   !! What `t1n` and `t2n` were made from
      real(dp), intent(in) :: eps_o(:), eps_v(:)
      real(dp), intent(inout) :: t1n(:, :), t2n(:, :, :, :)

      real(dp), allocatable :: single(:, :), half(:, :, :, :), tau(:, :, :, :), full(:, :, :, :)
      integer :: no, nv, i, j, a, b
      logical :: star

      no = size(t1, 1)
      nv = size(t1, 2)
      star = this%variant == F12_STAR

      ! half(i, j, b, a), a contribution to be taken with both exchanges of
      ! the pair. L2.6, then the hole part of L2.4.
      allocate (half(no, no, nv, nv))
      call pic_dgemm_x("N", "N", no*no*nv, nv, no, -1.0_dp, this%ladder_vo, no*no*nv, t1, no, &
                       0.0_dp, half, no*no*nv)
      single = this%singles
      if (star) then
         call pic_gemm(this%hole, t1, single, alpha=-1.0_dp, beta=1.0_dp)   ! L1.4
         allocate (tau(no, no, nv, nv), full(no, no, nv, nv))
         !$omp parallel do default(none) shared(tau, t1, t2, no, nv) private(i, j, a, b) &
         !$omp    schedule(static)
         do b = 1, nv
            do a = 1, nv
               do j = 1, no
                  do i = 1, no
                     tau(i, j, a, b) = t2(i, j, a, b) + t1(i, a)*t1(j, b)
                  end do
               end do
            end do
         end do
         !$omp end parallel do
         ! L2.4 and L2.9
         call pic_dgemm_x("N", "N", no*no, nv*nv, no*no, 1.0_dp, this%ladder_oo, no*no, tau, &
                          no*no, 0.0_dp, full, no*no)
         call pic_dgemm_x("N", "N", no, no*nv*nv, no, 1.0_dp, this%hole, no, t2, no, &
                          0.0_dp, tau, no)
      end if

      !$omp parallel default(none) &
      !$omp    shared(this, t1n, t2n, single, half, tau, full, eps_o, eps_v, star, no, nv) &
      !$omp    private(i, j, a, b)
      !$omp do schedule(static)
      do a = 1, nv
         do i = 1, no
            t1n(i, a) = t1n(i, a) + single(i, a)/(eps_o(i) - eps_v(a))
         end do
      end do
      !$omp end do
      !$omp do schedule(static)
      do b = 1, nv
         do a = 1, nv
            do j = 1, no
               do i = 1, no
                  t2n(i, j, a, b) = t2n(i, j, a, b) &
                                    + (this%coupling(i, j, a, b) + this%ladder_vv(i, j, a, b) &
                                       + half(i, j, b, a) + half(j, i, a, b)) &
                                    /(eps_o(i) + eps_o(j) - eps_v(a) - eps_v(b))
               end do
               if (.not. star) cycle
               do i = 1, no
                  t2n(i, j, a, b) = t2n(i, j, a, b) &
                                    + (full(i, j, a, b) - tau(i, j, a, b) - tau(j, i, b, a)) &
                                    /(eps_o(i) + eps_o(j) - eps_v(a) - eps_v(b))
               end do
            end do
         end do
      end do
      !$omp end do
      !$omp end parallel
   end subroutine rcc_f12_add_to_step

   function rcc_f12_energy(this, t1, t2) result(energy)
      !! The part of the F12 energy that the conventional amplitudes carry
      !!
      !! The rest needs no amplitudes and is not included.
      class(rcc_f12_t), intent(in) :: this
      real(dp), intent(in) :: t1(:, :), t2(:, :, :, :)
      real(dp) :: energy                         !! hartree

      real(dp) :: with_ladder, x
      integer :: no, nv, i, j, a, b

      no = size(t1, 1)
      nv = size(t1, 2)
      ! F12a stops at R.1. The others add R.2, R.4 and R.7, and (F12*) has
      ! R.3 and R.5 in its own `coupling` and `singles_energy`.
      with_ladder = merge(0.0_dp, 1.0_dp, this%variant == F12_A)
      energy = 0.0_dp
      !$omp parallel do default(none) shared(this, t1, t2, with_ladder, no, nv) &
      !$omp    private(i, j, a, b, x) reduction(+:energy) schedule(static)
      do b = 1, nv
         do a = 1, nv
            do j = 1, no
               do i = 1, no
                  x = 2.0_dp*t2(i, j, a, b) - t2(j, i, a, b)
                  energy = energy + x*this%coupling(i, j, a, b)
                  x = x + 2.0_dp*t1(i, a)*t1(j, b) - t1(j, a)*t1(i, b)
                  energy = energy + with_ladder*x*this%ladder_vv(i, j, a, b)
               end do
            end do
         end do
      end do
      !$omp end parallel do
      energy = energy + with_ladder*2.0_dp*sum(t1*this%singles_energy)
   end function rcc_f12_energy

   subroutine rcc_f12_destroy(this)
      class(rcc_f12_t), intent(inout) :: this

      if (allocated(this%coupling)) deallocate (this%coupling)
      if (allocated(this%ladder_vv)) deallocate (this%ladder_vv)
      if (allocated(this%ladder_vo)) deallocate (this%ladder_vo)
      if (allocated(this%ladder_oo)) deallocate (this%ladder_oo)
      if (allocated(this%singles)) deallocate (this%singles)
      if (allocated(this%singles_energy)) deallocate (this%singles_energy)
      if (allocated(this%hole)) deallocate (this%hole)
   end subroutine rcc_f12_destroy

end module mqc_czt_rcc_f12
