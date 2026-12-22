!! The orbitals of two placed fragments, and what moving one of them does
module mqc_czt_efp_orbital_pair
   !! Exchange repulsion, dispersion and charge transfer all see a pair of
   !! fragments through the overlap and the kinetic energy between orbitals of
   !! one and orbitals of the other, though not the same orbitals. The integrals
   !! over the basis, and their derivatives, are made once a pair here
   !! (`ao_pair_t`) and projected on each set of orbitals (`orbital_pair_t`).
   !!
   !! **Only the first fragment is moved.** The energy of a pair does not change
   !! when both move together, so what the second feels follows from the first.
   !!
   !! Everything is `dE/dx`, not a force. A turn is about the point the moved
   !! fragment's translation puts its potential's origin at.
   use pic_types, only: dp
   use mqc_error, only: error_t
   use mqc_math_utils, only: cross_product
   use mqc_czt_integrals, only: czt_molecule_t
   use mqc_czt_gradient, only: one_electron_deriv, DERIV_OVLP, DERIV_KIN
   use mqc_czt_efp_read, only: efp_fragment_t
   use mqc_czt_efp_pair, only: two_fragment_molecule
   use mqc_czt_efp_rotate, only: turned_coefficients
   implicit none
   private

   public :: pull_t
   public :: ao_pair_t
   public :: orbital_pair_t
   public :: build_ao_pair
   public :: project_pair
   public :: matrix_pull

   type :: pull_t
      !! What a moved fragment feels
      real(dp) :: shift(3) = 0.0_dp    !! `dE/dX`, Hartree/Bohr
      real(dp) :: turn(3) = 0.0_dp     !! `dE/dw`, Hartree/radian
      real(dp) :: origin(3) = 0.0_dp   !! The point turned about, Bohr
   contains
      procedure :: add_at => pull_add_at
   end type pull_t

   type :: ao_pair_t
      !! Two fragments' basis functions, the first's before the second's
      type(czt_molecule_t) :: mol
      integer :: n_a = 0                              !! Functions of the first
      real(dp), allocatable :: s(:, :), t(:, :)       !! (nao, nao)
      real(dp), allocatable :: ds(:, :, :), dt(:, :, :)
         !! (nao, nao, 3), moving the function of the first index
      real(dp), allocatable :: arm(:, :)
         !! (3, nao), each function's atom from its own fragment's origin
   contains
      procedure :: destroy => ao_pair_destroy
   end type ao_pair_t

   type :: orbital_pair_t
      !! One set of orbitals of each fragment, and the integrals between them
      real(dp), allocatable :: s(:, :), t(:, :)       !! (n_orbitals_a, n_orbitals_b)
      real(dp), allocatable :: orbitals_a(:, :)
         !! (n_a, n_orbitals_a), over the first fragment's own functions
      real(dp), allocatable :: turned_a(:, :, :)
         !! (n_a, n_orbitals_a, 3), `d orbitals_a / dw`
      real(dp), allocatable :: s_half(:, :), t_half(:, :)
         !! (n_a, n_orbitals_b), the functions of `a` against the orbitals of `b`
      real(dp), allocatable :: ds_half(:, :, :), dt_half(:, :, :)
         !! (n_a, n_orbitals_b, 3), the same with each function moved
      real(dp), allocatable :: arm(:, :)              !! (3, n_a)
   end type orbital_pair_t

contains

   pure subroutine pull_add_at(self, point, slope)
      !! Add an energy's derivative with respect to a point that `a` carries
      class(pull_t), intent(inout) :: self
      real(dp), intent(in) :: point(3), slope(3)

      self%shift = self%shift + slope
      self%turn = self%turn + cross_product(point - self%origin, slope)
   end subroutine pull_add_at

   subroutine ao_pair_destroy(self)
      class(ao_pair_t), intent(inout) :: self

      call self%mol%destroy()
      if (allocated(self%s)) deallocate (self%s, self%t, self%ds, self%dt, self%arm)
      self%n_a = 0
   end subroutine ao_pair_destroy

   subroutine build_ao_pair(frag_a, frag_b, offset_a, offset_b, ao, error)
      !! The integrals between two fragments' basis functions
      type(efp_fragment_t), intent(in) :: frag_a, frag_b
      real(dp), intent(in) :: offset_a(3), offset_b(3)   !! Bohr
      type(ao_pair_t), intent(out) :: ao
      type(error_t), intent(inout) :: error

      integer :: mu

      call two_fragment_molecule(frag_a, frag_b, offset_a, offset_b, ao%mol, ao%n_a, error)
      if (error%has_error()) return
      call ao%mol%overlap(ao%s)
      call ao%mol%kinetic(ao%t)
      ! The integral differentiates the function in the electron's coordinate,
      ! which is minus moving its centre.
      call one_electron_deriv(ao%mol, ao%ds, DERIV_OVLP)
      call one_electron_deriv(ao%mol, ao%dt, DERIV_KIN)
      ao%ds = -ao%ds
      ao%dt = -ao%dt

      allocate (ao%arm(3, ao%mol%nao))
      mu = 0
      call add_arms(frag_a)
      call add_arms(frag_b)

   contains

      subroutine add_arms(frag)
         !! The basis lists its functions atom by atom, shell by shell
         type(efp_fragment_t), intent(in) :: frag

         integer :: at, sh, dim

         do at = 1, frag%n_atoms
            do sh = 1, frag%n_shells
               if (frag%shell_atom(sh) /= at) cycle
               dim = (frag%shell_l(sh) + 1)*(frag%shell_l(sh) + 2)/2
               ao%arm(:, mu + 1:mu + dim) = spread(frag%points(:, at), 2, dim)
               mu = mu + dim
            end do
         end do
      end subroutine add_arms

   end subroutine build_ao_pair

   subroutine project_pair(ao, orbitals_a, orbitals_b, pair, error)
      !! Put one set of orbitals of each fragment into the integrals
      type(ao_pair_t), intent(in) :: ao
      real(dp), intent(in) :: orbitals_a(:, :), orbitals_b(:, :)
         !! (nao, n), zero on the other fragment's functions
      type(orbital_pair_t), intent(out) :: pair
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: turned(:, :, :)
      integer :: n_a

      n_a = ao%n_a
      call turned_coefficients(ao%mol, orbitals_a, turned, error)
      if (error%has_error()) return
      pair%orbitals_a = orbitals_a(1:n_a, :)
      pair%turned_a = turned(1:n_a, :, :)
      pair%arm = ao%arm(:, 1:n_a)
      call halves(ao%s, ao%ds, pair%s_half, pair%ds_half)
      call halves(ao%t, ao%dt, pair%t_half, pair%dt_half)
      pair%s = matmul(transpose(pair%orbitals_a), pair%s_half)
      pair%t = matmul(transpose(pair%orbitals_a), pair%t_half)

   contains

      subroutine halves(matrix, slopes, half, dhalf)
         !! The off-diagonal block, with `b`'s orbitals put in
         real(dp), intent(in) :: matrix(:, :), slopes(:, :, :)
         real(dp), allocatable, intent(out) :: half(:, :), dhalf(:, :, :)

         integer :: x

         half = matmul(matrix(1:n_a, n_a + 1:), orbitals_b(n_a + 1:, :))
         allocate (dhalf(n_a, size(orbitals_b, 2), 3))
         do x = 1, 3
            dhalf(:, :, x) = matmul(slopes(1:n_a, n_a + 1:, x), orbitals_b(n_a + 1:, :))
         end do
      end subroutine halves

   end subroutine project_pair

   subroutine matrix_pull(pair, weight, half, dhalf, pull)
      !! What `a` feels through one of the matrices, given `dE/d(matrix)`
      !!
      !! `M_ij = C_a^T <mu|O|j>`. Moving `a` moves its functions, which is a
      !! force on each at its atom; turning it also turns `C_a`.
      type(orbital_pair_t), intent(in) :: pair
      real(dp), intent(in) :: weight(:, :)      !! (n_orbitals_a, n_orbitals_b)
      real(dp), intent(in) :: half(:, :)        !! `s_half` or `t_half`
      real(dp), intent(in) :: dhalf(:, :, :)    !! Its derivative, to match
      type(pull_t), intent(inout) :: pull

      real(dp) :: back(size(half, 1), size(half, 2)), slope(3)
      integer :: mu, x

      back = matmul(pair%orbitals_a, weight)
      do mu = 1, size(half, 1)
         slope = [(dot_product(back(mu, :), dhalf(mu, :, x)), x=1, 3)]
         pull%shift = pull%shift + slope
         pull%turn = pull%turn + cross_product(pair%arm(:, mu), slope)
      end do
      do x = 1, 3
         pull%turn(x) = pull%turn(x) + sum(matmul(pair%turned_a(:, :, x), weight)*half)
      end do
   end subroutine matrix_pull

end module mqc_czt_efp_orbital_pair
