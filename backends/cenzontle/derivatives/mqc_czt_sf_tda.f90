!! Collinear spin-flip Tamm-Dancoff excitations out of a high-spin reference
module mqc_czt_sf_tda
   !! Spin-flip TDA: the `M_S - 1` states of a high-spin unrestricted reference
   !!
   !! Shao, Head-Gordon and Krylov, J. Chem. Phys. 118, 4807 (2003). The
   !! reference is the high-spin determinant -- a triplet, for two unpaired
   !! electrons -- and an excitation moves one electron from an occupied
   !! *alpha* orbital to a virtual *beta* one. The closed-shell configuration,
   !! the open-shell ones and the doubly excited one of a diradical are all
   !! one such flip away, so they come out on the same footing.
   !!
   !! **The operator.** Over the alpha-occupied (`i`, `j`) to beta-virtual
   !! (`a`, `b`) rectangle,
   !!
   !!     A_{ia,jb} = delta_ij delta_ab (e^b_a - e^a_i) - c_x (ij|ab)
   !!
   !! and nothing else. There is no Coulomb term, because the transition
   !! density `i(alpha) a(beta)` has no charge, and in the *collinear*
   !! approximation used here there is no exchange-correlation kernel either:
   !! a functional of the two spin densities has no second derivative coupling
   !! an alpha-to-beta rotation to another. What couples the excitations is
   !! exact exchange alone, at the fraction `c_x` the reference kept -- which
   !! is why a pure functional returns bare orbital-energy differences, and
   !! why functionals with about half exact exchange are the usual choice. A
   !! range-separated hybrid adds its attenuated exchange in the same place.
   !!
   !! **The exchange build takes a density that is neither symmetric nor
   !! antisymmetric.** `T = C^a_occ X C^b_vir^T` has an alpha index and a beta
   !! one. The integral-direct build takes symmetric or antisymmetric
   !! matrices, so `T` goes in as its two parts and the two results are added:
   !! `-K[T]/2 = G_sym[(T + T^T)/2] + G_anti[(T - T^T)/2]`, exchange being
   !! linear. `test_mqc_czt_sf_tda` holds the product to the matrix written out
   !! from four-index integrals, which is what fixes the orientation of `T`
   !! and the sign of the antisymmetric half.
   !!
   !! **`<S^2>` is not optional.** A single flip does not reach every
   !! determinant a spin eigenfunction needs, so some roots are singlets, one
   !! is the `M_S - 1` component of the reference's own multiplet, and others
   !! are mixtures with `<S^2>` near one that describe no physical state.
   !! `sf_spin_square` gives the expectation value for each root; a caller
   !! that reports energies without it is reporting states it cannot name.
   use pic_types, only: dp
   use pic_io, only: to_char
   use pic_blas_interfaces, only: pic_gemm
   use mqc_error, only: error_t, ERROR_VALIDATION, ERROR_GENERIC
   use mqc_calculation_defaults, only: DEFAULT_RESPONSE_BATCH, DEFAULT_EXCITED_TOL
   use mqc_czt_integrals, only: czt_molecule_t
   use mqc_czt_direct, only: schwarz_bounds
   use mqc_czt_response_product, only: response_mean_field
   use mqc_davidson, only: davidson_flat, sigma_operator_t
   implicit none
   private

   public :: sf_tda_operator_t
   public :: build_sf_tda_operator
   public :: sf_tda_dense_matrix
   public :: sf_spin_square
   public :: spin_flip_excitations

   integer, parameter :: EXTRA_GUESSES = 8
      !! Starting vectors beyond the roots asked for. The lowest roots of this
      !! operator are not the lowest diagonal elements: exchange pushes the
      !! flips within the open shell well below their orbital-energy gaps.

   type, extends(sigma_operator_t) :: sf_tda_operator_t
      !! The spin-flip `A` as something `mqc_davidson` will multiply by
      !!
      !! A trial vector is the `(n_vir_b, n_occ_a)` rectangle flattened,
      !! virtual fastest. The molecule is a pointer because it outlives the
      !! solve and is not cheap to copy; its target has to outlive this.
      type(czt_molecule_t), pointer :: mol => null()
      real(dp), allocatable :: c_occ_a(:, :)   !! (n_ao, n_occ_a) alpha occupied
      real(dp), allocatable :: c_vir_b(:, :)   !! (n_ao, n_vir_b) beta virtual
      real(dp), allocatable :: gaps(:, :)      !! (n_vir_b, n_occ_a), `e^b_a - e^a_i`
      real(dp), allocatable :: zero_h(:, :)    !! (n_ao, n_ao) of zeros
      real(dp), allocatable :: bounds(:, :)    !! Schwarz bounds
      real(dp) :: k_scale = 1.0_dp
         !! Exact exchange the reference kept: one for Hartree-Fock, the
         !! mixing fraction for a hybrid, zero for a pure functional.
      real(dp) :: rs_k_lr = 0.0_dp
      real(dp) :: rs_omega = 0.0_dp
         !! A range-separated functional's attenuated second exchange pass.
      integer :: n_occ_a = 0
      integer :: n_vir_b = 0
      integer :: batch = DEFAULT_RESPONSE_BATCH
         !! Trial vectors sharing one pass over the integrals.
      integer :: n_products = 0
         !! Applications of the operator to one trial vector.
   contains
      procedure :: apply => sf_apply
      procedure :: apply_many => sf_apply_many
      procedure :: length => sf_length
      procedure :: diagonal => sf_diagonal
      procedure :: has_exchange => sf_has_exchange
      procedure :: destroy => sf_destroy
   end type sf_tda_operator_t

contains

   pure function sf_length(this) result(n)
      !! How long a trial vector is: `n_occ_a * n_vir_b`
      class(sf_tda_operator_t), intent(in) :: this
      integer :: n

      n = this%n_occ_a*this%n_vir_b
   end function sf_length

   pure function sf_has_exchange(this) result(yes)
      !! Whether anything couples the excitations at all
      class(sf_tda_operator_t), intent(in) :: this
      logical :: yes

      yes = this%k_scale /= 0.0_dp .or. (this%rs_k_lr /= 0.0_dp .and. this%rs_omega > 0.0_dp)
   end function sf_has_exchange

   function sf_diagonal(this) result(diag)
      !! The orbital-energy differences, as the preconditioner
      !!
      !! Not the operator's true diagonal, which also carries `-c_x (ii|aa)`:
      !! the gaps are what the unrestricted operators precondition with too,
      !! and the exchange element would cost a pass over the integrals.
      class(sf_tda_operator_t), intent(in) :: this
      real(dp), allocatable :: diag(:)

      diag = reshape(this%gaps, [this%length()])
   end function sf_diagonal

   subroutine sf_destroy(this)
      !! Release the arrays and forget the molecule
      class(sf_tda_operator_t), intent(inout) :: this

      if (allocated(this%c_occ_a)) deallocate (this%c_occ_a)
      if (allocated(this%c_vir_b)) deallocate (this%c_vir_b)
      if (allocated(this%gaps)) deallocate (this%gaps)
      if (allocated(this%zero_h)) deallocate (this%zero_h)
      if (allocated(this%bounds)) deallocate (this%bounds)
      this%mol => null()
      this%n_occ_a = 0
      this%n_vir_b = 0
   end subroutine sf_destroy

   subroutine build_sf_tda_operator(mol, orbitals_a, energies_a, n_occ_a, orbitals_b, &
                                    energies_b, n_occ_b, operator, error, k_scale, &
                                    rs_k_lr, rs_omega, bounds, batch)
      !! Set the spin-flip operator up over an unrestricted reference
      type(czt_molecule_t), target, intent(in) :: mol
      real(dp), intent(in) :: orbitals_a(:, :), orbitals_b(:, :)   !! (n_ao, n_mo)
      real(dp), intent(in) :: energies_a(:), energies_b(:)         !! (n_mo), Hartree
      integer, intent(in) :: n_occ_a, n_occ_b
      type(sf_tda_operator_t), intent(out) :: operator
      type(error_t), intent(inout) :: error
      real(dp), intent(in), optional :: k_scale
         !! Exact-exchange fraction of the reference. One when absent, which
         !! is Hartree-Fock.
      real(dp), intent(in), optional :: rs_k_lr, rs_omega
         !! A range-separated hybrid's long-range fraction and attenuation.
      real(dp), intent(in), optional :: bounds(:, :)
         !! Schwarz bounds the caller already holds; computed when absent.
      integer, intent(in), optional :: batch

      integer :: n_ao, i, a

      if (error%has_error()) return
      n_ao = size(orbitals_a, 1)
      if (n_occ_a <= n_occ_b) then
         call error%set(ERROR_VALIDATION, "spin-flip excitations need a high-spin "// &
                        "reference: "//to_char(n_occ_a)//" alpha and "// &
                        to_char(n_occ_b)//" beta electrons leave no alpha electron "// &
                        "to flip into an orbital beta does not already fill")
         return
      end if
      if (n_occ_a < 1 .or. n_occ_b >= size(orbitals_b, 2)) then
         call error%set(ERROR_VALIDATION, "spin-flip excitations need an occupied "// &
                        "alpha orbital and a virtual beta one, and this reference "// &
                        "has not both")
         return
      end if

      operator%mol => mol
      operator%n_occ_a = n_occ_a
      operator%n_vir_b = size(orbitals_b, 2) - n_occ_b
      operator%c_occ_a = orbitals_a(:, 1:n_occ_a)
      operator%c_vir_b = orbitals_b(:, n_occ_b + 1:)
      allocate (operator%gaps(operator%n_vir_b, n_occ_a))
      do i = 1, n_occ_a
         do a = 1, operator%n_vir_b
            operator%gaps(a, i) = energies_b(n_occ_b + a) - energies_a(i)
         end do
      end do
      allocate (operator%zero_h(n_ao, n_ao))
      operator%zero_h = 0.0_dp
      if (present(k_scale)) operator%k_scale = k_scale
      if (present(rs_k_lr)) operator%rs_k_lr = rs_k_lr
      if (present(rs_omega)) operator%rs_omega = rs_omega
      if (present(batch)) then
         if (batch > 0) operator%batch = batch
      end if
      if (present(bounds)) then
         operator%bounds = bounds
      else if (operator%has_exchange()) then
         call schwarz_bounds(mol, operator%bounds, error)
      end if
   end subroutine build_sf_tda_operator

   subroutine sf_apply_many(this, vectors, images, error)
      !! `A` on a block of trial vectors, sharing each pass over the integrals
      class(sf_tda_operator_t), intent(inout) :: this
      real(dp), intent(in) :: vectors(:, :)   !! (n_ov, n_vectors)
      real(dp), intent(out) :: images(:, :)   !! (n_ov, n_vectors)
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: sym(:, :, :), anti(:, :, :), g_sym(:, :, :), g_anti(:, :, :)
      real(dp), allocatable :: t(:, :), half(:, :), u(:, :), w(:, :), ku(:, :)
      integer :: n_ov, n_vec, n_ao, width, first, last, nw, m

      if (error%has_error()) return
      n_ov = this%length()
      n_vec = size(vectors, 2)
      if (n_ov < 1 .or. .not. associated(this%mol)) then
         call error%set(ERROR_VALIDATION, "the spin-flip operator was applied before "// &
                        "it was given a reference to apply itself over")
         images = 0.0_dp
         return
      end if
      if (size(vectors, 1) /= n_ov .or. size(images, 1) /= n_ov) then
         call error%set(ERROR_VALIDATION, "a trial vector handed to the spin-flip "// &
                        "operator is not the length of the alpha-occupied to "// &
                        "beta-virtual block")
         images = 0.0_dp
         return
      end if

      ! No exact exchange, no coupling: the operator is its own gaps.
      if (.not. this%has_exchange()) then
         do m = 1, n_vec
            images(:, m) = reshape(this%gaps, [n_ov])*vectors(:, m)
         end do
         this%n_products = this%n_products + n_vec
         return
      end if

      n_ao = size(this%c_occ_a, 1)
      width = min(max(this%batch, 1), n_vec)
      allocate (sym(n_ao, n_ao, width), anti(n_ao, n_ao, width))
      allocate (t(n_ao, n_ao), half(n_ao, this%n_vir_b), u(this%n_vir_b, this%n_occ_a))
      allocate (w(n_ao, n_ao), ku(this%n_vir_b, this%n_occ_a))

      do first = 1, n_vec, width
         last = min(first + width - 1, n_vec)
         nw = last - first + 1
         do m = 1, nw
            ! T(mu, nu) = sum_ia C^a(mu, i) X(i, a) C^b(nu, a), alpha index first
            u = reshape(vectors(:, first + m - 1), [this%n_vir_b, this%n_occ_a])
            call pic_gemm(this%c_occ_a, u, half, transb="T")
            call pic_gemm(half, this%c_vir_b, t, transb="T")
            sym(:, :, m) = 0.5_dp*(t + transpose(t))
            anti(:, :, m) = 0.5_dp*(t - transpose(t))
         end do

         ! Exchange only on both halves: `triplet` drops the Coulomb term of
         ! the symmetric build, and the antisymmetric build never has one.
         ! Each returns `-K/2` at the reference's exchange fraction.
         call response_mean_field(this%mol, sym(:, :, 1:nw), this%zero_h, g_sym, error, &
                                  bounds=this%bounds, k_scale=this%k_scale, &
                                  rs_k_lr=this%rs_k_lr, rs_omega=this%rs_omega, &
                                  triplet=.true.)
         if (error%has_error()) exit
         call response_mean_field(this%mol, anti(:, :, 1:nw), this%zero_h, g_anti, error, &
                                  minus=.true., bounds=this%bounds, k_scale=this%k_scale, &
                                  rs_k_lr=this%rs_k_lr, rs_omega=this%rs_omega)
         if (error%has_error()) exit

         do m = 1, nw
            ! -c_x K[T] = 2 (G_sym + G_anti), then into the (beta virtual,
            ! alpha occupied) rectangle
            w = 2.0_dp*(g_sym(:, :, m) + g_anti(:, :, m))
            call pic_gemm(w, this%c_vir_b, half)
            call pic_gemm(half, this%c_occ_a, ku, transa="T")
            u = reshape(vectors(:, first + m - 1), [this%n_vir_b, this%n_occ_a])
            images(:, first + m - 1) = reshape(this%gaps*u + ku, [n_ov])
         end do
         this%n_products = this%n_products + nw
         deallocate (g_sym, g_anti)
      end do

      if (error%has_error()) images = 0.0_dp
      deallocate (sym, anti, t, half, u, w, ku)
   end subroutine sf_apply_many

   subroutine sf_apply(this, vector, image, error)
      !! `A` on one trial vector
      class(sf_tda_operator_t), intent(inout) :: this
      real(dp), intent(in) :: vector(:)
      real(dp), intent(out) :: image(:)
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: block_in(:, :), block_out(:, :)

      allocate (block_in(size(vector), 1), block_out(size(image), 1))
      block_in(:, 1) = vector
      call this%apply_many(block_in, block_out, error)
      image = block_out(:, 1)
      deallocate (block_in, block_out)
   end subroutine sf_apply

   subroutine sf_tda_dense_matrix(operator, a, error)
      !! The whole matrix, one column per unit vector, for tests and tiny cases
      type(sf_tda_operator_t), intent(inout) :: operator
      real(dp), allocatable, intent(out) :: a(:, :)   !! (n_ov, n_ov)
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: unit(:, :)
      integer :: n, k

      if (error%has_error()) return
      n = operator%length()
      allocate (unit(n, n), a(n, n))
      unit = 0.0_dp
      do k = 1, n
         unit(k, k) = 1.0_dp
      end do
      call operator%apply_many(unit, a, error)
      deallocate (unit)
   end subroutine sf_tda_dense_matrix

   subroutine sf_spin_square(orbitals_a, n_occ_a, orbitals_b, n_occ_b, overlap, x, s2)
      !! `<S^2>` of each spin-flip state
      !!
      !! For `|Psi> = sum_ia X_ia b+_a a_i |0>` with `X` normalised, and
      !! `O = C_a^T S C_b` the overlap of the alpha orbitals with the beta
      !! ones, cut into its occupied and virtual blocks,
      !!
      !!     <S^2> = M (M + 1) + (sum_ia O_ia X_ia)^2 + |X O_vv^T|^2
      !!             + |O_oo^T X|^2 + |O_vo|^2
      !!
      !! where `M = (n_a - n_b)/2 - 1` is the state's `M_S` and the norms are
      !! Frobenius ones. It is `M(M+1) + |S_+ Psi|^2` with `S_+ Psi` written
      !! out: the four terms are its components on the reference, on the alpha
      !! single excitations, on the beta ones, and on the doubles. The last is
      !! the reference's own contamination and does not depend on the state.
      real(dp), intent(in) :: orbitals_a(:, :), orbitals_b(:, :)   !! (n_ao, n_mo)
      integer, intent(in) :: n_occ_a, n_occ_b
      real(dp), intent(in) :: overlap(:, :)   !! (n_ao, n_ao)
      real(dp), intent(in) :: x(:, :)
         !! (n_vir_b*n_occ_a, n_states), virtual fastest, each column normalised
      real(dp), allocatable, intent(out) :: s2(:)   !! (n_states)

      real(dp), allocatable :: sc(:, :), o(:, :), u(:, :), xv(:, :), ox(:, :)
      real(dp) :: ms, reference_term
      integer :: n_ao, n_mo_a, n_mo_b, n_vir_a, n_vir_b, k

      n_ao = size(orbitals_a, 1)
      n_mo_a = size(orbitals_a, 2)
      n_mo_b = size(orbitals_b, 2)
      n_vir_a = n_mo_a - n_occ_a
      n_vir_b = n_mo_b - n_occ_b
      allocate (sc(n_ao, n_mo_b), o(n_mo_a, n_mo_b))
      call pic_gemm(overlap, orbitals_b, sc)
      call pic_gemm(orbitals_a, sc, o, transa="T")

      ms = 0.5_dp*real(n_occ_a - n_occ_b, dp) - 1.0_dp
      reference_term = sum(o(n_occ_a + 1:, 1:n_occ_b)**2)
      allocate (s2(size(x, 2)), u(n_vir_b, n_occ_a))
      allocate (xv(n_vir_a, n_occ_a), ox(n_vir_b, n_occ_b))
      do k = 1, size(x, 2)
         u = reshape(x(:, k), [n_vir_b, n_occ_a])
         ! sum_a O(c, a) X(i, a) over alpha virtuals c, and
         ! sum_i O(i, k) X(i, a) over beta occupied k
         xv = matmul(o(n_occ_a + 1:, n_occ_b + 1:), u)
         ox = matmul(u, o(1:n_occ_a, 1:n_occ_b))
         s2(k) = ms*(ms + 1.0_dp) + sum(transpose(o(1:n_occ_a, n_occ_b + 1:))*u)**2 &
                 + sum(xv**2) + sum(ox**2) + reference_term
      end do
      deallocate (sc, o, u, xv, ox)
   end subroutine sf_spin_square

   subroutine spin_flip_excitations(mol, orbitals_a, energies_a, n_occ_a, orbitals_b, &
                                    energies_b, n_occ_b, n_states, excitations, &
                                    amplitudes, spin_square, error, k_scale, rs_k_lr, &
                                    rs_omega, bounds, tolerance, max_iter, &
                                    max_subspace, batch, verbose)
      !! The lowest spin-flip states of a high-spin unrestricted reference
      !!
      !! `excitations` is ascending, in Hartree **relative to the reference**,
      !! and may be negative: a singlet ground state lies below the triplet it
      !! is reached from. Nothing is dropped, unlike the spin-conserving
      !! routes, because a negative root here is a state and not an
      !! instability.
      type(czt_molecule_t), target, intent(in) :: mol
      real(dp), intent(in) :: orbitals_a(:, :), orbitals_b(:, :)
      real(dp), intent(in) :: energies_a(:), energies_b(:)
      integer, intent(in) :: n_occ_a, n_occ_b
      integer, intent(in) :: n_states
      real(dp), allocatable, intent(out) :: excitations(:)   !! (n_states), Hartree
      real(dp), allocatable, intent(out) :: amplitudes(:, :)
         !! (n_vir_b*n_occ_a, n_states), virtual fastest, columns normalised
      real(dp), allocatable, intent(out) :: spin_square(:)   !! (n_states)
      type(error_t), intent(inout) :: error
      real(dp), intent(in), optional :: k_scale, rs_k_lr, rs_omega
      real(dp), intent(in), optional :: bounds(:, :)
      real(dp), intent(in), optional :: tolerance
      integer, intent(in), optional :: max_iter, max_subspace, batch
      logical, intent(in), optional :: verbose

      type(sf_tda_operator_t) :: operator
      real(dp), allocatable :: diagonal(:), guess(:, :), residuals(:), overlap(:, :)
      logical, allocatable :: taken(:)
      real(dp) :: tol
      integer :: n_ov, n_guess, cap, iterations, products, k, pick
      logical :: converged

      if (error%has_error()) return
      call build_sf_tda_operator(mol, orbitals_a, energies_a, n_occ_a, orbitals_b, &
                                 energies_b, n_occ_b, operator, error, k_scale=k_scale, &
                                 rs_k_lr=rs_k_lr, rs_omega=rs_omega, bounds=bounds, &
                                 batch=batch)
      if (error%has_error()) return

      n_ov = operator%length()
      if (n_states < 1 .or. n_states > n_ov) then
         call error%set(ERROR_VALIDATION, "keywords.excited_states asked for "// &
                        to_char(n_states)//" spin-flip roots, and this reference has "// &
                        to_char(n_ov)//" alpha-to-beta flips to build them from")
         call operator%destroy()
         return
      end if
      tol = DEFAULT_EXCITED_TOL
      if (present(tolerance)) tol = tolerance

      ! Unit vectors on the lowest gaps, more of them than roots.
      diagonal = operator%diagonal()
      n_guess = min(n_ov, n_states + EXTRA_GUESSES)
      cap = max(2*n_guess, 16)
      if (present(max_subspace)) then
         if (max_subspace > 0) cap = max(max_subspace, n_guess)
      end if
      cap = min(cap, n_ov)
      n_guess = min(n_guess, cap)
      allocate (guess(n_ov, n_guess), taken(n_ov))
      guess = 0.0_dp
      taken = .false.
      do k = 1, n_guess
         pick = minloc(diagonal, dim=1, mask=.not. taken)
         taken(pick) = .true.
         guess(pick, k) = 1.0_dp
      end do

      call davidson_flat(operator, diagonal, n_states, excitations, amplitudes, &
                         residuals, iterations, products, converged, error, &
                         tolerance=tol, max_iterations=max_iter, max_subspace=cap, &
                         guess=guess, verbose=verbose, label="spin-flip TDA iterations", &
                         value_label="excitation")
      deallocate (guess, taken)
      call operator%destroy()
      if (error%has_error()) return
      if (.not. converged) then
         call error%set(ERROR_GENERIC, "the spin-flip TDA solve did not converge its "// &
                        "roots in the iterations allowed; raise "// &
                        "keywords.excited_states.max_iter or loosen "// &
                        "keywords.excited_states.tolerance")
         return
      end if

      call mol%overlap(overlap)
      call sf_spin_square(orbitals_a, n_occ_a, orbitals_b, n_occ_b, overlap, &
                          amplitudes, spin_square)
   end subroutine spin_flip_excitations

end module mqc_czt_sf_tda
