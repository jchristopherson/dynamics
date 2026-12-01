! Copyright (c) 2022-2026 Jason Christopherson
! SPDX-License-Identifier: MIT
!
! Permission is hereby granted, free of charge, to any person obtaining a copy
! of this software and associated documentation files (the "Software"), to deal
! in the Software without restriction, including without limitation the rights
! to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
! copies of the Software, and to permit persons to whom the Software is
! furnished to do so, subject to the following conditions:
!
! The Software is provided "as is", without warranty of any kind, express or
! implied, including but not limited to the warranties of merchantability,
! fitness for a particular purpose and noninfringement.
module dynamics_frf_tests
    use dynamics
    use iso_fortran_env
    use fortran_test_helper
    implicit none

contains
! ------------------------------------------------------------------------------
! 2nd Order Test Problem
! x" + 2 * z * wn * x' + wn**2 * x = f(t)
pure function example_2nd_order_forcing(t) result(rst)
    ! Arguments
    real(real64), intent(in) :: t
    real(real64) :: rst

    ! Process
    rst = chirp(t, 1.0d2, 5.0d0, 1.0d0, 1.0d2)
end function

pure subroutine example_2nd_order(t, x, dxdt)
    ! Arguments
    real(real64), intent(in) :: t
    real(real64), intent(in), dimension(:) :: x
    real(real64), intent(out), dimension(:) :: dxdt

    ! Model Parameters
    real(real64), parameter :: pi = 2.0d0 * acos(0.0d0)
    real(real64), parameter :: z = 1.0d-1
    real(real64), parameter :: wn = 2.0d0 * pi * 5.0d1

    ! Local Variables
    real(real64) :: f

    ! Process
    f = example_2nd_order_forcing(t)
    dxdt(1) = x(2)
    dxdt(2) = f - (2.0d0 * z * wn * x(2) + wn**2 * x(1))
end subroutine

pure subroutine example_2nd_order_sweep(freq, x, y, dydx, args)
    ! Arguments
    real(real64), intent(in) :: freq
    real(real64), intent(in) :: x
    real(real64), intent(in), dimension(:) :: y
    real(real64), intent(out), dimension(:) :: dydx
    class(*), intent(in), optional :: args

    ! Model Parameters
    real(real64), parameter :: pi = 2.0d0 * acos(0.0d0)
    real(real64), parameter :: z = 1.0d-1
    real(real64), parameter :: wn = 2.0d0 * pi * 5.0d1

    ! Local Variables
    real(real64) :: f

    ! Process
    f = 1.0d3 * sin(2.0d0 * pi * freq * x)
    dydx(1) = y(2)
    dydx(2) = f - (2.0d0 * z * wn * y(2) + wn**2 * y(1))
end subroutine
! ------------------------------------------------------------------------------
function test_frf_sweep() result(rst)
    ! Arguments
    logical :: rst

    ! Parameters
    real(real64), parameter :: fmax = 6.0d1
    real(real64), parameter :: fmin = 4.0d1
    real(real64), parameter :: tol = 1.0d-2
    integer, parameter :: npts = 10
    real(real64), parameter :: pi = 2.0d0 * acos(0.0d0)
    real(real64), parameter :: z = 1.0d-1
    real(real64), parameter :: wn = 2.0d0 * pi * 5.0d1
    complex(real64), parameter :: j = (0.0d0, 1.0d0)

    ! Local Variables
    procedure(harmonic_ode), pointer :: fcn
    integer :: i
    real(real64) :: df, freq(npts), omega(npts)
    real(real64), allocatable, dimension(:) :: mag1, mag2, magans1, magans2, &
        ratio1, ratio2, ref
    type(frf) :: sol, bounded_sol
    complex(real64), allocatable, dimension(:) :: tf1, tf2, s

    ! Initialization
    rst = .true.
    fcn => example_2nd_order_sweep
    df = (fmax - fmin) / (npts - 1.0d0)
    freq = (/ (df * i + fmin, i = 0, npts - 1) /)
    omega = 2.0d0 * pi * freq

    ! Compute the FRF's
    sol = frequency_sweep(fcn, freq, [0.0d0, 0.0d0], inHz = .true.)
    bounded_sol = frequency_sweep(fcn, npts, fmin, fmax, [0.0d0, 0.0d0], inHz = .true.)
    if (maxval(abs(bounded_sol%frequency - sol%frequency)) > epsilon(0.0d0) .or. &
        maxval(abs(bounded_sol%responses - sol%responses)) > 1.0d-10) then
        rst = .false.
        print "(A)", "TEST FAILED: test_frf_sweep bounded frequency overload"
    end if
    mag1 = abs(sol%responses(:,1))
    mag2 = abs(sol%responses(:,2))

    ! Compute the solution
    s = j * omega
    tf1 = 1.0d3 / (s**2 + 2.0d0 * z * wn * s + wn**2)
    tf2 = s * tf1
    magans1 = abs(tf1)
    magans2 = abs(tf2)

    ! Tests
    ratio1 = mag1 / magans1
    allocate(ref(size(ratio1)), source = 1.0d0)
    if (.not.assert(ratio1, ref, tol)) then
        rst = .false.
        print "(A)", "TEST FAILED: test_frf_sweep -1"
    end if

    ratio2 = mag2 / magans2
    if (.not.assert(ratio2, ref, tol)) then
        rst = .false.
        print "(A)", "TEST FAILED: test_frf_sweep -2"
    end if
end function

! ------------------------------------------------------------------------------
subroutine modal_frf_forcing_term(freq, f, args)
    real(real64), intent(in) :: freq
    complex(real64), intent(out), dimension(:) :: f
    class(*), intent(in), optional :: args

    complex(real64), parameter :: zero = (0.0d0, 0.0d0)
    complex(real64), parameter :: one = (1.0d0, 0.0d0)

    f = [one, zero, zero]
end subroutine

subroutine sparse_modal_frf_forcing_term(freq, f, args)
    real(real64), intent(in) :: freq
    complex(real64), intent(out), dimension(:) :: f
    class(*), intent(in), optional :: args

    f = (0.0d0, 0.0d0)
    f(1) = cmplx(1.0d0, 0.25d0 * freq, real64)
end subroutine

subroutine general_damping_frf_forcing_term(freq, f, args)
    real(real64), intent(in) :: freq
    complex(real64), intent(out), dimension(:) :: f
    class(*), intent(in), optional :: args

    f(1) = cmplx(1.0d0, 0.1d0 * freq, real64)
    f(2) = cmplx(0.5d0, -0.25d0 * freq, real64)
end subroutine

! ------------------------------------------------------------------------------
function test_dynamic_stiffness_dense() result(rst)
    logical :: rst

    real(real64), parameter :: omega = 1.5d0
    real(real64), parameter :: tol = 1.0d-12
    real(real64) :: mass(2,2), damp(2,2), stiff(2,2)
    complex(real64) :: actual(2,2), expected(2,2)

    rst = .true.
    mass = reshape([2.0d0, 0.0d0, 0.0d0, 1.0d0], [2,2])
    damp = reshape([0.2d0, 0.3d0, 0.1d0, 0.4d0], [2,2])
    stiff = reshape([10.0d0, 1.0d0, 2.0d0, 8.0d0], [2,2])
    expected = stiff - omega**2 * mass + &
        cmplx(0.0d0, omega, real64) * damp
    call dynamic_stiffness(omega, mass, damp, stiff, actual)

    if (maxval(abs(actual - expected)) > tol) then
        rst = .false.
        print "(A)", "TEST FAILED: test_dynamic_stiffness_dense"
    end if
end function

! ------------------------------------------------------------------------------
function test_general_damping_frf() result(rst)
    logical :: rst

    integer, parameter :: nfreq = 3
    real(real64), parameter :: tol = 1.0d-10
    real(real64), parameter :: freq(nfreq) = [0.5d0, 1.0d0, 1.5d0]
    real(real64) :: mass(2,2), damp(2,2), stiff(2,2)
    integer :: ranks_1(nfreq), ranks_2(nfreq), i
    complex(real64) :: a, b, c, d, determinant, force1, force2
    complex(real64) :: expected(nfreq,2)
    procedure(modal_excite), pointer :: fcn
    type(frf) :: rsp_1, rsp_2

    rst = .true.
    mass = reshape([2.0d0, 0.0d0, 0.0d0, 1.0d0], [2,2])
    damp = reshape([0.2d0, 0.3d0, 0.1d0, 0.4d0], [2,2])
    stiff = reshape([10.0d0, 1.0d0, 2.0d0, 8.0d0], [2,2])
    fcn => general_damping_frf_forcing_term

    do i = 1, nfreq
        a = cmplx(stiff(1,1) - freq(i)**2 * mass(1,1), &
            freq(i) * damp(1,1), real64)
        b = cmplx(stiff(1,2), freq(i) * damp(1,2), real64)
        c = cmplx(stiff(2,1), freq(i) * damp(2,1), real64)
        d = cmplx(stiff(2,2) - freq(i)**2 * mass(2,2), &
            freq(i) * damp(2,2), real64)
        determinant = a * d - b * c
        force1 = cmplx(1.0d0, 0.1d0 * freq(i), real64)
        force2 = cmplx(0.5d0, -0.25d0 * freq(i), real64)
        expected(i,1) = (d * force1 - b * force2) / determinant
        expected(i,2) = (-c * force1 + a * force2) / determinant
    end do

    rsp_1 = frequency_response(mass, damp, stiff, freq, fcn, ranks = ranks_1)
    rsp_2 = frequency_response(mass, damp, stiff, nfreq, freq(1), freq(nfreq), &
        fcn, ranks = ranks_2)

    if (maxval(abs(rsp_1%responses - expected)) > tol) then
        rst = .false.
        print "(A)", "TEST FAILED: test_general_damping_frf explicit frequencies"
    end if
    if (maxval(abs(rsp_2%responses - expected)) > tol .or. &
        maxval(abs(rsp_2%frequency - freq)) > tol) then
        rst = .false.
        print "(A)", "TEST FAILED: test_general_damping_frf frequency sweep"
    end if
    if (any(ranks_1 /= 2) .or. any(ranks_2 /= 2)) then
        rst = .false.
        print "(A)", "TEST FAILED: test_general_damping_frf ranks"
    end if
end function

! Use the example from: https://github.com/jchristopherson/linalg
function test_proportional_damping_frf() result(rst)
    ! Arguments
    logical :: rst

    ! Parameters
    real(real64), parameter :: pi = 2.0d0 * acos(0.0d0)
    real(real64), parameter :: tol = 1.0d-3
    integer, parameter :: nfreq = 100
    real(real64), parameter :: fmin = 10.0d0
    real(real64), parameter :: fmax = 1.0d2
    real(real64), parameter :: alpha = 0.1d0
    real(real64), parameter :: beta = 2.0d-5
    real(real64), parameter :: ans1(3) = [232.9225d0, 749.6189d0, 923.5669d0]

    ! Define the model parameters
    real(real64), parameter :: m1 = 0.5d0
    real(real64), parameter :: m2 = 2.5d0
    real(real64), parameter :: m3 = 0.75d0
    real(real64), parameter :: k1 = 5.0d6
    real(real64), parameter :: k2 = 10.0d6
    real(real64), parameter :: k3 = 10.0d6
    real(real64), parameter :: k4 = 5.0d6

    ! Local Variables
    integer :: i
    real(real64) :: df, m(3,3), k(3,3), freq(nfreq), omega(nfreq)
    real(real64), allocatable, dimension(:) :: modes
    real(real64), allocatable, dimension(:,:) :: modeshapes
    procedure(modal_excite), pointer :: fcn
    type(frf) :: rsp

    ! Initialization
    rst = .true.
    df = (fmax - fmin) / (nfreq - 1.0d0)
    freq = (/ (df * i + fmin, i = 0, nfreq - 1) /)
    omega = 2.0d0 * pi * freq
    fcn => modal_frf_forcing_term

    ! Define the mass matrix
    m = reshape([m1, 0.0d0, 0.0d0, 0.0d0, m2, 0.0d0, 0.0d0, 0.0d0, m3], [3, 3])

    ! Define the stiffness matrix
    k = reshape([k1 + k2, -k2, 0.0d0, -k2, k2 + k3, -k3, 0.0d0, -k3, k3 + k4], &
        [3, 3])

    ! Compute the frequency response functions, along with the modal information
    rsp = frequency_response(m, k, alpha, beta, omega, fcn, modes, modeshapes)

    ! Verify the modal results
    if (.not.assert(2.0d0 * pi * ans1, modes, tol)) then
        rst = .false.
        print "(A)", "TEST FAILED: test_proportional_damping_frf -1"
    end if
end function

! ------------------------------------------------------------------------------
function test_sparse_proportional_damping_frf() result(rst)
    use linalg, only : dense_to_csr
    logical :: rst

    integer, parameter :: n = 30
    integer, parameter :: nmodes = 3
    integer, parameter :: nfreq = 4
    real(real64), parameter :: alpha = 0.1d0
    real(real64), parameter :: beta = 0.02d0
    real(real64), parameter :: tol = 1.0d-7
    real(real64), parameter :: freq(nfreq) = [0.5d0, 1.0d0, 1.5d0, 2.5d0]
    real(real64), parameter :: expected_modes(nmodes) = [2.0d0, 3.0d0, 4.0d0]

    integer :: i
    real(real64) :: modal_mass
    real(real64) :: dense_mass(n,n), dense_stiff(n,n)
    real(real64), allocatable, dimension(:) :: modes
    real(real64), allocatable, dimension(:,:) :: modeshapes
    complex(real64) :: denominator, force
    complex(real64) :: expected(nfreq)
    procedure(modal_excite), pointer :: fcn
    type(csr_matrix) :: mass, stiff
    type(frf) :: rsp, rsp_without_modes

    rst = .true.
    dense_mass = 0.0d0
    dense_stiff = 0.0d0
    do i = 1, n
        dense_mass(i,i) = 1.0d0 + 0.05d0 * i
        dense_stiff(i,i) = dense_mass(i,i) * (i + 1.0d0)**2
    end do
    mass = dense_to_csr(dense_mass)
    stiff = dense_to_csr(dense_stiff)
    fcn => sparse_modal_frf_forcing_term

    rsp = frequency_response(mass, stiff, alpha, beta, nmodes, freq, fcn, &
        modes, modeshapes)

    do i = 1, nfreq
        force = cmplx(1.0d0, 0.25d0 * freq(i), real64)
        denominator = dense_stiff(1,1) - freq(i)**2 * dense_mass(1,1) + &
            cmplx(0.0d0, freq(i) * (alpha * dense_mass(1,1) + &
            beta * dense_stiff(1,1)), real64)
        expected(i) = force / denominator
    end do

    if (maxval(abs(rsp%frequency - freq)) > tol) then
        rst = .false.
        print "(A)", "TEST FAILED: test_sparse_proportional_damping_frf -1"
    end if
    if (maxval(abs(rsp%responses(:,1) - expected)) > tol) then
        rst = .false.
        print "(A)", "TEST FAILED: test_sparse_proportional_damping_frf -2"
    end if
    if (maxval(abs(rsp%responses(:,2:n))) > tol) then
        rst = .false.
        print "(A)", "TEST FAILED: test_sparse_proportional_damping_frf -3"
    end if
    if (maxval(abs(modes - expected_modes)) > tol) then
        rst = .false.
        print "(A)", "TEST FAILED: test_sparse_proportional_damping_frf -4"
    end if
    if (size(modeshapes, 1) /= n .or. size(modeshapes, 2) /= nmodes) then
        rst = .false.
        print "(A)", "TEST FAILED: test_sparse_proportional_damping_frf -5"
    end if
    do i = 1, nmodes
        modal_mass = dot_product(modeshapes(:,i), &
            matmul(dense_mass, modeshapes(:,i)))
        if (abs(modal_mass - 1.0d0) > tol) then
            rst = .false.
            print "(A)", "TEST FAILED: test_sparse_proportional_damping_frf -6"
        end if
    end do

    rsp_without_modes = frequency_response(mass, stiff, alpha, beta, &
        nmodes, freq, fcn)
    if (maxval(abs(rsp_without_modes%responses - rsp%responses)) > tol) then
        rst = .false.
        print "(A)", "TEST FAILED: test_sparse_proportional_damping_frf -7"
    end if
end function

! ------------------------------------------------------------------------------
! Use the example from: https://github.com/jchristopherson/linalg
function test_modal_response() result(rst)
    use linalg, only : dense_to_csr
    ! Arguments
    logical :: rst

    ! Parameters
    real(real64), parameter :: pi = 2.0d0 * acos(0.0d0)
    real(real64), parameter :: tol = 1.0d-3
    integer, parameter :: nfreq = 100
    real(real64), parameter :: fmin = 10.0d0
    real(real64), parameter :: fmax = 1.0d2
    real(real64), parameter :: alpha = 0.1d0
    real(real64), parameter :: beta = 2.0d-5
    real(real64), parameter :: ans1(3) = [232.9225d0, 749.6189d0, 923.5669d0]
    real(real64), parameter :: vec1(3) = [0.7179d0, 1.0d0, 0.7466d0]
    real(real64), parameter :: vec2(3) = [-0.4192d0, -0.1638d0, 1.0d0]
    real(real64), parameter :: vec3(3) = [1.0d0, -0.1837d0, 0.1791d0]
    integer, parameter :: sparse_n = 30
    integer, parameter :: sparse_nmodes = 3

    ! Define the model parameters
    real(real64), parameter :: m1 = 0.5d0
    real(real64), parameter :: m2 = 2.5d0
    real(real64), parameter :: m3 = 0.75d0
    real(real64), parameter :: k1 = 5.0d6
    real(real64), parameter :: k2 = 10.0d6
    real(real64), parameter :: k3 = 10.0d6
    real(real64), parameter :: k4 = 5.0d6

    ! Local Variables
    integer :: i
    real(real64) :: m(3,3), k(3,3), sparse_m_dense(sparse_n, sparse_n), &
        sparse_k_dense(sparse_n, sparse_n)
    real(real64), allocatable, dimension(:) :: modes, sparse_modes, &
        sparse_modes_only
    real(real64), allocatable, dimension(:,:) :: modeshapes, sparse_modeshapes
    type(csr_matrix) :: sparse_m, sparse_k

    ! Initialization
    rst = .true.

    ! Define the mass matrix
    m = reshape([m1, 0.0d0, 0.0d0, 0.0d0, m2, 0.0d0, 0.0d0, 0.0d0, m3], [3, 3])

    ! Define the stiffness matrix
    k = reshape([k1 + k2, -k2, 0.0d0, -k2, k2 + k3, -k3, 0.0d0, -k3, k3 + k4], &
        [3, 3])

    ! Compute the modal response
    call modal_response(m, k, modes, modeshapes)

    ! Normalize the mode shapes
    call normalize_mode_shapes(modeshapes)

    ! Verify the modal frequencies
    if (.not.assert(2.0d0 * pi * ans1, modes, tol)) then
        rst = .false.
        print "(A)", "TEST FAILED: test_modal_response -1"
    end if

    ! Test the mode shapes
    if (.not.assert(vec1, modeshapes(:,1), tol)) then
        rst = .false.
        print "(A)", "TEST FAILED: test_modal_response -2"
    end if
    if (.not.assert(vec2, modeshapes(:,2), tol)) then
        rst = .false.
        print "(A)", "TEST FAILED: test_modal_response -3"
    end if
    if (.not.assert(vec3, modeshapes(:,3), tol)) then
        rst = .false.
        print "(A)", "TEST FAILED: test_modal_response -4"
    end if

    ! Compute selected modes using CSR sparse matrices
    sparse_m_dense = 0.0d0
    sparse_k_dense = 0.0d0
    do i = 1, sparse_n
        sparse_m_dense(i,i) = 2.0d0
        sparse_k_dense(i,i) = 2.0d0 + real(i, real64)
        if (i > 1) then
            sparse_m_dense(i,i-1) = 0.5d0
            sparse_m_dense(i-1,i) = 0.5d0
            sparse_k_dense(i,i-1) = -1.0d0
            sparse_k_dense(i-1,i) = -1.0d0
        end if
    end do
    sparse_m = dense_to_csr(sparse_m_dense)
    sparse_k = dense_to_csr(sparse_k_dense)
    call modal_response(sparse_m_dense, sparse_k_dense, modes, modeshapes)
    call modal_response(sparse_m, sparse_k, sparse_nmodes, sparse_modes, &
        sparse_modeshapes)
    call normalize_mode_shapes(modeshapes)
    call normalize_mode_shapes(sparse_modeshapes)

    if (.not.assert(modes(1:sparse_nmodes), sparse_modes, tol)) then
        rst = .false.
        print "(A)", "TEST FAILED: test_modal_response -5"
    end if
    if (.not.assert(modeshapes(:,1), sparse_modeshapes(:,1), tol)) then
        rst = .false.
        print "(A)", "TEST FAILED: test_modal_response -6"
    end if
    if (.not.assert(modeshapes(:,2), sparse_modeshapes(:,2), tol)) then
        rst = .false.
        print "(A)", "TEST FAILED: test_modal_response -7"
    end if
    if (.not.assert(modeshapes(:,3), sparse_modeshapes(:,3), tol)) then
        rst = .false.
        print "(A)", "TEST FAILED: test_modal_response -8"
    end if

    call modal_response(sparse_m, sparse_k, sparse_nmodes, sparse_modes_only)
    if (.not.assert(modes(1:sparse_nmodes), sparse_modes_only, tol)) then
        rst = .false.
        print "(A)", "TEST FAILED: test_modal_response -9"
    end if

    call modal_response(sparse_m, sparse_k, sparse_nmodes, sparse_modes_only, &
        sigma = -1.0d0)
    if (.not.assert(modes(1:sparse_nmodes), sparse_modes_only, tol)) then
        rst = .false.
        print "(A)", "TEST FAILED: test_modal_response -10"
    end if
end function

! ------------------------------------------------------------------------------
! ------------------------------------------------------------------------------
! Verifies the dense and sparse modal_mass routines against an independent
! evaluation of the effective modal mass and participation ratio.
function test_modal_mass() result(rst)
    use linalg, only : dense_to_csr
    ! Arguments
    logical :: rst

    ! Parameters
    real(real64), parameter :: tol = 1.0d-6

    ! Local Variables
    integer :: i
    real(real64) :: m(3,3), k(3,3), r(3), rTMr, pTMp, pTMr
    real(real64) :: meff_ref(3), mratio_ref(3), meff(3), mratio(3)
    real(real64) :: meff_s(3), mratio_s(3)
    real(real64), allocatable, dimension(:) :: freqs
    real(real64), allocatable, dimension(:,:) :: modeshapes
    type(csr_matrix) :: m_sparse

    ! Initialization
    rst = .true.

    ! Same 3-DOF model used in test_modal_response
    m = reshape([0.5d0, 0.0d0, 0.0d0, 0.0d0, 2.5d0, 0.0d0, &
        0.0d0, 0.0d0, 0.75d0], [3, 3])
    k = reshape([1.5d7, -1.0d7, 0.0d0, -1.0d7, 2.0d7, -1.0d7, &
        0.0d0, -1.0d7, 1.5d7], [3, 3])
    r = [1.0d0, 0.5d0, -0.3d0]

    call modal_response(m, k, freqs, modeshapes)
    rTMr = dot_product(r, matmul(m, r))

    do i = 1, 3
        pTMp = dot_product(modeshapes(:,i), matmul(m, modeshapes(:,i)))
        pTMr = dot_product(modeshapes(:,i), matmul(m, r))
        meff_ref(i) = pTMr**2 / pTMp
        mratio_ref(i) = 1.0d2 * meff_ref(i) / rTMr
    end do

    call modal_mass(m, modeshapes, r, meff, mratio)
    m_sparse = dense_to_csr(m)
    call modal_mass(m_sparse, modeshapes, r, meff_s, mratio_s)

    if (.not.assert(meff_ref, meff, tol)) then
        rst = .false.
        print "(A)", "TEST FAILED: test_modal_mass -1"
    end if
    if (.not.assert(mratio_ref, mratio, tol)) then
        rst = .false.
        print "(A)", "TEST FAILED: test_modal_mass -2"
    end if
    if (.not.assert(meff, meff_s, tol)) then
        rst = .false.
        print "(A)", "TEST FAILED: test_modal_mass -3"
    end if
    if (.not.assert(mratio, mratio_s, tol)) then
        rst = .false.
        print "(A)", "TEST FAILED: test_modal_mass -4"
    end if

    ! With the full modal set, the effective masses sum to r'Mr
    if (abs(sum(meff) - rTMr) > tol) then
        rst = .false.
        print "(A)", "TEST FAILED: test_modal_mass -5"
    end if
    if (abs(sum(mratio) - 1.0d2) > tol) then
        rst = .false.
        print "(A)", "TEST FAILED: test_modal_mass -6"
    end if
end function

! ------------------------------------------------------------------------------
function test_frf_fit() result(rst)
    ! Arguments
    logical :: rst

    ! Parameters
    real(real64), parameter :: pi = 2.0d0 * acos(0.0d0)
    real(real64), parameter :: tol = 5.0d-2
    integer, parameter :: nfreq = 100
    real(real64), parameter :: fmin = 2.0d0 * pi * 10.0d0
    real(real64), parameter :: fmax = 2.0d0 * pi * 1.0d3
    real(real64), parameter :: alpha = 0.1d0
    real(real64), parameter :: beta = 2.0d-5

    ! Define the model parameters
    real(real64), parameter :: m1 = 0.5d0
    real(real64), parameter :: m2 = 2.5d0
    real(real64), parameter :: m3 = 0.75d0
    real(real64), parameter :: k1 = 5.0d6
    real(real64), parameter :: k2 = 10.0d6
    real(real64), parameter :: k3 = 10.0d6
    real(real64), parameter :: k4 = 5.0d6

    ! Local Variables
    real(real64) :: m(3,3), k(3,3)
    real(real64), allocatable, dimension(:) :: mdl, ans, fitamp
    complex(real64), allocatable, dimension(:) :: fit, nrmrsp
    procedure(modal_excite), pointer :: fcn
    type(frf) :: rsp

    ! Initialization
    rst = .true.
    fcn => modal_frf_forcing_term

    ! Define the mass matrix
    m = reshape([m1, 0.0d0, 0.0d0, 0.0d0, m2, 0.0d0, 0.0d0, 0.0d0, m3], [3, 3])

    ! Define the stiffness matrix
    k = reshape([k1 + k2, -k2, 0.0d0, -k2, k2 + k3, -k3, 0.0d0, -k3, k3 + k4], &
        [3, 3])

    ! Compute the frequency response functions
    rsp = frequency_response(m, k, alpha, beta, nfreq, fmin, fmax, fcn)
    nrmrsp = rsp%responses(:,1) / rsp%responses(1,1) ! normalize for magnitude reasons

    ! Fit the response
    mdl = fit_frf(FRF_RECEPTANCE_MODEL, 3, rsp%frequency, nrmrsp)
    fit = evaluate_receptance_frf_model(mdl, rsp%frequency)

    ! Test
    ans = abs(nrmrsp)
    fitamp = abs(fit)
    if (.not.assert(ans, fitamp, tol * maxval(ans))) then
        rst = .false.
        print "(A)", "TEST FAILED: test_frf_fit -1"
    end if
end function

! ------------------------------------------------------------------------------
end module