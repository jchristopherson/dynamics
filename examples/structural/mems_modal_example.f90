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
module mems_operators
    !! Dense implementations of the linalg operator interfaces used by the
    !! ARPACK-based eigensolver.  The shifted stiffness matrix is factored
    !! once by direct LU decomposition so that each Lanczos iteration only
    !! requires a pair of triangular solves.
    use iso_fortran_env
    use linalg, only : linear_operator, linear_solver, lu_factor, solve_lu
    implicit none
    private
    public :: dense_operator
    public :: dense_lu_solver

    type, extends(linear_operator) :: dense_operator
        !! Applies a dense matrix to a vector.
        real(real64), allocatable, dimension(:,:) :: matrix
            !! The matrix.
    contains
        procedure :: size => do_size
        procedure :: apply => do_apply
    end type

    type, extends(linear_solver) :: dense_lu_solver
        !! Solves a linear system using a precomputed LU factorization.
        real(real64), allocatable, dimension(:,:) :: lu
            !! The LU-factored matrix.
        integer, allocatable, dimension(:) :: pivot
            !! The row pivot array.
    contains
        procedure :: factor => dls_factor
        procedure :: size => dls_size
        procedure :: solve => dls_solve
    end type

contains
! ------------------------------------------------------------------------------
    pure function do_size(this, dim) result(rst)
        !! Gets the requested dimension of the matrix.
        class(dense_operator), intent(in) :: this
            !! The dense_operator object.
        integer, intent(in) :: dim
            !! The dimension to query.
        integer :: rst
            !! The requested dimension.
        rst = size(this%matrix, dim)
    end function

! ------------------------------------------------------------------------------
    subroutine do_apply(this, x, y)
        !! Computes Y = A * X.
        class(dense_operator), intent(in) :: this
            !! The dense_operator object.
        real(real64), intent(in), dimension(:) :: x
            !! The input vector.
        real(real64), intent(out), dimension(:) :: y
            !! The output vector.
        y = matmul(this%matrix, x)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine dls_factor(this, a)
        !! Computes the LU factorization of a matrix.
        class(dense_lu_solver), intent(inout) :: this
            !! The dense_lu_solver object.
        real(real64), intent(in), dimension(:,:) :: a
            !! The matrix to factor.
        call lu_factor(a, ipvt = this%pivot, lu = this%lu)
    end subroutine

! ------------------------------------------------------------------------------
    pure function dls_size(this, dim) result(rst)
        !! Gets the requested dimension of the factored matrix.
        class(dense_lu_solver), intent(in) :: this
            !! The dense_lu_solver object.
        integer, intent(in) :: dim
            !! The dimension to query.
        integer :: rst
            !! The requested dimension.
        rst = size(this%lu, dim)
    end function

! ------------------------------------------------------------------------------
    subroutine dls_solve(this, rhs, x)
        !! Solves the factored system for a single right-hand side.
        class(dense_lu_solver), intent(in) :: this
            !! The dense_lu_solver object.
        real(real64), intent(in), dimension(:) :: rhs
            !! The right-hand-side vector.
        real(real64), intent(out), dimension(:) :: x
            !! The solution vector.
        x = solve_lu(this%lu, this%pivot, rhs)
    end subroutine

! ------------------------------------------------------------------------------
end module

! ------------------------------------------------------------------------------
program example
    !! This example computes the vibration modes of a silicon MEMS resonator
    !! meshed in Gmsh by mesh_builder.py.  The shuttle and frame are modeled
    !! with shell elements and the flexures with three-dimensional beam
    !! elements so that both in-plane and out-of-plane modes are captured.
    !! Each mode shape is written to a VTU file, and the set is grouped in a
    !! PVD collection for viewing in ParaView.
    !!
    !! The mesh file may be supplied as the first command-line argument; the
    !! default is examples/structural/mems_device.msh relative to the
    !! repository root.
    use iso_fortran_env
    use dynamics
    use linalg, only : eigen
    use mems_operators
    implicit none

    ! Physical tags assigned by mesh_builder.py
    integer, parameter :: flexure_tag = 1
    integer, parameter :: connector_tag = 2
    integer, parameter :: shuttle_tag = 3
    integer, parameter :: frame_tag = 4
    integer, parameter :: anchor_tag = 5
    integer, parameter :: gmsh_point = 15

    ! Units follow the uMKS system common in MEMS analysis: micrometers,
    ! kilograms, seconds, micronewtons, and megapascals.  Working in
    ! micrometers keeps the rotational and translational stiffness terms of
    ! the micrometer-scale beams within a few orders of magnitude of each
    ! other; frequencies remain in rad/s because the time and mass units are
    ! unchanged.

    ! Silicon material properties
    real(real64), parameter :: modulus = 169.0d3            ! MPa
    real(real64), parameter :: poissons_ratio = 0.22d0
    real(real64), parameter :: density = 2329.0d-18         ! kg/um**3

    ! Device layer geometry, in micrometers
    real(real64), parameter :: thickness = 20.0d0
    real(real64), parameter :: flexure_width = 2.0d0
    real(real64), parameter :: connector_width = 10.0d0

    ! Analysis Properties
    integer, parameter :: mode_count = 8
    integer, parameter :: dof_per_node = 6
    real(real64), parameter :: pi = 2.0d0 * acos(0.0d0)
    real(real64), parameter :: shift_frequency = 1.0d3      ! Hz
    real(real64), parameter :: display_amplitude = 25.0d0   ! um

    ! Local Variables
    character(len = 256) :: mesh_file
    character(len = 64) :: vtu_file
    integer :: i
    integer :: j
    integer :: gdof
    integer, allocatable, dimension(:) :: first_dof
    integer, allocatable, dimension(:) :: bc
    integer, allocatable, dimension(:) :: tags
    real(real64) :: sigma
    real(real64) :: m_effective(mode_count, 3)
    real(real64) :: m_ratio(mode_count, 3)
    real(real64), allocatable, dimension(:) :: r
    real(real64), allocatable, dimension(:) :: freqs
    real(real64), allocatable, dimension(:,:) :: shapes
    real(real64), allocatable, dimension(:,:) :: shapesbc
    real(real64), allocatable, dimension(:,:) :: u
    type(gmsh_mesh) :: mesh
    type(gmsh_element) :: elem
    type(structural_gmsh_importer) :: importer
    type(structural_gmsh_model) :: model
    type(node) :: nd
    real(real64), allocatable, dimension(:,:) :: K
    real(real64), allocatable, dimension(:,:) :: M
    type(dense_operator) :: Kbc
    type(dense_operator) :: Mbc
    type(dense_lu_solver) :: solver
    type(vtu_grid) :: grid
    type(pvd_collection) :: collection

! ------------------------------------------------------------------------------
! Read the mesh and build the FE model
    mesh_file = "examples/structural/mems_device.msh"
    if (command_argument_count() > 0) call get_command_argument(1, mesh_file)
    call mesh%read_file(trim(mesh_file))

    call add_rectangular_beam(importer, flexure_tag, flexure_width)
    call add_rectangular_beam(importer, connector_tag, connector_width)
    call importer%add_rectangular_shell(shuttle_tag, modulus, poissons_ratio, &
        density, thickness)
    call importer%add_rectangular_shell(frame_tag, modulus, poissons_ratio, &
        density, thickness)
    call importer%build(mesh, model)

    ! Locate the first global DOF of each node.  Node indices are Gmsh tags.
    allocate(first_dof(maxval([(mesh%get_node_tag(i), i = 1, mesh%node_count())])), &
        source = 0)
    gdof = 0
    do i = 1, model%node_count()
        nd = model%get_node(i)
        first_dof(nd%index) = gdof + 1
        gdof = gdof + nd%dof
    end do

    call assemble_model(model, first_dof, gdof, M, K)

    ! Clamp every degree of freedom of each anchor node
    allocate(bc(0))
    do i = 1, mesh%element_count()
        elem = mesh%get_element(i)
        if (elem%get_physical_tag() /= anchor_tag .or. &
            elem%get_type() /= gmsh_point) cycle
        tags = elem%get_node_tags()
        bc = [bc, (first_dof(tags(1)) + j, j = 0, dof_per_node - 1)]
    end do
    Mbc%matrix = apply_boundary_conditions(bc, M)
    Kbc%matrix = apply_boundary_conditions(bc, K)

! ------------------------------------------------------------------------------
! Analysis
    ! Find the modes nearest a small negative shift with the shift-invert
    ! Lanczos solver.  The shifted matrix K - SIGMA * M is factored once by
    ! direct LU decomposition; the strong coupling between the rotational and
    ! translational degrees of freedom of the beams and shells makes this
    ! system too poorly conditioned for an iterative inner solver.
    sigma = -(2.0d0 * pi * shift_frequency)**2
    call solver%factor(Kbc%matrix - sigma * Mbc%matrix)
    call eigen(Kbc, Mbc, solver, mode_count, freqs, shapesbc, sigma = sigma)
    freqs = sqrt(freqs) / (2.0d0 * pi)

    allocate(shapes(gdof, mode_count))
    do i = 1, mode_count
        shapes(:,i) = restore_constrained_values(bc, shapesbc(:,i))
    end do

    ! Mass participation in each translational direction.  The influence
    ! vector R selects the corresponding translation of every node, and the
    ! anchor degrees of freedom are removed to match the reduced system.
    allocate(r(gdof))
    do j = 1, 3
        r = 0.0d0
        do i = 1, model%node_count()
            nd = model%get_node(i)
            r(first_dof(nd%index) + j - 1) = 1.0d0
        end do
        call modal_mass(Mbc%matrix, shapesbc, &
            apply_boundary_conditions(bc, r), m_effective(:,j), m_ratio(:,j))
    end do

! ------------------------------------------------------------------------------
! Output
    print "(A, I0, A, I0, A)", "Model: ", model%node_count(), " nodes, ", &
        model%element_count(), " elements"
    print "(A)", "MODAL RESPONSE (mass participation in x, y, z):"

    call grid%initialize(mesh)
    allocate(u(3, mesh%node_count()))
    do i = 1, mode_count
        print "(A, I0, A, F0.1, A, 3(F6.1, A))", "Mode ", i, ": ", freqs(i), &
            " Hz (", m_ratio(i,1), "%,", m_ratio(i,2), "%,", m_ratio(i,3), "%)"

        ! Scale each mode so it is visible in ParaView without further warping
        call model%displacement_field(shapes(:,i), u)
        u = u * (display_amplitude / maxval(norm2(u, dim = 1)))

        call grid%clear_fields()
        call grid%add_point_field("displacement", u)
        write(vtu_file, "(A, I2.2, A)") "mems_mode_", i, ".vtu"
        call grid%write_file("examples/structural/" // trim(vtu_file))
        call collection%add_step(real(i, real64), trim(vtu_file))
    end do
    call collection%write_file("examples/structural/mems_modes.pvd")
    print "(A, 3(F6.1, A))", "Total participation: ", sum(m_ratio(:,1)), "%,", &
        sum(m_ratio(:,2)), "%,", sum(m_ratio(:,3)), "%"

contains
! ------------------------------------------------------------------------------
    subroutine add_rectangular_beam(imp, tag, width)
        !! Adds a 3D beam definition for a rectangular cross section whose
        !! width lies in the plane of the device and whose depth is the device
        !! layer thickness.  The orientation point, measured relative to the
        !! first node of each beam, lies directly above that node so that the
        !! local z-axis is normal to the device plane; Izz then governs
        !! in-plane bending and Iyy out-of-plane bending.
        type(structural_gmsh_importer), intent(inout) :: imp
            !! The importer.
        integer, intent(in) :: tag
            !! The Gmsh physical tag of the beam elements.
        real(real64), intent(in) :: width
            !! The in-plane width of the beam, in micrometers.

        ! Local Variables
        real(real64) :: a
        real(real64) :: b
        real(real64) :: torsion

        ! Torsion constant of a solid rectangle with sides a >= b
        a = max(width, thickness)
        b = min(width, thickness)
        torsion = a * b**3 * (1.0d0 / 3.0d0 - 0.21d0 * (b / a) * &
            (1.0d0 - b**4 / (1.2d1 * a**4)))

        call imp%add_beam_3d(tag, modulus, poissons_ratio, density, &
            width * thickness, torsion, width * thickness**3 / 1.2d1, &
            thickness * width**3 / 1.2d1, 0.0d0, [0.0d0, 0.0d0, 1.0d0])
    end subroutine

! ------------------------------------------------------------------------------
    subroutine assemble_model(mdl, dof_map, n, mg, kg)
        !! Assembles the global mass and stiffness matrices of a model that
        !! mixes element types.
        type(structural_gmsh_model), intent(in) :: mdl
            !! The structural model.
        integer, intent(in), dimension(:) :: dof_map
            !! The first global DOF of each node, indexed by Gmsh node tag.
        integer, intent(in) :: n
            !! The total number of global degrees of freedom.
        real(real64), intent(out), allocatable, dimension(:,:) :: mg
            !! The global mass matrix.
        real(real64), intent(out), allocatable, dimension(:,:) :: kg
            !! The global stiffness matrix.

        ! Local Variables
        integer :: ii
        integer :: jj
        integer :: kk
        integer :: npn
        integer, allocatable, dimension(:) :: dofs
        class(element), allocatable :: e
        type(node) :: en

        allocate(mg(n, n), kg(n, n), source = 0.0d0)
        do ii = 1, mdl%element_count()
            if (allocated(e)) deallocate(e)
            allocate(e, source = mdl%get_element(ii))
            npn = e%get_dof_per_node()
            if (allocated(dofs)) deallocate(dofs)
            allocate(dofs(npn * e%get_node_count()))
            do jj = 1, e%get_node_count()
                en = e%get_node(jj)
                dofs((jj - 1) * npn + 1:jj * npn) = [(dof_map(en%index) + kk, kk = 0, npn - 1)]
            end do
            mg(dofs, dofs) = mg(dofs, dofs) + e%mass_matrix()
            kg(dofs, dofs) = kg(dofs, dofs) + e%stiffness_matrix()
        end do
    end subroutine

! ------------------------------------------------------------------------------
end program
