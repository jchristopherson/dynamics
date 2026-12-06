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
module dynamics_gmsh_io_tests
    use iso_fortran_env, only : real64
    use dynamics_gmsh, only : gmsh_mesh, gmsh_element
    use dynamics_vtu, only : vtu_grid
    use dynamics_gmsh_structural, only : structural_gmsh_importer, &
        structural_gmsh_model
    use dynamics_gmsh_flexible, only : flexible_gmsh_importer
    use dynamics_flexible_assembly, only : finite_element_mesh
    use dynamics_flexible_body_types, only : fe_node
    use dynamics_flexible_discrete_elements, only : flexible_spring_element, &
        flexible_point_mass_element
    implicit none
    private
    public :: test_gmsh_v2_mesh
    public :: test_gmsh_v4_mesh
    public :: test_gmsh_structural_truss
    public :: test_gmsh_flexible_beam
    public :: test_vtu_output
    public :: test_vtu_flexible_output

contains
! ------------------------------------------------------------------------------
    subroutine write_v2_truss_mesh(filename)
        !! Writes an MSH 2.2 file with four nodes.  Node 4 belongs only to a
        !! triangle with physical tag 20, which no importer configures.
        character(len=*), intent(in) :: filename
            !! The file to write.
        integer :: u
            !! The file unit.
        open(newunit = u, file = filename, status = 'replace', action = 'write')
        write(u, '(a)') '$MeshFormat'
        write(u, '(a)') '2.2 0 8'
        write(u, '(a)') '$EndMeshFormat'
        write(u, '(a)') '$Nodes'
        write(u, '(a)') '4'
        write(u, '(a)') '1 0 0 0'
        write(u, '(a)') '2 1 0 0'
        write(u, '(a)') '3 2 0 0'
        write(u, '(a)') '4 0 1 0'
        write(u, '(a)') '$EndNodes'
        write(u, '(a)') '$Elements'
        write(u, '(a)') '3'
        write(u, '(a)') '1 1 2 10 1 1 2'
        write(u, '(a)') '2 1 2 10 1 2 3'
        write(u, '(a)') '3 2 2 20 1 1 2 4'
        write(u, '(a)') '$EndElements'
        close(u)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine write_v4_line_mesh(filename)
        !! Writes an MSH 4.1 file with three nodes and two line elements in
        !! one curve entity with physical tag 10.
        character(len=*), intent(in) :: filename
            !! The file to write.
        integer :: u
            !! The file unit.
        open(newunit = u, file = filename, status = 'replace', action = 'write')
        write(u, '(a)') '$MeshFormat'
        write(u, '(a)') '4.1 0 8'
        write(u, '(a)') '$EndMeshFormat'
        write(u, '(a)') '$Entities'
        write(u, '(a)') '0 1 0 0'
        write(u, '(a)') '1 0 0 0 2 0 0 1 10 0'
        write(u, '(a)') '$EndEntities'
        write(u, '(a)') '$Nodes'
        write(u, '(a)') '1 3 1 3'
        write(u, '(a)') '1 1 0 3'
        write(u, '(a)') '1'
        write(u, '(a)') '2'
        write(u, '(a)') '3'
        write(u, '(a)') '0 0 0'
        write(u, '(a)') '1 0 0'
        write(u, '(a)') '2 0 0'
        write(u, '(a)') '$EndNodes'
        write(u, '(a)') '$Elements'
        write(u, '(a)') '1 2 1 2'
        write(u, '(a)') '1 1 1 2'
        write(u, '(a)') '1 1 2'
        write(u, '(a)') '2 2 3'
        write(u, '(a)') '$EndElements'
        close(u)
    end subroutine

! ------------------------------------------------------------------------------
    logical function file_contains(filename, text) result(found)
        !! Checks whether any line of a text file contains a substring.
        character(len=*), intent(in) :: filename
            !! The file to search.
        character(len=*), intent(in) :: text
            !! The substring to find.
        character(len=512) :: line
            !! The current line.
        integer :: u
            !! The file unit.
        integer :: ios
            !! The I/O status flag.
        found = .false.
        open(newunit = u, file = filename, status = 'old', action = 'read', iostat = ios)
        if (ios /= 0) return
        do
            read(u, '(a)', iostat = ios) line
            if (ios /= 0) exit
            if (index(line, text) > 0) then
                found = .true.
                exit
            end if
        end do
        close(u)
    end function

! ------------------------------------------------------------------------------
    function test_gmsh_v2_mesh() result(ok)
        !! Reads an MSH 2.2 file and checks the node and element tables.
        logical :: ok
            !! Set to true if the test passes.
        type(gmsh_mesh) :: mesh
            !! The mesh.
        type(gmsh_element) :: elem
            !! A copy of an element from the mesh.
        integer, allocatable, dimension(:) :: tags
            !! The node tags of an element.
        integer :: ios
            !! The file unit used to delete the temporary file.
        call write_v2_truss_mesh("gmsh_io_v2.msh")
        call mesh%read_file("gmsh_io_v2.msh")
        ok = mesh%node_count() == 4 .and. mesh%element_count() == 3
        elem = mesh%get_element(1)
        ok = ok .and. elem%get_physical_tag() == 10
        elem = mesh%get_element(3)
        ok = ok .and. elem%get_type() == 2
        elem = mesh%get_element(2)
        tags = elem%get_node_tags()
        ok = ok .and. all(tags == [2, 3])
        open(newunit = ios, file = "gmsh_io_v2.msh", status = "old")
        close(ios, status = "delete")
    end function

! ------------------------------------------------------------------------------
    function test_gmsh_v4_mesh() result(ok)
        !! Reads an MSH 4.1 file and checks the entity physical tag.
        logical :: ok
            !! Set to true if the test passes.
        type(gmsh_mesh) :: mesh
            !! The mesh.
        type(gmsh_element) :: elem
            !! A copy of an element from the mesh.
        integer :: ios
            !! The I/O status flag.
        call write_v4_line_mesh("gmsh_io_v4.msh")
        call mesh%read_file("gmsh_io_v4.msh")
        ok = mesh%node_count() == 3 .and. mesh%element_count() == 2
        elem = mesh%get_element(2)
        ok = ok .and. elem%get_physical_tag() == 10
        ok = ok .and. elem%get_type() == 1
        open(newunit = ios, file = "gmsh_io_v4.msh", status = "old")
        close(ios, status = "delete")
    end function

! ------------------------------------------------------------------------------
    function test_gmsh_structural_truss() result(ok)
        !! Builds a truss model from a Gmsh mesh.  Only nodes referenced by a
        !! configured element are kept, and displacements are returned in
        !! Gmsh node order with zeros for unused nodes.
        logical :: ok
            !! Set to true if the test passes.
        type(gmsh_mesh) :: mesh
            !! The mesh.
        type(structural_gmsh_importer) :: importer
            !! The importer.
        type(structural_gmsh_model) :: model
            !! The structural model.
        real(real64), dimension(12) :: q
            !! The global solution vector.
        real(real64), dimension(3,4) :: u
            !! The displacements in Gmsh node order.
        real(real64), dimension(3,4) :: expected
            !! The expected displacements.
        integer :: ios
            !! The I/O status flag.

        call write_v2_truss_mesh("gmsh_io_structural.msh")
        call mesh%read_file("gmsh_io_structural.msh")
        call importer%add_truss(10, 2, 200.0d9, 0.3d0, 7800.0d0, 1.0d-4)
        call importer%build(mesh, model)
        ok = model%node_count() == 3 .and. model%element_count() == 2

        q = [1.0d0, 2.0d0, 3.0d0, 4.0d0, 5.0d0, 6.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0]
        call model%displacement_field(q, u)
        expected = reshape([1.0d0, 2.0d0, 0.0d0, 3.0d0, 4.0d0, 0.0d0, &
            5.0d0, 6.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0], [3, 4])
        ok = ok .and. all(abs(u - expected) < 1.0d-12)

        open(newunit = ios, file = "gmsh_io_structural.msh", status = "old")
        close(ios, status = "delete")
    end function

! ------------------------------------------------------------------------------
    function test_gmsh_flexible_beam() result(ok)
        !! Builds a flexible-body mesh from a Gmsh mesh.  The mesh keeps every
        !! Gmsh node, and only configured line elements become beams.
        logical :: ok
            !! Set to true if the test passes.
        type(gmsh_mesh) :: mesh
            !! The mesh.
        type(flexible_gmsh_importer) :: importer
            !! The importer.
        type(finite_element_mesh) :: fe_mesh
            !! The flexible-body mesh.
        integer :: ios
            !! The I/O status flag.

        call write_v2_truss_mesh("gmsh_io_flexible.msh")
        call mesh%read_file("gmsh_io_flexible.msh")
        call importer%add_euler_bernoulli_beam(10, 200.0d9, 0.3d0, 7800.0d0, &
            1.0d-4, 1.0d-8, 1.0d-8, 1.0d-8, [0.0d0, 1.0d0, 0.0d0])
        call importer%build(mesh, fe_mesh)
        ok = size(fe_mesh%nodes) == 4 .and. size(fe_mesh%elements) == 2

        open(newunit = ios, file = "gmsh_io_flexible.msh", status = "old")
        close(ios, status = "delete")
    end function

! ------------------------------------------------------------------------------
    function test_vtu_output() result(ok)
        !! Writes a VTU file from a Gmsh mesh with a point field and confirms
        !! the piece sizes and field name.
        logical :: ok
            !! Set to true if the test passes.
        type(gmsh_mesh) :: mesh
            !! The mesh.
        type(vtu_grid) :: grid
            !! The VTU grid.
        real(real64), dimension(1,4) :: values
            !! The point field values.
        integer :: ios
            !! The I/O status flag.

        call write_v2_truss_mesh("gmsh_io_vtu.msh")
        call mesh%read_file("gmsh_io_vtu.msh")
        call grid%initialize(mesh)
        values = reshape([1.0d0, 2.0d0, 3.0d0, 4.0d0], [1, 4])
        call grid%add_point_field("temperature", values)
        call grid%write_file("gmsh_io_vtu.vtu")

        ok = file_contains("gmsh_io_vtu.vtu", 'NumberOfPoints="4" NumberOfCells="3"')
        ok = ok .and. file_contains("gmsh_io_vtu.vtu", 'Name="temperature"')

        open(newunit = ios, file = "gmsh_io_vtu.msh", status = "old")
        close(ios, status = "delete")
        open(newunit = ios, file = "gmsh_io_vtu.vtu", status = "old")
        close(ios, status = "delete")
    end function

! ------------------------------------------------------------------------------
    function test_vtu_flexible_output() result(ok)
        !! Writes a VTU file directly from a flexible-body mesh.  A spring
        !! becomes a line cell and a point mass becomes a vertex cell, using
        !! zero-based node-table positions and the supplied group tags.
        logical :: ok
            !! Set to true if the test passes.
        type(finite_element_mesh) :: mesh
            !! The flexible-body mesh.
        type(vtu_grid) :: grid
            !! The VTU grid.
        real(real64), dimension(3,3) :: mass
            !! The point mass inertia.
        integer :: ios
            !! The file unit used to delete the temporary file.

        mass = 0.0d0
        mesh = finite_element_mesh(3, 2)
        mesh%nodes = [fe_node(1, [0.0d0, 0.0d0, 0.0d0]), fe_node(2, [1.0d0, 0.0d0, 0.0d0]), &
            fe_node(3, [2.0d0, 0.0d0, 0.0d0])]
        call mesh%assign_element(1, flexible_spring_element(3, 2, 10.0d0))
        call mesh%assign_element(2, flexible_point_mass_element(2, 1.0d0, mass))
        call grid%initialize(mesh, [7, 9])
        ok = grid%point_count() == 3 .and. grid%cell_count() == 2
        call grid%write_file("gmsh_io_flexible.vtu")

        ok = ok .and. file_contains("gmsh_io_flexible.vtu", 'NumberOfPoints="3" NumberOfCells="2"')
        ok = ok .and. file_contains("gmsh_io_flexible.vtu", "2 1")
        ok = ok .and. file_contains("gmsh_io_flexible.vtu", "3 1")
        ok = ok .and. file_contains("gmsh_io_flexible.vtu", "7 9")

        open(newunit = ios, file = "gmsh_io_flexible.vtu", status = "old")
        close(ios, status = "delete")
    end function
end module
