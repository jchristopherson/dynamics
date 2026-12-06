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
module dynamics_vtu
    !! Writes ParaView-compatible XML files.  A [[vtu_grid]] holds a mesh and
    !! any number of point and cell fields, and writes them to an ASCII
    !! `.vtu` file.  A [[pvd_collection]] groups `.vtu` files by time so they
    !! can be opened as a single time series in ParaView.
    use iso_fortran_env
    use dynamics_gmsh, only : gmsh_mesh, gmsh_element
    use dynamics_flexible_assembly, only : finite_element_mesh
    implicit none
    private
    public :: vtu_grid
    public :: pvd_collection

! ------------------------------------------------------------------------------
    type :: vtu_field
        !! A named array of values attached to points or cells.
        private
        character(len=:), allocatable :: name
            !! The field name.
        real(real64), allocatable, dimension(:,:) :: values
            !! The values, with one column per point or cell.
    end type

! ------------------------------------------------------------------------------
    type :: vtu_grid
        !! An unstructured grid built from a [[gmsh_mesh]] or a
        !! [[finite_element_mesh]] that can carry point and cell fields.  Gmsh
        !! linear element types are converted to their VTK equivalents.
        !! Higher-order element types are not supported.
        private
        real(real64), allocatable, dimension(:,:) :: points
            !! The point coordinates, one column per point.
        integer(int64), allocatable, dimension(:) :: connectivity
            !! The zero-based point indices of all cells, concatenated.
        integer(int64), allocatable, dimension(:) :: ends
            !! The cumulative end position of each cell in `connectivity`.
        integer(int32), allocatable, dimension(:) :: cell_types
            !! The VTK cell type of each cell.
        integer(int32), allocatable, dimension(:) :: physical_tags
            !! The Gmsh physical tag of each cell.
        integer(int32), allocatable, dimension(:) :: element_ids
            !! The Gmsh element tag of each cell.
        type(vtu_field), allocatable, dimension(:) :: point_fields
            !! The point fields.
        type(vtu_field), allocatable, dimension(:) :: cell_fields
            !! The cell fields.
    contains
        procedure, private :: grid_initialize
        procedure, private :: grid_initialize_flexible
        generic, public :: initialize => grid_initialize, grid_initialize_flexible
        procedure, public :: add_point_field => grid_add_point_field
        procedure, public :: add_cell_field => grid_add_cell_field
        procedure, public :: clear_fields => grid_clear_fields
        procedure, public :: point_count => grid_point_count
        procedure, public :: cell_count => grid_cell_count
        procedure, public :: write_file => grid_write_file
    end type

! ------------------------------------------------------------------------------
    type :: pvd_step
        !! A single time step of a [[pvd_collection]].
        private
        real(real64) :: time = 0.0_real64
            !! The time of the step.
        character(len=:), allocatable :: file
            !! The file containing the step data.
    end type

! ------------------------------------------------------------------------------
    type :: pvd_collection
        !! A time series of `.vtu` files written as a ParaView collection.
        private
        type(pvd_step), allocatable, dimension(:) :: steps
            !! The time steps, in the order they were added.
    contains
        procedure, public :: add_step => pvd_add_step
        procedure, public :: step_count => pvd_step_count
        procedure, public :: write_file => pvd_write_file
    end type

contains
! ------------------------------------------------------------------------------
    pure integer(int32) function vtk_cell_type(gmsh_type) result(rst)
        !! Maps a Gmsh linear element type code to a VTK cell type.  Zero is
        !! returned for unsupported types.
        integer(int32), intent(in) :: gmsh_type
            !! The Gmsh element type code.
        select case (gmsh_type)
        case (15)
            rst = 1     ! vertex
        case (1)
            rst = 3     ! line
        case (2)
            rst = 5     ! triangle
        case (3)
            rst = 9     ! quad
        case (4)
            rst = 10    ! tetrahedron
        case (5)
            rst = 12    ! hexahedron
        case (6)
            rst = 13    ! wedge
        case (7)
            rst = 14    ! pyramid
        case default
            rst = 0
        end select
    end function

! ------------------------------------------------------------------------------
    subroutine grid_initialize(this, mesh)
        !! Builds the grid from a Gmsh mesh.  All mesh nodes become points,
        !! in node table order, and all elements become cells.  An error stop
        !! condition is triggered if the mesh contains an unsupported element.
        class(vtu_grid), intent(inout) :: this
            !! The grid.
        type(gmsh_mesh), intent(in) :: mesh
            !! The mesh.
        integer :: i
            !! Loop counter over nodes and cells.
        integer :: j
            !! Loop counter over element nodes.
        integer :: nn
            !! The number of nodes of the current cell.
        integer :: npts
            !! The number of points.
        integer :: ncells
            !! The number of cells.
        integer :: total
            !! The total number of connectivity entries.
        integer(int64) :: cursor
            !! The running connectivity position.
        type(gmsh_element) :: elem
            !! The current element.
        integer(int32), allocatable, dimension(:) :: tags
            !! The node tags of the current element.

        npts = mesh%node_count()
        ncells = mesh%element_count()
        call grid_reset(this)

        allocate(this%points(3, npts))
        do i = 1, npts
            this%points(:, i) = mesh%get_node_coordinates(i)
        end do

        allocate(this%cell_types(ncells), this%physical_tags(ncells), &
            this%element_ids(ncells), this%ends(ncells))
        total = 0
        do i = 1, ncells
            elem = mesh%get_element(i)
            tags = elem%get_node_tags()
            total = total + size(tags)
        end do
        allocate(this%connectivity(total))

        cursor = 0
        do i = 1, ncells
            elem = mesh%get_element(i)
            tags = elem%get_node_tags()
            this%cell_types(i) = vtk_cell_type(elem%get_type())
            if (this%cell_types(i) == 0) error stop "Unsupported element type for VTU output."
            this%physical_tags(i) = elem%get_physical_tag()
            this%element_ids(i) = elem%get_id()
            nn = size(tags)
            do j = 1, nn
                this%connectivity(cursor + j) = mesh%node_position(tags(j)) - 1
            end do
            cursor = cursor + nn
            this%ends(i) = cursor
        end do
    end subroutine

! ------------------------------------------------------------------------------
    subroutine grid_initialize_flexible(this, mesh, physical_tags)
        !! Builds the grid from a flexible-body mesh.  Each node becomes a
        !! point, in node table order, and each element becomes a cell: a
        !! one-node element (such as a point mass) is written as a vertex and
        !! a two-node element (a beam, spring or damper) as a line.  The
        !! `element_id` cell data holds the element's position in the mesh.
        !! Joints are not written.  An error stop condition is triggered if an
        !! element has any other node count.
        class(vtu_grid), intent(inout) :: this
            !! The grid.
        type(finite_element_mesh), intent(in) :: mesh
            !! The mesh.  Every element slot must be populated.
        integer(int32), intent(in), optional, dimension(:) :: physical_tags
            !! An optional group tag for each element, written as the
            !! `physical_tag` cell data.  Zero is written if not supplied.
        integer :: i
            !! Loop counter over nodes and cells.
        integer :: npts
            !! The number of points.
        integer :: ncells
            !! The number of cells.
        integer :: total
            !! The total number of connectivity entries.
        integer(int64) :: cursor
            !! The running connectivity position.
        integer, allocatable, dimension(:) :: nodes
            !! The node positions of the current element.

        npts = 0
        if (allocated(mesh%nodes)) npts = size(mesh%nodes)
        ncells = 0
        if (allocated(mesh%elements)) ncells = size(mesh%elements)
        if (present(physical_tags)) then
            if (size(physical_tags) /= ncells) error stop "One physical tag per element is required."
        end if
        call grid_reset(this)

        allocate(this%points(3, npts))
        do i = 1, npts
            this%points(:, i) = mesh%nodes(i)%coordinates
        end do

        allocate(this%cell_types(ncells), this%physical_tags(ncells), &
            this%element_ids(ncells), this%ends(ncells))
        total = 0
        do i = 1, ncells
            if (.not.allocated(mesh%elements(i)%element)) error stop "Unpopulated mesh element slot."
            total = total + mesh%elements(i)%element%node_count()
        end do
        allocate(this%connectivity(total))

        cursor = 0
        do i = 1, ncells
            nodes = mesh%elements(i)%element%node_connectivity()
            select case (size(nodes))
            case (1)
                this%cell_types(i) = 1
            case (2)
                this%cell_types(i) = 3
            case default
                error stop "Unsupported element node count for VTU output."
            end select
            this%connectivity(cursor + 1:cursor + size(nodes)) = nodes - 1
            cursor = cursor + size(nodes)
            this%ends(i) = cursor
            this%element_ids(i) = i
        end do
        this%physical_tags = 0
        if (present(physical_tags)) this%physical_tags = physical_tags
    end subroutine

! ------------------------------------------------------------------------------
    subroutine grid_reset(this)
        !! Releases all geometry and fields so the grid can be rebuilt.
        class(vtu_grid), intent(inout) :: this
            !! The grid.
        if (allocated(this%points)) deallocate(this%points)
        if (allocated(this%connectivity)) deallocate(this%connectivity)
        if (allocated(this%ends)) deallocate(this%ends)
        if (allocated(this%cell_types)) deallocate(this%cell_types)
        if (allocated(this%physical_tags)) deallocate(this%physical_tags)
        if (allocated(this%element_ids)) deallocate(this%element_ids)
        if (allocated(this%point_fields)) deallocate(this%point_fields)
        if (allocated(this%cell_fields)) deallocate(this%cell_fields)
    end subroutine

! ------------------------------------------------------------------------------
    integer function grid_point_count(this) result(rst)
        !! Gets the number of points in the grid.
        class(vtu_grid), intent(in) :: this
            !! The grid.
        rst = 0
        if (allocated(this%points)) rst = size(this%points, 2)
    end function

! ------------------------------------------------------------------------------
    integer function grid_cell_count(this) result(rst)
        !! Gets the number of cells in the grid.
        class(vtu_grid), intent(in) :: this
            !! The grid.
        rst = 0
        if (allocated(this%cell_types)) rst = size(this%cell_types)
    end function

! ------------------------------------------------------------------------------
    subroutine grid_add_point_field(this, name, values)
        !! Adds a field defined at each point.  Repeated calls with the same
        !! name are an error.
        class(vtu_grid), intent(inout) :: this
            !! The grid.
        character(len=*), intent(in) :: name
            !! The field name.
        real(real64), intent(in), dimension(:,:) :: values
            !! The values, with one column per point.
        if (size(values, 2) /= this%point_count()) then
            error stop "Point field size does not match the number of points."
        end if
        call append_field(this%point_fields, name, values)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine grid_add_cell_field(this, name, values)
        !! Adds a field defined on each cell.
        class(vtu_grid), intent(inout) :: this
            !! The grid.
        character(len=*), intent(in) :: name
            !! The field name.
        real(real64), intent(in), dimension(:,:) :: values
            !! The values, with one column per cell.
        if (size(values, 2) /= this%cell_count()) then
            error stop "Cell field size does not match the number of cells."
        end if
        call append_field(this%cell_fields, name, values)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine grid_clear_fields(this)
        !! Removes all point and cell fields, leaving the geometry intact.
        class(vtu_grid), intent(inout) :: this
            !! The grid.
        if (allocated(this%point_fields)) deallocate(this%point_fields)
        if (allocated(this%cell_fields)) deallocate(this%cell_fields)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine append_field(fields, name, values)
        !! Appends a named field to a list of fields.  Duplicate names are an
        !! error.
        type(vtu_field), allocatable, intent(inout), dimension(:) :: fields
            !! The list of fields.
        character(len=*), intent(in) :: name
            !! The field name.
        real(real64), intent(in), dimension(:,:) :: values
            !! The field values.
        type(vtu_field), allocatable, dimension(:) :: temp
            !! Storage for the enlarged list.
        integer :: i
            !! Loop counter.
        integer :: n
            !! The current number of fields.

        n = 0
        if (allocated(fields)) n = size(fields)
        do i = 1, n
            if (fields(i)%name == name) error stop "Duplicate VTU field name."
        end do
        allocate(temp(n + 1))
        do i = 1, n
            call move_alloc(fields(i)%name, temp(i)%name)
            call move_alloc(fields(i)%values, temp(i)%values)
        end do
        temp(n + 1)%name = name
        temp(n + 1)%values = values
        call move_alloc(temp, fields)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine grid_write_file(this, filename)
        !! Writes the grid and its fields to an ASCII XML unstructured grid
        !! (`.vtu`) file.  Cell data always includes the Gmsh physical tag and
        !! element tag.
        class(vtu_grid), intent(in) :: this
            !! The grid.
        character(len=*), intent(in) :: filename
            !! The name of the file to write.
        integer :: unit
            !! The file unit.
        integer :: ios
            !! The I/O status flag.
        integer :: i
            !! Loop counter.
        integer(int64) :: first
            !! The first connectivity index of a cell.

        open(newunit = unit, file = filename, status = 'replace', &
            action = 'write', iostat = ios)
        if (ios /= 0) error stop "Unable to open the VTU file for writing."

        write(unit, '(a)') '<?xml version="1.0"?>'
        write(unit, '(a)') '<VTKFile type="UnstructuredGrid" version="0.1" &
            &byte_order="LittleEndian">'
        write(unit, '(a)') '  <UnstructuredGrid>'
        write(unit, '(a,i0,a,i0,a)') '    <Piece NumberOfPoints="', this%point_count(), &
            '" NumberOfCells="', this%cell_count(), '">'

        write(unit, '(a)') '      <Points>'
        write(unit, '(a)') '        <DataArray type="Float64" Name="Points" &
            &NumberOfComponents="3" format="ascii">'
        do i = 1, this%point_count()
            write(unit, '(*(es24.16e3,1x))') this%points(:, i)
        end do
        write(unit, '(a)') '        </DataArray>'
        write(unit, '(a)') '      </Points>'

        write(unit, '(a)') '      <Cells>'
        write(unit, '(a)') '        <DataArray type="Int64" Name="connectivity" format="ascii">'
        do i = 1, this%cell_count()
            first = 0
            if (i > 1) first = this%ends(i - 1)
            write(unit, '(*(i0,1x))') this%connectivity(first + 1:this%ends(i))
        end do
        write(unit, '(a)') '        </DataArray>'
        write(unit, '(a)') '        <DataArray type="Int64" Name="offsets" format="ascii">'
        write(unit, '(*(i0,1x))') this%ends
        write(unit, '(a)') '        </DataArray>'
        write(unit, '(a)') '        <DataArray type="UInt8" Name="types" format="ascii">'
        write(unit, '(*(i0,1x))') this%cell_types
        write(unit, '(a)') '        </DataArray>'
        write(unit, '(a)') '      </Cells>'

        write(unit, '(a)') '      <PointData>'
        do i = 1, size_of(this%point_fields)
            call write_field(unit, this%point_fields(i))
        end do
        write(unit, '(a)') '      </PointData>'

        write(unit, '(a)') '      <CellData>'
        write(unit, '(a)') '        <DataArray type="Int32" Name="physical_tag" format="ascii">'
        write(unit, '(*(i0,1x))') this%physical_tags
        write(unit, '(a)') '        </DataArray>'
        write(unit, '(a)') '        <DataArray type="Int32" Name="element_id" format="ascii">'
        write(unit, '(*(i0,1x))') this%element_ids
        write(unit, '(a)') '        </DataArray>'
        do i = 1, size_of(this%cell_fields)
            call write_field(unit, this%cell_fields(i))
        end do
        write(unit, '(a)') '      </CellData>'

        write(unit, '(a)') '    </Piece>'
        write(unit, '(a)') '  </UnstructuredGrid>'
        write(unit, '(a)') '</VTKFile>'
        close(unit)
    end subroutine

! ------------------------------------------------------------------------------
    integer function size_of(fields) result(rst)
        !! Gets the number of fields in a list, allowing for unallocated lists.
        type(vtu_field), allocatable, intent(in), dimension(:) :: fields
            !! The list of fields.
        rst = 0
        if (allocated(fields)) rst = size(fields)
    end function

! ------------------------------------------------------------------------------
    subroutine write_field(unit, field)
        !! Writes a single field as a DataArray element.
        integer, intent(in) :: unit
            !! The file unit.
        type(vtu_field), intent(in) :: field
            !! The field.
        integer :: i
            !! Loop counter.
        write(unit, '(a,i0,a)') '        <DataArray type="Float64" Name="' // field%name // &
            '" NumberOfComponents="', size(field%values, 1), '" format="ascii">'
        do i = 1, size(field%values, 2)
            write(unit, '(*(es24.16e3,1x))') field%values(:, i)
        end do
        write(unit, '(a)') '        </DataArray>'
    end subroutine

! ------------------------------------------------------------------------------
    subroutine pvd_add_step(this, time, filename)
        !! Adds a time step that refers to an existing `.vtu` file.  The file
        !! name is stored as given; relative names are resolved relative to
        !! the `.pvd` file.
        class(pvd_collection), intent(inout) :: this
            !! The collection.
        real(real64), intent(in) :: time
            !! The time of the step.
        character(len=*), intent(in) :: filename
            !! The name of the `.vtu` file.
        type(pvd_step), allocatable, dimension(:) :: temp
            !! Storage for the enlarged list of steps.
        integer :: i
            !! Loop counter.
        integer :: n
            !! The current number of steps.

        n = pvd_step_count(this)
        allocate(temp(n + 1))
        do i = 1, n
            temp(i)%time = this%steps(i)%time
            call move_alloc(this%steps(i)%file, temp(i)%file)
        end do
        temp(n + 1)%time = time
        temp(n + 1)%file = filename
        call move_alloc(temp, this%steps)
    end subroutine

! ------------------------------------------------------------------------------
    integer function pvd_step_count(this) result(rst)
        !! Gets the number of time steps in the collection.
        class(pvd_collection), intent(in) :: this
            !! The collection.
        rst = 0
        if (allocated(this%steps)) rst = size(this%steps)
    end function

! ------------------------------------------------------------------------------
    subroutine pvd_write_file(this, filename)
        !! Writes the collection to a ParaView `.pvd` file.
        class(pvd_collection), intent(in) :: this
            !! The collection.
        character(len=*), intent(in) :: filename
            !! The name of the `.pvd` file to write.
        integer :: unit
            !! The file unit.
        integer :: ios
            !! The I/O status flag.
        integer :: i
            !! Loop counter.

        open(newunit = unit, file = filename, status = 'replace', &
            action = 'write', iostat = ios)
        if (ios /= 0) error stop "Unable to open the PVD file for writing."

        write(unit, '(a)') '<?xml version="1.0"?>'
        write(unit, '(a)') '<VTKFile type="Collection" version="0.1" &
            &byte_order="LittleEndian">'
        write(unit, '(a)') '  <Collection>'
        do i = 1, pvd_step_count(this)
            write(unit, '(a,es24.16e3,a)') '    <DataSet timestep="', &
                this%steps(i)%time, '" group="" part="0" file="' // &
                this%steps(i)%file // '"/>'
        end do
        write(unit, '(a)') '  </Collection>'
        write(unit, '(a)') '</VTKFile>'
        close(unit)
    end subroutine

end module
