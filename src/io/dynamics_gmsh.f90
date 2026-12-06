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
module dynamics_gmsh
    !! Reads Gmsh mesh files written in the ASCII MSH 2.2 or MSH 4.1 formats.
    !!
    !! Each element retains its Gmsh element type code, its physical group tag,
    !! and its Gmsh node tags.  The [[dynamics_gmsh_flexible]] and
    !! [[dynamics_gmsh_structural]] modules use these to construct analysis
    !! elements, and [[dynamics_vtu]] uses them to write ParaView files.
    use iso_fortran_env
    implicit none
    private
    public :: gmsh_element
    public :: gmsh_mesh

    integer, parameter :: line_length = 4096
        !! The maximum length of a single line in a Gmsh file.

! ------------------------------------------------------------------------------
    type :: gmsh_element
        !! An element read from a Gmsh mesh file.
        private
        integer(int32) :: id = 0
            !! The Gmsh element tag.
        integer(int32) :: element_type = 0
            !! The Gmsh element type code.
        integer(int32) :: physical_tag = 0
            !! The physical group tag.  Zero if the element belongs to no
            !! physical group.  For MSH 4.1 files, where an entity may carry
            !! several physical tags, the first one is used.
        integer(int32), allocatable, dimension(:) :: node_tags
            !! The Gmsh node tags of the element, in Gmsh node ordering.
    contains
        procedure, public :: get_id => element_get_id
        procedure, public :: get_type => element_get_type
        procedure, public :: get_physical_tag => element_get_physical_tag
        procedure, public :: get_node_tags => element_get_node_tags
    end type

! ------------------------------------------------------------------------------
    type :: gmsh_mesh
        !! A mesh read from a Gmsh file.
        private
        integer(int32), allocatable, dimension(:) :: node_tags
            !! The Gmsh node tags, in the order they appear in the file.
        real(real64), allocatable, dimension(:,:) :: coordinates
            !! The nodal coordinates, one column per node.
        integer(int32), allocatable, dimension(:) :: node_map
            !! Maps a Gmsh node tag to its position in the node tables.  Zero
            !! indicates the tag is not present.
        type(gmsh_element), allocatable, dimension(:) :: elements
            !! The elements of the mesh.
    contains
        procedure, public :: read_file => mesh_read_file
        procedure, public :: node_count => mesh_node_count
        procedure, public :: element_count => mesh_element_count
        procedure, public :: get_node_tag => mesh_get_node_tag
        procedure, public :: get_node_coordinates => mesh_get_node_coordinates
        procedure, public :: node_position => mesh_node_position
        procedure, public :: get_element => mesh_get_element
    end type

! ------------------------------------------------------------------------------
    type :: entity_table
        !! The geometric entities of an MSH 4.1 file and their physical tags.
        integer(int32), allocatable, dimension(:) :: dim
            !! The entity dimension.
        integer(int32), allocatable, dimension(:) :: tag
            !! The entity tag.
        integer(int32), allocatable, dimension(:) :: physical
            !! The first physical tag of the entity, or zero.
    end type

contains
! ------------------------------------------------------------------------------
    pure function gmsh_nodes_per_element(element_type) result(n)
        !! Returns the number of nodes for a Gmsh element type code.  Zero is
        !! returned for unsupported codes.
        integer(int32), intent(in) :: element_type
            !! The Gmsh element type code.
        integer :: n
            !! The number of nodes in the element.

        select case (element_type)
        case (15)
            n = 1
        case (1)
            n = 2
        case (2)
            n = 3
        case (3)
            n = 4
        case (4)
            n = 4
        case (5)
            n = 8
        case (6)
            n = 6
        case (7)
            n = 5
        case (8)
            n = 3
        case (9)
            n = 6
        case (10)
            n = 9
        case (11)
            n = 10
        case (12)
            n = 27
        case (13)
            n = 18
        case (14)
            n = 14
        case (16)
            n = 8
        case (17)
            n = 20
        case (18)
            n = 15
        case (19)
            n = 13
        case default
            n = 0
        end select
    end function

! ------------------------------------------------------------------------------
    integer(int32) function element_get_id(this) result(rst)
        !! Gets the Gmsh element tag.
        class(gmsh_element), intent(in) :: this
            !! The element.
        rst = this%id
    end function

! ------------------------------------------------------------------------------
    integer(int32) function element_get_type(this) result(rst)
        !! Gets the Gmsh element type code.
        class(gmsh_element), intent(in) :: this
            !! The element.
        rst = this%element_type
    end function

! ------------------------------------------------------------------------------
    integer(int32) function element_get_physical_tag(this) result(rst)
        !! Gets the physical group tag of the element.
        class(gmsh_element), intent(in) :: this
            !! The element.
        rst = this%physical_tag
    end function

! ------------------------------------------------------------------------------
    function element_get_node_tags(this) result(rst)
        !! Gets the Gmsh node tags of the element.
        class(gmsh_element), intent(in) :: this
            !! The element.
        integer(int32), allocatable, dimension(:) :: rst
            !! The node tags, in Gmsh node ordering.
        rst = this%node_tags
    end function

! ------------------------------------------------------------------------------
    integer function mesh_node_count(this) result(rst)
        !! Gets the number of nodes in the mesh.
        class(gmsh_mesh), intent(in) :: this
            !! The mesh.
        rst = 0
        if (allocated(this%node_tags)) rst = size(this%node_tags)
    end function

! ------------------------------------------------------------------------------
    integer function mesh_element_count(this) result(rst)
        !! Gets the number of elements in the mesh.
        class(gmsh_mesh), intent(in) :: this
            !! The mesh.
        rst = 0
        if (allocated(this%elements)) rst = size(this%elements)
    end function

! ------------------------------------------------------------------------------
    integer(int32) function mesh_get_node_tag(this, index) result(rst)
        !! Gets the Gmsh tag of a node by its position in the node table.
        class(gmsh_mesh), intent(in) :: this
            !! The mesh.
        integer, intent(in) :: index
            !! The one-based position of the node.
        if (index < 1 .or. index > this%node_count()) error stop "Node index out of range."
        rst = this%node_tags(index)
    end function

! ------------------------------------------------------------------------------
    function mesh_get_node_coordinates(this, index) result(rst)
        !! Gets the coordinates of a node by its position in the node table.
        class(gmsh_mesh), intent(in) :: this
            !! The mesh.
        integer, intent(in) :: index
            !! The one-based position of the node.
        real(real64), dimension(3) :: rst
            !! The (x, y, z) coordinates of the node.
        if (index < 1 .or. index > this%node_count()) error stop "Node index out of range."
        rst = this%coordinates(:,index)
    end function

! ------------------------------------------------------------------------------
    integer function mesh_node_position(this, tag) result(rst)
        !! Gets the one-based node table position of a Gmsh node tag.  Zero is
        !! returned if the tag does not exist in the mesh.
        class(gmsh_mesh), intent(in) :: this
            !! The mesh.
        integer(int32), intent(in) :: tag
            !! The Gmsh node tag.
        rst = 0
        if (.not.allocated(this%node_map)) return
        if (tag < 0 .or. tag > ubound(this%node_map, 1)) return
        rst = this%node_map(tag)
    end function

! ------------------------------------------------------------------------------
    function mesh_get_element(this, index) result(rst)
        !! Gets a copy of an element by its position in the element table.
        class(gmsh_mesh), intent(in) :: this
            !! The mesh.
        integer, intent(in) :: index
            !! The one-based position of the element.
        type(gmsh_element) :: rst
            !! The element.
        if (index < 1 .or. index > this%element_count()) error stop "Element index out of range."
        rst = this%elements(index)
    end function

! ------------------------------------------------------------------------------
    subroutine mesh_read_file(this, filename)
        !! Reads a Gmsh ASCII mesh file in the MSH 2.2 or MSH 4.1 format.  Any
        !! previously read data is replaced.  An error stop condition is
        !! triggered if the file cannot be read, uses an unsupported format,
        !! or references a node that is not defined.
        class(gmsh_mesh), intent(inout) :: this
            !! The mesh.
        character(len=*), intent(in) :: filename
            !! The name of the file to read.
        integer :: unit
            !! The file unit.
        integer :: ios
            !! The I/O status flag.
        integer :: version_id
            !! The format version multiplied by ten (22 or 41).
        character(len=line_length) :: line
            !! The current line of the file.
        type(entity_table) :: ent
            !! The entity table (MSH 4.1 only).

        open(newunit = unit, file = filename, status = 'old', action = 'read', &
            iostat = ios)
        if (ios /= 0) error stop "Unable to open the Gmsh mesh file."

        if (allocated(this%node_tags)) deallocate(this%node_tags)
        if (allocated(this%coordinates)) deallocate(this%coordinates)
        if (allocated(this%node_map)) deallocate(this%node_map)
        if (allocated(this%elements)) deallocate(this%elements)

        version_id = 0
        do
            read(unit, '(a)', iostat = ios) line
            if (ios /= 0) exit
            line = adjustl(line)
            select case (trim(line))
            case ('$MeshFormat')
                call read_format(unit, line, version_id)
            case ('$Entities')
                if (version_id /= 41) error stop "Gmsh $Entities block is only valid for MSH 4.1."
                call read_entities(unit, line, ent)
            case ('$Nodes')
                if (version_id == 22) then
                    call read_nodes_v2(this, unit, line)
                else
                    call read_nodes_v4(this, unit, line)
                end if
            case ('$Elements')
                if (version_id == 22) then
                    call read_elements_v2(this, unit, line)
                else
                    if (.not.allocated(ent%dim)) error stop "Gmsh $Entities block is missing."
                    call read_elements_v4(this, unit, line, ent)
                end if
            case default
                continue
            end select
        end do
        close(unit)

        if (.not.allocated(this%node_tags)) error stop "Gmsh file has no $Nodes block."
        if (.not.allocated(this%elements)) error stop "Gmsh file has no $Elements block."
        call build_node_map(this)
        call validate_elements(this)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine read_record(unit, line)
        !! Reads the next record of the file.
        integer, intent(in) :: unit
            !! The file unit.
        character(len=*), intent(inout) :: line
            !! The record.
        integer :: ios
        read(unit, '(a)', iostat = ios) line
        if (ios /= 0) error stop "Unexpected end of the Gmsh file."
        line = adjustl(line)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine read_format(unit, line, version_id)
        !! Reads the $MeshFormat block header and validates the version.
        integer, intent(in) :: unit
            !! The file unit.
        character(len=*), intent(inout) :: line
            !! A work buffer.
        integer, intent(out) :: version_id
            !! The format version multiplied by ten.
        real(real64) :: version
            !! The format version.
        integer :: file_type
            !! Zero for ASCII, one for binary.
        integer :: ios
            !! The I/O status flag.

        call read_record(unit, line)
        read(line, *, iostat = ios) version, file_type
        if (ios /= 0) error stop "Invalid Gmsh $MeshFormat block."
        if (file_type /= 0) error stop "Binary Gmsh files are not supported."
        version_id = nint(version * 10.0_real64)
        select case (version_id)
        case (22, 41)
        case default
            error stop "Unsupported Gmsh format; only MSH 2.2 and 4.1 ASCII are supported."
        end select
    end subroutine

! ------------------------------------------------------------------------------
    function next_token(line, pos) result(tok)
        !! Returns the next blank-delimited token of a line, starting at `pos`,
        !! and advances `pos` past it.
        character(len=*), intent(in) :: line
            !! The line.
        integer, intent(inout) :: pos
            !! The position to start searching from.
        character(len=:), allocatable :: tok
            !! The token.
        integer :: first
            !! The first character of the token.
        integer :: last
            !! The position after the last character of the token.
        integer :: n
            !! The length of the line without trailing blanks.

        n = len_trim(line)
        first = pos
        do while (first <= n)
            if (line(first:first) /= ' ') exit
            first = first + 1
        end do
        if (first > n) error stop "Malformed Gmsh record."
        last = first
        do while (last <= n)
            if (line(last:last) == ' ') exit
            last = last + 1
        end do
        tok = line(first:last - 1)
        pos = last
    end function

! ------------------------------------------------------------------------------
    integer(int32) function take_int(line, pos) result(rst)
        !! Reads the next token of a line as an integer.
        character(len=*), intent(in) :: line
            !! The line.
        integer, intent(inout) :: pos
            !! The position to start searching from.
        character(len=:), allocatable :: tok
            !! The token.
        integer :: ios
            !! The I/O status flag.
        tok = next_token(line, pos)
        read(tok, *, iostat = ios) rst
        if (ios /= 0) error stop "Malformed integer in Gmsh record."
    end function

! ------------------------------------------------------------------------------
    subroutine read_entities(unit, line, ent)
        !! Reads the $Entities block of an MSH 4.1 file.  Only the entity
        !! dimension, tag, and first physical tag are retained.
        integer, intent(in) :: unit
            !! The file unit.
        character(len=*), intent(inout) :: line
            !! A work buffer.
        type(entity_table), intent(out) :: ent
            !! The entity table.
        integer, dimension(4) :: counts
            !! The number of points, curves, surfaces, and volumes.
        integer :: d
            !! The entity dimension.
        integer :: j
            !! The entity index within a dimension.
        integer :: k
            !! The running entity index.
        integer :: pos
            !! The position within the current line.
        integer :: nphys
            !! The number of physical tags of an entity.
        integer :: ios
            !! The I/O status flag.

        call read_record(unit, line)
        read(line, *, iostat = ios) counts
        if (ios /= 0) error stop "Invalid Gmsh $Entities block."
        allocate(ent%dim(sum(counts)), ent%tag(sum(counts)), ent%physical(sum(counts)))

        k = 0
        do d = 0, 3
            do j = 1, counts(d + 1)
                call read_record(unit, line)
                k = k + 1
                ent%dim(k) = d
                pos = 1
                ent%tag(k) = take_int(line, pos)
                if (d == 0) then
                    call skip_tokens(line, pos, 3)
                else
                    call skip_tokens(line, pos, 6)
                end if
                nphys = take_int(line, pos)
                ent%physical(k) = 0
                if (nphys > 0) ent%physical(k) = take_int(line, pos)
            end do
        end do
    end subroutine

! ------------------------------------------------------------------------------
    subroutine skip_tokens(line, pos, n)
        !! Advances past `n` tokens of a line.
        character(len=*), intent(in) :: line
            !! The line.
        integer, intent(inout) :: pos
            !! The current position within the line.
        integer, intent(in) :: n
            !! The number of tokens to skip.
        integer :: i
        character(len=:), allocatable :: tok
        do i = 1, n
            tok = next_token(line, pos)
        end do
    end subroutine

! ------------------------------------------------------------------------------
    integer(int32) function entity_physical(ent, edim, etag) result(rst)
        !! Looks up the first physical tag of an MSH 4.1 entity.
        type(entity_table), intent(in) :: ent
            !! The entity table.
        integer(int32), intent(in) :: edim
            !! The entity dimension.
        integer(int32), intent(in) :: etag
            !! The entity tag.
        integer :: i
        rst = -1
        do i = 1, size(ent%tag)
            if (ent%dim(i) == edim .and. ent%tag(i) == etag) then
                rst = ent%physical(i)
                return
            end if
        end do
        error stop "Gmsh element references an undefined entity."
    end function

! ------------------------------------------------------------------------------
    subroutine read_nodes_v2(this, unit, line)
        !! Reads the $Nodes block of an MSH 2.2 file.
        class(gmsh_mesh), intent(inout) :: this
            !! The mesh.
        integer, intent(in) :: unit
            !! The file unit.
        character(len=*), intent(inout) :: line
            !! A work buffer.
        integer :: n
            !! The number of nodes.
        integer :: i
            !! Loop counter.
        integer :: ios
            !! The I/O status flag.

        call read_record(unit, line)
        read(line, *, iostat = ios) n
        if (ios /= 0) error stop "Invalid Gmsh $Nodes block."
        allocate(this%node_tags(n), this%coordinates(3, n))
        do i = 1, n
            call read_record(unit, line)
            read(line, *, iostat = ios) this%node_tags(i), this%coordinates(:,i)
            if (ios /= 0) error stop "Malformed node record in Gmsh file."
        end do
    end subroutine

! ------------------------------------------------------------------------------
    subroutine read_nodes_v4(this, unit, line)
        !! Reads the $Nodes block of an MSH 4.1 file.
        class(gmsh_mesh), intent(inout) :: this
            !! The mesh.
        integer, intent(in) :: unit
            !! The file unit.
        character(len=*), intent(inout) :: line
            !! A work buffer.
        integer(int32) :: nblocks
            !! The number of entity blocks.
        integer(int32) :: nnodes
            !! The total number of nodes.
        integer(int32) :: edim
            !! The entity dimension of the block.
        integer(int32) :: etag
            !! The entity tag of the block.
        integer(int32) :: parametric
            !! Nonzero if the block nodes have parametric coordinates.
        integer(int32) :: nin
            !! The number of nodes in the block.
        integer :: b
            !! Loop counter over blocks.
        integer :: i
            !! Loop counter over nodes.
        integer :: base
            !! The number of nodes read before the current block.
        integer :: ios
            !! The I/O status flag.

        call read_record(unit, line)
        read(line, *, iostat = ios) nblocks, nnodes
        if (ios /= 0) error stop "Invalid Gmsh $Nodes block."
        allocate(this%node_tags(nnodes), this%coordinates(3, nnodes))

        base = 0
        do b = 1, nblocks
            call read_record(unit, line)
            read(line, *, iostat = ios) edim, etag, parametric, nin
            if (ios /= 0) error stop "Invalid Gmsh node block header."
            if (parametric /= 0) error stop "Parametric Gmsh nodes are not supported."
            do i = 1, nin
                call read_record(unit, line)
                read(line, *, iostat = ios) this%node_tags(base + i)
                if (ios /= 0) error stop "Malformed node tag in Gmsh file."
            end do
            do i = 1, nin
                call read_record(unit, line)
                read(line, *, iostat = ios) this%coordinates(:, base + i)
                if (ios /= 0) error stop "Malformed node record in Gmsh file."
            end do
            base = base + nin
        end do
    end subroutine

! ------------------------------------------------------------------------------
    subroutine read_elements_v2(this, unit, line)
        !! Reads the $Elements block of an MSH 2.2 file.  The first physical
        !! tag of each element is used when present.
        class(gmsh_mesh), intent(inout) :: this
            !! The mesh.
        integer, intent(in) :: unit
            !! The file unit.
        character(len=*), intent(inout) :: line
            !! A work buffer.
        integer(int32), dimension(3) :: header
            !! The element id, type, and number of tags.
        integer(int32), allocatable, dimension(:) :: buffer
            !! The element record: id, type, tags, and nodes.
        integer :: n
            !! The number of elements.
        integer :: i
            !! Loop counter.
        integer :: nn
            !! The number of nodes of the element.
        integer :: ntags
            !! The number of tags of the element.
        integer(int32) :: physical
            !! The physical tag of the element.
        integer :: ios
            !! The I/O status flag.

        call read_record(unit, line)
        read(line, *, iostat = ios) n
        if (ios /= 0) error stop "Invalid Gmsh $Elements block."
        allocate(this%elements(n))
        do i = 1, n
            call read_record(unit, line)
            read(line, *, iostat = ios) header
            if (ios /= 0) error stop "Malformed element record in Gmsh file."
            nn = gmsh_nodes_per_element(header(2))
            if (nn == 0) error stop "Unsupported Gmsh element type."
            ntags = header(3)
            allocate(buffer(3 + ntags + nn))
            read(line, *, iostat = ios) buffer
            if (ios /= 0) error stop "Malformed element record in Gmsh file."
            physical = 0
            if (ntags > 0) physical = buffer(4)
            this%elements(i) = new_element(buffer(1), buffer(2), physical, &
                buffer(4 + ntags:3 + ntags + nn))
            deallocate(buffer)
        end do
    end subroutine

! ------------------------------------------------------------------------------
    subroutine read_elements_v4(this, unit, line, ent)
        !! Reads the $Elements block of an MSH 4.1 file.
        class(gmsh_mesh), intent(inout) :: this
            !! The mesh.
        integer, intent(in) :: unit
            !! The file unit.
        character(len=*), intent(inout) :: line
            !! A work buffer.
        type(entity_table), intent(in) :: ent
            !! The entity table used to look up physical tags.
        integer(int32) :: nblocks
            !! The number of entity blocks.
        integer(int32) :: nelem
            !! The total number of elements.
        integer(int32) :: edim
            !! The entity dimension of the block.
        integer(int32) :: etag
            !! The entity tag of the block.
        integer(int32) :: etype
            !! The element type of the block.
        integer(int32) :: nin
            !! The number of elements in the block.
        integer(int32) :: physical
            !! The physical tag of the block.
        integer(int32), allocatable, dimension(:) :: buffer
            !! The element tag followed by its node tags.
        integer :: b
            !! Loop counter over blocks.
        integer :: i
            !! Loop counter over elements.
        integer :: k
            !! The running element index.
        integer :: nn
            !! The number of nodes per element of the block.
        integer :: ios
            !! The I/O status flag.

        call read_record(unit, line)
        read(line, *, iostat = ios) nblocks, nelem
        if (ios /= 0) error stop "Invalid Gmsh $Elements block."
        allocate(this%elements(nelem))

        k = 0
        do b = 1, nblocks
            call read_record(unit, line)
            read(line, *, iostat = ios) edim, etag, etype, nin
            if (ios /= 0) error stop "Invalid Gmsh element block header."
            nn = gmsh_nodes_per_element(etype)
            if (nn == 0) error stop "Unsupported Gmsh element type."
            physical = entity_physical(ent, edim, etag)
            allocate(buffer(nn + 1))
            do i = 1, nin
                call read_record(unit, line)
                read(line, *, iostat = ios) buffer
                if (ios /= 0) error stop "Malformed element record in Gmsh file."
                k = k + 1
                this%elements(k) = new_element(buffer(1), etype, physical, buffer(2:))
            end do
            deallocate(buffer)
        end do
    end subroutine

! ------------------------------------------------------------------------------
    function new_element(id, element_type, physical, nodes) result(rst)
        !! Constructs a [[gmsh_element]].
        integer(int32), intent(in) :: id
            !! The element tag.
        integer(int32), intent(in) :: element_type
            !! The element type code.
        integer(int32), intent(in) :: physical
            !! The physical tag.
        integer(int32), intent(in), dimension(:) :: nodes
            !! The node tags.
        type(gmsh_element) :: rst
            !! The new element.
        rst%id = id
        rst%element_type = element_type
        rst%physical_tag = physical
        rst%node_tags = nodes
    end function

! ------------------------------------------------------------------------------
    subroutine build_node_map(this)
        !! Builds the tag-to-position lookup table.
        class(gmsh_mesh), intent(inout) :: this
            !! The mesh.
        integer :: i
            !! Loop counter.
        integer(int32) :: maxtag
            !! The largest node tag.
        if (any(this%node_tags < 0)) error stop "Negative Gmsh node tags are not supported."
        maxtag = maxval(this%node_tags)
        allocate(this%node_map(0:maxtag))
        this%node_map = 0
        do i = 1, size(this%node_tags)
            this%node_map(this%node_tags(i)) = i
        end do
    end subroutine

! ------------------------------------------------------------------------------
    subroutine validate_elements(this)
        !! Confirms that every element refers only to defined nodes.
        class(gmsh_mesh), intent(in) :: this
            !! The mesh.
        integer :: i
            !! Loop counter over elements.
        integer :: j
            !! Loop counter over element nodes.
        do i = 1, size(this%elements)
            do j = 1, size(this%elements(i)%node_tags)
                if (this%node_position(this%elements(i)%node_tags(j)) == 0) then
                    error stop "Gmsh element references an undefined node."
                end if
            end do
        end do
    end subroutine

end module
