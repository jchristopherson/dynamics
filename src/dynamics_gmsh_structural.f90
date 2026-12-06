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
module dynamics_gmsh_structural
    !! Builds structural finite element models from a [[gmsh_mesh]].  Each
    !! Gmsh physical tag is bound to an element definition by a
    !! [[structural_gmsh_importer]].  A [[structural_gmsh_model]] contains only
    !! the Gmsh nodes referenced by a configured element, in Gmsh node order.
    use iso_fortran_env
    use dynamics_gmsh, only : gmsh_mesh, gmsh_element
    use dynamics_geometry, only : point
    use dynamics_structural, only : node, material, element
    use dynamics_truss_elements, only : truss_element_2d, truss_element_3d
    use dynamics_beam_elements, only : beam_element_2d, beam_element_3d
    use dynamics_discrete_elements, only : spring_element_2d, spring_element_3d, &
        damper_element_2d, damper_element_3d, mass_element_2d, mass_element_3d
    use dynamics_shell_elements, only : triangular_shell_element, &
        rectangular_shell_element
    implicit none
    private
    public :: structural_gmsh_importer
    public :: structural_gmsh_model

    integer, parameter :: kind_truss = 1
        !! Truss property.
    integer, parameter :: kind_beam_2d = 2
        !! Two-dimensional beam property.
    integer, parameter :: kind_beam_3d = 3
        !! Three-dimensional beam property.
    integer, parameter :: kind_spring = 4
        !! Spring property.
    integer, parameter :: kind_damper = 5
        !! Damper property.
    integer, parameter :: kind_mass = 6
        !! Point mass property.
    integer, parameter :: kind_triangle = 7
        !! Triangular shell property.
    integer, parameter :: kind_quad = 8
        !! Rectangular shell property.
    integer, parameter :: gmsh_line = 1
        !! Gmsh two-node line element type.
    integer, parameter :: gmsh_triangle = 2
        !! Gmsh three-node triangle element type.
    integer, parameter :: gmsh_quad = 3
        !! Gmsh four-node quadrilateral element type.
    integer, parameter :: gmsh_point = 15
        !! Gmsh single-node point element type.

! ------------------------------------------------------------------------------
    type :: structural_property
        !! The element definition bound to one Gmsh physical tag.
        private
        integer :: tag = 0
            !! The Gmsh physical tag.
        integer :: kind = 0
            !! The property kind.
        integer :: dof = 0
            !! The degrees of freedom per node.
        integer :: ndim = 0
            !! The number of translational components per node.
        type(material) :: mat
            !! The material.
        real(real64) :: area = 0.0_real64
            !! The cross-sectional area.
        real(real64) :: moi = 0.0_real64
            !! The second moment of area of a two-dimensional beam.
        real(real64) :: inertia(4) = 0.0_real64
            !! The ixx, iyy, izz, and iyz terms of a three-dimensional beam.
        real(real64) :: orient(3) = 0.0_real64
            !! The orientation point of a three-dimensional beam, measured
            !! relative to the first node of each element.
        real(real64) :: thickness = 0.0_real64
            !! The shell thickness.
        real(real64) :: scalar = 0.0_real64
            !! The stiffness, damping coefficient, or mass.
    end type

! ------------------------------------------------------------------------------
    type :: element_holder
        !! Holds one polymorphic element so that a mixed set can be stored.
        private
        class(element), allocatable :: item
            !! The element.
    end type

! ------------------------------------------------------------------------------
    type :: structural_gmsh_model
        !! A structural model built from a Gmsh mesh.  Nodes appear in Gmsh
        !! node order, restricted to the nodes referenced by an element.
        private
        type(node), allocatable, dimension(:) :: m_nodes
            !! The model nodes.
        integer, allocatable, dimension(:) :: m_ndim
            !! The translational components of each model node.
        integer, allocatable, dimension(:) :: m_map
            !! The model node index of each Gmsh node, or zero if unused.
        type(element_holder), allocatable, dimension(:) :: m_elements
            !! The model elements.
    contains
        procedure, public :: node_count => model_node_count
            !! Gets the number of model nodes.
        procedure, public :: element_count => model_element_count
            !! Gets the number of model elements.
        procedure, public :: get_node => model_get_node
            !! Gets a model node.
        procedure, public :: get_element => model_get_element
            !! Gets a copy of a model element.
        procedure, public :: displacement_field => model_displacement_field
            !! Extracts the translational displacements of each Gmsh node.
    end type

! ------------------------------------------------------------------------------
    type :: structural_gmsh_importer
        !! Maps Gmsh physical tags to structural element definitions.  Elements
        !! whose physical tag has no definition are skipped.  All elements that
        !! share a node must agree on its degrees of freedom.
        private
        type(structural_property), allocatable, dimension(:) :: props
            !! The configured element definitions.
    contains
        procedure, public :: add_truss => importer_add_truss
            !! Adds a truss element for a physical tag.
        procedure, public :: add_beam_2d => importer_add_beam_2d
            !! Adds a two-dimensional beam element for a physical tag.
        procedure, public :: add_beam_3d => importer_add_beam_3d
            !! Adds a three-dimensional beam element for a physical tag.
        procedure, public :: add_spring => importer_add_spring
            !! Adds a spring element for a physical tag.
        procedure, public :: add_damper => importer_add_damper
            !! Adds a damper element for a physical tag.
        procedure, public :: add_point_mass => importer_add_mass
            !! Adds a point mass for a physical tag.
        procedure, public :: add_triangular_shell => importer_add_triangle
            !! Adds a triangular shell element for a physical tag.
        procedure, public :: add_rectangular_shell => importer_add_quad
            !! Adds a rectangular shell element for a physical tag.
        procedure, public :: build => importer_build
            !! Builds a structural model from a Gmsh mesh.
    end type

contains
! ------------------------------------------------------------------------------
    integer function find_property(this, tag) result(rst)
        !! Gets the index of the property for a physical tag, or zero if none.
        type(structural_gmsh_importer), intent(in) :: this
            !! The importer.
        integer, intent(in) :: tag
            !! The physical tag.
        integer :: i
            !! Loop counter.
        rst = 0
        if (.not.allocated(this%props)) return
        do i = 1, size(this%props)
            if (this%props(i)%tag == tag) then
                rst = i
                return
            end if
        end do
    end function

! ------------------------------------------------------------------------------
    subroutine add_property(this, prop)
        !! Appends a property.  A physical tag may be configured only once.
        type(structural_gmsh_importer), intent(inout) :: this
            !! The importer.
        type(structural_property), intent(in) :: prop
            !! The property to add.
        type(structural_property), allocatable, dimension(:) :: temp
            !! Storage for the enlarged property list.
        integer :: i
            !! Loop counter.
        integer :: n
            !! The current number of properties.

        if (find_property(this, prop%tag) > 0) then
            error stop "Physical tag already has a structural element definition."
        end if
        n = 0
        if (allocated(this%props)) n = size(this%props)
        allocate(temp(n + 1))
        do i = 1, n
            temp(i) = this%props(i)
        end do
        temp(n + 1) = prop
        call move_alloc(temp, this%props)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine importer_add_truss(this, tag, ndim, young, poisson, density, area)
        !! Adds a truss element definition for a physical tag.
        class(structural_gmsh_importer), intent(inout) :: this
            !! The importer.
        integer, intent(in) :: tag
            !! The Gmsh physical tag of the line elements.
        integer, intent(in) :: ndim
            !! The dimensionality, either 2 or 3.
        real(real64), intent(in) :: young
            !! The modulus of elasticity.
        real(real64), intent(in) :: poisson
            !! Poisson's ratio.
        real(real64), intent(in) :: density
            !! The mass density.
        real(real64), intent(in) :: area
            !! The cross-sectional area.
        type(structural_property) :: prop
            !! The new property.
        if (ndim /= 2 .and. ndim /= 3) error stop "Truss dimensionality must be 2 or 3."
        prop%tag = tag
        prop%kind = kind_truss
        prop%dof = ndim
        prop%ndim = ndim
        prop%mat = material(young, poisson, density)
        prop%area = area
        call add_property(this, prop)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine importer_add_beam_2d(this, tag, young, poisson, density, area, moi)
        !! Adds a two-dimensional beam element definition for a physical tag.
        !! Each node has three degrees of freedom: ux, uy, and rz.
        class(structural_gmsh_importer), intent(inout) :: this
            !! The importer.
        integer, intent(in) :: tag
            !! The Gmsh physical tag of the line elements.
        real(real64), intent(in) :: young
            !! The modulus of elasticity.
        real(real64), intent(in) :: poisson
            !! Poisson's ratio.
        real(real64), intent(in) :: density
            !! The mass density.
        real(real64), intent(in) :: area
            !! The cross-sectional area.
        real(real64), intent(in) :: moi
            !! The second moment of area.
        type(structural_property) :: prop
            !! The new property.
        prop%tag = tag
        prop%kind = kind_beam_2d
        prop%dof = 3
        prop%ndim = 2
        prop%mat = material(young, poisson, density)
        prop%area = area
        prop%moi = moi
        call add_property(this, prop)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine importer_add_beam_3d(this, tag, young, poisson, density, area, &
        ixx, iyy, izz, iyz, orient)
        !! Adds a three-dimensional beam element definition for a physical tag.
        !! Each node has six degrees of freedom.
        class(structural_gmsh_importer), intent(inout) :: this
            !! The importer.
        integer, intent(in) :: tag
            !! The Gmsh physical tag of the line elements.
        real(real64), intent(in) :: young
            !! The modulus of elasticity.
        real(real64), intent(in) :: poisson
            !! Poisson's ratio.
        real(real64), intent(in) :: density
            !! The mass density.
        real(real64), intent(in) :: area
            !! The cross-sectional area.
        real(real64), intent(in) :: ixx
            !! The polar second moment of area.
        real(real64), intent(in) :: iyy
            !! The second moment of area about local y.
        real(real64), intent(in) :: izz
            !! The second moment of area about local z.
        real(real64), intent(in) :: iyz
            !! The product of area.
        real(real64), intent(in), dimension(3) :: orient
            !! A point, measured relative to the first node of each element,
            !! toward which the local z-axis of the beam points.  Because the
            !! point is relative, a single direction applies to every element
            !! with this tag; it must not be parallel to any of the elements.
        type(structural_property) :: prop
            !! The new property.
        prop%tag = tag
        prop%kind = kind_beam_3d
        prop%dof = 6
        prop%ndim = 3
        prop%mat = material(young, poisson, density)
        prop%area = area
        prop%inertia = [ixx, iyy, izz, iyz]
        prop%orient = orient
        call add_property(this, prop)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine importer_add_spring(this, tag, ndim, stiffness)
        !! Adds a spring element definition for a physical tag.
        class(structural_gmsh_importer), intent(inout) :: this
            !! The importer.
        integer, intent(in) :: tag
            !! The Gmsh physical tag of the line elements.
        integer, intent(in) :: ndim
            !! The dimensionality, either 2 or 3.
        real(real64), intent(in) :: stiffness
            !! The spring stiffness.
        type(structural_property) :: prop
            !! The new property.
        if (ndim /= 2 .and. ndim /= 3) error stop "Spring dimensionality must be 2 or 3."
        prop%tag = tag
        prop%kind = kind_spring
        prop%dof = ndim
        prop%ndim = ndim
        prop%scalar = stiffness
        call add_property(this, prop)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine importer_add_damper(this, tag, ndim, damping)
        !! Adds a damper element definition for a physical tag.
        class(structural_gmsh_importer), intent(inout) :: this
            !! The importer.
        integer, intent(in) :: tag
            !! The Gmsh physical tag of the line elements.
        integer, intent(in) :: ndim
            !! The dimensionality, either 2 or 3.
        real(real64), intent(in) :: damping
            !! The damping coefficient.
        type(structural_property) :: prop
            !! The new property.
        if (ndim /= 2 .and. ndim /= 3) error stop "Damper dimensionality must be 2 or 3."
        prop%tag = tag
        prop%kind = kind_damper
        prop%dof = ndim
        prop%ndim = ndim
        prop%scalar = damping
        call add_property(this, prop)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine importer_add_mass(this, tag, ndim, mass)
        !! Adds a point mass definition for a physical tag.
        class(structural_gmsh_importer), intent(inout) :: this
            !! The importer.
        integer, intent(in) :: tag
            !! The Gmsh physical tag of the point elements.
        integer, intent(in) :: ndim
            !! The dimensionality, either 2 or 3.
        real(real64), intent(in) :: mass
            !! The point mass.
        type(structural_property) :: prop
            !! The new property.
        if (ndim /= 2 .and. ndim /= 3) error stop "Mass dimensionality must be 2 or 3."
        prop%tag = tag
        prop%kind = kind_mass
        prop%dof = ndim
        prop%ndim = ndim
        prop%scalar = mass
        call add_property(this, prop)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine importer_add_triangle(this, tag, young, poisson, density, thickness)
        !! Adds a triangular shell element definition for a physical tag.
        !! Each node has six degrees of freedom.
        class(structural_gmsh_importer), intent(inout) :: this
            !! The importer.
        integer, intent(in) :: tag
            !! The Gmsh physical tag of the triangular elements.
        real(real64), intent(in) :: young
            !! The modulus of elasticity.
        real(real64), intent(in) :: poisson
            !! Poisson's ratio.
        real(real64), intent(in) :: density
            !! The mass density.
        real(real64), intent(in) :: thickness
            !! The shell thickness.
        type(structural_property) :: prop
            !! The new property.
        prop%tag = tag
        prop%kind = kind_triangle
        prop%dof = 6
        prop%ndim = 3
        prop%mat = material(young, poisson, density)
        prop%thickness = thickness
        call add_property(this, prop)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine importer_add_quad(this, tag, young, poisson, density, thickness)
        !! Adds a rectangular shell element definition for a physical tag.
        !! Each node has six degrees of freedom.
        class(structural_gmsh_importer), intent(inout) :: this
            !! The importer.
        integer, intent(in) :: tag
            !! The Gmsh physical tag of the quadrilateral elements.
        real(real64), intent(in) :: young
            !! The modulus of elasticity.
        real(real64), intent(in) :: poisson
            !! Poisson's ratio.
        real(real64), intent(in) :: density
            !! The mass density.
        real(real64), intent(in) :: thickness
            !! The shell thickness.
        type(structural_property) :: prop
            !! The new property.
        prop%tag = tag
        prop%kind = kind_quad
        prop%dof = 6
        prop%ndim = 3
        prop%mat = material(young, poisson, density)
        prop%thickness = thickness
        call add_property(this, prop)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine check_element_type(kind, gmsh_type)
        !! Confirms that a Gmsh element type matches a property kind.
        integer, intent(in) :: kind
            !! The property kind.
        integer, intent(in) :: gmsh_type
            !! The Gmsh element type.
        select case (kind)
        case (kind_mass)
            if (gmsh_type /= gmsh_point) error stop "Point mass requires a Gmsh point element."
        case (kind_triangle)
            if (gmsh_type /= gmsh_triangle) error stop "Triangular shell requires a Gmsh triangle element."
        case (kind_quad)
            if (gmsh_type /= gmsh_quad) error stop "Rectangular shell requires a Gmsh quadrilateral element."
        case default
            if (gmsh_type /= gmsh_line) error stop "Truss, beam, spring, and damper require Gmsh line elements."
        end select
    end subroutine

! ------------------------------------------------------------------------------
    subroutine claim_node(dof, ndim, new_dof, new_ndim)
        !! Assigns the degrees of freedom of a node the first time it is
        !! referenced and confirms that later references agree.
        integer, intent(inout) :: dof
            !! The degrees of freedom of the node, or zero if unassigned.
        integer, intent(inout) :: ndim
            !! The translational components of the node, or zero if unassigned.
        integer, intent(in) :: new_dof
            !! The degrees of freedom requested by an element.
        integer, intent(in) :: new_ndim
            !! The translational components requested by an element.
        if (dof == 0) then
            dof = new_dof
            ndim = new_ndim
        else if (dof /= new_dof .or. ndim /= new_ndim) then
            error stop "Node is shared by elements with incompatible degrees of freedom."
        end if
    end subroutine

! ------------------------------------------------------------------------------
    subroutine allocate_element(prop, nodes, idx, holder)
        !! Creates the element for a property from the model nodes it references.
        type(structural_property), intent(in) :: prop
            !! The property.
        type(node), intent(in), dimension(:) :: nodes
            !! The model nodes.
        integer, intent(in), dimension(:) :: idx
            !! The model node indices of the element, in element order.
        type(element_holder), intent(inout) :: holder
            !! The holder that receives the element.

        select case (prop%kind)
        case (kind_truss)
            if (prop%ndim == 2) then
                allocate(holder%item, source = truss_element_2d(prop%mat, &
                    prop%area, nodes(idx(1)), nodes(idx(2))))
            else
                allocate(holder%item, source = truss_element_3d(prop%mat, &
                    prop%area, nodes(idx(1)), nodes(idx(2))))
            end if
        case (kind_beam_2d)
            allocate(holder%item, source = beam_element_2d(prop%mat, prop%area, &
                prop%moi, nodes(idx(1)), nodes(idx(2))))
        case (kind_beam_3d)
            allocate(holder%item, source = beam_element_3d(prop%mat, prop%area, &
                prop%inertia(1), prop%inertia(2), prop%inertia(3), prop%inertia(4), &
                nodes(idx(1)), nodes(idx(2)), &
                point(prop%orient(1), prop%orient(2), prop%orient(3))))
        case (kind_spring)
            if (prop%ndim == 2) then
                allocate(holder%item, source = spring_element_2d(prop%scalar, &
                    nodes(idx(1)), nodes(idx(2))))
            else
                allocate(holder%item, source = spring_element_3d(prop%scalar, &
                    nodes(idx(1)), nodes(idx(2))))
            end if
        case (kind_damper)
            if (prop%ndim == 2) then
                allocate(holder%item, source = damper_element_2d(prop%scalar, &
                    nodes(idx(1)), nodes(idx(2))))
            else
                allocate(holder%item, source = damper_element_3d(prop%scalar, &
                    nodes(idx(1)), nodes(idx(2))))
            end if
        case (kind_mass)
            if (prop%ndim == 2) then
                allocate(holder%item, source = mass_element_2d(prop%scalar, nodes(idx(1))))
            else
                allocate(holder%item, source = mass_element_3d(prop%scalar, nodes(idx(1))))
            end if
        case (kind_triangle)
            allocate(holder%item, source = triangular_shell_element(prop%mat, &
                prop%thickness, nodes(idx(1)), nodes(idx(2)), nodes(idx(3))))
        case (kind_quad)
            allocate(holder%item, source = rectangular_shell_element(prop%mat, &
                prop%thickness, nodes(idx(1)), nodes(idx(2)), nodes(idx(3)), &
                nodes(idx(4))))
        end select
    end subroutine

! ------------------------------------------------------------------------------
    subroutine importer_build(this, gmsh, model)
        !! Builds a structural model from a Gmsh mesh.  Only elements whose
        !! physical tag has a definition are included.  An error stop condition
        !! is triggered for mismatched element types, incompatible node DOFs,
        !! or missing nodes.
        class(structural_gmsh_importer), intent(in) :: this
            !! The importer.
        type(gmsh_mesh), intent(in) :: gmsh
            !! The Gmsh mesh.
        type(structural_gmsh_model), intent(out) :: model
            !! The structural model.
        type(gmsh_element) :: elem
            !! The current Gmsh element.
        integer(int32), allocatable, dimension(:) :: tags
            !! The node tags of the current element.
        integer, allocatable, dimension(:) :: ndof
            !! The DOFs of each Gmsh node, or zero if unused.
        integer, allocatable, dimension(:) :: ndim
            !! The translational components of each Gmsh node.
        integer, allocatable, dimension(:) :: map
            !! The model index of each Gmsh node, or zero if unused.
        integer :: idx(4)
            !! The model indices of the current element nodes.
        integer :: i
            !! Loop counter over nodes and elements.
        integer :: j
            !! Loop counter over the nodes of an element.
        integer :: k
            !! The index of the next model element.
        integer :: m
            !! The number of model nodes.
        integer :: n
            !! The number of model elements.
        integer :: p
            !! The index of the property of the current element.
        integer :: pos
            !! The Gmsh position of a node.
        real(real64) :: x(3)
            !! The coordinates of a node.

        allocate(ndof(gmsh%node_count()), source = 0)
        allocate(ndim(gmsh%node_count()), source = 0)
        n = 0
        do i = 1, gmsh%element_count()
            elem = gmsh%get_element(i)
            p = find_property(this, elem%get_physical_tag())
            if (p == 0) cycle
            call check_element_type(this%props(p)%kind, elem%get_type())
            n = n + 1
            tags = elem%get_node_tags()
            do j = 1, size(tags)
                pos = gmsh%node_position(tags(j))
                call claim_node(ndof(pos), ndim(pos), this%props(p)%dof, &
                    this%props(p)%ndim)
            end do
        end do

        allocate(map(gmsh%node_count()), source = 0)
        m = 0
        do i = 1, gmsh%node_count()
            if (ndof(i) == 0) cycle
            m = m + 1
            map(i) = m
        end do

        allocate(model%m_nodes(m), model%m_ndim(m), model%m_elements(n))
        model%m_map = map
        do i = 1, gmsh%node_count()
            if (map(i) == 0) cycle
            x = gmsh%get_node_coordinates(i)
            model%m_nodes(map(i)) = node(gmsh%get_node_tag(i), ndof(i), x(1), x(2), x(3))
            model%m_ndim(map(i)) = ndim(i)
        end do

        k = 0
        do i = 1, gmsh%element_count()
            elem = gmsh%get_element(i)
            p = find_property(this, elem%get_physical_tag())
            if (p == 0) cycle
            k = k + 1
            tags = elem%get_node_tags()
            do j = 1, size(tags)
                idx(j) = map(gmsh%node_position(tags(j)))
            end do
            call allocate_element(this%props(p), model%m_nodes, idx(1:size(tags)), &
                model%m_elements(k))
        end do
    end subroutine

! ------------------------------------------------------------------------------
    integer function model_node_count(this) result(rst)
        !! Gets the number of model nodes.
        class(structural_gmsh_model), intent(in) :: this
            !! The model.
        rst = size(this%m_nodes)
    end function

! ------------------------------------------------------------------------------
    integer function model_element_count(this) result(rst)
        !! Gets the number of model elements.
        class(structural_gmsh_model), intent(in) :: this
            !! The model.
        rst = size(this%m_elements)
    end function

! ------------------------------------------------------------------------------
    function model_get_node(this, i) result(rst)
        !! Gets a model node.
        class(structural_gmsh_model), intent(in) :: this
            !! The model.
        integer, intent(in) :: i
            !! The model node index, one-based.
        type(node) :: rst
            !! The node.
        rst = this%m_nodes(i)
    end function

! ------------------------------------------------------------------------------
    function model_get_element(this, i) result(rst)
        !! Gets a copy of a model element.  The returned element has its
        !! dynamic type, so it can be passed to the polymorphic assembly
        !! routines one element at a time.
        class(structural_gmsh_model), intent(in) :: this
            !! The model.
        integer, intent(in) :: i
            !! The element index, one-based.
        class(element), allocatable :: rst
            !! The element.
        allocate(rst, source = this%m_elements(i)%item)
    end function

! ------------------------------------------------------------------------------
    subroutine model_displacement_field(this, q, displacements)
        !! Extracts the translational displacements of each Gmsh node from a
        !! global solution vector.  Columns follow Gmsh node order, so the
        !! result matches the point ordering of the Gmsh mesh.  Translational
        !! DOFs are assumed to precede the rotational DOFs of each node.  Rows
        !! beyond a node's dimensionality, and unreferenced nodes, are zero.
        class(structural_gmsh_model), intent(in) :: this
            !! The model.
        real(real64), intent(in), dimension(:) :: q
            !! The global solution vector, indexed by equation number.
        real(real64), intent(out), dimension(:,:) :: displacements
            !! The displacements, with rows ux, uy, uz and one column per Gmsh node.
        integer, allocatable, dimension(:) :: offsets
            !! The first global equation of each model node, less one.
        integer :: i
            !! Loop counter.
        integer :: j
            !! Loop counter over translational components.
        integer :: m
            !! The model index of a Gmsh node.
        integer :: total
            !! The total number of global degrees of freedom.

        if (size(displacements, 1) /= 3 .or. size(displacements, 2) /= size(this%m_map)) then
            error stop "Displacement array must be 3 by Gmsh node count."
        end if
        allocate(offsets(size(this%m_nodes)))
        total = 0
        do m = 1, size(this%m_nodes)
            offsets(m) = total
            total = total + this%m_nodes(m)%dof
        end do
        if (size(q) < total) error stop "Solution vector is smaller than the model."

        displacements = 0.0_real64
        do i = 1, size(this%m_map)
            m = this%m_map(i)
            if (m == 0) cycle
            do j = 1, this%m_ndim(m)
                displacements(j, i) = q(offsets(m) + j)
            end do
        end do
    end subroutine

end module
