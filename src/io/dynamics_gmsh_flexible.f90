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
module dynamics_gmsh_flexible
    !! Builds flexible-body finite element meshes from a [[gmsh_mesh]].  Each
    !! Gmsh physical tag is bound to an element property (a beam, spring,
    !! damper, or point mass) by a [[flexible_gmsh_importer]].  The importer
    !! owns the materials used by its beams, so it must outlive any mesh it
    !! builds.
    use iso_fortran_env
    use dynamics_gmsh, only : gmsh_mesh, gmsh_element
    use dynamics_flexible_body_types, only : degree_of_freedom, &
        DOF_UX, DOF_UY, DOF_UZ
    use dynamics_flexible_materials, only : flexible_material, &
        linear_elastic_isotropic_material
    use dynamics_flexible_assembly, only : finite_element_mesh
    use dynamics_flexible_beam_elements, only : euler_bernoulli_beam_element, &
        timoshenko_beam_element
    use dynamics_flexible_discrete_elements, only : flexible_spring_element, &
        flexible_damper_element, flexible_point_mass_element
    implicit none
    private
    public :: flexible_gmsh_importer
    public :: flexible_displacement_field

    integer, parameter :: kind_eb = 1
        !! Euler-Bernoulli beam property.
    integer, parameter :: kind_tm = 2
        !! Timoshenko beam property.
    integer, parameter :: kind_spring = 3
        !! Spring property.
    integer, parameter :: kind_damper = 4
        !! Damper property.
    integer, parameter :: kind_mass = 5
        !! Point mass property.
    integer, parameter :: gmsh_line = 1
        !! Gmsh two-node line element type.
    integer, parameter :: gmsh_point = 15
        !! Gmsh single-node point element type.

! ------------------------------------------------------------------------------
    type :: flexible_property
        !! The element definition bound to one Gmsh physical tag.
        private
        integer :: tag = 0
            !! The Gmsh physical tag.
        integer :: kind = 0
            !! The property kind.
        real(real64) :: area = 0.0_real64
            !! The beam cross-sectional area.
        real(real64) :: torsion = 0.0_real64
            !! The beam torsion constant.
        real(real64) :: iyy = 0.0_real64
            !! The beam second moment of area about local y.
        real(real64) :: izz = 0.0_real64
            !! The beam second moment of area about local z.
        real(real64) :: shear_y = 1.0_real64
            !! The Timoshenko shear factor about local y.
        real(real64) :: shear_z = 1.0_real64
            !! The Timoshenko shear factor about local z.
        real(real64) :: ydir(3) = [0.0_real64, 1.0_real64, 0.0_real64]
            !! The global direction defining local y for beams.
        real(real64) :: scalar = 0.0_real64
            !! The stiffness, damping coefficient, or mass.
        class(flexible_material), pointer :: material => null()
            !! The beam material, owned by the importer.
    end type

! ------------------------------------------------------------------------------
    type :: flexible_gmsh_importer
        !! Maps Gmsh physical tags to flexible-body element definitions and
        !! builds a [[finite_element_mesh]] from a Gmsh mesh.  Every Gmsh node
        !! becomes a node-table entry in Gmsh node order.  Elements whose
        !! physical tag has no definition are skipped.
        private
        type(flexible_property), allocatable, dimension(:) :: props
            !! The configured element definitions.
    contains
        procedure, public :: add_euler_bernoulli_beam => importer_add_eb
            !! Adds an Euler-Bernoulli beam for a physical tag.
        procedure, public :: add_timoshenko_beam => importer_add_tm
            !! Adds a Timoshenko beam for a physical tag.
        procedure, public :: add_spring => importer_add_spring
            !! Adds a follower spring for a physical tag.
        procedure, public :: add_damper => importer_add_damper
            !! Adds a follower damper for a physical tag.
        procedure, public :: add_point_mass => importer_add_mass
            !! Adds a point mass for a physical tag.
        procedure, public :: build => importer_build
            !! Builds the finite element mesh from a Gmsh mesh.
        final :: importer_finalize
    end type

contains
! ------------------------------------------------------------------------------
    integer function find_property(this, tag) result(rst)
        !! Gets the index of the property for a physical tag, or zero if none.
        type(flexible_gmsh_importer), intent(in) :: this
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
        type(flexible_gmsh_importer), intent(inout) :: this
            !! The importer.
        type(flexible_property), intent(in) :: prop
            !! The property to add.
        type(flexible_property), allocatable, dimension(:) :: temp
            !! Storage for the enlarged property list.
        integer :: i
            !! Loop counter.
        integer :: n
            !! The current number of properties.

        if (find_property(this, prop%tag) > 0) then
            error stop "Physical tag already has a flexible-body definition."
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
    subroutine importer_add_eb(this, tag, young, poisson, density, area, &
        torsion, iyy, izz, ydir)
        !! Adds an Euler-Bernoulli beam definition for a physical tag.
        class(flexible_gmsh_importer), intent(inout) :: this
            !! The importer.
        integer, intent(in) :: tag
            !! The Gmsh physical tag of the line elements.
        real(real64), intent(in) :: young
            !! The elastic modulus.
        real(real64), intent(in) :: poisson
            !! Poisson's ratio.
        real(real64), intent(in) :: density
            !! The mass density.
        real(real64), intent(in) :: area
            !! The cross-sectional area.
        real(real64), intent(in) :: torsion
            !! The Saint-Venant torsion constant.
        real(real64), intent(in) :: iyy
            !! The second moment of area about local y.
        real(real64), intent(in) :: izz
            !! The second moment of area about local z.
        real(real64), intent(in), dimension(3) :: ydir
            !! The global direction defining local y.
        type(flexible_property) :: prop
            !! The new property.

        prop%tag = tag
        prop%kind = kind_eb
        prop%area = area
        prop%torsion = torsion
        prop%iyy = iyy
        prop%izz = izz
        prop%ydir = ydir
        allocate(prop%material, source = linear_elastic_isotropic_material(young, poisson, density))
        call add_property(this, prop)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine importer_add_tm(this, tag, young, poisson, density, area, &
        torsion, iyy, izz, ydir, shear_y, shear_z)
        !! Adds a Timoshenko beam definition for a physical tag.
        class(flexible_gmsh_importer), intent(inout) :: this
            !! The importer.
        integer, intent(in) :: tag
            !! The Gmsh physical tag of the line elements.
        real(real64), intent(in) :: young
            !! The elastic modulus.
        real(real64), intent(in) :: poisson
            !! Poisson's ratio.
        real(real64), intent(in) :: density
            !! The mass density.
        real(real64), intent(in) :: area
            !! The cross-sectional area.
        real(real64), intent(in) :: torsion
            !! The Saint-Venant torsion constant.
        real(real64), intent(in) :: iyy
            !! The second moment of area about local y.
        real(real64), intent(in) :: izz
            !! The second moment of area about local z.
        real(real64), intent(in), dimension(3) :: ydir
            !! The global direction defining local y.
        real(real64), intent(in) :: shear_y
            !! The shear correction factor about local y.
        real(real64), intent(in) :: shear_z
            !! The shear correction factor about local z.
        type(flexible_property) :: prop
            !! The new property.

        prop%tag = tag
        prop%kind = kind_tm
        prop%area = area
        prop%torsion = torsion
        prop%iyy = iyy
        prop%izz = izz
        prop%ydir = ydir
        prop%shear_y = shear_y
        prop%shear_z = shear_z
        allocate(prop%material, source = linear_elastic_isotropic_material(young, poisson, density))
        call add_property(this, prop)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine importer_add_spring(this, tag, stiffness)
        !! Adds a follower spring definition for a physical tag.
        class(flexible_gmsh_importer), intent(inout) :: this
            !! The importer.
        integer, intent(in) :: tag
            !! The Gmsh physical tag of the line elements.
        real(real64), intent(in) :: stiffness
            !! The spring stiffness.
        type(flexible_property) :: prop
            !! The new property.
        prop%tag = tag
        prop%kind = kind_spring
        prop%scalar = stiffness
        call add_property(this, prop)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine importer_add_damper(this, tag, damping)
        !! Adds a follower damper definition for a physical tag.
        class(flexible_gmsh_importer), intent(inout) :: this
            !! The importer.
        integer, intent(in) :: tag
            !! The Gmsh physical tag of the line elements.
        real(real64), intent(in) :: damping
            !! The damping coefficient.
        type(flexible_property) :: prop
            !! The new property.
        prop%tag = tag
        prop%kind = kind_damper
        prop%scalar = damping
        call add_property(this, prop)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine importer_add_mass(this, tag, mass)
        !! Adds a point mass definition for a physical tag.
        class(flexible_gmsh_importer), intent(inout) :: this
            !! The importer.
        integer, intent(in) :: tag
            !! The Gmsh physical tag of the point elements.
        real(real64), intent(in) :: mass
            !! The point mass.
        type(flexible_property) :: prop
            !! The new property.
        prop%tag = tag
        prop%kind = kind_mass
        prop%scalar = mass
        call add_property(this, prop)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine importer_finalize(this)
        !! Releases the materials owned by the importer.
        type(flexible_gmsh_importer), intent(inout) :: this
            !! The importer.
        integer :: i
            !! Loop counter.
        if (.not.allocated(this%props)) return
        do i = 1, size(this%props)
            if (associated(this%props(i)%material)) deallocate(this%props(i)%material)
        end do
    end subroutine

! ------------------------------------------------------------------------------
    subroutine importer_build(this, gmsh, mesh)
        !! Builds a [[finite_element_mesh]] from a Gmsh mesh.  An error stop
        !! condition is triggered if an element type does not match its
        !! property (line elements for beams, springs, and dampers; point
        !! elements for masses), or if a referenced node is missing.
        class(flexible_gmsh_importer), intent(in) :: this
            !! The importer.
        type(gmsh_mesh), intent(in) :: gmsh
            !! The Gmsh mesh.
        type(finite_element_mesh), intent(out) :: mesh
            !! The flexible-body mesh.
        type(gmsh_element) :: elem
            !! The current Gmsh element.
        integer(int32), allocatable, dimension(:) :: tags
            !! The node tags of the current element.
        integer :: i
            !! Loop counter over nodes and elements.
        integer :: k
            !! The index of the next flexible-body element.
        integer :: n
            !! The number of flexible-body elements.
        integer :: p
            !! The index of the property of the current element.
        integer :: n1
            !! The node-table position of the first node.
        integer :: n2
            !! The node-table position of the second node.

        n = 0
        do i = 1, gmsh%element_count()
            elem = gmsh%get_element(i)
            if (find_property(this, elem%get_physical_tag()) > 0) n = n + 1
        end do

        mesh = finite_element_mesh(gmsh%node_count(), n)
        do i = 1, gmsh%node_count()
            mesh%nodes(i)%id = gmsh%get_node_tag(i)
            mesh%nodes(i)%coordinates = gmsh%get_node_coordinates(i)
        end do

        k = 0
        do i = 1, gmsh%element_count()
            elem = gmsh%get_element(i)
            p = find_property(this, elem%get_physical_tag())
            if (p == 0) cycle
            k = k + 1
            tags = elem%get_node_tags()
            n1 = gmsh%node_position(tags(1))
            if (this%props(p)%kind == kind_mass) then
                if (elem%get_type() /= gmsh_point) error stop "Point mass requires a Gmsh point element."
                call mesh%assign_element(k, flexible_point_mass_element(n1, this%props(p)%scalar))
                cycle
            end if

            if (elem%get_type() /= gmsh_line) error stop "Beam, spring, and damper require Gmsh line elements."
            n2 = gmsh%node_position(tags(2))
            select case (this%props(p)%kind)
            case (kind_eb)
                call mesh%assign_element(k, euler_bernoulli_beam_element(this%props(p)%material, &
                    this%props(p)%area, this%props(p)%torsion, this%props(p)%iyy, &
                    this%props(p)%izz, n1, n2, this%props(p)%ydir))
            case (kind_tm)
                call mesh%assign_element(k, timoshenko_beam_element(this%props(p)%material, &
                    this%props(p)%area, this%props(p)%torsion, this%props(p)%iyy, &
                    this%props(p)%izz, n1, n2, this%props(p)%ydir, &
                    this%props(p)%shear_y, this%props(p)%shear_z))
            case (kind_spring)
                call mesh%assign_element(k, flexible_spring_element(n1, n2, this%props(p)%scalar))
            case (kind_damper)
                call mesh%assign_element(k, flexible_damper_element(n1, n2, this%props(p)%scalar))
            end select
        end do
    end subroutine

! ------------------------------------------------------------------------------
    subroutine flexible_displacement_field(mesh, q, displacements)
        !! Extracts the translational displacements of each node from a global
        !! solution vector.  Columns follow the node-table order of the mesh,
        !! which is the Gmsh node order.  Nodes that no element references have
        !! no DOFs and are reported as zero.
        type(finite_element_mesh), intent(in) :: mesh
            !! The flexible-body mesh.
        real(real64), intent(in), dimension(:) :: q
            !! The global solution vector, indexed by equation number.
        real(real64), intent(out), dimension(:,:) :: displacements
            !! The displacements, with one column per node and rows ux, uy, uz.
        integer, allocatable, dimension(:) :: offsets
            !! The global DOF offsets by node.
        integer, allocatable, dimension(:) :: positions
            !! The node-table positions with DOFs.
        integer, allocatable, dimension(:) :: components
            !! The requested components, three per used node.
        type(degree_of_freedom), allocatable, dimension(:) :: dofs
            !! The resolved DOFs.
        integer :: i
            !! Loop counter.
        integer :: j
            !! Loop counter over components.
        integer :: m
            !! The number of nodes with DOFs.

        if (size(displacements, 1) /= 3 .or. size(displacements, 2) /= size(mesh%nodes)) then
            error stop "Displacement array must be 3 by node count."
        end if
        displacements = 0.0_real64
        call mesh%number_dofs(offsets)

        m = 0
        do i = 1, size(mesh%nodes)
            if (offsets(i + 1) > offsets(i)) m = m + 1
        end do
        if (m == 0) return

        allocate(positions(m), components(3 * m))
        m = 0
        do i = 1, size(mesh%nodes)
            if (offsets(i + 1) == offsets(i)) cycle
            m = m + 1
            positions(m) = i
            do j = 1, 3
                components(3 * (m - 1) + j) = DOF_UX + j - 1
            end do
        end do

        call mesh%resolve_dofs(repeat_positions(positions), components, dofs)
        do i = 1, m
            do j = 1, 3
                displacements(j, positions(i)) = q(dofs(3 * (i - 1) + j)%equation_id)
            end do
        end do
    end subroutine

! ------------------------------------------------------------------------------
    pure function repeat_positions(positions) result(rst)
        !! Repeats each node position three times, once per translational DOF.
        integer, intent(in), dimension(:) :: positions
            !! The node-table positions.
        integer, allocatable, dimension(:) :: rst
            !! The expanded positions.
        integer :: i
            !! Loop counter.
        allocate(rst(3 * size(positions)))
        do i = 1, size(positions)
            rst(3 * (i - 1) + 1:3 * i) = positions(i)
        end do
    end function

end module
