## Input/Output Modules

The input/output modules connect the finite-element routines to external pre- and post-processing tools: [Gmsh](https://gmsh.info/) for mesh generation and [ParaView](https://www.paraview.org/) for visualization. The modules can be used directly, or through the `dynamics` umbrella module used by the examples.

* **`dynamics_gmsh`** reads Gmsh mesh files written in the ASCII MSH 2.2 or MSH 4.1 formats into a `gmsh_mesh`. Each `gmsh_element` retains its Gmsh element type code, its physical group tag, and its Gmsh node tags, so the regions defined in Gmsh can be identified after the mesh is read.
* **`dynamics_gmsh_structural`** builds structural finite-element models from a `gmsh_mesh`. A `structural_gmsh_importer` binds each Gmsh physical tag to an element definition: 2D or 3D beams and trusses on line elements, triangular or rectangular shells on surface elements, and point masses on point elements. The resulting `structural_gmsh_model` contains only the Gmsh nodes referenced by a configured element, in Gmsh node order, and provides access to its nodes and elements and a mapping of a global solution vector to nodal displacements.
* **`dynamics_gmsh_flexible`** builds the flexible-body meshes used by the [flexible-body](../flexible_bodies/README.md) solvers from a `gmsh_mesh`. A `flexible_gmsh_importer` binds each physical tag to a beam, spring, damper, or point mass.
* **`dynamics_vtu`** writes ParaView-compatible XML files. A `vtu_grid` holds a mesh, along with any number of point and cell fields, and writes them to an ASCII `.vtu` file. A `pvd_collection` groups `.vtu` files by time, or any other ordering parameter, so they can be opened in ParaView as a single series.

A typical workflow defines the geometry and physical groups in Gmsh, reads the mesh with `gmsh_mesh%read_file`, binds the physical tags to element properties with an importer, and builds the model. Once the analysis is complete, initialize a `vtu_grid` from the same mesh, add the result fields, and write one `.vtu` file per time step or mode, collecting the files in a `pvd_collection`.

## MEMS Modal Example

The [`mems_modal_example`](../../examples/structural/mems_modal_example.f90) computes the vibration modes of a silicon MEMS resonator and illustrates the complete Gmsh, `dynamics`, and ParaView workflow. The device is a planar, two-stage resonator with a 20 &mu;m thick device layer. A 300 &mu;m square shuttle hangs inside a rectangular frame from a pair of clamped-clamped beams, and the frame hangs from four folded flexures that terminate at a pair of anchors. The flexures are 2 &mu;m wide, and the tabs and trusses that connect them are 10 &mu;m wide.

The shuttle and frame are modeled with `rectangular_shell_element` objects, and the flexures, tabs, and trusses with `beam_element_3d` objects. Both element types have six degrees of freedom per node, so the beams and shells share nodes wherever they meet. The 3D beams capture the out-of-plane bending and torsion of the flexures, so both in-plane and out-of-plane modes are found. The model contains 655 nodes, 164 beam elements, and 390 shell elements.

### Mesh Generation

The mesh is created by the Python script [`mesh_builder.py`](../../examples/structural/mesh_builder.py) using the Gmsh Python API. The script builds the device in the $z=0$ plane, meshes the shuttle and frame with structured quadrilaterals, and meshes the flexures with two-node line elements. Points and lines are created only once, so the regions share nodes. Each region is assigned to a physical group whose tag identifies it to the Fortran program:

```python
gmsh.model.addPhysicalGroup(1, flexures, FLEXURE, name="flexure")
gmsh.model.addPhysicalGroup(1, connectors, CONNECTOR, name="connector")
gmsh.model.addPhysicalGroup(2, shuttle, SHUTTLE, name="shuttle")
gmsh.model.addPhysicalGroup(2, frame, FRAME, name="frame")
gmsh.model.addPhysicalGroup(0, anchors, ANCHOR, name="anchor")
gmsh.model.mesh.generate(2)

gmsh.option.setNumber("Mesh.MshFileVersion", 4.1)
gmsh.option.setNumber("Mesh.Binary", 0)
gmsh.write(args.output)
```

| Physical Tag | Name | Gmsh Entity | Model |
|:--:|:--|:--|:--|
| 1 | `flexure` | Line | 3D beam, 2 &mu;m &times; 20 &mu;m |
| 2 | `connector` | Line | 3D beam, 10 &mu;m &times; 20 &mu;m |
| 3 | `shuttle` | Quadrilateral | Shell, 20 &mu;m thick |
| 4 | `frame` | Quadrilateral | Shell, 20 &mu;m thick |
| 5 | `anchor` | Point | Fully clamped node |

The generated mesh, [`mems_device.msh`](../../examples/structural/mems_device.msh), is included with the example and copied to the build's structural examples directory by CMake; therefore, Python and Gmsh are only required to modify the geometry. To regenerate the mesh, install the Gmsh Python package and run the script. The `--gui` option opens the mesh in the Gmsh viewer.

```txt
pip install gmsh
python examples/structural/mesh_builder.py --gui
```

### Analysis

The Fortran program reads the mesh, binds each physical tag to an element definition, and builds the model. The anchors are not bound to an element; instead, the program locates the anchor point elements in the mesh and clamps every degree of freedom of their nodes. The core of the example is:

```fortran
call mesh%read_file(trim(mesh_file))

call add_rectangular_beam(importer, flexure_tag, flexure_width)
call add_rectangular_beam(importer, connector_tag, connector_width)
call importer%add_rectangular_shell(shuttle_tag, modulus, poissons_ratio, &
    density, thickness)
call importer%add_rectangular_shell(frame_tag, modulus, poissons_ratio, &
    density, thickness)
call importer%build(mesh, model)

! Assemble the beams and shells, then clamp the anchors
call assemble_model(model, first_dof, gdof, M, K)
Mbc%matrix = apply_boundary_conditions(bc, M)
Kbc%matrix = apply_boundary_conditions(bc, K)

! Compute the lowest modes with the shift-invert Lanczos solver
sigma = -(2.0d0 * pi * shift_frequency)**2
call solver%factor(Kbc%matrix - sigma * Mbc%matrix)
call eigen(Kbc, Mbc, solver, mode_count, freqs, shapesbc, sigma = sigma)
freqs = sqrt(freqs) / (2.0d0 * pi)
```

The `add_rectangular_beam` helper computes the section properties of a rectangular cross section. Its orientation point, measured relative to the first node of each beam, is $(0, 0, 1)$, so the local $z$-axis of every beam is normal to the device plane; $I_{zz}=tw^3/12$ then governs in-plane bending and $I_{yy}=wt^3/12$ governs out-of-plane bending. Because `assemble_dynamic_system` assembles a single element type, the example assembles the mixed beam and shell model with its own `assemble_model` routine. Global degrees of freedom are numbered in the `structural_gmsh_model` node order, and the `first_dof` array maps each Gmsh node tag to its first global degree of freedom.

The modes are found with the ARPACK shift-invert Lanczos solver provided by the `eigen` routine of [linalg](https://github.com/jchristopherson/linalg). The shifted matrix $K-\sigma M$ is factored once by direct LU decomposition, provided by the small `dense_lu_solver` type defined in the example. The strong coupling between the rotational and translational degrees of freedom of the beams and shells makes this system too poorly conditioned for an iterative solver.

The example uses micrometres for length, milligrams for mass, and seconds for time. The consistent derived units are piconewtons for force and pascals for stress: $1\,\mathrm{mg}\cdot\mu\mathrm{m}/\mathrm{s}^2 = 1\,\mathrm{pN}$ and $1\,\mathrm{pN}/\mu\mathrm{m}^2 = 1\,\mathrm{Pa}$. Thus, the Young's modulus of silicon is $169\times10^9$ Pa, and its density is $2329\times10^{-12}$ mg/&mu;m<sup>3</sup>. Silicon is treated as isotropic with a Poisson's ratio of 0.22. Working in micrometres keeps the rotational and translational stiffness terms of the micrometre-scale elements within a few orders of magnitude of each other. Since time is measured in seconds, the frequencies are returned in rad/s, and the example converts them to Hz.

The example also computes the mass participation of each mode in the $x$, $y$, and $z$ directions with the `modal_mass` routine. For each direction, the influence vector $r$ is one at the corresponding translational degree of freedom of every node and zero elsewhere, and the anchor degrees of freedom are removed so that $r$ matches the constrained system:

```fortran
do j = 1, 3
    r = 0.0d0
    do i = 1, model%node_count()
        nd = model%get_node(i)
        r(first_dof(nd%index) + j - 1) = 1.0d0
    end do
    call modal_mass(Mbc%matrix, shapesbc, &
        apply_boundary_conditions(bc, r), m_effective(:,j), m_ratio(:,j))
end do
```

The mass participation ratio of mode $i$ is $P_i = 100(\phi_i^T M r)^2 / ((\phi_i^T M \phi_i)(r^T M r))$, the percentage of the total mass that moves with the mode when the anchors are excited in the direction of $r$. The example reports each frequency along with its mass participation in the $x$, $y$, and $z$ directions, and the total participation of the computed modes:

```txt
Model: 655 nodes, 554 elements
MODAL RESPONSE (mass participation in x, y, z):
Mode 1: 2472.6 Hz (  98.9%,   0.0%,   0.0%)
Mode 2: 10653.6 Hz (   0.3%,   0.0%,   0.0%)
Mode 3: 13041.9 Hz (   0.0%,  76.5%,   0.0%)
Mode 4: 16873.0 Hz (   0.0%,   0.0%,   0.0%)
Mode 5: 17225.2 Hz (   0.0%,   0.0%,  99.0%)
Mode 6: 19118.1 Hz (   0.0%,   0.0%,   0.0%)
Mode 7: 33792.8 Hz (   0.0%,   0.0%,   0.0%)
Mode 8: 44213.0 Hz (   0.0%,  17.4%,   0.0%)
Total participation:   99.2%,  93.9%,  99.0%
```

The first mode is the intended drive mode of the frame, in which the frame and shuttle translate together in $x$ on the folded flexures; nearly all of the mass participates in this mode. In the second mode, the shuttle translates in $x$ on its clamped-clamped beams, but its motion is largely balanced by the rest of the structure, so very little net mass participates. Modes 3 and 8 are in-plane modes with significant $y$ participation, while mode 4 is an in-plane mode whose motions cancel, leaving no net translation. Mode 5 is the out-of-plane bounce mode captured by the 3D beam elements, and modes 6 and 7 are out-of-plane rocking modes, which again have no net translation. Since the eight modes capture more than 90% of the mass in each direction, they are sufficient to represent the response of the device to base excitation in any direction.

| Mode 1: 2472.6 Hz | Mode 2: 10653.6 Hz | Mode 3: 13041.9 Hz | Mode 4: 16873.0 Hz |
|:--:|:--:|:--:|:--:|
| ![Mode 1](../../images/mems_example_mode_1.png?raw=true) | ![Mode 2](../../images/mems_example_mode_2.png?raw=true) | ![Mode 3](../../images/mems_example_mode_3.png?raw=true) | ![Mode 4](../../images/mems_example_mode_4.png?raw=true) |
| **Mode 5: 17225.2 Hz** | **Mode 6: 19118.1 Hz** | **Mode 7: 33792.8 Hz** | **Mode 8: 44213.0 Hz** |
| ![Mode 5](../../images/mems_example_mode_5.png?raw=true) | ![Mode 6](../../images/mems_example_mode_6.png?raw=true) | ![Mode 7](../../images/mems_example_mode_7.png?raw=true) | ![Mode 8](../../images/mems_example_mode_8.png?raw=true) |

### Visualization

Each mode shape is mapped to the Gmsh nodes with `displacement_field`, scaled so that its largest translation is 25 &mu;m, and written to a `.vtu` file. The files are then grouped in a `.pvd` collection, using the mode number as the time value:

```fortran
call grid%initialize(mesh)
do i = 1, mode_count
    call model%displacement_field(shapes(:,i), u)
    u = u * (display_amplitude / maxval(norm2(u, dim = 1)))

    call grid%clear_fields()
    call grid%add_point_field("displacement", u)
    write(vtu_file, "(A, I2.2, A)") "mems_mode_", i, ".vtu"
    call grid%write_file("examples/structural/" // trim(vtu_file))
    call collection%add_step(real(i, real64), trim(vtu_file))
end do
call collection%write_file("examples/structural/mems_modes.pvd")
```

The `vtu_grid` includes every element of the Gmsh mesh, along with `physical_tag` and `element_id` cell fields that identify the region of each element. To view the modes in ParaView:

1. Open `mems_modes.pvd` and click **Apply**.
2. Apply the **Warp By Vector** filter, selecting the `displacement` field. The mode shapes are already scaled for display, so a scale factor of 1 is appropriate.
3. Color by `displacement` to show its magnitude, or by `physical_tag` to show the regions of the device.
4. Step through the modes with the time controls; time step $i$ corresponds to mode $i$.

Build with `BUILD_DYNAMICS_EXAMPLES=ON`, then build the `mems_modal_example` target and run it from the repository root:

```powershell
cmake --build build --target mems_modal_example
.\build\examples\structural\mems_modal_example.exe
```

By default, the program reads `examples/structural/mems_device.msh` and writes the output files to `examples/structural`, relative to the working directory. A different mesh file may be supplied as the first command-line argument.
