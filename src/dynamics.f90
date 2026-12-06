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
module dynamics
    use dynamics_frequency_response
    use dynamics_frequency_sweep
    use dynamics_modal_analysis
    use dynamics_rotation
    use dynamics_structural
    use dynamics_kinematics
    use dynamics_vibrations
    use dynamics_helper
    use dynamics_stability
    use dynamics_controls
    use dynamics_discrete_controls
    use dynamics_controls_tuning
    use dynamics_system_id
    use dynamics_linkage
    use dynamics_graph
    use dynamics_joints
    use dynamics_parallel_linkage
    use dynamics_geometry
    use dynamics_quaternions
    use dynamics_rigid_bodies
    use dynamics_beam_elements
    use dynamics_truss_elements
    use dynamics_discrete_elements
    use dynamics_shell_elements
    use dynamics_variational_integrators
    use dynamics_linkage_dynamics
    use dynamics_linear_structural_solvers
    use dynamics_maps
    use dynamics_flexible_element
    use dynamics_finite_element
    use dynamics_flexible_materials
    use dynamics_flexible_beam_elements
    use dynamics_flexible_body_types
    use dynamics_flexible_assembly
    use dynamics_flexible_discrete_elements
    use dynamics_flexible_joints
    use dynamics_boundary_conditions
    use dynamics_flexible_body_solvers
    use dynamics_solver_reporting
    use dynamics_vtu
    use dynamics_gmsh
    use dynamics_gmsh_structural
    use dynamics_gmsh_flexible
end module