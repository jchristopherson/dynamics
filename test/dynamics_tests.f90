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
program main
    use iso_fortran_env, only : int32
    use dynamics_frf_tests
    use dynamics_structures_tests
    use dynamics_kinematics_tests
    use dynamics_vibrations_tests
    use dynamics_stability_tests
    use dynamics_transfer_function_tests
    use dynamics_state_space_tests
    use dynamics_controls_tuning_tests
    use dynamics_system_id_tests
    use dynamics_rotation_tests
    use dynamics_geometry_tests
    use dynamics_linkage_tests
    use dynamics_parallel_linkage_tests
    use dynamics_variational_integrator_tests
    use dynamics_linkage_dynamics_tests
    use dynamics_discrete_elements_tests
    use dynamics_shell_elements_tests
    use dynamics_flexible_bodies_tests
    use dynamics_gmsh_io_tests
    implicit none

    ! Variables
    logical :: check
    integer :: flag

    ! Initialization
    flag = 0

    if (command_argument_count() > 0) then
        block
            character(32) :: selection
            call get_command_argument(1, selection)
            if (selection == "discrete-canonical") then
                if (.not.test_discrete_canonical_forms()) stop 204
                if (.not.test_discrete_tf_evaluate()) stop 205
                stop
            end if
            if (index(selection, "discrete-invalid-") == 1) then
                call invalid_discrete_canonical(trim(selection))
                stop
            end if
            if (index(selection, "ad-") == 1) then
                call invalid_ad_product(trim(selection))
                stop
            end if
            if (index(selection, "flex-invalid-") == 1) then
                call invalid_flexible_input(trim(selection))
                stop
            end if
            if (selection == "flexible-bodies") then
                if (.not.test_ad_products()) stop 190
                if (.not.test_flexible_material()) stop 191
                if (.not.test_flexible_beam()) stop 192
                if (.not.test_timoshenko_beam()) stop 218
                if (.not.test_flexible_discrete_elements()) stop 219
                if (.not.test_flexible_mesh()) stop 193
                if (.not.test_flexible_mesh_boundary_conditions()) stop 194
                if (.not.test_flexible_static()) stop 195
                if (.not.test_flexible_joint_jacobian()) stop 215
                if (.not.test_flexible_joints()) stop 216
                stop
            end if
            if (selection == "flexible-transient") then
                if (.not.test_flexible_transient()) stop 217
                stop
            end if
            if (selection == "flexible-truss-static") then
                if (.not.test_flexible_truss_static()) stop 196
                stop
            end if
            if (index(selection, "motion-") == 1) then
                call invalid_prescribed_joint_motion(trim(selection))
                stop
            end if
            if (selection == "linkage-motion") then
                if (.not.test_prescribed_joint_motion()) stop 180
                if (.not.test_prescribed_serial_translation()) stop 181
                if (.not.test_prescribed_joint_turns()) stop 182
                if (.not.test_parallel_linkage_dynamics()) stop 135
                stop
            end if
            if (selection == "variational-startup") then
                if (.not.test_variational_startup()) stop 179
                stop
            end if
            if (selection == "generalized-alpha") then
                if (.not.test_generalized_alpha_integrator()) stop 152
                stop
            end if
            if (selection == "gmsh-io") then
                if (.not.test_gmsh_v2_mesh()) stop 240
                if (.not.test_gmsh_v4_mesh()) stop 241
                if (.not.test_gmsh_structural_truss()) stop 242
                if (.not.test_gmsh_flexible_beam()) stop 243
                if (.not.test_vtu_output()) stop 244
                if (.not.test_vtu_flexible_output()) stop 245
                stop
            end if
        end block
    end if

    ! Tests
    check = test_ad_products()
    if (.not.check) flag = 190

    check = test_flexible_material()
    if (.not.check) flag = 191

    check = test_flexible_beam()
    if (.not.check) flag = 192

    check = test_timoshenko_beam()
    if (.not.check) flag = 218

    check = test_flexible_discrete_elements()
    if (.not.check) flag = 219

    check = test_flexible_mesh()
    if (.not.check) flag = 193

    check = test_flexible_mesh_boundary_conditions()
    if (.not.check) flag = 194

    check = test_flexible_static()
    if (.not.check) flag = 195

    check = test_flexible_truss_static()
    if (.not.check) flag = 196

    check = test_flexible_joint_jacobian()
    if (.not.check) flag = 215

    check = test_flexible_joints()
    if (.not.check) flag = 216

    check = test_flexible_transient()
    if (.not.check) flag = 217

    check = test_frf_sweep()
    if (.not.check) flag = 1

    check = test_dynamic_stiffness_dense()
    if (.not.check) flag = 161

    check = test_general_damping_frf()
    if (.not.check) flag = 162

    check = test_proportional_damping_frf()
    if (.not.check) flag = 2

    check = test_sparse_proportional_damping_frf()
    if (.not.check) flag = 119

    check = test_modal_response()
    if (.not.check) flag = 3

    check = test_modal_mass()
    if (.not.check) flag = 220

    check = test_beam2d_shape_functions()
    if (.not.check) flag = 4

    check = test_shape_function_derivatives()
    if (.not.check) flag = 5

    check = test_beam2d_strain_displacement()
    if (.not.check) flag = 6

    check = test_beam2d_stress()
    if (.not.check) flag = 120

    check = test_beam2d_strain()
    if (.not.check) flag = 122

    check = test_beam2d_bending_stress()
    if (.not.check) flag = 124

    check = test_beam2d_bending_strain()
    if (.not.check) flag = 125

    check = test_beam2d_internal_results()
    if (.not.check) flag = 128

    check = test_nodally_averaged_stress()
    if (.not.check) flag = 121

    check = test_nodally_averaged_strain()
    if (.not.check) flag = 123

    check = test_beam2d_stiffness_matrix()
    if (.not.check) flag = 7

    check = test_beam2d_mass_matrix()
    if (.not.check) flag = 8

    check = test_beam2d_ext_force()
    if (.not.check) flag = 9

    check = test_boundary_conditions()
    if (.not.check) flag = 10

    check = test_connectivity_matrix()
    if (.not.check) flag = 11

    check = test_global_assembly()
    if (.not.check) flag = 118

    check = test_truss_elements()
    if (.not.check) flag = 153

    check = test_integration_rules()
    if (.not.check) flag = 168

    check = test_generalized_alpha_integrator()
    if (.not.check) flag = 152

    check = test_integrator_progress()
    if (.not.check) flag = 197

    check = test_spring_elements()
    if (.not.check) flag = 156

    check = test_damper_elements()
    if (.not.check) flag = 157

    check = test_mass_elements()
    if (.not.check) flag = 158

    check = test_discrete_element_system()
    if (.not.check) flag = 159

    check = test_assemble_discrete_system()
    if (.not.check) flag = 160

    check = test_shell_rigid_body_modes()
    if (.not.check) flag = 163

    check = test_shell_patch_tests()
    if (.not.check) flag = 164

    check = test_shell_mass_and_load()
    if (.not.check) flag = 165

    check = test_shell_cantilever_static()
    if (.not.check) flag = 166

    check = test_shell_cantilever_modal()
    if (.not.check) flag = 167

    check = test_forward_kinematics()
    if (.not.check) flag = 12

    check = test_inverse_kinematics()
    if (.not.check) flag = 13

    check = test_boundary_conditions_2()
    if (.not.check) flag = 14

    check = test_boundary_conditions_csr()
    if (.not.check) flag = 101

    check = test_beam3d_shape_function_matrix()
    if (.not.check) flag = 15

    check = test_beam3d_strain_displacement()
    if (.not.check) flag = 16

    check = test_beam3d_bending_stress()
    if (.not.check) flag = 126

    check = test_beam3d_bending_strain()
    if (.not.check) flag = 127

    check = test_beam3d_orientation()
    if (.not.check) flag = 246

    check = test_beam_global_transform()
    if (.not.check) flag = 247

    check = test_beam3d_internal_results()
    if (.not.check) flag = 129

    check = test_beam3d_constitutive_matrix()
    if (.not.check) flag = 117

    check = test_beam3d_stiffness_matrix()
    if (.not.check) flag = 17

    check = test_beam3d_mass_matrix()
    if (.not.check) flag = 18

    check = test_frf_fit()
    if (.not.check) flag = 19

    check = test_q_factor()
    if (.not.check) flag = 20

    check = test_bandwidth()
    if (.not.check) flag = 21

    check = test_log_decrement()
    if (.not.check) flag = 22

    check = test_damping_from_decrement()
    if (.not.check) flag = 23

    check = test_find_free_rsp_props()
    if (.not.check) flag = 24

    check = test_step_response()
    if (.not.check) flag = 25

    check = test_settling_amplitude()
    if (.not.check) flag = 26

    check = test_damping_from_overshoot()
    if (.not.check) flag = 27

    check = test_jacobian()
    if (.not.check) flag = 28

    check = test_velocity_matrix()
    if (.not.check) flag = 29

    check = test_acceleration_matrix()
    if (.not.check) flag = 30

    check = test_skew_symmetric()
    if (.not.check) flag = 31

    check = test_local_stability()
    if (.not.check) flag = 32

    check = test_tf_evaluate()
    if (.not.check) flag = 33

    check = test_tf_multiply()
    if (.not.check) flag = 34

    check = test_tf_poles_zeros()
    if (.not.check) flag = 35

    check = test_ccf_form_conversion()
    if (.not.check) flag = 36

    check = test_ocf_form_conversion()
    if (.not.check) flag = 37

    check = test_tf_feedthrough_conversion()
    if (.not.check) flag = 150

    check = test_tf_constant_conversion()
    if (.not.check) flag = 151

    check = test_lti_solve()
    if (.not.check) flag = 38

    check = test_siso_model_fit_least_squares()
    if (.not.check) flag = 39

    check = test_siso_model_fit_least_squares_constrained()
    if (.not.check) flag = 40

    check = test_siso_model_fit_least_squares_multi()
    if (.not.check) flag = 41

    check = test_axis_rotation_matrices()
    if (.not.check) flag = 141

    check = test_homogeneous_rotation_matrices()
    if (.not.check) flag = 142

    check = test_general_rotation_matrices()
    if (.not.check) flag = 143

    check = test_translation_matrices()
    if (.not.check) flag = 144

    check = test_rotation_angle_axis()
    if (.not.check) flag = 145

    check = test_kinematic_transform_matrices()
    if (.not.check) flag = 146

    check = test_quaternion_init_1()
    if (.not.check) flag = 42

    check = test_quaternion_init_2()
    if (.not.check) flag = 43

    check = test_quaternion_init_3()
    if (.not.check) flag = 44

    check = test_quaternion_abs()
    if (.not.check) flag = 45

    check = test_quaternion_conjg()
    if (.not.check) flag = 46

    check = test_quaternion_real()
    if (.not.check) flag = 47

    check = test_quaternion_aimag()
    if (.not.check) flag = 48

    check = test_quaternion_multiply()
    if (.not.check) flag = 49

    check = test_quaternion_add()
    if (.not.check) flag = 50

    check = test_quaternion_subtract()
    if (.not.check) flag = 51

    check = test_quaternion_division()
    if (.not.check) flag = 52

    check = test_quaternion_to_matrix()
    if (.not.check) flag = 53

    check = test_quaternion_normalize()
    if (.not.check) flag = 54

    check = test_quaternion_to_array()
    if (.not.check) flag = 55

    check = test_quaternion_inverse()
    if (.not.check) flag = 56

    check = test_quaternion_to_angle_axis()
    if (.not.check) flag = 57

    check = test_quaternion_exp()
    if (.not.check) flag = 58

    check = test_quaternion_log()
    if (.not.check) flag = 59

    check = test_quaternion_pwr()
    if (.not.check) flag = 60

    check = test_quaternion_dot_product()
    if (.not.check) flag = 61

    check = test_quaternion_roll_pitch_yaw()
    if (.not.check) flag = 62

    check = test_line_from_2_points()
    if (.not.check) flag = 63

    check = test_line_from_2_planes()
    if (.not.check) flag = 64

    check = test_line_eval()
    if (.not.check) flag = 65

    check = test_poincare_map()
    if (.not.check) flag = 154

    check = test_poincare_map_ode()
    if (.not.check) flag = 155

    check = test_plane_from_3_points()
    if (.not.check) flag = 66

    check = test_plane_from_point_and_normal()
    if (.not.check) flag = 67

    check = test_plane_normal()
    if (.not.check) flag = 68

    check = test_is_parallel_vectors()
    if (.not.check) flag = 69

    check = test_is_parallel_lines()
    if (.not.check) flag = 70

    check = test_is_parallel_planes()
    if (.not.check) flag = 71

    check = test_is_point_on_plane()
    if (.not.check) flag = 72

    check = test_point_to_line_distance()
    if (.not.check) flag = 73

    check = test_is_point_on_line()
    if (.not.check) flag = 74

    check = test_point_to_plane_distance()
    if (.not.check) flag = 75

    check = test_vector_plane_projection()
    if (.not.check) flag = 76

    check = test_fit_line_to_many_points()
    if (.not.check) flag = 77

    check = test_fit_plane_to_many_points()
    if (.not.check) flag = 78

    check = test_flip_plane_normal()
    if (.not.check) flag = 79

    check = test_plucker_line_from_2_points()
    if (.not.check) flag = 80

    check = test_plucker_line_from_line()
    if (.not.check) flag = 81

    check = test_plucker_line_from_2_planes()
    if (.not.check) flag = 82

    check = test_plucker_line_matmul()
    if (.not.check) flag = 83

    check = test_line_from_point_and_vector()
    if (.not.check) flag = 84

    check = test_line_common_normal_1()
    if (.not.check) flag = 85

    check = test_line_common_normal_2()
    if (.not.check) flag = 86

    check = test_line_common_normal_3()
    if (.not.check) flag = 87

    check = test_define_link_csys_1()
    if (.not.check) flag = 88

    check = test_define_link_csys_2()
    if (.not.check) flag = 89

    check = test_define_link_csys_3()
    if (.not.check) flag = 90

    check = test_define_link_csys_4()
    if (.not.check) flag = 91

    check = test_dh_table_1()
    if (.not.check) flag = 92

    check = test_dh_table_2()
    if (.not.check) flag = 93

    check = test_dh_table_3()
    if (.not.check) flag = 94

    check = test_serial_linkage_forward_kinematics()
    if (.not.check) flag = 95

    check = test_serial_linkage_jacobian()
    if (.not.check) flag = 96

    check = test_serial_linkage_inverse_kinematics()
    if (.not.check) flag = 97

    check = test_state_space_initialize()
    if (.not.check) flag = 98

    check = test_state_space_poles_zeros()
    if (.not.check) flag = 99

    check = test_state_space_pid_order()
    if (.not.check) flag = 152

    check = test_state_space_to_transfer_function()
    if (.not.check) flag = 100

    check = test_state_space_to_transfer_function_round_trip()
    if (.not.check) flag = 198

    check = test_matrix_exponential()
    if (.not.check) flag = 199

    check = test_discrete_state_space_to_transfer_function()
    if (.not.check) flag = 200

    check = test_discrete_canonical_forms()
    if (.not.check) flag = 204

    check = test_discrete_tf_evaluate()
    if (.not.check) flag = 205

    check = test_discrete_state_space_zeros_evaluate()
    if (.not.check) flag = 214

    check = test_isf_continuous_ise()
    if (.not.check) flag = 206

    check = test_isf_discrete_ise()
    if (.not.check) flag = 207

    check = test_isf_unstable_gains()
    if (.not.check) flag = 208

    check = test_isf_optimizer_continuous()
    if (.not.check) flag = 209

    check = test_isf_optimizer_discrete()
    if (.not.check) flag = 210

    check = test_isf_optimizer_control_weight()
    if (.not.check) flag = 211

    check = test_isf_apply_to_ss_plant()
    if (.not.check) flag = 212

    check = test_isf_apply_to_dss_plant()
    if (.not.check) flag = 213

    check = test_discretize_zoh_scalar()
    if (.not.check) flag = 201

    check = test_discretize_tustin_scalar()
    if (.not.check) flag = 202

    check = test_discretize_round_trip()
    if (.not.check) flag = 203

    check = test_graph_topology()
    if (.not.check) flag = 101

    check = test_four_bar_topology()
    if (.not.check) flag = 102

    check = test_four_bar_constraints()
    if (.not.check) flag = 103

    check = test_four_bar_forward_kinematics()
    if (.not.check) flag = 104

    check = test_four_bar_jacobian()
    if (.not.check) flag = 105

    check = test_four_bar_inverse_kinematics()
    if (.not.check) flag = 106

    check = test_open_chain_equivalence()
    if (.not.check) flag = 107

    check = test_variational_startup()
    if (.not.check) flag = 179

    check = test_variational_force_evaluation()
    if (.not.check) flag = 149

    check = test_variational_free_body()
    if (.not.check) flag = 130

    check = test_variational_recoverable_failure()
    if (.not.check) flag = 148

    check = test_variational_applied_force()
    if (.not.check) flag = 131

    check = test_variational_position_constraint()
    if (.not.check) flag = 132

    check = test_variational_analytic_constraint_jacobian()
    if (.not.check) flag = 137

    check = test_variational_graph_solver()
    if (.not.check) flag = 133

	check = test_variational_multiplier_history()
	if (.not.check) flag = 136

    check = test_scaled_constraint_differences()
    if (.not.check) flag = 140

    check = test_serial_linkage_dynamics()
    if (.not.check) flag = 134

	check = test_linkage_force_elements()
	if (.not.check) flag = 147

    check = test_parallel_linkage_dynamics()
    if (.not.check) flag = 135

    check = test_prescribed_joint_motion()
    if (.not.check) flag = 180

    check = test_prescribed_serial_translation()
    if (.not.check) flag = 181

    check = test_prescribed_joint_turns()
    if (.not.check) flag = 182

    check = test_spatial_joint_dynamics()
    if (.not.check) flag = 138

    check = test_fixed_and_planar_prismatic_joints()
    if (.not.check) flag = 139

    check = test_gmsh_v2_mesh()
    if (.not.check) flag = 240

    check = test_gmsh_v4_mesh()
    if (.not.check) flag = 241

    check = test_gmsh_structural_truss()
    if (.not.check) flag = 242

    check = test_gmsh_flexible_beam()
    if (.not.check) flag = 243

    check = test_vtu_output()
    if (.not.check) flag = 244

    check = test_vtu_flexible_output()
    if (.not.check) flag = 245

    ! End
    if (flag /= 0) stop flag
end program