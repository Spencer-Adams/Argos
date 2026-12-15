module flow_m
    use mesh_m
    use math_mod
    implicit none 
    logical :: flow_verbose
    logical :: relaxation_verbose

    type flow_t
        type(json_value), pointer :: j_flow 
        real :: alpha
        real :: freestream_scalar_velocity
        real :: freestream_velocity_vector(2)
        real :: acceptable_vort_error 
        real :: acceptable_source_error 
        real :: acceptable_Kutta_error 
        integer :: max_relaxation_iterations 
        real :: vortex_relaxation_factor 
        real :: source_relaxation_factor 
        real :: C_L
        real, allocatable :: source_vector(:), vortex_vector(:)
        real, allocatable :: vtx_src_vec(:)
        real, allocatable :: panel_centered_source_vector(:), panel_centered_vortex_vector(:)
        real, allocatable :: panel_velocities(:,:)
        real, allocatable :: panel_normal_vels(:)
        real, allocatable :: panel_tangent_vels(:)
        real, allocatable :: freestream_normal_vels(:)
        real, allocatable :: Cp_array(:)
        real, allocatable :: vortex_residual_vector(:)
        real, allocatable :: source_residual_vector(:)
        real, allocatable :: panel_inner_velocities(:,:)

        contains
            procedure :: init => flow_init
            procedure :: init_relax => flow_init_relax
            procedure :: allocate_arrays => flow_allocate_arrays
            procedure :: incompressible_saver_scheme => flow_incompressible_SAVER_scheme
            procedure :: initialize_src_and_vrt => flow_initialize_src_and_vrt
            procedure :: calc_control_point_velocities => flow_calc_control_point_velocities
            procedure :: calc_velocity_at_point => flow_calc_velocity_at_point
            procedure :: calc_inner_velocities => flow_calc_inner_velocities
            procedure :: update_nodal_strengths => flow_update_nodal_strengths
            procedure :: Kutta_vortex_update => flow_Kutta_vortex_update
            procedure :: calc_pressure_coeffs => flow_calc_pressure_coeffs
            procedure :: calc_CL => flow_calc_CL
            procedure :: run => flow_run
            procedure :: check_boundary_condition => flow_check_boundary_condition

    end type flow_t

    !!! type compressible

    !!! type shock
    
contains 

    subroutine flow_init(this, mesh, j_flow_input, verbose)
        implicit none 
        class(flow_t), intent(inout) :: this
        class(mesh_t), intent(inout) :: mesh 
        type(json_value), pointer, intent(in) :: j_flow_input
        logical, intent(in) :: verbose 
        real :: start_time, end_time
        integer :: i
        flow_verbose = verbose
        write(*,*) "Initializing Flow..."
        start_time = get_time()
        call jsonx_get(j_flow_input, "alpha[deg]", this%alpha, 0.0)
        this%alpha = this%alpha*PI/180.0
        call jsonx_get(j_flow_input, "freestream_velocity", this%freestream_scalar_velocity, 10.0)
        this%freestream_velocity_vector = (/this%freestream_scalar_velocity*cos(this%alpha), &
                                            this%freestream_scalar_velocity*sin(this%alpha)/)
        call this%init_relax(j_flow_input)
        call this%allocate_arrays(mesh)

        ! initialize freestream normal vec
        do i = 1, mesh%N_panels 
            this%freestream_normal_vels(i) = dot_product(this%freestream_velocity_vector(:), mesh%unit_normals(i,:))
        end do 

        call this%initialize_src_and_vrt(mesh)

        mesh%jouk%Gamma_Kutta = 4*PI*this%freestream_scalar_velocity*(sqrt(mesh%jouk%cylinder_radius**2 &
        -aimag(mesh%jouk%zeta0)**2)*sin(this%alpha) &
        + aimag(mesh%jouk%zeta0)*cos(this%alpha))
        write(*,*) "Nodes: ", mesh%N_nodes
        mesh%jouk%lift_Kutta = this%freestream_scalar_velocity*mesh%jouk%Gamma_Kutta 
        mesh%jouk%lift_Kutta = mesh%jouk%lift_Kutta/(0.5*this%freestream_scalar_velocity**2*mesh%chord_length)
        write(*,*) "Joukowski CL:     ", mesh%jouk%lift_Kutta
        write(*,*) "Joukowski Gamma: ", mesh%jouk%Gamma_Kutta
        end_time = get_time()

        if (flow_verbose) then 
            write(*,*) "Alpha[rad]: ", this%alpha
            write(*,*) "Freestream Velocity: ", this%freestream_scalar_velocity
            write(*,*) "Freestream Velocity Vector: ", this%freestream_velocity_vector
            write(*,*) "Acceptable Vortex Error: ", this%acceptable_vort_error
            write(*,*) "Acceptable Source Error: ", this%acceptable_source_error
            write(*,*) "Acceptable Kutta Error: ", this%acceptable_Kutta_error
            write(*,*) "Max Relaxation Iterations: ", this%max_relaxation_iterations
            write(*,*) "Vortex Relaxation Factor: ", this%vortex_relaxation_factor
            write(*,*) "Source Relaxation Factor: ", this%source_relaxation_factor
            write(*,*) "Flow Initialization Time: ", end_time-start_time, " seconds"
        end if 
    end subroutine flow_init


    subroutine flow_init_relax(this, j_flow_input)
        implicit none 
        class(flow_t), intent(inout) :: this
        type(json_value), pointer, intent(in) :: j_flow_input
        call jsonx_get(j_flow_input, "relaxation.acceptable_vort_error", this%acceptable_vort_error)
        call jsonx_get(j_flow_input, "relaxation.acceptable_source_error", this%acceptable_source_error)
        call jsonx_get(j_flow_input, "relaxation.acceptable_Kutta_error", this%acceptable_Kutta_error)
        call jsonx_get(j_flow_input, "relaxation.max_relaxation_iterations", this%max_relaxation_iterations, 1000)
        call jsonx_get(j_flow_input, "relaxation.vortex_relaxation_factor", this%vortex_relaxation_factor, 1.0)
        call jsonx_get(j_flow_input, "relaxation.source_relaxation_factor", this%source_relaxation_factor, 1.0)
    end subroutine flow_init_relax

    
    subroutine flow_allocate_arrays(this, mesh)
        implicit none 
        class(flow_t), intent(inout) :: this
        class(mesh_t), intent(in) :: mesh
        allocate(this%source_vector(mesh%N_nodes))
        allocate(this%vortex_vector(mesh%N_nodes))
        allocate(this%vtx_src_vec(2*mesh%N_nodes))
        allocate(this%panel_centered_source_vector(mesh%N_panels))
        allocate(this%panel_centered_vortex_vector(mesh%N_panels))
        allocate(this%panel_velocities(mesh%N_panels,2)) ! initialize at zero. 
        allocate(this%panel_normal_vels(mesh%N_panels))
        allocate(this%panel_tangent_vels(mesh%N_panels))
        allocate(this%panel_inner_velocities(mesh%N_panels,2)) ! initialize at zero. 
        allocate(this%source_residual_vector(mesh%N_panels))
        allocate(this%vortex_residual_vector(mesh%N_panels))
        allocate(this%Cp_array(mesh%N_panels))
        allocate(this%freestream_normal_vels(mesh%N_panels))
    end subroutine flow_allocate_arrays


    subroutine flow_initialize_src_and_vrt(this, mesh)
        implicit none 
        class(flow_t), intent(inout) :: this
        class(mesh_t), intent(in) :: mesh
        integer :: i
        real :: length_minus, length, val_minus, val
        !$OMP parallel do default(none) shared(this,mesh) private(i) 
        do i = 1, mesh%N_panels
            this%panel_centered_source_vector(i) = &
            -dot_product(mesh%unit_normals(i,:),this%freestream_velocity_vector(:)) + 0.0 !!! 0.0 as a reminder that Vnbc doesn't necessarily HAVE to be zero.
            this%panel_centered_vortex_vector(i) = dot_product(mesh%unit_tangents(i,:),this%freestream_velocity_vector) 
            ! initial vorticity suggested by Hunt in Knowledge-based nonlinear boundary integral models of compressible viscous flows over arbitrary bodies: Taking CFD back to basics 
            !The suggestion is in parenthesis in section 2.1 ("typically the unperturbed freestream tangential component \hat{s}\cdot\vec{V}_0")
        end do 

        this%source_vector(1) = this%panel_centered_source_vector(1)
        this%vortex_vector(1) = this%panel_centered_vortex_vector(1)
        i = 1
        this%source_vector(mesh%N_nodes) = this%panel_centered_source_vector(mesh%N_panels)
        this%vortex_vector(mesh%N_nodes) = this%panel_centered_vortex_vector(mesh%N_panels)
        !$OMP parallel do default(none) shared(this,mesh) private(i, length_minus, length, val_minus, val) 
        do i = 2, mesh%N_nodes - 1 
            length_minus = mesh%panel_lengths(i-1)
            length = mesh%panel_lengths(i)
            val_minus = this%panel_centered_source_vector(i-1)
            val = this%panel_centered_source_vector(i)
            this%source_vector(i) = (length_minus*val_minus + length*val)/(length_minus+length)
            
            val_minus = this%panel_centered_vortex_vector(i-1)
            val = this%panel_centered_vortex_vector(i)
            this%vortex_vector(i) = (length_minus*val_minus + length*val)/(length_minus+length)
        end do

        ! fill combined array 
        do i = 1, mesh%N_nodes 
            this%vtx_src_vec(i) = this%vortex_vector(i)
            this%vtx_src_vec(i+mesh%N_nodes) = this%source_vector(i) 
        end do 
        
        if (flow_verbose) then 
            do i = 1, mesh%N_panels
                write(*,*) "Panel ", i, " source: ", this%panel_centered_source_vector(i), &
                " vortex: ", this%panel_centered_vortex_vector(i)
            end do

            do i = 1, mesh%N_nodes
                write(*,*) "Node ", i, " source: ", this%source_vector(i), &
                " vortex: ", this%vortex_vector(i)
            end do
        end if

    end subroutine flow_initialize_src_and_vrt


    subroutine flow_run(this, mesh)
        implicit none 
        class(flow_t), intent(inout) :: this
        class(mesh_t), intent(in) :: mesh
        real :: start_time, end_time
        start_time = get_time()
        call this%incompressible_saver_scheme(mesh)
        call this%calc_pressure_coeffs(mesh)
        call this%calc_CL(mesh)
        end_time = get_time()
        write(*,*) "SAVER Run Time: ", end_time-start_time, " seconds"
        ! call this%check_boundary_condition(mesh)
    end subroutine flow_run


    subroutine flow_calc_control_point_velocities(this, mesh)
        implicit none 
        class(flow_t), intent(inout) :: this
        class(mesh_t), intent(in) :: mesh
        ! integer :: i 
        this%panel_normal_vels = matmul(mesh%AIC_normal, this%vtx_src_vec) 
        this%panel_tangent_vels = matmul(mesh%AIC_tangent, this%vtx_src_vec)
        ! write(*,*) "panel velocities from calc vel sub"
        ! do i = 1, mesh%N_panels
        !     write(*,*) this%panel_velocities(i,:)
        ! end do 
        ! write(*,*)
    end subroutine flow_calc_control_point_velocities


    subroutine flow_calc_inner_velocities(this, mesh)
        implicit none 
        class(flow_t), intent(inout) :: this
        class(mesh_t), intent(in) :: mesh
        real, allocatable :: points(:,:)
        integer :: i 
        allocate(points(mesh%N_panels,2)) ! initialize at zero. 
        points = mesh%control_points
        do i = 1, mesh%N_panels
            points(i,:) = points(i,:) - 0.0001*mesh%unit_normals(i,:) ! shift points interior
        end do 
    end subroutine flow_calc_inner_velocities


    subroutine flow_calc_velocity_at_point(this, mesh, point)
        implicit none 
        class(flow_t), intent(inout) :: this
        class(mesh_t), intent(in) :: mesh
        real, intent(in) :: point(2)
    end subroutine flow_calc_velocity_at_point


    subroutine flow_update_nodal_strengths(this, mesh)
        implicit none
        class(flow_t), intent(inout) :: this
        class(mesh_t), intent(in) :: mesh
        real :: residual_s_blend, residual_v_blend
        real :: length_minus, length
        integer :: j
        ! Boundary one
        this%vtx_src_vec(1) = this%vtx_src_vec(1) - &
                                this%vortex_relaxation_factor*this%vortex_residual_vector(1)

        this%vtx_src_vec(mesh%N_nodes+1) = this%vtx_src_vec(mesh%N_nodes+1) - &
                               this%source_relaxation_factor*this%source_residual_vector(1)

        ! interior
        do j = 2, mesh%N_nodes - 1
            length_minus = mesh%panel_lengths(j-1)
            length = mesh%panel_lengths(j)
            residual_s_blend = (length_minus*this%source_residual_vector(j-1)&
                                + length*this%source_residual_vector(j))/(length_minus + length)
            residual_v_blend = (length_minus*this%vortex_residual_vector(j-1)&
                                + length*this%vortex_residual_vector(j))/(length_minus + length)
            this%vtx_src_vec(j) = this%vtx_src_vec(j) - this%vortex_relaxation_factor*residual_v_blend
            this%vtx_src_vec(mesh%N_nodes + j) = this%vtx_src_vec(mesh%N_nodes + j) &
            - this%source_relaxation_factor*residual_s_blend
        end do
        ! upper trailing edge
        this%vtx_src_vec(mesh%N_nodes) = this%vtx_src_vec(mesh%N_nodes) - &
                this%vortex_relaxation_factor*this%vortex_residual_vector(Mesh%N_panels)
        this%vtx_src_vec(2*mesh%N_nodes) = this%vtx_src_vec(2*mesh%N_nodes) - &
                this%source_relaxation_factor*this%source_residual_vector(Mesh%N_panels)
    end subroutine flow_update_nodal_strengths


    subroutine flow_Kutta_vortex_update(this, mesh)
        implicit none 
        class(flow_t), intent(inout) :: this
        class(mesh_t), intent(in) :: mesh
        real :: te_error
        integer :: i 
        te_error = this%vtx_src_vec(mesh%N_nodes) + this%vtx_src_vec(1)
        if (abs(te_error)>this%acceptable_Kutta_error) then 
            do i = 1, mesh%N_nodes
                ! this%vtx_src_vec(i) = this%vtx_src_vec(i) - 0.5*this%vortex_relaxation_factor*te_error
                this%vtx_src_vec(i) = this%vtx_src_vec(i) - 0.5*te_error
            end do 
        end if 
    end subroutine flow_Kutta_vortex_update


    subroutine flow_incompressible_SAVER_scheme(this,mesh)
        implicit none 
        class(flow_t), intent(inout) :: this
        class(mesh_t), intent(in) :: mesh
        integer :: iter
        real :: max_vortex_norm, max_source_norm 
        ! integer :: iter, i
        ! real :: max_vortex_norm, max_source_norm 
        ! real :: source_target, vortex_target
        ! real :: source_reality, vortex_reality
        max_vortex_norm = 999.0
        max_source_norm = 999.0
        iter = 0
        do while (((max_vortex_norm>this%acceptable_vort_error) .or. &
            (max_source_norm>this%acceptable_source_error)) .and. &
            (iter < this%max_relaxation_iterations))
            call this%calc_control_point_velocities(mesh) ! THIS RECOVERS THE NODAL PERTURBATION VELOCITIES
            ! !$OMP parallel do default(none) shared(this,mesh) &
            ! !$OMP private(i, unit_normal, unit_tangent, V_normal, V_tangent, source_target, &
            ! !$OMP vortex_target, source_panel, vortex_panel)
            ! do i = 1, mesh%N_panels                
            !     source_target = - (this%panel_normal_vels(i) + 2*this%freestream_normal_vels(i)) ! consider matrix multiplication
            !     vortex_target = this%panel_tangent_vels(i)
            !     ! Update residuals for linear panels
            !     vortex_reality = 0.5*(this%vtx_src_vec(i) + this%vtx_src_vec(i+1)) 
            !     source_reality = 0.5*(this%vtx_src_vec(i+mesh%N_nodes) + this%vtx_src_vec(i+1+mesh%N_nodes)) 

            !     this%source_residual_vector(i) = source_reality - source_target 
            !     this%vortex_residual_vector(i) = vortex_reality - vortex_target 
            ! end do 
            this%source_residual_vector = 0.5 * ( &
                this%vtx_src_vec(mesh%N_nodes + 1:2*mesh%N_nodes - 1) + &
                this%vtx_src_vec(mesh%N_nodes + 2:2*mesh%N_nodes)) + &
                this%panel_normal_vels + 2.0 * this%freestream_normal_vels

            this%vortex_residual_vector = 0.5 * ( &
                this%vtx_src_vec(1:mesh%N_panels) + &
                this%vtx_src_vec(2:mesh%N_panels + 1)) - &
                this%panel_tangent_vels


            call this%update_nodal_strengths(mesh)
            call this%Kutta_vortex_update(mesh)
            
            max_source_norm = maxval(abs(this%source_residual_vector))
            max_vortex_norm = maxval(abs(this%vortex_residual_vector))
            iter = iter + 1
        end do 

        ! do i = 1, mesh%N_panels
        !         unit_normal = mesh%unit_normals(i,:)
        !         unit_tangent = mesh%unit_tangents(i,:)
        !         source_panel = 0.5*(this%source_vector(i) + this%source_vector(i+1)) 
        !         vortex_panel = 0.5*(this%vortex_vector(i) + this%vortex_vector(i+1)) 
        !         V_tangent = dot_product(this%panel_velocities(i,:), unit_tangent) 
        !         V_normal = dot_product(this%panel_velocities(i,:), unit_normal) 
        !         V_inf_normal = dot_product(this%freestream_velocity_vector,unit_normal)
        !         V_inf_tangent = dot_product(this%freestream_velocity_vector,unit_tangent)
        !         V_n_total = V_normal + V_inf_normal
        !         V_t_total = V_tangent + V_inf_tangent
        !         write(*,*) V_normal, V_inf_normal, V_tangent, V_inf_tangent,&
        !         V_n_total, V_t_total, source_panel, vortex_panel
                
        !         ! write(*,*) V_tangent, V_normal, &
        !         ! dot_product(this%freestream_velocity_vector,unit_normal), source_panel, vortex_panel
        ! end do 
        ! if (flow_verbose) then 
            ! write(*,*) "SAVER Solver Complete in ", iter, &
                    ! " out of " , this%max_relaxation_iterations, " iterations."
            
            ! write(*,*) "max source norm is ", max_source_norm
            ! write(*,*) "max vortex norm is ", max_vortex_norm
            ! write(*,*) "Here is the source vector:"
            ! do i = 1, mesh%N_nodes
            !     write(*,*) this%source_vector(i)
            ! end do 
            ! write(*,*) ""
            ! write(*,*) "Here is the vortex vector:"
            ! do i = 1, mesh%N_nodes
            !     write(*,*) this%vortex_vector(i)
            ! end do 
        ! end if 
    end subroutine flow_incompressible_SAVER_scheme


    subroutine flow_calc_pressure_coeffs(this,mesh)
        implicit none 
        class(flow_t), intent(inout) :: this
        class(mesh_t), intent(in) :: mesh
        real :: V_inf_mag, V_tangent
        integer :: i 
        V_inf_mag = sqrt(this%freestream_velocity_vector(1)**2 + &
        this%freestream_velocity_vector(2)**2)
        !$OMP parallel do default(none) shared(this,mesh,V_inf_mag) private(i, V_tangent) 
        do i = 1, mesh%N_panels
            V_tangent = dot_product(this%freestream_velocity_vector, mesh%unit_tangents(i,:)) + this%panel_tangent_vels(i)
            this%Cp_array(i) = 1.0 - (V_tangent/V_inf_mag)**2
        end do 
        if (flow_verbose) then 
            do i = 1, mesh%N_panels
                write(*,*) "Panel ", i, " Cp: ", this%Cp_array(i)
            end do
        end if
    end subroutine flow_calc_pressure_coeffs


    subroutine flow_calc_CL(this,mesh)
        implicit none 
        class(flow_t), intent(inout) :: this
        class(mesh_t), intent(in) :: mesh
        real :: total_force_x, total_force_y
        real :: force_magnitude, lift
        integer :: i 
        total_force_x = 0.0
        total_force_y = 0.0
        do i = 1, mesh%N_panels
            force_magnitude = -this%Cp_array(i)*mesh%panel_lengths(i)
            total_force_x = total_force_x + force_magnitude*mesh%unit_normals(i,1)
            total_force_y = total_force_y + force_magnitude*mesh%unit_normals(i,2)
        end do 
        lift = total_force_y*cos(this%alpha) - total_force_x*sin(this%alpha)
        this%C_L = lift/mesh%chord_length  
        write(*,*) "SAVER CL        : ", this%C_L
        lift = lift * 0.5*this%freestream_scalar_velocity**2
        write(*,*) "SAVER Gamma     :", lift/this%freestream_scalar_velocity
    end subroutine flow_calc_CL


    subroutine flow_check_boundary_condition(this, mesh)
        implicit none 
        class(flow_t), intent(inout) :: this
        class(mesh_t), intent(in) :: mesh
        integer :: i
        real :: unit_normal(2), unit_tangent(2), V_normal, V_tangent
        real :: V_inf_normal, V_inf_tangent
        real :: V_n_total, V_t_total
        real :: source_panel, vortex_panel
        call this%calc_inner_velocities(mesh)

        write(*,*) "    Induced norm vel              Free norm vel          ", &
        "Total norm vel           Induced tang vel            Free tang vel              ",    &
        "Total tang vel                 sigma_p                 gamma_p"
        do i = 1, mesh%N_panels
                unit_normal = mesh%unit_normals(i,:)
                unit_tangent = mesh%unit_tangents(i,:)
                source_panel = 0.5*(this%source_vector(i) + this%source_vector(i+1)) 
                vortex_panel = 0.5*(this%vortex_vector(i) + this%vortex_vector(i+1)) 
                V_tangent = dot_product(this%panel_velocities(i,:), unit_tangent) 
                V_normal = dot_product(this%panel_velocities(i,:), unit_normal) 
                V_inf_normal = dot_product(this%freestream_velocity_vector,unit_normal)
                V_inf_tangent = dot_product(this%freestream_velocity_vector,unit_tangent)
                V_n_total = V_normal + V_inf_normal
                V_t_total = V_tangent + V_inf_tangent
                write(*,*) V_normal, V_inf_normal, V_n_total, V_tangent,&
                V_inf_tangent,V_t_total, source_panel, vortex_panel
                
                
                ! write(*,*) V_tangent, V_normal, &
                ! dot_product(this%freestream_velocity_vector,unit_normal), source_panel, vortex_panel
        end do 
    end subroutine flow_check_boundary_condition
    

end module flow_m