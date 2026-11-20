module flow_m
    use mesh_m
    implicit none 
    logical :: flow_verbose
    logical :: relaxation_verbose

    type flow_t
        type(json_value), pointer :: j_flow 
        real :: alpha
        real :: freestream_scalar_velocity
        real :: freestream_velocity_vector(2)
        real :: initial_vortex
        real :: acceptable_vort_error 
        real :: acceptable_source_error 
        real :: acceptable_Kutta_error 
        integer :: max_relaxation_iterations 
        real :: vortex_relaxation_factor 
        real :: source_relaxation_factor 
        real :: C_L
        real, allocatable :: source_vector(:), vortex_vector(:)
        real, allocatable :: panel_centered_source_vector(:), panel_centered_vortex_vector(:)
        real, allocatable :: panel_velocities(:,:)
        real, allocatable :: Cp_array(:)
        real, allocatable :: vortex_residual_vector(:)
        real, allocatable :: source_residual_vector(:)

        contains
            procedure :: init => flow_init
            procedure :: init_relax => flow_init_relax
            procedure :: allocate_arrays => flow_allocate_arrays
            procedure :: incompressible_saver_scheme => flow_incompressible_SAVER_scheme
            procedure :: initialize_src_and_vrt => flow_initialize_src_and_vrt
            procedure :: calc_velocity => flow_calc_velocity
            procedure :: update_residuals => flow_update_residuals
            procedure :: Kutta_vortex_update => flow_Kutta_vortex_update
            procedure :: calc_pressure_coeffs => flow_calc_pressure_coeffs
            procedure :: calc_CL => flow_calc_CL
            procedure :: run => flow_run

    end type flow_t

    !!! type compressible

    !!! type shock
    
contains 

    subroutine flow_init(this, mesh, j_flow_input, verbose)
        implicit none 
        class(flow_t), intent(inout) :: this
        class(mesh_t), intent(in) :: mesh 
        type(json_value), pointer, intent(in) :: j_flow_input
        logical, intent(in) :: verbose 
        flow_verbose = verbose
        write(*,*) "Initializing Flow..."
        call jsonx_get(j_flow_input, "alpha[deg]", this%alpha, 0.0)
        this%alpha = this%alpha*PI/180.0
        call jsonx_get(j_flow_input, "freestream_velocity", this%freestream_scalar_velocity, 10.0)
        this%freestream_velocity_vector = (/this%freestream_scalar_velocity*cos(this%alpha), &
                                            this%freestream_scalar_velocity*sin(this%alpha)/)
        call jsonx_get(j_flow_input, "initial_vortex", this%initial_vortex)

        call this%init_relax(j_flow_input)
        call this%allocate_arrays(mesh)
        call this%initialize_src_and_vrt(mesh)

        if (flow_verbose) then 
            write(*,*) "Alpha[rad]: ", this%alpha
            write(*,*) "Freestream Velocity: ", this%freestream_scalar_velocity
            write(*,*) "Freestream Velocity Vector: ", this%freestream_velocity_vector
            write(*,*) "Initial vortex: ", this%initial_vortex
            write(*,*) "Acceptable Vortex Error: ", this%acceptable_vort_error
            write(*,*) "Acceptable Source Error: ", this%acceptable_source_error
            write(*,*) "Acceptable Kutta Error: ", this%acceptable_Kutta_error
            write(*,*) "Max Relaxation Iterations: ", this%max_relaxation_iterations
            write(*,*) "Vortex Relaxation Factor: ", this%vortex_relaxation_factor
            write(*,*) "Source Relaxation Factor: ", this%source_relaxation_factor
        end if 

    end subroutine flow_init


    subroutine flow_init_relax(this, j_flow_input)
        implicit none 
        class(flow_t), intent(inout) :: this
        type(json_value), pointer, intent(in) :: j_flow_input
        call jsonx_get(j_flow_input, "relaxation.acceptable_vort_error", this%acceptable_vort_error)
        call jsonx_get(j_flow_input, "relaxation.acceptable_source_error", this%acceptable_source_error)
        call jsonx_get(j_flow_input, "relaxation.acceptable_source_error", this%acceptable_Kutta_error)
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
        allocate(this%panel_centered_source_vector(mesh%N_panels))
        allocate(this%panel_centered_vortex_vector(mesh%N_panels))
        allocate(this%panel_velocities(mesh%N_panels,2))
        allocate(this%source_residual_vector(mesh%N_panels))
        allocate(this%vortex_residual_vector(mesh%N_panels))
        allocate(this%Cp_array(mesh%N_panels))
    end subroutine flow_allocate_arrays


    subroutine flow_initialize_src_and_vrt(this, mesh)
        implicit none 
        class(flow_t), intent(inout) :: this
        class(mesh_t), intent(in) :: mesh
        integer :: i
        real :: length_minus, length, val_minus, val
        do i = 1, mesh%N_panels
            this%panel_centered_source_vector(i) = &
            -dot_product(mesh%unit_normal_matrix(i,:),this%freestream_velocity_vector(:)) + 0.0 !!! 0.0 as a reminder that Vnbc doesn't necessarily HAVE to be zero.
            this%panel_centered_vortex_vector(i) = this%initial_vortex
        end do 
        this%source_vector(1) = this%panel_centered_source_vector(1)
        this%vortex_vector(1) = this%panel_centered_vortex_vector(1)
        this%source_vector(mesh%N_nodes) = this%panel_centered_source_vector(mesh%N_panels)
        this%vortex_vector(mesh%N_nodes) = this%panel_centered_vortex_vector(mesh%N_panels)

        do i = 2, mesh%N_nodes - 1 
            length_minus = mesh%panel_lengths_vector(i-1)
            length = mesh%panel_lengths_vector(i)
            val_minus = this%panel_centered_source_vector(i-1)
            val = this%panel_centered_source_vector(i)
            this%source_vector(i) = (length_minus*val_minus + length*val)/(length_minus+length)
            
            val_minus = this%panel_centered_vortex_vector(i-1)
            val = this%panel_centered_vortex_vector(i)
            this%vortex_vector(i) = (length_minus*val_minus + length*val)/(length_minus+length)
        end do 
    end subroutine flow_initialize_src_and_vrt


    subroutine flow_run(this, mesh)
        implicit none 
        class(flow_t), intent(inout) :: this
        class(mesh_t), intent(in) :: mesh
        call this%incompressible_saver_scheme(mesh)
        call this%calc_pressure_coeffs(mesh)
        call this%calc_CL(mesh)
    end subroutine flow_run


    subroutine flow_calc_velocity(this, mesh)
        implicit none 
        class(flow_t), intent(inout) :: this
        class(mesh_t), intent(in) :: mesh
        real :: Vx_vort(mesh%N_panels), Vx_source(mesh%N_panels) 
        real :: Vy_vort(mesh%N_panels), Vy_source(mesh%N_panels) 
        Vx_vort = matmul(mesh%AIC_vortex_x, this%vortex_vector) 
        Vy_vort = matmul(mesh%AIC_vortex_y, this%vortex_vector)
        Vx_source = matmul(mesh%AIC_source_x, this%source_vector) 
        Vy_source = matmul(mesh%AIC_source_y, this%source_vector) 
        this%panel_velocities(:,1) = Vx_vort + Vx_source
        this%panel_velocities(:,2) = Vy_vort + Vy_source 
    end subroutine flow_calc_velocity


 subroutine flow_update_residuals(this, mesh)
        implicit none
        class(flow_t), intent(inout) :: this
        class(mesh_t), intent(in) :: mesh
        real :: residual_s_blend, residual_v_blend
        real :: length_minus, length
        integer :: j
        ! Boundary one
        this%source_vector(1) = this%source_vector(1) - &
                                this%source_relaxation_factor*this%source_residual_vector(1)
        this%vortex_vector(1) = this%vortex_vector(1) - &
                                this%vortex_relaxation_factor*this%vortex_residual_vector(1)
        ! interior
        do j = 2, mesh%N_nodes - 1
            length_minus = mesh%panel_lengths_vector(j-1)
            length = mesh%panel_lengths_vector(j)
            residual_s_blend = (length_minus*this%source_residual_vector(j-1)&
                                + length*this%source_residual_vector(j))/(length_minus + length)
            residual_v_blend = (length_minus*this%vortex_residual_vector(j-1)&
                                + length*this%vortex_residual_vector(j))/(length_minus + length)
            this%source_vector(j) = this%source_vector(j) - this%source_relaxation_factor*residual_s_blend
            this%vortex_vector(j) = this%vortex_vector(j) - this%vortex_relaxation_factor*residual_v_blend
        end do
        ! upper trailing edge
        this%source_vector(mesh%N_nodes) = this%source_vector(mesh%N_nodes) - &
                this%source_relaxation_factor*this%source_residual_vector(Mesh%N_panels)
        this%vortex_vector(mesh%N_nodes) = this%vortex_vector(mesh%N_nodes) - &
                this%vortex_relaxation_factor*this%vortex_residual_vector(Mesh%N_panels)
    end subroutine flow_update_residuals


    subroutine flow_Kutta_vortex_update(this, mesh)
        implicit none 
        class(flow_t), intent(inout) :: this
        class(mesh_t), intent(in) :: mesh
        real :: te_error
        integer :: i 
        te_error = this%vortex_vector(mesh%N_nodes) + this%vortex_vector(1)
        if (abs(te_error)>this%acceptable_Kutta_error) then 
            do i = 1, mesh%N_nodes
                this%vortex_vector(i) = this%vortex_vector(i) - &
                !  0.5*this%vortex_relaxation_factor*te_error
                 0.5*te_error
            end do 
        end if 
    end subroutine flow_Kutta_vortex_update


    subroutine flow_incompressible_SAVER_scheme(this,mesh)
        implicit none 
        class(flow_t), intent(inout) :: this
        class(mesh_t), intent(in) :: mesh
        integer :: ell, i
        real :: max_vortex_norm, max_source_norm 
        real :: u_hat(2), s_hat(2), Vn_ext, Vs_ext
        real :: epsilon_n, source_target, vortex_target
        real :: source_panel, vortex_panel
        real :: source_slope, vortex_slope
        max_vortex_norm = 999.0
        max_source_norm = 999.0
        ell = 0
        do while (((max_vortex_norm>this%acceptable_vort_error) .or. &
            (max_source_norm>this%acceptable_source_error)) .and. &
            (ell < this%max_relaxation_iterations))
            call this%calc_velocity(mesh)
            
            do i = 1, mesh%N_panels
                u_hat = mesh%unit_normal_matrix(i,:)
                s_hat = mesh%unit_tangent_matrix(i,:)
                
                source_panel = 0.5*(this%source_vector(i) + this%source_vector(i+1)) 
                vortex_panel = 0.5*(this%vortex_vector(i) + this%vortex_vector(i+1)) 
                source_slope = (this%source_vector(i+1) - this%source_vector(i)) &
                            / mesh%panel_lengths_vector(i)

                vortex_slope = (this%vortex_vector(i+1) - this%vortex_vector(i)) &
                            / mesh%panel_lengths_vector(i)
                ! Vs_ext = dot_product(this%panel_velocities(i,:), s_hat) + 0.5*vortex_panel
                ! Vn_ext = dot_product(this%panel_velocities(i,:), u_hat) + 0.5*source_panel 

                !! Exterior tangential velocity
                Vs_ext = dot_product(this%panel_velocities(i,:), s_hat) &
                    + 0.5*vortex_panel &
                    + 0.25*vortex_slope*mesh%panel_lengths_vector(i) &
                    - (source_slope*mesh%panel_lengths_vector(i))/(2.0*PI)

                !! Exterior normal velocity
                Vn_ext = dot_product(this%panel_velocities(i,:), u_hat) &
                    + 0.5*source_panel &
                    + 0.25*source_slope*mesh%panel_lengths_vector(i) &
                    + (vortex_slope*mesh%panel_lengths_vector(i))/(2.0*PI)


                epsilon_n = - Vn_ext  
                source_target = -dot_product(u_hat,this%freestream_velocity_vector) + epsilon_n
                vortex_target = Vs_ext - dot_product(s_hat, this%freestream_velocity_vector)

                this%source_residual_vector(i) = source_panel - source_target 
                this%vortex_residual_vector(i) = vortex_panel - vortex_target 
            end do 
            ! Update residuals for linear panels
            call this%update_residuals(mesh) ! this updates the source and vortex strengths 
            call this%Kutta_vortex_update(mesh)
            
            max_source_norm = maxval(abs(this%source_residual_vector))
            max_vortex_norm = maxval(abs(this%vortex_residual_vector))
            ell = ell + 1
        end do 

        ! if (flow_verbose) then 
            write(*,*) "SAVER Solver Complete in ", ell, &
                    " out of " , this%max_relaxation_iterations, " iterations."
            
            write(*,*) "max source norm is ", max_source_norm
            write(*,*) "max vortex norm is ", max_vortex_norm
        ! end if 
    end subroutine flow_incompressible_SAVER_scheme


    subroutine flow_calc_pressure_coeffs(this,mesh)
        implicit none 
        class(flow_t), intent(inout) :: this
        class(mesh_t), intent(in) :: mesh
        real :: V_inf_mag, Vs_ext  
        integer :: i 
        V_inf_mag = sqrt(this%freestream_velocity_vector(1)**2 + &
        this%freestream_velocity_vector(2)**2)
        do i = 1, mesh%N_panels
            Vs_ext = dot_product(this%panel_velocities(i,:), mesh%unit_tangent_matrix(i,:)) + 0.5*this%vortex_vector(i)
            this%Cp_array(i) = 1.0 - (Vs_ext/V_inf_mag)**2
        end do 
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
            force_magnitude = -this%Cp_array(i)*mesh%panel_lengths_vector(i)
            total_force_x = total_force_x + force_magnitude*mesh%unit_normal_matrix(i,0)
            total_force_y = total_force_y + force_magnitude*mesh%unit_normal_matrix(i,1)
        end do 
        lift = total_force_y*cos(this%alpha) - total_force_x*sin(this%alpha)
        this%C_L = lift/1.0 !!! assumes chord is 1.0 
        write(*,*) "Lift is: ", this%C_L
    end subroutine flow_calc_CL

end module flow_m

module mesh_m
    use jsonx_m
    use linalg_mod
    use micro_time_m
    implicit none
    character(len=:), allocatable :: mesh_file_folder
    character(len=:), allocatable :: mesh_file_name
    character(len=:), allocatable :: mesh_file_type
    character(len=:), allocatable :: mesh_file_delimeter 
    logical :: mesh_verbose 
    real, parameter :: PI = 3.141592653589793

    type mesh_t 
        type(json_value), pointer :: j_geometry

        integer :: N_nodes ! nodes are the locations where strengths are determined
        integer :: N_panels ! N_nodes - 1: control points located at panel centroids
        real, allocatable :: nodes_matrix(:,:)
        real, allocatable :: control_points_matrix(:,:)
        real, allocatable :: unit_normal_matrix(:,:)
        real, allocatable :: unit_tangent_matrix(:,:)
        real, allocatable :: dx_dy_matrix(:,:) 
        real, allocatable :: panel_lengths_vector(:)
        real, allocatable :: AIC_source_x(:,:)  
        real, allocatable :: AIC_source_y(:,:)  
        real, allocatable :: AIC_vortex_x(:,:)  
        real, allocatable :: AIC_vortex_y(:,:)  

    
        contains 
            procedure :: init => mesh_init
            procedure :: allocate_arrays => mesh_allocate_arrays
            procedure :: read_txt_csv_file => mesh_read_txt_csv_file
            procedure :: calc_cp_dxdy_tang_norm => mesh_calc_cp_dxdy_tang_norm
            procedure :: populate_AIC_matrices => mesh_populate_AIC_matrices


    end type mesh_t 
    !!! type panel-> probably want this for ease of building vtk and such
    !!! type vertex -> same 
contains


    subroutine mesh_init(this, j_mesh_input, verbose)
        implicit none 
        class(mesh_t) :: this 
        type(json_value), pointer, intent(in) :: j_mesh_input
        logical, intent(in) :: verbose
        mesh_verbose = verbose
        write(*,*) "Initializing Mesh..."
        call jsonx_get(j_mesh_input, 'folder', mesh_file_folder, "../meshes")
        call jsonx_get(j_mesh_input, 'name', mesh_file_name)
        call jsonx_get(j_mesh_input, 'type', mesh_file_type, ".txt")
        call jsonx_get(j_mesh_input, 'delimeter', mesh_file_delimeter, "comma")

        if (mesh_file_type == ".txt" .or. mesh_file_type == ".csv") then 
            call this%read_txt_csv_file()
        ! else if (mesh_file_type == "stl") then 
        !     call read_stl_file(this)
        ! else if (mesh_file_type == ".tri") then
        !     call read_tri_file(this) 
        else 
            write(*,*) "WARNING: INVALID mesh_file_type. PROGRAM WILL CRASH"
            stop
        end if 
        
        call this%calc_cp_dxdy_tang_norm()
        call this%populate_AIC_matrices()

    end subroutine mesh_init


    subroutine mesh_read_txt_csv_file(this) !!!! THE DATA EXTRACTION PORTIONS OF THIS SUBROUTINE WERE GENERATED BY CHATGPT
        implicit none
        class(mesh_t), intent(inout) :: this
        integer :: unit
        integer :: ios
        integer :: i
        character(len=500) :: filename
        character(len=500) :: line
        logical :: has_header
        real :: x, y
        ! Construct full filename
        filename = trim(mesh_file_folder) // "/" // &
                trim(mesh_file_name) // &
                trim(mesh_file_type)
        unit = 10
        open(unit=unit, file=filename, status="old", action="read", iostat=ios)
        if (ios /= 0) then
            write(*,*) "ERROR: Unable to open mesh file:"
            write(*,*) trim(filename)
            stop
        end if
        ! Determine whether first line is a header
        read(unit,'(A)',iostat=ios) line

        if (ios /= 0) then
            write(*,*) "ERROR: Mesh file is empty."
            stop
        end if

        read(line,*,iostat=ios) x, y

        has_header = (ios /= 0)
        ! Count remaining data lines
        this%N_nodes = 0
        do
            read(unit,'(A)',iostat=ios) line
            if (ios /= 0) exit
            if (len_trim(line) > 0) then
                this%N_nodes = this%N_nodes + 1
            end if
        end do
        ! If there was no header, the first line was data.
        if (.not. has_header) then
            this%N_nodes = this%N_nodes + 1
        end if
        this%N_panels = this%N_nodes - 1

        !!! Allocate arrays (mesh nodes, unit tangents, unit normals, dx, dy, source strength vec, vortex strength vec)
        call this%allocate_arrays()
        !!!
        
        ! Read coordinates
        rewind(unit)
        if (has_header) then
            read(unit,*)
        end if
        do i = 1, this%N_nodes
            read(unit,*,iostat=ios) x, y
            if (ios /= 0) then
                write(*,*) "ERROR reading mesh file."
                stop
            end if
            this%nodes_matrix(i,1) = x
            this%nodes_matrix(i,2) = y
        end do
        close(unit)
        if (mesh_verbose) then
            write(*,'(A,I6)') "    Number of nodes  : ", this%N_nodes
            write(*,'(A,I6)') "    Number of panels : ", this%N_panels
            write(*,*) "Here are the mesh nodes:"
            do i = 1,this%N_nodes 
                write(*,*) this%nodes_matrix(i,:)
            end do 
        end if
    end subroutine mesh_read_txt_csv_file


    subroutine mesh_allocate_arrays(this)
        implicit none 
        class(mesh_t), intent(inout) :: this
        allocate(this%nodes_matrix(this%N_nodes,2))
        allocate(this%control_points_matrix(this%N_panels,2))
        allocate(this%unit_normal_matrix(this%N_panels,2))
        allocate(this%unit_tangent_matrix(this%N_panels,2))
        allocate(this%dx_dy_matrix(this%N_panels,2)) ! each row is [dx, dy]
        allocate(this%panel_lengths_vector(this%N_panels))
        allocate(this%AIC_source_x(this%N_panels,this%N_nodes)) !! Not a square system (N-1,N) (no Kutta row)
        allocate(this%AIC_source_y(this%N_panels,this%N_nodes)) !! Not a square system (N-1,N) (no Kutta row)
        allocate(this%AIC_vortex_x(this%N_panels,this%N_nodes)) !! Not a square system (N-1,N) (no Kutta row)
        allocate(this%AIC_vortex_y(this%N_panels,this%N_nodes)) !! Not a square system (N-1,N) (no Kutta row)
    end subroutine mesh_allocate_arrays


    subroutine mesh_calc_cp_dxdy_tang_norm(this)
        implicit none
        class(mesh_t), intent(inout) :: this
        integer :: i 
        real:: panel_vec(2) = (/0.0,0.0/)
        real :: point1(2), point2(2)
        do i = 1, this%N_panels
            point1 = this%nodes_matrix(i,:)
            point2 = this%nodes_matrix(i+1,:)
            this%control_points_matrix(i,:) = 0.5*(point1(:)+point2(:))
            panel_vec = point2-point1
            this%dx_dy_matrix(i,:) = panel_vec(:)
            this%panel_lengths_vector(i) = calc_vec_magnitude(panel_vec)
            this%unit_tangent_matrix(i,:) = calc_unit_vector(point1,point2) 
            this%unit_normal_matrix(i,:) = calc_unit_normal(this%unit_tangent_matrix(i,:))
        end do 

        if (mesh_verbose) then 
            write(*,*) "Control Points: "
            do i = 1, this%N_panels
                write(*,*) this%control_points_matrix(i,:)
            end do 
            write(*,*) "dx dy matrix: "
            do i = 1, this%N_panels
                write(*,*) this%dx_dy_matrix(i,:)
            end do 
            write(*,*) "Panel Lengths: "
            do i = 1, this%N_panels
                write(*,*) this%panel_lengths_vector(i)
            end do 
            write(*,*) "Unit Tangents: "
            do i = 1, this%N_panels
                write(*,*) this%unit_tangent_matrix(i,:)
            end do 
            write(*,*) "Unit Normals: "
            do i = 1, this%N_panels
                write(*,*) this%unit_normal_matrix(i,:)
            end do 
        end if 

    end subroutine mesh_calc_cp_dxdy_tang_norm


    function rotate_panel_to_glob(point1,point2,panel_length) result(rot_mat)
        implicit none 
        real, intent(in) :: point1(2), point2(2), panel_length
        real :: rot_mat(2,2),x1,x2,y1,y2
        x1 = point1(1)
        y1 = point1(2)
        x2 = point2(1)
        y2 = point2(2)
        rot_mat(1,1) = x2-x1
        rot_mat(1,2) = y1-y2
        rot_mat(2,1) = y2-y1
        rot_mat(2,2) = x2-x1
        rot_mat = rot_mat*(1/panel_length)
    end function rotate_panel_to_glob


    function calc_panel_coords(arb_point, point1, point2, panel_length) result(xi_eta)
        implicit none 
        real, intent(in) :: arb_point(2), point1(2), point2(2), panel_length
        real :: rot_mat(2,2)
        real :: xi_eta(2),x1,x2,y1,y2,point_panel_compare(2)
        x1 = point1(1)
        y1 = point1(2)
        x2 = point2(1)
        y2 = point2(2)
        rot_mat(1,1) = x2-x1
        rot_mat(1,2) = y2-y1
        rot_mat(2,1) = y1-y2
        rot_mat(2,2) = x2-x1
        point_panel_compare(1) = arb_point(1)-x1 
        point_panel_compare(2) = arb_point(2)-y1
        xi_eta = (1/panel_length)*matmul(rot_mat,point_panel_compare) !!! Eq. 1.6.20 Mech of Flight, Phillips
    end function calc_panel_coords


    function calc_Phi_Psi(xi_eta_coord, panel_length) result(Phi_Psi)
        implicit none 
        real, intent(in) :: xi_eta_coord(2), panel_length 
        real :: Phi_Psi(2), xi, eta 
        xi = xi_eta_coord(1)
        eta = xi_eta_coord(2)
        Phi_Psi(1) = atan2(eta*panel_length, eta**2 + xi**2 - xi*panel_length) !! Eq. 1.6.21 Mech of Flight, Phillips
        Phi_Psi(2) = 0.5*log((xi**2 + eta**2)/((xi - panel_length)**2 + eta**2)) !! Eq. 1.6.22 Mech of Flight, Phillips
    end function calc_Phi_Psi


    function calc_local_vortical_p_matrix(Phi_Psi, xi_eta, panel_length) result(p_vlocal)
        implicit none 
        real, intent(in) :: Phi_Psi(2), xi_eta(2), panel_length
        real :: p_vlocal(2,2), Phi, Psi, xi, eta
        Phi = Phi_Psi(1)
        Psi = Phi_Psi(2)
        xi = xi_eta(1)
        eta = xi_eta(2)
        p_vlocal(1,1) = (panel_length - xi)*Phi + eta*Psi
        p_vlocal(1,2) = xi*Phi - eta*Psi 
        p_vlocal(2,1) = eta*Phi - (panel_length - xi)*Psi - panel_length 
        p_vlocal(2,2) = -eta*Phi - xi*Psi + panel_length
        p_vlocal = p_vlocal*(1/(2*PI*panel_length)) !! See Eq. 1.5.14 Mech of Flight
    end function calc_local_vortical_p_matrix


    function calc_local_source_p_matrix(Phi_Psi, xi_eta, panel_length) result(p_slocal)
        implicit none 
        real, intent(in) :: Phi_Psi(2), xi_eta(2), panel_length
        real :: p_slocal(2,2), Phi, Psi, xi, eta
        Phi = Phi_Psi(1)
        Psi = Phi_Psi(2)
        xi = xi_eta(1)
        eta = xi_eta(2)
        p_slocal(1,1) = -eta*Phi + (panel_length - xi)*Psi + panel_length
        p_slocal(1,2) = eta*Phi + xi*Psi - panel_length
        p_slocal(2,1) = (panel_length - xi)*Phi + eta*Psi
        p_slocal(2,2) = xi*Phi - eta*Psi
        p_slocal = p_slocal*(1/(2*PI*panel_length)) !! See Eq. 1.5.11 Mech of Flight
    end function calc_local_source_p_matrix


    function calc_global_p_matrix(rotation_matrix, local_p_matrix) result(global_p_matrix)
        implicit none 
        real :: local_p_matrix(2,2), rotation_matrix(2,2)
        real :: global_p_matrix(2,2)
        global_p_matrix = matmul(rotation_matrix,local_p_matrix)
    end function calc_global_p_matrix


    subroutine mesh_populate_AIC_matrices(this)
        implicit none 
        class(mesh_t), intent(inout) :: this
        integer :: i, j
        real :: length_j
        real :: local_vort_p(2,2), local_src_p(2,2), global_vort_p(2,2), global_src_p(2,2)
        real :: point1(2), point2(2), control_point(2), xi_eta(2), Phi_Psi(2)
        real :: rot_pan_to_glob(2,2)

        this%AIC_source_x = 0.0
        this%AIC_source_y = 0.0
        this%AIC_vortex_x = 0.0
        this%AIC_vortex_y = 0.0

        do i = 1, this%N_panels
            do j = 1, this%N_panels
                length_j = this%panel_lengths_vector(j)
                point1 = this%nodes_matrix(j,:)
                point2 = this%nodes_matrix(j+1,:)
                control_point = this%control_points_matrix(i,:)
                xi_eta = calc_panel_coords(control_point, point1, point2, length_j)
                Phi_Psi = calc_Phi_Psi(xi_eta, length_j)
                rot_pan_to_glob = rotate_panel_to_glob(point1, point2, length_j) ! this is the rotation matrix 
                local_vort_p = calc_local_vortical_p_matrix(Phi_Psi,xi_eta,length_j)
                local_src_p = calc_local_source_p_matrix(Phi_Psi,xi_eta,length_j)
                global_vort_p = calc_global_p_matrix(rot_pan_to_glob,local_vort_p)
                global_src_p = calc_global_p_matrix(rot_pan_to_glob,local_src_p)
                
                if (i /= j) then !!! Add self-influence from external limit later. (Add 0.5*source and 0.5*vortex)
                    !! source AIC population (don't do normal components only like Phillips)
                    this%AIC_source_x(i,j) = this%AIC_source_x(i,j) + global_src_p(1,1)
                    this%AIC_source_x(i,j+1) = this%AIC_source_x(i,j+1) + global_src_p(1,2)
                    this%AIC_source_y(i,j) = this%AIC_source_y(i,j) + global_src_p(2,1)
                    this%AIC_source_y(i,j+1) = this%AIC_source_y(i,j+1) + global_src_p(2,2)
                    !! source AIC population (don't do normal components only like Phillips)
                    this%AIC_vortex_x(i,j) = this%AIC_vortex_x(i,j) + global_vort_p(1,1)
                    this%AIC_vortex_x(i,j+1) = this%AIC_vortex_x(i,j+1) + global_vort_p(1,2)
                    this%AIC_vortex_y(i,j) = this%AIC_vortex_y(i,j) + global_vort_p(2,1)
                    this%AIC_vortex_y(i,j+1) = this%AIC_vortex_y(i,j+1) + global_vort_p(2,2) 
                end if 
            end do 
        end do 
    end subroutine mesh_populate_AIC_matrices

end module mesh_m


module initialize_m
    use flow_m
    implicit none

    ! type(panel_t), allocatable :: panels(:)
    type(json_value), pointer :: j_main
    logical :: verbose !! used to print stuff out if wanted 
    type(mesh_t) :: mesh 
    type(flow_t) :: flow 
    
contains

    subroutine init(filename)
        implicit none 
        character(100), intent(in) :: filename
        type(json_value), pointer :: j_general, j_mesh, j_flow
        write(*,*) 'Initializing 2D Source/Vortex Panel Relaxation Scheme...'

        call jsonx_load(filename, j_main)
        
        call jsonx_get(j_main, 'general_settings', j_general)
        call jsonx_get(j_main, 'mesh', j_mesh)
        call jsonx_get(j_main, 'flow', j_flow)
        !!! Now use different json keys to extract values
        call jsonx_get(j_general, 'verbose', verbose)
        ! call mesh_init(mesh, j_mesh, verbose)    
        call mesh%init(j_mesh, verbose)  
        call flow%init(mesh, j_flow, verbose)  
        
    end subroutine init


    subroutine run()
        implicit none 
        call flow%run(mesh)
    end subroutine run


end module initialize_m