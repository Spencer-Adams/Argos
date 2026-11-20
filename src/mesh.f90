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
        real :: chord_length
        real, allocatable :: nodes_matrix(:,:)
        real, allocatable :: panel_inner_nodes(:,:)
        real, allocatable :: control_points_matrix(:,:)
        real, allocatable :: unit_normal_matrix(:,:)
        real, allocatable :: unit_tangent_matrix(:,:)
        real, allocatable :: dx_dy_matrix(:,:) 
        real, allocatable :: panel_lengths_vector(:)
        ! real, allocatable :: source_p_matrices(?) !! consider making a vector where each element is a 2x2 matrix so we can save all the source p matrices. 
        ! real, allocatable :: vortex_p_matrices(?) !! consider making a vector where each element is a 2x2 matrix so we can save all the vortex p matrices. 
        real, allocatable :: AIC_source_x(:,:)  
        real, allocatable :: AIC_source_y(:,:)  
        real, allocatable :: AIC_vortex_x(:,:)  
        real, allocatable :: AIC_vortex_y(:,:)  
        real, allocatable :: AIC_vort_panel(:,:)        
        contains 
            procedure :: init => mesh_init
            procedure :: joukowski_init => mesh_joukowski_init
            procedure :: init_inner_points => mesh_init_inner_points
            procedure :: allocate_arrays => mesh_allocate_arrays
            procedure :: read_txt_csv_file => mesh_read_txt_csv_file
            procedure :: calc_cp_dxdy_tang_norm => mesh_calc_cp_dxdy_tang_norm
            procedure :: populate_AIC_matrices => mesh_populate_AIC_matrices
            procedure :: populate_VP_AIC => mesh_populate_VP_AIC
            procedure :: calculate_txt_chord_length => mesh_calculate_txt_chord_length


    end type mesh_t 

    type joukowski_t 
        real :: cylinder_radius 
        real :: sharp_epsilon  
        real :: shape_param_D
        real :: epsilon ! computed using relationship between sharp_epsilon and shape_param_D
        real, allocatable :: zeta0_vec(:) ! has to be allocatable because will be read from json object
        real, allocatable :: thetas_chi(:) 
        complex :: zeta0
        contains 
            procedure :: generate_chi_mesh => joukowski_generate_chi_mesh
            procedure :: zeta_to_z => joukowski_zeta_to_z
            procedure :: z_to_zeta => joukowski_z_to_zeta 
            procedure :: zeta_to_chi => joukowski_zeta_to_chi
            procedure :: chi_to_zeta => joukowski_chi_to_zeta 
    end type joukowski_t
    !!! type panel-> probably want this for ease of building vtk and such
    !!! type vertex -> same 
contains


    subroutine mesh_init(this, j_mesh_input, verbose)
        implicit none 
        class(mesh_t) :: this 
        type(json_value), pointer, intent(in) :: j_mesh_input
        type(json_value), pointer :: j_txt_input
        logical, intent(in) :: verbose
        real :: start_time, end_time
        start_time = get_time()
        mesh_verbose = verbose
        write(*,*) "Initializing Mesh..."
        call jsonx_get(j_mesh_input, 'type', mesh_file_type, ".txt")
        if (mesh_file_type == ".txt" .or. mesh_file_type == ".csv") then  
            call jsonx_get(j_mesh_input, 'type_txt', j_txt_input)
            call jsonx_get(j_txt_input, 'folder', mesh_file_folder, "../meshes")
            call jsonx_get(j_txt_input, 'name', mesh_file_name)
            call jsonx_get(j_txt_input, 'delimeter', mesh_file_delimeter, "comma")
            call this%read_txt_csv_file()
            call this%calculate_txt_chord_length()
        ! else if (mesh_file_type == "stl") then 
        !     call read_stl_file(this)
        ! else if (mesh_file_type == ".tri") then
        !     call read_tri_file(this) 
        else if (mesh_file_type == "joukowski") then
            call this%joukowski_init(j_mesh_input) 
        else
            write(*,*) "Mesh file type: ", mesh_file_type
            write(*,*) "WARNING: INVALID mesh_file_type. PROGRAM WILL CRASH"
            stop
        end if 
        this%N_panels = this%N_nodes-1
        call this%calc_cp_dxdy_tang_norm()
        call this%init_inner_points()
        call this%populate_AIC_matrices()
        call this%populate_VP_AIC()
        end_time = get_time()
        write(*,*) "Mesh Initialization Time: ", end_time-start_time, " seconds"

    end subroutine mesh_init


    subroutine mesh_joukowski_init(this, j_mesh_input)
        implicit none 
        class(mesh_t), intent(inout) :: this 
        type(json_value), pointer :: j_mesh_input, j_joukowski_input
        type(joukowski_t) :: jouk
        call jsonx_get(j_mesh_input, 'type_joukowski', j_joukowski_input)
        call jsonx_get(j_joukowski_input, 'cylinder_radius', jouk%cylinder_radius)
        call jsonx_get(j_joukowski_input, 'N_nodes', this%N_nodes)
        call jsonx_get(j_joukowski_input, 'shape_param_D', jouk%shape_param_D)
        call jsonx_get(j_joukowski_input, "zeta0_vec", jouk%zeta0_vec, 0.0, 2) ! gets correct size (default of zero in each entry)
        jouk%zeta0 = cmplx(jouk%zeta0_vec(1), jouk%zeta0_vec(2))
        jouk%sharp_epsilon = jouk%cylinder_radius - sqrt(jouk%cylinder_radius**2 - aimag(jouk%zeta0)**2) - real(jouk%zeta0)**2
        jouk%epsilon = jouk%shape_param_D*(jouk%cylinder_radius - jouk%sharp_epsilon) + jouk%epsilon
        call this%generate_chi_mesh()
    end subroutine mesh_joukowski_init


    subroutine joukowski_zeta_to_z(this, zeta, z) 
        implicit none 
        class(joukowski_t), intent(inout) :: this
        complex, intent(in) :: zeta
        complex, intent(inout) :: z
        z = zeta + (this%cylinder_radius - this%epsilon)**2/(zeta) ! consider adding protection for when zeta = 0 + 0i
    end subroutine joukowski_zeta_to_z


    subroutine joukowski_z_to_zeta(this, z, zeta) ! Eq. 104 in phillips complex variables doc. 
        implicit none 
        class(joukowski_t), intent(inout) :: this 
        complex, intent(in) :: z 
        complex, intent(inout) :: zeta 
        complex :: z1, zeta2
        z1 = z**2 - 4*(this%cylinder_radius - this%epsilon)**2
        if (real(z1) > 0) then 
            zeta = 0.5*(z + sqrt(z1))
            zeta2 = 0.5*(z - sqrt(z1))
        else if (real(z1) < 0) then 
            zeta = 0.5*(z - cmplx(0,1)*sqrt(-z1)) ! cmplx(a,b) is the complex number where constant a is the real part, and constant b is the imaginary part 
            zeta2 = 0.5*(z + cmplx(0,1)*sqrt(-z1))
        else if (aimag(z1) >= 0) then 
            zeta = 0.5*(z + sqrt(z1))
            zeta2 = 0.5*(z - sqrt(z1))
        else 
            zeta = 0.5*(z - cmplx(0,1)*sqrt(-z1))
            zeta2 = 0.5*(z + cmplx(0,1)*sqrt(-z1))
        end if 
        if (abs(zeta2 - this%zeta0) > abs(zeta - this%zeta0)) then 
            zeta = zeta2
        end if 
    end subroutine joukowski_z_to_zeta


    subroutine joukowski_zeta_to_chi(this, zeta, chi) ! used to translate coordinate frame from centered on circular cylinder to actual zeta plane
        implicit none 
        class(joukowski_t), intent(inout) :: this 
        complex, intent(in) :: zeta 
        complex, intent(inout) :: chi
        chi = zeta - this%zeta0
    end subroutine joukowski_zeta_to_chi

    
    subroutine joukowski_chi_to_zeta(this, chi, zeta) ! used to translate coordinate frame from centered on circular cylinder to actual zeta plane
        implicit none 
        class(joukowski_t), intent(inout) :: this 
        complex, intent(in) :: chi 
        complex, intent(inout) :: zeta
        zeta = Chi + this%zeta0
    end subroutine joukowski_chi_to_zeta


    subroutine joukowski_generate_chi_mesh(this)
        implicit none 
        class(joukowski_t), intent(inout) :: this 
        type(mesh_t) :: mesh
        integer :: i 
        allocate(this%thetas_chi(mesh%N_nodes))
        do i = 1, mesh%N_nodes 
            this%thetas_chi(i) = ((i - 1)*2*PI)/(mesh%N_nodes - 1)
        end do 
    end subroutine joukowski_generate_chi_mesh


    subroutine mesh_calculate_txt_chord_length(this) 
        implicit none 
        class(mesh_t), intent(inout) :: this
        real :: chord_length, max_x, min_x, min_y
        integer :: i, save_min_i, save_max_i
        min_x = 100
        min_y = 100
        max_x = 0.0

        do i = 1, this%N_nodes
            if (abs(this%nodes_matrix(i,2))<min_y) then 
                min_y = abs(this%nodes_matrix(i,2))  
                ! write(*,*) "min_y:", min_y            
            end if 
            if (this%nodes_matrix(i,1)<min_x) then
                min_x = this%nodes_matrix(i,1)
                save_min_i = i
                ! write(*,*) "min x:", min_x
            else if  (this%nodes_matrix(i,1)>max_x) then
                max_x = this%nodes_matrix(i,1)
                save_max_i = i
                ! write(*,*) "max x:", max_x
            end if   
            ! write(*,*) this%nodes_matrix(i,:) 
        end do 
        this%chord_length = max_x - min_x
    end subroutine mesh_calculate_txt_chord_length


    subroutine mesh_init_inner_points(this)
        implicit none 
        class(mesh_t), intent(inout) :: this
        integer :: i 
        this%panel_inner_nodes = this%control_points_matrix
        do i = 1, this%N_panels
            this%panel_inner_nodes(i,:) = this%panel_inner_nodes(i,:) - 0.0001*this%unit_normal_matrix(i,:) ! shift points interior
        end do 
    end subroutine mesh_init_inner_points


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
        allocate(this%panel_inner_nodes(this%N_panels,2)) ! initialize at zero. 
        allocate(this%control_points_matrix(this%N_panels,2))
        allocate(this%unit_normal_matrix(this%N_panels,2))
        allocate(this%unit_tangent_matrix(this%N_panels,2))
        allocate(this%dx_dy_matrix(this%N_panels,2)) ! each row is [dx, dy]
        allocate(this%panel_lengths_vector(this%N_panels))
        allocate(this%AIC_source_x(this%N_panels,this%N_nodes)) !! Not a square system (N-1,N) (no Kutta row)
        allocate(this%AIC_source_y(this%N_panels,this%N_nodes)) !! Not a square system (N-1,N) (no Kutta row)
        allocate(this%AIC_vortex_x(this%N_panels,this%N_nodes)) !! Not a square system (N-1,N) (no Kutta row)
        allocate(this%AIC_vortex_y(this%N_panels,this%N_nodes)) !! Not a square system (N-1,N) (no Kutta row)
        allocate(this%AIC_vort_panel(this%N_nodes,this%N_nodes)) ! Square system. 
    end subroutine mesh_allocate_arrays


    subroutine mesh_calc_cp_dxdy_tang_norm(this) ! cp meaning control point in this context
        implicit none
        class(mesh_t), intent(inout) :: this
        integer :: i 
        real:: panel_vec(2) = (/0.0,0.0/)
        real :: point1(2), point2(2)
        !! This is shared because each thread updates different rows of the mesh arrays. panel_vec, point1, and point2 are private so each thread has its own scratch variables.
        !$OMP parallel do default(none) shared(this) private(i, panel_vec, point1, point2) 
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
        real :: rotation_matrix_pan_to_glob(2,2)

        this%AIC_source_x = 0.0
        this%AIC_source_y = 0.0
        this%AIC_vortex_x = 0.0
        this%AIC_vortex_y = 0.0

        !$OMP parallel do default(none) shared(this) &
        !$OMP private(j, length_j, point1, point2, control_point, xi_eta, Phi_Psi, &
        !$OMP rotation_matrix_pan_to_glob, local_vort_p, local_src_p, global_vort_p, global_src_p) 
        do i = 1, this%N_panels
            do j = 1, this%N_panels
                length_j = this%panel_lengths_vector(j)
                point1 = this%nodes_matrix(j,:)
                point2 = this%nodes_matrix(j+1,:)
                control_point = this%control_points_matrix(i,:)
                xi_eta = calc_panel_coords(control_point, point1, point2, length_j)
                Phi_Psi = calc_Phi_Psi(xi_eta, length_j)
                rotation_matrix_pan_to_glob = rotate_panel_to_glob(point1, point2, length_j) ! this is the rotation matrix 
                if (i /= j) then !!! Add self-influence from external limit in else statement. 
                    local_vort_p = calc_local_vortical_p_matrix(Phi_Psi,xi_eta,length_j)
                    local_src_p = calc_local_source_p_matrix(Phi_Psi,xi_eta,length_j)
                    global_vort_p = calc_global_p_matrix(rotation_matrix_pan_to_glob,local_vort_p)
                    global_src_p = calc_global_p_matrix(rotation_matrix_pan_to_glob,local_src_p)
                else 
                    ! PANEL SELF-INFLUENCE
                    local_vort_p(1,1) = 0.25 ! the local vort p and src p values in this instance are for self-influence. Plug eta = 0 and xi = length/2 into Eqs. 1.5.11 and 1.6.23 in Mechanics of Flight to get these
                    local_vort_p(1,2) = 0.25
                    local_vort_p(2,1) = -1.0/(2.0*PI)
                    local_vort_p(2,2) = 1.0/(2.0*PI)
                    global_vort_p = calc_global_p_matrix(rotation_matrix_pan_to_glob,local_vort_p)

                    local_src_p(1,1) = 1.0/(2.0*PI)
                    local_src_p(1,2) = -1.0/(2.0*PI)
                    local_src_p(2,1) = 0.25
                    local_src_p(2,2) = 0.25
                    global_src_p = calc_global_p_matrix(rotation_matrix_pan_to_glob,local_src_p)
                end if 
                !! source AIC population (don't do normal components only like Phillips does)
                this%AIC_source_x(i,j) = this%AIC_source_x(i,j) + global_src_p(1,1)
                this%AIC_source_x(i,j+1) = this%AIC_source_x(i,j+1) + global_src_p(1,2)
                this%AIC_source_y(i,j) = this%AIC_source_y(i,j) + global_src_p(2,1)
                this%AIC_source_y(i,j+1) = this%AIC_source_y(i,j+1) + global_src_p(2,2)
                !! vortex AIC population (don't do normal components only like Phillips does)
                this%AIC_vortex_x(i,j) = this%AIC_vortex_x(i,j) + global_vort_p(1,1)
                this%AIC_vortex_x(i,j+1) = this%AIC_vortex_x(i,j+1) + global_vort_p(1,2)
                this%AIC_vortex_y(i,j) = this%AIC_vortex_y(i,j) + global_vort_p(2,1)
                this%AIC_vortex_y(i,j+1) = this%AIC_vortex_y(i,j+1) + global_vort_p(2,2) 
            end do 
        end do 
        if (mesh_verbose) then
            write(*,*) "" 
            write(*,*) ""
            write(*,*) "Vortex AIC_x Matrix" 
            do i = 1, this%N_panels
                write(*,*) this%AIC_vortex_x(i,:)
            end do 
            write(*,*) "" 
            write(*,*) ""
            write(*,*) "Vortex AIC_y Matrix" 
            do i = 1, this%N_panels
                write(*,*) this%AIC_vortex_y(i,:)
            end do 
            write(*,*) "" 
            write(*,*) ""
            write(*,*) "Source AIC_x Matrix" 
            do i = 1, this%N_panels
                write(*,*) this%AIC_source_x(i,:)
            end do
            write(*,*) "" 
            write(*,*) ""
            write(*,*) "Source AIC_y Matrix" 
            do i = 1, this%N_panels
                write(*,*) this%AIC_source_y(i,:)
            end do  
        end if 
    end subroutine mesh_populate_AIC_matrices

    subroutine mesh_populate_VP_AIC(this) !!!!!! CLASSIC HESS-SMITH VPM (AS OUTLINED BY PHILLIPS in MECH of FLIGHT)
        implicit none 
        class(mesh_t), intent(inout) :: this
        integer :: i, j
        real :: length_j, length_i
        real :: local_vort_p(2,2), local_src_p(2,2), global_vort_p(2,2), global_src_p(2,2)
        real :: point1(2), point2(2), control_point(2), xi_eta(2), Phi_Psi(2)
        real :: rotation_matrix_pan_to_glob(2,2)

        this%AIC_vort_panel = 0.0

        !$OMP parallel do default(none) shared(this) &
        !$OMP private(j, length_j, length_i, point1, point2, control_point, xi_eta, Phi_Psi, &
        !$OMP rotation_matrix_pan_to_glob, local_vort_p, local_src_p, global_vort_p, global_src_p) 
        do i = 1, this%N_panels
            length_i = this%panel_lengths_vector(i)
            do j = 1, this%N_panels
                length_j = this%panel_lengths_vector(j)
                point1 = this%nodes_matrix(j,:)
                point2 = this%nodes_matrix(j+1,:)
                control_point = this%control_points_matrix(i,:)
                xi_eta = calc_panel_coords(control_point, point1, point2, length_j)
                Phi_Psi = calc_Phi_Psi(xi_eta, length_j)
                rotation_matrix_pan_to_glob = rotate_panel_to_glob(point1, point2, length_j) ! this is the rotation matrix 
                local_vort_p = calc_local_vortical_p_matrix(Phi_Psi,xi_eta,length_j)
                global_vort_p = calc_global_p_matrix(rotation_matrix_pan_to_glob,local_vort_p)
                this%AIC_vort_panel(i,j) = this%AIC_vort_panel(i,j) + ((point2(1)-point1(1))/(length_i))*global_vort_p(2,1) &
                                            -((point2(1)-point1(1))/(length_i))*global_vort_p(1,1)
                this%AIC_vort_panel(i,j+1) = this%AIC_vort_panel(i,j+1) + ((point2(1)-point1(1))/(length_i))*global_vort_p(2,2) &
                                            -((point2(1)-point1(1))/(length_i))*global_vort_p(1,2)
            end do 
        end do 
        if (mesh_verbose) then
            write(*,*) "" 
            write(*,*) ""
            write(*,*) "Vortex Panel AIC Matrix" 
            do i = 1, this%N_nodes
                write(*,*) this%AIC_vort_panel(i,:)
            end do 
        end if 
    end subroutine mesh_populate_VP_AIC

end module mesh_m

    ! function calc_Aij_and_Aij_plus_one(point1,point2,panel_length,P_global, current) result(Aij_and_Aij_p_one) !! (for regular vort-panel code)
    !     implicit none 
    !     real, intent(in) :: point1(2), point2(2), panel_length, P_global(2,2)
    !     real :: Aij_and_Aij_p_one(2), current(2)
    !     real :: P11, P12, P21, P22, delta_x, delta_y 
    !     P11 = P_global(1,1)
    !     P12 = P_global(1,2)
    !     P21 = P_global(2,1)
    !     P22 = P_global(2,2)
    !     delta_x = (point2(1)-point1(1))/panel_length
    !     delta_y = (point2(2)-point1(2))/panel_length
    !     Aij_and_Aij_p_one(1) = current(1) + delta_x*P21 - delta_y*P11 !!! 1.6.25 Mech of Flight
    !     Aij_and_Aij_p_one(2) = current(2) + delta_x*P22 - delta_y*P12 
    ! end function calc_Aij_and_Aij_plus_one