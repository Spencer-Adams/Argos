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

    type joukowski_t 
        real :: cylinder_radius 
        real :: sharp_epsilon  
        real :: Gamma_Kutta 
        real :: lift_Kutta 
        real :: shape_param_D
        real :: epsilon ! computed using relationship between sharp_epsilon and shape_param_D
        real, allocatable :: zeta0_vec(:) ! has to be allocatable because will be read from json object
        real, allocatable :: thetas_chi(:)
        complex, allocatable :: chi_mesh(:)
        complex, allocatable :: zeta_mesh(:) 
        complex, allocatable :: z_mesh(:)
        real, allocatable :: chi_nodes(:,:) 
        real, allocatable :: chi_control_points(:,:)
        real, allocatable :: chi_unit_normals(:,:)
        real, allocatable :: chi_unit_tangents(:,:)
        real, allocatable :: zeta_nodes(:,:) 
        real, allocatable :: zeta_control_points(:,:)
        real, allocatable :: zeta_unit_normals(:,:)
        real, allocatable :: zeta_unit_tangents(:,:)
        real, allocatable :: z_nodes(:,:) 
        real, allocatable :: z_control_points(:,:)
        real, allocatable :: z_unit_normals(:,:)
        real, allocatable :: z_unit_tangents(:,:)
        complex :: zeta0
        ! contains 

    end type joukowski_t
    !!! type panel-> probably want this for ease of building vtk and such
    !!! type vertex -> same 

    type mesh_t 
        type(json_value), pointer :: j_geometry
        type(joukowski_t) :: jouk
        integer :: N_nodes ! nodes are the locations where strengths are determined
        integer :: N_panels ! N_nodes - 1: control points located at panel centroids
        real :: chord_length
        real, allocatable :: nodes(:,:)
        real, allocatable :: panel_inner_nodes(:,:)
        real, allocatable :: control_points(:,:)
        real, allocatable :: unit_normals(:,:)
        real, allocatable :: unit_tangents(:,:)
        real, allocatable :: panel_lengths(:)
        ! real, allocatable :: source_p_matrices(?) !! consider making a vector where each element is a 2x2 matrix so we can save all the source p matrices. 
        ! real, allocatable :: vortex_p_matrices(?) !! consider making a vector where each element is a 2x2 matrix so we can save all the vortex p matrices. 
        real, allocatable :: AIC_source_x(:,:)  
        real, allocatable :: AIC_source_y(:,:)  
        real, allocatable :: AIC_vortex_x(:,:)  
        real, allocatable :: AIC_vortex_y(:,:)  
        real, allocatable :: AIC_vort_panel(:,:)        
        contains 
            procedure :: jouk_generate_thetas_in_chi => mesh_jouk_generate_thetas_in_chi
            procedure :: init => mesh_init
            procedure :: txt_csv_init => mesh_txt_csv_init
            procedure :: joukowski_init => mesh_joukowski_init
            procedure :: init_inner_points => mesh_init_inner_points
            procedure :: allocate_arrays => mesh_allocate_arrays
            procedure :: read_txt_csv_file => mesh_read_txt_csv_file
            procedure :: calc_cp_dxdy_tang_norm => mesh_calc_cp_dxdy_tang_norm
            procedure :: populate_AIC_matrices => mesh_populate_AIC_matrices
            procedure :: populate_VP_AIC => mesh_populate_VP_AIC
            procedure :: calculate_txt_chord_length => mesh_calculate_txt_chord_length
            procedure :: generate_chi_mesh => jouk_generate_chi_mesh
            procedure :: generate_zeta_mesh => jouk_generate_zeta_mesh
            procedure :: generate_z_mesh => jouk_generate_z_mesh
            procedure :: zeta_to_z => jouk_zeta_to_z
            procedure :: z_to_zeta => jouk_z_to_zeta 
            procedure :: zeta_to_chi => jouk_zeta_to_chi
            procedure :: chi_to_zeta => jouk_chi_to_zeta 
            procedure :: get_unit_tangents_and_norms => jouk_get_unit_tangents_and_norms

    end type mesh_t 


contains

    subroutine mesh_init(this, j_mesh_input, verbose)
        implicit none 
        class(mesh_t) :: this 
        type(json_value), pointer, intent(in) :: j_mesh_input
        logical, intent(in) :: verbose
        real :: start_time, end_time
        start_time = get_time()
        mesh_verbose = verbose
        write(*,*) "Initializing Mesh..."
        call jsonx_get(j_mesh_input, 'type', mesh_file_type, ".txt")
        if (mesh_file_type == ".txt" .or. mesh_file_type == ".csv") then  
            call this%txt_csv_init(j_mesh_input)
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
        call this%calculate_txt_chord_length()
        call this%populate_AIC_matrices()
        ! call this%populate_VP_AIC()
        end_time = get_time()
        write(*,*) "Mesh Initialization Time: ", end_time-start_time, " seconds"
    end subroutine mesh_init


    subroutine mesh_txt_csv_init(this, j_mesh_input) 
        implicit none 
        class(mesh_t) :: this 
        type(json_value), pointer, intent(in) :: j_mesh_input
        type(json_value), pointer :: j_txt_input
        call jsonx_get(j_mesh_input, 'type_txt', j_txt_input)
        call jsonx_get(j_txt_input, 'folder', mesh_file_folder, "../meshes")
        call jsonx_get(j_txt_input, 'name', mesh_file_name)
        call jsonx_get(j_txt_input, 'delimeter', mesh_file_delimeter, "comma")
        call this%read_txt_csv_file()
        ! call this%calculate_txt_chord_length()
    end subroutine mesh_txt_csv_init


    subroutine mesh_joukowski_init(this, j_mesh_input)
        implicit none 
        class(mesh_t), intent(inout) :: this 
        type(json_value), pointer :: j_mesh_input, j_joukowski_input
        call jsonx_get(j_mesh_input, 'type_joukowski', j_joukowski_input)
        call jsonx_get(j_joukowski_input, 'cylinder_radius', this%jouk%cylinder_radius)
        call jsonx_get(j_joukowski_input, 'N_nodes', this%N_nodes)
        this%N_panels = this%N_nodes-1
        call jsonx_get(j_joukowski_input, 'shape_param_D', this%jouk%shape_param_D)
        call jsonx_get(j_joukowski_input, "zeta0", this%jouk%zeta0_vec, 0.0, 2) ! gets correct size (default of zero in each entry)
        this%jouk%zeta0 = cmplx(this%jouk%zeta0_vec(1), this%jouk%zeta0_vec(2))
        this%jouk%sharp_epsilon = this%jouk%cylinder_radius - &
        sqrt(this%jouk%cylinder_radius**2 - aimag(this%jouk%zeta0)**2) - real(this%jouk%zeta0)
        this%jouk%epsilon = this%jouk%shape_param_D*(this%jouk%cylinder_radius - this%jouk%sharp_epsilon) + this%jouk%sharp_epsilon
        call this%jouk_generate_thetas_in_chi()
        call this%generate_chi_mesh() ! includes 
        call this%generate_zeta_mesh() 
        call this%generate_z_mesh()
        call this%allocate_arrays()
        this%nodes(:,:) = this%jouk%z_nodes(:,:)
        if (mesh_verbose) then
            write(*,*) "cylinder radius", this%jouk%cylinder_radius
            write(*,*) "N nodes", this%N_nodes
            write(*,*) "Shape Parameter D", this%jouk%shape_param_D
            write(*,*) "zeta0 vec", this%jouk%zeta0_vec
            write(*,*) "zeta0", this%jouk%zeta0
            write(*,*) "sharp epsilon", this%jouk%sharp_epsilon
            write(*,*) "epsilon", this%jouk%epsilon
        end if 
    end subroutine mesh_joukowski_init


    subroutine mesh_jouk_generate_thetas_in_chi(this)
        implicit none 
        class(mesh_t), intent(inout) :: this 
        real :: R, theta_te, eta0, two_pi 
        integer :: i 
        allocate(this%jouk%thetas_chi(this%N_nodes))
        R = this%jouk%cylinder_radius 
        eta0 = aimag(this%jouk%zeta0)
        two_pi = 2.0*PI 
        if (abs(eta0) .gt. R) then 
            write(*,*) "eta0 CANNOT be larger than R. Program will not run correctly."
            stop 
        end if 
        theta_te = atan2(-eta0, sqrt(R**2 - eta0**2)) + two_pi !!! problem if eta0 is greater than R 
        do i = 1, this%N_nodes 
            this%jouk%thetas_chi(i) = theta_te - two_pi*(i - 1)/(this%N_nodes - 1)
        end do 
    end subroutine mesh_jouk_generate_thetas_in_chi


    subroutine jouk_generate_chi_mesh(this) ! contains complex values
        implicit none 
        class(mesh_t) :: this
        integer :: i, N
        real :: R
        R = this%jouk%cylinder_radius
        N = size(this%jouk%thetas_chi)
        allocate(this%jouk%chi_mesh(N))
        allocate(this%jouk%chi_nodes(N,2))
        ! write(*,*) "Chi nodes"
        do i = 1, N
            this%jouk%chi_mesh(i) = R * exp(cmplx(0,1) * this%jouk%thetas_chi(i))
            ! write(*,*) this%chi_mesh(i)
            this%jouk%chi_nodes(i,:) = [real(this%jouk%chi_mesh(i)), aimag(this%jouk%chi_mesh(i))]
            ! write(*,*) this%chi_nodes(i,:)
        end do 
        call this%get_unit_tangents_and_norms(this%jouk%chi_nodes,this%jouk%chi_control_points, & 
                                        this%jouk%chi_unit_tangents, this%jouk%chi_unit_normals)
    end subroutine jouk_generate_chi_mesh


    subroutine jouk_generate_zeta_mesh(this) ! contains complex values
        implicit none 
        class(mesh_t) :: this
        integer :: i, N
        N = size(this%jouk%thetas_chi)
        allocate(this%jouk%zeta_mesh(N))
        allocate(this%jouk%zeta_nodes(N,2))
        ! write(*,*) "Zeta nodes"
        do i = 1, N 
            call this%chi_to_zeta(this%jouk%chi_mesh(i), this%jouk%zeta_mesh(i))
            ! write(*,*) this%zeta_mesh(i)
            this%jouk%zeta_nodes(i,:) = [real(this%jouk%zeta_mesh(i)), aimag(this%jouk%zeta_mesh(i))]
            ! write(*,*) this%zeta_nodes(i,:)
        end do 
        call this%get_unit_tangents_and_norms(this%jouk%zeta_nodes,this%jouk%zeta_control_points, & 
                                                this%jouk%zeta_unit_tangents, this%jouk%zeta_unit_normals)
    end subroutine jouk_generate_zeta_mesh


    subroutine jouk_generate_z_mesh(this) ! contains complex values
        implicit none 
        class(mesh_t) :: this
        integer :: i, N
        N = size(this%jouk%thetas_chi)
        allocate(this%jouk%z_mesh(N))
        allocate(this%jouk%z_nodes(N,2))
        ! write(*,*) "Z nodes"
        do i = 1, N
            call this%zeta_to_z(this%jouk%zeta_mesh(i), this%jouk%z_mesh(i))
            ! write(*,*) this%z_mesh(i)
            this%jouk%z_nodes(i,:) = [real(this%jouk%z_mesh(i)), aimag(this%jouk%z_mesh(i))]
            ! write(*,*) this%z_nodes(i,:)
        end do 
        call this%get_unit_tangents_and_norms(this%jouk%z_nodes,this%jouk%z_control_points, & 
                                        this%jouk%z_unit_tangents, this%jouk%z_unit_normals)
    end subroutine jouk_generate_z_mesh


    subroutine jouk_get_unit_tangents_and_norms(this, nodes, control_points, unit_tangents, unit_normals)
        implicit none 
        class(mesh_t) :: this
        real, allocatable, intent(in) :: nodes(:,:)
        real, allocatable, intent(inout) :: control_points(:,:), unit_tangents(:,:), unit_normals(:,:)
        real :: point1(2), point2(2), panel_vec(2) 
        integer :: i, M
        M = size(this%jouk%thetas_chi) - 1 
        allocate(control_points(M,2))
        allocate(unit_tangents(M,2))
        allocate(unit_normals(M,2))
        do i = 1, M
            point1 = [nodes(i,1), nodes(i,2)]
            point2 = [nodes(i+1,1), nodes(i+1,2)]
            control_points(i,:) = [&
                    0.5*(nodes(i,1) + nodes(i+1,1)),&
                    0.5*(nodes(i,2) + nodes(i+1,2))]
            panel_vec = point2-point1
            unit_tangents(i,:) = calc_unit_vector(point1, point2)
            unit_normals(i,:) = calc_unit_normal(unit_tangents(i,:))
        end do 
    end subroutine jouk_get_unit_tangents_and_norms


    subroutine jouk_zeta_to_z(this, zeta, z) 
        implicit none 
        class(mesh_t), intent(inout) :: this
        complex, intent(in) :: zeta
        complex, intent(inout) :: z
        z = zeta + (this%jouk%cylinder_radius - this%jouk%epsilon)**2/(zeta) ! consider adding protection for when zeta = 0 + 0i
    end subroutine jouk_zeta_to_z


    subroutine jouk_z_to_zeta(this, z, zeta) ! Eq. 104 in phillips complex variables doc. 
        implicit none 
        class(mesh_t), intent(inout) :: this 
        complex, intent(in) :: z 
        complex, intent(inout) :: zeta 
        complex :: z1, zeta2
        z1 = z**2 - 4*(this%jouk%cylinder_radius - this%jouk%epsilon)**2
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
        if (abs(zeta2 - this%jouk%zeta0) > abs(zeta - this%jouk%zeta0)) then 
            zeta = zeta2
        end if 
    end subroutine jouk_z_to_zeta


    subroutine jouk_zeta_to_chi(this, zeta, chi) ! used to translate coordinate frame from centered on circular cylinder to actual zeta plane
        implicit none 
        class(mesh_t), intent(inout) :: this 
        complex, intent(in) :: zeta 
        complex, intent(inout) :: chi
        chi = zeta - this%jouk%zeta0
    end subroutine jouk_zeta_to_chi

    
    subroutine jouk_chi_to_zeta(this, chi, zeta) ! used to translate coordinate frame from centered on circular cylinder to actual zeta plane
        implicit none 
        class(mesh_t), intent(inout) :: this 
        complex, intent(in) :: chi 
        complex, intent(inout) :: zeta
        zeta = Chi + this%jouk%zeta0
    end subroutine jouk_chi_to_zeta


    subroutine mesh_calculate_txt_chord_length(this) 
        implicit none 
        class(mesh_t), intent(inout) :: this
        real :: max_x, min_x, min_y
        integer :: i, save_min_i, save_max_i
        min_x = 100
        min_y = 100
        max_x = 0.0

        do i = 1, this%N_nodes
            if (abs(this%nodes(i,2))<min_y) then 
                min_y = abs(this%nodes(i,2))  
                ! write(*,*) "min_y:", min_y            
            end if 
            if (this%nodes(i,1)<min_x) then
                min_x = this%nodes(i,1)
                save_min_i = i
                ! write(*,*) "min x:", min_x
            else if  (this%nodes(i,1)>max_x) then
                max_x = this%nodes(i,1)
                save_max_i = i
                ! write(*,*) "max x:", max_x
            end if   
            ! write(*,*) this%nodes(i,:) 
        end do 
        this%chord_length = max_x - min_x
    end subroutine mesh_calculate_txt_chord_length


    subroutine mesh_init_inner_points(this)
        implicit none 
        class(mesh_t), intent(inout) :: this
        integer :: i 
        this%panel_inner_nodes = this%control_points
        do i = 1, this%N_panels
            this%panel_inner_nodes(i,:) = this%panel_inner_nodes(i,:) - 0.0001*this%unit_normals(i,:) ! shift points interior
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
            this%nodes(i,1) = x
            this%nodes(i,2) = y
        end do
        close(unit)
        if (mesh_verbose) then
            write(*,'(A,I6)') "    Number of nodes  : ", this%N_nodes
            write(*,'(A,I6)') "    Number of panels : ", this%N_panels
            write(*,*) "Here are the mesh nodes:"
            do i = 1,this%N_nodes 
                write(*,*) this%nodes(i,:)
            end do 
        end if
    end subroutine mesh_read_txt_csv_file


    subroutine mesh_allocate_arrays(this)
        implicit none 
        class(mesh_t), intent(inout) :: this
        allocate(this%nodes(this%N_nodes,2))
        allocate(this%panel_inner_nodes(this%N_panels,2)) ! initialize at zero. 
        allocate(this%control_points(this%N_panels,2))
        allocate(this%unit_normals(this%N_panels,2))
        allocate(this%unit_tangents(this%N_panels,2))
        allocate(this%panel_lengths(this%N_panels))
        allocate(this%AIC_source_x(this%N_panels,this%N_nodes)) !! Not a square system (N-1,N) (no Kutta row)
        allocate(this%AIC_source_y(this%N_panels,this%N_nodes)) !! Not a square system (N-1,N) (no Kutta row)
        allocate(this%AIC_vortex_x(this%N_panels,this%N_nodes)) !! Not a square system (N-1,N) (no Kutta row)
        allocate(this%AIC_vortex_y(this%N_panels,this%N_nodes)) !! Not a square system (N-1,N) (no Kutta row)
        ! allocate(this%AIC_vort_panel(this%N_nodes,this%N_nodes)) ! Square system. 
    end subroutine mesh_allocate_arrays


    subroutine mesh_calc_cp_dxdy_tang_norm(this) ! cp meaning control point in this context
        implicit none
        class(mesh_t), intent(inout) :: this
        integer :: i 
        real:: panel_vec(2) = (/0.0,0.0/)
        real :: point1(2), point2(2)
        !! This is shared because each thread updates different rows of the mesh arrays. panel_vec, point1, and point2 are private so each thread has its own scratch variables.
        ! write(*,*) "Unit Normals"
        !!$OMP parallel do default(none) shared(this) private(i, panel_vec, point1, point2) 
        do i = 1, this%N_panels
            point1 = this%nodes(i,:)
            point2 = this%nodes(i+1,:)
            this%control_points(i,:) = 0.5*(point1(:)+point2(:))
            panel_vec = point2-point1
            this%panel_lengths(i) = calc_vec_magnitude(panel_vec)
            ! write(*,*) this%panel_lengths(i)
            this%unit_tangents(i,:) = calc_unit_vector(point1,point2) 
            ! write(*,*) this%unit_tangents(i,:)
            this%unit_normals(i,:) = calc_unit_normal(this%unit_tangents(i,:))
            ! write(*,*) this%unit_normals(i,:)
        end do 
        if (mesh_verbose) then 
            write(*,*) "Control Points: "
            do i = 1, this%N_panels
                write(*,*) this%control_points(i,:)
            end do 
            write(*,*) "Panel Lengths: "
            do i = 1, this%N_panels
                write(*,*) this%panel_lengths(i)
            end do 
            write(*,*) "Unit Tangents: "
            do i = 1, this%N_panels
                write(*,*) this%unit_tangents(i,:)
            end do 
            write(*,*) "Unit Normals: "
            do i = 1, this%N_panels
                write(*,*) this%unit_normals(i,:)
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
                length_j = this%panel_lengths(j)
                point1 = this%nodes(j,:)
                point2 = this%nodes(j+1,:)
                control_point = this%control_points(i,:)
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
            length_i = this%panel_lengths(i)
            do j = 1, this%N_panels
                length_j = this%panel_lengths(j)
                point1 = this%nodes(j,:)
                point2 = this%nodes(j+1,:)
                control_point = this%control_points(i,:)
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