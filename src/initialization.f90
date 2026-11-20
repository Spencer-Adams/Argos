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
        call jsonx_get(j_general, 'verbose', verbose)
        call mesh%init(j_mesh, verbose)  
        call flow%init(mesh, j_flow, verbose)  
    end subroutine init


    subroutine run()
        implicit none 
        call flow%run(mesh)
    end subroutine run


end module initialize_m