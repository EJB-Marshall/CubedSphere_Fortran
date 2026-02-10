module patch_mod
    use real_type_mod, only: dp
    use grid_mod
    use timelevel_mod
    use pde_system_mod
    implicit none

    !!################################ PATCH MOD ###############################################
    !!                       
    !! A patch links the grid, solution data, and PDE system together.
    !! It is essentially a grid with solution data. 
    !!
    !! cgrid - The computational grid \
    !! p_num - The patch number (w.r.t Ronchi et al. patch numbering) \
    !! tl_current - The current timelevel (i.e. solution data) \
    !! system - The PDE system which is being solved \
    !! interp_weights - The interpolation weights at each boundary for filling in ghost points \
    !! interp_indices - The indices of the left and right points for linear interpolation \
    !!#########################################################################################


    type :: patch

    type(grid) ::  cgrid
    integer :: p_num
    real(dp) :: t 
    type(timelevel), allocatable :: tl_current 
    class(pde_system), allocatable :: system
    real(dp), dimension(:,:,:) , allocatable :: interp_weights_N, interp_weights_E, &
                                              interp_weights_S, interp_weights_W

    integer, dimension(:,:,:), allocatable ::  interp_indices_N, interp_indices_E, &
                                            interp_indices_S, interp_indices_W


    real(dp), dimension(:,:,:,:) , allocatable :: Jacobian_N, Jacobian_E, &
                                              Jacobian_S, Jacobian_W

    contains

    end type patch

    contains 
    
    !#----------------------------------------------
    !# Initialise Patch Routine
    !#---------------------------------------------- 

    subroutine create_new_patch(new_grid,sys,t0,patch_num,new_patch)
        implicit none
        type(grid), intent(in) :: new_grid
        class(pde_system), intent(in) :: sys
        real(dp), intent(in) :: t0
        integer :: Nx, Ny, Ngz, Nvar, patch_num
        type(patch), intent(inout) :: new_patch

        ! Grid size and number of variables
        Nx = new_grid%Nx
        Ny = new_grid%Ny
        Ngz = new_grid%Ngz
        Nvar = sys%Nvar

        ! Set initial time
        new_patch%t = t0

        ! Set patch number
        new_patch%p_num = patch_num

        ! Set the grid
        new_patch%cgrid = new_grid
        
        ! Allocate the PDE system
        if (allocated(new_patch%system)) deallocate(new_patch%system)
        allocate(new_patch%system, source=sys)
        
        
        ! Allocate time level objects
        allocate(new_patch%tl_current)
        
        ! Allocate solution arrays with ghost zones
        allocate(new_patch%tl_current%soln(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz, Nvar))

        ! Allocate arrays with interpolation information
        allocate(new_patch%interp_weights_N(1:Nx,Ngz,2))
        allocate(new_patch%interp_indices_N(Nx,Ngz,2))

        allocate(new_patch%interp_weights_E(Ngz,1:Ny,2))
        allocate(new_patch%interp_indices_E(Ngz,Ny,2))

        allocate(new_patch%interp_weights_S(1:Nx,Ngz,2))
        allocate(new_patch%interp_indices_S(Nx,Ngz,2))

        allocate(new_patch%interp_weights_W(Ngz,1:Ny,2))
        allocate(new_patch%interp_indices_W(Ngz,Ny,2))



        allocate(new_patch%Jacobian_N(1:Nx,Ngz,2,2))

        allocate(new_patch%Jacobian_E(Ngz,1:Ny,2,2))

        allocate(new_patch%Jacobian_S(1:Nx,Ngz,2,2))

        allocate(new_patch%Jacobian_W(Ngz,1:Ny,2,2))



        
        ! Initialize arrays
        new_patch%tl_current%soln = 0.0_dp
        new_patch%tl_current%t = t0


    end subroutine create_new_patch

end module patch_mod
