module euler_mod
    use real_type_mod, only: dp
    use pde_system_mod
    use diff_op_mod
    use read_parameters_mod, only: Nx, Ny, Ngz
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp)


    type, extends(pde_system) :: euler
    real(dp), allocatable, dimension(:,:,:,:) :: stream_func


    contains 

    procedure :: system_init => euler_init
    procedure :: compute_rhs => euler_compute_rhs    
    procedure :: conserved_to_primitive
    procedure :: primitive_to_conserved
    procedure :: compute_characteristic_speeds_xi
    procedure :: compute_characteristic_speeds_eta
    procedure :: compute_flux_F1
    procedure :: compute_flux_F2


    end type euler


    contains

    !########################################################
    !# Initialise System
    !########################################################

    subroutine euler_init(this)
        implicit none
        class(euler), intent(inout) :: this

        this%Nvar = 3 ! Number of variables
        this%Nvec = 1 ! Number of vectors
        allocate(this%Nvec_start(1)) ! Starting index of vector variables
        this%Nvec_start(1) = 2
        this%CS_x = 1.0_dp
        this%CS_y = 1.0_dp
    
    end subroutine euler_init


    !########################################################
    !# Convert Between Primitive and Conserved Variables
    !########################################################

    subroutine conserved_to_primitive(this,cons,prims)
        implicit none
        class(euler), intent(inout) :: this
        real(dp), intent(in) :: cons(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz,this%Nvar)
        real(dp), intent(out) :: prims(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz,this%Nvar)
    
    end subroutine conserved_to_primitive



    subroutine primitive_to_conserved(this,prims,cons)
        implicit none
        class(euler), intent(inout) :: this
        real(dp), intent(in) :: prims(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz,this%Nvar)
        real(dp), intent(out) :: cons(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz,this%Nvar)
        
    
    end subroutine primitive_to_conserved



    !########################################################
    !# Compute Characteristic Speeds
    !########################################################

    ! Characteristic speeds along xi coordinate direction
    subroutine compute_characteristic_speeds_xi(this,prims_plus_x, prims_minus_x, char_speed_x)
        implicit none
        class(euler), intent(inout) :: this
        real(dp), intent(in) :: prims_plus_x(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz,this%Nvar), prims_minus_x(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz,this%Nvar)
        real(dp), intent(out) :: char_speed_x(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz)
        real(dp) :: u2_plus(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz), u3_plus(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz)
        real(dp) :: u2_minus(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz), u3_minus(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz)
        real(dp) :: lam1_plus(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz), lam1_minus(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz), lam2_plus(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz), lam2_minus(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz)
        real(dp) :: lam3_plus(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz), lam3_minus(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz)

        u2_plus(:,:) = prims_plus_x(:,:,2)
        u3_plus(:,:) = prims_plus_x(:,:,3)

        u2_minus(:,:) = prims_minus_x(:,:,2)
        u3_minus(:,:) = prims_minus_x(:,:,3)


        lam1_plus = 0.0_dp !# \lambda_{1} has multiplicity 2
        lam1_minus = 0.0_dp
        
        lam2_plus = 0.0_dp

        lam2_minus = 0.0_dp

        lam3_plus = 0.0_dp

        lam3_minus = 0.0_dp
        

        ! Compute the largest value of the characteristic speeds at each cell
        char_speed_x = max(abs(lam1_plus), abs(lam1_minus), &
                        abs(lam2_plus), abs(lam2_minus), & 
                        abs(lam3_plus), abs(lam3_minus))
        
        ! Compute the largest value of the characteristic speeds over the *entire* domain
        this%CS_x = maxval(char_speed_x)
        this%CS_x = max(this%CS_x, 1.0e-12_dp) ! Make sure CS_x doesn't return zero


    end subroutine compute_characteristic_speeds_xi


    subroutine compute_characteristic_speeds_eta(this,prims_plus_y, prims_minus_y, char_speed_y)
        implicit none
        class(euler), intent(inout) :: this
        real(dp), intent(in) :: prims_plus_y(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz,this%Nvar), prims_minus_y(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz,this%Nvar)
        real(dp), intent(out) :: char_speed_y(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz)
        real(dp) :: u2_plus(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz), u3_plus(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz)
        real(dp) :: u2_minus(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz), u3_minus(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz)
        real(dp) :: lam1_plus(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz), lam1_minus(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz), lam2_plus(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz), lam2_minus(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz)
        real(dp) :: lam3_plus(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz), lam3_minus(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz)

        u2_plus(:,:) = prims_plus_y(:,:,2)
        u3_plus(:,:) = prims_plus_y(:,:,3)

        u2_minus(:,:) = prims_minus_y(:,:,2)
        u3_minus(:,:) = prims_minus_y(:,:,3)


        lam1_plus = 0.0_dp !# \lambda_{1} has multiplicity 2
        lam1_minus = 0.0_dp
        
        lam2_plus = 0.0_dp

        lam2_minus = 0.0_dp

        lam3_plus = 0.0_dp

        lam3_minus = 0.0_dp
        

        ! Compute the largest value of the characteristic speeds at each cell
        char_speed_y = max(abs(lam1_plus), abs(lam1_minus), &
                        abs(lam2_plus), abs(lam2_minus), & 
                        abs(lam3_plus), abs(lam3_minus))
        
        ! Compute the largest value of the characteristic speeds over the *entire* domain
        this%CS_y = maxval(char_speed_y)
        this%CS_y = max(this%CS_y, 1.0e-12_dp) ! Make sure CS_x doesn't return zero


    end subroutine compute_characteristic_speeds_eta



    !########################################################
    !# Compute Fluxes
    !########################################################

    subroutine compute_flux_F1(this,prims_plus_x,prims_minus_x,flux_F1_plus, flux_F1_minus)
        implicit none
        class(euler), intent(inout) :: this
        real(dp), intent(in) :: prims_plus_x(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz,this%Nvar), prims_minus_x(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz,this%Nvar)
        real(dp), intent(out) :: flux_F1_plus(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz,this%Nvar), flux_F1_minus(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz,this%Nvar)

        
    end subroutine compute_flux_F1


    subroutine compute_flux_F2(this,prims_plus_y,prims_minus_y,flux_F2_plus, flux_F2_minus)
        implicit none
        class(euler), intent(inout) :: this
        real(dp), intent(in) :: prims_plus_y(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz,this%Nvar), prims_minus_y(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz,this%Nvar)
        real(dp), intent(out) :: flux_F2_plus(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz,this%Nvar), flux_F2_minus(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz,this%Nvar)

        
    end subroutine compute_flux_F2


    !########################################################
    !# Compute RHS of PDE
    !########################################################


    subroutine euler_compute_rhs(this,t,u,cgrid,p_num,dudt)
        implicit none
        class(euler), intent(inout) :: this
        type(grid), intent(in) :: cgrid
        real(dp), intent(in) :: u(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,this%Nvar)
        real(dp), intent(in) :: t
        integer, intent(in) :: p_num
        real(dp), intent(out) :: dudt(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,this%Nvar)

        ! Auxiliary Variables
        ! real(dp) :: q(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,this%Nvar)
        integer :: Nvar, Nx, Ny, Ngz, i, j
        real(dp) :: dx, dy
        real(dp) :: det_g(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz)
        ! real(dp) :: det_g_interface_x(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz)
        ! real(dp) :: det_g_interface_y(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz)
        real(dp) :: char_speed_x(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz)
        real(dp) :: char_speed_y(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz)

        ! Components of the velocity field
        real(dp) :: v1_loc(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,this%Nvar)
        real(dp) :: v2_loc(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,this%Nvar)

        ! Linear Reconstructions
        real(dp) :: u_minus_x(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,this%Nvar)
        real(dp) :: u_plus_x(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,this%Nvar)
        real(dp) :: u_minus_y(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,this%Nvar)
        real(dp) :: u_plus_y(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,this%Nvar)


        ! Fluxes (F1 =  x-direction, F2 = y-direction)
        real(dp) :: flux_F1(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,this%Nvar), &
                    flux_F2(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,this%Nvar)
        real(dp) :: flux_F1_plus(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,this%Nvar), &
                    flux_F1_minus(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,this%Nvar)
        real(dp) :: flux_F2_plus(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,this%Nvar), &
                    flux_F2_minus(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,this%Nvar)



        Ngz = cgrid%Ngz
        Nx = cgrid%Nx
        dx = cgrid%dx
        Ny = cgrid%Ny
        dy = cgrid%dy
        Nvar = this%Nvar
        
        ! Initialise time derivative
        ! dudt(1:Nx,1:Ny,:) = 0.0_dp

        dudt(:,:,:) = 0.0_dp

        !#---------------------------------------
        !# Compute the determinant
        !#---------------------------------------
        det_g = 1.0_dp*(1.0_dp+tan(cgrid%coordinates_x)**(2.0_dp))**(2.0_dp)&
                                *(1+tan(cgrid%coordinates_y)**(2.0_dp))**(2.0_dp)/&
                                ((1+tan(cgrid%coordinates_x)**(2.0_dp)+tan(cgrid%coordinates_y)**(2.0_dp))**(3.0_dp))


        !#---------------------------------------
        !# Reconstruct Primitives at Cell Edges
        !#---------------------------------------

        call linear_reconstruct(Nvar,cgrid,u,u_plus_x,u_minus_x,u_plus_y,u_minus_y)

        


        !#---------------------------------------
        !# Construct Fluxes
        !#---------------------------------------
        
        

        !#---------------------------------------
        !# Construct the Fluxes
        !#---------------------------------------


        ! flux_F1_plus(:,:,1) = u_plus_x(:,:,1)
        ! flux_F1_minus(:,:,1) = u_minus_x(:,:,1)

        ! flux_F2_plus(:,:,1) = u_plus_y(:,:,1)
        ! flux_F2_minus(:,:,1) = u_minus_y(:,:,1)

        flux_F1_plus(:,:,1) = v1_loc(:,:,1)*u_plus_x(:,:,1)
        flux_F1_minus(:,:,1) =  v1_loc(:,:,1)*u_minus_x(:,:,1)

        flux_F2_plus(:,:,1) =  v2_loc(:,:,1)*u_plus_y(:,:,1)
        flux_F2_minus(:,:,1) =  v2_loc(:,:,1)*u_minus_y(:,:,1)

        ! print *, flux_F1_minus(Nx+1,25,1)
        ! stop

        call local_lax_friedrichs(cgrid,1,flux_F1_plus,flux_F1_minus,u_plus_x,u_minus_x,char_speed_x,flux_F1)
        call local_lax_friedrichs(cgrid,1,flux_F2_plus,flux_F2_minus,u_plus_y,u_minus_y,char_speed_y,flux_F2)


        ! dudt(1:Nx,1:Ny,1) = -1.0_dp/(dx)*(flux_F1(1:Nx,1:Ny,1) - flux_F1(0:Nx-1,1:Ny,1)) - 1.0_dp/(dy)*(flux_F2(1:Nx,1:Ny,1)-flux_F2(1:Nx,0:Ny-1,1))

        dudt(1:Nx,1:Ny,1) = -1.0_dp/(dx*sqrt(det_g(1:Nx,1:Ny)))*(flux_F1(1:Nx,1:Ny,1) - flux_F1(0:Nx-1,1:Ny,1)) - 1.0_dp/(dy*sqrt(det_g(1:Nx,1:Ny)))*(flux_F2(1:Nx,1:Ny,1)-flux_F2(1:Nx,0:Ny-1,1))


    end subroutine euler_compute_rhs



end module euler_mod