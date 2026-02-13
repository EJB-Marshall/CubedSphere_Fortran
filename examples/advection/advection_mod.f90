module advection_mod
    use real_type_mod, only: dp
    use pde_system_mod
    use diff_op_mod
    use streamfunc_mod
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp)


    type, extends(pde_system) :: advection 
    real(dp), allocatable, dimension(:,:,:,:) :: stream_func


    contains 

    procedure :: system_init => advection_init
    procedure :: compute_rhs => advection_compute_rhs    
    procedure :: initialise_streamfunc  

    end type advection


    contains

    subroutine initialise_streamfunc(this,Nx,Ny,Ngz)
        implicit none
        class(advection), intent(inout) :: this
        integer, intent(in) :: Nx, Ny, Ngz
        integer :: i, j, p_num
        real(dp) :: xc, yc, dx, dy 

        ! allocate(this%stream_func(6,1-Ngz:Nx+1+Ngz,1-Ngz:Ny+1+Ngz,1))
        allocate(this%stream_func(6,0:Nx,0:Ny,1))
        this%stream_func = 0.0_dp


        dx = (2.0_dp*pi/4.0_dp)/(real(Nx,dp))
        dy = (2.0_dp*pi/4.0_dp)/(real(Ny,dp))

        ! Index i corresponds to interface i+1/2
        ! i.e. index 0 is the right boundary of cell centre 0

        ! do p_num = 1,6
        !     do i = 1-Ngz, Nx+1+Ngz
        !         do j = 1-Ngz, Ny+1+Ngz

        !             xc = -pi/4.0_dp + (real(i,dp) + 1.0_dp - 1.0_dp)*dx 
        !             yc = -pi/4.0_dp + (real(j,dp) + 1.0_dp - 1.0_dp)*dy
                    
        !             this%stream_func(p_num,i,j,1) = streamfunc(p_num,xc,yc)


        !         end do
        !     end do
        ! end do


         do p_num = 1,6
            do i = 0, Nx
                do j = 0, Ny

                    xc = -pi/4.0_dp + (real(i,dp) + 1.0_dp - 1.0_dp)*dx 
                    yc = -pi/4.0_dp + (real(j,dp) + 1.0_dp - 1.0_dp)*dy
                    
                    this%stream_func(p_num,i,j,1) = streamfunc(p_num,xc,yc)


                end do
            end do
        end do

    
    end subroutine initialise_streamfunc



    subroutine advection_init(this)
        implicit none
        class(advection), intent(inout) :: this

        this%Nvar = 1 ! Number of variables
        this%Nvec = 0 ! Number of vector variables
        this%CS_x = 1.0_dp
        this%CS_y = 1.0_dp
    
    end subroutine advection_init


    subroutine advection_compute_rhs(this,t,u,cgrid,p_num,dudt)
        implicit none
        class(advection), intent(inout) :: this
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


        ! det_g_interface_x = 1.0_dp*(1+tan(cgrid%coordinates_x +cgrid%dx)**(2.0_dp))**(2.0_dp)&
        !                     *(1+tan(cgrid%coordinates_y)**(2.0_dp))**(2.0_dp)/&
        !                     ((1+tan(cgrid%coordinates_x+cgrid%dx)**(2.0_dp)+tan(cgrid%coordinates_y)**(2.0_dp))**(3.0_dp))

        ! det_g_interface_y = 1.0_dp*(1+tan(cgrid%coordinates_x**(2.0_dp))**(2.0_dp)&
        !                     *(1+tan(cgrid%coordinates_y+cgrid%dy)**(2.0_dp))**(2.0_dp)/&
        !                     ((1+tan(cgrid%coordinates_x)**(2.0_dp)+tan(cgrid%coordinates_y  +cgrid%dy))**(2.0_dp))**(3.0_dp))


        !#---------------------------------------
        !# Reconstruct Primitives at Cell Edges
        !#---------------------------------------
        ! q(:,:,1) = u(:,:,1)/sqrt(det_g)

        ! call linear_reconstruct(Nvar,cgrid,u,u_plus_x,u_minus_x,u_plus_y,u_minus_y)

        call WENO5_reconstruct(Nvar,cgrid,u,u_plus_x,u_minus_x,u_plus_y,u_minus_y)
        


        !#---------------------------------------
        !# Construct Velocity Vector Field
        !#---------------------------------------
        ! Initialise local vector field components
        v1_loc(:,:,:) = 0.0_dp
        v2_loc(:,:,:) = 0.0_dp

        ! if (p_num == 2) then
        !     v2_loc = 1.0_dp 
        ! elseif (p_num == 5) then
        !     v2_loc = 0.0_dp
        !     v1_loc = -1.0_dp
        ! elseif (p_num == 4) then
        !     v2_loc = -1.0_dp
        !     v1_loc = 0.0_dp
        ! elseif (p_num == 6) then
        !     v2_loc = 0.0_dp
        !     v1_loc = 1.0_dp
        ! end if

        ! if (p_num == 1) then
        !     v2_loc = 2.0_dp 
        ! elseif (p_num == 5) then
        !     v2_loc = 2.0_dp
        !     v1_loc = 0.0_dp
        ! elseif (p_num == 3) then
        !     v2_loc = -2.0_dp
        !     v1_loc = 0.0_dp
        ! elseif (p_num == 6) then
        !     v2_loc = 2.0_dp
        !     v1_loc = 0.0_dp
        ! end if


        ! Use streamfunction to define velocity 
        ! following Rossmanith, "A wave propagation method for hyperbolic systems
        ! on the sphere", 2006.

        ! Compute v1 at x interfaces and y cell centres
        do i = 0, Nx
            do j = 0, Ny-1

                v1_loc(i,j+1,1) = (this%stream_func(p_num,i,j+1,1) - this%stream_func(p_num,i,j,1))/(dy)

            end do
        end do

        ! Compute v2 at y interfaces and x cell centres
        do i = 0, Nx-1
            do j = 0, Ny

                v2_loc(i+1,j,1) = -(this%stream_func(p_num,i+1,j,1) - this%stream_func(p_num,i,j,1))/(dx)

            end do
        end do


        ! Set characteristic speeds for flux/timestep calculations
        char_speed_x = 0.0_dp
        char_speed_y = 0.0_dp


        char_speed_x(0:Nx,1:Ny) = abs(v1_loc(0:Nx,1:Ny,1))
        char_speed_y(1:Nx,0:Ny) = abs(v2_loc(1:Nx,0:Ny,1))

        this%CS_x = maxval(char_speed_x(0:Nx,1:Ny))
        this%CS_y = maxval(char_speed_y(1:Nx,0:Ny))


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


    end subroutine advection_compute_rhs



end module advection_mod