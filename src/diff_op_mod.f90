module diff_op_mod
    use real_type_mod, only: dp
    use grid_mod
    implicit none

    contains

    !############################################
    !# Finite Difference Stencils
    !############################################

    subroutine FD_C4(dx,Nx,Ngz,u,du)
        ! Inputs:            
        ! dx - The spatial step size, real(dp)
        ! Nx - The number of grid points, integer
        ! Ngz - The number of ghost points, integer
        ! u - The function to be differentiated, real(dp) dimension(1,1-Ngz:Nx+Ngz)
        ! Output:
        ! du - The derivative, real(dp) dimension(1,1-Ngz:Nx+Ngz)
        implicit none
        real(dp), intent(in) :: dx 
        integer, intent(in) :: Nx, Ngz 
        real(dp), intent(in) :: u(1-Ngz:Nx+Ngz,1)
        real(dp), intent(out) :: du(1-Ngz:Nx+Ngz,1)
        ! integer :: i

        ! do i = 1, Nx
        !     du(1,i) = (u(1,i-2) - 8.0_dp*u(1,i-1) + 8.0_dp*u(1,i+1) - u(1, i+2))/(12.0_dp*dx)
        ! end do

        ! du(:,:) = 0.0_dp

        du(1:Nx,:) = (u(-1:Nx-2,:) - 8.0_dp*u(0:Nx-1,:) + 8.0_dp*u(2:Nx+1,:) - u(3:Nx+2,:))/(12.0_dp*dx)

    
    end subroutine FD_C4


    !############################################
    !# Polynomial Reconstruction Operators
    !############################################

    !------------------------------------------------
    ! Piecewise Linear Reconstruction (2nd Order)
    !------------------------------------------------

    subroutine linear_reconstruct(Nvar,cgrid,u,u_plus_x,u_minus_x,u_plus_y,u_minus_y)
        implicit none
        type(grid), intent(in) :: cgrid
        integer, intent(in) :: Nvar
        real(dp), intent(in) :: u(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,Nvar)
        real(dp), intent(out) :: u_plus_x(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,Nvar), &
                                u_minus_x(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,Nvar), &
                                u_plus_y(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,Nvar), &
                                u_minus_y(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,Nvar)
        real(dp) :: ratio_x(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,Nvar), &
                    ratio_y(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,Nvar), &
                     phi(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,Nvar)
        integer :: Nx, Ny, Ngz 


        ! Initialise arrays to zero
        ratio_x = 0.0_dp
        ratio_y = 0.0_dp
        phi = 0.0_dp
        u_plus_x = 0.0_dp
        u_minus_x = 0.0_dp
        u_plus_y = 0.0_dp
        u_minus_y = 0.0_dp

        Nx = cgrid%Nx
        Ny = cgrid%Ny
        Ngz = cgrid%Ngz

        ! Compute ratio of slopes for limiter along x-direction
        ! NB: We add small number to the denominator to 
        ! stop NaN issues when neighbouring points are close to equal
        ratio_x(0:Nx+1,:,:) = (u(0:Nx+1,:,:) - u(-1:Nx,:,:))/(u(1:Nx+2,:,:) - u(0:Nx+1,:,:) + 1e-16_dp) 

        ! Minmod limiter
        ! phi = max(0.0_dp,min(1.0_dp,ratio_x))

        ! Superbee limiter
        ! phi = max(0.0_dp,min(2*ratio_x,1.0_dp),min(ratio_x,2.0_dp))

        ! van Leer limiter
        phi = (ratio_x + abs(ratio_x))/(1+abs(ratio_x))

        ! Compute the slope-limited reconstruction
        u_minus_x(-1:Nx+1,:,:) = u(-1:Nx+1,:,:) + 0.5_dp*phi(-1:Nx+1,:,:)*(u(0:Nx+2,:,:) - u(-1:Nx+1,:,:))

        u_plus_x(-1:Nx,:,:) = u(0:Nx+1,:,:) - 0.5_dp*phi(0:Nx+1,:,:)*(u(1:Nx+2,:,:) - u(0:Nx+1,:,:))

        ! u_minus_x(1-Ngz:Nx+Ngz,:,:) = u(1-Ngz:Nx+Ngz,:,:)

        ! u_plus_x(1-Ngz:Nx+Ngz-1,:,:) = u(1-Ngz+1:Nx+Ngz,:,:)


        ! Repeat for y-direction
        ratio_y(:,0:Ny+1,:) = (u(:,0:Ny+1,:) - u(:,-1:Ny,:))/(u(:,1:Ny+2,:) - u(:,0:Ny+1,:) + 1e-16_dp) 

        ! Minmod limiter
        ! phi = max(0.0_dp,min(1.0_dp,ratio_y))

        ! Superbee limiter
        ! phi = max(0.0_dp,min(2*ratio_y,1.0_dp),min(ratio_y,2.0_dp))

        ! van Leer limiter
        phi = (ratio_y + abs(ratio_y))/(1+abs(ratio_y))

        ! Compute the slope-limited reconstruction
        u_minus_y(:,-1:Ny+1,:) = u(:,-1:Ny+1,:) + 0.5_dp*phi(:,-1:Ny+1,:)*(u(:,0:Ny+2,:) - u(:,-1:Ny+1,:))

        u_plus_y(:,-1:Ny,:) = u(:,0:Ny+1,:) - 0.5_dp*phi(:,0:Ny+1,:)*(u(:,1:Ny+2,:) - u(:,0:Ny+1,:))

        ! u_minus_y(:,1-Ngz:Ny+Ngz,:) = u(:,1-Ngz:Ny+Ngz,:)

        ! u_plus_y(:,1-Ngz:Ny+Ngz-1,:) = u(:,1-Ngz+1:Ny+Ngz,:)

    end subroutine linear_reconstruct


    !---------------------------------------------
    ! WENO5 Reconstruction (5th Order) 
    !---------------------------------------------
    
    ! Note that fifth-order reconstruction 
    ! requires 3 ghost points on each side!

    ! See Alex Pandya PhD thesis Page 67/68 for reconstruction/weight formulas

    subroutine WENO5_reconstruct(Nvar,cgrid,u,u_plus_x,u_minus_x,u_plus_y,u_minus_y)
        implicit none
        type(grid), intent(in) :: cgrid
        integer, intent(in) :: Nvar
        real(dp), intent(in) :: u(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,Nvar)
        real(dp), intent(out) :: u_plus_x(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,Nvar), &
                                u_minus_x(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,Nvar), &
                                u_plus_y(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,Nvar), &
                                u_minus_y(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,Nvar)

        ! Check number of ghost points
        if (cgrid%Ngz < 3) then
            print *, "ERROR: Three or more ghost points required for fifth-order reconstruction!"
            print *, "Terminating program..."
            stop
        end if

        call WENO5_left(Nvar,cgrid,u,u_minus_x,u_minus_y)
        call WENO5_right(Nvar,cgrid,u,u_plus_x,u_plus_y)

    end subroutine WENO5_reconstruct

    subroutine WENO5_left(Nvar,cgrid,u,u_minus_x,u_minus_y)
        implicit none
        type(grid), intent(in) :: cgrid
        integer, intent(in) :: Nvar
        real(dp), intent(in) :: u(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,Nvar)
        real(dp), intent(out) :: u_minus_x(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,Nvar), &
                                u_minus_y(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,Nvar)

        ! Grid vars
        integer :: Nx, Ny, Ngz

        ! Reconstruction Stencils                        
        real(dp) :: u0(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,Nvar), &
                    u1(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,Nvar), &
                    u2(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,Nvar)

        ! Weights                        
        real(dp) :: w0(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,Nvar), &
                    w1(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,Nvar), &
                    w2(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,Nvar)

        ! Smoothness Indicators and related parameters   
        real(dp) :: alpha0(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,Nvar), &
                    alpha1(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,Nvar), &
                    alpha2(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,Nvar), & 
                    alphasum(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,Nvar)

        real(dp) :: beta0(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,Nvar), &
                    beta1(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,Nvar), &
                    beta2(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,Nvar)
        real(dp), parameter :: d0 = 3.0_dp/10.0_dp, d1 = 3.0_dp/5.0_dp, d2 = 1.0_dp/10.0_dp

        ! Small parameter to avoid division by zero errors
        real(dp), parameter :: eps = 1e-6_dp

        ! Initialise arrays to zero
        u0 = 0.0_dp
        u1 = 0.0_dp
        u2 = 0.0_dp
        w0 = 0.0_dp
        w1 = 0.0_dp
        w2 = 0.0_dp
        alpha0 = 0.0_dp
        alpha1 = 0.0_dp
        alpha2 = 0.0_dp
        alphasum = 0.0_dp
        beta0 = 0.0_dp
        beta1 = 0.0_dp
        beta2 = 0.0_dp
        u_minus_x = 0.0_dp
        u_minus_y = 0.0_dp

        Nx = cgrid%Nx
        Ny = cgrid%Ny
        Ngz = cgrid%Ngz

        !######## Reconstruction along x-direction ###########

        ! Calculate Reconstruction Stencils

        u0(0:Nx+1,:,:) = 1.0_dp/3.0_dp*u(0:Nx+1,:,:) + 5.0_dp/6.0_dp*u(1:Nx+2,:,:) - 1.0_dp/6.0_dp*u(2:Nx+3,:,:)

        u1(0:Nx+1,:,:) = -1.0_dp/6.0_dp*u(-1:Nx,:,:) + 5.0_dp/6.0_dp*u(0:Nx+1,:,:) + 1.0_dp/3.0_dp*u(1:Nx+2,:,:)

        u2(0:Nx+1,:,:) = 1.0_dp/3.0_dp*u(-2:Nx-1,:,:) - 7.0_dp/6.0_dp*u(-1:Nx,:,:) + 11.0_dp/6.0_dp*u(0:Nx+1,:,:)

        ! Calculate smoothness indicators and weights

        beta0(0:Nx+1,:,:) = 1.0_dp/4.0_dp*(3.0_dp*u(0:Nx+1,:,:) - 4.0_dp*u(1:Nx+2,:,:) + u(2:Nx+3,:,:))**(2.0_dp) &
                            + 13.0_dp/12.0_dp*(u(0:Nx+1,:,:) - 2.0_dp*u(1:Nx+2,:,:) + u(2:Nx+3,:,:))**(2.0_dp) 

        beta1(0:Nx+1,:,:) = 1.0_dp/4.0_dp*(u(1:Nx+2,:,:) - u(-1:Nx,:,:))**(2.0_dp) &
                            + 13.0_dp/12.0_dp*(u(-1:Nx,:,:) - 2.0_dp*u(0:Nx+1,:,:) + u(1:Nx+2,:,:))**(2.0_dp) 


        beta2(0:Nx+1,:,:) = 1.0_dp/4.0_dp*(u(-2:Nx-1,:,:) -4.0_dp*u(-1:Nx,:,:) + 3.0_dp*u(0:Nx+1,:,:))**(2.0_dp) &
                            + 13.0_dp/12.0_dp*(u(-2:Nx-1,:,:) - 2.0_dp*u(-1:Nx,:,:) + u(0:Nx+1,:,:))**(2.0_dp) 

                            
        alpha0 = d0/(eps + beta0)**(2.0_dp)
        alpha1 = d1/(eps + beta1)**(2.0_dp)
        alpha2 = d2/(eps + beta2)**(2.0_dp)

        alphasum = alpha0 + alpha1 + alpha2

        w0 = alpha0/alphasum
        w1 = alpha1/alphasum
        w2 = alpha2/alphasum

        ! Calculate Reconstruction at interfaces

        u_minus_x = w0*u0 + w1*u1 + w2*u2


        !######## Reconstruction along y-direction ###########

        ! Reset arrays to zero
        u0 = 0.0_dp
        u1 = 0.0_dp
        u2 = 0.0_dp
        w0 = 0.0_dp
        w1 = 0.0_dp
        w2 = 0.0_dp
        alpha0 = 0.0_dp
        alpha1 = 0.0_dp
        alpha2 = 0.0_dp
        alphasum = 0.0_dp
        beta0 = 0.0_dp
        beta1 = 0.0_dp
        beta2 = 0.0_dp

        ! Calculate Reconstruction Stencils

        u0(:,0:Ny+1,:) = 1.0_dp/3.0_dp*u(:,0:Ny+1,:) + 5.0_dp/6.0_dp*u(:,1:Ny+2,:) - 1.0_dp/6.0_dp*u(:,2:Ny+3,:)

        u1(:,0:Ny+1,:) = -1.0_dp/6.0_dp*u(:,-1:Ny,:) + 5.0_dp/6.0_dp*u(:,0:Ny+1,:) + 1.0_dp/3.0_dp*u(:,1:Ny+2,:)

        u2(:,0:Ny+1,:) = 1.0_dp/3.0_dp*u(:,-2:Ny-1,:) - 7.0_dp/6.0_dp*u(:,-1:Ny,:) + 11.0_dp/6.0_dp*u(:,0:Ny+1,:)

        ! Calculate smoothness indicators and weights

        beta0(:,0:Ny+1,:) = 1.0_dp/4.0_dp*(3.0_dp*u(:,0:Ny+1,:) -4.0_dp*u(:,1:Ny+2,:) + u(:,2:Ny+3,:))**(2.0_dp) &
                            + 13.0_dp/12.0_dp*(u(:,0:Ny+1,:) - 2.0_dp*u(:,1:Ny+2,:) + u(:,2:Ny+3,:))**(2.0_dp) 

        beta1(:,0:Ny+1,:) = 1.0_dp/4.0_dp*(u(:,1:Ny+2,:) - u(:,-1:Ny,:))**(2.0_dp) &
                            + 13.0_dp/12.0_dp*(u(:,-1:Ny,:) - 2.0_dp*u(:,0:Ny+1,:) + u(:,1:Ny+2,:))**(2.0_dp) 


        beta2(:,0:Ny+1,:) = 1.0_dp/4.0_dp*(u(:,-2:Ny-1,:) -4.0_dp*u(:,-1:Ny,:) + 3.0_dp*u(:,0:Ny+1,:))**(2.0_dp) &
                            + 13.0_dp/12.0_dp*(u(:,-2:Ny-1,:) - 2.0_dp*u(:,-1:Ny,:) + u(:,0:Ny+1,:))**(2.0_dp) 

                            
        alpha0 = d0/(eps + beta0)**(2.0_dp)
        alpha1 = d1/(eps + beta1)**(2.0_dp)
        alpha2 = d2/(eps + beta2)**(2.0_dp)

        alphasum = alpha0 + alpha1 + alpha2

        w0 = alpha0/alphasum
        w1 = alpha1/alphasum
        w2 = alpha2/alphasum

        ! Calculate Reconstruction at interfaces

        u_minus_y = w0*u0 + w1*u1 + w2*u2

    
    end subroutine WENO5_left

    subroutine WENO5_right(Nvar,cgrid,u,u_plus_x,u_plus_y)
        implicit none
        type(grid), intent(in) :: cgrid
        integer, intent(in) :: Nvar
        real(dp), intent(in) :: u(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,Nvar)
        real(dp), intent(out) :: u_plus_x(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,Nvar), &
                                u_plus_y(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,Nvar)

        ! Grid vars
        integer :: Nx, Ny, Ngz

        ! Reconstruction Stencils                        
        real(dp) :: u0(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,Nvar), &
                    u1(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,Nvar), &
                    u2(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,Nvar)

        ! Weights                        
        real(dp) :: w0(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,Nvar), &
                    w1(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,Nvar), &
                    w2(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,Nvar)

        ! Smoothness Indicators and related parameters   
        real(dp) :: alpha0(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,Nvar), &
                    alpha1(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,Nvar), &
                    alpha2(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,Nvar), & 
                    alphasum(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,Nvar)  

        real(dp) :: beta0(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,Nvar), &
                    beta1(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,Nvar), &
                    beta2(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,Nvar)
        real(dp), parameter :: d0 = 1.0_dp/10.0_dp, d1 = 3.0_dp/5.0_dp, d2 = 3.0_dp/10.0_dp

        ! Small parameter to avoid division by zero errors
        real(dp), parameter :: eps = 1e-6_dp

        ! Initialise arrays to zero
        u0 = 0.0_dp
        u1 = 0.0_dp
        u2 = 0.0_dp
        w0 = 0.0_dp
        w1 = 0.0_dp
        w2 = 0.0_dp
        alpha0 = 0.0_dp
        alpha1 = 0.0_dp
        alpha2 = 0.0_dp
        alphasum = 0.0_dp
        beta0 = 0.0_dp
        beta1 = 0.0_dp
        beta2 = 0.0_dp
        u_plus_x = 0.0_dp
        u_plus_y = 0.0_dp

        Nx = cgrid%Nx
        Ny = cgrid%Ny
        Ngz = cgrid%Ngz

        !######## Reconstruction along x-direction ###########

        ! Calculate Reconstruction Stencils
        

        u0(0:Nx+1,:,:) = -1.0_dp/6.0_dp*u(-2:Nx-1,:,:) + 5.0_dp/6.0_dp*u(-1:Nx,:,:) + 1.0_dp/3.0_dp*u(0:Nx+1,:,:)

        u1(0:Nx+1,:,:) = 1.0_dp/3.0_dp*u(-1:Nx,:,:) + 5.0_dp/6.0_dp*u(0:Nx+1,:,:) - 1.0_dp/6.0_dp*u(1:Nx+2,:,:)

        u2(0:Nx+1,:,:) = 11.0_dp/6.0_dp*u(0:Nx+1,:,:) - 7.0_dp/6.0_dp*u(1:Nx+2,:,:) + 1.0_dp/3.0_dp*u(2:Nx+3,:,:)

        ! Calculate smoothness indicators and weights

        beta0(0:Nx+1,:,:) = 1.0_dp/4.0_dp*(3.0_dp*u(0:Nx+1,:,:) -4.0_dp*u(-1:Nx,:,:) + u(-2:Nx-1,:,:))**(2.0_dp) &
                            + 13.0_dp/12.0_dp*(u(0:Nx+1,:,:) - 2.0_dp*u(-1:Nx,:,:) + u(-2:Nx-1,:,:))**(2.0_dp) 

        beta1(0:Nx+1,:,:) = 1.0_dp/4.0_dp*(-u(1:Nx+2,:,:) + u(-1:Nx,:,:))**(2.0_dp) &
                            + 13.0_dp/12.0_dp*(u(-1:Nx,:,:) - 2.0_dp*u(0:Nx+1,:,:) + u(1:Nx+2,:,:))**(2.0_dp) 


        beta2(0:Nx+1,:,:) = 1.0_dp/4.0_dp*(u(2:Nx+3,:,:) -4.0_dp*u(1:Nx+2,:,:) + 3.0_dp*u(0:Nx+1,:,:))**(2.0_dp) &
                            + 13.0_dp/12.0_dp*(u(2:Nx+3,:,:) - 2.0_dp*u(1:Nx+2,:,:) + u(0:Nx+1,:,:))**(2.0_dp) 

                            
        alpha0 = d0/(eps + beta0)**(2.0_dp)
        alpha1 = d1/(eps + beta1)**(2.0_dp)
        alpha2 = d2/(eps + beta2)**(2.0_dp)

        alphasum = alpha0 + alpha1 + alpha2

        w0 = alpha0/alphasum
        w1 = alpha1/alphasum
        w2 = alpha2/alphasum

        ! Calculate Reconstruction at interfaces

        u_plus_x = w0*u0 + w1*u1 + w2*u2


        !######## Reconstruction along y-direction ###########


        ! Reset arrays to zero
        u0 = 0.0_dp
        u1 = 0.0_dp
        u2 = 0.0_dp
        w0 = 0.0_dp
        w1 = 0.0_dp
        w2 = 0.0_dp
        alpha0 = 0.0_dp
        alpha1 = 0.0_dp
        alpha2 = 0.0_dp
        alphasum = 0.0_dp
        beta0 = 0.0_dp
        beta1 = 0.0_dp
        beta2 = 0.0_dp

        ! Calculate Reconstruction Stencils

        u0(:,0:Ny+1,:) = -1.0_dp/6.0_dp*u(:,-2:Ny-1,:) + 5.0_dp/6.0_dp*u(:,-1:Ny,:) + 1.0_dp/3.0_dp*u(:,0:Ny+1,:)

        u1(:,0:Ny+1,:) = 1.0_dp/3.0_dp*u(:,-1:Ny,:) + 5.0_dp/6.0_dp*u(:,0:Ny+1,:) - 1.0_dp/6.0_dp*u(:,1:Ny+2,:)

        u2(:,0:Ny+1,:) = 11.0_dp/6.0_dp*u(:,0:Ny+1,:) - 7.0_dp/6.0_dp*u(:,1:Ny+2,:) + 1.0_dp/3.0_dp*u(:,2:Ny+3,:)

        ! Calculate smoothness indicators and weights

        beta0(:,0:Ny+1,:) = 1.0_dp/4.0_dp*(3.0_dp*u(:,0:Ny+1,:) -4.0_dp*u(:,-1:Ny,:) + u(:,-2:Ny-1,:))**(2.0_dp) &
                            + 13.0_dp/12.0_dp*(u(:,0:Ny+1,:) - 2.0_dp*u(:,-1:Ny,:) + u(:,-2:Ny-1,:))**(2.0_dp) 

        beta1(:,0:Ny+1,:) = 1.0_dp/4.0_dp*(-u(:,1:Ny+2,:) + u(:,-1:Ny,:))**(2.0_dp) &
                            + 13.0_dp/12.0_dp*(u(:,-1:Ny,:) - 2.0_dp*u(:,0:Ny+1,:) + u(:,1:Ny+2,:))**(2.0_dp) 


        beta2(:,0:Ny+1,:) = 1.0_dp/4.0_dp*(u(:,2:Ny+3,:) -4.0_dp*u(:,1:Ny+2,:) + 3.0_dp*u(:,0:Ny+1,:))**(2.0_dp) &
                            + 13.0_dp/12.0_dp*(u(:,2:Ny+3,:) - 2.0_dp*u(:,1:Ny+2,:) + u(:,0:Ny+1,:))**(2.0_dp) 

                            
        alpha0 = d0/(eps + beta0)**(2.0_dp)
        alpha1 = d1/(eps + beta1)**(2.0_dp)
        alpha2 = d2/(eps + beta2)**(2.0_dp)

        alphasum = alpha0 + alpha1 + alpha2

        w0 = alpha0/alphasum
        w1 = alpha1/alphasum
        w2 = alpha2/alphasum

        ! Calculate Reconstruction at interfaces

        u_plus_y = w0*u0 + w1*u1 + w2*u2

    end subroutine WENO5_right



    !############################################
    !# Flux Computation
    !############################################


    !---------------------------------------------
    ! Central Upwind/Local Lax-Friedrichs
    !---------------------------------------------

    subroutine local_lax_friedrichs(cgrid,Nvar_local,flux_plus,flux_minus,cons_plus,cons_minus,char_speed,flux)
        implicit none
        type(grid) ::  cgrid
        integer, intent(in) :: Nvar_local
        real(dp), intent(in) :: flux_plus(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,Nvar_local), flux_minus(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,Nvar_local)
        real(dp), intent(in) :: cons_plus(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,Nvar_local), cons_minus(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,Nvar_local)
        real(dp), intent(in) :: char_speed(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz)
        real(dp), intent(out) :: flux(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,Nvar_local)
        integer :: i, Nx, Ny

        flux = 0.0_dp
        Nx = cgrid%Nx
        Ny = cgrid%Ny

        do i = 1, Nvar_local
            flux(0:Nx,0:Ny,i) = 0.5_dp*( (flux_plus(0:Nx,0:Ny,i) + flux_minus(0:Nx,0:Ny,i))  - char_speed(0:Nx,0:Ny)*(cons_plus(0:Nx,0:Ny,i)  - cons_minus(0:Nx,0:Ny,i))) ! Future flux

            ! flux(:,:,i) = 0.5_dp*( (flux_plus(:,:,i) + flux_minus(:,:,i))  + char_speed(:,:)*(cons_plus(:,:,i)  - cons_minus(:,:,i))) ! Past flux
        end do

    end subroutine local_lax_friedrichs



end module diff_op_mod