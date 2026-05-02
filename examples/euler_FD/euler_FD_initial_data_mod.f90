module euler_FD_initial_data_mod
    use real_type_mod, only: dp
    use read_parameters_mod
    use coordinate_conversions_mod
    use patch_mod
    implicit none

    contains

    ! Function to initialise cosine bell initial data

    subroutine initialise_euler_FD_data(patches)
        implicit none
        type(patch) :: patches(6)
        real(dp) :: theta, phi, theta0, phi0
        real(dp) :: xcart, ycart, zcart
        real(dp) :: xcart0, ycart0, zcart0
        real(dp) :: mu, u2, u3 ! Primitives
        real(dp) :: Gamma2
        real(dp) :: xc, yc, X, Y, D, C, delta ! Coordinate expressions
        real(dp) :: h_22, h_23, h_33 ! Covariant Metric components
        real(dp) :: K
        real(dp) :: h, b
        integer :: p, i, j
        real(dp), parameter :: pi = acos(-1.0_dp)

        !----------------------------------------
        ! Gaussian Bump Function Parameters
        !----------------------------------------

        ! Define centre of bump function 
        ! Recall we use physics conventions for phi and theta

        ! Centre on patch I
        phi0 = 0*pi/2.0_dp    ! Phi value at centre
        theta0 = pi/2.0_dp         ! Theta value at centre

        xcart0 = R*sin(theta0)*cos(phi0)
        ycart0 = R*sin(theta0)*sin(phi0)
        zcart0 = R*cos(theta0)

        ! Height and width parameters for Gaussian
        h = 0.1_dp
        b = 5.0_dp

        ! Sound speed parameter (specified from parameters namelist!)
        K = aux1

        do p  = 1,6
            do j = 1-Ngz,Ny+Ngz
                do i = 1-Ngz,Nx+Ngz

                    ! Comp coords
                    xc = patches(p)%cgrid%coordinates_x(i,j)
                    yc = patches(p)%cgrid%coordinates_y(i,j)

                    ! Compute physical coordinates
                    theta = patches(p)%cgrid%coordinates_theta(i,j)
                    phi = patches(p)%cgrid%coordinates_phi(i,j)
                    xcart = R*sin(theta)*cos(phi)
                    ycart = R*sin(theta)*sin(phi)
                    zcart = R*cos(theta)

                    ! Define X,Y coordinate expressions
                    X = tan(patches(p)%cgrid%coordinates_x(i,j))
                    Y = tan(patches(p)%cgrid%coordinates_y(i,j))
                    delta = 1.0_dp + X**(2.0_dp) + Y**(2.0_dp)
                    C = sqrt(1.0_dp + X**(2.0_dp))
                    D = sqrt(1.0_dp + Y**(2.0_dp))

                    ! Metric components (r=1)
                    h_22 = R**(2)*(D**(2.0_dp)*C**(4.0_dp))/(delta**(2.0_dp))
                    h_23 = R**(2)*(-X*Y*C**(2.0_dp)*D**(2.0_dp))/(delta**(2.0_dp))
                    h_33 = R**(2)*(C**(2.0_dp)*D**(4.0_dp))/(delta**(2.0_dp))
                
                    ! Set initial velocity
                    u2 = 0.0_dp
                    u3 = 0.0_dp

                    ! Set u2/u3 to Gaussian bump function
                    ! u2 = 0.1_dp*exp(-b*( (xcart-xcart0)**(2.0_dp) &
                    !         + (ycart-ycart0)**(2.0_dp) + (zcart-zcart0)**(2.0_dp)))
                    ! u3 = 0.1_dp*exp(-b*( (xcart-xcart0)**(2.0_dp) &
                    !         + (ycart-ycart0)**(2.0_dp) + (zcart-zcart0)**(2.0_dp)))

                    if (abs(u2) < 1e-8_dp) then
                        u2 = 0.0_dp
                    end if

                    ! if (abs(u3) < 1e-8_dp) then
                    !     u3 = 0.0_dp
                    ! end if

                    ! Compute Lorentz factor
                    Gamma2 = 1.0_dp/(1.0_dp - (h_22*u2**(2.0_dp) + 2.0_dp*h_23*u2*u3 + h_33*u3**(2.0_dp)))

                    ! Check Lorentz factor is positive
                    if (Gamma2 <= 0.0_dp) then
                        print *, "Initial data has unphysical Lorentz factor!"
                        print *, "Exiting simulation..."
                        exit
                    end if


                    ! Set density to a Gaussian bump function:
                    mu = 1.0_dp + h*exp(-b*( (xcart-xcart0)**(2.0_dp) &
                        + (ycart-ycart0)**(2.0_dp) + (zcart-zcart0)**(2.0_dp)))

                    ! mu = 1.0_dp + 0.1_dp*sin(8.0_dp*xc)*sin(8.0_dp*yc)

                    ! mu = 1.0_dp 

                
                    ! Set conserved variables:
                    patches(p)%tl_current%soln(i,j,1) = (Gamma2*(K + 1.0_dp) - K)*mu !T^{00}

                    patches(p)%tl_current%soln(i,j,2) = Gamma2*(K + 1.0_dp)*mu*u2 !T^{02}

                    patches(p)%tl_current%soln(i,j,3) = Gamma2*(K + 1.0_dp)*mu*u3 !T^{03}
                    
                end do
            end do
        end do



    end subroutine



end module euler_FD_initial_data_mod