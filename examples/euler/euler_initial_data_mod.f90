module euler_initial_data_mod
    use real_type_mod, only: dp
    use read_parameters_mod
    use coordinate_conversions_mod
    use patch_mod
    use jacobian_mod, only: compute_jacobian
    implicit none

    contains

    ! Function to initialise cosine bell initial data

    subroutine initialise_euler_data(patches)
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
        real(dp) :: u2_phys, u3_phys, Jac(2,2)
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
        b = 10.0_dp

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



                    !-------------------------
                    ! Kelvin-Helmholtz Data
                    !-------------------------

                    mu = 1.0_dp + 0.5_dp*(tanh((theta-70.0_dp*pi/180.0_dp)/0.08_dp) - tanh((theta-110.0_dp*pi/180.0_dp)/0.08_dp))
                    u2_phys = -0.0_dp*sin(2.0_dp*phi)*(exp(-(theta-70.0_dp*pi/180.0_dp)**2/0.04_dp) + exp(-(theta-110.0_dp*pi/180.0_dp)**2/0.04_dp))
                    u3_phys = sqrt(K)/4.0_dp*(tanh((theta-70.0_dp*pi/180.0_dp)/0.08_dp) - tanh((theta-110.0_dp*pi/180.0_dp)/0.08_dp) -1.0_dp)

                    call compute_jacobian(p,0,theta,phi,Jac)
                    u2 = Jac(1,1)*u2_phys + Jac(1,2)*u3_phys
                    u3 = Jac(2,1)*u2_phys + Jac(2,2)*u3_phys


                    !-------------------------
                    ! Velocity Perturbations
                    !-------------------------
                
                    ! Set initial velocity
                    ! u2 = 0.0_dp
                    ! u3 = 0.0_dp

                    ! Odd Vector Spherical Harmonic perturbation (see Keeble-Pretorius 2025)
                    ! u2 = -1e-2_dp * (1.0_dp/(2.0_dp*R**2))*sqrt(3.0_dp/pi)*sin(theta)

                    ! Set u2/u3 to Gaussian bump function
                    ! u2 = 0.1_dp*exp(-b*( (xcart-xcart0)**(2.0_dp) &
                    !         + (ycart-ycart0)**(2.0_dp) + (zcart-zcart0)**(2.0_dp)))
                    ! u3 = 0.1_dp*exp(-b*( (xcart-xcart0)**(2.0_dp) &
                    !         + (ycart-ycart0)**(2.0_dp) + (zcart-zcart0)**(2.0_dp)))

                    ! if (abs(u2) < 1e-8_dp) then
                    !     u2 = 0.0_dp
                    ! end if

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

                    !-------------------------
                    ! Density Perturbation
                    !-------------------------
                    ! Constant Density
                    ! mu = 1.0_dp 

                    ! Gaussian Perturbation:
                    ! mu = 1.0_dp + h*exp(-b*( (xcart-xcart0)**(2.0_dp) &
                    !     + (ycart-ycart0)**(2.0_dp) + (zcart-zcart0)**(2.0_dp)))

                    ! mu = 1.0_dp
                    ! if (p==1 .and. xc<= pi/8.0_dp .and. xc >= 0.0_dp .and. yc<= pi/8.0_dp .and. yc >= -pi/8.0_dp ) then

                    !     mu = 2.0_dp
                    !     u2 = 0.2_dp
                    !     u3 = 0.0_dp
                    
                    ! end if

                    ! if (p==1 .and. xc<0.0_dp .and. xc >= -pi/8.0_dp .and. yc<= pi/8.0_dp .and. yc >= -pi/8.0_dp ) then

                    !     mu = 1.0_dp
                    !     u2 = -0.2_dp
                    !     u3 = 0.0_dp
                    
                    ! end if

                    !!! Spherical Harmonic Perturbations
                    
                    ! Y_{1}^{0} perturbation:
                    ! mu = 1.0_dp + 1e-3_dp*(0.5_dp*sqrt(3.0_dp/pi)*cos(theta))

                    

                    ! Set conserved variables:
                    patches(p)%tl_current%soln(i,j,1) = (Gamma2*(K + 1.0_dp) - K)*mu !T^{00}

                    patches(p)%tl_current%soln(i,j,2) = Gamma2*(K + 1.0_dp)*mu*u2 !T^{02}

                    patches(p)%tl_current%soln(i,j,3) = Gamma2*(K + 1.0_dp)*mu*u3 !T^{03}

                    
                end do
            end do
        end do



    end subroutine



end module euler_initial_data_mod