module euler_mod
    use real_type_mod, only: dp
    use pde_system_mod
    use grid_mod
    use diff_op_mod
    use read_parameters_mod, only: Nx, Ny, Ngz, aux1, aux2, R
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp)


    type, extends(pde_system) :: euler
    real(dp) :: K ! Fluid sound speed
    real(dp) :: sigma ! Expansion parameter
    real(dp), allocatable :: X_Centre(:,:), Y_Centre(:,:), X_Bdy(:,:), Y_Bdy(:,:)


    contains 

    procedure :: system_init => euler_init
    procedure :: compute_rhs => euler_compute_rhs
    procedure :: compute_entropy => euler_compute_entropy
    procedure :: compute_metric_contravariant 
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
        integer :: i
        real(dp) :: dx


        this%Nvar = 3 ! Number of variables
        this%Nvec = 1 ! Number of vectors
        allocate(this%Nvec_start(1)) ! Starting index of vector variables
        this%Nvec_start(1) = 2
        this%CS_x = 1.0_dp
        this%CS_y = 1.0_dp
        this%K = aux1
        this%sigma = aux2


        allocate(this%entropy(1:Nx,1:Nx)) ! Entropy function


        ! Initialise certain grid expressions

        dx = (2.0_dp*pi/4.0_dp)/(real(Nx,dp))

        allocate(this%X_Centre(1-Ngz:Nx+Ngz, 1-Ngz:Ny+Ngz))
        allocate(this%Y_Centre(1-Ngz:Nx+Ngz, 1-Ngz:Ny+Ngz))
        allocate(this%X_Bdy   (1-Ngz:Nx+Ngz, 1-Ngz:Ny+Ngz))
        allocate(this%Y_Bdy   (1-Ngz:Nx+Ngz, 1-Ngz:Ny+Ngz))

        do i = 1-Ngz, Nx+Ngz
            this%X_centre(i,:) = tan(-pi/4.0_dp + (real(i,dp) - 0.5_dp)*dx) ! Compute cell centres in x direction
            this%X_Bdy(i,:) = tan(-pi/4.0_dp + (real(i,dp) - 0.5_dp)*dx + dx/2.0_dp)
        end do

        do i = 1-Ngz, Ny+Ngz
            this%Y_centre(:,i) = tan(-pi/4.0_dp + (real(i,dp) - 0.5_dp)*dx) ! Compute cell centres in y direction
            this%Y_Bdy(:,i) = tan(-pi/4.0_dp + (real(i,dp) - 0.5_dp)*dx + dx/2.0_dp)
        end do

    
    end subroutine euler_init


    !########################################################
    !# Compute metric components
    !########################################################

    subroutine compute_metric_contravariant(this,hup_22,hup_23,hup_33)
        implicit none
        class(euler), intent(inout) :: this
        real(dp), intent(out) :: hup_22(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz), &
                    hup_23(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz), &
                    hup_33(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz)
        real(dp) :: X, Y, D, C, delta, C4, D4 ! Coordinate expressions
        real(dp) :: h_22, h_23, h_33 ! Covariant components
        integer :: i, j

        do j = 1-Ngz, Ny+Ngz
            do i = 1-Ngz, Nx+Ngz
                
                ! Define X,Y coordinate expressions
                X = this%X_Centre(i,j)
                Y = this%Y_Centre(i,j)
                delta = 1.0_dp + X*X + Y*Y
                C = sqrt(1.0_dp + X*X)
                D = sqrt(1.0_dp + Y*Y)
                C4 = C*C*C*C
                D4 = D*D*D*D

                ! Metric components 
                h_22 = R**(2)*(D*D*C4)/(delta*delta)
                h_23 = R**(2)*(-X*Y*C*C*D*D)/(delta*delta)
                h_33 = R**(2)*(C*C*D4)/(delta*delta)


                ! Metric contravariant component
                hup_22(i,j) = h_33/(-h_23*h_23 + h_22*h_33)

                hup_23(i,j) = -h_23/(-h_23*h_23 + h_22*h_33)

                hup_33(i,j) = h_22/(-h_23*h_23 + h_22*h_33)

            end do
        end do


    end subroutine compute_metric_contravariant


    !########################################################
    !# Convert Between Primitive and Conserved Variables
    !########################################################

    subroutine conserved_to_primitive(this,loc,cons,prims)
        implicit none
        class(euler), intent(inout) :: this
        integer, intent(in) :: loc
        real(dp), intent(in) :: cons(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz,this%Nvar)
        real(dp), intent(out) :: prims(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz,this%Nvar)
        real(dp) :: T_00, T_02, T_03 ! Contravariant components
        real(dp) :: X, Y, D, C, delta, C4, D4 ! Coordinate expressions
        real(dp) :: h_22, h_23, h_33 ! Covariant components
        real(dp) :: Q
        real(dp) :: Gamma2, mu, u2, u3 ! Primitive variables
        integer :: i,j 

        ! Initialise primitive variable array
        prims = 0.0_dp

        do j = 1-Ngz, Ny+Ngz
            do i = 1-Ngz, Nx+Ngz

                ! Conserved Variables
                T_00 = cons(i,j,1)
                T_02 = cons(i,j,2)
                T_03 = cons(i,j,3)

                ! Initialise X,Y
                X = 0.0_dp
                Y = 0.0_dp

                ! Define X,Y coordinate expressions
                if (loc == 0) then
                    X = this%X_Centre(i,j) ! Cell centres
                    Y = this%Y_Centre(i,j)
                elseif (loc == 1) then
                    X = this%X_Bdy(i,j)! X interfaces
                    Y = this%Y_Centre(i,j)
                else if (loc==2) then
                    X = this%X_Centre(i,j) 
                    Y = this%Y_Bdy(i,j) ! Y interfaces
                end if
                ! X = this%X_Centre(i,j)
                ! Y = this%Y_Centre(i,j)
                delta = 1.0_dp + X*X + Y*Y
                C = sqrt(1.0_dp + X*X)
                D = sqrt(1.0_dp + Y*Y)
                C4 = C*C*C*C
                D4 = D*D*D*D

                ! Metric components 
                h_22 = R**(2)*(D*D*C4)/(delta*delta)
                h_23 = R**(2)*(-X*Y*C*C*D*D)/(delta*delta)
                h_33 = R**(2)*(C*C*D4)/(delta*delta)


                ! Define Q variable
                Q = (h_22*T_02*T_02 + 2.0_dp*h_23*T_02*T_03 + h_33*T_03*T_03)&
                    /((this%K+1.0_dp)*(this%K+1.0_dp)*T_00*T_00)

                ! Primitive recovery

                Gamma2 = (1.0_dp - 2.0_dp*this%K*(1.0_dp + this%K)*Q + sqrt(1.0_dp - 4.0_dp*this%K*Q))&
                            /(2.0_dp*(1.0_dp - (1.0_dp + this%K)*(1.0_dp + this%K)*Q))
                
                mu = T_00/(Gamma2*(this%K +1.0_dp) -this%K)

                u2 = T_02/(Gamma2*(this%K+1.0_dp)*mu)

                u3 = T_03/(Gamma2*(this%K+1.0_dp)*mu)

                ! Save primitive variables
                prims(i,j,1) = mu
                prims(i,j,2) = u2
                prims(i,j,3) = u3

            end do
        end do
        
        
    end subroutine conserved_to_primitive



    subroutine primitive_to_conserved(this,loc,prims,cons)
        implicit none
        class(euler), intent(inout) :: this
        ! type(grid), intent(in) :: cgrid
        integer, intent(in) :: loc
        real(dp), intent(in) :: prims(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz,this%Nvar)
        real(dp), intent(out) :: cons(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz,this%Nvar)
        real(dp) :: mu, u2, u3
        real(dp) :: X, Y, D, C, delta, C4, D4 ! Coordinate expressions
        real(dp) :: Gamma2 ! Lorentz factor
        real(dp) :: h_22, h_23, h_33 ! Covariant components of 3-metric
        real(dp) :: T_00, T_02, T_03 ! Contravariant components
        integer :: i, j


        do j = 1-Ngz, Ny+Ngz
            do i = 1-Ngz, Nx+Ngz

                mu = prims(i,j,1)
                u2 = prims(i,j,2)
                u3 = prims(i,j,3)


                ! Initialise X,Y
                X = 0.0_dp
                Y = 0.0_dp

                ! Define X,Y coordinate expressions
                if (loc == 0) then
                    X = this%X_Centre(i,j) ! Cell centres
                    Y = this%Y_Centre(i,j)
                elseif (loc == 1) then
                    X = this%X_Bdy(i,j)! X interfaces
                    Y = this%Y_Centre(i,j)
                else if (loc==2) then
                    X = this%X_Centre(i,j) 
                    Y = this%Y_Bdy(i,j) ! Y interfaces
                end if


                ! Define X,Y coordinate expressions
                delta = 1.0_dp + X*X + Y*Y
                C = sqrt(1.0_dp + X*X)
                D = sqrt(1.0_dp + Y*Y)
                C4 = C*C*C*C
                D4 = D*D*D*D

                ! Metric components 
                h_22 = R**(2)*(D*D*C4)/(delta*delta)
                h_23 = R**(2)*(-X*Y*C*C*D*D)/(delta*delta)
                h_33 = R**(2)*(C*C*D4)/(delta*delta)

                ! Compute Lorentz factor
                Gamma2 = 1.0_dp/(1.0_dp - (h_22*u2*u2 + 2.0_dp*h_23*u2*u3 + h_33*u3*u3))

                ! Compute conserved variables
                T_00 = (Gamma2*(this%K + 1.0_dp) - this%K)*mu

                T_02 = Gamma2*(this%K + 1.0_dp)*mu*u2

                T_03 = Gamma2*(this%K + 1.0_dp)*mu*u3

                ! Save conserved variables
                cons(i,j,1) = T_00
                cons(i,j,2) = T_02
                cons(i,j,3) = T_03


            end do
        end do
        
    
    end subroutine primitive_to_conserved



    !########################################################
    !# Compute Characteristic Speeds
    !########################################################

    ! Characteristic speeds along xi coordinate direction
    subroutine compute_characteristic_speeds_xi(this, t, prims_plus_x, prims_minus_x, char_speed_x)
        implicit none
        class(euler), intent(inout) :: this
        real(dp), intent(in) :: t
        real(dp), intent(in) :: prims_plus_x(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz,this%Nvar), prims_minus_x(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz,this%Nvar)
        real(dp), intent(out) :: char_speed_x(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz)
        real(dp) :: u2_plus, u3_plus
        real(dp) :: u2_minus, u3_minus
        real(dp) :: unorm_plus, unorm_minus ! Norm of spatial velocity
        real(dp) :: X, Y, D, C, delta, C4, D4 ! Coordinate expressions
        real(dp) :: h_22, h_23, h_33 ! 3-Metric covariant components
        real(dp) :: hup_22 ! 3-metric contravariant component
        real(dp) :: lam1_plus, lam1_minus, lam2_plus, lam2_minus
        real(dp) :: lam3_plus, lam3_minus
        real(dp) :: exp_sigma
        integer :: i, j

        exp_sigma = 0.0_dp*exp(((1.0_dp)-this%sigma)*t) +1.0_dp

        do j = 1-Ngz, Ny+Ngz
            do i = 1-Ngz, Nx+Ngz

                u2_plus = prims_plus_x(i,j,2)
                u3_plus = prims_plus_x(i,j,3)

                u2_minus = prims_minus_x(i,j,2)
                u3_minus = prims_minus_x(i,j,3)


                ! Define X,Y coordinate expressions
                X = this%X_Bdy(i,j)
                Y = this%Y_Centre(i,j)
                delta = 1.0_dp + X*X + Y*Y
                C = sqrt(1.0_dp + X*X)
                D = sqrt(1.0_dp + Y*Y)
                C4 = C*C*C*C
                D4 = D*D*D*D

                ! Metric components 
                h_22 = R**(2)*(D*D*C4)/(delta*delta)
                h_23 = R**(2)*(-X*Y*C*C*D*D)/(delta*delta)
                h_33 = R**(2)*(C*C*D4)/(delta*delta)

                ! Metric contravariant component
                hup_22 = h_33/(-h_23*h_23 + h_22*h_33)

                
                !Norm of spatial fluid velocity
                unorm_plus = (h_22*u2_plus*u2_plus + 2.0_dp*h_23*u2_plus*u3_plus + h_33*u3_plus*u3_plus)

                unorm_minus = (h_22*u2_minus*u2_minus + 2.0_dp*h_23*u2_minus*u3_minus + h_33*u3_minus*u3_minus)

                ! Compute eigenvalues at interfaces 
                lam1_plus = exp_sigma*u2_plus

                lam1_minus = exp_sigma*u2_minus
                
                lam2_plus = exp_sigma*( (1.0_dp - this%K)*u2_plus + sqrt(this%K &
                            *(1.0_dp - unorm_plus)*(hup_22*(1.0_dp - this%K*unorm_plus) - u2_plus*u2_plus*(1.0_dp-this%K))))&
                            /(1.0_dp - this%K*unorm_plus)

                lam2_minus = exp_sigma*( (1.0_dp - this%K)*u2_minus + sqrt(this%K &
                            *(1.0_dp - unorm_minus)*(hup_22*(1.0_dp - this%K*unorm_minus) - u2_minus*u2_minus*(1.0_dp-this%K))))&
                            /(1.0_dp - this%K*unorm_minus)

                lam3_plus = exp_sigma*( (1.0_dp - this%K)*u2_plus - sqrt(this%K &
                            *(1.0_dp - unorm_plus)*(hup_22*(1.0_dp - this%K*unorm_plus) - u2_plus*u2_plus*(1.0_dp-this%K))))&
                            /(1.0_dp - this%K*unorm_plus)

                lam3_minus = exp_sigma*( (1.0_dp - this%K)*u2_minus - sqrt(this%K &
                            *(1.0_dp - unorm_minus)*(hup_22*(1.0_dp - this%K*unorm_minus) - u2_minus*u2_minus*(1.0_dp-this%K))))&
                            /(1.0_dp - this%K*unorm_minus)
                

                ! Compute the largest value of the characteristic speeds at each cell
                char_speed_x(i,j) = max(abs(lam1_plus), abs(lam1_minus), &
                                abs(lam2_plus), abs(lam2_minus), & 
                                abs(lam3_plus), abs(lam3_minus))

            end do
        end do
                
        ! Compute the largest value of the characteristic speeds over the *entire* domain
        this%CS_x = maxval(char_speed_x(0:Nx,1:Ny))
        this%CS_x = max(this%CS_x, 1.0e-12_dp) ! Make sure CS_x doesn't return zero


    end subroutine compute_characteristic_speeds_xi


    subroutine compute_characteristic_speeds_eta(this, t,prims_plus_y, prims_minus_y, char_speed_y)
        implicit none
        class(euler), intent(inout) :: this
        real(dp), intent(in) :: t
        real(dp), intent(in) :: prims_plus_y(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz,this%Nvar), prims_minus_y(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz,this%Nvar)
        real(dp), intent(out) :: char_speed_y(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz)
        real(dp) :: u2_plus, u3_plus
        real(dp) :: u2_minus, u3_minus
        real(dp) :: unorm_plus, unorm_minus ! Norm of spatial velocity
        real(dp) :: X, Y, D, C, delta, C4, D4 ! Coordinate expressions
        real(dp) :: h_22, h_23, h_33 ! 3-Metric covariant components
        real(dp) :: hup_33 ! 3-metric contravariant component
        real(dp) :: lam1_plus, lam1_minus, lam2_plus, lam2_minus
        real(dp) :: lam3_plus, lam3_minus
        real(dp) :: exp_sigma
        integer :: i, j

        exp_sigma = 0.0_dp*exp((1.0_dp-this%sigma)*t) +1.0_dp

        do j = 1-Ngz, Ny+Ngz
            do i = 1-Ngz, Nx+Ngz

                u2_plus = prims_plus_y(i,j,2)
                u3_plus = prims_plus_y(i,j,3)

                u2_minus = prims_minus_y(i,j,2)
                u3_minus = prims_minus_y(i,j,3)

                ! Define X,Y coordinate expressions
                X = this%X_Centre(i,j)
                Y = this%Y_Bdy(i,j)
                delta = 1.0_dp + X*X + Y*Y
                C = sqrt(1.0_dp + X*X)
                D = sqrt(1.0_dp + Y*Y)
                C4 = C*C*C*C
                D4 = D*D*D*D

                ! Metric components 
                h_22 = R**(2)*(D*D*C4)/(delta*delta)
                h_23 = R**(2)*(-X*Y*C*C*D*D)/(delta*delta)
                h_33 = R**(2)*(C*C*D4)/(delta*delta)

                ! Metric contravariant component
                hup_33 = h_22/(-h_23*h_23 + h_22*h_33)

                !Norm of spatial fluid velocity
                unorm_plus = (h_22*u2_plus*u2_plus + 2.0_dp*h_23*u2_plus*u3_plus + h_33*u3_plus*u3_plus)

                unorm_minus = (h_22*u2_minus*u2_minus + 2.0_dp*h_23*u2_minus*u3_minus + h_33*u3_minus*u3_minus)

                ! Compute eigenvalues at interfaces 
                lam1_plus = exp_sigma*u3_plus

                lam1_minus = exp_sigma*u3_minus
                
                lam2_plus = exp_sigma*( (1.0_dp - this%K)*u3_plus + sqrt(this%K &
                            *(1.0_dp - unorm_plus)*(hup_33*(1.0_dp - this%K*unorm_plus) - u3_plus*u3_plus*(1.0_dp-this%K))))&
                            /(1.0_dp - this%K*unorm_plus)

                lam2_minus = exp_sigma*( (1.0_dp - this%K)*u3_minus + sqrt(this%K &
                            *(1.0_dp - unorm_minus)*(hup_33*(1.0_dp - this%K*unorm_minus) - u3_minus*u3_minus*(1.0_dp-this%K))))&
                            /(1.0_dp - this%K*unorm_minus)

                lam3_plus = exp_sigma*( (1.0_dp - this%K)*u3_plus - sqrt(this%K &
                            *(1.0_dp - unorm_plus)*(hup_33*(1.0_dp - this%K*unorm_plus) - u3_plus*u3_plus*(1.0_dp-this%K))))&
                            /(1.0_dp - this%K*unorm_plus)

                lam3_minus = exp_sigma*( (1.0_dp - this%K)*u3_minus - sqrt(this%K &
                            *(1.0_dp - unorm_minus)*(hup_33*(1.0_dp - this%K*unorm_minus) - u3_minus*u3_minus*(1.0_dp-this%K))))&
                            /(1.0_dp - this%K*unorm_minus)
                

                ! Compute the largest value of the characteristic speeds at each cell
                char_speed_y(i,j) = max(abs(lam1_plus), abs(lam1_minus), &
                                abs(lam2_plus), abs(lam2_minus), & 
                                abs(lam3_plus), abs(lam3_minus))

            end do
        end do
        
        ! Compute the largest value of the characteristic speeds over the *entire* domain
        this%CS_y = maxval(char_speed_y(1:Nx,0:Ny))
        this%CS_y = max(this%CS_y, 1.0e-12_dp) ! Make sure CS_x doesn't return zero


    end subroutine compute_characteristic_speeds_eta



    !########################################################
    !# Compute Fluxes
    !########################################################

    subroutine compute_flux_F1(this,t,prims_plus_x,prims_minus_x,flux_F1_plus, flux_F1_minus)
        implicit none
        class(euler), intent(inout) :: this
        ! type(grid), intent(in) :: cgrid
        real(dp), intent(in) :: t
        real(dp), intent(in) :: prims_plus_x(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz,this%Nvar), prims_minus_x(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz,this%Nvar)
        real(dp), intent(out) :: flux_F1_plus(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz,this%Nvar), flux_F1_minus(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz,this%Nvar)
        real(dp) :: mu_plus, u2_plus, u3_plus
        real(dp) :: mu_minus, u2_minus, u3_minus
        real(dp) :: unorm_plus, unorm_minus ! Norm of spatial velocity
        real(dp) :: Gamma2_plus, Gamma2_minus ! Norm of spatial velocity
        real(dp) :: X, Y, D, C, delta, C4, D4, delta3 ! Coordinate expressions
        real(dp) :: h_22, h_23, h_33 ! 3-Metric covariant components
        real(dp) :: det_h ! 3-determinant
        ! Stress-Energy Components
        real(dp) :: T_02_plus, T_22_velocity_plus, T_23_velocity_plus
        real(dp) :: T_02_minus, T_22_velocity_minus, T_23_velocity_minus
        real(dp) :: exp_sigma
        integer :: i, j

        exp_sigma = 0.0_dp*exp((1.0_dp-this%sigma)*t) +1.0_dp

        do j = 1-Ngz, Ny+Ngz
            do i = 1-Ngz, Nx+Ngz

                mu_plus = prims_plus_x(i,j,1)
                u2_plus = prims_plus_x(i,j,2)
                u3_plus = prims_plus_x(i,j,3)

                mu_minus = prims_minus_x(i,j,1)
                u2_minus = prims_minus_x(i,j,2)
                u3_minus = prims_minus_x(i,j,3)


                ! Define X,Y coordinate expressions
                X = this%X_Bdy(i,j)
                Y = this%Y_Centre(i,j)
                delta = 1.0_dp + X*X + Y*Y
                C = sqrt(1.0_dp + X*X)
                D = sqrt(1.0_dp + Y*Y)
                C4 = C*C*C*C
                D4 = D*D*D*D
                delta3 = delta*delta*delta

                ! Metric covariant components 
                h_22 = R**(2)*(D*D*C4)/(delta*delta)
                h_23 = R**(2)*(-X*Y*C*C*D*D)/(delta*delta)
                h_33 = R**(2)*(C*C*D4)/(delta*delta)

                det_h = R**(4)*(C4*D4)/(delta3)

                
                !Norm of spatial fluid velocity
                unorm_plus = (h_22*u2_plus*u2_plus + 2.0_dp*h_23*u2_plus*u3_plus + h_33*u3_plus*u3_plus)

                unorm_minus = (h_22*u2_minus*u2_minus + 2.0_dp*h_23*u2_minus*u3_minus + h_33*u3_minus*u3_minus)

                ! Compute Lorentz Factor
                Gamma2_plus = 1.0_dp/(1.0_dp - unorm_plus)

                Gamma2_minus = 1.0_dp/(1.0_dp - unorm_minus)

                ! Compute Stress-energy components
                T_02_plus = Gamma2_plus*(1.0_dp + this%K)*u2_plus*mu_plus
                T_02_minus = Gamma2_minus*(1.0_dp + this%K)*u2_minus*mu_minus

                ! Note, the pressure terms are discretised separately from the main flux term!
                T_22_velocity_plus = Gamma2_plus*(1.0_dp + this%K)*u2_plus*u2_plus*mu_plus 
                T_22_velocity_minus = Gamma2_minus*(1.0_dp + this%K)*u2_minus*u2_minus*mu_minus

                T_23_velocity_plus = Gamma2_plus*(1.0_dp + this%K)*u2_plus*u3_plus*mu_plus 
                T_23_velocity_minus = Gamma2_minus*(1.0_dp + this%K)*u2_minus*u3_minus*mu_minus 
                 

                ! Compute fluxes
                flux_F1_plus(i,j,1) = exp_sigma*sqrt(det_h)*T_02_plus
                flux_F1_minus(i,j,1) = exp_sigma*sqrt(det_h)*T_02_minus

                flux_F1_plus(i,j,2) = exp_sigma*sqrt(det_h)*T_22_velocity_plus
                flux_F1_minus(i,j,2) = exp_sigma*sqrt(det_h)*T_22_velocity_minus

                flux_F1_plus(i,j,3) = exp_sigma*sqrt(det_h)*T_23_velocity_plus
                flux_F1_minus(i,j,3) = exp_sigma*sqrt(det_h)*T_23_velocity_minus



            end do
        end do

        
    end subroutine compute_flux_F1


    subroutine compute_flux_F2(this,t,prims_plus_y,prims_minus_y,flux_F2_plus, flux_F2_minus)
        implicit none
        class(euler), intent(inout) :: this
        ! type(grid), intent(in) :: cgrid
        real(dp), intent(in) :: t
        real(dp), intent(in) :: prims_plus_y(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz,this%Nvar), prims_minus_y(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz,this%Nvar)
        real(dp), intent(out) :: flux_F2_plus(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz,this%Nvar), flux_F2_minus(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz,this%Nvar)
        real(dp) :: mu_plus, u2_plus, u3_plus
        real(dp) :: mu_minus, u2_minus, u3_minus
        real(dp) :: unorm_plus, unorm_minus ! Norm of spatial velocity
        real(dp) :: Gamma2_plus, Gamma2_minus ! Norm of spatial velocity
        real(dp) :: X, Y, D, C, delta, C4, D4, delta3 ! Coordinate expressions
        real(dp) :: h_22, h_23, h_33 ! 3-Metric covariant components
        real(dp) :: det_h ! 3-determinant
        ! Stress-Energy Components
        real(dp) :: T_03_plus, T_23_velocity_plus, T_33_velocity_plus
        real(dp) :: T_03_minus, T_23_velocity_minus, T_33_velocity_minus
        real(dp) :: exp_sigma
        integer :: i, j

        exp_sigma = 0.0_dp*exp((1.0_dp-this%sigma)*t) +1.0_dp

        do j = 1-Ngz, Ny+Ngz
            do i = 1-Ngz, Nx+Ngz

                mu_plus = prims_plus_y(i,j,1)
                u2_plus = prims_plus_y(i,j,2)
                u3_plus = prims_plus_y(i,j,3)

                mu_minus = prims_minus_y(i,j,1)
                u2_minus = prims_minus_y(i,j,2)
                u3_minus = prims_minus_y(i,j,3)

                ! Define X,Y coordinate expressions
                X = this%X_Centre(i,j)
                Y = this%Y_Bdy(i,j)
                delta = 1.0_dp + X*X + Y*Y
                C = sqrt(1.0_dp + X*X)
                D = sqrt(1.0_dp + Y*Y)
                C4 = C*C*C*C
                D4 = D*D*D*D
                delta3 = delta*delta*delta

                ! Metric covariant components 
                h_22 = R**(2)*(D*D*C4)/(delta*delta)
                h_23 = R**(2)*(-X*Y*C*C*D*D)/(delta*delta)
                h_33 = R**(2)*(C*C*D4)/(delta*delta)

                det_h = R**(4)*(C4*D4)/(delta3)

                !Norm of spatial fluid velocity
                unorm_plus = (h_22*u2_plus*u2_plus + 2.0_dp*h_23*u2_plus*u3_plus + h_33*u3_plus*u3_plus)

                unorm_minus = (h_22*u2_minus*u2_minus + 2.0_dp*h_23*u2_minus*u3_minus + h_33*u3_minus*u3_minus)

                ! Compute Lorentz Factor
                Gamma2_plus = 1.0_dp/(1.0_dp - unorm_plus)

                Gamma2_minus = 1.0_dp/(1.0_dp - unorm_minus)

                ! Compute Stress-energy components
                T_03_plus = Gamma2_plus*(1.0_dp + this%K)*u3_plus*mu_plus
                T_03_minus = Gamma2_minus*(1.0_dp + this%K)*u3_minus*mu_minus

                T_23_velocity_plus = Gamma2_plus*(1.0_dp + this%K)*u2_plus*u3_plus*mu_plus 
                T_23_velocity_minus = Gamma2_minus*(1.0_dp + this%K)*u2_minus*u3_minus*mu_minus

                T_33_velocity_plus = Gamma2_plus*(1.0_dp + this%K)*u3_plus*u3_plus*mu_plus 
                T_33_velocity_minus = Gamma2_minus*(1.0_dp + this%K)*u3_minus*u3_minus*mu_minus 
                 

                ! Compute fluxes
                flux_F2_plus(i,j,1) = exp_sigma*sqrt(det_h)*T_03_plus
                flux_F2_minus(i,j,1) = exp_sigma*sqrt(det_h)*T_03_minus

                flux_F2_plus(i,j,2) = exp_sigma*sqrt(det_h)*T_23_velocity_plus
                flux_F2_minus(i,j,2) = exp_sigma*sqrt(det_h)*T_23_velocity_minus

                flux_F2_plus(i,j,3) = exp_sigma*sqrt(det_h)*T_33_velocity_plus
                flux_F2_minus(i,j,3) = exp_sigma*sqrt(det_h)*T_33_velocity_minus

            end do
        end do

        
    end subroutine compute_flux_F2


    subroutine compute_pressure_flux_F1(this,t,prims_plus_x,prims_minus_x,flux_pressure_F1)
        implicit none
        class(euler), intent(inout) :: this
        real(dp), intent(in) :: t
        real(dp), intent(in) :: prims_plus_x(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz,this%Nvar), prims_minus_x(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz,this%Nvar)
        real(dp), intent(out) :: flux_pressure_F1(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz)
        real(dp) :: mu_plus, mu_minus
        real(dp) :: exp_sigma
        integer :: i,j

        exp_sigma = 0.0_dp*exp((1.0_dp-this%sigma)*t) +1.0_dp

        do j = 1-Ngz, Ny+Ngz
            do i = 1-Ngz, Nx+Ngz 

                mu_plus = prims_plus_x(i,j,1)
                mu_minus = prims_minus_x(i,j,1)

                
                ! flux_pressure_F1(i,j) = exp((1.0_dp - this%sigma)*t)*this%K*0.5_dp*(mu_plus + mu_minus)

                flux_pressure_F1(i,j) = exp_sigma*this%K*0.5_dp*(mu_plus + mu_minus)


            end do
        end do




    end subroutine compute_pressure_flux_F1


    subroutine compute_pressure_flux_F2(this,t,prims_plus_y,prims_minus_y,flux_pressure_F2)
        implicit none
        class(euler), intent(inout) :: this
        real(dp), intent(in) :: t
        real(dp), intent(in) :: prims_plus_y(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz,this%Nvar), prims_minus_y(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz,this%Nvar)
        real(dp), intent(out) :: flux_pressure_F2(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz)
        real(dp) :: mu_plus, mu_minus
        real(dp) :: exp_sigma
        integer :: i,j

        exp_sigma = 0.0_dp*exp((1.0_dp-this%sigma)*t) +1.0_dp

        do j = 1-Ngz, Ny+Ngz
            do i = 1-Ngz, Nx+Ngz 

                mu_plus = prims_plus_y(i,j,1)
                mu_minus = prims_minus_y(i,j,1)

                
                ! flux_pressure_F2(i,j) = exp((1.0_dp - this%sigma)*t)*this%K*0.5_dp*(mu_plus + mu_minus)

                flux_pressure_F2(i,j) = exp_sigma*this%K*0.5_dp*(mu_plus + mu_minus)


            end do
        end do




    end subroutine compute_pressure_flux_F2



    !########################################################
    !# Compute Sources
    !########################################################

    subroutine compute_sources(this,t,prims,sources)
        implicit none
        class(euler), intent(inout) :: this
        ! type(grid), intent(in) :: cgrid
        real(dp), intent(in) :: t
        real(dp), intent(in) :: prims(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz,this%Nvar)
        real(dp), intent(out) :: sources(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz,this%Nvar)
        real(dp) :: mu, u2, u3
        real(dp) :: X, Y, D, C, delta, C4, D4, C2, D2, delta2 ! Coordinate expressions
        real(dp) :: Gamma2 ! Lorentz factor
        real(dp) :: h_22, h_23, h_33 ! Covariant components of 3-metric
        real(dp) :: T_02, T_03 ! Contravariant components
        real(dp) :: exp_sigma
        integer :: i, j

        exp_sigma = 0.0_dp*exp((1.0_dp-this%sigma)*t) +1.0_dp

        do j = 1-Ngz, Ny+Ngz
            do i = 1-Ngz, Nx+Ngz

                mu = prims(i,j,1)
                u2 = prims(i,j,2)
                u3 = prims(i,j,3)


                ! Define X,Y coordinate expressions
                X = this%X_Centre(i,j)
                Y = this%Y_Centre(i,j)
                delta = 1.0_dp + X*X + Y*Y
                C = sqrt(1.0_dp + X*X)
                D = sqrt(1.0_dp + Y*Y)
                C2 = C*C
                D2 = D*D
                delta2 = delta*delta
                C4 = C*C*C*C
                D4 = D*D*D*D

                ! Metric covariant components 
                h_22 = R**(2)*(D*D*C4)/(delta*delta)
                h_23 = R**(2)*(-X*Y*C*C*D*D)/(delta*delta)
                h_33 = R**(2)*(C*C*D4)/(delta*delta)

                ! Compute Lorentz Factor
                Gamma2 = 1.0_dp/(1.0_dp - (h_22*u2*u2 + 2.0_dp*h_23*u2*u3 + h_33*u3*u3))

                ! Compute stress-energy components
                T_02 = Gamma2*(1.0_dp + this%K)*u2*mu

                T_03 = Gamma2*(1.0_dp + this%K)*u3*mu

                ! Compute source terms

                sources(i,j,1) = 3.0_dp*this%K*(1.0_dp + this%K)*this%sigma*(Gamma2 - 1.0_dp)*mu &
                                - (this%sigma*R**(2)*C2*D2*(u2*u2*C2 - 2.0_dp*u2*u3*X*Y &
                                + u3*u3*D2)*Gamma2*(this%K+1.0_dp)*mu)/(delta2)


                sources(i,j,2) = (3.0_dp*this%K - 1.0_dp)*this%sigma*T_02 &
                                + (2.0_dp*exp_sigma*Y*(-u2*u2*X*Y + u2*u3*D2)*Gamma2*(this%K +1.0_dp)*mu) &
                                /(delta)

                sources(i,j,3) = (3.0_dp*this%K -1.0_dp)*this%sigma*T_03 &
                                + (2.0_dp*exp_sigma*X*(-u3*u3*X*Y + u2*u3*C2)*Gamma2*(this%K +1.0_dp)*mu) &
                                /(delta)

                
            end do
        end do

    end subroutine compute_sources


    !########################################################
    !# Compute Entropy
    !########################################################

    subroutine euler_compute_entropy(this,cgrid,cons)
        implicit none
        class(euler), intent(inout) :: this
        type(grid), intent(in) :: cgrid
        real(dp), intent(in) :: cons(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz,this%Nvar)
        real(dp) :: prims(1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz,this%Nvar)
        real(dp) :: mu, u2, u3, Gamma2
        real(dp) :: X, Y, C, D, delta, C4, D4, delta3
        real(dp) :: h_22, h_23, h_33, det_h
        integer :: i, j

        call conserved_to_primitive(this,0,cons,prims)

        do j = 1, Ny
            do i = 1, Nx

                mu = prims(i,j,1)
                u2 = prims(i,j,2)
                u3 = prims(i,j,3)


                ! Define X,Y coordinate expressions
                X = this%X_Centre(i,j)
                Y = this%Y_Centre(i,j)
                delta = 1.0_dp + X*X + Y*Y
                C = sqrt(1.0_dp + X*X)
                D = sqrt(1.0_dp + Y*Y)
                C4 = C*C*C*C
                D4 = D*D*D*D
                delta3 = delta*delta*delta

                ! Metric covariant components 
                h_22 = R**(2)*(D*D*C4)/(delta*delta)
                h_23 = R**(2)*(-X*Y*C*C*D*D)/(delta*delta)
                h_33 = R**(2)*(C*C*D4)/(delta*delta)

                ! Compute Lorentz Factor
                Gamma2 = 1.0_dp/(1.0_dp - (h_22*u2*u2 + 2.0_dp*h_23*u2*u3 + h_33*u3*u3))

                ! Metric determinant
                ! det_h = R**(4)*(C4*D4)/(delta3)

                ! Compute the entropy
                this%entropy(i,j) = -sqrt(Gamma2)*mu**(1.0_dp/(1.0_dp + this%K)) ! Not including determinant here...

            end do
        end do


    end subroutine euler_compute_entropy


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
        integer :: Nvar !, Nx, Ny, Ngz, i, j
        real(dp) :: dx, dy
        real(dp) :: det_h(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz)
        real(dp) :: hup_22(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
                    hup_23(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
                    hup_33(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz)
        real(dp) :: char_speed_x(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz)
        real(dp) :: char_speed_y(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz)

        ! Primitive and Conservative Arrays
        real(dp) :: prims(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,this%Nvar)
        !real(dp) :: cons(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,this%Nvar)

        ! Linear Reconstructions
        real(dp) :: prims_minus_x(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,this%Nvar)
        real(dp) :: prims_plus_x(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,this%Nvar)
        real(dp) :: prims_minus_y(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,this%Nvar)
        real(dp) :: prims_plus_y(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,this%Nvar)
        real(dp) :: cons_minus_x(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,this%Nvar)
        real(dp) :: cons_plus_x(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,this%Nvar)
        real(dp) :: cons_minus_y(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,this%Nvar)
        real(dp) :: cons_plus_y(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,this%Nvar)


        ! Fluxes (F1 =  x-direction, F2 = y-direction)
        real(dp) :: flux_F1(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,this%Nvar), &
                    flux_F2(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,this%Nvar)
        real(dp) :: flux_F1_plus(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,this%Nvar), &
                    flux_F1_minus(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,this%Nvar)
        real(dp) :: flux_F2_plus(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,this%Nvar), &
                    flux_F2_minus(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,this%Nvar)
        real(dp) :: flux_pressure_F1(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz), &
                    flux_pressure_F2(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz)

        ! Sources
        real(dp) :: sources(1-cgrid%Ngz:cgrid%Nx+cgrid%Ngz,1-cgrid%Ngz:cgrid%Ny+cgrid%Ngz,this%Nvar)



        Ngz = cgrid%Ngz
        Nx = cgrid%Nx
        dx = cgrid%dx
        Ny = cgrid%Ny
        dy = cgrid%dy
        Nvar = this%Nvar
        
        ! Initialise time derivative
        dudt(:,:,:) = 0.0_dp

        !#-------------------------------------------------
        !# Compute the determinant and metric components
        !#-------------------------------------------------

        ! Integer powers
        det_h = R**(4)*(1.0_dp + this%X_Centre*this%X_Centre)**(2)&
                                *(1.0_dp + this%Y_Centre*this%Y_Centre)**(2)/&
                                ((1.0_dp + this%X_Centre*this%X_Centre + this%Y_Centre*this%Y_Centre)**(3))

        call compute_metric_contravariant(this,hup_22,hup_23,hup_33)


        !#-------------------------------------------------
        !# Reconstruct Conserved Variables First
        !#------------------------------------------------

        ! call WENO5_reconstruct(Nvar,cgrid,u,cons_plus_x,cons_minus_x,cons_plus_y,cons_minus_y)

        ! ! Obtain reconstructed primitive variables
        ! call conserved_to_primitive(this,1,cons_plus_x,prims_plus_x)
        ! call conserved_to_primitive(this,1,cons_minus_x,prims_minus_x)
        ! call conserved_to_primitive(this,2,cons_plus_y,prims_plus_y)
        ! call conserved_to_primitive(this,2,cons_minus_y,prims_minus_y)

        ! ! Primitives at Cell-Centres
        ! call conserved_to_primitive(this,1,u,prims)



        !#---------------------------------------
        !# Reconstruct Primitives First
        !#---------------------------------------
        call conserved_to_primitive(this,0,u,prims)

        ! call linear_reconstruct(Nvar,cgrid,prims,prims_plus_x,prims_minus_x,prims_plus_y,prims_minus_y)
        call WENO5_reconstruct(Nvar,cgrid,prims,prims_plus_x,prims_minus_x,prims_plus_y,prims_minus_y)


        ! Obtain reconstructed conservative variables
        call primitive_to_conserved(this,1,prims_plus_x,cons_plus_x)
        call primitive_to_conserved(this,1,prims_minus_x,cons_minus_x)
        call primitive_to_conserved(this,2,prims_plus_y,cons_plus_y)
        call primitive_to_conserved(this,2,prims_minus_y,cons_minus_y)


        !#---------------------------------------
        !# Compute characteristic speeds
        !#---------------------------------------

        call compute_characteristic_speeds_xi(this,t,prims_plus_x,prims_minus_x,char_speed_x)

        call compute_characteristic_speeds_eta(this,t,prims_plus_y,prims_minus_y,char_speed_y)


        !#---------------------------------------
        !# Compute Source Terms
        !#---------------------------------------

        call compute_sources(this,t,prims,sources)


        !#---------------------------------------
        !# Compute Entropy
        !#---------------------------------------
        ! call compute_entropy(this,cgrid,prims)
        
        !#---------------------------------------
        !# Construct Fluxes
        !#---------------------------------------

        !!! Compute "velocity fluxes"

        call compute_flux_F1(this,t,prims_plus_x,prims_minus_x,flux_F1_plus,flux_F1_minus)

        call compute_flux_F2(this,t,prims_plus_y,prims_minus_y,flux_F2_plus,flux_F2_minus)

        
        call local_lax_friedrichs(cgrid,3,flux_F1_plus,flux_F1_minus,cons_plus_x,cons_minus_x,char_speed_x,flux_F1)
        call local_lax_friedrichs(cgrid,3,flux_F2_plus,flux_F2_minus,cons_plus_y,cons_minus_y,char_speed_y,flux_F2)


        !!! Compute "pressure fluxes"

        call compute_pressure_flux_F1(this,t,prims_plus_x,prims_minus_x,flux_pressure_F1)
        call compute_pressure_flux_F2(this,t,prims_plus_y,prims_minus_y,flux_pressure_F2)


        !#---------------------------------------
        !# Compute time derivatives
        !#---------------------------------------

        ! T^{00} Evolution
        dudt(1:Nx,1:Ny,1) = - 1.0_dp/(dx*sqrt(det_h(1:Nx,1:Ny)))*(flux_F1(1:Nx,1:Ny,1) - flux_F1(0:Nx-1,1:Ny,1)) &
                                - 1.0_dp/(dy*sqrt(det_h(1:Nx,1:Ny)))*(flux_F2(1:Nx,1:Ny,1) - flux_F2(1:Nx,0:Ny-1,1)) &
                                + sources(1:Nx,1:Ny,1)  

                                                                
        ! T^{02} Evolution
        dudt(1:Nx,1:Ny,2) = - 1.0_dp/(dx*sqrt(det_h(1:Nx,1:Ny)))*(flux_F1(1:Nx,1:Ny,2) - flux_F1(0:Nx-1,1:Ny,2)) &
                                - 1.0_dp/(dy*sqrt(det_h(1:Nx,1:Ny)))*(flux_F2(1:Nx,1:Ny,2) - flux_F2(1:Nx,0:Ny-1,2)) &
                                -1.0_dp/(dx)*hup_22(1:Nx,1:Ny)*(flux_pressure_F1(1:Nx,1:Ny) - flux_pressure_F1(0:Nx-1,1:Ny)) &
                                -1.0_dp/(dy)*hup_23(1:Nx,1:Ny)*(flux_pressure_F2(1:Nx,1:Ny) - flux_pressure_F2(1:Nx,0:Ny-1)) &
                                + sources(1:Nx,1:Ny,2)  
                                
                                
        ! T^{03} Evolution
        dudt(1:Nx,1:Ny,3) = - 1.0_dp/(dx*sqrt(det_h(1:Nx,1:Ny)))*(flux_F1(1:Nx,1:Ny,3) - flux_F1(0:Nx-1,1:Ny,3)) &
                                - 1.0_dp/(dy*sqrt(det_h(1:Nx,1:Ny)))*(flux_F2(1:Nx,1:Ny,3) - flux_F2(1:Nx,0:Ny-1,3)) &
                                -1.0_dp/(dx)*hup_23(1:Nx,1:Ny)*(flux_pressure_F1(1:Nx,1:Ny) - flux_pressure_F1(0:Nx-1,1:Ny)) &
                                -1.0_dp/(dy)*hup_33(1:Nx,1:Ny)*(flux_pressure_F2(1:Nx,1:Ny) - flux_pressure_F2(1:Nx,0:Ny-1)) &
                                + sources(1:Nx,1:Ny,3)   

            
    end subroutine euler_compute_rhs



end module euler_mod