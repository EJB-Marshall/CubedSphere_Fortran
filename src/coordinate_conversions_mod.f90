module coordinate_conversions_mod
    use real_type_mod, only: dp
    use read_parameters_mod, only: R
    use grid_mod                                                  
    use patch_mod
    implicit none

    contains

    !###############################################################
    !# Convert Computational to Spherical Coordinates
    !##############################################################
    subroutine convert_comp_to_sphere(grid_num,xc,yc,xp,yp)
        implicit none
        integer, intent(in) :: grid_num ! The patch whose computational coordinates we are converting from
        real(dp), intent(in) :: xc, yc  ! Computational coordinates
        real(dp), intent(out) :: xp, yp ! Spherical coordinates, xp = theta, yp = phi (using physics conventions!)
        real(dp) :: xcart, ycart, zcart
        real(dp) :: X,Y, rho, D
        real(dp), parameter :: pi = acos(-1.0_dp)


        !!! First, we convert to cartesian coordinates using the transformations in Ronchi et al. 
        !!! "The ‘‘Cubed Sphere’’: A New Method for the Solution 
        !!! of Partial Differential Equations in Spherical Geometry", 1996.
        !!! X, Y are auxiliary variables from pg 96 of that paper
        !!! D := sqrt(1 + X^2 + Y^2)

        X = tan(xc)
        Y = tan(yc)
        D = sqrt(1.0_dp + X**(2.0_dp) + Y**(2.0_dp))

        ! Initialise variables
        xcart = 0.0_dp
        ycart = 0.0_dp
        zcart = 0.0_dp
 
        select case(grid_num)
                    
            case(1)
                xcart = R/D
                ycart = R*X/D
                zcart = R*Y/D

            case(2)
                xcart = -R*X/D
                ycart = R/D
                zcart = R*Y/D

            case(3)
                xcart = -R/D
                ycart = -R*X/D
                zcart = R*Y/D

            case(4)
                xcart = R*X/D
                ycart = -R/D
                zcart = R*Y/D

            case(5)
                xcart = -R*Y/D
                ycart = R*X/D
                zcart = R/D

            case(6)
                xcart = R*Y/D
                ycart = R*X/D
                zcart = -R/D

        end select


        ! Convert to Spherical Coordinates
        rho = sqrt(xcart**(2.0_dp) + ycart**(2.0_dp) + zcart**(2.0_dp))

        xp = acos(zcart/rho) !Theta coordinate 

        if (abs(rho-R)>1e-13_dp) then
            print *, "Computed and assigned radius disagree!"
            print *, abs(rho-R)
            print *, "Closing simulation..."

            stop

        end if

        ! This shifts the result from (-\pi,pi] to [0,2*pi) which is standard for spherical coordinates.
        ! if (xp < 0.0_dp) then
        !     xp = xp + 2.0_dp * pi
        ! end if


        yp = atan2(ycart, xcart) !Phi Coordinate. Note that atan outputs from (-\pi,pi]
        
        

    end subroutine convert_comp_to_sphere






    !###############################################################
    !# Convert Spherical to Computational Coordinates
    !##############################################################
    subroutine convert_sphere_to_comp(grid_num,xp,yp,xc,yc)
        implicit none
        integer, intent(in) :: grid_num ! The patch whose computational coordinates we are converting to
        real(dp), intent(in) :: xp, yp ! Spherical coordinates.  xp := theta, yp := phi
        real(dp), intent(out) :: xc, yc ! Computational coordinates
        real(dp) :: xcart, ycart, zcart, X, Y

        ! Physics conventions: theta is polar angle and phi is azimuthal angle
        xcart = R*sin(xp)*cos(yp)
        ycart = R*sin(xp)*sin(yp)
        zcart = R*cos(xp)

        ! Initialise variables
        X = 0.0_dp
        Y = 0.0_dp

        select case(grid_num)
                    
            case(1)
                X = ycart/xcart
                Y = zcart/xcart

            case(2)
                X = -xcart/ycart
                Y = zcart/ycart

            case(3)
                X = ycart/xcart
                Y = -zcart/xcart

            case(4)
                X = -xcart/ycart
                Y = -zcart/ycart

            case(5)
                X = ycart/zcart
                Y = -xcart/zcart

            case(6)
                X = -ycart/zcart
                Y = -xcart/zcart

        end select

        xc = atan(X) ! xc := xi in the notation of Ronchi et al
        yc = atan(Y) ! yc := eta "                            "


    end subroutine convert_sphere_to_comp


    !###############################################################
    !# Convert Computational to Cartesian Coordinates
    !##############################################################
    subroutine convert_comp_to_cart(grid_num,xc,yc,xcart, ycart, zcart)
        implicit none
        integer, intent(in) :: grid_num ! The patch whose computational coordinates we are converting from
        real(dp), intent(in) :: xc, yc  ! Computational coordinates
        real(dp), intent(out) :: xcart, ycart, zcart ! Cartesian coordinates
        real(dp) :: X,Y, D


        !!! First, we convert to cartesian coordinates using the transformations in Ronchi et al. 
        !!! "The ‘‘Cubed Sphere’’: A New Method for the Solution 
        !!! of Partial Differential Equations in Spherical Geometry", 1996.
        !!! X, Y are auxiliary variables from pg 96 of that paper
        !!! D := sqrt(1 + X^2 + Y^2)

        X = tan(xc)
        Y = tan(yc)
        D = sqrt(1.0_dp + X**(2.0_dp) + Y**(2.0_dp))

        ! Initialise variables
        xcart = 0.0_dp
        ycart = 0.0_dp
        zcart = 0.0_dp
 
        select case(grid_num)
                    
            case(1)
                xcart = R/D
                ycart = R*X/D
                zcart = R*Y/D

            case(2)
                xcart = -R*X/D
                ycart = R/D
                zcart = R*Y/D

            case(3)
                xcart = -R/D
                ycart = -R*X/D
                zcart = R*Y/D

            case(4)
                xcart = R*X/D
                ycart = -R/D
                zcart = R*Y/D

            case(5)
                xcart = -R*Y/D
                ycart = R*X/D
                zcart = R/D

            case(6)
                xcart = R*Y/D
                ycart = R*X/D
                zcart = -R/D

        end select
        
        

    end subroutine convert_comp_to_cart

end module coordinate_conversions_mod