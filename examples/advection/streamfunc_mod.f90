module streamfunc_mod
    use real_type_mod, only: dp
    use coordinate_conversions_mod, only: convert_comp_to_sphere
    implicit none

    contains

    function streamfunc(grid_num,xc,yc) result(output)
        implicit none
        integer :: grid_num
        real(dp) :: xc, yc, xp, yp, alpha, output
        real(dp), parameter :: pi = acos(-1.0_dp)

        !#---------------------------------------------
        !# Streamfunction from Rossmanith 2006
        !#---------------------------------------------

        alpha = 3.0_dp*pi/4.0_dp !Angle of rotation w.r.t equatorial plane

        call convert_comp_to_sphere(grid_num,xc,yc,xp,yp)

        ! output = 2.0_dp*pi*(cos(alpha)*sin(yp) - sin(alpha)*cos(xp-(pi/4.d0))*cos(yp))

        output = 2.0_dp*pi*(cos(alpha)*sin(pi/2.0_dp - xp) - sin(alpha)*cos(yp - pi/2.0_dp)*cos(pi/2.0_dp - xp))

        ! output = 2.0_dp * pi * ( &
        !      cos(alpha) * cos(yp) - &
        !      sin(alpha) * cos(xp - pi/2.0_dp) * sin(yp) &
        !      )


    end function streamfunc

end module streamfunc_mod