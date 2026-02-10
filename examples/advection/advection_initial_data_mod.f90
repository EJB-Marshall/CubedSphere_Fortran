module advection_initial_data_mod
    use real_type_mod, only: dp
    use read_parameters_mod
    use patch_mod
    implicit none

    contains


    function sphere_dist(theta1,phi1,theta2,phi2) result(output)
        implicit none
        real(dp) :: theta1, phi1, theta2, phi2, output
        real(dp) :: x1, y1, z1, x2, y2, z2, alpha, tmp

        ! thetadiff = abs(theta1-theta2)

        ! output = acos(sin(phi1)*sin(phi2) + cos(phi1)*cos(thetadiff))

        x1 = sin(theta1)*cos(phi1)
        y1 = sin(theta1)*sin(phi1)
        z1 = cos(theta1)

        x2 = sin(theta2)*cos(phi2)
        y2 = sin(theta2)*sin(phi2)
        z2 = cos(theta2)
        

        if ((abs(x1-x2) + abs(y1-y2) + abs(z1-z2)) <= 1.0e-12_dp) then
            alpha = 0.d0
        else
            tmp = (x1*x2) + (y1*y2) + (z1*z2)
            alpha = dacos( tmp )
        endif

        output = abs(alpha)

    end function

    ! Function to initialise cosine bell initial data

    subroutine initialise_advection_data(patches)
        implicit none
        type(patch) :: patches(6)
        real(dp) :: det_g, dist, theta, phi, theta0, phi0, R
        integer :: p, i, j
        real(dp), parameter :: pi = acos(-1.0_dp)


        ! Cosine Bell Parameters
        ! Recall, we are use the physics conventions (Phi = Longitude, Theta = Latitude)
        ! theta = 0 is NORTH POLE, theta = pi is SOUTH POLE
        phi0 = 0.0_dp*pi/2.0_dp        ! phi value
        theta0 = pi/2.0_dp         ! Equator (halfway between poles)
        R = pi/9.0_dp             ! Radius in radians 



        do p  = 1,6
            do j = 1-Ngz,Ny+Ngz
                do i = 1-Ngz,Nx+Ngz
                

                    theta = patches(p)%cgrid%coordinates_theta(i,j)
                    phi = patches(p)%cgrid%coordinates_phi(i,j)

                    dist = sphere_dist(theta,phi,theta0,phi0)

                    ! det_g = 1.0_dp/(1/(cos(patches(p)%cgrid%coordinates_x(i,j))**(2.0_dp)) + tan(patches(p)%cgrid%coordinates_y(i,j))**(2.0_dp))**(3.0_dp)&
                    ! *(1.0_dp/(cos(patches(p)%cgrid%coordinates_x(i,j))**(4.0_dp)))*(1.0_dp/(cos(patches(p)%cgrid%coordinates_y(i,j))**(4.0_dp)))


                    det_g = 1.0_dp*(1+tan(patches(p)%cgrid%coordinates_x(i,j))**(2.0_dp))**(2.0_dp)&
                            *(1+tan(patches(p)%cgrid%coordinates_y(i,j))**(2.0_dp))**(2.0_dp)/&
                            ((1+tan(patches(p)%cgrid%coordinates_x(i,j))**(2.0_dp)+tan(patches(p)%cgrid%coordinates_y(i,j))**(2.0_dp))**(3.0_dp))
                    


                    if (dist <= R) then
                        ! patches(p)%tl_current%soln(i,j,:) = 0.5_dp*(1.0_dp + cos(pi*dist/R))*sqrt(det_g)
                        patches(p)%tl_current%soln(i,j,:) = 0.5_dp*(1.0_dp + cos(pi*dist/R))
                    else 
                        patches(p)%tl_current%soln(i,j,:) = 0.0_dp
                    end if

                    ! patches(p)%tl_current%soln(i,j,:) = 1.0_dp

                end do
            end do
        end do



    end subroutine



end module advection_initial_data_mod