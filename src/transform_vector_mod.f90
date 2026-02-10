module transform_vector_mod
    use real_type_mod, only: dp
    use grid_mod
    use patch_mod
    use read_parameters_mod
    implicit none


    contains


    subroutine trans_vec(p_num,cgrid,v1,v2,v1_new,v2_new)
        implicit none
        integer, intent(in) :: p_num
        type(grid), intent(in) :: cgrid
        real(dp), intent(in) :: v1(1-Ngz:Nx+Ngz,1-Ngz:Nx+Ngz,1), v2(1-Ngz:Nx+Ngz,1-Ngz:Nx+Ngz,1)
        real(dp), intent(out) :: v1_new(1-Ngz:Nx+Ngz,1-Ngz:Nx+Ngz,1), v2_new(1-Ngz:Nx+Ngz,1-Ngz:Nx+Ngz,1)
        real(dp) :: Jac(2,2) !Jacobian
        real(dp) :: xc, yc ! Computational coordinates
        real(dp) :: X,Y,C,D, delta, gamma
        integer :: i,j 

        ! Initialise Jacobian 
        Jac = 0.0_dp


        do i = 1-Ngz,Nx+Ngz
            do j = 1-Ngz, Ny+Ngz

                xc = cgrid%coordinates_x(i,j)
                yc = cgrid%coordinates_y(i,j)
                X = tan(xc)
                Y = tan(yc)
                delta = 1.0_dp + X**(2.0_dp) + Y**(2.0_dp)
                C = sqrt(1+ X**(2.0_dp))
                D = sqrt(1+ Y**(2.0_dp))
                gamma = 1.0_dp/(X*X+Y*Y)

                ! if (0<p_num .and. p_num<5) then
                !     ! Equator Patches
                !     ! Jac(1,1) =  C*D/sqrt(delta) 
                !     ! Jac(1,2) = 0.0_dp
                !     ! Jac(2,1) = X*Y/sqrt(delta)
                !     ! Jac(2,2) = -1.0_dp


                !     Jac(1,1) =  0.0_dp 
                !     Jac(1,2) = 1.0_dp
                !     Jac(2,1) = delta/(C*D**(2.0_dp))
                !     Jac(2,2) = X*Y/(D**(2.0_dp))

                if (p_num == 1) then
                    ! Equator Patches
                    ! Jac(1,1) =  C*D/sqrt(delta) 
                    ! Jac(1,2) = 0.0_dp
                    ! Jac(2,1) = X*Y/sqrt(delta)
                    ! Jac(2,2) = -1.0_dp


                    Jac(1,1) =  0.0_dp 
                    Jac(1,2) = 1.0_dp
                    Jac(2,1) = -delta/(C*D**(2.0_dp))
                    Jac(2,2) = X*Y/(D**(2.0_dp))

                elseif (p_num == 2) then
                    ! Equator Patches
                    ! Jac(1,1) =  C*D/sqrt(delta) 
                    ! Jac(1,2) = 0.0_dp
                    ! Jac(2,1) = X*Y/sqrt(delta)
                    ! Jac(2,2) = -1.0_dp


                    Jac(1,1) =  0.0_dp 
                    Jac(1,2) = 1.0_dp
                    Jac(2,1) = -delta/(C*D**(2.0_dp))
                    Jac(2,2) = X*Y/(D**(2.0_dp))

                elseif (p_num == 3) then
                    ! Equator Patches
                    ! Jac(1,1) =  C*D/sqrt(delta) 
                    ! Jac(1,2) = 0.0_dp
                    ! Jac(2,1) = X*Y/sqrt(delta)
                    ! Jac(2,2) = -1.0_dp


                    Jac(1,1) =  0.0_dp 
                    Jac(1,2) = 1.0_dp
                    Jac(2,1) = -delta/(C*D**(2.0_dp))
                    Jac(2,2) = X*Y/(D**(2.0_dp))

                elseif (p_num == 4) then
                    ! Equator Patches
                    ! Jac(1,1) =  C*D/sqrt(delta) 
                    ! Jac(1,2) = 0.0_dp
                    ! Jac(2,1) = X*Y/sqrt(delta)
                    ! Jac(2,2) = -1.0_dp


                    Jac(1,1) =  0.0_dp 
                    Jac(1,2) = 1.0_dp
                    Jac(2,1) = -delta/(C*D**(2.0_dp))
                    Jac(2,2) = X*Y/(D**(2.0_dp))

            !     elseif (p_num == 5) then
            !     ! North Pole - Smooth and Non-singular
            !     if (abs(X) < 1.0e-12_dp .and. abs(Y) < 1.0e-12_dp) then
            !         Jac(1,1) = 1.0_dp; Jac(1,2) = 0.0_dp
            !         Jac(2,1) = 0.0_dp; Jac(2,2) = 1.0_dp
            !     else
            !         ! The factor sqrt(X^2 + Y^2) in the denominator is cancelled 
            !         ! out by the velocity components themselves if handled correctly,
            !         ! but for a direct Spherical -> Gnomic Jacobian:
            !         Jac(1,1) = (X * delta) / (C**2 * sqrt(X**2 + Y**2))
            !         Jac(1,2) = -Y / C**2
            !         Jac(2,1) = (Y * delta) / (D**2 * sqrt(X**2 + Y**2))
            !         Jac(2,2) = X / D**2
            !     end if

            ! elseif (p_num == 6) then
            !     ! South Pole - Note the orientation shifts
            !     if (abs(X) < 1.0e-12_dp .and. abs(Y) < 1.0e-12_dp) then
            !         Jac(1,1) = 1.0_dp; Jac(1,2) = 0.0_dp
            !         Jac(2,1) = 0.0_dp; Jac(2,2) = -1.0_dp
            !     else
            !         Jac(1,1) = -(X * delta) / (C**2 * sqrt(X**2 + Y**2))
            !         Jac(1,2) =  Y / C**2
            !         Jac(2,1) = -(Y * delta) / (D**2 * sqrt(X**2 + Y**2))
            !         Jac(2,2) = -X / D**2
            !     end if


                elseif (p_num == 5) then
                    ! North Pole
                    if (abs(xc) < 1.0e-12_dp .and. abs(yc) < 1.0e-12_dp) then
                        Jac(1,1) = 1.0_dp
                        Jac(1,2) = 0.0_dp
                        Jac(2,1) = 0.0_dp
                        Jac(2,2) = 1.0_dp

                        ! Jac(1,1) = 0.0_dp
                        ! Jac(1,2) = 1.0_dp
                        ! Jac(2,1) = 1.0_dp
                        ! Jac(2,2) = 0.0_dp
                    else 
                        ! Jac(1,1) = -D*Y/sqrt(delta)
                        ! Jac(1,2) = D*X
                        ! Jac(2,1) = C*X/sqrt(delta)
                        ! Jac(2,2) = C*Y
                        ! Jac = Jac*(1.0_dp/sqrt(delta-1.0_dp))


                        Jac(1,1) = abs(X)*delta*sqrt(gamma)/(C**(2.0_dp))
                        Jac(1,2) = -Y/(C**(2.0_dp))
                        Jac(2,1) = Y*delta/(D**(2.0_dp))*sqrt(gamma)
                        Jac(2,2) = abs(X)/D**(2.0_dp)
                    end if

                elseif (p_num == 6) then
                    ! South Pole
                    if (abs(xc) < 1.0e-12_dp .and. abs(yc) < 1.0e-12_dp) then
                        Jac(1,1) = 1.0_dp
                        Jac(1,2) = 0.0_dp
                        Jac(2,1) = 0.0_dp
                        Jac(2,2) = 1.0_dp

                        ! Jac(1,1) = 0.0_dp
                        ! Jac(1,2) = 1.0_dp
                        ! Jac(2,1) = 1.0_dp
                        ! Jac(2,2) = 0.0_dp


                    else 
                        ! Jac(1,1) = D*Y/sqrt(delta)
                        ! Jac(1,2) = -D*X
                        ! Jac(2,1) = -C*X/sqrt(delta)
                        ! Jac(2,2) = -C*Y
                        ! Jac = Jac*(1.0_dp/sqrt(delta-1.0_dp))


                        Jac(1,1) = abs(X)*delta*sqrt(gamma)/(C**(2.0_dp))
                        Jac(1,2) = Y/(C**(2.0_dp))
                        Jac(2,1) = Y*delta/(D**(2.0_dp))*sqrt(gamma)
                        Jac(2,2) = abs(X)/D**(2.0_dp)

                    end if

                end if

                ! det = Jac(1,1)*Jac(2,2) - Jac(1,2)*Jac(2,1)
                ! v1_new(i,j,1) = (1.0_dp/det) * (  Jac(2,2)*v1(i,j,1) - Jac(1,2)*v2(i,j,1) )
                ! v2_new(i,j,1) = (1.0_dp/det) * ( -Jac(2,1)*v1(i,j,1) + Jac(1,1)*v2(i,j,1) )

                v1_new(i,j,1) = Jac(1,1)*v1(i,j,1) + Jac(1,2)*v2(i,j,1)
                v2_new(i,j,1) = Jac(2,1)*v1(i,j,1) + Jac(2,2)*v2(i,j,1)

                ! if (p_num == 1 .and. i == Nx/2 .and. j == Ny/2) then
                !     print*, 'Patch 1 diagnostics at i,j=', i, j
                !     print*, 'xc, yc =', xc, yc
                !     print*, 'Input: v1, v2 =', v1(i,j,1), v2(i,j,1)
                !     print*, 'Output: v1_new, v2_new =', v1_new(i,j,1), v2_new(i,j,1)
                !     print*, 'Jacobian:', Jac(1,1), Jac(1,2), Jac(2,1), Jac(2,2)
                ! endif


            end do
        end do

    end subroutine trans_vec


end module transform_vector_mod