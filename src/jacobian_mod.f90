module jacobian_mod
    use real_type_mod, only: dp
    use coordinate_conversions_mod
    use patch_mod
    use read_parameters_mod, only: Nx, Ngz, Ny


    implicit none


    contains

    !###########################################################
    !# Apply Jacobian to Vectors at ghost cells
    !###########################################################

    !NB: This routine currently only works for contravariant vectors!

    subroutine transform_vectors(patches, soln_array)
        implicit none
        type(patch), intent(in) :: patches(6)
        real(dp), intent(inout) :: soln_array(6,1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz,patches(1)%system%Nvar)
        real(dp) :: soln_copy(6,1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz,patches(1)%system%Nvar)
        integer :: i,j, p, k, Nvec
        integer, allocatable :: Nvec_start(:)


        soln_copy = soln_array

        Nvec = patches(1)%system%Nvec
        allocate(Nvec_start(Nvec))
        Nvec_start = patches(1)%system%Nvec_start

        !#########################
        !# Left Boundary
        !########################

        do p = 1,6
            do i = 1, Ngz
                do j = 1, Ny
                    do k = 1, Nvec
                    
                        soln_array(p,1-i,j,Nvec_start(k)) = patches(p)%Jacobian_W(i,j,1,1)*soln_copy(p,1-i,j,Nvec_start(k)) &
                                                                + patches(p)%Jacobian_W(i,j,1,2)*soln_copy(p,1-i,j,Nvec_start(k)+1)


                        soln_array(p,1-i,j,Nvec_start(k)+1) = patches(p)%Jacobian_W(i,j,2,1)*soln_copy(p,1-i,j,Nvec_start(k)) &
                                                                + patches(p)%Jacobian_W(i,j,2,2)*soln_copy(p,1-i,j,Nvec_start(k)+1)
                
                    end do
                end do
            end do
        end do


        !#########################
        !# Right Boundary
        !########################


        do p = 1,6
            do i = 1, Ngz
                do j = 1, Ny
                    do k = 1, Nvec
                    
                        soln_array(p,Nx+i,j,Nvec_start(k)) = patches(p)%Jacobian_E(i,j,1,1)*soln_copy(p,Nx+i,j,Nvec_start(k)) &
                                                                + patches(p)%Jacobian_E(i,j,1,2)*soln_copy(p,Nx+i,j,Nvec_start(k)+1)


                        soln_array(p,Nx+i,j,Nvec_start(k)+1) = patches(p)%Jacobian_E(i,j,2,1)*soln_copy(p,Nx+i,j,Nvec_start(k)) &
                                                                + patches(p)%Jacobian_E(i,j,2,2)*soln_copy(p,Nx+i,j,Nvec_start(k)+1)
                
                    end do
                end do
            end do
        end do



        !#########################
        !# Top Boundary
        !########################

        do p = 1,6
            do j = 1, Ngz
                do i = 1, Nx
                    do k = 1, Nvec
                    
                        soln_array(p,i,Ny+j,Nvec_start(k)) = patches(p)%Jacobian_N(i,j,1,1)*soln_copy(p,i,Ny+j,Nvec_start(k)) &
                                                                + patches(p)%Jacobian_N(i,j,1,2)*soln_copy(p,i,Ny+j,Nvec_start(k)+1)


                        soln_array(p,i,Ny+j,Nvec_start(k)+1) = patches(p)%Jacobian_N(i,j,2,1)*soln_copy(p,i,Ny+j,Nvec_start(k)) &
                                                                + patches(p)%Jacobian_N(i,j,2,2)*soln_copy(p,i,Ny+j,Nvec_start(k)+1)
                
                    end do
                end do
            end do
        end do

        

        !#########################
        !# Bottom Boundary
        !########################

        do p = 1,6
            do j = 1, Ngz
                do i = 1, Nx
                    do k = 1, Nvec
                    
                        soln_array(p,i,1-j,Nvec_start(k)) = patches(p)%Jacobian_S(i,j,1,1)*soln_copy(p,i,1-j,Nvec_start(k)) &
                                                                + patches(p)%Jacobian_S(i,j,1,2)*soln_copy(p,i,1-j,Nvec_start(k)+1)


                        soln_array(p,i,1-j,Nvec_start(k)+1) = patches(p)%Jacobian_S(i,j,2,1)*soln_copy(p,i,1-j,Nvec_start(k)) &
                                                                + patches(p)%Jacobian_S(i,j,2,2)*soln_copy(p,i,1-j,Nvec_start(k)+1)
                
                    end do
                end do
            end do
        end do

        
    end subroutine transform_vectors


    !###########################################################
    !# Compute the Jacobian
    !###########################################################


    ! This routine computes the (inverse) Jacobian between computational 
    ! and spherical coordinates at a single point 
    subroutine compute_jacobian(p_num,dir,xp,yp,Jac)
        implicit none
        ! p_num: number of patch we are switching to/from
        ! dir: 0 for sphere to comp, 1 for comp to sphere
        ! xp, yp : theta and phi values at cell centre
        ! Jac(2,2): The Jacobian at a single point
        integer, intent(in) :: p_num, dir 
        real(dp), intent(in) :: xp, yp
        real(dp), intent(out) :: Jac(2,2)

        ! Auxiliary Variables
        real(dp) :: xc, yc !Computational variables (xi, eta)
        real(dp) :: X, Y ! X := tan(xi), Y: := tan(eta)
        real(dp) :: delta, C, D
        real(dp) :: det_tmp
        real(dp) :: Jac_inv(2,2)


        ! Convert phys coordinates to computational coordinates on the appropriate patch:
        call convert_sphere_to_comp(p_num,xp,yp,xc,yc)

        ! Compute auxiliary variables:

        X = tan(xc)
        Y = tan(yc)
        delta = 1.0_dp + X**(2.0_dp) + Y**(2.0_dp)
        C = sqrt(1.0_dp + X**(2.0_dp))
        D = sqrt(1.0_dp + Y**(2.0_dp))

        ! Compute Jacobian from spherical to computational:
        if ((p_num == 5 .or. p_num == 6) .and. (abs(xc).lt.1e-12_dp .and. abs(yc).lt.1e-12_dp)) then

            ! This statement handles the polar singularity
            ! It should *never* be used when exchanging boundary data (i.e. away from poles)
            ! however it may be necessary if later transforming vector data
            ! near the poles...

            ! Pretty sure it should be this one but this needs to be re-checked...
            Jac(1,1) = 0.0_dp
            Jac(1,2) = 1.0_dp
            Jac(2,1) = 1.0_dp
            Jac(2,2) = 0.0_dp

            ! Jac(1,1) = 1.0_dp
            ! Jac(1,2) = 0.0_dp
            ! Jac(2,1) = 0.0_dp
            ! Jac(2,2) = 1.0_dp

            

            

        elseif (1 <= p_num .and. p_num <= 4) then

            Jac(1,1) = 0.0_dp
            Jac(1,2) = 1.0_dp
            Jac(2,1) = -delta/(C*D**(2.0_dp))
            Jac(2,2) = X*Y/(D**(2.0_dp))


        elseif (p_num == 5) then

            Jac(1,1) = X*delta/(C**(2.0_dp)*sqrt(delta-1.0_dp))
            Jac(1,2) = -Y/(C**(2.0_dp))
            Jac(2,1) = Y*delta/(D**(2.0_dp)*sqrt(delta-1.0_dp))
            Jac(2,2) = X/(D**(2.0_dp))
            
        elseif (p_num == 6) then

            Jac(1,1) = -X*delta/(C**(2.0_dp)*sqrt(delta-1.0_dp))
            Jac(1,2) = Y/(C**(2.0_dp))
            Jac(2,1) = -Y*delta/(D**(2.0_dp)*sqrt(delta-1.0_dp))
            Jac(2,2) = -X/(D**(2.0_dp))

        end if


        ! Numerically compute inverse from computational to spherical if necessary:
        if (dir == 1) then

            det_tmp = Jac(1,1)*Jac(2,2) - Jac(1,2)*Jac(2,1)

            Jac_inv(1,1) = 1.0_dp/(det_tmp)*Jac(2,2)
            Jac_inv(1,2) = -1.0_dp/(det_tmp)*Jac(1,2)
            Jac_inv(2,1) = -1.0_dp/(det_tmp)*Jac(2,1)
            Jac_inv(2,2) = 1.0_dp/(det_tmp)*Jac(1,1)

            Jac = Jac_inv

        end if


    end subroutine compute_jacobian


    !###########################################################
    !# Initialise the Jacobian maps for ghost cells
    !###########################################################

    ! This subroutine constructs the Jacobian maps between patches
    ! by multiplying the Jacobian of the donor patch with the 
    ! inverse Jacobian of the recipient patch.

    ! Since we first interpolate in space using the donor patch weights,
    ! our solution is located at the physical coordinates of the recipient patches 
    ! ghost cells. This means we only need to access a patch's own physical coordinates
    ! and not the donor cells coordinates.
    subroutine compute_patch_jacobians(patches)
        implicit none
        type(patch), intent(inout) :: patches(6)
        integer :: i, j, p_num
        real(dp) :: xp, yp
        real(dp) :: Jac(2,2), Jac_inv(2,2)
        real(dp) :: Jac_prod(2,2)

        ! These arrays give the patch number of the neighbouring patch along each direction
        ! For example the north boundary of patch 1 is patch 5
        ! so patch_bdy_N(1) returns 5
        integer :: patch_bdy_N(6), patch_bdy_E(6), patch_bdy_S(6), patch_bdy_W(6)


        print *, "Computing jacobians for boundary transformations..."

        ! Fill in boundary arrays

        ! North 
        patch_bdy_N(1) = 5
        patch_bdy_N(2) = 5
        patch_bdy_N(3) = 5
        patch_bdy_N(4) = 5
        patch_bdy_N(5) = 3
        patch_bdy_N(6) = 1


        ! East
        patch_bdy_E(1) = 2
        patch_bdy_E(2) = 3
        patch_bdy_E(3) = 4
        patch_bdy_E(4) = 1
        patch_bdy_E(5) = 2
        patch_bdy_E(6) = 2


        ! South
        patch_bdy_S(1) = 6
        patch_bdy_S(2) = 6
        patch_bdy_S(3) = 6
        patch_bdy_S(4) = 6
        patch_bdy_S(5) = 1
        patch_bdy_S(6) = 3


        ! West
        patch_bdy_W(1) = 4
        patch_bdy_W(2) = 1
        patch_bdy_W(3) = 2
        patch_bdy_W(4) = 3
        patch_bdy_W(5) = 4
        patch_bdy_W(6) = 4



        !##########################################################
        !# Compute Jacobians for each ghost cell on every patch
        !##########################################################

        ! Right Boundary
        do p_num = 1, 6
            do i = 1,Ngz
                do j = 1, Ny

                    xp = patches(p_num)%cgrid%coordinates_theta(Nx+i,j)
                    yp = patches(p_num)%cgrid%coordinates_phi(Nx+i,j)

                    ! Compute Jacobian (J_{D})^{-1} for comp to spherical coords on donor patch
                    call compute_jacobian(patch_bdy_E(p_num),1,xp,yp,Jac_inv)

                    ! Compute Jacobian (J_{R})for spherical to comp coords on recipient patch
                    call compute_jacobian(p_num,0,xp,yp,Jac)


                    ! Compute the product (J_{R})(J_{D})^{-1}
                    ! This can be used to map vectors on donor patch to recipient patch

                    Jac_prod = matmul(Jac,Jac_inv)

                    patches(p_num)%Jacobian_E(i,j,:,:) = Jac_prod


                end do
            end do
        end do


        ! Left Boundary
        do p_num = 1,6
            do i = 1,Ngz
                do j = 1, Ny

                    xp = patches(p_num)%cgrid%coordinates_theta(1-i,j)
                    yp = patches(p_num)%cgrid%coordinates_phi(1-i,j)

                    ! Compute Jacobian (J_{D})^{-1} for comp to spherical coords on donor patch
                    call compute_jacobian(patch_bdy_W(p_num),1,xp,yp,Jac_inv)

                    ! Compute Jacobian (J_{R}) for spherical to comp coords on recipient patch
                    call compute_jacobian(p_num,0,xp,yp,Jac)


                    ! Compute the product (J_{R})(J_{D})^{-1}
                    ! This can be used to map vectors on donor patch to recipient patch

                    Jac_prod = matmul(Jac,Jac_inv)

                    patches(p_num)%Jacobian_W(i,j,:,:) = Jac_prod


                end do
            end do
        end do


        ! Top Boundary
        do p_num = 1,6
            do j = 1,Ngz
                do i = 1, Nx

                    xp = patches(p_num)%cgrid%coordinates_theta(i,Ny+j)
                    yp = patches(p_num)%cgrid%coordinates_phi(i,Ny+j)

                    ! Compute Jacobian (J_{D})^{-1} for comp to spherical coords on donor patch
                    call compute_jacobian(patch_bdy_N(p_num),1,xp,yp,Jac_inv)

                    ! Compute Jacobian (J_{R}) for spherical to comp coords on recipient patch
                    call compute_jacobian(p_num,0,xp,yp,Jac)


                    ! Compute the product (J_{R})(J_{D})^{-1}
                    ! This can be used to map vectors on donor patch to recipient patch

                    Jac_prod = matmul(Jac,Jac_inv)

                    patches(p_num)%Jacobian_N(i,j,:,:) = Jac_prod


                end do
            end do
        end do


        ! Bottom Boundary
        do p_num = 1,6
            do j = 1,Ngz
                do i = 1, Nx

                    xp = patches(p_num)%cgrid%coordinates_theta(i,1-j)
                    yp = patches(p_num)%cgrid%coordinates_phi(i,1-j)

                    ! Compute Jacobian (J_{D})^{-1} for comp to spherical coords on donor patch
                    call compute_jacobian(patch_bdy_S(p_num),1,xp,yp,Jac_inv)

                    ! Compute Jacobian (J_{R}) for spherical to comp coords on recipient patch
                    call compute_jacobian(p_num,0,xp,yp,Jac)


                    ! Compute the product (J_{R})(J_{D})^{-1}
                    ! This can be used to map vectors on donor patch to recipient patch

                    Jac_prod = matmul(Jac,Jac_inv)

                    patches(p_num)%Jacobian_S(i,j,:,:) = Jac_prod


                end do
            end do
        end do


        print *, "Patch jacobians computed successfully!"
        print *, " "
    

    end subroutine compute_patch_jacobians



end module jacobian_mod