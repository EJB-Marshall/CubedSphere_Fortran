module interp_boundary_mod
    use real_type_mod, only: dp
    use patch_mod
    use grid_mod
    use read_parameters_mod, only: Nx, Ngz, Ny
    use coordinate_conversions_mod
    implicit none



    contains 


    !!! Note about indexing:

    !!! For the interpolation index and weight arrays, the index for 
    !!! the ghost cell coordinates ranges from 1 to Ngz
    !!! where index 1 is the ghost cell adjacent to the last interior cell
    !!! and index Ngz is the ghost cell furthest away from the last interior cell,

    !!! For example, interp_weights_E(1,j,1) is a weight for the ghost cell at index (Nx+1,j)
    !!! while interp_weights_E(Ngz,j,1) is a weight for the ghost cell at index (Nx+Ngz,j)

    subroutine interp_ghost_points(patches, soln_array)
        implicit none
        type(patch), intent(in) :: patches(6)
        real(dp), intent(inout) :: soln_array(6,1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz,patches(1)%system%Nvar)
        real(dp) :: soln_copy(6,1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz,patches(1)%system%Nvar)
        integer :: p, i, j
        integer :: lbnd, ubnd !lbnd = lower bound for interpolation
                              !ubnd = upper bound for interpolation
                              ! These indices are stored in the interp_indices array on each patch

        soln_copy = soln_array

        !#########################
        !# Left Boundary
        !########################

        
        do j = 1, Ny
            do i = 1, Ngz
                do p = 1,6
                    
                    lbnd = patches(p)%interp_indices_W(i,j,1)
                    ubnd = patches(p)%interp_indices_W(i,j,2)

                    soln_array(p,1-i,j,:) = soln_copy(p,1-i,lbnd,:)*patches(p)%interp_weights_W(i,j,1) &
                                        + soln_copy(p,1-i,ubnd,:)*patches(p)%interp_weights_W(i,j,2)

                

                end do
            end do
        end do


        !#########################
        !# Right Boundary
        !########################

        do j = 1, Ny
            do i = 1, Ngz
                do p = 1,6
                    
                    lbnd = patches(p)%interp_indices_E(i,j,1)
                    ubnd = patches(p)%interp_indices_E(i,j,2)

                    soln_array(p,Nx+i,j,:) = soln_copy(p,Nx+i,lbnd,:)*patches(p)%interp_weights_E(i,j,1) &
                                        + soln_copy(p,Nx+i,ubnd,:)*patches(p)%interp_weights_E(i,j,2)

                

                end do
            end do
        end do


        !#########################
        !# Top Boundary
        !########################

        do j = 1, Ngz
            do i = 1, Nx
                do p = 1,6
                    
                    lbnd = patches(p)%interp_indices_N(i,j,1)
                    ubnd = patches(p)%interp_indices_N(i,j,2)

                    soln_array(p,i,Ny+j,:) = soln_copy(p,lbnd,Ny+j,:)*patches(p)%interp_weights_N(i,j,1) &
                                        + soln_copy(p,ubnd,Ny+j,:)*patches(p)%interp_weights_N(i,j,2)

                

                end do
            end do
        end do


        !#########################
        !# Bottom Boundary
        !########################

        do j = 1, Ngz
            do i = 1, Nx
                do p = 1,6
                    
                    lbnd = patches(p)%interp_indices_S(i,j,1)
                    ubnd = patches(p)%interp_indices_S(i,j,2)

                    soln_array(p,i,1-j,:) = soln_copy(p,lbnd,1-j,:)*patches(p)%interp_weights_S(i,j,1) &
                                        + soln_copy(p,ubnd,1-j,:)*patches(p)%interp_weights_S(i,j,2)

                

                end do
            end do
        end do
    
    end subroutine interp_ghost_points


    subroutine compute_interp_weights(patches)
        implicit none
        type(patch), intent(inout) :: patches(6)
        integer :: k, i, j, m
        real(dp) :: xtmp, ytmp

        ! Nx = patches(1)%cgrid%Nx
        ! Ny = patches(1)%cgrid%Ny
        ! Ngz = patches(1)%cgrid%Ngz

        print *, "Computing weights for boundary interpolation..."

        !######################################################
        !# Patch I
        !######################################################

        ! Right boundary
        ytmp = 0.0_dp
        do j = 1, Ny
            do i = 1,Ngz
                m = 0
                k = 1
                call convert_sphere_to_comp(2,patches(1)%cgrid%coordinates_theta(Nx+i,j),patches(1)%cgrid%coordinates_phi(Nx+i,j),xtmp,ytmp)

                do while (m == 0 .and. k < Ny)

                    if  (patches(2)%cgrid%coordinates_y(i,k) <= ytmp .and. ytmp <= patches(2)%cgrid%coordinates_y(i,k+1)) then
                        m = 1
                    else 
                        k = k+1
                    endif

                end do
                if (m.eq.0) then
                  print*,' '
                  print*,' Interpolation boundary error for Patch 1 Right!'
                  stop
               endif
                patches(1)%interp_weights_E(i,j,1) = (patches(2)%cgrid%coordinates_y(i,k+1) - ytmp)/patches(2)%cgrid%dy
                patches(1)%interp_weights_E(i,j,2) = (ytmp-patches(2)%cgrid%coordinates_y(i,k))/patches(2)%cgrid%dy
                patches(1)%interp_indices_E(i,j,1) = k
                patches(1)%interp_indices_E(i,j,2) = k+1


            end do
        end do


        ! Left boundary
        ytmp = 0.0_dp
        do j = 1, Ny
            do i = 1,Ngz
                m = 0
                k = 1
                call convert_sphere_to_comp(4,patches(1)%cgrid%coordinates_theta(1-i,j),patches(1)%cgrid%coordinates_phi(1-i,j),xtmp,ytmp)

                do while (m == 0 .and. k < Ny)

                    if  (patches(4)%cgrid%coordinates_y(Nx+1-i,k) <= ytmp .and. ytmp <= patches(4)%cgrid%coordinates_y(Nx+1-i,k+1)) then
                        m = 1
                    else 
                        k = k+1
                    endif

                end do
                if (m.eq.0) then
                  print*,' '
                  print*,' Interpolation boundary error for Patch 1 Left!'
                  stop
               endif
                patches(1)%interp_weights_W(i,j,1) = (patches(4)%cgrid%coordinates_y(Nx+1-i,k+1) - ytmp)/patches(4)%cgrid%dy
                patches(1)%interp_weights_W(i,j,2) = (ytmp-patches(4)%cgrid%coordinates_y(Nx+1-i,k))/patches(4)%cgrid%dy
                patches(1)%interp_indices_W(i,j,1) = k
                patches(1)%interp_indices_W(i,j,2) = k+1

            end do
        end do


        ! Top boundary
        xtmp = 0.0_dp
        do j = 1,Ngz
            do i = 1, Nx
                m = 0
                k = 1
                call convert_sphere_to_comp(5,patches(1)%cgrid%coordinates_theta(i,Ny+j),patches(1)%cgrid%coordinates_phi(i,Ny+j),xtmp,ytmp)

                do while (m == 0 .and. k < Nx)

                    if  (patches(5)%cgrid%coordinates_x(k,j) <= xtmp .and. xtmp <= patches(5)%cgrid%coordinates_x(k+1,j)) then
                        m = 1
                    else 
                        k = k+1
                    endif

                end do
                if (m.eq.0) then
                  print*,' '
                  print*,' Interpolation boundary error for Patch 1 Top!'
                  stop
               endif
                patches(1)%interp_weights_N(i,j,1) = (patches(5)%cgrid%coordinates_x(k+1,j) - xtmp)/patches(5)%cgrid%dx
                patches(1)%interp_weights_N(i,j,2) = (xtmp-patches(5)%cgrid%coordinates_x(k,j))/patches(5)%cgrid%dx
                patches(1)%interp_indices_N(i,j,1) = k
                patches(1)%interp_indices_N(i,j,2) = k+1

            end do
        end do


        ! Bottom boundary
        xtmp = 0.0_dp
        do j = 1,Ngz
            do i = 1, Nx
                m = 0
                k = 1
                call convert_sphere_to_comp(6,patches(1)%cgrid%coordinates_theta(i,1-j),patches(1)%cgrid%coordinates_phi(i,1-j),xtmp,ytmp)

                do while (m == 0 .and. k < Nx)

                    if  (patches(6)%cgrid%coordinates_x(k,Ny+1-j) <= xtmp .and. xtmp <= patches(6)%cgrid%coordinates_x(k+1,Ny+1-j)) then
                        m = 1
                    else 
                        k = k+1
                    endif

                end do
                if (m.eq.0) then
                  print*,' '
                  print*,' Interpolation boundary error for Patch 1 Bottom!'
                  stop
               endif
                patches(1)%interp_weights_S(i,j,1) = (patches(6)%cgrid%coordinates_x(k+1,Ny+1-j) - xtmp)/patches(6)%cgrid%dx
                patches(1)%interp_weights_S(i,j,2) = (xtmp-patches(6)%cgrid%coordinates_x(k,Ny+1-j))/patches(6)%cgrid%dx
                patches(1)%interp_indices_S(i,j,1) = k
                patches(1)%interp_indices_S(i,j,2) = k+1

            end do
        end do

        print *, "Patch I Complete"


        !######################################################
        !# Patch II
        !######################################################

        ! Right boundary
        ytmp = 0.0_dp
        do j = 1, Ny
            do i = 1,Ngz
                m = 0
                k = 1
                call convert_sphere_to_comp(3,patches(2)%cgrid%coordinates_theta(Nx+i,j),patches(2)%cgrid%coordinates_phi(Nx+i,j),xtmp,ytmp)

                do while (m == 0 .and. k < Ny)

                    if  (patches(3)%cgrid%coordinates_y(i,k) <= ytmp .and. ytmp <= patches(3)%cgrid%coordinates_y(i,k+1)) then
                        m = 1
                    else 
                        k = k+1
                    endif

                end do
                if (m.eq.0) then
                  print*,' '
                  print*,' Interpolation boundary error for Patch 2 Right!'
                  stop
               endif
                patches(2)%interp_weights_E(i,j,1) = (patches(3)%cgrid%coordinates_y(i,k+1) - ytmp)/patches(3)%cgrid%dy
                patches(2)%interp_weights_E(i,j,2) = (ytmp-patches(3)%cgrid%coordinates_y(i,k))/patches(3)%cgrid%dy
                patches(2)%interp_indices_E(i,j,1) = k
                patches(2)%interp_indices_E(i,j,2) = k+1

            end do
        end do


        ! Left boundary
        ytmp = 0.0_dp
        do j = 1, Ny
            do i = 1,Ngz
                m = 0
                k = 1
                call convert_sphere_to_comp(1,patches(2)%cgrid%coordinates_theta(1-i,j),patches(2)%cgrid%coordinates_phi(1-i,j),xtmp,ytmp)

                do while (m == 0 .and. k < Ny)

                    if  (patches(1)%cgrid%coordinates_y(Nx+1-i,k) <= ytmp .and. ytmp <= patches(1)%cgrid%coordinates_y(Nx+1-i,k+1)) then
                        m = 1
                    else 
                        k = k+1
                    endif

                end do
                if (m.eq.0) then
                  print*,' '
                  print*,' Interpolation boundary error for Patch 2 Left!'
                  stop
               endif
                patches(2)%interp_weights_W(i,j,1) = (patches(1)%cgrid%coordinates_y(Nx+1-i,k+1) - ytmp)/patches(1)%cgrid%dy
                patches(2)%interp_weights_W(i,j,2) = (ytmp-patches(1)%cgrid%coordinates_y(Nx+1-i,k))/patches(1)%cgrid%dy
                patches(2)%interp_indices_W(i,j,1) = k
                patches(2)%interp_indices_W(i,j,2) = k+1

            end do
        end do


        ! Top boundary - Top boundary is right boundary of patch 5!
        ytmp = 0.0_dp
        do j = 1,Ngz
            do i = 1, Nx
                m = 0
                k = 1
                call convert_sphere_to_comp(5,patches(2)%cgrid%coordinates_theta(i,Ny+j),patches(2)%cgrid%coordinates_phi(i,Ny+j),xtmp,ytmp)

                do while (m == 0 .and. k < Nx)

                    if  (patches(5)%cgrid%coordinates_y(Nx+1-j,k) <= ytmp .and. ytmp <= patches(5)%cgrid%coordinates_y(Nx+1-j,k+1)) then
                        m = 1
                    else 
                        k = k+1
                    endif

                end do
                if (m.eq.0) then
                  print*,' '
                  print*,' Interpolation boundary error for Patch 2 Top!'
                  stop
               endif
                patches(2)%interp_weights_N(i,j,1) = (patches(5)%cgrid%coordinates_y(Nx+1-j,k+1) - ytmp)/patches(5)%cgrid%dy
                patches(2)%interp_weights_N(i,j,2) = (ytmp-patches(5)%cgrid%coordinates_y(Nx+1-j,k))/patches(5)%cgrid%dy
                patches(2)%interp_indices_N(i,j,1) = k
                patches(2)%interp_indices_N(i,j,2) = k+1

            end do
        end do


        ! Bottom boundary
        ytmp = 0.0_dp
        do j = 1,Ngz
            do i = 1, Nx
                m = 0
                k = 1
                call convert_sphere_to_comp(6,patches(2)%cgrid%coordinates_theta(i,1-j),patches(2)%cgrid%coordinates_phi(i,1-j),xtmp,ytmp)

                do while (m == 0 .and. k < Nx)

                    if  (patches(6)%cgrid%coordinates_y(Nx+1-j,k) <= ytmp .and. ytmp <= patches(6)%cgrid%coordinates_y(Nx+1-j,k+1)) then
                        m = 1
                    else 
                        k = k+1
                    endif

                end do
                if (m.eq.0) then
                  print*,' '
                  print*,' Interpolation boundary error for Patch 2 Bottom!'
                  stop
               endif
                patches(2)%interp_weights_S(i,j,1) = (patches(6)%cgrid%coordinates_y(Nx+1-j,k+1) - ytmp)/patches(6)%cgrid%dy
                patches(2)%interp_weights_S(i,j,2) = (ytmp-patches(6)%cgrid%coordinates_y(Nx+1-j,k))/patches(6)%cgrid%dy

                ! Note, indices are reversed when converting patch 6 ordering to patch 2 ordering!
                patches(2)%interp_indices_S(i,j,1) = Nx+1-k 
                patches(2)%interp_indices_S(i,j,2) = Nx+1-(k+1)

            end do
        end do

        print *, "Patch II Complete"


        !######################################################
        !# Patch III
        !######################################################


        ! Right boundary
        ytmp = 0.0_dp
        do j = 1, Ny
            do i = 1,Ngz
                m = 0
                k = 1
                call convert_sphere_to_comp(4,patches(3)%cgrid%coordinates_theta(Nx+i,j),patches(3)%cgrid%coordinates_phi(Nx+i,j),xtmp,ytmp)

                do while (m == 0 .and. k < Ny)

                    if  (patches(4)%cgrid%coordinates_y(i,k) <= ytmp .and. ytmp <= patches(4)%cgrid%coordinates_y(i,k+1)) then
                        m = 1
                    else 
                        k = k+1
                    endif

                end do
                if (m.eq.0) then
                  print*,' '
                  print*,' Interpolation boundary error for Patch 3 Right!'
                  stop
               endif
                patches(3)%interp_weights_E(i,j,1) = (patches(4)%cgrid%coordinates_y(i,k+1) - ytmp)/patches(4)%cgrid%dy
                patches(3)%interp_weights_E(i,j,2) = (ytmp-patches(4)%cgrid%coordinates_y(i,k))/patches(4)%cgrid%dy
                patches(3)%interp_indices_E(i,j,1) = k
                patches(3)%interp_indices_E(i,j,2) = k+1

            end do
        end do


        ! Left boundary
        ytmp = 0.0_dp
        do j = 1, Ny
            do i = 1,Ngz
                m = 0
                k = 1
                call convert_sphere_to_comp(2,patches(3)%cgrid%coordinates_theta(1-i,j),patches(3)%cgrid%coordinates_phi(1-i,j),xtmp,ytmp)

                do while (m == 0 .and. k < Ny)

                    if  (patches(2)%cgrid%coordinates_y(Nx+1-i,k) <= ytmp .and. ytmp <= patches(2)%cgrid%coordinates_y(Nx+1-i,k+1)) then
                        m = 1
                    else 
                        k = k+1
                    endif

                end do
                if (m.eq.0) then
                  print*,' '
                  print*,' Interpolation boundary error for Patch 3 Left!'
                  stop
               endif
                patches(3)%interp_weights_W(i,j,1) = (patches(2)%cgrid%coordinates_y(Nx+1-i,k+1) - ytmp)/patches(2)%cgrid%dy
                patches(3)%interp_weights_W(i,j,2) = (ytmp-patches(2)%cgrid%coordinates_y(Nx+1-i,k))/patches(2)%cgrid%dy
                patches(3)%interp_indices_W(i,j,1) = k
                patches(3)%interp_indices_W(i,j,2) = k+1

            end do
        end do


        ! Top boundary
        xtmp = 0.0_dp
        do j = 1,Ngz
            do i = 1, Nx
                m = 0
                k = 1
                call convert_sphere_to_comp(5,patches(3)%cgrid%coordinates_theta(i,Ny+j),patches(3)%cgrid%coordinates_phi(i,Ny+j),xtmp,ytmp)

                do while (m == 0 .and. k < Nx)

                    if  (patches(5)%cgrid%coordinates_x(k,Ny+1-j) <= xtmp .and. xtmp <= patches(5)%cgrid%coordinates_x(k+1,Ny+1-j)) then
                        m = 1
                    else 
                        k = k+1
                    endif

                end do
                if (m.eq.0) then
                  print*,' '
                  print*,' Interpolation boundary error for Patch 3 Top!'
                  stop
               endif
                patches(3)%interp_weights_N(i,j,1) = (patches(5)%cgrid%coordinates_x(k+1,Ny+1-j) - xtmp)/patches(5)%cgrid%dx
                patches(3)%interp_weights_N(i,j,2) = (xtmp-patches(5)%cgrid%coordinates_x(k,Ny+1-j))/patches(5)%cgrid%dx

                ! Indices are swapped from patch 5 to patch 3
                patches(3)%interp_indices_N(i,j,1) = Nx+1-k
                patches(3)%interp_indices_N(i,j,2) = Nx+1-(k+1)

            end do
        end do


        ! Bottom boundary
        xtmp = 0.0_dp
        do j = 1,Ngz
            do i = 1, Nx
                m = 0
                k = 1
                call convert_sphere_to_comp(6,patches(3)%cgrid%coordinates_theta(i,1-j),patches(3)%cgrid%coordinates_phi(i,1-j),xtmp,ytmp)

                do while (m == 0 .and. k < Nx)

                    if  (patches(6)%cgrid%coordinates_x(k,j) <= xtmp .and. xtmp <= patches(6)%cgrid%coordinates_x(k+1,j)) then
                        m = 1
                    else 
                        k = k+1
                    endif

                end do
                if (m.eq.0) then
                  print*,' '
                  print*,' Interpolation boundary error for Patch 3 Bottom!'
                  stop
               endif
                patches(3)%interp_weights_S(i,j,1) = (patches(6)%cgrid%coordinates_x(k+1,j) - xtmp)/patches(6)%cgrid%dx
                patches(3)%interp_weights_S(i,j,2) = (xtmp-patches(6)%cgrid%coordinates_x(k,j))/patches(6)%cgrid%dx

                ! Indices are swapped from patch 5 to patch 3
                patches(3)%interp_indices_S(i,j,1) = Nx+1 - k
                patches(3)%interp_indices_S(i,j,2) = Nx+1 -(k+1)

            end do
        end do


        print *, "Patch III Complete"


        !######################################################
        !# Patch IV
        !######################################################

        ! Right boundary
        ytmp = 0.0_dp
        do j = 1, Ny
            do i = 1,Ngz
                m = 0
                k = 1
                call convert_sphere_to_comp(1,patches(4)%cgrid%coordinates_theta(Nx+i,j),patches(4)%cgrid%coordinates_phi(Nx+i,j),xtmp,ytmp)

                do while (m == 0 .and. k < Ny)

                    if  (patches(1)%cgrid%coordinates_y(i,k) <= ytmp .and. ytmp <= patches(1)%cgrid%coordinates_y(i,k+1)) then
                        m = 1
                    else 
                        k = k+1
                    endif

                end do
                if (m.eq.0) then
                  print*,' '
                  print*,' Interpolation boundary error for Patch 4 Right!'
                  stop
               endif
                patches(4)%interp_weights_E(i,j,1) = (patches(1)%cgrid%coordinates_y(i,k+1) - ytmp)/patches(1)%cgrid%dy
                patches(4)%interp_weights_E(i,j,2) = (ytmp-patches(1)%cgrid%coordinates_y(i,k))/patches(1)%cgrid%dy
                patches(4)%interp_indices_E(i,j,1) = k
                patches(4)%interp_indices_E(i,j,2) = k+1

            end do
        end do


        ! Left boundary
        ytmp = 0.0_dp
        do j = 1, Ny
            do i = 1,Ngz
                m = 0
                k = 1
                call convert_sphere_to_comp(3,patches(4)%cgrid%coordinates_theta(1-i,j),patches(4)%cgrid%coordinates_phi(1-i,j),xtmp,ytmp)

                do while (m == 0 .and. k < Ny)

                    if  (patches(3)%cgrid%coordinates_y(Nx+1-i,k) <= ytmp .and. ytmp <= patches(3)%cgrid%coordinates_y(Nx+1-i,k+1)) then
                        m = 1
                    else 
                        k = k+1
                    endif

                end do
                if (m.eq.0) then
                  print*,' '
                  print*,' Interpolation boundary error for Patch 4 Left!'
                  stop
               endif
                patches(4)%interp_weights_W(i,j,1) = (patches(3)%cgrid%coordinates_y(Nx+1-i,k+1) - ytmp)/patches(3)%cgrid%dy
                patches(4)%interp_weights_W(i,j,2) = (ytmp-patches(3)%cgrid%coordinates_y(Nx+1-i,k))/patches(3)%cgrid%dy
                patches(4)%interp_indices_W(i,j,1) = k
                patches(4)%interp_indices_W(i,j,2) = k+1

            end do
        end do

        ! Top boundary - Top boundary is left boundary of patch 5!
        ytmp = 0.0_dp
        do j = 1,Ngz
            do i = 1, Nx
                m = 0
                k = 1
                call convert_sphere_to_comp(5,patches(4)%cgrid%coordinates_theta(i,Ny+j),patches(4)%cgrid%coordinates_phi(i,Ny+j),xtmp,ytmp)

                do while (m == 0 .and. k < Nx)

                    if  (patches(5)%cgrid%coordinates_y(j,k) <= ytmp .and. ytmp <= patches(5)%cgrid%coordinates_y(j,k+1)) then
                        m = 1
                    else 
                        k = k+1
                    endif

                end do
                if (m.eq.0) then
                  print*,' '
                  print*,' Interpolation boundary error for Patch 4 Top!'
                  stop
               endif
                patches(4)%interp_weights_N(i,j,1) = (patches(5)%cgrid%coordinates_y(j,k+1) - ytmp)/patches(5)%cgrid%dy
                patches(4)%interp_weights_N(i,j,2) = (ytmp-patches(5)%cgrid%coordinates_y(j,k))/patches(5)%cgrid%dy

                ! NB: Indices are reversed!
                patches(4)%interp_indices_N(i,j,1) = Nx+1 - k
                patches(4)%interp_indices_N(i,j,2) = Nx+1 -(k+1)

            end do
        end do


        ! Bottom boundary
        ytmp = 0.0_dp
        do j = 1,Ngz
            do i = 1, Nx
                m = 0
                k = 1
                call convert_sphere_to_comp(6,patches(4)%cgrid%coordinates_theta(i,1-j),patches(4)%cgrid%coordinates_phi(i,1-j),xtmp,ytmp)

                do while (m == 0 .and. k < Nx)

                    if  (patches(6)%cgrid%coordinates_y(j,k) <= ytmp .and. ytmp <= patches(6)%cgrid%coordinates_y(j,k+1)) then
                        m = 1
                    else 
                        k = k+1
                    endif

                end do
                if (m.eq.0) then
                  print*,' '
                  print*,' Interpolation boundary error for Patch 4 Bottom!'
                  stop
               endif
                patches(4)%interp_weights_S(i,j,1) = (patches(6)%cgrid%coordinates_y(j,k+1) - ytmp)/patches(6)%cgrid%dy
                patches(4)%interp_weights_S(i,j,2) = (ytmp-patches(6)%cgrid%coordinates_y(j,k))/patches(6)%cgrid%dy
                patches(4)%interp_indices_S(i,j,1) = k 
                patches(4)%interp_indices_S(i,j,2) = (k+1)

            end do
        end do


        print *, "Patch IV Complete"


        !######################################################
        !# Patch V
        !######################################################


        ! Right boundary
        xtmp = 0.0_dp
        do j = 1, Ny
            do i = 1,Ngz
                m = 0
                k = 1
                call convert_sphere_to_comp(2,patches(5)%cgrid%coordinates_theta(Nx+i,j),patches(5)%cgrid%coordinates_phi(Nx+i,j),xtmp,ytmp)

                do while (m == 0 .and. k < Ny)

                    if  (patches(2)%cgrid%coordinates_x(k,Ny+1-i) <= xtmp .and. xtmp <= patches(2)%cgrid%coordinates_x(k+1,Ny+1-i)) then
                        m = 1
                    else 
                        k = k+1
                    endif

                end do
                if (m.eq.0) then
                  print*,' '
                  print*,' Interpolation boundary error for Patch 5 Right!'
                  stop
               endif
                patches(5)%interp_weights_E(i,j,1) = (patches(2)%cgrid%coordinates_x(k+1,Ny+1-i) - xtmp)/patches(2)%cgrid%dy
                patches(5)%interp_weights_E(i,j,2) = (xtmp-patches(2)%cgrid%coordinates_x(k,Ny+1-i))/patches(2)%cgrid%dy
                patches(5)%interp_indices_E(i,j,1) = k
                patches(5)%interp_indices_E(i,j,2) = k+1

            end do
        end do



        ! Left boundary
        xtmp = 0.0_dp
        do j = 1, Ny
            do i = 1,Ngz
                m = 0
                k = 1
                call convert_sphere_to_comp(4,patches(5)%cgrid%coordinates_theta(1-i,j),patches(5)%cgrid%coordinates_phi(1-i,j),xtmp,ytmp)

                do while (m == 0 .and. k < Ny)

                    if  (patches(4)%cgrid%coordinates_x(k,Ny+1-i) <= xtmp .and. xtmp <= patches(4)%cgrid%coordinates_x(k+1,Ny+1-i)) then
                        m = 1
                    else 
                        k = k+1
                    endif

                end do
                if (m.eq.0) then
                  print*,' '
                  print*,' Interpolation boundary error for Patch 5 Left!'
                  stop
               endif
                patches(5)%interp_weights_W(i,j,1) = (patches(4)%cgrid%coordinates_x(k+1,Ny+1-i) - xtmp)/patches(4)%cgrid%dy
                patches(5)%interp_weights_W(i,j,2) = (xtmp-patches(4)%cgrid%coordinates_x(k,Ny+1-i))/patches(4)%cgrid%dy
                patches(5)%interp_indices_W(i,j,1) = Ny+1-k
                patches(5)%interp_indices_W(i,j,2) = Ny+1-(k+1)

            end do
        end do


        ! Top boundary
        xtmp = 0.0_dp
        do j = 1,Ngz
            do i = 1, Nx
                m = 0
                k = 1
                call convert_sphere_to_comp(3,patches(5)%cgrid%coordinates_theta(i,Ny+j),patches(5)%cgrid%coordinates_phi(i,Ny+j),xtmp,ytmp)

                do while (m == 0 .and. k < Nx)

                    if  (patches(3)%cgrid%coordinates_x(k,Ny+1-j) <= xtmp .and. xtmp <= patches(3)%cgrid%coordinates_x(k+1,Ny+1-j)) then
                        m = 1
                    else 
                        k = k+1
                    endif

                end do
                if (m.eq.0) then
                  print*,' '
                  print*,' Interpolation boundary error for Patch 5 Top!'
                  stop
               endif
                patches(5)%interp_weights_N(i,j,1) = (patches(3)%cgrid%coordinates_x(k+1,Ny+1-j) - xtmp)/patches(3)%cgrid%dy
                patches(5)%interp_weights_N(i,j,2) = (xtmp-patches(3)%cgrid%coordinates_x(k,Ny+1-j))/patches(3)%cgrid%dy
                patches(5)%interp_indices_N(i,j,1) = Nx+1 - k
                patches(5)%interp_indices_N(i,j,2) = Nx+1 -(k+1)

            end do
        end do


        ! Bottom boundary
        xtmp = 0.0_dp
        do j = 1,Ngz
            do i = 1, Nx
                m = 0
                k = 1
                call convert_sphere_to_comp(1,patches(5)%cgrid%coordinates_theta(i,1-j),patches(5)%cgrid%coordinates_phi(i,1-j),xtmp,ytmp)

                do while (m == 0 .and. k < Nx)

                    if  (patches(1)%cgrid%coordinates_x(k,Ny+1-j) <= xtmp .and. xtmp <= patches(1)%cgrid%coordinates_x(k+1,Ny+1-j)) then
                        m = 1
                    else 
                        k = k+1
                    endif

                end do
                if (m.eq.0) then
                  print*,' '
                  print*,' Interpolation boundary error for Patch 5 Bottom!'
                  stop
               endif
                patches(5)%interp_weights_S(i,j,1) = (patches(1)%cgrid%coordinates_x(k+1,Ny+1-j) - xtmp)/patches(1)%cgrid%dx
                patches(5)%interp_weights_S(i,j,2) = (xtmp-patches(1)%cgrid%coordinates_x(k,Ny+1-j))/patches(1)%cgrid%dx
                patches(5)%interp_indices_S(i,j,1) = k
                patches(5)%interp_indices_S(i,j,2) = k+1

            end do
        end do

        print *, "Patch V Complete"


        !######################################################
        !# Patch VI
        !######################################################


        ! Right boundary
        xtmp = 0.0_dp
        do j = 1, Ny
            do i = 1,Ngz
                m = 0
                k = 1
                call convert_sphere_to_comp(2,patches(6)%cgrid%coordinates_theta(Nx+i,j),patches(6)%cgrid%coordinates_phi(Nx+i,j),xtmp,ytmp)
                do while (m == 0 .and. k < Ny)

                    if  (patches(2)%cgrid%coordinates_x(k,i) <= xtmp .and. xtmp <= patches(2)%cgrid%coordinates_x(k+1,i)) then
                        m = 1
                    else 
                        k = k+1
                    endif

                end do
                if (m.eq.0) then
                  print*,' '
                  print*,' Interpolation boundary error for Patch 6 Right!'
                  stop
               endif
                patches(6)%interp_weights_E(i,j,1) = (patches(2)%cgrid%coordinates_x(k+1,i) - xtmp)/patches(2)%cgrid%dx
                patches(6)%interp_weights_E(i,j,2) = (xtmp-patches(2)%cgrid%coordinates_x(k,i))/patches(2)%cgrid%dx
                patches(6)%interp_indices_E(i,j,1) = Nx+1 - k
                patches(6)%interp_indices_E(i,j,2) = Nx+1 -(k+1)

            end do
        end do


         ! Left boundary
        xtmp = 0.0_dp
        do j = 1, Ny
            do i = 1,Ngz
                m = 0
                k = 1
                call convert_sphere_to_comp(4,patches(6)%cgrid%coordinates_theta(1-i,j),patches(6)%cgrid%coordinates_phi(1-i,j),xtmp,ytmp)

                do while (m == 0 .and. k < Ny)

                    if  (patches(4)%cgrid%coordinates_x(k,i) <= xtmp .and. xtmp <= patches(4)%cgrid%coordinates_x(k+1,i)) then
                        m = 1
                    else 
                        k = k+1
                    endif

                end do
                if (m.eq.0) then
                  print*,' '
                  print*,' Interpolation boundary error for Patch 6 Left!'
                  stop
               endif
                patches(6)%interp_weights_W(i,j,1) = (patches(4)%cgrid%coordinates_x(k+1,i) - xtmp)/patches(4)%cgrid%dx
                patches(6)%interp_weights_W(i,j,2) = (xtmp-patches(4)%cgrid%coordinates_x(k,i))/patches(4)%cgrid%dx
                patches(6)%interp_indices_W(i,j,1) = k
                patches(6)%interp_indices_W(i,j,2) = k+1

            end do
        end do


        ! Top boundary
        xtmp = 0.0_dp
        do j = 1,Ngz
            do i = 1, Nx
                m = 0
                k = 1
                call convert_sphere_to_comp(1,patches(6)%cgrid%coordinates_theta(i,Ny+j),patches(6)%cgrid%coordinates_phi(i,Ny+j),xtmp,ytmp)

                do while (m == 0 .and. k < Nx)

                    if  (patches(1)%cgrid%coordinates_x(k,j) <= xtmp .and. xtmp <= patches(1)%cgrid%coordinates_x(k+1,j)) then
                        m = 1
                    else 
                        k = k+1
                    endif

                end do
                if (m.eq.0) then
                  print*,' '
                  print*,' Interpolation boundary error for Patch 6 Top!'
                  stop
               endif
                patches(6)%interp_weights_N(i,j,1) = (patches(1)%cgrid%coordinates_x(k+1,j) - xtmp)/patches(1)%cgrid%dx
                patches(6)%interp_weights_N(i,j,2) = (xtmp-patches(1)%cgrid%coordinates_x(k,j))/patches(1)%cgrid%dx
                patches(6)%interp_indices_N(i,j,1) = k
                patches(6)%interp_indices_N(i,j,2) = k+1

            end do
        end do


        ! Bottom boundary
        xtmp = 0.0_dp
        do j = 1,Ngz
            do i = 1, Nx
                m = 0
                k = 1
                call convert_sphere_to_comp(3,patches(6)%cgrid%coordinates_theta(i,1-j),patches(6)%cgrid%coordinates_phi(i,1-j),xtmp,ytmp)

                do while (m == 0 .and. k < Nx)

                    if  (patches(3)%cgrid%coordinates_x(k,j) <= xtmp .and. xtmp <= patches(3)%cgrid%coordinates_x(k+1,j)) then
                        m = 1
                    else 
                        k = k+1
                    endif

                end do
                if (m.eq.0) then
                  print*,' '
                  print*,' Interpolation boundary error for Patch 6 Top!'
                  stop
               endif
                patches(6)%interp_weights_S(i,j,1) = (patches(3)%cgrid%coordinates_x(k+1,j) - xtmp)/patches(3)%cgrid%dx
                patches(6)%interp_weights_S(i,j,2) = (xtmp-patches(3)%cgrid%coordinates_x(k,j))/patches(3)%cgrid%dx
                patches(6)%interp_indices_S(i,j,1) = Nx+1 - k
                patches(6)%interp_indices_S(i,j,2) = Nx+1 - (k+1)

            end do
        end do

        print *, "Patch VI Complete"

        print *, "Interpolation weights computed successfully!"
        print *, " "


        !-------------------------------------
        ! Check weight errors
        !------------------------------------

        ! do p_num = 1,6
        !     do i = 1,Ngz
        !         do j = 1, Ny

        !             if (1.0_dp - 1e-14_dp > patches(p_num)%interp_weights_E(i,j,1)+patches(p_num)%interp_weights_E(i,j,2)  &
        !                     .or. patches(p_num)%interp_weights_E(i,j,1)+patches(p_num)%interp_weights_E(i,j,2) > 1.0_dp + 1e-14_dp) then
        !                         print *, "p_num = ", p_num
        !                         print *, "East"
        !                         print *, patches(p_num)%interp_weights_E(i,j,1)+patches(p_num)%interp_weights_E(i,j,2)
        !                     end if

        !             if (1.0_dp - 1e-14_dp > patches(p_num)%interp_weights_W(i,j,1)+patches(p_num)%interp_weights_W(i,j,2)  &
        !                     .or. patches(p_num)%interp_weights_W(i,j,1)+patches(p_num)%interp_weights_W(i,j,2) > 1.0_dp + 1e-14_dp) then
        !                         print *, "p_num = ", p_num
        !                         print *, "West"
        !                         print *, patches(p_num)%interp_weights_W(i,j,1)+patches(p_num)%interp_weights_W(i,j,2)
        !                     end if

        !             if (1.0_dp - 1e-14_dp > patches(p_num)%interp_weights_S(j,i,1)+patches(p_num)%interp_weights_S(j,i,2)  &
        !                     .or. patches(p_num)%interp_weights_S(j,i,1)+patches(p_num)%interp_weights_S(j,i,2) > 1.0_dp + 1e-14_dp) then
        !                         print *, "p_num = ", p_num
        !                         print *, " South"
        !                         print *, patches(p_num)%interp_weights_S(j,i,1)+patches(p_num)%interp_weights_S(j,i,2)
        !                     end if

        !             if (1.0_dp - 1e-14_dp > patches(p_num)%interp_weights_N(j,i,1)+patches(p_num)%interp_weights_N(j,i,2)  &
        !                     .or. patches(p_num)%interp_weights_N(j,i,1)+patches(p_num)%interp_weights_N(j,i,2) > 1.0_dp + 1e-14_dp) then
        !                         print *, "p_num = ", p_num
        !                         print *, "North"
        !                         print *, patches(p_num)%interp_weights_N(j,i,1)
        !                         print *, patches(p_num)%interp_weights_N(j,i,2)
        !                     end if

        !         end do
        !     end do
        ! end do

        ! print *, "Interpolation Checks complete!"

    end subroutine compute_interp_weights


   
end module interp_boundary_mod