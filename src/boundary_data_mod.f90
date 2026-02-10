module boundary_data_mod
    use real_type_mod, only: dp
    use grid_mod                                                  
    use patch_mod
    use read_parameters_mod, only: Ngz, Nx, Ny
    implicit none


    contains 

    !###################################################################
    !# Update Boundaries for Cubed Sphere Patch Topology
    !##################################################################

    subroutine update_ghost_points(soln_array)
        implicit none
        ! type(patch), intent(in) :: patches(6)
        ! real(dp), intent(inout) :: soln_array(6,1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz,patches(1)%system%Nvar)
        real(dp), intent(inout) :: soln_array(:,1-Ngz:,1-Ngz:,:)
        integer :: i, j, ibc !,p_num



        !!! NB: Certain patch data has to be 'rotated' when importing 
        !!! data from different patches
        !!! Need to make sure that the loop indices i,j are modified correctly!

        !-----------------------------------------------------------------
        ! Ronchi et al. Patch Topology:
        !
        !               [-----]
        !               [  5  ]
        !               [-----]
        !        [-----][-----][-----][-----]
        !        [  4  ][  1  ][  2  ][  3  ]
        !        [-----][-----][-----][-----]
        !               [-----]
        !               [  6  ]
        !               [-----]
        !
        !------------------------------------------------------------------


        !#####################
        !# Patch I (Equator)
        !#####################

        do i=1-Ngz,Nx+Ngz
            do ibc=1,Ngz

                ! Bottom Boundary - Import from top of Patch 6
                soln_array(1,i,1-ibc,:) = soln_array(6,i,Ny+1-ibc,:) 
                
                ! Bottom Boundary - Import from bottom of Patch 5
                soln_array(1,i,Ny+ibc,:) = soln_array(5,i,ibc,:)   

            enddo
        enddo


        do j=1-Ngz,Ny+Ngz
            do ibc=1,Ngz

                ! Left Boundary - Import from right of Patch 4 
                soln_array(1,1-ibc,j,:) = soln_array(4,Nx-ibc+1,j,:) 

                ! Right Boundary - Import from left of Patch 2
                soln_array(1,Nx+ibc,j,:) = soln_array(2,ibc,j,:)   

            enddo
        enddo

        
        !#####################
        !# Patch II (Equator)
        !#####################


        do i=1-Ngz,Nx+Ngz
            do ibc=1,Ngz

                ! Bottom Boundary - Import from right of Patch 6
                soln_array(2,i,1-ibc,:) = soln_array(6,Nx+1-ibc,Ny+1-i,:) 

                ! Top  Boundary - Import from right of Patch 5
                soln_array(2,i,Ny+ibc,:) = soln_array(5,Nx-ibc+1,i,:) 

            enddo
        enddo


        do j=1-Ngz,Ny+Ngz
            do ibc=1,Ngz

                ! Left Boundary - Import from right of Patch 1 
                soln_array(2,1-ibc,j,:) = soln_array(1,Nx-ibc+1,j,:) 

                ! Right Boundary - Import from left of Patch 3
                soln_array(2,Nx+ibc,j,:) = soln_array(3,ibc,j,:)   

            enddo
        enddo


        !#####################
        !# Patch III (Equator)
        !#####################

        do i=1-Ngz,Nx+Ngz
            do ibc=1,Ngz

                ! Bottom Boundary - Import from bottom of of Patch 6
                soln_array(3,i,1-ibc,:) = soln_array(6,Nx+1-i,ibc,:)   

                ! Top  Boundary - Import from top of Patch 5
                soln_array(3,i,Ny+ibc,:) = soln_array(5,Nx-i+1,Ny-ibc+1,:) 

            enddo
        enddo

        do j=1-Ngz,Ny+Ngz
            do ibc=1,Ngz

                ! Left Boundary - Import from right of Patch 2
                soln_array(3,1-ibc,j,:) = soln_array(2,Nx-ibc+1,j,:) 

                ! Right Boundary - Import from left of Patch 4
                soln_array(3,Nx+ibc,j,:) = soln_array(4,ibc,j,:)    

            enddo
        enddo


        !#####################
        !# Patch IV (Equator)
        !#####################

        do i=1-Ngz,Nx+Ngz
            do ibc=1,Ngz

                ! Bottom Boundary - Import from left of Patch 6
                soln_array(4,i,1-ibc,:) = soln_array(6,ibc,i,:)            

                ! Top  Boundary - Import from left of Patch 5
                soln_array(4,i,Ny+ibc,:) = soln_array(5,ibc,Ny-i+1,:)     

            enddo
        enddo


        do j=1-Ngz,Ny+Ngz
            do ibc=1,Ngz

                ! Left Boundary - Import from right of Patch 3
                soln_array(4,1-ibc,j,:) = soln_array(3,Nx-ibc+1,j,:)  

                ! Right Boundary - Import from left of Patch 1
                soln_array(4,Nx+ibc,j,:) = soln_array(1,ibc,j,:)     

            enddo
        enddo


        !########################
        !# Patch V (North Pole)
        !########################

        do i=1-Ngz,Nx+Ngz
            do ibc=1,Ngz

                ! Bottom Boundary - Import from top of Patch 1
                soln_array(5,i,1-ibc,:) = soln_array(1,i,Ny-ibc+1,:) 

                ! Top  Boundary - Import from top of Patch 3
                soln_array(5,i,Ny+ibc,:) = soln_array(3,Nx-i+1,Ny-ibc+1,:)   

            enddo
        enddo

        do j=1-Ngz,Ny+Ngz
            do ibc=1,Ngz

                ! Left Boundary - Import from top of Patch 4 
                soln_array(5,1-ibc,j,:) = soln_array(4,Nx-j+1,Ny-ibc+1,:) 

                ! Right Boundary - Import from top of Patch 2
                soln_array(5,Nx+ibc,j,:) = soln_array(2,j,Ny-ibc+1,:) 

            enddo
        enddo


        !########################
        !# Patch VI (South Pole)
        !########################

        do i=1-Ngz,Nx+Ngz
            do ibc=1,Ngz

                ! Bottom Boundary - Import from bottom of Patch 3
                soln_array(6,Nx+1-i,1-ibc,:) = soln_array(3,i,ibc,:) 

                ! Top  Boundary - Import from bottom of Patch 1
                soln_array(6,i,Ny+ibc,:) = soln_array(1,i,ibc,:)  

            enddo
        enddo
        !# y-direction
        do j=1-Ngz,Ny+Ngz
            do ibc=1,Ngz

                ! Left Boundary - Import from bottom of Patch 4 
                soln_array(6,1-ibc,j,:) = soln_array(4,j,ibc,:) 

                ! Right Boundary - Import from bottom of Patch 2
                soln_array(6,Nx+ibc,Ny+1-j,:) = soln_array(2,j,ibc,:) 

            enddo
        enddo

        ! ! Test setting corner values to zero
        ! do p_num=1,6
        !     do i=1,Ngz
        !        do j=1,Ngz
        !           soln_array(p_num,1-i,1-j,:) = -1e30_dp
        !           soln_array(p_num,Nx+i,1-j,:) = -1e30_dp
        !           soln_array(p_num,1-i,Ny+j,:) = -1e30_dp
        !           soln_array(p_num,Nx+j,Ny+j,:) = -1e30_dp
        !        enddo
        !     enddo
        !  enddo


    end subroutine update_ghost_points



end module boundary_data_mod