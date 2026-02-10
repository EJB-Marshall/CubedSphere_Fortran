module cubed_sphere_mod
    use real_type_mod, only: dp
    use grid_mod                                                  
    use patch_mod
    use coordinate_conversions_mod
    implicit none

    contains

    !##################################################
    !# Initialise Cubed Sphere Patches
    !##################################################

    subroutine create_cubed_sphere(Nx,Ny,Ngz,sys,t0,patches)
        implicit none
        integer, intent(in) :: Nx, Ny, Ngz
        class(pde_system), intent(in) :: sys
        real(dp), intent(in) :: t0
        type(patch), intent(out) :: patches(6)
        type(grid), allocatable ::  patch_grid
        real(dp), parameter :: pi = acos(-1.0_dp)
        integer :: i

        print *, "Initialising Cubed Sphere patches..."

        allocate(patch_grid)  ! This prevents memory issues with the allocatable coordinate arrays
        call create_patch_grid(-pi/4.0_dp,pi/4.0_dp,-pi/4.0_dp,pi/4.0_dp,Nx,Ny,Ngz,patch_grid)

        do i = 1,6

            call create_new_patch(patch_grid,sys,t0,i,patches(i))

        end do
        deallocate(patch_grid)

        print *, "Patches created successfully!"
        print *, " "
    end subroutine create_cubed_sphere


    !##################################################
    !# Initialise Physical Grids on Each Patch
    !##################################################

    ! On each computational patch, we construct the physical grid 
    ! in terms of the spherical coordinates (\phi,\theta)
    ! where \phi \in [-\pi,\pi] is the azimuthal angle
    ! and \theta \in [0, \pi] is the polar angle (i.e. physics conventions).
    ! We first convert to Cartesian coordinates 
    ! using the inverse transformations given by Lehner et al. 
    ! "Multi-block simulations in general relativity" (2005)
    ! and then we convert to spherical coordinates.

    subroutine create_physical_grid(patches)
        implicit none
        type(patch), intent(inout) :: patches(6)
        integer :: i, j, k, Nx, Ny, Ngz
        real(dp) :: xp, yp
        real(dp), allocatable, dimension(:,:) :: coordinates_theta, coordinates_phi
        real(dp) :: pi

        pi = acos(-1.0_dp)

        print *, "Creating physical grids for each patch..."


        Nx = patches(1)%cgrid%Nx
        Ny = patches(1)%cgrid%Ny
        Ngz = patches(1)%cgrid%Ngz

        allocate(coordinates_phi, mold=patches(1)%cgrid%coordinates_x) 
        allocate(coordinates_theta, mold=patches(1)%cgrid%coordinates_x) 
        coordinates_phi = 0.0_dp
        coordinates_theta = 0.0_dp

        do k = 1, 6
            do i = 1-Ngz, Nx+Ngz
                do j = 1-Ngz, Ny+Ngz
                    
                    call convert_comp_to_sphere(k,patches(k)%cgrid%coordinates_x(i,j),patches(k)%cgrid%coordinates_y(i,j),xp,yp)

                    coordinates_theta(i,j) = xp
                    coordinates_phi(i,j) = yp

                end do
            end do
            patches(k)%cgrid%coordinates_theta = coordinates_theta
            patches(k)%cgrid%coordinates_phi = coordinates_phi
            
        end do

        print *, "Physical grids created successfully!"
        print *, " "


    end subroutine create_physical_grid



end module cubed_sphere_mod