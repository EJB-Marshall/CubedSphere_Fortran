module timestepping_mod
    use real_type_mod, only: dp
    use read_parameters_mod, only: Nx, Ny, Ngz
    use boundary_data_mod
    use interp_boundary_mod, only: interp_ghost_points
    use jacobian_mod, only: transform_vectors
    use patch_mod
    implicit none

    real(dp), allocatable :: y0(:,:,:,:), y1(:,:,:,:), y2(:,:,:,:), y3(:,:,:,:)
    real(dp), allocatable :: k1(:,:,:,:), k2(:,:,:,:), k3(:,:,:,:), k4(:,:,:,:)


    contains

    !-------------------------------
    ! Initialise RK Arrays
    !--------------------------------
    
    ! This routine means we allocate the temporary arrays once
    ! at the start of the evolution loop. 
    subroutine initialise_rk_arrays(patches)
        implicit none
        type(patch) :: patches(6)

        ! Substep arrays
        allocate(y0(6,1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz,patches(1)%system%Nvar))
        allocate(y1(6,1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz,patches(1)%system%Nvar))
        allocate(y2(6,1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz,patches(1)%system%Nvar))
        allocate(y3(6,1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz,patches(1)%system%Nvar))

        ! RHS arrays
        allocate(k1(6,1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz,patches(1)%system%Nvar))
        allocate(k2(6,1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz,patches(1)%system%Nvar))
        allocate(k3(6,1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz,patches(1)%system%Nvar))
        allocate(k4(6,1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz,patches(1)%system%Nvar))


    end subroutine initialise_rk_arrays


    !#######################################
    !# "Classic" RK4 Solver
    !#######################################
    subroutine rk4(patches,dt)
        implicit none
        type(patch), intent(inout) :: patches(6)
        real(dp), intent(in) :: dt
        real(dp) :: t0
        ! real(dp) :: y0(6,1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz,patches(1)%system%Nvar)
        ! real(dp) :: k1(6,1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz,patches(1)%system%Nvar), &
        !             k2(6,1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz,patches(1)%system%Nvar), &
        !             k3(6,1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz,patches(1)%system%Nvar), & 
        !             k4(6,1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz,patches(1)%system%Nvar)! Runge-Kutta Substeps
        ! real(dp) :: y1(6,1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz,patches(1)%system%Nvar), & 
        !             y2(6,1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz,patches(1)%system%Nvar), &
        !             y3(6,1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz,patches(1)%system%Nvar)
        integer :: p, k 

        ! Initialise substep arrays
        ! k1(:,:,:,:) = 0.0_dp
        ! k2(:,:,:,:) = 0.0_dp
        ! k3(:,:,:,:) = 0.0_dp
        ! k4(:,:,:,:) = 0.0_dp

        ! y0(:,:,:,:) = 0.0_dp
        ! y1(:,:,:,:) = 0.0_dp
        ! y2(:,:,:,:) = 0.0_dp
        ! y3(:,:,:,:) = 0.0_dp

        t0 = patches(1)%tl_current%t
        !$omp parallel do default(shared) private(p) schedule(static,1)
        do p = 1,6
                y0(p,:,:,:) = patches(p)%tl_current%soln
        end do
        !$omp end parallel do

        call update_ghost_points(y0) ! Update Boundary Conditions
        call interp_ghost_points(patches,y0) ! Interpolate new boundary data
        if (patches(1)%system%Nvec > 0) then ! Transform vector ghost data using Jacobian, if necessary
            call transform_vectors(patches,y0)
        end if


        ! Step 1
        !$omp parallel do default(shared) private(p) schedule(static,1)
        do p = 1,6
            call patches(p)%system%compute_rhs(t0,y0(p,:,:,:),patches(p)%cgrid,p,k1(p,:,:,:))
            y1(p,:,:,:) = y0(p,:,:,:) + 0.5_dp*dt*k1(p,:,:,:)
        end do
        !$omp end parallel do

        call update_ghost_points(y1) ! Update Boundary Conditions
        call interp_ghost_points(patches,y1) ! Interpolate new boundary data
        if (patches(1)%system%Nvec > 0) then ! Transform vector ghost data using Jacobian, if necessary
            call transform_vectors(patches,y1)
        end if
        
        ! Step 2
        !$omp parallel do default(shared) private(p) schedule(static,1)
        do p = 1,6
            call patches(p)%system%compute_rhs(t0+0.5_dp*dt,y1(p,:,:,:),patches(p)%cgrid,p,k2(p,:,:,:))
            y2(p,:,:,:) = y0(p,:,:,:) + 0.5_dp*dt*k2(p,:,:,:)
        end do
        !$omp end parallel do

        call update_ghost_points(y2) ! Update Boundary Conditions
        call interp_ghost_points(patches,y2) ! Interpolate new boundary data
        if (patches(1)%system%Nvec > 0) then ! Transform vector ghost data using Jacobian, if necessary
            call transform_vectors(patches,y2)
        end if

        ! Step 3
        !$omp parallel do default(shared) private(p) schedule(static,1)
         do p = 1,6
            call patches(p)%system%compute_rhs(t0+0.5_dp*dt,y2(p,:,:,:),patches(p)%cgrid,p,k3(p,:,:,:))
            y3(p,:,:,:) = y0(p,:,:,:) + dt*k3(p,:,:,:)
        end do
        !$omp end parallel do
 
        call update_ghost_points(y3) ! Update Boundary Conditions
        call interp_ghost_points(patches,y3) ! Interpolate new boundary data
        if (patches(1)%system%Nvec > 0) then ! Transform vector ghost data using Jacobian, if necessary
            call transform_vectors(patches,y3)
        end if

        ! Step 4
        !$omp parallel do default(shared) private(p) schedule(static,1)
         do p = 1,6
            call patches(p)%system%compute_rhs(t0+dt,y3(p,:,:,:),patches(p)%cgrid,p,k4(p,:,:,:))
            y0(p,:,:,:) = y0(p,:,:,:) + dt*((1.0_dp/6.0_dp)*k1(p,:,:,:) + (1.0_dp/3.0_dp)*k2(p,:,:,:) &
                            + (1.0_dp/3.0_dp)*k3(p,:,:,:)  + (1.0_dp/6.0_dp)*k4(p,:,:,:))
        end do
        !$omp end parallel do

        
        ! Update current timelevel array
        !$omp parallel do default(shared) private(p) schedule(static,1)
        do p = 1,6
            patches(p)%tl_current%soln = y0(p,:,:,:)
        end do
        !$omp end parallel do

    end subroutine rk4


    !#######################################
    !# SSP RK3 Solver
    !#######################################
    subroutine rk3(patches,dt)
        implicit none
        type(patch), intent(inout) :: patches(6)
        real(dp), intent(in) :: dt
        real(dp) :: t0
        ! real(dp) :: y0(6,1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz,patches(1)%system%Nvar)
        ! real(dp) :: k1(6,1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz,patches(1)%system%Nvar), &
        !             k2(6,1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz,patches(1)%system%Nvar), &
        !             k3(6,1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz,patches(1)%system%Nvar)
        ! real(dp) :: y1(6,1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz,patches(1)%system%Nvar), & 
        !             y2(6,1-Ngz:Nx+Ngz,1-Ngz:Ny+Ngz,patches(1)%system%Nvar)
        integer :: p 

        ! Initialise substep arrays
        k1(:,:,:,:) = 0.0_dp
        k2(:,:,:,:) = 0.0_dp
        k3(:,:,:,:) = 0.0_dp

        y1(:,:,:,:) = 0.0_dp
        y2(:,:,:,:) = 0.0_dp

        t0 = patches(1)%tl_current%t
        !$omp parallel do default(shared) private(p) schedule(static,1)
        do p = 1,6
            y0(p,:,:,:) = patches(p)%tl_current%soln
            
        end do
        !$omp end parallel do


        call update_ghost_points(y0)
        call interp_ghost_points(patches,y0) 
        if (patches(1)%system%Nvec > 0) then ! Transform vector ghost data using Jacobian, if necessary
            call transform_vectors(patches,y0)
        end if

        ! Step 1
        !$omp parallel do default(shared) private(p) schedule(static,1)
        do p = 1,6
            call patches(p)%system%compute_rhs(t0,y0(p,:,:,:),patches(p)%cgrid,p,k1(p,:,:,:))
            y1(p,:,:,:) = y0(p,:,:,:) + dt*k1(p,:,:,:)
        end do
        !$omp end parallel do
                
        call update_ghost_points(y1) ! Update Boundary Conditions
        call interp_ghost_points(patches,y1) ! Interpolate new boundary data
        if (patches(1)%system%Nvec > 0) then ! Transform vector ghost data using Jacobian, if necessary
            call transform_vectors(patches,y1)
        end if
        
        ! Step 2
        !$omp parallel do default(shared) private(p) schedule(static,1)
        do p = 1,6
            call patches(p)%system%compute_rhs(t0+dt,y1(p,:,:,:),patches(p)%cgrid,p,k2(p,:,:,:))
            y2(p,:,:,:) = y0(p,:,:,:) + 0.25_dp*dt*(k2(p,:,:,:) +k1(p,:,:,:))
        end do
        !$omp end parallel do

        call update_ghost_points(y2) ! Update Boundary Conditions
        call interp_ghost_points(patches,y2) ! Interpolate new boundary data
        if (patches(1)%system%Nvec > 0) then ! Transform vector ghost data using Jacobian, if necessary
            call transform_vectors(patches,y2)
        end if


        ! Step 3
        !$omp parallel do default(shared) private(p) schedule(static,1)
         do p = 1,6
            call patches(p)%system%compute_rhs(t0+0.5_dp*dt,y2(p,:,:,:),patches(p)%cgrid,p,k3(p,:,:,:))
            y0(p,:,:,:) = y0(p,:,:,:) + dt*((1.0_dp/6.0_dp)*k1(p,:,:,:) + (1.0_dp/6.0_dp)*k2(p,:,:,:) &
                            + (2.0_dp/3.0_dp)*k3(p,:,:,:))
        end do
        !$omp end parallel do

        ! call update_ghost_points(patches,y0) ! Update Boundary Conditions
        ! ! call interp_ghost_points(patches,y0) ! Interpolate new boundary data

        
        ! Update current timelevel array
        !$omp parallel do default(shared) private(p) schedule(static,1)
        do p = 1,6
            patches(p)%tl_current%soln = y0(p,:,:,:)
        end do
        !$omp end parallel do

    end subroutine rk3


end module timestepping_mod