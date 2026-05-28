module simulation_mod
    use real_type_mod, only: dp
    use patch_mod
    use timestepping_mod, only: rk4, rk3, initialise_rk_arrays
    use hdf5_IO_mod
    use compute_norms_mod
    use diff_op_mod, only: FD3_C4
    implicit none

    ! public
    ! private


    type :: simulation 

    real(dp) :: CFL, t0, tend
    type(patch) :: patches(6)
    character(len=128) :: filename
    

    contains 
    
    procedure :: evolve_system
    

    end type simulation


    contains

    subroutine evolve_system(this)
        implicit none
        class(simulation), intent(inout) :: this
        integer :: p, Nx, Ny, Nvar 
        real(dp) :: dt, tsave, CS_max

        !# File and Storage Buffer Variables
        integer, parameter :: buffer_size = 1000
        real(dp), allocatable :: solution_buffer(:,:,:,:,:), du(:,:,:,:), norm(:)
        real(dp) :: time_buffer(buffer_size), l2norm_buffer(3,buffer_size), &
                    h3_x_norm_buffer(3,buffer_size), h3_y_norm_buffer(3,buffer_size), &
                    entropy_norm_buffer(buffer_size)
        real(dp) :: l2_initial(3), h3_x_initial(3), h3_y_initial(3)
        real(dp), allocatable :: entropy_initial(:,:,:), entropy(:,:,:)
        real(dp) :: norm_ratio
        integer :: buffer_index
        integer :: steps, step_count
        ! Timing variables
        integer :: beginning, end
        real(dp) :: rate


        Nx = this%patches(1)%cgrid%Nx
        Ny = this%patches(1)%cgrid%Ny
        Ngz = this%patches(1)%cgrid%Ngz
        Nvar = this%patches(1)%system%Nvar

        !-----------------------------
        ! HDF Setup
        !-----------------------------

        ! Allocate buffer and save initial data
        buffer_index = 1
        allocate(solution_buffer(6, Nx, Ny, Nvar, buffer_size))
        allocate(du(6, 1:Nx, 1:Ny, Nvar)) ! Allocate temproray derivative array
        allocate(norm(Nvar)) ! Allocate norm array
        allocate(entropy_initial(6, 1:Nx, 1:Ny))
        allocate(entropy(6, 1:Nx, 1:Ny))
        
        do p = 1,6
            solution_buffer(p,:,:,:, buffer_index) = this%patches(p)%tl_current%soln(1:Nx,1:Ny,:)
            call this%patches(p)%system%compute_entropy(this%patches(p)%cgrid, this%patches(p)%tl_current%soln)! Need to call RHS once to compute entropy
            entropy_initial(p,:,:) = this%patches(p)%system%entropy
        end do 

        
        ! Compute norms
        call compute_l2_norm_max(this%patches,solution_buffer(:,:,:,:,buffer_index),norm)
        l2norm_buffer(:,buffer_index) = norm
        l2_initial = norm

        call FD3_C4(this%patches(1)%cgrid%dx,Nx,1,solution_buffer(:,:,:,:,buffer_index),du)
        call compute_l2_norm_max(this%patches,du,norm)
        h3_x_norm_buffer(:,buffer_index) = norm
        h3_x_initial = norm

        call FD3_C4(this%patches(1)%cgrid%dx,Nx,2,solution_buffer(:,:,:,:,buffer_index),du)
        call compute_l2_norm_max(this%patches,du,norm)
        h3_y_norm_buffer(:,buffer_index) = norm
        h3_y_initial = norm

        ! Compute integral of entropy minus initial value
        call compute_integral_abs(this%patches,entropy_initial-entropy_initial,norm(1))
        entropy_norm_buffer(buffer_index) = norm(1)

        ! Adjust how frequently we save data
        tsave = 0.01_dp ! Save every tsave increments of coordinate time

        ! step_count = 10 ! Save every step_count amount of time steps


        ! Initialise HDF5 File
        call initialise_hdf(trim(this%filename),this%patches,buffer_size)


        !-----------------------------
        ! Set initial timestep
        !-----------------------------

        ! Set timestep - This needs to be updated to account for characteristic speeds etc.
        dt = this%CFL * this%patches(1)%cgrid%dx


        !-----------------------------
        ! Main Evolution Loop
        !-----------------------------

        !Timing code
        call system_clock(beginning, rate)

        ! Initialise Runge-Kutta arrays
        call initialise_rk_arrays(this%patches)

        do while (this%t0 < this%tend)

            ! Adjust timestep by size of characteristic speeds
            CS_max = 0.0_dp

            
            do p = 1, 6
                ! Access the speed stored in each patch's specific system instance
                CS_max = max(CS_max, this%patches(p)%system%CS_x, this%patches(p)%system%CS_y)
            end do

            dt = min(this%CFL*this%patches(1)%cgrid%dx/CS_max,&
                    this%CFL*this%patches(1)%cgrid%dx)


            ! Force code to finish at correct time
            if (this%t0 + dt > this%tend) then
                dt = this%tend - this%t0
            end if

            ! Force code to save every tsave interval
            if (this%t0 + dt > tsave) then
                dt = tsave - this%t0
            end if

            steps = steps + 1


            ! Update solution using Runge Kutta routine
            call rk4(this%patches,dt)


            ! Update time after a single timestep
            ! This needs to be cleaned up! Don't need to store time in simulation and patches (why is each patch storing time twice?)
            this%t0 = this%t0 + dt
            do p = 1,6
                this%patches(p)%tl_current%t = this%patches(p)%tl_current%t + dt
                this%patches(p)%t = this%patches(p)%t + dt
            end do


            !# Save solution data every X timesteps
            ! if (steps == step_count) then 
            !     buffer_index = buffer_index + 1
            !     do p = 1,6
            !         solution_buffer(p,:,:,:, buffer_index) = this%patches(p)%tl_current%soln(1:Nx,1:Ny,:)
            !     end do 

            !     time_buffer(buffer_index) = this%t0
            !     tsave = tsave + 0.01_dp
            !     ! print *, "t is", this%t0
            !     ! print *, "dt is", dt
            !     ! print *, " "
                
            !     ! Save buffer array to file when full
            !     if (buffer_index == buffer_size) then
            !         call write_to_hdf(solution_buffer,time_buffer,buffer_index,Nx,Ny,Nvar)
            !         buffer_index = 0
            !     end if
                    
            !     steps = 0
            ! end if

            
            !# Future Saving
            if (this%t0 >= tsave) then 
                buffer_index = buffer_index + 1
                do p = 1,6
                    solution_buffer(p,:,:,:, buffer_index) = this%patches(p)%tl_current%soln(1:Nx,1:Ny,:)
                    ! entropy(p,:,:) = this%patches(p)%system%entropy ! Update entropy array
                    ! Recompute entropy from the final accepted solution, not from the last RK stage
                    call this%patches(p)%system%compute_entropy(this%patches(p)%cgrid,this%patches(p)%tl_current%soln)
                    entropy(p,:,:) = this%patches(p)%system%entropy(1:Nx,1:Ny) - entropy_initial(p,:,:)
                end do 

                time_buffer(buffer_index) = this%t0
                tsave = tsave + 0.01_dp
                ! print *, "t is", this%t0
                ! print *, "dt is", dt
                ! print *, " "

                !---------------------------------
                !Compute norms, update buffers
                !---------------------------------
                call compute_l2_norm_max(this%patches,solution_buffer(:,:,:,:,buffer_index),norm)
                l2norm_buffer(:,buffer_index) = norm

                call FD3_C4(this%patches(1)%cgrid%dx,Nx,1,solution_buffer(:,:,:,:,buffer_index),du)
                call compute_l2_norm_max(this%patches,du,norm)
                h3_x_norm_buffer(:,buffer_index) = norm

                call FD3_C4(this%patches(1)%cgrid%dx,Nx,2,solution_buffer(:,:,:,:,buffer_index),du)
                call compute_l2_norm_max(this%patches,du,norm)
                h3_y_norm_buffer(:,buffer_index) = norm


                ! Compute integral of entropy minus initial value
                call compute_integral_abs(this%patches,entropy,norm(1))
                entropy_norm_buffer(buffer_index) = norm(1)


                ! If norms ratios pass threshold, end simulation
                ! H3_ratio = (h3_x_norm_buffer(1,buffer_index)**(2) + h3norm_buffer(2,buffer_index)**(2))/((h3_initial(1)**(2) + h3_initial(2)**(2)))
                norm_ratio = ((h3_x_norm_buffer(1,buffer_index)**(2) + h3_x_norm_buffer(2,buffer_index)**(2)+ h3_x_norm_buffer(3,buffer_index)**(2) &
                                + h3_y_norm_buffer(1,buffer_index)**(2) + h3_y_norm_buffer(2,buffer_index)**(2)+ h3_y_norm_buffer(3,buffer_index)**(2))/(l2norm_buffer(1,buffer_index)**(2) + l2norm_buffer(2,buffer_index)**(2) + l2norm_buffer(3,buffer_index)**(2)))/&
                            ((h3_x_initial(1)**(2) + h3_x_initial(2)**(2) + h3_x_initial(3)**(2)+ h3_y_initial(1)**(2) + h3_y_initial(2)**(2) + h3_y_initial(3)**(2))/(l2_initial(1)**(2) + l2_initial(2)**(2) + l2_initial(3)**(2)))
                

                ! Save parameter values and outcome to csv file            
                ! if (norm_ratio >= 1e5_dp) then

                !     print *, "Shock threshold met"
                !     ! outcome = 1 ! outcome = 1 for shock
                !     ! open(unit=10, file="parameter_sweep.csv", status="unknown", &
                !     !     action="write", position="append")
                !     ! write(10, '(i0, ",", f10.6, ",", f10.6, ",", f10.6, ",", i0)') &
                !     !         Nx, aux1, aux2, aux3, outcome

                !     close(10)
                !     exit

                ! else if (norm_ratio <= 1e-5_dp) then

                !     print *, "Stability threshold met"
                !     ! outcome = 2 ! outcome = 2 for stability
                !     ! open(unit=10, file="parameter_sweep.csv", status="unknown", &
                !     !     action="write", position="append")
                !     ! write(10, '(i0, ",", f10.6, ",", f10.6, ",", f10.6, ",", i0)') &
                !     !         Nx, aux1, aux2, aux3, outcome

                !     close(10)
                !     exit

                ! end if


                ! ! End simulation after 2.5 hours of computing time
                ! call system_clock(end)
                ! if (real(end - beginning)/real(rate) > 9000.0_dp) then
                !     print *, "Computing time exceeded without outcome"
                !     print *, "Ending simulation...."

                !     ! outcome = 0 ! outcome = 0 for time out
                !     ! open(unit=10, file="parameter_sweep.csv", status="unknown", &
                !     !     action="write", position="append")
                !     ! write(10, '(i0, ",", f10.6, ",", f10.6, ",", f10.6, ",", i0)') &
                !     !         Nx, aux1, aux2, aux3, outcome

                !     close(10)
                !     exit

                ! end if
                
                ! Save buffer array to file when full
                if (buffer_index == buffer_size) then
                    call write_to_hdf(solution_buffer,time_buffer,l2norm_buffer,h3_x_norm_buffer,h3_y_norm_buffer,entropy_norm_buffer,buffer_index,Nx,Ny,Nvar)
                    buffer_index = 0
                end if
                
            end if


        end do

        ! Save any remaining data in buffer array
        if (buffer_index > 0) then
            call write_to_hdf(solution_buffer,time_buffer,l2norm_buffer,h3_x_norm_buffer,h3_y_norm_buffer,entropy_norm_buffer,buffer_index,Nx,Ny,Nvar)
        end if

        ! Close HDF file
        call close_hdf()
        deallocate(solution_buffer)


    end subroutine evolve_system



    subroutine initialise_simulation(patches,CFL,t0, tend, filename, sim_obj)
        implicit none
        type(patch), intent(in) :: patches(6)
        type(simulation), intent(out) :: sim_obj
        real(dp) :: CFL, t0, tend
        character(len=128) :: filename
        
        sim_obj%patches = patches
        sim_obj%CFL = CFL
        sim_obj%t0 = t0
        sim_obj%tend = tend
        sim_obj%filename = filename
        

        
    end subroutine initialise_simulation
    
    
end module simulation_mod