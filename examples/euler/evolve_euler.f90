program evolve_euler
use real_type_mod, only: dp
use grid_mod
use patch_mod
use cubed_sphere_mod
use read_parameters_mod
use interp_boundary_mod
use jacobian_mod
use simulation_mod
use euler_mod
use euler_initial_data_mod


implicit none
type(patch) :: patches(6)
type(euler) :: euler_sys
type(simulation) :: euler_simulation
integer :: beginning, end
real(dp) :: rate

!Timing code
call system_clock(beginning, rate)

!#######################################
!# Load Simulation Parameters
!#######################################
call read_params()

call euler_sys%system_init()

call create_cubed_sphere(Nx,Ny,Ngz,euler_sys,t0,patches)

call create_physical_grid(patches)

call compute_interp_weights(patches)

call compute_patch_jacobians(patches)

call initialise_euler_data(patches)


!Initialise simulation
! call initialise_simulation(patches,0.25_dp,t0,tend,filename,euler_simulation)

! call euler_simulation%evolve_system()

call system_clock(end)
print *, "elapsed time: ", real(end - beginning) / real(rate)


end program evolve_euler




