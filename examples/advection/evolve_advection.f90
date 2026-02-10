program evolve_advection
use real_type_mod, only: dp
use advection_mod
use grid_mod
use patch_mod
use cubed_sphere_mod
use read_parameters_mod
use interp_boundary_mod
use advection_initial_data_mod
use simulation_mod

implicit none
type(patch) :: patches(6)
type(advection) :: advection_sys
type(simulation) :: advec_simulation
integer :: beginning, end
real(dp) :: rate

!Timing code
call system_clock(beginning, rate)

!#######################################
!# Load Simulation Parameters
!#######################################
call read_params()

call advection_sys%system_init()

call advection_sys%initialise_streamfunc(Nx,Ny,Ngz)

call create_cubed_sphere(Nx,Ny,Ngz,advection_sys,t0,patches)

call create_physical_grid(patches)

call compute_interp_weights(patches)

call initialise_advection_data(patches)


!Initialise simulation
call initialise_simulation(patches,0.25_dp,t0,tend,filename,advec_simulation)


call advec_simulation%evolve_system()

call system_clock(end)
print *, "elapsed time: ", real(end - beginning) / real(rate)


end program evolve_advection




