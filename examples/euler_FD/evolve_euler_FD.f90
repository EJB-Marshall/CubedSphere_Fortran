program evolve_euler_FD
use real_type_mod, only: dp
use grid_mod
use patch_mod
use cubed_sphere_mod
use read_parameters_mod
use interp_boundary_mod
use jacobian_mod
use simulation_mod
use euler_FD_mod
use euler_FD_initial_data_mod
use coordinate_conversions_mod


implicit none
type(patch) :: patches(6)
type(euler_FD) :: euler_FD_sys
type(simulation) :: euler_FD_simulation
integer :: beginning, end
real(dp) :: rate
! real(dp) :: xp, yp, xc, yc, X, Y, delta, C, D
! real(dp) :: Jac_C2S(2,2)
! real(dp) :: Jac_S2C(2,2), Jac_prod(2,2)

!Timing code
call system_clock(beginning, rate)

!#######################################
!# Load Simulation Parameters
!#######################################
call read_params()

call euler_FD_sys%system_init()

call create_cubed_sphere(Nx,Ny,Ngz,euler_FD_sys,t0,patches)

call create_physical_grid(patches)

call compute_interp_weights(patches)

call compute_patch_jacobians(patches)

call initialise_euler_FD_data(patches)


! Test Jacobian Matrix
! xp = patches(1)%cgrid%coordinates_theta(Nx+1,1)
! yp = patches(1)%cgrid%coordinates_phi(Nx+1,1)

! call convert_sphere_to_comp(2,xp,yp,xc,yc)
! X = tan(xc)
! Y = tan(yc)
! delta = 1 + X**(2.0_dp) + Y**(2.0_dp)
! C = sqrt(1 + X**(2.0_dp) )
! D= sqrt(1 + Y**(2.0_dp) )

! Jac_C2S(1,1) = (X*Y*C)/(delta)
! Jac_C2S(1,2) = -(D**(2.0_dp)*C)/(delta)
! Jac_C2S(2,1) = 1.0_dp
! Jac_C2S(2,2) = 0.0_dp

! call convert_sphere_to_comp(1,xp,yp,xc,yc)
! X = tan(xc)
! Y = tan(yc)
! delta = 1 + X**(2.0_dp) + Y**(2.0_dp)
! C = sqrt(1 + X**(2.0_dp) )
! D= sqrt(1 + Y**(2.0_dp) )

! Jac_S2C(1,1) = 0.0_dp
! Jac_S2C(1,2) = 1.0_dp
! Jac_S2C(2,1) = -delta/(C*D**(2.0_dp))
! Jac_S2C(2,2) = (X*Y)/(D**(2.0_dp))

! Jac_Prod = matmul(Jac_C2S,Jac_S2C)

! print *, Jac_prod(1,1), Jac_prod(1,2)
! print *, Jac_prod(2,1), Jac_prod(2,2)
! print *,  " "
! print *, patches(1)%Jacobian_E(1,1,1,1), patches(1)%Jacobian_E(1,1,1,2)
! print *, patches(1)%Jacobian_E(1,1,2,1), patches(1)%Jacobian_E(1,1,2,2)




!Initialise simulation
call initialise_simulation(patches,0.25_dp,t0,tend,filename,euler_FD_simulation)

call euler_FD_simulation%evolve_system()

call system_clock(end)
print *, "elapsed time: ", real(end - beginning) / real(rate)


end program evolve_euler_FD




