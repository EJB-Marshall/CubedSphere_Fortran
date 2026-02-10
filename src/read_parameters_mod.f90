module read_parameters_mod
    use real_type_mod, only: dp
    implicit none
    integer :: Nx, Ny, Ngz
    real(dp) :: t0, tend
    character(len=128) :: filename

    public t0, tend, Nx, Ny, Ngz, read_params, filename
    private 

    contains

    subroutine read_params 
        implicit none

        ! Load in parameters from namelist
        namelist /Grid_Params/ Nx, Ny, Ngz 
        namelist /Sim_Params/ t0, tend, filename

        open(file='params.nml',status='old',unit=10,action='read')
        read(10,nml=Grid_Params)
        read(10,nml=Sim_Params)
        close(10)

    
    end subroutine read_params


end module read_parameters_mod