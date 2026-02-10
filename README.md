# CubedSphere_Fortran
A Fortran library to solve hyperbolic PDEs with S2 spatial topology using finite volume methods. This code is based on the equiangular gnomic decomposition described in the paper Ronchi et al. 1996 (https://www.sciencedirect.com/science/article/abs/pii/S0021999196900479)

This library is a work in progress and it may contain bugs/errors! It currently only has one example implementation of advection around a sphere using 2nd-order TVD central upwind finite volume methods. 


## Usage

To run the advection example, navigate to the folder /examples/advection and run
```
make 
```
This should compile the main cubed sphere library as well as the local advection modules. 

After compiling the code, a simulation can be run using the python file run_sim.py. This script creates a namelist file with the simulation parameters and takes the following the command line arguments:

N - The number of grid cells in both x and y directions. (The current implementation assumes the same number of points along both directions to simplify interpolation at ghost points) <br/>
f - The name of the file to be saved (Need to include the .hdf5 extension in this argument! e.g. -f results.hdf5 will save an hdf5 file called results. The file path in hdf_io_mod.f90 for saved HDF5 files will also need to be modified for your system.)

For example, a simulation with a 100x100 resolution on each coordinate patch can be run using 
```
python3 -O run_sim.py -N 100 -f output.hdf5 
```
The results of the simulation are saved in the HDF5 file output.hdf which is located in the folder /examples/advection/HDF_Files.

## To do:

* Implement Jacobian transformations for boundary data of vector/tensor quantities
* Implement high-order reconstruction routines (e.g. WENO)
* Parallelise the main evolution routines
* Mesh refinement?
