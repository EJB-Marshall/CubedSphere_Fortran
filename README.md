# CubedSphere_Fortran
A Fortran library to solve hyperbolic PDEs with S2 spatial topology using finite volume methods. This code is based on the equiangular gnomic decomposition described in the 1996 paper by Ronchi et al. (https://www.sciencedirect.com/science/article/abs/pii/S0021999196900479)

This library is a work in progress and it may contain bugs/errors! It currently has implementations of the advection equation and the relativistic Euler equations on fixed decelerated FLRW spacetimes. The code was designed to use central upwind finite volume methods with 2nd-order TVD or 5th order WENO reconstruction, however it is also straightforward to use standard finite difference methods. 

## Usage

To run the advection example, navigate to the folder /examples/advection and run
```
make 
```
This should compile the main cubed sphere library as well as the local advection modules. 

After compiling the code, a simulation can be run using the python file run_sim.py. This script creates a namelist file with the simulation parameters and takes the following the command line arguments:

N - The number of grid cells in both x and y directions. (The current implementation assumes the same number of points along both directions to simplify interpolation at ghost points) <br/>
f - The name of the HDF5 file to be saved (Need to include the .hdf5 extension in this argument! e.g. -f results.hdf5 will save an hdf5 file called results.)

For example, a simulation with a 100x100 resolution on each coordinate patch can be run using 
```
python3 -O run_sim.py -N 100 -f output.hdf5 
```
The results of the simulation are saved to the file output.hdf5 in the folder /examples/advection/HDF_Files.

The code is compiled using OpenMP by default. Currently this is only used in the Runge-Kutta subroutines when computing the RHS of the PDE. On a 2021 Macbook Pro with M1 Pro chip, using 6 threads resulted in an approx 2.5-3 times speed up for the advection equation with a resolution of 6x200x200.

There is also a bare bones python script plot_patch.py to plot the results.

## To do:

* Verify implementation of Jacobian transformations
* Update HDF IO module to save norm of solution only
* Further speed optimisations...
* Mesh refinement?
