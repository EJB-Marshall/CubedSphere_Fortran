import subprocess
import numpy as np
import argparse
import sys



#######################################
#Parser Settings
#######################################

# Initialise parser
parser = argparse.ArgumentParser(description=\
"""This program is used to initialise parameters and run simulations. """)

# Parse files
parser.add_argument('-N', type=int,help=\
"""The number of grid points.""")
parser.add_argument('-f','-file', help=\
"""The name of the hdf file to be produced.""")
parser.add_argument('-R','-r', type=float, default = 1.0, help=\
"""The radius of the sphere.""")
parser.add_argument('-K', type=float,help=\
"""The sound speed parameter of the fluid.""")
parser.add_argument('-sigma','-Sigma', type=float,help=\
"""The expnasion parameter for the background spacetime.""")
args = parser.parse_args()


#Check Inputs
if args.N is None:
    print("Error: argument -N is required.")
    sys.exit(1)
if args.f is None:
    print("Error: argument -f is required.")
    sys.exit(1)
if args.K is None:
    print("Error: argument -K is required.")
    sys.exit(1)
if args.sigma is None:
    print("Error: argument -sigma is required.")
    sys.exit(1)

### Define Grid/Simulation/Aux Parameters

nml_1 = "&Grid_Params"
Nx = args.N
Ny = args.N
Ngz = 3


nml_2 = "&Sim_Params"
t0 = 0.0
tend = 10.0
filename = args.f
R = args.R

nml_3 = "&Aux_Params"
aux1 = args.K
aux2 = args.sigma
aux3 = 0.0


### Create namelist file
f = open("params.nml","w")

f.write(nml_1+"\n")
f.write("Nx = " + str(Nx) + "\n")
f.write("Ny = " + str(Ny) + "\n")
f.write("Ngz = " + str(Ngz) + "\n")
f.write("/\n")
f.write("\n")
f.write(nml_2+"\n")
f.write("t0 = " + str(t0) + "\n")
f.write("tend = " + str(tend) + "\n")
f.write("filename = '" + str(filename) + "'" + "\n")
f.write("/\n")
f.write(nml_3+"\n")
f.write("aux1 = " + str(aux1) + "\n")
f.write("aux2 = " + str(aux2) + "\n")
f.write("aux3 = " + str(aux3) + "\n")
f.write("/\n")
f.close() # Need to close namelist file before running Fortran!


### Run our Fortran script
subprocess.run("./main")
