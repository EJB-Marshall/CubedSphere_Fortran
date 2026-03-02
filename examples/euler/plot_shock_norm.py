import numpy as np
import h5py
from scipy import integrate
import matplotlib.pyplot as plt
from scipy.optimize import newton
from scipy.interpolate import CubicSpline



############################################################################
# Calculate finite differences
############################################################################

def Dx(f,dx):
    """ This function calculates the first derivative
        using a 2nd or 4th order central finite difference stencil"""
    h = dx
    n = np.shape(f)[0]
    df = np.zeros(np.shape(f))

    # # #2nd Order Central Finite Difference
    df[1:n-1] = (-f[0:n-2]+f[2:n])/(2*h)

    #Periodic Boundary Condition
    df[0] = (-f[n-1]+f[1])/(2*h)
    df[n-1] = (-f[n-2]+f[0])/(2*h)

    # #4th Order Central Finite Difference
    # df[2:n-2] = (f[0:n-4]-8*f[1:n-3]+8*f[3:n-1]-f[4:n])/(12*h)

    # #Periodic Boundary Condition
    # df[1] = (f[n-1]-8*f[0]+8*f[2]-f[3])/(12*h)
    # df[0] = (f[n-2]-8*f[n-1]+8*f[1]-f[2])/(12*h)
    # df[n-2] = (f[n-4]-8*f[n-3]+8*f[n-1]-f[0])/(12*h)
    # df[n-1] = (f[n-3]-8*f[n-2]+8*f[0]-f[1])/(12*h)

    return df



def DxF(f,dx):
    """ This function calculates the first derivative
        using a 2nd order forward finite difference stencil and backward stencil at right boundary"""
    h = dx
    n = np.shape(f)[0]
    df = np.zeros(np.shape(f))

    # #2nd Order
    # df[0:n-2] = (-3/2*f[0:n-2]+2*f[1:n-1]-0.5*f[2:n])/h
    # df[0] = (-3/2*f[0]+2*f[1]-0.5*f[2])/h
    # df[n-2] = (3/2*f[n-2]-2*f[n-3]+0.5*f[n-4])/h
    # df[n-1] = (3/2*f[n-1]-2*f[n-2]+0.5*f[n-3])/h
    

    # #4th Order 
    df[0] = (-25/12*f[0]+4*f[1]-3*f[2]+4/3*f[3]-1/4*f[4])/h
    df[1] = (-25/12*f[1]+4*f[2]-3*f[3]+4/3*f[4]-1/4*f[5])/h
    df[2:n-2] = (1/12*f[0:n-4]-2/3*f[1:n-3]+2/3*f[3:n-1]-1/12*f[4:n])/h
    df[n-2] = (25/12*f[n-2]-4*f[n-3]+3*f[n-4]-4/3*f[n-5]+1/4*f[n-6])/h
    df[n-1] = (25/12*f[n-1]-4*f[n-2]+3*f[n-3]-4/3*f[n-4]+1/4*f[n-5])/h

    return df

def Dx3(f,dx):
    """ This function calculates the third derivative
        using a 4th order central finite difference stencil"""
    h = dx
    n = np.shape(f)[0]
    df = np.zeros(np.shape(f))

    
    #4th Order Central Finite Difference
    df[3:n-3] = (1/8*f[0:n-6]-1*f[1:n-5]+13/8*f[2:n-4]\
                 -13/8*f[4:n-2]+1*f[5:n-1]-1/8*f[6:n])/(h**3)

    #Periodic Boundary Condition
    df[2] = (1/8*f[-1]-1*f[0]+13/8*f[1]\
                 -13/8*f[3]+1*f[4]-1/8*f[5])/(h**3)
    df[1] = (1/8*f[-2]-1*f[-1]+13/8*f[0]\
                 -13/8*f[2]+1*f[3]-1/8*f[4])/(h**3)
    df[0] = (1/8*f[-3]-1*f[-2]+13/8*f[-1]\
                 -13/8*f[1]+1*f[2]-1/8*f[3])/(h**3)
    
    df[n-3] = (1/8*f[n-6]-1*f[n-5]+13/8*f[n-4]\
                 -13/8*f[n-2]+1*f[n-1]-1/8*f[0])/(h**3)
    df[n-2] = (1/8*f[n-5]-1*f[n-4]+13/8*f[n-3]\
                 -13/8*f[n-1]+1*f[0]-1/8*f[1])/(h**3)
    df[n-1] = (1/8*f[n-4]-1*f[n-3]+13/8*f[n-2]\
                 -13/8*f[0]+1*f[1]-1/8*f[2])/(h**3)
    
    return df

def Dx4(f,dx):
    """ Computes periodic 4th derivative for artificial viscosity terms
      Inputs: f - function to be differentiated
                r - Grid instance"""
    
    n = np.shape(f)[0]
    df = np.zeros(np.shape(f))

    h = dx
    df[2:n-2] = (1*f[0:n-4]-4*f[1:n-3]+6*f[2:n-2]-4*f[3:n-1]+1*f[4:n])/h**4

    df[1] = (1*f[n-1]-4*f[0]+6*f[1]-4*f[2]+1*f[3])/h**4
    df[0] = (1*f[n-2]-4*f[n-1]+6*f[0]-4*f[1]+1*f[2])/h**4
    df[n-2] = (1*f[n-4]-4*f[n-3]+6*f[n-2]-4*f[n-1]+1*f[0])/h**4
    df[n-1] = (1*f[n-3]-4*f[n-2]+6*f[n-1]-4*f[0]+1*f[1])/h**4

    return df

def DxF2(f,dx):
    """ This function calculates the first derivative
        using a 2nd order forward finite difference stencil and backward stencil at right boundary"""
    h = dx
    n = np.shape(f)[0]
    df = np.zeros(np.shape(f))

    # #2nd Order
    # df[0:n-2] = (-3/2*f[0:n-2]+2*f[1:n-1]-0.5*f[2:n])/h
    # df[0] = (-3/2*f[0]+2*f[1]-0.5*f[2])/h
    # df[n-2] = (3/2*f[n-2]-2*f[n-3]+0.5*f[n-4])/h
    # df[n-1] = (3/2*f[n-1]-2*f[n-2]+0.5*f[n-3])/h
    
    # # #4th Order 
    df[0:n-4] = (-25/12*f[0:n-4]+4*f[1:n-3]-3*f[2:n-2]+4/3*f[3:n-1]-1/4*f[4:n])/h
    df[n-4] = (25/12*f[n-4]-4*f[n-5]+3*f[n-6]-4/3*f[n-7]+1/4*f[n-8])/h
    df[n-3] = (25/12*f[n-3]-4*f[n-4]+3*f[n-5]-4/3*f[n-6]+1/4*f[n-7])/h
    df[n-2] = (25/12*f[n-2]-4*f[n-3]+3*f[n-4]-4/3*f[n-5]+1/4*f[n-6])/h
    df[n-1] = (25/12*f[n-1]-4*f[n-2]+3*f[n-3]-4/3*f[n-4]+1/4*f[n-5])/h

    return df


############################################################################
# Calculate discrete norms
############################################################################

def computel2norm(f,dx):
    """This function outputs a vector whose 
    ith entry is the L2 norm at timestep i"""
    l2norm = np.zeros_like(f[:,1])
    for i in range(0,np.shape(f)[0]):
        l2norm[i] = np.np.sqrt(dx*np.sum(f[i,:]**2))
    return l2norm

def computel1norm(f,dx):
    """This function outputs a vector whose 
    ith entry is the L2 norm at timestep i"""
    l1norm = np.zeros_like(f[:,1])
    for i in range(0,np.shape(f)[0]):
        l1norm[i] = dx*np.sum(np.abs(f[i,:]))
    return l1norm

def compute_integral_abs(f,dx):
    """This function outputs a vector whose 
    ith entry is the absolute value of spatial integral at timestep i"""
    int_eval = np.zeros_like(f[:,1])
    for i in range(0,np.shape(f)[0]):
        int_eval[i] = np.abs(dx*np.sum(f[i,:]))
    return int_eval

def computeH3norm(f,dx):
    """This function outputs a vector whose 
    ith entry is the H3 norm at timestep i"""
    l2norm = np.zeros_like(f[:,1])
    for i in range(0,np.shape(f)[0]):
        l2norm[i] = np.np.sqrt(dx*np.sum(Dx3(f[i,:],dx)**2))
    return l2norm



############################################################################
# Load HDF File
############################################################################

Output_1 = h5py.File('./HDF_Files/output.hdf5', 'r')
t = Output_1['Time'][:]
x_coords = Output_1['x_coordinates'][:,:]
y_coords = Output_1['y_coordinates'][:,:]

dx = np.abs(x_coords[1,2]-x_coords[1,1])
dy = np.abs(y_coords[2,1]-y_coords[1,1])

soln_1 = Output_1['Patch_1/Solution_Array'][:,:]
soln_2 = Output_1['Patch_2/Solution_Array'][:,:]
soln_3 = Output_1['Patch_3/Solution_Array'][:,:]
soln_4 = Output_1['Patch_4/Solution_Array'][:,:]
soln_5 = Output_1['Patch_5/Solution_Array'][:,:]
soln_6 = Output_1['Patch_6/Solution_Array'][:,:]

solns = np.array([soln_1,soln_2,soln_3,soln_4,soln_5,soln_6])

aux = Output_1['Aux'][:]

K = aux[0]
sigma = aux[1]

############################################################################
# Compute Primitive Variables
############################################################################

def recover_primtives(solns):

    prims = np.zeros_like(solns)
    for p in range(6):
        # Conserved Variables
        T_00 = solns[p][:,0,:,:]
        T_02 = solns[p][:,1,:,:]
        T_03 = solns[p][:,2,:,:]

        # Coordinate Quantities
        X = np.tan(x_coords) #! Cell centres
        Y = np.tan(y_coords)

        delta = 1 + X**(2) + Y**(2)
        C = np.np.sqrt(1 + X**(2))
        D = np.np.sqrt(1+ Y**(2))

        # Metric components (r=1)
        h_22 = (D**(2)*C**(4))/(delta**(2))
        h_23 = (-X*Y*C**(2)*D**(2))/(delta**(2))
        h_33 = (C**(2)*D**(4))/(delta**(2))

        # Define Q variable
        Q = (h_22*T_02**(2) + 2*h_23*T_02*T_03 + h_33*T_03**(2))\
            /((K+1)**(2)*(T_00)**(2))

        # Primitive recovery

        Gamma2 = (1 - 2*K*(1 + K)*Q + np.sqrt(1 - 4*K*Q)) \
                    /(2*(1 - 2*(1 + K)**(2)*Q))
        
        mu = T_00/(Gamma2*(K +1) -K)

        u2 = T_02/(Gamma2*(K+1)*mu)

        u3 = T_03/(Gamma2*(K+1)*mu)

        # Save primitive variables
        prims[p,:,0,:,:]= mu
        prims[p,:,1,:,:] = u2
        prims[p,:,2,:,:] = u3


    return





    