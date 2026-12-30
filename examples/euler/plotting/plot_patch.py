import numpy as np
from matplotlib import pyplot as plt
from matplotlib import cm
import h5py


### Load HDF File
Output_1 = h5py.File('../HDF_Files/test_KH_run.hdf5', 'r')

# Load solution data
patch_1 = Output_1['Patch_1/Solution_Array'][:,:,:,:]
patch_2 = Output_1['Patch_2/Solution_Array'][:,:,:,:]
patch_3 = Output_1['Patch_3/Solution_Array'][:,:,:,:]
patch_4 = Output_1['Patch_4/Solution_Array'][:,:,:,:]
patch_5 = Output_1['Patch_5/Solution_Array'][:,:,:,:]
patch_6 = Output_1['Patch_6/Solution_Array'][:,:,:,:]

soln = np.array([patch_1,patch_2,patch_3,patch_4,patch_5,patch_6])

# Load radius
R = Output_1['Radius'][:]

print("The radius is ", R)

### Load auxiliary variables
aux = Output_1['Aux'][:]
K = aux[0]
sigma = aux[1]

print(f"K = {K}")
print(f'Sigma = {sigma}')

### Load norms
l2norm = Output_1['L2_Norm'][:]
h3_x_norm = Output_1['H3_x_Norm'][:]
h3_y_norm = Output_1['H3_y_Norm'][:]
entropy_norm = Output_1['entropy_Norm'][:]

### Load time data and computational coordinates 
t = Output_1['Time'][:]
x_coords = Output_1['x_coordinates'][:,:]
y_coords = Output_1['y_coordinates'][:,:]

### Compute spatial step
dx = np.abs(x_coords[1,2]-x_coords[1,1])
dy = np.abs(y_coords[2,1]-y_coords[1,1])


### Compute fixed comp coord variables
X = np.tan(x_coords) # Transpose to get (Nx,Ny) ordering
Y = np.tan(y_coords)
delta = 1 + X**(2) + Y**(2)
C = np.sqrt(1 + X**(2))
D = np.sqrt(1+ Y**(2))
# Metric components (r=1)
h_22 = R**2*(D**(2)*C**(4))/(delta**(2))
h_23 = R**2*(-X*Y*C**(2)*D**(2))/(delta**(2))
h_33 = R**2*(C**(2)*D**(4))/(delta**(2))

# Expansion normalised 3-determinant (R=1)
det_g =(R**(4) * (1 + X**2)**2 * (1 + Y**2)**2)/((1 + X**2 + Y**2)**3)
sqrt_g = np.sqrt(det_g)


############################################################################
# Compute primitive variables
############################################################################

# def compute_primitives(soln):

#     prims = np.zeros_like(soln)
#     for p in range(6):
#         # Conserved Variables
#         T_00 = soln[p][:,0,:,:]
#         T_02 = soln[p][:,1,:,:]
#         T_03 = soln[p][:,2,:,:]
        
#         # Define Q variable
#         Q = (h_22*T_02**(2) + 2*h_23*T_02*T_03 + h_33*T_03**(2))\
#             /((K+1)**(2)*(T_00)**(2))

#         # Primitive recovery
#         Gamma2 = (1 - 2*K*(1 + K)*Q + np.sqrt(1 - 4*K*Q)) \
#                     /(2*(1 - (1 + K)**(2)*Q))
        
#         mu = T_00/(Gamma2*(K +1) -K)

#         u2 = T_02/(Gamma2*(K+1)*mu)

#         u3 = T_03/(Gamma2*(K+1)*mu)

#         # Save primitive variables
#         prims[p,:,0,:,:]= mu
#         prims[p,:,1,:,:] = u2
#         prims[p,:,2,:,:] = u3

#     return prims

# prims = compute_primitives(soln)
# mu = prims[:,:,0,:,:]
# u2 = prims[:,:,1,:,:]
# u3 = prims[:,:,2,:,:]

        
#------------------------------------------
# Select variable to plot
#------------------------------------------

var = 0

print(soln.shape)

#-----------------------------------------
# Compute norms
#-----------------------------------------
def Dx(f,dx,direc):
    """ This function calculates the first derivative
        using 4th order finite difference stencils"""
    h = dx
    n = np.shape(f)[0]
    df = np.zeros(np.shape(f))


    if direc == 1:
        # Interior points
        df[2:n-2,:] = (1/12*f[0:n-4,:]-2/3*f[1:n-3,:]+2/3*f[3:n-1,:]-1/12*f[4:n,:])/(h)
        
        # One-sided difference at boundaries
        df[0,:] = (-25/12*f[0,:] + 4*f[1,:] - 3*f[2,:] + 4/3*f[3,:] -1/4*f[4,:])/(h)
        df[1,:] = (-25/12*f[1,:] + 4*f[2,:] - 3*f[3,:] + 4/3*f[4,:] -1/4*f[5,:])/(h)

        df[-1,:] = (25/12*f[-1,:] - 4*f[-2,:] + 3*f[-3,:] - 4/3*f[-4,:] +1/4*f[-5,:])/(h)
        df[-2,:] = (25/12*f[-2,:] - 4*f[-3,:] + 3*f[-4,:] - 4/3*f[-5,:] +1/4*f[-6,:])/(h)

    elif direc == 2:
        # Interior points
        df[:,2:n-2] = (1/12*f[:,0:n-4]-2/3*f[:,1:n-3]+2/3*f[:,3:n-1]-1/12*f[:,4:n])/(h)
        
        # One-sided difference at boundaries
        df[:,0] = (-25/12*f[:,0] + 4*f[:,1] - 3*f[:,2] + 4/3*f[:,3] -1/4*f[:,4])/(h)
        df[:,1] = (-25/12*f[:,1] + 4*f[:,2] - 3*f[:,3] + 4/3*f[:,4] -1/4*f[:,5])/(h)

        df[:,-1] = (25/12*f[:,-1] - 4*f[:,-2] + 3*f[:,-3] - 4/3*f[:,-4] +1/4*f[:,-5])/(h)
        df[:,-2] = (25/12*f[:,-2] - 4*f[:,-3] + 3*f[:,-4] - 4/3*f[:,-5] +1/4*f[:,-6])/(h)

    
    return df

def Dx2(f,dx,direc):
    """ This function calculates the second derivative
        using 4th order finite difference stencils"""
    h = dx
    n = np.shape(f)[0]
    df = np.zeros(np.shape(f))


    if direc == 1:
        # Interior points
        df[2:n-2,:] = (-1/12*f[0:n-4,:]+4/3*f[1:n-3,:]-5/2*f[2:n-2]+4/3*f[3:n-1,:]-1/12*f[4:n,:])/(h**2)
        
        # One-sided difference at boundaries
        df[0,:] = (15/4*f[0,:] -77/6*f[1,:] +107/6*f[2,:] -13*f[3,:] +61/12*f[4,:] -5/6*f[5,:])/(h**2)
        df[1,:] = (15/4*f[1,:] -77/6*f[2,:] +107/6*f[3,:] -13*f[4,:] +61/12*f[5,:] -5/6*f[6,:])/(h**2)

        df[-1,:] = (15/4*f[-1,:] -77/6*f[-2,:] +107/6*f[-3,:] -13*f[-4,:] +61/12*f[-5,:] -5/6*f[-6,:])/(h**2)
        df[-2,:] = (15/4*f[-2,:] -77/6*f[-3,:] +107/6*f[-4,:] -13*f[-5,:] +61/12*f[-6,:] -5/6*f[-7,:])/(h**2)

    elif direc == 2:
        # Interior points
        df[:,2:n-2] = (-1/12*f[:,0:n-4]+4/3*f[:,1:n-3]-5/2*f[:,2:n-2]+4/3*f[:,3:n-1]-1/12*f[:,4:n])/(h**2)
        
        # One-sided difference at boundaries
        df[:,0] = (15/4*f[:,0] -77/6*f[:,1] +107/6*f[:,2] -13*f[:,3] +61/12*f[:,4] -5/6*f[:,5])/(h**2)
        df[:,1] = (15/4*f[:,1] -77/6*f[:,2] +107/6*f[:,3] -13*f[:,4] +61/12*f[:,5] -5/6*f[:,6])/(h**2)

        df[:,-1] = (15/4*f[:,-1] -77/6*f[:,-2] +107/6*f[:,-3] -13*f[:,-4] +61/12*f[:,-5] -5/6*f[:,-6])/(h**2)
        df[:,-2] = (15/4*f[:,-2] -77/6*f[:,-3] +107/6*f[:,-4] -13*f[:,-5] +61/12*f[:,-6] -5/6*f[:,-7])/(h**2)

    
    return df

def Dx3(f,dx,direc):
    """ This function calculates the third derivative
        using 4th order finite difference stencils"""
    h = dx
    n = np.shape(f)[0]
    df = np.zeros(np.shape(f))


    if direc == 1:
        # Interior points
        df[3:n-3,:] = (1/8*f[0:n-6,:]-1*f[1:n-5,:]+13/8*f[2:n-4,:]\
                    -13/8*f[4:n-2,:]+1*f[5:n-1,:]-1/8*f[6:n,:])/(h**3)
        
        # One-sided difference at boundaries
        df[0,:] = (-49/8*f[0,:] + 29*f[1,:] - 461/8*f[2,:] + 62*f[3,:] -307/8*f[4,:] + 13*f[5,:] - 15/8*f[6,:])/(h**3)
        df[1,:] = (-49/8*f[1,:] + 29*f[2,:] - 461/8*f[3,:] + 62*f[4,:] -307/8*f[5,:] + 13*f[6,:] - 15/8*f[7,:])/(h**3)
        df[2,:] = (-49/8*f[2,:] + 29*f[3,:] - 461/8*f[4,:] + 62*f[5,:] -307/8*f[6,:] + 13*f[7,:] - 15/8*f[8,:])/(h**3)

        df[-1,:] = (49/8*f[-1,:] - 29*f[-2,:] + 461/8*f[-3,:] - 62*f[-4,:] + 307/8*f[-5,:] - 13*f[-6,:] + 15/8*f[-7,:])/(h**3)
        df[-2,:] = (49/8*f[-2,:] - 29*f[-3,:] + 461/8*f[-4,:] - 62*f[-5,:] + 307/8*f[-6,:] - 13*f[-7,:] + 15/8*f[-8,:])/(h**3)
        df[-3,:] = (49/8*f[-3,:] - 29*f[-4,:] + 461/8*f[-5,:] - 62*f[-6,:] + 307/8*f[-7,:] - 13*f[-8,:] + 15/8*f[-9,:])/(h**3)

    elif direc == 2:
        # Interior points
        df[:,3:n-3] = (1/8*f[:,0:n-6]-1*f[:,1:n-5]+13/8*f[:,2:n-4]\
                    -13/8*f[:,4:n-2]+1*f[:,5:n-1]-1/8*f[:,6:n])/(h**3)
        
        # One-sided difference at boundaries
        df[:,0] = (-49/8*f[:,0] + 29*f[:,1] - 461/8*f[:,2] + 62*f[:,3] -307/8*f[:,4] + 13*f[:,5] - 15/8*f[:,6])/(h**3)
        df[:,1] = (-49/8*f[:,1] + 29*f[:,2] - 461/8*f[:,3] + 62*f[:,4] -307/8*f[:,5] + 13*f[:,6] - 15/8*f[:,7])/(h**3)
        df[:,2] = (-49/8*f[:,2] + 29*f[:,3] - 461/8*f[:,4] + 62*f[:,5] -307/8*f[:,6] + 13*f[:,7] - 15/8*f[:,8])/(h**3)

        df[:,-1] = (49/8*f[:,-1] - 29*f[:,-2] + 461/8*f[:,-3] - 62*f[:,-4] + 307/8*f[:,-5] - 13*f[:,-6] + 15/8*f[:,-7])/(h**3)
        df[:,-2] = (49/8*f[:,-2] - 29*f[:,-3] + 461/8*f[:,-4] - 62*f[:,-5] + 307/8*f[:,-6] - 13*f[:,-7] + 15/8*f[:,-8])/(h**3)
        df[:,-3] = (49/8*f[:,-3] - 29*f[:,-4] + 461/8*f[:,-5] - 62*f[:,-6] + 307/8*f[:,-7] - 13*f[:,-8] + 15/8*f[:,-9])/(h**3)

    
    return df


def computel2norm_sum(f,dx):
    """This function outputs a vector whose 
    ith entry is the L2 norm at timestep i"""
    l2norm = np.zeros_like(f[1,:,1,1])
    for i in range(0,np.shape(f)[1]):
        for p in range(6):
            l2norm[i] += dx**2*np.sum(f[p,i,:,:]**2*sqrt_g)
            # l2norm[i] = np.maximum(l2norm[i],l2norm_tmp)
    return np.sqrt(l2norm)

def computel2norm(f,dx):
    """This function outputs a vector whose 
    ith entry is the L2 norm at timestep i"""
    l2norm = np.zeros_like(f[1,:,1,1])
    for i in range(0,np.shape(f)[1]):
        for p in range(6):
            l2norm_tmp = np.sqrt(dx**2*np.sum(f[p,i,:,:]**2*sqrt_g))
            l2norm[i] = np.maximum(l2norm[i],l2norm_tmp)
    return l2norm

def computeH3xnorm(f,dx):
    """This function outputs a vector whose 
    ith entry is the L2 norm at timestep i"""
    l2norm = np.zeros_like(f[1,:,1,1])
    for i in range(0,np.shape(f)[1]):
        for p in range(6):
            l2norm_tmp = np.sqrt(dx**2*np.sum(Dx3(f[p,i,:,:].T,dx,1)**2*sqrt_g))
            l2norm[i] = np.maximum(l2norm[i],l2norm_tmp)
    return l2norm

def computeH3ynorm(f,dx):
    """This function outputs a vector whose 
    ith entry is the L2 norm at timestep i"""
    l2norm = np.zeros_like(f[1,:,1,1])
    for i in range(0,np.shape(f)[1]):
        for p in range(6):
            l2norm_tmp = np.sqrt(dx**2*np.sum(Dx3(f[p,i,:,:].T,dx,2)**2*sqrt_g))
            l2norm[i] = np.maximum(l2norm[i],l2norm_tmp)
    return l2norm

def computeH3xynorm(f,dx):
    """This function outputs a vector whose 
    ith entry is the L2 norm at timestep i"""
    l2norm = np.zeros_like(f[1,:,1,1])
    for i in range(0,np.shape(f)[1]):
        for p in range(6):
            l2norm_tmp = np.sqrt(dx**2*np.sum(Dx(Dx2(f[p,i,:,:].T,dx,1),dx,2)**2*sqrt_g))
            l2norm[i] = np.maximum(l2norm[i],l2norm_tmp)
    return l2norm

def computeH3yxnorm(f,dx):
    """This function outputs a vector whose 
    ith entry is the L2 norm at timestep i"""
    l2norm = np.zeros_like(f[1,:,1,1])
    for i in range(0,np.shape(f)[1]):
        for p in range(6):
            l2norm_tmp = np.sqrt(dx**2*np.sum(Dx(Dx2(f[p,i,:,:].T,dx,2),dx,1)**2*sqrt_g))
            l2norm[i] = np.maximum(l2norm[i],l2norm_tmp)
    return l2norm

#-----------------------------------------
# Plot norms
#-----------------------------------------
# val = np.zeros_like(prims)
# for i in range(np.shape(t)[0]):
#     val[:,i,0,:,:] = prims[:,i,0,:,:]-prims[:,-1,0,:,:]

# l2norm_mu = computel2norm_sum(prims[:,:,0,:,:],dx)
# h3xnorm_mu = computeH3xnorm(soln[:,:,0,:,:],dx)
# h3ynorm_mu = computeH3ynorm(soln[:,:,0,:,:],dx)
# h3xynorm_mu = computeH3xynorm(soln[:,:,0,:,:],dx)
# h3yxnorm_mu = computeH3yxnorm(soln[:,:,0,:,:],dx)

# l2norm_u2 = computel2norm(soln[:,:,1,:,:],dx)
# h3xnorm_u2 = computeH3xnorm(soln[:,:,1,:,:],dx)
# h3ynorm_u2 = computeH3ynorm(soln[:,:,1,:,:],dx)
# h3xynorm_u2 = computeH3xynorm(soln[:,:,1,:,:],dx)
# h3yxnorm_u2 = computeH3yxnorm(soln[:,:,1,:,:],dx)

# l2norm_u3 = computel2norm(soln[:,:,2,:,:],dx)
# h3xnorm_u3 = computeH3xnorm(soln[:,:,2,:,:],dx)
# h3ynorm_u3 = computeH3ynorm(soln[:,:,2,:,:],dx)
# h3xynorm_u3 = computeH3xynorm(soln[:,:,2,:,:],dx)
# h3yxnorm_u3 = computeH3yxnorm(soln[:,:,2,:,:],dx)

# h3_sum_x = h3xnorm_mu[:]**2 + h3xnorm_u2[:]**2 + h3xnorm_u3[:]**2
# # h3_sum_y = h3ynorm_mu[:]**2 + h3ynorm_u2[:]**2 + h3ynorm_u3[:]**2
# l2_sum = l2norm_mu[:]**2 + l2norm_u2[:]**2 + l2norm_u3[:]**2
# h3_sum_xy = h3xynorm_mu[:]**2 + h3xynorm_u2[:]**2 + h3xynorm_u3[:]**2
# h3_sum_yx = h3yxnorm_mu[:]**2 + h3xynorm_u2[:]**2 + h3yxnorm_u3[:]**2
# norm_ratio_py = (h3_sum_x + h3_sum_y + h3_sum_xy + h3_sum_yx)/(l2_sum)

# h3_sum_x = h3_x_norm[:,0]**2 + h3_x_norm[:,1]**2 + h3_x_norm[:,2]**2
# h3_sum_y = h3_y_norm[:,0]**2 + h3_y_norm[:,1]**2 + h3_y_norm[:,2]**2
# l2_sum = l2norm[:,0]**2 + l2norm[:,1]**2 + l2norm[:,2]**2
# norm_ratio = (h3_sum_x + h3_sum_y)/(l2_sum)


# # plt.plot(t,l2_sum[:],label='L2 Norm')
# # plt.plot(t,h3_sum_x[:]/h3_sum_x[0],label='H3 x norm')
# # plt.plot(t,h3_sum_y[:]/h3_sum_y[0],label='H3 y Norm')
# # plt.plot(t,entropy_norm,label='Entropy norm')
# # plt.plot(t,l2norm_mu[:],label='L2 Norm')
# # plt.plot(t,h3_sum_yx,label='Mixed h3 y-x')
# # plt.plot(t,h3_sum_yx,label='Mixed h3 x-y')
# # plt.plot(t,norm_ratio_py/norm_ratio_py[0],label='Norm ratio python')
# # plt.plot(t,norm_ratio/norm_ratio[0],label='Norm ratio')
# plt.legend()
# plt.yscale('log')
# plt.show()


#------------------------------------------
# Contour Plot Animation
#------------------------------------------

# Calculate global min and max across all solutions and timesteps
# vmin = soln[:,:,var,:,:].min()
# vmax = soln[:,:,var,:,:].max()

# vmin = prims[:,:,var,:,:].min()
# vmax = prims[:,:,var,:,:].max()
# print(vmin)

# Create contour levels
# levels = np.linspace(vmin, vmax, 50)

# Create figure and axis
fig, ax = plt.subplots()


# density_grad = np.zeros_like(mu)
# u_norm = np.zeros_like(mu)

# for i in range(np.shape(t)[0]):
#     for p in range(6):
#         DG_2 = Dx(mu[p,i,:,:],dx,1)/mu[p,i,:,:]
#         DG_3 = Dx(mu[p,i,:,:],dx,2)/mu[p,i,:,:]
#         density_grad[p,i,:,:] = np.sqrt(DG_2**2 + DG_3**2)
#         u_norm[p,i,:,:] = u2[p,i,:,:]**2*h_22[:,:] \
#                             + 2*u2[p,i,:,:]*u3[p,i,:,:]*h_23[:,:] \
#                                 + h_33[:,:]*u3[p,i,:,:]**2


# print(np.any(np.isnan(np.sqrt(1-u_norm))))
# vmin = density_grad[:,100,:,:].min()
# vmax = density_grad[:,100,:,:].max()


# j = 0
for i in range(0,np.shape(t)[0],3):

    

    
    # Clear previous contour collections
    # for coll in ax.collections:
    #     coll.remove()

    vmin = soln[:,i,var,:,:].min()
    vmax = soln[:,i,var,:,:].max()

    # vmin = prims[:,i,var,:,:].min()
    # vmax = prims[:,i,var,:,:].max()

    # vmin = density_grad[:,i,:,:].min()
    # vmax = density_grad[:,i,:,:].max()    

    # vmin = u_norm[:,i,:,:].min()
    # vmax = u_norm[:,i,:,:].max()   
    

    # Create contour levels
    levels = np.linspace(vmin, vmax, 70)
    # levels = np.linspace(0.2, 3.0, 80)
    # levels = np.linspace(-1, 1, 60)
    # levels = np.linspace(0.0, 1.0, 200)

    # "Conserved" Variables
    plt.contourf(x_coords.T,y_coords.T,soln[0,i,var,:,:].T, levels=levels)
    plt.contourf(x_coords.T+2*x_coords.T[-1,-1],y_coords.T,soln[1,i,var,:,:].T, levels=levels)
    plt.contourf(x_coords.T-2*x_coords.T[-1,-1],y_coords.T,soln[3,i,var,:,:].T, levels=levels)
    plt.contourf(x_coords.T+4*x_coords.T[-1,-1],y_coords.T,soln[2,i,var,:,:].T, levels=levels)
    plt.contourf(x_coords.T,y_coords.T+2*y_coords.T[-1,-1],soln[4,i,var,:,:].T, levels=levels)
    plt.contourf(x_coords.T,y_coords.T-2*y_coords.T[-1,-1],soln[5,i,var,:,:].T, levels=levels)

    # Primitive Variables
    # plt.contourf(x_coords.T,y_coords.T,prims[0,i,var,:,:].T, levels=levels)
    # plt.contourf(x_coords.T+2*x_coords.T[-1,-1],y_coords.T,prims[1,i,var,:,:].T, levels=levels)
    # plt.contourf(x_coords.T-2*x_coords.T[-1,-1],y_coords.T,prims[3,i,var,:,:].T, levels=levels)
    # plt.contourf(x_coords.T+4*x_coords.T[-1,-1],y_coords.T,prims[2,i,var,:,:].T, levels=levels)
    # plt.contourf(x_coords.T,y_coords.T+2*y_coords.T[-1,-1],prims[4,i,var,:,:].T, levels=levels)
    # plt.contourf(x_coords.T,y_coords.T-2*y_coords.T[-1,-1],prims[5,i,var,:,:].T, levels=levels)


    # # Density Gradient
    # plt.contourf(x_coords.T,y_coords.T,density_grad[0,i,:,:].T, levels=levels)
    # plt.contourf(x_coords.T+2*x_coords.T[-1,-1],y_coords.T,density_grad[1,i,:,:].T, levels=levels)
    # plt.contourf(x_coords.T-2*x_coords.T[-1,-1],y_coords.T,density_grad[3,i,:,:].T, levels=levels)
    # plt.contourf(x_coords.T+4*x_coords.T[-1,-1],y_coords.T,density_grad[2,i,:,:].T, levels=levels)
    # plt.contourf(x_coords.T,y_coords.T+2*y_coords.T[-1,-1],density_grad[4,i,:,:].T, levels=levels)
    # plt.contourf(x_coords.T,y_coords.T-2*y_coords.T[-1,-1],density_grad[5,i,:,:].T, levels=levels)

    # Velocity Norm
    # plt.contourf(x_coords.T,y_coords.T,u_norm[0,i,:,:].T, levels=levels)
    # plt.contourf(x_coords.T+2*x_coords.T[-1,-1],y_coords.T,u_norm[1,i,:,:].T, levels=levels)
    # plt.contourf(x_coords.T-2*x_coords.T[-1,-1],y_coords.T,u_norm[3,i,:,:].T, levels=levels)
    # plt.contourf(x_coords.T+4*x_coords.T[-1,-1],y_coords.T,u_norm[2,i,:,:].T, levels=levels)
    # plt.contourf(x_coords.T,y_coords.T+2*y_coords.T[-1,-1],u_norm[4,i,:,:].T, levels=levels)
    # plt.contourf(x_coords.T,y_coords.T-2*y_coords.T[-1,-1],u_norm[5,i,:,:].T, levels=levels)

    plt.title("t = " +str(t[i]))
    plt.colorbar()
    plt.draw()
    plt.pause(0.01)
    plt.cla()
    plt.clf()



#------------------------------------------
# Contour Plot at Fixed timestep
#------------------------------------------

# i = -40
# fig, ax = plt.subplots()


# # Create contour levels
# vmin = soln[:,i,var,:,:].min()
# vmax = soln[:,i,var,:,:].max()
# # vmin = prims[:,i,var,:,:].min()
# # vmax = prims[:,i,var,:,:].max()
# levels = np.linspace(vmin, vmax, 350)
# # levels = np.linspace(0.0, 1.0, 11)
# # levels = np.linspace(-1.0, 1.0, 11)


# # "Conserved" Variables
# plt.contourf(x_coords.T,y_coords.T,soln[0,i,var,:,:].T, levels=levels,cmap='turbo')
# plt.contourf(x_coords.T+2*x_coords.T[-1,-1],y_coords.T,soln[1,i,var,:,:].T, levels=levels,cmap='turbo')
# plt.contourf(x_coords.T-2*x_coords.T[-1,-1],y_coords.T,soln[3,i,var,:,:].T, levels=levels,cmap='turbo')
# plt.contourf(x_coords.T+4*x_coords.T[-1,-1],y_coords.T,soln[2,i,var,:,:].T, levels=levels,cmap='turbo')
# plt.contourf(x_coords.T,y_coords.T+2*y_coords.T[-1,-1],soln[4,i,var,:,:].T, levels=levels,cmap='turbo')
# plt.contourf(x_coords.T,y_coords.T-2*y_coords.T[-1,-1],soln[5,i,var,:,:].T, levels=levels,cmap='turbo')

# # Primitive Variables
# # plt.contourf(x_coords.T,y_coords.T,prims[0,i,var,:,:].T, levels=levels)
# # plt.contourf(x_coords.T+2*x_coords.T[-1,-1],y_coords.T,prims[1,i,var,:,:].T, levels=levels)
# # plt.contourf(x_coords.T-2*x_coords.T[-1,-1],y_coords.T,prims[3,i,var,:,:].T, levels=levels)
# # plt.contourf(x_coords.T+4*x_coords.T[-1,-1],y_coords.T,prims[2,i,var,:,:].T, levels=levels)
# # plt.contourf(x_coords.T,y_coords.T+2*y_coords.T[-1,-1],prims[4,i,var,:,:].T, levels=levels)
# # plt.contourf(x_coords.T,y_coords.T-2*y_coords.T[-1,-1],prims[5,i,var,:,:].T, levels=levels)


# # Velocity Norm
# # plt.contourf(x_coords.T,y_coords.T,u_norm[0,i,:,:].T, levels=levels)
# # plt.contourf(x_coords.T+2*x_coords.T[-1,-1],y_coords.T,u_norm[1,i,:,:].T, levels=levels)
# # plt.contourf(x_coords.T-2*x_coords.T[-1,-1],y_coords.T,u_norm[3,i,:,:].T, levels=levels)
# # plt.contourf(x_coords.T+4*x_coords.T[-1,-1],y_coords.T,u_norm[2,i,:,:].T, levels=levels)
# # plt.contourf(x_coords.T,y_coords.T+2*y_coords.T[-1,-1],u_norm[4,i,:,:].T, levels=levels)
# # plt.contourf(x_coords.T,y_coords.T-2*y_coords.T[-1,-1],u_norm[5,i,:,:].T, levels=levels)



# # # levels = np.linspace(vmin, vmax, 100)

# # # cf = ax.contour(x_coords.T,y_coords.T,soln[i,0,:,:].T/sqrt_g, levels=levels)
# # # ax.contour(x_coords.T,y_coords.T,soln_1[0,0,:,:].T/sqrt_g,levels=levels,colors='red')


# # cbar = fig.colorbar(cf, ax=ax)
# plt.colorbar()
# plt.show()




#-----------------------------------
# 3D Plot Animation
#-----------------------------------
# var = 1
# fig, ax = plt.subplots(subplot_kw={"projection": "3d"})
# skip = 4
# for i in range(np.shape(t)[0]):

    
#         CS = ax.plot_surface(x_coords.T[::skip,::skip],y_coords.T[::skip,::skip],soln[0,i,var,::skip,::skip].T, cmap=cm.coolwarm)
#         ax.plot_surface(x_coords.T[::skip,::skip]+2*x_coords.T[-1,-1],y_coords.T[::skip,::skip],soln[1,i,var,::skip,::skip].T, cmap=cm.coolwarm)
#         ax.plot_surface(x_coords.T[::skip,::skip]-2*x_coords.T[-1,-1],y_coords.T[::skip,::skip],soln[3,i,var,::skip,::skip].T, cmap=cm.coolwarm)
#         ax.plot_surface(x_coords.T[::skip,::skip]+4*x_coords.T[-1,-1],y_coords.T[::skip,::skip],soln[2,i,var,::skip,::skip].T, cmap=cm.coolwarm )
#         ax.plot_surface(x_coords.T[::skip,::skip],y_coords.T[::skip,::skip]+2*y_coords.T[-1,-1],soln[4,i,var,::skip,::skip].T, cmap=cm.coolwarm )
#         ax.plot_surface(x_coords.T[::skip,::skip],y_coords.T[::skip,::skip]-2*y_coords.T[-1,-1],soln[5,i,var,::skip,::skip].T, cmap=cm.coolwarm)
#         # plt.colorbar()
#         ax.set_zlim(-0.1,0.1)
#         plt.draw()
#         plt.title(t[i])
#         plt.pause(0.01)
#         ax.cla()



#-----------------------------------
# 3D Plot Fixed Timestep
#-----------------------------------
# fig, ax = plt.subplots(subplot_kw={"projection": "3d"})
# i = 999
# var = 1
# vmin = soln[:,i,var,:,:].min()
# vmax = soln[:,i,var,:,:].max()
# # norm = mpl.colors.Normalize(vmin, vmax)
# # CS = ax.plot_surface(x_coords.T,y_coords.T,soln[0,i,var,:,:].T, cmap=cm.coolwarm)
# # ax.plot_surface(x_coords.T+2*x_coords.T[-1,-1],y_coords.T,soln[1,i,var,:,:].T, cmap=cm.coolwarm)
# # ax.plot_surface(x_coords.T-2*x_coords.T[-1,-1],y_coords.T,soln[3,i,var,:,:].T, cmap=cm.coolwarm)
# # ax.plot_surface(x_coords.T+4*x_coords.T[-1,-1],y_coords.T,soln[2,i,var,:,:].T, cmap=cm.coolwarm )
# # ax.plot_surface(x_coords.T,y_coords.T+2*y_coords.T[-1,-1]+dy,soln[4,i,var,:,:].T, cmap=cm.coolwarm )
# # ax.plot_surface(x_coords.T,y_coords.T-2*y_coords.T[-1,-1]-dy,soln[5,i,var,:,:].T, cmap=cm.coolwarm)

# # CS = ax.plot_surface(x_coords.T,y_coords.T,prims[0,i,var,:,:].T, cmap=cm.coolwarm)
# # ax.plot_surface(x_coords.T+2*x_coords.T[-1,-1],y_coords.T,prims[1,i,var,:,:].T, cmap=cm.coolwarm)
# # ax.plot_surface(x_coords.T-2*x_coords.T[-1,-1],y_coords.T,prims[3,i,var,:,:].T, cmap=cm.coolwarm)
# # ax.plot_surface(x_coords.T+4*x_coords.T[-1,-1],y_coords.T,prims[2,i,var,:,:].T, cmap=cm.coolwarm)
# # ax.plot_surface(x_coords.T,y_coords.T+2*y_coords.T[-1,-1],prims[4,i,var,:,:].T, cmap=cm.coolwarm )
# # ax.plot_surface(x_coords.T,y_coords.T-2*y_coords.T[-1,-1],prims[5,i,var,:,:].T, cmap=cm.coolwarm)

# # plt.figure(1)
# # CS = ax.plot_surface(x_coords.T,y_coords.T,density_grad[0,i,:,:].T, cmap=cm.coolwarm)
# # ax.plot_surface(x_coords.T+2*x_coords.T[-1,-1],y_coords.T,density_grad[1,i,:,:].T, cmap=cm.coolwarm)
# # ax.plot_surface(x_coords.T-2*x_coords.T[-1,-1],y_coords.T,density_grad[3,i,:,:].T, cmap=cm.coolwarm)
# # ax.plot_surface(x_coords.T+4*x_coords.T[-1,-1],y_coords.T,density_grad[2,i,:,:].T, cmap=cm.coolwarm)
# # ax.plot_surface(x_coords.T,y_coords.T+2*y_coords.T[-1,-1],density_grad[4,i,:,:].T, cmap=cm.coolwarm )
# # ax.plot_surface(x_coords.T,y_coords.T-2*y_coords.T[-1,-1],density_grad[5,i,:,:].T, cmap=cm.coolwarm)

# CS = ax.plot_surface(x_coords.T,y_coords.T,u_norm[0,i,:,:].T, cmap=cm.coolwarm)
# ax.plot_surface(x_coords.T+2*x_coords.T[-1,-1],y_coords.T,u_norm[1,i,:,:].T, cmap=cm.coolwarm)
# ax.plot_surface(x_coords.T-2*x_coords.T[-1,-1],y_coords.T,u_norm[3,i,:,:].T, cmap=cm.coolwarm)
# ax.plot_surface(x_coords.T+4*x_coords.T[-1,-1],y_coords.T,u_norm[2,i,:,:].T, cmap=cm.coolwarm)
# ax.plot_surface(x_coords.T,y_coords.T+2*y_coords.T[-1,-1],u_norm[4,i,:,:].T, cmap=cm.coolwarm )
# ax.plot_surface(x_coords.T,y_coords.T-2*y_coords.T[-1,-1],u_norm[5,i,:,:].T, cmap=cm.coolwarm)

# # plt.colorbar()
# # ax.set_zlim(-0.1,1.1)
# plt.title(t[i])
# plt.show()



#-----------------------------------
# 1D Plot 
# -----------------------------------
# fig, ax = plt.subplots()
# for i in range(np.shape(t)[0]):

    
#         CS = ax.plot(x_coords[25,:],prims[0,i,var,25,:])
#         # plt.colorbar()
#         # ax.set_xlim(-0.5,0.5)
#         plt.draw()
#         plt.title(t[i])
#         plt.pause(0.01)
#         ax.cla()

# i = 244
# fig, ax = plt.subplots()
# CS = ax.plot(y_coords[:,25],soln[0,i,0,:,25],'x')
# CS = ax.plot(y_coords[:,25]+2*y_coords.T[-1,-1]+dx,soln[4,i,0,:,25],'x')
# CS = ax.plot(y_coords[:,25]-2*y_coords.T[-1,-1]-dx,soln[5,i,0,:,25],'x')
# # plt.colorbar()
# # ax.set_xlim(-0.5,0.5)
# plt.title(t[i])
# plt.show()


