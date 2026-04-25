import numpy as np
from matplotlib import pyplot as plt
from matplotlib import cm
import h5py


### Load HDF File
Output_1 = h5py.File('../HDF_Files/test_norm_save2.hdf5', 'r')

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

### Load norms
l2norm = Output_1['L2_Norm']
h3_x_norm = Output_1['H3_x_Norm']
h3_y_norm = Output_1['H3_y_Norm']

### Load time data and computational coordinates 
t = Output_1['Time'][:]
x_coords = Output_1['x_coordinates'][:,:]
y_coords = Output_1['y_coordinates'][:,:]

### Compute spatial step
dx = np.abs(x_coords[1,2]-x_coords[1,1])
dy = np.abs(y_coords[2,1]-y_coords[1,1])


### Compute fixed comp coord variables
X = np.tan(x_coords.T) # Transpose to get (Nx,Ny) ordering
Y = np.tan(y_coords.T)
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

def compute_primitives(soln):

    prims = np.zeros_like(soln)
    for p in range(6):
        # Conserved Variables
        T_00 = soln[p][:,0,:,:]
        T_02 = soln[p][:,1,:,:]
        T_03 = soln[p][:,2,:,:]
        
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


    return prims

# prims = compute_primitives(soln)
#------------------------------------------
# Select variable to plot
#------------------------------------------

var = 1

#-----------------------------------------
# Plot norms
#-----------------------------------------

norm_ratio = (h3_x_norm[:,0]**2 + h3_x_norm[:,1]**2 + h3_x_norm[:,2]**2 \
              + h3_y_norm[:,0]**2 + h3_y_norm[:,1]**2 + h3_y_norm[:,2]**2)/(l2norm[:,0]**2 + l2norm[:,1]**2 + l2norm[:,2]**2)
plt.plot(t,l2norm[:,var],label='L2 Norm')
plt.plot(t,h3_x_norm[:,var],label='H3 x Norm')
plt.plot(t,h3_y_norm[:,var],label='H3 y Norm')
plt.plot(t,norm_ratio/norm_ratio[0],label='Norm ratio')
plt.legend()
plt.yscale('log')
plt.show()


#------------------------------------------
# Contour Plot Animation
#------------------------------------------

# Calculate global min and max across all solutions and timesteps
# vmin = soln[:,100,var,:,:].min()
# vmax = soln[:,100,var,:,:].max()

# vmin = prims[:,100,var,:,:].min()
# vmax = prims[:,100,var,:,:].max()

# Create contour levels
# levels = np.linspace(vmin, vmax, 50)

# Create figure and axis
# fig, ax = plt.subplots()

j = 0
# for i in range(np.shape(t)[0]):

    
#     # Clear previous contour collections
#     # for coll in ax.collections:
#     #     coll.remove()

#     vmin = soln[:,i,var,:,:].min()
#     vmax = soln[:,i,var,:,:].max()

#     # vmin = prims[:,i,var,:,:].min()
#     # vmax = prims[:,i,var,:,:].max()
    

#     # Create contour levels
#     # levels = np.linspace(vmin, vmax, 30)
#     # levels = np.linspace(0, 2.5, 30)
#     levels = np.linspace(-1, 1, 30)

#     # "Conserved" Variables
#     plt.contourf(x_coords.T,y_coords.T,soln[0,i,var,:,:].T, levels=levels)
#     plt.contourf(x_coords.T+2*x_coords.T[-1,-1],y_coords.T,soln[1,i,var,:,:].T, levels=levels)
#     plt.contourf(x_coords.T-2*x_coords.T[-1,-1],y_coords.T,soln[3,i,var,:,:].T, levels=levels)
#     plt.contourf(x_coords.T+4*x_coords.T[-1,-1],y_coords.T,soln[2,i,var,:,:].T, levels=levels)
#     plt.contourf(x_coords.T,y_coords.T+2*y_coords.T[-1,-1],soln[4,i,var,:,:].T, levels=levels)
#     plt.contourf(x_coords.T,y_coords.T-2*y_coords.T[-1,-1],soln[5,i,var,:,:].T, levels=levels)

#     # Primitive Variables
#     # plt.contourf(x_coords.T,y_coords.T,prims[0,i,var,:,:].T, levels=levels)
#     # plt.contourf(x_coords.T+2*x_coords.T[-1,-1],y_coords.T,prims[1,i,var,:,:].T, levels=levels)
#     # plt.contourf(x_coords.T-2*x_coords.T[-1,-1],y_coords.T,prims[3,i,var,:,:].T, levels=levels)
#     # plt.contourf(x_coords.T+4*x_coords.T[-1,-1],y_coords.T,prims[2,i,var,:,:].T, levels=levels)
#     # plt.contourf(x_coords.T,y_coords.T+2*y_coords.T[-1,-1],prims[4,i,var,:,:].T, levels=levels)
#     # plt.contourf(x_coords.T,y_coords.T-2*y_coords.T[-1,-1],prims[5,i,var,:,:].T, levels=levels)

#     plt.title("t = " +str(t[i]))
#     plt.draw()
#     plt.pause(0.01)
#     plt.cla()
#     plt.clf()



#------------------------------------------
# Contour Plot at Fixed timestep
#------------------------------------------

# i = 300
# fig, ax = plt.subplots()


# Create contour levels
# vmin = soln[:,i,var,:,:].min()
# vmax = soln[:,i,var,:,:].max()
# levels = np.linspace(vmin, vmax, 100)
# levels = np.linspace(0.0, 0.9, 11)


# "Conserved" Variables
# plt.contour(x_coords.T,y_coords.T,soln[0,i,var,:,:].T, levels=levels)
# plt.contour(x_coords.T+2*x_coords.T[-1,-1],y_coords.T,soln[1,i,var,:,:].T, levels=levels)
# plt.contour(x_coords.T-2*x_coords.T[-1,-1],y_coords.T,soln[3,i,var,:,:].T, levels=levels)
# plt.contour(x_coords.T+4*x_coords.T[-1,-1],y_coords.T,soln[2,i,var,:,:].T, levels=levels)
# plt.contour(x_coords.T,y_coords.T+2*y_coords.T[-1,-1],soln[4,i,var,:,:].T, levels=levels)
# plt.contour(x_coords.T,y_coords.T-2*y_coords.T[-1,-1],soln[5,i,var,:,:].T, levels=levels)

#Primitive Variables
# plt.contourf(x_coords.T,y_coords.T,prims[0,i,var,:,:].T, levels=levels)
# plt.contourf(x_coords.T+2*x_coords.T[-1,-1],y_coords.T,prims[1,i,var,:,:].T, levels=levels)
# plt.contourf(x_coords.T-2*x_coords.T[-1,-1],y_coords.T,prims[3,i,var,:,:].T, levels=levels)
# plt.contourf(x_coords.T+4*x_coords.T[-1,-1],y_coords.T,prims[2,i,var,:,:].T, levels=levels)
# plt.contourf(x_coords.T,y_coords.T+2*y_coords.T[-1,-1],prims[4,i,var,:,:].T, levels=levels)
# plt.contourf(x_coords.T,y_coords.T-2*y_coords.T[-1,-1],prims[5,i,var,:,:].T, levels=levels)



# levels = np.linspace(vmin, vmax, 100)

# cf = ax.contour(x_coords.T,y_coords.T,soln_1[i,0,:,:].T/sqrt_g, levels=levels)
# ax.contour(x_coords.T,y_coords.T,soln_1[0,0,:,:].T/sqrt_g,levels=levels,colors='red')


# cbar = fig.colorbar(cf, ax=ax)
# plt.show()




#-----------------------------------
# 3D Plot Animation
#-----------------------------------
# var = 1
# fig, ax = plt.subplots(subplot_kw={"projection": "3d"})
# for i in range(np.shape(t)[0]):

    
#         CS = ax.plot_surface(x_coords.T,y_coords.T,soln[0,i,var,:,:].T, cmap=cm.coolwarm)
#         ax.plot_surface(x_coords.T+2*x_coords.T[-1,-1],y_coords.T,soln[1,i,var,:,:].T, cmap=cm.coolwarm)
#         ax.plot_surface(x_coords.T-2*x_coords.T[-1,-1],y_coords.T,soln[3,i,var,:,:].T, cmap=cm.coolwarm)
#         ax.plot_surface(x_coords.T+4*x_coords.T[-1,-1],y_coords.T,soln[2,i,var,:,:].T, cmap=cm.coolwarm )
#         ax.plot_surface(x_coords.T,y_coords.T+2*y_coords.T[-1,-1],soln[4,i,var,:,:].T, cmap=cm.coolwarm )
#         ax.plot_surface(x_coords.T,y_coords.T-2*y_coords.T[-1,-1],soln[5,i,var,:,:].T, cmap=cm.coolwarm)
#         # plt.colorbar()
#         ax.set_zlim(-1,1)
#         plt.draw()
#         plt.title(t[i])
#         plt.pause(0.01)
#         ax.cla()


#-----------------------------------
# 3D Plot Fixed Timestep
#-----------------------------------
# fig, ax = plt.subplots(subplot_kw={"projection": "3d"})
# i = 385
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
# ax.plot_surface(x_coords.T+4*x_coords.T[-1,-1],y_coords.T,prims[2,i,var,:,:].T, cmap=cm.coolwarm)
# # ax.plot_surface(x_coords.T,y_coords.T+2*y_coords.T[-1,-1],prims[4,i,var,:,:].T, cmap=cm.coolwarm )
# # ax.plot_surface(x_coords.T,y_coords.T-2*y_coords.T[-1,-1],prims[5,i,var,:,:].T, cmap=cm.coolwarm)
# # plt.colorbar()
# # ax.set_zlim(-0.25,0.25)
# plt.title(t[i])
# plt.show()



#-----------------------------------
# 1D Plot Animation
#-----------------------------------
# fig, ax = plt.subplots()
# for i in range(np.shape(t)[0]):

    
#         CS = ax.plot(x_coords[25,:],prims[0,i,var,25,:])
#         # plt.colorbar()
#         # ax.set_xlim(-0.5,0.5)
#         plt.draw()
#         plt.title(t[i])
#         plt.pause(0.01)
#         ax.cla()


