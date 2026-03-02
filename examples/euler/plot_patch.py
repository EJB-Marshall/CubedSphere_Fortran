import numpy as np
from matplotlib import pyplot as plt
from matplotlib import cm
import h5py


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


#------------------------------------------
# Select variable to plot
#------------------------------------------

var = 0


#------------------------------------------
# Contour Plot Animation
#------------------------------------------



# Calculate global min and max across all solutions and timesteps
# vmin = min(soln_1[:,var,:,:].min(), soln_2[:,var,:,:].min(), soln_3[:,var,:,:].min(),
#            soln_4[:,var,:,:].min(), soln_5[:,var,:,:].min(), soln_6[:,var,:,:].min())
# vmax = max(soln_1[:,var,:,:].max(), soln_2[:,var,:,:].max(), soln_3[:,var,:,:].max(),
#            soln_4[:,var,:,:].max(), soln_5[:,var,:,:].max(), soln_6[:,var,:,:].max())


# Create contour levels
# levels = np.linspace(vmin, vmax, 10)

# Create figure and axis
fig, ax = plt.subplots()

j = 0
for i in range(np.shape(t)[0]):

    X = np.tan(x_coords).T
    Y = np.tan(y_coords).T
    det_g = (1 + X**2)**2 * (1 + Y**2)**2 / (1 + X**2 + Y**2)**3
    sqrt_g = np.sqrt(det_g)
    
    # i = 0
    # Clear previous contour collections
    for coll in ax.collections:
        coll.remove()

    # vmin = solns[:,i,var,:,:].min()
    # vmax = solns[:,i,var,:,:].max()
    

    # Create contour levels
    # levels = np.linspace(vmin, vmax, 40)
    levels = np.linspace(0, 2.5, 50)
    # levels = np.linspace(0.5, 3, 50)

    plt.contourf(x_coords.T,y_coords.T,solns[0,i,var,:,:].T, levels=levels)
    plt.contourf(x_coords.T+2*x_coords.T[-1,-1]+dx,y_coords.T,solns[1,i,var,:,:].T, levels=levels)
    plt.contourf(x_coords.T-2*x_coords.T[-1,-1]-dx,y_coords.T,solns[3,i,var,:,:].T, levels=levels)
    plt.contourf(x_coords.T+4*x_coords.T[-1,-1]+dx,y_coords.T,solns[2,i,var,:,:].T, levels=levels)
    plt.contourf(x_coords.T,y_coords.T+2*y_coords.T[-1,-1]+dy,solns[4,i,var,:,:].T, levels=levels)
    plt.contourf(x_coords.T,y_coords.T-2*y_coords.T[-1,-1]-dy,solns[5,i,var,:,:].T, levels=levels)
    # plt.contourf(x_coords.T,y_coords.T,soln_1[i,var,:,:].T, levels=levels)
    # plt.contourf(x_coords.T+2*x_coords.T[-1,-1]+dx,y_coords.T,soln_2[i,var,:,:].T, levels=levels)
    # plt.contourf(x_coords.T-2*x_coords.T[-1,-1]-dx,y_coords.T,soln_4[i,var,:,:].T, levels=levels)
    # plt.contourf(x_coords.T+4*x_coords.T[-1,-1]+dx,y_coords.T,soln_3[i,var,:,:].T, levels=levels)
    # plt.contourf(x_coords.T,y_coords.T+2*y_coords.T[-1,-1]+dy,soln_5[i,var,:,:].T, levels=levels)
    # plt.contourf(x_coords.T,y_coords.T-2*y_coords.T[-1,-1]-dy,soln_6[i,var,:,:].T, levels=levels)
    plt.colorbar()
    # if j == 0:
    #     cbar = fig.colorbar(cf, ax=ax)
    #     j = 1
    # else:
    #     cbar.update_normal(cf)
    plt.title("t = " +str(t[i]))
    plt.draw()
    plt.pause(0.01)
    plt.cla()
    plt.clf()



#------------------------------------------
# Contour Plot at Fixed timestep
#------------------------------------------

# i = 0
#fig, ax = plt.subplots()
# # Create contour levels
# # levels = np.linspace(vmin, vmax, 100)
# # levels = np.linspace(0.0, 0.9, 11)


# vmin = min(soln_1[i,var,:,:].min(), soln_2[i,var,:,:].min(), soln_3[i,var,:,:].min(),
#            soln_4[i,var,:,:].min(), soln_5[i,var,:,:].min(), soln_6[i,var,:,:].min())
# vmax = max(soln_1[i,var,:,:].max(), soln_2[i,var,:,:].max(), soln_3[i,var,:,:].max(),
#             soln_4[i,var,:,:].max(), soln_5[i,var,:,:].max(), soln_6[i,var,:,:].max())


# levels = np.linspace(vmin, vmax, 11)

# ax.contour(x_coords.T,y_coords.T,soln_1[0,var,:,:].T, levels=levels,colors='red')
# cf = ax.contour(x_coords.T,y_coords.T,soln_1[i,var,:,:].T, levels=levels)



# # X = np.tan(x_coords).T
# # Y = np.tan(y_coords).T
# # det_g = (1 + X**2)**2 * (1 + Y**2)**2 / (1 + X**2 + Y**2)**3
# # sqrt_g = np.sqrt(det_g)

# # vmin = min((soln_1[i,0,:,:]/sqrt_g).min(), (soln_2[i,0,:,:]/sqrt_g).min(), (soln_3[i,0,:,:]/sqrt_g).min(),
# #         (soln_4[i,0,:,:]/sqrt_g).min(), (soln_5[i,0,:,:]/sqrt_g).min(), (soln_6[i,0,:,:]/sqrt_g).min())
# # vmax = max((soln_1[i,0,:,:]/sqrt_g).max(), (soln_2[i,0,:,:]/sqrt_g).max(), (soln_3[i,0,:,:]/sqrt_g).max(),
# #         (soln_4[i,0,:,:]/sqrt_g).max(), (soln_5[i,0,:,:]/sqrt_g).max(), (soln_6[i,0,:,:]/sqrt_g).max())


# # levels = np.linspace(vmin, vmax, 100)

# # cf = ax.contour(x_coords.T,y_coords.T,soln_1[i,0,:,:].T/sqrt_g, levels=levels)
# # ax.contour(x_coords.T,y_coords.T,soln_1[0,0,:,:].T/sqrt_g,levels=levels,colors='red')


# cbar = fig.colorbar(cf, ax=ax)
# plt.show()




#-----------------------------------
# 3D Plot Animation
#-----------------------------------
# fig, ax = plt.subplots(subplot_kw={"projection": "3d"})
# for i in range(np.shape(t)[0]):

    
#         CS = ax.plot_surface(x_coords.T,y_coords.T,soln_1[i,var,:,:].T, cmap=cm.coolwarm)
#         ax.plot_surface(x_coords.T+2*x_coords.T[-1,-1]+dx,y_coords.T,soln_2[i,var,:,:].T, cmap=cm.coolwarm)
#         ax.plot_surface(x_coords.T-2*x_coords.T[-1,-1]-dx,y_coords.T,soln_4[i,var,:,:].T, cmap=cm.coolwarm)
#         ax.plot_surface(x_coords.T+4*x_coords.T[-1,-1]+dx,y_coords.T,soln_3[i,var,:,:].T, cmap=cm.coolwarm )
#         # ax.plot_surface(x_coords.T,y_coords.T+2*y_coords.T[-1,-1]+dy,soln_5[i,var,:,:].T, cmap=cm.coolwarm )
#         # ax.plot_surface(x_coords.T,y_coords.T-2*y_coords.T[-1,-1]-dy,soln_6[i,var,:,:].T, cmap=cm.coolwarm)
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
# i = 2100
# CS = ax.plot_surface(x_coords.T,y_coords.T,soln_1[i,var,:,:].T, cmap=cm.coolwarm)
# ax.plot_surface(x_coords.T+2*x_coords.T[-1,-1]+dx,y_coords.T,soln_2[i,var,:,:].T, cmap=cm.coolwarm)
# ax.plot_surface(x_coords.T-2*x_coords.T[-1,-1]-dx,y_coords.T,soln_4[i,var,:,:].T, cmap=cm.coolwarm)
# ax.plot_surface(x_coords.T+4*x_coords.T[-1,-1]+dx,y_coords.T,soln_3[i,var,:,:].T, cmap=cm.coolwarm )
# # ax.plot_surface(x_coords.T,y_coords.T+2*y_coords.T[-1,-1]+dy,soln_5[i,var,:,:].T, cmap=cm.coolwarm )
# # ax.plot_surface(x_coords.T,y_coords.T-2*y_coords.T[-1,-1]-dy,soln_6[i,var,:,:].T, cmap=cm.coolwarm)
# # plt.colorbar()
# ax.set_zlim(-0.25,0.25)
# plt.title(t[i])
# plt.show()



#-----------------------------------
# 1D Plot Animation
#-----------------------------------
# fig, ax = plt.subplots()
# for i in range(np.shape(t)[0]):

    
#         CS = ax.plot(x_coords[25,:],soln_1[i,var,25,:])
#         # plt.colorbar()
#         # ax.set_xlim(-0.5,0.5)
#         plt.draw()
#         plt.title(t[i])
#         plt.pause(0.01)
#         ax.cla()


