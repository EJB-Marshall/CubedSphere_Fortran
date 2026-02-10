import numpy as np
from matplotlib import pyplot as plt
import h5py


Output_1 = h5py.File('./HDF_Files/test_save3.hdf5', 'r')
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

print(soln_1.shape)


# Calculate global min and max across all solutions and timesteps
vmin = min(soln_1[:,0,:,:].min(), soln_2[:,0,:,:].min(), soln_3[:,0,:,:].min(),
           soln_4[:,0,:,:].min(), soln_5[:,0,:,:].min(), soln_6[:,0,:,:].min())
vmax = max(soln_1[:,0,:,:].max(), soln_2[:,0,:,:].max(), soln_3[:,0,:,:].max(),
           soln_4[:,0,:,:].max(), soln_5[:,0,:,:].max(), soln_6[:,0,:,:].max())




# Create contour levels
# levels = np.linspace(vmin, vmax, 100)
# levels = np.linspace(-3, 10, 50)

# Create figure and axis
fig, ax = plt.subplots()

# for i in range(1001):

#     X = np.tan(x_coords).T
#     Y = np.tan(y_coords).T
#     det_g = (1 + X**2)**2 * (1 + Y**2)**2 / (1 + X**2 + Y**2)**3
#     sqrt_g = np.sqrt(det_g)
    
#     # i = 400
#     # Clear previous contour collections
#     for coll in ax.collections:
#         coll.remove()

#     vmin = min(soln_1[i,0,:,:].min(), soln_2[i,0,:,:].min(), soln_3[i,0,:,:].min(),
#            soln_4[i,0,:,:].min(), soln_5[i,0,:,:].min(), soln_6[i,0,:,:].min())
#     vmax = max(soln_1[i,0,:,:].max(), soln_2[i,0,:,:].max(), soln_3[i,0,:,:].max(),
#             soln_4[i,0,:,:].max(), soln_5[i,0,:,:].max(), soln_6[i,0,:,:].max())
    

#     # vmin = min((soln_1[i,0,:,:]/sqrt_g).min(), (soln_2[i,0,:,:]/sqrt_g).min(), (soln_3[i,0,:,:]/sqrt_g).min(),
#     #        (soln_4[i,0,:,:]/sqrt_g).min(), (soln_5[i,0,:,:]/sqrt_g).min(), (soln_6[i,0,:,:]/sqrt_g).min())
#     # vmax = max((soln_1[i,0,:,:]/sqrt_g).max(), (soln_2[i,0,:,:]/sqrt_g).max(), (soln_3[i,0,:,:]/sqrt_g).max(),
#     #         (soln_4[i,0,:,:]/sqrt_g).max(), (soln_5[i,0,:,:]/sqrt_g).max(), (soln_6[i,0,:,:]/sqrt_g).max())


#     # Create contour levels
#     levels = np.linspace(vmin, vmax, 100)
#     # levels = np.linspace(0.0, 1.9, 11)

#     cf = ax.contourf(x_coords.T,y_coords.T,soln_1[i,0,:,:].T, levels=levels)
#     ax.contourf(x_coords.T+2*x_coords.T[-1,-1]+dx,y_coords.T,soln_2[i,0,:,:].T, levels=levels)
#     ax.contourf(x_coords.T-2*x_coords.T[-1,-1]-dx,y_coords.T,soln_4[i,0,:,:].T, levels=levels)
#     ax.contourf(x_coords.T+4*x_coords.T[-1,-1]+dx,y_coords.T,soln_3[i,0,:,:].T, levels=levels)
#     ax.contourf(x_coords.T,y_coords.T+2*y_coords.T[-1,-1]+dy,soln_5[i,0,:,:].T, levels=levels)
#     ax.contourf(x_coords.T,y_coords.T-2*y_coords.T[-1,-1]-dy,soln_6[i,0,:,:].T, levels=levels)

#     # cf = ax.contourf(x_coords.T,y_coords.T,soln_1[i,0,:,:].T/sqrt_g, levels=levels)
#     # ax.contourf(x_coords.T+2*x_coords.T[-1,-1]+dx,y_coords.T,soln_2[i,0,:,:].T/sqrt_g, levels=levels)
#     # ax.contourf(x_coords.T-2*x_coords.T[-1,-1]-dx,y_coords.T,soln_4[i,0,:,:].T/sqrt_g, levels=levels)
#     # ax.contourf(x_coords.T+4*x_coords.T[-1,-1]+dx,y_coords.T,soln_3[i,0,:,:].T/sqrt_g, levels=levels)
#     # ax.contourf(x_coords.T,y_coords.T+2*y_coords.T[-1,-1]+dy,soln_5[i,0,:,:].T/sqrt_g, levels=levels)
#     # ax.contourf(x_coords.T,y_coords.T-2*y_coords.T[-1,-1]-dy,soln_6[i,0,:,:].T/sqrt_g, levels=levels)


#     # Add colorbar only on first iteration
#     if i == 0:
#         cbar = fig.colorbar(cf, ax=ax)
        
#     plt.draw()
#     plt.pause(0.01)
#     ax.cla()

i = 100
# Create contour levels
# levels = np.linspace(vmin, vmax, 100)
levels = np.linspace(0.0, 0.9, 11)


vmin = min(soln_1[i,0,:,:].min(), soln_2[i,0,:,:].min(), soln_3[i,0,:,:].min(),
           soln_4[i,0,:,:].min(), soln_5[i,0,:,:].min(), soln_6[i,0,:,:].min())
vmax = max(soln_1[i,0,:,:].max(), soln_2[i,0,:,:].max(), soln_3[i,0,:,:].max(),
            soln_4[i,0,:,:].max(), soln_5[i,0,:,:].max(), soln_6[i,0,:,:].max())

ax.contour(x_coords.T,y_coords.T,soln_1[0,0,:,:].T, levels=levels,colors='red')
cf = ax.contour(x_coords.T,y_coords.T,soln_1[i,0,:,:].T, levels=levels)



# X = np.tan(x_coords).T
# Y = np.tan(y_coords).T
# det_g = (1 + X**2)**2 * (1 + Y**2)**2 / (1 + X**2 + Y**2)**3
# sqrt_g = np.sqrt(det_g)

# vmin = min((soln_1[i,0,:,:]/sqrt_g).min(), (soln_2[i,0,:,:]/sqrt_g).min(), (soln_3[i,0,:,:]/sqrt_g).min(),
#         (soln_4[i,0,:,:]/sqrt_g).min(), (soln_5[i,0,:,:]/sqrt_g).min(), (soln_6[i,0,:,:]/sqrt_g).min())
# vmax = max((soln_1[i,0,:,:]/sqrt_g).max(), (soln_2[i,0,:,:]/sqrt_g).max(), (soln_3[i,0,:,:]/sqrt_g).max(),
#         (soln_4[i,0,:,:]/sqrt_g).max(), (soln_5[i,0,:,:]/sqrt_g).max(), (soln_6[i,0,:,:]/sqrt_g).max())


# levels = np.linspace(vmin, vmax, 100)

# cf = ax.contour(x_coords.T,y_coords.T,soln_1[i,0,:,:].T/sqrt_g, levels=levels)
# ax.contour(x_coords.T,y_coords.T,soln_1[0,0,:,:].T/sqrt_g,levels=levels,colors='red')


cbar = fig.colorbar(cf, ax=ax)
plt.show()





