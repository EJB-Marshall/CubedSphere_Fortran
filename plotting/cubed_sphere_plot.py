"""
cubed_sphere_plot.py

Plots gnomic cubed sphere projection on the surface of a sphere

Created by Elliot Marshall 01-03-2026

"""

import numpy as np
from matplotlib import pyplot as plt

#############################################
# Set up computational grid
#############################################

# Set grid domain (same discretisation size along each direction)
N_cell = 20 # Number of cell centres
N = N_cell+1 # Number of vertices
interval_comp = (-np.pi/4,np.pi/4) 


dx = (interval_comp[1]-interval_comp[0])/N_cell

# Create vertex arrays
comp_start = interval_comp[0] 
comp_end = interval_comp[1] 


coordinates_comp = np.linspace(comp_start, comp_end, N)
xi_cell_mesh, eta_cell_mesh = np.meshgrid(coordinates_comp,coordinates_comp,indexing='ij')

#############################################
# Construct Sphere Faces
#############################################
def convert_comp_to_cart(p_num,xi,eta):
    
    X = np.tan(xi)
    Y = np.tan(eta)
    D = np.sqrt(1.0 + X**(2.0) + Y**(2.0))

                
    if p_num == 1:
            xcart = 1.0/D
            ycart = X/D
            zcart = Y/D

    elif p_num == 2:
            xcart = -X/D
            ycart = 1.0/D
            zcart = Y/D

    elif p_num == 3:
            xcart = -1.0/D
            ycart = -X/D
            zcart = Y/D

    elif p_num == 4:
            xcart = X/D
            ycart = -1.0/D
            zcart = Y/D

    elif p_num == 5:
            xcart = -Y/D
            ycart = X/D
            zcart = 1.0/D

    elif p_num == 6:
            xcart = Y/D
            ycart = X/D
            zcart = -1.0/D

    
    return xcart, ycart, zcart

xcart = []
ycart = []
zcart = []

for p in range(1,7):
    xcart_tmp,ycart_tmp,zcart_tmp = convert_comp_to_cart(p,xi_cell_mesh,eta_cell_mesh)
    xcart.append(xcart_tmp)
    ycart.append(ycart_tmp)
    zcart.append(zcart_tmp)



##############################################
# Plot Sphere
##############################################
# My standard plotting parameters for papers
plt.rcParams.update({"text.usetex": True,
    "font.family": "serif",
    "font.serif": "Computer Modern",
    "savefig.bbox": "tight",
    "savefig.format": "pdf"})
plt.rc('font', size=16)


fig = plt.figure()
ax = fig.add_subplot(projection='3d')

# Face colours
alpha = 1 # Alpha measures how transparent the colour is
red = (1,0,0,alpha)
yellow = (1,1,0,alpha)
blue = (0,0,1,alpha)
orange = (1,128/255,0,alpha)
Facecolours = [yellow, red, yellow, red, blue, blue]

# Edge colours
black = (0,0,0,1.0)


for p in range(6):
    ax.plot_surface(xcart[p], ycart[p], zcart[p],facecolor = Facecolours[p],edgecolor=black,linewidth=0.3)

# Set axis limits   
ax.set_xlim(-1.3,1.3)
ax.set_ylim(-1.3,1.3)
ax.set_ylim(-1.3,1.3)

# Set viewing angle (in degrees!)
elev = 12
azim = 350
ax.view_init(elev, azim)

# Remove axes
ax.set_axis_off()

# Tight layout
fig.tight_layout()
# plt.margins(x=0)



# Plot image
plt.show()