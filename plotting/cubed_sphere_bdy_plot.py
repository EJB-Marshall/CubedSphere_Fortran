"""
cubed_sphere_bdy_plot.py

Plots the boundary overlap on a cubed sphere projection
for two adjacent patches

Created by Elliot Marshall 01-03-2026

"""

import numpy as np
from matplotlib import pyplot as plt
import pyvista as pv
from mpl_toolkits.mplot3d import Axes3D

#############################################
# Set up computational grid
#############################################

# Set grid domain (same discretisation size along each direction)
N_cell = 10 # Number of cell centres
N = N_cell+1 # Number of vertices
interval_comp = (-np.pi/4,np.pi/4) 


dx = (interval_comp[1]-interval_comp[0])/N_cell

# Create vertex arrays
comp_start = interval_comp[0]
comp_end = interval_comp[1]


coordinates_comp = np.linspace(comp_start, comp_end, N)
xi_vertex_mesh, eta_vertex_mesh = np.meshgrid(coordinates_comp,coordinates_comp,indexing='ij')


# Create arrays with cell centre locations (including ghost points!)
comp_start = interval_comp[0] + (0.5 - 2)*dx
comp_end = interval_comp[1] + (2 - 0.5)*dx

coordinates_comp_cells = np.linspace(comp_start, comp_end, N_cell+4)
xi_cell_mesh, eta_cell_mesh = np.meshgrid(coordinates_comp_cells,coordinates_comp_cells,indexing='ij')

#############################################
# Construct Sphere Cells/Vertices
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

xcart_vertex = []
ycart_vertex = []
zcart_vertex = []

xcart_cell = []
ycart_cell = []
zcart_cell = []


# Create coordinate arrays for cell vertices and centres

for p in range(1,7):
    xcart_tmp,ycart_tmp,zcart_tmp = convert_comp_to_cart(p,xi_vertex_mesh,eta_vertex_mesh)
    xcart_vertex.append(xcart_tmp)
    ycart_vertex.append(ycart_tmp)
    zcart_vertex.append(zcart_tmp)


    xcart_tmp,ycart_tmp,zcart_tmp = convert_comp_to_cart(p,xi_cell_mesh,eta_cell_mesh)
    xcart_cell.append(xcart_tmp)
    ycart_cell.append(ycart_tmp)
    zcart_cell.append(zcart_tmp)


##############################################
# Plot Sphere using matplotlib 
# (This doesn't really work - matplotlib can't 
# properly render the cell centres on top of 
# the surface plot)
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
alpha = 1.0 # Alpha measures how transparent the colour is
red = (1,0,0,alpha)
yellow = (1,1,0,alpha)
blue = (0,0,1,alpha)
orange = (1,128/255,0,alpha)
white = (1,1,1,0.01)
# Facecolours = [yellow, red, yellow, red, blue, blue]
Facecolours = [white,white,white,white,white,white]

# Edge colours
black = (0,0,0,1.0)
test = [0,3,4,5]

# for p in test:
#     ax.plot_surface(xcart_vertex[p], ycart_vertex[p], zcart_vertex[p],facecolor = Facecolours[p],edgecolor=black,linewidth=0.3)


ax.plot_surface(xcart_vertex[0], ycart_vertex[0], zcart_vertex[0],facecolor = Facecolours[0],edgecolor=black,linewidth=0.3)
ax.plot_surface(xcart_vertex[3], ycart_vertex[3], zcart_vertex[3],facecolor = Facecolours[0],edgecolor=black,linewidth=0.3)

# Plot partial north/south pole patches
for i in range(0,N):
    ax.plot_surface(xcart_vertex[4][i:i+2,:N-i], ycart_vertex[4][i:i+2,:N-i], zcart_vertex[4][i:i+2,:N-i],facecolor = Facecolours[0],edgecolor=black,linewidth=0.3)
    ax.plot_surface(xcart_vertex[5][i:i+2,i:], ycart_vertex[5][i:i+2,i:], zcart_vertex[5][i:i+2,i:],facecolor = Facecolours[0],edgecolor=black,linewidth=0.3)

# Plot lines over ghost points
ax.plot(xcart_cell[0][2,2:-2], ycart_cell[0][2,2:-2], zcart_cell[0][2,2:-2],'--',color='black',alpha=0.8,linewidth=0.7)
ax.plot(xcart_cell[0][3,3:-3], ycart_cell[0][3,3:-3], zcart_cell[0][3,3:-3],'--',color='black',alpha=0.8,linewidth=0.7)
ax.plot(xcart_cell[3][-3,2:-2], ycart_cell[3][-3,2:-2], zcart_cell[3][-3,2:-2],'--',color='black',alpha=0.8,linewidth=0.7)
ax.plot(xcart_cell[3][-4,3:-3], ycart_cell[3][-4,3:-3], zcart_cell[3][-4,3:-3],'--',color='black',alpha=0.8,linewidth=0.7)


# Plot cell centres
ax.scatter(xcart_cell[0][:10,2:-2],ycart_cell[0][:10,2:-2],zcart_cell[0][:10,2:-2],marker='o',facecolor='none',edgecolors=blue,s=3)
ax.scatter(xcart_cell[3][-9:,2:-2],ycart_cell[3][-9:,2:-2],zcart_cell[3][-9:,2:-2],marker='o',facecolor='red',s=3)

# Plot boundary lines
width = 1.5
ax.plot(xcart_vertex[0][:10,0], ycart_vertex[0][:10,0], zcart_vertex[0][:10,0],linewidth=width,color='black')
ax.plot(xcart_vertex[0][:10,-1], ycart_vertex[0][:10,-1], zcart_vertex[0][:10,-1],linewidth=width,color='black')
ax.plot(xcart_vertex[3][1:11,0], ycart_vertex[3][1:11,0], zcart_vertex[3][1:11,0],linewidth=width,color='black')
ax.plot(xcart_vertex[3][1:11,-1], ycart_vertex[3][1:11,-1], zcart_vertex[3][1:11,-1],linewidth=width,color='black')
ax.plot(xcart_vertex[0][0,:], ycart_vertex[0][0,:], zcart_vertex[0][0,:],linewidth=width,color='black')




# Set axis limits   
ax.set_xlim(-1.3,1.3)
ax.set_ylim(-1.3,1.3)
ax.set_ylim(-1.3,1.3)

# Set viewing angle (in degrees!)
elev = 0
azim = 315
ax.view_init(elev, azim)

# Remove axes
ax.set_axis_off()

# Zoom in on axes
zoom = 1.9  # default is effectively 1.0
ax.get_proj  # access the projection
scale = np.diag([zoom, zoom, zoom, 1.0])
ax.get_proj = lambda: np.dot(scale, Axes3D.get_proj(ax))

# Tight layout
fig.tight_layout()


# Plot image
plt.show()
