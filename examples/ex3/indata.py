import os
import numpy as np
cdir = os.path.dirname(__file__)

os.path.join(cdir, "/mesh.msh")
mesh_file_name = os.path.join(cdir, "mesh.msh")

external_border_labels = [2,3,4,5,6,7]

# Ge fraction in SiGe alloy
xSiGealloy_input_1 = 0.5
xSiGealloy_input_2 = 0.7

ev1= 0.0 #eV
ev2=-0.1 #eV

# grid on kz vector on which to solve H and plot bands 
numkvec= 5             # how many k points 
#kvecdirection= (0,0,1)   # direction on which bands are plotted x,y,z vector
kzvecmaxrel= 0.1          # max k in units of (pi/sqrt(3)A) with A=lattice constant
theta = np.arccos(1./np.sqrt(3.))
phi = np.pi/4.

neig = 12