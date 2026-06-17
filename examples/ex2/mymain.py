# -*- coding: utf-8 -*-
"""
Created on Wed Apr  5 18:05:14 2023

@author: andre
"""
#import numpy as np
import meshio

mymesh = meshio.read(
    filename="mymesh.vtk",  file_format="vtk",  # optional if filename is a path; inferred from extension
    # see meshio-convert -h for all possible formats
)

mymesh.write(
    "mymesh.msh",  # str, os.PathLike, or buffer/open file
    # file_format="vtk",  # optional if first argument is a path; inferred from extension
)

# mesh.points, mesh.cells, mesh.cells_dict, ...

# mesh.vtk.read() is also possible
