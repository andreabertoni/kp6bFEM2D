import os
cdir = os.path.dirname(__file__)

os.path.join(cdir, "/mesh.msh")
mesh_file_name = os.path.join(cdir, "mesh.msh")

external_border_labels = [2,3,4,5,6,7]
reg2mat = {
    1 : 'Si',
    2 : 'Ge'
}
