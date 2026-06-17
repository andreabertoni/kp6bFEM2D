from . import indata

import sys
sys.path.append("./nwkp6")
from nwkp6 import _common
from nwkp6.mesh import Mesh

def main():

    mesh = Mesh(
        mesh_file_name=indata.mesh_file_name,
        external_border_labels=indata.external_border_labels,
        reg2mat=indata.reg2mat
    )
    
    mesh.data_print()
    print(mesh.triangles)
    print(mesh.vertices)

    mesh.set_finite_element_space(shape_function_kind='LagrangeLinear')

    print(mesh.ddx_per_elem[0])


if __name__ == '__main__':
    _common.tic()
    main()
    _common.toc()