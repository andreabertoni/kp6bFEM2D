import numpy as np
from nwkp6.ffem_io import ffmsh_2d_size_read, ffmsh_2d_data_read
import nwkp6.shape as shape
import matplotlib.tri as tri
#from nwkp6 import _constants
#from nwkp6 import _common
#from scipy.sparse.csgraph import reverse_cuthill_mckee
#from scipy.sparse import coo_matrix

class Mesh:
    def __init__(self, mesh_file_name, reg2mat, external_border_labels, lengthscale=1):

        self.mesh_file_name = mesh_file_name
        self.reg2mat = reg2mat
        self.external_border_labels = external_border_labels
        self.lengthscale = lengthscale

        # read mesh data from a .msh file
        v_num, e_num, t_num = ffmsh_2d_size_read( mesh_file_name )
        v_xy, v_l, e_v, e_l, t_v, t_l = ffmsh_2d_data_read( mesh_file_name , v_num, e_num, t_num )
        
        # number of elements
        self.nelem = t_num
        # total number of geometrical nodes
        self.ng_nodes = v_num
    
        # vertices [x,y]
        self.vertices = v_xy.T * lengthscale
    
        # connectivity vector [i,j,k]
        self.triangles = t_v.T-1
    
        # geometrical nodes per element
        self.nodes_per_elem = self.triangles.shape[1]
    
        # vertices indices of each border edge
        self.edge_vertices = e_v.T.astype(int)-1
    
        # edge labels
        self.edges_label = e_l
        
        # triangles labels
        self.triangles_label = t_l
    
        # vertices labels
        self.vertices_label = v_l
    
        # border nodes indices
        self.border_nodes = np.where( np.isin (self.vertices_label , external_border_labels ) )[0]
        self.outer_nodes = np.array([], dtype=int)
    
        self.material_per_element = np.vectorize(reg2mat.get)(self.triangles_label)
    
        self.triangulation = tri.Triangulation(self.vertices[:,0], self.vertices[:,1], self.triangles)
        self.trifinder = self.triangulation.get_trifinder()

    def set_finite_element_space(self, shape_function_kind='LagrangeLinear'):

        self.shape_function_kind = shape_function_kind

        # nodes for each element (Triangular mesh: [3,3,3,...,3])
        self.nodes_per_elem = np.full(self.nelem, 3)
        
        # degrees of freedom per node (Lagrange: [1,1,1,...,1])
        self.dlnc = np.full(self.ng_nodes, 1)

        # the cumulative sum of "dlnc" is useful (Lagrange: [0,1,2,3,6,...])
        self.dlnc_cumul = np.pad(np.cumsum(self.dlnc), (1,0), 'constant', constant_values=0)

        self.nodes_per_elem = np.full(self.nelem, 3)

        # total degrees of freedom per element (Lagrange + triangular mesh: [3,3,3,...,3])
        self.total_dof_per_elem = np.full(self.nelem, 3)

        # jacobian matrix for each element
        self.jacobian_per_elem = np.zeros((self.nelem, 2, 2))
        self.inverse_jacobian_per_elem = np.zeros((self.nelem, 2, 2))
        self.jacobian_determinant_per_elem = np.zeros(self.nelem)

        # derivative operators (integrated) per element
        self.ddx_per_elem = np.zeros((self.nelem, 3, 3))
        self.ddy_per_elem = np.zeros((self.nelem, 3, 3))
        self.dxl_per_elem = np.zeros((self.nelem, 3, 3))
        self.dxr_per_elem = np.zeros((self.nelem, 3, 3))
        self.dyl_per_elem = np.zeros((self.nelem, 3, 3))
        self.dyr_per_elem = np.zeros((self.nelem, 3, 3))
        self.dxdy_per_elem = np.zeros((self.nelem, 3, 3))
        self.dydx_per_elem = np.zeros((self.nelem, 3, 3))
        self.I_per_elem = np.zeros((self.nelem, 3, 3))

        for iel in range(self.nelem):
            # nodes coordinates
            element_nodes_indices = self.triangles[iel]
            element_nodes_coordinates = self.vertices[element_nodes_indices]
            x  = element_nodes_coordinates[:,0]
            y  = element_nodes_coordinates[:,1]
            jacobian  = np.array(
                [
                    [x[0]-x[2],x[1]-x[2]],
                    [y[0]-y[2],y[1]-y[2]]
                ]
            )
            self.jacobian_per_elem[iel,:,:] = jacobian
            self.inverse_jacobian_per_elem[iel,:,:] = np.linalg.inv(jacobian)
            jacobian_determinant = (x[0]-x[2])*(y[1]-y[2])-(x[1]-x[2])*(y[0]-y[2])
            self.jacobian_determinant_per_elem[iel] = jacobian_determinant

            self.ddx_per_elem[iel,:,:]  = shape.ddx(J=jacobian, detJ=jacobian_determinant)
            self.ddy_per_elem[iel,:,:]  = shape.ddy(J=jacobian, detJ=jacobian_determinant)
            self.dxl_per_elem[iel,:,:]  = shape.dxl(J=jacobian, detJ=jacobian_determinant)
            self.dxr_per_elem[iel,:,:]  = shape.dxr(J=jacobian, detJ=jacobian_determinant)
            self.dyl_per_elem[iel,:,:]  = shape.dyl(J=jacobian, detJ=jacobian_determinant)
            self.dyr_per_elem[iel,:,:]  = shape.dyr(J=jacobian, detJ=jacobian_determinant)
            self.dxdy_per_elem[iel,:,:] = shape.dxdy(J=jacobian, detJ=jacobian_determinant)
            self.dydx_per_elem[iel,:,:] = shape.dydx(J=jacobian, detJ=jacobian_determinant)
            self.I_per_elem[iel,:,:]    = shape.I(J=jacobian, detJ=jacobian_determinant)

    def data_print(self):
        print("Number of elements = {}".format(self.nelem),end='\n\n')
        print("Number of nodes per element = {}".format(self.nelem),end='\n\n')
        print("Number of geometric nodes = {}".format(self.nelem),end='\n\n')
        print(self.reg2mat,end='\n\n')