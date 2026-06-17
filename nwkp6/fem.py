import numpy as np
from scipy.sparse import csr_matrix, coo_matrix, tril, triu
from scipy.sparse.linalg import eigsh
from nwkp6 import _common
from nwkp6 import shape


def solve(mesh, hamiltonian_dict, epot_per_elem=None, neig=30, sigma=0.0, tol=1e-10):

    """
    Questa funzione ha 4 parti:
    1) assemblaggio delle matrici globali per il problema A x = lambda B x
        for i in element:
            - costruisco la matrice elemento
            - posiziono gli elementi di matrice nella matrice globale
    2) metto le boundary conditions
    3) diagonalizzazione 
    4) post-processing di autovalori e autovettori
    """
    if epot_per_elem is None:
        epot_per_elem = np.zeros(mesh.nelem)

    ###### ASSEMBLY ########
    nn = mesh.dlnc.sum() * 6
    nq = np.sum((mesh.total_dof_per_elem * 6)**2)
    row_agl = np.empty(nq, dtype=int)
    col_agl = np.empty(nq, dtype=int)
    row_bgl = np.empty(nq, dtype=int)
    col_bgl = np.empty(nq, dtype=int)
    data_agl = np.empty(nq, dtype=complex)
    data_bgl = np.empty(nq, dtype=float)
    j=0
    k=0
    for iel in range(mesh.nelem):
        # get coo arrays
        kloce = _common.get_loce(kconec=mesh.triangles[iel], dlnc_cumul=mesh.dlnc_cumul, ncom=6)
        nd = len(kloce)

        # the hamiltonian for this element
        hamiltonian = hamiltonian_dict[mesh.material_per_element[iel]] 
        
        # compute stiffness and overlap element matrices
        aelm2or = np.kron( mesh.ddx_per_elem[iel]  , hamiltonian.Hxxr ) \
                + np.kron( mesh.ddy_per_elem[iel]  , hamiltonian.Hyyr ) \
                + np.kron( mesh.dxdy_per_elem[iel] , hamiltonian.Hxyr ) \
                + np.kron( mesh.dydx_per_elem[iel] , hamiltonian.Hyxr ) 

        aelm1or = np.kron( mesh.dxl_per_elem[iel]  , -hamiltonian.HxR  ) \
                + np.kron( mesh.dxr_per_elem[iel] , hamiltonian.HxL   ) \
                + np.kron( mesh.dyl_per_elem[iel]  , -hamiltonian.HyR ) \
                + np.kron( mesh.dyr_per_elem[iel] , hamiltonian.HyL   ) 

        aelm0or = np.kron( mesh.I_per_elem[iel]  , hamiltonian.H00r ) 

        belm = np.kron(mesh.I_per_elem[iel] , np.eye(6))
        
        epotmat = np.kron( mesh.I_per_elem[iel] ,  np.diag(np.full(6, epot_per_elem[iel]))  )

        aelm = aelm2or + aelm1or + aelm0or  + epotmat

        # note: the KL hamiltonian has some zero entries...
        # do not put zero entries in the global matrices
        mask_data_aelm = np.nonzero(aelm)
        mask_data_belm = np.nonzero(belm)
        data_aelm = aelm[mask_data_aelm]
        data_belm = belm[mask_data_belm]
        data_agl[j:j+len(data_aelm)] = data_aelm
        row_agl[j:j+len(data_aelm)] = kloce[mask_data_aelm[0]]
        col_agl[j:j+len(data_aelm)] = kloce[mask_data_aelm[1]]
        data_bgl[k:k+len(data_belm)] = data_belm
        row_bgl[k:k+len(data_belm)] = kloce[mask_data_belm[0]]
        col_bgl[k:k+len(data_belm)] = kloce[mask_data_belm[1]]
        j += len(data_aelm)
        k += len(data_belm)
    
    data_agl = data_agl[:j]
    row_agl = row_agl[:j]
    col_agl = col_agl[:j]
    data_bgl = data_bgl[:k]
    row_bgl = row_bgl[:k]
    col_bgl = col_bgl[:k]

    # build global sparse matrices
    agl = coo_matrix((data_agl, (row_agl, col_agl)), shape=(nn, nn))
    bgl = coo_matrix((data_bgl, (row_bgl, col_bgl)), shape=(nn, nn))
    #agl.eliminate_zeros()
    #bgl.eliminate_zeros()
    agl = triu( agl.tocsr() )
    bgl = triu( bgl.tocsr() )
    agl += tril(agl.getH(), k=-1)
    bgl += tril(bgl.transpose(), k=-1)

    ######### BOUNDARY CONDITIONS #########
    # magari lo metto più esplicito dato che conoscole dimensioni
    to_delete = []
    for i in range(mesh.border_nodes.shape[0]):
        to_delete.append(_common.get_loce(np.array([mesh.border_nodes[i]]), mesh.dlnc_cumul, ncom=6)[:6])
    to_delete = np.hstack(to_delete)

    agl = delete_from_csr(agl, row_indices=to_delete, col_indices=to_delete )
    bgl = delete_from_csr(bgl, row_indices=to_delete, col_indices=to_delete )

    ###### DIAGONALIZATION ####### 
    eigvals, eigvecs = eigsh(
        A = agl,
        M = bgl,
        k=neig,
        which="LM",
        v0=None,
        sigma = sigma,
        tol=tol
    )

    ####### POST PROCESSING ########
    # the wave function is manually set to zero
    # on the outer border nodes
    a = np.full( nn , 1 , dtype=bool )
    a[to_delete] = False
    post_processed_eigvecs = np.zeros(( nn , eigvecs.shape[1] ), dtype=complex)
    post_processed_eigvecs[a,:] = eigvecs
    eigvecs = post_processed_eigvecs

    # sorting
    eigvals, eigvecs = sort_eig(eigvals, eigvecs)

    # reshape in (dof per node, components, eigenvalue number)
    eigvecs = eigvecs.reshape((mesh.dlnc.sum(), 6, neig))

    # compute norm of the wave function
    norm = get_norm(mesh, eigvecs)
    eigvecs = np.divide(eigvecs, np.sqrt(norm.sum(axis=0)))

    return eigvals, eigvecs, norm



def delete_from_csr(mat, row_indices=[], col_indices=[]):
    """
    Remove the rows (denoted by ``row_indices``) and columns (denoted by ``col_indices``) from the CSR sparse matrix ``mat``.
    WARNING: Indices of altered axes are reset in the returned matrix
    """
    if not isinstance(mat, csr_matrix):
        raise ValueError("works only for CSR format -- use .tocsr() first")

    rows = []
    cols = []
    if row_indices.any():
        rows = list(row_indices)
    if col_indices.any():
        cols = list(col_indices)

    if len(rows) > 0 and len(cols) > 0:
        row_mask = np.ones(mat.shape[0], dtype=bool)
        row_mask[rows] = False
        col_mask = np.ones(mat.shape[1], dtype=bool)
        col_mask[cols] = False
        return mat[row_mask][:,col_mask]
    elif len(rows) > 0:
        mask = np.ones(mat.shape[0], dtype=bool)
        mask[rows] = False
        return mat[mask]
    elif len(cols) > 0:
        mask = np.ones(mat.shape[1], dtype=bool)
        mask[cols] = False
        return mat[:,mask]
    else:
        return mat


def sort_eig(eigvals, eigvecs):
    # sort according ascending magnitude
    mask = np.argsort(np.abs(eigvals))
    eigvecs = eigvecs[:,mask]
    eigvals = eigvals[mask]
    return eigvals, eigvecs

def get_norm(mesh, eigvecs):
    
    ###### COMPUTE WAVE FUNCTION NORM #######    
    norm = np.zeros((6,eigvecs.shape[-1]))
    for iel in np.arange(mesh.nelem):
        
        detJ = mesh.jacobian_determinant_per_elem[iel]
        N = shape.N
        wt = shape.wt
        nodes_indices = mesh.triangles[iel]
        nodeloc = _common.get_loce(kconec = nodes_indices, dlnc_cumul=mesh.dlnc_cumul, ncom=1)

        for nu in range(eigvecs.shape[-1]):
            psi_nodal = eigvecs[nodeloc,:,nu]

            psi_gauss_sq = np.abs(np.einsum('ik,ij->jk', psi_nodal, N))**2 
            norm[:,nu] += np.einsum('jk,j->k', psi_gauss_sq, wt) * detJ
    
    return norm  

####################################################################################################
####################################################################################################


def interpolate_wave_function(mesh, psi, coords):
    nk = psi.shape[0]
    #ntot = psi.shape[1]
    ncom = psi.shape[2]
    neig = psi.shape[3]
    x = coords[:,0]
    y = coords[:,1]
    npts = coords.shape[0]
    psi_interp = np.zeros((nk, npts, ncom, neig), dtype=complex)    
    iels = mesh.trifinder(x, y)
    for i in np.arange(len(iels), dtype=int)[iels>=0]:
        # get geometric info fo this element
        iel = iels[i]
        nodes_indices = mesh.triangles[iel]
        vertices = mesh.vertices[nodes_indices]
        x_vert = vertices[:,0]
        y_vert = vertices[:,1]

        # get the reference coordinates
        p_coords = np.array([[x[i]- x_vert[2]],
                            [y[i] - y_vert[2]]])
        local_coords = mesh.inverse_jacobian_per_elem[iel,:,:] @ p_coords
        csi = local_coords[0]
        eta = local_coords[1]
        # evaluate polynomial function
        N = shape.fun(csi, eta)

        # get the wave function on the nodes of this element
        nodeloc = _common.get_loce(kconec = nodes_indices, dlnc_cumul=mesh.dlnc_cumul, ncom=1)

        # evaluate scalar product with lagrange basis 
        psi_interp[:,i,:,:] = np.einsum('ijlm,jk->ilm', psi[:, nodeloc, :, :], N, optimize="greedy")
    return psi_interp