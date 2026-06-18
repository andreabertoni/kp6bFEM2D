from . import indata

import sys
import os
sys.path.append("./nwkp6")
import numpy as np
from nwkp6 import _common
from nwkp6._physconstants import hbar, elmass0, elcharge, h2su2m0
from nwkp6.mesh import Mesh
from nwkp6 import fem
from nwkp6.makebulkham import Hamiltonian
from nwkp6._materialparams import kpparams_db, kpparams_SiGex
import ast
def kpparams_user(name):
    with open("examples/ex3/user_parameters.dict", "r") as f:
        d = ast.literal_eval(f.read())
    return d[name]
import ast
def kpparams_user(name):
    with open("examples/ex3/user_parameters.dict", "r") as f:
        d = ast.literal_eval(f.read())
    return d[name]

from nwkp6 import visualization
from matplotlib.patches import Polygon

import matplotlib.pyplot as plt

def main():

    reg2mat = {
        1 : "xSiGe_1",
        2 : "xSiGe_2"
    }

    mesh = Mesh(
        mesh_file_name=indata.mesh_file_name,
        external_border_labels=indata.external_border_labels,
        reg2mat=reg2mat,
        lengthscale=1e-10
    )

    mesh.set_finite_element_space(shape_function_kind='LagrangeLinear')
    
    pa1 = kpparams_user("xSiGe_1")
    pa2 = kpparams_user("xSiGe_2")

    pa1["deltaso"] *= elcharge
    pa2["deltaso"] *= elcharge

    hamiltonian_dict={
        "xSiGe_1" : Hamiltonian(pa1, theta=indata.theta, phi=indata.phi, ev = indata.ev1 * elcharge),
        "xSiGe_2" : Hamiltonian(pa2, theta=indata.theta, phi=indata.phi, ev = indata.ev2 * elcharge)
    }

    epot_per_elem = np.full(mesh.nelem, 0.0) * (-1.0) * elcharge

    kzmax = indata.kzvecmaxrel * np.pi/(np.sqrt(3)*pa1["alc"])
    kzvals = np.linspace(0.0, kzmax, indata.numkvec)

    
    bbands = np.zeros((len(kzvals), indata.neig))
    psi = np.zeros((len(kzvals), mesh.dlnc.sum(), 6, indata.neig), dtype=complex)
    spinor_distribution = np.zeros((len(kzvals), 6, indata.neig))

    for nnk in range(len(kzvals)):
        # quantize hamiltonians at this kz
        kz = kzvals[nnk]
        for key in hamiltonian_dict.keys():
            hamiltonian_dict[key].quantize1D(kz)

        # find eigenvalues and eigenvectors
        eigvals, eigvecs, norm = fem.solve(mesh, hamiltonian_dict, epot_per_elem, neig=indata.neig, sigma=0.0, tol=1e-10)
        bbands[nnk,:]= eigvals[:]/elcharge
        psi[nnk,:,:,:] = eigvecs
        spinor_distribution[nnk,:,:] = norm

    # (AB) SAVING BANDS
    np.savetxt('bands.dat', bbands)
    
    # PLOTTING
    cdir = os.path.dirname(__file__)
    fig = visualization.plot_bands(kzvals, bbands, spinor_distribution, character_to_show=None, figsize=(7, 7), xlim=(0.0, 3*1e8), ylim=(-0.05,0.0))
    fig.savefig(os.path.join(cdir, "bands"), bbox_inches='tight')

    # create a polygon pbject

    R1 = 14 # nm
    theta = np.arange(0, 2*np.pi, np.pi/3.)
    xs = R1 * np.cos(theta)
    ys = R1 * np.sin(theta)
    polygon = Polygon(np.column_stack([xs, ys]), alpha=1, fill=False, edgecolor='r', lw='2', visible=True)


    fig = visualization.plot_envelope_functions(psi, spinor_distribution, mesh, numax=6, nk=0, subdiv=1, polygon=polygon)
    fig.savefig(os.path.join(cdir, "wave_functions"), bbox_inches='tight')


if __name__ == '__main__':
    _common.tic()
    main()
    _common.toc()