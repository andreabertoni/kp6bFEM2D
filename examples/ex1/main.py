# -*- coding: utf-8 -*-
# ... MAIN ...
"""
.............................................................................
"""
import matplotlib.pyplot as plt
import numpy as np
import sys
sys.path.append("./nwkp6")
#from indata.staticdata import *
#from scipy.linalg import block_diag

from nwkp6._physconstants import hbar, elmass0, elcharge, h2su2m0
from nwkp6._materialparams import kpparams_SiGex
from .indata import ( xSiGealloy_input,
                     numkvec,
                     kvecdirection,
                     kvecmaxrel,
                     ev,
                     theta,
                     phi )
from nwkp6 import makebulkham

pa= kpparams_SiGex(xSiGealloy_input)

pa["deltaso"] *= elcharge   # from eV to J
#print("deltaso [J]= ",pa["deltaso"])

#lu1 = pa['lu1']
#lu2 = pa['lu2']
#lu3 = pa['lu3']
#  
# compute DKK params (au) (do not include free electron term)
#L = (-lu1 - 4. * lu2 - 1.) * h2su2m0
#M = (2. * lu2 - lu1 - 1.) * h2su2m0
#Nm = M
#Np = (- 6. * lu3 - (2. * lu2 - lu1 - 1.)) * h2su2m0
#N = Np + Nm
  
# save into param dict
#pa['L'] = L
#pa['M'] = M
#pa['N'] = N
#pa['Nm'] = Nm
#pa['Np'] = Np

Coeffs2= np.zeros((18,18),dtype=complex)
Coeffs0= np.zeros((6,6),dtype=complex)
Coeffs2, Coeffs0 = makebulkham.rotateHCoeff(pa, theta, phi, ev)

#print('dd ',Coeffs2)
#print('zz ',Coeffs0)

kdirnorm= kvecdirection/np.linalg.norm(kvecdirection)
kv_max= kdirnorm * kvecmaxrel*np.pi/(np.sqrt(3)*pa["alc"])
karr= np.linspace((0,0,0),kv_max,numkvec)

# loop over wave'vector grid
bbands= np.zeros((numkvec,6))
for nnk, kk in enumerate(karr):

  H = makebulkham.Hbulk(Coeffs2, Coeffs0, karr[nnk,0], karr[nnk,1], karr[nnk,2])
  eigvals, eigvecs = np.linalg.eigh(H)

  print("\n",nnk)
  print(kk)
  print(eigvals/elcharge)
  
  bbands[nnk,:]= eigvals[:]/elcharge
  
# PLOTTING (temp here: 2b moved in a dedicated module)
for nn in range(6):
  plt.plot(np.linalg.norm(karr,axis=1),bbands[:,nn])

plt.xlabel("k"+"".join(map(str,kvecdirection))+" (1/m)")
plt.ylabel("energy (eV)")
plt.show()