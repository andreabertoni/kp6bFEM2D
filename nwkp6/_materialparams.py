# -*- coding: utf-8 -*-

import sys
from nwkp6._physconstants import h2su2m0

# parameters at 20 K
kpparams_db = {
    # Si and Ge from B. Venitucci, Y. Niquet Phys. Rev. B 99, 115317 (2019)
    'Si'   :{
            #'Eg' : 4.34, # in eV
            'deltaso' : 0.044 , # in eV
            #'Ep' : 0.0 ,
            #'me' : 0.0,
            'lu1' : 4.285,
            'lu2' : 0.339,
            'lu3' : 1.446,
            'L'  : 0.0,
            'M'  : 0.0,
            'Nm' : 0.0,
            'Np' : 0.0,
            'N'  : 0.0,
            #'P' : 0.0, # cost dipolo Ec-Ev
            #'Ac' : 0.0, # in banda conduzione
            #'B' : 0.0, # interaz e-h
            #'eps' : 11.7, # from Ioffe 
            'alc' : 5.431*1e-10 # from Ioffe
      },
    'Ge'   :{
            #'Eg' : 0.89, # in eV
            'deltaso' : 0.290 , # in eV
            #'Ep' : 0.0 ,
            #'me' : 0.0,
            'lu1' : 13.38,
            'lu2' :  4.24,
            'lu3' :  5.69,
            'L'  : 0.0,
            'M'  : 0.0,
            'Nm' : 0.0,
            'Np' : 0.0,
            'N'  : 0.0,
            #'P' : 0.0, # cost dipolo Ec-Ev
            #'Ac' : 0.0, # in banda conduzione
            #'B' : 0.0, # interaz e-h
            #'eps' : 16.2, # from Ioffe 
            'alc' : 5.658*1e-10 # A
      },
    # 'SiGex' :{
    #         'xalloy' : 0.1 ,
    #         'delta' : 0.39 ,
    #         'Ep' : 21.5 ,
    #         'me' : 0.026,
    #         'lu1' : 20.0,
    #         'lu2' : 8.5,
    #         'lu3' : 9.2,
    #         'L'  : 0.0,
    #         'M'  : 0.0,
    #         'Nm' : 0.0,
    #         'Np' : 0.0,
    #         'N'  : 0.0,
    #         'P' : 0.0, # cost dipolo Ec-Ev
    #         'Ac' : 0.0, # in banda conduzione
    #         'B' : 0.0, # interaz e-h
    #         'eps' : 15.5, 
    #         'alc' : 6.1 # A
    #         },
}

def kpparams_SiGex(xSiGealloy):
  # computes Luttinger params
  # from Ushakov and Konomenko, J Appl Spectr 78, 59 (2011)
  # and Rieger and Vogl, PRB 48, 14276 (1993)
  if xSiGealloy < 0 or xSiGealloy > 1 :
    print("xSiGealloy must be in the range [0.0,1.0]")
    sys.exit()
  if xSiGealloy < 0.8 :
    lu1= 4.22 + 1.234*xSiGealloy + 3.988*xSiGealloy**2 
    lu2= 0.39 - 0.185*xSiGealloy + 2.203*xSiGealloy**2
    lu3= 1.44 + 0.266*xSiGealloy + 1.928*xSiGealloy**2
  else:
    lu1= -104.315 + 447.266*xSiGealloy - 601.113*xSiGealloy**2 + 271.542*xSiGealloy**3 
    lu2=  -58.16  + 238.533*xSiGealloy - 318.800*xSiGealloy**2 + 142.667*xSiGealloy**3
    lu3=  -59.740 + 250.855*xSiGealloy - 336.675*xSiGealloy**2 + 151.250*xSiGealloy**3
  deltaso= 0.044 + (0.290-0.044)*xSiGealloy
  L = (-lu1 - 4. * lu2 - 1.) * h2su2m0
  M = (2. * lu2 - lu1 - 1.) * h2su2m0
  Nm = M
  Np = (- 6. * lu3 - (2. * lu2 - lu1 - 1.)) * h2su2m0
  N = Np + Nm
  alc= 5.431*1e-10 + (5.658*1e-10-5.431*1e-10)*xSiGealloy
  kpparams= {
            'deltaso' : deltaso , # in eV
            'lu1' : lu1,
            'lu2' : lu2,
            'lu3' : lu3,
            'L'  : L,
            'M'  : M,
            'Nm' : Nm,
            'Np' : Np,
            'N'  : N,
            'alc' : alc
            }
  return kpparams