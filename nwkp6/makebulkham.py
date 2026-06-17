# -*- coding: utf-8 -*-

"""
K dot p bulk Burt-Foreman hamiltonian
"""

import numpy as np
from nwkp6._physconstants import h2su2m0
from rotation import R, Prot

#### BULK COEFFICIENT MATRICES #####

# second order coefficients matrices
def Hxx(p):
    """
    Returns coefficient matrix 
    
    Parameters
    ----------
    p : dict, material parameters
    
    Returns
    ----------
    Hij : complex ndarray, coefficient matrices
    
    """
    Hxx = np.zeros((6,6), dtype=complex)

    Hxx[0,0] = h2su2m0 + p['L']
    Hxx[1,1] = h2su2m0 + p['M']
    Hxx[2,2] = h2su2m0 + p['M']
    Hxx[3,3] = h2su2m0 + p['L']
    Hxx[4,4] = h2su2m0 + p['M']
    Hxx[5,5] = h2su2m0 + p['M']
    return Hxx
    
def Hxy(p):
    Hxy = np.zeros((6,6), dtype=complex)
    Hxy[0,1] = p['Np']
    Hxy[1,0] = p['Nm']
    Hxy[3,4] = p['Np']
    Hxy[4,3] = p['Nm']
    
    return Hxy

def Hxz(p):
    Hxz = np.zeros((6,6), dtype=complex) 
    Hxz[0,2] = p['Np']
    Hxz[2,0] = p['Nm']
    Hxz[3,5] = p['Np']
    Hxz[5,3] = p['Nm']
    
    return Hxz

def Hyx(p):
    Hyx = np.zeros((6,6), dtype=complex)
    Hyx[0,1] = p['Nm']
    Hyx[1,0] = p['Np']
    Hyx[3,4] = p['Nm']
    Hyx[4,3] = p['Np']
    
    return Hyx

def Hyy(p):
    Hyy = np.zeros((6,6), dtype=complex)

    Hyy[0,0] = h2su2m0 + p['M']
    Hyy[1,1] = h2su2m0 + p['L']
    Hyy[2,2] = h2su2m0 + p['M']
    Hyy[3,3] = h2su2m0 + p['M']
    Hyy[4,4] = h2su2m0 + p['L']
    Hyy[5,5] = h2su2m0 + p['M']
    return Hyy
    
def Hyz(p):
    Hyz = np.zeros((6,6), dtype=complex) 
    
    Hyz[1,2] = p['Np']
    Hyz[2,1] = p['Nm']
    Hyz[4,5] = p['Np']
    Hyz[5,4] = p['Nm']
    
    return Hyz
    
def Hzx(p):
    Hzx = np.zeros((6,6), dtype=complex)
    Hzx[0,2] = p['Nm']
    Hzx[2,0] = p['Np']
    Hzx[3,5] = p['Nm']
    Hzx[5,3] = p['Np']
    
    return Hzx
    
def Hzy(p):
    Hzy = np.zeros((6,6), dtype=complex)
    
    Hzy[1,2] = p['Nm']
    Hzy[2,1] = p['Np']
    Hzy[4,5] = p['Nm']
    Hzy[5,4] = p['Np']
    
    return Hzy

def Hzz(p):
    Hzz = np.zeros((6,6), dtype=complex)

    Hzz[0,0] = h2su2m0 + p['M']
    Hzz[1,1] = h2su2m0 + p['M']
    Hzz[2,2] = h2su2m0 + p['L']
    Hzz[3,3] = h2su2m0 + p['M']
    Hzz[4,4] = h2su2m0 + p['M']
    Hzz[5,5] = h2su2m0 + p['L']
    return Hzz
    

# spin-orbit term
def Hso(p):
    Hso = np.zeros((6,6), dtype=complex)

    Hso[0,1] = - 1.j
    Hso[1,0] = 1.j
    Hso[0,5] = 1.
    Hso[5,0] = 1.
    Hso[1,5] = -1.j
    Hso[5,1] = 1.j
    Hso[2,3] = -1.
    Hso[3,2] = -1.
    Hso[2,4] = 1.j
    Hso[4,2] = -1.j
    Hso[3,4] = 1.j
    Hso[4,3] = -1.j
    
    Hso *= p['deltaso'] / 3.0

    return Hso

# band-edge term
def Hd(p, ev):
    """
    Returns diagonal kp matrix term
    
    Parameters
    ----------
    p : dict, material parameters
    ec : float, conduction band edge
    ev : float, valence band edge
    
    Returns
    ----------
    Hd : complex ndarray
    
    """
    Hd = np.zeros((6,6), dtype=complex)
    
    # compute mean valence band edge
    evm = ev - p['deltaso']/3.
    
    Hd = np.diag([evm , evm , evm , evm , evm , evm]).astype(complex)
    
    return Hd

def rotateHCoeff(p, theta, phi, ev):
  """
  Rotates the 2nd order and 0th order coefficients of bulk Hamiltonian 

  Parameters
  ----------
  p : dict, material parameters
  rottheta, rotphi : float, rotation angles

  Returns
  -------
  
  """
  Coeffs2 = np.block([[Hxx(p) , Hxy(p) , Hxz(p)],
                      [Hyx(p) , Hyy(p) , Hyz(p)],
                      [Hzx(p) , Hzy(p) , Hzz(p)]])
  Coeffs0 = Hd(p, ev) + Hso(p)
  
  #print('d ',Coeffs2)
  #print('z ',Coeffs0)
  
  rotmat = Prot( theta , phi )
  
  rotham = np.kron( np.eye(3) , rotmat)
  rotx = np.kron( R( theta , phi ) , np.eye(6) )

  C2tmp = np.conjugate(rotham) @ Coeffs2 @ np.transpose(rotham)
  C0tmp = np.conjugate(rotmat) @ Coeffs0 @ np.transpose(rotmat)
  
  Coeffs2 = rotx @ C2tmp @ np.transpose(rotx)
  Coeffs0 = C0tmp

  #print('xx d ',Coeffs2)
  #print('xx z ',Coeffs0)

  return Coeffs2, Coeffs0 

# build full bulk hamiltonian
def Hbulk(Coeffs2, Coeffs0, kx , ky , kz):
  """
  Returns bulk kp hamiltonian
  
  Parameters
  ----------
  p : dict, material parameters
  ki : float, wave-vector component
  
  Returns
  ----------
  Hbulk : complex ndarray

  """
  #ec = 0.417 * elcharge
  #ev = 0.0
  
  Hxxr = Coeffs2[0:6,0:6]
  Hxyr = Coeffs2[0:6,6:12]
  Hxzr = Coeffs2[0:6,12:18]

  Hyxr = Coeffs2[6:12,0:6]
  Hyyr = Coeffs2[6:12,6:12]
  Hyzr = Coeffs2[6:12,12:18]

  Hzxr = Coeffs2[12:18,0:6]
  Hzyr = Coeffs2[12:18,6:12]
  Hzzr = Coeffs2[12:18,12:18]
  
  H00r = Coeffs0
    
  Hbulk = np.zeros((6,6), dtype=complex)
    
  Hbulk = kx * Hxxr * kx + \
          ky * Hyyr * ky + \
          kz * Hzzr * kz + \
          kx * Hxyr * ky + \
          kx * Hxzr * kz + \
          ky * Hyxr * kx + \
          ky * Hyzr * kz + \
          kz * Hzxr * kx + \
          kz * Hzyr * ky + \
               H00r
               
  return Hbulk



def Hqw(Coeffs2, Coeffs0, kz):

    Hxxr = Coeffs2[0:6,0:6]
    Hxyr = Coeffs2[0:6,6:12]
    Hxzr = Coeffs2[0:6,12:18]

    Hyxr = Coeffs2[6:12,0:6]
    Hyyr = Coeffs2[6:12,6:12]
    Hyzr = Coeffs2[6:12,12:18]

    Hzxr = Coeffs2[12:18,0:6]
    Hzyr = Coeffs2[12:18,6:12]
    Hzzr = Coeffs2[12:18,12:18]

    H00r = Coeffs0

    HxL = ( kz * Hzxr ) * ( - 1.j )
    HyL = ( kz * Hzyr ) * ( - 1.j )
    HxR = ( kz * Hxzr ) * ( - 1.j )
    HyR = ( kz * Hyzr ) * ( - 1.j )

    H00r = H00r + kz * Hzzr * kz 
    return 

class Hamiltonian:
    def __init__(self, p, theta, phi, ev):
        self.Coeffs2 , self.Coeffs0 = rotateHCoeff(p, theta, phi, ev)
    
    def quantize1D(self, kz):

        self.Hxxr = self.Coeffs2[0:6,0:6]
        self.Hxyr = self.Coeffs2[0:6,6:12]
        self.Hxzr = self.Coeffs2[0:6,12:18]

        self.Hyxr = self.Coeffs2[6:12,0:6]
        self.Hyyr = self.Coeffs2[6:12,6:12]
        self.Hyzr = self.Coeffs2[6:12,12:18]

        self.Hzxr = self.Coeffs2[12:18,0:6]
        self.Hzyr = self.Coeffs2[12:18,6:12]
        self.Hzzr = self.Coeffs2[12:18,12:18]

        self.HxL = ( kz * self.Hzxr ) * ( - 1.j )
        self.HyL = ( kz * self.Hzyr ) * ( - 1.j )
        self.HxR = ( kz * self.Hxzr ) * ( - 1.j )
        self.HyR = ( kz * self.Hyzr ) * ( - 1.j )

        self.H00r = self.Coeffs0 + kz * self.Hzzr * kz       



