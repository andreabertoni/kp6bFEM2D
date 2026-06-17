# This module contains the rotation matrices 
import numpy as np
#from indata import kz
#from indata.staticdata import *
  
def R(theta, phi):
    # standard rotation matrix in R^3 - usata solo in U
    R = np.zeros((3,3), dtype=float)
    R[0,0] = np.cos(phi) * np.cos(theta)
    R[0,1] = np.sin(phi) * np.cos(theta)
    R[0,2] = - np.sin(theta)
    R[1,0] = - np.sin(phi)
    R[1,1] = np.cos(phi)
    #R[1,2] = 0.0
    R[2,0] = np.cos(phi) * np.sin(theta)
    R[2,1] = np.sin(phi) * np.sin(theta)
    R[2,2] = np.cos(theta)
    return R

def U(theta, phi):
    # spinor orbital rotation matrix
    U = np.kron( np.eye(2) , R( theta , phi ) )
    return U

def Abar(theta, phi):
    # standard spin rotation matrix - usata solo in A
    Abar = np.zeros((2,2), dtype=complex)
    Abar[0,0] = + np.exp(- 1j * phi * 0.5) * np.cos( theta * 0.5)
    Abar[0,1] = + np.exp(+ 1j * phi * 0.5) * np.sin( theta * 0.5)
    Abar[1,0] = - np.exp(- 1j * phi * 0.5) * np.sin( theta * 0.5)
    Abar[1,1] = + np.exp(+ 1j * phi * 0.5) * np.cos( theta * 0.5)
    return Abar

def A(theta, phi):
    # spinor spin rotation matrix
    Ab = Abar(theta, phi)
    A = np.kron(Ab,np.eye(3))
    return A

def Q():
    # AB non usata
    # Matrix of (complex) Clebsh-Gordan coefficients.
    # In this basis the spin orbit interaction matrix is diagonal 
    Q = np.zeros((8,8), dtype=complex)
    Q[0,0] = 1.0
    Q[1,1] = 1j
    Q[2,2] = 1. / np.sqrt(2.)
    Q[2,3] = 1j / np.sqrt(2.)
    Q[3,5] = 1j / np.sqrt(2.)
    Q[3,6] = 1. / np.sqrt(2.)
    Q[4,4] = - 2. * 1j / np.sqrt(6.)
    Q[4,5] = 1j / np.sqrt(6.)
    Q[4,6] = - 1. / np.sqrt(6.)
    Q[5,2] = 1. / np.sqrt(6.)
    Q[5,3] = - 1j / np.sqrt(6.)
    Q[5,7] = 2. / np.sqrt(6.)
    Q[6,4] = 1. / np.sqrt(3.)
    Q[6,5] = 1. / np.sqrt(3.)
    Q[6,6] = 1j / np.sqrt(3.)
    Q[7,2] = - 1j / np.sqrt(3.)
    Q[7,3] = - 1. / np.sqrt(3.)
    Q[7,7] = 1j / np.sqrt(3.)
    return Q

def Prot(theta,phi):
    # full spinor rotation matrix (orbital + spin + ang mom)
    # P rotation matrix, see eq.(A20) PRB 105,245303
    # AB   deleted    P = Q() @ A( theta , phi ) @ U( theta , phi )
    Prot = A( theta , phi ) @ U( theta , phi )
    return Prot