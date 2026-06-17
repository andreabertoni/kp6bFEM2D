import numpy as np
##########################################################

############### Gauss points order 3 #####################

# gauss points coordinates in the reference element
pt_x = np.array([0.666666666666667 ,
                    0.166666666666667  ,
                    0.166666666666667
                    ])

pt_y = np.array([0.166666666666667 ,
                    0.666666666666667 ,
                    0.166666666666667
                    ])
# gauss weights
wt = np.array([0.333333333333333  ,
                  0.333333333333333  ,
                  0.333333333333333  ,
                  ])/2.

weight_matrix = np.tile(wt,3).reshape((3,3))

##########################################################
# evaluate lagrange interpolation polynomials
def fun(csi,eta):
    N = np.zeros((3, len(csi)))
    N[0,:] = csi
    N[1,:] = eta
    N[2,:] = 1.0 - csi - eta
    return N

# evaulate lagrange polynomials on gauss points of the reference element
    
N = fun(pt_x, pt_y)

N_p_csi =  np.zeros((3, 3))
N_p_eta =  np.zeros((3, 3))

N_p_csi = np.array(
    [[1.,1.,1.],
    [0.,0.,0.],
    [-1.,-1.,-1.]]
)

N_p_eta = np.array(
    [[0.,0.,0.],
    [1.,1.,1.],
    [-1.,-1.,-1.]]
)

# integrate the shape functions on the reference element
B1_B1 = np.dot(weight_matrix*N_p_csi,N_p_csi.T)
B2_B1 = np.dot(weight_matrix*N_p_eta,N_p_csi.T)
B1_B2 = np.dot(weight_matrix*N_p_csi,N_p_eta.T)
B2_B2 = np.dot(weight_matrix*N_p_eta,N_p_eta.T)
N_B1 = np.dot(weight_matrix*N,N_p_csi.T)
B1_N = np.dot(weight_matrix*N_p_csi,N.T)
N_B2 = np.dot(weight_matrix*N,N_p_eta.T)
B2_N = np.dot(weight_matrix*N_p_eta,N.T)
N_N = np.dot(weight_matrix*N,N.T)


# derivative operators

def ddx(J, detJ):
    ddx = ( J[1,1]**2 * B1_B1 \
    - J[1,1] * J[1,0] * (B2_B1 + B1_B2) \
    + J[1,0]**2 * B2_B2 ) / detJ
    return ddx

def ddy(J, detJ):
    ddy = ( J[0,1]**2 * B1_B1 \
    - J[0,1]*J[0,0]*(B2_B1 + B1_B2) \
    + J[0,0]**2 * B2_B2 ) / detJ
    return ddy

def dxl(J, detJ):
    dxl = J[1,1] * B1_N \
    - J[1,0] * B2_N 

    return dxl

def dxr(J, detJ):
    dxr = J[1,1] * N_B1 \
    - J[1,0] * N_B2
    return dxr

def dyl(J, detJ):
    dyl = - J[0,1] * B1_N \
    + J[0,0] * B2_N 
    return dyl

def dyr(J, detJ):
    dyr = - J[0,1] * N_B1 \
    + J[0,0] * N_B2 
    return dyr

def dxdy(J, detJ):
    
    dxdy = ( - J[1,1] * J[0,1] * B1_B1 \
    + J[1,1] * J[0,0] * B1_B2 \
    + J[1,0] * J[0,1] * B2_B1 \
    - J[1,0] * J[0,0] * B2_B2 ) / detJ              
    return dxdy

def dydx(J, detJ):
    dydx = ( - J[1,1] * J[0,1] * B1_B1 \
    + J[0,1] * J[1,0] * B1_B2 \
    + J[0,0] * J[1,1] * B2_B1 \
    - J[1,0] * J[0,0] * B2_B2 ) / detJ
    return dydx

def I(J, detJ):
    return N_N * detJ