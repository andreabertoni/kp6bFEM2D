import numpy as np
import time

def build_dict(keys, values):
    zip_ite = zip(keys, values)
    return dict(zip_ite)

def get_loce(kconec, dlnc_cumul, ncom=6):
    # kconec : conec table of the element
    # kdlnc : number of dof per node (all nodes)
    
    nnel = kconec.shape[0]
    kloce=[]
    for iin in range(nnel):
        ii = kconec[iin]
        ido = dlnc_cumul[ii]*ncom  # % number of cumulative DoF associated with the node 'iin' times components
        idln = dlnc_cumul[ii+1]*ncom - ido
        for iid in range(idln):
            kloce.append(iid+ido)
    return np.array(kloce)

######### TIC TOC functions ##############

def TicTocGenerator():
    # Generator that returns time differences
    ti = 0           # initial time
    tf = time.time() # final time
    while True:
        ti = tf
        tf = time.time()
        yield tf-ti # returns the time difference

TicToc = TicTocGenerator() # create an instance of the TicTocGen generator

# This will be the main function through which we define both tic() and toc()
def toc(tempBool=True):
    # Prints the time difference yielded by generator instance TicToc
    tempTimeInterval = next(TicToc)
    if tempBool:
        print( "Elapsed time: %f seconds.\n" %tempTimeInterval )

def tic():
    # Records a time in TicToc, marks the beginning of a time interval
    toc(False)