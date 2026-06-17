import numpy as np
from scipy import interpolate
import matplotlib.pyplot as plt
from matplotlib.tri import LinearTriInterpolator, CubicTriInterpolator, UniformTriRefiner
import matplotlib.tri as tri
from matplotlib.collections import LineCollection
from mpl_toolkits.axes_grid1.inset_locator import inset_axes
from matplotlib.patches import Polygon
import matplotlib.gridspec as gridspec
from matplotlib.ticker import MaxNLocator
import copy

from nwkp6 import _physconstants
from nwkp6 import fem



def plot_bands(kzvals, bands, spinor_distribution, character_to_show=None, figsize=(5, 5), xlim=(0.0, 0.1), ylim=(-0.1,0.0)):
    fig = plt.figure(figsize=figsize)
    gs = gridspec.GridSpec(1, 1, left=0.00, right=1, top=1.0, bottom=0.0, hspace=0.0)
    ax = fig.add_subplot(gs[0,0])
    
    # caratteri
    nk = spinor_distribution.shape[0]

    # bande
    Ekz0 = bands[0,:]
    
    X = spinor_distribution[:,0:2,:].sum(axis=1)
    Y = spinor_distribution[:,2:4,:].sum(axis=1)
    Z = spinor_distribution[:,4:6,:].sum(axis=1)
    if character_to_show is not None:
        if character_to_show=='X':
            color = X
        elif character_to_show=='Y':
            color= Y
        elif character_to_show=='Z':
            color= Z
        else:
            raise ValueError("invalid character string")
    else:
        color = X + Y + Z
    # struttura a bande con colori per carattere
    ax.set_xlim(xlim[0], xlim[1])
    ax.set_ylim(ylim[0], ylim[1])
    ax.set_ylabel('$E$ [eV]', size = 20)
    for j in range(0,spinor_distribution.shape[2],1):
            
        x = kzvals
        y = bands[:,j]
        
        points = np.array([x, y]).T.reshape(-1, 1, 2)
        segments = np.concatenate([points[:-1], points[1:]], axis=1) 
        norm5 = plt.Normalize(0., 1.0)
        lc = LineCollection(segments, cmap= 'Blues', norm=norm5)
        lc.set_array(color[:,j])
        lc.set_linewidth(4)
        line5 = ax.add_collection(lc)
        
    cbaxes = inset_axes(ax, width="40%", height="6%", loc=1) 
    
    cbar = fig.colorbar(line5,
                 cax=cbaxes,
                 ticks=[0,1],
                 orientation='horizontal')
    
    cbar.ax.set_xticklabels(['0', '1'],size=15)
    cbar.ax.tick_params(size=0)
    
    ax.set_xlabel('$ k_{z} ( \\frac{\pi}{\sqrt{3} a_{lc}} )$',size=20)    
    return fig

def plot_envelope_functions(psi, spinor_distribution, mesh, numax, nk=0, subdiv=1, **polygons):

    triangles = mesh.triangles[:,:3]
    x = mesh.vertices[:,0]
    y = mesh.vertices[:,1]
    trigrid = tri.Triangulation(x, y, triangles )
    ref_trigrid = UniformTriRefiner(trigrid)
    trigrid = ref_trigrid.refine_triangulation(subdiv=subdiv)
    vert = np.vstack([trigrid.x, trigrid.y]).T
    triangles = trigrid.triangles

    wf = fem.interpolate_wave_function(mesh, psi, vert)

    wfsq = np.abs(wf)**2
    wfsq_tot = wfsq.sum(axis=2)
    wfsq_tot = np.divide(wfsq_tot,np.max(wfsq_tot,axis=1)[:,np.newaxis,:])
    wfsq = np.divide(wfsq,np.max(wfsq,axis=1)[:,np.newaxis,:])
    wfsq_w = np.multiply(wfsq, spinor_distribution[:,np.newaxis,:,:])
    
    #nu_vals = (np.arange(1,numax)-1)*2
    nu_vals = np.arange(0,numax)
    nrow = len(nu_vals)
    ncol = 7
    
    fig, ax = plt.subplots(nrow, ncol, sharex='col', sharey='row', figsize=(13, 2*len(nu_vals)))
    i=0
    l=0
    for nu in nu_vals:
        m = 0
        #lab = int(nu-2*l/2)+1
        lab = nu+1
        ax[l,0].set_ylabel(r'$n$='+str(lab), size=15)
        x = trigrid.x * 1e9 # nm
        y = trigrid.y * 1e9 # nm
        nu = wfsq.shape[-1]-1-nu

        # plot conduction band
        axx = ax[l,0]
        cf = axx.tricontourf(
            x,
            y,
            triangles,
            wfsq_tot[nk,:,nu],
            50,
            cmap= 'Blues',
            alpha=1,
            vmin=0.0,
            vmax=1.0
        )
        for i in range(6):
            axx = ax[l,i+1]
            cf1 = axx.tricontourf(
                x,
                y,
                triangles,
                wfsq_w[nk,:,i,nu],
                50,
                cmap= 'Blues',
                alpha=1,
                vmin=0.0,
                vmax=1.0
            )                        
        l+=1
        
    
    cbaxes = ax[-1,3].inset_axes(bounds=[0.0,-0.1,1.0,0.08]) 
    cbar = fig.colorbar(cf,
                 cax=cbaxes,
                 ticks=[0,1],
                 orientation='horizontal')
    cbar.ax.set_xticklabels(['0', '1'], size=12)
    #cbar.ax.tick_params(size=0)
    
    ax[0,0].set_title(r'$\phi_{\mathrm{tot}}$', size=25,y=1.05)
    ax[0,1].set_title(r'$\phi_{\mathrm{X} \uparrow }$', size=25,y=1.05)
    ax[0,2].set_title(r'$\phi_{\mathrm{Y} \uparrow }$', size=25,y=1.05)
    ax[0,3].set_title(r'$\phi_{\mathrm{Z} \uparrow }$', size=25,y=1.05)
    ax[0,4].set_title(r'$\phi_{\mathrm{X} \downarrow }$', size=25,y=1.05)
    ax[0,5].set_title(r'$\phi_{\mathrm{Y} \downarrow }$', size=25,y=1.05)
    ax[0,6].set_title(r'$\phi_{\mathrm{Z} \downarrow }$', size=25,y=1.05)
    for axx in ax[:,:].flat:
        axx.yaxis.set_tick_params(which='both', labelleft=False, labelright=False)
        axx.yaxis.offsetText.set_visible(False)
       
        axx.xaxis.set_tick_params(which='both', labelleft=False, labelright=False)
        axx.xaxis.offsetText.set_visible(False) 
        #axx.set_xlim(-r-20,r+20)
        #axx.set_ylim(-420,+420)

        for key, poly in polygons.items():
            newpoly = copy.copy(poly)
            axx.add_patch(newpoly)
        
        axx.set_yticklabels([])
        axx.set_xticklabels([])
        axx.set_xticks([])
        axx.set_yticks([])
        axx.yaxis.label.set_size(25)
        for pos in ['right', 'top', 'bottom', 'left']:
            axx.spines[pos].set_visible(False)
    fig.subplots_adjust(wspace=0, hspace=0)
    return fig