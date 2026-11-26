#!/usr/bin/env python

import os, sys
import numpy as np
#
import astropy.io.fits as pyfits
import xspec

### CALDB
### import from $HZXSIMDIR/pylib
from respmatrix import AncillaryResponse, ResponseMatrix
from xraysource import XraySource, XraySpectrum

import matplotlib.pyplot as plt

import xspec

if __name__=="__main__" :


    #fig1, ax1 = plt.subplots(figsize=(7.2, 4.8))
    fig, axs = plt.subplots(2,1, figsize=(6,6), sharex=True)
    plt.subplots_adjust(top=0.95, bottom=0.08, hspace=0.02)
    fig.align_labels()
    
    for ax in axs :
        ax.set_xscale('log')
        #ax.set_yscale('log')
        ax.set_xlim(0.2, 10.)
        ax.tick_params(axis='both', which='both', direction='in', top=True, bottom=True, left=True, right=True)
        
    axs[0].set_ylabel(r"Photons cm$^{-1}$ s$^{-1}$ keV$^{-1}$", labelpad=12)
    axs[1].set_ylabel(r"Counts s$^{-1}$ keV$^{-1}$", labelpad=12)
    axs[1].set_xlabel("Energy (keV)")


    #axs[0].set_ylim(0., 7)
    #axs[0].set_ylim(0., 9)
    #axs[1].set_ylim(0., 40)
    
    ax0 = axs[0]
    ax1 = axs[1]


    ### response files from HZXSIM
    hzxsimdir = os.getenv("HZXSIMDIR")
    RMFfname = hzxsimdir+os.sep+"refdata/hzx_erosita.rmf"

    ### absorption model
    #absmod = 'phabs'
    absabd_list = [
        ['phabs', 'angr'],
        ['tbabs', 'wilm'],
    ]

    
    #rn = 0.0 ### surface roughness
    rn = 2.0 ### surface roughness

    region_type_list = ["imgall", "cross", "focus"]
    eband_list = [
        [0.1, 12.], [0.4, 4.0],
    ]
    #eband = [0.4, 4.0],

    ### print abund
    #xspec.Xset.abund = abdmod
    #print('xspec abund = ', xspec.Xset.abund)

    linestyle_list = ['solid', 'dashed']
    colorid_list   = ['C0', 'C1', 'C2']

    for iabs, absabd in enumerate(absabd_list) :
        absmod = absabd[0]
        abdmod = absabd[1]

        ### Xspec Crab spectral model
        objectName1 = "Object1"
        xsmodstr1 = "%s*power"%(absmod)
        xsparams1 = (0.3, 2.1, 10.0)

        print("#####")
        print("#####  Spectral model = %s, abund model = %s  #####"%(xsmodstr1, abdmod))
        print("#####")
        linestyle = linestyle_list[iabs]
        
        for ireg, region_type in enumerate(region_type_list) :
            colorid = colorid_list[ireg]
            
            ARFfname = hzxsimdir+os.sep+"refdata/hzxarf_withframe_rn%.1lfnm_%s.arf"%(rn, region_type)
            rmf = ResponseMatrix(RMFfname)
            arf = AncillaryResponse(ARFfname)
            
            srcspec  = XraySpectrum(objectName1, rmf, arf, xsmodel=xsmodstr1, xsparam=xsparams1, rmfnorm=0, xsabund=abdmod)

            print("#####  Region type: %s  #####"%(region_type))

            for eband in eband_list :
                elo = eband[0]
                ehi = eband[1]
                pflux = srcspec.calcPhotonFlux(elo, ehi)
                eflux = srcspec.calcEnergyFlux(elo, ehi)
                crate = srcspec.calcObsRate(elo, ehi)
                #print("###  Energy band %.1lf-%.1lf"%(elo, ehi))
                print("Eband %4.1lf -- %4.1lf: Photon flux = %.3lf phs/cm^2/s, Energy flux = %.3e erg/cm^2/s, Count rate = %.3lf c/s"%(elo, ehi, pflux, eflux, crate))
            
            vbinsize = srcspec.velh[1:]-srcspec.velh[0:-1]
            #ax1.stairs(srcspec.vSourceSpec/vbinsize, srcspec.velh)
            #ax1.stairs(srcspec.vFoldedSpec/vbinsize, srcspec.velh, ls=linestyle, color=colorid, label='%s %s'%(xsmodstr1, region_type))
            ax1.stairs(srcspec.vFoldedSpec/vbinsize, srcspec.velh, ls=linestyle, color=colorid, label='%6s  %5.2lf c/s'%(region_type, crate))

    
    
        ax0.stairs(srcspec.vSourceSpec/vbinsize, srcspec.velh, color='k', ls=linestyle, label="%s abund=%s"%(xsmodstr1, abdmod))

    ax0.legend(title='Model spectra\n$N_H=0.3\\times10^{22}$, $\\Gamma$=2.1, Norm=10.0', fontsize=9, title_fontsize=9)

    ax1.legend(title='%.1lf-%.1lf keV count rate'%(elo, ehi), fontsize=9, title_fontsize=9)
    ax1.text(0.02, 0.92, "Roughness = %.1lf nm"%(rn), transform=ax1.transAxes)

    plt.ion()
    plt.show()

    
