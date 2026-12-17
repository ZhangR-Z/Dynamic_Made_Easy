import numpy as np
def cal_vRvphivrvtheta(xgc=None,ygc=None,zgc=None,vxgc=None,vygc=None,vzgc=None,vrvtheta=True): 

    if vrvtheta==True:

        rgc=np.sqrt(xgc**2.+ygc**2.+zgc**2.)
        bgc=np.rad2deg(np.arcsin(zgc/rgc))
        lgc=np.rad2deg(np.arctan2(ygc,xgc))

        coslgc=np.cos(np.deg2rad(lgc))
        cosbgc=np.cos(np.deg2rad(bgc))
        sinlgc=np.sin(np.deg2rad(lgc))
        sinbgc=np.sin(np.deg2rad(bgc))
        
        vR=vxgc*coslgc+vygc*sinlgc
        vphi=-vxgc*sinlgc+vygc*coslgc
        vrgc=vxgc*coslgc*cosbgc+vygc*sinlgc*cosbgc+vzgc*sinbgc
        vthetagc=-vxgc*coslgc*sinbgc-vygc*sinlgc*sinbgc+vzgc*cosbgc
        return [vR,vphi,vrgc,vthetagc]
    
    if vrvtheta==False:

        lgc=np.rad2deg(np.arctan2(ygc,xgc))
        
        coslgc=np.cos(np.deg2rad(lgc))
        sinlgc=np.sin(np.deg2rad(lgc))
        
        vR=vxgc*coslgc+vygc*sinlgc
        vphi=-vxgc*sinlgc+vygc*coslgc
        return [vR,vphi]

