import numpy as np

def cal_vlosvlvb(vxgc=None,vygc=None,vzgc=None,gl=None,gb=None):     
    cosgl=np.cos(np.deg2rad(gl))
    cosgb=np.cos(np.deg2rad(gb))
    singl=np.sin(np.deg2rad(gl))
    singb=np.sin(np.deg2rad(gb))
    # the projection on Vrad,Vl,Vb of the vx,vy,vz. Please note vx,vy,vz must be in right-hand system
    vradgc=vxgc*cosgl*cosgb+vygc*singl*cosgb+vzgc*singb
    vlgc=-vxgc*singl+vygc*cosgl
    vbgc=-vxgc*cosgl*singb-vygc*singl*singb+vzgc*cosgb
    return [vradgc,vlgc,vbgc] 
