import agama
import numpy as np

def cal_rapoper_agama(orb=None):
    ob = (orb(orb)).T
    R_ob = np.sqrt(ob[0] ** 2. + ob[1] ** 2.)
    r_ob = np.sqrt(R_ob ** 2. + ob[2] ** 2.)
    if len(r_ob) != 0:
        rper = np.min(r_ob)
        rapo = np.max(r_ob)
        Rmin = np.min(R_ob)
        Rmax = np.max(R_ob)
        zmax = np.max(np.abs(ob[2]))
    else:
        rper, rapo, Rmin, Rmax, zmax =[-9999,-9999,-9999,-9999,-9999]
    return rper,rapo,Rmin,Rmax,zmax