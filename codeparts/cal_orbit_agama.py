import agama
import numpy as np
from cal_rapoper_agama import cal_rapoper_agama

def cal_orbit_agama(ic=None,pot=None,E=None,times=10):
    orb = agama.orbit(potential=pot, ic=ic, time=pot.Tcirc(E) * times, dtype=object)
    orb_list=[]
    if isinstance(E,float):
        rper, rapo, Rmin, Rmax, zmax = cal_rapoper_agama(orb=orb)
    else:
        for i in range(len(orb)):
            orb_para = cal_rapoper_agama(orb=orb[i])
            orb_list.append(orb_para)
        rper, rapo, Rmin, Rmax, zmax = np.array(orb_list).T

    return rper, rapo, Rmin, Rmax, zmax