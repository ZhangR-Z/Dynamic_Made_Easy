import agama
import numpy as np

def cal_orbit_EJ(ic=None,pot=None,actFinder=None):
    vtot = np.sqrt(ic[3]**2.+ic[4]**2.+ic[5]**2.)
    E = pot.potential(ic[0:3]) + 0.5 * vtot ** 2.
    # if E>=0:
    #     jr,jz,jp,circ=[10e10,10e10,-9999,-9999]
    #else:
    J = actFinder(ic)
    jr, jz, jp = J.T
    Lmax = np.abs(2 * np.pi * pot.Rcirc(E=E) ** 2. / pot.Tcirc(E))
    circ = jp / Lmax

    return E,jr,jz,jp,circ