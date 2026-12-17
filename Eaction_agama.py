import os,sys
import pickle
from multiprocessing import Pool
from time import time, strftime, localtime
import agama
import numpy as np
import pandas as pd
#import data_reader as dr

# %%
dir_code = os.getcwd()+'/codeparts/'
sys.path.insert(0,os.path.abspath(dir_code))
agamadir = agama.__path__
potdir = agamadir[0] + '/data/'

from cal_uvw import cal_uvw
from cal_xyz import cal_xyz
from cal_vRvphivrvtheta import cal_vRvphivrvtheta
from cal_orbit_EJ import cal_orbit_EJ

# %% constant
d0 = 8.21  # McMillan 2017
z0 = 0.0208  # Bennet 2019
vlsr = 233.1  # 245.34-12.24, Reid&Brunthaler 2004 & McMillan 2017

# initialize agama
agama.setUnits(length=1, velocity=1, mass=1)
pot = agama.Potential(potdir + 'McMillan17.ini')  # McMillan 2017
actFinder = agama.ActionFinder(pot)

fdir=os.getcwd()+'/data/'

# %%
ar = np.array

n_pool = 50  # the number of process
save = False  # save the file txt


def getrv(l, b, VLSR=[11.1, 12.24 + vlsr, 7.25]):
    l, b = l / 180 * np.pi, b / 180 * np.pi
    u0, v0, w0 = VLSR
    Vr_s = (v0 * np.sin(l) + u0 * np.cos(l)) * np.cos(b) + w0 * np.sin(b)
    return -Vr_s  # keep the Vlos in GSR=0

filename_csv='GALAH_GaiaDR3_BJ21_pv.csv' #the name of data file
data  = pd.read_csv(fdir+filename_csv)
data = data[0:1000]
# filename_fits=''
# data = dr.read_fits(fdir+filename_fits)
num_tot = len(data)  # the total number of data

gl = ar(data.l)
gb = ar(data.b)
ra = ar(data.ra)
# ra_err=ar(data.ra_error)
dec = ar(data.dec)
# dec_err=ar(data.dec_error)
pmra = ar(data.pmra)
pmra_err = ar(data.pmra_err)
pmdec = ar(data.pmdec)
pmdec_err = ar(data.pmdec_err)
# dsun = ar(data.r_med_photogeo)/1e3  # distance from BJ21
# d_err = ar((data.r_hi_photogeo - data.r_lo_photogeo) / 2e3)
# rv, rv_err = ar(data.radial_velocity), ar(data.radial_velocity_error)  # radial velocity
dsun = ar(data.dis)  # distance from BJ21
d_err = ar(data.dis_err)
rv, rv_err = ar(data.rv), ar(data.rv_err)  # radial velocity

# %%%
nrand = 1000  # the number of the MC sample

nameerr = ['x_err', 'y_err', 'z_err', 'R_err', 'rgc_err', 'vx_err', 'vy_err', 'vz_err', 'vR_err', 'vPhi_err',
           'E_err', 'jphi_err', 'jr_err', 'jz_err', 'circ_err']
name = [x[:-4] for x in nameerr]


def cal_pdensmean(H_local):  # just keep the value>0 in H
    H = H_local.reshape(-1)
    we = np.where(H != 0)[0]
    H_final = H[we].astype(np.int32)
    pdensmean = np.vstack([we, H_final])
    return pdensmean


def cal_orbit(i):
    n = i
    dsunk = dsun[n] + np.random.randn(nrand) * d_err[n]
    xgckarray, ygckarray, zgckarray = cal_xyz(dsun0=dsunk, gl0=gl[n], gb0=gb[n], d0=d0, z0=z0, j=1)
    R = np.sqrt(xgckarray ** 2. + ygckarray ** 2.)
    rgc = np.sqrt(xgckarray ** 2. + ygckarray ** 2. + zgckarray ** 2.)
    vradkarray = rv[n] + np.random.randn(nrand) * rv_err[n]
    pmraarray_rand = pmra[n] + np.random.randn(nrand) * pmra_err[n]
    pmdecarray_rand = pmdec[n] + np.random.randn(nrand) * pmdec_err[n]

    # the solar peculiar velocity is from schoenrich, R0=8.21kpc, Vc=233.1km/s
    u, v, w = cal_uvw(model='pmradec', vrad=vradkarray, ra=ra[n], dec=dec[n], pmra=pmraarray_rand,
                      pmdec=pmdecarray_rand,
                      gsr=True, distance=dsunk, solarmotion='schoenrich', vlsr=vlsr)
    vR, vphi, = cal_vRvphivrvtheta(xgc=xgckarray, ygc=ygckarray, zgc=zgckarray, vxgc=u, vygc=v, vzgc=w, vrvtheta=False)

    # Calculate energy, action and using Agama
    posvel = ar([xgckarray, ygckarray, zgckarray, u, v, w]).T
    E_local = []
    jr_local = []
    jz_local = []
    jp_local = []
    circ_local = []
    for j in range(nrand):
        pv = posvel[j, :]
        E_temp, jr_temp, jz_temp, jp_temp, circ_temp = cal_orbit_EJ(ic=pv, pot=pot, actFinder=actFinder)
        E_local.append(E_temp)
        jr_local.append(jr_temp)
        jz_local.append(jz_temp)
        jp_local.append(jp_temp)
        circ_local.append(circ_temp)
    # jtot = jr + jz + |jphi|
    # jtot_local=jr_local+jz_local+np.abs(jp_local)
    # jtot = \sqrt(jr^2+jz^2+jphi^2)
    # jtot_local=np.sqrt(jr_local**2.+jz_local**2.+jp_local**2.)

    data_local = np.vstack([xgckarray, ygckarray, zgckarray, R, rgc, u, v, w, vR, -vphi,
                            ar(E_local), -ar(jp_local)])

    errlow, median, errlar = np.percentile(data_local, [16, 50, 84],
                                           axis=1)  # use the quantile to estimate the value and error of parmeters
    error = (errlar - errlow) / 2

    if np.min(ar(E_local) < 0):
        jr_nonan = ar(jr_local)[np.where(ar(jr_local) >= 0)]
        jz_nonan = ar(jz_local)[np.where(ar(jz_local) >= 0)]
        circ_nonan = ar(circ_local)[np.where(ar(circ_local) >= -10)]
        action_local = np.vstack([ar(jr_nonan), ar(jz_nonan), ar(circ_nonan)])
        errlowj, medianj, errlarj = np.percentile(action_local, [16, 50, 84], axis=1)
    else:
        errlowj, medianj, errlarj = (-9999)*np.ones((3, 3))

    median = np.append(median, medianj)
    error = np.append(error, (errlarj - errlowj) / 2)

    if np.min(ar(E_local) >= 0):
        print(medianj, median)

    return [i, median, error]
    # return [i,median,errlow,errlar]


def savedict(path, filename, dictdata):
    file_pkl = path + filename
    if os.path.isfile(file_pkl):
        os.remove(file_pkl)
    file = open(file_pkl, 'wb')
    pickle.dump(dictdata, file)
    file.close()


if __name__ == '__main__':
    start = time()
    print(strftime("%Y-%m-%d %H:%M:%S", localtime()))
    # run code using multiprocessing
    res = []
    p = Pool(n_pool)
    for i in range(num_tot):
        resi = p.apply_async(cal_orbit, args=(i,))
        res.append(resi)
    p.close()
    p.join()

    # read the result in each process
    index = []
    median = []
    error = []
    # errlow=[]
    # errlar=[]

    for i in res:
        ind, mediani, errori = i.get()
        index.append(ind)
        median.append(mediani)
        error.append(errori)

    # make the final data file with the orbit parameters
    error = pd.DataFrame(data=error, columns=nameerr)
    median = pd.DataFrame(data=median, columns=name)
    finalper = pd.concat([data, median, error], axis=1)

    print(strftime("%Y-%m-%d %H:%M:%S", localtime()))
    print('time costs:%.2f' % (time() - start))
    if save == True:
        finalper.to_csv(fdir+filename_csv.split('.')[0]+'_Eaction_Agama.csv',index=False)
        #dr.save_fits('starhorse/gaiadr3_target_agama_with_error_percent.fits', finalper)
