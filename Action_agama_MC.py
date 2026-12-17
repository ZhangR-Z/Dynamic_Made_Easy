import os,sys
import pickle
from multiprocessing import Pool
from time import time, strftime, localtime
import agama
import numpy as np
import pandas as pd

# %%
dir_code = os.getcwd()+'/codeparts/'
sys.path.insert(0,os.path.abspath(dir_code))
agamadir = agama.__path__
potdir = agamadir[0] + '/data/'
agama.setNumThreads(2)

from cal_uvw import cal_uvw
from cal_xyz import cal_xyz
from cal_orbit_EJ import cal_orbit_EJ
# import data_reader as dr


# %% constant
d0 = 8.21  # McMillan 2017
# d0 = 8.20  # McMillan 2017
z0 = 0.0208  # Bennet 2019
vlsr = 233.1  # 245.34-12.24, Reid&Brunthaler 2004 & McMillan 2017
# vlsr = 232.8 # 245.04-12.24, Reid&Brunthaler 2004 & McMillan 2017

# initialize agama
agama.setUnits(length=1, velocity=1, mass=1)
pot = agama.Potential(potdir + 'McMillan17.ini')  # McMillan 2017
# pot = agama.Potential(potdir + 'MWpotential2014.ini')  # Bovy 2015
actFinder = agama.ActionFinder(pot)

fdir=os.getcwd()+'/data/'
ar = np.array
# %%
n_pool = 1  # the number of process
save = True  # save the file txt

filename_csv='DESIRES_keck_oct3_gaia_SH'+'_821_2331_dynamics_Agama_with_error.csv' #the name of data file
data  = pd.read_csv(fdir+filename_csv)
#data = data[0:10000]
# filename_fits='asu_6D_BJ21_821_2331_dynamics_Agama_with_error.fits'
# data = dr.read_fits(fdir+filename_fits)
# data = data[0:10000]
num_tot = len(data)  # the total number of data


# %% read observables and ERROR (essential for MC) from data
gl = ar(data.l)
gb = ar(data.b)
# gl = ar(data.L)
# gb = ar(data.B)
# gl = ar(data.glat)
# gb = ar(data.glon)
# gl = ar(data.gl)
# gb = ar(data.gb)

ra = ar(data.ra)
dec = ar(data.dec)
# ra = ar(data.ra_gaia)
# dec = ar(data.dec_gaia)
# ra = ar(data.RA)
# dec = ar(data.DEC)

pmra, pmra_err = ar(data.pmra), ar(data.pmra_error)
pmdec, pmdec_err = ar(data.pmdec), ar(data.pmdec_error)
# pmra, pmra_err = ar(data.pmra), ar(data.pmra_err)
# pmdec, pmdec_err = ar(data.pmdec), ar(data.pmdec_err)
# pmra, pmra_err = ar(data.PMRA), ar(data.PMRA_ERR)
# pmdec, pmdec_err = ar(data.PMDEC), ar(data.PMDEC_ERR)

# rv, rv_err = ar(data.rv_Subaru_corr), ar(data.err_rv_Subaru)  # radial velocity
# rv, rv_err = ar(data.rv_Subaru), ar(data.rv_Subaru_err)  # radial velocity
rv, rv_err = ar(data.rv), ar(data.rv_error)  # radial velocity
# rv, rv_err = ar(data.rv), ar(data.rv_err)  # radial velocity
# rv, rv_err = ar(data.radial_velocity), ar(data.radial_velocity_error)  # radial velocity
# rv, rv_err = ar(data.VHELIO_AVG), ar(data.VERR)  # radial velocity
# rv, rv_err = ar(data.VRAD_x), ar(data.VRAD_ERR)  # radial velocity

# dsun, d_err  = ar(data.DIST), ar(data.DISTERR)
# dsun, d_err  = ar(data.dis), ar(data.dis_err)
# plx, plx_err = ar(data.parallax_corrected), ar(data.parallax_error)
# plx, plx_err = ar(data.parallax_zpt), ar(data.parallax_error)
# plx, plx_err = ar(data.parallax), ar(data.parallax_error)
# dsun = ar(data.r_med_photogeo)/1e3  # distance from BJ21
# d_err = ar((data.r_hi_photogeo - data.r_lo_photogeo) / 2e3)
dsun, d_err  = ar(data.dist50), ar((data.dist84-data.dist16)/2)
# dmod, dmoderr = ar(data.dmod), ar(data.dmod_err)

# %%%
nrand = 1000  # the number of the MC sample

nameerr = ['jr_err', 'jz_err']
name = [x[:-4] for x in nameerr]
# nameerrlo = [x[:-4]+'_16th' for x in nameerr]
# nameerrhi = [x[:-4]+'_84th' for x in nameerr]

def cal_action(i):
    n = i
    dsunk = dsun[n] + np.random.randn(nrand) * d_err[n]
    # plxk = plx[n] + np.random.randn(nrand) * plx_err[n]
    # dsunk = 1./plxk
    # dmodk = dmod[n] + np.random.randn(nrand) * dmoderr[n]
    # dsunk = 10 ** ((dmodk + 5) / 5) /1e3
    xgckarray, ygckarray, zgckarray = cal_xyz(dsun0=dsunk, gl0=gl[n], gb0=gb[n], d0=d0, z0=z0, j=1)

    vradkarray = rv[n] + np.random.randn(nrand) * rv_err[n]
    pmraarray_rand = pmra[n] + np.random.randn(nrand) * pmra_err[n]
    pmdecarray_rand = pmdec[n] + np.random.randn(nrand) * pmdec_err[n]

    # the solar peculiar velocity is from schoenrich, R0=8.21kpc, Vc=233.1km/s
    u, v, w = cal_uvw(model='pmradec', vrad=vradkarray, ra=ra[n], dec=dec[n], pmra=pmraarray_rand,
                      pmdec=pmdecarray_rand, gsr=True, distance=dsunk, solarmotion='schoenrich', vlsr=vlsr)

    # Calculate energy, action and using Agama
    posvel = ar([xgckarray, ygckarray, zgckarray, u, v, w]).T
    E_local = []
    jr_local = []
    jz_local = []
    for j in range(nrand):
        pv = posvel[j, :]
        vtot = np.sqrt(pv[3] ** 2. + pv[4] ** 2. + pv[5] ** 2.)
        E_temp = pot.potential(pv[0:3]) + 0.5 * vtot ** 2.
        J = actFinder(pv)
        jr_temp, jz_temp, jp_temp = J.T
        E_local.append(E_temp)
        jr_local.append(jr_temp)
        jz_local.append(jz_temp)

    if np.min(ar(E_local)) < 0:
        jr_nonan = ar(jr_local)[np.where(ar(jr_local) >= 0)]
        jz_nonan = ar(jz_local)[np.where(ar(jz_local) >= 0)]
        action_local = np.vstack([ar(jr_nonan), ar(jz_nonan)])
        errlowj, medianj, errlarj = np.percentile(action_local, [16, 50, 84], axis=1)
    else:
        errlowj, medianj, errlarj = (-9999)*np.ones((3, 2))
    errorj = (errlarj-errlowj)/2

    return [i, medianj, errorj]
    # return [i,medianj,errlowj,errlarj]


if __name__ == '__main__':
    start = time()
    print(strftime("%Y-%m-%d %H:%M:%S", localtime()))# run code using multiprocessing
    res = []
    p = Pool(n_pool)
    for i in range(num_tot):
        resi = p.apply_async(cal_action, args=(i,))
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
        # ind, mediani, errlowi, errlari = i.get()
        index.append(ind)
        median.append(mediani)
        error.append(errori)
        # errlow.append(errlowi)
        # errlar.append(errlari)

    # make the final data file with the orbit parameters
    error = pd.DataFrame(data=error, columns=nameerr)
    median = pd.DataFrame(data=median, columns=name)
    # errlow = pd.DataFrame(data=errlow, columns=nameerrlo)
    # errlar = pd.DataFrame(data=errlar, columns=nameerrhi)
    finalper = pd.concat([data, median, error], axis=1)
    # finalper = pd.concat([data, median, errlow, errlar], axis=1)

    print(strftime("%Y-%m-%d %H:%M:%S", localtime()))
    print('time costs:%.2f' % (time() - start))
    if save == True:
        finalper.to_csv(fdir+filename_csv.split('.')[0]+'_action_error.csv',index=False)
        # dr.save_fits(fdir+filename_fits.split('.')[0]+'_action_error.fits', finalper)
