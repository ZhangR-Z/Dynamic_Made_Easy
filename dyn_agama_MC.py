# last modified Feb. 11 2024
# Computing dynamic parameters using Agama with multiprocessing

import os,sys
import pickle
from multiprocessing import Pool
from time import time, strftime, localtime
import agama
import numpy as np
import pandas as pd

# %% read the directory of AGAMA code
dir_code = os.getcwd()+'/codeparts/'
sys.path.insert(0,os.path.abspath(dir_code))
agamadir = agama.__path__
potdir = agamadir[0] + '/data/'

# %% 
from cal_uvw import cal_uvw
from cal_xyz import cal_xyz
from cal_vRvphivrvtheta import cal_vRvphivrvtheta
from cal_orbit_agama import cal_orbit_agama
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
agama.setNumThreads(1) # the number of threads in each process

# %%
ar = np.array
n_pool = 3  # the number of process
save = True  # save the file txt

fdir=os.getcwd()+'/data/'
filename_csv='DESIRES_keck_oct3_gaia_SH.csv' #the name of data file
# filename_csv='k2-apogee_6D.csv' #the name of data file
# filename_csv='BZ25_kepler_MP_dynamcis.csv' #the name of data file
data  = pd.read_csv(fdir+filename_csv)

# filename_fits='asu_6D_BJ21.fits'
# data = dr.read_fits('~/data/DESI_DR1/'+filename_fits)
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
# dsun = ar(data.r_med_photogeo)/1e3  # distance from BJ21
# d_err = ar((data.r_hi_photogeo - data.r_lo_photogeo) / 2e3)
dsun, d_err  = ar(data.dist50), ar((data.dist84-data.dist16)/2)
# plx,plx_err = ar(data.parallax), ar(data.parallax_error)
# dmod, dmoderr = ar(data.dmod), ar(data.dmod_err)


# %%%
nrand = 1000  # the number of the MC sample

nameerr = ['x_err', 'y_err', 'z_err', 'R_err', 'rgc_err', 'vx_err', 'vy_err', 'vz_err', 'vR_err', 'vPhi_err',
           'E_err', 'jphi_err', 'circ_err', 'rperi_err', 'rapo_err', 'ec_err', 'a_err', 'Rmin_err', 'Rmax_err', 'zmax_err']
# nameerr = ['rperi_err', 'rapo_err', 'ec_err', 'a_err', 'Rmin_err', 'Rmax_err', 'zmax_err']
name = [x[:-4] for x in nameerr]
# nameerrlo = [x[:-4]+'_16th' for x in nameerr]
# nameerrhi = [x[:-4]+'_84th' for x in nameerr]


def cal_orbit(i):
    n = i
    dsunk = dsun[n] + np.random.randn(nrand) * d_err[n]
    # plxk = plx[n] + np.random.randn(nrand) * plx_err[n]
    # dsunk = 1./plxk
    # dmodk = dmod[n] + np.random.randn(nrand) * dmoderr[n]
    # dsunk = 10 ** ((dmodk + 5) / 5) /1e3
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

    # Calculate energy, circularity and using Agama

    posvel = ar([xgckarray, ygckarray, zgckarray, u, v, w])
    vtot = np.sqrt(posvel[3] ** 2. + posvel[4] ** 2. + posvel[5] ** 2.)
    E = pot.potential((posvel[0:3]).T) + 0.5 * vtot ** 2.
    jp = -(xgckarray*v-ygckarray*u)
    Lmax = np.abs(2 * np.pi * pot.Rcirc(E=E) ** 2. / pot.Tcirc(E))
    circ = jp / Lmax

    Endarray = pot.potential((posvel[0:3]).T) + 0.5 * vtot ** 2.
    we = np.where(Endarray >= -100)
    if len(we) != 0:
        Endarray[we] = -100

    rper, rapo, Rmin, Rmax, zmax = cal_orbit_agama(ic=posvel.T, pot=pot, E=Endarray, times=10)
    ec = (rapo - rper) / (rapo + rper)
    a = (rapo + rper) / 2

    data_local = np.vstack([xgckarray, ygckarray, zgckarray, R, rgc, u, v, w, vR, vphi, E, jp, circ,
                            rper, rapo, ec, a, Rmin, Rmax, zmax])
    # data_local = np.vstack([rper, rapo, ec, a, Rmin, Rmax, zmax])
    errlo, median, errhi = np.percentile(data_local, [16, 50, 84], axis=1)
    error = (errhi - errlo) / 2

    return [i, median, error]
    # return [i,median,errlo,errhi]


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
        # ind, mediani, errloi, errhii = i.get()
        index.append(ind)
        median.append(mediani)
        error.append(errori)
        # errlow.append(errloi)
        # errlar.append(errhii)

    # make the final data file with the orbit parameters
    error = pd.DataFrame(data=error, columns=nameerr)
    median = pd.DataFrame(data=median, columns=name)
    # errlo = pd.DataFrame(data=errlow, columns=nameerrlo)
    # errhi = pd.DataFrame(data=errlar, columns=nameerrhi)

    finalper = pd.concat([data, median, error], axis=1)
    # finalper = pd.concat([data, median, errlo, errhi], axis=1)

    print(strftime("%Y-%m-%d %H:%M:%S", localtime()))
    print('time costs:%.2f' % (time() - start))
    if save == True:
        sunposvel = '_'+str(d0).split('.')[0]+str(d0).split('.')[1]+'_'+str(vlsr).split('.')[0]+str(vlsr).split('.')[1]
        finalper.to_csv(fdir+filename_csv.split('.')[0]+sunposvel+'_dynamics_Agama_with_error.csv',index=False)
        # dr.save_fits(fdir+filename_fits.split('.')[0]+sunposvel+'_dynamics_Agama_with_error.fits', finalper)
