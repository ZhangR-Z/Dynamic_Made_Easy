The meaning of each column in the table "LSVMP_HRdata_dynamics.csv" is as follows:

--------------------------------------------------------------------------------
 Label           Units       Description
--------------------------------------------------------------------------------
 objname         ---         Short ID of a star, same as Paper I
 Gaia_source_id  ---         Gaia DR3 source id
 ra_obs          deg         Observed Right Ascension in degrees (J2000)
 dec_obs         deg         Observed Declination in degrees (J2000)
 snr             ---         Spectral SNR around 4500 Angstrom
 Teff            K           Effective temperature derived from Subaru spectra
 eTeff           K           Uncertainty of the Subaru-derived effective temperature
 logg            cm.s-2      Surface gravity derived from Subaru spectra
 elogg           cm.s-2      Uncertainty of the Subaru-derived surface gravity
 FeH             ---         Metallicity derived from Subaru spectra
 eFeH            ---         Uncertainty of the Subaru-derived metallicity
 Vt              km.s-1      Microturbulent velocity derived from Subaru spectra
 eVt             km.s-1      Uncertainty of the Subaru-derived microturbulent velocity
 rv_Subaru       km.s-1      Radial velocity derived from Subaru spectra
 rv_Subaru_err   km.s-1      Uncertainty of the Subaru-derived radial velocity
 flag_CEMP       ---         Flag of the carbon-enhanced metal-poor (CEMP) stars (1)
 flag_Mg         ---         Flag of the alpha-peculiar stars (2)
 flag_rp         ---         Flag of the r-process enhanced stars (3)
 ra_gaia         deg         Right Ascension from Gaia DR3 (J2016)
 ra_gaia_err     mas         Standard error of Right Ascension from Gaia DR3
 dec_gaia        deg         Declination from Gaia DR3 (J2016)
 dec_gaia_err    mas         Standard error of Declination from Gaia DR3
 pmra            mas.yr-1    Proper motion in Right Ascension direction
 pmra_err        mas.yr-1    Standard error of proper motion in Right Ascension direction
 pmdec           mas.yr-1    Proper motion in Declination direction
 pmdec_err       mas.yr-1    Standard error of proper motion in Declination direction
 dist            kpc         Photogeometric distance from Bailer-Jones et al. 2021
 dist_err        kpc         Uncertainty of the photogeometric distance
 gl              deg         Galactic longitude
 gb              deg         Galactic latitude
 x               kpc         X under Galactocentric Cartesian coordinate system
 x_err           kpc         Uncertainty of x
 y               kpc         Y under Galactocentric Cartesian coordinate system
 y_err           kpc         Uncertainty of y
 z               kpc         Z under Galactocentric Cartesian coordinate system
 z_err           kpc         Uncertainty of z
 vx              km.s-1      Velocity along x-axis
 vx_err          km.s-1      Uncertainty of the velocity along x-axis
 vy              km.s-1      Velocity along y-axis
 vy_err          km.s-1      Uncertainty of the velocity along y-axis
 vz              km.s-1      Velocity along z-axis
 vz_err          km.s-1      Uncertainty of the velocity along z-axis
 vR              km.s-1      Radial velocity under Galactocentric cylindrical coordinate system
 vR_err          km.s-1      Uncertainty of the radial velocity
 vphi            km.s-1      Azimuthal velocity under Galactocentric cylindrical coordinate system
 vphi_err        km.s-1      Uncertainty of the azimuthal velocity
 E               km2.s-2     Orbital energy
 E_err           km2.s-2     Uncertainty of the orbital energy
 jr              kpc.km.s-1  Radial action
 jr_err          kpc.km.s-1  Uncertainty of the radial action
 jphi            kpc.km.s-1  Azimuthal action
 jphi_err        kpc.km.s-1  Uncertainty of the azimuthal action
 jz              kpc.km.s-1  Vertical action
 jz_err          kpc.km.s-1  Uncertainty of the vertical action
 circ            ---         Circularity
 circ_err        ---         Uncertainty of the circularity
 rperi           kpc         Pericenter of the orbit
 rperi_err       kpc         Uncertainty of the orbital pericenter
 rapo            kpc         Apocenter of the orbit
 rapo_err        kpc         Uncertainty of the orbital apocenter
 ec              ---         Eccentricity
 ec_err          ---         Uncertainty of the orbital eccentricity
 a               kpc         Semi-major axis of the orbit
 a_err           kpc         Uncertainty of the semi-major axis
 zmax            kpc         Maximum height of the orbit
 zmax_err        kpc         Uncertainty of the maximum orbital height
 DTG             ---         Name of dynamically tagged group to which this star belongs
 linking_length  ---         Linking length adopted for the DTG to which this star belongs
 N_LR            ---         Number of low-resolution members in the DTG to which this star belongs
 N_HR            ---         Number of high-resolution members in the DTG to which this star belongs
 substructure    ---         Substructure associated with this star
--------------------------------------------------------------------------------

Note (1):   The definition of CEMP flag is different from Paper II as follows:
    	0 = Carbon-normal stars,  i.e. the stars with [C/Fe] value or upper limit less than 0.7;
    	1 = CEMP-no stars;
    	2 = CEMP-s stars;
    	3 = Stars with upper limit values greater than 0.7;
    	9 = Stars without carbon abundance measurement.
     (2):   Definition of alpha-peculiar flag:
    	0 = Mg-normal stars;
    	1 = Mg-poor stars with [Mg/Fe] less than 0;
    	2 = Mg-rich stars with [Mg/Fe] greater than 1.
     (3):   Definition of r-process enhanced flag:
    	0 = Stars with [Eu/Fe] less than 0.3;
    	1 = r-I stars with [Eu/Fe] between 0.3 and 1.0;
    	2 = r-II stars with [Eu/Fe] greater than 1.0.
    	9 = Stars without Eu abundance measurement.