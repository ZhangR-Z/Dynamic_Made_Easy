import numpy as np
def cal_uvw(model='nopm',vrad=None,gl=None,gb=None,vl=None,vb=None,distance=None,ra=None,dec=None,pmra=None,pmdec=None,plx=None,gsr=True,pml=None,pmb=None,vradgsr=None,vbgsr=True,vlgsr=True,solarmotion='schoenrich',vlsr=220.):
#During the calculation we have left-hand system, so (U,V,W) is defined as follows:
#U - Velocity (km/s) positive toward the Galactic *anti*center
#V - Velocity (km/s) positive in the direction of Galactic rotation
#W - Velocity (km/s) positive toward the North Galactic Pole

#But we want right-hand system,because the calculation of L should be in right-hand. You will see that the return values are [-U,V,W], which means we reverse the direction of U to positive toward the Galactic center.

#If no proper motion is provided, then vrad is the heliocentric radial velocity, vl is the Galactocentric tangential velocity along l, and vb is the Galactocentric tangential velocity along b. Why? Because the halo stars are not rotated around the Galactic center, not the Sun. Random from G(0,120km/s) is GSR frame. d is useless.

#From proper motion to uvw, we need to use pmra,pmdec (mas/yr),vrad,distance(kpc) or plx(mas). All are centered at the Sun.

    if solarmotion=='law': gsr_vel = np.array([-9., 12.+vlsr, 7.]) #to be the same as Law2010 Sgr simulation
    if solarmotion=='hogg': gsr_vel = np.array([-10.1,4.0+vlsr, 6.7]) 
    if solarmotion=='schoenrich': gsr_vel = np.array([-11.1,12.24+vlsr, 7.25]) 
    if solarmotion=='dehnen': gsr_vel = np.array([-10.,5.25+vlsr, 7.17]) #Dehnen&Binney 1998
    if solarmotion=='bovy': gsr_vel = np.array([-11.1,30.24*8., 7.2]) # Bovy 2012
    if solarmotion=='fei': gsr_vel = np.array([-11.69,10.16+vlsr, 7.67]) #fei

    if model=='nopm':
        if gl is None or gb is None:   
            raise Exception('ERROR - The l, b position keywords must be supplied (degrees)')
        if vl is None or vb is None or vrad is None:   
            raise Exception('ERROR - The vl, vb, vrad keywords must be supplied')
        cosgl=np.cos(np.deg2rad(gl))
        cosgb=np.cos(np.deg2rad(gb))
        singl=np.sin(np.deg2rad(gl))
        singb=np.sin(np.deg2rad(gb))
        # the projection on Vl,Vb,Vrad of the Sun's motion
        if vradgsr is not None: vradsun=-gsr_vel[0]*cosgl*cosgb+gsr_vel[1]*singl*cosgb+gsr_vel[2]*singb
        if vlgsr is not None: vlsun=gsr_vel[0]*singl+gsr_vel[1]*cosgl
        if vbgsr is not None: vbsun=gsr_vel[0]*cosgl*singb-gsr_vel[1]*singl*singb+gsr_vel[2]*cosgb
        if vradgsr is None: vradsun=0.
        if vlgsr is None: vlsun=0.
        if vbgsr is None: vbsun=0.
        # vrad, vl and vb should be transfered to SUN CENTER.
        u=-1.*(vrad-vradsun)*cosgl*cosgb+(vl-vlsun)*singl+(vb-vbsun)*cosgl*singb
        v=(vrad-vradsun)*singl*cosgb+(vl-vlsun)*cosgl-(vb-vbsun)*singl*singb 
        w=(vrad-vradsun)*singb+(vb-vbsun)*cosgb
        #print vrad-vradsun,"vradhelio"
        #print vl-vlsun,"vlhelio"
        #print vb-vbsun,"vbhelio"
    if model=='pmlb':
        if gl is None or gb is None:   
            raise Exception('ERROR - The l, b position keywords must be supplied (degrees)')
        if plx is None and distance is None:
            raise Exception('ERROR - Either a parallax or distance must be specified')
        if distance is not None:
            if np.any(distance==0):
                raise Exception('ERROR - All distances must be > 0')
            plx = 1. / distance#Parallax in milli-arcseconds,distance in kpc
        if plx is not None and np.any(plx==0):   
            raise Exception('ERROR - Parallaxes must be > 0')

        cosgl=np.cos(np.deg2rad(gl))
        cosgb=np.cos(np.deg2rad(gb))
        singl=np.sin(np.deg2rad(gl))
        singb=np.sin(np.deg2rad(gb))
        k = 4.74047
        vl = k * pml / plx
        vb = k * pmb / plx
        u=-1.*vrad*cosgl*cosgb+vl*singl+vb*cosgl*singb 
        v=vrad*singl*cosgb+vl*cosgl-vb*singl*singb 
        w=vrad*singb+vb*cosgb
        
    if model=='pmradec':
        if ra is None or dec is None:   
            raise Exception('ERROR - The RA, Dec (J2000) position keywords must be supplied (degrees)')
        if plx is None and distance is None:
            raise Exception('ERROR - Either a parallax or distance must be specified')
        if distance is not None:
            if np.any(distance==0):
                raise Exception('ERROR - All distances must be > 0')
            plx = 1. / distance          #Parallax in milli-arcseconds,distance in kpc
        if plx is not None and np.any(plx==0):   
            raise Exception('ERROR - Parallaxes must be > 0')

        cosd = np.cos(np.deg2rad(dec))
        sind = np.sin(np.deg2rad(dec))
        cosa = np.cos(np.deg2rad(ra))
        sina = np.sin(np.deg2rad(ra))
   
        k = 4.74047     #Equivalent of 1 A.U/yr in km/s   
        a_g = np.array([[0.0548755604, +0.4941094279, -0.8676661490],
                [0.8734370902, -0.4448296300, -0.1980763734], 
                [0.4838350155, 0.7469822445, +0.4559837762]])
   
        vec1 = vrad
        vec2 = k * pmra / plx
        vec3 = k * pmdec / plx
   
        u = (a_g[0,0] * cosa * cosd + a_g[1,0] * sina * cosd + a_g[2,0] * sind) * vec1 + (-a_g[0,0] * sina + a_g[1,0] * cosa) * vec2 + (-a_g[0,0] * cosa * sind - a_g[1,0] * sina * sind + a_g[2,0] * cosd) * vec3
        v = (a_g[0,1] * cosa * cosd + a_g[1,1] * sina * cosd + a_g[2,1] * sind) * vec1 + (-a_g[0,1] * sina + a_g[1,1] * cosa) * vec2 + (-a_g[0,1] * cosa * sind - a_g[1,1] * sina * sind + a_g[2,1] * cosd) * vec3
        w = (a_g[0,2] * cosa * cosd + a_g[1,2] * sina * cosd + a_g[2,2] * sind) * vec1 + (-a_g[0,2] * sina + a_g[1,2] * cosa) * vec2 + (-a_g[0,2] * cosa * sind - a_g[1,2] * sina * sind + a_g[2,2] * cosd) * vec3

    
    if (gsr is not None):         
        u = u + gsr_vel[0]
        v = v + gsr_vel[1]
        w = w + gsr_vel[2]
   
    return [-u,v,w]# Now it is in right-hand system.

