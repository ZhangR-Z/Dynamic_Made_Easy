import numpy as np
#calculate x,y,z from d, gl,gb, the coordinate is right-hand system, x is along the direction from the Sun to the Galactic center, y points in the direction of Galactic rotation, and z is the North galactic pole. The direction of Galactic rotation is clockwise as viewed from the north Galactic pole.
def cal_xyz(dsun0=None,gl0=None,gb0=None,x=None,y=None,z=None,d0=None,z0=None,j=1):
    if x is not None: x=np.atleast_1d(x)
    if y is not None: y=np.atleast_1d(y)
    if z is not None: z=np.atleast_1d(z)
    if dsun0 is not None: dsun0=np.atleast_1d(dsun0)
    if gl0 is not None: gl0=np.atleast_1d(gl0)
    if gb0 is not None: gb0=np.atleast_1d(gb0)
    if d0 is None: d0=8
    if z0 is None: z0=0
    dd = np.sqrt(d0**2.+z0**2.)
    cosa = d0/dd
    sina = z0/dd


    if j==1:
        if gl0 is None or gb0 is None or dsun0 is None: print("please input l,b,d")
        else:
            cosl = np.cos(np.deg2rad(gl0))
            sinl = np.sin(np.deg2rad(gl0))
            cosb = np.cos(np.deg2rad(gb0))
            sinb = np.sin(np.deg2rad(gb0))
            pos1=np.double(dsun0*cosl*cosb*cosa+dsun0*sinb*sina-d0)
            pos2=np.double(dsun0*sinl*cosb)
            pos3=np.double(dsun0*sinb*cosa+z0-dsun0*cosl*cosb*sina)

    if j==2:
       if x is None or y is None or z is None: print("please input x,y,z")
       else:
           xx = x+d0
           zz = z-z0
           pos1=np.sqrt(xx**2.+y**2.+zz**2.)
           pos2=np.arctan2(y,(xx*cosa-zz*sina))
           pos2=np.rad2deg(pos2)
           we=np.where(pos2<0.)[0]
           pos2[we]=pos2[we]+360.
           pos3=np.arcsin((xx*sina+zz*cosa)/pos1)
           pos3=np.rad2deg(pos3)
    pos1=np.atleast_1d(pos1)
    pos2=np.atleast_1d(pos2)
    pos3=np.atleast_1d(pos3)
    return [pos1,pos2,pos3]

