import numpy as np
def cal_L(x=None,y=None,z=None,u=None,v=None,w=None):
    #xyzuvw is Galactocentric
    if x is None or y is None or z is None or u is None or v is None or w is None: print("you must input x,y,z,u,v,w and Mvir")
    x=np.atleast_1d(x)
    y=np.atleast_1d(y)
    z=np.atleast_1d(z)
    u=np.atleast_1d(u)
    v=np.atleast_1d(v)
    w=np.atleast_1d(w)
    x=x.reshape(np.size(x))
    y=y.reshape(np.size(y))
    z=z.reshape(np.size(z))
    u=u.reshape(np.size(u))
    v=v.reshape(np.size(v))
    w=w.reshape(np.size(w))
    Lx=y*w-z*v
    Ly=z*u-x*w
    Lz=x*v-y*u
    L=np.sqrt(Lx**2+Ly**2+Lz**2)

    return [L,Lx,Ly,Lz]

    
    
    





