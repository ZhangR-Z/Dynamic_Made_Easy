"""Closest point on bounded spherical arcs, preserving source discontinuities."""
import numpy as np

K=4.74047


def unit_vectors(ra,dec):
    a,d=np.deg2rad(ra),np.deg2rad(dec)
    return np.stack((np.cos(d)*np.cos(a),np.cos(d)*np.sin(a),np.sin(d)),axis=-1)


def separation(a,b):
    return np.arctan2(np.linalg.norm(np.cross(a,b),axis=-1),np.sum(a*b,axis=-1))


def nearest_point(ra,dec,nodes):
    q=unit_vectors(ra,dec);points=unit_vectors(nodes['ra'],nodes['dec'])
    valid=nodes['valid_sky'] & np.isfinite(points).all(axis=1)
    if not valid.any():return None
    offsets=np.where(valid,separation(points,q),np.inf);idx=int(np.argmin(offsets))
    best=dict(node0=idx,node1=idx,fraction=0.,vector=points[idx],offset=float(offsets[idx]))
    a,b=points[:-1],points[1:]
    angle=separation(a,b)
    edges=valid[:-1]&valid[1:]&~nodes['break_before'][1:]&(angle>1e-12)&(angle<np.pi-1e-10)
    ids=np.flatnonzero(edges)
    if len(ids):
        a,b,arc=a[ids],b[ids],angle[ids]
        normal=np.cross(a,b);normal/=np.linalg.norm(normal,axis=1)[:,None]
        tangent=np.cross(normal,a)
        phi=np.arctan2(tangent@q,a@q)
        inside=(phi>=0)&(phi<=arc)
        feet=np.cos(phi)[:,None]*a+np.sin(phi)[:,None]*tangent
        score=np.where(inside,separation(feet,q),np.inf);j=int(np.argmin(score))
        if score[j]<best['offset']:
            i=int(ids[j]);best=dict(node0=i,node1=i+1,fraction=float(phi[j]/arc[j]),vector=feet[j],offset=float(score[j]))
    v=best.pop('vector');best.pop('offset')
    best.update(ra=float(np.rad2deg(np.arctan2(v[1],v[0]))%360),dec=float(np.rad2deg(np.arcsin(np.clip(v[2],-1,1)))),
                angular_offset_deg=float(np.rad2deg(separation(q,v))))
    return best


def local_observables(nodes,point):
    a,b,t=point['node0'],point['node1'],point['fraction']
    result={}
    for key in ('distance','pmra','pmdec','rv'):
        mask=nodes.get('valid_'+key,nodes['valid_'+('pm' if key in ('pmra','pmdec') else key)])
        needed=[a] if a==b or t<1e-12 else [b] if t>1-1e-12 else [a,b]
        ok=all(mask[i] and np.isfinite(nodes[key][i]) for i in needed)
        value=(float(nodes[key][a]) if len(needed)==1 and needed[0]==a else float(nodes[key][b]) if len(needed)==1 else
               float((1-t)*nodes[key][a]+t*nodes[key][b])) if ok else None
        result[key]=dict(value=value,status='ok' if ok else 'track_no_reliable_local_data',nodes=needed,
                         method='source_node' if len(needed)==1 else 'linear_on_same_spherical_arc_fraction')
    return result


def tangential_velocity(ra, dec, distance, pmra, pmdec):
    """Heliocentric ICRS Cartesian velocity from kpc and mas/yr (pmra = μα*)."""
    a,d=np.deg2rad(ra),np.deg2rad(dec)
    east=np.stack((-np.sin(a),np.cos(a),np.zeros_like(a)),axis=-1)
    north=np.stack((-np.sin(d)*np.cos(a),-np.sin(d)*np.sin(a),np.cos(d)),axis=-1)
    return K*np.asarray(distance)[...,None]*(np.asarray(pmra)[...,None]*east+np.asarray(pmdec)[...,None]*north)


def cartesian(ra,dec,distance,pmra=None,pmdec=None,rv=None):
    n=unit_vectors(ra,dec);position=np.asarray(distance)[...,None]*n
    if pmra is None:return position,None
    velocity=np.asarray(rv)[...,None]*n+tangential_velocity(ra,dec,distance,pmra,pmdec)
    return position,velocity
