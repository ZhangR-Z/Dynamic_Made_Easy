"""MC differences at ONE nearest track position. No probability or resampling."""
import numpy as np
import pandas as pd
from .catalogue import load_catalogue,load_nodes,search_width
from .geometry import unit_vectors,separation,nearest_point,local_observables,cartesian,tangential_velocity
from . import VERSION

FIELDS=('distance','pmra','pmdec','rv')
UNITS=dict(distance='kpc',pmra='mas/yr',pmdec='mas/yr',rv='km/s',position_3d='kpc',velocity_3d='km/s',velocity_angle='deg',tangential_velocity='km/s')
PHYSICAL_LIMITS = {'distance_relative_pct': 25., 'rv': 40., 'tangential_velocity': 40.}


def physical_differences(detail):
    """Central offsets for the three display rules, including saved v1 results."""
    distance = detail['dimensions']['distance']
    reference = distance['track_value']
    delta = distance['residual']['p50']
    relative = None
    if delta is not None and reference is not None and reference > 0:
        relative = 100. * abs(delta) / reference
    rv = detail['dimensions']['rv']['residual']['p50']
    tangent = detail['three_dimensional'].get('tangential_velocity', {})
    return {'distance_relative_pct': relative, 'rv': abs(rv) if rv is not None else None,
            'tangential_velocity': tangent.get('p50')}


def quantiles(values):
    a=np.asarray(values,float);good=np.isfinite(a)
    if not good.any():return dict(p16=None,p50=None,p84=None,error_minus=None,error_plus=None,error=None,n_valid=0)
    lo,mid,hi=map(float,np.percentile(a[good],[16,50,84]))
    return dict(p16=lo,p50=mid,p84=hi,error_minus=mid-lo,error_plus=hi-mid,error=(hi-lo)/2,n_valid=int(good.sum()))


def candidate_tracks(target,mode='adaptive',catalogue=None):
    cat=catalogue or load_catalogue();q=unit_vectors(target['ra'],target['dec']);hits=[]
    for track in cat['tracks']:
        width=search_width(track,mode)
        # Bounding cap includes the maximum arc length, so it cannot hide an arc.
        if np.rad2deg(separation(q,np.asarray(track['cap_center'])))>track['cap_radius_deg']+width+1e-9:continue
        nodes=load_nodes(track['nodes_file']);point=nearest_point(target['ra'],target['dec'],nodes)
        if point and point['angular_offset_deg']<=width+1e-10:
            hits.append(dict(track=track,nearest=point,search_width_deg=width,local=local_observables(nodes,point)))
    return sorted(hits,key=lambda h:h['nearest']['angular_offset_deg'])


def compare_candidate(target,frame,candidate,distance=None,final_rv=None):
    if 'sample_id' not in frame or frame.sample_id.isna().any() or frame.sample_id.duplicated().any():raise ValueError('MC 必须包含唯一 sample_id')
    n=len(frame);point=candidate['nearest'];local=candidate['local'];dims={}
    values={k:pd.to_numeric(frame[k],errors='coerce').to_numpy(dtype=float,na_value=np.nan) if k in frame else np.full(n,np.nan) for k in FIELDS}
    values['distance']=np.where(values['distance']>0,values['distance'],np.nan)
    for key in FIELDS:
        expected=local[key]['value'];obs=quantiles(values[key])
        residual=quantiles(values[key]-expected) if expected is not None else quantiles(np.full(n,np.nan))
        status='ok' if residual['n_valid'] else 'track_no_reliable_local_data' if expected is None else 'target_no_measurement'
        center=(target.get(key) if key in ('pmra','pmdec') else (final_rv or {}).get('value') if key=='rv' else (distance or {}).get('p50'))
        error=target.get(key+'_error') if key in ('pmra','pmdec') else (final_rv or {}).get('error') if key=='rv' else None
        dims[key]=dict(unit=UNITS[key],target=obs,adopted_value=center,adopted_error=error,
            distance_definition=distance if key=='distance' else None,rv_definition=final_rv if key=='rv' else None,
            track_value=expected,residual=residual,status=status,
            Z=abs(obs['p50']-expected)/obs['error'] if expected is not None and obs['error'] and obs['error']>0 else None,
            Z_interpretation='measurement-consistency indicator; MC interquantile scale; not a membership probability or strict Gaussian significance')
    ra=pd.to_numeric(frame.ra,errors='coerce').to_numpy(dtype=float,na_value=np.nan) if 'ra' in frame else np.full(n,target['ra'])
    dec=pd.to_numeric(frame.dec,errors='coerce').to_numpy(dtype=float,na_value=np.nan) if 'dec' in frame else np.full(n,target['dec'])
    d=local['distance']['value'];extra={}
    sky=np.isfinite(ra)&np.isfinite(dec)&(np.abs(dec)<=90)
    if d is not None:
        pos,_=cartesian(ra,dec,values['distance']);refpos,_=cartesian(point['ra'],point['dec'],d)
        dr=np.linalg.norm(pos-refpos,axis=1);dr[~sky]=np.nan;extra['position_3d']=quantiles(dr)
    else:extra['position_3d']=quantiles(np.full(n,np.nan))
    if d is not None and d > 0 and all(local[k]['value'] is not None for k in ('pmra', 'pmdec')):
        star_vt = tangential_velocity(ra, dec, values['distance'], values['pmra'], values['pmdec'])
        track_vt = tangential_velocity(point['ra'], point['dec'], d, local['pmra']['value'], local['pmdec']['value'])
        delta_vt = np.linalg.norm(star_vt - track_vt, axis=1)
        extra['tangential_velocity'] = quantiles(delta_vt[sky])
    else:
        extra['tangential_velocity'] = quantiles([])
    if all(local[k]['value'] is not None for k in FIELDS):
        _,velocity=cartesian(ra,dec,values['distance'],values['pmra'],values['pmdec'],values['rv'])
        _,refv=cartesian(point['ra'],point['dec'],d,local['pmra']['value'],local['pmdec']['value'],local['rv']['value'])
        dv=np.linalg.norm(velocity-refv,axis=1);dv[~sky]=np.nan
        scale=np.linalg.norm(velocity,axis=1)*np.linalg.norm(refv);angle=np.full(n,np.nan)
        valid=sky & np.isfinite(scale)&(scale>0)
        angle[valid]=np.rad2deg(np.arccos(np.clip((velocity[valid]@refv)/scale[valid],-1,1)))
        extra.update(velocity_3d=quantiles(dv),velocity_angle=quantiles(angle))
    else:extra.update(velocity_3d=quantiles(np.full(n,np.nan)),velocity_angle=quantiles(np.full(n,np.nan)))
    return dict(**candidate,dimensions=dims,three_dimensional=extra,n_samples=n,
                reference_frame='heliocentric ICRS Cartesian; no solar motion or potential',method=VERSION)
