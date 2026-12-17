import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import copy
import hashlib
import io
import json
import tempfile
import unittest
from unittest.mock import patch
import zipfile
import numpy as np
import pandas as pd
from scipy.special import ndtri
from astropy.coordinates import SkyCoord
from astropy import units as u
from sdw.paths import APP,RUNTIME,PROJECT
from sdw.common import fingerprint, verify_originals
from sdw.gc_dwarf.catalogue import load_catalogue
from sdw.gc_dwarf.geometry import K,basis,angular_separation,elliptical_radius,spatial_selection,project_systemic_velocity
from sdw.gc_dwarf.dispersion import shared_factor,gc_local_sigma,reliable
from sdw.gc_dwarf.scores import gaussian_mc_compatibility,interval_mc_fraction,joint_score
from sdw.gc_dwarf.engine import evaluate,sample_digest
from sdw.gc_dwarf.observations import draw_observations
from sdw.gc_dwarf.service import evaluate_result,restore_evaluation,evaluation_zip,create_observation_result,load_observation_result,observation_zip
from sdw.distance_models import normal_distance
from sdw.fields import ASTROMETRY


def shifted(obj,theta,bearing=0):
    c=SkyCoord(obj['ra']*u.deg,obj['dec']*u.deg).directional_offset_by(bearing*u.deg,theta*u.deg)
    return c.ra.deg,c.dec.deg


def target(obj):
    t=dict(source_id='9223372036854775807',release='DR3',ra=obj['ra'],dec=obj['dec'],
           pmra=obj.get('pmra'),pmdec=obj.get('pmdec'),parallax=.2,parallax_error=.01,
           ra_error=.1,dec_error=.2,pmra_error=.03,pmdec_error=.04,ref_epoch=2016.)
    for i,a in enumerate(ASTROMETRY):
        for b in ASTROMETRY[i+1:]:t[f'{a}_{b}_corr']=0.
    t['parallax_pmra_corr']=.4
    return t


def samples(obj,n=10000):
    f={'sample_id':np.arange(n)}
    f.update({k:np.full(n,obj.get(k) if obj.get(k) is not None else np.nan) for k in ('distance','pmra','pmdec','rv')})
    return pd.DataFrame(f)


def obj(name):return next(o for o in load_catalogue()['objects'] if o['name']==name)


class CatalogueTests(unittest.TestCase):
    def test_fixed_snapshot_counts_and_errors(self):
        cat=load_catalogue();gc=[o for o in cat['objects'] if o['kind']=='gc'];dwarf=[o for o in cat['objects'] if o['kind']!='gc']
        self.assertEqual((len(gc),len(dwarf),len({o['id'] for o in cat['objects']})),(166,71,237))
        self.assertEqual(sum(o['classification']=='已确认' for o in dwarf),57)
        self.assertEqual(sum(o['classification']=='候选' for o in dwarf),14)
        self.assertEqual(sum(o['kind']=='special' for o in dwarf),3)
        for o in cat['objects']:
            for key in ('ra','dec','distance','rh_arcmin'):self.assertTrue(np.isfinite(o[key]))
            self.assertGreater(o['distance'],0);self.assertGreater(o['rh_arcmin'],0)
        self.assertEqual(sum(o['dispersion']['quality']=='measured_intrinsic' for o in dwarf),46)
        self.assertEqual(sum(o['dispersion']['quality']=='estimated_luminosity' for o in dwarf),20)
        self.assertEqual(sum(o['dispersion']['quality']=='missing' for o in dwarf),5)
        self.assertEqual(sum(o['dispersion']['upper_limit'] is not None for o in dwarf),11)
        self.assertEqual(len(cat['profiles']),2101)
        self.assertIn('err_minus_kms',cat['profiles'][0])
        self.assertIn('err_plus_kms',cat['profiles'][0])
        groups=[cat['profiles_by_id'][o['id']] for o in gc]
        has=lambda rows,c:any(reliable(r) and r['component']==c for r in rows)
        self.assertEqual(sum(has(r,'PM') and has(r,'RV') for r in groups),110)
        self.assertEqual(sum(has(r,'PM') and not has(r,'RV') for r in groups),11)
        self.assertEqual(sum(has(r,'RV') and not has(r,'PM') for r in groups),24)
        self.assertEqual(sum(not has(r,'PM') and not has(r,'RV') for r in groups),21)

    def test_sources_hashes_and_special_centers(self):
        cat=load_catalogue()
        self.assertTrue(cat["input_hashes"])
        for digest in cat["input_hashes"].values():
            self.assertRegex(digest, r"^[0-9a-f]{64}$")
        self.assertEqual((obj('LMC')['ra'],obj('LMC')['dec']),(80.89386,-69.756126))
        self.assertNotEqual(obj('LMC')['ra'],obj('LMC')['lvdb_ra'])
        self.assertEqual(obj('Sgr core')['special']['space']['radius_deg'],3.5)


class GeometryTests(unittest.TestCase):
    def test_sphere_wrap_pole_gc_boundary_and_units(self):
        self.assertAlmostEqual(np.rad2deg(angular_separation(359.9,0,.1,0)),.2)
        self.assertAlmostEqual(angular_separation(0,90,183,90),0,places=14)
        o=obj('NGC 104');self.assertAlmostEqual(o['rh_arcmin'],np.rad2deg(np.arctan(4/4520))*60)
        for theta,want in [(10*o['rh_arcmin']/60,True),(10.0001*o['rh_arcmin']/60,False)]:
            self.assertEqual(spatial_selection(o,*shifted(o,theta))['passed'],want)
    def test_ellipse_pa_axes_and_fallback_large_angle(self):
        o=obj('Antlia II');rh=o['rh_arcmin']/60
        self.assertTrue(spatial_selection(o,*shifted(o,10*rh,o['pa_deg']))['passed'])
        self.assertFalse(spatial_selection(o,*shifted(o,10*rh,o['pa_deg']+90))['passed'])
        q=1-o['ellipticity'];s=spatial_selection(o,*shifted(o,10*rh*q,o['pa_deg']+90))
        self.assertTrue(s['passed']);self.assertAlmostEqual(s['r_over_rh'],10)
        o=obj('Crater II');self.assertEqual(spatial_selection(o,o['ra'],o['dec'])['method'],'circle_fallback')
    def test_special_boundary(self):
        for name,r in [('LMC',12),('SMC',8),('Sgr core',3.5)]:
            o=obj(name)
            self.assertTrue(spatial_selection(o,*shifted(o,r))['passed'])
            self.assertFalse(spatial_selection(o,*shifted(o,r+.01))['passed'])
    def test_projection_center_and_spherical_vector(self):
        o=obj('NGC 104');p=project_systemic_velocity(o,o['ra'],o['dec'])
        for k in ['pmra','pmdec','rv']:
            self.assertAlmostEqual(p['components'][k]['mean'],o[k],places=10)
            self.assertAlmostEqual(p['components'][k]['error'],o[k+'_error'],places=9)
        ra,dec=shifted(o,1.3,40);p=project_systemic_velocity(o,ra,dec)
        b=basis(o['ra'],o['dec']);v=o['rv']*b[0]+K*o['distance']*(o['pmra']*b[1]+o['pmdec']*b[2]);bs=basis(ra,dec)
        self.assertAlmostEqual(p['components']['rv']['mean'],v@bs[0])
        self.assertAlmostEqual(p['components']['pmra']['mean'],v@bs[1]/(K*o['distance']))
    def test_projected_covariance_analytic_jacobian(self):
        o=obj('NGC 104');ra,dec=shifted(o,2.,123);p=project_systemic_velocity(o,ra,dec)
        for key in ['pmra','pmdec','rv']:
            numeric=[]
            for variable in ['distance','pmra','pmdec','rv']:
                plus=dict(o);minus=dict(o);h=1e-5;plus[variable]+=h;minus[variable]-=h
                numeric.append((project_systemic_velocity(plus,ra,dec)['components'][key]['mean']-project_systemic_velocity(minus,ra,dec)['components'][key]['mean'])/(2*h))
            np.testing.assert_allclose(numeric,p['components'][key]['jacobian'],rtol=1e-6,atol=2e-8)
    def test_missing_component_never_zero_user_policy(self):
        for name,key,missing in [('Carina IV','pmra','rv'),('Cetus III','rv','pmra')]:
            o=obj(name);ra,dec=shifted(o,.01,45)
            p=project_systemic_velocity(o,ra,dec,missing_policy='center_mean')
            self.assertEqual(p['components'][key]['mean'],o[key])
            self.assertEqual(p['components'][key]['status'],'center_mean_incomplete_perspective')
            self.assertIsNone(p['components'][missing]['mean'])


class DispersionTests(unittest.TestCase):
    def test_template_and_no_extrapolation(self):
        curve=load_catalogue()['curve']
        for x,want in [(1,1),(5,.573029),(10,.468278)]:self.assertAlmostEqual(shared_factor(x,curve),want)
        self.assertEqual(shared_factor(0,curve),shared_factor(.1,curve))
        with self.assertRaises(ValueError):shared_factor(11,curve)
    def test_profile_quality_interpolation_anchor_and_borrow(self):
        curve=load_catalogue()['curve'];o=obj('NGC 104')
        rows=[dict(component='PM',R_over_Rh=x,sigma_kms=s,err_minus_kms=.1,err_plus_kms=.1,src='unit_test') for x,s in [(1,10),(4,5)]]
        self.assertAlmostEqual(gc_local_sigma(o,'PM',2,rows,curve)['sigma_kms'],np.sqrt(50))
        self.assertEqual(gc_local_sigma(o,'RV',2,rows,curve)['quality'],'estimated_isotropic')
        self.assertAlmostEqual(gc_local_sigma(o,'PM',8,rows,curve)['sigma_kms'],5*shared_factor(8,curve)/shared_factor(4,curve))
        bad=dict(rows[0],err_minus_kms=10)
        self.assertFalse(reliable(bad));self.assertFalse(reliable(dict(rows[0],sigma_kms=0)))
        model=gc_local_sigma(o,'PM',1,[],curve)
        self.assertAlmostEqual(model['sigma_kms'],.8*o['sigma0'])
        small=gc_local_sigma(obj('VVV-CL160'),'RV',1,[],curve)
        self.assertAlmostEqual(small['sigma_kms'],2.8594463333542954)


class CompatibilityTests(unittest.TestCase):
    def test_exact_gaussian_duplication_and_missing(self):
        y=np.r_[np.zeros(5000),np.ones(5000)]
        c,_=gaussian_mc_compatibility(y,0,1)
        self.assertAlmostEqual(c['value'],.8032653298563167)
        self.assertEqual(c['value'],gaussian_mc_compatibility(np.tile(y,2),0,1)[0]['value'])
        for values,mean,width in [([np.nan],0,1),([1],None,1),([1],0,0),([1],0,None)]:
            self.assertIsNone(gaussian_mc_compatibility(values,mean,width)[0]['value'])
        self.assertEqual(gaussian_mc_compatibility([0,1,2,np.nan,-1],1,1,positive=True)[0]['n_valid'],2)
    def test_broad_error_and_joint_intersection(self):
        values=10+ndtri((np.arange(10000)+.5)/10000)
        self.assertAlmostEqual(gaussian_mc_compatibility(values,10,.1)[0]['value'],1/np.sqrt(101),places=9)
        # Marginal fractions each .5, paired intersection is zero, not .25.
        j=joint_score(dict(a=np.array([1.,0.,np.nan]),b=np.array([0.,1.,1.])))
        self.assertEqual(j['value'],0);self.assertEqual(j['n_valid'],2)
    def test_li24_inclusive_and_exact_25pct(self):
        c,_=interval_mc_fraction(np.r_[np.full(2500,1.2),np.full(7500,0.)],1.2,2.5)
        self.assertEqual(c['value'],.25)
        self.assertEqual(interval_mc_fraction([1.2,2.5,1.19,2.51],1.2,2.5)[0]['value'],.5)
    def test_actual_special_no_gaussian_or_projection(self):
        o=obj('LMC');f=samples(o);f['pmra']=np.r_[np.full(2500,1.2),np.full(7500,0.)];f['pmdec']=.2;f['rv']=200
        r=evaluate(target(o),f);d=next(d for d in r['details'] if d['name']=='LMC')
        self.assertIsNone(d['projection']);self.assertEqual(d['dimensions']['pmra']['value'],.25)
        self.assertEqual(d['joint']['value'],.25);self.assertNotIn('distance',d['joint']['dimensions'])
    def test_missing_dimensions_and_low_scores_keep_candidates(self):
        o=obj('Carina IV');f=samples(o);f['distance']=10000.;f['input_valid']=False
        r=evaluate(target(o),f);d=next(d for d in r['details'] if d['name']=='Carina IV')
        self.assertEqual(d['dimensions']['distance']['value'],0)
        self.assertEqual(d['dimensions']['distance']['structure_error_minus'],o['distance_error_minus'])
        self.assertEqual(d['dimensions']['distance']['structure_error_plus'],o['distance_error_plus'])
        self.assertIsNone(d['dimensions']['rv']['value']);self.assertEqual(d['dimensions']['pmra']['n_valid'],10000)
        o=obj('Cetus III');r=evaluate(target(o),samples(o));d=next(d for d in r['details'] if d['name']=='Cetus III')
        self.assertIsNone(d['dimensions']['pmra']['value']);self.assertIsNotNone(d['dimensions']['rv']['value'])
        o=obj('Aquarius IV');d=next(d for d in evaluate(target(o),samples(o))['details'] if d['name']==o['name'])
        self.assertIsNotNone(d['dimensions']['distance']['value'])
        self.assertIsNone(d['dimensions']['pmra']['value'])
        # Arrow/pandas nullable missing values must behave like ordinary NaN.
        f=samples(o,10);f['rv']=pd.array([pd.NA]*10,dtype='Float64')
        result=evaluate(target(o),f)
        self.assertIsNotNone(result)
        from sdw.gc_dwarf.plots import comparison_figure
        self.assertIsNotNone(comparison_figure(f,result['details'][0]))
    def test_m54_sgr_and_metallicity_no_effect(self):
        o=obj('Sgr core');t=target(o);t.update(ra=obj('NGC 6715')['ra'],dec=obj('NGC 6715')['dec'])
        r=evaluate(t,samples(o));names=[d['name'] for d in r['details']]
        self.assertIn('NGC 6715',names);self.assertIn('Sgr core',names)
        cat=copy.deepcopy(load_catalogue())
        for candidate in cat['objects']:candidate['metallicity']={'spectroscopy':10000}
        r2=evaluate(t,samples(o),catalogue=cat)
        self.assertEqual(r['rows'],r2['rows'])
    def test_target_error_not_double_counted_space_not_weighted(self):
        o=obj('NGC 104');f=samples(o);t=target(o)
        a=evaluate(t,f);t['pmra_error']=1000;b=evaluate(t,f)
        self.assertEqual(a['rows'],b['rows'])
        cat=load_catalogue()
        for radius in [1,9]:
            ra,dec=shifted(o,radius*o['rh_arcmin']/60);p=project_systemic_velocity(o,ra,dec)
            g=samples(o);t=target(o);t.update(ra=ra,dec=dec)
            for key,component in [('pmra','PM'),('pmdec','PM'),('rv','RV')]:
                sigma=gc_local_sigma(o,component,radius,cat['profiles_by_id'][o['id']],cat['curve'])['sigma_kms']
                if component=='PM':sigma/=K*o['distance']
                g[key]=p['components'][key]['mean']+np.hypot(sigma,p['components'][key]['error'])
            d=next(d for d in evaluate(t,g)['details'] if d['name']==o['name'])
            for key in ['pmra','pmdec','rv']:self.assertAlmostEqual(d['dimensions'][key]['value'],np.exp(-.5),places=9)
    def test_ids_and_pairing(self):
        o=obj('NGC 104');t=target(o);f=samples(o,10)
        f['sample_id']=0
        with self.assertRaises(ValueError):evaluate(t,f)
        t['source_id']=float(t['source_id'])
        with self.assertRaises(ValueError):evaluate(t,samples(o,10))


class IntegrationTests(unittest.TestCase):
    def config(self):
        o=obj('NGC 104');return dict(target=target(o),branches=[normal_distance(o['distance'],.03)],final_rv=None,n_samples=10000,seed=745,missing_correlations='error')
    def test_sampler_shares_existing_functions_and_same_rows(self):
        from sdw.sampling import generate_samples
        c=self.config();t=c['target'];d=c['branches'][0];rv=dict(value=-17.45,error=.16)
        main,meta=generate_samples(t,d,rv,10000,745)
        partial,meta2=draw_observations(t,d,None,n=10000,seed=745)
        for key in ['sample_id','distance','pmra','pmdec']:np.testing.assert_array_equal(main[key],partial[key])
        self.assertTrue(partial.rv.isna().all())
        same,_=draw_observations(t,d,rv,n=10000,seed=745)
        for key in ['sample_id','distance','pmra','pmdec','rv']:np.testing.assert_array_equal(main[key],same[key])
        twice,_=draw_observations(t,d,None,n=10000,seed=745);pd.testing.assert_frame_equal(partial,twice)
    def test_parallax_joint_same_draw_not_resampled_preview(self):
        from sdw.sampling import generate_samples
        t=self.config()['target'];d=dict(key='gaia_zpc',sampling='test inverse MC',inference='inverse_mc',zero_point=dict(corrected_parallax_mas=.21,zero_point_mas=-.01,parallax_error_mas=.01))
        rv=dict(value=20.,error=2.)
        main,_=generate_samples(t,d,rv,10000,88);partial,_=draw_observations(t,d,None,n=10000,seed=88)
        for key in ['distance','pmra','pmdec','parallax_corrected_sample']:np.testing.assert_array_equal(main[key],partial[key])
        np.testing.assert_allclose(partial.distance,1/partial.parallax_corrected_sample)
    def test_ram_save_reload_branches_and_light_exports(self):
        c=self.config();c['branches'].append(dict(c['branches'][0],key='second_test_distance'))
        # No writes for unsaved evaluations, even with no RV.
        with patch.object(Path,'mkdir',side_effect=AssertionError('unexpected mkdir')),patch.object(Path,'write_bytes',side_effect=AssertionError('unexpected write')):
            r=create_observation_result(c,persistent=False)
        self.assertEqual(len(r['gc_dwarf']['branches']),2)
        self.assertEqual([b['n_samples'] for b in r['gc_dwarf']['branches']],[10000,10000])
        z=zipfile.ZipFile(io.BytesIO(evaluation_zip(r['gc_dwarf'])))
        self.assertIn('summary_custom.csv',z.namelist());self.assertNotIn('samples.parquet',z.namelist())
        allz=zipfile.ZipFile(io.BytesIO(observation_zip(r)))
        self.assertEqual(sum(n.endswith('.parquet') for n in allz.namelist()),2)
        with tempfile.TemporaryDirectory(dir=RUNTIME) as tmp:
            root=Path(tmp)/'saved';r['path']=root;r['persistent']=True
            evaluate_result(r);r.pop('gc_dwarf');restored=restore_evaluation(r)
            self.assertEqual(restored['branches'][0]['target']['source_id'],c['target']['source_id'])
            r['samples']['custom'].loc[0,'pmra']+=1
            r.pop('gc_dwarf')
            with self.assertRaises(ValueError):restore_evaluation(r)
    def test_protected_originals_unchanged(self):
        audit = verify_originals()
        self.assertTrue(audit["ok"], audit["protected_changed"])


if __name__=='__main__':unittest.main()
