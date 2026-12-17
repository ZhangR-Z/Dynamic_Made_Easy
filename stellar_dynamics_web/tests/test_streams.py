"""Known-answer science and real frozen-asset checks; no new membership model."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import copy,hashlib,io,json,tempfile,unittest,zipfile
from unittest.mock import patch
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from astropy import units as u
from sdw.paths import APP,PROJECT,RUNTIME
from sdw.streams.catalogue import load_catalogue,load_nodes,search_width,DATA
from sdw.streams.geometry import nearest_point,local_observables,cartesian
from sdw.streams.engine import compare_candidate,candidate_tracks,quantiles,physical_differences
from sdw.streams.service import evaluate_result,restore_evaluation,summary_frame,literature_for_track,input_signature
from sdw.associations.catalogue import load_catalogue as members,lookup_members,lookup_coordinates


def nodes(ra=(359.,1.),dec=(0.,0.)):
    n=len(ra)
    return dict(ra=np.array(ra),dec=np.array(dec),distance=np.linspace(10,20,n),pmra=np.linspace(1,3,n),
        pmdec=np.linspace(-2,2,n),rv=np.linspace(100,200,n),valid_sky=np.ones(n,bool),valid_distance=np.ones(n,bool),
        valid_pm=np.ones(n,bool),valid_rv=np.ones(n,bool),break_before=np.zeros(n,bool))


def candidate(n,ra=0.,dec=0.):
    p=nearest_point(ra,dec,n)
    return dict(track=dict(stream_id='synthetic',track_id='synthetic-track'),nearest=p,local=local_observables(n,p),search_width_deg=2.)


class TrackGeometryTests(unittest.TestCase):
    def test_width_modes(self):
        for sigma,want in [(.1,.5),(.25,.75)]:self.assertEqual(search_width({'sky_width':dict(sigma_deg=sigma,reliable_residual_std=True)}),want)
        self.assertEqual(search_width({'sky_width':dict(sigma_deg=20,reliable_residual_std=False)}),2)
        for mode,want in [('fixed1',1),('fixed2',2),('extended',5)]:self.assertEqual(search_width({},mode),want)
    def test_continuous_arc_ra_wrap_and_endpoints(self):
        n=nodes();p=nearest_point(0,1,n)
        self.assertAlmostEqual(p['angular_offset_deg'],1,places=10);self.assertAlmostEqual(p['fraction'],.5)
        self.assertLess(min(p['ra']%360,360-p['ra']%360),1e-10)
        p=nearest_point(4,0,n);self.assertEqual(p['node0'],p['node1']);self.assertAlmostEqual(p['angular_offset_deg'],3)
    def test_no_interpolation_across_gap_or_missing_values(self):
        n=nodes();n['break_before'][1]=True
        self.assertGreater(nearest_point(0,0,n)['angular_offset_deg'],.99)
        n=nodes();n['valid_distance'][1]=False;n['valid_rv'][0]=False
        c=candidate(n)
        self.assertIsNone(c['local']['distance']['value']);self.assertIsNone(c['local']['rv']['value'])
        self.assertAlmostEqual(c['local']['pmra']['value'],2)
    def test_single_position_for_all_dimensions(self):
        c=candidate(nodes())
        self.assertEqual([x['nodes'] for x in c['local'].values()],[[0,1]]*4)
        self.assertAlmostEqual(c['local']['distance']['value'],15)
        self.assertAlmostEqual(c['local']['rv']['value'],150)
    def test_poles_and_very_short_segments(self):
        n=nodes((359.999999,0.000001))
        self.assertLess(nearest_point(0,0,n)['angular_offset_deg'],1e-10)
        n=nodes((0.,180.),(89.,89.));p=nearest_point(0,90,n)
        self.assertLess(p['angular_offset_deg'],1e-8)


class TrackMCTests(unittest.TestCase):
    def fixture(self):
        c=candidate(nodes());n=10000
        f=pd.DataFrame(dict(sample_id=np.arange(n),ra=0.,dec=0.,distance=15.,pmra=2.,pmdec=0.,rv=150.))
        t=dict(ra=0.,dec=0.,source_id='1234567890123456789',release='DR3')
        return c,f,t
    def test_full_6d_identical_vectors(self):
        c,f,t=self.fixture();d=compare_candidate(t,f,c)
        for k in ['position_3d','velocity_3d']:self.assertLess(d['three_dimensional'][k]['p50'],1e-8)
        self.assertLess(d['three_dimensional']['velocity_angle']['p50'],1e-5)
    def test_quantiles_and_measurement_z(self):
        c,f,t=self.fixture();f['rv']=np.arange(10000)/100+100
        d=compare_candidate(t,f,c)['dimensions']['rv'];expected=np.percentile(f.rv-150,[16,50,84])
        np.testing.assert_allclose([d['residual'][k] for k in ['p16','p50','p84']],expected)
        self.assertAlmostEqual(d['residual']['error_minus'],expected[1]-expected[0])
        self.assertAlmostEqual(d['residual']['error_plus'],expected[2]-expected[1])
        self.assertAlmostEqual(d['Z'],abs(np.median(f.rv)-150)/((np.percentile(f.rv,84)-np.percentile(f.rv,16))/2))
    def test_missing_one_dimension_keeps_others(self):
        c,f,t=self.fixture();f['rv']=np.nan
        d=compare_candidate(t,f,c);self.assertEqual(d['dimensions']['rv']['status'],'target_no_measurement')
        self.assertIsNotNone(d['three_dimensional']['position_3d']['p50']);self.assertIsNone(d['three_dimensional']['velocity_3d']['p50'])
        c['local']['distance']['value']=None;d=compare_candidate(t,f,c)
        self.assertIsNotNone(d['dimensions']['pmra']['residual']['p50']);self.assertIsNone(d['three_dimensional']['position_3d']['p50'])
    def test_tangential_vector_difference_and_missing_rv(self):
        c, f, target = self.fixture()
        c = candidate(nodes(ra=(0.,), dec=(0.,)))
        for key, value in dict(distance=8., pmra=1., pmdec=0., rv=None).items():
            c['local'][key]['value'] = value
        # Equal tangential speeds, opposite directions. Each star uses its own distance.
        f['distance'], f['pmra'], f['rv'] = 10., -.8, np.nan
        detail = compare_candidate(target, f, c)
        offsets = physical_differences(detail)
        self.assertEqual(offsets['distance_relative_pct'], 25.)
        self.assertIsNone(offsets['rv'])
        self.assertAlmostEqual(offsets['tangential_velocity'], 2 * 8 * 4.74047)
        self.assertEqual(detail['three_dimensional']['tangential_velocity']['n_valid'], len(f))
        # Invalid measurements on different rows cannot be combined into a vector.
        f.loc[f.sample_id % 2 == 0, 'pmra'] = np.nan
        f.loc[f.sample_id % 2 == 1, 'pmdec'] = np.nan
        self.assertIsNone(physical_differences(compare_candidate(target, f, c))['tangential_velocity'])
    def test_zero_velocity_direction_is_missing_not_zero(self):
        c,f,t=self.fixture();f[['rv','pmra','pmdec']]=0
        for key in ['rv','pmra','pmdec']:c['local'][key]['value']=0.
        d=compare_candidate(t,f,c)
        self.assertEqual(d['three_dimensional']['velocity_3d']['p50'],0.)
        self.assertIsNone(d['three_dimensional']['velocity_angle']['p50'])
    def test_same_sample_id_and_no_random_draws(self):
        c,f,t=self.fixture();before=f.copy(deep=True)
        with patch('numpy.random.default_rng',side_effect=AssertionError('resampling')):compare_candidate(t,f,c)
        pd.testing.assert_frame_equal(f,before)
        f.sample_id=1
        with self.assertRaises(ValueError):compare_candidate(t,f,c)
    def test_units_cartesian(self):
        p,v=cartesian(0.,0.,1.,1.,0.,0.)
        np.testing.assert_allclose(p,[1,0,0]);np.testing.assert_allclose(v,[0,4.74047,0])


class AssetAndIdentityTests(unittest.TestCase):
    def test_all_217_tracks_including_disabled_are_registered(self):
        cat=load_catalogue();self.assertEqual(len(cat['tracks']),217);self.assertEqual(cat['n_names'],147)
        actual=dict(sky=0,distance=0,pm=0,rv=0,full_6d=0)
        for t in cat['tracks']:
            n=load_nodes(t['nodes_file'])
            for key in ['sky','distance','pm','rv']:actual[key]+=bool(n['valid_'+key].any())
            actual['full_6d']+=bool(np.any(n['valid_full_6d'][:-1]&n['valid_full_6d'][1:]&~n['break_before'][1:]))
        self.assertEqual(actual,{'sky':217,'distance':199,'pm':171,'rv':114,'full_6d':112})
        self.assertEqual(actual,cat['counts'])
        off=next(t for t in cat['tracks'] if not t['default_on'])
        n=load_nodes(off['nodes_file']);i=int(np.flatnonzero(n['valid_sky'])[0]);target=dict(ra=n['ra'][i],dec=n['dec'][i])
        self.assertIn(off['track_id'],[d['track']['track_id'] for d in candidate_tracks(target)])
    def test_caveats_and_masks_preserved(self):
        cat=load_catalogue();t=next(t for t in cat['tracks'] if t['track_id']=='M5-G19')
        self.assertFalse(load_nodes(t['nodes_file'])['valid_distance'].any())
        self.assertEqual(t['distance_source_kind'],'orbit_prediction_not_observed')
        t=next(t for t in cat['tracks'] if t['track_id']=='Orphan-K19');n=load_nodes(t['nodes_file'])
        self.assertTrue((~n['valid_rv']).any());self.assertTrue(n['valid_rv'].any())
    def test_dtg_base_bytes_and_same_release_results_unchanged(self):
        cat=members();raw=pd.read_parquet(APP/'reference_data/associations/members.parquet')
        pd.testing.assert_frame_equal(cat['members'].loc[cat['members'].kind.eq('dtg'),raw.columns].reset_index(drop=True).astype(raw.dtypes),raw)
        for sid in raw.gaia_source_id.iloc[:4]:
            hit=lookup_members(sid,'DR3',kinds='dtg');expected=raw[raw.gaia_source_id.eq(sid)&raw.identifier_family.eq('EDR3_DR3')]
            self.assertEqual(len(hit),len(expected))
    def test_stream_id_match_all_papers_and_roles(self):
        cat=members();m=cat['members'];stream=m[m.kind.eq('stream')]
        self.assertTrue(stream.gaia_source_id.dropna().map(lambda v:isinstance(v,str)).all())
        self.assertTrue({'member','candidate','detection_candidate','non-member','unclassified'}.issubset(set(stream.membership_status)))
        counts=stream[stream.identifier_family.eq('EDR3_DR3')].groupby('gaia_source_id').catalogue_id.nunique()
        sid=counts.idxmax();hit=lookup_members(sid,'DR3');self.assertGreater(hit[hit.kind.eq('stream')].catalogue_id.nunique(),1)
        self.assertFalse(stream.source_file.str.contains('track.*ecsv',regex=True,na=False).any())
        self.assertEqual(len(stream),stream.record_uid.nunique())
    def test_coordinate_epoch_propagation_ambiguity_and_id_precedence(self):
        target=dict(ra=359.9999,dec=0.,pmra=1000.,pmdec=0.,ref_epoch=2016.,source_id='1234567890123456789',release='DR3')
        # 16 arcsec motion makes an unpropagated 2 arcsec match impossible.
        a=(target['ra']-16/3600)%360
        rows=[dict(kind='stream',catalogue_id='fixture',group_key='fixture:a',gaia_source_id=None,identifier_family='',
            original_star_name=str(i),ra=a+i*.1/3600,dec=0.,ref_epoch=2000.) for i in [0,1]]
        cat=dict(members=pd.DataFrame(rows),groups=pd.DataFrame([dict(kind='stream',catalogue_id='fixture',group_key='fixture:a')]))
        hit=lookup_coordinates(target,2,catalogue=cat)
        self.assertEqual(len(hit),2);self.assertTrue(hit.identity_status.eq('coordinate_ambiguous').all())
        cat['members']['gaia_source_id']='999999999999999999';cat['members']['identifier_family']='EDR3_DR3'
        self.assertTrue(lookup_coordinates(target,2,identities={'EDR3_DR3':target['source_id']},catalogue=cat).empty)
    def test_unknown_epoch_stays_candidate(self):
        t=dict(ra=10.,dec=20.,source_id='1234567890123456789',release='DR3')
        row=dict(kind='stream',catalogue_id='a',group_key='a',gaia_source_id=None,identifier_family='',original_star_name='x',ra=10.,dec=20.,ref_epoch=None)
        cat=dict(members=pd.DataFrame([row]),groups=pd.DataFrame([dict(kind='stream',catalogue_id='a',group_key='a')]))
        h=lookup_coordinates(t,catalogue=cat);self.assertEqual(h.identity_match_method.iloc[0],'raw_coordinate_epoch_unverified')
    def test_names_and_all_registry_rows_not_just_few_examples(self):
        summary=pd.read_csv(DATA/'all_streams.csv');self.assertEqual(len(summary),147);self.assertEqual(summary.stream_name.nunique(),147)
        cat=members();s=cat['members'][cat['members'].kind.eq('stream')]
        self.assertFalse(s.canonical_stream.eq('Sgr core').any());self.assertFalse(s.canonical_stream.eq('Wukong').any())
        self.assertTrue(s[s.catalogue_id.eq('gs_ibata2021')].canonical_stream.str.startswith('original_Stream_').all())
        y=s[s.catalogue_id.eq('new_Yuan2025C19')];self.assertEqual(y.membership_status.eq('member').sum(),23)
    def test_literature_crosslink_independent_of_track_prefilter(self):
        hit=pd.DataFrame([dict(kind='stream',canonical_stream='GD-1',membership_status='candidate')])
        self.assertEqual(len(literature_for_track(hit,{'stream_id':'GD-1'})),1)
        self.assertEqual(len(literature_for_track(hit,{'stream_id':'different'})),0)


class ServiceTests(unittest.TestCase):
    def result(self):
        cat=load_catalogue();t=cat['tracks'][0];nodes_here=load_nodes(t['nodes_file']);i=0
        target=dict(ra=float(nodes_here['ra'][i]),dec=float(nodes_here['dec'][i]),source_id='1234567890123456789',release='DR3')
        f=pd.DataFrame(dict(sample_id=np.arange(10000),ra=target['ra'],dec=target['dec'],distance=10.,pmra=0.,pmdec=0.,rv=10.))
        return dict(persistent=False,run_id='synthetic-stream-test',config=dict(target=target,branches=[dict(key='custom')],final_rv=dict(value=10,error=1)),samples={'custom':f})
    def test_no_writes_unchanged_rows_cache_and_configuration_invalidation(self):
        result=self.result();f=result['samples']['custom'].copy()
        with patch.object(Path,'write_bytes',side_effect=AssertionError('disk write')),patch('numpy.random.default_rng',side_effect=AssertionError('new draw')):
            a=evaluate_result(result);b=evaluate_result(result)
        self.assertIs(a,b);pd.testing.assert_frame_equal(f,result['samples']['custom'])
        self.assertNotEqual(input_signature(result,'adaptive'),input_signature(result,'extended'))
        result['samples']['custom'].loc[0,'rv']=20
        self.assertNotEqual(a['input_signature'],input_signature(result,'adaptive'))
        signature=input_signature(result,'adaptive');result['samples']['custom'].loc[0,'ra']+=.01
        self.assertNotEqual(signature,input_signature(result,'adaptive'))
    def test_saved_roundtrip_and_existing_zip(self):
        result=self.result()
        with tempfile.TemporaryDirectory(dir=RUNTIME) as tmp:
            result.update(persistent=True,path=Path(tmp));out=evaluate_result(result);result.pop('stream_tracks')
            root = Path(tmp)/'stream_tracks'/out['evaluation_id']
            details_path = root/'details.json'
            legacy = json.loads(details_path.read_text())
            residual = legacy['branches'][0]['details'][0]['dimensions']['rv']['residual']
            residual['error_lo'] = residual.pop('error_minus')
            residual['error_hi'] = residual.pop('error_plus')
            legacy_text = json.dumps(legacy)
            details_path.write_text(legacy_text)
            restored=restore_evaluation(result);self.assertEqual(restored['evaluation_id'],out['evaluation_id'])
            self.assertIn('rv_delta_error_minus',summary_frame(restored).columns)
            self.assertIn('rv_delta_error_plus',pd.read_csv(root/'summary.csv').columns)
            self.assertEqual(details_path.read_text(),legacy_text)
        from tests.test_memory_results import synthetic_result
        from sdw.memory_exports import bundle
        r=synthetic_result();evaluate_result(r)
        z=zipfile.ZipFile(io.BytesIO(bundle(r)));self.assertIn('stream_tracks/latest.json',z.namelist());self.assertIn('summary_all.csv',z.namelist())


if __name__=='__main__':unittest.main()
