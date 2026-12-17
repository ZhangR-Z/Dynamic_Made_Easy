"""Explicit cached residual evaluation, persistence and existing-run exports."""
import json,hashlib
import pandas as pd
from ..common import fingerprint,dumps,normalize_asymmetric_errors,utcnow
from ..paths import inside_app
from .engine import candidate_tracks,compare_candidate,physical_differences,PHYSICAL_LIMITS
from .catalogue import load_catalogue
from . import VERSION


def sample_digest(frame):
    columns=[k for k in ('sample_id','ra','dec','distance','pmra','pmdec','rv') if k in frame]
    return hashlib.sha256(pd.util.hash_pandas_object(frame[columns],index=False).values.tobytes()).hexdigest()


def input_signature(result,mode):
    config=result['config']
    return fingerprint(dict(version=VERSION,mode=mode,target=config['target'],distances=config.get('branches'),rv=config.get('final_rv'),
        rows={k:sample_digest(v) for k,v in result['samples'].items()},catalogue=load_catalogue()['content_version']))


def evaluate_result(result,mode='adaptive'):
    if not result.get('samples'):raise ValueError('请先计算或加载联合 MC 观测样本')
    signature=input_signature(result,mode)
    if result.get('stream_tracks',{}).get('input_signature')==signature:return restore_evaluation(result)
    config=result['config'];target=config['target'];candidates=candidate_tracks(target,mode);distances={b['key']:b for b in config['branches']}
    branches=[]
    for key,frame in result['samples'].items():
        if not len(frame):raise ValueError('MC 样本不能为空')
        if not isinstance(target.get('source_id'),str):raise ValueError('Gaia source ID 必须是精确字符串')
        if 'source_id' in frame and (not frame.source_id.map(lambda x:isinstance(x,str)).all() or not frame.source_id.eq(target['source_id']).all()):
            raise ValueError('MC source_id 不对应当前目标或不是精确字符串')
        before=sample_digest(frame)
        if key in result.get('inputs',{}):
            original=result['inputs'][key]
            common=[c for c in ('sample_id','ra','dec','distance','pmra','pmdec','rv') if c in frame and c in original]
            if sample_digest(frame[common])!=sample_digest(original[common]):raise ValueError('已保存 MC 输入与输出的观测行不一致')
        details=[compare_candidate(target,frame,c,distance=distances.get(key),final_rv=config.get('final_rv')) for c in candidates]
        if sample_digest(frame)!=before:raise RuntimeError('轨迹比较修改了 MC 观测样本')
        branches.append(dict(distance_source=key,n_samples=len(frame),mc_sha256=before,details=details))
    out=dict(evaluation_id=signature,input_signature=signature,created_at=utcnow(),mode=mode,target=target,branches=branches,
        catalogue_version=load_catalogue()['content_version'],version=VERSION,
        physical_limits=PHYSICAL_LIMITS.copy(),
        source_counts={k:v for k,v in load_catalogue().items() if k not in ('tracks','source_hashes')},
        interpretation='Track consistency residuals; not a membership probability; no velocity dispersion or joint score',
        conventions='All Cartesian positions/velocities heliocentric ICRS; original MC unchanged; one spherical nearest position per track')
    if result.get('persistent',True):
        root=inside_app(result['path']/'stream_tracks'/signature);root.mkdir(parents=True,exist_ok=True)
        for name,data in evaluation_files(out):(root/name).write_bytes(data)
        (root.parent/'latest.json').write_text(dumps(dict(evaluation_id=signature)))
    result['stream_tracks']=out
    return out


def restore_evaluation(result):
    value=result.get('stream_tracks')
    if not value:
        if not result.get('persistent',True):return None
        root=result['path']/'stream_tracks';pointer=root/'latest.json'
        if not pointer.is_file():return None
        eid=json.loads(pointer.read_text())['evaluation_id']
        if len(eid)!=64 or any(c not in '0123456789abcdef' for c in eid):raise ValueError('无效轨迹结果索引')
        value=json.loads((root/eid/'details.json').read_text())
    # Keep historical mode and metadata visible; caller marks settings stale.
    value = normalize_asymmetric_errors(value)
    result['stream_tracks']=value;return value


def summary_frame(evaluation):
    evaluation = normalize_asymmetric_errors(evaluation)
    rows=[]
    for branch in evaluation['branches']:
        for d in branch['details']:
            t=d['track'];row=dict(distance_source=branch['distance_source'],source_id=evaluation['target']['source_id'],
                gaia_release=evaluation['target'].get('release'),stream=t['stream_id'],track=t['track_id'],default_on=t['default_on'],
                angular_offset_deg=d['nearest']['angular_offset_deg'],search_width_deg=d['search_width_deg'],
                local_ra=d['nearest']['ra'],local_dec=d['nearest']['dec'],reference=t['reference'].get('adsurl') or t['reference'].get('doi'))
            row['distance_relative_pct'] = physical_differences(d)['distance_relative_pct']
            for key,info in d['dimensions'].items():
                for q,v in info['residual'].items():row[key+'_delta_'+q]=v
                row[key+'_Z']=info['Z'];row[key+'_track']=info['track_value'];row[key+'_status']=info['status']
            for key,info in d['three_dimensional'].items():
                for q,v in info.items():row[key+'_'+q]=v
            rows.append(row)
    return pd.DataFrame(rows)


def evaluation_files(evaluation):
    yield 'details.json',dumps(normalize_asymmetric_errors(evaluation)).encode('utf-8')
    yield 'summary.csv',summary_frame(evaluation).to_csv(index=False).encode('utf-8-sig')


def evaluation_zip(evaluation):
    from ..memory_exports import zip_files
    return zip_files(evaluation_files(evaluation))


def literature_for_track(matches,track):
    """Display association only. Never change the track prefilter or a score."""
    if matches is None or matches.empty:return pd.DataFrame()
    m=matches[matches.kind.eq('stream')]
    column='canonical_stream' if 'canonical_stream' in m else 'display_name'
    from .catalogue import POSSIBLE_NAME_LINKS
    exact=m[m[column].eq(track['stream_id'])].copy()
    exact['name_link_status']='same_canonical_name'
    extra=m[m[column].isin(POSSIBLE_NAME_LINKS.get(track['stream_id'],()))].copy()
    extra['name_link_status']='possible_alias_or_progenitor_association; not a merged membership assignment'
    return pd.concat([exact,extra],ignore_index=True)
