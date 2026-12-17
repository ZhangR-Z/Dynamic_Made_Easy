"""Frozen 1.2.1 audit arrays, bounded cache; no galstreams initialization."""
import json
from functools import lru_cache
from pathlib import Path
import numpy as np

DATA=Path(__file__).resolve().parents[2]/'reference_data/streams'
MODES={'adaptive':'默认自适应','fixed1':'固定 1°','fixed2':'固定 2°','extended':'扩展搜索 5°'}
POSSIBLE_NAME_LINKS={'M3-Svol':('Svol',),'M68':('M68-Fjorm',),'NGC3201':('NGC3201-Gjoll',),
                     'OmegaCen-Fimbulthul':('Fimbulthul',)}


@lru_cache(maxsize=1)
def load_catalogue():
    return json.loads((DATA/'tracks.json').read_text(encoding='utf-8'))


@lru_cache(maxsize=16)
def load_nodes(filename):
    path=(DATA/filename).resolve()
    if not path.is_relative_to(DATA.resolve()):raise ValueError('Invalid stream data path')
    with np.load(path,allow_pickle=False) as archive:
        values={k:archive[k] for k in archive.files}
    for v in values.values():v.flags.writeable=False
    return values


def search_width(track,mode='adaptive'):
    if mode not in MODES:raise ValueError('Unknown search mode')
    if mode!='adaptive':return {'fixed1':1.,'fixed2':2.,'extended':5.}[mode]
    width=track.get('sky_width',{})
    return max(.5,3*width['sigma_deg']) if width.get('reliable_residual_std') else 2.
