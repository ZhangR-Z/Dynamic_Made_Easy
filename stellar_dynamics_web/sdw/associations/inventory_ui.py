"""One on-demand catalogue browser in the existing literature Cross-match UI."""
from functools import lru_cache
import json

import pandas as pd
import streamlit as st

from .inventory import INVENTORY, lightweight_members


@lru_cache(maxsize=1)
def _tables(signature):
    return {name: pd.read_csv(INVENTORY/name, keep_default_na=False)
            for name in ('catalogue_inventory.csv', 'group_inventory.csv', 'stream_source_inventory.csv')}


def inventory_panel(status, prefix):
    with st.expander('DTG／星流成员目录与收录清单'):
        st.caption('统计的是逐篇文献的分类关系；不同论文、分组方案及 member／candidate 等原始身份分别保留。')
        if not (INVENTORY/'manifest.json').is_file():
            st.info('成员清单尚未生成；成员查询本身仍可使用。')
            return
        if st.button('查看 DTG／星流成员目录', key=prefix+'inventory_open'):
            st.session_state[prefix+'inventory_visible'] = True
        if not st.session_state.get(prefix+'inventory_visible'):
            return
        manifest_path = INVENTORY/'manifest.json'
        meta = json.loads(manifest_path.read_text())
        signature = tuple((name, (INVENTORY/name).stat().st_mtime_ns, (INVENTORY/name).stat().st_size)
            for name in ('manifest.json', 'catalogue_inventory.csv', 'group_inventory.csv', 'stream_source_inventory.csv'))
        tables = _tables(signature)
        current = meta['catalogue_version'] == status.get('version')
        if not current:
            st.warning('清单快照与当前查询目录版本不同，请重新运行 organize_membership_catalogues.py；下方仅展示旧清单。')
        kind = st.selectbox('成员目录类别', ['dtg', 'stream'], format_func={'dtg':'DTG', 'stream':'Stellar Streams'}.get,
                            key=prefix+'inventory_kind')
        papers = tables['catalogue_inventory.csv']
        papers = papers[papers.kind.eq(kind)]
        labels = papers.set_index('catalogue_id').reference.to_dict()
        paper = st.selectbox('目录文献', ['全部', *papers.catalogue_id.tolist()], key=prefix+'inventory_paper',
            format_func=lambda k: k if k=='全部' else f'{labels[k]} · {k}')
        chosen = papers if paper=='全部' else papers[papers.catalogue_id.eq(paper)]
        columns = ['catalogue_id','reference','relations','registered_groups','groups_with_relations','member','candidate',
                   'detection_candidate','non_member','unclassified','status_not_provided','with_gaia_id','id_release_unknown',
                   'coordinate_epoch_unknown','coverage','reference_url']
        st.dataframe(chosen[columns], use_container_width=True, hide_index=True,
                     column_config={'reference_url':st.column_config.LinkColumn('原文', display_text='打开')})
        st.caption('DTG 的 status_not_provided 保留原论文分组性质 membership_role，不自动标成已确认成员。Gaia ID 未知发布版本时不作精确跨版本匹配。')
        view = st.selectbox('附属清单', ['团块／星流及分组方案', '逐原始星表及待处理原因'] if kind=='stream' else ['团块／星流及分组方案'],
                            key=prefix+'inventory_table')
        frame = tables['group_inventory.csv'] if view=='团块／星流及分组方案' else tables['stream_source_inventory.csv']
        frame = frame[frame.kind.eq(kind)] if 'kind' in frame else frame
        key = 'catalogue_id' if 'group_key' in frame else 'paper_id'
        if paper!='全部':frame = frame[frame[key].eq(paper)]
        st.dataframe(frame, use_container_width=True, hide_index=True)
        st.download_button('下载当前文献清单 CSV', chosen.to_csv(index=False).encode('utf-8-sig'),
            file_name=f'{kind}_catalogues.csv', key=prefix+'inventory_csv')
        if st.button('查看成员记录（最多预览 300 条）', disabled=not current, key=prefix+'inventory_preview'):
            from .catalogue import load_catalogue
            cat = load_catalogue(); members = cat['members']
            selected = members[members.kind.eq(kind) & (members.catalogue_id.eq(paper) if paper!='全部' else True)]
            st.session_state[prefix+'inventory_rows'] = (kind, paper, status['version'], lightweight_members(selected.head(300)))
        preview = st.session_state.get(prefix+'inventory_rows')
        if current and preview and preview[:3]==(kind, paper, status['version']):
            st.dataframe(preview[3], use_container_width=True, hide_index=True)
        if st.button('准备成员 Parquet 下载', disabled=not current or not chosen.relations.sum(), key=prefix+'inventory_prepare'):
            from ..memory_exports import parquet_bytes
            if paper=='全部':
                data = (INVENTORY/f'{kind}_members.parquet').read_bytes()
            else:
                from .catalogue import load_catalogue
                members = load_catalogue()['members']
                data = parquet_bytes(lightweight_members(members[members.kind.eq(kind) & members.catalogue_id.eq(paper)]))
            st.session_state[prefix+'inventory_download'] = (kind, paper, status['version'], data)
        export = st.session_state.get(prefix+'inventory_download')
        if current and export and export[:3]==(kind, paper, status['version']):
            st.download_button('下载成员 Parquet', export[3], file_name=f'{kind}_{paper}_members.parquet', key=prefix+'inventory_parquet')
        st.caption('Parquet 保留 source ID 字符串及缺失值；通过 group_key 连接分组清单查看论文、原始表和 substructure。查看与下载不触发查询或 MC。')
