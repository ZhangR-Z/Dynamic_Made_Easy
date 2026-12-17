"""Inventory counts describe literature relations, never inferred members."""
import io
import json
from pathlib import Path
import sys
import unittest
from unittest.mock import patch

import pandas as pd
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from sdw.associations.inventory import build_inventory, lightweight_members, INVENTORY, member_flags
from sdw.paths import RUNTIME


def catalogue():
    groups=pd.DataFrame([
        dict(kind='dtg',catalogue_id='DTG1',group_key='d1',reference='DTG paper',reference_url='https://example.org/d1',source_url='table'),
        dict(kind='dtg',catalogue_id='DTG2',group_key='d2',reference='summary only',reference_url='',source_url=''),
        dict(kind='stream',catalogue_id='Stream1',group_key='s1',reference='stream paper',reference_url='https://example.org/s1',source_url='table'),
    ])
    common=dict(original_star_name='A',gaia_source_id='5853498713190525697',gaia_release='DR3',identifier_family='EDR3_DR3',
                source_table='table',source_row='1',ra=0.,dec=0.,ref_epoch=2016.)
    members=pd.DataFrame([
        dict(common,kind='dtg',catalogue_id='DTG1',group_key='d1',membership_role='original',membership_status=pd.NA),
        dict(common,kind='stream',catalogue_id='Stream1',group_key='s1',membership_role='candidate',membership_status='candidate'),
        dict(common,kind='stream',catalogue_id='Stream1',group_key='s1',membership_role='non-member',membership_status='non-member',
             source_row='2',gaia_release='',identifier_family='',ref_epoch=None),
    ])
    return dict(members=members,groups=groups,models=[],profiles={},manifest={})


class InventoryTests(unittest.TestCase):
    def test_empty_papers_and_original_classification_are_retained(self):
        cat=catalogue(); before=cat['members'].copy(deep=True)
        result=build_inventory(cat)
        papers=result['catalogues'].set_index('catalogue_id')
        self.assertEqual(papers.loc['DTG2','relations'],0)
        self.assertEqual(papers.loc['DTG1','status_not_provided'],1)
        self.assertEqual(papers.loc['DTG1','member'],0)
        self.assertEqual(papers.loc['Stream1','candidate'],1)
        self.assertEqual(papers.loc['Stream1','non_member'],1)
        self.assertEqual(papers.loc['Stream1','known_gaia_identity_keys'],1)
        self.assertEqual(len(result['identity_issues']),1)
        self.assertEqual(result['identity_issues'].iloc[0]['issue'],'id_release_unknown')
        pd.testing.assert_frame_equal(cat['members'],before)

    def test_light_export_preserves_records_strings_roles_and_stable_keys(self):
        cat=catalogue(); a=lightweight_members(cat['members']); b=lightweight_members(cat['members'])
        pd.testing.assert_frame_equal(a,b)
        self.assertEqual(len(a),3)
        self.assertEqual(a.gaia_source_id.tolist(),['5853498713190525697']*3)
        self.assertEqual(a.membership_status.iloc[1:].tolist(),['candidate','non-member'])
        self.assertTrue(pd.isna(a.membership_status.iloc[0]))
        stream=io.BytesIO(); a.to_parquet(stream,index=False)
        self.assertEqual(pd.read_parquet(io.BytesIO(stream.getvalue())).gaia_source_id.tolist(),a.gaia_source_id.tolist())
        with self.assertRaisesRegex(ValueError,'Duplicate'):
            lightweight_members(pd.concat([cat['members'],cat['members'].iloc[:1]],ignore_index=True))

    def test_missing_and_invalid_ids_are_not_zero_or_silently_assumed_dr3(self):
        m=catalogue()['members'].copy()
        m['gaia_source_id']=['0',None,'9223372036854775808']
        m.loc[1,['ra','dec']]=None
        flags=member_flags(m)
        self.assertEqual(flags.invalid_gaia_id.tolist(),[1,0,1])
        self.assertEqual(flags.no_id_or_coordinates.tolist(),[0,1,0])

    def test_full_export_counts_and_source_snapshots_agree(self):
        from sdw.associations.catalogue import load_catalogue
        cat=load_catalogue(); meta=json.loads((INVENTORY/'manifest.json').read_text())
        self.assertEqual(meta['catalogue_version'],cat['content_version'])
        papers=pd.read_csv(INVENTORY/'catalogue_inventory.csv')
        groups=pd.read_csv(INVENTORY/'group_inventory.csv')
        self.assertEqual(papers.relations.sum(),len(cat['members']))
        self.assertEqual(groups.relations.sum(),len(cat['members']))
        self.assertEqual(len(groups),len(cat['groups']))
        self.assertEqual(set(groups.group_key),set(cat['groups'].group_key))
        for kind in ('dtg','stream'):
            rows=pd.read_parquet(INVENTORY/f'{kind}_members.parquet',columns=['record_uid','gaia_source_id'])
            self.assertEqual(len(rows),int(cat['members'].kind.eq(kind).sum()))
            self.assertFalse(rows.record_uid.duplicated().any())
            self.assertTrue(rows.gaia_source_id.dropna().map(lambda s:isinstance(s,str)).all())


class InventoryUITests(unittest.TestCase):
    def test_browsing_and_downloading_are_explicit_and_never_query_or_compute(self):
        import streamlit.file_util as file_util
        from streamlit.testing.v1 import AppTest
        from sdw.associations.service import catalogue_status
        file_util.get_streamlit_file_path=lambda *parts:str(RUNTIME.joinpath('streamlit',*parts))
        script="import streamlit as st\nfrom sdw.associations.inventory_ui import inventory_panel\ninventory_panel(st.session_state['status'],'review_')"
        app=AppTest.from_string(script,default_timeout=30);app.session_state['status']=catalogue_status()
        with patch('sdw.associations.service.query_memberships') as query,patch('sdw.storage.start_job') as mc:
            app.run();self.assertFalse(app.exception)
            self.assertEqual(len(app.dataframe),0)
            app.button(key='review_inventory_open').click().run();self.assertFalse(app.exception)
            app.selectbox(key='review_inventory_paper').select('Zepeda2023').run()
            app.button(key='review_inventory_preview').click().run();self.assertFalse(app.exception)
            self.assertLessEqual(len(app.session_state['review_inventory_rows'][3]),300)
            app.button(key='review_inventory_prepare').click().run();self.assertFalse(app.exception)
            frame=pd.read_parquet(io.BytesIO(app.session_state['review_inventory_download'][3]))
            self.assertEqual(set(frame.catalogue_id),{'Zepeda2023'})
            app.selectbox(key='review_inventory_kind').select('stream').run();self.assertFalse(app.exception)
            self.assertFalse(any(x.proto.label=='下载成员 Parquet' for x in app.get('download_button')))
            query.assert_not_called();mc.assert_not_called()


if __name__=='__main__':unittest.main()
