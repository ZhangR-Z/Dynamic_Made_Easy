from pathlib import Path
import sys
import unittest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from sdw.rv import record,selection_candidates,adopt_rv


class RVSelectionTests(unittest.TestCase):
    def test_gaia_summary_default_is_stable_across_source_order(self):
        gaia=record('Gaia','DR4','1','main',10,1,kind='combined')
        epoch=record('Gaia','DR4','1','epoch:1',11,2)
        lamost=record('LAMOST','DR12','2','visit',12,3)
        for rows in [[lamost,epoch,gaia],[epoch,gaia,lamost],[gaia,lamost,epoch]]:
            self.assertEqual([r['record_id'] for r in selection_candidates(rows)],
                             [gaia['record_id'],epoch['record_id'],lamost['record_id']])
    def test_default_does_not_choose_invalid_or_unconfirmed_gaia(self):
        good=record('LAMOST','DR12','2','visit',12,3)
        bad=[record('Gaia','DR4','1','main',10,None,kind='combined'),
             record('Gaia','DR4','1','bad',10,1,quality_ok=False),
             record('Gaia','DR4','1','unconfirmed',10,1,confirmed=False),
             record('Gaia','DR4','1','double',10,1,component='primary')]
        self.assertEqual([r['record_id'] for r in selection_candidates(bad+[good,good])],[good['record_id']])
    def test_single_value_has_no_mean_weighting(self):
        r=record('Gaia','DR4','1','main',10,1,kind='combined')
        final=adopt_rv([r],'single',[r['record_id']])
        self.assertIsNone(final['weighting'])
        self.assertEqual(final['value'],10.)


if __name__=='__main__':unittest.main()
