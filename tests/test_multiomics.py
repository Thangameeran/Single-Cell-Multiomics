import sys
import unittest
from pathlib import Path
import tempfile
import numpy as np
import pandas as pd
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
from multiomics import aggregate, log_cpm, paired_concordance, read_counts, pca_scores

class MultiomicsTests(unittest.TestCase):
    def setUp(self):
        self.counts=pd.DataFrame({'g1':[1,2,5,3],'g2':[3,4,1,2]},index=['c1','c2','c3','c4'])
        self.meta=pd.DataFrame({'cell_id':['c4','c1','c3','c2'],'sample_id':['s2','s1','s2','s1'],'group':['B','A','B','A']})
    def test_aggregation(self):
        pb,meta=aggregate(self.counts,self.meta)
        np.testing.assert_array_equal(pb.loc['s1'],[3,7])
        self.assertEqual(meta.loc['s1','n_cells'],2)
        self.assertEqual(pb.values.sum(),self.counts.values.sum())
    def test_metadata_mismatch(self):
        with self.assertRaises(ValueError): aggregate(self.counts,self.meta.iloc[:-1])
    def test_conflicting_group(self):
        self.meta.loc[self.meta.cell_id=='c2','group']='B'
        with self.assertRaises(ValueError): aggregate(self.counts,self.meta)
    def test_log_cpm(self):
        np.testing.assert_allclose(np.expm1(log_cpm(self.counts)).sum(axis=1),1e6)
    def test_pca(self):
        scores,ratio=pca_scores(log_cpm(self.counts))
        self.assertEqual(scores.shape,(4,2))
        self.assertTrue(np.isfinite(ratio).all())
    def test_paired_reordering(self):
        a=pd.DataFrame({'x':[0,1,4,9]},index=['a','b','c','d'])
        rho,pairs=paired_concordance(a,a.iloc[::-1]*2)
        self.assertAlmostEqual(rho,1)
        self.assertEqual(len(pairs),6)
    def test_paired_mismatch(self):
        with self.assertRaises(ValueError): paired_concordance(self.counts,self.counts.iloc[:-1])
    def test_invalid_counts(self):
        with tempfile.TemporaryDirectory() as d:
            path=Path(d)/'counts.csv'
            path.write_text('cell_id,g1,g2\nc1,1,-2\n')
            with self.assertRaises(ValueError): read_counts(path,'cell_id')
            path.write_text('cell_id,g1,g2\nc1,0,0\n')
            with self.assertRaises(ValueError): read_counts(path,'cell_id')

if __name__=='__main__': unittest.main()
