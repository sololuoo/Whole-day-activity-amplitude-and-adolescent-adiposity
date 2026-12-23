import unittest,numpy as np
from itertools import combinations
from shape_metrics import lmom,split_days,wcorr,residual
import pandas as pd
class Tests(unittest.TestCase):
 def test_reference(self):
  s,k=lmom([0,1,2,3]);self.assertAlmostEqual(s,5/6);self.assertAlmostEqual(k,0)
 def test_affine(self):
  a=np.arange(1200,dtype=float)**2;s,k=lmom(a);s2,k2=lmom(2*a+10);self.assertAlmostEqual(s2,2*s);self.assertAlmostEqual(k2,k)
 def test_degenerate(self):
  with self.assertRaises(ValueError):lmom([1,1,1])
 def test_splits(self):
  rng=np.random.default_rng(1)
  for n in range(4,8):
   g=pd.DataFrame({'weekend':[True,True]+[False]*(n-2)});A,B=split_days(g,rng);self.assertEqual(len(A),n//2);self.assertEqual(len(B),n//2);self.assertFalse(set(A)&set(B));self.assertLessEqual(abs(g.iloc[A].weekend.sum()-g.iloc[B].weekend.sum()),1)
 def test_pwm_against_order_statistic_subsamples(self):
  a=np.array([0.,0.,1.,3.,9.,27.]);s,k=lmom(a)
  l2=np.mean([abs(b-a) for a,b in combinations(a,2)])/2
  l3=np.mean([(c-2*b+a)/3 for a,b,c in combinations(a,3)])
  self.assertAlmostEqual(s,l2);self.assertAlmostEqual(k,l3/l2)
 def test_all_weekend_counts_and_odd_drop(self):
  rng=np.random.default_rng(20261007)
  for n in range(4,8):
   for weekends in range(n+1):
    g=pd.DataFrame({'weekend':[True]*weekends+[False]*(n-weekends)})
    for _ in range(20):
     A,B=split_days(g,rng)
     self.assertEqual(len(A),n//2);self.assertEqual(len(B),n//2)
     self.assertEqual(len(set(A)|set(B)),n-n%2)
     self.assertFalse(set(A)&set(B))
     self.assertLessEqual(abs(g.iloc[A].weekend.sum()-g.iloc[B].weekend.sum()),1)
 def test_daily_mean_is_not_pooled_minutes(self):
  days=[np.array([0.,1.,2.,3.]),np.array([0.,0.,0.,0.,0.,30.])]
  equal_day=np.mean([lmom(a) for a in days],axis=0)
  pooled=np.asarray(lmom(np.concatenate(days)))
  self.assertFalse(np.allclose(equal_day,pooled))
 def test_weighted_projection_and_weight_scaling(self):
  X=np.array([[0.,1.],[1.,0.],[2.,2.],[3.,1.],[4.,4.]])
  y=np.array([1.,4.,3.,8.,6.]);w=np.array([1.,2.,3.,4.,5.])
  r=residual(y,X,w)
  self.assertAlmostEqual(np.sum(w*r),0,places=10)
  self.assertTrue(np.allclose(X.T@(w*r),0,atol=1e-10))
  self.assertTrue(np.allclose(r,residual(y,X,10*w)))
  self.assertAlmostEqual(wcorr(y,r,w),wcorr(y,r,10*w))
 def test_invalid_correlations_fail(self):
  with self.assertRaises(ValueError):wcorr(np.ones(4),np.arange(4.),np.ones(4))
  with self.assertRaises(ValueError):wcorr(np.arange(4.),np.arange(4.),np.array([1.,1.,-1.,1.]))
if __name__=='__main__':unittest.main()
