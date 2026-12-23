import unittest
import numpy as np
import pandas as pd
try:
    from metrics import aggregate_days, aggregate_people, validate_minutes
    IMPLEMENTED = True
except ImportError:
    IMPLEMENTED = False

class MetricsTests(unittest.TestCase):
    def setUp(self):
        self.assertTrue(IMPLEMENTED, 'metric aggregation implementation is missing')

    def fixture(self):
        rows=[]
        for day,n,val in [(1,1200,1.0),(2,1440,2.0),(3,1200,3.0),(4,1200,4.0),(5,1199,100.0)]:
            for minute in range(n):
                rows.append(('G',1,day,minute,val,True,0,'1'))
        return pd.DataFrame(rows, columns=['cycle','SEQN','day_calculated','minute_of_day','PAXMTSM','is_valid_minute','PAXQFM','PAXPREDM'])

    def qc(self):
        return pd.DataFrame([('G',1,d,n,n>=1200) for d,n in [(1,1200),(2,1440),(3,1200),(4,1200),(5,1199)]],columns=['cycle','SEQN','protocol_day','valid_minutes','valid_day_primary'])

    def test_boundary_day_exclusion_and_equal_day_weight(self):
        d=aggregate_days(self.fixture(),self.qc()); p=aggregate_people(d)
        self.assertEqual(len(d),4)
        self.assertAlmostEqual(p.iloc[0].daily_mims,3120.0)
        self.assertAlmostEqual(p.iloc[0].daily_std1440,3600.0)
        self.assertAlmostEqual(p.iloc[0].peak60_mims,2.5)

    def test_top60_is_not_contiguous_or_max(self):
        x=self.fixture(); idx=(x.day_calculated==1)&(x.minute_of_day%20==0); x.loc[idx,'PAXMTSM']=100.0
        d=aggregate_days(x,self.qc()); self.assertEqual(d.iloc[0].peak60_mims,100.0)

    def test_duplicate_minute_is_rejected(self):
        x=self.fixture(); x=pd.concat([x,x.iloc[[0]]])
        with self.assertRaises(ValueError): validate_minutes(x)

    def test_valid_flag_recomputed_not_trusted(self):
        x=self.fixture(); x.loc[0,'PAXQFM']=1
        with self.assertRaises(ValueError): validate_minutes(x)

    def test_sleep_valid_invalid_and_negative(self):
        x=self.fixture(); x.loc[0,'PAXPREDM']='2'; validate_minutes(x)
        x.loc[0,'PAXMTSM']=-1
        with self.assertRaises(ValueError): validate_minutes(x)

    def test_qc_count_mismatch_is_rejected(self):
        q=self.qc(); q.loc[0,'valid_minutes']=1201
        with self.assertRaises(ValueError): aggregate_days(self.fixture(),q)

    def test_less_than_four_days_is_rejected(self):
        d=aggregate_days(self.fixture(),self.qc())
        with self.assertRaises(ValueError): aggregate_people(d.iloc[:3])

    def test_correctly_flagged_invalid_minute_is_excluded(self):
        x=self.fixture(); bad=x.iloc[[0]].copy(); bad['minute_of_day']=1300;bad['PAXMTSM']=99999;bad['PAXQFM']=1;bad['is_valid_minute']=False
        x=pd.concat([x,bad],ignore_index=True);d=aggregate_days(x,self.qc())
        self.assertEqual(d.iloc[0].daily_mims,1200.0);self.assertEqual(d.iloc[0].peak60_mims,1.0)

    def test_same_seqn_different_cycle_kept_separate(self):
        x=self.fixture();q=self.qc();h=x.copy();h['cycle']='H';h['PAXMTSM']*=2;qh=q.copy();qh['cycle']='H'
        p=aggregate_people(aggregate_days(pd.concat([x,h]),pd.concat([q,qh])))
        self.assertEqual(len(p),2);self.assertEqual(p.iloc[1].daily_mims,6240.0)

    def test_peak_length_uses_parameter_not_hardcode(self):
        x=self.fixture();x.loc[(x.day_calculated==1)&(x.minute_of_day<30),'PAXMTSM']=100.0
        d=aggregate_days(x,self.qc(),minimum_valid_minutes=1200,peak_minutes=30)
        self.assertEqual(d.iloc[0].peak60_mims,100.0)

if __name__=='__main__': unittest.main(verbosity=2)
