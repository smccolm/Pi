import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import unittest
from engine import *

class AtlasTests(unittest.TestCase):
    def test_unique_ids_and_saved_hypergeometric_profiles(self):
        self.assertEqual(len(ENTRIES),len(CATALOGUE['entries']))
        saved=json.loads((ROOT/'results'/'all_profiles.json').read_text())['rows']
        for r in saved:
            if ENTRIES[r['id']]['kind']=='hyper' and r['steps'] in [1,8]:
                with self.subTest(id=r['id'],steps=r['steps']):
                    actual=run_one(r['id'],r['steps'],r['working_dps'])
                    self.assertEqual(actual['matching_digits'],r['matching_digits'])
                    self.assertEqual(actual['value'],r['value'])
    def test_every_entry_executes_and_improves(self):
        """Compare distant truncations, rather than requiring monotone prefix counts."""
        for ident,e in ENTRIES.items():
            with self.subTest(id=ident):
                kind=e['kind'];params={}
                if kind in ['halfangle','nested']:params={'depth':8}
                if kind=='growing':params={'offset':3}
                a=run_one(ident,1,180,params)
                gain=e.get('asymptotic_digits_per_step')
                count=max(64,math.ceil(35/gain)+20) if gain and gain>0 else 256
                if kind in ['agm','cubic','quartic','nonic','growing']:count=5
                b=run_one(ident,count,180,params,seconds=30)
                self.assertGreater(b['accuracy_score'],a['accuracy_score']+.1)
    def test_new_geometric_series_at_high_precision(self):
        for e in ENTRIES.values():
            if e['family'] not in ['BIN','SAT'] and e['id'] not in ['PI-CLS-008','PI-CLS-009','PI-ITR-005']:continue
            if e['id']=='PI-BIN-002':continue # Algebraic convergence.
            gain=e.get('asymptotic_digits_per_step',.3)
            count=4 if e['kind']=='nonic' else math.ceil(125/gain)+30
            with self.subTest(id=e['id']):self.assertGreaterEqual(run_one(e['id'],count,200,seconds=30)['matching_digits'],100)
    def test_correction_orders(self):
        for order in range(1,6):
            a=run_one(f'PI-ACC-{order:03}',128,100)
            b=run_one(f'PI-ACC-{order:03}',256,100)
            observed=(b['accuracy_score']-a['accuracy_score'])/math.log10(2)
            self.assertAlmostEqual(observed,2*order+1,delta=.01)
    def test_complete_modular_audit_has_no_pending_rows(self):
        data=json.loads((ROOT/'results'/'modular_coverage_audit.json').read_text())
        self.assertEqual(len(data['rows']),168)
        for r in data['rows']:
            self.assertNotIn(r['status'],['candidate','parse failure'])
            if r['status']=='admitted':
                self.assertIn(r['catalogue_id'],ENTRIES)
                if r['ratio']!=-1:self.assertGreaterEqual(r['validation_matching_digits'],110)
    def test_level2_rows_500_digits(self):
        for j in range(1,6):
            with self.subTest(row=j):
                result=run_one(f'PI-HYP-{20+j:03}',200,540)
                self.assertGreaterEqual(result['matching_digits'],500)
    def test_all_original_ramanujan_transcriptions(self):
        for j in range(1,18):
            with self.subTest(eq=j+27):self.assertGreaterEqual(run_one(f'PI-HYP-{j:03}',250,200)['matching_digits'],145)
    def test_reference_agrees_with_independent_agm(self):
        # Different identity and arithmetic path from integer Machin enclosure.
        self.assertGreaterEqual(run_one('PI-ITR-002',12,600)['matching_digits'],570)
    def test_binary_and_recurrence_agree(self):
        for n in [1,2,7,30]:
            a,_=compute('PI-HYP-018',n,500)
            b,_=compute('PI-HYP-018',n,500,backend='binary')
            self.assertLess(abs(a-b),context(510).mpf('1e-490'))
    def test_parallel_agrees(self):
        a=run_one('PI-HYP-018',20,300,backend='parallel',workers=2)
        self.assertGreaterEqual(a['matching_digits'],280)
    def test_quartic_is_two_agm_updates(self):
        for n in [1,2,3]:
            a,_=compute('PI-ITR-004',n,250);b,_=compute('PI-ITR-002',2*n,250)
            self.assertLess(abs(a-b),context(260).mpf('1e-240'))
    def test_growing_depth_bound(self):
        ctx=context(400)
        for offset in [0,3,10]:
            for n in [1,2,4]:
                r=run_one('PI-CMP-002',n,350,{'offset':offset})
                bound=(1+ctx.power(4,1-n)/(2*n+1))*ctx.power(4,-n*(n+offset))
                self.assertLess(ctx.mpf(r['absolute_error_upper']),bound)
    def test_original_1660_preset(self):
        r=run_one('PI-CMP-002',1,1100)
        self.assertEqual(r['absolute_digits'],999)
    def test_precision_exhaustion_is_flagged(self):
        r=run_one('PI-HYP-018',50,60)
        self.assertTrue(r['precision_capped']);self.assertEqual(r['matching_digits'],45)
    def test_bad_scaling_is_detected(self):
        c=context(100);K=c.mpf(10)**50
        bogus=16*K*c.atan(1/(5*K))-4*K*c.atan(1/(239*K))
        self.assertLess(accuracy(bogus,100)['matching_digits'],2)
    def test_brouncker_equals_shifted_leibniz(self):
        for n in [1,2,5,20]:
            a,_=compute('PI-CLS-007',n,150)
            b,_=compute('PI-CLS-001',n+1,150)
            self.assertLess(abs(a-b),context(160).mpf('1e-140'))
    def test_hex(self):
        r=bbp_hex(0,16);self.assertEqual(r['hex'],'243F6A8885A308D3');self.assertTrue(r['verified'])
        self.assertTrue(bbp_hex(1000,16)['verified'])
    def test_invalid_parameters(self):
        for kwargs in [dict(steps=0),dict(dps=20),dict(params={'depth':'oops'}),dict(params={'hacked':1})]:
            with self.assertRaises(ValueError):compute('PI-ARC-010',**dict({'steps':2,'dps':100},**kwargs))

if __name__=='__main__':unittest.main(verbosity=2)
