"""Controller regression tests with synthetic dyadics in isolated Windows processes."""
import os
import sys
import time
import unittest
from pathlib import Path
from unittest.mock import patch
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'performance'))
import cutoff

def fixture_worker(conn,ident,plan,mode,checkpoint_fn=None):
    conn.send(('ready',os.getpid()));start=conn.recv()
    time.sleep(max(0,(start-time.perf_counter_ns())/1e9))
    if mode=='two reports':
        conn.send_bytes(cutoff.HEADER.pack(1,32,1,0)+bytes([3]))
        conn.send_bytes(cutoff.HEADER.pack(2,32,2,-3)+bytes([25]))
    # This later publication must never affect the result.
    time.sleep(.5)
    conn.send_bytes(cutoff.HEADER.pack(3,32,3,0)+bytes([17]))

@unittest.skipUnless(os.name=='nt','Tests exercise Windows process termination')
class CutoffTests(unittest.TestCase):
    def run_fixture(self,mode):
        config=dict(backend='test',workers=1,implementation='controller fixture')
        with patch.object(cutoff,'worker',fixture_worker):
            return cutoff.timed('fixture',config,mode,budget_ns=150_000_000)

    def test_last_complete_report(self):
        r=self.run_fixture('two reports')
        self.assertEqual(r['checkpoint_count'],2)
        self.assertEqual(r['value_dyadic'],{'mantissa':'25','exponent':-3})
        self.assertEqual(r['matching_digits'],1)
        self.assertLessEqual(r['last_report_ns'],r['budget_ns'])
        self.assertGreaterEqual(r['kill_requested_ns'],r['budget_ns'])

    def test_unpublished_computation(self):
        r=self.run_fixture('no report')
        self.assertEqual((r['status'],r['matching_digits'],r['last_report_ns']),('no checkpoint',0,None))
        self.assertEqual(r['observed_exit_code'],-15)

if __name__=='__main__':unittest.main()
