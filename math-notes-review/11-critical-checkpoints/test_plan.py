"""Acceptance examples and branch accounting in the paper."""
import unittest
from plan import plan


class TestPlan(unittest.TestCase):
    def test_two_seconds_left(self):
        p=plan(10800,12,2,29,133,1260)
        self.assertEqual((p['work_first'],p['required'],p['margin']),(428,1258,2))
        self.assertEqual((p['fixed_required'],p['uncapped_required']),(1386,1106))
        self.assertEqual(p['first_feasible_cap'],29)
        a=plan(**p['after_success'])
        b=plan(**p['after_latest_failure'])
        self.assertEqual((a['required'],a['work_first'],a['margin']),(1246,424,2))
        self.assertEqual((b['required'],b['work_first'],b['margin']),(685,540,2))

    def test_decline(self):
        p=plan(10800,12,2,28,133,1260)
        self.assertEqual((p['decision'],p['margin']),('decline',-17))
        self.assertIsNone(p['first_feasible_cap'])

    def test_finish_and_zero(self):
        p=plan(4,2,1,0,3,7)
        self.assertEqual(plan(**p['after_latest_failure'])['required'],0)
        self.assertEqual(plan(0,1,3,1,50,0)['decision'],'complete')
        with self.assertRaises(ValueError):
            plan(10,1,1,2,0,-1)


if __name__=='__main__':
    unittest.main()
