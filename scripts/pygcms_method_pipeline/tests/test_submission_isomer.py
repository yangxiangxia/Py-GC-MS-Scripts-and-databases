import unittest,sys
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'lib/02_annotation'))
from isomer_resolution import decide,separated

class IsomerReview(unittest.TestCase):
    def test_two_ion_valley(self):
        a=np.zeros(60);a[[10,30]]=100
        self.assertTrue(separated([a,a],10,30))
        b=a.copy();b[11:30]=90
        self.assertFalse(separated([a,b],10,30))
        self.assertFalse(separated([a,a],10,10))

    def test_late_only_position(self):
        scans={'g':{'s':[6,31],'t':[9,34],'u':[35]},'marker':{'s':[51],'t':[54],'u':[55]}}
        passed={'g':{'s':True,'t':True,'u':False}}
        self.assertEqual(decide('g',scans,passed,2)[1]['u'],(1,))
        self.assertFalse(decide('g',scans,passed,3)[1])
        scans['g']['t']=[10,60]
        self.assertEqual(decide('g',scans,passed,2)[0],'inconsistent_peak_spacing')

    def test_unresolved(self):
        scans={'x':{'s':[1,25],'t':[3,27],'u':[14]},'marker':{'s':[40],'t':[42],'u':[41]}}
        passed={'x':{'s':True,'t':True,'u':False}}
        self.assertEqual(decide('x',scans,passed,2)[0],'unresolved_missing_position')
        self.assertFalse(decide('x',{'x':{'s':[10],'t':[35]}},{},2)[1])
