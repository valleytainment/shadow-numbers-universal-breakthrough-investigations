import unittest
import math
from experiments.abc_scan import scan, radicals

class ResearchTests(unittest.TestCase):
    def test_baseline(self):
        data=scan(1000,10)
        self.assertEqual(data['count'],152096)
        self.assertEqual((data['top'][0]['a'],data['top'][0]['b'],data['top'][0]['c']),(3,125,128))
    def test_totient(self):
        for n in (2,3,10,50):
            self.assertEqual(scan(n,1)['count'],1+sum(sum(math.gcd(a,c)==1 for a in range(1,c))//2 for c in range(3,n+1)))
    def test_radicals(self):
        self.assertEqual(radicals(12)[12],6)
    def test_defect(self):
        for a in range(1,20):
            for b in range(1,20):
                d=[1-int(i<a)-int(i<b) for i in range(a+b)]
                prod=[0]*(a+b-1)
                for i in range(a):
                    for j in range(b):prod[i+j]+=1
                self.assertEqual(d,[-prod[0]]+[prod[i-1]-prod[i] for i in range(1,len(prod))]+[prod[-1]])
                self.assertEqual(sum(i*v for i,v in enumerate(d)),a*b)
                self.assertEqual(sum(d),0)
