import itertools
import random
import unittest
from fractions import Fraction as F
from bounds import best_single_reference,mix_weights,raw_bounds,reference_band


class Bounds(unittest.TestCase):
    def test_example(self):
        e=[(1,".9"),(5,"2/3")]
        a=[(0,418,422)]
        for refs,floor in [(a,F(10,3)),(a+[(1,"419.5","420.5")],F(11,3)),
                           (a+[(5,"419.5","420.5")],F(29,6))]:
            lo,_=raw_bounds(e,("449.5","450.5"),("431.5","432.5"),refs,1,(415,425))
            self.assertEqual(lo,floor)
        self.assertEqual(best_single_reference(e),5)

    def test_constant_and_no_exchange(self):
        e=[(1,".9"),(5,"2/3")]
        self.assertEqual(raw_bounds(e,(450,450),(432,432),[(0,420,420)],0,(400,440)),(6,6))
        self.assertEqual(raw_bounds([],(450,450),(432,432),[],0,(0,999)),(18,18))
        self.assertIsNone(best_single_reference([]))

    def test_incompatible(self):
        with self.assertRaises(ValueError):
            reference_band([(0,4,5),(2,0,1)],1,(0,10))

    def test_small_grid_extrema_independently(self):
        e=[(1,".5"),(2,".5")]
        R,w=mix_weights(e)
        band=reference_band([(0,2,3),(3,2,4)],1,(0,5))
        vals=[]
        for row in itertools.product(range(6),repeat=4):
            if 2<=row[0]<=3 and 2<=row[3]<=4 and all(abs(a-b)<=1 for a,b in zip(row,row[1:])):
                vals.append(sum(v*row[t] for t,v in [(int(t),v) for t,v in w]))
        self.assertEqual(min(vals),sum(v*band(t)[0] for t,v in w))
        self.assertEqual(max(vals),sum(v*band(t)[1] for t,v in w))

    def test_telescope_and_median(self):
        rng=random.Random(94)
        for _ in range(250):
            n=rng.randint(1,10)
            events=[(i,F(rng.randint(1,9),10)) for i in range(n)]
            ambient=[rng.randint(410,430) for i in range(n)]
            end=F(450)
            for (_,r),b in zip(events,ambient):
                end=r*end+(1-r)*b
            R,w=mix_weights(events)
            self.assertEqual(sum(v for t,v in w),1-R)
            self.assertEqual(R*450+sum(v*b for (t,v),b in zip(w,ambient)),end)
            m=best_single_reference(events)
            loss=lambda a:sum(v*abs(t-a) for t,v in w)
            self.assertEqual(loss(m),min(loss(t) for t,v in w))


if __name__=="__main__":
    unittest.main()
