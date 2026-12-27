import unittest
import tempfile
from pathlib import Path

import numpy as np
from numpy.testing import assert_allclose
from circulation.model import Path3D, Motion, Roller, read_rows, N, LOAD
from circulation.clearance import separation, certify, at_stations
from circulation.guide import fit, CACHE
from circulation.optimize import density, integral_rows
from circulation.bodies import mesh_check, wheel_frame
from circulation.solve import solve, verify, write, restore


class GeometryTests(unittest.TestCase):
    def setUp(self):
        self.r = Roller()
        self.rows = read_rows()
        self.path = Path3D(self.rows["A1"])

    def test_support(self):
        r = self.r
        z = np.array([0., 1., -.8])
        assert_allclose(r.support(z),[2.,5.9,5.9*.8+1.8*.6])
        u = np.array([0.,0.,1.])
        assertAlmost = self.assertAlmostEqual
        for q,expected in [([4.2,0.,0.],.2),([0.,0.,12.],.2)]:
            assertAlmost(separation(np.zeros(3),u,np.array(q),u,r),expected,places=6)
        self.assertLess(separation(np.zeros(3),u,np.zeros(3),-u,r),0.)

    def test_baseline(self):
        for row in at_stations(self.rows,self.r).values():
            self.assertEqual(row,dict(overlap=167,clear=17,unresolved=0))
        bad = Motion(self.path,np.ones(N))
        self.assertFalse(certify(bad,self.r,.1)["ok"])
        self.assertFalse(certify(bad,self.r,.1,bad)["ok"])

    def test_locked_zone_and_seam(self):
        a = self.rows["A1"]
        trial = Path3D(a,.025,.5)
        with np.load(CACHE) as cache:
            c = fit(a,trial,cache['A1'])
        p = Path3D(a,.025,.5,c)
        t = np.linspace(0,LOAD,1500)
        assert_allclose(p.s(t),self.path.s(t),atol=1.e-10)
        self.assertGreater(np.max(abs(p.s(183.5)-self.path.s(183.5))),.01)
        for i in range(3):
            assert_allclose(p.s(0.,i),p.s(N,i,extrapolate=False),atol=1.e-9)
        self.assertLess(np.max(p.speed(np.arange(N*128)/128)),p.vmax+1.e-9)

    def test_integrals_and_inverse(self):
        w = np.full(N,162/N)+.02*np.cos(2*np.pi*np.arange(N)/N)
        m = Motion(self.path,w)
        left = np.array([183.6, .25, 30.,-.15])
        right = left+[1.3,1.1,.2,1.1]
        assert_allclose(integral_rows(left,right)@w,m.phase(right)-m.phase(left))
        t = np.linspace(-1,185,500)
        assert_allclose(m.index(m.phase(t)),t%N,atol=1e-10)
        assert_allclose(m(-.125)[0],m(161.875)[0])
        with self.assertRaises(ValueError):
            Motion(self.path,w+.0001)

    def test_body_projection(self):
        p = np.zeros((1,3))
        u = np.array([[0.,0.,1.]])
        wall = np.array([[[2.1,-3.,-3.],[2.1,3.,-3.],[2.1,0.,3.]]])
        assert_allclose(mesh_check(wall,p,u,self.r),.1)
        self.assertLess(mesh_check(wall-[.2,0.,0.],p,u,self.r)[0],0)
        q,v = wheel_frame(p,u,0.)
        assert_allclose(q,p)
        assert_allclose(v,u)

    def test_invalid(self):
        for kw in [dict(gap=-.1),dict(tilt=10),dict(gap=float("nan")),dict(count=1)]:
            with self.assertRaises(ValueError):
                solve(**kw)
        with self.assertRaises(ValueError):
            density(self.path,self.r,.112,count=184)

    def test_between_intervals(self):
        m = Motion(self.path,np.full(N,136/N))
        self.assertTrue(certify(m,self.r,.1)['ok'])
        self.assertFalse(certify(m,self.r,.18)['ok'])
        other = Motion(Path3D(self.rows['B1']),m.w)
        self.assertTrue(certify(m,self.r,.1,other)['ok'])


class FullSolve(unittest.TestCase):
    def test_reference(self):
        rep,ms = solve()
        self.assertEqual(len(rep['between']),6)
        self.assertFalse(rep['assembly_release'])
        self.assertTrue(rep['roller_intervals_pass'])
        for key,m in ms.items():
            self.assertGreaterEqual(m.count,161)
            self.assertGreater(m.phase(LOAD),124.4)
            self.assertGreater(rep['loops'][key]['gain_vs_136_percent'],20.)
            self.assertTrue(rep['loops'][key]['certificate']['ok'])
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            write(folder,rep,ms)
            sol = restore(folder)
            checks = verify(folder,.10)
            self.assertEqual(len(checks),10)
            self.assertTrue(all(v['ok'] for v in checks.values()))
            self.assertFalse(verify(folder,.20)['A1']['ok'])
            for k,m in sol.items():
                t = np.arange(m.count)+.35
                assert_allclose(m(t)[0],ms[k](t)[0],atol=1e-10)


if __name__=="__main__":
    unittest.main()
