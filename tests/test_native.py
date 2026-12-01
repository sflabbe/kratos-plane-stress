"""Native regression suite; missing Kratos is a hard failure, not a skip."""
import math
import unittest
from tests.common import MaterialPoint, SCL, LAW_NAMES
from tests.reference import elastic_stress, equal_biaxial_j2, nent_axis, von_mises
from tests.shell_patch import run


class TestNative(unittest.TestCase):
    def vector_close(self, actual, expected, tolerance=.0001):
        for a,b in zip(actual, expected, strict=True):
            self.assertAlmostEqual(a,b,delta=tolerance)

    def test_elastic_j2(self):
        strain = (.0001,-.00003,.00004)
        for name in ('j2','projected'):
            with self.subTest(name=name):
                self.vector_close(MaterialPoint(name).evaluate(strain)[0], elastic_stress(strain))

    def test_biaxial_yield_and_hardening(self):
        for name,h in [('j2',0.),('projected',0.),('j2',1000.)]:
            with self.subTest(name=name,h=h):
                p = MaterialPoint(name,h)
                expected, alpha = equal_biaxial_j2(.002,h=h)
                s,_ = p.evaluate((.002,.002,0.),commit=True)
                self.vector_close(s,(expected,expected,0.))
                self.assertAlmostEqual(p.law.GetValue(SCL.SHELL_CL_EQUIVALENT_PLASTIC_STRAIN),alpha,delta=1e-8)

    def test_pure_shear(self):
        for name in ('j2','projected'):
            s,_ = MaterialPoint(name).evaluate((0.,0.,.01))
            self.vector_close(s,(0.,0.,235./math.sqrt(3)))

    def test_unload_and_trial_idempotence(self):
        for name in ('j2','projected'):
            p = MaterialPoint(name)
            target = (.002,0.,0.)
            trial,_ = p.evaluate(target)
            # The 3D-return variant exposes trial alpha, the projected variant
            # exposes committed alpha. Test state isolation through response instead.
            if name == "projected":
                self.assertAlmostEqual(p.law.GetValue(SCL.SHELL_CL_EQUIVALENT_PLASTIC_STRAIN),0.)
            p.evaluate((-.001,.0003,.0002))
            self.vector_close(p.evaluate(target)[0],trial)
            p.evaluate(target,commit=True)
            alpha = p.law.GetValue(SCL.SHELL_CL_EQUIVALENT_PLASTIC_STRAIN)
            self.assertGreater(alpha,0.)
            unload,_ = p.evaluate((.0018,0.,0.),commit=True)
            self.vector_close(unload,tuple(a+b for a,b in zip(trial,elastic_stress((-.0002,0.,0.)))))
            self.assertAlmostEqual(p.law.GetValue(SCL.SHELL_CL_EQUIVALENT_PLASTIC_STRAIN),alpha,delta=1e-9)

    def test_projected_against_3d_return(self):
        a,b = MaterialPoint('j2'),MaterialPoint('projected')
        for strain in [(0.002,0.,0.),(.001,.002,.001),(-.001,.0005,.002)]:
            sa,_=a.evaluate(strain,commit=True)
            sb,_=b.evaluate(strain,commit=True)
            self.vector_close(sa,sb,tolerance=.005)
            self.assertLessEqual(von_mises(sa),235.005)

    def test_nent(self):
        p = MaterialPoint('no-tension')
        for x,y in [(-.0001,-.0001),(-.0001,.0005),(.0001,.0001)]:
            self.vector_close(p.evaluate((x,y,0.))[0],nent_axis(x,y))
        self.vector_close(p.evaluate((0.,0.,.0001))[0],(-5.25,-5.25,5.25))

    def test_tangent_finite_difference(self):
        for name,strain in [('j2',(.002,0.,.0004)),('projected',(.002,0.,.0004)),
                            ('no-tension',(-.0001,.0005,.00005))]:
            with self.subTest(name=name):
                p=MaterialPoint(name)
                _,d=p.evaluate(strain)
                h=1e-8
                for j in range(3):
                    plus,minus=list(strain),list(strain)
                    plus[j]+=h; minus[j]-=h
                    sp,_=p.evaluate(plus); sm,_=p.evaluate(minus)
                    for i in range(3):
                        fd=(sp[i]-sm[i])/(2*h)
                        self.assertAlmostEqual(d[i][j],fd,delta=max(2.,abs(fd)*.002))

    def test_shell_patch(self):
        for name in LAW_NAMES:
            with self.subTest(name=name):
                actual,expected,balance=run(name)
                self.vector_close(actual,expected,tolerance=.05)
                self.vector_close(balance,(0.,0.),tolerance=.1)

    def test_mitc4_shell_patch(self):
        for name in ('j2','projected'):
            with self.subTest(name=name):
                actual,expected,balance=run(name,'mitc4')
                self.vector_close(actual,expected,tolerance=.05)
                self.vector_close(balance,(0.,0.),tolerance=.1)


if __name__ == '__main__':
    unittest.main()
