import unittest
from tests.reference import elastic_stress, nent_axis, equal_biaxial_j2, von_mises


class TestReference(unittest.TestCase):
    def test_elastic(self):
        x,y,t = elastic_stress((.0001, -.00003, 0.))
        self.assertAlmostEqual(x,21.)
        self.assertAlmostEqual(y,0.)
        self.assertAlmostEqual(t,0.)

    def test_nent(self):
        for args, expected in [((-.0001,-.0001),(-30.,-30.,0.)),
                               ((-.0001,.0005),(-21.,0.,0.)),
                               ((.0001,.0001),(0.,0.,0.))]:
            for a,b in zip(nent_axis(*args),expected):
                self.assertAlmostEqual(a,b)

    def test_biaxial(self):
        s, a = equal_biaxial_j2(.002)
        self.assertAlmostEqual(s,235.)
        self.assertGreater(a,0.)
        self.assertAlmostEqual(von_mises((s,s,0.)),235.)
        s,a = equal_biaxial_j2(.002,h=1000.)
        self.assertAlmostEqual(s,235.+1000.*a)


if __name__ == '__main__':
    unittest.main()
