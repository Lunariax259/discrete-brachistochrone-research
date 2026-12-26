"""Run with python -B -m unittest -v."""
import csv
from fractions import Fraction as Q
from pathlib import Path
import random
import unittest
from mpmath import mp
import certificate as cert
import cycloid as cy

mp.dps = 70


class Chords(unittest.TestCase):
    def test_cartesian_closed_form_and_lower_bound(self):
        rng = random.Random(18)
        pairs = [(mp.zero, mp.mpf("1e-8")), (mp.zero, mp.pi), (mp.pi-1, mp.pi+1)]
        for _ in range(60):
            u = 5*mp.mpf(rng.random())
            pairs.append((u, u+(6-u)*mp.mpf(rng.random())))
        for u, v in pairs:
            h = v-u
            t = cy.geometry(u, v)
            self.assertLess(abs(t-cy.identity(u, v)), mp.mpf("1e-60"))
            self.assertGreater(t, h+h**3/96)

    def test_independent_quadrature(self):
        # Distance fraction z^2 removes the starting singularity.
        for u, v in [(mp.zero, mp.mpf("0.6")), (mp.mpf("0.25"), mp.pi),
                     (mp.pi-1, mp.pi+1), (mp.pi, mp.mpf("5.8"))]:
            length = mp.hypot(cy.X(v)-cy.X(u), cy.Y(v)-cy.Y(u))
            y0, y1 = cy.Y(u), cy.Y(v)
            def integrand(z):
                return 2*z*length/mp.sqrt(2*(y0*(1-z*z)+y1*z*z)) if y0 else (
                    2*length/mp.sqrt(2*y1))
            self.assertLess(abs(mp.quad(integrand, [0, 1])-cy.identity(u, v)), mp.mpf("1e-55"))

    def test_cusp_and_interior(self):
        h = mp.mpf("1e-10")
        for u, expected in [(mp.zero, mp.one/72), (mp.one, mp.one/96)]:
            self.assertLess(abs((cy.geometry(u, u+h)-h)/h**3-expected), mp.mpf("1e-18"))

    def test_gradient_and_hessian(self):
        for u, v in [(mp.mpf("0.1"), mp.mpf("0.5")), (mp.mpf("2.3"), mp.mpf("4.5"))]:
            for analytic, orders in zip(cy.chord_derivatives(u, v),
                                        [(1, 0), (0, 1), (2, 0), (1, 1), (0, 2)]):
                self.assertLess(abs(analytic-mp.diff(cy.identity, (u, v), orders)),
                                mp.mpf("1e-57"))

    def test_equal_x_and_fixed_physical_endpoints(self):
        for a in (mp.zero, mp.mpf("0.4"), mp.mpf("0.01")):
            b, R, speed = cy.fixed_end(a, mp.pi)
            self.assertLess(abs(R*(cy.Y(b)-cy.Y(a))-2), mp.mpf("1e-60"))
            self.assertLess(abs(speed**2-2*R*cy.Y(a)), mp.mpf("1e-60"))
            for j, t in enumerate(cy.equal_x(a, b, 31)):
                self.assertLess(abs(R*(cy.X(t)-cy.X(a))-mp.pi*j/31), mp.mpf("1e-60"))

    def test_two_segments_independent_stationarity(self):
        for a, b in [(mp.zero, +mp.pi), (mp.mpf("0.4"), mp.mpf("2.2"))]:
            def f(x):
                return cy.identity(a, x)+cy.identity(x, b)
            x = mp.findroot(lambda s: mp.diff(f, s), (a+b)/2)
            grid, gap = cy.optimal(a, b, 2)
            self.assertLess(abs(x-grid[1]), mp.mpf("1e-31"))
            self.assertLess(gap, mp.mpf("1e-33"))

    def test_rational_enclosure(self):
        for alpha, k, d in [(Q(0), "0.003679747911117", "0.87747"),
                            (Q(1), "0.000792029462300", "0.978132")]:
            lo, hi, dl, dh = cert.enclose(cert.propose(4096, alpha), alpha)
            self.assertTrue(Q(k)-Q("1e-14") < lo < hi < Q(k)+Q("1e-14"))
            self.assertTrue(Q(d)-Q("0.000003") < dl < dh < Q(d)+Q("0.000003"))

    def test_archived_data(self):
        with (Path(__file__).parent/"data/comparison.csv").open() as stream:
            rows = list(csv.DictReader(stream))
        self.assertEqual(len(rows), 63)
        for r in rows:
            if r["n"] != "512":
                continue
            if r["mesh"] == "optimal":
                self.assertLess(mp.mpf(r["gap_est"]), mp.mpf("1e-28"))
            target = 1 if r["mesh"] == "horizontal" and r["case"] != "moving" else 2
            self.assertLess(abs(mp.mpf(r["order"])-target), mp.mpf("0.04"))
            if r["case"] == "moving":
                a, b = mp.mpf(r["a"]), mp.mpf(r["b"])
                if r["mesh"] == "horizontal":
                    ratio = mp.mpf(r["n2E"])/cy.smooth_horizontal(a, b)
                else:
                    ratio = mp.mpf(r["fourth_est"])/cy.smooth_fourth(a, b)
                self.assertLess(abs(ratio-1), mp.mpf("0.003"))


if __name__ == "__main__":
    unittest.main()
