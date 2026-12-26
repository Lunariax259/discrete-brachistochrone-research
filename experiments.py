"""Rebuild all CSV data and the rational interval report from first principles."""
import csv
from pathlib import Path
from fractions import Fraction
from mpmath import mp
import certificate
import cycloid as cy

DATA = Path(__file__).resolve().parent / "data"


def table(stem, records):
    with (DATA / (stem+".csv")).open("w", encoding="utf-8", newline="") as file:
        writer = None
        for row in records:
            if writer is None:
                writer = csv.DictWriter(file, fieldnames=row.keys(), lineterminator="\n")
                writer.writeheader()
            writer.writerow({k: mp.nstr(x, 26) if isinstance(x, mp.mpf) else x
                             for k, x in row.items()})


def compare():
    cases = [("rest", mp.zero, +mp.pi), ("moving", mp.mpf("0.5"), mp.mpf("2.4")),
             ("upturn", mp.zero, mp.mpf("4.2"))]
    for case, a, b in cases:
        prev = {}
        for n in (8, 16, 32, 64, 128, 256, 512):
            h = (b-a)/n
            opt, gap = cy.optimal(a, b, n)
            meshes = {"angular": cy.angular(a, b, n), "horizontal": cy.equal_x(a, b, n),
                      "optimal": opt}
            for rule, t in meshes.items():
                e = cy.excess(t)
                err = abs(e-cy.excess(t, cy.identity))
                assert err < mp.mpf("1e-50") and e > 0
                order = mp.log(prev[rule]/e, 2) if rule in prev else ""
                prev[rule] = e
                yield dict(case=case, a=a, b=b, n=n, mesh=rule, E=e, order=order,
                           n2E=n*n*e, nE=n*e, H=h, first=(t[1]-a)/h,
                           K_est=(e-n*h**3/96)/h**3,
                           fourth_est=(e-n*h**3/96)/h**4,
                           gap_est=gap if rule == "optimal" else "", check=err)
            if n == 128 and case == "rest":
                table("mesh128", (dict(j=i+1, theta=t, gap_ratio=(opt[i+1]-t)/h)
                                  for i, t in enumerate(opt[:-1])))
            assert prev["optimal"] <= min(prev["angular"], prev["horizontal"])


def moving():
    """All these experiments have fixed physical endpoints (0,0) and (pi,2)."""
    for mode in ("angular", "horizontal"):
        for n in (16, 64, 256, 1024):
            a = mp.pi/n if mode == "angular" else mp.root(6*mp.pi/n, 3)
            b, R, speed = cy.fixed_end(a, mp.pi)
            h, D = (b-a)/n, cy.X(b)-cy.X(a)
            delta = mp.root(6*D/n, 3)
            if mode == "angular":
                t, gap = cy.optimal(a, b, n)
                ratio = a/h
            else:
                t, gap = cy.equal_x(a, b, n), ""
                ratio = a/delta
            e = cy.excess(t)
            scaled = (e-n*h**3/96)/h**3 if mode == "angular" else e/delta**3
            assert abs(R*D-mp.pi) < mp.mpf("1e-50")
            assert abs(R*(cy.Y(b)-cy.Y(a))-2) < mp.mpf("1e-50")
            yield dict(mode=mode, n=n, a=a, b=b, R=R, speed=speed, ratio=ratio,
                       first=(t[1]-a)/h, E=e, physical_delay=mp.sqrt(R)*e,
                       scaled=scaled, gap_est=gap)


def horizontal_series(lam, count):
    u, total = lam, mp.zero
    for j in range(1, count+1):
        v = mp.root(lam**3+j, 3)
        d, m = v-u, (v+u)/2
        total += d**3/96 + d**5/(1152*m*m)
        u = v
    return total, 1/(mp.mpf(72)*27*(count-1))


def constants():
    for lam in (mp.zero, mp.one):
        partial, tail = horizontal_series(lam, 30000)
        yield dict(lam=lam, terms=30000, horizontal_partial=partial,
                   horizontal_tail_bound=tail, U=mp.psi(1, lam+mp.mpf("0.5"))/1152)


def large_horizontal():
    for n in (128, 512, 2048, 8192):
        e = cy.excess(cy.equal_x(mp.zero, mp.pi, n))
        yield dict(n=n, nE=n*e, scaled=n*e/(6*mp.pi))


if __name__ == "__main__":
    mp.dps = 60
    DATA.mkdir(exist_ok=True)
    table("comparison", compare())
    table("fixed_end", moving())
    table("limits", constants())
    table("horizontal", large_horizontal())
    (DATA / "certificate.txt").write_text(
        "\n".join(certificate.report(alpha=Fraction(i)) for i in (0, 1))+"\n",
        encoding="utf-8")
    print("Rebuilt comparisons, moving starts, limiting sums and rational bounds.")
