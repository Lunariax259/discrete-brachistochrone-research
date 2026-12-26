"""Dimensionless times, meshes and the finite inscribed optimum. R = g = 1."""
from mpmath import mp


def X(t):
    return t - mp.sin(t)


def Y(t):
    return 2*mp.sin(t/2)**2


def geometry(u, v):
    """Straight-segment formula in Cartesian coordinates."""
    return 2*mp.hypot(X(v)-X(u), Y(v)-Y(u))/(mp.sqrt(2*Y(u))+mp.sqrt(2*Y(v)))


def identity(u, v):
    """Independent evaluation using the exact trigonometric identity."""
    h, m = v-u, (v+u)/2
    if not h:
        return mp.zero
    z = h/2
    return mp.sqrt(4*h*mp.tan(h/4) + ((z-mp.sin(z))/(mp.cos(h/4)*mp.sin(m/2)))**2)


def excess(t, fun=geometry):
    return mp.fsum(fun(u, v)-(v-u) for u, v in zip(t, t[1:]))


def angular(a, b, n):
    return [a+(b-a)*i/n for i in range(n)] + [b]


def equal_x(a, b, n):
    """Bracketed Newton with a cubic-coordinate initial guess."""
    left, step = X(a), (X(b)-X(a))/n
    out = [a]
    for i in range(1, n):
        target = left+i*step
        lo, hi = out[-1], b
        t = mp.root(a**3+(b**3-a**3)*i/n, 3)
        for _ in range(100):
            error = X(t)-target
            if abs(error) < 32*mp.eps*max(1, b):
                break
            if error > 0:
                hi = t
            else:
                lo = t
            new = t-error/Y(t)
            t = new if lo < new < hi else (lo+hi)/2
        else:
            raise ArithmeticError("equal-x inversion failed")
        out.append(t)
    return out+[b]


def chord_derivatives(u, v):
    """Gradient and Hessian in (u,v), by differentiating length / speed sum."""
    su, cu, sv, cv = mp.sin(u), mp.cos(u), mp.sin(v), mp.cos(v)
    x, y = v-u-sv+su, cu-cv
    length = mp.hypot(x, y)
    p = mp.sin(u/2)+mp.sin(v/2)
    pu, pv = mp.cos(u/2)/2, mp.cos(v/2)/2
    xu, yu, xv, yv = cu-1, -su, 1-cv, sv
    lu, lv = (x*xu+y*yu)/length, (x*xv+y*yv)/length
    luu = (xu*xu+yu*yu-x*su-y*cu-lu*lu)/length
    lvv = (xv*xv+yv*yv+x*sv+y*cv-lv*lv)/length
    luv = (xu*xv+yu*yv-lu*lv)/length
    t = length/p
    tu, tv = (lu-t*pu)/p, (lv-t*pv)/p
    return (tu, tv, (luu-2*tu*pu+t*mp.sin(u/2)/4)/p,
            (luv-tu*pv-tv*pu)/p, (lvv-2*tv*pv+t*mp.sin(v/2)/4)/p)


def system(t):
    deriv = [chord_derivatives(u, v) for u, v in zip(t, t[1:])]
    grad = [l[1]+r[0] for l, r in zip(deriv, deriv[1:])]
    diag = [l[4]+r[2] for l, r in zip(deriv, deriv[1:])]
    off = [row[3] for row in deriv[1:-1]]
    return grad, diag, off


def tridiagonal(rhs, diag, off):
    d, x = diag[:], rhs[:]
    for i, val in enumerate(off, start=1):
        ratio = val/d[i-1]
        d[i] -= val*ratio
        x[i] -= x[i-1]*ratio
    x[-1] /= d[-1]
    for i in range(len(x)-2, -1, -1):
        x[i] = (x[i]-off[i]*x[i+1])/d[i]
    return x


def optimal(a, b, n):
    """Damped Newton in ordered interior angles. Use mp.dps >= 40."""
    t = angular(a, b, n)
    if n == 1:
        return t, mp.zero
    for _ in range(20):
        grad, diag, off = system(t)
        gap = (b-a)*mp.fsum(map(abs, grad))
        if gap < mp.sqrt(mp.eps):
            return t, gap
        dx = tridiagonal(grad, diag, off)
        old = excess(t)
        for j in range(30):
            f = mp.mpf(2)**(-j)
            trial = [a]+[y-f*z for y, z in zip(t[1:-1], dx)]+[b]
            if (all(u < v for u, v in zip(trial, trial[1:]))
                    and excess(trial) <= old - f*mp.fdot(grad, dx)/4):
                t = trial
                break
        else:
            raise ArithmeticError("line search failed")
    raise ArithmeticError("Newton iteration did not reach tolerance")


def fixed_end(a, b0):
    """Match the physical endpoint of a rest arc (R=1, b=b0), g=1."""
    slope = X(b0)/Y(b0)
    b = mp.findroot(lambda t: X(t)-X(a)-slope*(Y(t)-Y(a)), b0)
    R = Y(b0)/(Y(b)-Y(a))
    return b, R, 2*mp.sqrt(R)*mp.sin(a/2)


def smooth_fourth(a, b):
    """Limit of (E - n*H^3/96) / H^4 at fixed positive a."""
    return 19*(b-a)/92160+(mp.cot(a/2)-mp.cot(b/2))/2304


def smooth_horizontal(a, b):
    """Limit of n^2 E for fixed positive a and a horizontal mesh."""
    def primitive(t):
        c = mp.cot(t/2)
        return -(c+c**3/3)/2
    return (X(b)-X(a))**2*(primitive(b)-primitive(a))/96
