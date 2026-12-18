"""Numerical consistency checks for the two analytic theorems. No proof by sampling."""

import mpmath as m
import numpy as np
from scipy.integrate import quad
from scipy.linalg import eigvalsh
from scipy.special import roots_legendre

m.mp.dps = 75
p = m.pi


def phi(a, x, y):
    """Height 1; use at interior points, truncating after 999."""
    return (
        m.mpf("0.125")
        - y * y / 2
        - 4
        / p**3
        * m.fsum(
            (-1) ** (j // 2)
            * m.cos(j * p * y)
            * m.cosh(j * p * x)
            / (j**3 * m.cosh(j * p * a / 2))
            for j in range(1, 1000, 2)
        )
    )


def torsion():
    print("A, normalized torsion slope (-m') A / min(t,1)")
    for a in [m.mpf(1) + m.mpf("1e-14"), m.mpf("1.001"), 2, 4, 9]:
        a = m.mpf(a)
        t = m.log(a) / 2
        # Different separation direction and length scale.
        direct = lambda s: phi(m.exp(2 * s), 0, 0) * m.exp(-2 * s)
        reflected = lambda s: phi(m.exp(-2 * s), 0, 0) * m.exp(2 * s)
        slope = m.diff(direct, t)
        assert abs(slope - m.diff(reflected, t)) < m.mpf("1e-50")
        assert -slope >= 2 * direct(t) * m.tanh(2 * t) > 0
        print(m.nstr(a, 18), m.nstr(-a * slope / min(t, 1), 12))

    print("A, log10(w), pointwise log-weight error at (X,Y)=(0.7,-0.3)")
    X, Y = m.mpf("0.7"), m.mpf("-0.3")
    for a, u in [(4, 1), (8, 1), (12, 1), (12, -1), (12, 3), (12, 6)]:
        a = m.mpf(a)
        q = m.exp(-p * a / 2)
        power = {-1: "0.5", 1: "1", 3: "1.5", 6: "3"}[u]
        w = q ** (-m.mpf(power))
        gamma = w * q
        r = 1 / m.sqrt(gamma) if u > 2 else 1
        x, y = r * X, Y / m.sqrt(w)
        z = phi(a, 0, 0) - phi(a, x, y)
        zswap = a**2 * (phi(1 / a, 0, 0) - phi(1 / a, y / a, x / a))
        assert abs(w * (z - zswap)) < m.mpf("1e-20")
        target = Y**2 + (
            8 * X**2 / p
            if u > 2
            else (16 * (m.cosh(p * X) - 1) / p**3 if u == 1 else 0)
        )
        err = abs(2 * w * z - target)
        print(int(a), m.nstr(m.log10(w), 7), m.nstr(err, 8))
        assert err < m.mpf("0.01")


def oscillator():
    print("w, exact-ODE strip gap / leading asymptotic")
    old = 1
    for w in [25, 50, 100, 200, 400]:
        # Even Dirichlet mode after factoring out the Gaussian.
        est = 2 * m.sqrt(w / p) * m.exp(-m.mpf(w) / 4)
        f = lambda a: m.hyp1f1(-a * est / 4, m.mpf("0.5"), m.mpf(w) / 4)
        ratio = m.findroot(f, (m.mpf(".6"), 1))
        print(w, m.nstr(ratio, 14))
        assert 0 < ratio < 1 and abs(f(ratio)) < m.mpf("1e-55")
        assert 1 - ratio < old
        old = 1 - ratio


def kernel():
    print("strip wall correlation vs sech, max absolute error")
    k = lambda z: 0.5 / np.sinh(np.pi * z / 2)
    errs = []
    for x in (0, 0.02, 0.3, 1, 1.2, 3, 5):

        def integrand(t):
            return 2 * (k(t + 0.5j) * k(t + x + 0.5j).conjugate()).real

        corr = quad(integrand, -25, 25, points=[-x, 0], epsabs=1e-13, epsrel=1e-13)[0]
        errs.append(abs(corr - 1 / np.cosh(np.pi * x / 2)))
    print("%.3g" % max(errs))
    assert max(errs) < 1e-12


def largest(mat):
    n = len(mat)
    return eigvalsh(mat, subset_by_index=(n - 1, n - 1))[0]


def direct(g):
    # Nyström, truncate at h = exp(-48).
    x, w = roots_legendre(230)
    end = np.arccosh(1 + 48 * np.pi**3 / (16 * g)) / np.pi
    u = end * x
    b = np.sqrt(end * w * np.exp(-16 * g * (np.cosh(np.pi * u) - 1) / np.pi**3))
    return largest(0.25 * np.outer(b, b) / np.cosh(np.pi / 2 * np.subtract.outer(u, u)))


def disk(g):
    # Strip -> disk via t=tanh(pi*x/2). Orthonormal wall functions
    # are sech(pi*z/2) * t^n / 2. Gram in t, using only even powers.
    # The largest eigenfunction of the positive real kernel is even.
    t, w = roots_legendre(640)
    s = 32 * g / np.pi**3
    scale = min(1, np.sqrt(48 / (s + 48)))
    t = t * scale
    b = np.sqrt(w * scale * np.exp(-s * t * t / (1 - t * t)) / (2 * np.pi))
    V = (
        np.vander(t * t, 720 if g < 0.02 else 360 if g < 0.1 else 90, increasing=True)
        * b[:, None]
    )
    return largest(V.T @ V)


def compare():
    print("gamma, real-line norm, even disk compression, difference")
    prev = 0.5
    for g in (0.01, 0.05, 0.2, 1, 5, 20, 100, 1e3, 1e5):
        a, b = direct(g), disk(g)
        print("%g %.12g %.12g %.2g" % (g, a, b, a - b))
        assert 0 < a < prev
        assert -1e-9 < a - b < 3e-8
        prev = a
    print(
        "ratio to large gamma asymptotic at last node:",
        "%.10f" % (a * np.sqrt(2 * g) * 8 / np.pi),
    )
    assert abs(a * np.sqrt(2 * g) * 8 / np.pi - 1) < 5e-5


if __name__ == "__main__":
    torsion()
    oscillator()
    kernel()
    compare()
