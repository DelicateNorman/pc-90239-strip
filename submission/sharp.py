"""Stress the sharp constant by interval differences and oscillator slopes."""

import mpmath as m

m.mp.dps = 75
p = m.pi
sharp = 2 / p**2


def gap(w):
    guess = p**2 / w + w / 30 - 1 if w < 10 else 2 * m.sqrt(w / p) * m.exp(-w / 4)
    return m.findroot(
        lambda f: m.hyp1f1(-f / 4, m.mpf("0.5"), w / 4), (0.7 * guess, guess)
    )


print("strip slopes: w, scaled excess, identity discrepancy")
for w in map(m.mpf, [".0001", ".1", "1", "5", "10", "12", "18", "25", "100", "200"]):
    f = gap(w)
    d = -2 * m.diff(gap, w) / f - 2 / w
    # Endpoint derivative from the even oscillator: u = Gaussian * M(a,b,x^2)
    b = m.sqrt(w) / 2
    a = -f / 4
    u = lambda x: m.exp(-x * x / 2) * m.hyp1f1(a, m.mpf(".5"), x * x)
    mass = 2 * m.quad(lambda x: u(x) ** 2, [0, b])
    slope = m.diff(u, b)
    alt = slope**2 / (m.sqrt(w) * mass * f) - 2 / w
    print(m.nstr(w, 6), m.nstr(d, 15), m.nstr(abs(d - alt), 4))
    assert abs(d - alt) < m.mpf("1e-38")
    assert sharp < d < 0.5

print("finite B=40: t, lower and upper ratio, excesses over 2/pi^2")
B = m.mpf(40)
c = 1 / m.mpf(12) - 1 / (2 * p**2) + p**2 / B**2


def envelope(t, high):
    w = B * m.exp(-2 * t)
    E = p**2 + (c * w**2 if high else 0)
    return m.log((E - w) / (1 + (w / B) ** 2))


for t in (5, 10, 20, 40):
    integral = m.quad(lambda s: B * m.exp(-2 * s) * m.tanh(2 * s), [t, t + 1])
    bounds = [
        (envelope(t + 1, side) - envelope(t, not side)) / integral
        for side in [False, True]
    ]
    print(t, *[m.nstr(x, 18) for x in bounds], *[m.nstr(x - sharp, 6) for x in bounds])
    assert 0 < bounds[0] - sharp < bounds[1] - sharp < m.exp(-2 * t)

print("larger constants excluded by last upper estimate:", end=" ")
for shift in ("1e-5", "1e-10", "1e-15", "1e-25", "1e-30"):
    assert bounds[1] < sharp + m.mpf(shift)
    print(shift, end=" ")
print()
