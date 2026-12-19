"""PC-90382: bounds for the #3563 pupil at a smaller radius.
Real-node quadrature, with separate panel analyticity checks.
See proof for support inequality, truncation, weights and provenance.
"""

from flint import arb as A, acb, arb_poly as P, ctx
from fractions import Fraction as F
from math import factorial

if not __debug__:
    raise RuntimeError("keep assertions enabled")
R = A
ctx.prec = 180
ctx.threads = 1


def norm(f):
    return sum(abs(v) for v in f.coeffs())


def integ(f):
    return sum(3 * v / (i + 3) for i, v in enumerate(f.coeffs()))


def support(a, lam):
    # cf. (4) of #3541. Keep n = 1,-5,7 and total degree up to 24.
    def mode(n):
        k = abs(n)
        vals = [R(0)] * 24
        for j in range((24 - k) // 2 + 1):
            deg = k + 2 * j
            vals[deg - 1] = (
                (-1) ** (j + (k - 1) // 2)
                * (deg + lam)
                * (a / 2) ** (deg - 1)
                / (factorial(j) * factorial(k + j))
            )
        return P(vals)

    f, g, h = map(mode, [1, -5, 7])
    e = 8 * a**24 / factorial(24)
    for n in [-23, -17, -11, 13, 19]:
        e += norm(mode(n))
    assert e < R("2e-8")
    # Truncated principal polynomial is decreasing (compare derivative coefficients with the first).
    assert 2 * f[2] + sum(i * abs(f[i]) for i in range(3, 24)) < 0
    assert f(R(1)) > R(".36") and f[0] < R("1.2")
    assert norm(g) + norm(h) < R(".018")
    # |g+h|/f < 1/20, geometric remainder for reciprocal truncated after 64 terms.
    geom = P([1])
    for _ in range(63):
        geom = 1 + geom * (1 - f * (R(5) / 6))
    geom = geom * (R(5) / 6) + R(".7") ** 64 / R(".36")
    return integ(f) + integ((g - h) ** 2 * geom) * (1 + R(1) / 1596) / 4 + e


def ceiling(radius, slope, point):
    a = R(radius)
    lam = R(slope)
    c = R(point)
    assert 1 < a < R("1.471") and R(".14") < lam < R(".15") and 0 < c < R("1.003")
    H = support(a, lam)
    s = 4 * a * a / 9
    u = s * c * c
    tau = 1 - u / (1 + u) - 6 * u / (7 + 6 * u)
    D = ((1 + u) * (1 + 6 * u / 7)).sqrt() / c

    def upper(x):
        den = D * (1 + tau - tau * x / c)
        assert den > 0 and H > lam * x
        return (H - lam * x) / den

    val = upper(R(0)).max(upper(R("1.003"))) ** 2
    assert val > R(".07")
    cap = val * (192 * a * a / 567)
    print(radius, "H <=", H.str(16), "sector score <=", cap.str(15))
    return cap


G = [A.legendre_p_root(24, j, weight=True) for j in range(24)]
assert all(abs(x) < 1 and w > 0 for x, w in G)
assert all(
    (sum(w * x**k for x, w in G)).contains(2 * A(k % 2 == 0) / (k + 1))
    for k in range(48)
)


def panel_list(p):
    b, u, v, w = p
    panels = []
    skip = A(0)
    stack = [(A(0), A(1))]
    while stack:
        left, r = stack.pop()
        c = (left + r) / 2
        h = (r - left) / 2
        d = 3 * h
        den = 1 + b * c**2
        num = c * (u + c * (v + w * c))
        e = abs(b) * d * (2 * c + d)
        f = (
            d * abs(u + 2 * v * c + 3 * w * c**2)
            + d * d * abs(v + 3 * w * c)
            + d**3 * abs(w)
        )
        rate = 1 - A("1e-14")
        if c + d < A("1.5") and abs(num) + f < rate * (den - e):
            panels.append((c, h, False))
        elif c + d < A("1.5") and abs(den) + e < rate * (num - f):
            panels.append((c, h, True))
        elif h <= A(2) ** (-41):
            skip += 2 * h
        else:
            stack += [(left, c), (c, r)]
    assert skip < A("2e-10")
    return panels, skip


def alpha(k, q):
    m = abs(k)
    a = A(1 if k >= 0 else -1) / 2
    coeff = A(1)
    for i in range(m):
        coeff *= (a - i) / (i + 1)
    return coeff * q**m * (q * q).hypgeom_2f1(m - a, a, m + 1)


def witness(radius, p):
    a = A(radius)
    b, u, v, w = p
    panels, skip = panel_list(p)
    g = x = y = acb(0)
    for c, h, invert in panels:
        for t, wt in G:
            r = c + h * t
            q = r * (u + r * (v + w * r)) / (1 + b * r * r)
            if invert:
                q = 1 / q
            assert q >= 0 and q < 1
            z = a * r
            J = [z.bessel_j(j) for j in range(18)]

            def val(j):
                return J[abs(j)] * (-1 if j < 0 and j % 2 else 1)

            for k in range(-5, 6):
                # mode exp(i*(1-3k)*theta)
                n = 1 - 3 * k
                fac = 2 * r * h * wt * alpha(1 - k if invert else k, q) * acb(1j) ** n
                g += fac * val(n)
                x += fac * r * (val(n - 1) - val(n + 1)) / 2
                y += fac * acb(1j) * n / a * val(n)
    # Omitted panels bound physical field and gradient by the measure.
    # Taylor error plus the Bessel tail on retained panels.
    assert F(33 * 10**10, 3**48) < F(1, 10**11)
    assert 4 * F(3, 4) ** 16 / factorial(16) < F(1, 10**13)
    err = 2 * skip + A("1.1e-11")
    rem = acb(A(0, err), A(0, err))
    g += rem
    x += rem
    y += rem
    v = abs(g) ** 2
    score = (
        12
        * ((g.conjugate() * x).real ** 2 + (g.conjugate() * y).real ** 2)
        / ((A(1) / 4 + v) * (A(7) / 4 + 6 * v))
    )
    print(
        "a",
        a.str(9),
        "panels",
        len(panels),
        "omitted length",
        skip.str(5),
        "J",
        score.str(13),
        flush=True,
    )
    return score


if __name__ == "__main__":
    a = "1.461593"
    p = list(map(A, ["-.502", ".665", "-.07", ".015"]))
    cap = ceiling(a, ".149261210464", ".849603119186")
    score = witness(a, p)
    assert cap < A(".062944651") and score > A(".062944669")
    assert score - cap > A("1.8e-8")
    print("certified margin > 1.8e-8")
