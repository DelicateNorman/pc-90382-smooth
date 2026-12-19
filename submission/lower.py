"""PC-90382. Weighted sample bounds and interval cover. Proof sections 2-8.
Based on the notation and inequalities of Yu and Qian #3541; see README.
Python 3.12, python-flint 0.9.0. One thread, no data files.
"""

from math import factorial
from flint import arb as R, ctx

ctx.prec = 140
ctx.threads = 1


def check(flag, *args):
    if not flag:
        raise ArithmeticError(*args)


def sq(x):
    return abs(x) ** 2


def hyp(x, y):
    return (sq(x) + sq(y)).sqrt()


def high(*a):
    check(all(x.is_finite() for x in a))
    return max(x.upper() for x in a)


def coeff(n, j):
    m = abs(n)
    return R((-1) ** j) / (2 ** (m + 2 * j - 1) * factorial(j) * factorial(m + j))


def interval(j, k, N):
    return (R(j) / N).union(R(k) / N)


def ceiling(x):
    return int((x.upper() * 10000).ceil().unique_fmpz())


N = 14
modes = {i: list(range(i - 12, 15, 6)) for i in range(4)}


def kernels():
    top = R("1.05")
    tail = 4 * top**N / factorial(N)
    check(tail < R("1e-10"))
    fa = ga = R(0)
    for n in modes[1]:
        if n == 1:
            continue
        for j in range((N - abs(n)) // 2 + 1):
            deg = abs(n) + 2 * j
            term = abs(coeff(n, j)) * top ** (deg - 5)
            fa += term
            ga += deg * term
    check(fa + tail < R(".0007") and ga + tail < R(".0035"))
    check(R(".0035") * top**4 / (1 - 3 * top**2 / 8 - R(".0035") * top**4) < R(".01"))
    check(R(".01") ** 2 / 2 + R(".01") * R(".0035") * top**4 + tail < R(".00012"))
    check(R(".01") * R(".0042") * top**4 * 3 / 11 / R(".55") < R(".00003"))
    print("tail and alias bounds", fa.str(7), ga.str(7))
    return {
        n: [
            (abs(n) + 2 * j, coeff(n, j))
            for j in range((N - abs(n)) // 2 + 1)
            if abs(n) + 2 * j > 0
        ]
        for ns in modes.values()
        for n in ns
    }


def moment_cell(a, ks, nr, strict):
    X = Y = R(0, "0.00012")
    for l0, c0 in ks[1]:
        term = c0 * 3 / (l0 + 2) * a ** (l0 - 1)
        X += term
        Y += l0 * term
    rho = X / Y  # common box encloses X/Y and Z/Y; these are different numbers
    s = 4 * a * a / 9
    u = 1 - 1 / (1 + s * X * X)
    v = 1 - 1 / (1 + 6 * s * X * X / 7)
    tau = 1 - u - v
    lam = tau / rho
    H = Y + lam * X
    check(
        X > R(".88")
        and Y > R(".70")
        and R(".98") < rho
        and rho < R("1.3")
        and 0 < lam < 2
    )
    check(u < R(".32") and v < R(".32"))
    if strict:
        check(R(".25") < u and R(".235") < v and R("1.15") < rho)
    acc = {}
    for j in range(nr):
        r = interval(j, j + 1, nr)
        z = a * r
        P = [R(1)]
        for _ in range(N - 1):
            P.append(P[-1] * z)
        radial = {}
        for n, ls in ks.items():
            x = y = R(0)
            for ell, b in ls:
                f = P[ell - 1] * b
                x += f
                y += ell * f
            radial[n] = (x, y)
        fx, fy = radial[1]
        den = fy + lam * fx - (R(".0035") + lam * R(".0007")) * z**4 - R("1e-9")
        check(den > 0)
        weight = (H / den).upper()
        check(weight < 9)

        def add(tag, b):
            acc[tag] = acc.get(tag, R(0)) + weight * sq(abs(b).upper())

        for i, ns in modes.items():
            for n in ns:
                fx, fy = radial[n]
                x = (r * fx + (a * R(".175") if n == 0 else 0)) / X
                y = (r * fy + (a * R(".336") if n == 0 else 0)) / Y
                b = n * r * fx / Y
                if i == 1:
                    add("x1", (x - y) / (1 + tau))
                    add("eps", (n - 1) * r * fx / Y)
                    continue
                for ch, q in zip("xyz", (x, y, b)):
                    add(ch + str(i), q)
                if i in (0, 2):
                    add("w" + str(i), y - R(".32") * x)
                    t = rho if i == 0 else -rho
                    for m in (0, 1):
                        tag = str(i) + str(m)
                        add("A" + tag, y + (1 + t - 5 * m * u) * x + b)
                        add("L" + tag, y + (1 - t - 2 * m * u) * x - b)
                        if i == 2:
                            for sig in (-1, 1):
                                add(
                                    "J" + str(sig) + str(m),
                                    y + (1 + sig * rho - 2 * m * u) * x + sig * b,
                                )
    norms = {k: (3 * q / nr).sqrt() + R("1e-7") for k, q in acc.items()}
    sums = [norms["J-1" + str(i)] + norms["J1" + str(i)] for i in (0, 1)]
    out = {k: q for k, q in norms.items() if not k.startswith("J")}
    out["eps"] += R(".00003") * norms["x1"]
    out.update(U=u, V=v, Rho=rho, J=high(*sums))
    return {k: ceiling(q) for k, q in out.items()}


def table(first, end, step, nr):
    ks = kernels()
    cells = [
        moment_cell(interval(i, min(i + step, end), 1000), ks, nr, first >= 980)
        for i in range(first, end, step)
    ]
    return {k: max(c[k] for c in cells) for k in cells[0]}


def nn(x):
    return x.nonnegative_part()


def root(x):
    return nn(x).sqrt()


def tests(c, strict):
    k0, k1, k2 = (R(".24"), R(".25"), R(".15")) if strict else (R(0),) * 3

    def read(*labels):
        return [R(c[k]) / 10000 for k in labels]

    x0, y0, z0, x1, eps, x2, y2, z2, x3, y3, z3 = read(
        "x0", "y0", "z0", "x1", "eps", "x2", "y2", "z2", "x3", "y3", "z3"
    )
    A0, A1, A2, A3, L0, L1, L2, L3, U, V, Rho, J = read(
        "A00", "A01", "A20", "A21", "L00", "L01", "L20", "L21", "U", "V", "Rho", "J"
    )
    check(c["w0"] <= c["y0"] and c["w2"] <= c["y2"])
    check(U < R(".32") and V < U and A0 > A1 and A2 > A3 and L0 > L1 and L2 > L3)
    check(y0 > x0 and y2 > x2 and y3 > x3)
    y1 = x1
    z1 = Rho * x1 + eps
    rt = R(2).sqrt()
    F = high(x0 * (y0 - k0 * x0), x2 * (y2 - k0 * x2))
    G = x3 * (y3 - k0 * x3)
    XL = hyp(x0, rt * x2)
    XO = hyp(x3, rt * x1)
    xb = high(x0, x2)
    xb2 = high(xb, x1, x3) ** 2
    TL = high(hyp(y0, z0), hyp(y2, z2))
    B = XL * TL
    H = XO * high(hyp(y1 + U * x1, z1), hyp(y3 + U * x3, z3))
    Z = XL * high(hyp(y1, z1), hyp(y3, z3)) + XO * TL
    D = high(
        hyp((U + V) * x1, eps),
        root(
            (
                ((U + V) * x1) ** 2
                + (2 * Rho * x1 + eps) ** 2
                + (x3 + y3) ** 2
                + (z3 + Rho * x3) ** 2
            )
            / 2
        ),
    )
    Dc = hyp((U + V + 2 * Rho) * x1 + eps, y3 + z3 + (Rho - 1 + U) * x3) / 2
    cross = (x0 * (y2 + z2) + x2 * (y0 + z0)) / rt
    bottom = x2 * (y2 + z2) / 2
    Bc = (bottom + hyp(bottom, cross)) / 2

    def verify(mode, b, j, h):
        r, l0 = (R(1), j) if mode == 0 else (j, R(1))
        t = b * r
        p = b * l0
        d = nn(1 - t * t)
        if d - 2 * p < 0:
            return 0
        C = nn(d - 2 * p)
        s = root(d)
        n = root(C)
        w = root(d + 2 * p)
        e2 = nn(1 - h * h)
        a2 = 1 - U * t * t
        cap = d / a2
        q = d + 2 * s * x1 * t * h + xb2 * t * t
        lam2 = high(1 - 1 / (R(7) / 6 + U * q / (1 - U)), R(".4") * cap)
        if not (lam2 > 0 and a2 > 0):
            return -1
        lam = lam2.sqrt()
        mix = Z + 2 * U * XO * xb / lam
        M = D * w * h + t * (B * e2 + H * h * h)
        Mc = Dc * w * h + t * (Bc * e2 + H * h * h)
        cost = 2 * (F * e2 + G * h * h)
        if not lam2 < 1:
            return -1

        def even(q, directional):
            y = q * R(".4") / lam2
            a = A0 + (A1 - A0) * y
            b1 = A2 + (A3 - A2) * y
            v = L0 + (L1 - L0) * q
            v2 = L2 + (L3 - L2) * q
            if directional:
                row = (
                    lam * (n * a + w * z0) / rt,
                    lam * s * b1 / rt,
                    w * v / 2,
                    s * (v2 + J) / 2,
                    R(0),
                )
            else:
                row = (
                    lam * w * a / 2,
                    lam * s * b1 / 2,
                    w * v / 2,
                    s * v2 / 2,
                    s * J / 2,
                )
            x, y, z, l1, l2 = [v.upper() for v in row]
            P = x * x + z * z
            Q = y * y + l1 * l1 + l2 * l2
            norm = root((P + Q + hyp(P - Q, 2 * (x * y + z * l1))) / 2)
            return e2 * (norm + (rt if directional else 1) * mix * t * h) ** 2

        if mode == 0:
            qmin = d / (1 - t * t * k1)
            score = 1 - V + (1 - U) * cap - 2 * U * x1 * s * t * h - cap * cost
            T = score - ((hyp(1 + Rho, 1 - Rho) * l0 + M) ** 2 + even(qmin, False)) / (
                1 - U
            )
            if T > 0:
                return 1
        m1 = high(
            (Rho - 1) * l0 - k1 * C * (t * r + l0), C * U * (t * r + l0) - k2 * l0
        )
        scale = hyp(m1, rt * (Rho - 1 + C * U) * l0)
        proj = (4 * (d - p) + 2 * k2 * C - U * C * C) * l0 - 2 * C * r * Mc
        proj += b * (
            r * r * (1 - V - U * C * C + d - C * cost)
            - 2 * U * x1 * s * h * r * (t * r + 2 * l0)
            - ((scale + rt * r * M) ** 2 + r * r * even(C, True)) / (1 - U)
        )
        return 2 if proj > 0 else -1

    return verify


def cover(c, strict):
    compare = tests(c, strict)
    for mode in (0, 1):
        stack = [((0, 1, 0, 1, 0, 1), (0, 0, 0))]
        tally = [0] * 3
        depth = 0
        while stack:
            v, d = stack.pop()
            depth = max(depth, sum(d))
            outcome = compare(
                mode,
                *(
                    interval(
                        v[2 * i], v[2 * i + 1], 1 << (d[i] + (mode if i == 0 else 0))
                    )
                    for i in range(3)
                ),
            )
            if outcome >= 0:
                tally[outcome] += 1
                continue
            check(
                sum(d) < 38 and len(stack) < 50 and sum(tally) < 100000,
                mode,
                tally,
                v,
                d,
            )
            i = min(range(3), key=lambda i: d[i] + (mode, 0, 2)[i])
            u = v[2 * i] * 2
            for p in (u, u + 1):
                stack.append(
                    (
                        v[: 2 * i] + (p, p + 1) + v[2 * i + 2 :],
                        d[:i] + (d[i] + 1,) + d[i + 1 :],
                    )
                )
        print(
            "mode",
            mode,
            "infeasible, trace, directional",
            tally,
            "maximum depth",
            depth,
            flush=True,
        )


if __name__ == "__main__":
    for begin, end, step, nr in ((0, 980, 10, 120), (980, 1050, 2, 240)):
        print("a in", begin, end, "thousandths", flush=True)
        row = table(begin, end, step, nr)
        print("upper table in units of 1e-4", row, flush=True)
        cover(row, begin == 980)
    print("Checked through 1.05.")
