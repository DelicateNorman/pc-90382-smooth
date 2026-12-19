"""Independent Cartesian field and normalized-probability check. Not interval arithmetic."""

import numpy as np
from numpy.polynomial.legendre import leggauss
from math import pi


def mask(n):
    # r* satisfies 0.015 r^3+0.432 r^2+0.665 r-1 = 0.
    root = next(
        x.real
        for x in np.roots([0.015, 0.432, 0.665, -1])
        if 0 < x.real < 1 and abs(x.imag) < 1e-9
    )
    v, w = leggauss(n)
    t = (1 + v) / 2
    y = t**4
    W = 2 * w * t**3
    r = np.r_[root * (1 - y), root + (1 - root) * y][:, None]
    wr = np.r_[root * W, (1 - root) * W][:, None]
    u = (1 - y) * pi / 3
    angle = np.concatenate(
        [u + j * 2 * pi / 3 for j in range(3)] + [-u + j * 2 * pi / 3 for j in range(3)]
    )[None, :]
    z = np.exp(1j * angle)
    a = (1 - 0.502 * r * r) * z + (0.665 * r - 0.070 * r * r + 0.015 * r**3) / z**2
    weights = 2 * r * wr * np.tile(W, 6) / 6
    assert abs(weights.sum() - 1) < 1e-13
    return (r * z).ravel(), (weights * a / abs(a)).ravel()


def score(k, weighted, a):
    pos = np.r_[0, a * np.exp(1j * np.arange(6) * pi / 3)]
    w = np.exp(1j * (pos[:, None] * k.conj()).real) * weighted
    field = w.sum(axis=1)
    assert abs(field[0]) < 1e-13
    rates = 0.25 + abs(field) ** 2
    dr = 2 * np.real(
        field.conj()[:, None] * (w @ np.stack([1j * k.real, 1j * k.imag], axis=1))
    )
    prob = rates / rates.sum()
    dp = (dr - prob[:, None] * dr.sum(axis=0)) / rates.sum()
    eig = np.linalg.eigvalsh(dp.T @ (dp / prob[:, None]))
    assert eig[1] - eig[0] < 1e-12
    return eig[0]


def sector(a, n=48):
    x, w = leggauss(n)
    r = (x[:, None] + 1) / 2
    angle = 2 * pi * np.arange(120) / 120
    k = r * np.exp(1j * angle)
    w = w[:, None] * r / 120
    phi = np.arange(6)[:, None, None] * pi / 3
    c = np.cos(angle - phi)
    field = np.exp(1j * a * r * c - 1j * phi)
    f = 3 * field.mean(axis=0) / (1j * a)
    g = 3 * r * (field * c).mean(axis=0)
    lam = 0.15
    for j in range(12):
        K = g + lam * f
        p = K.conj() / abs(K)
        X = np.real((w * p * f).sum())
        Y = np.real((w * p * g).sum())
        u = 4 * (a * X) ** 2 / 9
        lam = (Y / X) * (1 - u / (1 + u) - 6 * u / (7 + 6 * u))
    return score(k.ravel(), (w * p).ravel(), a)


for radius in (1.461593, 1.461590):
    B = sector(radius)
    vals = [score(*mask(n), radius) for n in [36, 64, 96]]
    print(
        radius,
        "sector candidate %.12f" % B,
        "witness",
        *(f"{x:.12f}" for x in vals),
        "gap %.4g" % (vals[-1] - B),
    )
    assert abs(vals[-1] - vals[-2]) < 2e-10
    if radius > 1.461591:
        assert vals[-1] > B + 1.8e-8
    else:
        assert vals[-1] < B
