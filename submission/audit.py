"""Alternate rounding and independent subdivision for lower.py. Python 3; uses lower.py via runpy and requires python-flint for its import."""

from fractions import Fraction
from math import isqrt
from pathlib import Path
from functools import lru_cache

D = 10**21


def hull(a, b):
    if a > b:
        raise ValueError("empty")
    v = object.__new__(IntBox)
    v.a = a
    v.b = b
    return v


@lru_cache(None)
def fixed(a):
    t = Fraction(a) * D
    return t // 1, -(-t // 1)


def box(x):
    if isinstance(x, IntBox):
        return x
    return IntBox(x)


class IntBox:
    __slots__ = ("a", "b")

    def __init__(self, x, r=0):
        self.a, self.b = (x * D, x * D) if isinstance(x, int) else fixed(x)
        if r:
            w = fixed(r)[1]
            self.a -= w
            self.b += w

    def __neg__(x):
        return hull(-x.b, -x.a)

    def __add__(x, y):
        y = box(y)
        return hull(x.a + y.a, x.b + y.b)

    __radd__ = __add__

    def __sub__(x, y):
        return x + (-y)

    def __rsub__(x, y):
        return y + (-x)

    def __mul__(x, y):
        if isinstance(y, int):
            return hull(y * x.a, y * x.b) if y >= 0 else hull(y * x.b, y * x.a)
        p = (x.a * y.a, x.b * y.a, x.a * y.b, x.b * y.b)
        return hull(min(p) // D, -(-max(p) // D))

    __rmul__ = __mul__

    def __truediv__(x, y):
        if isinstance(y, int) and y > 0:
            return hull(x.a // y, -(-x.b // y))
        y = box(y)
        if y.a <= 0:
            raise ArithmeticError("nonpositive divisor")
        return x * hull(D * D // y.b, -(-(D * D) // y.a))

    def __rtruediv__(x, y):
        return box(y) / x

    def __pow__(x, n):
        if n == 0:
            return IntBox(1)
        if n % 2:
            return hull(x.a**n // D ** (n - 1), -(-(x.b**n) // D ** (n - 1)))
        return abs(x).even(n)

    def even(x, n):
        return hull(x.a**n // D ** (n - 1), -(-(x.b**n) // D ** (n - 1)))

    def __abs__(x):
        return hull(max(0, x.a, -x.b), max(abs(x.a), abs(x.b)))

    def __lt__(x, y):
        return x.b < box(y).a

    def __gt__(x, y):
        return x.a > box(y).b

    def upper(x):
        return hull(x.b, x.b)

    def is_finite(x):
        return True

    def union(x, y):
        return hull(min(x.a, y.a), max(x.b, y.b))

    def sqrt(x):
        if x.a < 0:
            raise ArithmeticError("negative")
        return hull(isqrt(x.a * D), isqrt(x.b * D) + 1)

    def nonnegative_part(x):
        return hull(max(0, x.a), max(0, x.b))

    def ceil(x):
        return hull(-(-x.a // D) * D, -(-x.b // D) * D)

    def unique_fmpz(x):
        if x.a != x.b or x.b % D:
            raise ValueError("not integral")
        return x.b // D

    def str(x, n):
        return str((x.a, x.b))


# Only arithmetic is replaced. The mathematical tests are the same.
def audit():
    import runpy

    m = runpy.run_path(str(Path(__file__).with_name("lower.py")))
    m["tests"].__globals__["R"] = IntBox
    for begin, end, step, nr in [(0, 980, 10, 120), (980, 1050, 2, 240)]:
        table = m["table"](begin, end, step, nr)
        print("directed integer ceilings", table, flush=True)
        test = m["tests"](table, begin == 980)
        for chart in (0, 1):
            # Initial box is a unit cube; scale b by 1/2 in chart 1.
            def sweep(idx, den, depth):
                outcome = test(
                    chart,
                    *(
                        m["interval"](i, i + 1, d * (2 if j == 0 and chart else 1))
                        for j, (i, d) in enumerate(zip(idx, den))
                    ),
                )
                if outcome != -1:
                    return 1
                if depth > 42:
                    raise ArithmeticError("no proof")
                j = min(range(3), key=lambda j: (den[j] * [1, 1, 2][j], -j))
                inc = list(den)
                inc[j] *= 2
                total = 0
                for b in range(2):
                    nxt = list(idx)
                    nxt[j] = 2 * idx[j] + b
                    total += sweep(nxt, inc, depth + 1)
                return total

            print(
                "alternate chart",
                chart,
                "leaves",
                sweep([0] * 3, [1] * 3, 0),
                flush=True,
            )


audit()
