"""Occupation and moment tests for the two-centre part of six.md."""
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path
from runpy import run_path

two = run_path(str(Path(__file__).with_name("check.py")))
sigma_sq = two["sigma_sq"]
moment = two["moment"]
SCALE = two["SCALE"]


def sqrt_floor(x):
    return Q(isqrt((x*SCALE*SCALE)//1), SCALE)


def moment_limit(l, r, binding, odd=False):
    upper = r*r*binding/2
    root = sqrt_floor(upper) + Q(1, SCALE)
    if odd:
        w = min(l/2, max(l - 1 - upper/5, l - 1 - root))
        nu = Q(1)
        if upper < 25:
            nu = min(nu, Q(3, 5) + Q(48, 1750)*upper/(1 - upper/25)**2)
    else:
        hydrogen = Q(1, 2) + 1/(1 + r)
        w = min(sqrt_floor(l*l*hydrogen/2), max(l - upper/3, l - root))
        nu = Q(1)
        if upper < 9:
            nu = min(nu, Q(1, 3) + Q(16, 270)*upper/(1 - upper/9)**2)
    if w <= 0:
        return None
    m2, m4 = moment(2, w), moment(4, w)
    return r*r/4 * ((m4 - nu*m2)/(m2 - nu) + nu - 1)


def test(l, r, n, p, target):
    g = min(Q(2), 2*sigma_sq(r, 0, 12)/l**2)
    limit = target + (p - 1)/r
    if n*g <= limit:
        return "ground"
    f = max(Q(1, 2), min(g, 2*sigma_sq(r, 1, 12)/l**2))
    if 2*g + (n-2)*f <= limit:
        return "gap"
    mg = moment_limit(l, r, g)
    if mg is None:
        return None
    cg = sqrt_floor(1/(2*mg))
    if g + (n-1)*f <= limit and 2*g + (n-2)*f - 2*cg/p <= limit:
        return "pair"
    if n != 3:
        return None
    mo = moment_limit(l, r, f, odd=True)
    if mo is None:
        return None
    cq = sqrt_floor(1/(4*max(mg, mo)))
    for j in range(21):
        z = Q(j, 20)
        cost = max(
            i*g + k*f + (3-i-k)*Q(1, 2)
            - Q(2, p)*(z*cg*(i == 2) + (1-z)*cq*((i+k)*(i+k-1)//2))
            for i in range(3) for k in range(min(2, 3-i) + 1))
        if cost <= limit:
            return "both"
    return None


def verify(n, p, target):
    start, end = Q(1, 5), Q(80)
    if 2*n - (p-1)/start > target:
        raise ArithmeticError("small R")
    if 2*n*sigma_sq(end, 0, 12)/end**2 > target:
        raise ArithmeticError("large R")
    stat = dict(ground=0, gap=0, pair=0, both=0)
    stack = [(start, end, 0)]
    while stack:
        l, r, depth = stack.pop()
        out = test(l, r, n, p, target)
        if out is None:
            if depth >= 20:
                raise ArithmeticError("unresolved", l, r)
            stack.extend([(l, (l+r)/2, depth+1), ((l+r)/2, r, depth+1)])
        else:
            stat[out] += 1
    print("n =", n, "p =", p, "pair target", target, "intervals", stat)
    return target * Q(p*p, 4)


if __name__ == "__main__":
    a = verify(4, 2, Q(16, 5))
    b = verify(3, 3, Q(31, 20))
    c = Q(16, 9) * 2 * Q(97, 100)  # Requires the separate C++ check with -DSIX.
    print("Binding bounds for (4,2), (3,3), (2,4)", a, b, c)
    if max(a, b, c) > 5*Q(7, 10):
        raise ArithmeticError("six particles")
