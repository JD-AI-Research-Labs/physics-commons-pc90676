"""Rational certificates for proof.md, including the one-minority estimates."""
from fractions import Fraction as Q
from functools import lru_cache
from math import factorial, isqrt

SCALE = 10**7
STEPS = 1 << 16
TARGET = Q(199, 100)


def angular(parity, a, b, retained):
    # Test that the angular energy plus a/SCALE is nonnegative
    # for sigma^2 <= b/SCALE. Integer pivots in the Legendre basis.
    prev, cur = 1, 1
    for j in range(parity, parity + 2*retained + 1, 2):
        diag = a + SCALE*j*(j + 1)
        if j >= parity + 2*retained:
            num, den = diag - b, 1
        else:
            den = (2*j - 1)*(2*j + 1)*(2*j + 3)
            num = diag*den - b*((j + 1)**2*(2*j - 1) + j*j*(2*j + 3))
            if den < 0:
                num, den = -num, -den
        if j == parity:
            x, y = num, den
        else:
            c = b*b*(j - 1)**2*j*j
            d = (2*j - 1)**2*(2*j - 3)*(2*j + 1)
            x, y = num*d*cur - c*den*prev, den*d*cur
        if x <= 0:
            return False
        prev, cur = y, x
    return True


def works(R, j, parity, retained):
    # gamma = j/STEPS, sigma = R/(1 + gamma) = u/v
    m = STEPS
    u, v = R.numerator*m, R.denominator*(m + j)
    # beta = k/m rounds down the positive root of
    # 2 sigma beta^2 + (1 + gamma) beta + gamma - 1 - 2 sigma = 0.
    z = (m + j)*v
    k = (isqrt(z*z + 8*u*((m - j)*m*v + 2*u*m*m)) - z) // (4*u)
    if not 0 <= k <= m:
        raise ArithmeticError("beta")
    base = SCALE*u*u // (v*v)
    den = m*v*(m + k)
    r1 = base - (2*SCALE*j*(u*(m + k) + m*v) + den - 1) // den
    den = m*m*v
    r2 = base - (SCALE*j*(2*u*k + (m + j)*v) + den - 1) // den
    return angular(parity, min(r1, r2), base + 1, retained)


@lru_cache(maxsize=None)
def sigma_sq(R, parity, retained=4):
    lo, hi = 0, STEPS + 1
    while lo + 1 < hi:
        mid = (lo + hi) // 2
        if works(R, mid, parity, retained):
            lo = mid
        else:
            hi = mid
    if not works(R, lo, parity, retained):
        return None
    return (R*STEPS / (STEPS + lo))**2


def moment(k, s):
    return sum(Q(factorial(k), factorial(k-i)) / (2*s)**i for i in range(k + 1))


def prove(l, r):
    u = sigma_sq(r, 0)
    if u is None:
        return None
    ground = min(Q(2), 2*u/(l*l))
    if 3*ground <= TARGET + 1/r:
        return "ground"
    v = sigma_sq(r, 1)
    if v is None:
        return None
    first = max(Q(1, 2), min(ground, 2*v/(l*l)))
    if ground + 2*first > TARGET + 1/r:
        return None
    need = 2*ground + first - TARGET - 1/r
    if need <= 0:
        return "gap"
    low = (TARGET + 1/r - first)/2
    if low <= 0:
        return None
    # Upper and hypothetical lower bounds on the exact sigma^2.
    hi = r*r*ground/2
    lower = l*l*low/2
    if hi >= 9:
        return None
    s = min(l - hi/3, Q(isqrt((lower*SCALE*SCALE)//1), SCALE))
    if s <= 0:
        return None
    nu = min(Q(1), Q(1, 3) + Q(16, 270)*hi/(1 - hi/9)**2)
    m2, m4 = moment(2, s), moment(4, s)
    rms2 = r*r/4 * ((m4 - nu*m2)/(m2 - nu) + nu - 1)
    if 2*rms2*need**2 <= 1:
        return "pair"
    return None


def verify():
    start, end = Q(1, 5), Q(8)
    if 6 - 1/start > TARGET:
        raise ArithmeticError("small R")
    u = sigma_sq(end, 0)
    if u is None or 6*u/end**2 > TARGET:
        raise ArithmeticError("large R")
    print("Threefold binding at R=8 at most", 6*u/end**2)
    stat = dict(ground=0, gap=0, pair=0)
    maxdepth = 0
    stack = [(start, end, 0)]
    while stack:
        l, r, d = stack.pop()
        out = prove(l, r)
        if out is None:
            if d >= 20:
                raise ArithmeticError("unresolved", l, r)
            stack.extend([(l, (l+r)/2, d+1), ((l+r)/2, r, d+1)])
        else:
            stat[out] += 1
            maxdepth = max(maxdepth, d)
    print("Certified rational intervals", sum(stat.values()), stat)
    print("Maximum bisection depth", maxdepth)


U = Q(6, 5)


def radius(t):
    return U * t / (1 - t)


def radial(left, right):
    r = radius(left)
    a = 1 / (1 + (r / U)**2)
    mid = radius(max(left, min(Q(1, 2), right)))
    ra = mid / (1 + (mid / U)**2)
    f = a*a/2 + ra*(1 + a)/(U*U)
    return a, ra, f


def certify(x, y, h):
    a, _, f = radial(x, x + h)
    _, sa, g = radial(y, y + h)
    excess = f + g - Q(98, 100)
    if excess <= 0:
        return True
    if y + h == 1:
        return False
    r, s = radius(x + h), radius(y + h)
    return (excess * (r + s) <= 2
            and excess**2 * (r*r + s*s) <= 4 * (1 - a*sa)**2)


def verify_minority():
    stack = [(Q(0), Q(0), Q(1))]
    total, smallest = 0, 1
    while stack:
        x, y, h = stack.pop()
        if x > y:
            continue  # Symmetric ordering of the two radii
        if certify(x, y, h):
            total += 1
            smallest = min(smallest, h)
        else:
            if h <= Q(1, 2**15):
                raise ArithmeticError("unresolved", x, y, h)
            for i in (0, h/2):
                for j in (0, h/2):
                    stack.append((x + i, y + j, h/2))
    print("One electron, p >= 3, certified squares", total, "minimum side", smallest)


if __name__ == "__main__":
    verify()
    verify_minority()
