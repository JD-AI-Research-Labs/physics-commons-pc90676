"""Rational checks for the stability estimates in bulk.md."""
from fractions import Fraction as Q
from math import isqrt

PI_LO, PI_HI = Q(314159,100000), Q(355,113)


def require(ok):
    if not ok:
        raise ArithmeticError("bound failed")


def constants():
    # The radial trial for LLS (26).
    a = Q(1,10)
    energy = (a*a/5 + 1 - (1-a)/2 + (1-a)**2/7) / 2
    cost = 4*PI_HI*(Q(1,2)-2*a/5)
    require(Q(3,2)**3 * 2 * energy**2 * cost < Q(1633,1000)**3)

    # The two scalar trials for FHJN (35).
    gamma = Q(17,16)
    tau = (2*gamma-1)/(2*gamma)
    terms = [(Q(1),10), (Q(4,3),-20), (Q(5,3),10)]
    require(sum(c/p for p,c in terms) == 1)
    norm = sum(c*d/(p+q-1) for p,c in terms for q,d in terms)
    h = [(Q(0), Q(1)), (gamma, -sum(c/(p-gamma) for p,c in terms))]
    h += [(p,c*gamma/(p*(p-gamma))) for p,c in terms]
    integral = sum(c*d/(p+q+Q(1,2)) for p,c in h for q,d in h)
    c1_sq = norm * integral**2 / (4*tau)
    ratio_sq = Q(3**5,16)*c1_sq
    require(Q(3,10)**3*(3*PI_LO**2)**2 > Q(2231,1000)**3*ratio_sq)
    require(Q(3,10)**3*(3*PI_LO**2)**2 > Q(2235,1000)**3*Q(1456,1000)**2)
    require(Q(3,10)**3*(3*PI_LO**2)**2 > Q(2608,1000)**3*Q(4,3))
    require(Q(9,10)**3 * 4*PI_HI/3 < Q(1451,1000)**3)
    print("Analytic trials, kinetic conversions and ion-sphere rounding verified.")


def up(x):
    return -(-x.numerator // x.denominator)


GRID = 2048
UNIT = 10**9


def pressure(a,b,k):
    # All arguments scaled by UNIT. Return an upper bound scaled by UNIT.
    if 4*k*a+b*b <= 0:
        return 0
    z = 4*b + isqrt(16*b*b+60*k*a) + 1
    d = 10*k
    return (z**4*(2*k*z-b*d))//(3*d**5) + 1


def verify(mu,k0,c0,delta,m,h,P,c):
    k = (1-delta)*k0
    require(0 < delta < 1 and 0 < m < 1 and 0 < h < 2)
    require(P > 0 and c >= 0 and k > 0 and c0 > 0)
    require(mu - Q(1,4) > c0*c0/(4*k))
    require((k*UNIT).denominator == 1)
    scaled_k = int(k*UNIT)
    cells = []
    for i in range(2*GRID):
        u = Q(i, GRID)
        v = Q(i+1, GRID)
        l, r = u*u, v*v
        x = min(Q(1),l/h**2)
        a = up(UNIT*(1-m*x*(2-x)-mu*l))
        b = up(UNIT*c0*v)
        cells.append((l,r,a,b,pressure(a,b,scaled_k)))

    fixed = 2*m*m/(3*h*h)

    def cost(j):
        # Vector field cut off at radius (j/32)^2, zero field if j=0.
        end = j*GRID//32
        total = sum(row[4] for row in cells[end:])
        radius = Q(j,32)**2
        for i in range(end):
            l,r,a,b,_ = cells[i]
            fl = P*(1-l/radius)/(1+c*l)
            fr = P*(1-r/radius)/(1+c*r)
            derivative = P*(1/radius+c)/(1+c*l)**2
            extra = delta*(-fr+r*(derivative+fl**2)/2)
            total += pressure(a + up(UNIT*extra),b,scaled_k)
        return fixed + 8*PI_HI*total/(GRID*UNIT)

    def saving(q):
        if q >= h:
            return (1-m)**2/(2*q*q)
        return ((1-m)**2/(2*h*h) + 1/(2*q*q)-1/(2*h*h)
                - m*(h*h-q*q)/h**4 + m*m*(h**6-q**6)/(6*h**8))

    # Bin intervals end at j/32. All preceding choices remain admissible.
    require(GRID % 32 == 0)
    best = cost(0)
    worst = best - saving(Q(12,32))
    for j in range(12,45):
        best = min(best,cost(j))
        worst = max(worst,best-(saving(Q(j+1,32)) if j < 44 else 0))
    print("mu =",mu,"  worst ray cost <=", Q(up(worst*10**6),10**6))
    require(worst < mu)


if __name__ == "__main__":
    constants()
    for row in [
        ("0.765","2.231","1.633","0.123","0.583","0.745","7.46","2.77"),
        ("0.745","2.235","1.58","0.127","0.577","0.748","7.23","2.67"),
        ("0.666","2.608","1.633","0.137","0.597","0.812","6.63","2.48"),
        ("0.607","2.608","1.451","0.151","0.585","0.843","5.81","1.73"),
    ]:
        verify(*map(Q,row))
