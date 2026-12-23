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


GRID = 512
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
    require(P > 0 and c > 0 and k > 0 and c0 > 0)
    require(mu - Q(1,4) > c0*c0/(4*k))
    require((k*UNIT).denominator == 1)
    scaled_k = int(k*UNIT)
    cells = []
    # Uniform lower bound -curvature for A'' on either side of a cutoff.
    curvature = (4*m/h**2 + 2*mu
                 + delta*P*(Q(8,3)**2 + c)*(Q(8,3) + 5*P/(2*c)))
    for i in range(2*GRID+1):
        u = Q(i, GRID)
        r = u*u
        x = min(Q(1),r/h**2)
        a = up(UNIT*(1-m*x*(2-x)-mu*r + curvature/(8*GRID**2)))
        b = up(UNIT*c0*u)
        cells.append((r,a,b,pressure(a,b,scaled_k)))

    fixed = 2*m*m/(3*h*h)

    def adjustment(j):
        # Replace the baseline trapezoids on [0,j/GRID] by the active ones.
        radius = cells[j][0]
        total = 0
        for i in range(j+1):
            r,a,b,base = cells[i]
            f = P*(1-r/radius)/(1+c*r)
            derivative = P*(1/radius+c)/(1+c*r)**2
            extra = delta*(-f+r*(derivative+f**2)/2)
            weight = 1 if i in (0,j) else 2
            total += weight*(pressure(a + up(UNIT*extra),b,scaled_k)-base)
        return total

    def saving(q):
        if q >= h:
            return (1-m)**2/(2*q*q)
        return ((1-m)**2/(2*h*h) + 1/(2*q*q)-1/(2*h*h)
                - m*(h*h-q*q)/h**4 + m*m*(h**6-q**6)/(6*h**8))

    def cost(j,adjust):
        base = cells[0][3]+cells[j][3]+2*sum(row[3] for row in cells[1:j])
        return fixed + 4*PI_HI*(base+adjust)/(GRID*UNIT)

    # Cutoffs start at 3/8 and end at 3/2, in steps of 1/256.
    require(GRID == 512)
    best = 0
    worst = cost(192,best)-saving(Q(3,8))
    for j in range(192,769,2):
        best = min(best,adjustment(j))
        if j < 768:
            worst = max(worst,cost(j+2,best)-saving(Q(j+2,GRID)))
        else:
            worst = max(worst,cost(2*GRID,best))
    print("mu =",mu,"  worst ray cost <=", Q(up(worst*10**6),10**6), flush=True)
    require(worst < mu)


if __name__ == "__main__":
    constants()
    for row in [
        ("0.752","2.231","1.633","0.141","0.617","0.781","6.507","2.339"),
        ("0.731","2.235","1.58","0.144","0.611","0.785","6.374","2.263"),
        ("0.659","2.608","1.633","0.146","0.615","0.835","6.232","2.35"),
        ("0.598","2.608","1.451","0.158","0.593","0.846","5.778","2.07"),
    ]:
        verify(*map(Q,row))
