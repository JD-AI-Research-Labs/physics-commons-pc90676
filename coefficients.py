"""Build the Bernstein control net and derivative bounds for the H3+ certificate."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import product
from math import comb
from pathlib import Path

SCALE = 1 << 30
B = Q(33, 20)


def indices(degree):
    return product(*(range(d + 1) for d in degree))


def weight(degree, idx):
    return comb(degree[0], idx[0]) * comb(degree[1], idx[1]) * comb(degree[2], idx[2])


def shifted(idx, i, step):
    key = list(idx)
    key[i] += step
    return tuple(key)


def elevate(p, degree):
    extra = tuple(8 - d for d in degree)
    h = defaultdict(int)
    for k in indices(extra):
        w = weight(extra, k)
        for t, val in p.items():
            h[tuple(a + b for a, b in zip(k, t))] += val * w
    return h


def mul(p, q):
    out = defaultdict(int)
    for a, x in p.items():
        for b, y in q.items():
            out[tuple(i + j for i, j in zip(a, b))] += x*y
    return out


def derivative(p, j):
    out = defaultdict(int)
    for a, x in p.items():
        if a[j]:
            out[shifted(a, j, -1)] += a[j] * x / B
        out[a] -= (4 - a[j]) * x / B
    return elevate(out, shifted((4, 4, 4), j, 1))


def components():
    values = list(map(int, Path(__file__).with_name("field.txt").read_text().split()))
    if len(values) != 160:
        raise ValueError("wrong number of field coefficients")
    it = iter(values)
    u = [defaultdict(int) for _ in range(3)]
    deg = (4, 4, 4)
    for i, j, k in indices(deg):
        if i:
            c = Q(next(it), 100000) * weight(deg, (i, j, k))
            u[0][i, j, k] = u[1][j, i, k] = c
    for k, i, j in indices(deg):
        if k and i <= j:
            c = Q(next(it), 100000) * weight(deg, (i, j, k))
            u[2][i, j, k] = u[2][j, i, k] = c

    v = [{a: weight(deg, a) - p[a] for a in indices(deg)} for p in u]
    parts = [defaultdict(int) for _ in range(4)]
    for i in range(3):
        j = (i + 1) % 3
        quot = elevate({shifted(a, i, -1): x / B for a, x in u[i].items() if a[i]}, deg)
        square = mul(v[i], v[i])
        cross = mul(v[i], v[j])
        dii = derivative(u[i], i)
        dij = derivative(u[i], j)
        dji = derivative(u[j], i)
        for a in indices((8, 8, 8)):
            parts[0][a] += quot[a] + (square[a] + dii[a]) * Q(1, 2)
            parts[i + 1][a] = cross[a] + (dij[a] + dji[a]) * Q(1, 2)
    return {a: tuple(p[a] / Q(weight((8, 8, 8), a)) for p in parts)
            for a in indices((8, 8, 8))}


def main():
    net = components()
    for i in range(3):
        for a, p in net.items():
            if a[i] <= 7:
                q = net[shifted(a, i, 1)]
                if 8 * sum(abs(x - y) for x, y in zip(q, p)) > 72:
                    raise ArithmeticError("first derivative")
            if a[i] <= 6:
                z = net[shifted(a, i, 2)]
                if 56 * sum(abs(x - 2*y + w) for x, y, w in zip(p, q, z)) > 469:
                    raise ArithmeticError("second derivative")
    for a in indices((8, 8, 8)):
        print(*(int(x * SCALE // 1) for x in net[a]))


if __name__ == "__main__":
    main()
