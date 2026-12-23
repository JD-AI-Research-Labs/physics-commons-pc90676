#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <limits>
#include <unordered_map>
using namespace std;
using Z = long long;
using W = __int128;
using I = array<int, 3>;
using Real = array<double, 3>;
using Quad = array<Z, 4>;
using Vec = array<Z, 3>;
template <typename X> using Nine = array<X, 9>;
constexpr int N = 1 << 14;
constexpr Z M = 1LL << 30;
constexpr Z P = 1LL << 20;
constexpr int seq[3] = {1, 2, 0};
Z cnt[15] = {};

// Nuclear tangent multiplier dn/dd, split constant cn/cd, and target in thousandths.
#ifdef SIX
constexpr Z dn = 3, dd = 8, cn = 249, cd = 848, maxDual = 385, target = 970;
#else
constexpr Z dn = 1, dd = 4, cn = 83, cd = 212, maxDual = 257, target = 990;
#endif

// ceil(x / y), using truncation towards zero for negative x
Z ceildiv(W x, W y) {
    if (y <= 0)
        throw "denominator";
    W q = (x > 0 ? x + y - 1 : x) / y;
    if (q < numeric_limits<Z>::min() || q > numeric_limits<Z>::max())
        throw "quotient";
    return Z(q);
}
W powi(int i, int p) {
    W x = 1;
    while (p--)
        x *= i;
    return x;
}
Nine<Nine<Nine<Quad>>> net;
Nine<Z> weight[N + 1];
unordered_map<int, Nine<Quad>> cache;

// The inputs are floors of the degree-eight controls multiplied by M.
void initialize() {
    for (auto &a : net)
        for (auto &b : a)
            for (auto &c : b)
                for (Z &x : c)
                    if (!(cin >> x) || x < -16 * M || x > 16 * M)
                        throw "net";
    constexpr Z choose[9] = {1, 8, 28, 56, 70, 56, 28, 8, 1};
    for (int t = 0; t <= N; t++)
        for (int k = 0; k <= 8; k++)
            weight[t][k] = (powi(t, k) * powi(N - t, 8 - k) * choose[k]) >> (8 * 14 - 30);
}

// One Bernstein average. See three.md §5 for the explicit rounding allowance.
Quad reduce9(const Nine<Quad> &line, int i) {
    Quad out;
    for (int c = 0; c < 4; c++) {
        W sum = 0;
        for (int j = 0; j <= 8; j++)
            sum += W(line[j][c]) * weight[i][j];
        out[c] = Z(sum / M);
    }
    return out;
}
Quad sample(I v) {
    int key = v[0] * (N + 1) + v[1];
    auto p = cache.try_emplace(key);
    if (p.second)
        for (int z = 0; z <= 8; z++) {
            Nine<Quad> line;
            for (int x = 0; x <= 8; x++) {
                Nine<Quad> yl;
                for (int y = 0; y <= 8; y++)
                    yl[y] = net[x][y][z];
                line[x] = reduce9(yl, v[1]);
            }
            p.first->second[z] = reduce9(line, v[0]);
        }
    return reduce9(p.first->second, v[2]);
}

// Floating point is confined to suggesting parameters and diagnostics.
struct Test {
    Vec delta, lambda;
    Z p;
};
double radius(double t) { return 1.65 * t / (N - t); }
Test chooseTest(I v, int L, Real A) {
    Real r, d;
    for (int i = 0; i < 3; i++)
        r[i] = radius(v[i] + .5 * L);
    constexpr double a = 2.12, c = (dn == 1 ? .83 : .75 * .83) / a, slope = double(dn) / dd;
    double rho = (r[0] * r[0] + r[1] * r[1]) / 3, p = 0, b = 0;
    Real price;
    // Seek tangency to the distance terms at a representative set of angles.
    for (int it = 0; it < 4; it++) {
        p = a * a / (a * a + rho);
        b = c * p * p / (2 * a * a);
        for (int i = 0; i < 3; i++) {
            int j = seq[i];
            price[i] = A[i] / (2 * r[i] * r[j]) + (i == 0 ? b : 0);
            d[i] = clamp(cbrt(slope / max(1e-32, price[i])), abs(r[i] - r[j]), r[i] + r[j]);
        }
        if (d[0] > min(d[1], d[2])) {
            double l = abs(r[0] - r[1]), h = min({d[0], r[1] + r[2], r[0] + r[2]});
            for (int m = 0; m < 18; m++) {
                double t = (l + h) / 2, g = slope / (t * t * t);
                double derivative = g - price[0];
                for (int i = 1; i <= 2; i++)
                    if (d[i] < t)
                        derivative += g - price[i];
                if (derivative > 0)
                    l = t;
                else
                    h = t;
            }
            d[0] = (l + h) / 2;
        }
        rho = max(0., (r[0] * r[0] + r[1] * r[1]) / 2 - d[0] * d[0] / 4);
    }
    Test t{};
    auto near = [&](int i) { return r[i] < 110 && v[i] + L < N; };
    t.p = near(0) && near(1) ? Z(p * P) : 0;
    Real J{};
    for (int i = 0; i < 3; i++) {
        if (i)
            d[i] = max(d[i], d[0]);
        t.delta[i] = near(i) && near(seq[i]) ? Z(min(8., 1 / d[i]) * P) : 0;
        double rate = t.delta[i] / double(P);
        J[i] = slope * rate * rate * rate;
    }
    if (near(0) && near(1) && near(2)) {
        // Try dual multipliers from breakpoints of the affine bounds.
        double best = 1.e50, budget = J[0] + b + min(J[1], J[2]);
        auto propose = [&](double x, double y) {
            if (x < 0 || y < 0 || x + y > budget + 1e-8)
                return;
            Real adjust = {-x - y, x, y};
            double cost = 0.;
            for (int i = 0; i < 3; i++) {
                double g = J[i] + adjust[i], h = (i == 0 ? b : 0);
                double l = r[i] - r[seq[i]], u = r[i] + r[seq[i]];
                cost += max(A[i] + g * l * l + h * u * u, -A[i] + g * u * u + h * l * l);
            }
            if (cost < best) {
                best = cost;
                t.lambda[1] = Z(x * M);
                t.lambda[2] = Z(y * M);
            }
        };
        double x = price[1] - J[1], y = price[2] - J[2];
        for (double a0 : {0., x})
            for (double a1 : {0., y})
                propose(a0, a1);
        for (double u : {budget, J[0] - price[0]}) {
            propose(u, 0.);
            propose(0., u);
            propose(x, u - x);
            propose(u - y, y);
        }
    }
    return t;
}

// All acceptance decisions below use integers.
struct Bounds {
    Vec J;
    Z beta, constant;
};

// Round the bounds in (T6) up to the grid 1/M.
Bounds rational(Test t) {
    Bounds z;
    if (t.p < 0 || t.p > P)
        throw "p";
    for (int i = 0; i < 3; i++) {
        Z d = t.delta[i];
        if (d < 0 || d > 8 * P || t.lambda[i] < 0 || t.lambda[i] > maxDual * M)
            throw "test";
        z.J[i] = ceildiv(dn * W(M) * d * d * d, dd * W(P) * P * P);
        z.J[i] += i ? t.lambda[i] : -t.lambda[1] - t.lambda[2];
    }
    z.beta = ceildiv(W(cn) * M * t.p * t.p * 25 * 25, W(cd) * P * P * 2 * 53 * 53);
    z.J[0] = max(z.J[0], -z.beta - min(z.J[1], z.J[2]));
    z.constant = ceildiv(W(cn) * M * (P * P - 4 * P * t.p + 2 * t.p * t.p), W(cd) * P * P);
    for (auto d : t.delta)
        z.constant -= M * 3 * dn * d / (dd * P);
    return z;
}

// At one vertex apply (T10) to the sampled values of H and A.
Z evaluate(I v, Quad H, Bounds t) {
    Z total = H[0] + t.constant;
    for (int i = 0; i < 3; i++) {
        int j = seq[i];
        Z J = t.J[i], B = i == 0 ? t.beta : 0, A = H[i + 1];
        if (!J && !B) {
            total += abs(A);
            continue;
        }
        if (33 * v[i] > 5120 * (N - v[i]) || 33 * v[j] > 5120 * (N - v[j]))
            throw "radius";
        Z x = 33LL * v[i] * (N - v[j]), y = 33LL * v[j] * (N - v[i]),
          d = 20LL * (N - v[i]) * (N - v[j]);
        W den = W(d) * d;
        W a = W(x + y) * (x + y), b = W(x - y) * (x - y);
        W pos = A * den + J * b + B * a, neg = -A * den + J * a + B * b;
        total += ceildiv(max(pos, neg), den);
    }
    return total;
}

I endpoint(I v, int L, int k) {
    for (int i = 0; i < 3; i++)
        v[i] += ((k >> i) & 1) * L;
    return v;
}

// Skip only when r_0 <= r_1 <= 2 r_0 + r_2 is impossible.
bool impossible(I v, int L) {
    if (v[0] > v[1] + L)
        return true;
    if (max(v[0], v[2]) + L == N)
        return false;
    Z a = v[0] + L, b = v[1], c = v[2] + L;
    return b * (N - a) * (N - c) > (N - b) * (2 * a * (N - c) + c * (N - a));
}

void check(I v, int L, int depth) {
    if (impossible(v, L))
        return;
    if (depth >= 6) {
        Quad H[8];
        Real A{};
        for (int k = 0; k < 8; k++) {
            H[k] = sample(endpoint(v, L, k));
            for (int i = 0; i < 3; i++)
                A[i] += H[k][i + 1] / (8. * M);
        }
        Bounds t = rational(chooseTest(v, L, A));
        // Total sampling error and the interpolation error (T9).
        Z error = 4 * 500 + ceildiv(W(M) * 3 * 469 * L * L, 8LL * N * N);
        for (int i = 0; i < 3; i++) {
            if (t.J[i] || t.J[(i + 2) % 3] || (i <= 1 && t.beta)) {
                if (v[i] + L == N)
                    throw "endpoint";
                error += ceildiv(W(M) * 18 * L * L, Z(N) * (N - v[i] - L));
            }
        }
        Z worst = -100 * M;
        for (int k = 0; k < 8; k++) {
            Z cost = evaluate(endpoint(v, L, k), H[k], t) + error;
            worst = max(worst, cost);
        }
        if (1000 * W(worst) <= target * W(M)) {
            cnt[depth]++;
            return;
        }
        if (L == 1) {
            cerr << "failed " << v[0] << ' ' << v[1] << ' ' << v[2] << " value "
                 << worst / double(M) << " error " << error / double(M) << "\n";
            for (int k = 0; k < 8; k++)
                cerr << "cost " << k << ' '
                     << evaluate(endpoint(v, L, k), H[k], t) / double(M) << "\n";
            cerr << "params " << t.J[0] / double(M) << ' ' << t.J[1] / double(M) << ' '
                 << t.J[2] / double(M) << ' ' << t.beta / double(M) << "\n";
            throw "unresolved";
        }
    }
    for (int k = 0; k < 8; k++)
        check(endpoint(v, L / 2, k), L / 2, depth + 1);
}

int main() {
    initialize();
    check({0, 0, 0}, N, 0);
    cout << "Depth and number of certified cubes\n";
    for (int i = 0; i <= 14; i++)
        if (cnt[i])
            cout << i << " " << cnt[i] << "\n";
}
