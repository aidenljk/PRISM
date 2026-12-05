// Adaptive estimator selection: numerical checks of the paper's statements (C++17, no dependencies).
//   1. Averaging iteration estimates is unbiased under adaptation; pooling the samples is not.
//   2. The allocation problem min R*C: the square-root law, the Lagrangian scan (global optimum) against brute
//      force over all mode assignments, and the fixed-point iteration.
//   3. The variance components V_Z (shared) and V_e (per sample) from within / between iteration statistics.
// Paper: papers/adaptive. Build: g++ -O2 -std=c++17 adaptive_ref.cpp -o adaptive_ref
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <random>
#include <vector>

// ---------------------------------------------------------------- 1. bias of pooled adaptive sampling
static void biasDemo() {
    std::printf("1. Adaptive sample counts: pooled mean vs mean of iteration estimates\n");
    // exact: X ~ Bernoulli(1/2); a second stage of 4 samples if the first is 1, else 1 sample
    const double pooled = .5 * (1 + 4 * .5) / 5 + .5 * (0 + .5) / 2, iter = .5 * (.5 * (1 + .5) + .5 * (0 + .5));
    std::printf("   Bernoulli(1/2), stage 2 = 4 samples after a 1, 1 sample after a 0: pooled E = %.4f, iteration mean E = %.4f (truth 0.5)\n", pooled, iter);
    // Monte Carlo: lognormal samples, 8 iterations, k_i grows with the variance seen so far
    std::mt19937_64 rng(7);
    std::lognormal_distribution<double> X(0.0, 1.0);
    const double mu = std::exp(.5);
    const int runs = 2000000;
    double sp = 0, sp2 = 0, si = 0, si2 = 0;
    for (int r = 0; r < runs; ++r) {
        double sum = 0, sq = 0, iterSum = 0; int n = 0;
        for (int i = 0; i < 8; ++i) {
            int k = 1;
            if (n >= 2) { const double m = sum / n, v = std::max(0.0, sq / n - m * m); k = std::clamp(int(std::lround(2 * v)), 1, 8); }
            double s = 0;
            for (int j = 0; j < k; ++j) { const double x = X(rng); s += x; sum += x; sq += x * x; }
            n += k; iterSum += s / k;
        }
        const double p = sum / n, it = iterSum / 8;
        sp += p; sp2 += p * p; si += it; si2 += it * it;
    }
    auto line = [&](const char* name, double s, double s2) {
        const double m = s / runs, se = std::sqrt(std::max(0.0, s2 / runs - m * m) / runs);
        std::printf("   lognormal, variance-driven counts: %-22s bias %+.5f (%+.1f standard errors)\n", name, m - mu, (m - mu) / se);
    };
    line("pooled mean", sp, sp2); line("mean of iteration means", si, si2);
}

// ---------------------------------------------------------------- 2. allocation
struct Tile { double VZ, Ve, A, P, RBD; };
struct Costs { double cPT, cBD, cU, c0, setup, kMax, nMin, nMax; };
struct Config { std::vector<char> bd; std::vector<double> k; double N; };
static double objective(const std::vector<Tile>& t, const Costs& c, const Config& g, double* Rout = nullptr, double* Cout = nullptr) {
    double R = 0, C = c.c0 + c.cU * g.N; bool any = false;
    for (size_t i = 0; i < t.size(); ++i) {
        if (g.bd[i]) { R += t[i].RBD; C += t[i].P * c.cBD; any = true; }
        else { R += t[i].VZ + t[i].A / g.N + t[i].Ve / g.k[i]; C += t[i].P * c.cPT * g.k[i]; }
    }
    if (any) C += c.setup;                    // a full light pass as soon as one tile is bidirectional
    if (Rout) *Rout = R;
    if (Cout) *Cout = C;
    return R * C;
}
// For a multiplier mu: every tile minimises R_t + mu c_t on its own; N by a one-dimensional search (it couples the
// path-traced tiles through A_t / N). allowBD = false: the all-path-traced case (no set-up cost).
static Config lagrangian(const std::vector<Tile>& t, const Costs& c, double mu, bool allowBD) {
    Config best; double bestL = 1e300;
    for (double N = c.nMin; N <= c.nMax * 1.0001; N *= 1.189207115) {
        Config g; g.N = N; g.bd.assign(t.size(), 0); g.k.assign(t.size(), 1);
        double L = mu * c.cU * N;
        for (size_t i = 0; i < t.size(); ++i) {
            const double k = std::clamp(std::sqrt(t[i].Ve / (mu * t[i].P * c.cPT)), 1.0, c.kMax);
            const double pt = t[i].VZ + t[i].A / N + t[i].Ve / k + mu * t[i].P * c.cPT * k, bd = t[i].RBD + mu * t[i].P * c.cBD;
            g.k[i] = k;
            if (allowBD && bd < pt) { g.bd[i] = 1; L += bd; } else L += pt;
        }
        if (L < bestL) { bestL = L; best = g; }
    }
    return best;
}
// Global optimum of R*C among the configurations a multiplier can produce: scan mu, then polish with mu = R / C.
static Config scan(const std::vector<Tile>& t, const Costs& c) {
    Config best; double bestF = 1e300;
    for (int allow = 0; allow < 2; ++allow)
        for (double mu = 1e-8; mu < 1e8; mu *= 1.25) {
            Config g = lagrangian(t, c, mu, allow != 0);
            for (int polish = 0; polish < 3; ++polish) {
                double R, C; const double F = objective(t, c, g, &R, &C);
                if (F < bestF) { bestF = F; best = g; }
                g = lagrangian(t, c, R / C, allow != 0);
            }
        }
    return best;
}
// The fixed-point iteration (four simultaneous rounds from an all-bidirectional start), as the renderer did before.
static Config fixedPoint(const std::vector<Tile>& t, const Costs& c) {
    Config g; g.N = c.nMin; g.bd.assign(t.size(), 1); g.k.assign(t.size(), 1);
    for (int round = 0; round < 4; ++round) {
        double R, C; objective(t, c, g, &R, &C);
        g = lagrangian(t, c, R / C, true);
    }
    return g;
}
// Brute force: every mode assignment; for each, the continuous optimum has the form k_t = clamp(s sqrt(V_t / a_t)),
// N = clamp(s sqrt(A / c_u)) for one scale s (KKT of the fixed-cost problem): a dense one-dimensional search.
static double bruteForce(const std::vector<Tile>& t, const Costs& c) {
    const size_t T = t.size();
    double best = 1e300;
    for (unsigned mask = 0; mask < (1u << T); ++mask) {
        Config g; g.bd.assign(T, 0); g.k.assign(T, 1);
        double A = 0;
        for (size_t i = 0; i < T; ++i) { g.bd[i] = (mask >> i) & 1; if (!g.bd[i]) A += t[i].A; }
        auto at = [&](double s) {
            for (size_t i = 0; i < T; ++i) g.k[i] = std::clamp(s * std::sqrt(t[i].Ve / (t[i].P * c.cPT)), 1.0, c.kMax);
            g.N = std::clamp(s * std::sqrt(A / c.cU), c.nMin, c.nMax);
            return objective(t, c, g);
        };
        double lo = 1e-6, f = 1e300, arg = 1;
        for (double s = lo; s < 1e6; s *= 1.05) { const double v = at(s); if (v < f) { f = v; arg = s; } }
        double a = arg / 1.05, b = arg * 1.05;                  // golden section around the best grid point
        for (int i = 0; i < 40; ++i) { const double m1 = a + .382 * (b - a), m2 = a + .618 * (b - a); if (at(m1) < at(m2)) b = m2; else a = m1; }
        best = std::min(best, std::min(f, at(.5 * (a + b))));
    }
    return best;
}
static void allocationDemo() {
    std::printf("2. Allocation: minimise (sum of tile variances) x (cost per iteration)\n");
    std::mt19937_64 rng(11);
    std::uniform_real_distribution<double> U(0, 1);
    auto lg = [&](double lo, double hi) { return lo * std::pow(hi / lo, U(rng)); };
    // the square-root law without bounds: min (R0 + sum V/k)(C0 + sum a k) = (sqrt(R0 C0) + sum sqrt(V a))^2
    {
        const int T = 6; double R0 = lg(.1, 10), C0 = lg(.1, 10), S = 0;
        std::vector<double> V(T), a(T), k(T);
        for (int i = 0; i < T; ++i) { V[i] = lg(.01, 10); a[i] = lg(.01, 10); S += std::sqrt(V[i] * a[i]); k[i] = std::sqrt(V[i] * C0 / (a[i] * R0)); }
        double R = R0, Cc = C0;
        for (int i = 0; i < T; ++i) { R += V[i] / k[i]; Cc += a[i] * k[i]; }
        double worst = 1e300;                                  // random perturbations never do better
        for (int trial = 0; trial < 100000; ++trial) {
            double r = R0, cc = C0;
            for (int i = 0; i < T; ++i) { const double kk = k[i] * std::exp(.5 * (U(rng) - .5)); r += V[i] / kk; cc += a[i] * kk; }
            worst = std::min(worst, r * cc);
        }
        std::printf("   square-root law: closed form %.6f, at k* %.6f, best of 100000 perturbations %.6f\n",
                    std::pow(std::sqrt(R0 * C0) + S, 2), R * Cc, worst);
    }
    double gapScan = 0, gapFixed = 0, maxScan = 0, maxFixed = 0; int worse = 0;
    const int instances = 300, T = 10;
    for (int n = 0; n < instances; ++n) {
        std::vector<Tile> t(T);
        for (Tile& x : t) x = {lg(1e-3, 1), lg(1e-3, 10), lg(1e-4, 1), 256, lg(1e-3, 3)};
        const Costs c{lg(.5, 2) * 1e-4, lg(1, 8) * 1e-4, lg(.2, 5), lg(.1, 10), lg(.1, 20), 8, .5, 16};
        const double exact = bruteForce(t, c), fs = objective(t, c, scan(t, c)), ff = objective(t, c, fixedPoint(t, c));
        gapScan += fs / exact - 1; gapFixed += ff / exact - 1;
        maxScan = std::max(maxScan, fs / exact - 1); maxFixed = std::max(maxFixed, ff / exact - 1);
        worse += ff > fs * 1.001;
    }
    std::printf("   %d random instances of %d tiles against brute force over all 2^%d assignments:\n", instances, T, T);
    std::printf("   Lagrangian scan: mean gap %.4f%%, largest %.4f%%;  fixed point (4 rounds): mean gap %.3f%%, largest %.2f%% (worse than the scan in %d)\n",
                100 * gapScan / instances, 100 * maxScan, 100 * gapFixed / instances, 100 * maxFixed, worse);
    std::vector<Tile> big(3600);
    for (Tile& x : big) x = {lg(1e-3, 1), lg(1e-3, 10), lg(1e-4, 1), 256, lg(1e-3, 3)};
    const Costs c{1e-4, 4e-4, 1, 2, 5, 8, .5, 16};
    const auto t0 = std::chrono::steady_clock::now();
    const Config g = scan(big, c);
    const double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
    int bd = 0; for (char m : g.bd) bd += m;
    std::printf("   3600 tiles (1280x720): scan in %.1f ms, %d tiles bidirectional, N = %.2f\n", ms, bd, g.N);
}

// ---------------------------------------------------------------- 3. variance components
static void componentsDemo() {
    std::printf("3. Variance components of an iteration estimate X = Z + mean of k samples\n");
    std::mt19937_64 rng(5);
    std::normal_distribution<double> G(0, 1);
    std::exponential_distribution<double> E(1);
    const double VZ = .3, Ve = 2.0; const int iterations = 200000;
    for (int k : {2, 5}) {
        double sx = 0, sx2 = 0, within = 0, half = 0;
        const int ke = (k + 1) / 2, ko = k / 2;
        for (int i = 0; i < iterations; ++i) {
            const double z = std::sqrt(VZ) * G(rng);
            double s = 0, s2 = 0, e = 0, o = 0;
            for (int j = 0; j < k; ++j) {
                const double x = z + std::sqrt(Ve) * (E(rng) - 1);          // skewed per-sample noise, variance Ve
                s += x; s2 += x * x; (j & 1 ? o : e) += x;
            }
            const double m = s / k;
            sx += m; sx2 += m * m;
            within += (s2 - k * m * m) / (k - 1);
            const double d = e / ke - o / ko;
            half += d * d / (1.0 / ke + 1.0 / ko);
        }
        const double mean = sx / iterations, var = sx2 / iterations - mean * mean, we = within / iterations;
        std::printf("   k = %d: Var(X) %.4f (model %.4f); V_e within %.4f, half-sample %.4f (truth %.1f); V_Z = Var(X) - V_e / k = %.4f (truth %.1f)\n",
                    k, var, VZ + Ve / k, we, half / iterations, Ve, var - we / k, VZ);
    }
}

int main() {
    biasDemo();
    allocationDemo();
    componentsDemo();
    return 0;
}
