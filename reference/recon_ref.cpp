// Wavelength reconnection: reference implementation on a canonical scene (C++17, no dependencies).
//
// A pinhole camera in air looks through a wavy, dispersive water surface at a diffuse floor with a fine spectral
// stripe pattern. Three estimators of the same image (three sensor channels):
//   single     one wavelength per camera sample (plain spectral path tracing): the ground truth generator;
//   collapse   hero-wavelength packets of C = 4 wavelengths that collapse to the hero at the dispersive refraction;
//   reconnect  the paper's estimator: every wavelength of the packet is reconnected to the hero's floor point x1
//              through its own refracted path, weighted by the balance heuristic over the hero choices, and
//              splatted at its own film point.
// The program checks that `reconnect` is unbiased (z-scores against the reference) and measures its variance and
// cost against `collapse`. Paper: papers/reconnection. Build: g++ -O2 -std=c++17 -fopenmp recon_ref.cpp -o recon_ref
#define _USE_MATH_DEFINES
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <random>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

// ---- forward-mode automatic differentiation with two directions (the surface coordinates a, b)
struct D2 { double v, a, b; };
static D2 operator+(D2 x, D2 y) { return {x.v + y.v, x.a + y.a, x.b + y.b}; }
static D2 operator-(D2 x, D2 y) { return {x.v - y.v, x.a - y.a, x.b - y.b}; }
static D2 operator*(D2 x, D2 y) { return {x.v * y.v, x.a * y.v + x.v * y.a, x.b * y.v + x.v * y.b}; }
static D2 operator/(D2 x, D2 y) { double i = 1 / y.v; return {x.v * i, (x.a - x.v * i * y.a) * i, (x.b - x.v * i * y.b) * i}; }
static D2 operator*(D2 x, double s) { return {x.v * s, x.a * s, x.b * s}; }
static D2 con(double c) { return {c, 0, 0}; }
static D2 sqrtD(D2 x) { double r = std::sqrt(x.v); return {r, x.a / (2 * r), x.b / (2 * r)}; }
static D2 sinD(D2 x) { double c = std::cos(x.v); return {std::sin(x.v), c * x.a, c * x.b}; }
struct V3 { D2 x, y, z; };
static V3 operator+(V3 p, V3 q) { return {p.x + q.x, p.y + q.y, p.z + q.z}; }
static V3 operator-(V3 p, V3 q) { return {p.x - q.x, p.y - q.y, p.z - q.z}; }
static V3 operator*(V3 p, D2 s) { return {p.x * s, p.y * s, p.z * s}; }
static D2 dot(V3 p, V3 q) { return p.x * q.x + p.y * q.y + p.z * q.z; }
static V3 unit(V3 p) { D2 l = sqrtD(dot(p, p)); return {p.x / l, p.y / l, p.z / l}; }
struct P3 { double x, y, z; };                      // plain vectors (values, or one derivative direction)
static P3 val(V3 p) { return {p.x.v, p.y.v, p.z.v}; }
static P3 da(V3 p) { return {p.x.a, p.y.a, p.z.a}; }
static P3 db(V3 p) { return {p.x.b, p.y.b, p.z.b}; }
static double dot(P3 p, P3 q) { return p.x * q.x + p.y * q.y + p.z * q.z; }
static P3 cross(P3 p, P3 q) { return {p.y * q.z - p.z * q.y, p.z * q.x - p.x * q.z, p.x * q.y - p.y * q.x}; }
static P3 add(P3 p, P3 q, double s) { return {p.x + s * q.x, p.y + s * q.y, p.z + s * q.z}; }

// ---- spectrum: wavelengths in nanometres, hero packets
constexpr int C = 4;
constexpr double LMIN = 380, LMAX = 730;
static double wavelength(double u) { return LMIN + (LMAX - LMIN) * u; }             // uniform density
constexpr double PDF_L = 1.0 / (LMAX - LMIN);
static double gauss(double l, double mu, double s) { double t = (l - mu) / s; return std::exp(-.5 * t * t); }
static void sensor(double l, double out[3]) {       // three smooth sensor responses (red, green, blue)
    out[0] = gauss(l, 600, 40); out[1] = gauss(l, 550, 40); out[2] = gauss(l, 450, 30);
}
// ---- scene
struct Scene {
    double dispersion = 1;                          // 1 = water; larger values exaggerate the dispersion
    double waves = 1;                               // amplitude scale of the surface waves (0 = flat)
    double depth = 2.0, camY = 1.5, stripe = .02, absorb = 1;
    int W = 256, H = 144;
    double tanX = .45, tanY = .45 * 144.0 / 256.0;
    P3 fwd, right, up;                              // camera frame
    Scene() {
        double pitch = .6;                          // radians below the horizon, looking along +z
        fwd = {0, -std::sin(pitch), std::cos(pitch)}; right = {1, 0, 0}; up = cross(fwd, right);
    }
    double index(double l) const {                  // water (Cauchy fit); the spread around 550 nm scaled
        auto n = [](double x) { double m = x * 1e-3; return 1.32432 + .0030457 / (m * m); };
        return n(550) + dispersion * (n(l) - n(550));
    }
    double absorption(double l) const { return absorb * (.02 + .5 * gauss(l, 730, 90)); }   // per unit length, red is absorbed
    // floor reflectance: stripes along z whose spectral peak alternates between three colours
    double reflectance(P3 x, double l) const {
        int band = int(std::floor(x.x / stripe)) + 7 * int(std::floor(x.z / (4 * stripe)));
        int c = ((band % 3) + 3) % 3;
        return .08 + .8 * gauss(l, c == 0 ? 610 : c == 1 ? 540 : 460, 28);
    }
    // wave normal at the surface point (a, 0, b), with derivatives
    V3 normal(D2 a, D2 b) const {
        D2 hx = con(0), hz = con(0);
        const double kx[3] = {5.1, -3.3, 8.7}, kz[3] = {2.9, 6.1, -4.2}, amp[3] = {.010, .008, .004}, ph[3] = {.3, 1.7, 4.1};
        for (int i = 0; i < 3; ++i) {
            // height = amp sin(theta + pi/2 shift): slopes are amp k cos(theta) = amp k sin(theta + pi/2)
            D2 th = a * kx[i] + b * kz[i] + con(ph[i] + 1.5707963267948966);
            D2 s = sinD(th) * (waves * amp[i]);
            hx = hx + s * kx[i]; hz = hz + s * kz[i];
        }
        return unit(V3{con(0) - hx, con(1), con(0) - hz});
    }
};
// Refraction of the camera ray through the surface point s = (a, 0, b): direction in the water and Fresnel
// reflectance, differentiable in (a, b). False at total internal reflection or a back-facing wave normal.
static bool refract(const Scene& sc, D2 a, D2 b, double n, V3& t, double& fresnel) {
    V3 s{a, con(0), b}, cam{con(0), con(sc.camY), con(0)};
    V3 d = unit(s - cam), nrm = sc.normal(a, b);
    D2 ci = con(0) - dot(d, nrm);
    if (!(ci.v > 1e-6)) return false;
    double eta = 1 / n;
    D2 s2 = (con(1) - ci * ci) * (eta * eta);
    if (s2.v >= 1) return false;
    D2 ct = sqrtD(con(1) - s2);
    t = d * con(eta) + nrm * (ci * eta - ct);
    double rs = (ci.v - n * ct.v) / (ci.v + n * ct.v), rp = (n * ci.v - ct.v) / (n * ci.v + ct.v);
    fresnel = .5 * (rs * rs + rp * rp);
    return true;
}

// One wavelength's path through the surface point (a, b): floor point, film point, Jacobian, gain and hero density.
struct Lane { bool ok = false; double a = 0, b = 0, px = 0, py = 0, tau = 0, D = 0, gain = 0, dens = 0; P3 x1{}; };
static Lane lane(const Scene& sc, double a, double b, double l) {
    Lane L; L.a = a; L.b = b;
    const double n = sc.index(l);
    V3 t; double F;
    if (!refract(sc, D2{a, 1, 0}, D2{b, 0, 1}, n, t, F) || !(t.y.v < -1e-9)) return L;
    L.tau = -sc.depth / t.y.v;
    const P3 tv = val(t);
    L.x1 = {a + L.tau * tv.x, -sc.depth, b + L.tau * tv.z};
    // film point of the surface point (pixels) and d(film area) / d(surface area)
    const P3 rel{a, -sc.camY, b};
    const double Lc = std::sqrt(dot(rel, rel)), z = dot(rel, sc.fwd);
    if (!(z > 1e-9)) return L;
    L.px = (.5 + .5 * dot(rel, sc.right) / (z * sc.tanX)) * sc.W;
    L.py = (.5 + .5 * dot(rel, sc.up) / (z * sc.tanY)) * sc.H;
    const double K = (sc.W / (2 * sc.tanX)) * (sc.H / (2 * sc.tanY)), cosS = sc.camY / Lc, cosC = z / Lc;
    const double dpds = K * cosS / (Lc * Lc * cosC * cosC * cosC);
    // x = s + tau t(s): |det[e1 + tau t_a, e2 + tau t_b, t]| = volume per unit (da db dtau)
    const P3 A = add(P3{1, 0, 0}, da(t), L.tau), B = add(P3{0, 0, 1}, db(t), L.tau);
    const double G = std::fabs(dot(A, cross(B, tv)));
    if (!(G > 1e-12)) return L;
    L.D = dpds * std::fabs(tv.y) / G;                                    // film area per unit floor area
    L.gain = L.D * (1 - F) / (n * n) * std::exp(-sc.absorption(l) * L.tau);
    const bool inside = L.px >= 0 && L.py >= 0 && L.px < sc.W && L.py < sc.H;
    L.dens = inside ? L.D : 0;                                           // q = one hero sample per unit pixel area
    L.ok = true;
    return L;
}
// Newton's method on the surface point whose refracted ray (index n) passes through x1, started at (a, b). The two
// residual components are taken in a basis across the direction from the START point to x1: the map
// (wavelength, start) -> root is then a function of this solve's own inputs and does not depend on which wavelength
// of the packet is the hero (the closure argument of the paper needs exactly that).
static bool solve(const Scene& sc, double n, P3 x1, double& a, double& b, long long& solves) {
    ++solves;
    const P3 u0{x1.x - a, x1.y, x1.z - b};
    const double ul = std::sqrt(dot(u0, u0));
    const P3 un{u0.x / ul, u0.y / ul, u0.z / ul};
    P3 f1 = cross(un, std::fabs(un.y) < .9 ? P3{0, 1, 0} : P3{1, 0, 0});
    const double fl = std::sqrt(dot(f1, f1)); f1 = {f1.x / fl, f1.y / fl, f1.z / fl};
    const P3 f2 = cross(un, f1);
    const double a0 = a, b0 = b, reach = .25 * ul + .05;
    for (int it = 0; it < 30; ++it) {
        V3 t; double F;
        if (!refract(sc, D2{a, 1, 0}, D2{b, 0, 1}, n, t, F)) return false;
        const V3 s{D2{a, 1, 0}, con(0), D2{b, 0, 1}}, X{con(x1.x), con(x1.y), con(x1.z)};
        const V3 r = t - unit(X - s);
        const P3 rv = val(r), ra = da(r), rb = db(r);
        const double R1 = dot(rv, f1), R2 = dot(rv, f2), j11 = dot(ra, f1), j12 = dot(rb, f1), j21 = dot(ra, f2), j22 = dot(rb, f2);
        const double det = j11 * j22 - j12 * j21;
        if (!(std::fabs(det) > 1e-30)) return false;
        const double sa = -(j22 * R1 - j12 * R2) / det, sb = -(j11 * R2 - j21 * R1) / det;
        a += sa; b += sb;
        if ((a - a0) * (a - a0) + (b - b0) * (b - b0) > reach * reach) return false;
        if (sa * sa + sb * sb < 1e-26) return true;
    }
    return false;
}
struct Stats { long long samples = 0, reconnected = 0, solves = 0, rotations = 0, mismatches = 0; double shift = 0; };
enum Mode { SINGLE, COLLAPSE, RECONNECT };
static bool gFullClosure = false, gRotate = false;
// The family of roots (one per wavelength) through x1 that contains the root (a, b) of lane h, or false.
//  anchor closure (default): the anchor is the lane of the smallest wavelength - a property of the packet, not of
//    the hero. r = N_anchor(root of h); s_i = N_i(r); accepted iff N_anchor(s_i) = r for every i and s_h is the
//    root it started from. 2C - 2 solves.
//  full closure: s_k = N_k(root of h), then every ordered pair N_j(s_i) = s_j. C (C - 1) solves.
static bool family(const Scene& sc, const double* lam, int h, double a, double b, P3 x1, double* ra, double* rb, long long& solves) {
    const double tol = 1e-7 * (1 + std::sqrt((x1.x - a) * (x1.x - a) + x1.y * x1.y + (x1.z - b) * (x1.z - b)));
    auto same = [&](double pa, double pb, double qa, double qb) { return std::hypot(pa - qa, pb - qb) < tol; };
    if (gFullClosure) {
        ra[h] = a; rb[h] = b;
        for (int k = 0; k < C; ++k) if (k != h) { ra[k] = a; rb[k] = b; if (!solve(sc, sc.index(lam[k]), x1, ra[k], rb[k], solves)) return false; }
        for (int i = 0; i < C; ++i) if (i != h) for (int j = 0; j < C; ++j) if (j != i) {
            double qa = ra[i], qb = rb[i];
            if (!solve(sc, sc.index(lam[j]), x1, qa, qb, solves) || !same(qa, qb, ra[j], rb[j])) return false;
        }
        return true;
    }
    int A = 0;
    for (int k = 1; k < C; ++k) if (lam[k] < lam[A]) A = k;
    ra[A] = a; rb[A] = b;
    if (h != A && !solve(sc, sc.index(lam[A]), x1, ra[A], rb[A], solves)) return false;
    for (int i = 0; i < C; ++i) if (i != A) {
        ra[i] = ra[A]; rb[i] = rb[A];
        if (!solve(sc, sc.index(lam[i]), x1, ra[i], rb[i], solves)) return false;
        if (i == h) { if (!same(ra[i], rb[i], a, b)) return false; continue; }      // (N_anchor(s_h) = r was the first solve)
        double qa = ra[i], qb = rb[i];
        if (!solve(sc, sc.index(lam[A]), x1, qa, qb, solves) || !same(qa, qb, ra[A], rb[A])) return false;
    }
    return true;
}
// One iteration: one camera sample per pixel; contributions are added to img (3 channels per pixel).
static void iteration(const Scene& sc, Mode mode, std::mt19937_64& rng, std::vector<double>& img, Stats& st) {
    std::uniform_real_distribution<double> U(0, 1);
    auto deposit = [&](double px, double py, double l, double value) {
        const int i = int(std::floor(px)), j = int(std::floor(py));
        if (i < 0 || j < 0 || i >= sc.W || j >= sc.H) return;
        double s[3]; sensor(l, s);
        double* p = &img[3 * (size_t(j) * sc.W + i)];
        for (int c = 0; c < 3; ++c) p[c] += s[c] * value;
    };
    for (int y = 0; y < sc.H; ++y) for (int x = 0; x < sc.W; ++x) {
        const double px = x + U(rng), py = y + U(rng), u = U(rng);
        const P3 d = add(add(sc.fwd, sc.right, (2 * px / sc.W - 1) * sc.tanX), sc.up, (2 * py / sc.H - 1) * sc.tanY);
        if (!(d.y < -1e-9)) continue;
        const double tc = -sc.camY / d.y, a = tc * d.x, b = tc * d.z;
        double lam[C];
        for (int k = 0; k < C; ++k) { double v = u + double(k) / C; lam[k] = wavelength(v - std::floor(v)); }
        const Lane hero = lane(sc, a, b, lam[0]);
        ++st.samples;
        if (!hero.ok) continue;
        // the hero alone: F / (p_lambda rho_0) = gain / (p_lambda D) (also the fallback of a failed reconnection)
        auto heroOnly = [&] { deposit(px, py, lam[0], hero.gain / hero.D * sc.reflectance(hero.x1, lam[0]) / M_PI / PDF_L); };
        if (mode != RECONNECT) { heroOnly(); continue; }
        double ra[C], rb[C];
        if (!family(sc, lam, 0, a, b, hero.x1, ra, rb, st.solves)) { heroOnly(); continue; }
        Lane L[C];
        double Z = 0;
        for (int k = 0; k < C; ++k) {
            L[k] = lane(sc, ra[k], rb[k], lam[k]);
            // (the solved point must refract onto x1 itself - the full condition, not the solver's two components;
            // a lane without a path leaves the sum)
            if (L[k].ok && std::hypot(L[k].x1.x - hero.x1.x, L[k].x1.z - hero.x1.z) > 1e-6 * (1 + L[k].tau)) L[k].ok = false;
            if (L[k].ok) Z += L[k].dens;
        }
        if (!L[0].ok || !(L[0].dens > 0) || !(Z > 0)) { heroOnly(); continue; }
        ++st.reconnected;
        for (int k = 0; k < C; ++k) {
            if (!L[k].ok || !(L[k].dens > 0)) continue;
            deposit(L[k].px, L[k].py, lam[k], L[k].gain * sc.reflectance(hero.x1, lam[k]) / M_PI / (PDF_L * Z));
            if (k) st.shift += std::hypot(L[k].px - px, L[k].py - py) / (C - 1);
        }
        // self-test: the same family must come out, accepted, when any other member is the hero
        if (gRotate) for (int h = 1; h < C; ++h) {
            double qa[C], qb[C]; long long extra = 0;
            ++st.rotations;
            bool ok = family(sc, lam, h, ra[h], rb[h], hero.x1, qa, qb, extra);
            for (int k = 0; k < C && ok; ++k) ok = std::hypot(qa[k] - ra[k], qb[k] - rb[k]) < 1e-6;
            if (!ok) ++st.mismatches;
        }
    }
}
struct Result { std::vector<double> mean, var; double seconds = 0, total[3] = {0, 0, 0}, totalVar[3] = {0, 0, 0}; long long n = 0; Stats st; };
static Result run(const Scene& sc, Mode mode, int iterations, unsigned long long seed) {
    const size_t N = size_t(3) * sc.W * sc.H;
    Result r; r.mean.assign(N, 0); r.var.assign(N, 0); r.n = iterations;
    const auto t0 = std::chrono::steady_clock::now();
#pragma omp parallel
    {
        std::vector<double> img(N), sum(N, 0), sq(N, 0);
        double ts[3] = {0, 0, 0}, tq[3] = {0, 0, 0};
        Stats st;
#pragma omp for schedule(dynamic, 1) nowait
        for (int it = 0; it < iterations; ++it) {
            std::mt19937_64 rng(seed * 0x9E3779B97F4A7C15ull + it * 0xD1B54A32D192ED03ull + 12345);
            std::fill(img.begin(), img.end(), 0.0);
            iteration(sc, mode, rng, img, st);
            double t[3] = {0, 0, 0};
            for (size_t i = 0; i < N; ++i) { sum[i] += img[i]; sq[i] += img[i] * img[i]; t[i % 3] += img[i]; }
            for (int c = 0; c < 3; ++c) { ts[c] += t[c]; tq[c] += t[c] * t[c]; }
        }
#pragma omp critical
        {
            for (size_t i = 0; i < N; ++i) { r.mean[i] += sum[i]; r.var[i] += sq[i]; }
            r.st.samples += st.samples; r.st.reconnected += st.reconnected; r.st.shift += st.shift;
            r.st.solves += st.solves; r.st.rotations += st.rotations; r.st.mismatches += st.mismatches;
            for (int c = 0; c < 3; ++c) { r.total[c] += ts[c]; r.totalVar[c] += tq[c]; }
        }
    }
    for (size_t i = 0; i < N; ++i) {
        r.mean[i] /= iterations;
        r.var[i] = std::max(0.0, r.var[i] / iterations - r.mean[i] * r.mean[i]) * iterations / std::max(1, iterations - 1);
    }
    for (int c = 0; c < 3; ++c) {          // mean image total and the variance of that mean, from the iterations' totals
        r.total[c] /= iterations;
        r.totalVar[c] = std::max(0.0, r.totalVar[c] / iterations - r.total[c] * r.total[c]) / std::max(1, iterations - 1);
    }
    r.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    return r;
}

static void writePpm(const char* path, const Scene& sc, const std::vector<double>& img, double white) {
    FILE* f = std::fopen(path, "wb");
    if (!f) return;
    std::fprintf(f, "P6\n%d %d\n255\n", sc.W, sc.H);
    for (int y = sc.H - 1; y >= 0; --y) for (int x = 0; x < sc.W; ++x) for (int c = 0; c < 3; ++c) {
        const double v = std::pow(std::clamp(img[3 * (size_t(y) * sc.W + x) + c] / white, 0.0, 1.0), 1 / 2.2);
        std::fputc(int(v * 255 + .5), f);
    }
    std::fclose(f);
}
int main(int argc, char** argv) {
    Scene sc;
    int spp = 256, refSpp = 2048;
    const char* ppm = nullptr;
    for (int i = 1; i < argc; ++i) {
        if (!std::strncmp(argv[i], "dispersion=", 11)) sc.dispersion = std::atof(argv[i] + 11);
        else if (!std::strncmp(argv[i], "waves=", 6)) sc.waves = std::atof(argv[i] + 6);
        else if (!std::strncmp(argv[i], "spp=", 4)) spp = std::atoi(argv[i] + 4);
        else if (!std::strncmp(argv[i], "ref=", 4)) refSpp = std::atoi(argv[i] + 4);
        else if (!std::strncmp(argv[i], "stripe=", 7)) sc.stripe = std::atof(argv[i] + 7);
        else if (!std::strncmp(argv[i], "ppm=", 4)) ppm = argv[i] + 4;
        else if (!std::strcmp(argv[i], "closure=full")) gFullClosure = true;
        else if (!std::strcmp(argv[i], "closure=anchor")) gFullClosure = false;
        else if (!std::strcmp(argv[i], "rotate=1")) gRotate = true;
        else { std::fprintf(stderr, "usage: recon_ref [dispersion=1] [waves=1] [stripe=.02] [spp=256] [ref=2048] [closure=anchor|full] [rotate=1] [ppm=prefix]\n"); return 2; }
    }
    std::printf("scene: %dx%d, dispersion x%g (n(380)-n(730) = %.4f), waves x%g, stripe %g, C = %d wavelengths\n",
                sc.W, sc.H, sc.dispersion, sc.index(380) - sc.index(730), sc.waves, sc.stripe, C);
    const Result ref = run(sc, SINGLE, refSpp, 1), col = run(sc, COLLAPSE, spp, 2), rec = run(sc, RECONNECT, spp, 3);
    const size_t N = ref.mean.size();
    double avg = 0;
    for (double v : ref.mean) avg += v;
    avg /= double(N);
    const double eps = 1e-4 * avg * avg;
    auto report = [&](const char* name, const Result& r) {
        // per-sample relative variance, and z-scores of the mean against the reference (both with their standard errors)
        double relVar = 0, zSum = 0, zSq = 0, zMax = 0;
        long long big = 0, counted = 0;
        for (size_t i = 0; i < N; ++i) {
            relVar += r.var[i] / (ref.mean[i] * ref.mean[i] + eps);
            const double se2 = r.var[i] / double(r.n) + ref.var[i] / double(ref.n);
            if (se2 > 0) {
                const double z = (r.mean[i] - ref.mean[i]) / std::sqrt(se2);
                zSum += z; zSq += z * z; zMax = std::max(zMax, std::fabs(z)); big += std::fabs(z) > 3; ++counted;
            }
        }
        relVar /= double(N);
        std::printf("%-9s %5lld spp  %7.2f s  %6.3f us/sample  rel. variance per sample %.5f\n", name, r.n, r.seconds,
                    1e6 * r.seconds / (double(r.n) * sc.W * sc.H), relVar);
        std::printf("          z-scores vs reference: mean %+.4f  rms %.4f  max %.2f  |z|>3: %.3f%%   image totals: %+.3f %+.3f %+.3f sigma\n",
                    zSum / double(counted), std::sqrt(zSq / double(counted)), zMax, 100.0 * double(big) / double(counted),
                    (r.total[0] - ref.total[0]) / std::sqrt(r.totalVar[0] + ref.totalVar[0]), (r.total[1] - ref.total[1]) / std::sqrt(r.totalVar[1] + ref.totalVar[1]),
                    (r.total[2] - ref.total[2]) / std::sqrt(r.totalVar[2] + ref.totalVar[2]));
        return relVar;
    };
    std::printf("reference %5lld spp  %7.2f s (one wavelength per sample)\n", ref.n, ref.seconds);
    const double vc = report("collapse", col), vr = report("reconnect", rec);
    const double tc = col.seconds / double(col.n), tr = rec.seconds / double(rec.n);
    std::printf("%s closure: reconnected %.2f%% of the samples, %.2f solves per sample, mean film shift of a lane %.3f px\n",
                gFullClosure ? "full" : "anchor", 100.0 * double(rec.st.reconnected) / double(std::max(1LL, rec.st.samples)),
                double(rec.st.solves) / double(std::max(1LL, rec.st.samples)), rec.st.shift / double(std::max(1LL, rec.st.reconnected)));
    if (gRotate) std::printf("hero rotation: %lld families rebuilt from another member as the hero, %lld mismatches\n", rec.st.rotations, rec.st.mismatches);
    std::printf("variance ratio collapse / reconnect %.2f, cost ratio reconnect / collapse %.2f, efficiency gain %.2f\n",
                vc / vr, tr / tc, (vc * tc) / (vr * tr));
    if (ppm) {
        char path[512];
        std::snprintf(path, sizeof(path), "%s-reference.ppm", ppm); writePpm(path, sc, ref.mean, 3 * avg);
        // equal sample count pictures: the first iterations only would be noisier; these are the spp-sample means
        std::snprintf(path, sizeof(path), "%s-collapse.ppm", ppm); writePpm(path, sc, col.mean, 3 * avg);
        std::snprintf(path, sizeof(path), "%s-reconnect.ppm", ppm); writePpm(path, sc, rec.mean, 3 * avg);
    }
    return 0;
}
