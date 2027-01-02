#include "core/fit.h"

#include "core/checks.h"
#include "core/fit_texts.h"
#include "core/summary.h"

#include <algorithm>
#include <map>
#include <numeric>
#include <vector>

namespace xps {
namespace fit {
namespace {
constexpr double Ln2 = 0.693147180559945309, Pi = 3.14159265358979324;
using V = std::vector<double>;

constexpr size_t Lanes = 8;   // points at a time in faddeeva()
// re + i im = (a + ib) / (r + is) for each, after Smith: divided by the larger of r and s first. Two plain loops: the compiler vectorises them
inline void divide(const double *a, const double *b, const double *r, const double *s, double *re, double *im) {
    double big[Lanes], small[Lanes], u[Lanes], v[Lanes], sign[Lanes];
    for (size_t j = 0; j < Lanes; ++j) {
        const bool swap = std::abs(r[j]) < std::abs(s[j]);
        big[j] = swap ? s[j] : r[j], small[j] = swap ? r[j] : s[j], u[j] = swap ? a[j] : b[j], v[j] = swap ? b[j] : a[j], sign[j] = swap ? 1.0 : -1.0;
    }
    for (size_t j = 0; j < Lanes; ++j) {
        const double q = small[j] / big[j], den = small[j] * q + big[j];
        re[j] = (u[j] * q + v[j]) / den, im[j] = sign[j] * (v[j] * q - u[j]) / den;
    }
}

// Re w(x + iy), w(z) = exp(-z²) erfc(-iz), y >= 0, for n values of x: Weideman 1994, N = 32.
// Complex numbers written out as pairs of doubles, a few points at a time, so that the compiler can vectorise it
void faddeeva(const double *x, double y, size_t n, double *out) {
    constexpr int N = 32, M = 2 * N;
    static const double L = std::sqrt(N / std::sqrt(2.0));
    static const V a = [] {
        V c(N);
        for (int n = 1; n <= N; ++n) {
            double s = 0;
            for (int k = -M + 1; k < M; ++k) {
                const double th = k * Pi / M, t = L * std::tan(th / 2);
                s += std::exp(-t * t) * (L * L + t * t) * std::cos(n * th);
            }
            c[n - 1] = s / (2 * M);
        }
        return c;
    }();
    const double *co = a.data();
    // d = L - iz = r + is, Z = (L + iz) / d, w = 2 p(Z) / d² + 1 / (√π d)
    double X[Lanes], up[Lanes], r[Lanes], s[Lanes], r2[Lanes], s2[Lanes], Zr[Lanes], Zi[Lanes], p[Lanes], q[Lanes], one[Lanes], zero[Lanes] = {}, w1[Lanes], w2[Lanes], im[Lanes];
    for (size_t j = 0; j < Lanes; ++j) up[j] = L - y, r[j] = L + y, one[j] = 1 / std::sqrt(Pi);
    for (size_t at = 0; at < n; at += Lanes) {
        const size_t m = std::min(Lanes, n - at);
        for (size_t j = 0; j < Lanes; ++j) X[j] = j < m ? x[at + j] : 0;
        for (size_t j = 0; j < Lanes; ++j) s[j] = -X[j], r2[j] = r[j] * r[j] - s[j] * s[j], s2[j] = r[j] * s[j] + s[j] * r[j];
        divide(up, X, r, s, Zr, Zi);
        for (size_t j = 0; j < Lanes; ++j) p[j] = q[j] = 0;
        for (int k = N - 1; k > 0; k -= 2)   // two steps of the polynomial at once: fewer loads and stores
            for (size_t j = 0; j < Lanes; ++j) {
                const double t = p[j] * Zr[j] - q[j] * Zi[j] + co[k], u = p[j] * Zi[j] + q[j] * Zr[j];
                p[j] = t * Zr[j] - u * Zi[j] + co[k - 1], q[j] = t * Zi[j] + u * Zr[j];
            }
        for (size_t j = 0; j < Lanes; ++j) p[j] *= 2, q[j] *= 2;
        divide(p, q, r2, s2, w1, im);
        divide(one, zero, r, s, w2, im);
        for (size_t j = 0; j < m; ++j) out[at + j] = w1[j] + w2[j];
    }
}

double productScale(double m) {   // real FWHM ÷ the v of the product formula
    double a = 0.5, b = 1.2;
    for (int k = 0; k < 50; ++k) {
        const double s = (a + b) / 2;
        (std::exp(-Ln2 * (1 - m) * s * s) / (1 + m * s * s) > 0.5 ? a : b) = s;
    }
    return (a + b) / 2;
}

struct Unit {   // a symmetric shape of area 1
    Shape s;
    double w, m, a = 0, b = 0, norm = 1, g = 0, l = 0;
    Unit(Shape shape, double width, double mix) : s(shape), w(width), m(std::clamp(mix, 0.0, 1.0)) {
        if (s == Shape::Voigt) {
            l = m * w;
            g = std::sqrt(std::max(0.0, (w - 0.5346 * l) * (w - 0.5346 * l) - 0.2166 * l * l));
            if (g < 1e-3 * w) s = Shape::Sum, m = 1;
        }
        if (s == Shape::Sum) norm = (1 - m) * w * std::sqrt(Pi / (4 * Ln2)) + m * Pi * w / 2;
        else if (s != Shape::Voigt) {
            const double v = w / productScale(m);
            a = 4 * Ln2 * (1 - m) / (v * v), b = 4 * m / (v * v);
            if (m < 1e-6) norm = std::sqrt(Pi / a);
            else {
                const double zero = 0;
                double f;
                faddeeva(&zero, std::sqrt(a / b), 1, &f);
                norm = Pi / std::sqrt(b) * f;
            }
        }
    }
    void operator()(V &x) const {   // each x becomes the value there
        if (s == Shape::Sum) { for (double &v : x) v = (*this)(v); return; }
        if (s != Shape::Voigt) {   // the exponential apart: the rest is then vectorised
            V y(x.size());
            for (size_t i = 0; i < x.size(); ++i) y[i] = std::exp(-a * x[i] * x[i]);
            for (size_t i = 0; i < x.size(); ++i) x[i] = y[i] / (1 + b * x[i] * x[i]) / norm;
            return;
        }
        for (double &v : x) v = 2 * std::sqrt(Ln2) * v / g;
        faddeeva(x.data(), std::sqrt(Ln2) * l / g, x.size(), x.data());
        for (double &v : x) v = v * 2 * std::sqrt(Ln2 / Pi) / g;
    }
    double operator()(double x) const {   // Sum
        return ((1 - m) * std::exp(-4 * Ln2 * x * x / (w * w)) + m / (1 + 4 * x * x / (w * w))) / norm;
    }
};

double gammaP(double a, double x) {   // regularised lower incomplete gamma function
    if (x <= 0) return 0;
    const double lead = std::exp(-x + a * std::log(x) - std::lgamma(a));
    if (x < a + 1) {
        double t = 1 / a, s = t;
        for (int n = 1; n < 500 && t > s * 1e-15; ++n) t *= x / (a + n), s += t;
        return s * lead;
    }
    double b = x + 1 - a, c = 1e300, d = 1 / b, h = d;
    for (int i = 1; i < 500; ++i) {
        const double an = -i * (i - a);
        b += 2;
        d = an * d + b, c = b + an / c, d = 1 / d;
        h *= d * c;
        if (std::abs(d * c - 1) < 1e-15) break;
    }
    return 1 - lead * h;
}

// The tail's distribution in cells of 0.15 w, wider ones (up to 0.45 w) in its smooth part, each a point mass at the cell's mean.
// They depend on the exponent, its end and the width only, not on the peak's place: kept for the next curve
struct Cells {
    struct Cell { double t, mass, at; };   // t: end of the cell
    double alpha = NAN, cut = NAN, w = NAN;
    std::vector<Cell> cells;
    static constexpr size_t Most = 100000;   // never met in a fit: a cell is at least 0.15 w wide
    void reach(double tmax) {   // up to and with the first cell that ends beyond tmax
        if (!(w > 0) || !std::isfinite(w) || !std::isfinite(alpha) || !std::isfinite(cut) || !std::isfinite(tmax)) return;   // t would stay 0 or NaN for ever
        while (cells.size() < Most && (cells.empty() || !(cells.back().t > tmax))) {
            h = !(t > 2 * w) ? h : std::min(1.1 * h, 0.45 * w), t += h;
            const double p1 = gammaP(alpha, t / cut), q1 = gammaP(alpha + 1, t / cut), mass = p1 - p0;
            cells.push_back({t, mass, alpha * cut * (q1 - q0) / mass});
            p0 = p1, q0 = q1;
        }
    }
    Cells() = default;
    Cells(double exponent, double end, double width) : alpha(exponent), cut(end), w(width), h(0.15 * width) {}
private:
    double t = 0, h = 0, p0 = 0, q0 = 0;
};
struct Kept {   // the last few sets of cells: a derivative changes one parameter and puts it back
    Cells sets[4];
    int next = 0;
    const std::vector<Cells::Cell> &get(double alpha, double cut, double w, double tmax) {
        Cells *c = nullptr;
        for (Cells &k : sets) if (k.alpha == alpha && k.cut == cut && k.w == w) c = &k;
        if (!c) c = &sets[next], next = (next + 1) % 4, *c = Cells(alpha, cut, w);
        c->reach(tmax);
        return c->cells;
    }
};

void curve(Shape s, const V &e, double centre, double w, double m, double alpha, double cut, double scale, V &out, Kept &kept) {
    if (e.empty() || !(w > 0) || !(std::abs(centre) < 1e6) || !std::isfinite(w + m + scale) || (hasTail(s) && !std::isfinite(alpha + cut))) return;   // no curve
    const Unit u(s == Shape::Tail ? Shape::Product : s == Shape::VoigtTail ? Shape::Voigt : s, w, m);
    const size_t n = e.size();
    V x(n);
    if (!hasTail(s) || alpha < 1e-4) {
        for (size_t i = 0; i < n; ++i) x[i] = e[i] - centre;
        u(x);
        for (size_t i = 0; i < n; ++i) out[i] += scale * x[i];
        return;
    }
    const double lo = *std::min_element(e.begin(), e.end()) - centre, hi = *std::max_element(e.begin(), e.end()) - centre;
    const double tmax = std::max(5 * w, hi + 4 * w);
    if (!((hi - lo + tmax) / w < Cells::Most)) return;   // a width far below the step of any scan
    const auto &cells = kept.get(alpha, cut, w, tmax);
    // a Voigt line is slow to compute: one table for all cells, cubic interpolation in steps of 0.05 w
    const double g = 0.05 * w, x0 = lo - tmax - 2 * w;
    struct Cubic { double c0, c1, c2, c3; };
    std::vector<Cubic> table;
    int first = 0;   // steps from x0 to the start of the table
    if (s == Shape::VoigtTail) {
        double far = 0;   // the farthest cell in use; the table covers what is looked up, a few steps more at each side
        for (const Cells::Cell &cell : cells) {
            if (cell.mass > 1e-9) far = cell.at;
            if (cell.t > tmax) break;
        }
        V y;
        for (double v = x0; v < hi + 4 * g; v += g)
            if (v < lo - far - 4 * g) ++first;
            else y.push_back(v);
        u(y);
        table.resize(y.size());
        for (size_t j = 1; j + 2 < y.size(); ++j) {
            const double a = y[j - 1], b = y[j], c = y[j + 1], d = y[j + 2];
            table[j] = {b, c - a / 3 - b / 2 - d / 6, (a + c) / 2 - b, (d - a) / 6 + (b - c) / 2};
        }
    }
    std::vector<int> step(n);
    const double low = first + 1.0, high = first + double(table.size()) - 3;
    for (const Cells::Cell &cell : cells) {
        if (cell.mass > 1e-9) {
            const double f = scale * cell.mass;
            if (table.empty()) {
                for (size_t i = 0; i < n; ++i) x[i] = e[i] - centre - cell.at;
                u(x);
                for (size_t i = 0; i < n; ++i) out[i] += f * x[i];
            } else {
                for (size_t i = 0; i < n; ++i) x[i] = (e[i] - centre - cell.at - x0) / g;
                for (size_t i = 0; i < n; ++i) {
                    const double v = x[i] < low ? low : x[i];
                    step[i] = int(v > high ? high : v);
                }
                for (size_t i = 0; i < n; ++i) x[i] -= double(step[i]);
                const Cubic *c = table.data();
                for (size_t i = 0; i < n; ++i) {
                    const Cubic &k = c[step[i] - first];
                    out[i] += f * (k.c0 + x[i] * (k.c1 + x[i] * (k.c2 + x[i] * k.c3)));
                }
            }
        }
        if (cell.t > tmax) break;
    }
}

// one region's points in the range, increasing BE
struct Points {
    V e, y, s, t;
    double k = 1;   // counts per cps
    int size() const { return int(e.size()); }
};
Points points(const Region &r, double lo, double hi) {
    Points d;
    d.k = std::isfinite(r.exposure) && r.exposure > 0 ? r.exposure : countsPerCps(r);
    std::vector<int> idx;
    for (int i = 0; i < r.be.size(); ++i)
        if (std::isfinite(r.be[i]) && std::isfinite(r.spec[i]) && (!std::isfinite(lo) || r.be[i] >= lo - 1e-6) && (!std::isfinite(hi) || r.be[i] <= hi + 1e-6)) idx.push_back(i);
    std::sort(idx.begin(), idx.end(), [&](int a, int b) { return r.be[a] < r.be[b]; });
    Region q = r;
    q.exposure = d.k;
    for (int i : idx) {
        d.e.push_back(r.be[i]), d.y.push_back(r.spec[i]), d.s.push_back(q.sigma(i));
        d.t.push_back(r.trans.size() == r.be.size() && r.trans[i] > 0 ? r.trans[i] : 1.0);
    }
    return d;
}

double mean5(const V &y, int at) {   // the mean of five points at an end
    const int n = int(y.size()), a = at == 0 ? 0 : std::max(0, n - 5), b = at == 0 ? std::min(5, n) : n;
    double s = 0;
    for (int i = a; i < b; ++i) s += y[i];
    return s / std::max(1, b - a);
}
V staticShirley(const V &e, const V &y) {
    const int n = int(e.size());
    const double lo = mean5(y, 0), hi = mean5(y, 1);
    V b(n, lo);
    for (int it = 0; it < 100; ++it) {
        V c(n, 0.0);
        for (int i = 1; i < n; ++i) c[i] = c[i - 1] + (e[i] - e[i - 1]) * (y[i] - b[i] + y[i - 1] - b[i - 1]) / 2;
        if (std::abs(c[n - 1]) < 1e-30) break;
        double change = 0;
        for (int i = 0; i < n; ++i) {
            const double v = lo + (hi - lo) * c[i] / c[n - 1];
            change = std::max(change, std::abs(v - b[i]));
            b[i] = v;
        }
        if (change < 1e-6 * std::max(1.0, std::abs(hi - lo))) break;
    }
    return b;
}

struct Stopped {};   // thrown when the caller wants no result any more

struct Solver {
    const Points &d;
    Model m;
    std::vector<Param *> all, var;
    std::vector<int> owner;           // peak of each entry of `all`, -1 background
    std::vector<int> follows;         // index into `all` of what a tied parameter follows, or -1
    V staticBg, t1, t2;
    double priorWeight = 1;           // a misfit must not overrule a known area, so a known area gets the reduced chi2 as its weight when that is above 1
    struct Shaped { double c, w, m, a, x, r; V unit; };
    std::vector<Shaped> cache;        // unit curves at the current values
    mutable Kept kept;
    const std::atomic_bool *stop = nullptr;

    void look() const { if (stop && *stop) throw Stopped(); }
    bool idle(const Param *q) const {   // energy, width or shape of a peak without area: the curve does not depend on it
        for (size_t i = 0; i < all.size(); ++i)
            if (all[i] == q) return owner[i] >= 0 && int(i) % NParam != Area && noArea(m.peaks[owner[i]]) && std::find(follows.cbegin(), follows.cend(), int(i)) == follows.cend();
        return false;
    }

    explicit Solver(const Points &p, const Model &model) : d(p), m(model) {
        for (Peak &k : m.peaks) for (Param &q : k.p) all.push_back(&q), owner.push_back(int(all.size() - 1) / NParam);
        for (Param &q : m.back.p) all.push_back(&q), owner.push_back(-1);
        for (size_t i = 0; i < all.size(); ++i) {
            int f = -1;
            if (!all[i]->tie.isEmpty() && owner[i] >= 0 && (all[i]->tieRegion.isEmpty() || all[i]->tieRegion == m.region))
                for (int j = 0; j < m.peaks.size(); ++j) if (m.peaks[j].name == all[i]->tie && j != owner[i]) f = j * NParam + int(i) % NParam;
            follows.push_back(f);
        }
        for (size_t i = 0; i < all.size(); ++i) if (!all[i]->fixed && follows[i] < 0) var.push_back(all[i]);
        if (m.back.type == QLatin1String("shirley-static")) staticBg = staticShirley(d.e, d.y);
        if (m.back.type == QLatin1String("tougaard")) {
            const int n = d.size();
            t1.assign(n, 0), t2.assign(n, 0);
            for (int i = 0; i < n; ++i)
                for (int j = 0; j < i; ++j) {
                    const double T = d.e[i] - d.e[j], h = (d.e[std::min(j + 1, n - 1)] - d.e[std::max(j - 1, 0)]) / 2, q = m.back.c + T * T, K = T / (q * q) * h;
                    t1[i] += K * d.y[j], t2[i] += K;
                }
        }
    }
    void resolve() {   // chains of ties, at most a few long
        for (int pass = 0; pass < 6; ++pass)
            for (size_t i = 0; i < all.size(); ++i)
                if (follows[i] >= 0) all[i]->value = int(i) % NParam == Centre ? all[follows[i]]->value + all[i]->by : all[follows[i]]->value * all[i]->by;
    }
    void unit(const Peak &k, V &out) const {
        out.assign(d.size(), 0.0);
        const double w = std::max(0.02, k.p[Fwhm].value), f = k.ratio > 0 ? 1 / (1 + k.ratio) : 1;
        curve(k.shape, d.e, k.p[Centre].value, w, k.p[Mix].value, k.p[Alpha].value, k.p[Cut].value, f, out, kept);
        if (k.ratio > 0) curve(k.shape, d.e, k.p[Centre].value + k.split, w * k.p[WidthRatio].value, k.p[Mix].value, k.p[Alpha].value, k.p[Cut].value, k.ratio * f, out, kept);
    }
    static bool same(const Shaped &s, const Peak &k) {
        return s.c == k.p[Centre].value && s.w == k.p[Fwhm].value && s.m == k.p[Mix].value && s.a == k.p[Alpha].value && s.x == k.p[Cut].value && s.r == k.p[WidthRatio].value;
    }
    void remember() {
        cache.resize(m.peaks.size());
        for (int j = 0; j < m.peaks.size(); ++j) {
            const Peak &k = m.peaks[j];
            if (cache[j].unit.size() == size_t(d.size()) && same(cache[j], k)) continue;
            cache[j] = Shaped{k.p[Centre].value, k.p[Fwhm].value, k.p[Mix].value, k.p[Alpha].value, k.p[Cut].value, k.p[WidthRatio].value, {}};
            unit(k, cache[j].unit);
        }
    }
    void eval(V &f, V *bg = nullptr) const {
        const int n = d.size();
        V sum(n, 0.0), tmp;
        for (int j = 0; j < m.peaks.size(); ++j) {
            const Peak &k = m.peaks[j];
            const V *u = &tmp;
            if (size_t(j) < cache.size() && same(cache[j], k)) u = &cache[j].unit;
            else unit(k, tmp);
            for (int i = 0; i < n; ++i) sum[i] += k.p[Area].value * (*u)[i];
        }
        V b(n);
        const double b0 = m.back.p[Level].value, k = m.back.p[Step].value, sl = m.back.p[Slope].value, bend = m.back.p[Curve].value, twist = m.back.p[Twist].value, mid = (d.e[0] + d.e[n - 1]) / 2;
        double c = 0;
        for (int i = 0; i < n; ++i) {
            if (i) c += (d.e[i] - d.e[i - 1]) * (sum[i] + sum[i - 1]) / 2;
            b[i] = !staticBg.empty() ? staticBg[i] : b0 + sl * (d.e[i] - d.e[0]) + (bend + twist * (d.e[i] - mid)) * (d.e[i] - d.e[0]) * (d.e[i] - d.e[n - 1]);   // 0 at both ends
            if (m.back.type == QLatin1String("shirley")) b[i] += k * c;
            else if (!t1.empty()) b[i] += k * (t1[i] - b0 * t2[i]);
        }
        f.resize(n);
        for (int i = 0; i < n; ++i) f[i] = b[i] + sum[i];
        if (bg) *bg = b;
    }
    double chi(const V &f, const V &s) const {
        double c = 0;
        for (int i = 0; i < d.size(); ++i) c += (d.y[i] - f[i]) * (d.y[i] - f[i]) / (s[i] * s[i]);
        for (const Param *p : var) if (p->priorErr > 0) c += priorWeight * (p->value - p->prior) * (p->value - p->prior) / (p->priorErr * p->priorErr);
        return c;
    }
    double stepOf(const Param *p) const {
        for (size_t i = 0; i < all.size(); ++i)
            if (all[i] == p) {
                if (owner[i] >= 0) return int(i) % NParam == Area ? std::max(1e-3, 1e-3 * std::abs(p->value)) : int(i) % NParam == Cut ? 0.01 : 1e-4;
                break;
            }
        return std::max(1e-6, 1e-3 * std::abs(p->value));
    }
    void jacobian(const V &f, const V &s, std::vector<V> &J) {
        J.resize(var.size());
        V g;
        for (size_t p = 0; p < var.size(); ++p) {
            look();
            const double v = var[p]->value;
            double h = stepOf(var[p]);
            if (v + h > var[p]->hi) h = -h;
            var[p]->value = v + h;
            resolve();
            eval(g);
            var[p]->value = v;
            J[p].resize(d.size());
            for (int i = 0; i < d.size(); ++i) J[p][i] = (g[i] - f[i]) / h / s[i];
        }
        resolve();
    }
    // a·x = b for the entries in use; a is symmetric positive; false when singular
    static bool solve(std::vector<V> a, V b, V &x, std::vector<V> *inverse = nullptr) {
        const int n = int(b.size());
        V sc(n);
        for (int i = 0; i < n; ++i) { if (!(a[i][i] > 0)) return false; sc[i] = 1 / std::sqrt(a[i][i]); }
        for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) a[i][j] *= sc[i] * sc[j];
        for (int j = 0; j < n; ++j) {   // Cholesky
            for (int k = 0; k < j; ++k) a[j][j] -= a[j][k] * a[j][k];
            if (!(a[j][j] > 1e-12)) return false;
            a[j][j] = std::sqrt(a[j][j]);
            for (int i = j + 1; i < n; ++i) {
                for (int k = 0; k < j; ++k) a[i][j] -= a[i][k] * a[j][k];
                a[i][j] /= a[j][j];
            }
        }
        auto back = [&](V v) {
            for (int i = 0; i < n; ++i) { for (int k = 0; k < i; ++k) v[i] -= a[i][k] * v[k]; v[i] /= a[i][i]; }
            for (int i = n - 1; i >= 0; --i) { for (int k = i + 1; k < n; ++k) v[i] -= a[k][i] * v[k]; v[i] /= a[i][i]; }
            return v;
        };
        for (int i = 0; i < n; ++i) b[i] *= sc[i];
        x = back(b);
        for (int i = 0; i < n; ++i) x[i] *= sc[i];
        if (inverse) {
            inverse->assign(n, V(n));
            for (int j = 0; j < n; ++j) {
                V u(n, 0.0);
                u[j] = 1;
                u = back(u);
                for (int i = 0; i < n; ++i) (*inverse)[i][j] = u[i] * sc[i] * sc[j];
            }
        }
        return true;
    }
    static void normal(const std::vector<V> &J, const std::vector<int> &use, std::vector<V> &A) {
        A.assign(use.size(), V(use.size()));
        for (size_t p = 0; p < use.size(); ++p)
            for (size_t q = 0; q <= p; ++q) {
                double s = 0;
                for (size_t i = 0; i < J[0].size(); ++i) s += J[use[p]][i] * J[use[q]][i];
                A[p][q] = A[q][p] = s;
            }
    }
    // the linear equations for the next step, of the parameters not held against a limit; false: none
    bool equations(const V &f, const V &s, const std::vector<V> &J, std::vector<int> &use, std::vector<V> &A, V &b) const {
        V grad(var.size(), 0.0);
        for (size_t p = 0; p < var.size(); ++p) for (int i = 0; i < d.size(); ++i) grad[p] += J[p][i] * (d.y[i] - f[i]) / s[i];
        for (size_t p = 0; p < var.size(); ++p) if (var[p]->priorErr > 0) grad[p] += priorWeight * (var[p]->prior - var[p]->value) / (var[p]->priorErr * var[p]->priorErr);
        use.clear(), b.clear();
        for (size_t p = 0; p < var.size(); ++p)
            if (!((var[p]->value >= var[p]->hi && grad[p] >= 0) || (var[p]->value <= var[p]->lo && grad[p] <= 0))) use.push_back(int(p));
        if (use.empty()) return false;
        normal(J, use, A);
        for (size_t p = 0; p < use.size(); ++p) if (var[use[p]]->priorErr > 0) A[p][p] += priorWeight / (var[use[p]]->priorErr * var[use[p]]->priorErr);
        for (int p : use) b.push_back(grad[size_t(p)]);
        return true;
    }
    // how much lower chi2 would be after one more full step: 0 at the minimum, and x² where a parameter is x standard deviations from it
    double left(const V &f, const V &s, const std::vector<V> &J) const {
        std::vector<int> use;
        std::vector<V> A;
        V b, x;
        if (!equations(f, s, J, use, A, b) || !solve(A, b, x)) return 0;
        return std::inner_product(b.begin(), b.end(), x.begin(), 0.0);
    }
    double run(const V &s, int iterations, double least = 1e-5) {   // least: ends when chi2 falls by less than this
        for (Param *p : var) p->value = std::clamp(p->value, p->lo, p->hi);
        resolve();
        remember();
        V f, g;
        eval(f);
        double best = chi(f, s), lambda = 1e-3;
        std::vector<V> J, A;
        for (int it = 0; it < iterations && !var.empty(); ++it) {
            jacobian(f, s, J);
            std::vector<int> use;
            V b, x;
            if (!equations(f, s, J, use, A, b)) break;
            bool moved = false;
            double drop = 0;
            for (int tries = 0; tries < 12 && !moved; ++tries) {
                look();
                std::vector<V> D = A;
                for (size_t p = 0; p < use.size(); ++p) D[p][p] = A[p][p] * (1 + lambda) + 1e-300;
                V old(var.size());
                for (size_t p = 0; p < var.size(); ++p) old[p] = var[p]->value;
                if (solve(D, b, x)) {
                    for (size_t p = 0; p < use.size(); ++p) var[use[p]]->value = std::clamp(old[use[p]] + x[p], var[use[p]]->lo, var[use[p]]->hi);
                    resolve();
                    eval(g);
                    const double c = chi(g, s);
                    if (std::isfinite(c) && c < best) {
                        drop = best - c, best = c, f = g, moved = true, lambda = std::max(1e-9, lambda * 0.2);
                        remember();
                        break;
                    }
                    for (size_t p = 0; p < var.size(); ++p) var[p]->value = old[p];
                    resolve();
                }
                lambda *= 6;
            }
            if (!moved || drop < least * std::max(1.0, best / d.size())) break;
        }
        return best;
    }
};

double heightAt(const V &y, const V &e, double top) {   // FWHM from a curve by interpolation
    int k = 0;
    for (size_t i = 1; i < y.size(); ++i) if (y[i] > y[k]) k = int(i);
    if (!(y[k] > 0)) return NAN;
    const double h = top / 2;
    int a = k, b = k;
    while (a > 0 && y[a] > h) --a;
    while (b + 1 < int(y.size()) && y[b] > h) ++b;
    if (y[a] > h || y[b] > h) return NAN;
    return e[b - 1] + (y[b - 1] - h) / (y[b - 1] - y[b]) * (e[b] - e[b - 1]) - e[a] - (h - y[a]) / (y[a + 1] - y[a]) * (e[a + 1] - e[a]);
}
// 1 sigma of what a fit takes as known (docs/fitting.md, "Uncertainty of the shape")
namespace prior {
constexpr double Mix = 0.25;       // Lorentzian fraction
constexpr double Width = WidthSpread;     // width of one component ÷ that of another
constexpr double Partner = 0.05;   // widths within a doublet
constexpr double Kind = 0.7;       // product (0) or Voigt (1), each as likely as the other
constexpr double Alpha = 0.03;     // exponent of the tail of sp2 carbon
constexpr double Cut = 0.5;        // energy at which that tail ends, as a part of it
constexpr double Slope = 0.01;     // of the background, per eV, as a part of its level
}
}  // namespace

QString shapeName(Shape s) {
    return s == Shape::Product ? QStringLiteral("GLP") : s == Shape::Sum ? QStringLiteral("GLS") : s == Shape::Voigt ? QStringLiteral("VOIGT") : s == Shape::Tail ? QStringLiteral("TAIL") : QStringLiteral("VOIGT TAIL");
}

QVector<double> shapeCurve(Shape s, const QVector<double> &e, double centre, double w, double m, double alpha, double cut) {
    V x(e.cbegin(), e.cend()), out(x.size(), 0.0);
    Kept kept;
    if (!x.empty()) curve(s, x, centre, w, m, alpha, cut, 1, out, kept);
    return QVector<double>(out.cbegin(), out.cend());
}

Peak::Peak() {
    p[Mix] = Param::fix(0.3), p[Alpha] = Param::fix(0), p[Cut] = Param::fix(10), p[WidthRatio] = Param::fix(1);
    p[Area].lo = 0, p[Fwhm].lo = 0.3, p[Fwhm].hi = 5;
}

double countsPerCps(const Region &r) {
    std::vector<int> i;
    for (int k = 0; k < r.be.size(); ++k) if (std::isfinite(r.spec[k])) i.push_back(k);
    V v;   // fourth differences: the peaks' own curvature drops out, their variance is 70 times the noise's. Every third point,
           // because neighbouring points share noise (detector channels) and scatter less than the counts say
    const size_t h = i.size() >= 60 ? 3 : 1;
    for (size_t k = 2 * h; k + 2 * h < i.size(); ++k) {
        const double q = r.spec[i[k - 2 * h]] - 4 * r.spec[i[k - h]] + 6 * r.spec[i[k]] - 4 * r.spec[i[k + h]] + r.spec[i[k + 2 * h]];
        if (r.spec[i[k]] > 0) v.push_back(q * q / (70 * r.spec[i[k]]));
    }
    if (v.size() < 15) return 1;
    std::nth_element(v.begin(), v.begin() + long(v.size() / 2), v.end());
    const double x = v[v.size() / 2] / 0.4549;   // median of chi2 with one degree of freedom
    return x > 0 ? std::clamp(1 / x, 1e-4, 1e4) : 1;
}

void setTotal(Fit *f, const QString &line) {
    const auto &ps = f->model.peaks;
    double var = 0, noise = 0;
    f->total = 0;
    for (int i = 0; i < ps.size(); ++i) {
        if (ps[i].line != line) continue;
        f->total += ps[i].p[Area].value;
        for (int j = 0; j < ps.size() && !f->areaCov.isEmpty(); ++j) if (ps[j].line == line) var += f->areaCov[i][j], noise += f->noiseCov.isEmpty() ? f->areaCov[i][j] : f->noiseCov[i][j];
    }
    bool known = !f->areaCov.isEmpty();   // an area held at its limit has no uncertainty, so the total has none; at 0 the peak is not there, and the total is that of the others
    for (const Peak &k : ps) if (k.line == line && !k.p[Area].fixed && !noArea(k) && !std::isfinite(k.p[Area].err)) known = false;
    f->totalErr = !known ? NAN : std::sqrt(std::max(0.0, var));
    f->noiseErr = !known ? NAN : std::sqrt(std::max(0.0, noise));
}

namespace {
Fit fitted(const Region &r, const Model &model, const std::atomic_bool *stop) {
    Fit out;
    out.model = model;
    out.model.choice = ChoiceSpread();   // belongs to the fit it was made for
    {   // parameters the background does not have
        Background &b = out.model.back;
        if (b.type == QLatin1String("linear")) b.p[Slope].fixed = b.p[Level].fixed && b.p[Slope].fixed, b.p[Step] = Param::fix(0);
        if (b.type == QLatin1String("none")) b.p[Slope] = b.p[Step] = Param::fix(0);
        if (b.type == QLatin1String("shirley-static")) for (Param &p : b.p) p = Param::fix(0);
    }
    const Points d = points(r, model.lo, model.hi);
    const int n = out.points = d.size();
    if (n < 10) { out.problem = texts::fewPoints(r.name, n); return out; }
    Solver s(d, out.model);
    s.stop = stop;
    s.look();
    // what the model leaves open: background from the ends, areas from the height above it
    Param *b = s.m.back.p;
    const QString &type = s.m.back.type;
    if (!std::isfinite(b[Level].value)) b[Level].value = std::min(mean5(d.y, 0), mean5(d.y, 1));
    if (!std::isfinite(b[Slope].value)) b[Slope].value = type == QLatin1String("linear") ? (mean5(d.y, 1) - mean5(d.y, 0)) / (d.e.back() - d.e[0]) : 0;
    if (type == QLatin1String("linear") && !b[Level].fixed) b[Level].value = mean5(d.y, 0);
    const double range = d.e.back() - d.e[0];
    if (!std::isfinite(b[Step].value)) {
        double a = 0;
        for (int i = 1; i < n; ++i) a += (d.y[i] - b[Level].value) * (d.e[i] - d.e[i - 1]);
        b[Step].value = type == QLatin1String("tougaard") ? 2866 : std::clamp((mean5(d.y, 1) - mean5(d.y, 0)) / std::max(1e-9, a), 0.0, 1 / range);
        b[Step].lo = 0;
    }
    for (Peak &k : s.m.peaks) {
        if (std::isfinite(k.p[Area].value) || !k.p[Area].tie.isEmpty()) continue;
        int at = 0;
        for (int i = 1; i < n; ++i) if (std::abs(d.e[i] - k.p[Centre].value) < std::abs(d.e[at] - k.p[Centre].value)) at = i;
        k.p[Area].value = std::max(3 * d.s[at], d.y[at] - (mean5(d.y, 0) + mean5(d.y, 1)) / 2) * 1.1 * std::max(0.5, std::isfinite(k.p[Fwhm].value) ? k.p[Fwhm].value : 1.5) * (1 + k.ratio);
    }
    s.run(d.s, 60);
    V sig = d.s, f;
    for (int pass = 0; pass < 2; ++pass) {   // noise from the fitted curve, not from the noisy points
        s.eval(f);
        for (int i = 0; i < n; ++i) sig[i] = std::sqrt(std::max(f[i], 1 / d.k) / d.k);
        s.eval(f);
        double c = 0;   // of the spectrum alone, without the known areas
        for (int i = 0; i < n; ++i) c += (d.y[i] - f[i]) * (d.y[i] - f[i]) / (sig[i] * sig[i]);
        s.priorWeight = std::max(1.0, c / std::max(1, n - int(s.var.size())));
        s.run(sig, 40);
    }
    V bg;
    bool settled = true;
    s.eval(f, &bg);
    out.chi2 = 0;
    for (int i = 0; i < n; ++i) out.chi2 += (d.y[i] - f[i]) * (d.y[i] - f[i]) / (sig[i] * sig[i]);
    std::vector<V> J;
    s.jacobian(f, sig, J);
    const double enough = 0.1 * std::max(1.0, out.chi2 / std::max(1, n - int(s.var.size())));   // of chi2: nothing is farther than 0.3 standard deviations from the minimum
    if (s.left(f, sig, J) > enough) {   // the steps have ended too early, in a flat valley
        double before = s.chi(f, sig), drop = INFINITY;
        for (int more = 0; more < 5 && drop > enough; ++more) {
            const double now = s.run(sig, 60, 1e-9);
            drop = before - now, before = now;
        }
        settled = drop <= enough;
        s.eval(f, &bg);
        out.chi2 = 0;
        for (int i = 0; i < n; ++i) out.chi2 += (d.y[i] - f[i]) * (d.y[i] - f[i]) / (sig[i] * sig[i]);
        s.jacobian(f, sig, J);
    }
    std::vector<int> use;
    for (size_t p = 0; p < s.var.size(); ++p) {
        Param *q = s.var[p];
        const double tol = 1e-6 * std::max(1.0, std::abs(q->value));
        q->atLimit = q->value <= q->lo + tol || q->value >= q->hi - tol;
        q->err = NAN;
    }
    for (size_t p = 0; p < s.var.size(); ++p) if ((!s.var[p]->atLimit || s.var[p]->priorErr > 0) && !s.idle(s.var[p])) use.push_back(int(p));   // a known area at 0 still has its uncertainty
    out.nfree = int(s.var.size());
    out.chi2r = out.chi2 / std::max(1, n - out.nfree);
    double tall = 0, off = 0;
    for (int i = 0; i < n; ++i) tall = std::max(tall, f[i] - bg[i]);
    for (int i = 1; i + 1 < n; ++i) off = std::max(off, std::sqrt((std::pow(d.y[i - 1] - f[i - 1], 2) + std::pow(d.y[i] - f[i], 2) + std::pow(d.y[i + 1] - f[i + 1], 2)) / 3));
    out.deviation = tall > 0 ? off / tall : 1;
    double most = 0;
    for (int at : {0, n - 5}) {   // five points at each end of the range
        if (n < 15) break;
        double sum = 0, back = 0, var = 0, level = 0;
        for (int i = at; i < at + 5; ++i) sum += f[i] - d.y[i], back += bg[i] - d.y[i], var += sig[i] * sig[i], level += d.y[i];
        const double away = std::max(std::abs(sum), back);   // the sum beside the data, or the background above them; below them there can be the end of a peak
        if (away > 5 * std::sqrt(var) && away > 0.02 * level && away > most) most = away, out.leaves = d.e[at ? n - 1 : 0];
    }
    if (std::isfinite(out.leaves)) {   // the place to look at: where the background lies highest above the data
        double worst = 0;
        for (int i = 0; i + 5 <= n; ++i) {
            double back = 0;
            for (int j = i; j < i + 5; ++j) back += bg[j] - d.y[j];
            if (back > worst) worst = back, most = back >= most ? (out.leaves = d.e[i + 2], back) : most;
        }
    }
    {   // the largest sum of the residual over neighbouring points: the noise cancels, a missing peak does not
        double sum = 0, low = 0, high = 0, var = 0;
        for (int i = 0; i < n; ++i) {
            const double w = (d.e[std::min(i + 1, n - 1)] - d.e[std::max(i - 1, 0)]) / 2;
            sum += (d.y[i] - f[i]) * w, var += sig[i] * sig[i] * w * w;
            low = std::min(low, sum), high = std::max(high, sum);
        }
        out.residual = high - low, out.residualNoise = std::sqrt(var);
    }
    for (int i = 0; i < n; ++i) {
        const double sh = 0.015 * (f[i] - bg[i]);
        out.select = (i ? out.select : 0) + (d.y[i] - f[i]) * (d.y[i] - f[i]) / (sig[i] * sig[i] + sh * sh);
    }
    for (const Param *q : s.var) if (q->priorErr > 0) out.select += std::pow((q->value - q->prior) / q->priorErr, 2);   // a known area is one more measurement
    {   // correlation of the residuals over one to three points
        double c[4] = {0, 0, 0, 0};
        for (int l = 0; l < 4; ++l) for (int i = 0; i + l < n; ++i) c[l] += (d.y[i] - f[i]) * (d.y[i + l] - f[i + l]) / (sig[i] * sig[i + l]);
        if (c[0] > 0 && c[1] / c[0] > 2 / std::sqrt(double(n))) out.corr = std::clamp(1 + 2 * (c[1] + std::max(0.0, c[2]) + std::max(0.0, c[3])) / c[0], 1.0, 3.0);
    }
    const double scale = std::max(1.0, out.chi2r) * out.corr;
    std::vector<V> A, C;
    V x;
    const QString line = s.m.peaks.isEmpty() ? QString() : base(r.name);
    if (!use.empty()) {
        Solver::normal(J, use, A);
        for (size_t p = 0; p < use.size(); ++p) if (s.var[use[p]]->priorErr > 0) A[p][p] += scale / (s.var[use[p]]->priorErr * s.var[use[p]]->priorErr);   // not scaled by the misfit
        if (Solver::solve(A, V(use.size(), 0.0), x, &C)) {
            for (size_t p = 0; p < use.size(); ++p) s.var[use[p]]->err = std::sqrt(C[p][p] * scale);
            // the areas' covariance, through the ties
            std::vector<V> G(use.size(), V(size_t(s.m.peaks.size())));
            for (size_t p = 0; p < use.size(); ++p) {
                Param *q = s.var[use[p]];
                const double v = q->value;
                for (int k = 0; k < s.m.peaks.size(); ++k) G[p][k] = -s.m.peaks[k].p[Area].value;
                q->value = v + 1;
                s.resolve();
                for (int k = 0; k < s.m.peaks.size(); ++k) G[p][k] += s.m.peaks[k].p[Area].value;
                q->value = v;
                s.resolve();
            }
            const int np = int(s.m.peaks.size());
            out.areaCov.fill(QVector<double>(np, 0.0), np);
            for (int k = 0; k < np; ++k) for (int l = 0; l < np; ++l)
                for (size_t p = 0; p < use.size(); ++p) for (size_t q = 0; q < use.size(); ++q) out.areaCov[k][l] += G[p][k] * C[p][q] * G[q][l] * scale;
        }
    }
    for (size_t i = 0; i < s.all.size(); ++i)   // a tied parameter has the uncertainty of what it follows
        if (s.follows[i] >= 0) {
            int j = s.follows[i];
            double k = int(i) % NParam == Centre ? 1 : s.all[i]->by;
            for (int c = 0; c < 6 && s.follows[j] >= 0; ++c) k *= j % NParam == Centre ? 1 : s.all[j]->by, j = s.follows[j];
            s.all[i]->err = k * s.all[j]->err, s.all[i]->atLimit = s.all[j]->atLimit;
        }
    out.model = s.m;
    out.be = QVector<double>(d.e.cbegin(), d.e.cend());
    out.bg = QVector<double>(bg.cbegin(), bg.cend());
    out.env = QVector<double>(f.cbegin(), f.cend());
    out.noise = QVector<double>(sig.cbegin(), sig.cend()), out.knownWeight = s.priorWeight;
    for (Peak &k : out.model.peaks) {
        V u;
        s.unit(k, u);
        double a = 0, at = 0;
        for (int i = 0; i < n; ++i) a += u[i], at += u[i] / d.t[i];
        k.perArea = a > 0 ? at / a : 1;
        k.areaT = k.p[Area].value * k.perArea;
        for (double &q : u) q *= k.p[Area].value;
        out.curves << QVector<double>(u.cbegin(), u.cend());
        if (k.line.isEmpty()) k.line = line;
        if (!(std::abs(k.p[Centre].value) < 1e6)) continue;   // no energy (NaN, too): the steps below would never end
        V fine, y;   // position and width as read from the main curve
        for (double z = k.p[Centre].value - 6; z < k.p[Centre].value + 8; z += 0.02) fine.push_back(z);
        y.assign(fine.size(), 0.0);
        curve(k.shape, fine, k.p[Centre].value, std::max(0.02, k.p[Fwhm].value), k.p[Mix].value, k.p[Alpha].value, k.p[Cut].value, 1, y, s.kept);
        const auto top = std::max_element(y.begin(), y.end());
        k.top = hasTail(k.shape) && k.p[Alpha].value > 1e-4 ? fine[size_t(top - y.begin())] : k.p[Centre].value;
        k.topFwhm = hasTail(k.shape) ? heightAt(y, fine, *top) : k.p[Fwhm].value;
    }
    {   // what a neighbouring line or the background makes up for does not show in the sum above: the squares under the own peaks do
        bool any = false;
        std::vector<double> own(n, 0.0);
        for (int p = 0; p < out.curves.size(); ++p) if (const Peak &k = out.model.peaks[p]; k.line == line) {
            any = true;
            for (int i = 0; i < n; ++i) own[i] += out.curves[p][i];
        }
        const double top = any ? *std::max_element(own.begin(), own.end()) : 0;
        double chi2 = 0, excess = 0, width = 0;
        int count = 0;
        for (int i = 0; i < n && top > 0; ++i) {
            if (own[i] < 0.02 * top) continue;
            const double w = (d.e[std::min(i + 1, n - 1)] - d.e[std::max(i - 1, 0)]) / 2, off = d.y[i] - f[i];
            chi2 += off * off / (sig[i] * sig[i]), excess += (off * off - sig[i] * sig[i]) * w, width += w, ++count;
        }
        if (count > 4 && chi2 > OwnMisfit * count) out.ownMiss = std::sqrt(std::max(0.0, excess) * width);
    }
    setTotal(&out, line);
    out.ok = std::isfinite(out.chi2);
    if (!out.ok) out.problem = texts::failed(r.name);
    else if (!settled) out.ok = false, out.problem = texts::notSettled(r.name);
    return out;
}
}  // namespace

Fit fitRegion(const Region &r, const Model &model, const std::atomic_bool *stop, bool retry) {
    try {
        Fit f = fitted(r, model, stop);
        // a peak pressed against a limit of its position or width may come from start values far off: once more from the middle of the limits
        const auto pressed = [](const Param &p) { return p.atLimit && p.tie.isEmpty() && !p.fixed && !(p.priorErr > 0); };
        const auto held = [&](const Fit &g) { return std::any_of(g.model.peaks.cbegin(), g.model.peaks.cend(), [&](const Peak &k) { return !noArea(k) && (pressed(k.p[Centre]) || pressed(k.p[Fwhm])); }); };
        if (!retry || model.peaks.size() < 2 || (f.ok && !held(f))) return f;
        Model again = model;
        for (Peak &k : again.peaks) {
            const auto open = [](const Param &p) { return !p.fixed && p.tie.isEmpty() && !(p.priorErr > 0); };
            if (Param &c = k.p[Centre]; open(c) && std::isfinite(c.lo + c.hi)) c.value = (c.lo + c.hi) / 2;
            if (Param &w = k.p[Fwhm]; open(w) && w.lo > 0 && std::isfinite(w.hi)) w.value = std::sqrt(w.lo * w.hi);
            if (open(k.p[Area])) k.p[Area].value = NAN;
        }
        const Fit g = fitted(r, again, stop);
        return g.ok && (!f.ok || g.chi2 < f.chi2 - std::max(1.0, g.chi2r)) ? g : f;
    } catch (const Stopped &) {
        Fit out;
        out.stopped = true, out.problem = texts::stopped(r.name);
        return out;
    }
}

// A fit takes the Lorentzian fraction, the width ratios, the kind of shape and the slope of the background as exactly known when they are
// fixed or tied. Here each becomes a parameter with an expected value (that of the fit) and an uncertainty (docs/fitting.md), and one linear
// step gives the covariance of all of them together. The values stay those of the fit; where the data would move them,
// the squared distance is added to the variance. Never smaller than without.
void shapeSpread(const Region &r, Fit *f) {
    if (!f->ok || f->areaCov.isEmpty()) return;
    const Points d = points(r, f->model.lo, f->model.hi);
    const int n = d.size();
    if (n != f->noise.size()) return;
    Solver s(d, f->model);
    s.resolve();
    V f0, g;
    s.eval(f0);
    // what the fit left free, then what it took as known (sd: its uncertainty)
    struct Free { std::vector<double *> value; double h, sd; bool mix = false; };   // several values: they change together
    std::vector<Free> ps;
    std::vector<const Param *> fitted;
    for (Param *q : s.var)
        if ((!q->atLimit || q->priorErr > 0) && !s.idle(q)) ps.push_back({{&q->value}, q->value + s.stepOf(q) > q->hi ? -s.stepOf(q) : s.stepOf(q), 0}), fitted.push_back(q);
    const size_t nf = ps.size();
    if (!nf) return;
    std::map<std::pair<QString, double>, size_t> mix;
    for (size_t i = 0; i < s.all.size(); ++i) {
        Param *q = s.all[i];
        if (s.owner[i] < 0) continue;
        const int what = int(i) % NParam;
        const bool tied = s.follows[i] >= 0;
        if (what == Mix && !tied && (q->fixed || q->atLimit)) {   // the components of one line with the same m keep it in common
            auto &same = mix[{s.m.peaks[s.owner[i]].line, q->value}];
            if (same) ps[same].value.push_back(&q->value);
            else same = ps.size(), ps.push_back({{&q->value}, q->value > 0.5 ? -1e-3 : 1e-3, prior::Mix, true});
        }
        if (s.m.peaks[s.owner[i]].line == base(r.name) && hasTail(s.m.peaks[s.owner[i]].shape) && !(s.m.peaks[s.owner[i]].p[Alpha].fixed && s.m.peaks[s.owner[i]].p[Alpha].value > 0.99) && !tied && (q->fixed || q->atLimit)) {   // the tail of sp2 carbon or a metal
            if (what == Alpha) ps.push_back({{&q->value}, q->value > 0.05 ? -1e-3 : 1e-3, prior::Alpha});
            if (what == Cut) ps.push_back({{&q->value}, -1e-2 * q->value, prior::Cut * q->value});
        }
        if (what == Centre && !tied && q->atLimit && !(q->priorErr > 0) && std::isfinite(q->hi - q->lo) && !s.idle(q))   // the data want it beyond its limit: the areas follow
            ps.push_back({{&q->value}, q->value >= (q->lo + q->hi) / 2 ? -1e-4 : 1e-4, (q->hi - q->lo) / 2});
        if (what == Area && tied && q->byErr > 0) ps.push_back({{&q->by}, 1e-3 * std::max(1e-3, std::abs(q->by)), q->byErr});   // a ratio known with an uncertainty
        if (what == Fwhm && tied) ps.push_back({{&q->by}, 1e-3 * q->by, prior::Width * q->by});
        if (what == Fwhm && !tied && (q->fixed || q->atLimit)) ps.push_back({{&q->value}, 1e-3 * q->value, prior::Width * q->value});
        if (what == WidthRatio && !tied && (q->fixed || q->atLimit) && s.m.peaks[s.owner[i]].ratio > 0) ps.push_back({{&q->value}, 1e-3 * q->value, prior::Partner * q->value});
    }
    std::vector<V> J, G;   // change of the curve, in units of the noise; of every parameter
    std::vector<double> sd;
    V v0;
    for (const Param *q : s.all) v0.push_back(q->value);
    for (const Free &q : ps) {
        V was;
        for (const double *v : q.value) was.push_back(*v);
        for (double *v : q.value) *v += q.h;
        s.resolve();
        s.eval(g);
        J.emplace_back(n), G.emplace_back(s.all.size());
        for (int i = 0; i < n; ++i) J.back()[i] = (g[i] - f0[i]) / q.h / f->noise[i];
        for (size_t i = 0; i < s.all.size(); ++i) G.back()[i] = (s.all[i]->value - v0[i]) / q.h;
        for (size_t j = 0; j < q.value.size(); ++j) *q.value[j] = was[j];
        s.resolve();
        sd.push_back(q.sd);
    }
    QStringList lines;
    for (const Peak &k : s.m.peaks) if (!lines.contains(k.line)) lines << k.line;
    std::vector<std::pair<size_t, double>> other;   // m in the other shape: its place among the parameters, its value
    for (const QString &l : lines) {   // product or Voigt, for each line of its own: from the one in the fit to the other
        std::vector<Shape> was;
        bool any = false;
        for (Peak &k : s.m.peaks) {
            was.push_back(k.shape);
            if (k.line != l) continue;
            if (!hasTail(k.shape)) k.shape = k.shape == Shape::Voigt ? Shape::Product : Shape::Voigt, any = true;
            else if (l == base(r.name)) k.shape = k.shape == Shape::Tail ? Shape::VoigtTail : Shape::Tail, any = true;
        }
        if (any) {
            s.eval(g);
            J.emplace_back(n), G.emplace_back(s.all.size(), 0.0), sd.push_back(prior::Kind);
            for (int i = 0; i < n; ++i) J.back()[i] = (g[i] - f0[i]) / f->noise[i];
            // m does not change the two shapes alike (a Voigt tail grows much more with it): half of its variance with each shape
            for (const auto &[key, at] : mix) {
                if (key.first != l) continue;
                const Free &q = ps[at];
                V h;
                for (double *v : q.value) *v += q.h;
                s.resolve();
                s.eval(h);
                for (double *v : q.value) *v = key.second;
                s.resolve();
                sd[at] = prior::Mix * std::sqrt(0.5);
                other.push_back({J.size(), key.second});
                J.emplace_back(n), G.emplace_back(s.all.size(), 0.0), sd.push_back(sd[at]);
                for (int i = 0; i < n; ++i) J.back()[i] = (h[i] - g[i]) / q.h / f->noise[i];
            }
        }
        for (int k = 0; k < s.m.peaks.size(); ++k) s.m.peaks[k].shape = was[size_t(k)];
    }
    if (s.m.back.p[Slope].fixed && s.m.back.type != QLatin1String("linear")) {
        const double level = std::max(0.0, *std::min_element(f->bg.cbegin(), f->bg.cend()));
        if (level > 0) {
            J.emplace_back(n), G.emplace_back(s.all.size(), 0.0), sd.push_back(prior::Slope * level);
            for (int i = 0; i < n; ++i) J.back()[i] = (d.e[i] - d.e[0]) / f->noise[i];
        }
    }
    const double scale = std::max(1.0, f->chi2r) * f->corr;
    const size_t N = J.size();
    std::vector<int> use;
    for (size_t p = 0; p < N; ++p) use.push_back(int(p));
    std::vector<V> A, C;
    V b(N, 0.0), x;
    Solver::normal(J, use, A);
    for (size_t p = 0; p < N; ++p) {
        for (int i = 0; i < n; ++i) b[p] += J[p][i] * (d.y[i] - f0[i]) / f->noise[i];
        if (p >= nf) A[p][p] += scale / (sd[p] * sd[p]);
        else if (fitted[p]->priorErr > 0) {
            const double e2 = fitted[p]->priorErr * fitted[p]->priorErr;
            A[p][p] += scale / e2, b[p] += f->knownWeight * (fitted[p]->prior - fitted[p]->value) / e2;   // the weight it had in the fit: only what the fit held fixed moves the values
        }
    }
    if (!Solver::solve(A, b, x, &C)) return;
    // the step is only good near the fit: nothing moves farther than twice its uncertainty, m not beyond 0 and 1; what the fit left free follows
    bool cut = false;
    for (size_t p = nf; p < N; ++p) {
        double lo = -2 * sd[p], hi = 2 * sd[p];
        if (p < ps.size() && ps[p].mix) lo = std::max(lo, -*ps[p].value[0]), hi = std::min(hi, 1 - *ps[p].value[0]);
        for (const auto &[at, m] : other) if (at == p) lo = std::max(lo, -m), hi = std::min(hi, 1 - m);
        const double v = std::clamp(x[p], std::min(lo, 0.0), std::max(hi, 0.0));
        cut = cut || v != x[p];
        x[p] = v;
    }
    if (cut) {
        std::vector<V> F(nf, V(nf));
        V rest(nf), y;
        for (size_t p = 0; p < nf; ++p) {
            rest[p] = b[p];
            for (size_t q = 0; q < nf; ++q) F[p][q] = A[p][q];
            for (size_t q = nf; q < N; ++q) rest[p] -= A[p][q] * x[q];
        }
        if (!Solver::solve(F, rest, y)) return;
        std::copy(y.begin(), y.end(), x.begin());
    }
    for (size_t p = 0; p < N; ++p) for (size_t q = 0; q < N; ++q) C[p][q] = C[p][q] * scale + x[p] * x[q];
    auto cov = [&](size_t i, size_t j) {
        double c = 0;
        for (size_t p = 0; p < N; ++p) if (G[p][i] != 0) for (size_t q = 0; q < N; ++q) c += G[p][i] * C[p][q] * G[q][j];
        return c;
    };
    const int np = int(s.m.peaks.size());
    f->noiseCov = f->areaCov;
    for (int k = 0; k < np; ++k) {
        for (int l = 0; l < np; ++l) f->areaCov[k][l] = cov(size_t(k * NParam + Area), size_t(l * NParam + Area));
        for (int q = 0; q < NParam; ++q) {
            double &e = f->model.peaks[k].p[q].err;
            if (std::isfinite(e) && !f->model.peaks[k].p[q].fixed) e = std::max(e, std::sqrt(std::max(0.0, cov(size_t(k * NParam + q), size_t(k * NParam + q)))));
        }
    }
    for (int q = 0; q < NBack; ++q) {
        double &e = f->model.back.p[q].err;
        const size_t i = size_t(np * NParam + q);
        if (std::isfinite(e) && !f->model.back.p[q].fixed) e = std::max(e, std::sqrt(std::max(0.0, cov(i, i))));
    }
    setTotal(f, base(r.name));
}

double Fit::backCov(const QString &a, const QString &b) const {
    Fit own = *this;
    setTotal(&own, a);
    const double x = own.total;
    setTotal(&own, b);
    double sum = 0, weights = 1;
    for (const Tried &t : tried) weights += t.weight, sum += t.weight * (t.total.value(a) - x) * (t.total.value(b) - own.total);
    return sum / weights;
}

QVector<double> Fit::Tried::areasIn(int n) const {
    if (peaks.isEmpty()) return areas.size() == n ? areas : QVector<double>();
    QVector<double> out(n, 0.0);
    for (int j = 0; j < areas.size() && j < peaks.size(); ++j) if (peaks[j] >= 0 && peaks[j] < n) out[peaks[j]] = areas[j];
    return peaks.size() == areas.size() ? out : QVector<double>();
}

void backgroundSpread(const Region &r, Fit *f, const std::atomic_bool *stop) {
    if (!f->ok) return;
    f->byBack.clear(), f->byBackAreas.clear(), f->tried.clear();
    // docs/uncertainty.md: every background counts by exp(-BIC/2), its noise as in the covariance of the fit
    const auto keep = [&](const Fit &g, const QVector<int> &out) {   // out: the peaks of this fit that g leaves out
        const double scale = std::max(1., f->chi2r) * std::max(1., f->corr);
        const double worse = g.points == f->points ? (g.chi2 - f->chi2) / scale + (g.nfree - f->nfree) * std::log(double(f->points)) : (g.chi2r - f->chi2r) * f->points / scale;
        Fit::Tried t{std::exp(-std::clamp(worse, -20., 200.) / 2), {}, {}};
        for (int k = 0, j = 0; k < f->model.peaks.size() && j < g.model.peaks.size(); ++k) if (!out.contains(k)) t.peaks << k, ++j;
        for (const Peak &k : g.model.peaks) t.total[k.line] += k.p[Area].value, t.areas << k.p[Area].value;
        f->tried << t;
    };
    f->backShift = f->low = f->high = NAN;   // stays so when no other background fits: not checked is not zero
    const auto range = [f](double total) { f->low = std::fmin(std::fmin(f->low, f->total), total), f->high = std::fmax(std::fmax(f->high, f->total), total); };
    for (Peak &k : f->model.peaks) k.backShift = NAN;
    const Background &own = f->model.back;
    const bool slope = !own.p[Slope].fixed;
    QVector<Model> others;
    const auto add = [&](const char *type, bool sloping, bool bent, double lo, double hi) {
        Model m = f->model;
        m.back = Background();
        m.back.type = QLatin1String(type), m.lo = lo, m.hi = hi;
        m.back.p[Slope].fixed = !sloping, m.back.p[Curve].fixed = !bent;
        for (Peak &k : m.peaks) if (noArea(k)) k.p[Area] = Param::fix(0);   // a peak that the data do not need stands for no background
        if (bent) m.back.p[Step] = Param::fix(own.type == QLatin1String("shirley") ? own.p[Step].value : 0);   // a step and a bend can stand for each other
        others << m;
    };
    const double lo = f->model.lo, hi = f->model.hi;
    if (own.type != QLatin1String("shirley") || slope) add("shirley", false, false, lo, hi);
    if (own.type != QLatin1String("shirley-static")) add("shirley-static", false, false, lo, hi);
    if (own.type != QLatin1String("linear")) add("linear", true, false, lo, hi);
    if (own.type != QLatin1String("tougaard")) add("tougaard", false, false, lo, hi);
    if (own.type != QLatin1String("shirley") || !slope) add("shirley", true, false, lo, hi);
    add("shirley", true, true, lo, hi);
    const double first = *std::min_element(r.be.cbegin(), r.be.cend()), last = *std::max_element(r.be.cbegin(), r.be.cend());
    if ((lo > first + 1.5 * r.step || hi < last - 1.5 * r.step)) add("shirley", true, true, first, last);
    // components can stand for a bent background: without each of those beside the largest, without all on one side of it, without all
    const auto &ps = f->model.peaks;
    const QString line = base(r.name);
    int big = -1;
    for (int k = 0; k < ps.size(); ++k) if (ps[k].line == line && (big < 0 || ps[k].p[Area].value > ps[big].p[Area].value)) big = k;
    Model bent = f->model;
    for (const Model &m : others) if (!m.back.p[Curve].fixed && m.lo == lo && m.hi == hi) bent = m;
    QVector<QVector<int>> without(others.size());
    const auto drop = [&](const QVector<int> &out) {
        if (out.isEmpty() || without.contains(out)) return;
        Model m = bent;
        for (int k = 0; k < ps.size(); ++k) {   // what followed a peak that is left out gets its free value
            if (out.contains(k)) continue;
            for (int c = 0; c < NParam; ++c)
                for (int q : out) {
                    Param &p = m.peaks[k].p[c];
                    if (p.tie != ps[q].name || !p.tieRegion.isEmpty()) continue;
                    if ((c != Fwhm && c != Mix) || !ps[q].p[c].tie.isEmpty()) return;
                    const double v = p.value;
                    p = ps[q].p[c], p.value = v;
                }
        }
        for (int j = int(out.size()) - 1; j >= 0; --j) m.peaks.removeAt(out[j]);
        m.back.p[Twist].fixed = false;
        if (own.type == QLatin1String("shirley")) m.back.p[Step] = own.p[Step], m.back.p[Step].fixed = false;
        others << m, without << out;
    };
    QVector<int> below, above, all;
    for (int k = 0; k < ps.size(); ++k) if (ps[k].line == line && k != big && !noArea(ps[k])) all << k, (ps[k].p[Centre].value < ps[big].p[Centre].value ? below : above) << k;
    for (int k : all) drop({k});
    drop(below), drop(above), drop(all);
    for (int i = 0; i < others.size(); ++i) {
        const Model &m = others[i];
        const Fit g = fitRegion(r, m, stop, false);
        if (g.stopped) {
            f->byBack.clear(), f->byBackAreas.clear(), f->tried.clear(), f->backShift = f->low = f->high = NAN;
            for (Peak &k : f->model.peaks) k.backShift = NAN;
            return;
        }
        if (!g.ok || g.chi2r > 1.5 * std::max(1.0, f->chi2r)) continue;   // the data rule it out
        if (!without[i].isEmpty()) {   // the simpler model, unless the data are clearly against it (BIC, as in the choice of the model)
            const double count = std::log(double(f->points));
            if (g.chi2 + g.nfree * count > f->chi2 + f->nfree * count + 10) continue;
            f->backShift = std::fmax(f->backShift, std::abs(g.total - f->total)), range(g.total);
            for (int k : without[i]) f->model.peaks[k].backShift = ps[k].p[Area].value;
            keep(g, without[i]);
            continue;
        }
        if (m.back.p[Curve].fixed && m.back.p[Slope].fixed == (m.back.type != QLatin1String("linear"))) {
            f->byBack[m.back.type] = g.total;
            QVector<double> &a = f->byBackAreas[m.back.type];
            a.clear();
            for (const Peak &k : g.model.peaks) a << k.p[Area].value;
        }
        if (g.bg.size() == f->bg.size()) {   // the same background under another name (Shirley without a step is a straight line): nothing was tried
            bool same = true;
            for (int i = 0; i < g.bg.size() && same; ++i) same = std::abs(g.bg[i] - f->bg[i]) < 0.02 * f->noise[i];
            if (same) continue;
        }
        keep(g, {});
        f->backShift = std::fmax(f->backShift, std::abs(g.total - f->total)), range(g.total);
        for (int k = 0; k < g.model.peaks.size(); ++k)
            f->model.peaks[k].backShift = std::fmax(f->model.peaks[k].backShift, std::abs(g.model.peaks[k].p[Area].value - f->model.peaks[k].p[Area].value));
    }
}

Model modelFrom(const Region &r) {
    Model m;
    m.region = r.name;
    double lo = INFINITY, hi = -INFINITY;
    for (int i : r.fitted()) lo = std::min(lo, r.be[i]), hi = std::max(hi, r.be[i]);
    m.lo = lo, m.hi = hi;
    const QVector<Component> cs = r.components();
    QMap<int, int> mate;
    QSet<int> partner;
    for (const DoubletPairs &p : doubletPairs(cs, r.name))
        for (const auto &q : p.pairs) mate[q.first] = q.second, partner << q.second;
    for (int i = 0; i < cs.size(); ++i) {
        if (partner.contains(i) || !(cs[i].area > 0)) continue;
        Peak k;
        k.name = cs[i].name;
        k.line = orbitalOf(cs[i].name, r.name);
        const double w = std::clamp(cs[i].fwhm + r.step / 2, 0.4, 6.0);
        k.p[Centre] = Param::free(cs[i].centre, cs[i].centre - 1, cs[i].centre + 1);
        k.p[Fwhm] = Param::free(w, std::max(0.3, w / 2), w * 1.5);
        k.p[Mix] = m.peaks.isEmpty() ? Param::free(0.3, 0, 1) : Param::tied(m.peaks[0].name, 1);
        k.p[Area].value = cs[i].area;
        if (mate.contains(i)) {
            const Component &c = cs[mate[i]];
            const Doublet t = doubletAt(k.line, cs[i].centre);
            k.split = std::abs(c.centre - cs[i].centre - t.split) < 0.1 + 0.1 * t.split ? c.centre - cs[i].centre : t.split;
            k.ratio = t.ratio;
            const double q = cs[i].fwhm > 0 ? c.fwhm / cs[i].fwhm : 1;
            if (q > 1.15) k.p[WidthRatio] = Param::free(q, 0.8, 4);
            k.p[Area].value += c.area;
        }
        m.peaks << k;
    }
    return m;
}

int partlyCharged(const Model &m) {
    int n = 0;
    for (; 2 * n + 1 < m.peaks.size(); ++n) {
        const Peak &a = m.peaks[2 * n], &b = m.peaks[2 * n + 1];
        if (!(hasTail(a.shape) && a.p[Alpha].fixed && a.p[Alpha].value > 0.99 && !b.under && !hasTail(b.shape) && b.line == a.line && b.p[Centre].tie == a.name && b.p[Centre].by == 0)) break;
    }
    return n;
}

Region toRegion(const Region &data, const Fit &f, bool doubt) {
    Region r = data;
    const int n = r.be.size();
    if (!(std::isfinite(r.exposure) && r.exposure > 0)) r.exposure = countsPerCps(data);
    r.bg = r.env = QVector<double>(n, NAN);
    r.comps.clear();
    r.others.clear();
    r.alignProblem.clear();
    r.sp2.clear();
    r.under.clear();
    if (!f.ok) return r;
    QMap<double, int> at;
    for (int i = 0; i < f.be.size(); ++i) at[f.be[i]] = i;
    QVector<int> idx(n, -1);
    for (int i = 0; i < n; ++i) if (std::isfinite(r.spec[i]) && at.contains(r.be[i])) idx[i] = at[r.be[i]], r.bg[i] = f.bg[idx[i]], r.env[i] = f.env[idx[i]];
    for (int k = 0; k < f.model.peaks.size(); ++k)   // peaks of other lines (Na KLL, Fe 3p under Li 1s) are background to this one
        if (f.model.peaks[k].line != base(data.name) && !hasFactor(f.model.peaks[k].line))
            for (int i = 0; i < n; ++i) if (idx[i] >= 0) r.bg[i] += f.curves[k][idx[i]], r.under.resize(n), r.under[i] += f.curves[k][idx[i]];
    const auto &ps = f.model.peaks;
    r.doubt = doubt;
    for (int k = 0; k < ps.size(); ++k) {   // the 3p and Auger lines of other elements that were fitted: the checks compare them with the 2p lines
        if (ps[k].line == base(data.name) || !(ps[k].line.endsWith(QLatin1String(" 3p")) || ps[k].line.endsWith(QLatin1String(" LMM")) || ps[k].line == QLatin1String("F KLL")) || r.other(ps[k].line)) continue;
        Region::Other o{ps[k].line, 0, NAN};
        double var = 0;
        for (int i = k; i < ps.size(); ++i) {
            if (ps[i].line != o.line) continue;
            o.areaT += ps[i].areaT;
            for (int j = k; j < ps.size() && !f.areaCov.isEmpty(); ++j) if (ps[j].line == o.line) var += f.areaCov[i][j] * ps[i].perArea * ps[j].perArea;
        }
        if (var > 0) o.err = std::sqrt(var);
        r.others << o;
    }
    auto beyond = [&](const Peak &p) { return p.ratio > 0 && p.p[Centre].value + p.split > f.be.last(); };   // the second line peaks beyond the scan: no measured peak, its flank is background
    auto firstLine = [&](const Peak &p) { return shapeCurve(p.shape, f.be, p.p[Centre].value, p.p[Fwhm].value, p.p[Mix].value, p.p[Alpha].value, p.p[Cut].value); };
    for (int k = 0; k < f.model.peaks.size(); ++k) {   // before the components, which are drawn on the background
        const Peak &p = f.model.peaks[k];
        if ((p.line != base(data.name) && !hasFactor(p.line)) || !beyond(p)) continue;
        const auto a = firstLine(p);
        for (int i = 0; i < n; ++i) if (idx[i] >= 0) r.bg[i] += f.curves[k][idx[i]] - p.p[Area].value / (1 + p.ratio) * a[idx[i]];
    }
    auto put = [&](const QString &name, auto value) {
        QVector<double> y(n, NAN);
        for (int i = 0; i < n; ++i) if (idx[i] >= 0) y[i] = r.bg[i] + value(idx[i]);
        r.comps.append({name, y});
    };
    for (int k = 0; k < f.model.peaks.size(); ++k) {
        const Peak &p = f.model.peaks[k];
        if (p.line != base(data.name) && !hasFactor(p.line)) continue;   // another line's signal, already in the background
        if (k < 2 * partlyCharged(f.model)) {   // one species: its position is that of the sharp part
            if (k % 2) put(p.name, [&](int i) { return f.curves[k - 1][i] + f.curves[k][i]; });
            continue;
        }
        if (p.sp2 && hasTail(p.shape)) r.sp2 = p.name;
        if (!(p.ratio > 0)) { put(p.name, [&](int i) { return f.curves[k][i]; }); continue; }
        const double share = 1 / (1 + p.ratio);
        const auto a = firstLine(p);
        const QString l = p.line, j1 = l.endsWith('p') ? "3/2" : l.endsWith('d') ? "5/2" : "7/2", j2 = l.endsWith('p') ? "1/2" : l.endsWith('d') ? "3/2" : "5/2";
        QString tail = p.name.startsWith(l) ? p.name.mid(l.size()).trimmed() : p.name;
        tail.remove(j1 + QLatin1Char('+') + j2).remove(j1);
        tail = tail.simplified();
        auto named = [&](const QString &j) { return QStringLiteral("%1 %2 %3").arg(l, j, tail).trimmed(); };
        put(named(j1), [&](int i) { return p.p[Area].value * share * a[i]; });
        if (!beyond(p)) put(named(j2), [&](int i) { return f.curves[k][i] - p.p[Area].value * share * a[i]; });
    }
    r.errors = {};
    // the amounts' uncertainties of the lines counted from this scan, of the areas Quantify reads: a first line measured alone (aloneLines)
    // whose peak is a doublet model with its partner beyond the scan is area / (1 + ratio), as its component above (and the Fit page's
    // factor per peak); every other peak its whole area
    Sample one;
    one.regions << r;
    const QSet<QString> single = aloneLines(one);
    QVector<double> w(ps.size(), 1.0);
    QSet<QString> weighted;
    for (int k = 0; k < ps.size(); ++k) if (ps[k].ratio > 0 && beyond(ps[k]) && single.contains(ps[k].line)) w[k] = 1 / (1 + ps[k].ratio), weighted << ps[k].line;
    auto amount = [&](const QString &line, auto area) { double a = 0; for (int k = 0; k < ps.size(); ++k) if (ps[k].line == line) a += w[k] * area(k); return a; };
    auto backCov = [&](const QString &a, const QString &b) {   // Fit::backCov on these amounts
        if (!weighted.contains(a) && !weighted.contains(b)) return f.backCov(a, b);
        const double xa = amount(a, [&](int k) { return ps[k].p[Area].value; }), xb = amount(b, [&](int k) { return ps[k].p[Area].value; });
        double sum = 0, weights = 1;
        for (const Fit::Tried &t : f.tried) {   // each background on its own peaks: one that leaves peaks out counts what it keeps
            const QVector<double> at = t.areasIn(int(ps.size()));
            const auto in = [&](const QString &l, double x) {   // areas not known per peak: the line's total in the same proportion
                if (!at.isEmpty()) return amount(l, [&](int k) { return at[k]; });
                double whole = 0;
                for (const Peak &k : ps) if (k.line == l) whole += k.p[Area].value;
                return whole > 0 ? t.total.value(l) * x / whole : x;
            };
            weights += t.weight, sum += t.weight * (in(a, xa) - xa) * (in(b, xb) - xb);
        }
        return sum / weights;
    };
    QVector<double> totals;
    for (const Peak &k : ps) {   // this line, and those of other elements that are counted from this scan
        Fit g = f;
        setTotal(&g, k.line);
        if (r.errors.lines.contains(k.line) || (k.line != base(data.name) && !hasFactor(k.line)) || !(g.total > 0) || !std::isfinite(g.totalErr)) continue;
        r.errors.lines << k.line, totals << (weighted.contains(k.line) ? amount(k.line, [&](int q) { return ps[q].p[Area].value; }) : g.total);
    }
    for (int a = 0; a < totals.size(); ++a) {
        QVector<double> noise, shape;
        for (int b = 0; b < totals.size(); ++b) {
            double all = 0, n = 0;
            for (int i = 0; i < ps.size(); ++i) for (int j = 0; j < ps.size(); ++j) if (ps[i].line == r.errors.lines[a] && ps[j].line == r.errors.lines[b]) all += w[i] * w[j] * f.areaCov[i][j], n += w[i] * w[j] * (f.noiseCov.isEmpty() ? f.areaCov[i][j] : f.noiseCov[i][j]);
            if (a == b) n = std::clamp(n, 0., all);
            double s = all - n + backCov(r.errors.lines[a], r.errors.lines[b]);
            if (a == b) s = std::max(s + (f.misses() || f.sumDoubtful() ? f.residual * f.residual : 0), 1e-4 * totals[a] * totals[a]);
            noise << n / totals[a] / totals[b], shape << s / totals[a] / totals[b];
        }
        r.errors.noise << noise, r.errors.shape << shape;
    }
    return r;
}

}  // namespace fit
}  // namespace xps
