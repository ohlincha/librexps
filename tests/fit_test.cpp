#include <QDir>
// Peak fitting on synthetic spectra with known answers and Poisson noise (no measured data).
// librexps-fittest rules      one small spectrum per rule of the proposed model (ctest)
// librexps-fittest excluded [N]   a compound that another line excludes, and one that is there (ctest)
// librexps-fittest stop       a calculation that is stopped (ctest)
// librexps-fittest tables     splittings and factors in use; a fit saved with an older splitting keeps it (ctest)
// librexps-fittest single ID  a doublet's first line measured alone (Cu 2p3/2): the Fit page, the uncertainty, a proposed Mn metal doublet (ctest, one ID per known fault)
// librexps-fittest uncertainty [N] [0-5]   how often the true area lies within ±: 0 ordinary spectra, 1-5 those where ± could be too small
// librexps-fittest            statistics on many spectra, many minutes (ctest only with LIBREXPS_FIT_STUDY=1, as "study")
// librexps-fittest N [seed]   the study: N spectra per case, coverage and false components printed
// librexps-fittest N mixed [seed]   shapes and backgrounds drawn at random; N ideal [seed]: the same with those the program assumes
// librexps-fittest N K [seed]   K 2p in the C 1s scan, CF2, CF3 and the satellite of graphite
// librexps-fittest N C [seed]   C 1s of sp2 carbon (asymmetric, with satellite), and of carbon without sp2
// librexps-fittest N 3p [seed]   the same for Fe, Mn, Co and Ni 3p under Li 1s
#include "core/assess.h"
#include "core/checks.h"
#include "core/species.h"
#include "core/fit.h"
#include "core/fit_texts.h"
#include "core/load.h"
#include "consistent.h"
#include "noise.h"

#ifdef __linux__
#include <cstring>
#include <sys/resource.h>
#endif
#include <QElapsedTimer>
#include <QFile>
#include <QRegularExpression>
#include <QCoreApplication>
#include <QTemporaryDir>
#include <atomic>
#include <chrono>
#include <cstdio>
#include <functional>
#include <map>
#include <mutex>
#include <numeric>
#include <QJsonArray>
#include <QJsonDocument>
#include <QJsonObject>
#include <QRegularExpression>
#include <random>
#include <string>
#include <thread>

using namespace xps;
using namespace xps::fit;

namespace {
int failures = 0;
bool check(bool ok, const char *what, double v = NAN) {
    if (!ok) ++failures, std::printf("FAILED %s (%g)\n", what, v);
    return ok;
}
FitAnswers checked(const SampleFit &s, int region) {   // every answer this program asks for keeps the rules of consistent.h
    const FitAnswers a = answers(s, region);
    for (const QString &t : contradictions(s, region, a)) check(false, qPrintable(t));
    return a;
}
// The random numbers of noise.h: mean, variance and the share below the mean, against the sums of the exact probabilities; and the same numbers on every computer
void randomNumbers() {
    std::mt19937 g(1);
    const int n = 200000;
    for (double mean : {0.3, 4., 11.9, 12.1, 40., 3000., 2e6}) {
        double sum = 0, sq = 0, share = 0, low = 0;
        for (int i = 0; i < n; ++i) { const double k = noise::poisson(g, mean); sum += (k - mean) / n, sq += (k - mean) * (k - mean) / n, share += double(k <= mean) / n; }
        for (double k = std::floor(mean); k >= 0 && k > mean - 12 * std::sqrt(mean) - 12; --k) low += std::exp(k * std::log(mean) - mean - std::lgamma(k + 1));
        check(std::abs(sum) < 4 * std::sqrt(mean / n), "Poisson: mean", mean);
        check(std::abs(sq / mean - 1) < 4 * std::sqrt((2 + 1 / mean) / n), "Poisson: variance", mean);
        check(std::abs(share - low) < 4 * std::sqrt(low * (1 - low) / n), "Poisson: share up to the mean", mean);
    }
    double sum = 0, sq = 0, one = 0, u = 0, u2 = 0;
    for (int i = 0; i < n; ++i) { const double z = noise::normal(g), x = noise::uniform(g); sum += z / n, sq += z * z / n, one += double(std::abs(z) < 1) / n, u += x / n, u2 += x * x / n; }
    check(std::abs(sum) < 4 / std::sqrt(n) && std::abs(sq - 1) < 4 * std::sqrt(2. / n) && std::abs(one - 0.682689) < 4 * std::sqrt(0.2166 / n), "normal", sq);
    check(std::abs(u - 0.5) < 4 * std::sqrt(1 / 12. / n) && std::abs(u2 - 1 / 3.) < 4 * std::sqrt(4 / 45. / n), "uniform", u);
    std::mt19937 same(5);
    std::string first;
    for (double mean : {3., 50., 1e4, 1e6}) first += std::to_string(long(noise::poisson(same, mean))) + " ";
    first += std::to_string(std::lround(1e6 * noise::normal(same)));
    if (!noise::other()) check(first == "1 49 10051 1001563 2845602", first.c_str());
}
struct True { double centre, w, area; double split = 0, ratio = 0; Shape s = Shape::Product; double m = 0.3, alpha = 0; };
// Shirley step k, level cps; exposure s per point
Region make(const QString &line, double lo, double hi, const std::vector<True> &t, double level, double k, double exposure, std::mt19937 &rng, bool shared = false, double slope = 0) {
    Region r;
    r.name = line, r.step = 0.1, r.exposure = exposure;
    for (double e = hi; e > lo - 1e-9; e -= 0.1) r.be << e;
    QVector<double> sum(r.be.size(), 0.0);
    for (const True &q : t) {
        const double f = 1 / (1 + q.ratio);
        auto a = shapeCurve(q.s, QVector<double>(r.be.crbegin(), r.be.crend()), q.centre, q.w, q.m, q.alpha);
        auto b = q.ratio > 0 ? shapeCurve(q.s, QVector<double>(r.be.crbegin(), r.be.crend()), q.centre + q.split, q.w, q.m, q.alpha) : QVector<double>(a.size(), 0.0);
        const int n = int(a.size());
        for (int i = 0; i < n; ++i) sum[n - 1 - i] += q.area * f * (a[i] + q.ratio * b[i]);
    }
    r.spec.resize(r.be.size());
    double c = 0;
    for (int i = int(r.be.size()) - 1; i >= 0; --i) {
        if (i + 1 < r.be.size()) c += 0.05 * (sum[i] + sum[i + 1]);
        const double v = level + k * c + slope * (r.be[i] - lo) + sum[i];
        r.spec[i] = noise::poisson(rng, v * exposure) / exposure;
    }
    if (shared) {   // neighbouring points share noise, as in smoothed or resampled spectra
        const QVector<double> y = r.spec;
        for (int i = 1; i + 1 < y.size(); ++i) r.spec[i] = 0.15 * y[i - 1] + 0.7 * y[i] + 0.15 * y[i + 1];
    }
    r.bg = r.env = QVector<double>(r.be.size(), NAN);
    return r;
}
Model model(const Region &r, const std::vector<True> &t, bool linked) {
    Model m;
    m.region = r.name;
    for (size_t i = 0; i < t.size(); ++i) {
        Peak k;
        k.name = QStringLiteral("%1 %2").arg(r.name).arg(i + 1), k.line = r.name, k.shape = t[i].s;
        k.p[Centre] = Param::free(t[i].centre + 0.15, t[i].centre - 1, t[i].centre + 1);
        k.p[Fwhm] = linked && i ? Param::tied(m.peaks[0].name, 1) : Param::free(t[i].w * 1.2, 0.3, 4);
        k.p[Mix] = Param::fix(t[i].m);
        if (t[i].alpha > 0) k.p[Alpha] = Param::free(0.05, 0, 0.5);
        k.split = t[i].split, k.ratio = t[i].ratio;
        m.peaks << k;
    }
    return m;
}
struct Case { const char *name; QString line; double lo, hi; std::vector<True> t; double level, k, exposure; bool linked; bool shared = false; };
std::vector<Case> cases() {
    return {
        {"1 strong", "C 1s", 280, 294, {{284.8, 1.2, 20000}}, 1500, 0.02, 1.3, false},
        {"1 weak (peak = background noise x 7)", "C 1s", 280, 294, {{284.8, 1.4, 420}}, 1500, 0.02, 1.3, false},
        {"2 apart, 1.4 eV", "C 1s", 280, 294, {{284.8, 1.2, 12000}, {286.2, 1.2, 4000}}, 1500, 0.02, 1.3, true},
        {"2 overlapping, 0.8 eV, widths free", "O 1s", 526, 540, {{531.2, 1.4, 15000}, {532.0, 1.4, 9000}}, 3000, 0.02, 1.3, false},
        {"3, one weak", "C 1s", 280, 294, {{284.8, 1.2, 12000}, {286.4, 1.2, 4000}, {289.0, 1.2, 900}}, 1500, 0.02, 1.3, true},
        {"P 2p doublet", "P 2p", 128, 142, {{133.4, 1.3, 1500, 0.87, 0.5}}, 400, 0.02, 1.3, false},
        {"2 P 2p doublets, 1.3 eV", "P 2p", 128, 142, {{133.4, 1.3, 3000, 0.87, 0.5}, {134.7, 1.3, 1500, 0.87, 0.5}}, 400, 0.02, 1.3, true},
        {"Voigt", "F 1s", 680, 694, {{685.1, 1.5, 30000, 0, 0, Shape::Voigt, 0.4}}, 3000, 0.02, 1.3, false},
        {"tail", "C 1s", 280, 296, {{284.4, 0.8, 30000, 0, 0, Shape::Tail, 0.3, 0.1}}, 1500, 0.01, 1.3, false},
        {"few counts (background 20, peak 40)", "B 1s", 186, 200, {{192.5, 1.6, 65}}, 15, 0.02, 1.3, false},
    };
}
void coverage(int n, unsigned seed, bool strict) {
    std::mt19937 rng(seed);
    std::printf("Right model: share of spectra within 1 and 2 standard deviations (expected 68 and 95 %%); bias in standard deviations\n");
    for (const Case &c : cases()) {
        int a1 = 0, a2 = 0, p1 = 0, p2 = 0, all = 0, none = 0, t1 = 0, t2 = 0, tn = 0;
        double bias = 0, chi = 0;
        for (int i = 0; i < n; ++i) {
            const Region r = make(c.line, c.lo, c.hi, c.t, c.level, c.k, c.exposure, rng, c.shared);
            const Fit f = fitRegion(r, model(r, c.t, c.linked));
            chi += f.chi2r / n;
            double sum = 0;
            for (const True &q : c.t) sum += q.area;
            if (std::isfinite(f.totalErr)) ++tn, t1 += std::abs(f.total - sum) < f.totalErr, t2 += std::abs(f.total - sum) < 2 * f.totalErr;
            for (size_t j = 0; j < c.t.size(); ++j) {
                const Peak &k = f.model.peaks[int(j)];
                if (!std::isfinite(k.p[Area].err) || !std::isfinite(k.p[Centre].err)) { ++none; continue; }
                const double z = (k.p[Area].value - c.t[j].area) / k.p[Area].err, y = (k.p[Centre].value - c.t[j].centre) / k.p[Centre].err;
                a1 += std::abs(z) < 1, a2 += std::abs(z) < 2, p1 += std::abs(y) < 1, p2 += std::abs(y) < 2, bias += z, ++all;
            }
        }
        const double N = std::max(1, all) / 100.0;
        std::printf("  %-40s area %5.1f %5.1f  position %5.1f %5.1f  total %5.1f %5.1f  bias %+.2f  chi2r %.2f  without uncertainty %d\n", c.name, a1 / N, a2 / N, p1 / N, p2 / N,
                    100.0 * t1 / std::max(1, tn), 100.0 * t2 / std::max(1, tn), bias / std::max(1, all), chi, none);
        if (strict) check(a2 / N > 88 && p2 / N > 88, c.name, a2 / N);
    }
}
// ---- how often the true area lies within ± and twice ±, where the ± could be too small (librexps-fittest uncertainty [N]) ----
Region sampled(const QString &line, QVector<double> be, const std::vector<True> &t, double cut, double level, double k, double exposure, std::mt19937 &rng) {   // any distances between the points
    Region r;
    std::sort(be.begin(), be.end());
    QVector<double> sum(be.size(), 0.0);
    for (const True &q : t) {
        const auto a = shapeCurve(q.s, be, q.centre, q.w, q.m, q.alpha, cut);
        const auto b = q.ratio > 0 ? shapeCurve(q.s, be, q.centre + q.split, q.w, q.m, q.alpha, cut) : QVector<double>(be.size(), 0.0);
        for (int i = 0; i < be.size(); ++i) sum[i] += q.area / (1 + q.ratio) * (a[i] + q.ratio * b[i]);
    }
    double c = 0;
    for (int i = 0; i < be.size(); ++i) {
        if (i) c += (be[i] - be[i - 1]) * (sum[i] + sum[i - 1]) / 2;
        r.be.prepend(be[i]), r.spec.prepend(noise::poisson(rng, (level + k * c + sum[i]) * exposure) / exposure);
    }
    r.name = line, r.step = 0.1, r.exposure = exposure, r.bg = r.env = QVector<double>(r.be.size(), NAN);
    return r;
}
QVector<double> steps(double lo, double hi, double d) { QVector<double> e; for (int i = 0; lo + i * d < hi + 1e-9; ++i) e << lo + i * d; return e; }
struct Share {   // of the areas within 1 and 2 standard deviations
    int n = 0, one = 0, two = 0, none = 0;
    std::vector<double> err;
    double sum = 0;
    void add(double area, double e, double truth) {
        if (!std::isfinite(e)) { ++none; return; }
        ++n, one += std::abs(area - truth) < e, two += std::abs(area - truth) < 2 * e, err.push_back(e / truth), sum += (area - truth) / e;
    }
    double within(int k) const { return 100.0 * (k == 1 ? one : two) / std::max(1, n); }
    QString text() {
        std::sort(err.begin(), err.end());
        return QStringLiteral("%1 %2  ± %3 %  mean error %4 ±  (%5 without ±)").arg(within(1), 5, 'f', 1).arg(within(2), 5, 'f', 1).arg(err.empty() ? NAN : 100 * err[err.size() / 2], 0, 'f', 2).arg(sum / std::max(1, n), 0, 'f', 2).arg(none);
    }
};
struct Trial { Region r; Model m; std::vector<double> truth; };   // the last of truth: the total
void trial(const char *name, int n, const std::function<Trial(std::mt19937 &)> &draw, double least = 0) {
    std::mt19937 rng(20);
    std::vector<Share> bare, full;
    int limits = 0;
    for (int i = 0; i < n; ++i) {
        const Trial t = draw(rng);
        Fit f = fitRegion(t.r, t.m);
        for (const Param &p : f.model.back.p) limits += p.atLimit;
        for (const Peak &k : f.model.peaks) limits += k.p[Centre].atLimit;
        bare.resize(t.truth.size()), full.resize(t.truth.size());
        for (std::vector<Share> *to : {&bare, &full}) {
            for (size_t j = 0; j + 1 < t.truth.size(); ++j) (*to)[j].add(f.model.peaks[int(j)].p[Area].value, f.model.peaks[int(j)].p[Area].err, t.truth[j]);
            to->back().add(f.total, f.totalErr, t.truth.back());
            if (to == &bare) shapeSpread(t.r, &f);
        }
    }
    std::printf("%s (at a limit: %d of %d)\n", name, limits, n);
    for (size_t j = 0; j < full.size(); ++j) {
        const QString what = j + 1 == full.size() ? QStringLiteral("total ") : QStringLiteral("peak %1").arg(j + 1);
        std::printf("  %s  noise alone %s\n          with shape  %s\n", qPrintable(what), qPrintable(bare[j].text()), qPrintable(full[j].text()));
        if (least > 0) check(full[j].within(2) >= least, name, full[j].within(2));
    }
    std::fflush(stdout);
}
Model given(const QString &line, const std::vector<True> &t, double off = 0, double lim = 1) {
    Model m;
    m.region = line;
    for (size_t i = 0; i < t.size(); ++i) {
        Peak k;
        k.name = QStringLiteral("%1 %2").arg(line).arg(i + 1), k.line = line, k.shape = t[i].s;
        k.p[Centre] = Param::free(t[i].centre + off, t[i].centre + off - lim, t[i].centre + off + lim), k.p[Fwhm] = Param::free(t[i].w * 1.1, 0.3, 5), k.p[Mix] = Param::fix(t[i].m);
        k.split = t[i].split, k.ratio = t[i].ratio;
        m.peaks << k;
    }
    return m;
}
void uncertainty(int n, const std::string &only) {
    auto want = [&](const char *c) { return only.empty() || only == c; };
    const std::vector<True> one{{285, 1.5, 10000}}, weak{{285, 1.5, 500}}, two{{285, 1.4, 10000}, {286.5, 1.4, 3000}};
    if (want("1")) {
        for (const auto &[name, t] : {std::pair{"1 flat background, Shirley", one}, {"1 the same, weak", weak}, {"1 the same, two peaks", two}})
            trial(name, n, [&, t = t](std::mt19937 &rng) { std::vector<double> a; double s = 0; for (const True &q : t) a.push_back(q.area), s += q.area; a.push_back(s);
                                                    return Trial{sampled("C 1s", steps(280, 290, 0.1), t, 10, 1000, 0, 1, rng), given("C 1s", t), a}; });
        for (double off : {0.0, 0.1, 0.3})   // the true centre of the second peak at its limit, and beyond it
            trial(qPrintable(QStringLiteral("1 centre of peak 2 %1 eV beyond its limit").arg(off)), n, [&](std::mt19937 &rng) {
                Trial x{sampled("C 1s", steps(280, 292, 0.1), two, 10, 1000, 0.02, 1, rng), given("C 1s", two), {10000, 3000, 13000}};
                Param &c = x.m.peaks[1].p[Centre];
                c.lo = 286.5 + off, c.hi = c.lo + 2, c.value = c.lo + 0.5;
                return x; });
    }
    if (want("2")) trial("2 the area of peak 2 is 0.5 ± 0.05 of peak 1", n, [&](std::mt19937 &rng) {
        const double by = noise::normal(rng, 0.5, 0.05);
        const std::vector<True> t{{285, 1.4, 1000}, {288, 1.4, 1000 * by}};
        Trial x{sampled("C 1s", steps(278, 295, 0.1), t, 10, 300, 0.02, 2, rng), given("C 1s", t), {1000, 1000 * by, 1000 + 1000 * by}};
        x.m.peaks[1].p[Area] = Param::tied("C 1s 1", 0.5), x.m.peaks[1].p[Area].byErr = 0.05;
        return x; });
    if (want("3")) for (const auto &[name, kind] : {std::pair{"3 equal steps, exposure not known", 0}, {"3 0.05 eV on the peak, 0.5 eV beside it, exposure not known", 1}, {"3 0.1 eV on the peak, 0.5 eV beside it, exposure not known", 2}, {"3 two scans joined, exposure not known", 3}, {"3 two scans joined, sorted, exposure not known", 4}})
        for (double area : {3000., 100000.}) trial(qPrintable(QStringLiteral("%1, area %2").arg(name).arg(area)), n, [&, kind = kind](std::mt19937 &rng) {
            const std::vector<True> t{{285, 1.5, area}};
            QVector<double> be = steps(275, 295, 0.1);
            if (kind == 1 || kind == 2) be = steps(275, 283.01, 0.5) + steps(283.05, 286.95, kind == 1 ? 0.05 : 0.1) + steps(287, 295, 0.5);
            Trial x{sampled("C 1s", be, t, 10, 1000, 0.01, 10, rng), given("C 1s", t), {area}};
            if (kind >= 3) {
                const Region b = sampled("C 1s", steps(275.03, 294.95, 0.1), t, 10, 1000, 0.01, 10, rng);
                if (kind == 3) x.r.be += b.be, x.r.spec += b.spec;
                else for (int i = 0, at = 1; i < b.be.size() && at <= x.r.be.size(); ++i, at += 2) x.r.be.insert(at, b.be[i]), x.r.spec.insert(at, b.spec[i]);
                x.r.bg = x.r.env = QVector<double>(x.r.be.size(), NAN);
            }
            x.r.exposure = NAN;
            return x; });
    if (want("4")) for (int free = 0; free < 2; ++free) for (double hi : {3., 12.})
        trial(qPrintable(QStringLiteral("4 tail of a metal, exponent %1, the scan ends %2 eV above the peak").arg(free ? "fitted" : "given").arg(hi)), n, [&](std::mt19937 &rng) {
            const double alpha = std::clamp(noise::normal(rng, 0.15, 0.03), 0.02, 0.3), cut = std::max(2.0, noise::normal(rng, 10, 5));   // as docs/fitting.md takes them for carbon
            const std::vector<True> t{{84, 0.8, 30000, 3.67, 0.75, Shape::Tail, 0.3, alpha}};
            Trial x{sampled("Au 4f", steps(79, 87.67 + hi, 0.1), t, cut, 1500, 0.01, 1, rng), given("Au 4f", t), {30000}};
            x.m.peaks[0].p[Alpha] = free ? Param::free(0.08, 0, 0.3) : Param::fix(0.15);
            return x; });
    if (want("5")) {
        const std::vector<True> broad{{285, 3.5, 10000}}, close{{285, 1.2, 10000}, {285.4, 1.2, 6000}}, near{{285, 1.2, 10000}, {286, 1.2, 6000}};
        for (const auto &[name, t] : {std::pair{"5 broad peak, slope fitted", broad}, {"5 two peaks at 0.4 eV", close}, {"5 two peaks at 1.0 eV", near}}) for (double by : {0.2, 1., 5., 25.}) {
            std::mt19937 rng(20);
            int off = 0, worse = 0, held = 0, lost = 0, amiss = 0, fits = 0;
            Share share;
            for (int i = 0; i < n; ++i) {
                double all = 0;
                for (const True &q : t) all += q.area;
                const Region r = sampled("C 1s", steps(275, 295, 0.1), t, 10, 1000, 0.01, 1, rng);
                Model m = given("C 1s", t);
                if (t.size() == 1) m.back.p[Slope] = Param::free(0, -1e4, 1e4);
                for (Peak &k : m.peaks) k.p[Fwhm].value = t[0].w;
                for (size_t j = 0; j < t.size(); ++j) m.peaks[int(j)].p[Area].value = t[j].area;
                const Fit best = fitRegion(r, m);
                for (size_t j = 0; j < t.size(); ++j) m.peaks[int(j)].p[Area].value = t[j].area * (j ? 1 / by : by), m.peaks[int(j)].p[Centre].value += 0.6, m.peaks[int(j)].p[Fwhm].value = by > 1 ? 0.5 : 4;
                const Fit f = fitRegion(r, m);
                if (!f.ok || !best.ok) { ++lost; continue; }
                ++fits;
                bool a = std::abs(f.total - best.total) > 3 * best.totalErr;
                for (size_t j = 0; j < t.size(); ++j) a = a || std::abs(f.model.peaks[byEnergy(f)[int(j)]].p[Area].value - best.model.peaks[byEnergy(best)[int(j)]].p[Area].value) > 3 * best.model.peaks[byEnergy(best)[int(j)]].p[Area].err;
                off += a, worse += f.chi2 > best.chi2 + 1, held += f.chi2 > best.chi2 + 1 && std::any_of(f.model.peaks.cbegin(), f.model.peaks.cend(), [](const Peak &k) { return k.p[Centre].atLimit || k.p[Fwhm].atLimit; }), amiss += std::abs(f.total - all) > 3 * f.totalErr;
                share.add(f.total, f.totalErr, all);
            }
            std::printf("%s, area at the start x %g: of %d fits %d differ from the fit begun at the true values by more than 3 ±, %d have a chi2 higher by 1 (%d of them with a peak at a limit), %d are off the true total by 3 ±, %d refused\n  total %s\n", name, by, fits, off, worse, held, amiss, lost, qPrintable(share.text()));
            std::fflush(stdout);
        }
    }
    if (want("0")) for (const Case &c : cases()) {   // ordinary spectra
        double all = 0;
        for (const True &q : c.t) all += q.area;
        trial(c.name, n, [&](std::mt19937 &rng) { const Region r = make(c.line, c.lo, c.hi, c.t, c.level, c.k, c.exposure, rng, c.shared); return Trial{r, model(r, c.t, c.linked), {all}}; });
    }
}
void proposals(int n, unsigned seed, bool strict) {
    std::mt19937 rng(seed);
    std::printf("Proposed model: number of components found; undecided; line area within 2 standard deviations; its error\n");
    auto cs = cases();
    cs.push_back({"nothing", "C 1s", 280, 294, {}, 1500, 0, 1.3, false});
    cs.push_back({"1 very strong, true shape Voigt", "F 1s", 680, 694, {{685.1, 1.5, 300000, 0, 0, Shape::Voigt, 0.4}}, 9000, 0.02, 1.3, false});
    cs.push_back({"V 2p", "V 2p", 508, 528, {{517.0, 1.6, 12000, 7.4, 0.5}}, 3000, 0.02, 1.3, false});
    cs.push_back({"Al metal + oxide", "Al 2p", 68, 82, {{72.6, 0.5, 800, 0.44, 0.5}, {75.3, 1.5, 2500, 0.44, 0.5}}, 400, 0.02, 1.3, false});
    // not as the program assumes: several shapes and shared noise
    cs.push_back({"shared noise, 1", "O 1s", 526, 540, {{531.8, 1.5, 30000}}, 3000, 0.02, 1.3, false, true});
    cs.push_back({"shared noise, 2 at 1.4 eV", "C 1s", 280, 294, {{284.8, 1.2, 12000}, {286.2, 1.2, 4000}}, 1500, 0.02, 1.3, true, true});
    cs.push_back({"1 asymmetric (tail 0.05), not a metal", "O 1s", 526, 540, {{531.8, 1.5, 60000, 0, 0, Shape::Tail, 0.3, 0.05}}, 3000, 0.02, 1.3, false, true});
    cs.push_back({"1 asymmetric (tail 0.12), not a metal", "O 1s", 526, 540, {{531.8, 1.5, 60000, 0, 0, Shape::Tail, 0.3, 0.12}}, 3000, 0.02, 1.3, false, true});
    std::vector<True> spread;   // one species at potentials from 0 to 2 eV, falling
    for (int i = 0; i <= 20; ++i) spread.push_back({685.5 + 0.1 * i, 1.4, 60000 * std::exp(-i / 7.0) / 6.6});
    cs.push_back({"1 species, uneven charging over 2 eV", "F 1s", 680, 696, spread, 3000, 0.02, 1.3, false, true});
    for (const Case &c : cs) {
        std::map<int, int> count;
        int und = 0, in = 0, fits = 0, wrong = 0, ca = 0, cp = 0, cn = 0;
        double rel = 0;
        const int species = c.t.size() > 5 ? 1 : int(c.t.size());
        double err = 0;
        for (int i = 0; i < n; ++i) {
            const Region r = make(c.line, c.lo, c.hi, c.t, c.level, c.k, c.exposure, rng, c.shared);
            const Proposal p = propose(r);
            const int k = p.fit.ok ? int(p.fit.model.peaks.size()) : 0;
            ++count[k], und += p.undecided, wrong += k > species;
            double sum = 0;
            for (const True &q : c.t) sum += q.area;
            if (p.fit.ok && sum > 0) ++fits, in += std::abs(p.fit.total - sum) < 2 * p.fit.totalErr, rel += p.fit.totalErr / sum, err += std::abs(p.fit.total / sum - 1);
            if (k == int(c.t.size()))   // the components, when their number is right
                for (int j = 0; j < k; ++j) {
                    const Param *q = p.fit.model.peaks[j].p;
                    if (std::isfinite(q[Area].err)) ++cn, ca += std::abs(q[Area].value - c.t[size_t(j)].area) < 2 * q[Area].err, cp += std::abs(q[Centre].value - c.t[size_t(j)].centre) < 2 * q[Centre].err;
                }
        }
        std::printf("  %-40s true %d, found:", c.name, species);
        for (const auto &q : count) std::printf("  %d in %.1f %%", q.first, 100.0 * q.second / n);
        std::printf("; undecided %.1f %%; total %.1f %%; error %.2f %%; stated %.2f %%; components: area %.1f %%, position %.1f %%\n", 100.0 * und / n, 100.0 * in / std::max(1, fits), 100 * err / std::max(1, fits), 100 * rel / std::max(1, fits), 100.0 * ca / std::max(1, cn), 100.0 * cp / std::max(1, cn));
        if (strict && !(species == 1 && c.shared)) check(wrong <= 0.1 * n + 1, c.name, wrong);
    }
}
// The proposed model when shape, widths and background are not those it assumes: product or Voigt, m from 0 to 0.7, widths differing by up to 15 %, a sloping background
// ideal: the same with the shape and background the program assumes
void mixed(int n, unsigned seed, bool ideal = false) {
    std::mt19937 rng(seed);
    std::printf("%s: right number of components; then total and components within 1 and 2 standard deviations, median stated standard deviation\n", ideal ? "Shapes as assumed" : "Shapes drawn at random");
    const auto cs = cases();
    for (size_t c : {size_t(0), size_t(1), size_t(2), size_t(3), size_t(4), size_t(6), size_t(9)}) {
        const Case &q = cs[c];
        int right = 0, t1 = 0, t2 = 0, a1 = 0, a2 = 0, all = 0, fits = 0;
        std::vector<double> stated;
        for (int i = 0; i < n; ++i) {
            auto t = q.t;
            const Shape s = noise::uniform(rng) < 0.5 ? Shape::Product : Shape::Voigt;
            const double m = 0.7 * noise::uniform(rng);
            double sum = 0;
            for (True &k : t) {
                sum += k.area;
                if (!ideal) k.s = s, k.m = m, k.w *= 0.925 + 0.15 * noise::uniform(rng);
            }
            const Region r = make(q.line, q.lo, q.hi, t, q.level, q.k, q.exposure, rng, false, ideal ? 0 : q.level * 0.01 * noise::uniform(rng));
            const Proposal p = propose(r);
            if (!p.fit.ok) continue;
            ++fits, t1 += std::abs(p.fit.total - sum) < p.fit.totalErr, t2 += std::abs(p.fit.total - sum) < 2 * p.fit.totalErr, stated.push_back(p.fit.totalErr / sum);
            const auto &ps = p.fit.model.peaks;
            if (ps.size() != int(t.size())) continue;
            ++right;
            for (int j = 0; j < ps.size(); ++j) if (std::isfinite(ps[j].p[Area].err)) ++all, a1 += std::abs(ps[j].p[Area].value - t[size_t(j)].area) < ps[j].p[Area].err, a2 += std::abs(ps[j].p[Area].value - t[size_t(j)].area) < 2 * ps[j].p[Area].err;
        }
        const double f = 100.0 / std::max(1, fits), g = 100.0 / std::max(1, all);
        const auto mid = stated.begin() + long(stated.size() / 2);
        std::nth_element(stated.begin(), mid, stated.end());
        std::printf("  %-40s right %5.1f %%; total %5.1f %5.1f %%; components %5.1f %5.1f %%; stated %.2f %%; counts %d %d %d %d %d %d %d\n", q.name, 100.0 * right / n, f * t1, f * t2, g * a1, g * a2,
                    stated.empty() ? NAN : 100 * *mid, n, fits, t1, t2, all, a1, a2);
    }
}
// 3p lines under Li 1s with known areas: is Li found when it is there and only then, and is its area within the stated uncertainty?
// The 3p line has the energy, width and shape given here; its area is drawn evenly from the range its 2p line allows.
void metals(int n, unsigned seed, bool strict) {
    std::mt19937 rng(seed);
    std::printf("3p under Li 1s: Li reported, of these with the doubt whether it is there; its area within 1 and 2 standard deviations, error; no Li: limit below the true area; not separated\n");
    struct M { const char *el; double be2, split2, be3, w, li, lo, hi; };   // position of Li; range of 3p / 2p
    const std::vector<M> ms{{"Fe", 711, 13.1, 55.6, 3.0, 55.4, 0.1016, 0.165}, {"Mn", 642, 11.7, 49.0, 3.2, 55.4, 0.1023, 0.153}, {"Co", 780, 15.2, 60.6, 3.2, 55.4, 0.1007, 0.18}, {"Ni", 855, 17.3, 67.2, 3.0, 55.4, 0.0999, 0.205}};
    for (const M &m : strict ? std::vector<M>(ms.begin(), ms.begin() + 2) : ms)
        for (const bool odd : strict ? std::vector<bool>{false} : std::vector<bool>{false, true})   // odd: a shoulder 2.5 eV higher with a quarter of the area, which the model does not have
            for (const double li : strict ? std::vector<double>{0, 1500} : std::vector<double>{0, 300, 1500}) {
                int found = 0, in1 = 0, in2 = 0, not3p = 0, silent = 0, doubt = 0, low = 0;
                double err = 0;
                for (int i = 0; i < n; ++i) {
                    const double a2 = 20000, a3 = a2 * noise::uniform(rng, m.lo, m.hi);
                    std::vector<True> t{{m.be3, m.w, odd ? 0.75 * a3 : a3}};
                    if (QLatin1String(m.el) == QLatin1String("Ni")) t[0].split = 1.8, t[0].ratio = 0.5;
                    if (odd) t.push_back({m.be3 + 2.5, m.w, 0.25 * a3});
                    if (li > 0) t.push_back({m.li, 1.6, li});
                    Sample s;
                    s.regions << make("Li 1s", 44, 74, t, 300, 0.01, 1.3, rng)
                              << make(QLatin1String(m.el) + QStringLiteral(" 2p"), m.be2 - 11, m.be2 + m.split2 + 12, {{m.be2, 2.8, a2, m.split2, 0.5}}, 4000, 0.01, 1.3, rng);
                    const SampleFit f = fitSample(s);
                    const Proposal &p = f.fits[0];
                    const QString name = QLatin1String(m.el) + QStringLiteral(" 3p");
                    const bool with = std::any_of(p.fit.model.peaks.cbegin(), p.fit.model.peaks.cend(), [&](const Peak &k) { return k.line == name; });
                    if (p.fit.ok && !with) { ++not3p; if (!p.notes.join(" ").contains(name)) ++silent; continue; }   // the area is no answer then
                    if (!p.fit.ok || !(p.fit.total > 0)) { low += std::isfinite(p.limit) && p.limit < li; continue; }
                    ++found, doubt += p.doubt, err += p.fit.total - li;
                    in1 += std::abs(p.fit.total - li) < p.fit.totalErr, in2 += std::abs(p.fit.total - li) < 2 * p.fit.totalErr;
                }
                const double q = 100.0 / std::max(1, found);
                std::printf("  %s 3p%s, Li %5.0f: reported %5.1f %%, doubtful %5.1f %%; limit too low %.1f %%; within %5.1f %5.1f %%; mean error %+.0f; 3p not separated %.1f %%, of these without a word %d\n", m.el, odd ? ", odd shape" : "", li, 100.0 * found / n, 100.0 * doubt / n, 100.0 * low / n, q * in1, q * in2,
                            err / std::max(1, found), 100.0 * not3p / n, silent);
                if (strict && !odd) check(not3p == 0 && low == 0 && (li > 0 ? found == n && in2 >= n - 1 : found == 0), m.el, found);
            }
}
// K 2p in the C 1s scan: named only when it is there, C without it. Shape (product or Voigt, m, widths) and slope drawn at random as in mixed()
void potassium(int n, unsigned seed, bool strict) {
    std::mt19937 rng(seed);
    std::printf("K 2p in C 1s: called K 2p, may be K 2p, C; C and K areas within 2 standard deviations when called K; C when called C\n");
    const True c1{284.8, 1.3, 12000}, c2{286.3, 1.4, 4000}, cf2{290.9, 1.4, 3000}, cf3{293.1, 1.4, 1500};
    const True graphite{284.4, 0.8, 25000, 0, 0, Shape::Tail, 0.3, 0.1}, pi{291.0, 3.0, 1200};
    auto k = [](double a) { return True{293.0, 1.4, a, 2.8, 0.5}; };
    struct K { const char *name; std::vector<True> t; double hi; int want; double k2s; };   // want: 1 K, 0 undecided or C, -1 C, 2 either
    const std::vector<K> cs{{"no K", {c1, c2}, 300, -1, -1}, {"K strong", {c1, c2, k(4000)}, 300, 1, -1}, {"K weak", {c1, c2, k(900)}, 300, 1, -1}, {"K very weak", {c1, c2, k(300)}, 300, 2, -1},
        {"K more than C", {{284.8, 1.3, 4000}, k(20000)}, 300, 1, -1}, {"CF2 and CF3, no K", {c1, c2, cf2, cf3}, 300, -1, -1}, {"CF3, no K", {c1, c2, cf3}, 300, -1, -1}, {"CF2, CF3 and K", {c1, c2, cf2, cf3, k(3000)}, 300, 1, -1},
        {"graphite, pi-pi*, no K", {graphite, pi}, 300, -1, -1}, {"graphite, pi-pi* and K", {graphite, pi, k(2500)}, 300, 1, -1},
        {"K, scan ends at 295 eV", {c1, c2, k(3000)}, 295, 0, -1}, {"CF3, scan ends at 295 eV", {c1, c2, cf3}, 295, 0, -1},
        {"K, 295 eV, K 2s measured", {c1, c2, k(3000)}, 295, 1, 1667}, {"CF3, 295 eV, K 2s without peak", {c1, c2, cf3}, 295, -1, 0}};
    for (const K &q : cs) {
        int yes = 0, maybe = 0, in = 0, kin = 0, cin = 0, none = 0;
        double err = 0;
        for (int i = 0; i < n; ++i) {
            const Shape s = noise::uniform(rng) < 0.5 ? Shape::Product : Shape::Voigt;
            const double m = 0.7 * noise::uniform(rng), dk = 0.6 * (noise::uniform(rng) - 0.5);
            auto t = q.t;
            double c = 0, ka = 0;
            for (True &g : t) {
                if (g.s != Shape::Tail) g.s = s, g.m = m;
                g.w *= 0.925 + 0.15 * noise::uniform(rng);
                if (g.ratio > 0) ka = g.area, g.centre += dk; else c += g.area;
            }
            Sample a;
            a.regions << make("C 1s", 279, q.hi, t, 1500, 0.02, 1.3, rng, false, 15 * noise::uniform(rng));
            if (q.k2s >= 0) a.regions << make("K 2s", 370, 386, q.k2s > 0 ? std::vector<True>{{377.8, 2.4, q.k2s}} : std::vector<True>{}, 1500, 0.02, 1.3, rng);
            const Proposal p = fitSample(a).fits[0];
            if (!p.fit.ok) { ++none; continue; }
            double got = NAN, e = NAN;
            for (const Peak &g : p.fit.model.peaks) if (g.line == QLatin1String("K 2p")) got = g.p[Area].value, e = g.p[Area].err;
            const bool here = std::isfinite(got), fits = std::abs(p.fit.total - c) < 2 * p.fit.totalErr;
            if (here) ++yes, in += fits, kin += std::abs(got - ka) < 2 * e, err += p.fit.total / c - 1;
            else maybe += p.notes.join(" ").contains(QLatin1String("may be K 2p")), cin += fits;
        }
        std::printf("  %-34s K %5.1f %%, may be %5.1f %%, C %5.1f %%, no fit %d; when K: C %5.1f %%, K %5.1f %%, mean error of C %+.1f %%; else C %5.1f %%\n", q.name, 100.0 * yes / n, 100.0 * maybe / n, 100.0 * (n - yes - maybe - none) / n, none,
                    100.0 * in / std::max(1, yes), 100.0 * kin / std::max(1, yes), 100 * err / std::max(1, yes), 100.0 * cin / std::max(1, n - yes - none));
        if (strict) check(none == 0, "K 2p in C 1s: every spectrum has a fit", none);
        if (strict && q.want == 0) check(q.t.back().ratio > 0 ? yes + maybe == n : cin + maybe == n, "K 2p in C 1s cut at 295 eV: named, or C with its area", maybe);
        if (strict && q.t[0].s != Shape::Tail && q.want != 0) check(in + cin >= n - 1 && kin >= yes - 1, "C and K areas within 2 standard deviations", in + cin);
        if (strict && q.want < 2) check(q.want > 0 ? yes == n : yes == 0 && (q.want == 0 || maybe == 0), q.name, yes);
    }
}
// C 1s of sp2 carbon: an asymmetric line with its satellite, alone, with oxygen species, with fluoropolymer, and as in fine carbon; and carbon without any sp2.
// The tail: exponent from 0.048 to 0.11 (graphite and metallic nanotubes, docs/fitting.md [16]), ended at 5 to 15 eV, on a product or a Voigt line with m from 0 to 0.6: not only the shape the program fits.
// The other peaks and the slope are drawn as in mixed(). The true area is all of the line, with satellite and tail.
QVector<double> tailed(const QVector<double> &e, Shape s, double centre, double w, double m, double alpha, double cut) {
    QVector<double> y(e.size(), 0.0);
    const double h = 0.05;
    double all = 0;
    for (double t = 0; t < 8 * cut; t += h) {
        const double mass = std::exp(-(t + 0.5 * h) / cut) * (std::pow(t + h, alpha) - std::pow(t, alpha)), at = t > 0 ? t + 0.5 * h : h * alpha / (1 + alpha);
        const auto a = shapeCurve(s, e, centre + at, w, m);
        for (int i = 0; i < y.size(); ++i) y[i] += mass * a[i];
        all += mass;
    }
    for (double &v : y) v /= all;
    return y;
}
void carbon(int n, unsigned seed, bool strict) {
    std::printf("C 1s of sp2 carbon: spectra; true area within 1 and 2 standard deviations; mean error; median stated; tail used; number of components; the last species within 2; shown apart\n");
    struct C { const char *name; double sp2, w0, w1, a0, a1; std::vector<True> t; int watch; double hi; };
    const True pi{290.9, 2.8, 1100}, co{286.3, 1.3, 3000}, c_o{287.7, 1.3, 1500}, ooh{289.0, 1.3, 1200};
    const std::vector<C> cs{{"graphite", 25000, 0.7, 1.0, 0.048, 0.11, {pi}, -1, 298}, {"graphite, C-O, C=O, O-C=O", 25000, 0.7, 1.0, 0.048, 0.11, {co, c_o, ooh, pi}, 2, 298},
        {"graphite and fluoropolymer", 15000, 0.7, 1.0, 0.048, 0.11, {{286.0, 1.3, 5000}, {290.5, 1.3, 5000}, {291.0, 2.8, 660}}, 1, 298}, {"fine sp2 carbon", 15000, 0.9, 1.3, 0.07, 0.11, {{286.4, 1.4, 1000}, {288.8, 1.4, 500}, {290.9, 3.2, 700}}, -1, 298},
        {"adventitious, no sp2", 0, 0, 0, 0, 0, {{284.8, 1.3, 9000}, {286.3, 1.3, 2000}, {288.7, 1.3, 1000}}, 2, 298}, {"one symmetric peak", 0, 0, 0, 0, 0, {{284.8, 1.3, 20000}}, -1, 298}};
    int which = 0;
    for (const C &q : cs) {
        std::mt19937 rng(seed + 1000 * unsigned(which++));   // each case its own spectra, so that a run with another program has the same
        int fits = 0, in1 = 0, in2 = 0, tail = 0, shown = 0, last = 0, seen = 0, wrong = 0;
        double err = 0, comps = 0;
        std::vector<double> stated;
        for (int i = 0; i < n; ++i) {
            const Shape s = noise::uniform(rng) < 0.5 ? Shape::Product : Shape::Voigt;
            const double m = 0.7 * noise::uniform(rng), slope = 15 * noise::uniform(rng);
            auto t = q.t;
            double sum = q.sp2;
            for (True &g : t) g.s = s, g.m = m, g.w *= 0.925 + 0.15 * noise::uniform(rng), sum += g.area;
            const Shape s2 = noise::uniform(rng) < 0.5 ? Shape::Product : Shape::Voigt;
            const double w = q.w0 + (q.w1 - q.w0) * noise::uniform(rng), a = q.a0 + (q.a1 - q.a0) * noise::uniform(rng), cut = 5 + 10 * noise::uniform(rng), m2 = 0.6 * noise::uniform(rng);
            Region r = make("C 1s", 279, q.hi, t, 1500, 0.01, 1.3, rng, false, slope);
            if (q.sp2 > 0) {   // noise anew, on the sum
                std::mt19937 quiet(0);
                const double much = 1e9;
                Region clean = make("C 1s", 279, q.hi, t, 1500, 0.01, much, quiet, false, slope);
                const QVector<double> up(r.be.crbegin(), r.be.crend());
                const auto y = tailed(up, s2, 284.4, w, m2, a, cut);
                double c = 0;
                const int np = int(up.size());
                for (int j = 0; j < np; ++j) {
                    if (j) c += 0.05 * q.sp2 * (y[j] + y[j - 1]);
                    r.spec[np - 1 - j] = noise::poisson(rng, (clean.spec[np - 1 - j] + q.sp2 * y[j] + 0.01 * c) * 1.3) / 1.3;
                }
            }
            const Proposal p = propose(r);
            if (!p.fit.ok) continue;
            const auto &ps = p.fit.model.peaks;
            ++fits, in1 += std::abs(p.fit.total - sum) < p.fit.totalErr, in2 += std::abs(p.fit.total - sum) < 2 * p.fit.totalErr, err += 100 * (p.fit.total / sum - 1);
            stated.push_back(100 * p.fit.totalErr / sum), comps += ps.size(), shown += !p.totalOnly;
            const bool asym = std::any_of(ps.cbegin(), ps.cend(), [](const Peak &k) { return hasTail(k.shape) && k.p[Alpha].value > 0.01; });
            tail += asym, wrong += asym && !(q.sp2 > 0);
            if (q.watch >= 0) {
                const True &g = t[size_t(q.watch)];
                const Peak *near = nullptr;
                for (const Peak &k : ps) if (std::abs(k.p[Centre].value - g.centre) < 0.5 && (!near || std::abs(k.p[Centre].value - g.centre) < std::abs(near->p[Centre].value - g.centre))) near = &k;
                if (near) ++seen, last += std::abs(near->p[Area].value - g.area) < 2 * near->p[Area].err;
            }
        }
        const double f = 100.0 / std::max(1, fits);
        std::sort(stated.begin(), stated.end());
        std::printf("  %-28s|%d|%.1f|%.1f|%+.2f|%.2f|%.1f|%.2f|%.1f|%.1f\n", q.name, fits, f * in1, f * in2, err / std::max(1, fits), stated.empty() ? NAN : stated[stated.size() / 2], f * tail, comps / std::max(1, fits), seen ? 100.0 * last / seen : NAN, f * shown);
        if (strict) check(fits == n, "C 1s of sp2 carbon: every spectrum has a fit", fits), check(in2 >= n - 1, q.name, in2), check(which > 2 || tail == n, "tail for sp2 carbon", tail), check(wrong == 0, "no tail without sp2 carbon", wrong);
    }
}
// Uneven charging (a line smeared evenly, exponentially or in two parts over 0.5 to 2 eV towards higher BE), backgrounds that begin inside the scan, short scans.
// False component: farther than 0.8 eV below the lowest or above the highest energy where the line has signal.
void charging(int n, unsigned seed, bool strict) {
    std::printf("uneven charging, uneven backgrounds, short scans: spectra; true area within 2 standard deviations; mean error; median stated; spectra with a false component, percent; tail of sp2 carbon used; number of components; species shown\n");
    struct C { const char *name, *line; double lo, hi, sp2; int smear; int back; std::vector<True> t; };   // smear 0 none, 1 continuous, 2 two parts; back 1 slope from inside, 2 step inside, 3 falling to a bend
    const std::vector<True> adv{{284.8, 1.3, 9000}, {286.3, 1.3, 3500}, {288.7, 1.3, 1500}}, ox{{530.8, 1.4, 12000}, {532.4, 1.5, 9000}};
    const std::vector<C> cs{{"C 1s, smeared", "C 1s", 279.5, 300, 0, 1, 0, adv}, {"C 1s, two parts", "C 1s", 279.5, 300, 0, 2, 0, adv},
        {"C 1s with sp2, smeared", "C 1s", 279.5, 300, 12000, 1, 0, {{286.3, 1.3, 3500}, {288.7, 1.3, 1500}, {290.9, 2.8, 530}}}, {"C 1s with sp2, two parts", "C 1s", 279.5, 300, 12000, 2, 0, {{286.3, 1.3, 3500}, {288.7, 1.3, 1500}, {290.9, 2.8, 530}}},
        {"C 1s, slope begins inside", "C 1s", 279.5, 300, 0, 0, 1, adv}, {"C 1s, step inside", "C 1s", 279.5, 300, 0, 0, 2, adv}, {"C 1s, falling to a bend", "C 1s", 279.5, 300, 0, 0, 3, adv},
        {"C 1s, smeared, slope inside", "C 1s", 279.5, 300, 0, 1, 1, adv}, {"C 1s, short scan", "C 1s", 281.8, 292, 0, 0, 0, adv}, {"C 1s, short scan, smeared", "C 1s", 281.8, 294, 0, 1, 0, adv},
        {"C 1s with sp2, short scan", "C 1s", 281.8, 292, 12000, 0, 0, {{286.3, 1.3, 3500}, {288.7, 1.3, 1500}}},
        {"O 1s, two species, smeared", "O 1s", 526, 541, 0, 1, 0, ox}, {"O 1s, slope begins inside", "O 1s", 526, 541, 0, 0, 1, ox}, {"F 1s, one species, smeared", "F 1s", 680, 695, 0, 1, 0, {{685.3, 1.6, 20000}}}};
    int which = 0;
    for (const C &q : cs) {
        std::mt19937 rng(seed + 1000 * unsigned(which++));
        int fits = 0, in2 = 0, wrong = 0, tail = 0, shown = 0;
        double err = 0, comps = 0;
        std::vector<double> stated;
        for (int i = 0; i < n; ++i) {
            const double from = q.lo - 15, h = 0.05;   // finer and wider than the scan
            QVector<double> e;
            for (double x = from; x < q.hi + 3; x += h) e << x;
            QVector<double> line(e.size(), 0.0);
            const Shape s = noise::uniform(rng) < 0.5 ? Shape::Product : Shape::Voigt;
            const double m = 0.6 * noise::uniform(rng);
            double low = INFINITY, high = -INFINITY, sum = 0;
            for (const True &g : q.t) {
                const double c = g.centre + 0.2 * (noise::uniform(rng) - 0.5), area = g.area * (0.6 + 0.8 * noise::uniform(rng));
                const auto y = shapeCurve(s, e, c, g.w * (0.9 + 0.2 * noise::uniform(rng)), m);
                for (int j = 0; j < y.size(); ++j) line[j] += area * y[j];
                low = std::min(low, c), high = std::max(high, c), sum += area;
            }
            if (q.sp2 > 0) {
                const double w = 0.7 + 0.3 * noise::uniform(rng), alpha = 0.05 + 0.055 * noise::uniform(rng), cut = 5 + 10 * noise::uniform(rng);
                const auto y = tailed(e, s, 284.4, w, m, alpha, cut);
                for (int j = 0; j < y.size(); ++j) line[j] += q.sp2 * y[j];
                low = 284.4, high = 290.9, sum += q.sp2;
            }
            if (q.smear) {
                const double d = 0.5 + 1.5 * noise::uniform(rng), part = 0.25 + 0.4 * noise::uniform(rng);
                const bool even = noise::uniform(rng) < 0.5;
                QVector<double> k;
                for (int j = 0; j * h < (even ? d : 2.5 * d); ++j) k << (q.smear == 2 ? j == 0 ? 1 - part : j == int(d / h) ? part : 0 : even ? 1 : std::exp(-j * h / (0.5 * d)));
                const double all = std::accumulate(k.cbegin(), k.cend(), 0.0);
                QVector<double> y(line.size(), 0.0);
                for (int j = 0; j < y.size(); ++j) for (int l = 0; l < k.size() && l <= j; ++l) y[j] += line[j - l] * k[l] / all;
                line = y, high += d;
            }
            const double level = 2000 + 2000 * noise::uniform(rng), bend = q.back == 3 ? low - 2 + noise::uniform(rng) : high + 2 + 3 * noise::uniform(rng), much = (0.01 + 0.02 * noise::uniform(rng)) * level;
            const double tall = 0.05 * level * (1 + 2 * noise::uniform(rng)), wide = 0.5 + noise::uniform(rng), k = 0.01 * (0.5 + noise::uniform(rng)), exposure = 1.3;
            Region r;
            r.name = QString::fromLatin1(q.line), r.step = 0.1, r.exposure = exposure;
            double c = 0;
            for (int j = 0; j < e.size(); ++j) {
                if (e[j] > q.lo - 1e-6) c += h * line[j];
                if (e[j] < q.lo - 1e-6 || e[j] > q.hi + 1e-6 || j % 2) continue;
                const double extra = q.back == 1 ? much * std::max(0.0, e[j] - bend) : q.back == 2 ? tall * 0.5 * (1 + std::erf((e[j] - bend) / wide)) : q.back == 3 ? 2 * much * std::max(0.0, bend - e[j]) : 0;
                r.be.prepend(e[j]), r.spec.prepend(noise::poisson(rng, (level + k * c + extra + line[j]) * exposure) / exposure);
            }
            r.bg = r.env = QVector<double>(r.be.size(), NAN);
            const Proposal p = propose(r);
            if (!p.fit.ok) continue;
            const auto &ps = p.fit.model.peaks;
            ++fits, in2 += std::abs(p.fit.total - sum) < 2 * p.fit.totalErr, err += 100 * (p.fit.total / sum - 1), stated.push_back(100 * p.fit.totalErr / sum), comps += ps.size(), shown += !p.totalOnly;
            wrong += std::any_of(ps.cbegin(), ps.cend(), [&](const Peak &g) { return g.top < low - 0.8 || g.top > high + 0.8; });
            tail += std::any_of(ps.cbegin(), ps.cend(), [](const Peak &g) { return hasTail(g.shape) && g.p[Alpha].value > 0.01 && g.p[Alpha].value < 0.5; });
        }
        const double f = 100.0 / std::max(1, fits);
        std::sort(stated.begin(), stated.end());
        std::printf("  %-28s|%d|%.1f|%+.2f|%.2f|%.1f|%.1f|%.2f|%.1f\n", q.name, fits, f * in2, err / std::max(1, fits), stated.empty() ? NAN : stated[stated.size() / 2], f * wrong, f * tail, comps / std::max(1, fits), f * shown);
        if (strict) check(fits == n, "uneven charging and backgrounds: every spectrum has a fit", fits), check(wrong == 0, q.name, wrong);
    }
}
// One small spectrum per rule of the proposed model (docs/fitting.md), with a fixed seed. What is asked for is what the rule says.
// librexps-fittest rules [cases, as "ac"]   prints the answers too when cases are named
struct Spectrum {
    QString line;
    double lo, hi, level, k, exposure;   // as in make()
    std::vector<True> t;
    std::function<double(double)> extra = {};   // added to the background
};
// The signal goes on beyond the scan, unlike in make().
Region measured(const Spectrum &q, unsigned seed) {
    std::mt19937 rng(seed);
    Region r;
    r.name = q.line, r.step = 0.1, r.exposure = q.exposure;
    QVector<double> e;
    const double h = 0.05;
    const int n = int(std::lround((q.hi - q.lo + 15) / h)) + 1;
    for (int j = 0; j < n; ++j) e << q.lo - 15 + j * h;
    QVector<double> sum(n, 0.0);
    for (const True &g : q.t) {
        const auto a = shapeCurve(g.s, e, g.centre, g.w, g.m, g.alpha);
        const auto b = g.ratio > 0 ? shapeCurve(g.s, e, g.centre + g.split, g.w, g.m, g.alpha) : QVector<double>(n, 0.0);
        for (int j = 0; j < n; ++j) sum[j] += g.area / (1 + g.ratio) * (a[j] + g.ratio * b[j]);
    }
    double c = 0;
    for (int j = 300; j < n; ++j) {
        c += h * sum[j];
        if (j % 2) continue;
        const double counts = (q.level + q.k * c + sum[j] + (q.extra ? q.extra(e[j]) : 0)) * q.exposure;
        const double u1 = (rng() + 1.0) / 4294967297.0, u2 = rng() / 4294967296.0;
        r.be.prepend(e[j]), r.spec.prepend(std::round(counts + std::sqrt(counts) * std::sqrt(-2 * std::log(u1)) * std::cos(6.283185307179586 * u2)) / q.exposure);
    }
    r.bg = r.env = QVector<double>(r.be.size(), NAN);
    return r;
}
// C 1s of species on a surface of which a part is charged, exponentially more or less
Spectrum partly(const std::vector<True> &species, double part, double length) {
    std::vector<True> t;
    double sum = 0;
    for (int j = 0; j < 60; ++j) sum += std::exp(-0.1 * j);
    for (const True &g : species) {
        t.push_back({g.centre, g.w, g.area * (1 - part)});
        for (int j = 0; j < 60; ++j) t.push_back({g.centre + 0.1 * (j + 0.5) * length, g.w, g.area * part * std::exp(-0.1 * j) / sum});
    }
    return {"C 1s", 280, 295, 1500, 0.01, 1.3, t};
}
// librexps-fittest N shapes [case]   graphite, a partly charged surface and symmetric peaks at 284.4-284.5 eV: what is chosen, seeds 1 to N
void shapes(int n, int only) {
    auto graphite = [](double w, double area, double alpha, bool oxygen) {
        std::vector<True> t{{284.4, w, area, 0, 0, Shape::Tail, 0.3, alpha}, {290.9, 2.8, 0.045 * area}};
        if (oxygen) t.push_back({286.4, 1.3, 0.12 * area}), t.push_back({288.6, 1.3, 0.05 * area});
        return Spectrum{"C 1s", 280, 297, 1500, 0.01, 1.3, t};
    };
    auto plain = [](const std::vector<True> &t) { return Spectrum{"C 1s", 280, 297, 1500, 0.01, 1.3, t}; };
    struct Case { const char *name; double area; Spectrum q; };
    const std::vector<Case> cs{
        {"graphite, alpha 0.08", 20900, graphite(0.8, 20000, 0.08, false)}, {"graphite, alpha 0.055, weak", 6270, graphite(0.8, 6000, 0.055, false)},
        {"graphite, alpha 0.10, weak", 6270, graphite(0.8, 6000, 0.10, false)}, {"alpha 0.11", 20900, graphite(0.9, 20000, 0.11, false)},
        {"graphite, alpha 0.055, C-O, O-C=O", 12150, graphite(0.7, 10000, 0.055, true)}, {"wide, alpha 0.10, C-O, O-C=O", 18225, graphite(1.2, 15000, 0.10, true)},
        {"73 % charged, 2.0 eV", 8700, partly({{284.5, 0.77, 8700}}, 0.73, 2.0)}, {"76 % charged, 2.4 eV", 6000, partly({{284.5, 0.87, 6000}}, 0.76, 2.4)},
        {"50 % charged, 2.0 eV", 20000, partly({{284.5, 0.8, 20000}}, 0.5, 2.0)}, {"60 % charged, 3.0 eV", 6000, partly({{284.5, 0.87, 6000}}, 0.6, 3.0)},
        {"2 species, 70 %, 2.0 eV", 10000, partly({{284.5, 0.9, 8000}, {286.2, 1.0, 2000}}, 0.7, 2.0)},
        {"3 species, 60 %, 1.5 eV", 16500, partly({{284.5, 1.0, 12000}, {286.3, 1.1, 3000}, {288.6, 1.1, 1500}}, 0.6, 1.5)},
        {"2 species, 25 %, 3.0 eV", 11500, partly({{284.5, 0.8, 10000}, {286.2, 1.0, 1500}}, 0.25, 3.0)},
        {"one symmetric peak", 16000, plain({{284.4, 1.2, 16000}})}, {"three symmetric peaks", 15700, plain({{284.4, 1.2, 12000}, {285.9, 1.3, 2500}, {288.4, 1.3, 1200}})}};
    std::printf("spectra; named sp2 carbon; partly charged; other tail; symmetric; mean area / true; lowest; highest; within 2 standard deviations\n");
    for (const Case &c : cs) {
        if (only && &c - cs.data() + 1 != only) continue;
        int named = 0, part = 0, tail = 0, plainOnes = 0, in2 = 0;
        double sum = 0, lo = INFINITY, hi = 0;
        for (int i = 1; i <= n; ++i) {
            Sample s;
            s.regions << measured(c.q, unsigned(i));
            const Fit f = fitSample(s).fits[0].fit;
            const auto &p = f.model.peaks;
            if (std::any_of(p.cbegin(), p.cend(), [](const Peak &k) { return k.sp2; })) ++named;
            else if (partlyCharged(f.model)) ++part;
            else if (std::any_of(p.cbegin(), p.cend(), [](const Peak &k) { return hasTail(k.shape); })) ++tail;
            else ++plainOnes;
            const double q = f.total / c.area;
            sum += q, lo = std::min(lo, q), hi = std::max(hi, q), in2 += std::abs(f.total - c.area) <= 2 * f.totalErr;
        }
        std::printf("%-34s|%d|%d|%d|%d|%d|%.3f|%.3f|%.3f|%d\n", c.name, n, named, part, tail, plainOnes, sum / n, lo, hi, in2);
        std::fflush(stdout);
    }
}
// bent backgrounds: the uncertainty and the change with another background together reach the true area, and the text asks for a check
void bentBackgrounds() {
    std::mt19937 g(5);
    struct { const char *name; std::function<double(double)> back; double cut; } bends[] = {
        {"convex, falling", [](double x) { return 1500 + 1500 * std::exp(-x / 5); }, 1}, {"concave, falling", [](double x) { return 3000 - 1500 * (x / 15) * (x / 15); }, 0},
        {"concave, rising", [](double x) { return 3000 - 1500 * std::exp(-x / 5); }, 0}, {"flat", [](double) { return 2000.; }, 0}};
    for (const auto &b : bends) {
        Sample s;
        Region r = make("C 1s", 278.8, 293.8, {{284.8, 1.3, 3000}}, 0, 0.004, 200, g);   // hardly any noise yet
        for (int i = 0; i < r.be.size(); ++i) r.spec[i] = noise::poisson(g, 2 * (r.spec[i] + b.back(r.be[i] - 278.8))) / 2.;
        r.exposure = 2;
        s.regions << r;
        const SampleFit f = fitSample(s);
        const Fit &o = f.fits[0].fit;
        const std::string what = std::string("background ") + b.name;
        const bool flat = std::string(b.name) == "flat";
        const FitAnswer said = checked(f, 0).amounts;
        std::printf("%s: %s: %s -> %s\n", what.c_str(), qPrintable(said.heading), qPrintable(said.text), qPrintable(said.remedy));
        check(o.ok && o.backShift > 0 && std::abs(o.total - 3000) <= (flat ? 3 * o.totalErr : 2 * o.totalErr + o.backShift), what.c_str(), o.total);   // ± is one standard deviation
        check((checked(f, 0).amounts.verdict == Verdict::Good) == flat && (flat || (std::none_of(o.model.peaks.cbegin(), o.model.peaks.cend(), [](const Peak &k) { return std::abs(k.top - 284.8) < 0.3 && k.suggestion == texts::notDetected(); }) && notes(f).contains(QRegularExpression(QString::fromUtf8("Report (C 1s area )?[\\d.]+ to [\\d.]+ (at[.]% C|cps eV)[.]|With ± and other backgrounds: |Total may be wrong by "))))), (what + ": verdict").c_str(), o.backShift);
        if (failures) { std::printf("  %s\n", qPrintable(notes(f).replace("\n", " | "))); for (const Peak &k : o.model.peaks) std::printf("  peak %.2f, %.2f wide, area %.0f +- %.0f limit %d; chi2r %.2f\n", k.top, k.topFwhm, k.p[Area].value, k.p[Area].err, k.p[Area].atLimit, o.chi2r); }
        const QString all = notes(f);
        check(all.contains(QString::fromUtf8("Counts are higher")) == (o.model.lo > 279 || o.model.hi < 293.6), (what + ": the range").c_str(), o.model.lo);
        if (b.cut > 0) check(all.contains(QStringLiteral("only. Counts are higher below ")), "the side where the range was cut");
        Fit limits = o;   // of 1000 (area, or at.% × 50): with ± more than 9 % of the at.% (12.5 % of an area) and 0.4 at.%, and more than half of ±
        const auto matters = [&](double shift, double err, double at) {
            limits.total = 1000, limits.backShift = shift, limits.totalErr = err, limits.at = at;
            limits.atLow = at * (1 - shift / 1000), limits.atHigh = at, limits.atErr = at * err / 1000;
            return backgroundMatters(limits);
        };
        check(matters(120, 10, 20) && matters(120, 10, NAN) && !matters(75, 10, 20) && !matters(110, 10, NAN) && !matters(120, 10, 3) && !matters(60, 130, 20), "when another background is worth a remark");
        limits = o, limits.at = 90, limits.atErr = 1, limits.atLow = 88.9, limits.atHigh = 90, limits.backShift = 0.2 * o.total;
        check(!backgroundMatters(limits), "the area changes, the at.% does not: no remark");
        Proposal none = f.fits[0];
        none.fit.backShift = NAN;
        check(notes("C 1s", none).join("").contains("no other background describes the data"), "not checked is said");
    }
}
// Na KLL beside O 1s, compared with Na 1s
void sodiumBeside() {
    std::mt19937 g(5);
    const auto sample = [&](double o535, double na, double photon, double kll) {
        std::vector<True> t{{531.5, 1.4, 6000}};
        if (o535 > 0) t.push_back({535.0, 1.5, o535});
        if (kll > 0) t.push_back({535.9, 2.5, kll * na});
        Sample s;
        s.regions << make("C 1s", 279, 294, {{284.8, 1.2, 6000}}, 500, 0.01, 2, g) << make("O 1s", 526, 543, t, 500, 0.01, 2, g) << make("Na 1s", 1065, 1079, {{1071.5, 1.4, na}}, 900, 0.01, 2, g);
        for (Region &r : s.regions) r.photon = photon;
        return s;
    };
    const auto within = [](const Fit &f, double area) { return std::abs(f.total - area) < 3 * f.totalErr + f.backShift; };   // the ± is without the background, which the page states apart
    const auto auger = [](const Fit &f) { double a = 0; for (const Peak &k : f.model.peaks) if (k.line == "Na KLL") a += k.p[Area].value; return a; };
    const Sample both = sample(3000, 900, 1486.6, 0.09);
    const SampleFit f = fitSample(both), mg = fitSample(sample(3000, 900, 1253.6, 0)), salt = fitSample(sample(0, 12000, 1486.6, 0.09));
    const Fit &o = f.fits[1].fit;
    check(std::abs(o.total - 9000) < 3 * o.totalErr && std::abs(auger(o) - 81) < 15, "a peak too large for Na KLL is O", o.total);
    const FitAnswer a = checked(f, 1).amounts;
    check(a.verdict == Verdict::Check && a.text.contains(QRegularExpression("up to (1[.][6-9]|2[.][0-4]) % possible")), "how much of it may be Na KLL");
    check(f.fits[1].fit.areaCov.size() == o.model.peaks.size() && o.curves.size() == o.model.peaks.size(), "one curve and one variance for each peak");
    const Fit again = fitSample(both, {{"O 1s", modelFromJson(toJson(o.model), nullptr)}}).fits[1].fit;
    check(again.ok && std::abs(again.total - o.total) < 0.3 * o.totalErr, "the saved model gives the same amount", again.total);
    check(auger(mg.fits[1].fit) == 0 && within(mg.fits[1].fit, 9000) && checked(mg, 1).amounts.verdict == Verdict::Good, "no Na KLL there with Mg K alpha", mg.fits[1].fit.total);
    const Fit &n = salt.fits[1].fit;
    check(auger(n) > 600 && within(n, 6000) && checked(salt, 1).amounts.verdict == Verdict::Good, "Na KLL of the usual size is not O", n.total);
    if (failures) for (const SampleFit *x : {&mg, &salt}) std::printf("  O 1s %.0f +- %.0f, KLL %.0f, %d peaks; %s\n", x->fits[1].fit.total, x->fits[1].fit.totalErr, auger(x->fits[1].fit), int(x->fits[1].fit.model.peaks.size()), qPrintable(notes(*x).replace("\n", " | ")));
}
// The text output of three samples, and what must be in it
void answerTexts() {
    std::mt19937 g(5);
    auto show = [](const char *name, const std::vector<Region> &rs) {
        Sample s;
        s.name = name;
        for (const Region &r : rs) s.regions << r;
        const SampleFit f = fitSample(s);
        std::printf("%s%s\n", qPrintable(table(f)), qPrintable(notes(f)));
        for (int i = 0; i < f.data.size(); ++i) {   // no remark twice, every number is that of a peak
            const FitAnswers a = checked(f, i);
            for (const Note &n : a.more) check(!(a.fit.text + a.amounts.text + a.species.text).contains(n.text), "a remark in one place only");
            for (const FitAnswer *x : {&a.fit, &a.amounts, &a.species}) {
                check(!f.fits[i].fit.ok || (!x->text.isEmpty() && x->verdict != Verdict::None), "every question has its answer");
                check((x->verdict == Verdict::Check || x->verdict == Verdict::Undecided) <= !x->remedy.isEmpty(), "what to check has a remedy");
                for (int k : x->peaks) check(k >= 1 && k <= f.fits[i].fit.model.peaks.size(), "peak number", k);
            }
        }
        return f;
    };
    {
        std::mt19937 own(11);   // the noise of the samples below stays the same
        const SampleFit f = show("Overlap Al 2p, Cu 3p", {make("Al 2p", 68, 86, {{74.5, 1.6, 9000, 0.44, 0.5}, {75.1, 1.9, 21000, 2.3, 0.5, Shape::Voigt, 0.7}, {77.4, 2.1, 14000, 2.3, 0.5, Shape::Voigt, 0.7}}, 2000, 0.01, 1.3, g),
            make("Cu 2p", 925, 960, {{932.8, 1.8, 150000, 19.8, 0.5}, {935.2, 2.6, 100000, 19.8, 0.5}, {943, 5, 40000}}, 8000, 0.01, 1.3, g), make("O 1s", 526, 540, {{531.6, 1.7, 60000}}, 3000, 0.01, 1.3, g), make("C 1s", 280, 294, {{284.8, 1.3, 9000}}, 600, 0.01, 1.3, own)});
        const auto e = expected(f, 0);
        check(e.size() == 1 && e[0].line == "Cu 3p" && e[0].from == "Cu 2p" && e[0].area > 0 && e[0].err > 0, "the area expected from Cu 2p", e.size());
        double sum = 0;
        for (const Peak &k : f.fits[0].fit.model.peaks) if (k.line == "Cu 3p") sum += k.p[Area].value;
        check(e.size() == 1 && std::abs(e[0].fitted - sum) < 1 && std::abs(e[0].fitted - e[0].area) < 3 * e[0].err, "beside the fitted one", sum);
        check(e.size() == 1 && e[0].misses == (f.fits[1].fit.misses() || f.fits[1].fit.sumDoubtful()), "whether the fit of Cu 2p misses its data");
        const FitAnswer a = checked(f, 0).amounts;
        check(e.size() == 1 && a.verdict == (!e[0].misses ? Verdict::Range : f.fits[0].fit.atErr > 0.2 * f.fits[0].fit.at ? Verdict::DoNotUse : Verdict::Check) && notes(f).contains("Cu 3p"), "the amount of Al: a range, a check when Cu 2p misses its data");
        check(e.size() == 1 && e[0].misses == a.text.startsWith("Al depends on Cu 2p, and that fit misses the data.") && e[0].misses == (a.link == "Cu 2p"), "first the line that the amount rests on");
        const Fit &al = f.fits[0].fit;
        check(al.low <= al.total && al.total <= al.high && std::abs(std::max(al.high - al.total, al.total - al.low) - al.backShift) < 1e-6 && al.atLow <= al.at && al.at <= al.atHigh, "the range of all backgrounds", al.atLow);
        const double sigma = f.fits[0].fit.total / f.fits[0].fit.totalErr;   // how sure Al is, only when that is near the limit
        check((!e[0].misses && sigma < 6) == a.text.contains("Al is detected at "), "is Al detected at all", sigma);
        check(notes(f).contains("% of the signal") && a.text.size() + a.remedy.size() < 235, "a short answer", a.text.size());
        for (int i = 0; i < al.model.peaks.size(); ++i) {
            const PeakText t = peakText(f, 0, al, i);
            check(!t.label.isEmpty() && !t.assignment.isEmpty() && (al.model.peaks[i].line != "Cu 3p" || (t.assignment.contains("see Cu 2p") || t.what.contains("Cu 2p"))), "every peak in words", i);
        }
        SampleFit bare = f;
        bare.data.removeLast(), bare.fits.removeLast();   // C 1s
        check(reference(bare).contains("not referenced"), "no C 1s: no reference");
        // one line with one component: the total is that component
        const Fit &o = f.fits[2].fit;
        if (o.model.peaks.size() == 1) check(std::abs(o.at - o.model.peaks[0].at) < 1e-9 && std::abs(o.atErr - o.model.peaks[0].atErr) < 1e-9, "the total of one component is the component", o.at);
        double at = 0;
        for (const Proposal &p : f.fits) at += p.fit.at;
        check(std::abs(at - 100) < 1e-6 && f.fits[0].fit.atErr > 0, "the totals add to 100 %", at);
    }
    {
        std::mt19937 own(11);
        const SampleFit f = show("Graphite, K 2p", {make("C 1s", 280, 299, {{284.45, 0.75, 24000, 0, 0, Shape::Tail, 0.1, 0.08}, {286.2, 1.35, 3000}, {287.9, 1.35, 1500}, {291, 3.1, 2100}, {293.3, 1.3, 4200, 2.8, 0.5}}, 900, 0.01, 1.3, g),
            make("F 1s", 680, 696, {{687.8, 1.8, 12000}}, 2000, 0.01, 1.3, g), make("O 1s", 526, 540, {{532.4, 1.7, 6000}}, 600, 0.01, 1.3, own)});
        const FitAnswers a = checked(f, 0);
        check(a.fit.text.contains("Without the graphite tail: ") && a.fit.text.contains("Without K 2p: "), "why the tail and K 2p");
        check(a.fit.text.contains("ideal is 1") && reference(f).contains("284.5") && peakText(f, 0, f.fits[0].fit, 0).label == QString::fromUtf8("graphite (sp²)"), "chi-square, reference, name");
        check(a.amounts.text.contains("K 2p (peak 5) not counted as C.") && a.amounts.verdict == Verdict::Good, "K 2p is not counted as C");
        check(a.species.text.contains(QString::fromUtf8("CF₂")) && a.species.verdict == Verdict::Check, "CF2 under the satellite");
    }
    {   // a model without the second peak: its area is missing in the total, which must not pass as an amount
        const True main{284.8, 1.2, 20000};
        const auto given = [&](double extra, double alpha) {
            std::vector<True> t{main};
            if (extra > 0) t.push_back({288.8, 1.2, extra});
            if (alpha > 0) t[0].s = Shape::Tail, t[0].alpha = alpha, t[0].w = 1.17;
            Sample s;
            s.regions << make("C 1s", 279, 294, t, 500, 0.01, 2, g);
            Model m = model(s.regions[0], {main}, false);
            m.peaks[0].p[Mix] = Param::free(0.3, 0, 1);
            return fitSample(s, {{"C 1s", m}});
        };
        const SampleFit good = given(0, 0), weak = given(1000, 0), strong = given(2500, 0), shape = given(0, 0.025);
        const std::mt19937 before = g;
        const SampleFit gross = given(7000, 0);
        g = before;   // the samples below keep their noise
        const auto verdicts = [](const SampleFit &f) { const FitAnswers a = checked(f, 0); return qMakePair(a.fit.verdict, a.amounts.verdict); };
        check(verdicts(good) == qMakePair(Verdict::Good, Verdict::Good), "the right model", good.fits[0].fit.chi2r);
        check(verdicts(weak) == qMakePair(Verdict::DoNotUse, Verdict::Check), "5 % of the area missing", weak.fits[0].fit.total);
        check(verdicts(strong) == qMakePair(Verdict::DoNotUse, Verdict::Check), "11 % of the area missing", strong.fits[0].fit.total);
        check(verdicts(gross) == qMakePair(Verdict::DoNotUse, Verdict::DoNotUse), "a quarter of the area missing", gross.fits[0].fit.total);
        const Fit &h = shape.fits[0].fit;
        check(h.chi2r > Misfit && verdicts(shape) == qMakePair(Verdict::Check, Verdict::Good) && std::abs(h.total - 20000) < 2 * h.totalErr, "a slightly wrong shape: the area is right within its uncertainty", h.chi2r);
        for (const SampleFit *f : {&weak, &strong}) {
            const Fit &w = f->fits[0].fit;
            const double lost = (f == &weak ? 21000 : 22500) - w.total;
            check(lost > 0.6 * w.totalOff() * w.total && lost < 1.6 * w.totalOff() * w.total, "how far the total may be wrong", w.totalOff());
            const FitAnswer a = checked(*f, 0).amounts;   // and the reader is told that number, once
            static const QRegularExpression number("may be wrong by ([0-9.]+) %");
            const auto m = number.match(a.text);
            const double said = m.captured(1).toDouble() / 100 * w.total;
            std::printf("area missing: %.0f of %.0f; %s\n", lost, f == &weak ? 21000. : 22500., qPrintable(a.text));
            check(m.hasMatch() && lost > 0.6 * said && lost < 1.6 * said, "the text says that size about right", said);
            check(a.remedy == "Improve the fit, or report the amount with this error.", "both ways out are said");
            check(a.text.count(QString::fromUtf8("±")) == 0, "no second number for the error");
        }
    }
    {   // a saved model used on another sample: the lines of other elements get their area from that sample
        const auto sample = [&](double al, double cu, double na) {
            Sample s;
            s.regions << make("Al 2p", 67, 85, {{74.3, 1.4, al, 0.44, 0.5}, {75.1, 2.4, 0.15 * cu, 2.3, 0.5, Shape::Voigt, 0.7}}, 300, 0.01, 2, g);
            if (cu > 0) s.regions << make("Cu 2p", 925, 965, {{932.7, 1.3, cu, 19.8, 0.5}}, 2000, 0.01, 2, g);
            s.regions << make("O 1s", 526, 543, {{531.5, 1.4, 6000}, {535.0, 1.5, 3000}}, 500, 0.01, 2, g);
            if (na > 0) s.regions << make("Na 1s", 1065, 1079, {{1071.5, 1.4, na}}, 900, 0.01, 2, g);
            return s;
        };
        const SampleFit rich = fitSample(sample(1500, 40000, 900));
        const auto saved = [&](int region, bool old) {
            QJsonObject o = toJson(rich.fits[region].fit.model);
            if (old) {   // written before the file named the other line
                QJsonArray ps = o["components"].toArray();
                for (int i = 0; i < ps.size(); ++i) { QJsonObject p = ps[i].toObject(); p.remove("from"); ps[i] = p; }
                o["components"] = ps;
            }
            return modelFromJson(o, nullptr);
        };
        const auto of = [](const Fit &f, const char *line) { double a = 0; for (const Peak &k : f.model.peaks) if (k.line == QLatin1String(line)) a += k.p[Area].value; return a; };
        for (bool old : {false, true}) {
            const std::string what = old ? "an old saved model on another sample: " : "a saved model on another sample: ";
            const QMap<QString, Model> m{{"Al 2p", saved(0, old)}, {"O 1s", saved(2, old)}};
            const SampleFit poor = fitSample(sample(1500, 2500, 300), m), none = fitSample(sample(1500, 0, 0), m);
            const auto e = expected(poor, 0);
            check(e.size() == 1 && e[0].from == "Cu 2p" && e[0].area > 250 && e[0].area < 500, (what + "Cu 3p expected from its Cu 2p").c_str(), e.isEmpty() ? NAN : e[0].area);
            const Fit &al = poor.fits[0].fit, &alone = none.fits[0].fit;
            check(std::abs(al.total - 1500) < 3 * al.totalErr && al.totalErr < 300, (what + "area of Al 2p").c_str(), al.total);
            check(std::abs(of(poor.fits[2].fit, "Na KLL") - 27) < 8, (what + "Na KLL from its Na 1s").c_str(), of(poor.fits[2].fit, "Na KLL"));
            check(alone.ok && of(alone, "Cu 3p") == 0 && std::abs(alone.total - 1500) < 3 * alone.totalErr, (what + "without Cu 2p").c_str(), alone.total);
            check(notes(none).contains("Cu 3p cannot be separated. This sample has no Cu 2p"), (what + "the missing Cu 2p is said").c_str());
            const Fit &o = none.fits[1].fit;
            const Fit ref = fitSample(sample(1500, 0, 0)).fits[1].fit;
            check(modelFromJson(toJson(rich.fits[2].fit.model), nullptr).peaks.last().line == rich.fits[2].fit.model.peaks.last().line, (what + "every peak keeps its line").c_str());
            check(o.ok && of(o, "Na KLL") == 0 && std::abs(o.total - ref.total) < 3 * std::hypot(o.totalErr, ref.totalErr) && ref.totalErr < 200, (what + "O 1s without Na").c_str(), o.total - ref.total);
        }
        Sample li;   // an area given by hand stays as given, and its share names the line
        li.regions << make("Li 1s", 48, 64, {{55.4, 1.6, 700}, {55.8, 2.6, 250}}, 300, 0.01, 1.3, g);
        const SampleFit given = fitSample(li, {{"Li 1s", modelFromJson(QJsonDocument::fromJson(R"({"region":"Li 1s","range":[48,64],"components":[{"name":"Li 1s 1","position":55.4,"fwhm":1.6,"m":0.3},
            {"name":"Fe 3p","line":"Fe 3p","from":"given","position":{"value":55.8,"fixed":true},"fwhm":{"value":2.6,"fixed":true},"m":0.3,"area":{"known":2500,"known_uncertainty":300,"by":0.1}}]})").object(), nullptr)}});
        int said = 0;
        for (const Note &n : given.fits[0].notes) said += n.text.contains(QRegularExpression(QString::fromUtf8("^Li 1s: peak \\d \\(Fe 3p\\) is \\d+ ± \\d+ % of the signal, from its known area, not counted as Li. ± of Li 1s includes it\\.$")));
        check(said == 1, "the share of a known line names it, once", said);
        Sample odd = sample(1500, 40000, 900);   // five times the Cu 3p that Cu 2p lets expect
        odd.regions[0] = make("Al 2p", 67, 85, {{74.3, 1.4, 300, 0.44, 0.5}, {75.1, 2.4, 30000, 2.3, 0.5, Shape::Voigt, 0.7}}, 300, 0.01, 2, g);
        const SampleFit much = fitSample(odd, {{"Al 2p", saved(0, false)}});
        check(!expected(much, 0).isEmpty() && expected(much, 0)[0].differs && checked(much, 0).amounts.verdict != Verdict::Good && notes(much).contains(QString::fromUtf8("Difference above 2σ")), "more than 2 sigma from the expected area", expected(much, 0).isEmpty() ? NAN : expected(much, 0)[0].fitted);
    }
    bool undecided = false;
    for (int seed : {304, 821}) {   // as in chosenSaved: one such spectrum in some hundred is undecided, and with other noise (LIBREXPS_NOISE) it is another one
        if (undecided) break;
        std::mt19937 h(seed);
        const std::vector<Region> rs{make("F 1s", 680, 696, {{685.1, 1.6, 4500}, {687.9, 1.7, 5000}, {691.5, 1.5, 85}}, 400, 0.01, 1.3, h), make("O 1s", 526, 540, {{531.6, 1.7, 8000}}, 500, 0.01, 1.3, h)};   // a weak peak beside them: seen, and hardly needed
        if (!propose(rs[0]).undecided) continue;
        const SampleFit f = show("Two or three peaks", rs);
        if (!f.fits[0].undecided) continue;
        undecided = true;
        const FitAnswers a = checked(f, 0);
        bool weak = false;   // its additional peak is below 3σ: no share of it is given
        for (const Fit *x : {&f.fits[0].fit, &f.fits[0].other}) for (const Peak &k : x->model.peaks) weak = weak || k.suggestion == texts::notDetected();
        check(!weak || !a.species.text.contains("0 or"), "no share of a peak that is not detected");
        const SampleFit taken = otherModel(f, 0);   // the numbers of the peaks are those of the model shown
        for (const SampleFit *x : {&f, &taken}) {
            const QString all = notes(*x).section("\nO 1s", 0, 0);
            auto i = QRegularExpression("\\bpeak (\\d+) \\((\\d+[.]\\d) eV").globalMatch(all);
            while (i.hasNext()) {
                const auto m = i.next();
                bool there = false;
                const Fit &g = x->fits[0].fit;
                for (int j = 0; j < g.model.peaks.size(); ++j) there = there || (numberOf(g, j) == m.captured(1).toInt() && std::abs(g.model.peaks[j].top - m.captured(2).toDouble()) < 0.051);
                check(there, qPrintable("the number and the energy of the model shown: " + m.captured(0)));
            }
        }
        check(a.fit.verdict == Verdict::Undecided && a.species.verdict == Verdict::Check && a.amounts.verdict != Verdict::Undecided, "undecided: the fit, the shares, not the total");
        static const QRegularExpression uncertain(QString::fromUtf8("(Third peak|Peak 3) uncertain: 691[.]\\d eV, \\d[.]\\d % of the line[.]"));
        const bool tiny = a.fit.text.contains(uncertain);   // then it has no share, and the others are to be reported without it
        check(tiny ? a.species.text.contains("Peak 1: ") && a.species.text.contains("Peak 2: ") && !a.species.text.contains("0 or") && a.species.remedy == "Report peaks 1 and 2 only."
                   : a.fit.text.contains("too small to decide") && (weak || a.species.text.contains("0 or")), "why undecided, and the share of the open species");
        check(std::isfinite(f.fits[0].other.at) && std::isfinite(f.fits[0].other.atErr) && std::abs(f.fits[0].other.at - f.fits[0].fit.at) < 5, "at.% of the second model", f.fits[0].other.at);
    }
    check(undecided || noise::other(), "a case between two models");
}
// a small peak that only one of two models has: its number in the text is its number in the table, wherever it lies
void doubtfulPeak() {
    std::printf("Number of a doubtful peak\n");
    const double at[] = {681.8, 687.6, 693.0};
    for (int k = 0; k < 3; ++k) {
        std::mt19937 h(5 + k);
        Sample one;
        one.regions << make("F 1s", 677, 698, {{685.1, 1.4, 4500}, {690.1, 1.4, 5000}, {at[k], 1.4, 110}}, 400, 0.01, 1.3, h);
        const auto model = [&](bool all) {
            QStringList c;
            for (double be : {685.1, 690.1, at[k]}) if (all || be != at[k]) c << QStringLiteral(R"({"name":"F 1s %1","position":%2,"fwhm":{"value":1.4,"fixed":true},"m":0.3})").arg(c.size() + 1).arg(be);
            return modelFromJson(QJsonDocument::fromJson((R"({"region":"F 1s","range":[678,697],"components":[)" + c.join(',') + "]}").toUtf8()).object(), nullptr);
        };
        SampleFit big = fitSample(one, {{"F 1s", model(true)}}), small = fitSample(one, {{"F 1s", model(false)}});
        big.fits[0].other = small.fits[0].fit, small.fits[0].other = big.fits[0].fit, big.fits[0].undecided = small.fits[0].undecided = true;
        const Fit &f = big.fits[0].fit;
        int number = 0;
        for (int i = 0; i < f.model.peaks.size(); ++i) if (std::abs(f.model.peaks[i].top - at[k]) < 0.6) number = numberOf(f, i);
        check(number == k + 1, "its number in the table", number);
        QVector<int> others;
        for (int i = 1; i <= 3; ++i) if (i != number) others << i;
        const FitAnswers a = checked(big, 0), b = checked(small, 0);
        check(a.fit.text.contains(QStringLiteral("Peak %1 uncertain: %2").arg(number).arg(int(at[k]) / 10)) && a.fit.remedy.contains(QStringLiteral("Do not report peak %1.").arg(number)), qPrintable("its number in the text: " + a.fit.text + ' ' + a.fit.remedy));
        check(a.species.text.contains(QStringLiteral("Peak %1 not proven.").arg(number)) && a.species.remedy.contains("Report " + texts::peaks(others) + " only."), qPrintable("the others are reported: " + a.species.text + ' ' + a.species.remedy));
        check(b.fit.text.contains("Third peak uncertain: ") && b.fit.remedy.contains("Do not report a third peak."), qPrintable("not in the model shown: " + b.fit.text + ' ' + b.fit.remedy));
        big.fits[0].notes << texts::oneShape("F 1s", {others[0], number});
        const FitAnswer c = checked(big, 0).species;
        check(!c.text.contains("one peak with a tail", Qt::CaseInsensitive) && !c.remedy.contains("sum"), "one instruction");
        big.fits[0].notes.last() = texts::oneShape("F 1s", others);
        const FitAnswer d = checked(big, 0).species;
        check(d.remedy.contains(texts::onlySum()) && !d.remedy.contains("Report "), qPrintable("the sum only: " + d.remedy));
    }
}
// the headings and the range of the amount, from numbers put in by hand; nothing is fitted
void headings() {
    doubtfulPeak();
    std::printf("Headings\n");
    const auto sample = [](double at, double err, double lo, double hi) {   // one line with one peak
        SampleFit f;
        Region r;
        r.name = "Al 2p", r.be = {70, 71, 72}, r.spec = {1, 1, 1};
        Proposal p;
        Peak k;
        k.name = "Al 2p 1", k.line = "Al 2p", k.top = 74.5, k.topFwhm = 1.6, k.p[Area].value = 1000;
        p.fit.ok = true, p.fit.model.peaks << k, p.fit.areaCov = {{400}}, p.fit.chi2r = 1.02;
        p.fit.total = 1000, p.fit.totalErr = std::max(1., 1000 * err / at), p.fit.at = at, p.fit.atErr = err, p.fit.atLow = lo, p.fit.atHigh = hi;
        p.fit.low = 1000 * lo / at, p.fit.high = 1000 * hi / at, p.fit.backShift = std::max(1000 - p.fit.low, p.fit.high - 1000);
        f.data << r, f.fits << p;
        return f;
    };
    const auto is = [](const SampleFit &f, Verdict v, const char *heading, const QString &text, const QString &remedy) {
        const FitAnswer a = checked(f, 0).amounts;
        const bool ok = a.verdict == v && a.heading == QLatin1String(heading) && a.text == text && a.remedy == remedy;
        check(ok, heading);
        if (!ok) std::printf("  %s: %s -> %s\n", qPrintable(a.heading), qPrintable(a.text), qPrintable(a.remedy));
        check(notes(f).contains("  Amounts: " + QLatin1String(heading) + ". " + text), "the same heading and text on the command line");
    };
    const auto u = [](const char *t) { return QString::fromUtf8(t); };
    is(sample(30, 0.5, 29.8, 30.2), Verdict::Good, "Can be reported", u("Al 30.0 ± 0.5 at.%. Other backgrounds: 29.8 to 30.2 at.%."), "");
    is(sample(30, 0.5, 30, 30.01), Verdict::Good, "Can be reported", u("Al 30.0 ± 0.5 at.%. Other backgrounds: the same."), "");
    // the background is the only reason
    SampleFit f = sample(20, 0.5, 17, 20.4);
    const QString wide = u("Al 20.0 ± 0.5 at.%. Other backgrounds: 17.0 to 20.4 at.%.");
    is(f, Verdict::Range, "Report with range", wide, "Report 16.5 to 20.9 at.% Al.");
    check(!notes(f).contains("choice of background together"), "the range is said once");
    // the ± is the only reason: an area that depends on an overlapping line
    f = sample(29.1, 1.7, 28.9, 29.2);
    f.fits[0].notes << texts::with3p("Al 2p", {2}, "Cu 3p", "Cu 2p", 60, 3, true);
    FitAnswer a = checked(f, 0).amounts;
    check(a.verdict == Verdict::Range && a.remedy == "Report 27.2 to 30.9 at.% Al." && a.text.startsWith(u("Al 29.1 ± 1.7 at.%. Other backgrounds: 28.9 to 29.2 at.%.")), "only the ±", a.text.size());
    // the range and something to do
    f = sample(20, 0.5, 17, 20.4);
    f.fits[0].notes << texts::partlyCut("Al 2p", 12);
    is(f, Verdict::Check, "Check first", wide + u(" With ± and other backgrounds: 16.5 to 20.9 at.%. Area uncertain. Signal at the end of the scan is still 12 % of the peak height."), "Measure again with a wider range.");
    // Cu 3p left out: whatever the range, first the other line
    for (bool sure : {false, true}) {
        f = sample(20, 0.5, 17, 20.4);
        f.fits[0].notes << texts::lacks3p("Al 2p", "Cu 3p", 30, 40, true, sure);
        a = checked(f, 0).amounts;
        check(a.verdict == (sure ? Verdict::DoNotUse : Verdict::Check) && a.remedy == (sure ? "Add Cu 3p." : "Add Cu 3p, or use Proposed.") && !(a.text + a.remedy).contains("Report ") && a.text.contains(sure ? "Al without it: about 13 to 15 at.%." : "Other backgrounds: 17.0 to 20.4 at.%.") && a.text.contains("±") != sure, "Cu 3p is missing", a.text.size());
        check(a.heading == (sure ? "Do not report" : "Check first"), "its heading");
    }
    // another model changes the total
    f = sample(20, 0.5, 17, 20.4);
    f.fits[0].notes << texts::undecidedTotal("Al 2p", 12, true, false, 0, true);
    check(checked(f, 0).amounts.verdict == Verdict::Check && !checked(f, 0).amounts.remedy.contains("range"), "another model changes the total");
    // two reasons and the range: both reasons are there
    f.fits[0].notes << texts::partlyCut("Al 2p", 12);
    a = checked(f, 0).amounts;
    if (!a.text.contains("Other model: ")) std::printf("%s\n", qPrintable(a.text));
    check(a.verdict == Verdict::Check && a.text.contains("Other model: ") && a.text.contains("end of the scan") && a.text.contains("16.5 to 20.9 at.%"), "two reasons beside the range");
    // a fit that misses its data: nothing on compounds beside that
    f = sample(20, 0.5, 19.8, 20.2);
    f.fits[0].fit.chi2r = 100, f.fits[0].fit.deviation = 0.2, f.fits[0].notes << texts::manyPeaks("Al 2p");
    a = checked(f, 0).species;
    check(a.verdict == Verdict::DoNotUse && a.remedy == "Do not name species." && a.text == "Fit misses the data.", "species of a fit that misses the data");
    check(checked(f, 0).fit.text.contains("ideal is 1, limit 4."), "how far it misses them");
    // not detected
    f = sample(1, 0.5, 0.7, 3.2);
    is(f, Verdict::NotDetected, "Not detected", u("Al is not detected (2.0σ, 3σ are needed): at most 2.5 at.% (value + 3σ), with other backgrounds 3.7 at.%."), "");
    f.fits[0].fit.model.peaks[0].p[Area].err = 500, f.fits[0].fit.model.peaks[0].at = 1, f.fits[0].fit.model.peaks[0].atErr = 0.5;
    check(table(f).contains("\t< 2.5\t") && !table(f).contains("1.0\t0.5"), "not detected in the table, too");
    f.fits[0].fit.at = 0.98, f.fits[0].fit.atErr = 0.2;   // the σ is that of the area: with 3 σ it is detected
    f.fits[0].fit.totalErr = 300;
    check(checked(f, 0).amounts.verdict != Verdict::NotDetected && !table(f).contains("< "), "3.3 σ are detected");
    f = sample(6.2, 3, 6.2, 6.2), f.data << f.data[0], f.fits << f.fits[0], f.data[1].name = "Cu 2p";
    check(checked(f, 0).amounts.text.contains("The 100 at.% include 6.2 at.% Al. Without it, every other at.% is higher by 7 % of its value."), "what it does to the others");
    // a ± above a fifth of the amount: never "Can be reported", and what makes it so large
    const auto beside = [&](double err, double otherErr) {
        SampleFit g = sample(22.7, err, 22.7, 22.7);
        g.fits[0].fit.totalErr = 20;   // 2 % of its own area
        SampleFit c = sample(77.3, err, 77.3, 77.3);
        c.data[0].name = "Cu 2p", c.fits[0].fit.model.peaks[0].line = "Cu 2p", c.fits[0].fit.totalErr = otherErr;
        g.data << c.data[0], g.fits << c.fits[0];
        return checked(g, 0).amounts;
    };
    a = beside(9.3, 500);
    check(a.verdict == Verdict::Check && a.heading != "Can be reported" && a.link == "Cu 2p" && a.text.contains("comes from Cu 2p, not from this line"), "a large error from another line");
    if (failures) std::printf("  %s: %s -> %s\n", qPrintable(a.heading), qPrintable(a.text), qPrintable(a.remedy));
    a = beside(2, 90);
    check(a.verdict == Verdict::Good && !a.text.contains("comes from"), "a small one: nothing said");
    is(sample(20, 5, 20, 20), Verdict::Range, "Report with range", u("Al 20.0 ± 5.0 at.%."), "Report 15.0 to 25.0 at.% Al.");
    // what the 100 % are
    f = sample(100, 0.5, 100, 100);
    f.fits[0].fit.model.peaks[0].at = 100;
    check(measured100(f) == "100 at.% = Al, the elements fitted in this sample. C and O were not measured. If present, every at.% is too high.", "what the 100 % are");
    f.data << f.data[0] << f.data[0], f.data[1].name = "C 1s", f.data[2].name = "O 1s", f.fits << f.fits[0] << f.fits[0];
    check(!measured100(f).contains("not measured"), "C and O measured: nothing said");
    // values fixed by the user: what that does to the ±; a width is part of it (shapeSpread), a position or an area is not
    f = sample(20, 0.5, 19.8, 20.2);
    Fit &x = f.fits[0].fit;
    const auto note = [&](const char *n, const char *tip) { const PeakText t = peakText(f, 0, x, 0); check(t.note.endsWith(u(n)) && t.tip.endsWith(u(tip)), n); if (failures) std::printf("  %s | %s\n", qPrintable(t.note), qPrintable(t.tip)); };
    x.model.peaks[0].p[Fwhm] = Param::fix(1.6);
    note("width fixed: ± allows for 10 % error", "You fixed the width at 1.60 eV. ± of area and at.% assumes that it is right within 10 %. Otherwise the error is larger.");
    x.model.peaks[0].p[Centre] = Param::fix(74.48), x.model.peaks[0].top = 74.48;
    note("position, width fixed: true ± is larger", "You fixed the position at 74.48 eV and the width at 1.60 eV. ± of area and at.% assumes that the position is exactly right and the width within 10 %. Otherwise the error is larger.");
    x.model.peaks[0].p[Fwhm] = Param::free(1.6, 0.5, 4);
    note("position fixed: true ± is larger", "You fixed the position at 74.48 eV. ± of area and at.% assumes that it is exactly right. Otherwise the error is larger.");
    x.model.peaks[0].p[Centre].tie = "Al 2p 2";   // follows another peak: not the user's
    check(!peakText(f, 0, x, 0).note.contains("fixed") && peakText(f, 0, x, 0).tip.isEmpty(), "a value that the fit takes from elsewhere");
    // no sensitivity factor: the area, with its unit
    f = sample(20, 0.5, 17, 20.4);
    f.fits[0].fit.at = f.fits[0].fit.atErr = f.fits[0].fit.atLow = f.fits[0].fit.atHigh = NAN;
    is(f, Verdict::Range, "Report with range", u("Al 2p area 1000 ± 25 cps eV. No at.% for this line. Other backgrounds: 850 to 1020 cps eV."), "Report Al 2p area 825 to 1045 cps eV.");
}
// an upper limit that says nothing is not told
void noLimit() {
    std::mt19937 g(5);
    Sample s;
    s.regions << make("Al 2p", 68, 86, {{74.5, 1.6, 900, 0.44, 0.5}}, 2000, 0.01, 1.3, g) << make("O 1s", 526, 540, {{531.6, 1.7, 40000}}, 900, 0.01, 1.3, g);
    SampleFit f = fitSample(s, {{"Al 2p", modelFromJson(QJsonDocument::fromJson(R"({"region":"Al 2p","range":[68,86],"components":[{"name":"Al 2p 1","position":74.5,"fwhm":1.6,"m":0.3,"doublet":{"split":0.44,"ratio":0.5}}]})").object(), nullptr)}});
    Fit &x = f.fits[0].fit;
    Peak &k = x.model.peaks[0];
    const auto say = [&](double at, double err) {
        x.at = k.at = at, x.atErr = k.atErr = err, x.total = k.p[Area].value = 100 * at, x.totalErr = k.p[Area].err = 100 * err, x.residualNoise = 100 * err, k.suggestion = texts::notDetected(), x.atLow = x.atHigh = at, x.low = x.high = x.total;
        const FitAnswers a = checked(f, 0);
        return a.amounts.heading + QLatin1String(" | ") + a.amounts.text + QLatin1String(" | ") + a.amounts.remedy + QLatin1String(" | ") + a.species.text + QLatin1String(" | ") + a.species.remedy + QLatin1String(" | ") + footer(f) + QLatin1Char('\n') + table(f);
    };
    const QString useful = say(5, 2), just = say(20, 9.9), none = say(20, 10.1), noise = say(0.01, 0.3);
    std::printf("  %s\n  %s\n", qPrintable(useful.section('\n', 0, 0)), qPrintable(none.section('\n', 0, 0)));
    check(useful.contains("Al is not detected (2.5") && useful.contains("at most 11.0 at.%") && useful.contains("Al < 11.0") && just.contains("at most 49.7 at.%"), qPrintable("a limit that says something: " + useful));
    check(none.contains("Amount not determined.") && none.contains("| Measure Al 2p with less noise. |") && none.contains("Al not known") && !none.contains("at most") && !none.contains("At most") && !none.contains("< 50"), qPrintable("above half of the sample: " + none));
    check(noise.contains("at most 0.9 at.%"), qPrintable("in noise alone the limit is many times the value: " + noise));
}
// why no compound is named, and that a peak number always has its line and energy
void unnamed() {
    std::printf("No compound can be named\n");
    check(texts::amount("Ca 2p", 0.31, 0.02) == QString::fromUtf8("Ca 0.31 ± 0.02 at.%.") && texts::amount("Ca 2p", 0.31, 0.002) == QString::fromUtf8("Ca 0.31 ± < 0.01 at.%.") && texts::amount("Al 2p", 20, 0.5) == QString::fromUtf8("Al 20.0 ± 0.5 at.%."), "an uncertainty is never written as zero");
    check(texts::span(0.31, 0.34, true) == "0.31 to 0.34 at.%" && texts::span(20, 20.4, true) == "20.0 to 20.4 at.%", "a range has two ends");
    const auto is = [](const SampleFit &f, const char *text, const char *remedy, const char *what) {
        const FitAnswer a = checked(f, 0).species;
        const bool ok = a.verdict == Verdict::Check && a.text.contains(QRegularExpression(QString::fromUtf8(text))) && a.remedy == QLatin1String(remedy);
        check(ok, what);
        if (!ok) std::printf("  %s: %s -> %s\n", qPrintable(a.heading), qPrintable(a.text), qPrintable(a.remedy));
        QString all = table(f);   // the answers stand beside the table with the numbers; the notes also stand alone
        for (const Note &n : checked(f, 0).more) all += n.text + n.remedy;
        auto i = QRegularExpression("\\b[Pp]eaks? \\d+(?! \\([^)]*eV|, [\\d.]+ eV|[.]\\d| to )").globalMatch(all);
        while (i.hasNext()) { const auto m = i.next(); check(false, qPrintable("a bare peak number: " + all.mid(m.capturedStart() - 20, 80))); }
    };
    std::mt19937 g(5);
    const Region copper = make("Cu 2p", 925, 960, {{932.8, 1.8, 150000, 19.8, 0.5}, {935.2, 2.6, 100000, 19.8, 0.5}, {943, 5, 40000}}, 8000, 0.01, 1.3, g);
    const True low{75.1, 1.9, 21000, 2.3, 0.5, Shape::Voigt, 0.7}, high{77.4, 2.1, 14000, 2.3, 0.5, Shape::Voigt, 0.7};
    Sample s;
    s.regions << make("Al 2p", 68, 86, {{74.5, 1.6, 9000, 0.44, 0.5}, low, high}, 2000, 0.01, 1.3, g) << copper;
    const SampleFit f = fitSample(s);
    const char *one = "^Energy scale not referenced[.] (Al 2p|Peak 1) hidden under Cu 3p[.]", *not1 = "Do not name an Al compound from this line.";
    Model m = f.fits[0].fit.model;   // the area of Cu 3p fitted freely: it is still the larger line there
    for (Peak &k : m.peaks) if (k.line != "Al 2p") k.p[Area] = Param::free(k.p[Area].value, 0, INFINITY), k.under = false, k.from.clear();
    // Al may be near 3 sigma: chance decides on which side, and each side has its text
    const auto hidden = [&](const SampleFit &q, const char *text, const char *remedy, const char *what) {
        const auto &ps = q.fits[0].fit.model.peaks;
        if (std::none_of(ps.cbegin(), ps.cend(), [](const Peak &k) { return k.line == "Al 2p" && notDetected(k); })) return is(q, text, remedy, what);
        const FitAnswer a = checked(q, 0).species;
        static const QRegularExpression limit("(?:[Aa]t most|<) ([\\d.]+)");
        bool useful = a.text.contains("not detected");
        for (auto i = limit.globalMatch(a.text + a.remedy + footer(q)); i.hasNext();) useful = useful && i.next().captured(1).toDouble() <= 50;
        check(useful, qPrintable(QLatin1String(what) + ", not detected: " + a.text + " -> " + a.remedy));
    };
    hidden(f, one, not1, "one peak under a larger line");
    hidden(fitSample(s, {{"Al 2p", m}}), one, not1, "the same with the area of the other line free");
    noLimit();
    Sample two;
    two.regions << make("Al 2p", 66, 86, {{72.4, 1.2, 6000, 0.44, 0.5}, {74.5, 1.6, 6000, 0.44, 0.5}, low, high}, 2000, 0.01, 1.3, g) << copper;
    hidden(fitSample(two), "^Energy scale not referenced[.] (Al 2p|Peaks 1 and 2) hidden under Cu 3p[.]",
       "Use only their total. Do not name an Al compound from this line.", "two peaks under a larger line");
    Sample iron;   // Fe 3p with a shoulder and no Li
    std::mt19937 h(4);
    iron.regions << make("Li 1s", 44, 74, {{55.6, 2.3, 2000}, {57.6, 2.3, 700}}, 300, 0.01, 1.3, h) << make("Fe 2p", 700, 735, {{711, 2.8, 20000, 13.1, 0.5}}, 4000, 0.01, 1.3, h);
    const SampleFit fe = fitSample(iron);
    is(fe, "(Li 1s|Peak \\d) may be Fe 3p[.]", "Do not name a Li compound from this line.", "a peak that may be the other line");
    check(checked(fe, 0).amounts.verdict == Verdict::DoNotUse, "and no amount of it");
    // the other two cases: the line there is not the larger one; no reason known
    check(texts::noSpecies("Al 2p", {1}, {74.5}, texts::Why::Beside, "Cu 3p").text == "Al 2p (peak 1, 74.5 eV) overlaps with Cu 3p. Its energy does not identify the Al compound.", "beside a line that is not larger");
    check(texts::noSpecies("Al 2p", {1}, {74.5}, texts::Why::Beside, "Cu 3p", true).text == "Al 2p: energy scale not referenced, peak 1 overlaps with Cu 3p. 74.5 eV does not identify the Al compound.", "both reasons, the energy scale first");
    check(texts::noSpecies("F 1s", {1}, {685.1}, texts::Why::Open, {}, true).text == "F 1s (peak 1, 685.1 eV) cannot be assigned to an F compound.", "no overlap: the scale alone is said elsewhere");
    check(texts::severalNames("F 1s", {2}, {"fluoropolymer or 2 other compounds"}, {"P 2p"}).text == "F 1s: several compounds have this energy: peak 2 can be fluoropolymer or 2 other compounds.", "which name is open");
    check(texts::severalNames("F 1s", {2}, {"fluoropolymer or LiF"}, {"P 2p", "C 1s"}).remedy == "Measure P 2p or C 1s.", "what decides");
    check(texts::noSpecies("F 1s", {1}, {685.1}, texts::Why::Open, {}).text == "F 1s (peak 1, 685.1 eV) cannot be assigned to an F compound.", "no reason known: none is said");
    check(texts::noSpecies("F 1s", {1, 2}, {685.1, 687}, texts::Why::Open, {}).text == "F 1s: peaks 1 (685.1 eV) and 2 (687.0 eV) cannot be assigned to F compounds.", "several of them");
}
// a given model without a peak for a line that must lie there
void lacking() {
    std::printf("A line that a given model leaves out\n");
    std::mt19937 g(77);
    const auto sample = [&](double cu) {
        Sample s;
        s.regions << make("Al 2p", 67, 85, {{74.3, 1.4, 1500, 0.44, 0.5}, {75.1, 2.4, std::max(1e-3, 0.15 * cu), 2.3, 0.5, Shape::Voigt, 0.7}}, 300, 0.01, 2, g);
        s.regions << make("Cu 2p", 925, 965, {{932.7, 1.3, cu, 19.8, 0.5}}, 2000, 0.01, 2, g);
        return s;
    };
    const auto model = [](const char *json) { return modelFromJson(QJsonDocument::fromJson(json).object(), nullptr); };
    const Model alone = model(R"({"region":"Al 2p","range":[68,84],"components":[{"name":"Al 2p 1","position":74.5,"fwhm":{"value":2,"min":0.8,"max":6},"m":0.3,"doublet":{"split":0.44,"ratio":0.5}}]})");
    const auto lacks = [](const SampleFit &f) { int n = 0; for (const Note &x : f.fits[0].notes) n += x.first; return n; };
    const Sample rich = sample(5000);
    const SampleFit f = fitSample(rich, {{"Al 2p", alone}}), own = fitSample(rich), none = fitSample(sample(0), {{"Al 2p", alone}});
    const FitAnswer a = checked(f, 0).amounts;
    check(f.fits[0].fit.ok && lacks(f) == 1 && a.text.contains(QRegularExpression(QStringLiteral("^Cu 3p missing from this fit: \\d+ to \\d+ % of the signal[.] Al without it: about \\d+ to \\d+ at.%[.]$"))), "Cu 3p left out: said first");
    if (failures) std::printf("%s | %s\n", qPrintable(a.text), qPrintable(a.remedy));
    const QString all = checked(f, 0).fit.remedy + a.remedy;   // one cause, one advice
    check(a.verdict != Verdict::Good && all.count("Add Cu 3p.") + all.count("Add Cu 3p, or use Proposed.") == 2 && !all.contains("Add a peak") && a.text.count("missing from this fit") == 1, "what to do, once");
    if (failures) std::printf("%s | %s\n", qPrintable(checked(f, 0).fit.remedy), qPrintable(a.remedy));
    const FitAnswer kind = checked(f, 0).species;   // no name for a peak whose signal is partly Cu
    check(kind.verdict != Verdict::Good && kind.heading != "Names possible" && peakText(f, 0, f.fits[0].fit, 0).assignment == texts::notKnown(), "no name without Cu 3p");
    const QRegularExpressionMatch m = QRegularExpression(QStringLiteral("this fit: (\\d+) to (\\d+) %")).match(a.text);
    check(m.captured(1).toDouble() <= 33 && m.captured(2).toDouble() >= 33, "the true share (33 %) lies in the range", m.captured(1).toDouble());
    check(own.fits[0].fit.ok && !lacks(own), "a proposed fit has it");
    check(!lacks(fitSample(rich, {{"Al 2p", own.fits[0].fit.model}})), "a given fit with Cu 3p");
    check(none.fits[0].fit.ok && !lacks(none), "no copper, nothing said");
    check(!lacks(fitSample(sample(200), {{"Al 2p", alone}})), "a share too small to matter");
    Sample both = rich;   // the order of the files does not matter
    std::swap(both.regions[0], both.regions[1]);
    const SampleFit o = fitSample(both, {{"Al 2p", alone}});
    int said = 0;
    for (const Proposal &p : o.fits) for (const Note &x : p.notes) said += x.first;
    check(said == 1, "whatever the order of the lines");
    Sample li;   // an area given by hand names the line once; Fe 2p in the sample, no Fe 3p in the model
    li.regions << make("Li 1s", 48, 64, {{55.4, 1.6, 700}, {55.8, 2.6, 250}}, 300, 0.01, 1.3, g);
    const SampleFit given = fitSample(li, {{"Li 1s", model(R"({"region":"Li 1s","range":[48,64],"components":[{"name":"Li 1s 1","position":55.4,"fwhm":1.6,"m":0.3},
        {"name":"Fe 3p","line":"Fe 3p","from":"given","position":{"value":55.8,"fixed":true},"fwhm":{"value":2.6,"fixed":true},"m":0.3,"area":{"known":2500,"known_uncertainty":300,"by":0.1}}]})")}});
    int share = 0;
    for (const Note &n : given.fits[0].notes) share += n.text.contains("(Fe 3p) is") && n.text.contains("from its known area");
    check(share == 1, "the share of a line of given area, once", share);
    li.regions << make("Fe 2p", 700, 740, {{711, 3, 5000, 13.5, 0.5}}, 2000, 0.01, 2, g);
    const SampleFit fe = fitSample(li, {{"Li 1s", model(R"({"region":"Li 1s","range":[48,64],"components":[{"name":"Li 1s 1","position":55.4,"fwhm":2,"m":0.3}]})")}});
    check(checked(fe, 0).amounts.text.startsWith("Fe 3p missing from this fit: ") , "Fe 3p under Li 1s");
}
// three samples to open in the window
// F 1s with an open third peak near 687.1 eV and P 2p at the energies of fluorophosphate (0: no peak) or KPF6
std::vector<Region> openThird(double phosphorus, bool p2p = true, bool c1s = true, double lo = 128, double hi = 142) {
    static int first = 1;
    for (int seed = first; seed <= 40; ++seed) {
        std::mt19937 h(seed);
        const Region f = make("F 1s", 680, 696, {{685.1, 1.6, 4500}, {686.6, 1.5, 260. + 20 * (seed % 8)}, {687.9, 1.7, 5000}}, 400, 0.01, 1.3, h);
        if (seed != first && !propose(f).undecided) continue;
        if (seed == 1 && first == 1 && !propose(f).undecided) continue;
        first = seed;
        std::vector<Region> rs;
        if (c1s) rs.push_back(make("C 1s", 280, 294, {{284.8, 1.3, 9000}, {286.3, 1.3, 2500}}, 600, 0.01, 1.3, h));
        rs.push_back(f);
        std::vector<True> t;
        if (phosphorus > 0) t.push_back({phosphorus, 1.6, 1500, 0.87, 0.5});
        if (p2p) rs.push_back(make("P 2p", lo, hi, t, 300, t.empty() ? 0 : 0.01, 1.3, h));
        return rs;
    }
    return {};
}
void otherLines() {   // what the other lines of the sample say, and when they say nothing
    const auto fit = [](const std::vector<Region> &rs) { Sample s; s.name = "other lines"; for (const Region &r : rs) s.regions << r; return fitSample(s); };
    const auto third = [&](const std::vector<Region> &rs, bool one) {
        const SampleFit f = fit(rs);
        for (int i = 0; i < f.data.size(); ++i) if (f.data[i].name == "F 1s") { if (one) check(f.fits[i].suffices && !checked(f, i).fit.text.contains("P 2p"), "the third peak is not detected, and nothing shows it: 2 peaks"); return checked(f, i).fit; }
        return FitAnswer();
    };
    const auto settled = [&](const FitAnswer &a, const std::vector<Region> &rs) {   // the other line decides: one model, one conclusion
        const SampleFit f = fit(rs);
        for (int i = 0; i < f.data.size(); ++i) {
            if (f.data[i].name != "F 1s") continue;
            const Proposal &p = f.fits[i];
            const FitAnswers x = checked(f, i);
            check(texts::oneReport("Report the sum. Report peak 3 as < 1.0 at.%. Report peak 4 as < 2.5 at.%.") == "Report the sum, and peak 3 as < 1.0 at.%, and peak 4 as < 2.5 at.%.", "one instruction");
            check(p.decided && !p.undecided && p.fit.model.peaks.size() > p.other.model.peaks.size(), "the model that P 2p shows is the proposed one", p.fit.model.peaks.size());
            check(a.verdict == Verdict::Good && a.text.contains("Model with 3 peaks used") && a.remedy.isEmpty(), "nothing is undecided");
            check(!x.species.text.contains("two models") && !x.amounts.text.contains("two models"), "the shares are those of this model");
            double at = 0;
            for (const Peak &k : p.fit.model.peaks) {
                at += k.at;
                // the noise decides whether one of two peaks that cannot be separated reaches 3 sigma; when none does, only their sum says something and there is no limit for one of them
                const bool sumOnly = k.group && std::none_of(p.fit.model.peaks.cbegin(), p.fit.model.peaks.cend(), [&](const Peak &g) { return g.group == k.group && !notDetected(g); });
                if (notDetected(k) && sumOnly) check(x.species.text.contains("cannot be separated. Sum: ") && x.species.remedy.startsWith("Report the sum"), "two peaks below 3 sigma: their sum");
                else if (notDetected(k)) check(x.species.text.contains(QString::fromUtf8("at most %1 at.%").arg(fixed(k.at + 3 * k.atErr, 1)), Qt::CaseInsensitive) && (k.group ? x.species.remedy == "Report the sum only." : x.species.remedy.contains("< " + fixed(k.at + 3 * k.atErr, 1))), "a peak below 3 sigma: its upper limit, and one instruction");
            }
            check(std::abs(at - p.fit.at) < 1e-6, "at.% of the model used", at);
            // saved and opened again: the same conclusion, and the model left is still in the file
            QTemporaryDir dir;
            const QString path = dir.path() + "/decided.json";
            QString e;
            QStringList errors;
            QMap<QString, Model> models, others;
            check(save(path, {f}, &e) && loadModels(path, &models, &e, &others) && models["F 1s"].peaks.size() == p.fit.model.peaks.size() && others["F 1s"].peaks.size() == p.other.model.peaks.size(), "saved with the model left");
            const Sample s = loadSamples({path}, &errors).value(0);
            const SampleFit h = fitSample(s, models, true, QString(), nullptr, nullptr, others);
            const FitAnswers y = checked(h, i);
            check(h.fits[i].decided && !h.fits[i].undecided, "opened again: decided");
            for (const auto &[u, v] : {std::pair{x.fit, y.fit}, {x.amounts, y.amounts}, {x.species, y.species}}) {
                check(u.heading == v.heading && u.text == v.text && u.remedy == v.remedy && u.link == v.link, "opened again: the same answer");
                if (u.text != v.text) std::printf("  %s\n  %s\n", qPrintable(u.text), qPrintable(v.text));
            }
        }
    };
    auto rs = openThird(134.4);
    FitAnswer a = third(rs, false);
    settled(a, rs);
    std::printf("P 2p at 134.4: %s [%s]\n", qPrintable(a.text), qPrintable(a.link));
    check(a.text.contains(QRegularExpression("P 2p has a peak at 134[.][345] eV, as fluorophosphate has")) && a.link == "P 2p", "P 2p has the peak of fluorophosphate");
    rs = openThird(137.1), a = third(rs, false), settled(a, rs);
    std::printf("P 2p at 137.1: %s\n", qPrintable(a.text));
    check(a.text.contains(QRegularExpression("P 2p has a peak at 137[.][012] eV, as KPF")) && !a.text.contains("as fluorophosphate has"), "P 2p has the peak of KPF6 only");
    a = third(openThird(0), true);
    a = third(openThird(0, false), true);
    check(!a.text.contains("P 2p") && a.link.isEmpty(), "P 2p not measured: nothing is said");
    a = third(openThird(134.4, true, false), true);
    check(!a.text.contains("P 2p") && a.link.isEmpty(), "no energy reference: nothing is said");
    a = third(openThird(0, true, true, 122, 131), true);
    check(!a.text.contains("P 2p") && a.link.isEmpty(), "P 2p not measured at these energies: nothing is said");
    // CF2 from F 1s: only when the peak there is fluoropolymer and nothing else
    const auto polymer = [&](std::vector<True> f1s, bool measured, int al = 0) {   // Al 2p: not measured, no peak, a peak
        std::mt19937 g(5);
        std::vector<Region> rs{make("C 1s", 280, 299, {{284.45, 0.75, 24000, 0, 0, Shape::Tail, 0.1, 0.08}, {286.0, 1.35, 3000}, {291, 3.1, 2100}}, 900, 0.01, 1.3, g)};
        if (measured) rs.push_back(make("F 1s", 680, 696, f1s, 2000, 0.01, 1.3, g));
        if (al) rs.push_back(make("Al 2p", 66, 84, al > 1 ? std::vector<True>{{77, 1.6, 3000, 0.44, 0.5}} : std::vector<True>{}, 500, 0, 1.3, g));
        const SampleFit f = fit(rs);
        const FitAnswer s = checked(f, 0).species;
        std::printf("CF2: %s -> %s [%s]\n", qPrintable(s.text), qPrintable(s.remedy), qPrintable(s.link));
        if (measured) {
            double at = 0;
            for (const Peak &k : f.fits[1].fit.model.peaks) at += k.at;
            if (s.text.contains("fluoropolymer in F 1s")) check(s.text.contains(fixed(at, 1) + " at.% F, which is " + fixed(at / 2, 1) + " at.% C"), "half as much C as F", at);
        }
        return s;
    };
    FitAnswer s = polymer({{687.97, 1.8, 12000}}, true, 1);
    check(s.text.contains("fluoropolymer in F 1s (AlF₃ is at most a tenth of this peak (Al 2p)): ") && s.link == "F 1s" && !s.remedy.contains("near 688"), "CF2 from F 1s");
    check(!polymer({{687.97, 1.8, 12000}}, true).text.contains("fluoropolymer in F 1s"), "Al 2p not measured: it may be AlF3");
    check(!polymer({{687.97, 1.8, 12000}}, true, 2).text.contains("fluoropolymer in F 1s"), "Al 2p has a peak: it may be AlF3");
    check(!polymer({{687.6, 1.8, 12000}}, true).text.contains("fluoropolymer in F 1s"), "several compounds at this energy: no CF2 from F 1s");
    check(!polymer({{685.1, 1.8, 12000}}, true).text.contains("fluoropolymer in F 1s"), "LiF: no CF2 from F 1s");
    check(!polymer({}, false).text.contains("fluoropolymer in F 1s"), "F 1s not measured: no CF2 from it");
}
// what another line excludes: a compound that is there must keep its name, also as a small part of the peak or with its other line weakened by a layer above
void excluded(int n) {
    std::printf("A compound that another line excludes\n");
    struct Case { double f, part; } cases[] = {{3000, 0}, {3000, 0.05}, {3000, 0.1}, {3000, 0.25}, {3000, 1}, {20000, 0}, {20000, 0.02}, {20000, 0.05}, {20000, 0.1}, {20000, 0.25}, {20000, 1}, {150000, 0}, {150000, 0.02}, {150000, 0.05}, {150000, 0.1}, {150000, 0.25}, {150000, 1}};
    constexpr int N = std::size(cases);
    std::atomic<int> next{0};
    std::vector<int> all(N), ten(N), whole(N), wrong(N);   // wrong: excluded, and there with a tenth or more
    std::mutex lock;
    const double p = rsf()["P 2p"] / rsf()["F 1s"] / 6;
    std::vector<std::thread> pool;
    for (int w = 0; w < 6; ++w) pool.emplace_back([&] {
        for (int j; (j = next++) < n * N;) {
            const Case &c = cases[j % N];
            std::mt19937 g(1000 + j);
            Sample s;
            std::vector<True> t;
            if (c.part > 0) t.push_back({137.1, 1.6, c.f * c.part * p, 0.87, 0.5});
            s.regions << make("C 1s", 280, 294, {{284.8, 1.3, 9000}, {286.3, 1.3, 2500}}, 600, 0.01, 1.3, g) << make("F 1s", 680, 696, {{687.1, 1.7, c.f}}, 400, 0.01, 1.3, g) << make("P 2p", 128, 144, t, 300, 0.01, 1.3, g);
            const SampleFit f = fitSample(s);
            const double shift = chargeRef(toSample(f)).shift;
            for (const Peak &k : f.fits[1].fit.model.peaks) {
                if (std::abs(k.top - 687.1) > 0.3) continue;
                const bool x = evidence(f, 1, k, "KPF₆", shift) == Evidence::Excluded, y = evidence(f, 1, k, "KPF₆", shift, nullptr, 1) == Evidence::Excluded;
                const std::lock_guard<std::mutex> l(lock);
                ++all[j % N], ten[j % N] += x, whole[j % N] += y;
                if (x == k.suggestion.contains("KPF₆") && !notDetected(k)) ++wrong[j % N];   // the list of names follows it
            }
        }
    });
    for (std::thread &t : pool) t.join();
    for (int i = 0; i < N; ++i) {
        std::printf("F 1s %6.0f, KPF6 %3.0f %% of it: excluded %d of %d (when the whole peak is asked for: %d)\n", cases[i].f, 100 * cases[i].part, ten[i], all[i], whole[i]);
        check(all[i] >= n * 0.9, "a peak of F 1s", all[i]);
        check(!wrong[i], "the list of names follows what is excluded", wrong[i]);
        if (cases[i].part >= 0.1) check(!ten[i], "a compound that is there keeps its name", ten[i]);
        if (cases[i].part == 0 && cases[i].f > 1e5) check(ten[i] == all[i], "one that cannot be there loses it", ten[i]);
    }
}
void demo(const QString &folder) {
    std::mt19937 g(5), h(3), own(11);
    const Region carbon = make("C 1s", 280, 294, {{284.8, 1.3, 9000}, {286.3, 1.3, 2500}}, 600, 0.01, 1.3, own), oxygen = make("O 1s", 526, 540, {{532.4, 1.7, 6000}}, 600, 0.01, 1.3, own);   // as on nearly every sample; "third peak" goes without O 1s
    const auto write = [&](const char *name, const std::vector<Region> &rs) {
        Sample s;
        s.name = name;
        for (const Region &r : rs) s.regions << r;
        QString why;
        const SampleFit f = fitSample(s);
        check(save(folder + '/' + name + ".json", {f}, &why), qPrintable(why));
        if (std::strcmp(name, "Example overlap")) return;
        // Cu 3p fitted under Al 2p is no background: the opened file gives about the uncertainty of the Fit page
        QStringList errors;
        const auto back = loadSamples({folder + '/' + name + ".json"}, &errors);
        check(back.size() == 1, "opened");
        for (const TotalRow &r : assess(back.value(0)).totals) if (r.line == "Al 2p")
            if (const FitAnswer m = answers(f, 0).amounts; m.verdict == Verdict::Range)   // the Fit page gives only a range: the same one here
                check(r.use == TotalRow::Range && m.remedy.contains(QString(atText(r)).replace(QString::fromUtf8("–"), " to ")) && std::abs(r.at - f.fits[0].fit.at) < 1, qPrintable("Al 2p beside Cu 3p, the range of the Fit page: " + atText(r) + " / " + m.remedy));
            else check(r.sigma < 0.2 * r.at && r.sigma > 0.5 * f.fits[0].fit.atErr && std::abs(r.at - f.fits[0].fit.at) < 1 && r.use == TotalRow::Report, qPrintable("Al 2p beside Cu 3p: " + atText(r)));
    };
    write("Example potassium", {make("C 1s", 280, 300, {{284.8, 1.3, 9000}, {286.3, 1.3, 2500}, {293, 1.4, 4000, 2.8, 0.5}}, 600, 0.01, 1.3, own), oxygen});
    write("Example potassium cut", {make("C 1s", 280, 294.5, {{284.8, 1.3, 9000}, {286.3, 1.3, 2500}, {293, 1.4, 4000, 2.8, 0.5}}, 600, 0.01, 1.3, own), oxygen});
    write("Example overlap", {make("Al 2p", 68, 86, {{74.5, 1.6, 9000, 0.44, 0.5}, {75.1, 1.9, 21000, 2.3, 0.5, Shape::Voigt, 0.7}, {77.4, 2.1, 14000, 2.3, 0.5, Shape::Voigt, 0.7}}, 2000, 0.01, 1.3, g),
        make("Cu 2p", 925, 960, {{932.8, 1.8, 150000, 19.8, 0.5}, {935.2, 2.6, 100000, 19.8, 0.5}, {943, 5, 40000}}, 8000, 0.01, 1.3, g), make("O 1s", 526, 540, {{531.6, 1.7, 60000}}, 3000, 0.01, 1.3, g), carbon});
    write("Example overlap, Cu 2p missed", {make("Al 2p", 68, 86, {{74.5, 1.6, 9000, 0.44, 0.5}, {75.1, 1.9, 21000, 2.3, 0.5, Shape::Voigt, 0.7}, {77.4, 2.1, 14000, 2.3, 0.5, Shape::Voigt, 0.7}}, 2000, 0.01, 1.3, g),
        make("Cu 2p", 925, 960, {{932.8, 1.8, 150000, 19.8, 0.5}, {935.2, 2.6, 100000, 19.8, 0.5}, {938.6, 1.2, 14000}, {941, 2, 30000}, {944, 2.4, 40000}, {948.5, 1.1, 9000}}, 8000, 0.01, 1.3, g), make("O 1s", 526, 540, {{531.6, 1.7, 60000}}, 3000, 0.01, 1.3, g), carbon});
    write("Example no fit", {make("C 1s", 280, 294, {{284.8, 1.3, 9000}}, 600, 0.01, 1.3, g), make("F 1s", 685.5, 696, {{685.4, 1.8, 12000}}, 2000, 0.01, 1.3, g), make("N 1s", 394, 408, {}, 900, 0, 1.3, g), oxygen});
    write("Example graphite", {make("C 1s", 280, 299, {{284.45, 0.75, 24000, 0, 0, Shape::Tail, 0.1, 0.08}, {286.2, 1.35, 3000}, {287.9, 1.35, 1500}, {291, 3.1, 2100}, {293.3, 1.3, 4200, 2.8, 0.5}}, 900, 0.01, 1.3, g),
        make("F 1s", 680, 696, {{687.8, 1.8, 12000}}, 2000, 0.01, 1.3, g), oxygen});
    // given models: without the Cu 3p under Al 2p; with a much taller line in the scan outside the range
    const auto given = [&](const char *name, const std::vector<Region> &rs, const char *json) {
        Sample s;
        s.name = name;
        for (const Region &r : rs) s.regions << r;
        QString why;
        check(save(folder + '/' + name + ".json", {fitSample(s, {{"Al 2p", modelFromJson(QJsonDocument::fromJson(json).object(), nullptr)}})}, &why), qPrintable(why));
    };
    given("Example left out", {make("Al 2p", 67, 85, {{74.3, 1.4, 1500, 0.44, 0.5}, {75.1, 2.4, 750, 2.3, 0.5, Shape::Voigt, 0.7}}, 300, 0.01, 2, g), make("Cu 2p", 925, 965, {{932.7, 1.3, 5000, 19.8, 0.5}}, 2000, 0.01, 2, g), oxygen, carbon},
        R"({"region":"Al 2p","range":[68,84],"components":[{"name":"Al 2p 1","position":74.5,"fwhm":{"value":2,"min":0.8,"max":6},"m":0.3,"doublet":{"split":0.44,"ratio":0.5}}]})");
    {   // the model of a sample rich in Na in the file of one with a third of it: Na KLL gets its area from the Na 1s of this sample
        std::mt19937 h(21);
        const auto sodium = [&](double na) {
            Sample s;
            s.regions << make("O 1s", 526, 543, {{531.5, 1.4, 6000}, {535.0, 1.5, 3000}}, 500, 0.01, 2, h) << make("Na 1s", 1065, 1079, {{1071.5, 1.4, na}}, 900, 0.01, 2, h);
            for (Region &r : s.regions) r.photon = 1486.6;
            return s;
        };
        SampleFit f = fitSample(sodium(300));
        f.fits[0].fit.model = fitSample(sodium(900)).fits[0].fit.model;
        QString why;
        check(save(folder + "/Example other sample.json", {f}, &why), qPrintable(why));
    }
    given("Example tall neighbour", {make("Al 2p", 62, 96, {{74.5, 1.6, 2500, 0.44, 0.5}, {89, 1.8, 120000}}, 500, 0.01, 1.3, g), make("O 1s", 526, 540, {{531.6, 1.7, 20000}}, 3000, 0.01, 1.3, g), carbon},
        R"({"region":"Al 2p","range":[69,81],"components":[{"name":"Al 2p 1","position":74.5,"fwhm":{"value":1.6,"min":0.8,"max":6},"m":0.3,"doublet":{"split":0.44,"ratio":0.5}}]})");
    for (int seed = 1; seed <= 24; ++seed) {
        h.seed(seed);
        const Region f = make("F 1s", 680, 696, {{685.1, 1.6, 4500}, {686.6, 1.5, 260. + 20 * (seed % 8)}, {687.9, 1.7, 5000}}, 400, 0.01, 1.3, h);
        if (!propose(f).undecided) continue;
        const Region c = make("C 1s", 280, 294, {{284.8, 1.3, 9000}, {286.3, 1.3, 2500}}, 600, 0.01, 1.3, h), p = make("P 2p", 128, 142, {{134.6, 1.6, 1500, 0.87, 0.5}}, 300, 0.01, 1.3, h);
        write("Example third peak not detected", {c, f});
        write("Example decided", {c, f, p, oxygen});   // P 2p shows which
        break;
    }
    for (int seed : {304, 821}) {
        h.seed(seed);
        const Region f = make("F 1s", 680, 696, {{685.1, 1.6, 4500}, {687.9, 1.7, 5000}, {691.5, 1.5, 85}}, 400, 0.01, 1.3, h);
        if (!propose(f).undecided) continue;
        write("Example two models", {make("C 1s", 280, 294, {{284.8, 1.3, 9000}, {286.3, 1.3, 2500}}, 600, 0.01, 1.3, h), f, oxygen});
        break;
    }
}
void rules(const std::string &only) {
    using Clock = std::chrono::steady_clock;
    std::string now;
    auto must = [&](bool ok, const char *what, double v = NAN) { check(ok, (now + ": " + what).c_str(), v); };
    auto run = [&](const char *name, const std::vector<Region> &rs) {
        now = name;
        Sample s;
        for (const Region &r : rs) s.regions << r;
        const auto t = Clock::now();
        const SampleFit f = fitSample(s);
        std::printf("%-60s %.1f s\n", name, std::chrono::duration<double>(Clock::now() - t).count());
        if (!only.empty()) std::printf("%s%s\n", qPrintable(table(f)), qPrintable(notes(f)));
        must(f.fits[0].fit.ok, "a fit");
        return f;
    };
    auto counted = [](const SampleFit &f) { QVector<Peak> v; for (const Peak &k : f.fits[0].fit.model.peaks) if (k.line == f.data[0].name) v << k; return v; };
    auto area = [&](double got, double err, double want, const char *what) { must(std::abs(got - want) < 3 * err && std::abs(got / want - 1) < 0.1, what, got); };
    auto total = [&](const SampleFit &f, double want) { area(f.fits[0].fit.total, f.fits[0].fit.totalErr, want, "area"); };
    auto one = [&](const SampleFit &f, const True &t, const char *name) {   // one component is counted, and it is this one
        const auto v = counted(f);
        must(v.size() == 1, "one component", v.size());
        if (v.size() != 1) return;
        must(std::abs(v[0].top - t.centre) < 0.1, "position", v[0].top);
        must(v[0].suggestion.contains(QString::fromUtf8(name)), "name");
        area(v[0].p[Area].value, v[0].p[Area].err, t.area, "area of the component");
        total(f, t.area);
    };
    auto says = [](const SampleFit &f, const char *t) { return notes(f.data[0].name, f.fits[0]).join("\n").contains(QString::fromUtf8(t)); };
    auto sp2 = [&](const SampleFit &f) { const auto v = counted(f); return std::any_of(v.cbegin(), v.cend(), [](const Peak &k) { return hasTail(k.shape) && k.p[Alpha].value < 0.99; }); };
    auto graphite = [&](const SampleFit &f) { const auto v = counted(f); return std::any_of(v.cbegin(), v.cend(), [](const Peak &k) { return k.suggestion.contains("graphite"); }); };
    auto step = [](double height, double at, double w) { return [=](double e) { return height * 0.5 * (1 + std::erf((e - at) / w)); }; };
    auto wanted = [&](char c) { return only.empty() || only.find(c) != std::string::npos; };
    const True c1{284.8, 1.3, 16000};

    if (wanted('a')) one(run("a: no component without a signal of its own", {measured({"C 1s", 281, 295.3, 2500, 0.01, 8.5, {c1}, step(166, 293, 0.6)}, 1)}), c1, "C-C/C-H");
    if (wanted('b')) {
        const True c{284.8, 1.3, 10000};
        one(run("b: no component at the end of the scan", {measured({"C 1s", 281, 294.9, 2500, 0.01, 9.9, {c}, step(111, 293.9, 0.35)}, 1)}), c, "C-C/C-H");
        one(run("b: no component outside the energies of the line", {measured({"C 1s", 274, 293, 1500, 0.01, 1.3, {c, {278.5, 1.3, 250}}}, 1)}), c, "C-C/C-H");
    }
    if (wanted('c')) {
        auto oneSpecies = [&](const SampleFit &f) { return partlyCharged(f.fits[0].fit.model) && counted(f).size() == 2 && says(f, "Use the sum of the two components") && says(f, "uneven charging") && table(f).contains("their sum: one species"); };
        SampleFit f = run("c: uneven charging is not graphite", {measured(partly({{284.5, 0.77, 8700}}, 0.73, 2.0), 1)});
        must(!sp2(f), "no tail of graphite"), must(!graphite(f), "not named graphite"), must(oneSpecies(f), "one species, a part of it drawn out"), total(f, 8700);
        f = run("c: uneven charging, the tail at its limit", {measured(partly({{284.5, 0.87, 6000}}, 0.76, 2.4), 1)});
        must(!graphite(f), "not named graphite");
        must(!sp2(f), "a tail that stops at its limit is not that of graphite"), must(oneSpecies(f), "one species, a part of it drawn out"), total(f, 6000);
        const Model back = modelFromJson(toJson(f.fits[0].fit.model), nullptr);
        must(partlyCharged(back) == 1 && std::abs(fitRegion(f.data[0], back).chi2 / f.fits[0].fit.chi2 - 1) < 1e-3, "the saved model is the same");
        f = run("c: two species, a part of the surface charged", {measured(partly({{284.5, 0.9, 8000}, {286.2, 1.0, 2000}}, 0.7, 2.0), 1)});
        must(partlyCharged(f.fits[0].fit.model) == 2 && !sp2(f) && !graphite(f) && says(f, "2 species"), "two species, a part of each drawn out"), total(f, 10000);
        f = run("c: a small part charged: a weak tail is not graphite", {measured(partly({{284.5, 0.8, 10000}, {286.2, 1.0, 1500}}, 0.25, 3.0), 2)});
        must(!sp2(f) && !graphite(f), "no tail of graphite"), must(says(f, "weak tail to higher binding energy not excluded"), "the text");
    }
    if (wanted('d')) {
        const SampleFit f = run("d: graphite", {measured({"C 1s", 280, 297, 1500, 0.01, 1.3, {{284.4, 0.8, 20000, 0, 0, Shape::Tail, 0.3, 0.08}, {290.9, 2.8, 900}}}, 1)});
        const auto v = counted(f);
        must(v.size() == 2 && hasTail(v[0].shape) && !hasTail(v[1].shape), "the line with its tail and the satellite", v.size());
        if (v.size() == 2) must(std::abs(v[0].top - 284.4) < 0.1, "position", v[0].top), area(v[0].p[Area].value, v[0].p[Area].err, 20000, "area of the line");
        must(sp2(f), "tail of graphite"), total(f, 20900);
        must(graphite(f) && v.size() == 2 && v[1].suggestion.contains("satellite"), "names");
        const ChargeRef ref = chargeRef(toSample(f));
        must(ref.sp2 && ref.shift == 0, "energy scale: that of sp2 carbon", ref.shift);
        must(modelFromJson(toJson(f.fits[0].fit.model), nullptr).peaks[0].sp2, "the saved model keeps it");
        // a symmetric peak at the same energy: hydrocarbon on a scale that is 0.4 eV lower
        const SampleFit g = run("d: a symmetric peak at 284.4 eV", {measured({"C 1s", 280, 297, 1500, 0.01, 1.3, {{284.4, 1.2, 16000}}}, 1)});
        one(g, {284.4, 1.2, 16000}, "C-C/C-H"), must(!graphite(g) && std::abs(chargeRef(toSample(g)).shift + 0.4) < 0.05, "energy scale: that of hydrocarbon", chargeRef(toSample(g)).shift);
    }
    if (wanted('e')) {
        const SampleFit f = run("e: only the sum of two components is known", {measured({"C 1s", 280, 294, 1500, 0.01, 1.3, {{284.8, 1.2, 20000}, {285.6, 1.2, 1500}}}, 5)});
        const auto v = counted(f);
        must(v.size() == 2 && v[0].group && v[0].group == v[1].group, "two components, given together", v.size());
        const Fit &g = f.fits[0].fit;
        if (v.size() == 2) must(g.totalErr < 0.5 * v[0].p[Area].err && g.totalErr < 0.5 * v[1].p[Area].err && g.totalErr < 0.05 * g.total, "± of the sum", g.totalErr);
        must(says(f, "peaks 1 and 2 cannot be separated. Sum") && table(f).contains(QStringLiteral("their sum: not separable")), "the text"), total(f, 21500);
    }
    if (wanted('f')) {
        const True c{284.8, 1.3, 8000};
        const SampleFit f = run("f: K 2p is not carbon", {measured({"C 1s", 281, 299, 1500, 0.02, 1.3, {c, {293.0, 1.4, 3000, 2.8, 0.5}}}, 1)});
        one(f, c, "C-C/C-H"), must(says(f, "is K 2p (2p₃/₂ and 2p₁/₂), not counted as C"), "the text");
        const Peak &k = f.fits[0].fit.model.peaks.last();
        must(k.line == "K 2p" && std::abs(k.p[Centre].value - 293) < 0.1, "K 2p", k.p[Centre].value), area(k.p[Area].value, k.p[Area].err, 3000, "area of K 2p");
    }
    if (wanted('g')) {
        const True al{74.8, 1.5, 6000, 0.44, 0.5};
        const Region cu = measured({"Cu 2p", 925, 960, 4000, 0.01, 1.3, {{933, 1.8, 20000, 19.8, 0.5}}}, 2);
        SampleFit f = run("g: Cu 3p under Al 2p", {measured({"Al 2p", 68, 86, 400, 0.01, 1.3, {al, {75.6, 2.6, 2600, 2.3, 0.5, Shape::Voigt, 0.7}}}, 1), cu});
        one(f, al, "");
        const Peak &k = f.fits[0].fit.model.peaks.last();
        must(k.line == "Cu 3p" && k.under && std::abs(k.p[Area].value - 2600) < 3 * k.p[Area].err, "Cu 3p from Cu 2p", k.p[Area].value);
        must(says(f, "at the same energies has its area from Cu 2p"), "the text");
        f = run("g: Al 2p without Cu", {measured({"Al 2p", 68, 86, 400, 0.01, 1.3, {al}}, 1)});
        one(f, al, ""), must(f.fits[0].fit.model.peaks.size() == 1 && !says(f, "Cu"), "no Cu 3p");
    }
    if (wanted('h')) {
        const SampleFit f = run("h: the range ends before a neighbouring line", {measured({"C 1s", 280, 293, 1500, 0.01, 1.3, {{284.8, 1.3, 8000}, {294, 1.5, 6000}}}, 1)});
        one(f, {284.8, 1.3, 8000}, "C-C/C-H");
        must(f.fits[0].fit.model.hi > 287 && f.fits[0].fit.model.hi < 292.5, "end of the range", f.fits[0].fit.model.hi);
        must(says(f, "Counts are higher above 287.6 eV"), "the text");
    }
    if (wanted('k')) {   // doublets that are one species each
        struct { const char *name, *line; double lo, hi, centre, split, ratio; bool whole; } q[] = {
            {"k: Cl 2p", "Cl 2p", 192, 208, 198.6, 1.6, 0.5, true}, {"k: Ca 2p", "Ca 2p", 340, 358, 347.3, 3.5, 0.5, true},
            {"k: Ca 2p, the scan ends before 2p1/2", "Ca 2p", 340, 350, 347.3, 3.5, 0.5, false}, {"k: Zn 2p", "Zn 2p", 1014, 1052, 1022, 23, 0.5, true},
            {"k: Br 3d", "Br 3d", 62, 77, 68.7, 1.04, 0.667, true}, {"k: I 3d", "I 3d", 612, 638, 619, 11.5, 0.667, true}};
        for (const auto &d : q) {
            const SampleFit f = run(d.name, {measured({d.line, d.lo, d.hi, 800, 0.01, 1.3, {{d.centre, 1.3, 8000, d.split, d.ratio}}}, 1)});
            must(counted(f).size() == 1, "one species", counted(f).size());
            total(f, 8000);
            must(says(f, "only one peak of the doublet measured") == !d.whole, "what the scan contains is said");
        }
    }
    if (wanted('i')) one(run("i: one peak", {measured({"F 1s", 680, 692, 1500, 0.01, 1.3, {{685.0, 1.6, 8000}}}, 1)}), {685.0, 1.6, 8000}, "LiF");
    if (wanted('j')) {   // Nb 4p, 0.15 of Nb 3d: two lines, the 1/2 broader, or one wide peak
        const auto nb = [](double charge) { return measured({"Nb 3d", 200, 216, 1200, 0.01, 1.3, {{207.4 + charge, 1.1, 14000, 2.75, 2.0 / 3}}}, 101); };
        const auto two = [](double split) { return std::vector<True>{{35.1, 2.0, 1400, 0, 0, Shape::Voigt, 0.7}, {35.1 + split, 2.4, 700, 0, 0, Shape::Voigt, 0.7}}; };
        struct { const char *name; std::vector<True> under; double off, charge = 0; } shapes[] = {
            {"j: Nb 4p under W 4f, two lines 1.8 eV apart", two(1.8), 0.05}, {"j: two lines 2.1 eV apart", two(2.1), 0.05}, {"j: one peak 4 eV wide", {{35.7, 4, 2100}}, 0.25},
            {"j: two lines, the sample charged by 3 eV", two(1.8), 0.05, 3}};
        for (auto &q : shapes) {
            q.under.push_back({35.8, 1.2, 3000, 2.18, 0.75});
            q.under.push_back({41.5, 2.2, 255, 0, 0, Shape::Voigt, 0.7});   // W 5p3/2
            for (True &t : q.under) t.centre += q.charge;
            const SampleFit f = run(q.name, {measured({"W 4f", 28, 46, 400, 0.01, 1.3, q.under}, 1), nb(q.charge)});
            const Fit &g = f.fits[0].fit;
            must(std::abs(g.total - 3000) < q.off * 3000 && std::abs(g.total - 3000) < 2 * g.totalErr, "area of W 4f", g.total);
            const Peak &k = *std::find_if(g.model.peaks.cbegin(), g.model.peaks.cend() - 1, [](const Peak &p) { return p.line == "Nb 4p"; });
            must(k.line == "Nb 4p" && k.under && std::abs(k.p[Area].value - 2100) < 3 * k.p[Area].err, "Nb 4p from Nb 3d", k.p[Area].value);
            if (q.under.size() == 4) must(std::abs(k.p[Centre].value - 35.1 - q.charge) < 0.3, "the position follows Nb 3d", k.p[Centre].value);
            const Param c = modelFromJson(toJson(g.model), nullptr).peaks[&k - g.model.peaks.constData()].p[Centre];
            must(std::abs(c.prior - (207.4 + q.charge - 171.7)) < 0.1 && c.priorErr == k.p[Centre].priorErr, "the saved model keeps the expected position", c.prior);
            must(says(f, "at the same energies has its area from Nb 3d"), "the text");
        }
    }
    if (wanted('w')) {   // W 5p3/2, 0.085 of W 4f, 5.7 eV above W 4f7/2 in the oxide and 5.5 eV in the metal
        const auto w = [](double oxide, double metal, double more = 0) {
            std::vector<True> t;
            if (oxide > 0) t.push_back({35.8, 1.1, oxide, 2.17, 0.75}), t.push_back({41.5, 2.2, 0.085 * oxide, 0, 0, Shape::Voigt, 0.7});
            if (metal > 0) t.push_back({31.4, 0.7, metal, 2.17, 0.75}), t.push_back({36.9, 1.7, 0.085 * metal, 0, 0, Shape::Voigt, 0.7});
            if (more > 0) t.push_back({38.5, 1.2, more, 2.17, 0.75});
            return t;
        };
        const auto scan = [&](const std::vector<True> &t, double end = 46) { return measured({"W 4f", 27, end, 400, 0.01, 1.3, t}, 1); };
        const auto five = [](const SampleFit &f) { QVector<Peak> v; for (const Peak &k : f.fits[0].fit.model.peaks) if (k.line == "W 5p") v << k; return v; };
        struct { const char *name; double oxide, metal, more; QVector<double> at; } mixed[] = {
            {"w: W oxide", 9000, 0, 0, {41.5}}, {"w: W metal", 0, 9000, 0, {36.9}}, {"w: W metal and oxide", 5000, 4000, 0, {36.9, 41.5}}, {"w: a third W species stays W", 6000, 0, 1500, {41.5}}};
        for (const auto &q : mixed) {
            const SampleFit f = run(q.name, {scan(w(q.oxide, q.metal, q.more))});
            const double all = q.oxide + q.metal + q.more;
            const Fit &g = f.fits[0].fit;
            must(std::abs(g.total - all) < 3 * g.totalErr && std::abs(g.total / all - 1) < 0.05, "area of W 4f, without W 5p", g.total);
            must(std::none_of(g.model.peaks.cbegin(), g.model.peaks.cend(), [](const Peak &k) { return k.line != "W 4f" && k.line != "W 5p"; }), "every peak is of W");
            const QVector<Peak> v = five(f);
            for (double be : q.at) must(std::any_of(v.cbegin(), v.cend(), [&](const Peak &k) { return std::abs(k.p[Centre].value - be) < 0.5; }), "W 5p3/2 at its energy", be);
            must(says(f, "W 5p₃/₂, not part of the W 4f area"), "the text");
        }
        const SampleFit little = run("w: metal with little oxide", {scan(w(900, 9000))}), cut = run("w: scan to 40 eV", {scan(w(9000, 0), 40)});
        double oxide = 0;   // W 5p3/2 of the metal lies between its two lines
        for (const Peak &k : little.fits[0].fit.model.peaks) if (k.line == "W 4f" && k.p[Centre].value > 34.5) oxide += k.p[Area].value;
        must(std::abs(oxide - 900) < 300, "W 5p3/2 of the metal is not oxide", oxide);
        must(five(cut).isEmpty() && std::abs(cut.fits[0].fit.total / 9000 - 1) < 0.05, "not in the scan, not in the model", cut.fits[0].fit.total);
        // the model of a sample with much W on one with little
        Sample s;
        s.regions << scan(w(1500, 0));
        const Model saved = modelFromJson(toJson(run("w: saved model", {scan(w(9000, 0))}).fits[0].fit.model), nullptr);
        const SampleFit f = fitSample(s, {{"W 4f", saved}});
        const QVector<Peak> v = five(f);
        must(std::abs(f.fits[0].fit.total / 1500 - 1) < 0.1, "area", f.fits[0].fit.total);
        must(v.size() == 1 && std::abs(v[0].p[Area].prior - 0.085 * 1500) < 20, "W 5p3/2 from W 4f of this sample", v.isEmpty() ? NAN : v[0].p[Area].prior);
    }
}
}  // namespace

void stopping() {   // a calculation the caller stops: soon over, and nothing half done in the result
    using Clock = std::chrono::steady_clock;
    auto since = [](Clock::time_point t) { return std::chrono::duration<double>(Clock::now() - t).count(); };
    std::mt19937 rng(7);
    const Region r = make("C 1s", 280, 296, {{284.4, 0.8, 30000}, {285.2, 1.2, 9000}, {286.5, 1.2, 5000}, {288.9, 1.2, 3000}}, 1500, 0.02, 1.3, rng);
    auto empty = [](const Fit &f) { return f.stopped && !f.ok && !f.problem.isEmpty() && f.model.peaks.isEmpty() && f.curves.isEmpty() && f.env.isEmpty(); };
    const Model m = model(r, {{284.4, 0.8, 30000}, {286.5, 1.2, 5000}}, false);
    std::atomic_bool stop{false};
    const Fit with = fitRegion(r, m, &stop), without = fitRegion(r, m);
    check(with.ok && !with.stopped && with.chi2 == without.chi2 && with.total == without.total, "a stop flag that is not set changes nothing");
    Sample s;
    s.name = "sample", s.regions << r << r;
    s.regions[1].name = "O 1s";
    stop = true;
    auto t = Clock::now();
    const Proposal p = propose(r, false, {}, &stop);
    check(empty(p.fit) && empty(fitRegion(r, m, &stop)) && p.tried.isEmpty() && p.notes.isEmpty(), "stopped before the start");
    const SampleFit none = fitSample(s, {}, true, QString(), &stop);
    check(none.stopped && none.data.isEmpty() && none.fits.isEmpty(), "a sample stopped before the start");
    check(since(t) < 0.5, "stopped before the start: at once", since(t));
    for (bool whole : {false, true}) {
        stop = false;
        Clock::time_point set;
        std::thread other([&] { std::this_thread::sleep_for(std::chrono::milliseconds(200)); set = Clock::now(); stop = true; });
        const bool ended = whole ? fitSample(s, {}, true, QString(), &stop).stopped : empty(propose(r, false, {}, &stop).fit);
        const auto back = Clock::now();
        other.join();
        const double late = std::chrono::duration<double>(back - set).count();
        std::printf("stopped by another thread: %s returns after %.3f s\n", whole ? "the sample" : "the proposal", late);
        check(ended && late >= 0 && late < 0.5, "stopped by another thread", late);
    }
}

// the same peaks have the same verdict, whether proposed or given (a saved fit, the peaks in the file, peaks set by the user)
void sameVerdict() {
    std::mt19937 g(5), h(11);
    const Region oxygen = make("O 1s", 526, 540, {{531.6, 1.7, 60000}}, 3000, 0.01, 1.3, g);
    const Region copper = make("Cu 2p", 925, 960, {{932.8, 1.8, 150000, 19.8, 0.5}, {935.2, 2.6, 100000, 19.8, 0.5}, {943, 5, 40000}}, 8000, 0.01, 1.3, g);
    const Region aluminium = make("Al 2p", 68, 86, {{74.5, 1.6, 9000, 0.44, 0.5}, {75.1, 1.9, 21000, 2.3, 0.5, Shape::Voigt, 0.7}, {77.4, 2.1, 14000, 2.3, 0.5, Shape::Voigt, 0.7}}, 2000, 0.01, 1.3, g);
    const Region wide = make("O 1s", 526, 540, {{531.6, 3.1, 60000}}, 3000, 0.01, 1.3, h);
    const Region tail = make("P 2p", 126, 144, {{133.5, 1.6, 9000, 0.87, 0.5}, {135.2, 1.6, 2500, 0.87, 0.5}}, 600, 0.01, 1.3, h);
    for (const QVector<Region> &rs : {QVector<Region>{aluminium, copper, oxygen}, QVector<Region>{wide, tail}}) {
        Sample s;
        s.name = "Example", s.regions = rs;
        const SampleFit a = fitSample(s);
        QMap<QString, Model> models;
        for (int i = 0; i < a.data.size(); ++i) if (a.fits[i].fit.ok) models[a.data[i].name] = modelFromJson(toJson(a.fits[i].fit.model), nullptr);
        const SampleFit b = fitSample(s, models, false);
        for (int i = 0; i < a.data.size(); ++i) {
            const Fit &x = a.fits[i].fit, &y = b.fits[i].fit;
            if (!x.ok) continue;
            const FitAnswers p = checked(a, i), q = checked(b, i);
            std::printf("%s: at.%% %.2f ± %.2f, %.2f to %.2f; given %.2f, %.2f to %.2f\n", qPrintable(a.data[i].name), x.at, x.atErr, x.atLow, x.atHigh, y.at, y.atLow, y.atHigh);
            check(y.ok && y.model.peaks.size() == x.model.peaks.size() && a.fits[i].totalOnly == b.fits[i].totalOnly && a.fits[i].doubt == b.fits[i].doubt, qPrintable("same marks: " + a.data[i].name));
            for (const auto &[u, v] : {std::pair(&p.fit, &q.fit), {&p.amounts, &q.amounts}, {&p.species, &q.species}}) {
                check(u->verdict == v->verdict && u->heading == v->heading, qPrintable("same verdict: " + a.data[i].name + " | " + u->heading + " | " + v->heading));
                if (u->text != v->text) std::printf("  proposed: %s\n  given:    %s\n", qPrintable(u->text), qPrintable(v->text));
            }
            for (int k = 0; y.ok && k < std::min(x.model.peaks.size(), y.model.peaks.size()); ++k) {
                const PeakText c = peakText(a, i, x, k), d = peakText(b, i, y, k);
                check(c.assignment == d.assignment && c.note == d.note, qPrintable("same peak: " + x.model.peaks[k].name + " | " + c.assignment + ", " + c.note + " | " + d.assignment + ", " + d.note));
            }
            if (std::isfinite(x.atLow)) check(x.atLow <= x.at + 1e-9 && x.at <= x.atHigh + 1e-9, "at.% within its range", x.at);
            // the same background under all lines is part of the range
            for (const QString &type : x.byBack.keys()) {
                double all = 0;
                for (const Proposal &o : a.fits) if (o.fit.ok && std::isfinite(o.fit.at)) all += o.fit.at * o.fit.byBack.value(type, o.fit.total) / o.fit.total;
                const double v = 100 * x.at * x.byBack[type] / x.total / all;
                if (std::isfinite(x.at)) check(v >= x.atLow - 1e-6 && v <= x.atHigh + 1e-6, qPrintable("range with one background under all lines: " + type), v);
            }
        }
    }
}

static void tables() {   // splittings and factors in use; a fit saved with an older splitting keeps it when opened
    const auto &d = doubletTable();
    check(d["P 2p"].split == 0.87 && d["Si 2p"].split == 0.63 && d["S 2p"].split == 1.16 && d["Mn 2p"].split == 11.8, "splittings of the Thermo pages", d["P 2p"].split);
    check(doubletAt("Mn 2p", 638.8).split == 11.2 && doubletAt("Mn 2p", 641.5).split == 11.8, "Mn 2p: metal 11.2, oxide 11.8", doubletAt("Mn 2p", 638.8).split);
    const auto &r = publishedRsf();
    check(r.value("Zn 2p") == 5.589 && r.value("Zr 3d") == 2.576 && r.value("Mo 3d") == 3.321, "Kratos Table 1: Zn 2p, Zr 3d, Mo 3d (whole doublets)", r.value("Zn 2p"));
    check(instrumentRsf().value("Zn 2p") == 5.589 && instrumentRsf().value("Zr 3d") == 2.576 && instrumentRsf().value("Mo 3d") == 3.321, "the instrument's table has them, too");
    std::mt19937 g(7);
    Sample s;
    s.name = "old";
    s.regions << make("P 2p", 128, 142, {{133.4, 1.3, 3000, 0.84, 0.5}}, 400, 0.02, 1.3, g);
    SampleFit f = fitSample(s);
    if (!check(f.fits.size() == 1 && f.fits[0].fit.ok && !f.fits[0].fit.model.peaks.isEmpty(), "P 2p fitted")) return;
    check(std::abs(f.fits[0].fit.model.peaks[0].split - 0.87) < 1e-9, "a new fit takes the splitting of the table", f.fits[0].fit.model.peaks[0].split);
    // the file as an older version wrote it: 0.84 eV
    QJsonObject o = QJsonDocument::fromJson(saveBytes({f})).object();
    QJsonArray samples = o["samples"].toArray();
    QJsonObject sm = samples[0].toObject();
    QJsonArray regions = sm["regions"].toArray();
    QJsonObject reg = regions[0].toObject();
    QJsonArray comps = reg["components"].toArray();
    QJsonObject c = comps[0].toObject();
    c["doublet"] = QJsonObject{{"distance", 0.84}, {"area_ratio", 0.5}};
    comps[0] = c, reg["components"] = comps, regions[0] = reg, sm["regions"] = regions, samples[0] = sm, o["samples"] = samples;
    QTemporaryDir dir;
    QFile out(dir.path() + "/old.json");
    if (!check(out.open(QIODevice::WriteOnly), "old fit written")) return;
    out.write(QJsonDocument(o).toJson()), out.close();
    QMap<QString, Model> models;
    QString e;
    check(loadModels(out.fileName(), &models, &e) && models.contains("P 2p") && !models["P 2p"].peaks.isEmpty() && models["P 2p"].peaks[0].split == 0.84, "opened: the model keeps 0.84 eV", models.value("P 2p").peaks.value(0).split);
    const SampleFit again = fitSample(s, models);   // fitted again with the saved model: its distance stays
    check(again.fits.size() == 1 && !again.fits[0].fit.model.peaks.isEmpty() && again.fits[0].fit.model.peaks[0].split == 0.84, "the saved model fitted again keeps 0.84 eV");
    QVector<Sample> opened;
    check(loadFits(out.fileName(), &opened, &e) && opened.size() == 1 && opened[0].regions.size() == 1, "opened for the checks", 0);
    Model held = modelFromJson(reg, &e);   // the curves of the opened fit, as loadFits makes them: every value held
    for (Peak &k : held.peaks) for (Param &q : k.p) q.fixed = true, q.tie.clear(), q.known = NAN;
    for (Param &q : held.back.p) q.fixed = true;
    const Fit shown = fitRegion(s.regions[0], held);
    check(shown.ok && !shown.model.peaks.isEmpty() && shown.model.peaks[0].split == 0.84, "the curves of the opened fit: 0.84 eV apart");
}

static void foreignRows(bool two) {   // the lines of other elements in the table: the at.% of their element, counted once
    QTemporaryDir dir;
    demo(dir.path().toUtf8().constData());
    int seen = 0, unknown = 0;
    for (const char *name : two ? std::vector<const char *>{"two models"} : std::vector<const char *>{"overlap", "graphite"}) {
        QStringList errors;
        QString e;
        const Sample s = loadSamples({dir.path() + "/Example " + name + ".json"}, &errors).value(0);
        if (check(!s.regions.isEmpty() || noise::other(), "the example is there"); s.regions.isEmpty()) continue;
        const SampleFit f = fitSample(s);
        double all = 0;   // over all tabs, the total rows of what is counted there
        for (int i = 0; i < f.data.size(); ++i) {
            const Fit &g = f.fits[i].fit;
            if (std::isfinite(g.at)) all += g.at;
            for (const Foreign &o : foreign(f, i, g)) {
                if (o.counted) all += o.at;
                double at = 0, share = 0;
                for (int k : o.peaks) at += o.atOf(g, k), share += o.share(g, k);
                check(std::abs(share - 1) < 1e-9 && std::abs(at - o.at) < 1e-9 && o.at > 0, "the peaks add up to the element", at);
                for (int j = 0; j < f.data.size(); ++j) if (f.data[j].name == o.from) check(o.at == f.fits[j].fit.at && o.atErr == f.fits[j].fit.atErr, "the number of the other tab", o.at), ++seen;
                if (o.line == "Cu 3p" && o.peaks.size() == 2) {
                    const PeakText a = peakText(f, i, g, o.peaks[0]), b = peakText(f, i, g, o.peaks[1]);
                    check(a.label == "Cu, lower energy" && b.label == "Cu, higher energy" && a.what.startsWith("State 1 of 2 of copper. Each state is a doublet"), "two states", 0);
                    check(o.atErrOf(g, o.peaks[0]) > 0 && o.atErrOf(g, o.peaks[0]) < o.at, "the \u00b1 of one state");
                    SampleFit alone = f;   // Cu 2p has no amount
                    for (int j = 0; j < f.data.size(); ++j) if (f.data[j].name == "Cu 2p") alone.fits[j].fit.at = NAN;
                    const auto x = foreign(alone, i, g).value(0);
                    check(!std::isfinite(x.at) && x.why == "Cu 2p gives no at.% in this sample. Cu amount not known.", "not known, and why"), ++unknown;
                }
                if (o.line == "K 2p") check(o.counted && peakText(f, i, g, o.peaks[0]).note == "not C", "K 2p is counted here"), ++seen;
            }
        }
        check(std::abs(all - 100) < 1e-6, "all tabs add up to 100 at.%", all);
        const QString t = table(f);
        check(!t.contains(QString::fromUtf8("\u2013")), "no dash in the copied table");
        if (name == std::string("overlap")) check(t.contains("\tCu total (from Cu 2p)\t") && t.contains("\tAl total\t") && t.contains("Cu, higher energy"), "the rows of the copied table");
        if (name == std::string("graphite")) check(t.contains("\tK total\t"), "K total");
        if (name != std::string("two models")) continue;
        // saved undecided, opened again: the same words about both models
        const QString path = dir.path() + "/undecided.json";
        QMap<QString, Model> models, others;
        check(save(path, {f}, &e) && loadModels(path, &models, &e, &others) && !others.isEmpty(), "saved with both models");
        const SampleFit h = fitSample(s, models, true, QString(), nullptr, nullptr, others);
        for (int i = 0; i < f.data.size(); ++i) {
            check(f.fits[i].undecided == h.fits[i].undecided, "undecided again", i);
            if (!f.fits[i].undecided || !h.fits[i].undecided) continue;
            const FitAnswers a = checked(otherModel(f, i), i), b = checked(otherModel(h, i), i);
            const FitAnswer *x[] = {&a.fit, &a.amounts, &a.species}, *y[] = {&b.fit, &b.amounts, &b.species};
            for (int q = 0; q < 3; ++q) {
                check(x[q]->heading == y[q]->heading && x[q]->remedy == y[q]->remedy && x[q]->text == y[q]->text, "the same about the other model", q);
                if (x[q]->text != y[q]->text || x[q]->heading != y[q]->heading) std::printf("  %s: %s\n  %s: %s\n", qPrintable(x[q]->heading), qPrintable(x[q]->text), qPrintable(y[q]->heading), qPrintable(y[q]->text));
            }
        }
    }
    check(two || (seen >= 2 && unknown == 1), "both cases were there", seen);
}
// an element measured with two lines is in the 100 at.% once; the factors of the second lines are the user's own (made up here)
// a range of the background so wide that there is no amount; a fit that misses; a scan that ends on the flank of the peak
void noAmount() {
    std::printf("No amount\n");
    std::mt19937 g(3);
    SampleFit f;
    Sample s;
    s.regions << make("O 1s", 526, 540, {{531.6, 1.7, 60000}}, 3000, 0.01, 1.3, g) << make("Cu 2p", 925, 960, {{932.8, 1.8, 150000, 19.8, 0.5}, {935.2, 2.6, 100000, 19.8, 0.5}}, 8000, 0.01, 1.3, g);
    Model m = modelFromJson(QJsonDocument::fromJson(R"({"region":"Cu 2p","range":[926,959],"components":[{"name":"Cu 2p 1","position":932.8,"fwhm":{"value":1.8,"min":0.8,"max":2},"m":0.3,"doublet":{"split":19.8,"ratio":0.5}}]})").object(), nullptr);
    f = fitSample(s, {{"Cu 2p", m}});
    Fit &x = f.fits[1].fit;
    check(x.misses(), "the fit misses", x.chi2r);
    FitAnswer a = checked(f, 1).amounts;
    check(a.verdict == Verdict::DoNotUse && a.heading == "Do not report", "a fit that misses its data gives no amount");
    const double off = 100 * std::max(x.totalOff(), x.totalErr / x.total);
    check(a.text.contains(QString::fromUtf8("Fit misses the data. Cu may be wrong by ")) && !a.text.contains("Cu here") && a.text.contains(" at.%.") && !a.text.contains(QString::fromUtf8("±")), "one number for the error", off);
    for (const QString &row : table(f).split('\n')) {   // peaks and total of the line that misses, and of one that does not
        const QStringList c = row.split('\t');
        if (c.size() < 12 || (c[0] != "Cu 2p" && c[0] != "O 1s")) continue;
        const bool total = c[1].isEmpty(), miss = c[0] == "Cu 2p";
        check((c[4].isEmpty() && c[6].isEmpty() && c[8].isEmpty()) == miss || (total && !miss), "± only where the fit describes the data");
        if (miss && total) { check(c[10] == texts::notReported(), "no number for an amount that is not to be reported"); continue; }
        check(c[10].isEmpty() == (miss && !total), "no at.% of a single peak where it does not");
        if (failures) std::printf("  %s\n", qPrintable(c.join('|')));
    }
    for (const double cu : {1., 0.004}) {   // the rest of the sample: changed by much Cu whose fit is bad, left alone by a trace
        Sample two;
        two.regions << make("O 1s", 526, 540, {{531.6, 1.7, 60000}}, 3000, 0.01, 1.3, g) << make("C 1s", 280, 294, {{284.8, 1.2, 40000}}, 1500, 0.01, 1.3, g)
                    << make("Cu 2p", 925, 960, {{932.8, 1.8, 150000 * cu, 19.8, 0.5}, {935.2, 2.6, 100000 * cu, 19.8, 0.5}}, 8000 * cu, 0.01, 1.3, g);
        const SampleFit t = fitSample(two, {{"Cu 2p", m}});
        const FitAnswer o = checked(t, 0).amounts;
        std::printf("Cu %.2f at.%%, lost %.2f: %s: %s\n   %s\n", t.fits[2].fit.at, lostBy(t, 2), qPrintable(o.heading), qPrintable(o.text), qPrintable(footer(t)));
        check(lostBy(t, 2) > 0.19 && (footer(t).contains("Cu not known") || footer(t).contains("Cu not to be reported")), "Cu is not to be reported", lostBy(t, 2));
        check((o.verdict == Verdict::Check && o.text.contains("Cu 2p is uncertain: O can be ") && o.link == "Cu 2p") == (cu == 1) && o.text.contains("uncertain") == (cu == 1), "the others are touched as far as Cu weighs");
        check(footer(t).contains("not to be reported") == (cu == 1), "and the line below the table says it");
        if (cu == 1) check(footer(t) == "Cu 2p fit misses the data: Cu not to be reported; check the others.", "the cause, the element, and what to do with the others");
    }
    for (const double end : {686., 696.}) {   // a scan that ends inside its peak: said in its own tab and in every other
        Sample three;
        three.regions << make("O 1s", 526, 540, {{531.6, 1.7, 60000}}, 3000, 0.01, 1.3, g) << make("C 1s", 280, 294, {{284.8, 1.2, 40000}}, 1500, 0.01, 1.3, g) << make("F 1s", 679, end, {{686, 1.8, 90000}}, 3000, 0.01, 1.3, g);
        const SampleFit t = fitSample(three);
        const FitAnswer own = checked(t, 2).amounts, o = checked(t, 0).amounts;
        std::printf("F 1s to %.0f eV: %s: %s | O: %s\n", end, qPrintable(own.heading), qPrintable(own.text), qPrintable(o.text));
        const bool cut = end < 690;
        check((own.verdict == Verdict::None && own.heading == "Not determined" && own.text.contains("no at.%")) == cut, "the line without an area says so among the amounts");
        check((o.verdict == Verdict::Check && o.text.contains("Without F, every at.% is too high")) == cut, "and the others say that it is missing");
    }
    check(std::abs(texts::atOff(50, 0.5) - 100. / 6) < 0.01 && texts::atOff(100, 0.5) == 0, "from the area to the at.%");
    check(texts::chiValue(23.456) == "23" && texts::chiValue(9.876) == "9.88", "decimals of the reduced chi-square");
    check(!x.misses() || x.chi2r < 10 || a.text.isEmpty() || !checked(f, 1).fit.text.contains(QString::number(x.chi2r, 'f', 2)), "none far from 1", x.chi2r);
    // the range
    Fit &o = f.fits[0].fit;
    o.atLow = 0.3 * o.at, o.atHigh = 0.95 * o.at;
    a = checked(f, 0).amounts;
    check(a.verdict == Verdict::DoNotUse && a.text.contains("mount not determined") && !a.text.contains("Report "), "a range over a factor of three is no result");
    o.atLow = 0.5 * o.at;
    check(!checked(f, 0).amounts.text.contains("mount not determined"), "a smaller one is a range");
    // the end of the scan
    for (bool low : {true, false}) {
        Sample q;
        q.regions << (low ? make("F 1s", 685.5, 696, {{685.4, 1.8, 12000}}, 2000, 0.01, 1.3, g) : make("F 1s", 675, 684.9, {{685.0, 1.8, 12000}}, 2000, 0.01, 1.3, g));
        const SampleFit h = fitSample(q);
        a = checked(h, 0).fit;
        check(!h.fits[0].fit.ok && a.text.contains(low ? "Scan ends at 685.5 eV, near the maximum. Low-energy side missing." : "Scan ends at 684.9 eV, near the maximum. High-energy side missing.") && a.remedy == (low ? "Measure to about 680 eV." : "Measure to about 690 eV."), "where the scan ends and how far to measure");
        if (a.remedy.isEmpty() || h.fits[0].fit.ok) std::printf("  %s\n", qPrintable(a.text));
    }
    Sample q;
    q.regions << make("F 1s", 675, 696, {}, 2000, 0, 1.3, g);
    a = checked(fitSample(q), 0).fit;
    check(!a.text.contains("maximum") && a.remedy.isEmpty(), "no peak: nothing about the end of the scan");
    q.regions = {make("F 1s", 686.6, 696, {{685.4, 1.8, 12000}}, 2000, 0.01, 1.3, g)};   // more than 1 eV before the maximum. that one was not seen
    a = checked(fitSample(q), 0).fit;
    check(a.text.contains("Scan ends at 686.6 eV, before the maximum"), qPrintable("far from the maximum. " + a.text));
    // the at.% of the other elements
    for (double lo : {680., 685.5, 700.}) {
        q.regions = {make("C 1s", 280, 294, {{284.8, 1.3, 9000}}, 600, 0.01, 1.3, g), make("O 1s", 526, 540, {{531.6, 1.7, 9000}}, 600, 0.01, 1.3, g), make("F 1s", lo < 700 ? lo : 680, 696, lo < 700 ? std::vector<True>{{685.4, 1.8, 12000}} : std::vector<True>{}, 2000, 0.01, 1.3, g)};
        const SampleFit h = fitSample(q);
        a = checked(h, 0).amounts;
        const bool says = a.text.contains("F 1s has a peak but no area. Without F, every at.% is too high.");
        check(says == (lo == 685.5) && (!says || (a.verdict == Verdict::Check && a.remedy == "F 1s: measure to about 680 eV." && a.link == "F 1s")), qPrintable("the others without F: " + a.text + " | " + a.remedy));
    }
}
// a peak added by the user where the data have none, and one where they have
void emptyPeak() {
    std::printf("A peak without area\n");
    int none = 0;
    for (int seed = 1; seed <= 12 && none < 3; ++seed)
        for (bool there : {false, true}) {
            std::mt19937 g(seed);
            Sample s;
            std::vector<True> c{{284.8, 1.3, 9000}, {286.3, 1.3, 2500}};
            if (there) c.push_back({289.4, 1.3, 1500});
            s.regions << make("C 1s", 280, 294, c, 600, 0.01, 1.3, g) << make("F 1s", 680, 696, {{687.9, 1.7, 5000}}, 400, 0.01, 1.3, g);
            const SampleFit was = fitSample(s);
            Model m = was.fits[0].fit.model;
            if (!there) {
                Peak k = m.peaks[0];
                k.name = "added", k.p[Centre] = Param::fix(289.4), k.p[Fwhm] = Param::fix(1.3),   // held: the noise gives it an area in half of the spectra; free, it finds some maximum of the noise in nearly all
                    k.p[Area] = Param::free(50, 0, INFINITY);
                m.peaks << k;
            }
            const SampleFit f = fitSample(s, {{"C 1s", m}});
            const FitAnswers a = checked(f, 0), b = checked(was, 0);
            const auto &ps = f.fits[0].fit.model.peaks;
            int e = 0;
            for (int i = 0; i < ps.size(); ++i) if (std::abs(ps[i].top - 289.4) < 0.4) e = i;
            const PeakText t = peakText(f, 0, f.fits[0].fit, e);
            const bool says = a.fit.remedy.contains("Remove peak ");
            if (there) { check(!noArea(ps[e]) && !says && t.assignment != texts::notDetected(), "a peak that is there"); continue; }
            check(says == noArea(ps[e]), "said when it has no area and only then");
            if (!noArea(ps[e])) continue;
            ++none;
            check(t.assignment == texts::notDetected() && t.note.startsWith(texts::noAreaShort()), "no name, no advice for measuring");
            check(a.fit.text.contains("Peak 3 (289.") && a.fit.remedy.startsWith("Remove peak 3.") && !a.fit.text.contains("limit"), "which peak");
            check(a.fit.verdict == b.fit.verdict && a.amounts.verdict == b.amounts.verdict && a.amounts.text == b.amounts.text, "the total and its verdict as without it");
            check(a.species.verdict == b.species.verdict && a.species.text == b.species.text, "the other peaks as without it");
            if (none == 1 || failures) std::printf("  %s | %s\n  %s | %s\n  %s\n  %s\n", qPrintable(a.fit.text), qPrintable(a.fit.remedy), qPrintable(a.amounts.text), qPrintable(b.amounts.text), qPrintable(a.species.text), qPrintable(b.species.text));
        }
    check(none > 1, "the case was there", none);
}
// what would tell the compounds of a peak apart: every line that is not measured, and none that is
void deciding() {
    std::printf("What would decide\n");
    for (int k = 0; k < 4; ++k) {   // bit 0: Al 2p measured, bit 1: P 2p
        std::mt19937 g(11);
        Sample s;
        s.regions << make("C 1s", 280, 294, {{284.8, 1.3, 9000}, {286.3, 1.3, 2500}}, 600, 0.01, 1.3, g) << make("F 1s", 680, 696, {{687.6, 1.7, 5000}}, 400, 0.01, 1.3, g);
        if (k & 1) s.regions << make("Al 2p", 68, 84, {}, 300, 0.01, 1.3, g);
        if (k & 2) s.regions << make("P 2p", 128, 144, {}, 300, 0.01, 1.3, g);
        const QStringList w = wouldDecide(fitSample(s), 1, QString::fromUtf8("AlF₃ or fluoropolymer or fluorophosphate"));
        std::printf("  %s\n", qPrintable(w.join(", ")));
        check(w.contains("Al 2p") == !(k & 1) && w.contains("P 2p") == !(k & 2), "Al 2p for the fluoride, P 2p for the fluorophosphate");
    }
}
// at.% of the sample, or of the elements measured only
void partOfSample() {
    std::printf("What the at.%% are of\n");
    for (int k = 0; k < 5; ++k) {   // O 1s: not measured; measured; not measured, a survey without O; a survey with O; a survey that ends before it
        std::mt19937 g(11);
        Sample s;
        s.regions << make("C 1s", 280, 294, {{284.8, 1.3, 9000}, {286.3, 1.3, 2500}}, 600, 0.01, 1.3, g) << make("F 1s", 680, 696, {{687.9, 1.7, 5000}}, 400, 0.01, 1.3, g);
        if (k == 1) s.regions << make("O 1s", 526, 540, {{532.4, 1.7, 4000}}, 600, 0.01, 1.3, g);
        if (k > 1) {
            std::vector<True> t{{285, 2.5, 230000}, {687.9, 2.8, 100000}};
            if (k == 3) t.push_back({532.4, 2.8, 20000});
            const Region w = make("C 1s", k == 4 ? 540 : 0, 1100, t, 600, 0, 20, g);
            for (int i = 0; i < w.be.size(); i += 5) s.survey << qMakePair(w.be[i], w.spec[i]);
        }
        const SampleFit f = fitSample(s);
        const FitAnswer a = checked(f, 0).amounts, b = checked(f, 1).amounts;
        const bool part = k != 1 && k != 2;
        if (k == 0 || failures) std::printf("  %d: %s | %s | %s\n  %s | %s\n", k, qPrintable(a.heading), qPrintable(a.text), qPrintable(a.remedy), qPrintable(b.text), qPrintable(b.remedy));
        check(partOnly(f) == (part ? "C, F" : ""), "what they are of");
        check(a.text.contains("at.% of C and F only: O 1s was not measured.") == part && a.remedy.startsWith("Measure O 1s, or report the ratio F/C = 0.1") == part && (b.remedy.contains("report the ratio F/C = 0.1")) == part, "said when it matters and only then");
        check(part ? a.verdict == Verdict::Check && a.heading == "Check first" : a.verdict == Verdict::Good || a.verdict == Verdict::Range, "the verdict");
        check(table(f).contains("\tat.% of C, F\t") == part, "the head of the copied table");
    }
}
// two models of F 1s: is the peak that only the larger one has detected?
void thirdPeak() {
    int open = 0, enough = 0, large = 0, little = 0, small1 = 0;
    for (bool apart : {false, true}) for (double size : apart ? std::vector<double>{78, 85, 92} : std::vector<double>{0}) for (int n = 1; n <= 14; ++n) {   // apart: beside the two others and not between them
        const int seed = size == 85 && n > 12 ? (n == 13 ? 304 : 821) : n;   // two of the rare spectra (one in some hundred) that leave it open
        std::mt19937 h(seed);
        const std::vector<Region> rs{make("F 1s", 680, 696, {{685.1, 1.6, 4500}, {apart ? 691.5 : 686.6, 1.5, size > 0 ? size : 260. + 20 * (seed % 8)}, {687.9, 1.7, 5000}}, 400, 0.01, 1.3, h), make("O 1s", 526, 540, {{531.6, 1.7, 8000}}, 500, 0.01, 1.3, h)};
        Sample s;
        for (const Region &r : rs) s.regions << r;
        const SampleFit f = fitSample(s);
        const Proposal &p = f.fits[0];
        if (!p.undecided && !p.suffices) continue;
        const bool two = p.fit.model.peaks.size() > p.other.model.peaks.size();
        const Fit &big = two ? p.fit : p.other, &small = two ? p.other : p.fit;
        const QVector<int> more = onlyIn(big, small);
        const FitAnswers a = checked(f, 0);
        const QString all = notes(f);
        std::printf("  third peak %.0f, seed %d: %s, %lld and %lld peaks, the additional one %.1f sigma; %s\n", size, seed, p.suffices ? "the smaller model" : "undecided", (long long)small.model.peaks.size(), (long long)big.model.peaks.size(),
                    more.isEmpty() ? NAN : big.model.peaks[more[0]].p[Area].value / big.model.peaks[more[0]].p[Area].err, qPrintable(a.fit.text));
        bool seen = more.isEmpty();
        for (int i : more) seen = seen || !notDetected(big.model.peaks[i]);
        check(p.undecided == seen, "undecided only when the additional peak is detected");
        check(p.undecided == (a.fit.verdict == Verdict::Undecided), "and the page says the same");
        if (p.suffices) {
            ++enough;
            check(!two && a.fit.verdict == Verdict::Good && all.contains("Third peak possible: 68") && all.contains(" eV, up to ") && !all.contains("both models") && !all.contains("two models"), "2 peaks suffice, the most the third can be, and no second model");
            check(big.model.peaks[more[0]].at + 3 * big.model.peaks[more[0]].atErr > (size > 0 ? size : 260) / 9900 * p.fit.at, "the peak that is there is below the upper limit", big.model.peaks[more[0]].at);
            double beside = 0;   // the most the third peak can be, as a part of the smaller peak it overlaps with
            const Peak &m = big.model.peaks[more[0]];
            for (const Peak &k : small.model.peaks) if (std::abs(k.top - m.top) < 0.5 * (k.topFwhm + m.topFwhm)) beside = std::max(beside, (m.p[Area].value + 3 * m.p[Area].err) / k.p[Area].value);
            check(a.species.remedy.contains("Report these ranges") == (beside > 0.2), "shares depend on a third peak that can be large", beside);
            ++(beside > 0.2 ? large : little);
        } else {
            ++open;
            const Peak &m = big.model.peaks[more.value(0)];
            const bool tiny = a.fit.text.contains(QRegularExpression("(Third peak|Peak 3) uncertain: "));
            check(tiny ? m.p[Area].value < 0.051 * big.total && a.species.remedy.contains(" only.") : a.species.remedy.contains("Report the shares of both models"), "a tiny peak is not reported, a larger one leaves two models", m.p[Area].value / big.total);
            small1 += tiny;
        }
        if (more.size() == 1) {   // the same number for the same peak in both, the additional one last
            check(numberOf(big, more[0]) == big.model.peaks.size(), "the additional peak has the last number", numberOf(big, more[0]));
            for (int i = 0; i < small.model.peaks.size(); ++i) check(std::abs(small.model.peaks[i].top - big.model.peaks[byEnergy(big)[numberOf(small, i) - 1]].top) < 0.5 * small.model.peaks[i].topFwhm, "the same number in both models", i);
        }
    }
    std::printf("open %d (tiny %d), enough %d (the third can be large %d, little %d)\n", open, small1, enough, large, little);
    check(open > 0 && enough > 0 && large > 0 && small1 > 0, "both cases", open);
}
// what the page says about names, limits and ranges, each in both directions
void readers() {
    for (const double err : {20., 60.}) {   // the same with numbers of our own: at most 110 or 230 beside two peaks of 1000 and 900
        Proposal p;
        const auto fit = [](const QVector<QPair<double, QPair<double, double>>> &ps) {
            Fit x;
            x.ok = true, x.chi2r = 1, x.areaCov = {{1}}, x.backShift = 0;
            double sum = 0;
            for (const auto &[be, a] : ps) { Peak k; k.name = QString::number(be), k.line = "F 1s", k.top = be, k.topFwhm = 1.6, k.p[Area].value = a.first, k.p[Area].err = a.second, x.model.peaks << k, sum += a.first; }
            x.total = sum, x.totalErr = 20;
            return x;
        };
        p.fit = fit({{685.1, {1000, 20}}, {687.9, {900, 20}}}), p.other = fit({{685.1, {980, 20}}, {687.9, {870, 20}}, {686.5, {50, err}}}), p.suffices = p.decided = true;
        check(notes("F 1s", p).join(" ").contains("hares depend on a third peak at 686.5 eV") == (err > 50), "said only when it could be more than a fifth of its neighbour", err);
    }
    std::mt19937 g(9);
    const Region o = make("O 1s", 526, 540, {{531.6, 1.7, 20000}}, 1000, 0.01, 1.3, g), f1 = make("F 1s", 680, 696, {{687.7, 1.8, 40000}}, 900, 0.01, 1.3, g);
    for (const bool cf2 : {true, false}) {   // fluoropolymer in F 1s: the program looks into C 1s itself
        std::vector<True> c{{284.8, 1.2, 20000}};
        if (cf2) c.push_back({286.2, 1.3, 5000}), c.push_back({290.6, 1.3, 5000});
        Sample s;
        s.regions << make("C 1s", 279, 296, c, 700, 0.01, 1.3, g) << f1 << o;
        const SampleFit f = fitSample(s);
        const FitAnswer a = checked(f, 1).species;
        std::printf("CF2 %d: %s: %s -> %s\n", cf2, qPrintable(a.heading), qPrintable(a.text), qPrintable(a.remedy));
        if (f.fits[1].fit.model.peaks[0].suggestion.contains("fluoropolymer")) check(a.text.contains("C 1s has a peak at 290.") == cf2 && a.text.contains(QString::fromUtf8("No CF₂ in C 1s")) == !cf2, "CF2 seen or not seen in C 1s");
        else check(!cf2, "fluoropolymer is a name when its CF2 is there");
        check(f.fits[1].fit.model.peaks[0].suggestion.contains("fluoropolymer") == cf2 && peakText(f, 1, f.fits[1].fit, 0).assignment.contains("fluoropolymer") == cf2, "fluoropolymer leaves the names when C 1s has no CF2");
        check(a.text.contains("fluoropolymer at most 1 % of peak 1.") == !cf2, "and the text draws the conclusion");
        check((a.verdict == Verdict::Several) == f.fits[1].fit.model.peaks[0].suggestion.contains(" or ") && (a.heading == "Can be named with the alternatives given") == (a.verdict == Verdict::Several), "several names, and the heading says so");
        check(!a.text.contains("other compounds"), "the names are written out");
    }
    for (const double at : {933.6, 932.5}) for (const double sat : {942., 948.}) {   // a satellite is named as one, and only where Cu(II) has it
        Sample s;
        s.regions << make("Cu 2p", 925, 953, {{at, 2, 60000}, {sat, 2.5, 15000}}, 3000, 0.01, 1.3, g) << make("C 1s", 279, 296, {{284.8, 1.2, 20000}}, 700, 0.01, 1.3, g) << o;
        const SampleFit f = fitSample(s, {{"Cu 2p", modelFromJson(QJsonDocument::fromJson(QStringLiteral(R"({"region":"Cu 2p","range":[927,951],"components":[{"name":"a","line":"Cu 2p","position":%1,"fwhm":2,"m":0.3},{"name":"b","line":"Cu 2p","position":%2,"fwhm":2.5,"m":0.3}]})").arg(at).arg(sat).toUtf8()).object(), nullptr)}});
        const Fit &c = f.fits[0].fit;
        if (!c.ok || c.model.peaks.size() != 2) { check(false, "a fit of Cu 2p"); continue; }
        const PeakText t = peakText(f, 0, c, 1);
        std::printf("Cu 2p %.1f and %.0f: %s | %s\n", at, sat, qPrintable(t.assignment), qPrintable(t.note));
        check((t.assignment == "satellite") == (sat < 945) && std::isfinite(c.model.peaks[1].at), "the satellite, still counted as Cu");
        check((t.note == "strong ones show Cu(II)") == (sat < 945 && at < 933) && (t.note == "mostly Cu(II)") == (sat < 945 && at >= 933), "and whether the main peak agrees");
    }
    for (const double part : {0.3, 0.05}) {   // the ambiguity of a small peak has no weight
        Proposal p;
        Note n = texts::severalNames("F 1s", {1}, {"LiF or NaF"}, {});
        check(texts::written("A or B or C") == "A, B or C" && !n.several, "names in a sentence");
        n.several = part >= 0.1;
        SampleFit f;
        Region r;
        r.name = "F 1s", r.be = {684, 685, 686}, r.spec = {1, 1, 1};
        Peak k;
        k.name = "F 1s 1", k.line = "F 1s", k.top = 685, k.topFwhm = 1.6, k.p[Area].value = 1000, k.suggestion = "LiF or NaF";
        p.fit.ok = true, p.fit.model.peaks << k, p.fit.areaCov = {{100}}, p.fit.chi2r = 1, p.fit.total = 1000, p.fit.totalErr = 10, p.fit.backShift = 0, p.notes << n;
        f.data << r, f.fits << p;
        check(checked(f, 0).species.heading == (part >= 0.1 ? "Can be named with the alternatives given" : "Names possible"), "yellow only where it has weight");
    }
}
// Al 2p with Cu 3p beneath: the misfit of Cu 2p goes into the ± of Al
void derived() {
    double good = NAN;
    for (bool much : {false, true}) for (bool misfit : {false, true}) {
        std::mt19937 g(5);
        const double al = much ? 90000 : 9000;
        std::vector<True> cu{{932.8, 1.8, 150000, 19.8, 0.5}, {935.2, 2.6, 100000, 19.8, 0.5}};
        if (misfit) cu.insert(cu.end(), {{938.6, 1.2, 14000}, {941, 2, 30000}, {944, 2.4, 40000}, {948.5, 1.1, 9000}});
        Sample s;
        s.regions << make("Al 2p", 68, 86, {{74.5, 1.6, al, 0.44, 0.5}, {75.1, 1.9, 21000, 2.3, 0.5, Shape::Voigt, 0.7}, {77.4, 2.1, 14000, 2.3, 0.5, Shape::Voigt, 0.7}}, 2000, 0.01, 1.3, g)
                  << make("Cu 2p", 925, 960, cu, 8000, 0.01, 1.3, g) << make("O 1s", 526, 540, {{531.6, 1.7, 60000}}, 3000, 0.01, 1.3, g);
        const SampleFit f = fitSample(s);
        const Fit &x = f.fits[0].fit;
        const FitAnswer a = checked(f, 0).amounts;
        const bool bad = !expected(f, 0).isEmpty() && expected(f, 0)[0].misses;
        std::printf("Al %.0f, Cu 2p %s (off %.3f, area %.0f +- %.0f): Al %.1f +- %.1f at.%%, %s: %s\n", al, bad ? "misses" : "fits", f.fits[1].fit.totalOff(), x.total, x.totalErr, x.at, x.atErr, qPrintable(a.heading), qPrintable(a.text));
        check(bad == misfit, "Cu 2p misses its data");
        if (bad) check(x.atErr / 100 > 0.99 * x.at / 100 * f.fits[1].fit.at / 100 * f.fits[1].fit.totalOff(), "what Cu may be wrong by is in the ± of Al", x.atErr);
        check((a.verdict == Verdict::DoNotUse) == (bad && x.atErr > 0.2 * x.at) && a.text.contains("may be wrong by ") == (a.verdict == Verdict::DoNotUse), "not reported when more than a fifth may be wrong");
        check(a.verdict != Verdict::DoNotUse || (!a.text.contains("of the signal") && a.remedy.contains("Improve the fit of Cu 2p first.")), "one cause, one advice");
        // whether little Al (a fifth of the signal) is lost depends on its ±, checked above; the ± must reach the amount found beside a good fit of Cu 2p, and much Al is never lost
        if (!bad) good = x.at;
        else check((!much || a.verdict == Verdict::Check) && std::abs(x.at - good) < 3 * x.atErr, "the ± covers what the misfit of Cu 2p does to Al, and much Al is not lost", (x.at - good) / x.atErr);
        for (const Foreign &o : foreign(f, 0, x)) if (o.peaks.size() > 1) for (int k : o.peaks) {
            check(std::isfinite(o.atOf(x, k)) == !bad, "at.% of the states only with a good Cu 2p fit");
            const PeakText t = peakText(f, 0, x, k);
            std::printf("  %s | %s\n", qPrintable(t.note), qPrintable(t.tip));
            if (!bad) check((t.note.startsWith("state: see Cu 2p") && t.tip.contains("the split between the states is fitted here")) || t.note.contains("the split differs"), "where total and split come from");
        }
    }
}
void twice() {
    std::printf("An element measured with two lines\n");
    const QMap<QString, double> was = rsf();
    rsf()["K 2s"] = 0.8, rsf()["Al 2s"] = 0.25, rsf()["Cu 3p"] = 0.4;
    std::mt19937 g(7);
    const auto at = [](const char *line, double percent) { return 4000 * percent * rsf()[line]; };
    // expect: element, its at.%, the line it is counted with
    struct Want { const char *el; double at; const char *line; };
    const auto run = [&](const char *what, const std::vector<Region> &rs, const std::vector<Want> &want) {
        Sample s;
        for (const Region &r : rs) s.regions << r;
        const SampleFit f = fitSample(s);
        double sum = 0;
        QMap<QString, double> got;
        QMap<QString, QSet<QString>> with;
        for (const Proposal &p : f.fits) for (const Peak &k : p.fit.model.peaks) if (std::isfinite(k.at)) sum += k.at, got[texts::element(k.line)] += k.at, with[texts::element(k.line)] << k.line;
        std::printf(" %s\n", what);
        check(std::abs(sum - 100) < 1e-6, "the at.% add up to 100", sum);
        const QString t = table(f);
        for (const Want &w : want) {
            check(with[w.el] == QSet<QString>{w.line}, "counted with one line only", with[w.el].size());
            check(std::abs(got[w.el] / w.at - 1) < 0.08, w.el, got[w.el]);
            for (int i = 0; i < f.data.size(); ++i) {
                if (texts::element(f.data[i].name) != w.el || f.data[i].name == w.line) continue;
                const Fit &x = f.fits[i].fit;
                check(x.ok && !std::isfinite(x.at) && x.countedWith == w.line && std::abs(x.withAt - got[w.el]) < 1e-6, "the other line shows the same amount and which line it is counted with", x.withAt);
                check(t.contains(QStringLiteral("%1 total (from %2)").arg(w.el, w.line)) && t.contains(texts::countedWith(w.line)), "so does the table");
                check(checked(f, i).amounts.text.contains(QStringLiteral("counted with %1").arg(w.line)), "and the answer");
            }
        }
    };
    const auto c = [&](double k) { return make("C 1s", 280, 299, {{284.8, 1.3, at("C 1s", 60)}, {293.3, 1.3, at("K 2p", k), 2.8, 0.5}}, 900, 0.01, 1.3, g); };
    const Region o = make("O 1s", 526, 540, {{531.6, 1.7, at("O 1s", 30)}}, 1500, 0.01, 1.3, g), ks = make("K 2s", 370, 386, {{377.6, 2.2, at("K 2s", 10)}}, 900, 0.01, 1.3, g);
    run("K 2p in a scan of its own and K 2s", {make("C 1s", 280, 291, {{284.8, 1.3, at("C 1s", 60)}}, 900, 0.01, 1.3, g), o, make("K 2p", 288, 302, {{293.3, 1.3, at("K 2p", 10), 2.8, 0.5}}, 900, 0.01, 1.3, g), ks}, {{"K", 10, "K 2p"}, {"C", 60, "C 1s"}, {"O", 30, "O 1s"}});
    run("K 2p in the C 1s scan and K 2s", {c(10), o, ks}, {{"K", 10, "K 2s"}, {"C", 60, "C 1s"}});
    const auto al = [&](const char *line, double be, double w, double split) { return make(line, be - 8, be + 8, {{be, w, at(line, 40), split, split > 0 ? 0.5 : 0}}, 300, 0.01, 1.3, g); };
    const Region o6 = make("O 1s", 526, 540, {{531.6, 1.7, at("O 1s", 60)}}, 1500, 0.01, 1.3, g);
    run("Al 2p and Al 2s", {al("Al 2p", 74.5, 1.6, 0.44), al("Al 2s", 119.3, 2, 0), o6}, {{"Al", 40, "Al 2s"}, {"O", 60, "O 1s"}});
    run("Cu 2p and Cu 3p", {make("Cu 2p", 925, 960, {{932.7, 1.4, at("Cu 2p", 40), 19.8, 0.5}}, 4000, 0.01, 1.3, g), make("Cu 3p", 66, 88, {{75.1, 2.4, at("Cu 3p", 40), 2.3, 0.5, Shape::Voigt, 0.7}}, 600, 0.01, 1.3, g), o6}, {{"Cu", 40, "Cu 2p"}, {"O", 60, "O 1s"}});
    // without a factor of the second line nothing changes: no amount from it
    rsf() = was;
    run("K 2p in the C 1s scan, K 2s without a factor", {c(10), o, ks}, {{"K", 10, "K 2p"}, {"C", 60, "C 1s"}});
}
// Quantify and the Fit page: the same areas and factors give the same counted lines and the same at.%
void bothPages(int n, unsigned seed, bool proposed) {
    std::printf("The same sample on both pages\n");
    const QMap<QString, double> was = rsf();
    std::mt19937 g(seed);
    const auto u = [&](double a, double b) { return noise::uniform(g, a, b); };
    struct L { const char *line; double be, w, split, f; };
    const std::vector<std::pair<L, L>> pairs{{{"K 2p", 293.3, 1.3, 2.8, 0}, {"K 2s", 377.6, 2.2, 0, 0.8}}, {{"Al 2p", 74.5, 1.6, 0.44, 0}, {"Al 2s", 119.3, 2, 0, 0.25}}, {{"Cu 2p", 932.7, 1.4, 19.8, 0}, {"Cu 3p", 75.1, 2.4, 2.3, 0.4}},
                                           {{"Si 2p", 99.6, 1.2, 0.6, 0}, {"Si 2s", 150.6, 2, 0, 0.3}}, {{"P 2p", 133.5, 1.5, 0.87, 0}, {"P 2s", 191, 2.2, 0, 0.35}}};
    int lines = 0, two = 0;
    for (int i = 0; i < n; ++i) {
        rsf() = was;
        Sample s;
        s.name = QStringLiteral("sample %1").arg(i + 1);
        QMap<QString, Model> models;
        const double scale = std::pow(10, u(2.5, 4.3));
        const auto scan = [&](const L &l, double percent, const std::vector<True> &more = {}) {
            std::vector<True> t{{l.be, l.w, scale * percent * rsf()[l.line], l.split, l.split > 0 ? 0.5 : 0}};
            t.insert(t.end(), more.begin(), more.end());
            const Region r = make(l.line, l.be - 8, l.be + l.split + 8, t, u(200, 3000), 0.01, 1.3, g);
            s.regions << r;
            models[r.name] = model(r, {t[0]}, false);
        };
        scan({"C 1s", 284.8, 1.3, 0, 0}, u(20, 60)), scan({"O 1s", 531.6, 1.7, 0, 0}, u(10, 40));
        const int a = int(u(0, 5)), b = (a + 1 + int(u(0, 4))) % 5;
        for (int k : {a, b}) {
            const double x = std::pow(10, u(-0.7, 1.4));
            const L &p = pairs[k].first, &q = pairs[k].second;
            rsf()[q.line] = q.f;
            std::vector<True> hidden;   // now and then another line that the model does not hold: the fit misses its data
            if (u(0, 1) < 0.15) hidden = {{p.be - 3.5, 1.2, scale * x * rsf()[p.line] * 0.4}};
            scan(p, x, hidden), scan(q, x * u(0.7, 1.4));
        }
        const SampleFit f = proposed ? fitSample(s) : fitSample(s, models);
        Sample t = toSample(f);
        checkSample(&t);   // as the window does on opening
        auto counted = countedLines(t);
        const auto at = quantify(lineAreas(t), sampleFactors(t), counted);
        QMap<QString, double> page;
        QMap<QString, QString> with;
        for (const Proposal &p : f.fits) for (const Peak &k : p.fit.model.peaks) if (std::isfinite(k.at)) page[k.line] += k.at, with[texts::element(k.line)] = k.line;
        bool same = true;
        for (int j = 0; j < f.data.size(); ++j)   // near 3 sigma the two pages may judge "detected" differently: no comparison
            if (const Fit &x = f.fits[j].fit; !(x.total > 5 * x.totalErr)) counted.remove(texts::element(f.data[j].name)), with.remove(texts::element(f.data[j].name)), page.clear();
        for (auto w = with.cbegin(); w != with.cend(); ++w) {
            ++lines, two += counted.contains(w.key());
            if (counted.contains(w.key()) && counted[w.key()] != *w) {
                same = false;
                std::printf("  %s: Quantify %s, Fit %s\n", qPrintable(s.name), qPrintable(counted[w.key()]), qPrintable(*w));
                for (int j = 0; j < f.data.size(); ++j) if (texts::element(f.data[j].name) == w.key()) std::printf("    %s area %.0f +- %.0f, misses %d, chi2 %.2f, noise %.4f\n", qPrintable(f.data[j].name), f.fits[j].fit.total, f.fits[j].fit.totalErr, f.fits[j].fit.misses(), f.fits[j].fit.chi2r, lineNoise(t, f.data[j].name));
            }
        }
        check(same, "the same line counts");
        for (auto w = page.cbegin(); same && w != page.cend(); ++w) check(std::abs(*w - at.value(w.key(), NAN)) < 0.1, "the same at.%", *w - at.value(w.key(), NAN));
    }
    std::printf(" %d elements, %d of them with two lines\n", lines, two);
    // names as other programs write them
    rsf() = was, rsf()["K 2s"] = 0.8;
    for (const char *name : {"K 2p", "K2p", "K 2p3/2", "K2p3/2", "K 2p 3/2"}) {
        std::mt19937 h(5);
        Sample s;
        s.regions << make("C 1s", 280, 291, {{284.8, 1.3, 40000}}, 900, 0.01, 1.3, h) << make("K 2p", 288, 302, {{293.3, 1.3, 20000, 2.8, 0.5}}, 900, 0.01, 1.3, h) << make("K 2s", 370, 386, {{377.6, 2.2, 9000}}, 900, 0.01, 1.3, h);
        s.regions[1].name = QLatin1String(name);
        static double first = NAN;
        const SampleFit f = fitSample(s);
        if (std::isnan(first)) first = f.fits[1].fit.at;
        check(f.data[1].name == "K 2p" && std::abs(f.fits[1].fit.at - first) < 1e-9 && f.fits[2].fit.countedWith == "K 2p", name, f.fits[1].fit.at);
        check(fitSample(s, {}, true, QLatin1String(name)).data.size() == 1, "one scan by this name");
    }
    rsf() = was;
}
// the size of a misfit: below a fifth the amount can be reported with its error
void misfits() {
    std::printf("Misfit and amount\n");
    // the number is the larger one of misfit and change with other backgrounds: a fit that misses its data and says 7 % while another background changes it by 30 % would promise too much
    for (const auto &[off, shift] : {std::pair(0.07, 0.02), std::pair(0.30, 0.05), std::pair(0.07, 0.30)}) {
        SampleFit f;
        Region r;
        r.name = "Cu 2p", r.be = {930, 931, 932}, r.spec = {1, 1, 1};
        Proposal p;
        Peak k;
        k.name = "Cu 2p 1", k.line = "Cu 2p", k.top = 932.6, k.topFwhm = 1.6, k.p[Area].value = 1000;
        Fit &g = p.fit;
        g.ok = true, g.model.peaks << k, g.areaCov = {{100}}, g.chi2r = 10, g.deviation = 0.1, g.residual = off * 500, g.residualNoise = 1;
        g.total = 1000, g.totalErr = 10, g.at = 7.5, g.atErr = 0.1, g.low = 1000, g.high = 1000 * (1 + shift), g.atLow = 7.5, g.atHigh = 7.5 + texts::atOff(7.5, shift), g.backShift = 1000 * shift;
        f.data << r, f.fits << p;
        const FitAnswers a = checked(f, 0);
        const bool small = std::max(off, shift) < 0.2;
        check(a.amounts.verdict == (small ? Verdict::Check : Verdict::DoNotUse) && a.species.verdict == Verdict::DoNotUse && a.fit.verdict == Verdict::DoNotUse, "the verdict");
        check(a.amounts.text.contains(small ? "Cu may be wrong by 0.5 at.%." : "Cu may be wrong by 2.1 at.%.") && a.amounts.text.contains("Cu here: 7.5 at.%.") == small && !a.amounts.text.contains("±") && !a.amounts.text.contains("ther backgrounds"), "the number, no ± and no range");
        check(a.amounts.remedy == (small ? "Improve the fit, or report the amount with this error." : "Improve the fit first."), "what to do");
        if (failures) std::printf("  %s: %s -> %s\n", qPrintable(a.amounts.heading), qPrintable(a.amounts.text), qPrintable(a.amounts.remedy));
    }
}
// the background follows the data at the ends of the range, or the answer says that it does not
void leaving() {
    std::printf("The background at the ends of the range\n");
    std::mt19937 g(3);
    const Region r = make("O 1s", 525, 540, {{531.6, 1.7, 20000}}, 1500, 0.05, 1.3, g);   // a step of 1,000 cps
    for (const char *type : {"shirley", "none"}) {
        Model m;
        m.region = "O 1s", m.lo = 526, m.hi = 539, m.back.type = type;
        Peak k;
        k.name = k.line = "O 1s", k.p[Centre] = Param::free(531.6, 530, 533), k.p[Fwhm] = Param::free(1.6, 0.8, 3);
        m.peaks << k;
        Sample s;
        s.regions << r;
        const SampleFit f = fitSample(s, {{"O 1s", m}});
        const bool follows = type == std::string("shirley");
        check(f.fits[0].fit.ok && std::isfinite(f.fits[0].fit.leaves) != follows, type, f.fits[0].fit.leaves);
        check(checked(f, 0).fit.text.contains(QRegularExpression("Background off at 52[6-9] eV[.]")) != follows, "the answer says it");   // without a peak the data are flat here, 526 to 529 eV: the noise decides where they lie lowest
        if (failures) std::printf("  %s\n", qPrintable(checked(f, 0).fit.text));
    }
}
// the 3/2 and the 1/2 peak fitted as peaks of their own: one line, one total
void halves() {
    std::printf("A doublet fitted as two peaks\n");
    std::mt19937 g(5);
    const auto single = [](const char *name, const char *line, double be) {
        Peak k;
        k.name = name, k.line = line, k.p[Centre] = Param::free(be, be - 1, be + 1), k.p[Fwhm] = Param::free(1.5, 0.8, 3);
        return k;
    };
    for (bool half : {true, false}) {
        Sample s;
        s.name = "Halves";
        s.regions << make("C 1s", 279, 302, {{284.8, 1.4, 12000}, {293, 1.4, half ? 9000. : 6000., half ? 2.8 : 0, half ? 0.5 : 0}}, 1500, 0.01, 1.3, g) << make("O 1s", 526, 540, {{531.6, 1.7, 15000}}, 1500, 0.01, 1.3, g)
                  << make("K 2s", 370, 390, {{378, 2.5, 4000}}, 1500, 0.01, 1.3, g);
        Model m;
        m.region = "C 1s", m.lo = 280, m.hi = 301;
        m.peaks << single("C 1s 1", "C 1s", 284.8) << single("K 2p", "K 2p", 293);
        if (half) m.peaks << single("K 2p 1/2", "K 2p 1/2", 295.8);
        const SampleFit f = fitSample(s, {{"C 1s", m}});
        const Fit &c = f.fits[0].fit;
        double k = 0;
        int n = 0;
        for (const Peak &p : c.model.peaks) if (texts::element(p.line) == "K") k += p.p[Area].value, ++n, check(p.line == "K 2p" && std::isfinite(p.at), "each peak of K is K 2p and has an amount");
        check(c.ok && n == (half ? 2 : 1), "peaks of K", n);
        check(std::abs(k / (half ? 9000 : 6000) - 1) < 0.08, "the area of K", k);
        const auto rows = foreign(f, 0, c);
        check(rows.size() == 1 && rows[0].line == "K 2p" && std::isfinite(rows[0].at), "one total for K", rows.size());
        check(table(f).count("C 1s\t\tK total") == 1 && !notes(f).contains("K 2p 1/2"), "nothing twice in the table");
        if (failures) std::printf("%s\n%s\n", qPrintable(table(f)), qPrintable(notes(f)));
    }
    for (const char *line : {"Cu 2p", "Al 2p"}) {
        Model m;
        m.region = line, m.lo = 1, m.hi = 2;
        const QByteArray half = QByteArray(line) + " 1/2";
        m.peaks << single(line, line, 1.5) << single(half, half, 1.6) << single("Ni 3p 1/2", "Ni 3p 1/2", 1.7);
        const Model b = modelFromJson(toJson(m), nullptr);
        check(b.peaks.size() == 3 && b.peaks[1].line == line && b.peaks[2].line == "Ni 3p 1/2", "the 1/2 peak of the line itself, and that of another element");
    }
}
// counts that rise at the end of the scan
void scanEnds() {
    std::printf("The end of the scan\n");
    std::mt19937 g(9);
    for (int what : {0, 1, 2, 3}) {   // Another line begins; the scan ends at the maximum of this one; this line and another one behind it
        Sample s;
        std::vector<True> t;
        if (what == 3) t.push_back({222, 14, 400000});   // so wide that it reaches into the range of this line
        if (what == 0 || what == 2) t.push_back({220, 6, 90000});
        if (what == 1) t.push_back({210.2, 2.0, 30000});
        if (what == 2) t.push_back({207.2, 1.3, 20000, 2.72, 0.667});
        s.regions << make("Nb 3d", 195, what == 1 ? 210 : 216.5, t, 2000, 0.0, 1.3, g);
        const SampleFit f = fitSample(s);
        const FitAnswer a = checked(f, 0).fit;
        std::printf("  %s -> %s\n", qPrintable(a.text), qPrintable(a.remedy));
        const bool other = a.text.contains("Another line begins at the end of the scan.");
        check(other == (what == 0 || what == 3) || what == 2, "Another line begins");
        check(a.text.contains("the maximum") == (what == 1), "the scan ends near the maximum");
        if (what == 0) check(a.text.contains("not seen. Area below") && f.fits[0].limit < 2000, "the limit", f.fits[0].limit);
        if (what == 2) check(!a.text.contains("not seen"), "a line that is there");
    }
}
// the user takes the other model of an undecided line: the same numbers there, in the file and in the file opened again
void chosenSaved() {
    std::printf("The other model chosen, saved, opened, saved\n");
    const auto lines = [](const SampleFit &f) {   // every number of the table
        QMap<QString, QPair<double, double>> x;
        for (int i = 0; i < f.fits.size(); ++i) {
            const Fit &g = f.fits[i].fit;
            x[f.data[i].name + " area"] = {g.total, g.totalErr}, x[f.data[i].name + " at"] = {g.at, g.atErr};
            for (int j = 0; j < g.model.peaks.size(); ++j) x[QStringLiteral("%1 peak %2").arg(f.data[i].name).arg(numberOf(g, j))] = {g.model.peaks[j].at, g.model.peaks[j].atErr};
        }
        return x;
    };
    int cases = 0;
    for (int seed : {304, 821}) {   // one such spectrum in some hundred is undecided; the spectra are the same on every computer
        std::mt19937 h(seed);
        Sample s;
        s.regions << make("F 1s", 680, 696, {{685.1, 1.6, 4500}, {687.9, 1.7, 5000}, {691.5, 1.5, 85}}, 400, 0.01, 1.3, h) << make("O 1s", 526, 540, {{531.6, 1.7, 2000}}, 500, 0.01, 1.3, h);
        SampleFit f = fitSample(s);
        if (!f.fits[0].undecided) continue;
        ++cases;
        const SampleFit taken = otherModel(f, 0);
        const auto names = [](const Fit &x) { QStringList l; for (int j : byEnergy(x)) l << x.model.peaks[j].line + ": " + x.model.peaks[j].suggestion; return l; };
        double sum = 0;
        for (const Proposal &p : taken.fits) sum += p.fit.at;
        check(std::abs(sum - 100) < 1e-6, "the at.% with the other model add up to 100", sum);
        f.fits[0].chosen = true;
        QTemporaryDir dir;
        QJsonObject before;
        for (int round = 0; round < 2; ++round) {
            const QString path = dir.path() + QStringLiteral("/%1.json").arg(round);
            QString e;
            check(save(path, {f}, &e), "saved", round);
            QFile file(path);
            check(file.open(QIODevice::ReadOnly), "opened", round);
            const QJsonObject r = QJsonDocument::fromJson(file.readAll()).object()["samples"].toArray()[0].toObject()["regions"].toArray()[0].toObject(), res = r["result"].toObject();
            const Fit &w = taken.fits[0].fit;
            check(res["components"].toArray().size() == w.model.peaks.size() && r["curves"].toObject()["components"].toArray().size() == w.model.peaks.size(), "result and curves are of the model chosen", res["components"].toArray().size());
            check(std::abs(res["at_percent_of_line"].toDouble() - w.at) < 0.01, "its at.% in the file", res["at_percent_of_line"].toDouble() - w.at);
            if (round) check(res["answers"].toObject()["amounts"] == before["answers"].toObject()["amounts"] && res["answers"].toObject()["fit"] == before["answers"].toObject()["fit"], "the same answers in the second file");
            before = res;
            QMap<QString, Model> models, others;
            check(loadModels(path, &models, &e, &others) && models["F 1s"].peaks.size() == w.model.peaks.size(), "the model chosen is the first one", round);
            QStringList errors;
            f = fitSample(loadSamples({path}, &errors).value(0), models, true, QString(), nullptr, nullptr, others);
            for (const auto &[x, y] : {std::pair(names(taken.fits[0].fit), names(f.fits[0].fit)), std::pair(names(taken.fits[0].other), names(f.fits[0].other))})
                if (check(x == y, "the peaks of both models have the names they had", round); x != y) std::printf("  %s\n  %s\n", qPrintable(x.join(" | ")), qPrintable(y.join(" | ")));
            const auto a = lines(taken), b = lines(f);
            check(a.keys() == b.keys(), "the same lines and peaks", round);
            for (auto i = a.cbegin(); i != a.cend(); ++i) if (std::isfinite(i->first)) {
                if (check(std::isfinite(i->second) == std::isfinite(b[i.key()].second), qPrintable(i.key() + ": ± in one of them only")); !std::isfinite(i->second)) { check(std::abs(i->first - b[i.key()].first) < 1e-4 * std::abs(i->first), qPrintable(i.key() + " as chosen, without ±")); continue; }
                const double tol = 0.02 * i->second;
                check(std::abs(i->first - b[i.key()].first) < tol && std::abs(b[i.key()].second - i->second) < tol, qPrintable(i.key() + " as chosen"), b[i.key()].first - i->first);
            }
        }
    }
    check(cases > 0 || noise::other(), "an undecided sample", cases);
}
// A proposal saved and opened again: the same numbers, texts and verdicts; the same after the other model is chosen; an edited line loses what the choice of the model added; a file without it opens
void openedAgain(int from, int to) {
    std::printf("Proposals saved and opened again\n");
    int lines = 0, wider = 0, models2 = 0, texts = 0;
    double worst = 0;
    const auto reopen = [](const SampleFit &f, bool old = false, const QString &edit = QString()) {
        QTemporaryDir dir;
        const QString path = dir.path() + "/a.json";
        QString e;
        QStringList errors;
        check(save(path, {f}, &e), "saved");
        if (old) {
            QFile q(path);
            check(q.open(QIODevice::ReadOnly), "read");
            QJsonObject o = QJsonDocument::fromJson(q.readAll()).object(), s = o["samples"].toArray()[0].toObject();
            q.close();
            QJsonArray rs;
            for (const QJsonValue &v : s["regions"].toArray()) { QJsonObject r = v.toObject(), a = r["alternative"].toObject(); r.remove("choice_of_model"), a.remove("choice_of_model"); if (!a.isEmpty()) r["alternative"] = a; rs << r; }
            s["regions"] = rs, o["samples"] = QJsonArray{s};
            check(q.open(QIODevice::WriteOnly) && q.write(QJsonDocument(o).toJson()) > 0, "written");
            q.close();
        }
        QMap<QString, Model> models, others;
        check(loadModels(path, &models, &e, &others), "opened");
        if (!edit.isEmpty()) models[edit].choice = ChoiceSpread(), models[edit].peaks[0].p[Fwhm].fixed = true, others.remove(edit);   // as the window does
        return fitSample(loadSamples({path}, &errors).value(0), models, false, QString(), nullptr, nullptr, others);
    };
    const auto compare = [&](const SampleFit &a, const SampleFit &b, const char *what) {
        for (int i = 0; i < a.fits.size(); ++i) {
            const Fit &x = a.fits[i].fit, &y = b.fits.value(i).fit;
            if (!x.ok) continue;
            const QByteArray at = QStringLiteral("%1, %2 of sample %3").arg(what, a.data[i].name, a.sample).toUtf8();
            if (!check(y.ok && x.model.peaks.size() == y.model.peaks.size(), at.constData())) continue;
            ++lines;
            const auto near = [&](double p, double q, double e, const char *of) {
                if (std::isfinite(p) != std::isfinite(q)) { check(false, (at + ": in one of them only: " + of).constData()); return; }
                if (!std::isfinite(p) || !(e > 0)) return;
                worst = std::max(worst, std::abs(p - q) / e);
                check(std::abs(p - q) < 0.02 * e, (at + ": " + of).constData(), (q - p) / e);
            };
            near(x.total, y.total, x.totalErr, "area"), near(x.totalErr, y.totalErr, x.totalErr, "± of the area"), near(x.noiseErr, y.noiseErr, x.noiseErr, "± without the shape");
            near(x.at, y.at, x.atErr, "at.%"), near(x.atErr, y.atErr, x.atErr, "± of at.%");
            for (int j = 0; j < x.model.peaks.size(); ++j) for (int q : {Centre, Fwhm, Area}) {
                const Param &c = x.model.peaks[j].p[q], &d = y.model.peaks[j].p[q];
                near(c.value, d.value, c.err, "a peak"), near(c.err, d.err, c.err, "± of a peak");
            }
            const FitAnswers p = answers(a, i), q = answers(b, i);
            for (const auto &[g, h] : {std::pair(&p.fit, &q.fit), std::pair(&p.amounts, &q.amounts), std::pair(&p.species, &q.species)}) {
                ++texts;
                if (check(g->verdict == h->verdict && g->text == h->text && g->remedy == h->remedy, (at + ": the same answer").constData()); g->verdict != h->verdict || g->text != h->text || g->remedy != h->remedy)
                    std::printf("  %s | %s -> %s\n  %s | %s -> %s\n", qPrintable(g->heading), qPrintable(g->text), qPrintable(g->remedy), qPrintable(h->heading), qPrintable(h->text), qPrintable(h->remedy));
            }
        }
    };
    for (int n = from; n < to; ++n) {
        std::mt19937 h(unsigned(4000 + n));
        const double c = std::pow(10, noise::uniform(h, 2.6, 4.2)), d = noise::uniform(h, 0.9, 2.2);
        Sample s;
        s.name = QString::number(n);
        s.regions << make("O 1s", 526, 540, {{530.2, 1.4, c}, {530.2 + d, 1.7, 0.6 * c}}, 500, 0.01, 1.3, h)
                  << make("C 1s", 280, 294, {{284.8, 1.4, c}, {286.4, 1.5, 0.3 * c}, {288.6, 1.5, 0.15 * c}}, 300, 0.01, 1.3, h)
                  << make("F 1s", 680, 696, {{685.1, 1.6, c}, {685.1 + d, 1.7, c}, {691.5, 1.5, 0.02 * c}}, 400, 0.01, 1.3, h);
        if (n % 4 == 1) s.regions[1] = make("C 1s", 280, 294, {{284.4, 0.9, 4 * c, 0, 0, Shape::Tail, 0.3, 0.12}, {286.4, 1.5, 0.3 * c}}, 300, 0.01, 1.3, h);
        if (n % 4 == 2) s.regions << make("Cu 2p", 925, 945, {{932.6, 1.4, 3 * c}, {934.6, 2.4, 1.5 * c}}, 3000, 0.01, 1.3, h) << make("Al 2p", 68, 86, {{74.5, 1.6, c, 0.44, 0.5}, {75.1, 1.9, 0.45 * c, 2.3, 0.5, Shape::Voigt, 0.7}}, 700, 0.01, 1.3, h);
        if (n % 4 == 3) s.regions << make("Na 1s", 1066, 1078, {{1071.5, 1.6, 2 * c}}, 900, 0.01, 1.3, h);
        if (n % 5 == 4) s.regions[2] = make("F 1s", 680, 696, {{685.1, 1.6, 4500}, {687.9, 1.7, 5000}, {691.5, 1.5, 85}}, 400, 0.01, 1.3, h);
        if (n % 3) s.regions.removeAt(n % 3 - 1);   // time
        const SampleFit f = fitSample(s), again = reopen(f), old = reopen(f, true);
        compare(f, again, "opened");
        for (int i = 0; i < f.fits.size(); ++i) {
            if (!f.fits[i].fit.ok) continue;
            check(old.fits[i].fit.ok && old.fits[i].fit.totalErr <= again.fits[i].fit.totalErr * 1.0001, "a file without choice_of_model opens", i);
            wider += again.fits[i].fit.totalErr > 1.02 * old.fits[i].fit.totalErr;
            if (f.fits[i].undecided) {
                ++models2;
                SampleFit chosen = f;
                chosen.fits[i].chosen = true;
                compare(otherModel(f, i), reopen(chosen), "the other model");
            }
        }
        if (n % 3 == 0 && f.fits[0].fit.ok) {
            const SampleFit e = reopen(f, false, f.data[0].name);
            check(e.fits[0].fit.model.choice.area.isEmpty(), "an edited line has the ± of its own model only", n);
            compare(e, reopen(e), "edited");
        }
    }
    std::printf("  %d lines, %d answers, %d with a larger ± by the choice, %d with two models; largest difference %.4f of ±\n", lines, texts, wider, models2, worst);
    check(wider > (to - from) / 4, "spectra where the choice of the model counts", wider);
}
// Cu 3p in Al 2p has its area from Cu 2p: with the other model of Cu 2p the amounts of Al and Cu are at once those of the file saved with this choice and opened again
void restsOnChosen() {
    std::printf("A line that takes its area from the line with the other model\n");
    double moved = 0;
    const auto model = [](const char *json) { return modelFromJson(QJsonDocument::fromJson(json).object(), nullptr); };
    const Model al = model(R"({"region":"Al 2p","range":[68,86],"components":[{"name":"Al 2p 1","position":74.5,"fwhm":1.6,"m":0.3,"doublet":{"split":0.44,"ratio":0.5}},
        {"name":"Cu 3p 1","line":"Cu 3p","position":{"value":75.1,"min":74.6,"max":75.8},"fwhm":{"value":1.9,"min":1.5,"max":4},"m":0.7,"shape":"VOIGT","doublet":{"split":2.3,"ratio":0.5},"area":{"known":64000,"known_uncertainty":600,"by":0.1475,"by_uncertainty":0.005},"from":"Cu 2p"}]})");
    const Model one = model(R"({"region":"Cu 2p","range":[925,945],"components":[{"name":"Cu 2p 1","position":932.6,"fwhm":1.6,"m":0.3}]})");
    const Model two = model(R"({"region":"Cu 2p","range":[925,945],"components":[{"name":"Cu 2p 1","position":932.6,"fwhm":1.6,"m":0.3},{"name":"Cu 2p 2","position":934.9,"fwhm":2.2,"m":0.3}]})");
    for (int seed = 1; seed <= 2; ++seed) {
        std::mt19937 h(seed);
        Sample s;
        s.regions << make("Al 2p", 68, 86, {{74.5, 1.6, 3000, 0.44, 0.5}, {75.1, 1.9, 6000, 2.3, 0.5, Shape::Voigt, 0.7}}, 700, 0.01, 1.3, h)
                  << make("Cu 2p", 925, 945, {{932.6, 1.6, 55000}, {934.9, 2.2, 9000}}, 6000, 0.01, 1.3, h) << make("O 1s", 526, 540, {{531.6, 1.7, 9000}}, 500, 0.01, 1.3, h);
        const SampleFit f = fitSample(s, {{"Al 2p", al}, {"Cu 2p", one}}, true, QString(), nullptr, nullptr, {{"Cu 2p", two}});
        check(f.fits[1].undecided && f.fits[0].fit.ok, "Cu 2p with two models", seed);
        if (!f.fits[1].undecided || !f.fits[0].fit.ok) continue;
        QElapsedTimer t;
        t.start();
        const SampleFit taken = otherModel(f, 1);
        std::printf("  %d peaks for %d in Cu 2p, %lld ms\n", int(taken.fits[1].fit.model.peaks.size()), int(f.fits[1].fit.model.peaks.size()), (long long)t.elapsed());
        QTemporaryDir dir;
        const QString path = dir.path() + "/chosen.json";
        QString e;
        QStringList errors;
        QMap<QString, Model> models, others;
        SampleFit marked = f;
        marked.fits[1].chosen = true;
        check(save(path, {marked}, &e) && loadModels(path, &models, &e, &others), "saved");
        const SampleFit again = fitSample(loadSamples({path}, &errors).value(0), models, true, QString(), nullptr, nullptr, others);
        check(again.fits.size() == 3, "opened again");
        for (int i = 0; i < 3 && again.fits.size() == 3; ++i) {
            const Fit &x = taken.fits[i].fit, &y = again.fits[i].fit;
            check(std::abs(x.at - y.at) < 0.02 * x.atErr && std::abs(x.atErr - y.atErr) < 0.02 * x.atErr && x.model.peaks.size() == y.model.peaks.size(), qPrintable(f.data[i].name + " as in the file"), x.at - y.at);
            for (int j = 0; j < x.model.peaks.size() && j < y.model.peaks.size(); ++j) check(std::abs(x.model.peaks[j].areaT - y.model.peaks[j].areaT) < 0.02 * x.model.peaks[j].p[Area].err / x.model.peaks[j].p[Area].value * x.model.peaks[j].areaT + 1e-6, "the area of each peak", j);
        }
        const auto cu3p = [](const SampleFit &q) { double a = 0; for (const Peak &k : q.fits[0].fit.model.peaks) if (k.line == QLatin1String("Cu 3p")) a += k.areaT; return a; };
        const auto cu2p = [](const SampleFit &q) { double a = 0; for (const Peak &k : q.fits[1].fit.model.peaks) a += k.areaT; return a; };
        check(cu3p(f) > 0 && cu3p(taken) > 0, "Cu 3p is in Al 2p");
        moved = std::max(moved, std::abs(cu3p(taken) / cu3p(f) - 1));
        std::printf("  Cu 2p x %.4f, Cu 3p x %.4f, Al %.3f to %.3f at.%%\n", cu2p(taken) / cu2p(f), cu3p(taken) / cu3p(f), f.fits[0].fit.at, taken.fits[0].fit.at);
    }
    check(moved > 0.01, "Cu 3p was fitted again", moved);
}
// The strong line of an element is edited: the line that takes an area from it is fitted again with the new expected area, moves by what the data and this expectation give together, and comes back with the edit undone
void followsEdited() {
    std::printf("A line that takes an area from an edited line\n");
    const auto cu = [](double a) { return True{75.1, 1.9, a, 2.3, 0.5, Shape::Voigt, 0.7}; };
    struct { const char *line, *other, *from; double lo, hi; std::vector<True> t; double flo, fhi; True strong; } cases[] = {
        {"Al 2p", "Cu 3p", "Cu 2p", 68, 86, {{74.5, 1.6, 6000, 0.44, 0.5}, cu(6000)}, 925, 965, {932.7, 1.5, 41000, 19.8, 0.5}},
        {"Li 1s", "Fe 3p", "Fe 2p", 46, 66, {{55.3, 1.5, 4000}, {55.9, 2.8, 4000}}, 700, 735, {710.6, 2.4, 40000, 13.1, 0.5}},
        {"C 1s", "K 2p", "K 2s", 280, 300, {{284.8, 1.3, 20000}, {292.9, 1.4, 6000, 2.8, 0.5}}, 370, 385, {377.4, 2.2, 3000}},
        {"W 4f", "Nb 4p", "Nb 3d", 28, 46, {{35.8, 1.2, 12000, 2.17, 0.75}, {35.7, 2.3, 4000, 1.8, 0.5}}, 200, 216, {207.4, 1.3, 27000, 2.72, 0.67}}};
    for (const auto &c : cases) {
        std::mt19937 g(3);
        Sample s;
        s.regions << make(c.line, c.lo, c.hi, c.t, 500, 0.01, 0.1, g) << make(c.from, c.flo, c.fhi, {c.strong}, 2000, 0.01, 1.3, g) << make("O 1s", 526, 540, {{531.6, 1.7, 40000}}, 900, 0.01, 1.3, g);
        const SampleFit f = fitSample(s);
        const auto written = [](const SampleFit &q) { QMap<QString, Model> m; for (int i = 0; i < q.fits.size(); ++i) if (q.fits[i].fit.ok) m[q.data[i].name] = modelFromJson(toJson(q.fits[i].fit.model), nullptr); return m; };
        // areas of the line itself (0) and of the other element in its scan (1)
        struct Two { double a[2]{0, 0}, prior = NAN, priorErr = NAN; };
        const auto two = [&](const SampleFit &q) {
            Two r;
            const Fit &x = q.fits[0].fit;
            const auto of = [&](int j) { const QString &l = x.model.peaks[j].line; return l == QLatin1String(c.line) ? 0 : l == QLatin1String(c.other) ? 1 : -1; };
            for (int i = 0; i < x.model.peaks.size(); ++i) {
                if (of(i) < 0) continue;
                r.a[of(i)] += x.model.peaks[i].p[Area].value;
                if (of(i) == 1 && std::isfinite(x.model.peaks[i].p[Area].prior)) r.prior = x.model.peaks[i].p[Area].prior, r.priorErr = x.model.peaks[i].p[Area].priorErr;
            }
            return r;
        };
        const auto edited = [&](const QMap<QString, Model> &m, const QString &line, const SampleFit &before) { return fitSample(s, m, false, QString(), nullptr, nullptr, {}, &before, {line}); };
        const SampleFit first = fitSample(s, written(f), false);
        QMap<QString, Model> half = written(first), open = half;
        for (Peak &k : half[c.from].peaks) if (k.p[Area].tie.isEmpty()) k.p[Area] = Param::fix(0.5 * k.p[Area].value);
        for (Peak &k : open[c.line].peaks) if (k.line == QLatin1String(c.other) && k.p[Area].tie.isEmpty()) k.p[Area] = Param::free(k.p[Area].value, 0, INFINITY), k.from.clear(), k.under = false;
        const SampleFit now = edited(half, c.from, first), back = edited(written(first), c.from, now), whole = fitSample(s, half, false);
        const Two a = two(first), b = two(now), u = two(back), w = two(whole);
        const auto is = [&](bool yes, const char *what, double v) { check(yes, qPrintable(QString("%1 with %2: %3").arg(c.line, c.other, what)), v); };
        is(std::abs(b.prior / a.prior - 0.5) < 0.01, "half of the area expected", b.prior / a.prior);
        // the best area for the data and the expectation together, from fits with the area fixed below, at and above the one found; the line itself moves with it as in those fits
        const auto best = [&](const Two &q, double *slope) {
            double v[3], x[3];
            for (int i = 0; i < 3; ++i) {
                QMap<QString, Model> m = open;
                for (Peak &k : m[c.line].peaks) if (k.line == QLatin1String(c.other) && k.p[Area].tie.isEmpty()) k.p[Area] = Param::fix((0.95 + 0.05 * i) * q.a[1]);
                const SampleFit z = edited(m, c.line, first);
                v[i] = z.fits[0].fit.chi2 + std::pow(((0.95 + 0.05 * i) * q.a[1] - q.prior) / q.priorErr, 2), x[i] = two(z).a[0];
            }
            *slope = (x[2] - x[0]) / (0.1 * q.a[1]);
            return q.a[1] * (1 + 0.025 * (v[0] - v[2]) / (v[0] - 2 * v[1] + v[2]));
        };
        double s0 = 0, s1 = 0;
        const double step = best(b, &s1) - best(a, &s0), own = step * (s0 + s1) / 2;
        std::printf("  %s, %s from %s: expected %.0f to %.0f; area %.1f to %.1f (by %.1f), %s %.1f to %.1f (by %.1f)\n", c.line, c.other, c.from, a.prior, b.prior, a.a[1], b.a[1], step, c.line, a.a[0], b.a[0], own);
        is(step < 0 && std::abs(b.a[1] - a.a[1] - step) < 0.2 * std::abs(step), "the area of the other line", (b.a[1] - a.a[1]) / step);
        is(std::abs(b.a[0] - a.a[0] - own) < 0.2 * std::abs(own), "the area of the line", (b.a[0] - a.a[0]) / own);
        for (int i : {0, 1}) {
            is(std::abs(u.a[i] - a.a[i]) < 0.1 * std::abs(i ? step : own) + 1e-4 * a.a[i], "undone", u.a[i] - a.a[i]);
            is(std::abs(w.a[i] - b.a[i]) < 0.1 * std::abs(i ? step : own) + 1e-4 * a.a[i], "as with every line fitted", w.a[i] - b.a[i]);
        }
        QTemporaryDir dir;
        const QString path = dir.path() + "/edited.json";
        QString e;
        QStringList errors;
        QMap<QString, Model> models;
        check(save(path, {now}, &e) && loadModels(path, &models, &e), "saved");
        const SampleFit again = fitSample(loadSamples({path}, &errors).value(0), models, false);
        const Two o = two(again);
        for (int i : {0, 1}) is(std::abs(o.a[i] - b.a[i]) < 0.1 * std::abs(i ? step : own) + 1e-4 * a.a[i], "saved and opened", o.a[i] - b.a[i]);
        is(std::abs(again.fits[0].fit.at - now.fits[0].fit.at) < 0.02 && std::abs(now.fits[0].fit.at - first.fits[0].fit.at) > 0.02, "its amount", now.fits[0].fit.at - first.fits[0].fit.at);
    }
    {   // W 5p in the scan of W 4f follows it within the same fit
        std::mt19937 g(3);
        Sample s;
        s.regions << make("W 4f", 28, 48, {{35.8, 1.2, 36000, 2.17, 0.75}, {41.5, 2.0, 3060}}, 800, 0.01, 1.3, g) << make("O 1s", 526, 540, {{531.6, 1.7, 40000}}, 900, 0.01, 1.3, g);
        const SampleFit f = fitSample(s);
        QMap<QString, Model> m;
        for (int i = 0; i < 2; ++i) m[f.data[i].name] = modelFromJson(toJson(f.fits[i].fit.model), nullptr);
        for (Peak &k : m["W 4f"].peaks) if (k.line == "W 4f" && k.p[Area].tie.isEmpty()) k.p[Area] = Param::fix(0.5 * k.p[Area].value);
        const SampleFit now = fitSample(s, m, false, QString(), nullptr, nullptr, {}, &f, {"W 4f"});
        const auto expected = [](const SampleFit &q) { double a = 0; for (const Peak &k : q.fits[0].fit.model.peaks) if (k.line == "W 5p") { const Param &c = k.p[Area]; a += std::isfinite(c.prior) ? c.prior : c.value; std::printf("  W 5p at %.1f: area %.0f, expected %.0f, follows \"%s\"\n", k.p[Centre].value, c.value, c.prior, qPrintable(c.tie)); } return a; };
        const double a = expected(f), b = expected(now);
        check(a > 0 && std::abs(b / a - 0.5) < 0.03, "W 5p expected from half of W 4f", b / a);
    }
}
// A width, position or tail that is no number a peak can have: no curve, at once and without filling the memory
void unusable() {
    std::printf("Values no peak can have\n");
    QVector<double> e;
    for (double x = 280; x < 296; x += 0.1) e << x;
    std::mt19937 g(1);
    const Region r = make("C 1s", 280, 296, {{284.8, 1.3, 20000}}, 500, 0.01, 1.3, g);
    const auto at = [&](Shape s, double c, double w, double m, double a, double cut) {
        QElapsedTimer t;
        t.start();
        const auto y = shapeCurve(s, e, c, w, m, a, cut);
        Model model;
        model.region = "C 1s", model.lo = 280, model.hi = 296;
        Peak k;
        k.name = k.line = "C 1s", k.shape = s, k.p[Centre] = Param::fix(c), k.p[Fwhm] = Param::fix(w), k.p[Mix] = Param::fix(m), k.p[Alpha] = Param::fix(a), k.p[Cut] = Param::fix(cut), k.p[Area] = Param::free(20000, 0, INFINITY);
        model.peaks = {k};
        fitRegion(r, model);
        check(y.size() == e.size() && t.elapsed() < 5000, qPrintable(QString("shape %1, position %2, width %3, m %4, alpha %5, cut %6: ms").arg(int(s)).arg(c).arg(w).arg(m).arg(a).arg(cut)), t.elapsed());
    };
    for (Shape s : {Shape::Product, Shape::Voigt, Shape::Tail, Shape::VoigtTail}) {
        for (double w : {0.0, -1.0, double(NAN), 1e-300, 1e-9, double(INFINITY)}) at(s, 284.8, w, 0.3, 0.1, 10);
        for (double v : {double(NAN), double(INFINITY), -double(INFINITY)}) at(s, v, 1.3, 0.3, 0.1, 10), at(s, 284.8, 1.3, v, 0.1, 10), at(s, 284.8, 1.3, 0.3, v, 10), at(s, 284.8, 1.3, 0.3, 0.1, v);
        at(s, 1e17, 1.3, 0.3, 0.1, 10);
        const auto y = shapeCurve(s, e, 284.8, 1.3, 0.3, 0.1, 10);
        check(*std::max_element(y.begin(), y.end()) > 0.1, "a usual peak has its curve");
    }
}
// a peak of a line that is counted with another line of its element: its share of the amount has the uncertainty of the share, too
void shareOfCounted() {
    std::printf("A share of an amount from another line\n");
    const QMap<QString, double> was = rsf();
    rsf()["Cu 3p"] = 0.4;
    std::mt19937 g(5);
    Sample s;
    s.regions << make("Cu 2p", 925, 960, {{932.8, 1.8, 60000, 19.8, 0.5}}, 3000, 0.01, 1.3, g) << make("O 1s", 526, 540, {{531.6, 1.7, 40000}}, 500, 0.01, 1.3, g) << make("Cu 3p", 66, 90, {{75.1, 2.4, 1500, 2.4, 0.5}, {77.6, 2.6, 1500, 2.4, 0.5}}, 300, 0.01, 1.3, g);
    Model m = modelFromJson(QJsonDocument::fromJson(R"({"region":"Cu 3p","range":[67,89],"components":[{"name":"Cu 3p 1","position":75.1,"fwhm":2.4,"m":0.3,"doublet":{"split":2.4,"ratio":0.5}},{"name":"Cu 3p 2","position":77.6,"fwhm":2.6,"m":0.3,"doublet":{"split":2.4,"ratio":0.5}}]})").object(), nullptr);
    const SampleFit f = fitSample(s, {{"Cu 3p", m}});
    const Fit &x = f.fits[2].fit;
    check(x.countedWith == "Cu 2p" && x.model.peaks.size() == 2 && !x.areaCov.isEmpty(), "Cu is counted with Cu 2p");
    Foreign o;
    o.peaks = {0, 1}, o.area = x.total, o.at = x.withAt, o.atErr = x.withErr;
    const QString said = QStringLiteral("%1\t%2").arg(fixed(o.atOf(x, 0), 1), fixed(o.atErrOf(x, 0), 1)), t = table(f).section("Cu 3p\t1\t", 1).section('\n', 0, 0);
    check(t.contains('\t' + said + '\t'), qPrintable("the table has " + said + ": " + t));
    rsf() = was;
}
// a small amount that may be many times larger changes the others by what it may grow
void grows() {
    std::printf("A small amount that may be much larger\n");
    std::mt19937 g(5);
    Sample s;
    s.regions << make("C 1s", 280, 294, {{284.8, 1.3, 90000}}, 600, 0.01, 1.3, g) << make("Al 2p", 67, 85, {{74.3, 1.4, 1500, 0.44, 0.5}}, 300, 0.01, 2, g) << make("O 1s", 526, 540, {{531.6, 1.7, 400}}, 500, 0.01, 1.3, g);
    SampleFit f = fitSample(s);
    for (Proposal &p : f.fits) p.notes.clear();
    Fit &al = f.fits[1].fit, &c = f.fits[0].fit;
    c.at = 98, al.at = 1, f.fits[2].fit.at = 1, al.atLow = 0.5, al.atHigh = 20;
    f.fits[1].notes << texts::notDetermined("Al 2p", 0.5, 20);
    const FitAnswer a = checked(f, 0).amounts;
    check(std::abs(lostBy(f, 1) - 19) < 0.01, "Al may be 20 times as much", lostBy(f, 1));
    check(a.verdict == Verdict::Check && a.text.contains(QRegularExpression(QString::fromUtf8("Al 2p is uncertain: C can be 7[89][.]\\d to 9[89][.]\\d at[.]%, with ± and other backgrounds[.]$"))) && a.remedy == "Improve the fit of Al 2p first.", qPrintable("C 98 -> 79 at.%: " + a.heading + ": " + a.text));
    al.at = 10, al.atLow = 0.5, al.atHigh = 12, c.at = 89;   // and what it may lose counts as before
    check(checked(f, 0).amounts.text.contains(QRegularExpression("C can be 8[67][.]\\d to 98[.]\\d at[.]%")), qPrintable("C 89 -> 98.4 at.%: " + checked(f, 0).amounts.text));
}
// one weak line whose fit misses its data, in a sample of six: the others are to be checked only when it does more to them than their own ranges
void weakMisfit() {
    std::printf("A weak line whose fit misses its data\n");
    const auto sample = [](double li) {
        std::mt19937 g(7);
        Sample s;
        s.regions << make("C 1s", 280, 294, {{284.8, 1.3, 9000}}, 600, 0.01, 1.3, g) << make("O 1s", 526, 540, {{531.6, 1.7, 40000}}, 900, 0.01, 1.3, g) << make("F 1s", 680, 694, {{685.0, 1.7, 30000}}, 900, 0.01, 1.3, g)
                  << make("P 2p", 126, 142, {{133.6, 1.5, 2600, 0.86, 0.5}}, 300, 0.01, 1.3, g) << make("Al 2p", 67, 82, {{74.3, 1.4, 4000, 0.44, 0.5}}, 300, 0.01, 1.3, g) << make("Li 1s", 48, 64, {{54.2, 1.2, li}, {57.6, 1.2, 0.8 * li}}, 60, 0.01, 1.3, g);
        return fitSample(s, {{"Li 1s", modelFromJson(QJsonDocument::fromJson(R"({"region":"Li 1s","range":[50,62],"components":[{"name":"Li 1s 1","position":54.2,"fwhm":1.2,"m":0.3}]})").object(), nullptr)}});
    };
    const auto own = [](const Fit &f) { return std::max({f.at - f.atLow, f.atHigh - f.at, 0.}) + f.atErr; };
    const auto show = [&](const char *what, const SampleFit &f) {
        std::printf(" %s: Li %.2f at.%%, may be wrong by %.0f %%\n  %s\n", what, f.fits[5].fit.at, 100 * lostBy(f, 5), qPrintable(footer(f)));
        for (int i = 0; i < 5; ++i) { const FitAnswer a = checked(f, i).amounts; std::printf("  own %.3f | %s | %s | %s\n", own(f.fits[i].fit), qPrintable(a.heading), qPrintable(a.text), qPrintable(a.remedy)); }
    };
    SampleFit f = sample(300);
    check(f.fits[5].fit.misses() && lostBy(f, 5) > 0.19, "the fit of Li 1s misses its data", lostBy(f, 5));
    if (!(lostBy(f, 5) > 0)) return;
    show("as fitted", f);
    // the same sample with the amount of Li at which the change of P is a given part of what P states itself
    const int P = 3;
    SampleFit bare = f;   // P as it is without the line that misses its data
    bare.fits[5].fit.at = NAN;
    const FitAnswer alone = checked(bare, P).amounts;
    const Fit &p = f.fits[P].fit;
    const auto with = [&](double times) {
        SampleFit g = f;
        const double by = lostBy(f, 5);
        double lo = 0, hi = 0.99 / std::max(1., by);
        for (int i = 0; i < 60; ++i) {
            const double x = (lo + hi) / 2, change = p.at * std::max(1 / (1 - x * std::min(1., by)) - 1, 1 - 1 / (1 + x * by));   // Li has less area, or more
            (change < times * own(p) ? lo : hi) = x;
        }
        Fit &li = g.fits[5].fit;
        const double k = 100 * lo / li.at;
        li.at *= k, li.atErr *= k, li.atLow *= k, li.atHigh *= k;
        return g;
    };
    const auto count = [&](const SampleFit &g) { int n = 0; for (int i = 0; i < 5; ++i) n += checked(g, i).amounts.text.contains("uncertain"); return n; };
    const SampleFit least = with(0.3), below = with(0.999), above = with(1.001), far = with(8);
    show("hardly any", least);
    show("just below", below), show("just above", above), show("far above", far);
    const FitAnswer b = checked(below, P).amounts, a = checked(above, P).amounts, x = checked(far, P).amounts;
    check(b.verdict == alone.verdict && b.text == alone.text && b.remedy == alone.remedy, qPrintable("below its range P says what it says alone: " + b.text + " / " + alone.text));
    check(!shakenBy(below, P).more && shakenBy(above, P).more, "the limit is not one of rounded numbers");
    const QRegularExpression range(QString::fromUtf8("^P [\\d.]+ ± [\\d.]+ at[.]%[.] Li 1s is uncertain: P can be ([\\d.]+) to ([\\d.]+) at[.]%, with ± and other backgrounds[.]$"));
    for (const FitAnswer &q : {a, x}) {
        check(q.verdict == Verdict::Check && range.match(q.text).hasMatch() && q.link == "Li 1s", qPrintable("one range with everything in it: " + q.text));
        check(q.remedy == "Improve the fit of Li 1s first.", qPrintable("one instruction: " + q.remedy));
    }
    const Shaken q = shakenBy(above, P), z = shakenBy(far, P);
    check(q.lo <= p.at - own(p) + 1e-9 && q.hi >= p.at + own(p) - 1e-9 - p.atErr && z.hi - z.lo > 8 * own(p), "the range holds the range of P and the change by Li");
    for (const SampleFit &g : {below, above, far}) {
        const QString note = shakenNote(g);
        check(note.startsWith("Li is uncertain: ") && footer(g).count("uncertain") <= 1 && notes(g).contains(note), qPrintable("one note for the sample: " + note));
        for (int i = 0; i < 5; ++i) if (shakenBy(g, i).more) check(count(g) == 5 || note.contains(texts::element(g.data[i].name)), "it names what is to be checked");
    }
    check(count(least) == 0 && lostBy(least, 5) > 0 && footer(least).startsWith("Li is uncertain: the other at.% change by less than their ranges. 100 at.% = C "), qPrintable("a trace of Li leaves the others alone: " + footer(least)));
}
// C 1s alone with K 2p in it: without O 1s the at.% are of C and K only
void onlyCarbon() {
    std::printf("C 1s with K 2p and no other scan\n");
    std::mt19937 g(11);
    Sample s;
    s.regions << make("C 1s", 280, 300, {{284.8, 1.3, 20000}, {292.9, 1.3, 9000, 2.77, 0.5}}, 600, 0.01, 1.3, g);
    const SampleFit f = fitSample(s);
    const FitAnswer a = checked(f, 0).amounts;
    std::printf("  %s | %s | %s\n", qPrintable(a.heading), qPrintable(a.text), qPrintable(a.remedy));
    check(partOnly(f) == "C, K", qPrintable("at.% of " + partOnly(f)));
    check(a.verdict == Verdict::Check && a.text.contains("at.% of C and K only: O 1s was not measured.") && a.remedy.startsWith("Measure O 1s, or report the ratio K/C = 0."), "the answer says so and what to report");
}
// no covariance: no uncertainty of a sum, not 0
void singularSum() {
    std::printf("The sum of two peaks without a covariance\n");
    std::mt19937 g(5);
    Sample s;
    s.regions << make("F 1s", 680, 696, {{685.1, 1.6, 4500}, {687.9, 1.7, 5000}}, 400, 0.01, 1.3, g) << make("O 1s", 526, 540, {{531.6, 1.7, 2000}}, 500, 0.01, 1.3, g);
    SampleFit f = fitSample(s);
    Fit &x = f.fits[0].fit;
    x.areaCov.clear();
    for (Peak &k : x.model.peaks) k.group = 1, k.p[Area].err = NAN;
    const QString t = table(f) + notes(f);
    check(t.contains("1 (685.") && !t.contains(QRegularExpression("\u00b1 0\\b(?![.])")), "no \u00b1 0 for the sum");
}
namespace {
// Lines of other elements in the scan of a line: samples with known at.%, areas = at.% × factor × 1500
void besideOthers(const std::string &only = {}) {   // copper, aluminium, oxide, tungsten, iron, carbon, potassium, flanks, strong, sodium; empty: all
    const auto run = [&](const char *part) { return only.empty() || only == part; };
    std::mt19937 g(5);
    const auto a = [](const char *line, double at) { return at * rsf()[line] * 1500; };
    const auto scan = [&](const char *l, double lo, double hi, const std::vector<True> &t, double level = 1500, double k = 0.01) { return make(l, lo, hi, t, level, k, 1.3, g); };
    const auto at = [](const SampleFit &f, const char *line) { double v = 0; for (const Proposal &p : f.fits) for (const Peak &k : p.fit.model.peaks) if (k.line == QLatin1String(line) && std::isfinite(k.at)) v += k.at; return v; };
    const Sigma cu = sigmas()["Cu"];
    struct { double split, w; Shape s; double m, al; } copper[] = {{2.4, 2.5, Shape::Voigt, 0.7, 0}, {2.4, 2.25, Shape::Product, 0.6, 0}, {2.4, 2.4, Shape::Voigt, 0.7, 1}};
    if (run("copper")) for (const auto &c : copper) {   // Cu 3p of a shape that is not the expected one is no Al; Al as strong as Cu 3p is found
        const double strong = a("Cu 2p", 20), third = strong * (cu.low() + cu.high()) / 2;
        std::vector<True> t{{75.1, c.w, third, c.split, 0.5, c.s, c.m}};
        if (c.al > 0) t.push_back({74.4, 1.6, c.al * third, 0.44, 0.5});
        Sample s;
        s.regions << scan("Cu 2p", 925, 968, {{932.6, 1.3, strong, 19.8, 0.5}}, 4000) << scan("O 1s", 525, 540, {{531.5, 1.6, a("O 1s", 30)}}) << scan("Al 2p", 67, 85, t, 400);
        const SampleFit f = fitSample(s);
        const Proposal &p = f.fits[2];
        if (c.al > 0) check(p.fit.ok && std::abs(p.fit.total - third) < std::max(0.15 * third, 2.5 * p.fit.totalErr) && (std::abs(p.fit.total / third - 1) < 0.15 || answers(f, 2).amounts.verdict != Verdict::Good), "Al 2p as strong as Cu 3p", p.fit.total / third);   // more than 15 % off only within ± and never "can be reported"
        else check(!p.fit.ok && p.limit < 0.6 * third && std::abs(at(f, "Cu 2p") - 40) < 1, "Cu 3p alone is no Al", p.fit.ok ? p.fit.total : p.limit);
    }
    if (run("aluminium")) {   // Al 2p of 30 % of Cu 3p, whose shape is not the expected one, is found
        std::mt19937 h(9);
        const double strong = a("Cu 2p", 20), third = strong * (cu.low() + cu.high()) / 2;
        Sample s;
        s.regions << make("Cu 2p", 925, 968, {{932.6, 1.3, strong, 19.8, 0.5}}, 4000, 0.01, 1.3, h)
                  << make("Al 2p", 67, 85, {{75.1, 2.25, third, 2.4, 0.5, Shape::Product, 0.6}, {74.4, 1.6, 0.3 * third, 0.44, 0.5}}, 400, 0.01, 1.3, h);
        const Fit f = fitSample(s).fits[1].fit;
        check(f.ok && std::abs(f.total - 0.3 * third) < 3 * f.totalErr && f.totalErr < 0.15 * third, "Al 2p of 30 % of Cu 3p", f.total / third);
    }
    if (run("oxide")) {   // W metal is asymmetric: no component between it and WO3
        std::mt19937 h(5);
        Sample s;
        s.regions << make("W 4f", 28, 48, {{31.4, 0.7, 24000, 2.17, 0.75, Shape::Tail, 0.3, 0.12}, {35.8, 1.2, 36000, 2.17, 0.75}, {37.0, 2.0, 2040}, {41.5, 2.0, 3060}}, 800, 0.01, 1.3, h);
        const Fit f = fitSample(s).fits[0].fit;
        double metal = 0, oxide = 0, other = 0;
        for (const Peak &k : f.model.peaks) if (k.line == "W 4f") (k.p[Centre].value < 31.9 ? metal : k.p[Centre].value > 35.5 ? oxide : other) += k.p[Area].value;
        check(other == 0 && std::abs(metal / oxide * 1.5 - 1) < 0.05 && std::abs(f.total / 60000 - 1) < 0.03, "W metal beside WO3", metal / oxide);
    }
    if (run("tungsten")) for (const double alpha : {0.05, 0.08, 0.12}) for (const double area : {60000., 12000.}) {   // W metal without oxide
        std::mt19937 h(11);
        Sample s; s.name = "W";
        s.regions << make("W 4f", 28, 48, {{31.4, 0.7, area, 2.17, 0.75, Shape::Tail, 0.3, alpha}, {37.0, 2.0, 0.085 * area}}, 800, 0.01, 1.3, h) << make("O 1s", 525, 540, {{530.5, 1.4, 20000}}, 1500, 0.01, 1.3, h);
        const SampleFit all = fitSample(s);
        const Fit &f = all.fits[0].fit;
        const auto n = std::count_if(f.model.peaks.cbegin(), f.model.peaks.cend(), [](const Peak &k) { return k.line == "W 4f"; });
        check(n == 1 && std::abs(f.total / area - 1) < 0.04, qPrintable(QStringLiteral("W metal without oxide, alpha %1, area %2").arg(alpha).arg(area)), f.total / area);
    }
    if (run("iron")) {   // a broad Fe 3p that the fit leaves out: Li 1s only with the doubt
        const Sigma fe = sigmas()["Fe"], mn = sigmas()["Mn"];
        const double aF = a("Fe 2p", 10), aM = a("Mn 2p", 10);
        Sample s;
        s.regions << scan("Li 1s", 43, 70, {{56.8, 4.6, aF * (fe.low() + fe.high()) / 2}, {48.8, 3.4, aM * (mn.low() + mn.high()) / 2}, {55.2, 1.5, a("Li 1s", 8)}}, 300)
                  << scan("Fe 2p", 700, 735, {{711, 2.8, aF, 13.1, 0.5}}, 4000) << scan("Mn 2p", 632, 666, {{642.2, 2.8, aM, 11.7, 0.5}}, 4000);
        const SampleFit f = fitSample(s);
        check(!f.fits[0].fit.ok || f.fits[0].doubt, "Li 1s beside a broad Fe 3p is doubted", f.fits[0].fit.total);
    }
    if (run("carbon")) for (bool cf : {true, false}) {   // a background that rises strongly behind C 1s: CF2 and K 2p stay in the range
        Sample s;
        s.regions << scan("C 1s", 280, 300, {{284.8, 1.3, 20000}, cf ? True{291.0, 1.4, 16000} : True{292.9, 1.3, 16000, 2.8, 0.5}}, 800, 0.08) << scan("O 1s", 525, 540, {{531.5, 1.6, 20000}});
        const SampleFit f = fitSample(s);
        double other = 0;
        for (const Peak &k : f.fits[0].fit.model.peaks) if (k.p[Centre].value > 290) other += k.p[Area].value;
        check(std::abs(other / 16000 - 1) < 0.05, cf ? "CF2 on a rising background" : "K 2p on a rising background", other);
    }
    if (run("potassium")) {   // K 2p and no C 1s in the C 1s scan
        Sample s;
        s.regions << scan("C 1s", 282, 302, {{292.9, 1.2, a("K 2p", 40), 2.8, 0.5}}) << scan("Cl 2p", 192, 208, {{198.6, 1.1, a("Cl 2p", 40), 1.6, 0.5}}) << scan("O 1s", 525, 540, {{531.8, 1.6, a("O 1s", 20)}});
        const SampleFit f = fitSample(s);
        check(std::abs(at(f, "K 2p") - 40) < 1 && std::abs(at(f, "Cl 2p") - 40) < 1 && at(f, "C 1s") == 0, "K 2p without C 1s", at(f, "K 2p"));
    }
    if (run("flanks")) for (double m : {0.3, 0.7}) {   // K 2p with short and long flanks: its area, and no C peak made of the flanks
        Sample s;
        s.regions << scan("C 1s", 278, 300, {{284.8, 1.3, 16000}, {288.8, 1.4, 4000}, {293, 1.7, 20000, 2.8, 0.5, Shape::Voigt, m}}) << scan("O 1s", 525, 540, {{531.5, 1.6, 20000}});
        const SampleFit f = fitSample(s);
        double k = 0, err = 0;
        int n = 0;
        for (const Peak &p : f.fits[0].fit.model.peaks) if (p.line == "K 2p") k += p.p[Area].value, err = p.p[Area].err; else ++n;
        check(std::abs(k / 20000 - 1) < 0.05 && std::abs(k - 20000) < 2.5 * err, "area of K 2p with flanks", k);
        check(n == 2 && std::abs(f.fits[0].fit.total / 20000 - 1) < 0.03, "two C peaks beside K 2p", n);
    }
    if (run("strong")) {   // K 2p three times as strong as C 1s: graphite keeps its tail and satellite
        const auto sample = [&](double area) {
            Sample s;
            s.regions << scan("O 1s", 525, 540, {{531.5, 1.5, area}}) << scan("C 1s", 278, 300, {{284.4, 0.8, 0.94 * area, 0, 0, Shape::Tail, 0.3, 0.08}, {291, 3, 0.06 * area}, {293, 1.5, 3 * area, 2.8, 0.5}}, 500);
            return s;
        };
        const SampleFit f = fitSample(sample(20000));
        const Fit &g = f.fits[1].fit;
        check(g.ok && g.model.peaks.size() == 3 && hasTail(g.model.peaks[0].shape) && g.model.peaks[1].p[Centre].value > 289.5, "graphite beside a stronger K 2p: tail, satellite and K 2p", int(g.model.peaks.size()));
        check(std::abs(g.total / 20000 - 1) < 0.03 && f.fits[1].fit.chi2r < 1.4, "its area", g.total);
        // a model of the wrong shape, whose misfit adds up to little: the amount is not simply reported
        Model m;
        m.region = "C 1s", m.lo = 278, m.hi = 300;
        const auto peak = [](const char *name, const char *line, double c, double w, double a) {
            Peak k;
            k.name = name, k.line = line, k.shape = Shape::Product;
            k.p[Centre] = Param::free(c, c - 2, c + 2), k.p[Fwhm] = Param::free(w, 0.4, 4), k.p[Area] = Param::free(a, 0, 1e9), k.p[Mix] = Param::fix(0.3);
            return k;
        };
        Peak drawn = peak("C 1s 1", "C 1s", 284.4, 0.85, 800), sharp = peak("C 1s 2", "C 1s", 284.4, 0.85, 3500), k = peak("K 2p", "K 2p", 293, 1.5, 15000);
        drawn.shape = Shape::Tail, drawn.p[Alpha] = Param::fix(1), drawn.p[Cut] = Param::free(1.5, 0.3, 6), drawn.p[Mix] = Param::free(0.3, 0, 0.9);
        sharp.p[Centre] = Param::tied(drawn.name, 0), sharp.p[Fwhm] = Param::tied(drawn.name, 1), sharp.p[Mix] = Param::tied(drawn.name, 1);
        k.under = true, k.split = 2.8, k.ratio = 0.5;
        m.peaks << drawn << sharp << k;
        const SampleFit bad = fitSample(sample(5000), {{"C 1s", m}}), good = fitSample(sample(5000), {{"C 1s", g.model}});
        const Fit &x = bad.fits[1].fit;
        const auto verdict = [](const SampleFit &q) { return answers(q, 1).amounts.verdict; };
        std::printf("  wrong shape: chi2r %.2f, area %.0f +- %.0f of 5000, own misfit %.3f, verdict %d; right shape: verdict %d\n", x.chi2r, x.total, x.totalErr, x.ownOff(), int(verdict(bad)), int(verdict(good)));
        check(x.ok && !x.misses() && x.chi2r > 1.5, "a visible misfit", x.chi2r);
        check(verdict(bad) == Verdict::Check, "the amount of a fit that visibly misses the data is not simply reported", int(verdict(bad)));
        check(verdict(good) == Verdict::Good, "that of the right shape is", int(verdict(good)));
    }
    if (run("sodium")) {   // charged by 3 eV: O 1s is not taken for Na KLL
        Sample s;
        s.regions << scan("Na 1s", 1067, 1083, {{1074.5, 1.5, a("Na 1s", 30)}}) << scan("O 1s", 525, 545, {{534.6, 1.6, a("O 1s", 50)}, {539.0, 3.0, a("Na 1s", 30) * 0.09}}) << scan("C 1s", 280, 300, {{287.8, 1.3, a("C 1s", 10)}, {292.6, 1.3, a("C 1s", 10)}});
        const SampleFit f = fitSample(s);
        check(std::abs(at(f, "O 1s") - 50) < 1.5, "O 1s of a charged Na compound", at(f, "O 1s"));
    }
}
}  // namespace
// Another element's line where one of this line is expected: what is said about it. Energies: docs/fitting.md, "Lines of other elements"
void otherElements(const char *only, int seed) {
    std::printf("Another element in the scan\n");
    struct Q { const char *what, *line; double lo, hi; std::vector<True> t; };
    const std::vector<Q> all{
        {"K10", "C 1s", 280, 299, {{284.8, 1.3, 16000}, {293, 1.4, 10000, 2.8, 0.5}}},
        {"K1", "C 1s", 280, 299, {{284.8, 1.3, 16000}, {286.4, 1.4, 3000}, {293, 1.4, 1600, 2.8, 0.5}}},
        {"K0.3", "C 1s", 280, 299, {{284.8, 1.3, 16000}, {286.4, 1.4, 3000}, {293, 1.4, 500, 2.8, 0.5}}},
        {"K weak C", "C 1s", 280, 299, {{284.8, 1.3, 1500}, {286.4, 1.4, 400}, {293, 1.4, 9000, 2.8, 0.5}}},
        {"K cut", "C 1s", 280, 294.5, {{284.8, 1.3, 16000}, {293, 1.4, 1600, 2.8, 0.5}}},
        {"K carbonate", "C 1s", 280, 299, {{284.8, 1.3, 16000}, {289.3, 1.4, 4000}, {292.8, 1.4, 8000, 2.8, 0.5}}},
        {"K low", "C 1s", 280, 299, {{284.8, 1.3, 16000}, {291.7, 1.4, 4000, 2.8, 0.5}}},
        {"K strong CO3", "C 1s", 280, 299, {{284.8, 1.3, 5000}, {289.3, 1.4, 12000}, {292.8, 1.4, 3000, 2.8, 0.5}}},
        {"K1 beside a rise", "C 1s", 278, 299, {{285, 1.5, 13500}, {292.9, 1.25, 13400, 2.8, 0.5}, {304, 3, 60000}}},
        {"CF3", "C 1s", 280, 299, {{284.8, 1.3, 9000}, {292.9, 1.4, 5000}}},
        {"weak", "S 2p", 155, 176, {{168.5, 1.6, 260, 1.16, 0.5}}},
        {"weak2", "Al 2p", 66, 86, {{74.5, 1.6, 330, 0.44, 0.5}}},
        {"end 0.3", "C 1s", 280, 285.1, {{284.8, 1.3, 16000}}},
        {"end 1", "C 1s", 280, 285.8, {{284.8, 1.3, 16000}}},
        {"end 1.6", "C 1s", 280, 286.4, {{284.8, 1.3, 16000}}},
        {"end 1 low", "O 1s", 530.6, 541, {{531.6, 1.6, 16000}}},
        {"end Ti", "Ti 2p", 450, 460, {{458.7, 1.2, 12000, 5.7, 0.5}}},
        {"pi-pi*", "C 1s", 280, 299, {{284.8, 1.3, 16000}, {286.4, 1.3, 5000}, {288.9, 1.2, 4500}, {291.6, 2.2, 900}}},
        {"CF2", "C 1s", 280, 299, {{284.8, 1.3, 6000}, {292.4, 1.4, 16000}}},
        {"Ru 3d", "C 1s", 276, 294, {{284.8, 1.3, 12000}, {280.7, 1.0, 12000, 4.17, 0.667}}},
        {"Ru 3d weak", "C 1s", 276, 294, {{284.8, 1.3, 16000}, {280.7, 1.0, 1500, 4.17, 0.667}}},
        {"Ru 3d only", "C 1s", 276, 294, {{280.7, 1.0, 12000, 4.17, 0.667}}},
        {"Ba 3d", "Co 2p", 770, 805, {{780.2, 1.9, 30000, 15.3, 0.667}}},
        {"Co 2p", "Co 2p", 770, 810, {{780.0, 2.2, 30000, 15.0, 0.5}, {786, 5, 6000}}},
        {"Cu 3p", "Al 2p", 66, 86, {{75.1, 2.6, 9000, 2.4, 0.5}}},
        {"Cu 3p + Al", "Al 2p", 66, 86, {{74.4, 1.5, 6000, 0.44, 0.5}, {75.1, 2.6, 9000, 2.4, 0.5}}},
        {"Sb 3d", "O 1s", 524, 546, {{531.6, 1.6, 8000}, {530.5, 1.4, 12000, 9.34, 0.667}}},
        {"Sb 3d cut", "O 1s", 524, 537, {{531.6, 1.6, 8000}, {530.5, 1.4, 12000, 9.34, 0.667}}},
        {"Ru 3p", "Ti 2p", 450, 475, {{462.5, 3.6, 12000}}},
        {"Ru 3p + Ti", "Ti 2p", 450, 475, {{458.7, 1.2, 12000, 5.7, 0.5}, {462.5, 3.6, 9000}}},
        {"Br 3p", "Si 2p", 95, 112, {{99.3, 0.8, 4000, 0.63, 0.5}, {103.4, 1.5, 9000, 0.63, 0.5}}},
        {"Al plasmon", "Si 2p", 95, 112, {{102.7, 2.4, 6000}}},
        {"Mg KLL", "C 1s", 278, 312, {{284.8, 1.3, 9000}, {301.5, 3, 15000}, {306, 3, 9000}}}};
    if (!*only || !std::strcmp(only, "faint")) {   // a weak line, sloping background: an area, or a limit near its size; never "no model"
        int seen = 0, limits = 0;
        for (int i = 0; i < 24; ++i) {
            std::mt19937 g(500 + i);
            const double area = 120 + 15 * i;
            Sample s;
            s.regions << make("S 2p", 155, 176, {{168.5, 1.6, area, 1.16, 0.5}}, 1500, 0.02, 1.3, g, false, i % 3 * 8);
            const Proposal p = propose(s.regions[0]);
            seen += p.fit.ok, limits += !p.fit.ok && std::isfinite(p.limit);
            if (!p.fit.ok && !p.fit.problem.contains("at the end of the scan")) check(p.limit > area * 0.8 && p.limit < area + 500 && !p.fit.problem.contains("No model"), qPrintable("weak line: a limit of its size: " + p.fit.problem), p.limit);
        }
        std::printf("weak line: %d areas, %d limits\n", seen, limits);
    }
    for (const Q &q : all) {
        if (*only && !QString(q.what).startsWith(only)) continue;
        std::mt19937 g(seed);
        Sample s;
        s.regions << make(q.line, q.lo, q.hi, q.t, 1500, 0.02, 1.3, g);
        const SampleFit f = fitSample(s);
        const Fit &x = f.fits[0].fit;
        const auto says = [&](const char *t) { return f.fits[0].notes.join(" ").contains(QLatin1String(t)); };
        const QString w = q.what;
        const char *want = w.startsWith("Ru 3d") ? "may be Ru 3d" : w.startsWith("Ru 3p") ? "may be Ru 3p" : w == "Ba 3d" ? "may be Ba 3d" : w == "Sb 3d" ? "may be Sb 3d" : w.startsWith("Cu 3p") ? "may be Cu 3p" : w == "K cut" ? "may be K 2p" : nullptr;
        if (want) check(says(want), q.what);
        else check(!says("may be"), qPrintable("no other element: " + w));
        if (w == "K strong CO3" || w == "K carbonate" || w == "K10" || w == "K low" || w.startsWith("K1")) check(says("is K 2p"), q.what);
        if (w == "K cut") {   // the same scan with a model from a file
            QMap<QString, Model> given;
            given["C 1s"] = x.model;
            const SampleFit again = fitSample(s, given);
            check(again.fits[0].notes.join(" ").count("may be K 2p") == 1, "K 2p cut by the end of the scan, model from a file");
        }
        if (w == "Sb 3d cut") {   // the scan ends before the second peak of Sb 3d: "lattice O" is not the only name
            QString t;
            for (int i = 0; i < x.model.peaks.size(); ++i) if (std::abs(x.model.peaks[i].top - 530.5) < 0.3) t = peakText(f, 0, x, i).note;
            check(t.contains("Sb 3d, not excluded"), "O 1s that ends before Sb 3d3/2: not lattice O without a reserve");
            Sample with = s;   // another line of Sb shows it: marked
            with.regions << make("Sb 4d", 28, 42, {{34, 1.4, 3000, 1.25, 0.667}}, 1500, 0.02, 1.3, g);
            check(fitSample(with).fits[0].notes.join(" ").contains("may be Sb 3d"), "Sb 3d in a short scan, Sb 4d measured");
        }
        if (w == "Cu 3p + Al") {   // 6000 of 15000 are Al: said, and no compound from a peak that holds most of Cu 3p, too
            const QRegularExpressionMatch m = QRegularExpression(QStringLiteral("Al is then only about (\\d+) %")).match(f.fits[0].notes.join(" "));
            check(m.hasMatch() && std::abs(m.captured(1).toDouble() - 40) < 12, "Cu 3p under the main peak: the area left for Al", m.captured(1).toDouble());
            for (int i = 0; i < x.model.peaks.size(); ++i) check(peakText(f, 0, x, i).assignment == texts::notKnown(), "Cu 3p under the main peak: no Al compound", i);
        }
        std::printf("== %s in %s: %s\n", q.what, q.line, x.ok ? "fit" : qPrintable("no fit: " + x.problem));
        for (int i : byEnergy(x)) if (x.ok) {
            const Peak &k = x.model.peaks[i];
            const PeakText t = peakText(f, 0, x, i);
            std::printf("  %7.2f w %.2f area %7.0f  %-10s | %s | %s\n", k.p[Centre].value, k.p[Fwhm].value, k.p[Area].value, qPrintable(k.line), qPrintable(t.assignment), qPrintable(t.note));
        }
        const FitAnswers a = checked(f, 0);
        std::printf("  amounts: %s\n  species: %s\n", qPrintable(a.amounts.text), qPrintable(a.species.text));
        for (const Note &n : a.more) std::printf("  . %s\n", qPrintable(n.text.left(170)));
    }
}

// a fit made with another program: the marks for lines of other elements, on the component, the line's amount, the report and the JSON
void openedElements() {
    std::printf("Another element in a fit from elsewhere\n");
    std::mt19937 g(5);
    const auto fitted = [&](const char *line, double lo, double hi, const std::vector<True> &t) {
        Region r = make(line, lo, hi, t, 1500, 0.02, 1.3, g);
        r.bg.fill(0, r.be.size()), r.env.fill(0, r.be.size()), r.comps.clear();
        for (int i = 0; i < r.be.size(); ++i) r.bg[i] = r.env[i] = r.spec.first();
        int n = 0;
        for (const True &q : t) {
            QVector<double> c;
            for (int i = 0; i < r.be.size(); ++i) {
                const double y = 0.94 * q.area / q.w * std::exp(-2.7726 * std::pow((r.be[i] - q.centre) / q.w, 2));
                c << r.bg[i] + y, r.env[i] += y;
            }
            r.comps << qMakePair(QString("%1 %2").arg(QString(line)).arg(QChar('a' + n++)), c);
        }
        r.spec = r.env, r.exposure = 1;
        return r;
    };
    struct Q { const char *line; double lo, hi; std::vector<True> t; const char *other; int marks; std::vector<True> f1s; };
    const std::vector<True> none, f{{689, 1.6, 9000}};
    const std::vector<Q> all{{"C 1s", 280, 300, {{284.8, 1.3, 9000}, {293, 1.4, 4000}, {295.8, 1.4, 2000}}, "K 2p", 2, none}, {"C 1s", 280, 300, {{284.8, 1.3, 9000}, {293, 1.4, 4000}}, "K 2p", 1, none},
        {"C 1s", 280, 300, {{284.8, 1.3, 9000}, {293, 1.4, 4000}}, "", 0, f}, {"C 1s", 280, 300, {{284.8, 1.3, 9000}, {291.3, 3, 800}}, "", 0, none},
        {"C 1s", 276, 294, {{284.8, 1.3, 9000}, {280.7, 1, 6000}, {284.9, 1.1, 4000}}, "Ru 3d", 2, none}, {"O 1s", 524, 546, {{530.5, 1.4, 9000}, {531.8, 1.4, 5000}, {539.8, 1.4, 6000}}, "Sb 3d", 2, none},
        {"Ti 2p", 450, 475, {{458.7, 1.2, 8000}, {464.4, 2, 4000}}, "", 0, none}, {"Ti 2p", 450, 475, {{456.9, 1.6, 8000}, {462.6, 2, 4000}}, "", 0, none}, {"Al 2p", 66, 86, {{74.4, 1.5, 6000}}, "", 0, none}};
    for (const Q &q : all) {
        Sample s;
        s.name = "test";
        s.regions << fitted(q.line, q.lo, q.hi, q.t);
        if (!q.f1s.empty()) s.regions << fitted("F 1s", 680, 700, q.f1s);
        checkSample(&s);
        const Assessment a = assess(s);
        int n = 0;
        for (const Mark &m : a.marks) n += m.place == "component" && m.topic == "element" && m.text.contains(QLatin1String(q.other));
        const QString about = QString("%1 with %2: marked components").arg(q.line, *q.other ? q.other : "nothing else"), says = QString("may be %1, not").arg(q.other);
        check(n == q.marks, qPrintable(about), n);
        if (q.marks) check(a.amounts.level == Level::Check && a.amounts.text.contains(says) && a.amounts.todo.startsWith("Add a") && answersText(a).contains(says, Qt::CaseInsensitive)
                           && QJsonDocument(toJson(a)).toJson().contains(says.toUtf8()), qPrintable("answer, what to do, report and JSON: " + a.amounts.text + " / " + a.amounts.todo));
        else check(!answersText(a).contains("may be ") || !a.amounts.text.contains(", not "), qPrintable("nothing said: " + a.amounts.text));
    }
    {   // the other element's strong line measured and present: its line in N 1s is still marked, and measuring is not asked for
        Sample s;
        s.name = "test";
        s.regions << fitted("N 1s", 388, 416, {{394.6, 1.8, 6000}, {398.4, 1.5, 5000}, {412.2, 1.8, 3000}}) << fitted("Mo 3d", 222, 240, {{229, 1.2, 9000}});
        checkSample(&s);
        const Assessment a = assess(s);
        int n = 0;
        for (const Mark &m : a.marks) n += m.place == "component" && m.topic == "element" && m.text.contains(QLatin1String("Mo 3p"));
        check(n == 2 && a.amounts.level != Level::Ok && !answersText(a).contains("Measure Mo 3d"), "N 1s with Mo 3d measured: Mo 3p marked", n);
    }
}

// may species be named? the Fit page and the checks say the same of each file: the demo files and overlaps of Al 2p and Li 1s with 3p lines
void sameNames(const QString &folder) {
    QStringList files;
    for (const QString &n : QDir(folder).entryList({"Example*.json"}, QDir::Files)) files << folder + '/' + n;
    check(files.size() > 5, "demo files");
    QTemporaryDir own;
    for (int n = 0; n < 12; n += 3) {
        std::mt19937 g(unsigned(700 + n));
        const double apart = 0.3 + 0.5 * (n % 6), cu = n < 6 ? 14000 : 4000;
        Sample s;
        s.name = "overlap " + QString::number(n);
        s.regions << make("Al 2p", 66, 90, {{75.1 - apart, 1.5, 9000, 0.44, 0.5}, {75.1, 1.9, cu, 2.3, 0.5, Shape::Voigt, 0.7}}, 700, 0.01, 1.3, g)
                  << make("Cu 2p", 925, 960, {{932.7, 1.4, cu * 11, 19.8, 0.5}}, 3000, 0.01, 1.3, g) << make("C 1s", 280, 294, {{284.8, 1.3, 9000}}, 600, 0.01, 1.3, g);
        QString why;
        files << own.filePath(s.name + ".json");
        check(save(files.last(), {fitSample(s)}, &why), "saved");
    }
    int hidden = 0, good = 0;
    for (const QString &path : files) {
        QStringList errors;
        auto back = loadSamples({path}, &errors);
        QMap<QString, Model> given;
        QString why;
        QMap<QString, Model> others;
        check(loadModels(path, &given, &why, &others) && back.size() == 1, "opened");
        if (back.size() != 1) continue;
        const SampleFit f = fitSample(back[0], given);
        checkSample(&back[0]);
        const Assessment a = assess(back[0]);
        bool may = true;
        for (int i = 0; i < f.fits.size(); ++i) {
            if (others.isEmpty()) {   // the amount: one statement and one interval on both pages
                const FitAnswer m = answers(f, i).amounts;
                const auto row = std::find_if(a.totals.cbegin(), a.totals.cend(), [&](const TotalRow &r) { return r.line == f.data[i].name; });
                const QByteArray at = (QFileInfo(path).fileName() + ", " + f.data[i].name + ", amount").toUtf8();
                if (row != a.totals.cend() && std::isnan(row->alone)) {
                    if (m.verdict == Verdict::Range) check(row->use == TotalRow::Range && m.remedy.contains(QString(atText(*row)).replace(QString::fromUtf8("–"), " to ")), at + ": the same range");
                    if (m.verdict == Verdict::Check) check(row->use == TotalRow::CheckFirst || row->level == Level::Change, at + ": check first on both");
                    if (m.verdict == Verdict::DoNotUse) check(row->use == TotalRow::Not, at + ": not on both");
                    if (m.verdict == Verdict::Good) check(row->use != TotalRow::CheckFirst && row->use != TotalRow::Not && row->level != Level::Change, at + ": can be reported on both");   // Change: another line is not settled, the Fit page says it, too
                }
            }
            const FitAnswer q = answers(f, i).species;
            if (q.verdict == Verdict::Good || q.verdict == Verdict::None) continue;
            if (q.verdict == Verdict::Several) {   // a remark at the species with the alternatives, no verdict on the spectrum
                if (others.isEmpty()) check(a.remarks.join('\n').contains(q.text), (QFileInfo(path).fileName() + ", " + f.data[i].name + ": the alternatives are at the species").toUtf8());
                continue;
            }
            may = false;
            const QByteArray at = (QFileInfo(path).fileName() + ", " + f.data[i].name).toUtf8();
            if (others.isEmpty()) check(a.names.join('\n').contains(q.text), at + ": the reason is in the details of the checks");
            if (q.text.contains("hidden under")) {
                ++hidden, check(a.species.text.contains("hidden under"), at + ": hidden, in the headline, too");
                for (const Assigned &c : assignSample(back[0])) if (c.region == f.data[i].name && c.region == "Al 2p" && c.partnerOf < 0) check(c.cands.isEmpty() && c.text.startsWith("hidden under"), at + ": no compound suggested on Species");
            }
        }
        good += may;
        {   // the table of the verdicts: file, species heading, the first reason
            QString why;
            for (int i = 0; i < f.fits.size(); ++i) if (const FitAnswer q = answers(f, i).species; q.verdict != Verdict::Good && q.verdict != Verdict::None) {
                why += " [" + f.data[i].name + " v" + QString::number(int(q.verdict)) + "] " + q.text.left(70);
                if (std::getenv("LIBREXPS_NAMES_ALL")) for (const Note &n : f.fits[i].notes) if (n.topic == Topic::Species) why += " {w" + QString::number(int(n.weight)) + " " + n.text.left(60) + "}";
            }
            std::printf("TABLE %s | %s | %s || %s\n", qPrintable(QFileInfo(path).completeBaseName()), qPrintable(answerWords(a.species)), qPrintable(why), qPrintable(a.species.text.left(150)));
        }
        if (check(may || a.species.level != Level::Ok, (path.toUtf8() + ": the checks name no species either").constData()); !may && a.species.level == Level::Ok) std::printf("  %s\n", qPrintable(a.species.text));
        check(!may || !a.species.text.contains("name"), path.toUtf8() + ": both let species be named");
    }
    check(hidden > 1, "Al 2p hidden under Cu 3p occurs");
    std::printf("%d files, %d with names possible, %d lines hidden\n", int(files.size()), good, hidden);
}

// A doublet's first line measured alone (the scan ends before Cu 2p1/2): counted with its own factor (Kratos Table 1: Cu 2p 5.321
// whole, 2p3/2 3.547) on the Fit page as on Quantify. Areas: Cu 2p3/2 35470 = 3.547 x 10000, C 1s 2780 = 0.278 x 10000: Cu 50 at.%.
// IDs: the faults of the two earlier attempts (a1-N, a2-N); the others are in librexps-filestest single.
namespace {
SampleFit cuAlone(std::mt19937 &g, double ratio = 0) {   // ratio > 0: a doublet model, its partner beyond the scan
    const auto peak = [](const char *name, const char *line, double be, double w) {
        Peak k;
        k.name = name, k.line = line, k.p[Centre] = Param::free(be, be - 1, be + 1), k.p[Fwhm] = Param::free(w, 0.8, 3);
        return k;
    };
    Sample s;
    s.name = "Cu alone";
    s.regions << make("C 1s", 279, 293, {{284.8, 1.3, 2780}}, 300, 0.01, 20, g) << make("Cu 2p", 925, 945, {{933.0, 1.4, 35470}}, 1500, 0.01, 20, g);
    Model c, cu;
    c.region = "C 1s", c.lo = 280, c.hi = 292, c.peaks << peak("C 1s A", "C 1s", 284.8, 1.3);
    cu.region = "Cu 2p", cu.lo = 926, cu.hi = 944, cu.peaks << peak(ratio > 0 ? "Cu 2p A" : "Cu 2p 3/2 A", "Cu 2p", 933.0, 1.4);   // one peak, no partner: ratio 0
    if (ratio > 0) cu.peaks[0].split = 19.8, cu.peaks[0].ratio = ratio;
    return fitSample(s, {{"C 1s", c}, {"Cu 2p", cu}});
}
SampleFit mixedCu() {   // a narrow Cu 2p scan fitted with a doublet model (ratio 0.5, partner beyond the scan) and a single Cu 2p3/2 peak
    std::mt19937 g(5);
    const auto peak = [](const char *name, const char *line, double be, double w) {
        Peak k;
        k.name = name, k.line = line, k.p[Centre] = Param::free(be, be - 1, be + 1), k.p[Fwhm] = Param::free(w, 0.8, 3);
        return k;
    };
    Sample s;
    s.name = "Cu mixed";
    s.regions << make("C 1s", 279, 293, {{284.8, 1.3, 2780}}, 300, 0.01, 400, g) << make("Cu 2p", 925, 945, {{932.8, 1.4, 20000}, {934.0, 1.6, 15470}}, 1500, 0.01, 20, g);
    Model c, cu;
    c.region = "C 1s", c.lo = 280, c.hi = 292, c.peaks << peak("C 1s A", "C 1s", 284.8, 1.3);
    cu.region = "Cu 2p", cu.lo = 926, cu.hi = 944, cu.peaks << peak("Cu 2p A", "Cu 2p", 932.8, 1.4) << peak("Cu 2p 3/2 B", "Cu 2p", 934.0, 1.6);
    cu.peaks[0].split = 19.8, cu.peaks[0].ratio = 0.5;
    return fitSample(s, {{"C 1s", c}, {"Cu 2p", cu}});
}
int regionOf(const SampleFit &f, const char *name) {
    for (int i = 0; i < f.data.size(); ++i) if (f.data[i].name == QLatin1String(name)) return i;
    return -1;
}
const std::map<std::string, std::function<void()>> &singleLine() {
    static const std::map<std::string, std::function<void()>> t{
        // attempt 1, fault 4 (kept as a regression test): a proposed Mn metal doublet has its partner 11.2 eV away, not 11.8
        {"a1-4-mn-metal-proposal", [] {
            std::mt19937 g(3);
            Sample s;
            s.name = "Mn metal";
            s.regions << make("C 1s", 279, 293, {{284.8, 1.3, 20000}}, 1500, 0.01, 1.3, g) << make("Mn 2p", 630, 662, {{638.8, 1.2, 40000, 11.2, 0.5}}, 3000, 0.01, 1.3, g);
            const SampleFit f = fitSample(s);
            const int i = regionOf(f, "Mn 2p");
            int n = 0;
            if (i >= 0) for (const Peak &k : f.fits[i].fit.model.peaks) if (k.split > 0 && k.p[Centre].value < 639.8) ++n, check(std::abs(k.split - 11.2) < 0.05, "Mn 2p metal: partner 11.2 eV away", k.split);
            check(n > 0, "a Mn 2p metal doublet proposed", n);
        }},
        // attempt 2, fault 4: the Fit page and Quantify give the same 50 at.% for Cu 2p3/2 alone
        {"a2-4-fit-page", [] {
            std::mt19937 g(5);
            const SampleFit f = cuAlone(g);
            const int i = regionOf(f, "Cu 2p");
            const double page = i >= 0 ? f.fits[i].fit.at : NAN;
            double peak = NAN;
            if (i >= 0) for (const Peak &k : f.fits[i].fit.model.peaks) if (k.name == "Cu 2p 3/2 A") peak = k.at;
            Sample t = toSample(f);
            checkSample(&t);   // as the window does on opening
            double quant = NAN;
            for (const TotalRow &r : assess(t).totals) if (r.line == "Cu 2p") quant = r.at;
            std::printf("  Fit page %.2f (peak %.2f), Quantify %.2f\n", page, peak, quant);
            check(std::abs(page - 50) < 1.5, "Fit page: Cu 50 at.%", page);
            check(std::abs(peak - 50) < 1.5, "Fit page, the peak: Cu 50 at.%", peak);
            check(std::abs(quant - 50) < 1.5, "Quantify: Cu 50 at.%", quant);
            check(std::abs(page - quant) < 0.1, "the same on both pages", page - quant);
        }},
        // attempt 2, fault 5: the uncertainty of Cu 2p3/2 alone has its spectrum: counting noise, background and fit; the species share is 50 %
        {"a2-5-uncertainty", [] {
            std::mt19937 g(5);
            Sample t = toSample(cuAlone(g));
            checkSample(&t);
            const Assessment a = assess(t);
            double sigma = NAN, own = NAN, at = NAN;
            for (const TotalRow &r : a.totals) if (r.line == "Cu 2p") sigma = r.sigma, own = r.own, at = r.at;
            std::printf("  Cu %.2f +- %.2f (own %.3f); %s\n", at, sigma, own, qPrintable(a.sigmaText));
            check(std::isfinite(sigma) && sigma > 0 && std::isfinite(own) && own > FactorSpread, "Cu 2p: an uncertainty with counting noise and fit in it", sigma);
            check(!a.sigmaText.contains("No spectrum"), "every line has its spectrum");
            double share = NAN;
            for (const Assigned &s : assignSample(t)) if (s.name == "Cu 2p 3/2 A") share = s.at;
            check(std::abs(share - 50) < 1.5, "species share of Cu 2p3/2 A: 50 %", share);
        }},
        // review of the fix, fault 1: the factor follows what the area holds. A doublet model (ratio 0.5) holds both lines, its partner beyond
        // the scan: whole factor; a single peak (ratio 0) the first line: its own. Fit page and Quantify both 50 at.%
        {"sf-1-fit-doublet", [] {
            for (const double ratio : {0.0, 0.5}) {
                std::mt19937 g(5);
                const SampleFit f = cuAlone(g, ratio);
                const int i = regionOf(f, "Cu 2p");
                const double page = i >= 0 ? f.fits[i].fit.at : NAN;
                double peak = NAN;
                if (i >= 0) for (const Peak &k : f.fits[i].fit.model.peaks) if (k.line == "Cu 2p") peak = k.at;
                Sample t = toSample(f);
                checkSample(&t);
                double quant = NAN;
                for (const TotalRow &r : assess(t).totals) if (r.line == "Cu 2p") quant = r.at;
                std::printf("  ratio %.1f: Fit page %.2f (peak %.2f), Quantify %.2f\n", ratio, page, peak, quant);
                check(std::abs(page - 50) < 1.5 && std::abs(peak - 50) < 1.5, "Fit page: Cu 50 at.%", page);
                check(std::abs(quant - 50) < 1.5, "Quantify: Cu 50 at.%", quant);
                check(std::abs(page - quant) < 0.1, "the same on both pages", page - quant);
            }
        }},
        // review of the fix, fault 4: Cu 3p under Al 2p is constrained from the whole Cu 2p, also when only 2p3/2 was measured and fitted as one
        // peak (completed to both, as the assessment does): the expected Cu 3p area is the same as with both lines measured
        {"sf-4-overlap-constraint", [] {
            const auto expect = [](bool both) {
                std::mt19937 g(9);
                const auto peak = [](const char *name, const char *line, double be, double w) {
                    Peak k;
                    k.name = name, k.line = line, k.p[Centre] = Param::free(be, be - 1, be + 1), k.p[Fwhm] = Param::free(w, 0.8, 3);
                    return k;
                };
                Sample s;
                s.name = both ? "Cu both" : "Cu 2p3/2 alone";
                s.regions << make("C 1s", 279, 293, {{284.8, 1.3, 2780}}, 300, 0.01, 20, g) << make("Cu 2p", 925, both ? 965 : 945, {{933.0, 1.4, 53210, 19.8, 0.5}}, 1500, 0.01, 20, g);
                std::mt19937 h(4);   // the same Al 2p data in both
                s.regions << make("Al 2p", 67, 85, {{74.3, 1.4, 3000, 0.44, 0.5}, {75.1, 2.4, 0.15 * 53210, 2.3, 0.5, Shape::Voigt, 0.7}}, 300, 0.01, 20, h);
                Model c, cu;
                c.region = "C 1s", c.lo = 280, c.hi = 292, c.peaks << peak("C 1s A", "C 1s", 284.8, 1.3);
                cu.region = "Cu 2p", cu.lo = 926, cu.hi = both ? 964 : 944, cu.peaks << peak(both ? "Cu 2p A" : "Cu 2p 3/2 A", "Cu 2p", 933.0, 1.4);
                if (both) cu.peaks[0].split = 19.8, cu.peaks[0].ratio = 0.5;
                const SampleFit f = fitSample(s, {{"C 1s", c}, {"Cu 2p", cu}});
                const int i = regionOf(f, "Al 2p");
                double a = NAN;
                if (i >= 0) for (const Expected &e : expected(f, i)) if (e.line == "Cu 3p" && e.from == "Cu 2p") a = e.area;
                return a;
            };
            const double one = expect(false), two = expect(true);
            std::printf("  Cu 3p expected: 2p3/2 alone %.0f, both lines %.0f\n", one, two);
            check(std::isfinite(one) && std::isfinite(two) && std::abs(one / two - 1) < 0.05, "Cu 3p expected from the whole Cu 2p in both", one / two);
        }},
        // review of the fix, fault 5: the survey check of an unmeasured C 1s divides survey areas only, so the whole factor: with Cu 2p3/2 alone
        // in its narrow scan the answer is the same as with both lines, for every size of the Cu signal in the survey
        {"sf-5-survey", [] {
            const auto part = [](bool both, double cu) {
                const auto peak = [](const char *name, const char *line, double be, double w) {
                    Peak k;
                    k.name = name, k.line = line, k.p[Centre] = Param::free(be, be - 1, be + 1), k.p[Fwhm] = Param::free(w, 0.8, 3);
                    return k;
                };
                Sample s;
                s.name = "survey";
                std::mt19937 h(7);   // the same survey in both
                const Region w = make("survey", 0, 1100, {{531.5, 2.8, 2000}, {687.9, 2.8, 2000}, {933.0, 2.8, cu, 19.8, 0.5}}, 600, 0, 20, h);
                for (int i = 0; i < w.be.size(); i += 5) s.survey << qMakePair(w.be[i], w.spec[i]);
                std::mt19937 g(11);
                s.regions << make("F 1s", 680, 696, {{687.9, 1.7, 5000}}, 400, 0.01, 1.3, g) << make("O 1s", 524, 538, {{531.5, 1.6, 7800}}, 400, 0.01, 1.3, g)
                          << make("Cu 2p", 925, both ? 965 : 945, {{933.0, 1.4, 53210, 19.8, 0.5}}, 1500, 0.01, 20, g);
                Model f, o, c;
                f.region = "F 1s", f.lo = 681, f.hi = 695, f.peaks << peak("F 1s A", "F 1s", 687.9, 1.7);
                o.region = "O 1s", o.lo = 525, o.hi = 537, o.peaks << peak("O 1s A", "O 1s", 531.5, 1.6);
                c.region = "Cu 2p", c.lo = 926, c.hi = both ? 964 : 944, c.peaks << peak(both ? "Cu 2p A" : "Cu 2p 3/2 A", "Cu 2p", 933.0, 1.4);
                if (both) c.peaks[0].split = 19.8, c.peaks[0].ratio = 0.5;
                return partOnly(fitSample(s, {{"F 1s", f}, {"O 1s", o}, {"Cu 2p", c}}));
            };
            int differ = 0, open = 0, absent = 0;
            for (double cu = 1e4; cu < 5e6; cu *= 1.4) {
                const QString a = part(false, cu), b = part(true, cu);
                differ += a != b, open += !b.isEmpty(), absent += b.isEmpty();
                if (a != b) std::printf("  Cu %.0f in the survey: 2p3/2 alone \"%s\", both \"%s\"\n", cu, qPrintable(a), qPrintable(b));
            }
            check(open > 0 && absent > 0, "the sizes tried cross the limit", open);
            check(differ == 0, "the same answer with 2p3/2 alone as with both lines", differ);
        }},
        // second review, agy 1: a user's file with only the first line's factor (Cu 2p3/2, no Cu 2p): the compound check still excludes a Cu
        // oxide when O 1s was measured there without a peak
        {"r2-agy1-evidence", [] {
            QTemporaryDir dir;
            QFile j(dir.path() + "/sp.json");
            j.open(QIODevice::WriteOnly);
            j.write(R"({"species": [{"name": "copper test oxide", "source": "test values", "sites": [{"line": "Cu 2p", "label": "", "be": 933.6, "lo": 933.0, "hi": 934.2, "n": 1}, {"line": "O 1s", "label": "", "be": 529.7, "lo": 529.2, "hi": 530.2, "n": 1}]}]})");
            j.close();
            QString why;
            check(loadSpeciesFile(dir.path() + "/sp.json", &why), "species file read", 0);
            const QMap<QString, double> was = rsf();
            rsf().remove("Cu 2p"), rsf()["Cu 2p3/2"] = 3.547;
            std::mt19937 g(5);
            const auto peak = [](const char *name, const char *line, double be, double w) {
                Peak k;
                k.name = name, k.line = line, k.p[Centre] = Param::free(be, be - 1, be + 1), k.p[Fwhm] = Param::free(w, 0.8, 3);
                return k;
            };
            Sample s;
            s.name = "Cu oxide check";
            s.regions << make("C 1s", 279, 293, {{284.8, 1.3, 2780}}, 300, 0.01, 20, g) << make("Cu 2p", 925, 945, {{933.6, 1.4, 35470}}, 1500, 0.01, 20, g)
                      << make("O 1s", 522, 538, {}, 300, 0.01, 20, g);
            Model c, cu;
            c.region = "C 1s", c.lo = 280, c.hi = 292, c.peaks << peak("C 1s A", "C 1s", 284.8, 1.3);
            cu.region = "Cu 2p", cu.lo = 926, cu.hi = 944, cu.peaks << peak("Cu 2p 3/2 A", "Cu 2p", 933.6, 1.4);
            const SampleFit f = fitSample(s, {{"C 1s", c}, {"Cu 2p", cu}});
            const int i = regionOf(f, "Cu 2p");
            Evidence e = Evidence::NoWord;
            if (i >= 0 && f.fits[i].fit.ok) e = evidence(f, i, f.fits[i].fit.model.peaks[0], "copper test oxide", 0);
            rsf() = was;
            loadSpeciesFile(QStringLiteral(SPECIES_TEST), &why);
            check(e == Evidence::Excluded, "the Cu oxide excluded by the empty O 1s", int(e));
        }},
        // agy 3: a doublet model and a single peak of one first line measured alone: the uncertainty takes each peak's own factor. The same
        // data fitted with two single peaks give the same uncertainty of C 1s
        {"r2-agy3-mixed-uncertainty", [] {
            const auto run = [](bool mixed) {
                std::mt19937 g(5);
                const auto peak = [](const char *name, const char *line, double be, double w) {
                    Peak k;
                    k.name = name, k.line = line, k.p[Centre] = Param::free(be, be - 1, be + 1), k.p[Fwhm] = Param::free(w, 0.8, 3);
                    return k;
                };
                Sample s;
                s.name = "Cu two";
                s.regions << make("C 1s", 279, 293, {{284.8, 1.3, 2780}}, 300, 0.01, 400, g) << make("Cu 2p", 925, 945, {{932.8, 1.4, 20000}, {934.0, 1.6, 15470}}, 1500, 0.01, 20, g);
                Model c, cu;
                c.region = "C 1s", c.lo = 280, c.hi = 292, c.peaks << peak("C 1s A", "C 1s", 284.8, 1.3);
                cu.region = "Cu 2p", cu.lo = 926, cu.hi = 944, cu.peaks << peak(mixed ? "Cu 2p A" : "Cu 2p 3/2 A", "Cu 2p", 932.8, 1.4) << peak("Cu 2p 3/2 B", "Cu 2p", 934.0, 1.6);
                if (mixed) cu.peaks[0].split = 19.8, cu.peaks[0].ratio = 0.5;
                const SampleFit f = fitSample(s, {{"C 1s", c}, {"Cu 2p", cu}});
                const int i = regionOf(f, "C 1s");
                return i >= 0 ? std::pair(f.fits[i].fit.at, f.fits[i].fit.atErr) : std::pair(double(NAN), double(NAN));
            };
            const auto [a1, e1] = run(true);
            const auto [a2, e2] = run(false);
            std::printf("  C 1s: doublet + single %.2f +- %.3f, two single %.2f +- %.3f\n", a1, e1, a2, e2);
            check(std::abs(a1 - a2) < 0.2, "the same at.% of C", a1 - a2);
            check(std::isfinite(e1) && std::isfinite(e2) && std::abs(e1 / e2 - 1) < 0.03, "the same uncertainty of C", e1 / e2);
        }},
        // codex 4: with a user's first-line factor (Cu 2p3/2 4.0) Fit and Quantify agree for a doublet model (ratio 0.5) as for a single
        // peak: the first line's own factor on the first line's area. Cu 100 x (35470/4)/(35470/4 + 10000) = 47.0 at.%
        {"r2-codex4-user-first-factor", [] {
            const QMap<QString, double> was = rsf();
            rsf()["Cu 2p3/2"] = 4.0;
            const double want = 100 * (35470 / 4.0) / (35470 / 4.0 + 10000);
            for (const double ratio : {0.0, 0.5}) {
                std::mt19937 g(5);
                const SampleFit f = cuAlone(g, ratio);
                const int i = regionOf(f, "Cu 2p");
                const double page = i >= 0 ? f.fits[i].fit.at : NAN;
                Sample t = toSample(f);
                checkSample(&t);
                double quant = NAN;
                for (const TotalRow &r : assess(t).totals) if (r.line == "Cu 2p") quant = r.at;
                std::printf("  ratio %.1f: Fit page %.2f, Quantify %.2f (want %.2f)\n", ratio, page, quant, want);
                check(std::abs(page - quant) < 0.1, "the same on both pages", page - quant);
                check(std::abs(quant - want) < 1.5, "Cu 47 at.% with the user's 4.0", quant);
            }
            rsf() = was;
        }},
        // codex 5: a scan named "I 3d 5/2" fitted with "I 3d5/2 A", only I 3d5/2 4.0 in the user's file: the Fit page counts it as Quantify
        // does (I 50 at.%), not as background
        {"r2-codex5-fit-conversion", [] {
            const QMap<QString, double> was = rsf();
            rsf()["I 3d5/2"] = 4.0;
            std::mt19937 g(5);
            const auto peak = [](const char *name, const char *line, double be, double w) {
                Peak k;
                k.name = name, k.line = line, k.p[Centre] = Param::free(be, be - 1, be + 1), k.p[Fwhm] = Param::free(w, 0.8, 3);
                return k;
            };
            Sample s;
            s.name = "I alone";
            s.regions << make("C 1s", 279, 293, {{284.8, 1.3, 2780}}, 300, 0.01, 20, g) << make("I 3d 5/2", 612, 626, {{619.0, 1.4, 40000}}, 1500, 0.01, 20, g);
            Model c, io;
            c.region = "C 1s", c.lo = 280, c.hi = 292, c.peaks << peak("C 1s A", "C 1s", 284.8, 1.3);
            io.region = "I 3d 5/2", io.lo = 613, io.hi = 625, io.peaks << peak("I 3d5/2 A", "I 3d", 619.0, 1.4);
            const SampleFit f = fitSample(s, {{"C 1s", c}, {"I 3d 5/2", io}});
            const int i = regionOf(f, "I 3d");
            const double page = i >= 0 ? f.fits[i].fit.at : NAN;
            Sample t = toSample(f);
            checkSample(&t);
            double quant = NAN;
            for (const TotalRow &r : assess(t).totals) if (r.line == "I 3d") quant = r.at;
            rsf() = was;
            std::printf("  scan %s: Fit page %.2f, Quantify %.2f\n", i >= 0 ? qPrintable(f.data[i].name) : "not renamed", page, quant);
            check(std::abs(page - 50) < 1.5 && std::abs(quant - 50) < 1.5, "I 50 at.% on both pages", page);
        }},
        // third review, codex 6: Quantify's uncertainty of a first line measured alone, fitted with a doublet model (area 150, ratio 0.5, sd 15;
        // its partner beyond the scan) and a single first-line peak (area 100, no uncertainty): of the first-line areas Quantify reads,
        // 10 / 200 = 5 %, not 15 / 250
        {"r3-codex6-quantify-noise", [] {
            SampleFit f = mixedCu();
            const int i = regionOf(f, "Cu 2p");
            if (i < 0 || !f.fits[i].fit.ok || f.fits[i].fit.model.peaks.size() != 2) { check(false, "Cu 2p fitted with two peaks", i); return; }
            Fit &cu = f.fits[i].fit;
            cu.model.peaks[0].p[Area].value = 150, cu.model.peaks[1].p[Area].value = 100;
            cu.areaCov = {{225, 0}, {0, 0}}, cu.noiseCov.clear(), cu.tried.clear();
            const Region r = toRegion(f.data[i], cu);
            const int a = int(r.errors.lines.indexOf(QStringLiteral("Cu 2p")));
            const double rel = a >= 0 ? std::sqrt(r.errors.noise[a][a]) : NAN;
            std::printf("  relative noise of Cu 2p: %.4f (want 0.05)\n", rel);
            check(std::abs(rel - 0.05) < 1e-9, "5 % of the first-line areas", rel);
        }},
        // codex 7: the same model, another background changes the areas from (150, 100) to (120, 130): the raw total stays 250, the first-line
        // total Quantify counts goes from 200 to 210. The range of the at.% over the backgrounds shows that
        {"r3-codex7-background-range", [] {
            SampleFit f = mixedCu();
            const int i = regionOf(f, "Cu 2p");
            if (i < 0 || !f.fits[i].fit.ok || f.fits[i].fit.model.peaks.size() != 2) { check(false, "Cu 2p fitted with two peaks", i); return; }
            for (Proposal &p : f.fits) p.fit.byBack.clear(), p.fit.byBackAreas.clear(), p.fit.tried.clear(), p.fit.low = p.fit.high = NAN;
            Fit &cu = f.fits[i].fit;
            auto &ps = cu.model.peaks;
            ps[0].p[Area].value = 150, ps[1].p[Area].value = 100;
            for (Peak &k : ps) k.areaT = k.p[Area].value * k.perArea;
            cu.total = cu.low = cu.high = 250;
            cu.tried = {Fit::Tried{1.0, {{QStringLiteral("Cu 2p"), 250.0}}, {120.0, 130.0}}};
            amountsAgain(&f);
            const double at = cu.at / 100, m0 = 150 * ps[0].perArea / 1.5 + 100 * ps[1].perArea, m1 = 120 * ps[0].perArea / 1.5 + 130 * ps[1].perArea;
            const double q = at * m1 / m0, want = 100 * q / (1 - at + q);
            std::printf("  Cu 2p %.3f at.%%, over the backgrounds %.3f-%.3f (want %.3f-%.3f)\n", cu.at, cu.atLow, cu.atHigh, cu.at, want);
            check(std::abs(cu.atLow - cu.at) < 1e-9 && std::abs(cu.atHigh - want) < 1e-9 && want > 1.03 * cu.at, "the range follows the first-line total", cu.atHigh - want);
        }},
        // fourth review, codex 3: the same model; an accepted simpler background keeps only the doublet, at area 210 (its peaks: the first of
        // this fit). Its first-line amount is 210 / 1.5 = 140 against 200: the range reaches down to it, it is not skipped
        {"r4-codex3-background-range", [] {
            SampleFit f = mixedCu();
            const int i = regionOf(f, "Cu 2p");
            if (i < 0 || !f.fits[i].fit.ok || f.fits[i].fit.model.peaks.size() != 2) { check(false, "Cu 2p fitted with two peaks", i); return; }
            for (Proposal &p : f.fits) p.fit.byBack.clear(), p.fit.byBackAreas.clear(), p.fit.tried.clear(), p.fit.low = p.fit.high = NAN;
            Fit &cu = f.fits[i].fit;
            auto &ps = cu.model.peaks;
            ps[0].p[Area].value = 150, ps[1].p[Area].value = 100;
            for (Peak &k : ps) k.areaT = k.p[Area].value * k.perArea;
            cu.total = cu.high = 250, cu.low = 210;
            cu.tried = {Fit::Tried{1.0, {{QStringLiteral("Cu 2p"), 210.0}}, {210.0}, {0}}};
            amountsAgain(&f);
            const double at = cu.at / 100, m0 = 150 * ps[0].perArea / 1.5 + 100 * ps[1].perArea, m1 = 210 * ps[0].perArea / 1.5;
            const double q = at * m1 / m0, want = 100 * q / (1 - at + q);
            std::printf("  Cu 2p %.3f at.%%, over the backgrounds %.3f-%.3f (want %.3f-%.3f)\n", cu.at, cu.atLow, cu.atHigh, want, cu.at);
            check(std::abs(cu.atLow - want) < 1e-9 && std::abs(cu.atHigh - cu.at) < 1e-9 && want < 0.8 * cu.at, "the range reaches the simpler model's first-line amount", cu.atLow - want);
        }},
        // codex 4: Quantify's background covariance of the same: one accepted reduced model (weight 1, doublet 210) gives (140 - 200)^2 / 2
        // = 1800, not (210 - 250)^2 / 2 = 800; with a second background of the whole model (120, 130: 210) (3600 + 100) / 3
        {"r4-codex4-background-cov", [] {
            SampleFit f = mixedCu();
            const int i = regionOf(f, "Cu 2p");
            if (i < 0 || !f.fits[i].fit.ok || f.fits[i].fit.model.peaks.size() != 2) { check(false, "Cu 2p fitted with two peaks", i); return; }
            Fit &cu = f.fits[i].fit;
            cu.model.peaks[0].p[Area].value = 150, cu.model.peaks[1].p[Area].value = 100;
            cu.areaCov = {{0, 0}, {0, 0}}, cu.noiseCov.clear();
            const Fit::Tried reduced{1.0, {{QStringLiteral("Cu 2p"), 210.0}}, {210.0}, {0}}, whole{1.0, {{QStringLiteral("Cu 2p"), 250.0}}, {120.0, 130.0}};
            for (const auto &[tried, want] : {std::pair(QVector<Fit::Tried>{reduced}, 1800.0), std::pair(QVector<Fit::Tried>{reduced, whole}, 3700.0 / 3)}) {
                cu.tried = tried;
                const Region r = toRegion(f.data[i], cu);
                const int a = int(r.errors.lines.indexOf(QStringLiteral("Cu 2p")));
                const double v = a >= 0 ? r.errors.shape[a][a] * 200 * 200 : NAN;
                std::printf("  %d backgrounds: variance of the first-line amount %.2f (want %.2f)\n", int(tried.size()), v, want);
                check(std::abs(v - want) < 1e-6 * want, "the background variance of the first-line amounts", v - want);
            }
        }},
        // agy 2: the same background under all lines on the first-line amounts (byBackAreas): Cu (150, 100) -> (120, 130), its first-line
        // amount 200 -> 210, its raw total unchanged. C and Cu move by it. The line of the scan is read as Peak::line names it (regionLine)
        {"r4-agy2-same-background", [] {
            SampleFit f = mixedCu();
            const int i = regionOf(f, "Cu 2p"), c = regionOf(f, "C 1s");
            if (i < 0 || c < 0 || !f.fits[i].fit.ok || f.fits[i].fit.model.peaks.size() != 2) { check(false, "Cu 2p fitted with two peaks", i); return; }
            for (Proposal &p : f.fits) p.fit.byBack.clear(), p.fit.byBackAreas.clear(), p.fit.tried.clear(), p.fit.low = p.fit.high = NAN;
            Fit &cu = f.fits[i].fit;
            auto &ps = cu.model.peaks;
            ps[0].p[Area].value = 150, ps[1].p[Area].value = 100;
            for (Peak &k : ps) k.areaT = k.p[Area].value * k.perArea;
            cu.total = 250, cu.byBack[QStringLiteral("linear")] = 250, cu.byBackAreas[QStringLiteral("linear")] = {120, 130};
            amountsAgain(&f);
            const Fit &cf = f.fits[c].fit;
            const double ratio = (120 * ps[0].perArea / 1.5 + 130 * ps[1].perArea) / (150 * ps[0].perArea / 1.5 + 100 * ps[1].perArea);
            const double all = 1 + cu.at / 100 * (ratio - 1), cLow = cf.at / all, cuHigh = cu.at * ratio / all;
            std::printf("  C %.3f (low %.3f, want %.3f), Cu %.3f (high %.3f, want %.3f)\n", cf.at, cf.atLow, cLow, cu.at, cu.atHigh, cuHigh);
            check(std::abs(cf.atLow - cLow) < 1e-9 && std::abs(cu.atHigh - cuHigh) < 1e-9 && ratio > 1.03, "both follow the first-line amount", cf.atLow - cLow);
        }},
    };
    return t;
}
}  // namespace

int main(int argc, char **argv) {
#ifdef __linux__
    const rlimit most{rlim_t(8) << 30, rlim_t(8) << 30};   // a loop without an end fails here and does not fill the computer's memory
    setrlimit(RLIMIT_AS, &most);
#endif
    QCoreApplication app(argc, argv);
    if (QString why; !loadSpeciesFile(QStringLiteral(SPECIES_TEST), &why)) { std::printf("%s\n", qPrintable(why)); return 1; }
    const bool study = argc > 1 && std::string(argv[1]) == "study";
    if (study && qEnvironmentVariable("LIBREXPS_FIT_STUDY") != QLatin1String("1")) {
        std::printf("skipped: set LIBREXPS_FIT_STUDY=1 to run the statistics on many spectra (many minutes)\n");
        return 77;
    }
    if (argc > 1 && !study) {
        if (std::string(argv[1]) == "names" && argc > 2) { sameNames(argv[2]); std::printf(failures ? "%d FAILED\n" : "all passed\n", failures); return failures ? 1 : 0; }
        if (std::string(argv[1]) == "demo" && argc > 2) { demo(argv[2]); return failures; }   // files for screenshots
        if (std::string(argv[1]) == "uncertainty") { uncertainty(argc > 2 ? std::atoi(argv[2]) : 300, argc > 3 ? argv[3] : ""); std::printf(failures ? "%d FAILED\n" : "all passed\n", failures); return failures ? 1 : 0; }
        if (std::string(argv[1]) == "lines") { otherLines(); std::printf(failures ? "%d FAILED\n" : "all passed\n", failures); return failures ? 1 : 0; }
        if (std::string(argv[1]) == "elements") { otherElements(argc > 2 ? argv[2] : "", argc > 3 ? std::atoi(argv[3]) : 1); std::printf(failures ? "%d FAILED\n" : "all passed\n", failures); return failures ? 1 : 0; }
        if (std::string(argv[1]) == "elsewhere") { openedElements(); std::printf(failures ? "%d FAILED\n" : "all passed\n", failures); return failures ? 1 : 0; }
        if (std::string(argv[1]) == "answers") { answerTexts(); std::printf(failures ? "%d FAILED\n" : "all passed\n", failures); return failures ? 1 : 0; }
        if (std::string(argv[1]) == "beside") { besideOthers(argc > 2 ? argv[2] : ""); std::printf(failures ? "%d FAILED\n" : "all passed\n", failures); return failures ? 1 : 0; }
        if (std::string(argv[1]) == "lacking") { lacking(); std::printf(failures ? "%d FAILED\n" : "all passed\n", failures); return failures ? 1 : 0; }
        if (std::string(argv[1]) == "headings") { headings(); std::printf(failures ? "%d FAILED\n" : "all passed\n", failures); return failures ? 1 : 0; }
        if (std::string(argv[1]) == "empty") { emptyPeak(); std::printf(failures ? "%d FAILED\n" : "all passed\n", failures); return failures ? 1 : 0; }
        if (std::string(argv[1]) == "part") { partOfSample(); std::printf(failures ? "%d FAILED\n" : "all passed\n", failures); return failures ? 1 : 0; }
        if (std::string(argv[1]) == "deciding") { deciding(); std::printf(failures ? "%d FAILED\n" : "all passed\n", failures); return failures ? 1 : 0; }
        if (std::string(argv[1]) == "shaken") { weakMisfit(), grows(); std::printf(failures ? "%d FAILED\n" : "all passed\n", failures); return failures ? 1 : 0; }
        if (std::string(argv[1]) == "saved") { chosenSaved(), restsOnChosen(), shareOfCounted(), grows(), onlyCarbon(), singularSum(); std::printf(failures ? "%d FAILED\n" : "all passed\n", failures); return failures ? 1 : 0; }
        if (std::string(argv[1]) == "opened") { openedAgain(argc > 2 ? std::atoi(argv[2]) : 0, argc > 3 ? std::atoi(argv[3]) : 7); std::printf(failures ? "%d FAILED\n" : "all passed\n", failures); return failures ? 1 : 0; }
        if (std::string(argv[1]) == "unusable") { unusable(); std::printf(failures ? "%d FAILED\n" : "all passed\n", failures); return failures ? 1 : 0; }
        if (std::string(argv[1]) == "edited") { followsEdited(); std::printf(failures ? "%d FAILED\n" : "all passed\n", failures); return failures ? 1 : 0; }
        if (std::string(argv[1]) == "rests") { restsOnChosen(); return failures; }
        if (std::string(argv[1]) == "single") {
            const auto &t = singleLine();
            const std::string id = argc > 2 ? argv[2] : "";
            if (!t.count(id)) { std::printf("single: a1-4-mn-metal-proposal a2-4-fit-page a2-5-uncertainty sf-1-fit-doublet sf-4-overlap-constraint sf-5-survey r2-agy1-evidence r2-agy3-mixed-uncertainty r2-codex4-user-first-factor r2-codex5-fit-conversion r3-codex6-quantify-noise r3-codex7-background-range r4-codex3-background-range r4-codex4-background-cov r4-agy2-same-background\n"); return 2; }
            t.at(id)();
            std::printf(failures ? "%d FAILED\n" : "all passed\n", failures);
            return failures ? 1 : 0;
        }
        if (std::string(argv[1]) == "twice") { twice(); std::printf(failures ? "%d FAILED\n" : "all passed\n", failures); return failures ? 1 : 0; }
        if (std::string(argv[1]) == "pages") { bothPages(argc > 2 ? std::atoi(argv[2]) : 100, argc > 3 ? unsigned(std::atoi(argv[3])) : 1, argc > 4); std::printf(failures ? "%d FAILED\n" : "all passed\n", failures); return failures ? 1 : 0; }
        if (std::string(argv[1]) == "derived") { derived(); std::printf(failures ? "%d FAILED\n" : "all passed\n", failures); return failures ? 1 : 0; }
        if (std::string(argv[1]) == "readers") { readers(); std::printf(failures ? "%d FAILED\n" : "all passed\n", failures); return failures ? 1 : 0; }
        if (std::string(argv[1]) == "third") { thirdPeak(); std::printf(failures ? "%d FAILED\n" : "all passed\n", failures); return failures ? 1 : 0; }
        if (std::string(argv[1]) == "noamount") { noAmount(); std::printf(failures ? "%d FAILED\n" : "all passed\n", failures); return failures ? 1 : 0; }
        if (std::string(argv[1]) == "excluded") { excluded(argc > 2 ? std::atoi(argv[2]) : 2); std::printf(failures ? "%d FAILED\n" : "all passed\n", failures); return failures ? 1 : 0; }
        if (std::string(argv[1]) == "foreign") { foreignRows(false); std::printf(failures ? "%d FAILED\n" : "all passed\n", failures); return failures ? 1 : 0; }
        if (std::string(argv[1]) == "tables") { tables(); std::printf(failures ? "%d FAILED\n" : "all passed\n", failures); return failures ? 1 : 0; }
        if (std::string(argv[1]) == "reopened") { foreignRows(true); std::printf(failures ? "%d FAILED\n" : "all passed\n", failures); return failures ? 1 : 0; }
        if (std::string(argv[1]) == "unnamed") { unnamed(); std::printf(failures ? "%d FAILED\n" : "all passed\n", failures); return failures ? 1 : 0; }
        if (std::string(argv[1]) == "same") { sameVerdict(); std::printf(failures ? "%d FAILED\n" : "all passed\n", failures); return failures ? 1 : 0; }
        if (std::string(argv[1]) == "bent") { bentBackgrounds(); std::printf(failures ? "%d FAILED\n" : "all passed\n", failures); return failures ? 1 : 0; }
        if (std::string(argv[1]) == "sodium") { sodiumBeside(); std::printf(failures ? "%d FAILED\n" : "all passed\n", failures); return failures ? 1 : 0; }
        if (std::string(argv[1]) == "noise") { randomNumbers(); std::printf(failures ? "%d FAILED\n" : "all passed\n", failures); return failures ? 1 : 0; }
        if (std::string(argv[1]) == "cases") { misfits(), leaving(), halves(), scanEnds(); std::printf(failures ? "%d FAILED\n" : "all passed\n", failures); return failures ? 1 : 0; }
        if (std::string(argv[1]) == "stop") { stopping(); return failures; }
        if (std::string(argv[1]) == "rules") { rules(argc > 2 ? argv[2] : ""); std::printf(failures ? "%d FAILED\n" : "all passed\n", failures); return failures ? 1 : 0; }
        const int n = std::atoi(argv[1]);
        if (argc > 2 && std::string(argv[2]) == "shapes") { shapes(n, argc > 3 ? std::atoi(argv[3]) : 0); return 0; }
        if (argc > 2 && std::string(argv[2]) == "3p") { metals(n, argc > 3 ? unsigned(std::atoi(argv[3])) : 1, false); return 0; }
        if (argc > 2 && std::string(argv[2]) == "K") { potassium(n, argc > 3 ? unsigned(std::atoi(argv[3])) : 1, false); return 0; }
        if (argc > 2 && std::string(argv[2]) == "C") { carbon(n, argc > 3 ? unsigned(std::atoi(argv[3])) : 1, false); return 0; }
        if (argc > 2 && std::string(argv[2]) == "U") { charging(n, argc > 3 ? unsigned(std::atoi(argv[3])) : 1, false); return 0; }
        if (argc > 2 && std::string(argv[2]) == "mixed") { mixed(n, argc > 3 ? unsigned(std::atoi(argv[3])) : 1); return 0; }
        if (argc > 2 && std::string(argv[2]) == "ideal") { mixed(n, argc > 3 ? unsigned(std::atoi(argv[3])) : 1, true); return 0; }
        const unsigned seed = argc > 2 ? unsigned(std::atoi(argv[2])) : 1;
        coverage(n, seed, false);
        proposals(argc > 3 ? std::atoi(argv[3]) : n / 5, seed + 1000, false);
        return 0;
    }
    // shapes: area 1 and FWHM w
    QVector<double> e;
    for (double x = -400; x <= 400; x += 0.01) e << x;
    for (Shape s : {Shape::Product, Shape::Sum, Shape::Voigt})
        for (double m : {0.0, 0.3, 0.7, 1.0}) {
            const auto y = shapeCurve(s, e, 0, 1.3, m);
            double area = 0, lo = 0;
            const double top = *std::max_element(y.cbegin(), y.cend());
            for (int i = 0; i < y.size(); ++i) { area += y[i] * 0.01; if (lo == 0 && y[i] > top / 2) lo = e[i]; }
            const double tails = m > 0 ? 0.003 : 1e-6;   // Lorentzian tails beyond 400 eV
            check(std::abs(area - 1) < tails, "area of a shape", area);
            check(std::abs(-2 * lo - 1.3) < 0.02, "FWHM of a shape", -2 * lo);
        }
    {
        const auto y = shapeCurve(Shape::Tail, e, 0, 1.0, 0, 0.15, 8);
        double area = 0, mean = 0;
        for (int i = 0; i < y.size(); ++i) area += y[i] * 0.01, mean += y[i] * 0.01 * e[i];
        check(std::abs(area - 1) < 1e-3, "area of the tail shape", area);
        check(std::abs(mean - 0.15 * 8) < 0.02, "mean of the tail shape", mean);   // of a gamma distribution
    }
    coverage(40, 7, true);
    proposals(4, 8, true);
    std::mt19937 rng(3);
    {   // backgrounds on one peak without much noise: every type gives the area within 5 %
        const Region r = make("C 1s", 280, 294, {{285, 1.2, 50000}}, 3000, 0.01, 50, rng);
        for (const char *t : {"shirley", "shirley-static", "tougaard", "linear"}) {
            Model m = model(r, {{285, 1.2, 50000}}, false);
            m.back.type = QLatin1String(t);
            const Fit f = fitRegion(r, m);
            check(f.ok && std::abs(f.total / 50000 - 1) < 0.05, t, f.total);
        }
    }
    {   // the uncertainty of the shape: values unchanged, never smaller, at least that of a fit with m and slope free around their expected values
        const std::vector<True> t{{284.8, 1.2, 12000}, {286.2, 1.2, 4000}};
        const Region r = make("C 1s", 280, 294, t, 1500, 0.02, 1.3, rng);
        const Model m = model(r, t, true);
        const Fit f = fitRegion(r, m);
        Fit g = f;
        shapeSpread(r, &g);
        Model wide = f.model;
        for (int i = 0; i < 2; ++i) wide.peaks[i].p[Mix] = i ? Param::tied(wide.peaks[0].name, 1) : Param::free(0.3, -1, 1);
        wide.peaks[0].p[Mix].prior = 0.3, wide.peaks[0].p[Mix].priorErr = 0.25;
        Param &sl = wide.back.p[Slope];
        sl = Param::free(0, -1e9, 1e9), sl.prior = 0, sl.priorErr = 15;
        const Fit h = fitRegion(r, wide);
        check(std::abs(g.noiseErr / f.totalErr - 1) < 1e-12, "uncertainty without the shape kept", g.noiseErr);
        check(g.total == f.total && g.model.peaks[1].p[Centre].value == f.model.peaks[1].p[Centre].value, "values unchanged by the shape");
        for (int i = 0; i < 2; ++i) {
            for (int q : {int(Centre), int(Fwhm), int(Area)}) check(g.model.peaks[i].p[q].err >= f.model.peaks[i].p[q].err, "uncertainty with the shape not smaller", g.model.peaks[i].p[q].err);
            check(g.model.peaks[i].p[Area].err > 0.98 * h.model.peaks[i].p[Area].err, "at least that with m and slope free", g.model.peaks[i].p[Area].err / h.model.peaks[i].p[Area].err);
            check(std::abs(g.areaCov[i][i] / std::pow(g.model.peaks[i].p[Area].err, 2) - 1) < 1e-6, "area covariance and uncertainty agree", g.areaCov[i][i]);
        }
        check(h.totalErr > 1.05 * f.totalErr && g.totalErr > 0.98 * h.totalErr && g.totalErr < 0.05 * g.total, "total with the shape", g.totalErr / f.totalErr);
        Model apart = m;   // one m for both, as linked: the same as two fixed at one value
        apart.peaks[1].p[Mix] = Param::tied(apart.peaks[0].name, 1);
        Fit one = fitRegion(r, apart);
        shapeSpread(r, &one);
        check(std::abs(one.totalErr / g.totalErr - 1) < 1e-3 && std::abs(one.model.peaks[1].p[Area].err / g.model.peaks[1].p[Area].err - 1) < 1e-3, "components with one fixed m", one.totalErr / g.totalErr);
        Model all = f.model;   // everything fixed: nothing to state, no crash
        for (Peak &k : all.peaks) for (Param &q : k.p) q.tie.clear(), q.fixed = true, q.err = NAN;
        for (Param &q : all.back.p) q.fixed = true;
        Fit fix = fitRegion(r, all);
        shapeSpread(r, &fix);
        check(fix.ok && !std::isfinite(fix.model.peaks[0].p[Area].err), "a model with every value fixed");
    }
    {   // peaks of another shape than the fit assumes: 2 standard deviations hold them only with the uncertainty of the shape
        int in = 0, was = 0;
        const int n = 40;
        for (int i = 0; i < n; ++i) {
            const Region r = make("F 1s", 680, 694, {{685.1, 1.5, 30000, 0, 0, Shape::Voigt, i % 2 ? 0.3 : 0.1}}, 3000, 0.02, 1.3, rng, false, i % 4 < 2 ? 15 : 0);
            Fit f = fitRegion(r, model(r, {{685.1, 1.5, 30000}}, false));
            was += std::abs(f.total - 30000) < 2 * f.totalErr;
            shapeSpread(r, &f);
            in += std::abs(f.total - 30000) < 2 * f.totalErr;
        }
        check(in >= 34 && was < in, "another shape within 2 standard deviations", in);
        std::printf("Another shape than assumed: within 2 standard deviations %d of %d, from the noise alone %d\n", in, n, was);
    }
    {   // counts per cps from the scatter
        Region r = make("C 1s", 270, 300, {{285, 1.2, 20000}}, 1500, 0.01, 4, rng);
        check(std::abs(countsPerCps(r) / 4 - 1) < 0.35, "counts per cps", countsPerCps(r));
    }
    {   // ties: positions at a distance, an area from another region; save, open again, the checks run on it
        Sample s;
        s.name = "synthetic";
        s.survey << qMakePair(100.0, 5.0) << qMakePair(101.0, 6.0);
        s.regions << make("Fe 2p", 700, 735, {{711, 3, 30000, 13.1, 0.5}}, 4000, 0.02, 1.3, rng)
                  << make("Li 1s", 48, 62, {{55.2, 1.5, 700}, {56.0, 3, 3000}}, 300, 0.01, 1.3, rng)
                  << make("C 1s", 280, 294, {{284.8, 1.2, 12000}, {286.4, 1.2, 4000}}, 1500, 0.02, 1.3, rng);
        QMap<QString, Model> ms;
        ms["Fe 2p"] = model(s.regions[0], {{711, 3, 0, 13.1, 0.5}}, false);
        Model li = model(s.regions[1], {{55.2, 1.5, 0}, {56.0, 3, 0}}, false);
        li.peaks[1].line = "Fe 3p", li.peaks[1].name = "Fe 3p";
        li.peaks[1].p[Area] = Param::tied("Fe 2p 1", 0.1);
        li.peaks[1].p[Area].tieRegion = "Fe 2p";
        ms["Li 1s"] = li;
        Model c = model(s.regions[2], {{284.8, 1.2, 0}, {286.4, 1.2, 0}}, true);
        c.peaks[1].p[Centre] = Param::tied("C 1s 1", 1.6);
        ms["C 1s"] = c;
        const SampleFit f = fitSample(s, ms);
        const Fit &g = f.fits[1].fit;
        check(g.ok && std::abs(g.model.peaks[1].p[Area].value - 0.1 * f.fits[0].fit.total) < 0.3 * f.fits[0].fit.totalErr, "area from another region", g.model.peaks[1].p[Area].value);
        check(std::abs(g.total - 700) < 4 * g.totalErr, "Li 1s beside Fe 3p", g.total);
        const auto &cp = f.fits[2].fit.model.peaks;
        check(std::abs(cp[1].p[Centre].value - cp[0].p[Centre].value - 1.6) < 1e-9, "position at a distance");
        QTemporaryDir dir;
        const QString path = dir.filePath("fit.json");
        QString err;
        check(save(path, {f}, &err), "save");
        QStringList errors;
        QVector<Sample> back = loadSamples({path}, &errors);
        check(back.size() == 1 && back[0].regions.size() == 3 && errors.isEmpty(), "open again");
        if (back.size() == 1) {
            check(back[0].survey == s.survey, "the survey again");
            const Sample was = toSample(f);
            for (int i = 0; i < 3; ++i) {
                const auto x = was.regions[i].components(), y = back[0].regions[i].components();
                check(x.size() == y.size() && std::abs(x[0].area / y[0].area - 1) < 1e-6, "the same curves again", y.isEmpty() ? 0 : y[0].area);
            }
            check(back[0].regions[0].hasFit() && doubletPairs(back[0].regions[0].components(), "Fe 2p")["Fe 2p"].pairs.size() == 1, "the doublet is seen by the checks");
            checkSample(&back[0]);
            for (const Finding &q : back[0].findings) check(q.level != Finding::Stop, "a Stop on a good fit");
        }
        QMap<QString, Model> again;
        check(loadModels(path, &again, &err) && again.size() == 3 && again["Li 1s"].peaks[1].p[Area].tieRegion == "Fe 2p", "models again");
        const SampleFit h = fitSample(s, again);
        for (int i = 0; i < 3; ++i) check(std::abs(h.fits[i].fit.total / f.fits[i].fit.total - 1) < 1e-3, "the same fit from the saved model", h.fits[i].fit.total);
        const SampleFit fromFit = fitSample(back[0], {}, false);   // an existing fit as the start
        for (int i = 0; i < 3; ++i) check(fromFit.fits[i].fit.ok, "from the fit in the file");
    }
    {   // Li 1s with Fe 3p under it, the Fe 2p area known with an uncertainty: Li within its stated uncertainty, which grows with that of Fe
        int in1 = 0, in2 = 0;
        double small = 0, large = 0;
        const int n = 60;
        for (int i = 0; i < n; ++i) {
            Sample s;
            s.regions << make("Li 1s", 48, 64, {{55.4, 1.6, 700}, {55.8, 2.6, 250}}, 300, 0.01, 1.3, rng);
            for (double u : {300.0, 30.0}) {
                Model li = model(s.regions[0], {{55.4, 1.6, 0}, {55.8, 2.6, 0}}, false);
                li.peaks[1].line = li.peaks[1].name = "Fe 3p";
                li.peaks[1].p[Centre] = Param::fix(55.8), li.peaks[1].p[Fwhm] = Param::fix(2.6);
                Param a;
                a.known = 2500 + u * noise::normal(rng), a.knownErr = u, a.by = 0.1;
                li.peaks[1].p[Area] = a, li.peaks[1].from = "given";
                const SampleFit f = fitSample(s, {{"Li 1s", li}});
                const Fit &g = f.fits[0].fit;
                const double z = std::abs(g.total - 700) / g.totalErr;
                in1 += z < 1, in2 += z < 2, (u > 100 ? large : small) += g.totalErr / n;
                int said = 0;
                for (const auto &note : f.fits[0].notes) said += note.text.contains(QStringLiteral("% of the signal")) && note.text.contains(QStringLiteral("Fe 3p"));
                if (said != 1) for (const auto &note : f.fits[0].notes) std::printf("  note: %s\n", qPrintable(note.text));
                check(said == 1, "Fe 3p's share is stated, once");
            }
        }
        std::printf("Li 1s with Fe 3p from a known Fe 2p area: within 1 and 2 standard deviations %.0f %.0f %%; uncertainty of Li %.0f (Fe +-1 %%), %.0f (Fe +-12 %%) cps eV of 700\n", 50.0 * in1 / n, 50.0 * in2 / n, small, large);
        check(in2 > 0.88 * 2 * n && large > small, "Li beside a known Fe 3p", in2);
    }
    {   // refusals
        Region r = make("C 1s", 284.6, 294, {{284.8, 1.2, 20000}}, 1500, 0.02, 1.3, rng);
        check(!propose(r).fit.ok, "a cut-off peak is refused");
        Region q = make("C 1s", 280, 294, {}, 1500, 0, 1.3, rng);
        const Proposal p = propose(q);
        check(!p.fit.ok && p.limit > 0, "no peak is refused, with an upper limit", p.limit);
        QMap<QString, Model> m;
        QString err;
        check(!loadModels("/nonexistent.json", &m, &err) && !err.isEmpty(), "missing model file");
    }
    stopping();
    {   // Cu 3p under Al 2p; uneven charging and a peak 3 eV wide are no species
        std::mt19937 g(5);
        Sample s;
        s.name = "Al and Cu";
        const double cu3p = 20000 * 0.13;   // between 0.098 and 0.197 of Cu 2p
        s.regions << make("Al 2p", 68, 86, {{74.8, 1.7, 3000, 0.44, 0.5}, {75.6, 2.6, cu3p, 2.3, 0.5, Shape::Voigt, 0.7}}, 400, 0.01, 1.3, g)
                  << make("Cu 2p", 925, 960, {{933, 1.8, 20000, 19.8, 0.5}}, 4000, 0.01, 1.3, g);
        const SampleFit f = fitSample(s);
        const Fit &al = f.fits[0].fit;
        check(al.ok && f.fits[0].notes.join(" ").contains("Cu 3p"), "Cu 3p under Al 2p is named");
        check(al.model.peaks.size() == 2 && al.model.peaks[1].line == "Cu 3p", "one Al 2p doublet and Cu 3p", al.model.peaks.size());
        check(std::abs(al.total - 3000) < 3 * al.totalErr && al.totalErr < 1000, "Al 2p beside Cu 3p", al.total);
        Sample only = s;
        only.regions.removeLast();   // without Cu 2p nothing is known of Cu 3p
        const SampleFit alone = fitSample(only);
        for (const Peak &k : alone.fits[0].fit.model.peaks) check(k.line == "Al 2p", "no Cu 3p without Cu 2p");
        std::vector<True> spread;
        for (int i = 0; i <= 20; ++i) spread.push_back({685.5 + 0.1 * i, 1.4, 60000 * std::exp(-i / 7.0) / 6.6});
        const Fit u = propose(make("F 1s", 680, 696, spread, 3000, 0.02, 1.3, g, true)).fit;
        check(u.model.peaks.size() > 1 && u.model.peaks[0].merged && u.model.peaks[1].merged, "uneven charging: no species");
        check(propose(make("F 1s", 676, 698, {{686, 3.0, 60000}}, 3000, 0.02, 1.3, g)).totalOnly, "a peak 3 eV wide: total only");
        check(!propose(make("C 1s", 280, 294, {{284.8, 1.2, 12000}, {286.4, 1.2, 4000}, {289, 1.2, 900}}, 1500, 0.02, 1.3, g)).fit.model.peaks.last().merged, "separate peaks stay species");
    }
    {   // Cu 3p of two oxidation states, two doublets of one known area: saved, opened again, fitted again from the saved model
        std::mt19937 g(11);
        Sample s;
        s.name = "two states of Cu";
        s.regions << make("Al 2p", 66, 90, {{74.5, 1.6, 4000, 0.44, 0.5}, {75.1, 2.0, 7000, 2.3, 0.5, Shape::Voigt, 0.7}, {78.0, 2.0, 5000, 2.3, 0.5, Shape::Voigt, 0.7}}, 400, 0.01, 4, g)
                  << make("Cu 2p", 925, 962, {{933, 1.8, 84000, 19.8, 0.5}}, 4000, 0.01, 4, g)
                  << make("C 1s", 280, 294, {{284.8, 1.2, 8000}}, 1500, 0.02, 4, g);
        const SampleFit f = fitSample(s);
        const auto &ps = f.fits[0].fit.model.peaks;
        check(ps.size() >= 3 && ps.last().name == "Cu 3p 2" && ps.last().p[Area].tie == "Cu 3p 1", "two doublets of Cu 3p", ps.size());
        check(std::abs(f.fits[0].fit.total - 4000) < 3 * f.fits[0].fit.totalErr, "Al 2p beside two states of Cu", f.fits[0].fit.total);
        const Region was = toSample(f).regions[0];
        const Region::Other *cu = was.other("Cu 3p");
        check(cu && std::abs(cu->areaT - 12000) < 3 * cu->err && was.others.size() == 1, "both doublets are recorded as one Cu 3p", cu ? cu->areaT : 0);
        QTemporaryDir dir;
        const QString path = dir.filePath("two.json");
        QString err;
        QStringList errors;
        check(save(path, {f}, &err), "save two doublets");
        const auto back = loadSamples({path}, &errors);
        const Region::Other *now = back.size() == 1 ? back[0].regions[0].other("Cu 3p") : nullptr;
        check(cu && now && std::abs(now->areaT / cu->areaT - 1) < 1e-9 && std::abs(now->err / cu->err - 1) < 1e-9, "the record of Cu 3p again");
        if (back.size() == 1) {
            const auto x = was.components(), y = back[0].regions[0].components();
            check(x.size() == y.size(), "the same components again", y.size());
            for (int i = 0; i < std::min(x.size(), y.size()); ++i) check(std::abs(x[i].area / y[i].area - 1) < 1e-6, "the same areas again", y[i].area);
        }
        QMap<QString, Model> again;
        check(loadModels(path, &again, &err), "the model of two doublets again");
        const SampleFit h = fitSample(s, again);
        const auto &qs = h.fits[0].fit.model.peaks;
        check(h.fits[0].fit.ok && qs.size() == ps.size() && std::abs(h.fits[0].fit.total / f.fits[0].fit.total - 1) < 0.01, "the same fit from the saved two doublets", h.fits[0].fit.total);
        if (qs.size() == ps.size()) check(std::abs(qs.last().p[Area].value / qs[qs.size() - 2].p[Area].value - ps.last().p[Area].by) < 1e-6, "their proportion is kept");
    }
    {   // a peak at 80 eV beside Al 2p and Cu 3p is not Al
        std::mt19937 g(12);
        Sample s;
        s.name = "peak above every Al compound";
        s.regions << make("Al 2p", 66, 90, {{74.6, 1.6, 5000, 0.44, 0.5}, {75.8, 2.6, 5600, 2.3, 0.5, Shape::Voigt, 0.7}, {81.2, 1.8, 900}}, 400, 0.01, 4, g)
                  << make("Cu 2p", 925, 962, {{933, 1.8, 40000, 19.8, 0.5}}, 4000, 0.01, 4, g)
                  << make("C 1s", 280, 294, {{284.8, 1.2, 8000}}, 1500, 0.02, 4, g);
        const SampleFit f = fitSample(s);
        int n = 0;
        for (const Peak &k : f.fits[0].fit.model.peaks) {
            n += k.line == "not assigned";
            check(k.line != "Al 2p" || k.p[Centre].value < 78.5, "no Al above its compounds", k.p[Centre].value);
            check((k.line == "Al 2p") == std::isfinite(k.at), "only Al in the at.% of Al 2p", k.at);
        }
        check(n == 1 && f.fits[0].notes.join(" ").contains("not counted as Al"), "the peak at 81 eV is named", n);
        check(std::abs(f.fits[0].fit.total - 5000) < 3 * f.fits[0].fit.totalErr, "Al without it", f.fits[0].fit.total);
    }
    metals(2, 3, true);
    potassium(2, 5, true);
    carbon(2, 5, true);
    {   // K 2p in the C 1s scan: how the checks and at.% count it
        std::mt19937 g(8);
        const True c{284.8, 1.3, 12000}, k{293.0, 1.4, 4000, 2.8, 0.5};
        auto line = [&](const Peak &p) { return p.line == QLatin1String("K 2p"); };
        Sample s;   // the scan ends before K 2p1/2, K 2s shows K
        s.regions << make("C 1s", 279, 295, {c, k}, 1500, 0.02, 1.3, g) << make("K 2s", 370, 386, {{377.8, 2.4, 2200}}, 1500, 0.02, 1.3, g);
        SampleFit f = fitSample(s);
        double fitted = 0, seen = 0, kFit = 0, kSeen = 0;
        for (const Peak &p : f.fits[0].fit.model.peaks) (line(p) ? kFit : fitted) += p.p[Area].value;
        for (const Component &q : toSample(f).regions[0].components()) (q.name.startsWith("K 2p") ? kSeen : seen) += q.area;
        check(kFit > 0 && std::abs(seen / fitted - 1) < 0.01 && std::abs(kSeen / kFit * 1.5 - 1) < 0.03, "the flank of K 2p1/2 beyond the scan is not taken from C and K", seen / fitted);

        s = Sample();   // C and K in one scan are two lines
        s.regions << make("C 1s", 279, 300, {c, k}, 1500, 0.02, 1.3, g);
        f = fitSample(s);
        double all = 0;
        for (const Peak &p : f.fits[0].fit.model.peaks) all += p.at;
        check(std::abs(all - 100) < 0.01, "at.% of C and K from one scan", all);

        s.regions << make("K 2p", 288.5, 302, {k}, 1500, 0.02, 1.3, g);   // K measured on its own too: counted once
        f = fitSample(s);
        double own = 0, inC = 0;
        for (const Peak &p : f.fits[1].fit.model.peaks) own += p.areaT;
        for (const Peak &p : f.fits[0].fit.model.peaks) if (line(p)) inC += p.p[Area].value;
        const double counted = lineAreas(toSample(f))["K 2p"];
        check(inC > 0 && std::abs(counted / own - 1) < 0.03, "K 2p in two scans is counted once", counted);
        double rows = 0;
        const TableEntry entry = tableFromAreas(toSample(f));
        for (const TableRow &q : entry.lines["K 2p"]) rows += q.at;
        check(std::abs(rows / quantify(lineAreas(toSample(f)), sampleFactors(toSample(f)))["K 2p"] - 1) < 1e-6, "and has one row of at.%", rows);
    }
    {   // Auger lines of a model are recorded; the photon energy stays with the saved fit
        std::mt19937 g(9);
        Sample s;
        s.name = "Mn with Ni LMM";
        s.regions << make("Mn 2p", 628, 664, {{642, 2.8, 20000, 11.7, 0.5}, {640.7, 7, 6000}}, 4000, 0.01, 1.3, g);
        s.regions[0].photon = 1486.69;
        Model m;
        m.region = "Mn 2p", m.lo = 628, m.hi = 664;
        Peak a, b;
        a.name = a.line = "Mn 2p", a.split = 11.7, a.ratio = 0.5, a.p[Centre] = Param::free(642, 640, 644), a.p[Fwhm] = Param::free(2.8, 2, 4);
        b.name = b.line = "Ni LMM", b.p[Centre] = Param::fix(640.7), b.p[Fwhm] = Param::fix(7);
        m.peaks = {a, b};
        const SampleFit f = fitSample(s, {{"Mn 2p", m}});
        QTemporaryDir dir;
        QString err;
        QStringList errors;
        check(save(dir.filePath("mn.json"), {f}, &err), "save a fit with Ni LMM");
        const auto back = loadSamples({dir.filePath("mn.json")}, &errors);
        const Region::Other *o = back.size() == 1 ? back[0].regions[0].other("Ni LMM") : nullptr;
        check(o && std::abs(o->areaT - 6000) < 3 * o->err, "Ni LMM is recorded", o ? o->areaT : 0);
        check(back.size() == 1 && back[0].regions[0].photon == 1486.69, "the photon energy is kept");
    }
    {   // Mn, Co and Ni 3p at once beside Li 1s; without Li 1s signal, a repeated scan and a saved fit
        std::mt19937 g(21);
        Sample s;
        s.name = "mixed oxide";
        auto li = [&](double a) {
            std::vector<True> t{{49.0, 3.2, 2400}, {60.6, 3.2, 2600}, {67.2, 3.0, 5000, 1.8, 0.5}};
            if (a > 0) t.push_back({55.0, 1.6, a});
            return make("Li 1s", 43, 75, t, 300, 0.005, 1.3, g);
        };
        s.regions << li(2000) << make("Mn 2p", 632, 666, {{642.2, 2.8, 20000, 11.7, 0.5}}, 4000, 0.01, 1.3, g) << make("Co 2p", 770, 808, {{780, 2.6, 20000, 15.2, 0.5}}, 4000, 0.01, 1.3, g)
                  << make("Ni 2p", 845, 885, {{855, 2.8, 34000, 17.3, 0.5}}, 4000, 0.01, 1.3, g) << li(0);
        s.regions.last().name = "Li 1s (2)";
        const SampleFit f = fitSample(s);
        int n = 0;
        for (const Peak &k : f.fits[0].fit.model.peaks) n += k.under;
        check(n == 3, "Mn, Co and Ni 3p beside Li 1s", n);
        check(std::abs(f.fits[0].fit.total - 2000) < 3 * f.fits[0].fit.totalErr && !f.fits[0].doubt, "Li 1s beside three 3p lines", f.fits[0].fit.total);
        check(!f.fits.last().fit.ok && f.fits.last().fit.problem.contains("no Li found") && f.fits.last().limit < 300, "a repeated scan without Li", f.fits.last().limit);
        check(toSample(f).regions[0].others.size() == 3, "three 3p lines are recorded");
    }
    {   // Fe 3p with a shoulder and no Li: Li may be offered, but not without the doubt, which the saved fit keeps
        std::mt19937 g(4);
        Sample s;
        s.name = "Fe without Li";
        s.regions << make("Li 1s", 44, 74, {{55.6, 3.0, 2000}, {58.1, 3.0, 660}}, 300, 0.01, 1.3, g) << make("Fe 2p", 700, 735, {{711, 2.8, 20000, 13.1, 0.5}}, 4000, 0.01, 1.3, g);
        const SampleFit f = fitSample(s);
        check(!f.fits[0].fit.ok || f.fits[0].doubt, "Li beside Fe 3p of another shape is doubted", f.fits[0].fit.total);
        QTemporaryDir dir;
        QString err;
        QStringList errors;
        check(save(dir.filePath("fe.json"), {f}, &err), "save the doubt");
        auto back = loadSamples({dir.filePath("fe.json")}, &errors);
        check(back.size() == 1 && back[0].regions[0].doubt == f.fits[0].doubt && back[0].regions[0].others.size() == (f.fits[0].fit.ok ? 1 : 0), "the doubt again");
        if (back.size() == 1 && f.fits[0].doubt) {
            checkSample(&back[0]);
            const QString said = answersText(assess(back[0], TableMatch()));
            check(said.contains("There may be no Li"), "the checks say it");
            back[0].regions[0].others.prepend(Region::Other{QStringLiteral("Ni LMM"), 100, 10});   // first a line that is no matter here
            check(answersText(assess(back[0], TableMatch())) == said, "the same text when another line comes first");
        }
        check(f.fits[0].doubt, "this spectrum is such a case");
    }
    std::printf(failures ? "%d FAILED\n" : "all passed\n", failures);
    return failures ? 1 : 0;
}
