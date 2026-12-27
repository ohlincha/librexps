// The uncertainty of the at.% (docs/uncertainty.md).  librexps-sigmatest: the rules;
// librexps-sigmatest study N [SEED] [fit] [each]: synthetic samples of known composition, areas above a background drawn by hand, or our own fit; each: one row per line
#include "core/assess.h"
#include "core/checks.h"
#include "core/fit.h"
#include "noise.h"

#include <QJsonArray>
#include <algorithm>
#include <cstdio>
#include <cstring>

using namespace xps;
static int failures = 0;
static void check(bool ok, const char *what) { if (!ok) ++failures, std::printf("FAILED: %s\n", what); }

static const double CuShare = 0.131;   // Cu 3p ÷ Cu 2p
struct Line { const char *name; double be; };
static const Line Lines[] = {{"C 1s", 285}, {"O 1s", 532}, {"Al 2p", 74.5}, {"F 1s", 687}, {"N 1s", 400}, {"Si 2p", 103}};
struct Case { Sample s; QMap<QString, double> truth; bool trace = false, wrongEnds = false, two = false, low = false;
    QMap<QString, double> area, seen;   // true area; area ÷ noise of the counts under it
    QStringList mixed;                  // lines of different elements that overlap
};
static double Mix = 0;   // of the line that is made: 0 is Gaussian, else the Lorentzian share of the area; only with "shapes"
static bool Shapes = false;
static double bell(double e, double w) { return 0.93944 / w * std::exp(-2.77259 * e * e / (w * w)); }
static double gauss(double e, double w) { return Mix > 0 ? (1 - Mix) * bell(e, w) + Mix * 0.31831 * (w / 2) / (e * e + w * w / 4) : bell(e, w); }
static double doublet(double e, double w, double split, double ratio) { return (gauss(e, w) + ratio * gauss(e - split, w)) / (1 + ratio); }

// two lines on a drawn background, as a person would fit them: areas, positions and widths free, close to the true curves
static QVector<double> twoLines(const QVector<double> &net, const QVector<double> &spec, const std::vector<QVector<double>> &col, int lo, int hi) {
    const int m = int(col.size());
    std::vector<std::vector<double>> a(size_t(m), std::vector<double>(size_t(m) + 1));
    for (int k = lo; k <= hi; ++k) for (int i = 0; i < m; ++i) {
        const double w = col[size_t(i)][k] / std::max(1., spec[k]);
        for (int j = 0; j < m; ++j) a[size_t(i)][size_t(j)] += w * col[size_t(j)][k];
        a[size_t(i)][size_t(m)] += w * net[k];
    }
    for (int i = 0; i < m; ++i) for (int j = 0; j < m; ++j) if (i != j) {   // positive definite: no pivots needed
        const double q = a[size_t(j)][size_t(i)] / a[size_t(i)][size_t(i)];
        for (int k = i; k <= m; ++k) a[size_t(j)][size_t(k)] -= q * a[size_t(i)][size_t(k)];
    }
    QVector<double> x;
    for (int i = 0; i < m; ++i) x << a[size_t(i)][size_t(m)] / a[size_t(i)][size_t(i)];
    return x;
}

static Case make(std::mt19937 &g, bool own) {
    Case c;
    c.s.name = "synthetic";
    const int n = 3 + int(noise::uniform(g) * 4);
    QVector<int> use{0, 1, 2, 3, 4, 5};
    for (int i = 5; i > 0; --i) std::swap(use[i], use[int(noise::uniform(g) * (i + 1))]);
    use.resize(n);
    QVector<double> x;
    double sum = 0;
    for (int i = 0; i < n; ++i) x << std::exp(noise::uniform(g, std::log(1.), std::log(60.))), sum += x.last();
    const double tilt = noise::normal(g, 0, EnergySpread), rate = std::exp(noise::uniform(g, std::log(30.), std::log(1500.)));
    const int mix = noise::uniform(g) < 0.67 ? 0 : own && noise::uniform(g) < 0.5 ? 2 : 1;   // 1: K 2p in the scan of C 1s; 2: Cu 3p in the scan of Al 2p, Cu 2p measured
    const QString host = mix == 2 ? "Al 2p" : "C 1s", guest = mix == 2 ? "Cu 2p" : "K 2p";
    if (mix) {
        if (const auto i = use.indexOf(mix == 2 ? 2 : 0); i < 0) use[0] = mix == 2 ? 2 : 0;
        x << std::exp(noise::uniform(g, std::log(1.), std::log(60.))), sum += x.last();
        c.mixed = QStringList{host, guest}, c.truth[guest] = 100 * x.last() / sum;
    }
    c.low = rate < 150, c.wrongEnds = noise::uniform(g) < 0.5, c.two = noise::uniform(g) < 0.5;
    for (int i = 0; i < n; ++i) {
        const Line &l = Lines[use[i]];
        const double at = 100 * x[i] / sum;
        c.truth[l.name] = at, c.trace |= at < 3;
        const auto factorOf = [&](const QString &line, double be) { return rsf()[line] * std::exp(noise::normal(g, 0, FactorSpread) + tilt * std::log2((1486.6 - be) / 1000)); };
        const double factor = factorOf(l.name, l.be);
        const bool shared = mix && host == l.name;
        Region r;
        r.name = l.name, r.sample = c.s.name, r.photon = 1486.6, r.exposure = 1;
        const double w = noise::uniform(g, 1.2, 2), area = rate * at * factor, second = c.two ? noise::uniform(g, 0.2, 0.6) : 0, level = rate * noise::uniform(g, 3, 25), slope = noise::uniform(g, -0.004, 0.012) * level;
        const double step = noise::uniform(g, 0, 0.12) * area / (1.06 * w);   // of the inelastic background, relative to the height
        // the other element: K 2p at its place (own fit) or anywhere up to it; Cu 3p with the area that belongs to Cu 2p
        const double cu = mix == 2 ? rate * c.truth[guest] * factorOf(guest, 932.5) : 0, extra = !shared ? 0 : mix == 2 ? cu * CuShare : rate * c.truth[guest] * factorOf(guest, 293);
        const double beside = mix == 2 ? 0.6 : own ? 7.9 : noise::uniform(g, 1.5, 7.9), wide = mix == 2 ? 2.6 : noise::uniform(g, 1.1, 1.6), split = mix == 2 ? 2.3 : 2.77;
        const auto mate = [&](double e, double d = 0, double ww = 0) { return doublet(e - l.be - beside - d, wide + ww, split, 0.5); };
        const auto self = [&](double e, double d = 0, double ww = 0) { return (1 - second) * gauss(e - l.be - d, w + ww) + second * gauss(e - l.be - 1.4 - d, w + ww); };
        Mix = Shapes ? noise::uniform(g, 0, 0.6) : 0;
        const bool metal = Shapes && l.name == QString("Al 2p") && noise::uniform(g) < 0.5;
        QVector<double> peak;
        for (double e = l.be - 7; e < l.be + (shared ? 15 : 9); e += 0.1) {
            const auto p = [&](double at0) { return gauss(e - at0, w); };
            peak << area * ((1 - second) * p(l.be) + second * p(l.be + 1.4)) + extra * mate(e), r.be << e;
        }
        if (metal) {   // the line of a metal: a tail to higher energy instead of a second peak
            const auto t = fit::shapeCurve(fit::Shape::Tail, r.be, l.be, w, 0.4, noise::uniform(g, 0.05, 0.2));
            for (int k = 0; k < peak.size(); ++k) peak[k] = area * t[k] + extra * mate(r.be[k]);
        }
        c.area[l.name] = area, c.seen[l.name] = area / std::sqrt((2.4 * w * level + area) * 0.1);
        if (shared && mix == 1) c.area[guest] = extra, c.seen[guest] = extra / std::sqrt((2.4 * wide * 2 * level + extra) * 0.1);
        double before = 0;
        for (int k = 0; k < peak.size(); ++k) before += peak[k] * 0.1, r.spec << noise::poisson(g, level + slope * (r.be[k] - l.be) + step * before / (area + extra) + peak[k]);
        if (!own) {   // the area above a Shirley background or a straight line, its ends where someone put them
            const int m = int(peak.size()), lo = c.wrongEnds ? int(noise::uniform(g, 5, 55)) : 15, hi = m - 1 - (c.wrongEnds ? int(noise::uniform(g, 5, 60)) : 15);
            const bool straight = noise::uniform(g) < 0.5;
            QVector<double> bg(m, NAN), net(m, 0.0);
            const auto mean = [&](int k) { double v = 0; for (int j = -2; j <= 2; ++j) v += r.spec[k + j] / 5; return v; };
            const double a = mean(lo), b = mean(hi);
            for (int k = lo; k <= hi; ++k) bg[k] = a + (b - a) * (k - lo) / (hi - lo);
            for (int turn = 0; turn < 12; ++turn) {
                double all = 0, part = 0;
                for (int k = lo; k <= hi; ++k) net[k] = r.spec[k] - bg[k], all += net[k];
                for (int k = lo; !straight && k <= hi; ++k) part += net[k], bg[k] = a + (b - a) * (all > 0 ? part / all : 0);
            }
            double all = 0, shape = 0;
            for (int k = lo; k <= hi; ++k) all += r.spec[k] - bg[k], shape += peak[k];
            QVector<double> env(m, NAN), comp(m, NAN);
            for (int k = lo; k <= hi; ++k) env[k] = comp[k] = bg[k] + std::max(all, 1.) * peak[k] / shape;
            r.bg = bg, r.env = env;
            if (!shared) r.comps << qMakePair(QString(l.name) + " 1", comp);
            else {
                std::vector<QVector<double>> col(6);
                for (double e : r.be) for (size_t j = 0; j < 2; ++j) {
                    const auto f = [&](double d, double ww) { return j ? mate(e, d, ww) : self(e, d, ww); };
                    col[j] << f(0, 0), col[2 + j] << (f(0.05, 0) - f(-0.05, 0)) * 10, col[4 + j] << (f(0, 0.05) - f(0, -0.05)) * 10;
                }
                for (int k = lo; k <= hi; ++k) net[k] = r.spec[k] - bg[k];
                const auto a6 = twoLines(net, r.spec, col, lo, hi);
                for (int k = lo; k <= hi; ++k) r.env[k] = bg[k];
                for (int j = 0; j < 2; ++j) {
                    for (int k = lo; k <= hi; ++k) { comp[k] = bg[k]; for (int q = j; q < 6; q += 2) comp[k] += a6[q] * col[size_t(q)][k]; r.env[k] += comp[k] - bg[k]; }
                    r.comps << qMakePair((j ? guest : QString(l.name)) + " 1", comp);
                }
            }
        }
        c.s.regions << r;
        if (shared && mix == 2) {   // Cu 2p in a scan of its own
            Region q;
            q.name = guest, q.sample = c.s.name, q.photon = 1486.6, q.exposure = 1;
            double before2 = 0;
            for (double e = 924; e < 962; e += 0.1) {
                const double v = cu * (gauss(e - 932.5, 1.3) + 0.5 * gauss(e - 952.3, 1.7)) / 1.5;
                before2 += v * 0.1, q.be << e, q.spec << noise::poisson(g, level + v + 0.03 * before2);
            }
            c.area[guest] = cu, c.seen[guest] = cu / std::sqrt((6 * level + cu) * 0.1);
            c.s.regions << q;
        }
    }
    return c;
}

static int study(int n, int seed, bool own, bool each = false) {
    struct Count { int n = 0, one = 0, two = 0; };
    QMap<QString, Count> count;
    int lost = 0, faint = 0, clear = 0;
    for (int i = 0; i < n; ++i) {
        std::mt19937 g(std::uint32_t(seed + i) * 7919u + 13u);
        Case c = make(g, own);
        fit::SampleFit f;
        if (own) f = fit::fitSample(c.s), c.s = fit::toSample(f);
        const Assessment a = assess(c.s);
        lost += a.sigma.lines.size() != c.truth.size();   // a line without a peak: at.% of the others
        for (auto l = c.truth.cbegin(); l != c.truth.cend(); ++l) if (!a.sigma.lines.contains(l.key())) {
            (c.seen[l.key()] < 15 ? faint : clear)++;
            if (each) std::printf("lost %d %-6s at %5.2f  area/noise %.1f\n", seed + i, qPrintable(l.key()), *l, c.seen[l.key()]);
            for (int q = 0; each && q < f.fits.size(); ++q) if (const fit::Fit &x = f.fits[q].fit; f.data[q].name == l.key() || c.mixed.contains(l.key()))
                std::printf("   %s: ok %d total %.0f +- %.0f of %.0f, undecided %d, doubt %d, %s\n", qPrintable(f.data[q].name), x.ok, x.total, x.totalErr, c.area[f.data[q].name], f.fits[q].undecided, f.doubtful.contains(q), qPrintable(x.problem.left(150)));
            for (int q = 0; each && q < f.fits.size(); ++q) if (f.fits[q].fit.ok && f.data[q].name != l.key() && c.mixed.contains(f.data[q].name)) {   // the scan that the lost line is in
                for (const fit::Peak &k : f.fits[q].fit.model.peaks) std::printf("      %-6s %.2f w %.2f area %.0f\n", qPrintable(k.line), k.p[fit::Centre].value, k.p[fit::Fwhm].value, k.p[fit::Area].value);
                for (const auto &t : f.fits[q].notes) std::printf("      note %s\n", qPrintable(t.text));
            }
            for (int q = 0; each && q < f.fits.size(); ++q) if (f.data[q].name == l.key()) for (const auto &t : f.fits[q].tried) std::printf("      %.1f %s\n", t.second, qPrintable(t.first));
        }
        double found = 0;
        for (const QString &l : a.sigma.lines) found += c.truth.value(l);
        for (const TotalRow &t : a.totals) {
            if (!std::isfinite(t.sigma)) continue;
            if (each) {
                std::printf("%d %-6s true %5.2f  at %5.2f +- %5.2f (stat %.2f)  area/noise %.0f", seed + i, qPrintable(t.line), 100 * c.truth.value(t.line) / found, t.at, t.sigma, t.sigmaStat, c.seen[t.line]);
                for (const auto &p : f.fits) if (p.fit.ok && p.fit.total > 0 && p.fit.model.region == t.line) std::printf("  area off %+.3f noise %.3f all %.3f low %.3f high %.3f", p.fit.total / c.area[t.line] - 1, p.fit.noiseErr / p.fit.total, p.fit.totalErr / p.fit.total, p.fit.low / p.fit.total - 1, p.fit.high / p.fit.total - 1);
                for (const Region &r : c.s.regions) if (!own) for (const Component &k : r.components()) if (k.name.startsWith(t.line)) std::printf("  area off %+.3f", k.area / c.area[t.line] - 1);
                std::printf("\n");
            }
            const double off = std::abs(t.at - 100 * c.truth.value(t.line) / found) / t.sigma;
            QStringList in{"all", QStringLiteral("%1 elements").arg(c.truth.size()), c.wrongEnds ? "ends anywhere" : "ends outside the peak", c.two ? "two overlapping peaks" : "one peak", c.low ? "weak signal" : "strong signal"};
            const double x = c.truth.value(t.line);
            if (c.mixed.contains(t.line)) in << "overlapping elements";
            in << (x < 3 ? "below 3 at.%" : x < 20 ? "3-20 at.%" : "above 20 at.%");
            for (const QString &k : in) ++count[k].n, count[k].one += off < 1, count[k].two += off < 2;
        }
    }
    std::printf("samples %d, incomplete %d; lines not found: %d below 15 times the noise, %d above\n", n, lost, faint, clear);
    for (auto it = count.cbegin(); it != count.cend(); ++it) std::printf("%-24s n %5d  in1 %5d  in2 %5d  %5.1f %% %5.1f %%\n", qPrintable(it.key()), it->n, it->one, it->two, 100. * it->one / it->n, 100. * it->two / it->n);
    const Count q = count["all"];
    return q.n && double(q.one) / q.n > 0.6 && double(q.two) / q.n > 0.9 ? 0 : 1;
}

// headline, notes, table and JSON of every combination of verdicts, uncertainties and ranges: no pair contradicts another

// faults of the verdicts on calculated rows: each case has one known answer
static Assessment rowsOf(const std::vector<std::pair<const char *, double>> &lines, const std::vector<double> &own) {
    Assessment a;
    a.amounts = {Level::Ok, "No problem found."}, a.species = {Level::Ok, "No problem found."};
    QVector<AmountPart> parts;
    for (size_t i = 0; i < lines.size(); ++i) { AmountPart p; p.line = lines[i].first, p.amount = lines[i].second, p.noise = own[i], p.area = 0.001, p.factor = 0.001, p.kinetic = 1000; parts << p; }
    a.sigma = atSigma(parts);
    for (int i = 0; i < parts.size(); ++i) {
        TotalRow r;
        r.line = parts[i].line, r.at = a.sigma.at[i], r.text = "No problem found.";
        r.sigma = a.sigma.sigma(i), r.sigmaStat = a.sigma.sigma(i, 1), r.sigmaSys = a.sigma.sigma(i, 2), r.own = std::hypot(std::hypot(parts[i].noise, parts[i].area), parts[i].factor);
        a.totals << r;
    }
    return a;
}
static TotalRow &rowOf(Assessment &a, const char *line) { for (TotalRow &r : a.totals) if (r.line == QLatin1String(line)) return r; return a.totals[0]; }
static void faults() {
    {   // a range of the Fit page does not make a line that must be checked or not used reportable
        Assessment a = rowsOf({{"Al 2p", 20}, {"C 1s", 30}, {"O 1s", 50}}, {0.01, 0.01, 0.01});
        rowOf(a, "C 1s").level = Level::Check, rowOf(a, "C 1s").text = "Check: the table and the fit disagree.";
        rowOf(a, "O 1s").level = Level::No, rowOf(a, "O 1s").text = "Do not use: the scan is cut off.";
        QMap<QString, Region::Said> said;
        for (const char *l : {"C 1s", "O 1s"}) { Region::Said q; q.use = Region::Said::Range, q.from = 20, q.to = 40, q.text = "20–40 at.%."; said[l] = q; }
        decideAmounts(&a, said);
        check(rowOf(a, "C 1s").use == TotalRow::CheckFirst && rowOf(a, "O 1s").use == TotalRow::Not, "a range of the Fit page keeps check first and do not use");
        check(answerWords(a.amounts) != "Report as ranges", "a range of the Fit page: not the heading");
    }
    {   // a correction of Al 2p does not make a line that must not be used a range
        Assessment a = rowsOf({{"Al 2p", 20}, {"C 1s", 30}, {"O 1s", 50}}, {0.01, 0.01, 0.01});
        a.correctedFor << Assessment::Overlap{"Cu 3p", 0.1, 0.4, 1, 1, 1};
        for (TotalRow &r : a.totals) r.lo = 0.8 * r.at, r.hi = 1.1 * r.at;
        rowOf(a, "Al 2p").topic = "overlap";
        rowOf(a, "O 1s").level = Level::No, rowOf(a, "O 1s").text = "Do not use: the scan is cut off.", rowOf(a, "O 1s").topic = "cut";
        decideAmounts(&a);
        check(rowOf(a, "O 1s").use == TotalRow::Not, "another line's overlap: do not use stays");
    }
    {   // a certain line beside a very uncertain one: its range holds the truth at both ends (the other one may be 0)
        Assessment a = rowsOf({{"O 1s", 50}, {"Li 1s", 50}}, {0.05, 0.6});
        decideAmounts(&a);
        const TotalRow &o = rowOf(a, "O 1s"), &li = rowOf(a, "Li 1s");
        check(li.from <= 0 && o.from <= 50 && o.to >= 99.9, "a certain line: up to 100 at.% when the rest may be 0");
        Assessment b = rowsOf({{"O 1s", 60}, {"C 1s", 40}}, {0.02, 0.15});
        decideAmounts(&b);
        const TotalRow &p = rowOf(b, "O 1s");
        const double x = 0.6, q = 2 * p.sigma / p.at / (1 - x);
        check(q < 1 && p.to >= 100 * x / (x + (1 - x) * (1 - q)) - 1e-6 && p.from <= 100 * x / (x + (1 - x) * (1 + q)) + 1e-6, "a certain line: the rest smaller and larger");
    }
    {   // a problem of the whole sample is not hidden by a second line that is not counted
        Assessment a = rowsOf({{"C 1s", 50}, {"O 1s", 50}}, {0.01, 0.01});
        a.amounts = {Level::Check, "Check: an element of the survey was not measured.", "Measure it."};
        TotalRow two;
        two.line = "O 2s", two.alone = 30, two.level = Level::Check, two.text = "Check: O 2s and O 1s disagree.";
        a.totals << two;
        decideAmounts(&a);
        check(rowOf(a, "C 1s").use == TotalRow::CheckFirst && rowOf(a, "O 1s").use == TotalRow::CheckFirst, "a problem of the sample: check first, also beside a second line");
    }
    {   // detection limits with the factors in use: twice the factor of N 1s, half the limit
        const auto factors = rsf();
        double most[2] = {NAN, NAN};
        for (int k = 0; k < 2; ++k) {
            if (k) rsf()["N 1s"] = 2 * factors["N 1s"], rsf()["O 1s"] = 3 * factors["O 1s"];
            Sample x;
            const auto line = [&](const char *name, double be0, double amount) {
                Region r;
                r.name = QLatin1String(name), r.photon = 1486.6, r.exposure = 1;
                QVector<double> v;
                for (double be = be0 - 12; be < be0 + 12; be += 0.1) v << 1000 + 4000 * amount * rsf()[r.name] * gauss(be - be0, 1.6), r.be << be, r.bg << 1000;
                r.spec = v;
                if (amount > 0) r.env = v, r.comps << qMakePair(r.name + " 1", v);
                else r.env = r.bg;   // measured, not fitted
                x.regions << r;
            };
            line("C 1s", 285, 40), line("O 1s", 532, 60), line("N 1s", 400, 0);
            checkSample(&x);
            const Assessment a = assess(x);
            for (const TotalRow &r : a.totals) if (r.line == "N 1s") most[k] = r.limit;
        }
        rsf() = factors;
        check(std::isfinite(most[0]) && std::abs(most[1] / most[0] - 0.5) < 0.02, "a detection limit with the factors in use");
        if (!(std::abs(most[1] / most[0] - 0.5) < 0.02)) std::printf("  limits %g %g\n", most[0], most[1]);
    }
}

static void agree() {
    const char *const names[] = {"Al 2p", "C 1s", "O 1s"};
    const double errors[] = {0.03, 0.3, 1.5};
    int seen[7] = {}, n = 0;
    for (int level = 0; level < 4; ++level) for (int k = 0; k < 4 * 4 * 3 * 3 * 3 * 2 * 2; ++k) {
        int c = k;
        const auto next = [&](int m) { const int v = c % m; c /= m; return v; };
        Assessment a;
        a.amounts.level = Level(level);
        if (a.amounts.level == Level::Change) continue;
        a.amounts.text = level ? "Something is wrong." : "No problem found.", a.amounts.todo = level ? "Repair it." : "";
        a.species = {Level::Ok, "No problem found."};
        const int l0 = next(4), l1 = next(4);
        QVector<AmountPart> parts;
        for (int i = 0; i < 3; ++i) { AmountPart p; p.line = names[i], p.amount = i == 0 ? 25 : i == 1 ? 15 : 60, p.noise = 0.01, p.area = errors[next(3)], p.kinetic = 1000; parts << p; }
        const bool ranges = next(2);
        if (next(2)) for (auto &p : parts) std::swap(p.noise, p.area);
        a.sigma = atSigma(parts);
        for (int i = 0; i < 3; ++i) {
            TotalRow r;
            r.line = names[i], r.at = parts[i].amount, r.level = Level(i == 0 ? l0 : i == 1 ? l1 : 0);
            r.text = r.level == Level::No ? "Do not use: most of it may be Cu." : r.level == Level::Check ? "Check: some of it may be Cu." : r.level == Level::Change ? "Will change when Al is known." : "No problem found.";
            r.sigma = a.sigma.sigma(i), r.sigmaStat = a.sigma.sigma(i, 1), r.sigmaSys = a.sigma.sigma(i, 2), r.own = std::hypot(std::hypot(parts[i].noise, parts[i].area), parts[i].factor);
            if (ranges) r.lo = 0.8 * r.at, r.hi = 1.1 * r.at;
            a.totals << r;
        }
        if (ranges) a.correctedFor << Assessment::Overlap{"Cu 3p", 0.1, 0.4, 1, 1, 1};
        decideAmounts(&a);
        ++n;
        const QString head = answerWords(a.amounts), text = a.amounts.text;
        int usable = 0, clean = 0;
        for (const TotalRow &r : a.totals) {
            ++seen[r.use];
            const QString at = atText(r), el = r.line.section(' ', 0, 0), note = noteText(r);
            const bool given = r.use == TotalRow::Range || r.use == TotalRow::Limit;
            usable += given || r.use == TotalRow::Report || r.use == TotalRow::Ratio, clean += r.use == TotalRow::Report;
            check(r.use != TotalRow::NoAmount && !r.why.isEmpty(), "every amount has a verdict and its reason");
            check(r.from >= 0 && r.to <= 100 && r.from <= r.at && r.to >= r.at, "0 to 100 at.%");
            check(!at.contains(QString::fromUtf8("±")) || r.sigma <= 0.5 * r.at, "no ± that crosses zero");
            check(r.use != TotalRow::Report || r.sigma <= 0.2 * r.at, "a reported amount is certain");
            check(!given || (!note.startsWith("Do not use") && !note.startsWith("Will change")), "a range that can be used, and its note");
            check(!given || !text.contains("Not " + el), "a range, and not");
            if (r.use == TotalRow::Range) check(text.contains(el + " " + at), "the range of the table is the range of the headline");
            if (r.use == TotalRow::Ratio) check(text.contains("Without ") && std::isfinite(r.ratio), "the ratio is given");
        }
        check(head != "Can be reported" || (clean == 3 && !level), "can be reported: all of it");
        check(head != "Do not report" || !usable, "do not report, beside something that can be");
        check(head != "Check first" || !usable || (clean && level), "check first: nothing else is said");
        check((a.amounts.level == Level::Ok) == a.amounts.todo.isEmpty(), "what to do");
        check(a.species.level == Level::Ok || a.species.text.contains("not proven"), "species of an element that may be absent");
        if (failures) { std::printf("%d %d: %s. %s\n", level, k, qPrintable(head), qPrintable(text)); return; }
    }
    for (int k = 1; k < 7; ++k) check(seen[k] > 0, "every verdict occurs");
    std::printf("%d combinations\n", n);
}

// the faults a review of 0.3.0 found, with its numbers
static void review() {
    // 1: Fe 3p under Li 1s (30-60 %) and Cu 3p under Al 2p (20-60 %), both main lines measured: the true composition with
    // 35 % and 57 % (Li 41.14, Al 27.22 at.%) must lie inside the corrected ranges; 0.3.0 gave Li 30.8-35.0 and Al 30.8-40.0
    const QMap<QString, double> at{{"Li 1s", 40}, {"Al 2p", 40}, {"Cu 2p", 15}, {"Fe 2p", 1}, {"O 1s", 4}};
    const QVector<OverlapTerm> terms{{"Li 1s", "Fe 2p", {0.3, 0.6}, {1, 1}, 1, 1, true}, {"Al 2p", "Cu 2p", {0.2, 0.6}, {1, 1}, 1, 1, true}};
    const auto e = overlapEnds(at, terms);
    check(e["Li 1s"].first <= 41.14 && 41.14 <= e["Li 1s"].second && e["Al 2p"].first <= 27.22 && 27.22 <= e["Al 2p"].second, "review 1: independent overlaps, every combination");
    check(std::abs(e["Li 1s"].second - 43.75) < 1e-9 && std::abs(e["Al 2p"].first - 25) < 1e-9, "review 1: the corners");
    const auto alone = overlapEnds(at, terms, "Al 2p");
    // 2: a survey that ends at 1068 eV (0.25 eV steps) inside the Na 1s window 1066-1080 eV: nine clean points gave a limit of
    // 0.2 at.%; none may be given
    QVector<QPair<double, double>> sv;
    std::mt19937 g(31);
    for (int i = 0; i <= 4272; ++i) sv << qMakePair(i * 0.25, 1000 + noise::normal(g, 0, 10));
    const auto na = surveyArea(sv, 1066, 1080);
    check(na.first == 0 && na.second == 0, "review 2: no area, no limit from a window the survey covers in part");
    check(surveyArea(sv, 1050, 1064).second > 0, "review 2: a window inside the survey");
    // 3: N 1s window 392-409 eV, 1 eV steps, noise 10: a true peak of area 160, the three points at each end 16 and 12 high:
    // the measured area is -8
    QVector<QPair<double, double>> n1;
    double interior = 0;
    for (int e = 300; e <= 500; ++e) n1 << qMakePair(double(e), 1000 + noise::normal(g, 0, 10));
    for (auto &q : n1) if (q.first >= 395 && q.first <= 406) interior += q.second - 1000;
    for (auto &q : n1) {
        if (q.first >= 395 && q.first <= 406) q.second -= interior / 12;   // the rest of the noise in the window adds to 0
        if (q.first >= 392 && q.first <= 394) q.second = 1016;
        if (q.first >= 407 && q.first <= 409) q.second = 1012;
        if (q.first >= 399 && q.first <= 402) q.second += 40;
    }
    const auto nv = surveyArea(n1, 392, 409);
    QVector<double> d;   // the survey's noise as the program estimates it: median of the second differences, 40 eV around
    for (int i = 1; i + 1 < n1.size(); ++i) if (n1[i - 1].first >= 352 && n1[i + 1].first <= 449) d << std::abs(n1[i - 1].second - 2 * n1[i].second + n1[i + 1].second);
    std::sort(d.begin(), d.end());
    const double sd0 = d[d.size() / 2] / (0.6745 * std::sqrt(6.0)) * std::sqrt(18.0);   // 0.3.0
    check(std::abs(nv.first + 8) < 1e-6, "review 3: the measured area");
    check(std::abs(nv.second / sd0 - std::sqrt(2.0)) < 1e-6, "review 3: a straight background: sqrt(6*4 + 12) against sqrt(18)");
    // the review's numbers with noise 10: 3 x 60 = 180 reaches 160 - (-8); 3 x 42.4 = 127 did not
    check(nv.first + 3 * nv.second / sd0 * 10 * std::sqrt(18.0) >= 160 && nv.first + 3 * 10 * std::sqrt(18.0) < 160, "review 3: 3 sigma reaches the true area; that of 0.3.0 did not");
    // 4: K 2p in a scan of its own (short) and in the C 1s scan (long): the amount is from its own scan alone, so is its noise;
    // 0.3.0 put both in the noise, which came out about half
    double kStat[2] = {0, 0};
    for (int with = 0; with < 2; ++with) {
        Sample x;
        Region c, k;
        c.name = "C 1s", k.name = "K 2p", c.photon = k.photon = 1486.6, c.exposure = 100, k.exposure = 0.01;
        QVector<double> c1, k1, k2;
        for (double be = 275; be < 305; be += 0.1) {
            const double cv = 30000 * gauss(be - 285, 1.6), kv = with ? 3000 * gauss(be - 293, 1.6) : 0;
            c.be << be, c.bg << 1000, c1 << 1000 + cv, k1 << 1000 + kv, c.env << 1000 + cv + kv, c.spec << c.env.last();
        }
        c.comps << qMakePair(QString("C 1s 1"), c1);
        if (with) c.comps << qMakePair(QString("K 2p 1"), k1);
        for (double be = 286; be < 300; be += 0.1) k.be << be, k.bg << 1000, k2 << 1000 + 3000 * gauss(be - 293, 1.6), k.env << k2.last(), k.spec << k2.last();
        k.comps << qMakePair(QString("K 2p 1"), k2);
        x.regions << c << k;
        const Assessment q = assess(x);
        const int i = int(q.sigma.lines.indexOf("K 2p"));
        if (i >= 0) kStat[with] = q.sigma.sigma(i, 1);
    }
    if (!(kStat[0] > 0 && std::abs(kStat[1] / kStat[0] - 1) < 0.05)) std::printf("K 2p statistical sigma %g alone, %g also in C 1s\n", kStat[0], kStat[1]);
    check(kStat[0] > 0 && std::abs(kStat[1] / kStat[0] - 1) < 0.05, "review 4: a line counted in its own scan has the noise of that scan");
    check(std::abs(alone["Al 2p"].first - 100 * 16 / 76.0) < 1e-9 && std::abs(alone["Al 2p"].second - 100 * 32 / 92.0) < 1e-9, "review 1: one line alone");
}

// the faults a review of the 0.3.1 repairs found, with its numbers
static void review2() {
    // 1: Cu 3p (measured) and Ni 3p (not measured, 4 times the signal per atom) under Al 2p, both 20-70 %: at 70 % and 30 % the
    // shares fill the line and O 1s is 93.02 at.%; the corners alone gave at most 88.89
    const QMap<QString, double> at{{"Al 2p", 50}, {"O 1s", 50}};
    const QVector<OverlapTerm> two{{"Al 2p", "Cu 2p", {0.2, 0.7}, {1, 1}, 1, 1, true}, {"Al 2p", "Ni 2p", {0.2, 0.7}, {4, 4}, 1, 1, false}};
    const auto e = overlapEnds(at, two);
    check(std::abs(e["O 1s"].second - 5000 / 53.75) < 1e-9 && std::abs(e["O 1s"].first - 5000 / 82.5) < 1e-9, "review 1 (0.3.1): the shares of a line add to 1");
    // any shares within the ranges give a composition within the corrected ranges
    const QMap<QString, double> at3{{"Al 2p", 40}, {"Li 1s", 30}, {"O 1s", 30}};
    const QVector<OverlapTerm> box{{"Al 2p", "Cu 2p", {0.1, 0.6}, {1, 1}, 1, 1, true}, {"Al 2p", "Ni 2p", {0.2, 0.7}, {3, 3}, 1, 1, false},
                                   {"Al 2p", "Mg 2p", {0.1, 0.5}, {0.5, 0.5}, 1, 1, false}, {"Li 1s", "Fe 2p", {0.3, 0.9}, {2, 2}, 1, 1, false}};
    for (const auto &ts : {two, box}) {
        const auto &a = ts.size() == 2 ? at : at3;
        const auto r = overlapEnds(a, ts);
        std::mt19937 g(32);
        std::uniform_real_distribution<double> u(0, 1);
        bool inside = true;
        for (int k = 0; k < 3000; ++k) {
            QVector<OverlapTerm> one = ts;
            for (auto &q : one) q.s[0] = q.s[1] = q.s[0] + (q.s[1] - q.s[0]) * u(g);
            const auto p = overlapEnds(a, one);
            for (auto it = p.cbegin(); it != p.cend(); ++it) inside &= r[it.key()].first - 1e-9 <= it->first && it->first <= r[it.key()].second + 1e-9;
        }
        check(inside, "review 1 (0.3.1): any shares within the ranges lie within the corrected ranges");
    }
    // 2: the share of each overlap as reported: two on one line, 20-80 % each, gave 20-50 %; 40-50 % beside 20-150 % gave 40-25 %
    const QVector<OverlapTerm> a2{{"Al 2p", "Cu 2p", {0.2, 0.8}, {1, 1}, 1, 1, true}, {"Al 2p", "Ni 2p", {0.2, 0.8}, {1, 1}, 1, 1, true}},
        b2{{"Al 2p", "Cu 2p", {0.4, 0.5}, {1, 1}, 1, 1, true}, {"Al 2p", "Ni 2p", {0.2, 1.5}, {1, 1}, 1, 1, true}, {"Li 1s", "Fe 2p", {0.3, 0.6}, {1, 1}, 1, 1, true}};
    const auto sa = overlapShares(a2), sb = overlapShares(b2);
    check(std::abs(sa[0].first - 0.2) < 1e-12 && std::abs(sa[0].second - 0.8) < 1e-12, "review 2 (0.3.1): 20-80 % beside 20-80 %");
    check(std::abs(sb[0].first - 0.4 / 1.9) < 1e-12 && std::abs(sb[0].second - 0.5) < 1e-12, "review 2 (0.3.1): 40-50 % beside 20-150 %");
    check(std::abs(sb[1].first - 0.2) < 1e-12 && std::abs(sb[1].second - 1.5 / 1.9) < 1e-12 && sb[2].first == 0.3 && sb[2].second == 0.6, "review 2 (0.3.1): the others");
    std::mt19937 g2(33);
    std::uniform_real_distribution<double> u2(0, 1);
    bool within = true;
    for (int k = 0; k < 3000; ++k) {
        double v[3], al = 0;
        for (int i = 0; i < 3; ++i) v[i] = b2[i].s[0] + (b2[i].s[1] - b2[i].s[0]) * u2(g2);
        al = v[0] + v[1];
        for (int i = 0; i < 3; ++i) {
            const double p = v[i] / std::max(1.0, i < 2 ? al : v[2]);
            within &= sb[i].first - 1e-12 <= p && p <= sb[i].second + 1e-12;
        }
    }
    check(within, "review 2 (0.3.1): any shares within the ranges lie within the reported ones");
    // 3: a window with no peak, 20 eV at 0.5 eV steps (41 points) on a straight background: the area's standard deviation with
    // the noise of the background's ends is sqrt(41 * 41 / 6 - 41) = 15.47 times the noise of a point, not sqrt(41) = 6.40
    QVector<QPair<double, double>> flat;
    for (int i = 0; i <= 400; ++i) flat << qMakePair(i * 0.5, 5000 - 2.0 * i * 0.5 + (i % 2 ? -5 : 5));
    const double sd1 = 20 / (0.6745 * std::sqrt(6.0));   // the program's noise: second differences of 20
    const auto fa = surveyArea(flat, 100, 120);
    check(std::abs(fa.second - sd1 * std::sqrt(41 * 41 / 6.0 - 41) * 0.5) < 1e-6, "review 3 (0.3.1): the survey's area has the noise of its background's ends");
}

int main(int argc, char **argv) {
    Shapes = qEnvironmentVariableIsSet("SHAPES");   // Gauss-Lorentz peaks, half of the Al 2p lines metal ones with a tail
    if (argc > 2 && !std::strcmp(argv[1], "study")) return study(std::atoi(argv[2]), argc > 3 ? std::atoi(argv[3]) : 1, argc > 4 && !std::strcmp(argv[4], "fit"), !std::strcmp(argv[argc - 1], "each"));
    AmountPart big, small;
    big.line = "O 1s", big.amount = 95, big.noise = 0.01, big.area = 0.03;
    small.line = "N 1s", small.amount = 5, small.noise = 0.1, small.area = 0.03;
    const AtSigma s = atSigma({big, small});
    check(std::abs(s.sigma(0) - s.sigma(1)) < 1e-9, "two lines: the same absolute error");
    check(s.sigma(0) / s.at[0] < 0.01 && s.sigma(1) / s.at[1] > 0.1, "small for the main element, large for the trace");
    check(std::abs(s.sigma(1, 1) - 100 * 0.95 * 0.05 * std::hypot(0.01, 0.1)) < 1e-9, "the statistical part");
    check(std::abs(std::hypot(s.sigma(1, 1), s.sigma(1, 2)) - s.sigma(1)) < 1e-9, "the two parts");
    AmountPart third = small;
    third.line = "C 1s", third.amount = 40, third.kinetic = 1200, third.noise = NAN;
    const AtSigma t = atSigma({big, small, third});
    for (int i = 0; i < 3; ++i) {
        double a = 0, b = 0;
        for (int j = 0; j < 3; ++j) a += t.statistical[i][j], b += t.systematic[i][j];
        check(std::abs(a) < 1e-9 && std::abs(b) < 1e-9, "the at.% add to 100: every row of the covariance adds to 0");
    }
    // two lines of one scan whose areas are exchanged: more uncertain than independent ones, and the rows still add to 0
    const AtSigma e = atSigma({big, small, third}, {{1, 0, -0.0009, 0}});
    check(e.sigma(1, 1) > t.sigma(1, 1) && std::abs(e.statistical[1][0] + e.statistical[1][1] + e.statistical[1][2]) < 1e-9, "covariance of two lines in one scan");
    // a fit from elsewhere: two lines that overlap, far apart and close together
    double wide[2], one = 0;
    for (int near = 0; near < 3; ++near) {
        Sample x;
        Region r;
        r.name = "C 1s", r.photon = 1486.6, r.exposure = 1;
        QVector<double> k1, k2;
        for (double be = 275; be < 305; be += 0.1) {
            const double c1 = near == 2 ? 0 : 3000 * gauss(be - 285, 1.6), k = 300 * gauss(be - (near == 1 ? 286.2 : 295), 1.6);
            r.be << be, r.bg << 1000, k1 << 1000 + c1, k2 << 1000 + k, r.env << 1000 + c1 + k, r.spec << r.env.last();
        }
        if (near < 2) r.comps << qMakePair(QString("C 1s 1"), k1);
        r.comps << qMakePair(QString("K 2p 1"), k2);
        Region o = r;
        o.name = "O 1s", o.comps = {qMakePair(QString("O 1s 1"), near == 2 ? k2 : k1)}, o.env = o.spec = o.comps[0].second;
        for (double &v : o.be) v += 247;
        if (near < 2) x.regions << r << o;
        else r.be.resize(4), r.bg.resize(4), r.spec.resize(4), r.env.resize(4), r.comps = {qMakePair(QString("C 1s 1"), QVector<double>{1100, 1500, 1400, 1100})}, r.env = r.spec = r.comps[0].second, r.step = 1, r.be = {283, 284, 285, 286}, x.regions << r << o;
        const Assessment q = assess(x);
        if (near == 2) { check(std::isfinite(q.sigma.sigma(0)) && !q.sigmaText.contains("No spectrum"), "four points"); continue; }
        one = q.sigma.sigma(int(q.sigma.lines.indexOf("C 1s")), 1);
        wide[near] = q.sigma.sigma(int(q.sigma.lines.indexOf("K 2p")), 1) / q.sigma.at[int(q.sigma.lines.indexOf("K 2p"))];
    }
    check(wide[1] > 2 * wide[0] && one > 0, "a weak line under a strong one is less certain than beside it");
    check(plusMinus(12.34, 0.94) == QString::fromUtf8("12.3 ± 0.9") && plusMinus(31.4, 2.6) == QString::fromUtf8("31 ± 3") && plusMinus(0.512, 0.043) == QString::fromUtf8("0.51 ± 0.04") && plusMinus(100, NAN) == "100.0", "decimals");
    // an element measured with two lines that disagree: at least half of the disagreement is in its error, as a trace and above 80 at.%
    const auto factors = rsf();
    rsf()["Cu 3p"] = 0.957;   // the built-in table has one line per element
    for (const double carbon : {8.0, 0.12}) {
        double e[2];
        for (int apart = 0; apart < 2; ++apart) {
            Sample x;
            const auto line = [&](const char *name, double be0, double amount) {
                Region r;
                r.name = QLatin1String(name), r.photon = 1486.6, r.exposure = 1;
                QVector<double> k;
                for (double be = be0 - 12; be < be0 + 12; be += 0.1) k << 1000 + 4000 * amount * rsf()[r.name] * gauss(be - be0, 1.6), r.be << be, r.bg << 1000;
                r.env = r.spec = k, r.comps << qMakePair(r.name + " 1", k);
                x.regions << r;
            };
            line("C 1s", 285, carbon), line("Cu 2p", 933, 1), line("Cu 3p", 76, apart ? 1.8 : 1);
            const Assessment q = assess(x);
            const int i = int(q.sigma.lines.indexOf("Cu 2p"));
            double alone = NAN;
            for (const TotalRow &t : q.totals) if (t.line == "Cu 3p") alone = t.alone;
            check(i >= 0 && std::isfinite(alone) && (carbon > 1 || q.sigma.at[i] > 80), "two lines of Cu");
            if (i < 0) return 1;
            e[apart] = q.sigma.sigma(i, 2);
            if (apart) check(e[1] > 0.45 * std::abs(alone - q.sigma.at[i]) && e[1] >= e[0], "two lines that disagree: at least half of the difference");
            check(e[apart] < 100 - q.sigma.at[i] + 10 && std::abs(q.sigma.sigma(0) - q.sigma.sigma(1)) < 1e-6, "above 80 at.%: the error of the main element is that of the rest");
        }
    }
    rsf() = factors;
    faults();
    agree();
    review();
    review2();
    std::mt19937 g(6);
    Case c = make(g, false);
    const Assessment a = assess(c.s);
    const QJsonObject o = toJson(a)["totals"].toArray()[0].toObject();
    check(o["sigma"].toDouble() > 0 && o["sigma_statistical"].toDouble() > 0 && o["sigma_systematic"].toDouble() > 0, "json");
    check(answersText(a).contains(QString::fromUtf8(" ± ")) && amountsTable(a).contains(QString::fromUtf8("± is 1σ")), "text");
    if (failures) std::printf("%s\n", qPrintable(answersText(a)));
    c.s.regions.resize(1);
    check(std::isnan(assess(c.s).totals[0].sigma), "one line is 100 at.%: no uncertainty");
    failures += study(150, 1000, false);
    std::printf(failures ? "%d FAILED\n" : "all passed\n", failures);
    return failures ? 1 : 0;
}
