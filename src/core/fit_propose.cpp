// The model the program proposes (docs/fitting.md), and the fit of a whole sample.
#include "core/fit.h"

#include "core/checks.h"
#include "core/fit_texts.h"
#include "core/species.h"
#include "core/summary.h"

#include <algorithm>

#include <functional>
#include <numeric>

namespace xps {
namespace fit {
namespace {
constexpr double WeakTimes = 8;   // a line without a usable model whose area is less than so many errors is a weak one, not one of unknown shape; an assumption
constexpr double Clear = 10;   // BIC difference that decides (Kass, Raftery 1995: "very strong")

struct Line { double lo = NAN, hi = NAN, wmax = 3.2; bool metal = false; };
Line lineInfo(const QString &line) {   // where the main peak can be: the species library, else this table; 4 eV more for charging
    static const QMap<QString, QPair<double, double>> known{
        {"B 1s", {186, 195}}, {"N 1s", {397, 407}}, {"S 2p", {161, 170}}, {"Cl 2p", {197, 208}}, {"K 2p", {292, 294}}, {"Ca 2p", {346, 349}},
        {"Si 2p", {99, 104}}, {"Nb 3d", {202, 208}}, {"W 4f", {31, 36.5}}, {"Bi 4f", {156.5, 160}}, {"Cd 3d", {404.5, 406}}, {"Na 1s", {1070.5, 1072.5}},
        {"C 1s", {284, 291}}, {"P 2p", {132.7, 137.6}}, {"Ti 2p", {453.5, 460}}, {"V 2p", {512, 518}}, {"Mn 2p", {638.5, 645}}, {"Fe 2p", {706.5, 716}}, {"Co 2p", {778, 783}}, {"Ni 2p", {852, 858}}, {"Cu 2p", {932, 936}},
        {"Zn 2p", {1021, 1024}}, {"Br 3d", {67.5, 70}}, {"I 3d", {618, 620.5}}};
    Line l;
    double lo = INFINITY, hi = -INFINITY;
    for (const SpeciesRef &s : speciesLibrary())
        for (const SpeciesSite &t : s.sites) if (line == QLatin1String(t.line)) lo = std::min(lo, t.lo), hi = std::max(hi, t.hi);
    if (known.contains(line)) lo = std::min(lo, known[line].first), hi = std::max(hi, known[line].second);
    if (lo < hi) l.lo = lo - 4, l.hi = hi + 4;
    static const QSet<QString> metal2p{"Ti 2p", "V 2p", "Cr 2p", "Mn 2p", "Fe 2p", "Co 2p", "Ni 2p", "Cu 2p"};
    l.metal = metal2p.contains(line);
    if (l.metal) l.wmax = 4.5;
    return l;
}

// a peak at this energy that belongs to another measured element (V 2p1/2 in an O 1s scan): its name, else empty
QString foreignLine(const QString &line, double be, const QSet<QString> &measured) {
    const Doublet own = doubletTable().value(line, Doublet{0, 0});
    const Line o = lineInfo(line);
    if (!std::isfinite(o.lo) || (be > o.lo + 3 && be < o.hi - 3) || (own.split > 3 && be > o.lo + 3 && be < o.hi - 3 + own.split)) return QString();
    QStringList lines = doubletTable().keys();
    lines << QStringLiteral("O 1s") << QStringLiteral("C 1s") << QStringLiteral("N 1s") << QStringLiteral("F 1s");
    for (const QString &l : lines) {
        if (l == line || !measured.contains(l.section(' ', 0, 0))) continue;
        const Line q = lineInfo(l);
        const double split = doubletTable().value(l, Doublet{0, 0}).split;
        if (be > q.lo + 3.5 && be < q.hi - 3.5) return l + (l.endsWith('p') ? QStringLiteral(" 3/2") : l.endsWith('d') ? QStringLiteral(" 5/2") : l.endsWith('f') ? QStringLiteral(" 7/2") : QStringLiteral(" line"));
        if (split > 0 && be > q.lo + 3.5 + split && be < q.hi - 3 + split) return l + (l.endsWith('p') ? QStringLiteral(" 1/2") : l.endsWith('d') ? QStringLiteral(" 3/2") : QStringLiteral(" 5/2"));
    }
    return QString();
}

QString notAssigned() { return QStringLiteral("not assigned"); }   // the line of a peak that belongs to no known one

QVector<double> smooth(const QVector<double> &y, int m) {
    QVector<double> o(y.size());
    for (int i = 0; i < y.size(); ++i) {
        double s = 0;
        int c = 0;
        for (int k = std::max(0, i - m); k <= std::min(int(y.size()) - 1, i + m); ++k) s += y[k], ++c;
        o[i] = s / c;
    }
    return o;
}

int ownCount(const Model &m) {   // without the 3p line of another element, which is in every model and comes last
    return int(std::count_if(m.peaks.cbegin(), m.peaks.cend(), [](const Peak &k) { return !k.under; }));
}
const QString TooWeak = QStringLiteral("a component too weak");
namespace sp2 {
constexpr double AlphaMin = 0.048, AlphaMax = 0.11;   // exponent of the tail: 0.048 to 0.10 in graphite, 0.11 in metallic nanotubes (docs/fitting.md [16])
constexpr double Widest = 1.5;       // FWHM of its symmetric part, an assumption: graphite 0.4-1.0, fine sp2 carbon up to 1.3; wider is uneven charging or several species
constexpr double Satellite = 4.5;    // eV above the main peak: farther away a peak may be as broad as the satellite of aromatic carbon
}

double bic(const Fit &f, double chat) { return f.select / chat + f.nfree * std::log(double(f.points)); }

bool charged(const Fit &f) {   // every peak drawn out alike: uneven charging (Tail with the exponent 1)
    return !f.model.peaks.isEmpty() && hasTail(f.model.peaks[0].shape) && f.model.peaks[0].p[Alpha].fixed && f.model.peaks[0].p[Alpha].value > 0.99;
}

bool partly(const Fit &f) {   // a part of the surface unevenly charged: of every species a drawn-out peak and a sharp one at the same energy
    return partlyCharged(f.model);
}

QString describe(const Fit &f) {
    const auto &p = f.model.peaks;
    const int n = ownCount(f.model);
    QString s = QStringLiteral("%1 %2").arg(n).arg(n == 1 ? QStringLiteral("component") : QStringLiteral("components"));
    if (n == 0) return QStringLiteral("no peak");
    if (partly(f)) return (partlyCharged(f.model) == 1 ? QStringLiteral("1 component, a part of it drawn out") : QStringLiteral("%1 components, a part of each drawn out").arg(partlyCharged(f.model))) + (f.model.back.p[Slope].fixed ? QString() : QStringLiteral(", sloping background"));
    if (charged(f)) return s + QStringLiteral(", all drawn out alike") + (f.model.back.p[Slope].fixed ? QString() : QStringLiteral(", sloping background"));
    int tail = -1, other = -1;   // the main peak of C 1s has a width and an m of its own, the others share theirs
    for (int i = 0; i < n; ++i) (hasTail(p[i].shape) ? tail : other) = i;
    const bool graphite = tail >= 0 && p[tail].line == QLatin1String("C 1s");
    if (hasTail(p[0].shape)) s += QStringLiteral(", tail on the first");
    else for (int i = 1; i < n; ++i) if (hasTail(p[i].shape)) s += QStringLiteral(", tail on number %1").arg(i + 1);
    if (p[0].shape == Shape::Voigt || p[0].shape == Shape::VoigtTail) s += QStringLiteral(", Voigt");
    const auto mixFree = [&](int i) { return i >= 0 && !p[i].p[Mix].fixed; };
    if (graphite && other >= 0 && mixFree(tail) != mixFree(other)) s += mixFree(tail) ? QStringLiteral(", m of the tailed one free") : QStringLiteral(", m of the others free");
    else if (!p[0].p[Mix].fixed) s += QStringLiteral(", m free");
    if (graphite ? std::count_if(p.cbegin(), p.cbegin() + n, [&](const Peak &k) { return !hasTail(k.shape) && k.p[Centre].value <= p[tail].p[Centre].value + sp2::Satellite && k.p[Fwhm].tie.isEmpty(); }) > 1
            : n > 1 && p[1].p[Fwhm].tie.isEmpty()) s += QStringLiteral(", widths free");
    if (!f.model.back.p[Slope].fixed) s += QStringLiteral(", sloping background");
    return s;
}

double sp2Main(const Fit &f) {   // energy of the C 1s peak with the tail of sp2 carbon; NaN: none
    if (charged(f)) return NAN;
    for (const Peak &k : f.model.peaks) if (!k.under && hasTail(k.shape) && k.line == QLatin1String("C 1s")) return k.p[Centre].value;
    return NAN;
}

// why this fit is not offered: every component must be real, of a possible width, and apart from its neighbours; empty when it is fine
// covered: a satellite of sp2 carbon may be hidden by another peak (CF2), so the peaks at its energies need no significance
QString against(const Fit &f, bool covered = false) {
    if (!f.ok) return QStringLiteral("not fitted");
    if (!f.reject.isEmpty()) return f.reject;
    const auto &p = f.model.peaks;
    const int n = ownCount(f.model);
    double sum = 0;
    for (int i = 0; i < n; ++i) sum += p[i].p[Area].value;
    for (int i = 0; i < n; ++i) {
        const double a = p[i].p[Area].value, w = p[i].p[Fwhm].value;
        const double noise = p[i].p[Area].err / std::sqrt(std::max(1.0, f.chi2r));   // without the misfit, which a better model takes away
        // beside sp2 carbon every area depends on that of the tail, so its uncertainty says less about whether the peak is there (BIC does): 3 sigma; the satellite is expected: 2 sigma
        const double c = sp2Main(f);
        const bool satellite = std::isfinite(c) && p[i].p[Centre].value > c + sp2::Satellite;
        if (satellite ? !covered && !(a > 2 * noise) : !(a > (std::isfinite(c) ? 3 : 5) * noise) || !(a > 3 * p[i].p[Area].err)) return TooWeak;
        if (n > 1 && !(a > 0.01 * sum)) return TooWeak;
        if (std::isfinite(c) && !satellite && w > lineInfo(p[i].line).wmax) return QStringLiteral("a component too wide or too narrow");   // it moved in from the satellite's energies with the satellite's width
        if (p[i].p[Centre].atLimit) return QStringLiteral("a component outside the line's energies");
        if (p[i].p[Fwhm].atLimit && n > 1) return QStringLiteral("a component too wide or too narrow");
        for (int j = 0; j < (partly(f) ? i / 2 * 2 : i); ++j)
            if (std::abs(p[i].p[Centre].value - p[j].p[Centre].value) < 0.4 * std::min(w, p[j].p[Fwhm].value)) return QStringLiteral("two components at one energy");
    }
    return QString();
}
// a peak much wider than the narrowest one of the line stands for several species; the satellite of sp2 carbon is wide by itself
int several(const Fit &f) {   // -1: none
    const auto &p = f.model.peaks;
    const int n = ownCount(f.model);
    double narrow = INFINITY;
    for (int i = 0; i < n; ++i) narrow = std::min(narrow, p[i].p[Fwhm].value);
    const double c = sp2Main(f);
    for (int i = 0; i < n; ++i)
        if (!lineInfo(p[i].line).metal && p[i].p[Fwhm].value > std::max(2.2, 1.5 * narrow) && !(p[i].p[Centre].value > c + sp2::Satellite)) return i;
    return -1;
}
bool sensible(const Fit &f) { return against(f).isEmpty(); }

void sortPeaks(Model &m) {   // in BE order, ties to the first; names 1, 2, ...; another element's 3p line stays last, as it is
    QVector<Peak> under;
    for (const Peak &k : m.peaks) if (k.under) under << k;
    m.peaks.removeIf([](const Peak &k) { return k.under; });
    std::stable_sort(m.peaks.begin(), m.peaks.end(), [](const Peak &a, const Peak &b) { return a.p[Centre].value < b.p[Centre].value; });
    // the parameters all follow: whichever peak was the master, the first becomes it
    for (int par : {int(Fwhm), int(Mix), int(WidthRatio)}) {
        int master = -1;
        for (int i = 0; i < m.peaks.size(); ++i) if (m.peaks[i].p[par].tie.isEmpty() && !m.peaks[i].p[par].fixed) { master = i; break; }
        const bool tied = std::any_of(m.peaks.cbegin(), m.peaks.cend(), [par](const Peak &k) { return !k.p[par].tie.isEmpty(); });
        if (!tied || master < 0) continue;
        const Param q = m.peaks[master].p[par];
        for (int i = 0; i < m.peaks.size(); ++i) {
            const double was = m.peaks[i].p[par].value;   // where a fit with this parameter free starts
            m.peaks[i].p[par] = i ? Param::tied(QStringLiteral("\x01"), 1) : q;
            if (i) m.peaks[i].p[par].value = was;
        }
    }
    for (int i = 0; i < m.peaks.size(); ++i) m.peaks[i].name = m.peaks[i].line + QStringLiteral(" %1").arg(i + 1);
    for (Peak &k : m.peaks) for (Param &q : k.p) if (q.tie == QStringLiteral("\x01")) q.tie = m.peaks[0].name;
    m.peaks += under;
}

// The uncertainty of a chosen model does not contain the choice. The models that describe the data about as well (BIC within Clear)
// count with the weight w = exp(-dBIC/2) (Kass, Raftery 1995): variance = sum of w (own variance + squared difference to the chosen one).
// Never smaller than without. Models with another number of components change the total; their difference is shared out by area.
// extra: added to the BIC of each of the others, less that of the chosen one
void modelSpread(Fit *f, const QVector<Fit> &others, double chat, const QVector<double> &extra = {}) {
    if (f->areaCov.isEmpty()) return;
    auto &ps = f->model.peaks;
    const int np = int(ps.size()), own = ownCount(f->model);
    auto sums = [&](const Fit &g, double *var) {
        double t = 0;
        *var = 0;
        const int n = ownCount(g.model);
        for (int i = 0; i < n; ++i) { t += g.model.peaks[i].p[Area].value; for (int j = 0; j < n; ++j) *var += g.areaCov[i][j]; }
        return t;
    };
    auto underOf = [](const Fit &g) { double a = 0; for (const Peak &k : g.model.peaks) if (k.under) a += k.p[Area].value; return a; };   // the 3p lines of other elements
    const double under0 = underOf(*f);
    double least = bic(*f, chat), var0, all = 0;
    const double total = sums(*f, &var0);
    auto added = [&](int i) { return i < extra.size() ? extra[i] : 0.0; };
    for (int i = 0; i < others.size(); ++i) if (!others[i].areaCov.isEmpty()) least = std::min(least, bic(others[i], chat) + added(i));
    QVector<QVector<double>> cov(np, QVector<double>(np, 0.0));
    QVector<double> centre(np, 0.0), width(np, 0.0);
    auto add = [&](const Fit &g, double more) {
        const double w = std::exp(-(bic(g, chat) + more - least) / 2);
        const bool same = ownCount(g.model) == own && g.model.peaks.size() == np;
        double var;
        const double t = sums(g, &var);
        QVector<double> d(np, 0.0);
        for (int i = 0; i < np; ++i)
            if (same) d[i] = g.model.peaks[i].p[Area].value - ps[i].p[Area].value;
            else d[i] = i < own ? (t - total) * ps[i].p[Area].value / total : under0 > 0 ? (underOf(g) - under0) * ps[i].p[Area].value / under0 : 0;
        const auto &c = same && var > var0 ? g.areaCov : f->areaCov;
        const double wider = same ? 0 : std::max(0.0, var - var0) / (total * total);   // a total less certain in the other model, shared out by area as well
        for (int i = 0; i < np; ++i) for (int j = 0; j < np; ++j)
            cov[i][j] += w * (c[i][j] + d[i] * d[j] + (i < own && j < own ? wider * ps[i].p[Area].value * ps[j].p[Area].value : 0));
        for (int i = 0; i < np; ++i)
            for (const auto &[q, o] : {std::pair(int(Centre), &centre), std::pair(int(Fwhm), &width)}) {
                const double e0 = ps[i].p[q].err, e1 = same ? g.model.peaks[i].p[q].err : NAN, x = same ? g.model.peaks[i].p[q].value - ps[i].p[q].value : 0;
                (*o)[i] += w * (std::pow(std::isfinite(e1) ? std::max(e0, e1) : e0, 2) + x * x);
            }
        all += w;
    };
    add(*f, 0);
    for (int i = 0; i < others.size(); ++i) if (!others[i].areaCov.isEmpty()) add(others[i], added(i));
    for (int i = 0; i < np; ++i) {
        for (int j = 0; j < np; ++j) cov[i][j] /= all;
        cov[i][i] = std::max(cov[i][i], f->areaCov[i][i]);
        if (std::isfinite(ps[i].p[Area].err)) ps[i].p[Area].err = std::sqrt(cov[i][i]);
        if (std::isfinite(ps[i].p[Centre].err)) ps[i].p[Centre].err = std::sqrt(centre[i] / all);
        if (std::isfinite(ps[i].p[Fwhm].err)) ps[i].p[Fwhm].err = std::sqrt(width[i] / all);
    }
    f->areaCov = cov;
    setTotal(f, base(f->model.region));
}

Notes searchNotes(const Region &r, const Fit &f) {   // what the search for the model found, for a proposal and for the saved fit
    const ChoiceSpread &c = f.model.choice;
    Notes n;
    if (c.cut > 0.1) n << texts::partlyCut(r.name, std::lround(100 * c.cut));
    if (const int wide = several(f); wide >= 0) n << texts::several(r.name, numberOf(f, wide));
    for (int i = 0; i < f.model.peaks.size() && std::isfinite(c.plain); ++i)
        if (!f.model.peaks[i].under && hasTail(f.model.peaks[i].shape)) { n << texts::whyTail(r.name, numberOf(f, i), c.sp2 == 3, f.chi2r, ownCount(f.model), c.plain, c.plainPeaks); break; }
    if (c.sp2 == 1 || c.sp2 == 2) n << (c.sp2 == 2 ? texts::sp2OrCharged(r.name) : texts::maybeSp2(r.name));
    if (c.tail > 0.03) n << texts::maybeWeakTail(r.name, 100 * c.tail);
    if (partly(f)) {
        const Peak &drawn = f.model.peaks[0], &sharp = f.model.peaks[1];
        n << texts::partlyCharged(r.name, partlyCharged(f.model), sharp.p[Centre].value, 100 * drawn.p[Area].value / (drawn.p[Area].value + sharp.p[Area].value), drawn.p[Cut].value);
    } else if (charged(f) && f.model.peaks[0].p[Cut].value > 0.4) n << texts::smeared(r.name, f.model.peaks[0].p[Cut].value);
    return n;
}
double sumOf(const Region &r) { double t = 0; for (double v : r.spec) if (std::isfinite(v)) t += v; return t; }
void modelSpreads(const Region &r, Fit *f, const QVector<Fit> &others, double chat, const QVector<double> &extra = {}) {   // with the uncertainty of the shape, and without
    if (f->areaCov.isEmpty()) return;
    const Fit was = *f;
    auto noise = [](Fit g) { if (!g.noiseCov.isEmpty()) g.areaCov = g.noiseCov; g.noiseCov.clear(); return g; };
    Fit plain = noise(*f);
    QVector<Fit> of;
    for (const Fit &g : others) of << noise(g);
    modelSpread(&plain, of, chat, extra);
    f->noiseCov = plain.areaCov;
    modelSpread(f, others, chat, extra);
    // what was added, for the saved file
    const int np = int(f->model.peaks.size());
    ChoiceSpread &c = f->model.choice;
    if (c.area.size() != np) c.area = c.noise = QVector<QVector<double>>(np, QVector<double>(np, 0.0)), c.centre = c.width = QVector<double>(np, 0.0);
    const auto &noise0 = was.noiseCov.isEmpty() ? was.areaCov : was.noiseCov;
    for (int i = 0; i < np; ++i) {
        for (int j = 0; j < np; ++j) c.area[i][j] += f->areaCov[i][j] - was.areaCov[i][j], c.noise[i][j] += f->noiseCov[i][j] - noise0[i][j];
        for (const auto &[q, v] : {std::pair(int(Centre), &c.centre), std::pair(int(Fwhm), &c.width)})
            if (const double a = was.model.peaks[i].p[q].err, b = f->model.peaks[i].p[q].err; std::isfinite(a) && std::isfinite(b)) (*v)[i] += b * b - a * a;
    }
    c.cps = sumOf(r);
}

namespace auger {   // Na KLL beside O 1s with Al Kα: all its peaks together, area relative to Na 1s. Assumptions (docs/fitting.md)
constexpr double From = 534.5, To = 539, Usual = 0.09, UsualErr = 0.04, Most = 0.2;
}
// An area known from another line: area ÷ transmission there × by, seen through the transmission here
void knownArea(const Region &r, Peak &k, double area, double err) {
    Param &c = k.p[Area];
    double t = 1, far = INFINITY, centre = k.p[Centre].value;
    if (!std::isfinite(centre) && !r.be.isEmpty()) centre = (r.be.first() + r.be.last()) / 2;   // it follows another peak: transmission hardly changes within one scan
    for (int g = 0; g < r.be.size() && r.trans.size() == r.be.size(); ++g)
        if (r.trans[g] > 0 && std::abs(r.be[g] - centre) < far) far = std::abs(r.be[g] - centre), t = r.trans[g];
    const double e = std::isfinite(err) ? err : 0;
    c.value = c.prior = area * c.by * t;
    c.priorErr = t * std::sqrt(e * e * c.by * c.by + area * area * c.byErr * c.byErr);
    c.fixed = !(c.priorErr > 0);
    c.lo = 0, c.hi = std::numeric_limits<double>::infinity();
}

// 3p lines of a metal under Li 1s and Al 2p, and Nb 4p under W 4f. Areas relative to 2p: sigmas() in checks.h, as in the checks; Nb 4p relative to Nb 3d: cross-sections at 1.5 keV of Scofield, UCRL-51326 (docs/rsf.md). Energies, distances, widths: docs/fitting.md
struct Under {
    const char *line, *el;
    double lo, hi, split;          // position of the 3p or 4p (3/2) line; distance of the 1/2 line, 0: one unresolved peak
    bool niobium() const { return QLatin1String(el) == QLatin1String("Nb"); }
    Sigma sigma() const { return niobium() ? Sigma{44452 + 64443, 5325.8 + 10268, 207.1, 35.5} : sigmas()[QLatin1String(el)]; }
    double low() const { return sigma().low(); }
    double high() const { return sigma().high(); }
    QString name() const { return QString::fromLatin1(el) + (niobium() ? QStringLiteral(" 4p") : QStringLiteral(" 3p")); }
    QString from() const { return QString::fromLatin1(el) + (niobium() ? QStringLiteral(" 3d") : QStringLiteral(" 2p")); }
};
QString mainOf(const QString &under) {   // the strong line that gives the area: Fe 3p -> Fe 2p, Nb 4p -> Nb 3d
    return under.section(' ', 0, 0) + (under.endsWith(QLatin1String(" 4p")) ? QStringLiteral(" 3d") : QStringLiteral(" 2p"));
}
const Under under3pTable[] = {
    {"Al 2p", "Cu", 74.4, 77.6, 2.3},
    {"Li 1s", "Fe", 52, 57, 0},
    {"Li 1s", "Mn", 46.5, 51, 0},
    {"Li 1s", "Co", 58.5, 62.5, 0},
    {"Li 1s", "Ni", 65.5, 69, 1.8},
    {"W 4f", "Nb", 34.2, 36.6, 1.8}};   // of Nb: Nb₂O₅; the fit takes them from Nb 3d
// lines of an element that lie on another line; those of the table under3pTable are in the fit when their strong line was measured
bool overlapped(const QString &line, const QSet<QString> &elements) {
    static const QMultiMap<QString, QString> t{{"Al 2p", "Cu"}, {"Al 2p", "Ni"}, {"Al 2s", "Cu"}, {"Cu 3p", "Al"}, {"Ni 3p", "Al"}, {"Ni 2p", "F"}, {"Mn 2p", "Ni"}, {"Fe 2p", "Ni"}, {"Fe 2p", "Co"}};   // Al 2s: Cu 3s
    const auto with = t.values(line);
    return std::any_of(with.cbegin(), with.cend(), [&](const QString &e) { return elements.contains(e); });
}
const QString potassium = QStringLiteral("K 2p"), sodiumAuger = QStringLiteral("Na KLL");
QString sourceOf(const Peak &k, const QString &region) {   // the line of another region that gives the area of this one; in models saved before the file named it: by the name of the line
    if (k.from == QLatin1String("given") || k.from == base(region) || k.line == base(region) || (!std::isfinite(k.p[Area].known) && k.p[Area].tieRegion.isEmpty())) return {};
    if (!k.from.isEmpty()) return k.from;
    QString from = k.line == potassium ? QStringLiteral("K 2s") : k.line == sodiumAuger ? QStringLiteral("Na 1s") : QString();
    for (const Under &u : under3pTable) if (u.name() == k.line && base(region) == QLatin1String(u.line)) from = u.from();
    return k.p[Area].tieRegion.isEmpty() || k.p[Area].tieRegion == from ? from : QString();
}
// Nb 4p from the main peak of Nb 3d in the same measurement: the distance hardly changes with the compound and not with charging. The metal: 202.3 - 30.8 = 171.5 eV; 0.2 eV more and the ± for oxides are assumptions.
constexpr double NbBy = 171.7, NbByErr = 0.5, NbReach = 1.2;   // expected ± 1 sigma, never farther than
Peak under3p(const Region &r, const Under &u, double area, double err, const Peak *main) {
    Peak k;
    k.name = k.line = u.name(), k.under = true, k.from = u.from();
    k.p[Centre] = Param::free((u.lo + u.hi) / 2, u.lo, u.hi);
    k.p[Fwhm] = u.niobium() ? Param::free(2.3, 1.5, 3.5) : Param::free(2.6, 1.8, 4);
    if (u.split > 0) k.split = u.split, k.ratio = 0.5, k.shape = Shape::Voigt, k.p[Mix] = Param::fix(0.7);
    if (u.niobium()) k.p[WidthRatio] = Param::fix(1.2);   // 4p1/2 is the broader one (super-Coster-Kronig decay)
    if (u.niobium() && main) {
        Param &c = k.p[Centre];
        c.prior = c.value, c.priorErr = std::hypot(NbByErr, std::isfinite(main->p[Centre].err) ? main->p[Centre].err : 0);
    }
    Param &a = k.p[Area];
    a.known = area, a.knownErr = err, a.by = (u.low() + u.high()) / 2, a.byErr = u.niobium() ? 0.02 : (u.high() - u.low()) / 2;   // the range of Nb is narrow (4p and 3d are close in kinetic energy): 0.02 is an assumption
    knownArea(r, k, area, err);
    return k;
}

// equal distances in three or more lines: possible copies from uneven charging
Ladder equalDistances(const SampleFit &f) {
    QMap<QString, QVector<Component>> cs;
    for (int i = 0; i < f.data.size(); ++i) {
        if (!f.fits[i].fit.ok || f.data[i].name != base(f.data[i].name)) continue;
        for (const Peak &k : f.fits[i].fit.model.peaks) {
            if (k.line != base(f.data[i].name)) continue;   // another element's
            Component c;
            c.name = k.ratio > 0 ? k.line + (k.line.endsWith('p') ? " 3/2" : k.line.endsWith('d') ? " 5/2" : " 7/2") : k.name;   // a doublet is one component here
            c.centre = k.p[Centre].value, c.fwhm = k.p[Fwhm].value, c.area = k.p[Area].value, c.areaT = k.areaT, c.height = c.area / c.fwhm;
            cs[f.data[i].name] << c;
        }
    }
    return ladderTest(cs);
}
void sayDistances(const Ladder &l, const QString &h, Proposal *p) {   // h: the name of the scan
    if (!l.found || !p->fit.ok || h != base(h) || !l.hit.contains(h)) return;
    auto &ps = p->fit.model.peaks;
    int big = 0;
    for (int i = 1; i < ps.size(); ++i) if (ps[i].line == base(h) && (ps[big].line != base(h) || ps[i].p[Area].value > ps[big].p[Area].value)) big = i;
    for (int i = 0; i < ps.size(); ++i) {
        const double q = std::abs(ps[i].p[Centre].value - ps[big].p[Centre].value) / l.g;
        ps[i].copy = l.sure && i != big && ps[i].line == base(h) && std::round(q) >= 1 && std::abs(q - std::round(q)) * l.g <= 0.25;
    }
    p->notes << (l.sure ? texts::copies(h, l.mean) : texts::equalSteps(h, l.mean));
    p->notes.last().distances = true;
}

// W 5p3/2 beside W 4f, one for each group of W 4f peaks (metal, oxide), its area known from that group: f is a fit without it. The data reach to `end`.
// 5p3/2 ÷ 4f = 10899 ÷ (57281 + 72654) (Scofield, UCRL-51326), 5.7 eV above W 4f7/2, in the metal 5.5 eV. docs/fitting.md
const QString tungsten = QStringLiteral("W 5p");
namespace w5p {
constexpr double ByArea = 0.085, ByAreaErr = 0.025, By = 5.7, ByMetal = 5.5, ByErr = 0.3, Reach = 1.2, Metal = 33;   // Metal: W 4f7/2 below this energy
constexpr double Gap = 1.5, Least = 0.1;   // between two groups (eV); smallest group ÷ all of W 4f
}
QVector<Peak> tungsten5p(const Region &r, const Fit &f, double end) {
    QVector<Peak> out;
    const QString line = base(r.name);
    if (line != QLatin1String("W 4f") || !f.ok) return out;
    struct Group { double from, to, area; };
    QVector<Peak> own;
    double all = 0;
    for (const Peak &k : f.model.peaks) {
        if (k.line != line || !(k.areaT > 0)) continue;
        double below = 0;   // W 4f to which this peak may be the 5p3/2 line
        for (const Peak &g : f.model.peaks) if (const double by = k.p[Centre].value - g.p[Centre].value; g.line == line && std::abs(by - w5p::By) < w5p::Reach) below += g.areaT;
        if (k.areaT > 0.25 * below) own << k, all += k.areaT;
    }
    std::sort(own.begin(), own.end(), [](const Peak &a, const Peak &b) { return a.p[Centre].value < b.p[Centre].value; });
    for (int i = 0; i < own.size();) {
        double area = 0, sum = 0;
        int j = i;
        do area += own[j].areaT, sum += own[j].areaT * own[j].p[Centre].value, ++j;
        while (j < own.size() && own[j].p[Centre].value - own[j - 1].p[Centre].value <= w5p::Gap);
        i = j;
        const double at = sum / area, c = at + (at < w5p::Metal ? w5p::ByMetal : w5p::By);
        if (area < w5p::Least * all || c - 1 > end) continue;
        Peak k;
        k.line = tungsten, k.name = out.isEmpty() ? tungsten : tungsten + QStringLiteral(" (%1)").arg(out.size() + 1);
        k.under = true, k.from = line, k.shape = Shape::Voigt, k.p[Mix] = Param::fix(0.7);
        k.p[Centre] = Param::free(c, c - w5p::Reach, c + w5p::Reach);
        k.p[Centre].prior = c, k.p[Centre].priorErr = w5p::ByErr;
        k.p[Fwhm] = Param::free(2.1, 1.2, 4);
        k.p[Fwhm].prior = 2.1, k.p[Fwhm].priorErr = 0.6;   // 1.7 eV in the metal; the rest is an assumption
        k.p[Area].known = area, k.p[Area].knownErr = 0, k.p[Area].by = w5p::ByArea, k.p[Area].byErr = w5p::ByAreaErr;
        knownArea(r, k, area, 0);
        out << k;
    }
    return out;
}

// K 2p beside C 1s: distance from the main C 1s peak (KCl 292.9, KBr 293.2 eV with C-C at 284.8 eV; 1.5 eV more to each side: C-C and C-O fitted as one peak lie up to 0.9 eV higher), K 2p / K 2s. docs/fitting.md
constexpr double KFrom = 6.3, KTo = 9.6, KByS = (1.35 + 2.62) / 2.27;
Peak potassium2p(double main) {
    Peak k;
    k.name = k.line = potassium, k.under = true, k.from = QStringLiteral("K 2s");
    k.p[Centre] = Param::free(main + 8.3, main + KFrom, main + KTo);
    k.p[Fwhm] = Param::free(1.4, 0.6, 2.8);
    k.split = doubletTable()[potassium].split, k.ratio = doubletTable()[potassium].ratio;
    return k;
}

// Lines of other elements where a scan has its own line, besides those with a treatment of their own (3p lines, W 5p, Na KLL). lo, hi: where the stronger peak can be;
// split and ratio of the doublet; alone: here, from..to, no usual compound of the scan's own element has a peak, so that one peak is enough. docs/fitting.md, "Lines of other elements"
struct Guest { const char *host, *line; double lo, hi, split, ratio, from, to; const char *strong; double strongBe; bool whole, under; };   // whole: compared with the scan's own line, not added to it; under: may also lie under the main peak
const Guest guests[] = {
    {"C 1s", "K 2p", 291, 294.6, 2.8, 0.5, 0, 0, "K 2s", 378, false, false},
    {"C 1s", "Ru 3d", 279.3, 282.3, 4.2, 0.667, 279.3, 282.3, "Ru 3p", 461, false, false},
    {"Co 2p", "Ba 3d", 778.5, 782, 15.2, 0.667, 0, 0, "Ba 4d", 90, true, false},
    {"O 1s", "Sb 3d", 527.5, 532, 9.3, 0.667, 0, 0, "Sb 3p", 766, false, false},
    {"Ti 2p", "Ru 3p", 460.6, 463.9, 22.1, 0.5, 460.6, 463.9, "Ru 3d", 280, false, false},
    {"Al 2p", "Cu 3p", 74, 77.8, 2.2, 0.5, 75.9, 78.5, "Cu 2p", 933, false, true},
    {"S 2p", "Se 3p", 160, 163.5, 5.8, 0.5, 0, 0, "Se 3d", 55, false, false},
    {"S 2p", "Bi 4f", 156.5, 160.5, 5.3, 0.75, 156.5, 159.8, "Bi 4d", 440, false, false},
    {"N 1s", "Mo 3p", 393.5, 399.5, 17.6, 0.5, 0, 0, "Mo 3d", 229, false, false}};
// the calls of the functions below; when the caller has stopped the calculation all of it is left at once, by this exception
struct Stopped {};
void look(const std::atomic_bool *stop) { if (stop && *stop) throw Stopped(); }
Fit fitOrStop(const Region &r, const Model &m, const std::atomic_bool *stop, bool retry = false) {
    look(stop);
    Fit f = fitRegion(r, m, stop, retry);
    look(stop);
    return f;
}
void spreadOrStop(const Region &r, Fit *f, const std::atomic_bool *stop) { backgroundSpread(r, f, stop), look(stop); }

// which peaks cannot be separated. mine: the peaks of the line itself, with increasing energy
void groups(Fit *f, const QVector<int> &mine) {
    for (int i = 0; i < 2 * partlyCharged(f->model); ++i) f->model.peaks[i].group = i / 2 + 1;
    // a component whose area is hardly larger than its uncertainty, while the sum with a neighbour is much better known: the sum is the result
    if (!f->areaCov.isEmpty()) {
        auto &ps = f->model.peaks;
        int count = 0;
        for (int at = 0; at < mine.size() && !partly(*f); ++at) {
            const int i = mine[at];
            const double v = f->areaCov[i][i], x = ps[i].p[Area].value;
            if (ps[i].group || !(std::sqrt(v) > 0.6 * x)) continue;
            int with = -1;
            for (int j : {mine.value(at - 1, -1), mine.value(at + 1, -1)}) if (j >= 0 && f->areaCov[i][j] < 0 && (with < 0 || f->areaCov[i][j] < f->areaCov[i][with])) with = j;
            if (with < 0) continue;
            const double err = std::sqrt(std::max(0.0, v + f->areaCov[with][with] + 2 * f->areaCov[i][with]));
            if (!(err < 0.5 * std::sqrt(v))) continue;
            const int number = ps[with].group ? ps[with].group : ++count;
            ps[i].group = ps[with].group = number, ps[i].merged = ps[with].merged = true;
        }
    }
}
QVector<int> ownPeaks(const Fit &f, const QString &line) {
    QVector<int> n;
    for (int i : byEnergy(f)) if (const Peak &k = f.model.peaks[i]; k.line == line && !k.under) n << i;
    return n;
}
// What the peaks of a fitted model are worth, whoever made it: which cannot be separated, and which are no more than the shape of one peak.
// mine: the peaks of the line itself, with increasing energy
void marks(const Region &r, Proposal *p, const QVector<int> &mine, const std::atomic_bool *stop) {
    if (mine.isEmpty()) return;
    Proposal &out = *p;
    const Fit f = out.fit;
    const Line info = lineInfo(base(r.name));
    const double step = (f.be.last() - f.be.first()) / (f.be.size() - 1);
    const auto own = [&](const Peak &k) { return std::any_of(mine.cbegin(), mine.cend(), [&](int i) { return f.model.peaks[i].name == k.name; }); };
    groups(&out.fit, mine);
    // are the components more than the shape of one peak? the largest with a tail instead of those on its high-BE side
    int big = mine[0];
    const auto &ps = out.fit.model.peaks;
    for (int i : mine) if (ps[i].p[Area].value > ps[big].p[Area].value) big = i;
    const double wide = ps[big].p[Fwhm].value;
    if ((!info.metal && wide > 2.5) || wide > 3) out.totalOnly = true, out.notes << texts::broad(r.name, wide);
    else if (!info.metal && mine.size() > 1 && !charged(out.fit)) {
        Model m = out.fit.model;
        const Peak main = m.peaks[big];
        const double c = main.p[Centre].value;
        m.peaks.removeIf([&](const Peak &k) { return own(k) && k.p[Centre].value > c && k.p[Centre].value < c + 2.2 * wide; });
        if (m.peaks.size() < ps.size()) {
            for (Peak &k : m.peaks) if (own(k)) for (int q : {int(Fwhm), int(Mix)}) k.p[q] = main.name == k.name ? Param::free(main.p[q].value, q == Mix ? 0 : std::max(0.4, 2 * step), q == Mix ? 0.9 : info.wmax) : Param::tied(main.name, 1);
            for (Peak &k : m.peaks)   // what followed a peak that is left out is free
                for (Param &q : k.p)
                    if (q.tieRegion.isEmpty() && !q.tie.isEmpty() && std::none_of(m.peaks.cbegin(), m.peaks.cend(), [&](const Peak &g) { return g.name == q.tie; })) q.tie.clear();
            auto misfit = [](const Fit &g) { return g.select / std::max(1, g.points - g.nfree); };   // with 1.5 % uncertainty of the shape
            for (const auto &[alpha, cut] : {std::pair(0.1, 8.0), std::pair(1.0, 0.7)}) {   // as in a metal; as from uneven charging
                for (Peak &k : m.peaks) if (k.name == main.name) k.shape = Shape::Tail, k.p[Alpha] = Param::free(alpha, 0, 3), k.p[Cut] = Param::free(cut, 0.3, 10);
                const Fit g = fitOrStop(r, m, stop);
                if (!g.ok || misfit(g) > 1.5 * std::max(1.0, misfit(out.fit))) continue;
                QVector<int> n;
                for (int i : byEnergy(out.fit)) {
                    Peak &k = out.fit.model.peaks[i];
                    if (own(k) && k.p[Centre].value >= c && k.p[Centre].value < c + 2.2 * wide) k.merged = true, n << numberOf(out.fit, i);
                }
                out.notes << texts::oneShape(r.name, n);
                break;
            }
        }
    }
}
// Li 1s beside a 3p line of another element, whose exact shape is not known: with a tail, does that line describe the signal without any Li?
bool withoutLi(const Region &r, const Fit &f, const std::function<bool(const Peak &)> &foreign, Fit *g, const std::atomic_bool *stop) {
    Model m = f.model;
    m.peaks.removeIf([&](const Peak &k) { return !foreign(k); });
    if (m.peaks.isEmpty()) return false;
    for (Peak &k : m.peaks) k.shape = Shape::Tail, k.p[Mix] = Param::fix(0.3), k.p[Alpha] = Param::free(0.5, 0, 1), k.p[Cut] = Param::free(1.5, 0.3, 6);   // falling from the peak on, a few eV long
    *g = fitOrStop(r, m, stop);
    shapeSpread(r, g);
    auto misfit = [](const Fit &x) { return x.select / std::max(1, x.points - x.nfree); };
    const bool held = std::any_of(g->model.peaks.cbegin(), g->model.peaks.cend(), [](const Peak &k) { return k.under && k.line != tungsten && k.p[Centre].atLimit; });
    return g->ok && !held && misfit(*g) <= 1.5 * std::max(1.0, misfit(f));
}

// a 3p line with less than half of the least its 2p line leads to expect: its signal may be what is called Li or Al
bool tooLittle(const Fit &f) {
    return std::any_of(f.model.peaks.cbegin(), f.model.peaks.cend(), [](const Peak &k) {
        const Param &a = k.p[Area];
        return k.under && k.line != tungsten && a.priorErr > 0 && a.by > 0 && a.value < 0.5 * a.prior * (a.by - a.byErr) / a.by;
    });
}
// Al 2p beside Cu 3p, whose shape (Lorentzian part, how the two parts combine, widths) and line distance are not known well: Cu 3p with these left
// free, its area still from Cu 2p, without any Al (alone) and with it. What only a fixed shape leaves over of a strong Cu 3p is no Al.
struct FreeCopper {
    Fit alone;
    QVector<Fit> with;
};
FreeCopper freeCopper(const Region &r, const Fit &f, const Peak &cu, const std::atomic_bool *stop) {
    FreeCopper out;
    QVector<Peak> mine;
    for (const Peak &k : f.model.peaks) if (!k.under) mine << k;
    if (mine.isEmpty()) {   // only for how much there may be
        Peak k;
        k.name = k.line = QStringLiteral("Al 2p"), k.split = 0.44, k.ratio = 0.5, k.p[Mix] = Param::fix(0.3);
        k.p[Centre] = Param::free(cu.p[Centre].lo, cu.p[Centre].lo - 3, cu.p[Centre].hi), k.p[Fwhm] = Param::free(1.5, 0.8, 2.5), k.p[Area] = Param::free(0.05 * cu.p[Area].prior, 0, INFINITY);
        mine << k;
    }
    auto usable = [](const Fit &g) { return g.ok && !g.model.peaks.last().p[Centre].atLimit; };
    for (Shape shape : {Shape::Voigt, Shape::Product})
        for (double split : {2.1, 2.2, 2.3, 2.4, 2.5}) {
            Peak k = cu;
            k.shape = shape, k.split = split, k.p[Mix] = Param::free(0.6, 0, 1), k.p[WidthRatio] = Param::free(1.05, 1, 1.3);   // 3p1/2 is not the narrower one
            Model m = f.model;
            m.peaks = {k};
            const Fit alone = fitOrStop(r, m, stop);
            if (usable(alone) && (!out.alone.ok || alone.select < out.alone.select)) out.alone = alone;
            m.peaks = mine;
            m.peaks << k;
            Fit best = fitOrStop(r, m, stop);
            if (alone.ok)   // again from one small Al 2p: a fixed shape may have made it large, or two
                for (double below : {0.7, 2.5}) {
                    m.peaks = {mine[0], k};
                    m.peaks[0].shape = Peak().shape, m.peaks[0].p[Mix] = Param::fix(0.3), m.peaks[0].p[Alpha] = Peak().p[Alpha], m.peaks[0].p[Cut] = Peak().p[Cut];   // the expected shape: that of the fit may have made up for Cu 3p, too
                    Param &c = m.peaks[0].p[Centre];
                    c.value = std::clamp(alone.model.peaks[0].p[Centre].value - below, c.lo, c.hi);
                    m.peaks[0].p[Area].value = 0.05 * cu.p[Area].prior, m.peaks[0].p[Fwhm].value = 1.5;
                    const Fit small = fitOrStop(r, m, stop);
                    if (!usable(small) || tooLittle(small)) continue;
                    if (mine.size() > 1) out.with << small;   // with fewer peaks of Al: compared below
                    if (!usable(best) || tooLittle(best) || bic(small, 1) < bic(best, 1)) best = small;
                }
            if (usable(best) && !tooLittle(best)) out.with << best;
        }
    return out;
}

// The shape of Cu 3p belongs to the ±: what of it stopped at the end of its range, or had to be held because Al and Cu 3p cannot be separated (separable),
// has no part in the covariance. The fit is made again with it at steps inside the range; the largest change of the areas is added, one that the data exclude at n σ divided by n
Fit separable(const Region &r, Fit f, QVector<int> *held, const std::atomic_bool *stop) {
    for (int q : {int(Mix), int(WidthRatio), int(Fwhm)}) {
        if (!f.areaCov.isEmpty() && std::isfinite(f.totalErr)) break;
        Model m = f.model;
        for (Peak &k : m.peaks) if (k.under && !k.p[q].fixed) k.p[q].fixed = true;
        const Fit g = fitOrStop(r, m, stop);
        if (!g.ok) break;
        f = g, *held << q;
    }
    return f;
}
// most: a change of the areas that the data allow; it is added to their uncertainties, and saved with the model
void addToAreas(const Region &r, Fit *f, const QVector<double> &most) {
    const int np = int(f->model.peaks.size());
    if (f->noiseCov.isEmpty()) f->noiseCov = f->areaCov;
    ChoiceSpread &c = f->model.choice;   // for the saved file
    if (c.area.size() != np) c.area = c.noise = QVector<QVector<double>>(np, QVector<double>(np, 0.0)), c.centre = c.width = QVector<double>(np, 0.0);
    for (int i = 0; i < np; ++i) {
        for (int j = 0; j < np; ++j) for (auto *v : {&f->areaCov, &f->noiseCov, &c.area, &c.noise}) (*v)[i][j] += most[i] * most[j];
        if (Param &a = f->model.peaks[i].p[Area]; std::isfinite(a.err)) a.err = std::sqrt(f->areaCov[i][i]);
    }
    c.cps = sumOf(r);
    setTotal(f, base(r.name));
}
void shapeOfCopper(const Region &r, Fit *f, const QVector<int> &held, double chat, const std::atomic_bool *stop) {
    const int np = int(f->model.peaks.size()), cu = np - 1;
    if (f->areaCov.isEmpty() || np < 2 || !f->model.peaks[cu].under) return;
    QVector<double> most(np, 0.0);
    double largest = 0;
    for (const auto &[q, lo, hi] : {std::tuple(int(Mix), 0.0, 1.0), std::tuple(int(WidthRatio), 1.0, 1.3), std::tuple(int(Fwhm), 1.8, 4.0)}) {
        const Param &p = f->model.peaks[cu].p[q];
        if (!held.contains(q) && !(p.atLimit && !p.fixed)) continue;
        for (double part : {-1.0, -0.5, -0.2, 0.2, 0.5, 1.0}) {
            const double x = std::clamp(p.value + part * (hi - lo) / 2, lo, hi);
            if (std::abs(x - p.value) < 0.01 * (hi - lo)) continue;
            Model m = f->model;
            m.peaks[cu].p[q] = Param::fix(x);
            for (int o : held) if (o != q) m.peaks[cu].p[o].fixed = false;
            const Fit g = fitOrStop(r, m, stop);
            if (!g.ok) continue;
            const double less = 1 / std::sqrt(std::max(1.0, (g.select - f->select) / chat));
            QVector<double> d(np);
            double own = 0;
            for (int i = 0; i < np; ++i) d[i] = less * (g.model.peaks[i].p[Area].value - f->model.peaks[i].p[Area].value), own += i < cu ? d[i] : 0;
            if (std::abs(own) > largest) largest = std::abs(own), most = d;
        }
    }
    if (largest > 0) addToAreas(r, f, most);
}

// the counts are highest where the scan ends: a peak of which only the flank was measured. to: about where its other side ends
bool onFlank(const Region &r, double *end, double *to, bool *near) {
    const int n = int(std::min(r.be.size(), r.spec.size()));
    if (n < 20) return false;
    const auto mean = [&](int a) { double v = 0; for (int i = a; i < a + 5; ++i) v += r.spec[i]; return v / 5; };
    double most = -INFINITY, least = INFINITY;
    for (int i = 0; i + 5 <= n; ++i) most = std::max(most, mean(i)), least = std::min(least, mean(i));
    const double c = std::isfinite(r.exposure) && r.exposure > 0 ? r.exposure : countsPerCps(r);
    if (!(most - least > 10 * std::sqrt(std::max(most, 1 / c) / c / 5))) return false;   // counting noise of the mean of five points
    for (int a : {0, n - 5}) {
        const int e = a ? n - 1 : 0;   // the last point
        if (mean(a) < least + 0.8 * (most - least) || mean(a) < mean(a ? n - 10 : 5)) continue;   // they fall again: past the maximum
        const bool low = r.be[e] < r.be[n - 1 - e];
        const int back = std::clamp(int(std::lround(0.5 / std::max(1e-3, std::abs(r.be[1] - r.be[0])))), 1, n - 5);   // 0.5 eV further in: half the height or more, and the maximum is close
        *near = mean(a ? a - back : back) - least > 0.5 * (mean(a) - least);
        *end = r.be[e], *to = std::round(r.be[e] + (low ? -5.5 : 5.5));   // a line is about 5 eV wide with its background
        return true;
    }
    return false;
}
Proposal proposeIn(const Region &r, bool sodium, const QVector<Peak> &extra, const std::atomic_bool *stop) {
    look(stop);
    Proposal out;
    const QString line = base(r.name);
    const Line info = lineInfo(line);
    auto refuse = [&](const QString &why) { out.fit.ok = false; out.fit.problem = why; return out; };
    // the points, increasing BE
    QVector<QPair<double, double>> pts;
    for (int i = 0; i < r.be.size(); ++i) if (std::isfinite(r.be[i]) && std::isfinite(r.spec[i])) pts << qMakePair(r.be[i], r.spec[i]);
    std::sort(pts.begin(), pts.end());
    if (pts.size() < 20) return refuse(texts::fewPoints(r.name, int(pts.size())));
    QVector<double> e, y;
    for (const auto &p : pts) e << p.first, y << p.second;
    const double step = (e.last() - e.first()) / (e.size() - 1);
    const double k = std::isfinite(r.exposure) && r.exposure > 0 ? r.exposure : countsPerCps(r);
    const QVector<double> sm = smooth(y, std::max(1, int(std::lround(0.2 / step))));
    const Doublet dbl = doubletTable().value(line, Doublet{0, 0});
    // the highest point where this line can be, above the straight line between the ends
    const double from = std::isfinite(info.lo) ? info.lo : e.first(), to = std::isfinite(info.hi) ? info.hi : e.last();
    int top = -1;
    double topV = -INFINITY;
    for (int i = 0; i < e.size(); ++i) {
        if (e[i] < from || e[i] > to) continue;
        const double v = sm[i] - (sm.first() + (sm.last() - sm.first()) * (e[i] - e.first()) / (e.last() - e.first()));
        if (v > topV) topV = v, top = i;
    }
    if (top < 0) return refuse(texts::notCovered(r.name));
    // counts rising towards an end belong to a neighbouring line: cut there
    int a = 0, b = int(e.size()) - 1;
    int low = int(std::min_element(sm.cbegin(), sm.cbegin() + top + 1) - sm.cbegin());
    int highFrom = dbl.split > 3 && e.last() > e[top] + dbl.split ? int(std::lower_bound(e.cbegin(), e.cend(), e[top] + dbl.split) - e.cbegin()) : top;
    for (const Peak &p : extra) if (p.line == tungsten) highFrom = std::max(highFrom, int(std::min(e.size() - 1, std::lower_bound(e.cbegin(), e.cend(), p.p[Centre].value) - e.cbegin())));   // counts rising towards this line are its own
    for (const Peak &p : extra) if (p.line == potassium) highFrom = std::max(highFrom, int(std::min(e.size() - 1, std::lower_bound(e.cbegin(), e.cend(), p.p[Centre].value + p.split + 0.8) - e.cbegin())));   // both peaks of K 2p belong to the scan
    int high = int(std::min_element(sm.cbegin() + highFrom, sm.cend()) - sm.cbegin());
    // a rise of 2 % of the peak counts when the lowest point is well away from the peak: a background that bends inside the scan is not described by one background, so the scan is used up to the bend
    auto rises = [&](int end, int at) { return sm[end] - sm[at] > 8 * std::sqrt(std::max(sm[at], 1 / k) / k) / std::sqrt(3.0) && sm[end] - sm[at] > (!info.metal && std::abs(at - top) * step > (at < top ? 1.3 : 2.5) ? 0.02 : 0.1) * (sm[top] - sm[at]); };
    // a peak between the lowest point and the end (CF2 beyond C 1s) is no bend: from there on only the lowest point behind it counts
    const auto behind = [&](int at, int end) {
        const int d = end > at ? 1 : -1;
        int m = at;
        for (int i = at; i != end; i += d) if (sm[i] > sm[m]) m = i;
        if (!(sm[m] - sm[end] > 5 * std::sqrt(std::max(sm[m], 1 / k) / k))) return at;
        int q = m;
        for (int i = m; i != end + d; i += d) if (sm[i] < sm[q]) q = i;
        return q;
    };
    const auto clearly = [&](int end, int at) { return sm[end] - sm[at] > 0.1 * (sm[top] - sm[at]); };   // a neighbouring line, whatever lies between
    if (!clearly(0, low)) low = behind(low, 0);
    if (!clearly(b, high)) high = behind(high, b);
    else {   // the background of a strong line rises that much as well: a peak that stands out between is kept, and the lowest point behind it counts
        const int q = behind(high, b);
        const double most = q > high ? *std::max_element(sm.cbegin() + high, sm.cbegin() + q + 1) : 0;
        if (q > high && most - sm[q] > 0.1 * (sm[top] - sm[high])) high = q;
    }
    if (rises(0, low)) a = low;
    if (rises(b, high) && std::abs(high - top) * step > 1.5) b = high;
    if (b - a < 20) return refuse(texts::noBackground(r.name));
    Model start;
    start.region = r.name, start.lo = e[a], start.hi = e[b], start.peaks = extra;
    if (a > 0 || b + 1 < e.size()) out.notes << texts::rangeCut(r.name, start.lo, start.hi, e.first(), e.last());
    const bool partnerIn = dbl.split > 0 && e[top] + dbl.split < start.hi - 1;
    if (dbl.split > 1.5 && !partnerIn) out.notes << texts::partnerOutside(r.name);
    auto peakAt = [&](double centre, double w) {
        Peak p;
        p.line = line;
        p.name = line + QStringLiteral(" new");
        p.p[Centre] = Param::free(centre, std::max(start.lo, from), std::min(start.hi, sodium && line == QLatin1String("O 1s") ? 539.0 : to + (info.metal ? 6 : 0)));
        p.p[Fwhm] = Param::free(w, std::max(0.4, 2 * step), info.wmax);
        if (dbl.split > 0) { const Doublet d = doubletAt(line, centre); p.split = d.split, p.ratio = d.ratio; }   // (Mn 2p: metal or oxide)
        if (info.metal && partnerIn) p.p[WidthRatio] = Param::free(1.2, 1, 2.5);
        return p;
    };
    // What a component needs besides a better fit: a signal at its own energy, an energy that the line can have, and background beyond it at both ends.
    // The signal is counted from the lower hull of the data (straight pieces below all points): no background can lie above it and below the data,
    // so a component that only makes up for a badly placed background has none.
    QVector<double> above(b - a + 1);
    {
        QVector<int> h;
        const auto cross = [&](int p, int q, int s) { return (e[q] - e[p]) * (sm[s] - sm[p]) - (sm[q] - sm[p]) * (e[s] - e[p]); };
        for (int i = a; i <= b; ++i) {
            while (h.size() > 1 && cross(h[h.size() - 2], h.last(), i) <= 0) h.removeLast();
            h << i;
        }
        for (int j = 0; j + 1 < h.size(); ++j)
            for (int i = h[j]; i <= h[j + 1]; ++i) above[i - a] = sm[i] - (sm[h[j]] + (sm[h[j + 1]] - sm[h[j]]) * (e[i] - e[h[j]]) / (e[h[j + 1]] - e[h[j]]));
    }
    auto unsupported = [&](const Fit &f) {
        const auto &ps = f.model.peaks;
        const int n = ownCount(f.model);
        int big = 0;
        double lowest = INFINITY, highest = -INFINITY;
        for (int i = 0; i < n; ++i) {
            if (ps[i].p[Area].value > ps[big].p[Area].value) big = i;
            lowest = std::min(lowest, ps[i].p[Centre].value), highest = std::max(highest, ps[i].p[Centre].value);
        }
        const double c0 = n ? ps[big].p[Centre].value : 0;
        // the energies of the known compounds, moved as little as the largest peak asks for (charging)
        const double lo = info.lo + 4, hi = info.hi - 4, shift = c0 < lo - 0.5 ? c0 - lo + 0.5 : c0 > hi + 0.5 ? c0 - hi - 0.5 : 0;
        for (int i = 0; i < n; ++i) {
            const auto &y1 = f.curves[i];
            const double c = ps[i].p[Centre].value, w = ps[i].p[Fwhm].value, height = *std::max_element(y1.cbegin(), y1.cend());
            if (!(height > 0) || i == big) continue;
            if (y1.first() > 0.2 * height || (y1.last() > 0.2 * height && (dbl.split == 0 || partnerIn))) return QStringLiteral("a component at the end of the scan, where the background is");
            double sum = 0, mine = 0, all = 0, var = 0;
            int count = 0;
            for (int g = 0; g < f.be.size(); ++g) {
                if (std::abs(f.be[g] - c) > std::max(0.3 * w, 1.01 * step)) continue;
                sum += above[g], var += std::max(f.env[g], 1 / k) / k, ++count;
                for (int j = 0; j < f.curves.size(); ++j) (j == i ? mine : all) += f.curves[j][g];
            }
            if (!count) continue;
            const double noise = 3 * std::sqrt(var);
            if (sum < noise || sum + noise < 0.5 * mine) return QStringLiteral("a component where the data show no signal above the background");
            if (std::isfinite(info.lo) && !info.metal && c < lo - 0.7 + shift && (mine < all || highest - lowest > hi - lo + 1.4)) return QStringLiteral("a component below the energies of the line");
        }
        return QString();
    };
    auto fitted = [&](const Model &m) {
        Fit f = fitOrStop(r, m, stop);
        if (f.ok) f.reject = unsupported(f);
        return f;
    };
    // number of components -> the variants fitted
    const int kmax = 6;
    QVector<QVector<Fit>> by(kmax + 1);
    by[0] << fitted([&] { Model m = start; m.back.type = QStringLiteral("linear"); return m; }());
    if (!extra.isEmpty()) {   // the 3p line alone
        by[0] << fitted(start);
        Model m = start;
        m.back.p[Slope].fixed = false;
        by[0] << fitted(m);
    }
    auto best = [&](const QVector<Fit> &v, double chat = 1) {
        int j = -1;
        for (int i = 0; i < v.size(); ++i)   // one that the data do not support only when there is no other
            if (v[i].ok && (j < 0 || v[i].reject.isEmpty() > v[j].reject.isEmpty() || (v[i].reject.isEmpty() == v[j].reject.isEmpty() && bic(v[i], chat) < bic(v[j], chat)))) j = i;
        return j;
    };
    QVector<QPair<double, double>> at;   // centre, width of the new component
    auto residual = [&](const Fit &f, double w) {   // where the data are farthest above this fit
        QVector<double> res;
        for (int i = 0; i < f.be.size(); ++i) res << (y[a + i] - f.env[i]) / std::sqrt(std::max(f.env[i], 1 / k) / k);
        const QVector<double> rs = smooth(res, std::max(1, int(std::lround(0.3 / step))));
        QVector<int> order;
        for (int i = 1; i + 1 < rs.size(); ++i)
            if (rs[i] >= rs[i - 1] && rs[i] > rs[i + 1] && rs[i] > 0 && f.be[i] > from && f.be[i] < to + (info.metal ? 6 : 0)) order << i;
        std::sort(order.begin(), order.end(), [&](int p, int q) { return rs[p] > rs[q]; });
        const int most = at.isEmpty() ? 5 : int(at.size()) + 3;
        for (int i : order) {
            if (at.size() == most) break;
            if (std::all_of(at.cbegin(), at.cend(), [&](const auto &q) { return std::abs(q.first - f.be[i]) > 0.5; })) at << qMakePair(f.be[i], w);
        }
    };
    for (int n = 1; n <= kmax; ++n) {
        at.clear();
        Model from1 = start;
        Shape shape = Shape::Product;   // the shape that described the model before best
        double m0 = 0.3;
        if (n == 1) {
            at << qMakePair(e[top], 1.4) << qMakePair(e[top], std::min(2.5, info.wmax));
            if (!extra.isEmpty()) {
                at << qMakePair(e[top] - 1.2, 1.4) << qMakePair(e[top] + 1.2, 1.4);   // the highest point may be the other line
                if (const int j = best(by[0]); j >= 0) residual(by[0][j], 1.5);
            }
        }
        else {
            QVector<Fit> symmetric;   // the next one starts from the best model without a tail
            for (const Fit &g : by[n - 1]) if (std::none_of(g.model.peaks.cbegin(), g.model.peaks.cend(), [](const Peak &k) { return !k.under && hasTail(k.shape); })) symmetric << g;
            const Fit f = symmetric[std::max(0, best(symmetric))];
            from1 = f.model;
            shape = f.model.peaks[0].shape, m0 = f.model.peaks[0].p[Mix].value;
            const double w = f.model.peaks[0].p[Fwhm].value;
            residual(f, w);
            int big = 0;
            for (int i = 1; i < n - 1; ++i) if (f.model.peaks[i].p[Area].value > f.model.peaks[big].p[Area].value) big = i;
            const double c = f.model.peaks[big].p[Centre].value;
            at << qMakePair(c + 0.6 * w, 0.8 * w) << qMakePair(c - 0.6 * w, 0.8 * w);
        }
        QVector<Fit> trials;
        for (const auto &q : at) {
            Model m = from1;
            m.back = Background();
            Peak p = peakAt(q.first, q.second);
            p.shape = shape, p.p[Mix] = Param::fix(m0);
            for (Peak &o : m.peaks) {   // linked widths, one fixed shape
                if (o.under) continue;
                o.shape = shape;
                o.p[Alpha] = Param::fix(0), o.p[Mix] = Param::fix(m0);
                if (&o == &m.peaks[0]) o.p[Fwhm] = Param::free(q.second, std::max(0.4, 2 * step), info.wmax);
            }
            m.peaks.insert(n - 1, p);
            for (int i = 1; i < n; ++i) {
                m.peaks[i].p[Fwhm] = Param::tied(m.peaks[0].name, 1);
                if (!m.peaks[i].p[WidthRatio].fixed) m.peaks[i].p[WidthRatio] = Param::tied(m.peaks[0].name, 1);
                if (i + 1 < n) m.peaks[i].p[Area].value *= 0.7;
            }
            sortPeaks(m);
            trials << fitted(m);
        }
        const int j = best(trials);
        if (j < 0) break;
        QVector<Fit> v{trials[j]};
        auto variant = [&](int of, auto change) {
            Model m = v[of].model;
            sortPeaks(m);   // two peaks may have changed places in the fit: the first is the one of lowest energy
            change(m);
            sortPeaks(m);
            v << fitted(m);
            return int(v.size()) - 1;
        };
        auto freeMix = [&](Model &m) {
            for (int i = 0; i < n; ++i) m.peaks[i].p[Mix] = i ? Param::tied(m.peaks[0].name, 1) : Param::free(0.3, 0, 0.9);
        };
        auto freeWidths = [&](Model &m) {
            for (Peak &p : m.peaks) if (!p.under) p.p[Fwhm] = Param::free(p.p[Fwhm].value, std::max(0.4, 2 * step), info.wmax);
        };
        auto lowest = [&](const Fit &f) { double c = INFINITY; for (const Peak &k : f.model.peaks) if (!k.under) c = std::min(c, k.p[Centre].value); return c; };
        auto slope = [](Model &m) { m.back.p[Slope].fixed = false; };
        int mix = variant(0, [&](Model &m) { for (Peak &p : m.peaks) if (!p.under) p.shape = Shape::Product; freeMix(m); });
        const int voigt = variant(0, [&](Model &m) { for (Peak &p : m.peaks) if (!p.under) p.shape = Shape::Voigt; freeMix(m); });
        if (bic(v[voigt], 1) < bic(v[mix], 1)) mix = voigt;
        if (n > 1) variant(0, freeWidths), variant(mix, freeWidths);
        variant(best(v), slope);
        if (line == QLatin1String("Al 2p") || info.metal)
            variant(0, [](Model &m) { m.peaks[0].shape = Shape::Tail; m.peaks[0].p[Alpha] = Param::free(0.08, 0, 0.3); });
        if (const double c = lowest(v[0]); line == QLatin1String("W 4f") && c > 30.7 && c < 32.2)   // W metal, 31.0 to 31.9 eV: an asymmetric line; the oxide beside it has its own width
            for (double alpha : {0.05, 0.12}) {
                variant(0, [&](Model &m) {   // m free: the one of the models without a tail makes up for the tail they lack
                    freeWidths(m);
                    for (Peak &k : m.peaks) if (!k.under) k.shape = Shape::Product;
                    freeMix(m);
                    m.peaks[0].shape = Shape::Tail; m.peaks[0].p[Alpha] = Param::free(alpha, 0, 0.3);
                });
                const Fit tail = v.last();   // with m of W 5p free; only for a line that is asymmetric without doubt
                const auto metal = std::find_if(tail.model.peaks.cbegin(), tail.model.peaks.cend(), [](const Peak &k) { return !k.under && hasTail(k.shape); });
                if (!tail.ok || metal == tail.model.peaks.cend()) continue;
                if (const Param &q = metal->p[Alpha]; !(q.value > 0.02) || !(q.value > 5 * q.err)) continue;
                variant(int(v.size()) - 1, [](Model &m) {   // one m for all W 5p: of a line without area the data say nothing, and no uncertainty could be calculated
                    const Peak *most = nullptr;
                    for (const Peak &k : m.peaks) if (k.line == tungsten && (!most || k.p[Area].value > most->p[Area].value)) most = &k;
                    if (!most) return;
                    const QString name = most->name;
                    for (Peak &k : m.peaks) if (k.line == tungsten) k.p[Mix] = k.name == name ? Param::free(0.5, 0, 0.9) : Param::tied(name, 1);
                });
            }
        by[n] = v;
    }
    const bool carbon = line == QLatin1String("C 1s");
    if (!info.metal) {   // uneven charging: every peak drawn out alike to higher energy (exponential, exponent 1)
        QVector<QVector<Fit>> add(kmax + 1);
        for (int n = 1; n <= kmax; ++n) {
            QVector<Fit> linked;
            for (const Fit &f : by[n]) if (f.ok && (n == 1 || !f.model.peaks[1].p[Fwhm].tie.isEmpty())) linked << f;
            if (linked.isEmpty()) continue;
            Fit last = linked[best(linked)];
            for (const double cut : {0.6, 1.5}) {
                Model m = last.model;
                const QString first = m.peaks[0].name;
                for (int i = 0; i < n; ++i) {
                    Peak &p = m.peaks[i];
                    p.shape = p.shape == Shape::Voigt ? Shape::VoigtTail : Shape::Tail;
                    p.p[Alpha] = Param::fix(1), p.p[Cut] = i ? Param::tied(first, 1) : Param::free(cut, 0.15, 4);
                    p.p[Centre].value -= 0.5 * cut;
                    if (!i) p.p[Fwhm].value *= 0.7;
                }
                add[n] << fitted(m);
            }
            if (!carbon || n > 1) continue;
            // a surface of which only a part is charged: of every species a sharp peak, and one at the same energy drawn out
            QVector<Fit> one;
            for (const double cut : {1.0, 2.5}) {
                Model m = last.model;
                Peak &sharp = m.peaks[0];
                const double area = sharp.p[Area].value;
                sharp.p[Fwhm].value *= 0.8, sharp.p[Area].value = 0.4 * area;
                Peak drawn = sharp;
                drawn.name = line + QStringLiteral(" 1"), sharp.name = line + QStringLiteral(" 2");
                drawn.shape = sharp.shape == Shape::Voigt ? Shape::VoigtTail : Shape::Tail;
                drawn.p[Alpha] = Param::fix(1), drawn.p[Cut] = Param::free(cut, 0.3, 6), drawn.p[Area].value = 0.6 * area;
                sharp.p[Centre] = Param::tied(drawn.name, 0), sharp.p[Fwhm] = Param::tied(drawn.name, 1);
                if (!sharp.p[Mix].fixed) sharp.p[Mix] = Param::tied(drawn.name, 1);
                m.peaks.insert(0, drawn);
                one << fitted(m);
            }
            add[2] += one;
            Fit before = one[std::max(0, best(one))];
            for (int k = 1; k < 3 && before.ok; ++k) {   // the next species: charged to the same part and over the same distance as the first
                at.clear();
                residual(before, 1.3);
                QVector<Fit> next;
                for (const auto &q : std::as_const(at)) {
                    Fit f = before;
                    Peak drawn = f.model.peaks[0], sharp = f.model.peaks[1];
                    drawn.name = line + QStringLiteral(" %1").arg(2 * k + 1), sharp.name = line + QStringLiteral(" %1").arg(2 * k + 2);
                    const QString first = f.model.peaks[0].name;
                    drawn.p[Centre] = peakAt(q.first, q.second).p[Centre], sharp.p[Centre] = Param::tied(drawn.name, 0);
                    for (Peak *p : {&drawn, &sharp}) {
                        p->p[Fwhm] = Param::tied(first, 1);
                        if (!f.model.peaks[0].p[Mix].fixed) p->p[Mix] = Param::tied(first, 1);
                    }
                    drawn.p[Cut] = Param::tied(first, 1);
                    sharp.p[Area] = peakAt(q.first, q.second).p[Area];
                    f.model.peaks.insert(2 * k, drawn), f.model.peaks.insert(2 * k + 1, sharp);
                    double ratio = 0;
                    for (int turn = 0; turn < 6 && f.model.peaks[1].p[Area].value > 0; ++turn) {   // drawn-out ÷ sharp: that of the first species, the largest
                        const double was = ratio;
                        ratio = f.model.peaks[0].p[Area].value / f.model.peaks[1].p[Area].value;
                        if (std::abs(ratio - was) < 0.01 * ratio) break;
                        for (int i = 1; i <= k; ++i) f.model.peaks[2 * i].p[Area] = Param::tied(f.model.peaks[2 * i + 1].name, ratio);
                        f = fitted(f.model);
                        if (!f.ok) break;
                    }
                    if (f.ok) next << f;
                }
                add[2 * k + 2] += next;
                if (next.isEmpty()) break;
                before = next[best(next)];
            }
        }
        for (int n = 1; n <= kmax; ++n) by[n] += add[n];
    }
    if (carbon) {   // graphite and graphitic carbon: the main peak with the tail of sp2 carbon, the others symmetric, each with its own width (the satellite is broad)
        auto order = [&](Model &m) {   // by energy, like sortPeaks, but the main peak keeps its own width and m; the others share theirs, the satellite's width is its own
            QVector<Peak> own, under;
            for (const Peak &k : m.peaks) (k.under ? under : own) << k;
            std::stable_sort(own.begin(), own.end(), [](const Peak &a, const Peak &b) { return a.p[Centre].value < b.p[Centre].value; });
            QString first, narrow;
            double c = 0;
            for (const Peak &k : own) if (hasTail(k.shape)) c = k.p[Centre].value;
            const bool freeMix = std::any_of(own.cbegin(), own.cend(), [](const Peak &k) { return !hasTail(k.shape) && !k.p[Mix].fixed; });
            for (int i = 0; i < own.size(); ++i) {
                Peak &k = own[i];
                k.name = line + QStringLiteral(" %1").arg(i + 1);
                if (hasTail(k.shape)) continue;
                if (k.p[Centre].value > c + sp2::Satellite) {
                    const double w = k.p[Fwhm].value;
                    k.p[Fwhm] = Param::free(w, std::max(0.4, 2 * step), 5);
                } else {
                    const double w = k.p[Fwhm].value;
                    k.p[Fwhm] = narrow.isEmpty() ? Param::free(w, std::max(0.4, 2 * step), info.wmax) : Param::tied(narrow, 1);
                    if (narrow.isEmpty()) narrow = k.name;
                }
                if (!freeMix) continue;
                k.p[Mix] = first.isEmpty() ? Param::free(0.3, 0, 0.9) : Param::tied(first, 1);
                if (first.isEmpty()) first = k.name;
            }
            m.peaks = own + under;
        };
        auto isMain = [](const Peak &k) { return hasTail(k.shape); };
        Fit before;
        double lowest = INFINITY;
        int since = 0;
        for (int n = 1; n <= kmax && since < 2; ++n) {
            QVector<Fit> v;
            auto far = [&](const Model &m) {   // which peaks are at the energies of the satellite
                QVector<bool> o;
                double c = 0;
                for (const Peak &k : m.peaks) if (isMain(k)) c = k.p[Centre].value;
                for (const Peak &k : m.peaks) if (!k.under) o << (k.p[Centre].value > c + sp2::Satellite);
                std::sort(o.begin(), o.end());
                return o;
            };
            auto run = [&](Model m) {
                order(m);
                Fit f = fitted(m);
                if (f.ok && far(f.model) != far(m)) { m = f.model, order(m); f = fitted(m); }   // a peak moved in or out: the rules for its width change
                v << f;
            };
            if (n == 1) {
                QVector<double> centres{e[top]};
                // beside a stronger K 2p the highest point is on the flank of that line: the start is then the C 1s peak found without a tail
                if (const int j = extra.isEmpty() ? -1 : best(by[1]); j >= 0 && by[1][j].ok)
                    if (const double c = by[1][j].model.peaks[0].p[Centre].value; std::abs(c - e[top]) > 0.5) centres << c;
                for (const double c : std::as_const(centres)) {
                    Model m = start;
                    Peak p = peakAt(c, 0.9);
                    p.p[Fwhm].hi = sp2::Widest, p.shape = Shape::VoigtTail, p.p[Alpha] = Param::free(0.07, sp2::AlphaMin, sp2::AlphaMax);
                    m.peaks.insert(0, p);
                    run(m);
                }
            } else {
                const Model &m0 = before.model;
                const Peak &main = *std::find_if(m0.peaks.cbegin(), m0.peaks.cend(), isMain);
                const double c = main.p[Centre].value;
                QVector<QPair<double, double>> places;
                at.clear();
                residual(before, 1.3);
                for (const auto &q : std::as_const(at)) places << qMakePair(q.first, q.first > c + sp2::Satellite ? 2.8 : 1.3);
                if (std::none_of(m0.peaks.cbegin(), m0.peaks.cend(), [&](const Peak &k) { return !k.under && k.p[Centre].value > c + sp2::Satellite; })) places << qMakePair(c + 6.5, 2.8);
                for (const auto &q : std::as_const(places)) {
                    Model m = m0;
                    for (Peak &k : m.peaks) if (!k.under && !isMain(k) && k.p[Centre].value < c + sp2::Satellite) k.p[Fwhm].value = std::min(k.p[Fwhm].value, 1.6);   // one that covered several
                    Peak p = peakAt(q.first, q.second);
                    p.shape = main.shape == Shape::Tail ? Shape::Product : Shape::Voigt;
                    m.peaks.insert(0, p);
                    run(m);
                }
            }
            const int j = best(v);
            if (j < 0) break;
            const Model m1 = v[j].model;
            v = {v[j]};
            for (const bool voigt : {false, true})   // the lines: product or Voigt; m of the main one and that of the others: 0.3 or free
                for (const int free : {0, 1, 2, 3}) {
                    if (n == 1 && free > 1) continue;
                    Model m = m1;
                    int first = -1;
                    for (int i = 0; i < m.peaks.size(); ++i) {
                        Peak &k = m.peaks[i];
                        if (k.under) continue;
                        const bool main = isMain(k);
                        k.shape = main ? voigt ? Shape::VoigtTail : Shape::Tail : voigt ? Shape::Voigt : Shape::Product;
                        k.p[Mix] = !(free & (main ? 1 : 2)) ? Param::fix(0.3) : Param::free(0.3, 0, 0.9);
                        if (!main && (free & 2)) { if (first < 0) first = i; else k.p[Mix] = Param::tied(m.peaks[first].name, 1); }
                    }
                    v << fitted(m);
                }
            before = v[best(v)];
            Model m = before.model;
            m.back.p[Slope].fixed = !m.back.p[Slope].fixed;
            if (m.back.p[Slope].fixed) m.back.p[Slope].value = 0;
            v << fitted(m);
            before = v[best(v)];
            m = before.model;
            bool released = false;
            for (Peak &k : m.peaks) if (!k.under && !k.p[Fwhm].tie.isEmpty()) k.p[Fwhm] = Param::free(k.p[Fwhm].value, std::max(0.4, 2 * step), info.wmax), released = true;
            if (released) v << fitted(m), before = v[best(v)];
            by[n] += v;
            ++since;
            if (bic(before, 1) < lowest) lowest = bic(before, 1), since = 0;
        }
    }
    double chat = INFINITY, corr = 1;   // corr from the model nearest the data: in a poor one the misfit looks like correlated noise
    for (int n = 1; n <= kmax; ++n) for (const Fit &f : by[n]) {
        const double c = f.select / std::max(1, f.points - f.nfree);
        if (f.ok && c < chat) chat = c, corr = f.corr;
    }
    chat = std::max(1.0, chat) * corr;
    auto tailed = [](const Fit &f) { return std::isfinite(sp2Main(f)); };
    // a tail at the end of the range of sp2 carbon is no evidence for it when the data want it outside: then it stands for something else
    if (carbon) for (int n = 1; n <= kmax; ++n) for (Fit &f : by[n]) {
        if (!f.ok || !f.reject.isEmpty() || !tailed(f)) continue;
        for (int i = 0; i < f.model.peaks.size(); ++i) {
            if (!hasTail(f.model.peaks[i].shape)) continue;
            const Param &q = f.model.peaks[i].p[Alpha];
            if (f.model.peaks[i].p[Fwhm].atLimit && f.model.peaks[i].p[Fwhm].value > 1) f.reject = QStringLiteral("the peak with the tail is too wide for sp2 carbon"), f.shapeOnly = true;
            if (!q.atLimit) continue;
            Model m = f.model;
            m.peaks[i].p[Alpha] = Param::free(q.value, 0, 1);
            const Fit g = fitOrStop(r, m, stop);
            if (g.ok && (f.select - g.select) / chat > 4) f.reject = QStringLiteral("the tail stops at the limit for sp2 carbon"), f.shapeOnly = true;
        }
    }
    auto rank = [&](const Fit &f, double) { return bic(f, chat) + (several(f) < 0 ? 0 : 2 * Clear); };   // such a model only when the narrower ones describe the data clearly worse
    double smear = INFINITY;     // the best with uneven charging instead
    for (int n = 1; n <= kmax; ++n) for (const Fit &f : by[n]) if (charged(f) && sensible(f)) smear = std::min(smear, rank(f, chat));
    double without = INFINITY;   // carbon has a tail only when no number of symmetric peaks describes the data as well
    for (int n = 1; n <= kmax; ++n) for (const Fit &f : by[n]) if (sensible(f)) if (!tailed(f) && !charged(f)) without = std::min(without, rank(f, chat));
    // a tail as weak as that of graphite can be is more often something else (a small part of the surface charged, weak species in the tail): it must be better by far
    auto weakest = [](const Fit &f) { return std::any_of(f.model.peaks.cbegin(), f.model.peaks.cend(), [](const Peak &k) { return !k.under && hasTail(k.shape) && k.p[Alpha].atLimit && k.p[Alpha].value < 0.5 * (sp2::AlphaMin + sp2::AlphaMax); }); };
    if (carbon) for (int n = 1; n <= kmax; ++n) for (Fit &f : by[n])
        if (f.ok && f.reject.isEmpty() && tailed(f) && weakest(f) && !(rank(f, chat) < std::min(without, smear) - 5 * Clear)) f.reject = QStringLiteral("a tail as weak as possible for sp2 carbon, and hardly better than without"), f.shapeOnly = true;
    QVector<int> pick(kmax + 1, -1);   // the best sensible variant per number
    for (int n = 0; n <= kmax; ++n)
        for (int i = 0; i < by[n].size(); ++i) {
            if (n) out.tried << qMakePair(describe(by[n][i]) + (sensible(by[n][i]) ? QString() : QStringLiteral(" (not offered: %1)").arg(against(by[n][i]))), rank(by[n][i], chat));
            if ((n == 0 ? by[n][i].ok : sensible(by[n][i]) && (!tailed(by[n][i]) || rank(by[n][i], chat) < std::min(without - Clear, smear)) && (!charged(by[n][i]) || rank(by[n][i], chat) < without - Clear)) && (pick[n] < 0 || rank(by[n][i], chat) < rank(by[n][pick[n]], chat))) pick[n] = i;
        }
    int sel = 0;
    for (int n = 1; n <= kmax; ++n)
        if (pick[n] >= 0 && rank(by[n][pick[n]], chat) < rank(by[sel][pick[sel]], chat) - Clear) sel = n;
    // the largest area that a peak of usual width can have at any energy of the known compounds, and at `also`. A free peak can become as wide as the scan, with any area
    const auto largestLine = [&](double also, double *times = nullptr) {
        double limit = NAN;
        QVector<double> at;
        for (double c = info.lo + 4; c < info.hi - 3.9; c += 0.5) at << c;
        if (std::isfinite(also)) at << also;
        for (double c : at) for (double w : {1.4, 2.2}) {
            if (c < start.lo + 1 || c > start.hi - 1) continue;
            Model m = by[0][pick[0]].model;
            Peak p = peakAt(c, w);
            p.p[Centre] = Param::fix(c), p.p[Fwhm] = Param::fix(w), p.p[Mix] = Param::fix(0.3);
            p.p[Area].lo = -std::numeric_limits<double>::infinity();   // free to be negative, so that it always has an uncertainty
            m.peaks.insert(0, p);
            Fit g = fitOrStop(r, m, stop);
            shapeSpread(r, &g);
            if (const Param &a = g.model.peaks[0].p[Area]; g.ok && std::isfinite(a.err)) limit = std::max(std::isfinite(limit) ? limit : 0.0, std::max(0.0, a.value) + 3 * a.err), times ? void(*times = std::max(*times, a.value / a.err)) : void();
        }
        return limit;
    };
    if (sel == 0) {
        Fit one = by[1].isEmpty() ? by[0][0] : by[1][0];
        shapeSpread(r, &one);
        for (int n = 1; n <= kmax; ++n)   // a signal, but no usable model of it: that is not "no peak"
            for (const Fit &f : by[n]) if (f.ok && f.model.peaks[0].p[Area].value > 0 && f.chi2 < one.chi2 + 1e-9 && bic(f, chat) < bic(by[0][pick[0]], chat) - 5 * Clear) { out.signal = true; 
                out.fit.remedy = texts::moreBackground();
                double end, to;
                bool near;
                if (extra.isEmpty() && !onFlank(r, &end, &to, &near)) {   // a line, but its area is not known: a limit instead
                    double times = 0;   // the largest area ÷ its error
                    const double most = largestLine(f.model.peaks[0].p[Centre].value, &times);
                    if (std::isfinite(most) && times < WeakTimes) {
                        out.limit = most, out.signal = false, out.fit.remedy.clear();
                        return refuse(texts::weak(r.name, out.limit));
                    }
                }
                return refuse(onFlank(r, &end, &to, &near) ? (out.fit.remedy = texts::measureTo(to), texts::onFlank(r.name, end, to < end, near)) : texts::notSeparated(r.name));
            }
        if (ownCount(one.model) == 1 && extra.isEmpty()) {
            out.limit = std::max(0.0, one.model.peaks[0].p[Area].value) + 3 * one.model.peaks[0].p[Area].err;
            if (const double most = largestLine(NAN); std::isfinite(most) && !(out.limit < most)) out.limit = most;
        }
        if (!extra.isEmpty()) {
            out.bare = by[0][pick[0]];
            out.limit = largestLine(NAN);
            if (!(out.limit > 0)) out.limit = NAN;
        }
        return refuse(texts::noPeak(r.name, out.limit));
    }
    out.fit = by[sel][pick[sel]];
    const double score = rank(out.fit, chat);
    int alt = -1;
    for (int n = 1; n <= kmax; ++n)
        if (n != sel && pick[n] >= 0 && std::abs(rank(by[n][pick[n]], chat) - score) <= Clear && (n < sel || rank(by[n][pick[n]], chat) < score)
            && (alt < 0 || rank(by[n][pick[n]], chat) < rank(by[alt][pick[alt]], chat))) alt = n;
    if (alt > 0) out.undecided = true, out.other = by[alt][pick[alt]];
    QVector<Fit> near;   // the models that describe the data about as well, each number of components with its own
    QVector<double> more;
    auto same = [](const Fit &f, const Fit &g) {   // one model reached twice counts once
        if (f.nfree != g.nfree || f.model.peaks.size() != g.model.peaks.size() || std::abs(f.select - g.select) > 1e-3 || f.model.back.p[Slope].fixed != g.model.back.p[Slope].fixed) return false;
        for (int i = 0; i < f.model.peaks.size(); ++i) {
            const Peak &a = f.model.peaks[i], &b = g.model.peaks[i];
            if (a.shape != b.shape || std::abs(a.p[Centre].value - b.p[Centre].value) > 0.005 || std::abs(a.p[Area].value - b.p[Area].value) > 1e-3 * std::abs(a.p[Area].value)) return false;
        }
        return true;
    };
    for (int n = 1; n <= kmax; ++n)
        for (int i = 0; i < by[n].size(); ++i) {
            const Fit &g = by[n][i];
            const bool offered = sensible(g);
            Fit other = g;   // a tail that is no evidence for sp2 carbon still says how large the area may be
            if (g.shapeOnly) {
                other.reject.clear();
                for (Peak &k : other.model.peaks) if (hasTail(k.shape)) k.p[Fwhm].atLimit = false;
            }
            if ((n == sel && i == pick[sel]) || !(offered || (tailed(out.fit) && tailed(g) && against(g, true).isEmpty()) || (g.shapeOnly && sensible(other))) || !(rank(g, chat) - score <= Clear) || same(g, out.fit)
                || std::any_of(near.cbegin(), near.cend(), [&](const Fit &q) { return same(g, q); })) continue;
            near << g;
            more << (offered ? 0 : std::max(0.0, score - rank(g, chat))) + (rank(g, chat) - bic(g, chat)) - (rank(out.fit, chat) - bic(out.fit, chat));   // a satellite that another peak covers: such a model counts, but never more than the chosen one
        }
    shapeSpread(r, &out.fit), shapeSpread(r, &out.other);   // after the choice, which goes by the noise alone
    for (Fit &g : near) shapeSpread(r, &g);
    modelSpreads(r, &out.fit, near, chat, more);
    // a line cut off by the end of the range has no measured area
    const Fit &f = out.fit;
    double height = 0;
    for (int i = 0; i < f.be.size(); ++i) height = std::max(height, f.env[i] - f.bg[i]);
    const double cut = std::max(f.env.first() - f.bg.first(), f.env.last() - f.bg.last()) / height;
    if (cut > 0.5) {
        Proposal p = out;
        p.fit.ok = false, p.undecided = false;
        const bool low = f.env.first() - f.bg.first() > f.env.last() - f.bg.last();
        double end, to;
        bool near;
        p.cut = true;
        p.fit.problem = texts::cutOff(r.name), p.fit.remedy = texts::widerRange();
        if (onFlank(r, &end, &to, &near) && low == (to < end)) p.fit.problem = texts::onFlank(r.name, end, low, near), p.fit.remedy = texts::measureTo(to);
        return p;
    }
    ChoiceSpread &found = out.fit.model.choice;
    found.cut = cut, found.half = dbl.split > 1.5 && !partnerIn;
    if (info.metal) out.notes << texts::manyPeaks(r.name);
    if (tailed(f)) {
        // named graphite when it is the main peak, and when nothing else comes close; a tail at the limit is itself a sign of something else: then twice the distance
        double most = 0;
        bool limit = false;
        for (const Peak &k : f.model.peaks) if (!k.under) most = std::max(most, k.p[Area].value), limit = limit || (hasTail(k.shape) && k.p[Alpha].atLimit);
        const double need = limit ? 2 * Clear : Clear;
        const bool sure = score < std::min(without, smear) - need;
        for (Peak &k : out.fit.model.peaks) if (!k.under && hasTail(k.shape)) k.sp2 = sure && k.p[Area].value >= most;
        const Fit *plain = nullptr;   // the best with symmetric peaks only
        for (int n = 1; n <= kmax; ++n) for (const Fit &g : by[n]) if (sensible(g) && !tailed(g) && !charged(g) && (!plain || rank(g, chat) < rank(*plain, chat))) plain = &g;
        if (plain) found.plain = plain->chi2r, found.plainPeaks = ownCount(plain->model);
        found.sp2 = sure ? 3 : smear < without ? 2 : 1;
    } else if (carbon) {   // a tail describes the data better, but not by enough
        bool graphite = false;
        double more = 0;
        for (const Fit &g : near) {
            if (!(rank(g, chat) < score)) continue;
            if (tailed(g) && !weakest(g)) graphite = true;
            if (!charged(f) && (tailed(g) || charged(g))) more = std::max(more, g.total / f.total - 1);
        }
        found.sp2 = !graphite ? 0 : charged(f) ? 2 : 1, found.tail = more;
    }
    out.notes << searchNotes(r, f);
    QVector<int> mine;
    for (int i = 0; i < sel; ++i) mine << i;
    marks(r, &out, mine, stop);
    spreadOrStop(r, &out.fit, stop);
    if (out.undecided) spreadOrStop(r, &out.other, stop);
    return out;
}
// and what stands for it when the counts rise towards an end of the scan where this line cannot be
Proposal proposeOrStop(const Region &r, bool sodium, const QVector<Peak> &extra, const std::atomic_bool *stop) {
    Proposal p = proposeIn(r, sodium, extra, stop);
    double end, to;
    bool near;
    if (p.fit.ok || !(p.cut || p.signal || std::isfinite(p.limit)) || !onFlank(r, &end, &to, &near)) return p;
    // the counts rise towards the end of the scan: this line only when its maximum can be there (with 4 eV for charging), else another one
    const QString line = base(r.name);
    const Line where = lineInfo(line);
    const double last = where.hi + doubletTable().value(line, Doublet{0, 0}).split;
    if (!std::isfinite(where.lo) || (to < end ? end >= where.lo : end <= last)) return p;
    // what is left when the range ends in the valley between
    const double from = to < end ? where.lo + 4 : last - 4;
    double least = INFINITY, valley = NAN;
    const int n = int(std::min(r.be.size(), r.spec.size()));
    for (int i = 2; i + 2 < n; ++i) {
        if (to < end ? r.be[i] > from : r.be[i] < from) continue;
        double v = 0;
        for (int j = i - 2; j <= i + 2; ++j) v += r.spec[j];
        if (v < least) least = v, valley = r.be[i];
    }
    Region part = r;
    part.be.clear(), part.spec.clear(), part.trans.clear();
    for (int i = 0; i < n; ++i) if (to < end ? r.be[i] >= valley : r.be[i] <= valley) {
        part.be << r.be[i], part.spec << r.spec[i];
        if (i < r.trans.size()) part.trans << r.trans[i];
    }
    double limit = p.signal || p.cut ? NAN : p.limit;
    if (!std::isfinite(limit) && extra.isEmpty() && part.be.size() >= 20)
        if (const Proposal q = proposeIn(part, sodium, extra, stop); !q.fit.ok && !q.signal && !q.cut) limit = q.limit;
    p.fit.problem = texts::otherLineBegins(r.name, limit), p.fit.remedy = std::isfinite(limit) || !std::isfinite(valley) ? QString() : texts::endBefore(valley);
    if (std::isfinite(limit)) p.limit = limit, p.signal = p.cut = false;   // measured, and not there
    return p;
}

// at.% of all lines, of the first models and, for a line with two, of its other one with the first ones of the rest
void setAmounts(SampleFit *all, const QSet<QString> &there) {
    SampleFit &out = *all;
    for (Proposal &p : out.fits) for (Fit *f : {&p.fit, &p.other}) {
        f->at = f->atErr = f->atLow = f->atHigh = f->withAt = f->withErr = NAN, f->countedWith.clear();
        for (Peak &k : f->model.peaks) k.at = k.atErr = NAN;
    }
    // at.% with the factors in use, from the whole-line areas
    auto amounts = [&](int second) {   // second: the region that takes its other model, whose at.% are then set; -1: none, all are set
    auto fitOf = [&](int i) -> Fit & { return i == second ? out.fits[i].other : out.fits[i].fit; };
    Sample all;   // the fits as Quantify reads them: which factor each line takes (a first line measured alone its own, sampleFactors)
    for (int i = 0; i < out.data.size(); ++i) if (fitOf(i).ok && out.data[i].name == base(out.data[i].name)) all.regions << toRegion(out.data[i], fitOf(i), out.fits[i].doubt);
    const QMap<QString, double> fac = sampleFactors(all);
    const QSet<QString> single = aloneLines(all);
    // the factor of a peak's area. A first line measured alone is counted by its own factor on its own area: a doublet model (ratio > 0)
    // holds both lines, its partner extrapolated beyond the scan, of which the first is area / (1 + ratio), as Quantify reads the same fit
    // (toRegion). So Fit and Quantify agree with a user's first-line factor too; with the built-in factors this is the whole factor
    auto per = [&](const Peak &k) { return fac.value(k.line, NAN) * (k.ratio > 0 && single.contains(k.line) ? 1 + k.ratio : 1); };
    auto areasOf = [](const Fit &g) { QVector<double> a; for (const Peak &k : g.model.peaks) a << k.p[Area].value; return a; };
    auto measured = [&](int j, const QVector<double> &areas) {   // the amount of region j's line with these areas of its peaks, as the at.% take it
        const Fit &g = fitOf(j);
        const QString l = regionLine(out.data[j].name);   // the line as Peak::line names it ("Cu 2p 3/2" is Cu 2p)
        double a = 0;
        for (int k = 0; k < g.model.peaks.size() && k < areas.size(); ++k) if (g.model.peaks[k].line == l) a += areas[k] * g.model.peaks[k].perArea / per(g.model.peaks[k]);
        return a;
    };
    // one line per element by the rule of Quantify (countedLine); how good a line is, is judged from its fit here (docs/fitting.md)
    struct Source { int region = -1; QString line; };
    QMap<QString, QVector<LineSeen>> seen;
    QMap<QString, QVector<Source>> from;
    QMap<QString, Source> with;
    for (int i = 0; i < out.data.size(); ++i) {
        const Fit &f = fitOf(i);
        const QString own = base(out.data[i].name);
        if (!f.ok || out.data[i].name != own) continue;
        for (const QString &line : {own, potassium}) {   // K 2p found in the C 1s scan is the K of the sample
            double area = 0, areaT = 0, var = 0, all = 0, other = 0;
            const auto &ps = f.model.peaks;
            for (int p = 0; p < ps.size(); ++p) {
                all += ps[p].p[Area].value;
                if (ps[p].line != line) { if (texts::element(ps[p].line) != texts::element(line)) other += ps[p].p[Area].value; continue; }
                area += ps[p].p[Area].value, areaT += ps[p].areaT;
                for (int q = 0; q < ps.size() && !f.areaCov.isEmpty(); ++q) if (ps[q].line == line) var += f.areaCov[p][q];
            }
            if (!(area > 0) || !fac.contains(line)) continue;
            const int overlap = overlapped(line, there) && !(other > 0) ? line == QLatin1String("Al 2s") ? 2 : 3 : other > 0.05 * all ? 1 : 0;   // 2 and 3: not in the fit; Cu 3s under Al 2s is a third of Cu 3p under Al 2p
            const bool detected = var > 0 && area > 3 * std::sqrt(var);
            Sample one;
            one.regions << toRegion(out.data[i], f, out.fits[i].doubt);
            Sample checked = one;   // signal beside the fit, as Quantify finds it
            checkSample(&checked);
            const bool beside = std::any_of(checked.findings.cbegin(), checked.findings.cend(), [&](const Finding &x) { return x.topic == QLatin1String("unfitted") && x.level != Finding::Note; });
            seen[texts::element(line)] << LineSeen{line, false, !detected ? 5 : f.misses() || beside ? 4 : overlap, lineNoise(one, line), areaT};
            from[texts::element(line)] << Source{i, line};
        }
    }
    for (auto e = seen.cbegin(); e != seen.cend(); ++e) with[e.key()] = from[e.key()][countedLine(*e)];
    auto counts = [&](const Peak &k, int i) { const Source o = with.value(texts::element(k.line)); return o.region == i && o.line == k.line; };
    double sum = 0;
    for (int i = 0; i < out.data.size(); ++i)
        if (fitOf(i).ok && out.data[i].name == base(out.data[i].name))
            for (const Peak &k : fitOf(i).model.peaks) if (counts(k, i) && fac.contains(k.line)) sum += k.areaT / per(k);
    double var = 0;
    QMap<int, double> share, rel;
    QSet<QString> lines;
    for (int i = 0; i < out.data.size(); ++i) {
        const Fit &f = fitOf(i);
        const QString line = base(out.data[i].name);
        if (!f.ok || out.data[i].name != line) continue;
        const auto &ps = f.model.peaks;
        bool two = false;   // the peaks differ in line or factor (a doublet model and a single peak of a first line alone): each its own
        double f0 = NAN;
        for (const Peak &k : ps) if (counts(k, i) && k.areaT > 0) lines << k.line;
        for (const Peak &k : ps)
            if (counts(k, i)) {
                if (std::isnan(f0)) f0 = per(k);
                share[i] += k.areaT / per(k) / sum, two = two || k.line != line || std::abs(per(k) - f0) > 1e-12 * f0;
            }
        if (!share.contains(i)) continue;
        rel[i] = f.total > 0 ? f.totalErr / f.total : 0;   // NaN: then no at.% of this sample has an uncertainty
        if (two && std::isfinite(rel[i])) {   // C and K from one scan
            double v = 0;
            for (int p = 0; p < ps.size(); ++p) for (int q = 0; q < ps.size(); ++q)
                if (counts(ps[p], i) && counts(ps[q], i)) v += ps[p].perArea / per(ps[p]) * ps[q].perArea / per(ps[q]) * f.areaCov[p][q];
            rel[i] = std::sqrt(std::max(0.0, v)) / sum / share[i];
        }
        // a line that misses its data: what its area may be wrong by goes into the at.% of all the others. The area of a line derived from it
        // (Cu 3p from Cu 2p) needs nothing more: that is expected within a third only, and the data of its own scan say more than that
        if (f.total > 0 && (f.misses() || f.totalDoubtful())) rel[i] = std::hypot(rel[i], std::min(1., f.wrongBy()));
        var += share[i] * share[i] * rel[i] * rel[i];
    }
    auto errOf = [&](int i, double x, auto in) {
        const Fit &f = fitOf(i);
        const auto &ps = f.model.peaks;
        const double others = std::max(0.0, var - share[i] * share[i] * rel[i] * rel[i]);
        double own2 = 0;
        auto g = [&](int j) { return !counts(ps[j], i) ? 0.0 : ((in(j) ? 1 : 0) - x) * ps[j].perArea / per(ps[j]) / sum; };
        for (int p = 0; p < ps.size(); ++p) for (int q = 0; q < ps.size(); ++q) if (g(p) != 0 && g(q) != 0) own2 += g(p) * g(q) * f.areaCov[p][q];
        double off = 0;   // and what the area of this line itself may be wrong by, when it misses its data
        if (f.total > 0 && (f.misses() || f.totalDoubtful())) off = (1 - share[i]) * x * std::min(1., f.wrongBy());
        return 100 * std::sqrt(std::max(0.0, own2) + off * off + x * x * others);
    };
    if (sum > 0 && lines.size() > 1)   // one line alone has no at.%
        for (int i = 0; i < out.data.size(); ++i) {
            if (second >= 0 && i != second) continue;
            for (Peak &k : fitOf(i).model.peaks) {
                if (!fitOf(i).ok || !share.contains(i) || !counts(k, i)) continue;
                k.at = 100 * k.areaT / per(k) / sum;
                // d(at)/d(area) over the components of this line, their covariance included; the other lines are independent
                const double x = k.at / 100;
                const Fit &f = fitOf(i);
                const auto &ps = f.model.peaks;
                if (f.areaCov.isEmpty() || !std::isfinite(f.totalErr) || !std::isfinite(var)) continue;
                const int me = int(&k - ps.constData());
                k.atErr = errOf(i, x, [&](int j) { return j == me; });
            }
            // the line itself: the same with all of its components
            Fit &f = fitOf(i);
            if (!f.ok || !share.contains(i)) continue;
            const QString line = base(out.data[i].name);
            if (with.value(texts::element(line)).line != line || with.value(texts::element(line)).region != i) continue;   // only K is counted from here
            f.at = 100 * std::accumulate(f.model.peaks.cbegin(), f.model.peaks.cend(), 0.0, [&](double a, const Peak &k) { return a + (k.line == line ? k.areaT / per(k) : 0); }) / sum;
            // another total of this line: its share changes, and so does the sum
            auto with = [&](double total) { const double q = f.at / 100 * total / f.total; return 100 * q / (1 - f.at / 100 + q); };
            f.atLow = with(f.low), f.atHigh = with(f.high);
            if (single.contains(line) && f.low <= f.high) {   // a first line measured alone: the amounts as above, each peak by its factor (per)
                const double m0 = measured(i, areasOf(f));
                double lo = m0, hi = m0;
                for (const Fit::Tried &t : f.tried)   // each background on its own peaks: one that leaves peaks out counts what it keeps
                    if (const QVector<double> a = t.areasIn(int(f.model.peaks.size())); !a.isEmpty()) lo = std::fmin(lo, measured(i, a)), hi = std::fmax(hi, measured(i, a));
                auto by = [&](double m) { const double q = f.at / 100 * m / m0; return 100 * q / (1 - f.at / 100 + q); };
                if (m0 > 0) f.atLow = by(lo), f.atHigh = by(hi);
            }
            // the same other background under all lines; a line that the data do not let it describe keeps its own
            QSet<QString> types;
            for (auto j = share.cbegin(); j != share.cend(); ++j) for (const QString &b : fitOf(j.key()).byBack.keys()) types << b;
            for (const QString &b : types) {
                const auto by = [&](int j) {
                    const Fit &g = fitOf(j);
                    if (single.contains(regionLine(out.data[j].name)) && g.byBackAreas.value(b).size() == g.model.peaks.size() && measured(j, areasOf(g)) > 0)
                        return measured(j, g.byBackAreas[b]) / measured(j, areasOf(g));   // a first line measured alone: each peak by its factor
                    return g.byBack.value(b, g.total) / g.total;
                };
                double all = 1;
                for (auto j = share.cbegin(); j != share.cend(); ++j) all += *j * (by(j.key()) - 1);
                const double v = f.at * by(i) / all;
                if (all > 0 && std::isfinite(v)) f.atLow = std::fmin(std::fmin(f.atLow, f.at), v), f.atHigh = std::fmax(std::fmax(f.atHigh, f.at), v);
            }
            if (!f.areaCov.isEmpty() && std::isfinite(f.totalErr) && std::isfinite(var)) f.atErr = errOf(i, f.at / 100, [&](int j) { return f.model.peaks[j].line == line; });
        }
    };
    for (int i = 0; i < out.data.size(); ++i) if (out.fits[i].undecided || out.fits[i].suffices) amounts(i);
    amounts(-1);
    for (int i = 0; i < out.data.size(); ++i)   // the other lines of these elements
        for (Fit *f : {&out.fits[i].fit, &out.fits[i].other}) {
            const QString own = base(out.data[i].name);
            if (!f->ok || out.data[i].name != own || std::isfinite(f->at)) continue;
            for (int j = 0; j < out.data.size() && f->countedWith.isEmpty(); ++j) {
                const Fit &g = i == j ? *f : out.fits[j].fit;
                double at = 0, err = NAN;
                int n = 0;
                QString line;
                for (const Peak &k : g.model.peaks) if (g.ok && std::isfinite(k.at) && texts::element(k.line) == texts::element(own)) at += k.at, err = k.atErr, line = k.line, ++n;
                if (n) f->countedWith = line, f->withAt = at, f->withErr = line == base(out.data[j].name) ? g.atErr : n == 1 ? err : NAN;
            }
        }
}
// K 2p with an m of its own. With the usual shape the flanks of a line with long ones go to the background and to C peaks that are not there.
// All is proposed again when the free m, with or without the C peaks beside K 2p, has the lower BIC. No fit: the usual shape is enough; freeM is then the same model with the free m
Proposal potassiumShape(const Region &r, const Proposal &q, Peak k, bool sodium, const std::atomic_bool *stop, Fit *freeM) {
    const QVector<Peak> &ps = q.fit.model.peaks;
    if (!q.fit.ok || ps.isEmpty() || ps.last().line != potassium) return {};
    const Peak was = ps.last();
    auto loose = [](Peak *p, double m) { p->shape = Shape::Voigt, p->p[Mix] = Param::free(m, 0, 0.9); };
    Model all = q.fit.model;
    loose(&all.peaks.last(), 0.4);
    Model less = all;
    for (int i = int(less.peaks.size()) - 2; i > 0; --i) {
        const Peak p = less.peaks[i];
        if (std::min(std::abs(p.p[Centre].value - was.p[Centre].value), std::abs(p.p[Centre].value - was.p[Centre].value - was.split)) > 3) continue;
        if (std::none_of(less.peaks.cbegin(), less.peaks.cend(), [&](const Peak &o) { return std::any_of(std::begin(o.p), std::end(o.p), [&](const Param &x) { return x.tie == p.name; }); })) less.peaks.removeAt(i);
    }
    Fit best;
    double chat = q.fit.select / std::max(1, q.fit.points - q.fit.nfree);
    for (const Model *m : {&all, &less}) {
        if (m == &less && less.peaks.size() == all.peaks.size()) continue;
        const Fit f = fitOrStop(r, *m, stop);
        if (!f.ok) continue;
        chat = std::min(chat, f.select / std::max(1, f.points - f.nfree));
        if (m == &all) *freeM = f;
        if (!best.ok || bic(f, 1) < bic(best, 1)) best = f;
    }
    chat = std::max(1.0, chat) * q.fit.corr;
    if (!best.ok || bic(best, chat) >= bic(q.fit, chat)) return {};
    loose(&k, best.model.peaks.last().p[Mix].value);
    k.p[Centre].value = std::clamp(best.model.peaks.last().p[Centre].value, k.p[Centre].lo, k.p[Centre].hi);
    k.p[Fwhm].value = std::clamp(best.model.peaks.last().p[Fwhm].value, k.p[Fwhm].lo, k.p[Fwhm].hi);
    const Proposal t = proposeOrStop(r, sodium, {k}, stop);
    return t.fit.ok && bic(t.fit, chat) < bic(q.fit, chat) ? t : Proposal();
}
SampleFit sampleOrStop(const Sample &s, const QMap<QString, Model> &models, bool own, const QString &only, const std::atomic_bool *stop, std::atomic_int *finished, const QMap<QString, Model> &others,
                       const SampleFit *before, const QSet<QString> &edited) {
    look(stop);
    SampleFit out;
    out.sample = s.name, out.survey = s.survey, out.surveyLabels = s.surveyLabels;
    const QString rays = xrays(s.regions);
    const bool alK = rays.isEmpty() || rays == QLatin1String("Al");   // with other X-rays Na KLL lies elsewhere; no file says it: Al Kα is assumed
    const bool sodium = alK && measuredElements(s).contains(QStringLiteral("Na"));
    QVector<int> todo;
    for (int i = 0; i < s.regions.size(); ++i) if (only.isEmpty() || s.regions[i].name == only || base(s.regions[i].name) == only) todo << i;
    QMap<QString, int> done;   // region -> index in out.fits
    for (int i : todo) out.data << s.regions[i];
    out.fits.resize(todo.size());
    // the 3p line of a metal under this line, its area known from the metal's 2p line
    QMap<int, QString> under;
    double maybeK = NAN;   // energy of a C 1s peak that may be K 2p
    // the strong line that gives the area of a line of the same element elsewhere: our fit of it, else the one in the file
    struct Source {
        bool measured = false, noPeak = false;
        Fit fit;
        double area = 0, err = 0;   // ÷ transmission
        int largest = -1;           // of several species the one with the largest area
        const Peak *main() const { return largest < 0 ? nullptr : &fit.model.peaks[largest]; }
    };
    auto source = [&](const QString &line) {
        Source o;
        const Region *g = nullptr;
        for (const Region &q : s.regions) if (q.name == line) g = &q;
        if (!g) return o;
        o.measured = true;
        const Proposal p = done.contains(line) && (own || out.fits[done[line]].fit.ok) ? out.fits[done[line]] : proposeOrStop(*g, sodium, {}, stop);
        o.fit = p.fit, o.noPeak = !p.fit.ok && !p.signal && std::isfinite(p.limit);
        if (!o.fit.ok && g->hasFit()) o.fit = fitOrStop(*g, modelFrom(*g), stop);
        const Fit &f = o.fit;
        if (!f.ok) return o;
        // a first line measured alone stands for the whole doublet, as in the assessment (completion): its first line's area (of a doublet
        // model area / (1 + ratio), as Quantify reads it) completed by the factors
        Sample one;
        one.regions << toRegion(*g, f);
        const double times = aloneLines(one).contains(line) ? completion(line, wholeRsf()) : 0;
        for (int j = 0; j < f.model.peaks.size(); ++j)
            if (const Peak &k = f.model.peaks[j]; k.line == line) { o.area += times > 0 ? k.areaT / (1 + std::max(0.0, k.ratio)) * times : k.areaT; if (!o.main() || k.areaT > o.main()->areaT) o.largest = j; }
        o.err = std::isfinite(f.noiseErr) && f.total > 0 ? o.area * f.noiseErr / f.total : 0.1 * o.area;   // without the shape, which must not change the fit here: small against the range of the factor
        if (f.chi2r > Misfit) o.err = std::hypot(o.err, 0.1 * o.area);   // the fit misses the data: 10 %, an assumption
        return o;
    };
    // more: lines that every model contains as well (W 5p)
    auto with3p = [&](const Region &r, Proposal *p, const QVector<Peak> &more = {}) {
        const bool plain = p->fit.ok;   // else there may be a signal that is only the 3p line, or no peak of this line beside it
        if (!plain && !p->signal && !std::isfinite(p->limit)) return;
        double here = 0;
        for (const Peak &k : p->fit.model.peaks) here += k.areaT;
        if (!plain) {   // everything above the lowest point
            double least = INFINITY;
            for (double v : r.spec) if (std::isfinite(v)) least = std::min(least, v);
            for (int j = 0; j < r.spec.size(); ++j) if (std::isfinite(r.spec[j])) here += (r.spec[j] - least) * r.step / (j < r.trans.size() && r.trans[j] > 0 ? r.trans[j] : 1);
        }
        QVector<Peak> extra;
        Notes before;   // said when the 3p line cannot be separated
        QString largest;
        double most = 0;
        for (Under u : under3pTable) {
            if (base(r.name) != QLatin1String(u.line)) continue;
            const Source from = source(u.from());
            if (!from.fit.ok) continue;
            const double area = from.area;
            const Peak *main = from.main();
            if (u.niobium() && main) u.lo = main->top - NbBy - NbReach, u.hi = main->top - NbBy + NbReach;
            const double lo = 100 * area * u.low() / here, hi = 100 * area * u.high() / here;
            double first = INFINITY, last = -INFINITY, least = INFINITY;
            for (int j = 0; j < r.be.size(); ++j) if (std::isfinite(r.be[j]) && std::isfinite(r.spec[j])) first = std::min(first, r.be[j]), last = std::max(last, r.be[j]), least = std::min(least, r.spec[j]);
            if (plain) first = p->fit.be.first(), last = p->fit.be.last();
            if (u.hi < first + 1 || u.lo > last - 1) continue;
            if (plain && !(hi > 5)) continue;
            if (!plain) {   // clear of the noise: five times that of the background under a line 4 eV wide
                const Peak k = under3p(r, u, area, 0, main);
                const double c = std::isfinite(r.exposure) && r.exposure > 0 ? r.exposure : countsPerCps(r);
                if (!(k.p[Area].value * 2 * u.low() / (u.low() + u.high()) > 5 * std::sqrt(std::max(least, 1 / c) / c * 4 * r.step))) continue;
            }
            extra << under3p(r, u, area, from.err, main);
            const QString share = lo >= 95 ? QStringLiteral("all") : hi >= 95 ? QStringLiteral("%1 % to all").arg(std::lround(lo)) : QStringLiteral("%1-%2 %").arg(std::lround(lo)).arg(std::lround(hi));
            before << texts::under3p(r.name, u.name(), u.from(), share);
            if (hi > most) most = hi, largest = u.name();
        }
        if (extra.isEmpty()) return;
        const int i = int(p - out.fits.constData());
        // Cu 3p of two oxidation states (2p 932-933 and 934-936 eV) is two doublets; their proportion x is tried in steps, their sum is known
        QVector<Proposal> tried{proposeOrStop(r, sodium, extra + more, stop)};
        QStringList gone;
        Notes open;   // of several 3p lines, those that stop at the limit of their energies are left out and named
        while (extra.size() > 1) {
            const Fit &g = tried[0].fit.ok ? tried[0].fit : tried[0].bare;
            QSet<QString> bad;
            for (const Peak &k : g.model.peaks) if (g.ok && k.under && k.p[Centre].atLimit) bad << k.line;
            if (bad.isEmpty() || bad.size() == extra.size()) break;
            for (int j = int(extra.size()) - 1; j >= 0; --j)
                if (bad.contains(extra[j].line)) open.prepend(before[j]), gone << extra[j].line, extra.removeAt(j), before.removeAt(j);
            tried[0] = proposeOrStop(r, sodium, extra + more, stop);
        }
        if (extra.size() == 1 && extra[0].line == QLatin1String("Cu 3p"))
            for (double x : {0.1, 0.25, 0.4, 0.55, 0.7, 0.85}) {
                QVector<Peak> two{extra[0], extra[0]};
                const double all = two[0].p[Area].known, lo = extra[0].p[Centre].lo;
                two[0].name += QStringLiteral(" 1"), two[1].name += QStringLiteral(" 2");
                two[0].p[Centre] = Param::free(lo + 0.7, lo, lo + 1.7);
                two[1].p[Centre] = Param::free(lo + 2.9, lo + 1.7, lo + 4.6);
                two[0].p[Area].known = all * (1 - x), two[0].p[Area].knownErr *= 1 - x;
                knownArea(r, two[0], two[0].p[Area].known, two[0].p[Area].knownErr);
                two[1].p[Area] = Param::tied(two[0].name, x / (1 - x));
                tried << proposeOrStop(r, sodium, two + more, stop);
            }
        if (extra.size() == 1 && extra[0].line == QLatin1String("Nb 4p")) {   // the distance of its two lines is known to about 0.3 eV: the fit chooses, and what W 4f changes by counts in its uncertainty
            QVector<Peak> wide = extra;
            wide[0].split += 0.3;
            tried << proposeOrStop(r, sodium, wide + more, stop);
        }
        auto stopped = [](const Fit &f) {   // the known line stopped at a limit: the model does not describe it
            return !f.ok || std::any_of(f.model.peaks.cbegin(), f.model.peaks.cend(), [](const Peak &k) { return k.under && k.line != tungsten && k.p[Centre].atLimit; });
        };
        auto held = [&](const Proposal &p) { return stopped(p.fit); };
        double chat = INFINITY, corr = 1;   // one estimate for all, from the model nearest the data
        for (const Proposal &t : tried)
            for (const Fit *g : {&t.fit, &t.bare}) {
                const double c = g->select / std::max(1, g->points - g->nfree);
                if (g->ok && c < chat) chat = c, corr = g->corr;
            }
        chat = std::max(1.0, chat) * corr;
        auto scoreOf = [&](const Fit &f) { return bic(f, chat) + (f.model.peaks.last().p[Area].tie.isEmpty() ? 0 : Clear); };   // two states only when they are clearly better
        auto score = [&](const Proposal &t) { return scoreOf(t.fit); };
        Proposal q;
        for (const Proposal &t : tried) if (!held(t) && (!q.fit.ok || score(t) < score(q))) q = t;
        const Proposal *bare = nullptr;   // the 3p line alone: no peak of this line
        for (const Proposal &t : tried) if (!stopped(t.bare) && !(t.bare.chi2r > Misfit) && (!bare || scoreOf(t.bare) < scoreOf(bare->bare))) bare = &t;
        FreeCopper free;
        QVector<Fit> &shapes = free.with;   // Al 2p with a Cu 3p of another shape
        const bool copper = extra.size() == 1 && extra[0].line == QLatin1String("Cu 3p") && std::isfinite(chat);
        if (const Fit from = q.fit.ok ? q.fit : bare ? bare->bare : plain ? p->fit : Fit(); copper && from.ok) free = freeCopper(r, from, extra[0], stop);
        auto mostAl = [&](double limit) {   // the most that any shape of Cu 3p allows within 3 sigma: the first step of the Al area that the data exclude
            const Param &a = extra[0].p[Area];
            double least = free.alone.ok ? free.alone.select : INFINITY, all = 0;
            for (const Fit &g : shapes) least = std::min(least, g.select);
            for (const Peak &k : free.alone.model.peaks) all += k.p[Area].value;
            const double most = std::max(limit, all - a.prior * (a.by - a.byErr) / a.by);   // Cu 3p has at least the lower end of its range
            for (const Fit &g : shapes)
                for (double part : {0.02, 0.05, 0.1, 0.15, 0.2, 0.3, 0.4}) {
                    if (part * a.prior <= limit) continue;
                    if (limit >= most) return most;
                    Model m = g.model;
                    double now = 0;
                    for (const Peak &k : m.peaks) if (!k.under) now += k.p[Area].value;
                    if (m.peaks.size() != 2 || now > part * a.prior) break;   // two of Al: its own area is in the fit above
                    m.peaks[0].p[Area] = Param::fix(part * a.prior);
                    Param &c = m.peaks[0].p[Centre];
                    c.hi = std::min(c.hi, std::max(c.lo + 1, 76.0)), c.value = std::min(c.value, c.hi);   // no Al compound is above it
                    const Fit f = fitOrStop(r, m, stop);
                    limit = part * a.prior;
                    if (!f.ok || f.select > least + 9 * chat) break;
                }
            return std::min(limit, most);
        };
        if (bare && (!q.fit.ok || scoreOf(bare->bare) < score(q) + Clear)) {
            Proposal none = *bare;
            if (copper) none.limit = mostAl(std::isfinite(none.limit) ? none.limit : 0);
            QStringList who, from;
            for (const Peak &e : extra) who << e.line, from << mainOf(e.line);
            none.fit.problem = texts::only3p(r.name, who.join(QStringLiteral(" and ")), who.size() > 1, from.join(QStringLiteral(" and ")), none.limit);
            *p = none;
            return;
        }
        if (copper && (q.fit.ok || plain)) {
            if (!q.fit.ok && !shapes.isEmpty()) q = *p, q.fit = shapes[0], q.other = Fit(), q.undecided = q.decided = q.suffices = false;   // the expected shape does not fit at all
            const Fit *least = tooLittle(q.fit) && !shapes.isEmpty() ? &shapes[0] : &q.fit;
            for (const Fit &g : shapes) if (scoreOf(g) < scoreOf(*least)) least = &g;
            if (q.fit.ok && free.alone.ok && scoreOf(free.alone) <= scoreOf(*least)) {
                Proposal none = q;
                none.bare = free.alone, none.fit = none.other = Fit(), none.undecided = none.decided = none.suffices = none.doubt = none.totalOnly = false, none.notes.clear();
                none.signal = none.cut = false, none.limit = mostAl(0);
                none.fit.problem = texts::only3p(r.name, extra[0].line, false, mainOf(extra[0].line), none.limit);
                *p = none;
                return;
            }
            auto misfit = [](const Fit &x) { return x.select / std::max(1, x.points - x.nfree); };
            if (free.alone.ok && (scoreOf(free.alone) <= scoreOf(*least) + Clear || misfit(free.alone) <= 1.5 * std::max(1.0, misfit(*least)))) q.doubt = true;
            if (tooLittle(q.fit) || scoreOf(*least) + Clear < score(q)) q.fit = *least, q.other = Fit(), q.undecided = q.decided = q.suffices = false;
            // One more peak of Al must be clearly better than a Cu 3p of another shape: else it only makes up for the expected shape and takes area from Cu 3p
            // (not two peaks 1.5 eV or more apart with the upper one below Cu 3p, as of metal and oxide: no shape of Cu 3p looks like that)
            const Fit *fewer = nullptr;
            double from = INFINITY, to = -INFINITY;
            for (const Peak &k : q.fit.model.peaks) if (!k.under) from = std::min(from, k.p[Centre].value), to = std::max(to, k.p[Centre].value);
            const bool apart = q.fit.ok && to - from >= 1.5 && to < q.fit.model.peaks.last().p[Centre].value;
            for (const Fit &g : shapes)
                if (!apart && ownCount(g.model) < ownCount(q.fit.model) && scoreOf(g) < score(q) + Clear && (!fewer || scoreOf(g) < scoreOf(*fewer))) fewer = &g;
            if (q.fit.ok && fewer) q.fit = *fewer, q.other = Fit(), q.undecided = q.decided = q.suffices = false;
        }
        if (q.fit.ok) {
            QVector<Fit> near;
            QVector<double> added;   // on the scale of the scores; the steps of the proportion together count as one model
            const int steps = int(std::count_if(tried.cbegin(), tried.cend(), [&](const Proposal &t) { return !held(t) && !t.fit.model.peaks.last().p[Area].tie.isEmpty(); }));
            auto prior = [&](const Fit &f) { return scoreOf(f) - bic(f, chat) + (f.model.peaks.last().p[Area].tie.isEmpty() ? 0 : 2 * std::log(double(std::max(1, steps)))); };
            for (const Proposal &t : tried)
                if (!held(t) && !(t.fit.select == q.fit.select) && score(t) - score(q) <= Clear) near << t.fit, added << prior(t.fit) - prior(q.fit);
            for (const Fit &g : shapes)
                if (g.select != q.fit.select && scoreOf(g) - score(q) <= Clear) near << g, added << 0;
            if (Fit g; base(r.name) == QLatin1String("Li 1s") && withoutLi(r, q.fit, [](const Peak &k) { return k.under; }, &g, stop)) {
                q.doubt = true;
                if (scoreOf(g) - score(q) <= Clear) near << g, added << 0;
            }
            QVector<int> held;
            if (copper) q.fit = separable(r, q.fit, &held, stop);
            modelSpreads(r, &q.fit, near, chat, added);
            if (copper && (!q.fit.model.peaks.last().p[Mix].fixed || !held.isEmpty())) shapeOfCopper(r, &q.fit, held, chat, stop);
        }
        if (!plain && (!q.fit.ok || q.fit.chi2r > Misfit)) return;
        if (!q.fit.ok || (q.fit.chi2r > Misfit && q.fit.chi2r > 1.5 * p->fit.chi2r)) {
            under[i] = largest;
            before += p->notes, open += before, p->notes = open;
            return;
        }
        if (base(r.name) != QLatin1String("W 4f") && (!gone.isEmpty() || tooLittle(q.fit))) q.doubt = true;   // a 3p line left out, or far too small
        double all = 0, other = 0;
        for (const Peak &k : q.fit.model.peaks) all += k.p[Area].value;
        Notes said;
        const auto &ps = q.fit.model.peaks;
        for (const Peak &e : extra) {   // two states of one element are one line here
            double a = 0, var = 0;
            QVector<int> n;
            for (int i = 0; i < ps.size(); ++i) {
                if (!ps[i].under || ps[i].line != e.line) continue;
                a += ps[i].p[Area].value, n << numberOf(q.fit, i);
                for (int j = 0; j < ps.size() && !q.fit.areaCov.isEmpty(); ++j) if (ps[j].under && ps[j].line == e.line) var += q.fit.areaCov[i][j];
            }
            other += a;
            std::sort(n.begin(), n.end());
            said << texts::with3p(r.name, n, e.line, mainOf(e.line), 100 * a / all, var > 0 ? 100 * std::sqrt(var) / all : NAN, a > 0.5 * all || !(q.fit.totalErr < 0.1 * q.fit.total));
        }
        said += open, said += q.notes, q.notes = said;
        if (other > 0.5 * all) q.totalOnly = true;
        if (q.doubt) {
            QStringList who = gone;
            for (const Peak &e : extra) who << e.line;
            q.fit.model.choice.alone = who;
            q.notes.prepend(texts::maybeOnly3p(r.name, who.join(QStringLiteral(" and ")), who.size() > 1));
            under[i] = largest;
        }
        *p = q;
    };
    // K 2p in a C 1s scan: its doublet as a line of its own when the data need both of its peaks, or when K 2s shows K
    auto withK = [&](const Region &r, Proposal *p) {
        if (base(r.name) != QLatin1String("C 1s") || r.be.size() < 20) return;
        double main = 284.8, most = 0;
        for (const Peak &k : p->fit.model.peaks) {
            const double c = k.p[Centre].value;
            if (p->fit.ok && c > 281 && c < 290 && k.p[Area].value > most) most = k.p[Area].value, main = c;
        }
        for (const Peak &k : p->fit.model.peaks)   // the distance counts from C-C: a stronger carbonate or C-O lies higher
            if (const double c = k.p[Centre].value; p->fit.ok && c > 283 && c < main - 1 && k.p[Area].value > 0.1 * most) main = c;
        const Peak *here = nullptr;   // what the model without K has at the energy of K 2p3/2
        bool any = !p->fit.ok && (p->signal || !std::isfinite(p->limit));   // no model: K 2p may be the reason
        for (const Peak &k : p->fit.model.peaks) {
            const double c = k.p[Centre].value;
            if (!p->fit.ok || c < main + KFrom - 0.6 || c > main + KTo + 3.4) continue;
            any = true;
            if (c < main + KTo && (!here || k.p[Area].value > here->p[Area].value)) here = &k;
        }
        if (!any) return;
        Peak k = potassium2p(main);
        bool sure = false;
        const double byS = KByS * (1 + std::pow((1486.6 - 293) / (1486.6 - 378), 0.75)) / 2;   // K 2p / K 2s with half the escape depth, as for the 3p lines
        for (const Region &q : s.regions) {
            if (q.name != QLatin1String("K 2s")) continue;
            const Proposal o = proposeOrStop(q, sodium, {}, stop);
            if (o.fit.ok) {
                double area = 0;
                for (const Peak &g : o.fit.model.peaks) area += g.areaT;
                Param &a = k.p[Area];
                a.known = area, a.knownErr = std::isfinite(o.fit.noiseErr) ? area * o.fit.noiseErr / o.fit.total : 0.1 * area;
                a.by = byS, a.byErr = 0.15 * a.by;
                knownArea(r, k, a.known, a.knownErr);
                sure = true;
            }
            else if (here && std::isfinite(o.limit)) {   // too little K for this peak?
                double t = 1, near = INFINITY;   // transmission at K 2s
                for (int j = 0; j < q.be.size() && j < q.trans.size(); ++j) if (q.trans[j] > 0 && std::abs(q.be[j] - 378) < near) near = std::abs(q.be[j] - 378), t = q.trans[j];
                if (2 * byS * o.limit / t < here->areaT) return;
            }
        }
        const auto maybe = [&](double split) {   // K 2p1/2 not in the scan: it stays open. K measured: named below
            if (!here || measuredElements(s).contains(QStringLiteral("K"))) return;
            maybeK = here->p[Centre].value, p->notes.prepend(texts::maybePotassium(r.name, numberOf(p->fit, int(here - p->fit.model.peaks.constData())), maybeK, maybeK + split, 100 * here->p[Area].value / p->fit.total));
        };
        const bool ends = here && *std::max_element(r.be.cbegin(), r.be.cend()) < here->p[Centre].value + k.split + 0.5;
        Proposal q = proposeOrStop(r, sodium, {k}, stop);
        if (!q.fit.ok && q.bare.ok && !(most > 0)) {   // K 2p alone: no C 1s in this scan
            q.fit = q.bare, q.bare = Fit(), q.signal = q.cut = false;
            shapeSpread(r, &q.fit);
            spreadOrStop(r, &q.fit, stop);
        }
        if (!q.fit.ok) { if (ends) maybe(k.split); return; }
        Fit freeM;
        if (const Proposal t = potassiumShape(r, q, k, sodium, stop, &freeM); t.fit.ok) q = t, freeM = Fit();
        const auto &ps = q.fit.model.peaks;
        const Peak &found = ps.last();
        const double be = found.p[Centre].value;
        if (found.p[Centre].atLimit || found.p[Fwhm].atLimit || !(found.p[Area].value > 3 * std::sqrt(q.fit.noiseCov.isEmpty() ? INFINITY : q.fit.noiseCov.last().last()))) { if (ends) maybe(found.split); return; }
        Model one = q.fit.model;   // the same with one peak of any width instead of the doublet: does the second line show?
        one.peaks.last().split = one.peaks.last().ratio = 0;
        one.peaks.last().p[Fwhm] = Param::free(found.p[Fwhm].value, 0.6, 6);
        one.peaks.last().p[Area] = Param();
        const Fit single = fitOrStop(r, one, stop);
        Fit bare = p->fit;   // the model without K, over the same energies
        if (bare.ok && (std::abs(bare.model.lo - q.fit.model.lo) > 0.05 || std::abs(bare.model.hi - q.fit.model.hi) > 0.05)) {
            Model m = bare.model;
            m.lo = q.fit.model.lo, m.hi = q.fit.model.hi;
            bare = fitOrStop(r, m, stop);
        }
        double chat = INFINITY, corr = 1;
        for (const Fit *g : std::initializer_list<const Fit *>{&q.fit, &bare, &single}) {
            const double c = g->select / std::max(1, g->points - g->nfree);
            if (g->ok && c < chat) chat = c, corr = g->corr;
        }
        chat = std::max(1.0, chat) * corr;
        const double score = bic(q.fit, chat), without = bare.ok ? bic(bare, chat) : INFINITY;
        const bool second = be + found.split < q.fit.be.last() - 0.5 && single.ok && bic(single, chat) > score + Clear;
        if (sure ? score <= without + Clear : second && score <= without) {
            const double plainChi = p->fit.chi2r;
            if (freeM.ok && !q.fit.areaCov.isEmpty()) {
                QVector<double> d;
                for (int i = 0; i < ps.size(); ++i) d << freeM.model.peaks[i].p[Area].value - ps[i].p[Area].value;
                addToAreas(r, &q.fit, d);
            }
            *p = q;
            const int n = numberOf(q.fit, int(ps.size()) - 1);
            if (without < INFINITY) p->notes.prepend(texts::whyPotassium(r.name, n, plainChi));
            p->notes.prepend(texts::potassium(r.name, n, be, be + found.split, sure));
        }
        else if (!sure && score <= without + Clear) maybe(found.split);
    };
    auto say5p = [](const Region &r, Proposal *p) {
        QVector<int> n;
        for (int j : byEnergy(p->fit)) if (p->fit.model.peaks[j].line == tungsten) n << numberOf(p->fit, j);
        if (!n.isEmpty()) p->notes << texts::tungsten5p(r.name, n);
    };
    // W 5p3/2 beside W 4f: everything again with this line, its area and position from the fit without it
    auto with5p = [&](const Region &r, Proposal *p) {
        double end = -INFINITY;
        for (int j = 0; j < r.be.size(); ++j) if (std::isfinite(r.be[j]) && std::isfinite(r.spec[j])) end = std::max(end, r.be[j]);
        const QVector<Peak> more = tungsten5p(r, p->fit, end);
        if (more.isEmpty()) return;
        const int i = int(p - out.fits.constData());
        const Proposal before = *p;
        const QString was = under.take(i);
        *p = proposeOrStop(r, sodium, more, stop);
        with3p(r, p, more);
        if (!p->fit.ok || (p->fit.chi2r > Misfit && p->fit.chi2r > 1.5 * before.fit.chi2r)) {
            *p = before, under.remove(i);
            if (!was.isEmpty()) under[i] = was;
            return;
        }
        say5p(r, p);
    };
    // a given model without a peak for a line that must lie there: how much of the signal that line is, from the element's strong line
    auto lacks3p = [&](const Region &r, Proposal *p, const QVector<int> &mine) {
        const Fit &f = p->fit;
        double here = 0, own = 0;
        for (const Peak &k : f.model.peaks) here += k.areaT;
        for (int j : mine) own += f.model.peaks[j].areaT;
        if (!(here > 0) || !(own > 0)) return;
        for (Under u : under3pTable) {
            if (base(r.name) != QLatin1String(u.line) || std::any_of(f.model.peaks.cbegin(), f.model.peaks.cend(), [&](const Peak &k) { return k.line == u.name(); })) continue;
            const Source from = source(u.from());
            if (!from.fit.ok || !(from.area > 3 * from.err)) continue;   // the element is not shown
            if (const Peak *main = from.main(); u.niobium() && main) u.lo = main->top - NbBy - NbReach, u.hi = main->top - NbBy + NbReach;
            if (u.hi < f.be.first() + 1 || u.lo > f.be.last() - 1) continue;
            bool beneath = false;   // at the energies of a peak counted as this line; else beside it
            for (int j : mine) {
                const Peak &k = f.model.peaks[j];
                beneath = beneath || (u.hi > k.top - k.topFwhm && u.lo < k.top + std::max(0.0, k.split) + k.topFwhm);
            }
            const double lo = 100 * (from.area - from.err) * u.low() / here, hi = 100 * (from.area + from.err) * u.high() / here;
            if (!(hi > 5)) continue;   // as in with3p
            p->notes.prepend(texts::lacks3p(r.name, u.name(), lo, hi, beneath, lo > 100 * (1 - own / here)));   // more than what the model counts as no line of this element
        }
    };
    // the same marks for a model that is given (saved, from the file, changed by the user) as for a proposed one
    auto judge = [&](const Region &r, int i, Proposal *p, const auto &follows) {
        if (!p->fit.ok) return;
        const QString line = base(r.name);
        auto foreign = [&](const Peak &k) {   // the 3p line of another element under this one
            return k.line != line && std::any_of(std::begin(under3pTable), std::end(under3pTable), [&](const Under &u) { return line == QLatin1String(u.line) && u.name() == k.line; });
        };
        const auto &ps = p->fit.model.peaks;
        double all = 0, other = 0, most = 0;
        QVector<int> mine;
        QMap<QString, QVector<int>> lines;
        QString largest;
        for (const Peak &k : ps) all += k.p[Area].value;
        for (int j : byEnergy(p->fit)) {
            const Peak &k = ps[j];
            if (k.line == line && !k.under) mine << j;
            const bool one = foreign(k);
            if (one) lines[k.line] << j, other += k.p[Area].value;
            if (!(one && k.under) && std::isfinite(k.p[Area].prior) && !follows(k) && all > 0)   // of a known area that no other line of the sample gives
                p->notes << texts::known(r.name, k.line, numberOf(p->fit, j), 100 * k.p[Area].value / all, 100 * (std::isfinite(k.p[Area].err) ? k.p[Area].err : 0) / all);
        }
        for (auto l = lines.cbegin(); l != lines.cend(); ++l) {
            double a = 0, var = 0;
            QVector<int> n;
            for (int j : *l) {
                a += ps[j].p[Area].value, n << numberOf(p->fit, j);
                for (int q : *l) if (!p->fit.areaCov.isEmpty()) var += p->fit.areaCov[j][q];
            }
            if (a > most) most = a, largest = l.key();
            if (std::any_of(l->cbegin(), l->cend(), [&](int j) { return ps[j].under; }))   // its area comes from the other line
                p->notes << texts::with3p(r.name, n, l.key(), mainOf(l.key()), 100 * a / all, var > 0 ? 100 * std::sqrt(var) / all : NAN, a > 0.5 * all || !(p->fit.totalErr < 0.1 * p->fit.total));
        }
        lacks3p(r, p, mine);
        for (auto l = lines.cbegin(); l != lines.cend(); ++l) {   // its area was made free
            if (std::any_of(l->cbegin(), l->cend(), [&](int j) { return ps[j].under || std::isfinite(ps[j].p[Area].prior) || ps[j].p[Area].fixed; })) continue;
            double here = 0, a = 0;
            QVector<int> n;
            for (const Peak &k : ps) here += k.areaT;
            for (int j : *l) a += ps[j].areaT, n << numberOf(p->fit, j);
            for (const Under &u : under3pTable) {
                if (line != QLatin1String(u.line) || u.name() != l.key()) continue;
                const Source from = source(u.from());
                if (from.fit.ok && from.area > 3 * from.err && here > 0) p->notes.prepend(texts::free3p(n, l.key(), u.from(), 100 * a / here, 100 * (from.area - from.err) * u.low() / here, 100 * (from.area + from.err) * u.high() / here));
            }
        }
        if (lineInfo(line).metal && !mine.isEmpty()) p->notes << texts::manyPeaks(r.name);
        marks(r, p, mine, stop);
        if (other > 0.5 * all) p->totalOnly = true;
        if (Fit g; line == QLatin1String("Li 1s") && !lines.isEmpty() && !mine.isEmpty() && withoutLi(r, p->fit, foreign, &g, stop)) {
            p->doubt = true, under[i] = largest;
            p->notes.prepend(texts::maybeOnly3p(r.name, lines.keys().join(QStringLiteral(" and ")), lines.size() > 1));
        } else if (const QStringList &who = p->fit.model.choice.alone; !who.isEmpty()) {   // a saved proposal that said so
            p->doubt = true, under[i] = largest.isEmpty() ? who.last() : largest;
            p->notes.prepend(texts::maybeOnly3p(r.name, who.join(QStringLiteral(" and ")), who.size() > 1));
        }
    };
    // regions that follow another one are fitted after it
    QVector<int> left;
    // which lines keep the fit they had: not the edited ones, and none that rests on one fitted again
    const bool keep = before && before->alone.size() == out.data.size();
    QSet<QString> again = edited;
    for (bool more = keep; more;) {
        more = false;
        for (const Region &r : out.data) {
            if (again.contains(r.name)) continue;
            bool rests = false;
            for (const Under &u : under3pTable) rests = rests || (base(r.name) == QLatin1String(u.line) && again.contains(u.from()));
            for (const Peak &k : models.value(r.name).peaks) {
                rests = rests || again.contains(sourceOf(k, r.name)) || (k.line == sodiumAuger && again.contains(QStringLiteral("Na 1s")));
                for (const Param &c : k.p) rests = rests || (!c.tieRegion.isEmpty() && again.contains(c.tieRegion));
            }
            if (rests) again << r.name, more = true;
        }
    }
    bool patient = true;   // a given model waits for the strong line of an element that lies under it, unless that one waits for it
    for (int i = 0; i < out.data.size(); ++i) left << i;
    while (!left.isEmpty()) {
        QVector<int> later;
        for (int i : left) {
            if (finished) *finished = int(done.size());
            const Region &r = out.data[i];
            Proposal &p = out.fits[i];
            if (keep && !again.contains(r.name)) {
                p = before->alone[i], done[r.name] = i;
                if (before->doubtful.contains(i)) under[i] = before->doubtful[i];
                continue;
            }
            if (!models.contains(r.name) && own) {
                bool wait = false;   // for the 2p line of a metal with its 3p line here
                for (const Under &u : under3pTable)
                    if (base(r.name) == QLatin1String(u.line))
                        for (int j : left) if (out.data[j].name == u.from() && !done.contains(u.from())) wait = true;
                if (wait) { later << i; continue; }
                p = proposeOrStop(r, sodium, {}, stop), done[r.name] = i;
                with3p(r, &p);
                with5p(r, &p);
                withK(r, &p);
            }
            else if (!models.contains(r.name) && !r.hasFit()) p.fit.problem = texts::noModel(r.name), done[r.name] = i;
            else {
                Model m = models.contains(r.name) ? models[r.name] : modelFrom(r);
                QString missing;
                bool wait = false;
                // lines whose area another line gives: from this sample, not from the one the model was made on
                QSet<QString> from;
                for (const Peak &k : m.peaks) if (const QString l = sourceOf(k, r.name); !l.isEmpty()) from << l;
                for (int j : left) if (from.contains(out.data[j].name) && !done.contains(out.data[j].name)) wait = true;
                for (const Under &u : under3pTable)
                    if (patient && base(r.name) == QLatin1String(u.line))
                        for (int j : left) if (out.data[j].name == u.from() && !done.contains(u.from())) wait = true;
                if (wait) { later << i; continue; }
                Notes dropped;
                QSet<QString> gone;
                for (const QString &l : from) {
                    const Source o = source(l);
                    QString said;
                    for (Peak &k : m.peaks) {
                        if (sourceOf(k, r.name) != l) continue;
                        if (!o.fit.ok || !(o.area > 0)) {
                            if (said != k.line) dropped << (!o.measured ? texts::notSeparable(r.name, k.line, l) : o.noPeak || o.fit.ok ? texts::notNeeded(r.name, k.line, l) : texts::sourceUnfitted(r.name, k.line, l));
                            said = k.line, gone << k.name;
                            continue;
                        }
                        Param &a = k.p[Area];
                        double shares = 1;   // a second state that follows this one has its part of the area
                        for (const Peak &g : m.peaks) if (g.line == k.line && g.p[Area].tie == k.name && g.p[Area].tieRegion.isEmpty()) shares += g.p[Area].by;
                        if (!a.tieRegion.isEmpty() && std::any_of(o.fit.model.peaks.cbegin(), o.fit.model.peaks.cend(), [&](const Peak &g) { return g.name == a.tie; })) continue;   // follows one peak of it, below
                        a.tie.clear(), a.tieRegion.clear();
                        a.known = o.area / shares, a.knownErr = o.err / shares, k.from = l;
                        if (k.line != sodiumAuger) k.under = true;
                        for (Under u : under3pTable)
                            if (u.niobium() && u.name() == k.line && o.main() && k.p[Centre].tie.isEmpty() && !k.p[Centre].fixed) {
                                u.lo = o.main()->top - NbBy - NbReach, u.hi = o.main()->top - NbBy + NbReach;
                                k.p[Centre] = under3p(r, u, o.area, o.err, o.main()).p[Centre];
                            }
                    }
                }
                if (!gone.isEmpty()) {
                    for (bool more = true; more;) {   // with the second state that follows it
                        more = false;
                        for (const Peak &k : m.peaks) if (k.line != base(r.name) && gone.contains(k.p[Area].tie) && k.p[Area].tieRegion.isEmpty() && !gone.contains(k.name)) gone << k.name, more = true;
                    }
                    const QVector<Peak> all = m.peaks;
                    m.peaks.removeIf([&](const Peak &k) { return gone.contains(k.name); });
                    for (Peak &k : m.peaks)   // what followed a dropped peak becomes free, from the value it had
                        for (int q = 0; q < NParam; ++q)
                            if (Param &c = k.p[q]; c.tieRegion.isEmpty() && gone.contains(c.tie)) c.tie.clear();
                    p.notes += dropped;
                    if (m.peaks.isEmpty()) { p.fit.problem = texts::onlyOthers(r.name), done[r.name] = i; continue; }
                }
                for (Peak &k : m.peaks) if (std::isfinite(k.p[Area].known)) knownArea(r, k, k.p[Area].known, k.p[Area].knownErr);
                for (Peak &k : m.peaks)
                    for (int q = 0; q < NParam; ++q) {
                        Param &c = k.p[q];
                        if (c.tieRegion.isEmpty() || c.tieRegion == r.name) continue;
                        const bool there = std::any_of(out.data.cbegin(), out.data.cend(), [&](const Region &g) { return g.name == c.tieRegion; });
                        if (!there) { missing = c.tieRegion; continue; }
                        if (!done.contains(c.tieRegion)) { wait = true; continue; }
                        const Fit &o = out.fits[done[c.tieRegion]].fit;
                        const Peak *to = nullptr;
                        for (const Peak &g : o.model.peaks) if (g.name == c.tie) to = &g;
                        if (!o.ok || !to) { missing = c.tie; continue; }
                        if (q == Area) {   // with its noise only, as in with3p
                            const int j = int(to - o.model.peaks.constData());
                            knownArea(r, k, to->areaT, (o.noiseCov.isEmpty() ? to->p[q].err : std::sqrt(o.noiseCov[j][j])) / to->p[q].value * to->areaT);
                            continue;
                        }
                        const double v = q == Centre ? to->p[q].value + c.by : to->p[q].value * c.by, err = to->p[q].err * (q == Centre ? 1 : c.by);
                        c.value = v, c.fixed = true, c.err = err;
                    }
                if (!missing.isEmpty()) { p.fit.problem = texts::followsMissing(r.name, missing); done[r.name] = i; continue; }
                if (wait) { later << i; continue; }
                // W 5p3/2 follows W 4f of this sample, not of the one the model was made on
                const auto follows = [&](const Peak &k) { return k.line == tungsten && k.from == base(r.name); };
                if (std::any_of(m.peaks.cbegin(), m.peaks.cend(), follows)) {
                    Model without = m;
                    without.peaks.removeIf(follows);
                    const bool tied = std::any_of(without.peaks.cbegin(), without.peaks.cend(), [&](const Peak &k) {
                        return std::any_of(k.p, k.p + NParam, [&](const Param &c) { return c.tie.startsWith(tungsten); });
                    });
                    if (!tied && !without.peaks.isEmpty())
                        if (const Fit f = fitOrStop(r, without, stop); f.ok) m = without, m.peaks += tungsten5p(r, f, f.be.last());
                }
                for (Peak &k : m.peaks)   // a second state that follows the first
                    for (const Peak &g : m.peaks) if (g.under && g.line == k.line && k.p[Area].tie == g.name && k.p[Area].tieRegion.isEmpty()) k.under = true;
                p.fit = fitOrStop(r, m, stop, true);
                if (p.fit.ok && others.contains(r.name)) {   // the second model of a saved fit; areas known from other lines as in the first
                    Model second = others[r.name];
                    bool same = true;
                    for (Peak &k : second.peaks) {
                        if (k.from.isEmpty() && !std::isfinite(k.p[Area].known)) continue;
                        const auto g = std::find_if(m.peaks.cbegin(), m.peaks.cend(), [&](const Peak &x) { return x.name == k.name && std::isfinite(x.p[Area].known); });
                        if (g == m.peaks.cend()) { same = false; break; }
                        k.under = g->under, knownArea(r, k, g->p[Area].known, g->p[Area].knownErr);
                    }
                    if (same) p.other = fitOrStop(r, second, stop), p.undecided = p.other.ok;
                    if (p.undecided) shapeSpread(r, &p.other), addChoice(r, second.choice, &p.other), spreadOrStop(r, &p.other, stop);
                }
                if (p.fit.ok && alK && std::any_of(p.fit.model.peaks.cbegin(), p.fit.model.peaks.cend(), [](const Peak &k) { return k.line == sodiumAuger && !std::isfinite(k.p[Area].prior); })) {
                    // Na KLL with a free area: is there Na 1s in this sample, and enough of it?
                    const Source o = source(QStringLiteral("Na 1s"));
                    double area = 0, rest = 0;
                    QVector<int> n;
                    QStringList be;
                    for (int j : byEnergy(p.fit)) {
                        const Peak &k = p.fit.model.peaks[j];
                        if (k.line == sodiumAuger) area += k.areaT, n << numberOf(p.fit, j), be << fixed(k.p[Centre].value, 1);
                        else if (k.line == base(r.name)) rest += k.areaT;
                    }
                    const QString at = be.join(QStringLiteral(", "));
                    if (o.measured && !(o.area > 0) && (o.noPeak || o.fit.ok)) {
                        for (Peak &k : p.fit.model.peaks) if (k.line == sodiumAuger && !k.byHand) k.line = base(r.name);
                        setTotal(&p.fit, base(r.name));
                        p.notes << texts::augerNot(n, at);
                    }
                    else if (!(o.area > 0)) p.notes << texts::augerAlone(n, at, rest > 0 ? 100 * area / rest : NAN);
                    else if (const double more = area - auger::Usual * o.area; more > auger::UsualErr * o.area && more > 0.05 * rest) p.notes << texts::augerMore(n, at, 100 * area / o.area, 100 * auger::Usual, rest > 0 ? 100 * more / rest : NAN);
                    else p.notes << texts::auger(n, at, 100 * area / o.area, 100 * auger::Usual);
                }
                shapeSpread(r, &p.fit);
                addChoice(r, m.choice, &p.fit);
                if (!p.fit.model.choice.area.isEmpty()) {
                    double first = INFINITY, last = -INFINITY;
                    for (double e : r.be) if (std::isfinite(e)) first = std::min(first, e), last = std::max(last, e);
                    if (m.lo > first + 1e-6 || m.hi < last - 1e-6) p.notes << texts::rangeCut(r.name, m.lo, m.hi, first, last);
                    if (m.choice.half) p.notes << texts::partnerOutside(r.name);
                    p.notes << searchNotes(r, p.fit);
                }
                spreadOrStop(r, &p.fit, stop);
                judge(r, i, &p, follows);
                say5p(r, &p);
                done[r.name] = i;
            }
        }
        if (later.size() == left.size() && patient) { patient = false; continue; }
        if (later.size() == left.size()) {
            for (int i : later) out.fits[i].fit.problem = texts::circle(out.data[i].name);
            break;
        }
        left = later;
    }
    // other lines in the range: Na KLL (Auger, Al Kα) at O 1s, and lines of the other elements
    QSet<QString> elementsHere = measuredElements(s);
    for (int i = 0; own && i < out.data.size(); ++i)   // an element whose own line has no peak has none here either
        if (!out.fits[i].fit.ok && !std::any_of(s.regions.cbegin(), s.regions.cend(), [&](const Region &g) { return base(g.name) != base(out.data[i].name) && g.name.section(' ', 0, 0) == out.data[i].name.section(' ', 0, 0); }))
            elementsHere.remove(out.data[i].name.section(' ', 0, 0));
    const bool sodiumHere = alK && elementsHere.contains(QStringLiteral("Na"));
    // a line of another element that explains a peak as well as the scan's own one does: energies of these peaks and the name of the line
    const auto otherElements = [&](int i, Proposal *p) {
        QVector<QPair<double, QString>> found;
        const Region &r = out.data[i];
        const QString line = base(r.name);
        if (!p->fit.ok) return found;
        const auto own = [&](const Peak &k) { return k.line == line && !k.under && !k.copy && k.p[Area].value > 3 * k.p[Area].err / std::sqrt(std::max(1.0, p->fit.chi2r)); };
        for (const Guest &g : guests) {
            const QString name = QLatin1String(g.line);
            if (line != QLatin1String(g.host) || std::any_of(p->fit.model.peaks.cbegin(), p->fit.model.peaks.cend(), [&](const Peak &k) { return k.line.startsWith(name); })) continue;
            if (std::any_of(p->notes.cbegin(), p->notes.cend(), [&](const Note &x) { return (x.first && x.text.contains(name)) || x.text.contains(QStringLiteral("may be ") + name); })) continue;   // already said
            bool absent = false;   // its strong line was measured, and is not there
            for (int j = 0; j < out.fits.size(); ++j) absent |= base(out.data[j].name) == QLatin1String(g.strong) && !out.fits[j].fit.ok && !out.fits[j].signal && !out.fits[j].cut;
            if (absent) continue;
            const double end = p->fit.be.isEmpty() ? NAN : std::max(p->fit.be.first(), p->fit.be.last());
            QVector<int> at;
            bool second = false;
            const auto &ks = p->fit.model.peaks;
            for (int a = 0; a < ks.size() && at.isEmpty(); ++a) if (own(ks[a]) && ks[a].p[Centre].value > g.lo && ks[a].p[Centre].value < g.hi)
                for (int b = 0; b < ks.size() && at.isEmpty(); ++b) if (own(ks[b])) {
                    const double d = ks[b].p[Centre].value - ks[a].p[Centre].value, q = ks[b].p[Area].value / ks[a].p[Area].value;
                    if (std::abs(d - g.split) < 0.35 && q > 0.6 * g.ratio && q < 1.5 * g.ratio) at = {a, b}, second = true;
                }
            const bool there = elementsHere.contains(name.section(' ', 0, 0));   // the element was found in another scan
            if (at.isEmpty() && (there || g.to > 0)) for (int a = 0; a < ks.size(); ++a)
                if (const double c = ks[a].p[Centre].value; own(ks[a]) && (there ? c > g.lo && c < g.hi : c > g.from && c < g.to && candidates(line, c).isEmpty())) at << a;
            if (at.isEmpty() && name == potassium && !elementsHere.contains(QStringLiteral("F")))   // a given fit of a scan that ends before the second peak of K 2p: only that one could tell
                for (int a = 0; a < ks.size(); ++a) if (const double c = ks[a].p[Centre].value; own(ks[a]) && c > 292.3 && c < g.hi && end < c + g.split + 0.5 && ks[a].p[Fwhm].value < 2.6) at << a;
            if (at.isEmpty() && g.split > 5 && end > g.lo + g.split + 1) {   // both peaks of the doublet in the scan: is it needed (whole: does it alone describe the scan better)?
                Model m = p->fit.model;
                if (g.whole) m.peaks.clear();
                Peak k;
                k.name = k.line = name, k.split = g.split, k.ratio = g.ratio;
                double top = 0, be = NAN;
                for (int j = 0; j < p->fit.model.peaks.size(); ++j) top = std::max(top, p->fit.model.peaks[j].p[Area].value);
                for (const Peak &o : ks) if (const double c = o.p[Centre].value; c > g.lo && c < g.hi && !std::isfinite(be)) be = c;
                if (!std::isfinite(be)) continue;
                k.p[Centre] = Param::free(be, g.lo, g.hi), k.p[Fwhm] = Param::free(1.5, 0.7, 3.5), k.p[Area] = Param::free(0.5 * top, 0, INFINITY);
                m.peaks << k;
                const Fit with = fitOrStop(r, m, stop);
                if (!with.ok || with.model.peaks.last().p[Centre].atLimit || !(with.model.peaks.last().p[Area].value > 0.03 * top)) continue;
                m.peaks.last().split = m.peaks.last().ratio = 0;
                const Fit single = g.whole ? Fit() : fitOrStop(r, m, stop);
                const double chat = std::max(1.0, with.select / std::max(1, with.points - with.nfree)) * with.corr, score = bic(with, chat);
                if (!(score < bic(p->fit, chat) - Clear) || (single.ok && !(score < bic(single, chat) - Clear))) continue;
                second = true;
                double near = INFINITY;
                int best = -1;
                for (int j = 0; j < ks.size(); ++j) if (const double d = std::abs(ks[j].p[Centre].value - with.model.peaks.last().p[Centre].value); ks[j].line == line && d < near) near = d, best = j;
                if (best >= 0) at << best;
            }
            if (at.isEmpty()) continue;
            const QVector<int> order = byEnergy(p->fit);
            QVector<int> n;
            double part = 0;
            for (int a : at) n << numberOf(p->fit, a), part += ks[a].p[Area].value, found << qMakePair(ks[a].p[Centre].value, name);
            std::sort(n.begin(), n.end());
            // the marked peaks are what stands out of the other line; most of it may be under the main peak: the area of the scan's own line without it
            double rest = NAN;
            if (g.under && !second) {
                int main = -1;
                for (int a = 0; a < ks.size(); ++a) if (own(ks[a]) && !at.contains(a) && (main < 0 || ks[a].p[Area].value > ks[main].p[Area].value)) main = a;
                if (main >= 0) {
                    Model m = p->fit.model;
                    Peak k;
                    k.name = k.line = name, k.split = g.split, k.ratio = g.ratio;
                    k.p[Centre] = Param::free(0.5 * (g.lo + g.hi), g.lo, g.hi), k.p[Fwhm] = Param::free(2.5, 1.5, 4), k.p[Area] = Param::free(part, 0, INFINITY);
                    m.peaks = {ks[main], k};
                    const Fit with = fitOrStop(r, m, stop);
                    if (with.ok) {
                        const double left = with.model.peaks[0].p[Area].value;
                        if (with.chi2r < 1.5 * std::max(1.0, p->fit.chi2r) && left < 0.9 * (p->fit.total - part)) {
                            rest = 100 * left / p->fit.total;
                            found << qMakePair(ks[main].p[Centre].value, QString(QLatin1String("")));   // its name rests on an area and width that are not known
                        }
                    }
                }
            }
            p->notes.prepend(texts::otherElement(r.name, n, name, !second && at.size() == 1 && g.split < 5 && at[0] != order.last() ? g.split : 0, second, 100 * part / p->fit.total, QLatin1String(g.strong), g.strongBe, rest));
        }
        return found;
    };
    const auto otherAt = [](const QVector<QPair<double, QString>> &o, const Peak &k) {
        for (const auto &q : o) if (std::abs(k.p[Centre].value - q.first) < 0.3) return q.second;   // empty: no name for it, not null
        return QString();
    };
    const auto sodiumArea = [&](double *err, QString *peak) {   // area of Na 1s ÷ transmission; peak: its name when there is only one
        const QString na = QStringLiteral("Na 1s");
        Fit f;
        bool here = false;
        for (int j = 0; j < out.data.size(); ++j) if (out.data[j].name == na) f = out.fits[j].fit, here = true;
        for (const Region &g : s.regions) if (!here && g.name == na && !only.isEmpty()) f = proposeOrStop(g, sodium, {}, stop).fit;
        if (!f.ok || !(f.total > 0)) return 0.0;
        double area = 0;
        QStringList names;
        for (const Peak &k : f.model.peaks) if (k.line == na) area += k.areaT, names << k.name;
        *err = area * (std::isfinite(f.totalErr) ? f.totalErr / f.total : 0.1);
        if (here && names.size() == 1) *peak = names[0];
        return area;
    };
    for (int i = 0; own && i < out.data.size(); ++i) {
        const QString line = base(out.data[i].name);
        if (models.contains(out.data[i].name) || (keep && !again.contains(out.data[i].name))) continue;
        for (Fit *f : {&out.fits[i].fit, &out.fits[i].other}) {
            int na = 0, foreign = 0;
            const auto text = [&](const QVector<int> &at) { QStringList t; for (int j : at) t << fixed(f->model.peaks[j].p[Centre].value, 1); return t.join(QStringLiteral(", ")); };
            const auto numbers = [&](const QVector<int> &at) { QVector<int> t; for (int j : at) t << numberOf(*f, j); return t; };
            const bool first = f == &out.fits[i].fit;
            QVector<int> high;   // where Na KLL can be
            if (sodiumHere && line == QLatin1String("O 1s")) {
                double na1s = NAN, most = 0, by = 0;   // of a charged sample Na KLL is shifted like Na 1s, which hardly depends on the compound
                for (int n = 0; n < out.data.size(); ++n)
                    if (out.data[n].name == QLatin1String("Na 1s") && out.fits[n].fit.ok)
                        for (const Peak &k : out.fits[n].fit.model.peaks) if (k.line == out.data[n].name && k.areaT > most) most = k.areaT, na1s = k.p[Centre].value;
                if (std::abs(na1s - 1071.5) >= 1.5) by = na1s - 1071.5;
                for (int j : byEnergy(*f)) if (const Peak &k = f->model.peaks[j]; k.line == line && k.p[Centre].value > auger::From + by && k.p[Centre].value < auger::To + by) high << j;
            }
            if (!high.isEmpty()) {
                double area = 0, whole = 0, naErr = 0;
                for (const Peak &k : f->model.peaks) if (k.line == line) whole += k.areaT;
                for (int j : high) area += f->model.peaks[j].areaT;
                QString naPeak;
                const double na1s = sodiumArea(&naErr, &naPeak);
                const double percent = 100 * area / na1s, rest = whole - area;
                if (na1s > 0 && area > auger::Most * na1s) {
                    // too much for Na KLL: O, less the area expected of Na KLL, which has the energy and shape of the largest of these peaks.
                    // The two cannot be told apart, so the fit stays and only the area is divided
                    int big = high[0];
                    for (int j : high) if (f->model.peaks[j].areaT > f->model.peaks[big].areaT) big = j;
                    Peak &o = f->model.peaks[big], k = o;
                    k.line = k.name = sodiumAuger, k.from = QStringLiteral("Na 1s");
                    k.p[Centre] = Param::tied(o.name, 0), k.p[Centre].value = o.p[Centre].value, k.p[Centre].err = o.p[Centre].err;
                    k.p[Fwhm] = Param::tied(o.name, 1), k.p[Fwhm].value = o.p[Fwhm].value, k.p[Fwhm].err = o.p[Fwhm].err;
                    k.p[Mix] = Param::tied(o.name, 1), k.p[Mix].value = o.p[Mix].value, k.p[Mix].err = o.p[Mix].err;
                    Param &c = k.p[Area] = Param();
                    c.by = auger::Usual, c.byErr = auger::UsualErr;
                    if (naPeak.isEmpty()) c.known = na1s, c.knownErr = naErr;
                    else c.tie = naPeak, c.tieRegion = QStringLiteral("Na 1s");
                    knownArea(out.data[i], k, na1s, naErr);
                    c.value = std::min(c.value, 0.9 * o.p[Area].value), c.err = c.priorErr;
                    const double share = c.value / o.p[Area].value, var = c.err * c.err;
                    o.p[Area].value -= c.value, k.areaT = share * o.areaT, o.areaT -= k.areaT, k.backShift = NAN;
                    for (auto *cov : {&f->areaCov, &f->noiseCov}) {
                        if (cov->isEmpty()) continue;
                        const int n = int(cov->size());
                        for (auto &row : *cov) row << 0;
                        cov->append(QVector<double>(n + 1, 0.0));
                        (*cov)[n][n] = var, (*cov)[big][n] = (*cov)[n][big] = -var, (*cov)[big][big] += var;
                    }
                    if (ChoiceSpread &w = f->model.choice; !w.area.isEmpty()) {   // the new peak was in none of the models tried
                        for (auto *cov : {&w.area, &w.noise}) { for (auto &row : *cov) row << 0; cov->append(QVector<double>(cov->size() + 1, 0.0)); }
                        w.centre << 0, w.width << 0;
                    }
                    if (std::isfinite(o.p[Area].err)) o.p[Area].err = std::hypot(o.p[Area].err, c.err);
                    QVector<double> part = f->curves[big];
                    for (double &v : part) v *= share;
                    for (double &v : f->curves[big]) v *= 1 - share;
                    f->curves << part;
                    const double left = whole - k.areaT, most = 100 * auger::Most * na1s / left;
                    f->model.peaks << k;   // o and k are not used after this
                    ++na;
                    if (first) out.fits[i].notes << texts::augerPart(numbers(high), text(high), percent, 100 * auger::Most, 100 * (whole - left) / left, most, most > 1);
                } else {
                    for (int j : high) {
                        Peak &k = f->model.peaks[j];
                        const QString was = k.name;
                        k.line = QStringLiteral("Na KLL");
                        k.name = ++na > 1 ? k.line + QStringLiteral(" (%1)").arg(na) : k.line;
                        for (Peak &o : f->model.peaks) for (Param &q : o.p) if (q.tie == was) q.tie = k.name;
                    }
                    const double more = area - auger::Usual * na1s;
                    if (!first) {}
                    else if (!(na1s > 0)) out.fits[i].notes << texts::augerAlone(numbers(high), text(high), rest > 0 ? 100 * area / rest : NAN);
                    else if (more > auger::UsualErr * na1s && more > 0.05 * rest) out.fits[i].notes << texts::augerMore(numbers(high), text(high), percent, 100 * auger::Usual, rest > 0 ? 100 * more / rest : NAN);
                    else out.fits[i].notes << texts::auger(numbers(high), text(high), percent, 100 * auger::Usual);
                }
            }
            QStringList names;   // the two peaks of a doublet fitted as peaks of their own ("K 2p" and "K 2p 1/2"): one line, one total
            const auto one = [&](const QString &l) { return l.section(QLatin1Char(' '), 0, 1); };
            for (const Peak &k : f->model.peaks) names << (k.line != line ? k.line : foreignLine(line, k.p[Centre].value, elementsHere));
            const auto both = [&](const QString &l) {
                return doubletTable().contains(one(l)) && std::count_if(names.cbegin(), names.cend(), [&](const QString &x) { return x != l && one(x) == one(l); }) > 0;
            };
            for (Peak &k : f->model.peaks) {
                if (k.line != line) continue;
                const double be = k.p[Centre].value;
                const QString found = foreignLine(line, be, elementsHere), other = both(found) ? one(found) : found;
                if (other.isEmpty()) continue;
                const QString was = k.name;
                k.line = other;
                k.name = ++foreign > 1 ? other + QStringLiteral(" (%1)").arg(foreign) : other;
                for (Peak &o : f->model.peaks) for (Param &q : o.p) if (q.tie == was && q.tieRegion.isEmpty()) q.tie = k.name;
                if (first && other == found) out.fits[i].notes << texts::foreign(out.data[i].name, numberOf(*f, int(&k - f->model.peaks.constData())), be, other);
            }
            if (na + foreign) setTotal(f, line), spreadOrStop(out.data[i], f, stop);
        }
    }
    // the same in a model of the user's: "K 2p" and "K 2p 1/2" are one line
    for (Proposal &p : out.fits) for (Fit *f : {&p.fit, &p.other}) for (Peak &k : f->model.peaks) {
        const QString l = k.line.section(QLatin1Char(' '), 0, 1);
        if (l != k.line && doubletTable().contains(l) && std::any_of(f->model.peaks.cbegin(), f->model.peaks.cend(), [&](const Peak &o) { return o.line != k.line && o.line.section(QLatin1Char(' '), 0, 1) == l; })) k.line = l;
    }
    out.alone = out.fits, out.doubtful = under;
    // beside a fitted 3p line of another element: a peak above every known compound of this line may be structure of the 3p line, which its model does not have
    const ChargeRef ref = chargeRef(toSample(out));
    for (int i = 0; i < out.data.size(); ++i) {
        const QString line = base(out.data[i].name);
        double lo = INFINITY, hi = -INFINITY;
        for (const SpeciesRef &s : speciesLibrary())
            for (const SpeciesSite &t : s.sites) if (line == QLatin1String(t.line)) lo = std::min(lo, t.lo), hi = std::max(hi, t.hi);
        if (!(lo < hi)) lo = lineInfo(line).lo + 4, hi = lineInfo(line).hi - 4;   // no species in the library (W 4f)
        for (Fit *f : {&out.fits[i].fit, &out.fits[i].other}) {
            QStringList metals, sources;
            int big = -1, n = 0;
            auto &ps = f->model.peaks;
            for (const Peak &k : ps) if (k.line != line && std::any_of(std::begin(under3pTable), std::end(under3pTable), [&](const Under &u) { return line == QLatin1String(u.line) && u.name() == k.line; }) && !metals.contains(k.line)) metals << k.line, sources << (k.from.isEmpty() ? mainOf(k.line) : k.from);
            const QString metal = metals.join(QStringLiteral(" or "));
            for (int j = 0; j < ps.size(); ++j) if (ps[j].line == line && (big < 0 || ps[j].p[Area].value > ps[big].p[Area].value)) big = j;
            if (metal.isEmpty() || big < 0) continue;
            const double main = ps[big].p[Centre].value, whole = ps[big].p[Area].value;
            QStringList said;
            double left = 0, kept = 0;
            bool fresh = false;   // not left out before (a saved model)
            QVector<int> numbers;
            for (Peak &k : ps) {
                const bool before = k.line == notAssigned();
                if (k.byHand || (k.line != line && !before)) { kept += k.byHand && k.line == line ? k.p[Area].value : 0; continue; }   // the user says what it is
                const double be = k.p[Centre].value;
                // 1 eV for uneven charging (an assumption); without a C 1s reference the distance to the main peak must exceed that of any two compounds
                if (!(k.p[Area].value < whole) || !(be > main) || !(std::isfinite(ref.be) ? be - ref.shift > hi + 1 : be - main > hi - lo)) { kept += before ? 0 : k.p[Area].value; continue; }
                ++n;
                if (!before) {
                    const QString was = k.name;
                    k.line = notAssigned(), k.name = k.line, fresh = true;
                    for (int j = 2; std::any_of(ps.cbegin(), ps.cend(), [&](const Peak &g) { return &g != &k && g.name == k.name; }); ++j) k.name = k.line + QStringLiteral(" (%1)").arg(j);
                    for (Peak &o : ps) for (Param &q : o.p) if (q.tie == was) q.tie = k.name;
                }
                k.suggestion = texts::mayBe(metal);
                left += k.p[Area].value, said << fixed(be, 1), numbers << numberOf(*f, int(&k - ps.constData()));
            }
            if (!n) continue;
            if (fresh) setTotal(f, line), spreadOrStop(out.data[i], f, stop);
            if (f == &out.fits[i].fit) out.fits[i].notes.insert(std::min<qsizetype>(1, out.fits[i].notes.size()), texts::notAssigned(line, numbers, said.join(QStringLiteral(", ")), metal, 100 * left / kept, sources));
        }
    }
    if (const Ladder l = equalDistances(out); l.found)
        for (int i = 0; i < out.fits.size(); ++i) sayDistances(l, out.data[i].name, &out.fits[i]);
    // two models: another line may show which of them it is
    {
        QMap<int, QString> why;
        for (int i = 0; i < out.fits.size(); ++i) if (out.fits[i].undecided) if (const QString t = decides(out, i); !t.isEmpty()) why[i] = t;
        for (auto i = why.cbegin(); i != why.cend(); ++i) {
            Proposal &p = out.fits[i.key()];
            p.undecided = false, p.decided = true;
            if (p.other.model.peaks.size() > p.fit.model.peaks.size()) {
                std::swap(p.fit, p.other);
                p.notes.removeIf([](const Note &n) { return !n.peaks.isEmpty(); });   // about peaks of the model left
                marks(out.data[i.key()], &p, ownPeaks(p.fit, base(out.data[i.key()].name)), stop);   // and this one judged like any other
            }
            p.notes.prepend(texts::decided(out.data[i.key()].name, *i));
        }
        // a peak that only the larger model has, and that is below 3 sigma there, is no reason to report two models: the smaller one, with the most that peak can be
        for (int i = 0; i < out.fits.size(); ++i) {
            Proposal &p = out.fits[i];
            if (!p.undecided) continue;
            const bool two = p.fit.model.peaks.size() > p.other.model.peaks.size();
            Fit &big = two ? p.fit : p.other;
            const Fit &small = two ? p.other : p.fit;
            const QVector<int> more = onlyIn(big, small);
            for (int k : more) big.model.peaks[k].added = true;
            if (more.isEmpty() || big.misses() || small.misses() || std::any_of(more.cbegin(), more.cend(), [&](int k) { return !notDetected(big.model.peaks[k]); })) continue;
            if (two && models.contains(out.data[i].name)) continue;   // the user took the larger one
            p.undecided = false, p.decided = p.suffices = true;
            if (!two) continue;
            std::swap(p.fit, p.other);
            double chat = INFINITY;   // as in the choice of the model
            for (const Fit *f : {&p.fit, &p.other}) chat = std::min(chat, std::max(1.0, f->select / std::max(1, f->points - f->nfree)) * f->corr);
            modelSpreads(out.data[i], &p.fit, {p.other}, chat);   // that the larger one describes the data about as well counts in the ±
            p.notes.removeIf([](const Note &n) { return !n.peaks.isEmpty(); });
            marks(out.data[i], &p, ownPeaks(p.fit, base(out.data[i].name)), stop);
        }
    }
    // the other model is judged like the first one: which of them comes first in a saved file changes no name
    for (int i = 0; i < out.fits.size(); ++i) {
        Proposal &p = out.fits[i];
        if (!p.undecided || !p.other.ok) continue;
        Proposal q;
        q.fit = p.other;
        marks(out.data[i], &q, ownPeaks(q.fit, base(out.data[i].name)), stop);
        p.other = q.fit, p.otherNotes = q.notes;
    }
    setAmounts(&out, measuredElements(s));
    // suggestions, on the energy scale of the sample's C 1s
    const double shift = chargeRef(toSample(out)).shift;
    const QSet<QString> measured = measuredElements(s);
    // CF2 (290 to 292 eV) under the satellite: when F 1s was measured, unless its fit has nothing at the energies of C-F
    bool fluorocarbon = measured.contains(QStringLiteral("F"));
    for (int i = 0; i < out.fits.size(); ++i)
        if (base(out.data[i].name) == QLatin1String("F 1s") && out.fits[i].fit.ok)
            fluorocarbon = std::any_of(out.fits[i].fit.model.peaks.cbegin(), out.fits[i].fit.model.peaks.cend(), [&](const Peak &k) { return k.top - shift > 687 && k.top - shift < 690; });
    auto cf2Near = [&](const Peak &k) { return fluorocarbon && k.top - shift - k.topFwhm / 2 < 291.5 && k.top - shift + k.topFwhm / 2 > 290.5; };
    for (int i = 0; i < out.fits.size(); ++i) {
        Proposal &p = out.fits[i];
        auto named = [&](const Fit &f, const Peak &k) {
            if (k.line == QLatin1String("Cu 2p") && k.top - shift >= 939 && k.top - shift <= 945)   // the main peak decides: Cu₂O has a weak satellite here, too
                return std::any_of(f.model.peaks.cbegin(), f.model.peaks.cend(), [&](const Peak &g) { return g.line == k.line && !notDetected(g) && g.top - shift >= 933.2 && g.top - shift < 937; }) ? texts::cuSatellite() : texts::cuSatelliteAlone();
            const auto c = candidates(k.line, k.top - shift, measured);
            for (const Peak &g : f.model.peaks)   // the broad satellite is no species; CF2 may hide in it when F was measured
                if (g.sp2 && k.line == g.line && k.p[Centre].value > g.p[Centre].value + sp2::Satellite && k.p[Fwhm].value > Sp2SatelliteWidth)
                    return cf2Near(k) ? texts::mayContainCf2() : texts::sp2Satellite();
            if (!partly(f)) return likelyText(k.sp2 ? byShape(c, true) : c);
            const qsizetype i = &k - f.model.peaks.constData();
            return i >= 2 * partlyCharged(f.model) ? likelyText(c) : i % 2 ? likelyText(byShape(c, false)) : texts::drawnOut();
        };
        if (p.undecided) groups(&p.other, ownPeaks(p.other, base(out.data[i].name)));
        // of two that cannot be separated one is not detected when the other is; when neither is, only their sum says something
        const auto apart = [](const Fit &f, const Peak &k) { return !k.group || std::any_of(f.model.peaks.cbegin(), f.model.peaks.cend(), [&](const Peak &g) { return &g != &k && g.group == k.group && !notDetected(g); }); };
        const QVector<QPair<double, QString>> others = otherElements(i, &p);
        // the largest peak of a line that stands clear of the noise is there, however uncertain its area is with this background
        const auto largest = [](const Fit &f, const Peak &k) { return clearlySeen(f, k.line) && std::none_of(f.model.peaks.cbegin(), f.model.peaks.cend(), [&](const Peak &g) { return g.p[Area].value > k.p[Area].value; }); };
        for (Fit *f : {&p.fit, &p.other})
            for (Peak &k : f->model.peaks) {
                if (noArea(k) && k.line == base(out.data[i].name)) { k.suggestion = texts::notDetected(); continue; }
                if (notDetected(k) && k.line == base(out.data[i].name) && !largest(*f, k) && !under.contains(i) && !f->misses() && !partly(*f)) { k.suggestion = apart(*f, k) ? texts::notDetected() : texts::notSpecies(); continue; }
                if (k.copy) { k.suggestion = texts::copyMark(); continue; }
                k.suggestion = k.line == notAssigned() ? (k.suggestion.isEmpty() ? texts::otherLine() : k.suggestion) : k.line == QLatin1String("Na KLL") ? texts::augerMark() : k.line == tungsten ? texts::tungstenMark() : k.line != base(p.fit.model.region) ? texts::otherLine() : k.line == QLatin1String("C 1s") && std::abs(k.p[Centre].value - maybeK) < 0.3 ? texts::mayBe(potassium) : !otherAt(others, k).isNull() ? (otherAt(others, k).isEmpty() ? texts::notSpecies() : texts::mayBe(otherAt(others, k))) : under.contains(i) ? texts::mayBe(under[i]) : f->misses() ? texts::notDescribed() : p.totalOnly || k.merged ? texts::notSpecies() : named(*f, k);
            }
    }
    // what the other lines of the sample exclude leaves the list of names; all of them are judged before any is changed
    if (std::isfinite(chargeRef(toSample(out)).be)) {
        QVector<QPair<Peak *, QString>> now;
        for (int i = 0; i < out.fits.size(); ++i)
            for (Fit *f : {&out.fits[i].fit, &out.fits[i].other})
                for (Peak &k : f->model.peaks) {
                    if (k.line != base(out.data[i].name)) continue;
                    const auto c = candidates(k.line, k.top - shift, measured);
                    QStringList left;
                    bool all = true;
                    const QStringList names = k.suggestion.split(QStringLiteral(" or "));
                    for (const QString &n : names) {
                        const auto it = std::find_if(c.cbegin(), c.cend(), [&](const Candidate &x) { return siteName(x) == n; });
                        if (it != c.cend() && evidence(out, i, k, QString::fromUtf8(speciesLibrary()[it->species].name), shift) == Evidence::Excluded) all = false;
                        else left << n;
                    }
                    if (!all) now << qMakePair(&k, left.isEmpty() ? texts::noneAgrees() : left.join(QStringLiteral(" or ")));
                }
        for (const auto &[k, t] : now) k->suggestion = t;
    }
    // the same peak has the same name in both models: its energies differ by less than the energy scale is good for
    for (Proposal &p : out.fits) if (p.undecided) for (Peak &k : p.other.model.peaks) {
        const Peak *same = nullptr;
        for (const Peak &g : p.fit.model.peaks) if (g.line == k.line && std::abs(g.top - k.top) < 0.2 && (!same || std::abs(g.top - k.top) < std::abs(same->top - k.top))) same = &g;
        const auto known = [](const QString &t) { return std::any_of(speciesLibrary().cbegin(), speciesLibrary().cend(), [&](const SpeciesRef &r) { return t.startsWith(QString::fromUtf8(r.name)); }); };
        if (same && known(same->suggestion) && known(k.suggestion)) k.suggestion = same->suggestion;
    }
    for (int i = 0; i < out.fits.size(); ++i) {
        Proposal &whole = out.fits[i];
        if (!whole.fit.ok) continue;
        Notes general;   // what is said of no peak in particular holds for both models
        for (const Note &n : whole.notes) if (n.peaks.isEmpty()) general << n;
        const auto say = [&](const Fit &fit, Notes notes) {
        struct { const Fit &fit; Notes notes; } p{fit, notes};
        const QString line = base(p.fit.model.region.isEmpty() ? out.data[i].name : p.fit.model.region);
        QVector<int> not1, open, names;
        double most = 0, all = 0;   // most: the lines of other elements that lie at the same energies, whether their area is known or fitted freely
        QStringList other;
        for (const Peak &k : p.fit.model.peaks) {
            all += k.p[Area].value;
            if (k.line == line || std::none_of(std::begin(under3pTable), std::end(under3pTable), [&](const Under &u) { return line == QLatin1String(u.line) && u.name() == k.line; })) continue;
            most += k.p[Area].value;
            if (!other.contains(k.line)) other << k.line;
        }
        bool may = false;
        for (int j : byEnergy(p.fit)) {
            const Peak &k = p.fit.model.peaks[j];
            if (k.line != line) continue;
            if (k.suggestion == texts::mayContainCf2()) p.notes << texts::cf2(out.data[i].name, numberOf(p.fit, j));
            else if (k.suggestion.contains(QLatin1String(" or ")) && !k.copy) names << numberOf(p.fit, j);
            else if (k.group && !partly(p.fit)) continue;   // named in texts::together
            else if (k.suggestion == QLatin1String("?") && !lineInfo(line).metal) open << numberOf(p.fit, j);
            else if (k.suggestion == texts::notSpecies() || k.suggestion == texts::noneAgrees() || (under.contains(i) && k.suggestion == texts::mayBe(under[i]))) not1 << numberOf(p.fit, j), may = may || (under.contains(i) && k.suggestion == texts::mayBe(under[i]));
        }
        const bool said = std::any_of(p.notes.cbegin(), p.notes.cend(), [&](const Note &n) { return n.topic == Topic::Species && n.weight != Weight::Info && std::any_of(not1.cbegin(), not1.cend(), [&](int j) { return n.peaks.isEmpty() || n.peaks.contains(j); }); });
        QVector<double> at;
        const QVector<int> order = byEnergy(p.fit);
        for (int j : not1) at << p.fit.model.peaks[order[j - 1]].top;
        if (!not1.isEmpty() && !said) p.notes.prepend(texts::noSpecies(out.data[i].name, not1, at, may ? texts::Why::MayBe : other.isEmpty() ? texts::Why::Open : most > 0.5 * all ? texts::Why::Larger : texts::Why::Beside,
                                                                            may ? under[i] : other.join(QStringLiteral(" and ")), !std::isfinite(ref.be), not1.size() == ownCount(p.fit.model)));
        if (!names.isEmpty()) {
            QStringList open, lines;
            bool weighs = false;
            for (int j : names) {
                const QString &can = p.fit.model.peaks[order[j - 1]].suggestion;
                open << texts::written(can);
                weighs = weighs || p.fit.model.peaks[order[j - 1]].p[Area].value >= 0.1 * p.fit.total;
                for (const QString &l : wouldDecide(out, i, can)) if (!lines.contains(l)) lines << l;
            }
            p.notes << texts::severalNames(out.data[i].name, names, open, lines);
            p.notes.last().several = weighs;
        }
        if (!open.isEmpty()) p.notes << texts::unknown(out.data[i].name, open);
        return p.notes;
        };
        if (whole.undecided) {
            Notes its = general;
            for (const Note &n : whole.otherNotes) if (!n.peaks.isEmpty()) its << n;
            whole.otherNotes = say(whole.other, its);
        }
        whole.notes = say(whole.fit, whole.notes);
    }
    return out;
}
}  // namespace

Proposal propose(const Region &r, bool sodium, const QVector<Peak> &extra, const std::atomic_bool *stop) {
    try {
        return proposeOrStop(r, sodium, extra, stop);
    } catch (const Stopped &) {
        Proposal out;
        out.fit.stopped = true, out.fit.problem = texts::stopped(r.name);
        return out;
    }
}

Sample lineNames(Sample s) {
    QStringList names;
    for (const Region &r : s.regions) names << orbitalOf(r.name, r.name) + r.name.mid(base(r.name).size());
    for (int i = 0; i < names.size(); ++i) if (hasFactor(base(names[i])) && names.count(names[i]) == 1) s.regions[i].name = names[i];
    return s;
}
SampleFit fitSample(const Sample &s, const QMap<QString, Model> &models, bool own, const QString &only, const std::atomic_bool *stop, std::atomic_int *finished, const QMap<QString, Model> &others, const SampleFit *before, const QSet<QString> &edited) {
    try {
        const Sample named = lineNames(s);
        const auto name = [&](const QString &old) {
            for (int i = 0; i < s.regions.size(); ++i) if (s.regions[i].name == old) return named.regions[i].name;
            return old;
        };
        const auto renamed = [&](const QMap<QString, Model> &ms) {
            QMap<QString, Model> out;
            for (auto m = ms.cbegin(); m != ms.cend(); ++m) out[name(m.key())] = *m, out[name(m.key())].region = name(m->region);
            return out;
        };
        return sampleOrStop(named, renamed(models), own, name(only), stop, finished, renamed(others), before, edited);
    } catch (const Stopped &) {
        SampleFit out;
        out.sample = s.name, out.stopped = true;
        return out;
    }
}

void addChoice(const Region &r, const ChoiceSpread &c, Fit *f) {
    const int np = int(f->model.peaks.size());
    if (!f->ok || np == 0 || f->areaCov.size() != np || c.area.size() != np || !(std::abs(c.cps - sumOf(r)) <= 1e-6 * std::abs(c.cps))) return;
    if (f->noiseCov.isEmpty()) f->noiseCov = f->areaCov;
    for (int i = 0; i < np; ++i) {
        for (int j = 0; j < np; ++j) f->areaCov[i][j] += c.area[i][j], f->noiseCov[i][j] += c.noise[i][j];
        Param *p = f->model.peaks[i].p;
        if (std::isfinite(p[Area].err)) p[Area].err = std::sqrt(std::max(0.0, f->areaCov[i][i]));
        for (const auto &[q, v] : {std::pair(int(Centre), c.centre[i]), std::pair(int(Fwhm), c.width[i])}) if (std::isfinite(p[q].err)) p[q].err = std::sqrt(p[q].err * p[q].err + std::max(0.0, v));
    }
    f->model.choice = c;
    setTotal(f, base(r.name));
}

SampleFit otherModel(SampleFit f, int region) {
    const Ladder was = equalDistances(f);
    Proposal &p = f.fits[region];
    std::swap(p.fit, p.other), std::swap(p.notes, p.otherNotes), p.chosen = false;
    // the lines that take an area, a position or a width from this one, and those that rest on them
    QSet<QString> rest, from{f.data[region].name};
    for (bool more = true; more;) {
        more = false;
        for (int i = 0; i < f.data.size(); ++i) {
            const QString name = f.data[i].name;
            if (from.contains(name)) continue;
            bool rests = false;
            for (const Fit *g : {&f.fits[i].fit, &f.fits[i].other})
                for (const Peak &k : g->model.peaks) {
                    rests = rests || from.contains(sourceOf(k, name)) || (k.line == sodiumAuger && from.contains(QStringLiteral("Na 1s")));
                    for (const Param &c : k.p) rests = rests || from.contains(c.tieRegion);
                }
            if (rests && f.fits[i].fit.ok) rest << name, from << name, more = true;
        }
    }
    // with this model the lines may have other distances in common, or none: the remark and the names in all of them are judged again
    const Ladder now = equalDistances(f);
    if (was.found != now.found || (now.found && (was.sure != now.sure || was.hit != now.hit || fixed(was.mean, 1) != fixed(now.mean, 1)))) {
        for (const Ladder *l : {&was, &now})
            if (l->found) for (const QString &h : l->hit) if (h != f.data[region].name) rest << h;
        p.notes.removeIf([](const Note &n) { return n.distances; });
        sayDistances(now, f.data[region].name, &p);
    }
    if (!rest.isEmpty()) {   // they are fitted again as when the file with this choice is opened: every line from its model, the others keep their fit
        Sample s;
        s.name = f.sample, s.regions = f.data, s.survey = f.survey, s.surveyLabels = f.surveyLabels;
        QMap<QString, Model> models, others;
        for (int i = 0; i < f.data.size(); ++i) {
            const Proposal &q = f.fits[i];
            if (!q.fit.ok) continue;
            models[f.data[i].name] = modelFromJson(toJson(q.fit.model), nullptr);
            if (q.undecided || q.decided) others[f.data[i].name] = modelFromJson(toJson(q.other.model), nullptr);
        }
        SampleFit before = f;
        before.alone = f.fits;
        const SampleFit h = fitSample(s, models, false, QString(), nullptr, nullptr, others, &before, rest);
        for (int i = 0; i < h.fits.size() && i < f.fits.size(); ++i)
            if (rest.contains(f.data[i].name)) {
                const bool taken = f.fits[i].chosen;   // this line's own choice, not carried out yet
                f.fits[i] = h.fits[i], f.fits[i].chosen = taken && h.fits[i].undecided;
            }
    }
    setAmounts(&f, measuredElements(toSample(f)));   // of the other lines, too: 100 % are all lines together
    return f;
}

void amountsAgain(SampleFit *f) { setAmounts(f, measuredElements(toSample(*f))); }

Sample toSample(const SampleFit &f) {
    Sample s;
    s.name = f.sample, s.file = f.sample, s.survey = f.survey, s.surveyLabels = f.surveyLabels;
    for (int i = 0; i < f.data.size(); ++i) s.regions << toRegion(f.data[i], f.fits[i].fit, f.fits[i].doubt);
    return s;
}

Doublet doubletOf(const QString &line, const QString &region) {
    for (const Under &u : under3pTable) if (u.name() == line && base(region) == QLatin1String(u.line)) return u.split > 0 ? Doublet{u.split, 0.5} : Doublet{0, 0};
    return doubletTable().value(line, Doublet{0, 0});
}
QString areaSource(const SampleFit &f, int region, const QString &line) {
    for (const Under &u : under3pTable)
        if (u.name() == line && base(f.data[region].name) == QLatin1String(u.line))
            for (int i = 0; i < f.data.size(); ++i) if (f.data[i].name == u.from() && f.fits[i].fit.ok && f.fits[i].fit.total > 0) return u.from();
    return {};
}
void takeArea(Model *m, const QString &peak) {
    Peak *k = nullptr;
    for (Peak &p : m->peaks) if (p.name == peak) k = &p;
    if (!k) return;
    for (const Under &u : under3pTable) {
        if (u.name() != k->line || base(m->region) != QLatin1String(u.line)) continue;
        const double v = std::max(1e-9, k->p[Area].value);
        for (Peak &p : m->peaks) {
            if (p.line != k->line || &p == k) continue;
            p.p[Area] = Param::tied(k->name, p.p[Area].value / v), p.under = true, p.from.clear();
        }
        Param &a = k->p[Area] = Param::free(v, 0, std::numeric_limits<double>::infinity());
        a.known = v / ((u.low() + u.high()) / 2), a.knownErr = 0;   // the fit takes it from the other line
        a.by = (u.low() + u.high()) / 2, a.byErr = u.niobium() ? 0.02 : (u.high() - u.low()) / 2;
        k->under = true, k->from = u.from();
        return;
    }
}

QStringList linesAt(const Sample &s, const Region &r) {
    QStringList o{base(r.name)};
    if (o[0] == QLatin1String("C 1s")) o << potassium;
    if (o[0] == QLatin1String("O 1s")) o << sodiumAuger;
    const auto measured = [&](const QString &l) { return std::any_of(s.regions.cbegin(), s.regions.cend(), [&](const Region &g) { return base(g.name) == l; }); };
    for (const Under &u : under3pTable) if (o[0] == QLatin1String(u.line) && measured(u.from()) && !o.contains(u.name())) o << u.name();
    return o << notAssigned();
}

}  // namespace fit
}  // namespace xps
