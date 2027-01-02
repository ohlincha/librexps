#include "core/assess.h"
#include "core/checks.h"
#include "core/fit.h"
#include "core/species.h"

#include <QHash>
#include <QJsonArray>
#include <QScopedPointer>
#include <QRegularExpression>
#include <algorithm>
#include <functional>

namespace xps {
namespace {

using S = QString;
S f0(double v) { return fixed(v, 0); }
S f1(double v) { return fixed(v, 1); }
S join(const QStringList &w) { return w.size() < 2 ? w.join(S()) : w.mid(0, w.size() - 1).join(", ") + " and " + w.last(); }
S cap(const S &s) { return s.isEmpty() ? s : s.left(1).toUpper() + s.mid(1); }
S el0(const S &line) { return line.section(' ', 0, 0); }
S full(const Finding &f) { return f.what + "\nWhat to do: " + f.todo; }
S notEmpty(const S &a, const S &b) { return a.isEmpty() ? b : b.isEmpty() ? a : a + "\n\n" + b; }

// Lines of another element at the energies of this one, for the components of any fit (our own Fit page has more to go on: otherElements in fit_propose.cpp).
// lo-hi: energies of the stronger peak; split, ratio: its doublet; from-to: here one narrow component alone is suspicious (0: only as a doublet, or when the element is known to be there)
struct Rival { const char *line, *other; double lo, hi, split, ratio, from, to; const char *strong; double strongBe; };
const Rival rivals[] = {{"C 1s", "K 2p", 291.0, 294.6, 2.8, 0.5, 292.3, 294.6, "K 2s", 378}, {"C 1s", "Ru 3d", 279.3, 282.3, 4.2, 0.667, 279.3, 281.0, "Ru 3p", 461},
                        {"Co 2p", "Ba 3d", 778.5, 782.0, 0, 0, 0, 0, "Ba 4d", 90}, {"O 1s", "Sb 3d", 527.5, 532.0, 9.3, 0.667, 0, 0, "Sb 3p", 766},
                        {"Ti 2p", "Ru 3p", 460.6, 463.9, 22.1, 0.5, 0, 0, "Ru 3d", 280}, {"Al 2p", "Cu 3p", 74.0, 77.8, 2.2, 0.5, 75.9, 78.5, "Cu 2p", 933},
                        {"S 2p", "Se 3p", 160.0, 163.5, 5.8, 0.5, 0, 0, "Se 3d", 55}, {"S 2p", "Bi 4f", 156.5, 160.5, 5.3, 0.75, 156.5, 159.8, "Bi 4d", 440},
                        {"N 1s", "Mo 3p", 393.5, 399.5, 17.6, 0.5, 0, 0, "Mo 3d", 229}};
struct Band { const char *el, *line, *other; double b0, b1; };
constexpr double Apart = 1.5;   // a fitted 3p area this far outside the range its 2p line gives is wrong (an assumption: a thin layer on top changes the ratio)
const Band bands[] = {{"Fe", "Li 1s", "Fe 3p", 53, 56}, {"Mn", "Li 1s", "Mn 3p", 48, 50}, {"Co", "Li 1s", "Co 3p", 60, 61},
                      {"Ni", "Li 1s", "Ni 3p", 67, 71}, {"F", "Ni 2p", "F KLL", 830, 870}, {"Cu", "Al 2p", "Cu 3p", 75, 77},
                      {"Ni", "Mn 2p", "Ni LMM", 634, 650}, {"Ni", "Al 2p", "Ni 3p", 67, 71}, {"Ni", "Fe 2p", "Ni LMM", 703, 722},
                      {"Co", "Fe 2p", "Co LMM", 711, 715}};
// Ni LMM under Mn 2p relative to the whole Ni 2p, Al Kα: from published spectra of NiO and mixed Ni oxides (docs/rsf.md)
constexpr double LmmLow = 0.24, LmmHigh = 0.56;
// the Auger lines under Fe 2p have no ratio to report; they are at most about this part of the element's 2p (docs/rsf.md), and
// are not mentioned when even that is under 5 % of Fe 2p
constexpr double LmmFe = 0.25;
// 2p1/2 and 2p3/2 cross-sections (Scofield), an energy between the two peaks, and the distance below which only one was fitted:
// the two are 20, 17 and 15 eV apart, a satellite at most 13 eV from its peak. Not for a first line measured alone (aloneLines),
// which is completed by its factors and is in the at.% whole already
struct Halves { double low, high, middle, apart; };
const QMap<S, Halves> &halves() {
    static const QMap<S, Halves> m{{"Cu", {8.66, 16.73, 947, 15}}, {"Ni", {7.57, 14.61, 867, 15}}, {"Co", {6.54, 12.62, 787.5, 14}}};
    return m;
}
// the part of Ni 3p on one side of an energy: without and with its satellites. Peak 67.6 eV, 3.0 eV wide, 62 % of the area;
// satellites 70.4 eV, 5.3 eV wide (mixed oxide: R. T. Haasch, Surf. Sci. Spectra 26 (2019), docs/rsf.md)
QPair<double, double> ni3p(double cut, bool above) {
    auto side = [&](double c, double w) { return 0.5 * std::erfc((above ? cut - c : c - cut) / (w / 2.3548 * std::sqrt(2.0))); };
    const double main = 0.62 * side(67.6, 3.0);
    return {main, main + 0.38 * side(70.4, 5.3)};
}
// how the overlapping line is held in the fit
S withWhat(const S &other, const S &line) {
    const S el = el0(other);
    return other.endsWith("LMM") ? " with its shape from a " + el + " oxide without " + el0(line) : " with its area fixed from " + el + " 2p";
}
// main lines looked for in the survey: line, range of the (2p3/2, 3d5/2) peak, width of the whole line above it, and the
// elements whose Auger, core or energy-loss lines lie there too (then the signal alone does not prove the element)
struct Look { const char *line; double lo, hi, wide; const char *rivals; };
const Look looks[] = {{"Li 1s", 53, 58, 5, "Fe Mn Co Cu Al Mg Zr Ag"}, {"Al 2p", 72, 77, 5, "Cu Cr In Ta Pt"}, {"Si 2p", 98, 104, 5, "Co"},
    {"P 2p", 129, 136, 5, "Al Pb"}, {"S 2p", 161, 170, 6, "Bi Se"}, {"Cl 2p", 198, 201, 6, "P"}, {"Ca 2p", 346, 349, 9, "Mg"},
    {"N 1s", 396, 404, 5, "Cd Mo Ta"}, {"Ti 2p", 454, 460, 11, ""}, {"Mn 2p", 639, 643, 17, "Cu Ni"}, {"F 1s", 684, 690, 6, ""},
    {"Fe 2p", 706, 712, 23, "Cu Ni Co F"}, {"Co 2p", 778, 782, 22, "Fe Ni Ba"}, {"Ni 2p", 852, 857, 25, "F Mn La"},
    {"Cu 2p", 932, 936, 30, ""}, {"Zn 2p", 1021, 1024, 27, ""}, {"Na 1s", 1070, 1074, 6, ""},
    {"C 1s", 283, 286, 6, ""}, {"O 1s", 529, 533, 6, ""}};
// weak lines under a looked-for line whose size is known from the element's main line: strength relative to the main line, the least
// and the most of it inside the area taken, from, to and width of the main line. Energies: X-ray Data Booklet (LBNL), Table 1-1; strengths: Scofield, UCRL-51326 (1973), at 1.5 keV
// (docs/rsf.md)
struct Weak { const char *line, *el, *other; double s, f0, f1, m0, m1, mw; };
const Weak weakLines[] = {{"Li 1s", "Na", "Na 2s", 5634.0 / 113560, 0, 0.1, 1070, 1074, 6}, {"Li 1s", "Nb", "Nb 4s", 5389.0 / 108895, 0.05, 1, 202, 208, 6},
    {"Li 1s", "Ti", "Ti 3s", 6333.0 / 105106, 0.05, 1, 454, 460, 11}, {"Li 1s", "V", "V 3s", 7199.0 / 128481, 0, 0.1, 512, 518, 11},
    {"Li 1s", "Mo", "Mo 4s", 5907.0 / 126338, 0, 0.2, 226, 233, 7}, {"Al 2p", "W", "W 5s", 5151.0 / 129935, 0.5, 1, 31, 36.5, 5}};
// lowest charge of the elements in their compounds: what the anions must balance
int chargeOf(const S &el) {
    static const QMap<S, int> q{{"O", -2}, {"F", -1}, {"Cl", -1}, {"S", -2}, {"N", -3}, {"Na", 1}, {"K", 1}, {"Mg", 2}, {"Ca", 2}, {"Al", 3}, {"Ti", 3},
        {"V", 3}, {"Cr", 3}, {"Mn", 2}, {"Fe", 2}, {"Co", 2}, {"Ni", 2}, {"Cu", 1}, {"Zn", 2}, {"Zr", 4}, {"Nb", 4}, {"Mo", 4}, {"Cd", 2}, {"W", 4}, {"Bi", 3}};
    return q.value(el, 0);
}

S shortName(const S &name, const S &line, double centre) {
    static const QRegularExpression j("^\\d/\\d");
    const S n = name.startsWith(line) ? name.mid(line.size()).trimmed() : name;
    return !n.isEmpty() && !j.match(n).hasMatch() ? n : "the " + f1(centre) + " eV peak";   // '3/2 A' says too little
}

// the survey spectrum, on the energy scale of the measured lines, divided by the transmission
struct Survey {
    QVector<QPair<double, double>> p;
    double step = 1;
    Survey(const QVector<QPair<double, double>> &points, const QVector<Region> &regions, const QMap<S, QVector<Component>> &fit) : p(points) {
        std::sort(p.begin(), p.end());
        QVector<double> d;
        for (const Region &r : regions) {   // each line's strongest component against the survey's top near it
            const auto cs = fit.value(r.name);
            if (cs.isEmpty()) continue;
            const double c = std::max_element(cs.cbegin(), cs.cend(), [](const Component &a, const Component &b) { return a.height < b.height; })->centre;
            const QPair<double, double> *top = nullptr;
            for (const auto &q : p) if (std::abs(q.first - c) <= 6 && (!top || q.second > top->second)) top = &q;
            if (top) d << c - top->first;
        }
        std::sort(d.begin(), d.end());
        const double s = d.isEmpty() ? 0 : (d[(d.size() - 1) / 2] + d[d.size() / 2]) / 2;
        for (auto &q : p) q.first += s;
        step = (p.last().first - p.first().first) / (p.size() - 1);
    }
    QVector<double> cut(double lo, double hi) const {
        QVector<double> y;
        for (const auto &q : p) if (lo <= q.first && q.first <= hi) y << q.second;
        return y;
    }
    double noise(double lo, double hi) const {   // scatter of the points: median of the second differences, ±40 eV around
        const auto y = cut(lo - 40, hi + 40);
        QVector<double> d;
        for (int i = 1; i + 1 < y.size(); ++i) d << std::abs(y[i - 1] - 2 * y[i] + y[i + 1]);
        std::sort(d.begin(), d.end());
        return d.isEmpty() ? 0 : d[d.size() / 2] / (0.6745 * std::sqrt(6.0));
    }
    bool covers(double lo, double hi) const {   // the whole window, both background ends included: a part of it says nothing about the rest
        return !p.isEmpty() && p.first().first <= lo + step / 2 && p.last().first >= hi - step / 2;
    }
    static double net(const QVector<double> &y) {   // the sum above a Shirley background whose ends are the means of three points
        const int n = int(y.size());
        const double a = (y[0] + y[1] + y[2]) / 3, b = (y[n - 3] + y[n - 2] + y[n - 1]) / 3;
        QVector<double> bg(n), cum(n);
        for (int i = 0; i < n; ++i) bg[i] = a + (b - a) * i / (n - 1);
        for (int k = 0; b > a && k < 30; ++k) {
            double run = 0;
            for (int i = 0; i < n; ++i) run += std::max(0.0, y[i] - bg[i]), cum[i] = run;
            if (run <= 0) break;
            for (int i = 0; i < n; ++i) bg[i] = a + (b - a) * cum[i] / run;
        }
        double sum = 0;
        for (int i = 0; i < n; ++i) sum += y[i] - bg[i];
        return sum;
    }
    QPair<double, double> area(double lo, double hi) const {   // above a Shirley background, and its standard deviation (areaSigma)
        if (!covers(lo, hi)) return {0, 0};
        const auto y = cut(lo, hi);
        const int n = int(y.size());
        if (n < 8) return {0, 0};
        return {net(y) * step, areaSigma(lo, hi)};
    }
    // the standard deviation of that area with the noise of the background's ends: they are taken from the same points, so
    // each point's weight in the area is found by moving it (a straight background: -n/6 + 1 for the six end points)
    double areaSigma(double lo, double hi) const {
        if (!covers(lo, hi)) return 0;
        auto y = cut(lo, hi);
        const int n = int(y.size());
        const double s = noise(lo, hi);
        if (n < 8 || !(s > 0)) return 0;
        double var = 0;
        for (int i = 0; i < n; ++i) {
            const double y0 = y[i];
            y[i] = y0 + s;
            const double up = net(y);
            y[i] = y0 - s;
            const double down = net(y);
            y[i] = y0;
            var += std::pow((up - down) / (2 * s), 2);
        }
        return s * std::sqrt(var) * step;
    }
    double mean(double c, double h) const {
        const auto v = cut(c - h, c + h);
        double s = 0;
        for (double y : v) s += y;
        return v.isEmpty() ? NAN : s / v.size();
    }
    // (area above the level on the low-energy side, its noise)
    QPair<double, double> flat(double lo, double hi) const {
        const auto y = cut(lo, hi);
        if (y.size() < 4) return {0.0, 0.0};
        const double base = (y[0] + y[1] + y[2]) / 3;
        double sum = 0;
        for (double v : y) sum += v - base;
        return {sum * step, noise(lo, hi) * std::sqrt(double(y.size())) * step};
    }
    // energy of the highest point (mean of three): a peak outside the element's range is another element's
    double top(double lo, double hi) const {
        double best = -INFINITY, be = -1;
        for (int k = 1; k + 1 < p.size(); ++k)
            if (p[k].first >= lo && p[k].first <= hi) {
                const double v = p[k - 1].second + p[k].second + p[k + 1].second;
                if (v > best) best = v, be = p[k].first;
            }
        return be;
    }
    // the sharp rise on the low-energy side of a photoelectron peak, above the slope before it, when the signal falls
    // again behind the peak; broad Auger and energy-loss humps rise slowly and give nothing. 0: none
    double edge(double lo, double hi) const {
        double best = 0;
        const double s = noise(lo, hi);
        for (double b = lo - 4; b <= hi; b += 0.5) {
            const double q0 = mean(b - 6, 1.01), q1 = mean(b, 0.51), q2 = mean(b + 3.5, 1.01);
            if (std::isnan(q0) || std::isnan(q1) || std::isnan(q2) || !(q1 > 0)) continue;
            const double r = q2 - q1 - std::max(0.0, (q1 - q0) / 6 * 3.5);
            double back = INFINITY;
            for (double k : {8.0, 10.0, 12.0}) { const double v = mean(b + k, 1.01); if (!std::isnan(v)) back = std::min(back, v); }
            if (r > best && r > 8 * s && r > 0.03 * q1 && back < q2 - 0.25 * r) {
                const double t = top(b, b + 7);
                if (t >= lo - 1 && t <= hi + 1) best = r;
            }
        }
        return best;
    }
};

// the signal the fit leaves out: all of it relative to the fitted area, and what of it lies where another line falls
struct Gap { double own = 0, whole = 1, all = 0, here = 0, away = 0, beHere = NAN, beAway = NAN; };   // own: the fitted area (transmission taken out); away: the largest piece elsewhere
Gap gapOf(const Region &r, const QVector<Component> &comps, const Band &b) {
    Gap g;
    double own = 0, top = 0;
    for (const Component &c : comps) own += c.area, g.own += c.areaT;
    if (!(own > 0)) return g;
    for (const auto &l : r.lumps()) {
        const double a = l.area / own;
        g.all += a;
        if (b.b0 - 0.5 <= l.be && l.be <= b.b1 + 2) {   // chemistry and the 3p1/2 part put it higher, not lower
            g.here += a;
            if (a > top) top = a, g.beHere = l.be;
        } else if (a > g.away) g.away = a, g.beAway = l.be;
    }
    g.whole = 1 + g.all;
    return g;
}
QPair<int, int> tens(double lo, double hi) {   // a share as it is said: outward to whole tens of a percent
    return {int(std::floor(10 * std::min(lo, 1.0) + 1e-9)) * 10, int(std::ceil(10 * std::min(hi, 1.0) - 1e-9)) * 10};
}
S amountRange(double lo, double hi) {
    if (lo > hi) std::swap(lo, hi);
    auto f = [hi](double v) { return hi >= 9.95 ? f0(v) : f1(v); };
    return hi < 0.05 ? S("less than 0.1 at.%") : lo < 0.05 ? "up to " + f(hi) + " at.%" : f(lo) == f(hi) ? "about " + f(hi) + " at.%" : "about " + f(lo) + "–" + f(hi) + " at.%";
}
S percentRange(double lo, double hi) {
    const auto [a, b] = tens(lo, hi);
    if (a >= 90) return "most or all";
    if (a < 10) return b >= 100 ? S("up to all") : S("up to about %1 %").arg(b);
    return b >= 100 ? S("about %1 % or more").arg(a) : S("about %1–%2 %").arg(a).arg(b);
}
S scans(const QStringList &l) {   // "add an Fe 2p scan", "add Fe 2p and N 1s scans"
    if (l.size() > 1) return "add " + join(l) + " scans";
    return "add " + S(QString("AEFHILMNORSX").contains(l[0][0]) ? "an " : "a ") + l[0] + " scan";   // the symbol is read letter by letter
}
S sentence(const QStringList &steps) { return steps.isEmpty() ? S() : cap(steps.mid(0, 2).join(", then ")) + "."; }
S withTodo(const Answer &w) { return w.text + (w.todo.isEmpty() ? S() : " " + w.todo); }
S strip(const S &t) { S r = t.mid(8); if (r.endsWith(" too")) r.chop(4); return r; }   // "measure Fe 2p too" -> "Fe 2p"
}  // namespace

bool fitAbove(const Region &r) {   // where the fit lies above the data: farther than the noise explains (as reduced chi2, over 4)?
    double sum = 0;
    int n = 0;
    for (int i : r.fitted()) if (r.env[i] > r.spec[i]) sum += (r.env[i] - r.spec[i]) * (r.env[i] - r.spec[i]) / (r.sigma(i) * r.sigma(i)), ++n;
    return n >= 5 && sum / n > 4;
}

// the same estimate as for a weak signal
double lineNoise(const Sample &s, const QString &line) {
    double var = 0, area = 0;
    for (const Region &r : s.regions) {
        if (r.name != base(r.name)) continue;
        double own = 0;
        for (const Component &c : r.components()) if (orbitalOf(c.name, r.name) == line) own += c.area;
        if (!(own > 0)) continue;
        area += own;
        for (int i : r.fitted()) var += std::pow(r.sigma(i) * r.step, 2);
    }
    return area > 0 ? std::sqrt(var) / area : INFINITY;
}
static double lineEnergy(const Sample &s, const QString &line) {   // mean binding energy (eV), by area
    double sum = 0, area = 0;
    for (const Region &r : s.regions) {
        if (r.name != base(r.name)) continue;
        for (const Component &c : r.components()) if (orbitalOf(c.name, r.name) == line && c.area > 0) sum += c.area * c.centre, area += c.area;
    }
    return area > 0 ? sum / area : NAN;
}

// how an element was seen in the survey (outside the function: MSVC does not accept a local enum in a local struct)
namespace {
enum How { None, Seen, Maybe, Label };
struct Found { QString line; How how = None; QStringList rival; };
}

static S lineCounted(const QMap<S, double> &at, const S &el) {   // the line an element's at.% comes from
    for (auto it = at.cbegin(); it != at.cend(); ++it) if (el0(it.key()) == el) return it.key();
    return S();
}

static Assessment assessWith(const Sample &smp, const TableMatch &table, const QMap<S, S> &counted) {
    Assessment A;
    A.sample = smp.name;
    QVector<Mark> marks;
    QMap<S, TotalRow> rows;
    const QMap<S, double> whole = wholeRsf();   // the factors in use; the instrument's own for lines they lack
    const QSet<S> aloneSet = aloneLines(smp, whole);   // measured as their first line alone: that line's own factor (summary.h)
    const QMap<S, double> factors = sampleFactors(smp, whole);   // this sample's; `whole` where the signal is the whole doublet (survey, a completed area)
    auto mark = [&](const S &place, Level level, const S &line, const S &text, const S &details, const S &topic) -> Mark & {
        Mark m;
        m.place = place, m.level = level, m.line = line, m.text = text, m.details = details, m.topic = topic;
        marks << m;
        return marks.last();
    };
    QVector<Region> first;
    QMap<S, QVector<Component>> fit;
    QMap<S, const Region *> regs;
    QMap<S, QVector<const Region *>> byLine;   // every first scan of a line (regionLine): a scan named "Mn 2p 3/2" is Mn 2p's
    QSet<S> measured;
    for (const Region &r : smp.regions) {
        measured << el0(r.name);
        if (r.hasFit() && r.fitted().size() < 5) continue;
        if (r.name == base(r.name)) first << r;
        fit[r.name] = r.components();
        regs[r.name] = &r;
        if (r.name == base(r.name)) byLine[regionLine(r.name)] << &r;
        for (const Component &c : fit[r.name]) if (const S o = orbitalOf(c.name, r.name); S("spdf").contains(o.back())) measured << el0(o);   // Auger lines measure nothing
    }
    for (auto it = byLine.begin(); it != byLine.end(); ++it)   // the same whatever the order of the scans: the one named as the line first, then by name
        std::sort(it->begin(), it->end(), [&](const Region *a, const Region *b) { return std::pair(a->name != it.key(), a->name) < std::pair(b->name != it.key(), b->name); });
    // every scan of the line (withFit: with components) whose fitted points reach from b0 to b1, in that order (as scans_at in librexps_assess.py)
    auto scansAt = [&](const S &line, double b0, double b1, bool withFit = true) {
        QVector<const Region *> out;
        for (const Region *r : byLine.value(line)) {
            if (r->fitted().isEmpty() || (withFit && fit.value(r->name).isEmpty())) continue;
            double lo = INFINITY, hi = -INFINITY;
            for (int i : r->fitted()) lo = std::min(lo, r->be[i]), hi = std::max(hi, r->be[i]);
            if (!(b1 < lo || b0 > hi)) out << r;
        }
        return out;
    };
    QMap<S, QVector<Component>> fit1;   // first scans only (ladder test)
    for (const Region &r : first) fit1[r.name] = fit[r.name];
    const QMap<S, double> areas = lineAreas(smp), have = table.found ? tableAt(table.entry) : QMap<S, double>();
    QMap<S, double> at;
    double tot = 0;
    for (auto it = areas.cbegin(); it != areas.cend(); ++it) if (factors.contains(it.key()) && it.value() > 0 && isCounted(counted, it.key())) at[it.key()] = it.value() / factors[it.key()], tot += at[it.key()];
    QMap<S, double> alone;   // the second lines of an element: their at.% if they counted in place of the other
    for (auto it = areas.cbegin(); it != areas.cend(); ++it)
        if (it.value() > 0 && factors.contains(it.key()) && !isCounted(counted, it.key())) {
            const double v = it.value() / factors[it.key()];
            alone[it.key()] = 100 * v / (tot - at[counted[el0(it.key())]] + v);
        }
    for (double &v : at) v = 100 * v / tot;
    auto newRow = [&](const S &l) { TotalRow r; r.line = l, r.at = at.value(l, NAN), r.table = have.value(l, NAN), r.factor = factorNote(l, factors, aloneSet), r.rsf = factors.value(l, NAN); if (alone.contains(l)) r.alone = alone[l], r.counted = counted[el0(l)]; return r; };
    for (const S &l : areas.keys() + have.keys())
        if (!rows.contains(l) && (areas.value(l) > 0 || have.contains(l))) rows[l] = newRow(l), rows[l].text = "No problem found.";
    // the worst mark of a total is shown, the others go to its details
    bool repeat = false;   // the amounts come from first scans: a fault of a repeat stays on the repeat
    auto row = [&](const S &line, Level level, const S &text, const S &details, const S &topic, double effect = 0, const S &answer = S(), const S &todo = S()) {
        if (repeat) return;
        if (!rows.contains(line)) rows[line] = newRow(line), rows[line].at = NAN;
        TotalRow &r = rows[line];
        if (level > r.level) r.details = notEmpty(details, r.details), r.level = level, r.text = text, r.topic = topic, r.answer = answer, r.todo = todo;
        else r.details = notEmpty(r.details, details);
        r.effect = std::max(r.effect, std::floor(effect * 1e6 + 0.5) / 1e6);
    };
    QVector<Finding> found = smp.findings;   // a fixed order, the same in both engines
    std::sort(found.begin(), found.end(), [](const Finding &a, const Finding &b) {
        return a.level != b.level ? a.level < b.level : a.where != b.where ? a.where < b.where : a.topic != b.topic ? a.topic < b.topic : a.what < b.what; });
    const Ladder lad = ladderTest(fit1);
    const bool sure = lad.found && lad.sure;
    S ladFull;
    for (const Finding &f : found) if (ladFull.isEmpty() && f.topic == "charging" && f.what.contains("addering")) ladFull = full(f);

    // the survey: elements seen but not measured
    // only a survey over all the lines that matter clears a sample: from Li 1s to the end of Fe 2p
    double svLo = 1e9, svHi = -1e9;
    for (const auto &p : smp.survey) svLo = std::min(svLo, p.first), svHi = std::max(svHi, p.first);
    const bool sv = smp.survey.size() > 50 && svLo <= 49 && svHi >= 735;
    QScopedPointer<Survey> survey(sv ? new Survey(smp.survey, first, fit) : nullptr);
    QMap<S, Found> seen;
    QMap<S, double> edges, est;
    QMap<S, S> labelled;
    static const QRegularExpression labelRx("^[A-Z][a-z]?( traces\\b| \\d[spdf]\\b| [KLM]{3}\\b|$)");
    for (const S &l : smp.surveyLabels)
        for (const S &w0 : l.split(" + ")) {
            const S w = w0.trimmed(), el = el0(w.simplified());
            if (elements().contains(el) && labelRx.match(w).hasMatch() && !labelled.contains(el)) labelled[el] = l.trimmed();
        }
    // the rough amounts always from the same factors, so that the window and the report give the same value whatever the
    // factors in use (P 2p differs between the published and the instrument's table: 1.50 became "1" in one, "2" in the other)
    QMap<S, double> rough = whole;
    for (auto it = instrumentRsf().cbegin(); it != instrumentRsf().cend(); ++it) rough[it.key()] = it.value();
    double total = 0, share = 0, room = 0;
    QSet<S> crowded;
    if (sv) {
        auto add = [&](const Look &k) {
            if (areas.contains(k.line) && rough.contains(k.line) && isCounted(counted, k.line)) total += std::max(0.0, survey->area(k.lo - 4, k.hi + k.wide).first) / rough[k.line], share += at.value(k.line);
        };
        for (const Look &k : looks) add(k);
        if (share > 30) total *= 100 / share;   // the measured elements whose lines are not in the list
        for (auto it = at.cbegin(); it != at.cend(); ++it) room -= it.value() * chargeOf(el0(it.key()));   // anion charge the measured cations leave, per 100 atoms
        double unmeasured = 0;   // every element seen but not measured belongs to the whole
        for (const Look &k : looks) {
            const S l = k.line, el = el0(l);
            const double e = survey->edge(k.lo, k.hi);
            edges[el] = e;
            if (measured.contains(el)) continue;
            // a strong line of another element beside the peak (Nb 3d): the area is taken up to it
            auto a = survey->area(k.lo - 4, l == "Cl 2p" && measured.contains("Nb") ? 203.5 : k.hi + k.wide);
            double under0 = 0, under1 = 0;   // what weak lines of other elements give here
            QStringList weak;
            for (const Weak &w : weakLines) {
                if (l != QLatin1String(w.line) || !(measured.contains(w.el) || labelled.contains(w.el) || survey->edge(w.m0, w.m1) > 0)) continue;
                const double am = w.s * std::max(0.0, survey->area(w.m0 - 4, w.m1 + w.mw).first);
                under0 += w.f0 * am, under1 += w.f1 * am * std::pow((1486.6 - k.lo) / (1486.6 - w.m0), 0.75);
                weak << w.el;
            }
            if (!weak.isEmpty()) a = survey->flat(k.lo - 4, k.hi);   // their peaks lie on the high-energy side: no background can be taken there
            QStringList rival;
            for (const S &r : S(k.rivals).split(' ', Qt::SkipEmptyParts)) if (measured.contains(r) || labelled.contains(r)) rival << r;
            bool clear = a.first > 5 * a.second && (e > 0 || labelled.contains(el));
            if (clear && !weak.isEmpty() && a.first - under0 <= 5 * a.second) clear = false;   // the other elements' lines explain the peak
            const bool unsure = clear && !weak.isEmpty() && a.first - under1 <= std::max(5 * a.second, 0.3 * a.first);
            if (clear) a.first = std::max(0.0, a.first - (under0 + under1) / 2);
            if (clear && !labelled.contains(el) && !rival.isEmpty()) {
                // the rivals explain it; it matters only where it could hide under Li 1s
                // or Ni LMM under Mn 2p
                if (((el != "Fe" && el != "Mn" && el != "Co") || !areas.contains("Li 1s")) && (el != "Ni" || !areas.contains("Mn 2p"))) continue;
                seen[el] = Found{l, Maybe, rival};
            } else if (clear) {
                const double v = total > 0 && rough.contains(l) ? a.first / rough[l] / total * 100 : 0.0;   // atoms per 100 measured
                if (el == "Li" && v > 20 && v > 2 * std::max(0.0, room)) crowded << el;   // so much Li has no anions
                QStringList all = rival;
                for (const S &w : weak) if (!all.contains(w)) all << w;
                seen[el] = Found{l, labelled.value(el).contains('?') || unsure || crowded.contains(el) ? Maybe : Seen, all};
            }
            else if (labelled.contains(el)) seen[el] = Found{l, Label, rival};
            if (clear && total > 0 && rough.contains(l) && a.first > 0 && !crowded.contains(el)) est[el] = a.first / rough[l], unmeasured += est[el];
        }
        for (double &v : est) v = 100 * v / (total + unmeasured);
    }
    for (const S &el : labelled.keys())
        if (!measured.contains(el) && !seen.contains(el)) {
            S line = el;
            for (const Look &k : looks) if (el0(k.line) == el) line = k.line;
            seen[el] = Found{line, Label, {}};
        }

    // lines of one element under another's
    QStringList unknownOverlap;
    QSet<S> present = measured, causesMissing, none;   // none: scanned, nothing found
    for (const Finding &f : found) if (f.topic == "detection") none << el0(f.where);
    for (const Region &r : smp.regions) for (const Component &c : fit.value(r.name)) none.remove(el0(orbitalOf(c.name, r.name)));
    present.subtract(none);
    struct Taken { S el, other, main, line; double s[2], t[2], whole, times; bool counts; };
    QVector<Taken> taken;   // the shares of the line's signal at the two ends, the 3p signal per atom relative to the line's at each, and the line's whole signal relative to the fitted
    QMap<S, QVector<QPair<Band, double>>> under;   // line -> the other lines in it and their largest areas: signal missing there is explained by it
    for (const S &el : labelled.keys()) present << el;
    for (auto it = seen.cbegin(); it != seen.cend(); ++it) if (it.value().how != Label) present << it.key();
    for (const S &el : {S("Ni"), S("Co")})   // a scan of its 2p in which the fit found only other lines (F KLL)
        if (!fit.value(el + " 2p").isEmpty() && !(areas.value(el + " 2p") > 0) && !labelled.contains(el) && !seen.contains(el)) present.remove(el);
    const S rays = xrays(smp.regions);
    const S raysSaid = rays == "Al" ? S() : S("Place for Al Kα X-rays. X-ray source not given in the file. ");
    auto look = [](const S &l) { return *std::find_if(std::begin(looks), std::end(looks), [&](const Look &q) { return l == QLatin1String(q.line); }); };
    bool niOpen = areas.value("Ni 2p") > 0 && present.contains("Ni") && present.contains("F") && rays != "Mg" && rays != "other";   // part of Ni 2p may be F KLL: no corrected at.% for any element
    if (niOpen && byLine.contains("Ni 2p")) {   // unless the scan at its energies has a component for it, or no scan reaches them; a scan elsewhere says nothing
        const Band *fk = std::find_if(std::begin(bands), std::end(bands), [](const Band &b) { return S(b.other) == "F KLL" && S(b.line) == "Ni 2p"; });
        bool open = false;   // open while one scan reaching them has no component for it
        if (fk != std::end(bands))
            for (const Region *q : scansAt("Ni 2p", fk->b0, fk->b1, false)) {
                bool here = !q->other("F KLL");
                for (const Component &c : fit.value(q->name)) here &= orbitalOf(c.name, q->name) != "F KLL";
                open |= here;
            }
        niOpen = open;
    }
    QSet<S> doubted;   // lines of which that has been said
    for (const Band &b : bands) {
        const S el = b.el, line = b.line, other = b.other, main = el + " 2p";
        // every scan of the line that reaches the band, whatever their order: the first in which the fit has no component
        // for it (or has it in its own background) is looked at; none such: nothing to say
        const Region *r = nullptr;
        for (const Region *q : scansAt(line, b.b0, b.b1 + (other == "Ni 3p" && line == "Al 2p" ? 2 : 0))) {
            bool fitted = false;   // the fit has a component for it
            for (const Component &c : fit[q->name]) fitted |= orbitalOf(c.name, line) == other;
            if (!fitted || q->other(other)) { r = q; break; }
        }
        if (!r || !present.contains(el)) continue;
        const QVector<Component> comps = fit[r->name];
        const Region::Other *own = r->other(other);   // our own fit: this line was fitted and is in the background
        const bool lmm = other.endsWith("LMM");
        if ((lmm || other.endsWith("KLL")) && (rays == "Mg" || rays == "other")) continue;   // the Auger line lies elsewhere
        const Found sf = seen.value(el);
        const bool hasMain = areas.value(main) > 0, known = sigmas().contains(el) && !(lmm && line != "Mn 2p");   // known: its share can be calculated from 2p
        bool half = false;
        double full = areas.value(main), times = 1;
        const bool firstOnly = hasMain && aloneSet.contains(main) && factors.contains(main);   // only its first line measured (the rule of the factors)
        if (firstOnly) {   // completed to both by the factors; its at.% is whole already
            half = true, times = completion(main, whole), full *= times;
        } else if (halves().contains(el) && hasMain) {   // a scan or fit of one peak of the doublet only: the other from the cross-sections (as in 0.3.5)
            const Halves h = halves()[el];
            double a = INFINITY, z = -INFINITY;
            for (const Region &q : first) for (const Component &c : fit.value(q.name)) if (orbitalOf(c.name, q.name) == main && c.area > 0) a = std::min(a, c.centre), z = std::max(z, c.centre);
            half = z - a < h.apart;
            if (half) times = (h.low + h.high) / (a < h.middle ? h.high : h.low), full *= times;
        }
        if (own && r->doubt && !doubted.contains(line) && areas.value(line) > 0) {   // said once for all of them
            doubted << line;
            QStringList who;
            for (const Band &q : bands) if (S(q.line) == line && r->other(q.other)) who << q.other;   // those that lie under this line, in one order
            const S text = join(who) + " alone " + (who.size() > 1 ? "fit" : "fits") + " the signal about as well. There may be no " + el0(line) + ".", details = text + "\nWhat to do: Do not report " + el0(line) + " from this line.";
            Mark &m = mark("band", Level::Check, line, text, details, "overlap");
            m.element = el, m.from = b.b0, m.to = b.b1, m.other = other, m.todo = "Do not report " + el0(line) + " from this line.";
            row(line, Level::Check, "Check: " + text, details, "overlap", at.value(line), text, "leave out " + el0(line));
        }
        if (own && (!known || !(areas.value(line) > 0))) continue;   // nothing to compare
        if (lmm && !known) {
            const Look m = look(main), l = look(line);
            if (hasMain ? LmmFe * full < 0.05 * areas.value(line)
                        : sv && LmmFe * survey->area(m.lo - 4, m.hi + m.wide).first < 0.05 * survey->area(l.lo - 4, l.hi + l.wide).first) continue;
        }
        const bool al = line == "Al 2p" || line == "Mn 2p";   // here the other line lies beside the peak, where a fit leaves it out
        const bool far = other == "Ni 3p";   // beside the line, not under it: only its tail counts
        Band place = b;   // where signal missing from the fit can be this line
        if (far) place.b1 -= 1.5;
        Gap gap = al || far ? gapOf(*r, comps, place) : Gap();
        if (other == "Cu 3p" && present.contains("Ni")) gap.whole -= gapOf(*r, comps, Band{"Ni", "Al 2p", "Ni 3p", 67, 69.5}).here;   // that is Ni 3p, not Al
        QPair<double, double> fraction{1, 1};
        if (far) {
            gap.whole -= gap.here;   // Ni 3p left out of the fit does no harm
            double a = INFINITY, z = -INFINITY;
            for (const Component &c : comps) if (orbitalOf(c.name, line) == line && c.area > 0) a = std::min(a, c.centre), z = std::max(z, c.centre);
            if (std::isfinite(a)) fraction = al ? ni3p(a - 1, true) : ni3p(z + 1, false);
        }
        bool share = false, soft = false;
        double s0 = 0, s1 = 0, r0 = 0, r1 = 0;
        if (el == "Ni" && niOpen) soft = true;
        double done = 0;   // what of it the fit has
        if (own) {
            const double err = std::isfinite(own->err) ? std::min(2 * own->err, own->areaT) : 0;
            const Sigma g = sigmas().value(el);
            const double q0 = lmm ? LmmLow : g.low(), q1 = lmm ? LmmHigh : g.high();
            if (!hasMain || (own->areaT + err >= q0 * full / Apart && own->areaT - err <= (far ? 3 : Apart) * q1 * full)) continue;   // as the 2p line says (Ni 3p up to 3 times, see below), or nothing to compare
            if (own->areaT > q1 * full) {   // too much: signal of this line may be counted there
                const S text = other + " in the fit is larger than " + main + " allows. Part of it may be " + el0(line) + ".", todo = "fit " + other + " in " + line + withWhat(other, line);
                const S details = text + "\nWhat to do: " + cap(todo) + ".";
                Mark &m = mark("band", Level::Check, line, text, details, "overlap");
                m.element = el, m.from = b.b0, m.to = b.b1, m.other = other, m.basis = "Estimated from the measured " + main + ".", m.todo = cap(todo) + ".";
                row(line, Level::Check, "Check: " + text, details, "overlap", at.value(line) * std::min(1.0, (own->areaT - q1 * full) / areas[line]), text, todo);
                continue;
            }
            done = own->areaT;   // too little: the rest may be in this line
        }
        S how;
        if (known && areas.value(line) > 0) {
            const Sigma g = sigmas()[el];
            r0 = g.low(), r1 = g.high();
            if (lmm) r0 = LmmLow, r1 = LmmHigh;
            if (hasMain) share = true, s0 = std::max(0.0, r0 * full - done) / (areas[line] * gap.whole), s1 = (r1 * full - done) / (areas[line] * gap.whole), how = "the measured " + main + (half ? " (one peak of the doublet, completed to both)" : "");
            else if (sv && (sf.how == Seen || sf.how == Maybe)) {
                const Look k = look(main);
                const double a = survey->area(k.lo - 4, k.hi + k.wide).first;
                const auto own = lmm ? survey->area(630, 661) : al ? survey->area(far ? 71 : 68, 82) : survey->area(48, 62);
                if (own.first > 5 * own.second && a > 0) {
                    const double surePart = sf.how == Maybe ? 0 : edges[el] * 1.06 * 2.5 * 1.5;
                    share = true, s0 = r0 * std::min(a, surePart) / own.first, s1 = r1 * a / own.first, how = main + " in the survey";
                }
            }
        }
        if (far) {   // signal left out of the fit below 71.5 eV is Ni 3p, up to 3 times the upper value: a layer on top weakens Ni 2p more
            if (share && (hasMain || sf.how == Seen)) under[line] << qMakePair(place, 3 * s1 * areas[line] * gap.whole + 2 * done);   // docs/rsf.md; less what the fit has
            if (fraction.second < 0.02) continue;   // the line's own peaks are too far from it
        }
        if (share && (far || soft)) s0 = soft ? 0 : s0 * fraction.first, s1 *= fraction.second;
        S rng, size, details, basis;
        Level level;
        const S where = other + " lies at " + f0(b.b0) + "–" + f0(b.b1) + " eV. ";
        const S shape = el0(line) == "Li" && other.endsWith("3p") ? " The Li value also depends on the assumed shape of " + other + "." : S();
        if (share) {
            rng = percentRange(s0, s1);
            const double scale = (firstOnly ? factors[main] * times : whole[main]) / factors[line];   // `full` is the whole doublet's area
            const auto e = tens(s0, s1);
            if (!soft && (!far || hasMain))   // with F KLL in Ni 2p the amount of Ni is open too; the tail of Ni 3p alone says little about it
                taken << Taken{el, other, main, line, {e.first >= 10 ? e.first / 100.0 : 0.0, e.second >= 10 ? e.second / 100.0 : 0.0}, {r0 * scale * fraction.first, r1 * scale * fraction.second}, gap.whole, el == "Ni" && !firstOnly ? times : 1, s1 > 0.05};   // a 2p3/2 measured alone is in the at.% whole already (its own factor)
            // where, how much and, of the reasons to doubt the numbers, the first
            details = where + cap(rng) + " of the " + line + " signal may be " + el + ", estimated from " + how + " (" + other + " is " + f0(100 * r0) + "–" + f0(100 * r1) + " % as strong as " + main + "). "
                + (!sf.rival.isEmpty() ? "Lines of " + join(sf.rival) + " lie under " + main + " in the survey: highest value too high."
                   : soft ? S("Ni 2p may contain F KLL: share possibly lower.")
                   : own ? other + " in the fit is smaller than " + main + " gives."
                   : lmm && !raysSaid.isEmpty() ? S("Place for Al Kα X-rays; source not given in the file.")
                   : gap.here > 0 && s1 > 0.05 ? "Unfitted signal near " + f1(gap.beHere) + " eV can be " + other + "."
                   : far ? S("Only the ") + (al ? "high" : "low") + "-energy side of " + other + " reaches " + line + "."
                   : S("A thin layer on top raises the share."))
                + "\nWhat to do: " + (hasMain ? S("Fit ") : "Measure " + main + ", then fit ") + other + " in " + line + withWhat(other, line) + "." + shape;
            basis = "Estimated from " + how + "." + (soft ? S(" Ni 2p may contain F KLL: share possibly lower.") : S()) + (sf.rival.isEmpty() ? S() : " Lines of " + join(sf.rival) + " lie under " + main + " there too: highest value too high.");
            level = s1 > 0.25 ? Level::No : s1 > 0.05 ? Level::Check : Level::Ok;
            if (level == Level::No && sf.how == Maybe) level = Level::Check;
            if (al && !far && level != Level::Ok && (hasMain || sf.how == Seen)) under[line] << qMakePair(place, s1 * areas[line] * gap.whole);
            size = rng + " of the " + line + " signal may be " + el;
        } else {
            level = other == "Fe 3p" ? Level::No : Level::Check;
            size = "an unknown share of the " + line + " signal may be " + el;
            details = where + "Share of the " + line + " signal unknown" + (known ? ": no usable " + main + " signal" : lmm ? ": no ratio to another line of " + el + " is known" : ": not calculable from another line of " + el)
                + "." + (lmm && !raysSaid.isEmpty() ? " " + raysSaid.trimmed() : S())
                + "\nWhat to do: " + (known ? "Measure " + main + ", then fit " : S("Fit ")) + other + " in " + line + (lmm ? withWhat(other, line) : S()) + ".";
            basis = known ? "Unknown: no usable " + main + " signal." : lmm ? "Unknown: no ratio to another line of " + el + " is known." : "Unknown: not calculable from another line of " + el + ".";
            unknownOverlap << "how much of " + line + " is " + other;
        }
        if (level == Level::Ok) { row(line, level, S(), details, "overlap"); continue; }
        Mark &m = mark("band", level, line, other + " falls here: " + (rng.isEmpty() ? S("its share is unknown.") : rng + " of the signal."), details, "overlap");
        m.element = el, m.from = b.b0, m.to = b.b1, m.other = other, m.share = rng, m.basis = basis;
        m.todo = (hasMain || !known ? S("Fit ") : "Measure " + main + ", then fit ") + other + " in " + line + (known || lmm ? withWhat(other, line) : S()) + "." + shape;
        for (const Component &c : comps)
            if (b.b0 - 0.5 <= c.centre && c.centre <= b.b1 + 0.5) {
                Mark &k = mark("component", level, line, el0(line) + ", " + el + " or both.", details, "overlap");
                k.component = c.name, k.element = el;
            }
        row(line, level, (level == Level::No ? "Do not use: " : "Check: ") + size + ".", details, "overlap", at.value(line) * (share ? std::min(1.0, s1) : 0.5),
            el + " " + (measured.contains(el) ? "is" : sf.how == Maybe || sf.how == Label ? "may be" : "is probably") + " present and overlaps " + line + ": " + size + ".",
            !hasMain && known ? "measure " + main + " too" : "fit " + other + " in " + line + (al || lmm ? withWhat(other, line) : S()));
        if (!measured.contains(el)) causesMissing << el;
    }
    // the composition with the overlapping 3p lines taken out of Li 1s and Al 2p, at the two ends of the shares: each end adds to 100
    QMap<S, QPair<double, double>> ends;
    taken.removeIf([&](const Taken &q) { return niOpen || !q.counts || !(at.value(q.line) > 0); });
    QVector<OverlapTerm> terms;
    for (const Taken &q : taken) {
        bool there = areas.value(q.main) > 0;   // or counted from another of its lines
        for (auto it = at.cbegin(); it != at.cend(); ++it) there |= el0(it.key()) == q.el;
        terms << OverlapTerm{q.line, q.main, {q.s[0], q.s[1]}, {q.t[0], q.t[1]}, q.whole, areas.value(q.main) > 0 ? q.times : 1, there};
    }
    auto compose = [&](const S &only) { return overlapEnds(at, terms, only); };
    if (!taken.isEmpty()) ends = compose(S());
    A.corrected = ends;
    const auto shares = overlapShares(terms);
    for (int i = 0; i < taken.size(); ++i) {
        const Taken &q = taken[i];
        A.correctedFor << Assessment::Overlap{q.other, shares[i].first, shares[i].second, q.t[0], q.t[1], q.whole};
    }
    for (const S &line : {S("Al 2p"), S("Mn 2p")}) {
        QStringList others;
        for (const Taken &q : taken) if (q.line == line) others << q.other;
        if (others.isEmpty()) continue;
        const auto range = compose(line)[line];
        const S left = "Without " + join(others) + ", " + el0(line) + " is " + amountRange(range.first, range.second) + " (all other signal counted as " + el0(line) + ").", todo = "\nWhat to do: ";
        for (Mark &m : marks)
            if (m.line == line && m.topic == "overlap") {
                m.details.replace(todo, " " + left + todo);
                if (m.place == "band") m.basis += " " + left;
            }
        if (rows.contains(line)) rows[line].details.replace(todo, " " + left + todo);   // only the overlap's text is there yet
    }
    for (auto it = seen.cbegin(); it != seen.cend(); ++it) {
        const S el = it.key(), l = it.value().line;
        const How how = it.value().how;
        const QStringList rival = it.value().rival;
        const bool hasE = est.contains(el);
        const double e = est.value(el);
        S enough;   // the amount from the same estimate as the share of the overlapped line, both ends in the corrected composition
        if (ends.contains(l))
            for (const Mark &m : marks) if (m.place == "band" && m.element == el && !m.share.isEmpty()) { enough = " Enough to explain " + (m.share.startsWith("about ") ? m.share.mid(6) : m.share) + " of the " + m.line + " signal."; break; }
        const S amount = ends.contains(l) ? amountRange(ends[l].first, ends[l].second) : !hasE ? S() : e < 1 ? S("less than 1 at.%") : "roughly " + (e < 10 ? f0(e) : f0(10 * std::floor(e / 10 + 0.5))) + " at.%";
        const S words = how == Seen ? el + " seen in the survey, not measured." : how == Maybe
            ? el + " may be in the survey" + (rival.isEmpty() ? S(".") : ". Lines of " + join(rival) + " lie there too.") : el + " labelled in the survey, signal not clear.";
        const S details = words + (labelled.contains(el) ? " Label: \"" + labelled[el] + "\"." : S())
            + (hasE ? " Estimated amount: " + amount + " from the survey, uncertain by a factor of two or more." + enough : crowded.contains(el) ? S(" Peak too large for the other elements found. Part of it may not be Li.") : S(" The amount is unknown."))
            + (!rival.isEmpty() && how == Seen ? " Lines of " + join(rival) + " lie there too: possibly less." : S())
            + (el == "Li" ? " Li signal is weak: a small peak can be much Li." : "") + "\nWhat to do: Measure " + l + ".";
        const bool big = hasE ? e >= 2 : !labelled.value(el).contains("trace");
        Mark &m = mark("survey", Level::Check, l, words, details, causesMissing.contains(el) ? "overlap" : "survey");
        m.element = el;
        for (const Look &k : looks) if (l == QLatin1String(k.line)) m.from = k.lo, m.to = k.hi;   // where to look in the survey
        const S tail = amount.isEmpty() ? S() : ", " + amount;
        row(l, Level::Check, how == Seen ? "Not measured: seen in the survey" + tail + "." + enough : how == Maybe ? "Not measured: may be in the survey" + tail + "." + enough
                : S("Not measured: labelled in the survey, signal not clear."), details, "survey",
            how == Maybe && !labelled.contains(el) ? 0 : !big ? 0 : hasE ? e : 1,
            big ? el + " was not measured but " + (how == Seen ? "is seen" : how == Maybe ? "may be" : "is labelled") + " in the survey" + (hasE ? " (" + amount + ")" : S()) + "." : S(),
            "measure " + l + " too");
    }

    // findings -> effect on amounts (rows) and species (line marks)
    struct Q { int rank; Level level; S text, details, topic, phrase; };
    QMap<S, QVector<Q>> lines;
    const QStringList hit = sure ? lad.hit : QStringList();
    QStringList extra;
    QVector<QPair<int, S>> refit;
    const Level C = Level::Check, N = Level::No;
    static const QRegularExpression atRx("\\(at (-?[\\d.]+) eV"), edgeRx("^Component (.*) peaks at the edge"), errRx("±(\\d+) %"),
        lineRx("([A-Z][a-z]? \\d[spdf])(?: \\d/\\d)?$"), quantRx("([A-Z][a-z]? \\d[spdf])(?: table|: against)");
    for (const Finding &f : found) {
        repeat = base(f.where) != f.where || (fit.contains(f.where) && !fit1.contains(f.where));
        const S t = f.topic, line = f.where, orb = base(f.where), d = full(f);
        const auto comps = fit.value(line);
        const double net = at.value(orb);
        if (t == "unfitted") {
            if (f.what.startsWith("Not fitted, but")) {
                double e = 2, whole = 0;   // the size of the peak as this element, in the amounts of the others
                for (auto it = areas.cbegin(); it != areas.cend(); ++it) if (factors.contains(it.key()) && it.value() > 0 && isCounted(counted, it.key())) whole += it.value() / factors[it.key()];
                const Region *r = nullptr;
                for (const Region &q : smp.regions) if (!r && q.name == f.where) r = &q;
                const bool known = r && factors.contains(orb) && whole > 0;
                if (known) {
                    double a = 0, sum = 0;
                    int n = 0;
                    for (const auto &l : r->lumps()) a += l.area;
                    for (double v : r->trans) if (v > 0) sum += v, ++n;
                    a = a / (n ? sum / n : 1.0) / factors[orb];
                    e = 100 * a / (whole + a);
                }
                S other;   // the element is counted from another line, so nothing is missing from the amounts
                for (auto it = at.cbegin(); known && it != at.cend(); ++it) if (it.key() != orb && el0(it.key()) == el0(orb)) other = it.key();
                if (!other.isEmpty()) row(orb, C, "Check: clear peak not fitted. " + el0(orb) + " is counted from " + other + ".", d, t);
                else row(orb, C, S("Not in the percentages: clear peak not fitted") + (known && e < 1 ? ", less than 1 at.%." : "."), d, t, e, orb + " holds a clear peak, not fitted.", "fit " + orb);
                lines[line] << Q{2, C, "Clear peak not fitted.", d, t, "a peak was not fitted in {}"};
                refit << qMakePair(0, f.where);
                continue;
            }
            double p = f.what.section(" %", 0, 0).toDouble();
            S be = atRx.match(f.what).captured(1), d = full(f);
            const Region *r = nullptr;
            for (const Region &q : smp.regions) if (!r && q.name == line) r = &q;
            // said by the overlap already; only what those lines cannot explain is still missing
            QVector<QPair<Band, Gap>> there;
            QVector<double> most;
            if (r) for (const auto &q : under.value(orb)) {
                const Gap g = gapOf(*r, comps, q.first);
                if (g.here > 0 && std::none_of(comps.cbegin(), comps.cend(), [&](const Component &c) { return orbitalOf(c.name, line) == QLatin1String(q.first.other); }))
                    there << qMakePair(q.first, g), most << q.second;
            }
            if (!there.isEmpty()) {
                double u = there[0].second.all, worst = -1, worstBe = NAN, top = 0, near = NAN;
                QStringList names;
                for (int k = 0; k < there.size(); ++k) {
                    const Gap &g = there[k].second;
                    const double left = g.here - std::min(g.here, g.own > 0 ? most[k] / g.own : 0);
                    u += left - g.here, names << there[k].first.other;
                    if (left > worst) worst = left, worstBe = g.beHere;
                    if (g.here > top) top = g.here, near = g.beHere;
                }
                for (const auto &q : there) {   // the largest piece that lies in none of them
                    const Gap &g = q.second;
                    if (g.away > worst && std::none_of(there.cbegin(), there.cend(), [&](const auto &o) { return o.first.b0 - 0.5 <= g.beAway && g.beAway <= o.first.b1 + 2; })) worst = g.away, worstBe = g.beAway;
                }
                const S other = join(names);
                const double rest = std::floor(100 * u / (1 + u) + 0.5);   // of the signal without those lines
                if (rest <= 8) {
                    A.explained[line] = other + " can explain the unfitted signal near " + f1(near) + " eV.";
                    continue;
                }
                p = rest, be = f1(worstBe);
                A.explained[line] = other + " explains only part of the unfitted signal: " + f0(p) + " % still missing, near " + be + " eV.";
                d = "Apart from " + other + ", " + f0(p) + " % of the signal is not in the fit.\n" + d;
            }
            const bool big = p >= 25;
            row(orb, big ? N : C, (big ? "Do not use: " : "Check: ") + f0(p) + " % of the signal is not in the fit. Too low if that is " + el0(orb) + ".", d, t, p < 100 ? net * p / (100 - p) : 100,
                f0(p) + " % of the " + orb + " signal is not in the fit.", "refit " + orb + " near " + be + " eV");
            lines[line] << Q{2, C, f0(p) + " % of the signal is not in the fit, near " + be + " eV.", d, t, "signal is missing from the fit of {}"};
            refit << qMakePair(0, f.where + " near " + be + " eV");
        } else if (t == "edge") {
            const S nm = edgeRx.match(f.what).captured(1);
            double whole = 0, own = 0;
            bool got = false;
            for (const Component &c : comps) { whole += c.area; if (!got && c.name == nm) own = c.area, got = true; }
            const double sh = whole > 0 ? own / whole : 0;
            mark("component", N, line, "Position set by the window, not by the data.", d, t).component = nm;
            if (sh > 0.05)
                row(orb, sh > 0.25 ? N : C, (sh > 0.25 ? "Do not use: " : "Check: ") + f0(100 * sh) + " % of it is a peak at the edge of the window.", d, t, net * sh,
                    f0(100 * sh) + " % of " + orb + " is a peak at the edge of the measured window.", "refit " + orb + " without the peak at the edge");
            lines[line] << Q{3, C, "One peak sits at the edge of the measured window.", d, t, "a peak sits at the edge of the window in {}"};
            refit << qMakePair(1, f.where);
        } else if (t == "notchecked") {
            row(orb, C, "Not checked: this line could not be read.", d, t, 1, orb + " could not be checked.", "export " + orb + " again");
            lines[line] << Q{0, C, "Not checked: this line could not be read.", d, t, "no check was possible in {}"};
        } else if (t == "alignment" && f.level != Finding::Note) {
            row(orb, C, "Check: fit not lined up with the data.", d, t, 1, "The " + orb + " fit could not be lined up with the data.", "export " + orb + " again");
            lines[line] << Q{1, C, "Fit not lined up with the data.", d, t, "fit and data could not be lined up in {}"};
        } else if (t == "transmission")
            row(orb, C, "Check: not corrected for the analyser transmission.", d, t, 1, orb + " is not corrected for the analyser transmission.", "export " + orb + " again");
        else if (t == "weak") {
            const double err = errRx.match(f.what).captured(1).toDouble();
            if (err > 10) row(orb, C, "Check: weak signal, ±" + f0(err) + " % of its area.", d, t, net * err / 100, orb + " is weak (±" + f0(err) + " %).", "count longer on " + orb);
            lines[line] << Q{6, C, "Weak signal: the fit follows the noise.", d, t, "the signal is too weak to split into species in {}"};
        } else if (t == "detection" && !repeat) {
            row(orb, Level::Ok, S(), d, t);
            if (rows[orb].level == Level::Ok) rows[orb].text = "Not found: no peak above the noise.", rows[orb].topic = t;
        } else if (t == "cu") {
            for (const Component &c : comps)
                if (c.centre > 933.5 && c.centre < 950) mark("component", C, line, "Probably not Cu²⁺: its satellites are missing.", d, t).component = c.name;
            lines[line] << Q{4, C, "Probably not Cu²⁺: its satellites are missing.", d, t, "Cu²⁺ is not supported: no satellites in {}"};
        } else if (t == "components" || t == "doublets") {
            lines[line] << Q{5, C, f.what.section('\n', 0, 0).section('.', 0, 0) + ".", d, t, t == "components" ? "too many components in {}" : "doublets fitted wrongly in {}"};
            if (!hit.contains(line)) refit << qMakePair(2, f.where);
        } else if (t == "residual" && f.level != Finding::Note) lines[line] << Q{7, C, "The fit does not follow the data.", d, t, "the fit does not follow the data in {}"};
        else if (t == "empty") lines[line] << Q{9, C, "Some components hold no signal.", d, t, "some components are empty in {}"};
        else if (t == "table") {
            const auto m = lineRx.match(line);
            const S l = m.hasMatch() ? m.captured(1) : line;
            if (f.level != Finding::Note) lines[l] << Q{8, C, "The table and the fit disagree.", d, t, "the table and the fit disagree in {}"};
            else lines[l] << Q{10, Level::Ok, S(), d, t, S()};
        } else if (t == "unsupported" || t == "stoichiometry" || t == "oxide" || ((t == "charging" || t == "reference") && line.endsWith("charge correction"))) {
            if (f.level == Finding::Note) continue;
            const S sp = line.section(' ', -1);
            const bool corr = t == "charging" || t == "reference";
            extra << (t == "charging" ? S("the lines were charge-corrected by different amounts") : t == "reference" ? S("the table and the files are shifted by different amounts")
                      : t == "unsupported" ? sp + " is named without all its elements" : "the amounts do not fit " + sp);
            mark("sample", C, S(), f.what.section('\n', 0, 0), d, t).element = corr ? S() : sp;
        } else if (t == "quant") {
            auto i = quantRx.globalMatch(f.what);
            while (i.hasNext()) {
                const S l = i.next().captured(1);
                row(l, C, "Check: your table and the fit areas disagree.", d, t, std::abs(have.value(l) - at.value(l)), "Your table and the fit areas disagree for " + l + ".",
                    "calculate the table again from the fit areas");
            }
        }
    }
    repeat = false;
    for (const S &line : A.explained.keys()) {   // the misfit is the same signal, unless the fit also lies above the data
        if (std::any_of(smp.regions.cbegin(), smp.regions.cend(), [&](const Region &r) { return r.name == line && fitAbove(r); })) continue;
        lines[line].removeIf([](const Q &q) { return q.topic == "residual"; });
        if (lines[line].isEmpty()) lines.remove(line);
    }

    // components that may be a line of another element, whoever made the fit
    for (const Rival &q : rivals) {
        const S line = QLatin1String(q.line), other = QLatin1String(q.other), strong = QLatin1String(q.strong), el = el0(line);
        const bool had = areas.contains(strong);   // its strong line was measured: it decides when it finds nothing, or when the overlap is corrected from it
        if ((sure && lad.hit.contains(line)) || !regs.contains(line) || (had && (none.contains(el0(other)) || std::any_of(std::begin(bands), std::end(bands), [&](const Band &b) { return line == QLatin1String(b.line) && other == QLatin1String(b.other); })))) continue;
        const auto comps = fit.value(line);
        if (regs[line]->other(other) || std::any_of(comps.cbegin(), comps.cend(), [&](const Component &c) { return orbitalOf(c.name, line) == other; })) continue;
        double whole = 0;
        for (const Component &c : comps) whole += c.area;
        const auto weighs = [&](const Component &c) { return c.area > 0.02 * whole; };
        QStringList who;
        double part = 0, be = NAN;
        for (const Component &a : comps) if (q.split > 0 && who.isEmpty() && weighs(a) && a.centre > q.lo && a.centre < q.hi)
            for (const Component &b : comps) if (who.isEmpty() && std::abs(b.centre - a.centre - q.split) < 0.35 && b.area > 0.6 * q.ratio * a.area && b.area < 1.5 * q.ratio * a.area)
                who = QStringList{a.name, b.name}, part = a.area + b.area, be = a.centre;
        const bool pair = !who.isEmpty(), there = present.contains(el0(other)) && !none.contains(el0(other));
        const bool fluorine = areas.value("F 1s") > 0;   // CF2, CF3 and AlF3 have these energies
        if (!pair && (there || (q.to > 0 && !fluorine)))
            for (const Component &a : comps) {
                const double lo = there ? q.lo : q.from, hi = there ? q.hi : q.to;
                const bool partner = std::any_of(comps.cbegin(), comps.cend(), [&](const Component &b) { return line == "Ti 2p" && a.centre - b.centre > 5.2 && a.centre - b.centre < 6.3 && b.area > a.area; });
                if (weighs(a) && a.centre > lo && a.centre < hi && !partner && (there || a.fwhm < 2.6)) who << a.name, part += a.area, be = a.centre;
            }
        if (who.isEmpty()) continue;
        const double sh = part / whole;
        const S d = S(had ? "%1: %3 has a peak at %2 eV.%4 It is counted as %5 here: %6 % of the area.\nWhat to do: %7 (%8 eV) is measured: fit this peak as %3 and leave it out of %5."
                          : "%1: %3 has a peak at %2 eV.%4 It is counted as %5 here: %6 % of the area.\nWhat to do: Measure %7 (%8 eV). If it is %3, fit it as %3 and leave it out of %5.")
            .arg(join(who), f1(be), other, pair ? S(" Distance and ratio of the two peaks fit %1, too.").arg(other) : there ? S(" %1 is in the sample.").arg(el0(other)) : S(), el, f0(100 * sh), strong, f0(q.strongBe));
        for (const S &w : who) mark("component", C, line, "May be " + other + ", not " + el + ".", d, "element").component = w;
        row(line, C, "Check: " + f0(100 * sh) + " % of it may be " + other + ", not " + el + ".", d, "element", std::max(at.contains(line) && !std::isnan(at[line]) ? at[line] : 0.0, 0.0) * sh,
            f0(100 * sh) + " % of " + line + " may be " + other + ", not " + el + ".", had ? "fit it as " + other : "measure " + strong + " too");
        lines[line] << Q{1, C, "Some of it may be " + other + ", not " + el + ".", d, "element", "a peak may be " + other + ", not " + el + ", in {}"};
    }

    // charging: which peaks may be copies of which. Only when laddering is detected: equal distances alone are common
    // chemistry, so a merely possible ladder marks nothing and is one sentence in the details.
    if (lad.found && !sure) {
        QStringList l = lad.hit;
        l.sort();
        A.notes << "Some peaks in " + join(l) + " lie about " + f1(lad.mean) + " eV apart. Ordinary chemistry or uneven charging.";
    }
    for (const Finding &f : found) if (f.topic == "auger") A.notes << f.what;
    if (sure)
        for (const S &line : lad.hit)
            for (const Ladder::Copy &k : lad.copies[line]) {
                const Component &c = fit[line][k.peak], &q = fit[line][k.parent];
                const S from = shortName(q.name, line, q.centre), d = f1(c.centre - q.centre);
                Mark &m = k.ok ? mark("component", N, line, "May be " + from + ", shifted " + d + " eV by charging.", ladFull, "charging")
                               : mark("component", C, line, S(k.ratio > 1 ? "Probably a species: larger than " : "Probably a species: share not repeated in the other lines. No simple copy of ") + from + ". Position may be shifted by charging.", ladFull, "charging");
                m.component = c.name, m.partner = q.name, m.distance = d.toDouble();
            }
    QStringList marked = lines.keys() + hit;
    std::sort(marked.begin(), marked.end());
    marked.removeDuplicates();
    for (const S &line : marked) {
        QVector<Q> v = lines.value(line);
        std::stable_sort(v.begin(), v.end(), [](const Q &a, const Q &b) { return a.rank < b.rank; });
        int w = -1;
        for (int k = 0; k < v.size() && w < 0; ++k) if (v[k].level != Level::Ok) w = k;
        QStringList det;
        if (hit.contains(line)) {   // the cause; what follows from it is only in the details
            det << ladFull;
            for (const Q &q : v) det << q.details;
            mark("line", N, line, "Some peaks may be copies made by charging.", det.join("\n\n"), "charging");
        } else if (w >= 0) {
            det << v[w].details;
            for (int k = 0; k < v.size(); ++k) if (k != w) det << v[k].details;
            mark("line", v[w].level, line, v[w].text, det.join("\n\n"), v[w].topic);
        }
    }

    // an element with two lines: what the second one says about the first
    QSet<S> wereGood;
    for (const TotalRow &r : rows) if (r.level == Level::Ok) wereGood << r.line;
    for (const S &l : alone.keys()) {
        const S main = counted[el0(l)], el = el0(l), both = main + " gives " + f1(at.value(main)) + " at.%, " + l + " gives " + f1(alone[l]) + " at.%.";
        TotalRow &r = rows[l];
        r.answer.clear(), r.todo.clear(), r.effect = 0;   // not in the amounts, so it cannot spoil them
        const bool good = r.level == Level::Ok, mainGood = wereGood.contains(main);
        const double x = at.value(main) / 100 * tot, y = areas[l] / factors[l], nx = lineNoise(smp, main), ny = lineNoise(smp, l);
        const double may = 2 * std::sqrt(nx * nx + ny * ny + 2 * 0.1 * 0.1), off = std::abs(x - y) / ((x + y) / 2);
        const bool same = off <= may;
        S d = both + " Only " + main + " is in the 100 at.%. Area ÷ factor of " + l + ": " + fixed(y / x, 2) + " times that of " + main + ", ideal 1"
            + (may < 1.8 ? " (" + fixed((2 - may) / (2 + may), 2) + " to " + fixed((2 + may) / (2 - may), 2) + " within counting noise and 10 % per factor)" : S()) + ".";
        S why;
        if (same) d += " They agree.";
        else {
            const double bx = lineEnergy(smp, main), by = lineEnergy(smp, l);
            // a layer weakens the line of the slower electrons more
            const bool differ = (1486.6 - std::min(bx, by)) / (1486.6 - std::max(bx, by)) > 1.2, less = (bx > by) == (x < y);
            why = differ && less ? ", another element's line under " + (x > y ? main : l) + ", or a layer on top." : ", or another element's line under " + (x > y ? main : l) + ".";
            d += " Possible causes: a wrong factor for " + main + " or " + l + (differ && less ? ", another" : ", or another") + S(" element's line under ") + (x > y ? main : l)
                + (differ && less ? S(", or a layer on top.") : S(". A layer on top does not explain it."))
                + "\nWhat to do: Check the factors of " + main + " and " + l + ". Look for another element's line under " + (x > y ? main : l) + ".";
        }
        if (good && !mainGood) r.text = "Not counted again: " + el + " is counted from " + main + ", the line in your table. " + l + " itself has no problem.", r.details = d, r.topic = "quant";
        else if (good && same) r.text = "Not counted again: " + el + " is counted from " + main + ". The two lines agree.", r.details = d, r.topic = "quant";
        else if (good) row(l, C, "Check: " + el + " is counted from " + main + ". Difference from a wrong factor" + why, d, "quant");
        else r.text += " Not counted: " + el + " is counted from " + main + ".", r.details = notEmpty(r.details, d);
        TotalRow &m = rows[main];
        if (good && same) m.details = notEmpty(m.details, d);
        else if (good) {
            const bool first = m.level == Level::Ok;
            row(main, C, "Check: " + l + " gives " + f1(alone[l]) + " at.%, more than the uncertainties allow.", d, "quant", std::abs(alone[l] - at.value(main)),
                both.chopped(1) + ": difference larger than counting noise and 10 % per factor.", "check the factors of " + main + " and " + l + " and look for another element's line under " + (x > y ? main : l));
            if (!first) m.text += " " + l + " gives " + f1(alone[l]) + " at.%.";
        }
        double sum = 0;
        for (double v : have) sum += v;
        if (have.value(l) > 0 && have.value(main) > 0 && std::abs(sum - 100) < 1)
            row(main, C, "Check: your table counts " + el + " twice, from " + main + " and " + l + ".", "Your table has " + main + " and " + l + " in its 100 at.%. " + el + " too high, all others too low.\nWhat to do: Leave one of the two lines out. Scale to 100 at.% again.",
                "quant", 0, "Your table counts " + el + " twice, from " + main + " and " + l + ".", "leave one of the two lines out of your table, scale to 100 at.% again");
    }
    // lines without a factor cannot be in the percentages
    for (const S &l : rows.keys()) {
        if (alone.contains(l)) continue;
        TotalRow &r = rows[l];
        const S main = l == "F KLL" ? S("F 1s") : el0(l) + " 2p";
        if (std::isnan(r.at) && areas.value(l) > 0 && (l.endsWith(" 3p") || l.endsWith(" LMM") || l.endsWith(" KLL")) && (sigmas().contains(el0(l)) || el0(l) == "F") && at.value(main) > 0) {   // fitted under another line, as asked
            if (r.level == Level::Ok) r.text = "Not in the percentages: " + el0(l) + " is counted from " + main + ".";
        } else if (std::isnan(r.at) && areas.value(l) > 0 && (l.endsWith(" LMM") || l.endsWith(" KLL"))) {   // an Auger line has no factor to give
            if (r.level == Level::Ok) r.text = "Not in the percentages: " + el0(l) + " can only be counted from " + main + ".";
        } else if (const S other = lineCounted(at, el0(l)); std::isnan(r.at) && areas.value(l) > 0 && !other.isEmpty()) {
            if (r.level == Level::Ok) r.text = l + " has no sensitivity factor; " + el0(l) + " is counted from " + other + ".";
        } else if (std::isnan(r.at) && areas.value(l) > 0)
            row(l, C, "Not in the percentages: no sensitivity factor for this line.", "Give a factor for this line in the table of sensitivity factors.", "quant", 1,
                l + " has no sensitivity factor and is not in the percentages.", "give the missing sensitivity factor");
        else if (!areas.contains(l) && r.level == Level::Ok && r.topic != "detection")
            r.text = "In your table only: no fit here to check it.", r.level = C, r.details = S(), r.topic = "table";
    }
    // a wrong total changes every other percentage
    auto worse = [](const TotalRow &a, const TotalRow &b) { return a.level != b.level ? a.level > b.level : a.effect != b.effect ? a.effect > b.effect : a.line < b.line; };
    QVector<TotalRow> wrong, strong, bad;
    for (const TotalRow &r : rows) if (r.effect >= 1 && r.level >= C) wrong << r;
    std::sort(wrong.begin(), wrong.end(), worse);
    for (const TotalRow &r : wrong) if (r.level == N) strong << r;
    if (strong.isEmpty()) strong = wrong;
    QStringList namesWrong;
    for (const TotalRow &r : strong) namesWrong << el0(r.line);
    QStringList cm = causesMissing.values();
    std::sort(cm.begin(), cm.end());
    namesWrong << cm;
    namesWrong.removeDuplicates();
    for (TotalRow &r : rows) {
        QStringList others = namesWrong;
        others.removeAll(el0(r.line));
        if (r.level == Level::Ok && !std::isnan(r.at) && !others.isEmpty())
            r.level = Level::Change, r.text = "Will change when " + join(others) + (others.size() > 1 ? " are" : " is") + " known.", r.topic = strong.isEmpty() ? S("overlap") : strong[0].topic;
    }

    auto recorded = [&](const Mark &m) { return m.share.isEmpty() && regs.value(m.line) && regs[m.line]->other(m.other); };   // about a 3p line our own fit has: its own text
    // answers
    for (const TotalRow &r : rows) if (r.level >= C && !r.answer.isEmpty()) bad << r;
    std::sort(bad.begin(), bad.end(), worse);
    if (bad.isEmpty()) {
        A.amounts = {Level::Ok, sv ? S("No problem found.") : S("No problem found. No survey: other elements may be missed.")};
        if (!sv && areas.contains("Li 1s") && !(areas.value("Fe 2p") > 0) && !none.contains("Fe")) A.amounts = {C, "No survey: Fe may lie under Li 1s."};
    } else {
        const TotalRow &w = bad[0];
        A.amounts = {w.level == N && w.effect >= 1 ? N : C, w.answer};
        if (w.effect >= 1) A.amounts.text += w.answer.contains("may be in the survey") ? " All percentages would change." : " All percentages are affected.";
        else if (!namesWrong.isEmpty()) A.amounts.text += " The percentages will change when " + join(namesWrong) + (namesWrong.size() > 1 ? " are" : " is") + " known.";
        else if (w.level == N || w.topic == "unfitted") A.amounts.text += " The other percentages hardly change.";
    }
    if (sure) A.species = {N, "Sample probably charged unevenly. Some peaks may be copies of others."};
    else {
        struct P { int rank; S line, phrase; };
        QVector<P> ps;
        for (auto it = lines.cbegin(); it != lines.cend(); ++it) {
            const Q *best = nullptr;
            for (const Q &q : it.value()) if (q.level != Level::Ok && (!best || q.rank < best->rank)) best = &q;
            if (best) ps << P{best->rank, it.key(), best->phrase};
        }
        std::sort(ps.begin(), ps.end(), [](const P &a, const P &b) { return a.rank != b.rank ? a.rank < b.rank : a.line < b.line; });
        QStringList order, ph;
        QHash<S, QStringList> groups;   // one phrase per kind, with its lines
        for (const P &p : ps) {
            if (!groups.contains(p.phrase)) order << p.phrase;
            groups[p.phrase] << p.line;
        }
        for (const S &p : order) ph << S(p).replace("{}", join(groups[p]));
        ph << extra;
        if (ph.size() > 3) ph = ph.mid(0, 2) << S("more in Details");
        if (ph.isEmpty())
            for (const Mark &m : marks) if (m.place == "band") { ph << (recorded(m) ? m.text.chopped(1) : "part of " + m.line + " may be " + m.element); break; }
        A.species = ph.isEmpty() ? Answer{Level::Ok, "No problem found."} : Answer{C, cap(ph.join("; ")) + "."};
    }

    // what to do, under the answer it repairs: an overlap spoils the amounts, charging the species
    QStringList miss, refitLines, refitAt;
    for (const TotalRow &r : bad) if (r.todo.startsWith("measure ") && !miss.contains(strip(r.todo))) miss << strip(r.todo);
    for (const Mark &m : marks)   // a line shows its worst mark only: every overlap that is not measured needs its scan
        if (const S l = m.element + " 2p"; m.place == "band" && sigmas().contains(m.element) && !(areas.value(l) > 0) && !miss.contains(l)) miss << l;
    std::sort(refit.begin(), refit.end());
    for (const auto &r : refit) {
        const S l = r.second.section(" near ", 0, 0);
        if (!refitLines.contains(l)) refitLines << l, refitAt << r.second;   // one place per line
    }
    if (A.amounts.level != Level::Ok) {
        QStringList steps, fix;
        if (!miss.isEmpty()) steps << scans(miss);
        for (int k = 0; k < refitLines.size(); ++k)
            for (const TotalRow &r : bad)
                if (r.line == refitLines[k] && (r.todo.startsWith("refit ") || r.todo.startsWith("fit ")) && r.topic != "overlap") { fix << refitAt[k]; break; }
        if (!fix.isEmpty()) steps << "refit " + join(fix);
        for (const TotalRow &r : bad) {
            if (steps.size() >= 2 || r.todo.isEmpty() || steps.contains(r.todo)) continue;
            const bool plain = !r.todo.startsWith("measure ") && !r.todo.startsWith("refit ") && !r.todo.startsWith("fit ");
            if (plain || (r.topic == "overlap" && r.todo.startsWith("fit "))) steps << r.todo;
        }
        if (steps.isEmpty()) steps << "measure a survey too";
        A.amounts.todo = sentence(steps);
    }
    if (sure) A.species.todo = "Measure with the charge neutraliser on.";
    else if (A.species.level != Level::Ok) {
        auto of = [&](const QStringList &t) {
            QStringList l;
            for (auto it = lines.cbegin(); it != lines.cend(); ++it)
                if (std::any_of(it.value().cbegin(), it.value().cend(), [&](const Q &q) { return t.contains(q.topic) && q.level != Level::Ok; })) l << it.key();
            return l;
        };
        QStringList steps, peaks;
        const Mark *band = nullptr;
        for (const Mark &m : marks) {
            if (m.place == "component" && m.topic != "overlap" && !peaks.contains(m.line)) peaks << m.line;
            if (m.place == "band" && !band) band = &m;
        }
        std::sort(peaks.begin(), peaks.end());
        if (!refitAt.isEmpty()) steps << "refit " + join(refitAt);
        if (const auto l = of({"notchecked", "alignment"}); !l.isEmpty()) steps << "export " + join(l) + " again";
        if (steps.isEmpty()) {
            if (const auto l = of({"residual"}); !l.isEmpty()) steps << "check the background and the components of " + join(l);
            else if (const auto l = of({"table"}); !l.isEmpty()) steps << "compare your table with the fit of " + join(l);
            else if (const auto l = of({"weak"}); !l.isEmpty()) steps << "count longer on " + join(l);
            else if (!peaks.isEmpty()) steps << "check the peaks marked in " + join(peaks);
            else if (const auto l = of({"empty"}); !l.isEmpty()) steps << "check the components of " + join(l);
            else if (!extra.isEmpty()) steps << "check the marked assignments";
            else if (band && recorded(*band)) steps << band->todo.left(1).toLower() + band->todo.mid(1).chopped(1);
            else if (band) steps << (measured.contains(band->element) || !sigmas().contains(band->element) ? "fit " + band->other + " in " + band->line + (band->other.endsWith("LMM") || (band->line == "Al 2p" && areas.value(band->element + " 2p") > 0) ? withWhat(band->other, band->line) : S()) : scans({band->element + " 2p"}));
        }
        A.species.todo = sentence(steps);
    }
    QStringList done, skipped;
    bool guess = false;
    for (const Region &r : smp.regions) {
        if (!r.fitted().isEmpty() && !fit.value(r.name).isEmpty()) done << r.name;
        guess |= r.hasFit() && !std::isfinite(r.exposure);
    }
    A.checked = S("Checked: %1 line").arg(done.size()) + (done.size() == 1 ? "" : "s") + (sv ? " and the survey" : "") + (done.isEmpty() ? S() : ": " + done.join(", ")) + ".";
    if (!sv) skipped << "other elements (no survey)";
    for (const Finding &f : found) if (f.topic == "notchecked") skipped << f.where + " (could not be read)";
    skipped << unknownOverlap;
    if (guess) skipped << "the exact noise (no counting time in the file)";
    if (!skipped.isEmpty()) A.checked += " Not checked: " + skipped.join("; ") + ".";

    for (const TotalRow &r : rows) A.totals << r;
    std::stable_sort(A.totals.begin(), A.totals.end(), [](const TotalRow &a, const TotalRow &b) { return a.level > b.level; });
    for (const TotalRow &r : A.totals) if (r.level != Level::Ok) mark("total", r.level, r.line, r.text, r.details, r.topic);
    QSet<S> twice;   // a copy's own mark says enough: no second one for the overlap
    for (const Mark &m : marks) if (m.place == "component" && m.topic == "charging") twice << m.component;
    for (const Mark &m : marks) if (!(m.place == "component" && m.topic == "overlap" && twice.contains(m.component))) A.marks << m;
    static const QStringList place{"sample", "line", "component", "band", "total", "survey"};
    std::stable_sort(A.marks.begin(), A.marks.end(), [](const Mark &a, const Mark &b) {
        const auto x = place.indexOf(a.place), y = place.indexOf(b.place);
        return x != y ? x < y : a.line < b.line; });
    return A;
}

int countedLine(const QVector<LineSeen> &lines) {
    const bool own = std::any_of(lines.cbegin(), lines.cend(), [](const LineSeen &l) { return l.own; });   // the user's own choice
    const auto better = [](const LineSeen &a, const LineSeen &b) {
        if (a.level != b.level) return a.level < b.level;
        return std::abs(a.noise - b.noise) > 1e-9 ? a.noise < b.noise : a.area > b.area;
    };
    int best = -1;
    for (int i = 0; i < lines.size(); ++i) if ((lines[i].own || !own) && (best < 0 || better(lines[i], lines[best]))) best = i;
    return best;
}
QMap<QString, QString> countedLines(const Sample &s, const TableEntry *t) {
    QMap<S, S> out;
    QMap<S, QStringList> lines;
    const auto areas = lineAreas(s);
    const auto factors = sampleFactors(s);   // a line with only its first line's factor (a user's "I 3d5/2") has one too
    for (auto it = areas.cbegin(); it != areas.cend(); ++it) if (it.value() > 0 && factors.contains(it.key())) lines[el0(it.key())] << it.key();
    lines.removeIf([](std::pair<const S &, QStringList &> q) { return q.second.size() < 2; });
    if (lines.isEmpty()) return out;
    const auto have = t ? tableAt(*t) : QMap<S, double>();
    Sample plain = s;   // how good each line is by itself: without what depends on the amounts or on a table
    plain.findings.removeIf([](const Finding &f) { return QStringList{"table", "quant", "stoichiometry", "unsupported", "oxide"}.contains(f.topic); });
    QMap<S, int> rank;
    for (const TotalRow &r : assessWith(plain, TableMatch(), {}).totals) rank[r.line] = r.level == Level::No ? 2 : r.level == Level::Check ? 1 : 0;
    for (auto it = lines.cbegin(); it != lines.cend(); ++it) {
        QVector<LineSeen> seen;
        for (const S &l : it.value()) seen << LineSeen{l, have.value(l) > 0, rank[l], lineNoise(s, l), areas[l]};
        out[it.key()] = seen[countedLine(seen)].line;
    }
    return out;
}

namespace {
S span(double lo, double hi) {   // "4–29", "0.6–2.2"
    const int d = hi < 10 ? 1 : 0;
    const S a = fixed(lo, d), b = fixed(hi, d);
    return a == b ? a : a + "–" + b;
}
S least(double v) { return v < 1 ? fixed(std::max(0.1, std::ceil(v * 10) / 10), 1) : fixed(std::ceil(v), 0); }   // a limit, rounded up
Region const *scanOf(const Sample &s, const S &line) {
    for (const Region &r : s.regions) if (r.name == line) return &r;
    return nullptr;
}

// Al 2p with Cu 3p in it: the second way, from Al 2s and Cu 3s beside each other in the survey. Cross-sections at 1487 eV (C 1s = 1):
// Scofield, J. Electron Spectrosc. Relat. Phenom. 8 (1976) 129, Table 2 (as in sigmas())
bool alFrom2s(const Survey &sv, double *lo, double *hi) {   // the share of Al in the signal of Al 2p + Cu 3p
    constexpr double Al2s = 0.753, Al2p = 0.1811 + 0.356, Cu3s = 0.957, Cu3p = 0.848 + 1.63, Off = 0.15;   // Off: escape depth, background
    const auto s = sv.area(112, 128), p = sv.area(68, 84);
    if (s.first <= 5 * s.second || p.first <= 5 * p.second) return false;
    const double q = s.first / p.first, err = std::hypot(Off, std::hypot(s.second / s.first, p.second / p.first)), cu = Cu3s / Cu3p, al = Al2s / Al2p;
    *lo = std::clamp((q * (1 - err) - cu) / (al - cu), 0.0, 1.0), *hi = std::clamp((q * (1 + err) - cu) / (al - cu), 0.0, 1.0);
    return true;
}

void addRanges(Assessment *a, const Survey *sv) {
    QMap<S, QPair<double, double>> ends = a->corrected;
    S basis;
    TotalRow *al = nullptr;
    bool cu = false;
    for (TotalRow &r : a->totals) if (std::isfinite(r.at) && std::isnan(r.alone)) { if (r.line == "Al 2p") al = &r; cu |= r.line == "Cu 2p"; }
    double x0 = 0, x1 = 0;
    if (sv && al && cu && a->correctedFor.size() == 1 && a->correctedFor[0].line == "Cu 3p" && alFrom2s(*sv, &x0, &x1)) {
        const auto &q = a->correctedFor[0];
        const S said = f0(100 * x0) + "–" + f0(100 * x1) + " % of the Al 2p scan is Al (Al 2s and Cu 3s in the survey)";
        const double s0 = std::max(q.low, 1 - x1), s1 = std::min(q.high, 1 - x0);
        if (s0 > s1) basis = " " + said + ". This disagrees with Cu 2p: layers, or Al 2s too weak.";
        else {
            basis = " " + said + ", used with Cu 2p.";
            for (int k = 0; k < 2; ++k) {
                QMap<S, double> c;
                double whole = 0;
                for (const TotalRow &r : a->totals) if (std::isfinite(r.at) && std::isnan(r.alone)) whole += c[r.line] = &r == al ? r.at * q.whole * (1 - (k ? s1 : s0)) : r.at;
                for (auto it = c.cbegin(); it != c.cend(); ++it) (k ? ends[it.key()].second : ends[it.key()].first) = whole > 0 ? 100 * it.value() / whole : 0;
            }
        }
    }
    if (ends.isEmpty()) return;
    for (TotalRow &r : a->totals) {
        if (!ends.contains(r.line) || std::isfinite(r.alone)) continue;
        r.lo = std::min(ends[r.line].first, ends[r.line].second), r.hi = std::max(ends[r.line].first, ends[r.line].second);
        if (std::isfinite(r.at)) r.details += (r.details.isEmpty() ? S() : S("\n")) + "Not corrected: " + plusMinus(r.at, r.sigma) + " at.%." + (&r == al ? basis : S());
    }
    QStringList o;
    for (const auto &q : a->correctedFor) if (!o.contains(q.line)) o << q.line;
    a->sigmaText += (a->sigmaText.isEmpty() ? S() : S(" ")) + "Ranges: corrected for " + join(o) + ", least to most.";
}

void addLimits(Assessment *a, const Sample &s, const Survey *sv) {
    QMap<S, double> f = rsf();   // the factors the at.% were calculated with; the instrument's own for lines they lack
    for (auto it = instrumentRsf().cbegin(); it != instrumentRsf().cend(); ++it) if (!f.contains(it.key())) f[it.key()] = it.value();
    const QMap<S, double> areas = lineAreas(s, true), fs = sampleFactors(s, f);   // fs: the measured areas'; f: whole doublets (survey, a line not found)
    double scan = 0, total = 0, share = 0;   // signal per factor: scans; survey, and the at.% it stands for
    QSet<S> known;
    for (const TotalRow &r : a->totals) {
        known << el0(r.line);
        if (!std::isfinite(r.at) || std::isfinite(r.alone)) continue;
        if (r.at > 0 && fs.value(r.line) > 0) scan = std::max(scan, r.at > 5 ? areas.value(r.line) / fs[r.line] / r.at * 100 : 0.0);   // the area measured, its factor
        for (const Look &k : looks) if (sv && r.line == QLatin1String(k.line) && f.value(r.line) > 0) total += std::max(0.0, sv->area(k.lo - 4, k.hi + k.wide).first) / f[r.line], share += r.at;
    }
    for (TotalRow &r : a->totals) {
        const Region *q = scanOf(s, r.line);
        if (std::isfinite(r.at) || !q || !r.text.startsWith("Not found") || !(scan > 0) || !(f.value(r.line) > 0) || q->spec.isEmpty()) continue;
        double var = 0, t = 0;
        int n = 0;
        for (int i = 0; i < q->spec.size(); ++i) if (std::isfinite(q->spec[i])) var += std::pow(q->sigma(i), 2), t += i < q->trans.size() && q->trans[i] > 0 ? q->trans[i] : 1, ++n;
        if (!n) continue;
        const double points = (r.line.endsWith("1s") ? 4 : 6) / q->step;   // eV a line covers; twice the variance: the background is not known better
        r.limit = 3 * std::sqrt(2 * points * var / n) * q->step / (t / n) / f[r.line] / scan * 100;
    }
    if (!sv || share < 30 || !(total > 0)) return;
    for (const Look &k : looks) {
        const S l = k.line;
        if (known.contains(el0(l)) || !(f.value(l) > 0)) continue;
        const auto v = sv->area(k.lo - 4, k.hi + k.wide);
        const double sd = v.second;   // with the noise of the background's ends; 0 when the survey does not cover the window: no limit
        const double most = (std::max(0.0, v.first) + 3 * sd) / f[l] / total * share;   // all that lies there, with 3 sigma
        if (sd > 0 && most < 5) a->limits << Assessment::Limit{l, most};
    }
}

// polymers in C 1s. The distance from CF2 to its F 1s does not depend on charging; Gap and Off are settings of this search, not measured here
void addPolymers(Assessment *a, const Sample &s) {
    constexpr double Gap = 396.9, Off = 0.5;
    QMap<S, const TotalRow *> rows;
    for (const TotalRow &r : a->totals) if (std::isfinite(r.at) && std::isnan(r.alone)) rows[r.line] = &r;
    const Region *c1 = scanOf(s, "C 1s");
    if (!c1 || !rows.contains("C 1s")) return;
    struct P { double be, at; };
    auto parts = [&](const S &line) {   // the line's own peaks and their at.%, not corrected: only ratios are used
        QVector<P> v;
        const Region *r = scanOf(s, line);
        if (!r || !rows.contains(line)) return v;
        double sum = 0;
        for (const Component &c : r->components()) if (orbitalOf(c.name, r->name) == line) sum += c.area;
        for (const Component &c : r->components()) if (orbitalOf(c.name, r->name) == line && c.area > 0) v << P{c.centre, rows[line]->at * c.area / sum};
        return v;
    };
    const auto c = parts("C 1s"), f = parts("F 1s"), p = parts("P 2p");
    double most = 0, o = rows.contains("O 1s") ? rows["O 1s"]->at : 0, low = 0;
    for (const P &q : c) if (q.at > most) most = q.at, low = q.be;
    const TotalRow &cr = *rows["C 1s"];
    const double k0 = std::isfinite(cr.lo) ? cr.lo / cr.at : 1, k1 = std::isfinite(cr.hi) ? cr.hi / cr.at : 1;
    auto much = [&](double at) { return span(at * k0, at * k1) + " at.%"; };
    const bool noK = !rows.contains("K 2p");
    const P *cf = nullptr, *acid = nullptr;
    for (const P &q : c) {
        if (q.be >= 289.6 && q.be <= 293 && q.at > 0.2 && (!cf || q.at > cf->at) && (noK || q.be < 291.5)) cf = &q;
        if (q.be >= 287.9 && q.be < 289.6 && q.at > 0.2 && (!acid || q.at > acid->at)) acid = &q;
    }
    auto add = [&](const S &name, const S &verdict, const P &q, const S &why, const QStringList &other = {}) {
        const S rest = other.isEmpty() ? S() : " Other causes: " + join(other) + ".";
        a->polymers << Assessment::Polymer{name, verdict, q.be, q.at * k0, q.at * k1, why, other.join("; "),
            "C 1s " + f1(q.be) + " eV, " + much(q.at) + ": " + name + (verdict == "undecided" ? S(" cannot be decided") : " " + verdict) + ". " + why + rest};
    };
    if (cf) {
        double ch2 = 0, near = 0, dist = NAN, phos = 0;
        for (const P &q : c) if (std::abs(cf->be - q.be - 4.5) <= 0.6) ch2 += q.at;
        for (const P &q : f) if (std::abs(q.be - cf->be - Gap) <= Off) { near += q.at; if (std::isnan(dist) || std::abs(q.be - cf->be - Gap) < std::abs(dist - Gap)) dist = q.be - cf->be; }
        for (const P &q : p) if (q.be > 135.3) phos += 6 * q.at;   // fluorophosphates have F 1s at the same energy: up to PF6
        const double need = 2 * cf->at;
        QStringList other;   // what fits as well
        if (o >= 0.8 * 3 * cf->at) other << "carbonate (O enough for it)";
        if (low < 284.9 && cf->at <= 0.1 * most) other << "shake-up of aromatic or graphitic carbon";   // no more than a tenth of the main peak
        const S kind = ch2 > 0.4 * cf->at ? "CF2 groups (fluoropolymer with CH2)" : near > 0 ? "CF2 groups (fluoropolymer without CH2)" : "CF2 groups (fluoropolymer)";
        const S found = "F needed " + much(need) + ", found " + much(near) + (std::isfinite(dist) ? " in F 1s at " + f1(cf->be + dist) + " eV." : S("."));   // where, not how far from C 1s
        if (!rows.contains("F 1s")) add(kind, "undecided", *cf, scanOf(s, "F 1s") ? "F 1s has no amount." : "F 1s was not measured.", other);
        else if (near < 0.7 * need) add(kind, "excluded", *cf, near > 0 ? "Too little F: " + S(found).replace(0, 1, "f") : S("No F 1s peak at the distance of CF2."), other);
        else if (near - phos < 0.7 * need) add(kind, "possible", *cf, found, other << "F in fluorophosphate");
        else add(kind, other.isEmpty() ? "supported" : "possible", *cf, found + (other.isEmpty() ? S(" Too little O for carbonate, too strong for a shake-up.") : S()), other);
        if (a->polymers.last().why.contains("too strong") && cf->at <= 0.1 * most) a->polymers.last().text.replace(", too strong for a shake-up", ""), a->polymers.last().why.replace(", too strong for a shake-up", "");
    }
    if (acid) {
        const S name = "sodium carboxylate";
        double na = NAN;
        for (const auto &l : std::as_const(a->limits)) if (l.line == "Na 1s") na = l.at;
        for (const TotalRow &r : a->totals) if (r.line == "Na 1s" && std::isfinite(r.limit)) na = r.limit;
        const QStringList other{"carboxylic acid", "ester", "another salt"};
        if (rows.contains("Na 1s")) {
            const bool enough = rows["Na 1s"]->at >= 0.5 * acid->at;
            add(name, enough ? "possible" : "excluded", *acid, (enough ? "Na is enough for it: " : "Too little Na for most of it: ") + atText(*rows["Na 1s"]) + " at.%.", other);
        } else if (std::isfinite(na)) add(name, na < 0.5 * acid->at ? "excluded" : "possible", *acid, "Na is below " + least(na) + " at.%" + (na < 0.5 * acid->at ? ", too little for most of it." : "."), other);
        else add(name, "undecided", *acid, "Na 1s was not measured.", other);
    }
    if (cf || acid) a->polymers << Assessment::Polymer{"C–H polymers", "undecided", NAN, NAN, NAN, "Same energy as surface carbon.", {}, "C–H polymers cannot be told from surface carbon."};
}
}  // namespace

Finding changeBetween(const Sample &a, const Assessment &x, const Sample &b, const Assessment &y) {
    struct V { bool known = false; double lo = 0, hi = 0; double mid() const { return (lo + hi) / 2; } S text; };
    auto of = [](const Assessment &q, const S &el) {
        V v;
        for (const TotalRow &r : q.totals) {
            if (el0(r.line) != el || std::isfinite(r.alone)) continue;
            if (std::isfinite(r.at) && std::isfinite(r.limit)) v.known = true, v.hi = r.limit;
            else if (std::isfinite(r.lo)) v.known = true, v.lo = 0.85 * r.lo, v.hi = 1.15 * r.hi, v.text = span(r.lo, r.hi);
            else if (std::isfinite(r.from) && r.sigma > 0.2 * r.at) v.known = true, v.lo = r.from, v.hi = r.to, v.text = span(r.from, r.to);
            else if (std::isfinite(r.at)) { const double s = std::isfinite(r.sigma) ? 2 * r.sigma : 0.2 * r.at; v.known = true, v.lo = std::max(0.0, r.at - s), v.hi = r.at + s, v.text = span(r.at, r.at); }
            else if (std::isfinite(r.limit)) v.known = true, v.hi = r.limit;
        }
        for (const auto &l : q.limits) if (el0(l.line) == el) v.known = true, v.hi = l.at;
        return v;
    };
    QStringList els;
    for (const Assessment *q : {&x, &y}) for (const TotalRow &r : q->totals) if (!els.contains(el0(r.line))) els << el0(r.line);
    struct C1 { double d; S t; };
    QVector<C1> changed;
    QStringList same, open, single;
    for (const S &el : els) {
        const V p = of(x, el), q = of(y, el);
        if (p.text.isEmpty() && q.text.isEmpty()) continue;
        if (!p.known || !q.known) { single << el; continue; }
        const double d = std::abs(q.mid() - p.mid());
        const bool apart = q.lo > p.hi || p.lo > q.hi;
        if (p.text.isEmpty() || q.text.isEmpty()) {
            if (!apart) { open << el; continue; }
            changed << C1{d, p.text.isEmpty() ? el + " new, " + q.text + " at.%" : el + " " + p.text + " → below " + least(q.hi) + " at.%"};
        } else if (apart) changed << C1{d, el + " " + p.text + " → " + q.text + " at.%"};
        else (d > 0.3 * std::max(p.mid(), q.mid()) ? open : same) << el;
    }
    Finding f;
    if (changed.isEmpty() && same.isEmpty() && open.isEmpty()) return f;
    std::stable_sort(changed.begin(), changed.end(), [](const C1 &p, const C1 &q) { return p.d > q.d; });
    QStringList t;
    for (const C1 &q : changed) t << q.t;
    if (changed.isEmpty()) t << "no amount changed beyond its uncertainty";
    if (!same.isEmpty()) t << join(same) + " unchanged";
    if (!open.isEmpty()) t << join(open) + " not decided";
    if (!single.isEmpty()) t << join(single) + " measured in one sample only";
    f.level = Finding::Note, f.where = "Amounts", f.topic = "amounts";
    f.what = a.file + " → " + b.file + ": " + t.join("; ") + ".";
    f.todo = open.isEmpty() ? S("Percentages add to 100: one large change moves the others.") : "Smaller uncertainties are needed for " + join(open) + ".";
    return f;
}

// May species be named? One rule for both pages, the reports and the JSON: what the Fit page says of a line fitted here holds here, too;
// in a fit of another program, a peak under a line of another element says nothing about a compound
static void addNames(Assessment *a, const Sample &s) {
    struct Said { S line, text, todo; bool never; };
    QVector<Said> all;
    QStringList alt;   // peaks named with their alternatives: said at the species, no verdict on the spectrum
    for (const Region &r : s.regions) {
        const S line = base(r.name);
        if (r.names.note) {   // a remark at the species, no verdict
            a->remarks << (r.names.text.startsWith(line) ? r.names.text : r.name + ": " + r.names.text);
            if (r.names.alt) alt << S(r.names.text).replace(QRegularExpression("^Peak "), r.name + " peak ").replace(QRegularExpression("\\. Peak "), ". " + r.name + " peak ").section(QRegularExpression("(?<=\\.) (?![A-Z][a-z]? [0-9][spdf] peak )"), 0, 0);
            continue;
        }
        if (!r.names.text.isEmpty()) { all << Said{r.name, r.names.text, r.names.todo, r.names.never}; continue; }
        const S over = hiddenUnder(r), el = el0(line);
        if (!over.isEmpty()) all << Said{r.name, r.name + " hidden under " + over + ".", "Do not name " + S(el == "Al" ? "an " : "a ") + el + " compound from this line.", false};
    }
    if (all.isEmpty() && !alt.isEmpty() && a->species.level == Level::Ok) {   // the verdict first, then the names
        if (alt.size() > 2) alt = alt.mid(0, 2) << S("More in Details.");
        a->species.word = "Can be named with the alternatives given";
        a->species.text = (a->species.text == "No problem found." ? S() : a->species.text + " ") + alt.join(' ');
    }
    if (all.isEmpty()) return;
    std::stable_sort(all.begin(), all.end(), [](const Said &x, const Said &y) { return x.never > y.never; });
    QStringList first;
    for (Said &q : all) {
        if (!q.text.startsWith(base(q.line))) q.text = q.line + ": " + q.text;
        if (!q.todo.isEmpty() && !q.todo.contains(base(q.line)) && !q.todo.contains("this line")) q.todo = q.line + ": " + q.todo;
        a->names << q.text + (q.todo.isEmpty() ? S() : " " + q.todo);
        const int end = int(q.text.indexOf(". "));   // the first sentence; the rest is in the details
        if (!a->species.text.contains(q.line)) first << (end > 0 ? q.text.left(end + 1) : q.text);
    }
    if (first.size() > 2) first = first.mid(0, 2) << S("More in Details.");
    if (a->species.level == Level::Ok) a->species = {Level::Check, first.join(' '), all[0].todo};
    else if (!first.isEmpty()) a->species.text += " " + first.join(' ');
    if (a->species.todo.isEmpty()) a->species.todo = all[0].todo;
}

QPair<double, double> surveyArea(const QVector<QPair<double, double>> &points, double lo, double hi) {
    const Survey s(points, {}, {});
    return s.area(lo, hi);
}

QMap<QString, QPair<double, double>> overlapEnds(const QMap<QString, double> &at, const QVector<OverlapTerm> &terms, const QString &only) {
    // the overlaps are independent: one may be at its lowest share while another is at its highest. The at.% is monotonic in
    // each share where the shares of a line add to less than 1 and where they add to more (then they are scaled down to 1), but
    // not across: so the extremes lie at the corners and where the shares of a line add to exactly 1 with the others at an end
    QVector<int> use;
    for (int i = 0; i < terms.size(); ++i) if (only.isEmpty() || terms[i].line == only) use << i;
    const int n = std::min<int>(int(use.size()), 16);
    QMap<QString, QPair<double, double>> out;
    auto eval = [&](const QVector<double> &s, const QVector<double> &t) {
        QMap<QString, double> comp, much, sum;
        for (auto it = at.cbegin(); it != at.cend(); ++it) if (std::isfinite(it.value())) comp[it.key()] = it.value();
        for (int i : use) much[terms[i].line] += s[i];
        auto part = [&](int i) { return s[i] / std::max(1.0, much[terms[i].line]); };   // no more than the whole line
        for (int i : use) sum[terms[i].line] += part(i);
        for (int i : use) {
            const OverlapTerm &q = terms[i];
            comp[q.line] = at[q.line] * q.whole * (1 - sum[q.line]);
            if (!q.acquired) comp[q.main] = part(i) * at[q.line] * q.whole / t[i];   // not acquired: its atoms, from the share and the signal per atom
            else if (q.times > 1 && at.contains(q.main)) comp[q.main] = at[q.main] * q.times;   // one peak of the doublet: all of Ni (when Ni 2p counts, not Ni 3s)
        }
        double whole = 0;
        for (double v : comp) whole += v;
        for (auto it = comp.cbegin(); it != comp.cend(); ++it) {
            const double v = whole > 0 ? 100 * it.value() / whole : 0;
            auto o = out.find(it.key());
            if (o == out.end()) out.insert(it.key(), qMakePair(v, v));
            else o->first = std::min(o->first, v), o->second = std::max(o->second, v);
        }
    };
    for (int mask = 0; mask < (1 << n); ++mask) {
        QVector<double> s(terms.size(), 0), t(terms.size(), 1);
        for (int j = 0; j < use.size(); ++j) {
            const int k = (mask >> std::min(j, n - 1)) & 1;
            s[use[j]] = terms[use[j]].s[k], t[use[j]] = terms[use[j]].t[k];   // each term's share and signal per atom together
        }
        eval(s, t);
        for (int j : use) {   // this term takes what the others on its line leave of 1, when that lies within its range
            double rest = 1;
            for (int i : use) if (i != j && terms[i].line == terms[j].line) rest -= s[i];
            if (rest == s[j] || !(rest > std::min(terms[j].s[0], terms[j].s[1]) && rest < std::max(terms[j].s[0], terms[j].s[1]))) continue;
            QVector<double> s2 = s, t2 = t;
            s2[j] = rest;
            for (double tj : {terms[j].t[0], terms[j].t[1]}) t2[j] = tj, eval(s2, t2);
        }
    }
    return out;
}

QVector<QPair<double, double>> overlapShares(const QVector<OverlapTerm> &terms) {
    // a term's share of its line is lowest at its own lowest share with the others on the line at their highest, and highest
    // the other way round: the shares of one line together are no more than the whole line
    QVector<QPair<double, double>> out;
    for (int j = 0; j < terms.size(); ++j) {
        double lo = terms[j].s[0], hi = terms[j].s[1];
        for (int i = 0; i < terms.size(); ++i) if (i != j && terms[i].line == terms[j].line) lo += terms[i].s[1], hi += terms[i].s[0];
        out << qMakePair(terms[j].s[0] / std::max(1.0, lo), terms[j].s[1] / std::max(1.0, hi));
    }
    return out;
}

Assessment assess(const Sample &s, const TableMatch &table) {
    Assessment a = assessWith(s, table, countedLines(s, table.found ? &table.entry : nullptr));
    addSigma(&a, s);
    a.amountsBefore = a.amounts, a.speciesBefore = a.species;
    double lo = 1e9, hi = -1e9;
    for (const auto &p : s.survey) lo = std::min(lo, p.first), hi = std::max(hi, p.first);
    QScopedPointer<Survey> sv;
    if (s.survey.size() > 50 && lo <= 49 && hi >= 735) {
        QVector<Region> first;
        QMap<S, QVector<Component>> fit;
        for (const Region &r : s.regions) if (r.name == base(r.name)) first << r, fit[r.name] = r.components();
        sv.reset(new Survey(s.survey, first, fit));
    }
    addRanges(&a, sv.data());
    addLimits(&a, s, sv.data());
    QMap<S, Region::Said> said;   // what the Fit page says of the amounts: one statement on both pages
    for (const Region &r : s.regions) if (r.amount.use != Region::Said::None) said[base(r.name)] = r.amount;
    decideAmounts(&a, said);
    addPolymers(&a, s);
    addNames(&a, s);
    return a;
}

// one rule for the table, the headline and the JSON (docs/uncertainty.md, "What can be reported")
void decideAmounts(Assessment *a, const QMap<S, Region::Said> &said) {
    constexpr double Much = 0.2;   // 1 sigma above a fifth of the amount: a range, as on the Fit page
    QVector<TotalRow *> rows;
    QSet<S> cured;   // elements whose overlap the ranges take into account
    for (const auto &q : a->correctedFor) cured << (q.line == "Cu 3p" ? S("Al") : S("Li"));
    for (TotalRow &r : a->totals) if (std::isfinite(r.at) && std::isnan(r.alone)) rows << &r;
    for (TotalRow &r : a->totals)   // without an amount of its own
        if (!std::isfinite(r.at) && std::isfinite(r.lo)) r.use = TotalRow::Range, r.why = "Not measured. Estimated from the survey.";
        else if (!std::isfinite(r.at) && std::isfinite(r.limit)) r.use = TotalRow::Limit, r.why = "Not found in its scan.";
    const bool open = a->amounts.level != Level::Ok && std::none_of(rows.cbegin(), rows.cend(), [](const TotalRow *r) { return r->level != Level::Ok; });   // concerns all; second lines do not count
    for (TotalRow *r : rows) {
        const double rel = r->at > 0 ? r->sigma / r->at : NAN, x = r->at / 100;
        if (std::isfinite(rel) && x > 0 && x < 1) {   // an amount n that is wrong by q gives n(1+q) / (rest + n(1+q)): between 0 and 100 always
            const double q = 2 * rel / (1 - x);
            r->from = 100 * std::max(0.0, 1 - q) * x / (1 - x + std::max(0.0, 1 - q) * x), r->to = 100 * (1 + q) * x / (1 + q * x);
            if (r->own <= Much) r->from = 100 * x / (x + (1 - x) * (1 + q)), r->to = 100 * x / (x + (1 - x) * std::max(0.0, 1 - q));   // the rest is wrong, not this amount: it cannot be 0, and the rest may be smaller, too
        }
        const bool wide = rel > Much, wait = r->level == Level::Change, covered = std::isfinite(r->lo) && wait && [&] {
            const S who = r->text.section(" when ", 1).section(" is ", 0, 0).section(" are ", 0, 0);
            for (const S &e : S(who).replace(" and ", ", ").split(", ")) if (!cured.contains(e)) return false;
            return true;
        }();
        if (covered) r->use = TotalRow::Range, r->why = "Corrected for the overlap at " + S(cured.contains("Al") ? cured.size() > 1 ? "Al 2p and Li 1s" : "Al 2p" : "Li 1s") + ".";
        else if (std::isfinite(r->lo) && (r->level == Level::Ok || r->topic == "overlap")) r->use = TotalRow::Range, r->why = "Corrected for an overlapping line.";
        else if (wait || (open && r->level == Level::Ok)) r->use = TotalRow::CheckFirst, r->why = wait ? r->text : a->amounts.text;
        else if (r->level == Level::No) r->use = TotalRow::Not, r->why = r->text;
        else if (r->level == Level::Check) r->use = TotalRow::CheckFirst, r->why = r->text;
        else if (wide && r->own > Much) r->use = TotalRow::Range, r->why = "Uncertainty above a fifth of the amount.";
        else if (wide) r->use = TotalRow::Ratio;
        else r->use = TotalRow::Report, r->why = "No problem found.";
        if (const auto q = said.constFind(r->line); q != said.cend()) {   // our own fit: as its page says
            using U = Region::Said::Use;
            const S why = S(q->text).section(QRegularExpression("\\. "), 1, -1).remove(QRegularExpression("^Other backgrounds: [^%]*%\\. ?")).trimmed();   // after the amount itself and its other backgrounds
            if (q->use == U::Range && r->level != Level::No && r->level != Level::Check)   // a range does not settle what the checks found
                r->use = TotalRow::Range, r->from = q->from, r->to = q->to, r->lo = std::isfinite(r->lo) ? q->from : r->lo, r->hi = std::isfinite(r->hi) ? q->to : r->hi, r->range = fixed(q->from, 1) + "–" + fixed(q->to, 1), r->why = "With ± and other backgrounds, as on the Fit page.";
            else if (q->use == U::Check) r->use = TotalRow::CheckFirst, r->why = why.isEmpty() ? q->text : why;
            else if (q->use == U::Not) r->use = TotalRow::Not, r->why = why.isEmpty() ? q->text : why;
            if (q->use != U::Report) continue;
        }
        if (!std::isfinite(r->lo) && wide && r->own > Much) {
            if (r->from <= 0) {   // not shown to be there
                r->details = notEmpty(r->details, "Calculated: " + plusMinus(r->at, r->sigma) + " at.%, not significant.");
                if (r->sigmaStat > r->sigmaSys) { r->limit = r->to; if (r->use == TotalRow::Range) r->use = TotalRow::Limit, r->why = "Not above twice its uncertainty."; }
            }
        }
    }
    // the lines that are certain themselves: their ratio does not depend on the others
    QVector<int> sure;
    QStringList loose, names;
    for (const TotalRow *r : rows) {
        if (r->use == TotalRow::Report || r->use == TotalRow::Ratio) { if (const int i = int(a->sigma.lines.indexOf(r->line)); i >= 0) sure << i, names << el0(r->line); }
        else if (r->own > Much && r->use != TotalRow::CheckFirst) loose << el0(r->line);
    }
    loose.sort(), names.sort();
    const bool some = std::any_of(rows.cbegin(), rows.cend(), [](const TotalRow *r) { return r->use == TotalRow::Ratio; });
    double part = 0;
    for (int i : sure) part += a->sigma.at[i];
    QStringList ratios;
    for (TotalRow *r : rows) {
        const int i = int(a->sigma.lines.indexOf(r->line));
        if (!some || !sure.contains(i)) continue;
        if (sure.size() < 2 || loose.isEmpty()) {
            if (r->use == TotalRow::Ratio) r->use = TotalRow::Range, r->why = "Uncertain because the other amounts are.";
            continue;
        }
        const double y = a->sigma.at[i] / part;
        double var = 0;
        for (int p : sure) for (int q : sure) var += ((p == i) - y) * ((q == i) - y) * (a->sigma.statistical[p][q] + a->sigma.systematic[p][q]);
        r->ratio = 100 * y, r->ratioSigma = 100 * std::sqrt(std::max(0.0, var)) / part;
        if (r->use == TotalRow::Ratio) r->why = "± mostly from " + join(loose) + " in the sum. The ratio of " + join(names) + " can be reported.";
    }
    for (const TotalRow *r : rows) if (some && std::isfinite(r->ratio)) ratios << el0(r->line) + " " + plusMinus(r->ratio, r->ratioSigma);
    ratios.sort();
    // the headline
    QStringList yes, ranges, limits, nots, checks;
    for (const TotalRow *r : rows) switch (r->use) {
        case TotalRow::Report: if (ratios.isEmpty()) yes << el0(r->line); break;
        case TotalRow::Range: ranges << el0(r->line) + " " + atText(*r); break;
        case TotalRow::Limit: limits << el0(r->line) + " below " + least(r->limit); break;
        case TotalRow::Not: nots << el0(r->line); break;
        case TotalRow::CheckFirst: checks << el0(r->line); break;
        default: break;
    }
    for (QStringList *l : {&yes, &ranges, &limits, &nots, &checks}) l->sort();
    QStringList absent;
    for (const TotalRow *r : rows) if ((r->use == TotalRow::Range || r->use == TotalRow::Limit) && (std::isfinite(r->lo) ? !(r->lo > 0) : r->own > Much && !(r->from > 0))) absent << el0(r->line);
    absent.sort();
    if (!absent.isEmpty()) {
        const S t = join(absent) + " not proven: name no species of " + (absent.size() > 1 ? "them." : "it.");
        a->species.text = a->species.level == Level::Ok ? t : a->species.text + " " + t;
        if (a->species.level == Level::Ok) a->species.level = Level::Check;
    }
    const bool usable = !yes.isEmpty() || !ratios.isEmpty() || !ranges.isEmpty() || !limits.isEmpty();
    if (!usable || (ranges.isEmpty() && limits.isEmpty() && ratios.isEmpty() && nots.isEmpty() && checks.isEmpty() && a->amounts.level == Level::Ok)) return;
    QStringList t;
    if (!yes.isEmpty()) t << join(yes) + ": can be reported.";
    if (!ratios.isEmpty()) t << "Without " + join(loose) + ", can be reported: " + ratios.join(", ") + " at.%.";
    if (!ranges.isEmpty()) t << "Only a range: " + ranges.join(", ") + " at.%.";
    if (!limits.isEmpty()) t << "Only a limit: " + limits.join(", ") + " at.%.";
    if (!nots.isEmpty()) t << "Not " + join(nots) + ".";
    if (!checks.isEmpty()) t << "Check first: " + join(checks) + ".";
    if (a->amounts.level != Level::Ok || a->amounts.text.contains("No survey")) t << S(a->amounts.text).remove("No problem found. ");
    a->amounts.word = !yes.isEmpty() || !ratios.isEmpty() ? S("Report in part") : checks.isEmpty() && nots.isEmpty() && limits.isEmpty() ? S("Report as ranges") : ranges.isEmpty() && limits.isEmpty() ? S() : S("Only in part");
    a->amounts.level = Level::Check, a->amounts.text = t.join(' ');
    if (a->amounts.todo.isEmpty()) {
        QStringList count, fit;
        for (const TotalRow *r : rows) if (r->use == TotalRow::Range || r->use == TotalRow::Limit) (r->sigmaStat > r->sigmaSys ? count : fit) << r->line;
        count.sort(), fit.sort();
        a->amounts.todo = count.isEmpty() && fit.isEmpty() ? S("See the notes in the table.") : !count.isEmpty() ? "Count longer on " + join(count) + "." : "Check the background and the model of " + join(fit) + ".";
    }
}

QString answerWords(const Answer &a) { return a.word.isEmpty() ? answerWords(a.level) : a.word; }
QString answerWords(Level l) { return l == Level::No ? S("Do not report") : l == Level::Check ? S("Check first") : S("Can be reported"); }

namespace {
S loud(const S &t) {   // 'Do not use: ...' -> 'DO NOT USE: ...', so that the mark survives in a pasted table
    const auto k = t.indexOf(':');
    return k > 0 ? t.left(k).toUpper() + t.mid(k) : t.startsWith("Will change") ? "WILL CHANGE" + t.mid(11) : t;
}
S num(double v) { return std::isnan(v) ? S("–") : f1(v); }
}  // namespace
static S noteOnly(const TotalRow &r);
QString noteText(const TotalRow &r) {   // and which factor, for a first line measured alone
    const S t = noteOnly(r);
    return r.factor.isEmpty() ? t : t + (t.isEmpty() ? S() : S(" ")) + r.factor;
}
static S noteOnly(const TotalRow &r) {   // with a corrected range the row can be used
    if ((r.use == TotalRow::Range || r.use == TotalRow::Limit || r.use == TotalRow::Ratio) && r.level <= Level::Change) return r.why;
    if ((r.use == TotalRow::CheckFirst || r.use == TotalRow::Not) && r.level == Level::Ok && !r.why.isEmpty()) return r.why;   // the Fit page found what the checks did not
    if (std::isfinite(r.lo) && r.text.startsWith("Check: ") && r.use == TotalRow::Range) return "Corrected range: " + r.text.mid(7);
    return std::isfinite(r.lo) && r.text.startsWith("Do not use: ") ? "Corrected range: " + r.text.mid(12) : r.text;
}
QString atText(const TotalRow &r) {
    if (!r.range.isEmpty()) return r.range;
    if (std::isfinite(r.lo) && std::isnan(r.alone)) return span(r.lo, r.hi);
    if (std::isfinite(r.limit)) return "< " + least(r.limit);
    if (std::isnan(r.alone) && std::isfinite(r.from) && (r.use == TotalRow::Range || r.sigma > 0.5 * r.at)) return span(r.from, r.to);
    return std::isnan(r.alone) ? plusMinus(r.at, r.sigma) : "(" + f1(r.alone) + ")";
}
namespace {
S rowsText(const Assessment &a) {
    const bool tab = std::any_of(a.totals.cbegin(), a.totals.cend(), [](const TotalRow &r) { return !std::isnan(r.table); });
    S o = S("Line\tat.%\t") + (tab ? "at.% in your table\t" : "") + "Note\n";
    for (const TotalRow &r : a.totals) o += r.line + "\t" + atText(r) + "\t" + (tab ? num(r.table) + "\t" : S()) + loud(noteText(r)) + "\n";
    return a.sigmaText.isEmpty() ? o : o + a.sigmaText + "\n";
}
}  // namespace

QString amountsTable(const Assessment &a) { return a.sample + ": " + answerWords(a.amounts) + ". " + withTodo(a.amounts) + "\n" + rowsText(a); }

QString limitsText(const Assessment &a) {
    QStringList l;
    for (const auto &q : a.limits) l << el0(q.line) + " " + least(q.at);
    return l.isEmpty() ? S() : "At most, in at.%: " + l.join(", ") + ".";
}

QString answersText(const Assessment &a) {
    S o = a.sample + "\nAMOUNTS: " + answerWords(a.amounts) + ". " + withTodo(a.amounts) + "\nSPECIES: " + answerWords(a.species) + ". " + withTodo(a.species) + "\n"
        + a.checked + "\n\n" + rowsText(a);
    static const QVector<QPair<S, S>> parts{{"sample", "Sample"}, {"line", "Lines"}, {"component", "Peaks"}, {"band", "Overlaps"}, {"survey", "Survey"}};
    for (const auto &p : parts) {
        bool head = false;
        for (const Mark &m : a.marks) {
            if (m.place != p.first) continue;
            if (!head) o += "\n" + p.second + "\n", head = true;
            o += "  ";
            if (!m.line.isEmpty()) o += (p.first == "component" ? m.component : m.line) + (p.first == "band" ? " " + f0(m.from) + "–" + f0(m.to) + " eV" : S()) + ": ";
            const bool range = p.first == "band" && a.corrected.contains(m.line);   // its amount is given as a range
            o += (range ? "Corrected" : m.level == Level::No ? "Do not use" : m.level == Level::Check ? "Check" : "Will change") + S(". ") + m.text + "\n";
        }
    }
    for (const S &n : a.names) o += "\nSpecies: " + n + "\n";
    if (!a.notes.isEmpty() || !a.remarks.isEmpty()) o += "\nAlso seen\n  " + (a.notes + a.remarks).join("\n  ") + "\n";
    if (!a.polymers.isEmpty()) o += "\nPolymers\n", std::for_each(a.polymers.cbegin(), a.polymers.cend(), [&](const auto &q) { o += "  " + q.text + "\n"; });
    if (!a.limits.isEmpty()) o += "\nNot seen in the survey\n  " + limitsText(a) + "\n";
    return o;
}

QJsonObject toJson(const Assessment &a) {
    auto lev = [](Level l) { return l == Level::No ? S("no") : l == Level::Check ? S("check") : l == Level::Change ? S("change") : S("ok"); };
    auto n = [](double v) { return std::isnan(v) ? QJsonValue() : QJsonValue(v); };
    QJsonArray ms, ts;
    for (const Mark &m : a.marks)
        ms << QJsonObject{{"place", m.place}, {"level", lev(m.level)}, {"line", m.line}, {"component", m.component}, {"partner", m.partner}, {"distance", n(m.distance)},
                          {"from", n(m.from)}, {"to", n(m.to)}, {"element", m.element}, {"text", m.text}, {"details", m.details}, {"topic", m.topic},
                          {"other", m.other}, {"share", m.share}, {"basis", m.basis}, {"todo", m.todo}};
    for (const TotalRow &r : a.totals) {
        QJsonObject o{{"line", r.line}, {"at", n(r.at)}, {"table", n(r.table)}, {"level", lev(r.level)}, {"text", r.text}, {"details", r.details}, {"topic", r.topic}};
        if (!std::isnan(r.sigma)) o["sigma"] = r.sigma, o["sigma_statistical"] = r.sigmaStat, o["sigma_systematic"] = r.sigmaSys;
        if (!std::isnan(r.alone)) o["at_alone"] = r.alone, o["counted_from"] = r.counted;   // a second line of an element, not in the 100 at.%
        if (!r.factor.isEmpty()) o["factor"] = r.factor;
        if (std::isfinite(r.lo)) o["range"] = QJsonArray{r.lo, r.hi};
        if (std::isfinite(r.limit)) o["limit"] = r.limit;
        if (std::isfinite(r.from)) o["within_2_sigma"] = QJsonArray{r.from, r.to};
        if (std::isfinite(r.ratio)) o["at_among_certain"] = r.ratio, o["sigma_among_certain"] = r.ratioSigma;
        static const char *const uses[] = {"none", "yes", "ratio", "range", "limit", "check", "no"};
        o["element"] = el0(r.line), o["report"] = S(uses[r.use]), o["report_as"] = r.use == TotalRow::NoAmount && !std::isfinite(r.limit) && !std::isfinite(r.lo) ? S() : atText(r), o["report_why"] = r.why, o["note"] = noteText(r);
        ts << o;
    }
    QJsonArray over;
    for (const auto &q : a.correctedFor) over << QJsonObject{{"line", q.line}, {"shares", QJsonArray{q.low, q.high}}, {"times", QJsonArray{q.timesLow, q.timesHigh}}, {"whole", q.whole}};
    QJsonObject ends;
    for (auto it = a.corrected.cbegin(); it != a.corrected.cend(); ++it) ends[it.key()] = QJsonArray{it.value().first, it.value().second};
    QJsonObject expl;
    for (auto it = a.explained.cbegin(); it != a.explained.cend(); ++it) expl[it.key()] = it.value();
    QJsonArray stat, sys;
    for (const auto &r : a.sigma.statistical) { QJsonArray q; for (double v : r) q << v; stat << q; }
    for (const auto &r : a.sigma.systematic) { QJsonArray q; for (double v : r) q << v; sys << q; }
    const QJsonObject unc{{"lines", QJsonArray::fromStringList(a.sigma.lines)}, {"covariance_statistical", stat}, {"covariance_systematic", sys}, {"text", a.sigmaText}};
    auto ans = [&](const Answer &w) { return QJsonObject{{"level", lev(w.level)}, {"text", w.text}, {"todo", w.todo}}; };
    auto said = [&](const Answer &w) { QJsonObject o = ans(w); o["heading"] = answerWords(w); return o; };
    QJsonArray poly;
    for (const auto &q : a.polymers) {
        QJsonObject o{{"name", q.name}, {"verdict", q.verdict}, {"why", q.why}, {"other_causes", q.other}, {"text", q.text}};
        if (std::isfinite(q.be)) o["line"] = "C 1s", o["energy"] = q.be, o["at"] = QJsonArray{q.lo, q.hi};
        poly << o;
    }
    QJsonObject lim;
    for (const auto &l : a.limits) lim[l.line] = l.at;
    return {{"sample", a.sample}, {"polymers", poly}, {"species_notes", QJsonArray::fromStringList(a.names)}, {"species_remarks", QJsonArray::fromStringList(a.remarks)}, {"checks", QJsonObject{{"amounts", ans(a.amountsBefore)}, {"species", ans(a.speciesBefore)}}}, {"limits", lim}, {"uncertainty", unc}, {"explained", expl}, {"corrected_for", over}, {"corrected", ends}, {"amounts", said(a.amounts)},
            {"species", said(a.species)}, {"checked", a.checked}, {"notes", QJsonArray::fromStringList(a.notes)}, {"marks", ms}, {"totals", ts}};
}

}  // namespace xps
