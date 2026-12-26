#include "core/assess.h"
#include "core/checks.h"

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
// the two are 20, 17 and 15 eV apart, a satellite at most 13 eV from its peak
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
    QPair<double, double> area(double lo, double hi) const {   // above a Shirley background, and its noise
        const auto y = cut(lo, hi);
        const int n = int(y.size());
        if (n < 8) return {0, 0};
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
        return {sum * step, noise(lo, hi) * std::sqrt(double(n)) * step};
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
    QMap<S, double> factors = rsf();   // the factors in use; the instrument's own for lines they lack
    for (auto it = instrumentRsf().cbegin(); it != instrumentRsf().cend(); ++it) if (!factors.contains(it.key())) factors[it.key()] = it.value();
    auto mark = [&](const S &place, Level level, const S &line, const S &text, const S &details, const S &topic) -> Mark & {
        Mark m;
        m.place = place, m.level = level, m.line = line, m.text = text, m.details = details, m.topic = topic;
        marks << m;
        return marks.last();
    };
    QVector<Region> first;
    QMap<S, QVector<Component>> fit;
    QMap<S, const Region *> regs;
    QSet<S> measured;
    for (const Region &r : smp.regions) {
        measured << el0(r.name);
        if (r.hasFit() && r.fitted().size() < 5) continue;
        if (r.name == base(r.name)) first << r;
        fit[r.name] = r.components();
        regs[r.name] = &r;
        for (const Component &c : fit[r.name]) if (const S o = orbitalOf(c.name, r.name); S("spdf").contains(o.back())) measured << el0(o);   // Auger lines measure nothing
    }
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
    auto newRow = [&](const S &l) { TotalRow r; r.line = l, r.at = at.value(l, NAN), r.table = have.value(l, NAN); if (alone.contains(l)) r.alone = alone[l], r.counted = counted[el0(l)]; return r; };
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
    QMap<S, double> rough = factors;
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
    if (const Region *q = regs.value("Ni 2p")) {   // unless this scan has a component for it or lies beside its energies; a scan elsewhere says nothing about this one
        for (const Component &c : fit.value(q->name)) niOpen &= orbitalOf(c.name, q->name) != "F KLL";
        double lo = INFINITY, hi = -INFINITY;
        for (int i : q->fitted()) lo = std::min(lo, q->be[i]), hi = std::max(hi, q->be[i]);
        for (const Band &b : bands) if (S(b.other) == "F KLL") niOpen &= !(b.b1 < lo || b.b0 > hi);
        niOpen &= !q->other("F KLL");
    }
    QSet<S> doubted;   // lines of which that has been said
    for (const Band &b : bands) {
        const S el = b.el, line = b.line, other = b.other, main = el + " 2p";
        const Region *r = regs.value(line);
        if (!r || r->fitted().isEmpty() || fit[line].isEmpty() || !present.contains(el)) continue;
        double lo = INFINITY, hi = -INFINITY;
        for (int i : r->fitted()) lo = std::min(lo, r->be[i]), hi = std::max(hi, r->be[i]);
        if (b.b1 + (other == "Ni 3p" && line == "Al 2p" ? 2 : 0) < lo || b.b0 > hi) continue;
        bool fitted = false;   // the fit has a component for it
        for (const Component &c : fit[line]) fitted |= orbitalOf(c.name, line) == other;
        if (fitted && !r->other(other)) continue;
        const Region::Other *own = r->other(other);   // our own fit: this line was fitted and is in the background
        const bool lmm = other.endsWith("LMM");
        if ((lmm || other.endsWith("KLL")) && (rays == "Mg" || rays == "other")) continue;   // the Auger line lies elsewhere
        const Found sf = seen.value(el);
        const bool hasMain = areas.value(main) > 0, known = sigmas().contains(el) && !(lmm && line != "Mn 2p");   // known: its share can be calculated from 2p
        bool half = false;
        double full = areas.value(main), times = 1;
        if (halves().contains(el) && hasMain) {   // a scan or fit of one peak of the doublet only: the other from the cross-sections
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
        Gap gap = al || far ? gapOf(*r, fit[line], place) : Gap();
        if (other == "Cu 3p" && present.contains("Ni")) gap.whole -= gapOf(*r, fit[line], Band{"Ni", "Al 2p", "Ni 3p", 67, 69.5}).here;   // that is Ni 3p, not Al
        QPair<double, double> fraction{1, 1};
        if (far) {
            gap.whole -= gap.here;   // Ni 3p left out of the fit does no harm
            double a = INFINITY, z = -INFINITY;
            for (const Component &c : fit[line]) if (orbitalOf(c.name, line) == line && c.area > 0) a = std::min(a, c.centre), z = std::max(z, c.centre);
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
            const double scale = factors[main] / factors[line];
            const auto e = tens(s0, s1);
            if (!soft && (!far || hasMain))   // with F KLL in Ni 2p the amount of Ni is open too; the tail of Ni 3p alone says little about it
                taken << Taken{el, other, main, line, {e.first >= 10 ? e.first / 100.0 : 0.0, e.second >= 10 ? e.second / 100.0 : 0.0}, {r0 * scale * fraction.first, r1 * scale * fraction.second}, gap.whole, el == "Ni" ? times : 1, s1 > 0.05};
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
        for (const Component &c : fit[line])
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
    QMap<S, QPair<double, double>> much;   // the shares of one line together: no more than the whole line
    for (const Taken &q : taken) much[q.line].first += q.s[0], much[q.line].second += q.s[1];
    auto part = [&](const Taken &q, int k) { return q.s[k] / std::max(1.0, k ? much[q.line].second : much[q.line].first); };
    auto compose = [&](const S &only) {   // only: this line alone corrected
        QMap<S, QPair<double, double>> out;
        for (int k = 0; k < 2; ++k) {
            double whole = 0;
            QMap<S, double> comp, sum;
            for (auto it = at.cbegin(); it != at.cend(); ++it) if (std::isfinite(it.value())) comp[it.key()] = it.value();
            for (const Taken &q : taken) sum[q.line] += part(q, k);
            for (const Taken &q : taken) {
                if (!only.isEmpty() && q.line != only) continue;
                comp[q.line] = at[q.line] * q.whole * (1 - sum[q.line]);
                bool there = areas.value(q.main) > 0;   // or counted from another of its lines
                for (auto it = at.cbegin(); it != at.cend(); ++it) there |= el0(it.key()) == q.el;
                if (!there) comp[q.main] = part(q, k) * at[q.line] * q.whole / q.t[k];   // not acquired: its atoms, from the share and the signal per atom
                else if (areas.value(q.main) > 0 && q.times > 1) comp[q.main] = at[q.main] * q.times;   // one peak of the doublet: all of Ni
            }
            for (double v : comp) whole += v;
            for (auto it = comp.cbegin(); it != comp.cend(); ++it) (k ? out[it.key()].second : out[it.key()].first) = whole > 0 ? 100 * it.value() / whole : 0;
        }
        return out;
    };
    if (!taken.isEmpty()) ends = compose(S());
    A.corrected = ends;
    for (const Taken &q : taken) A.correctedFor << Assessment::Overlap{q.other, part(q, 0), part(q, 1), q.t[0], q.t[1], q.whole};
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
            for (int i : lad.main[line]) {
                const Component &c = fit[line][i];
                int best = -1;
                double off = 0;
                for (int k : lad.main[line]) {
                    const double o = std::abs(c.centre - fit[line][k].centre - lad.g);
                    if (o <= 0.2 && (best < 0 || o < off)) best = k, off = o;
                }
                if (best < 0) continue;
                const Component &q = fit[line][best];
                Mark &m = mark("component", N, line, "May be " + shortName(q.name, line, q.centre) + ", shifted " + f1(c.centre - q.centre) + " eV by charging.", ladFull, "charging");
                m.component = c.name, m.partner = q.name, m.distance = f1(c.centre - q.centre).toDouble();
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
    for (auto it = areas.cbegin(); it != areas.cend(); ++it) if (it.value() > 0 && rsf().contains(it.key())) lines[el0(it.key())] << it.key();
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

Assessment assess(const Sample &s, const TableMatch &table) { return assessWith(s, table, countedLines(s, table.found ? &table.entry : nullptr)); }

QString answerWords(Level l) { return l == Level::No ? S("Do not report") : l == Level::Check ? S("Check first") : S("Can be reported"); }

namespace {
S loud(const S &t) {   // 'Do not use: ...' -> 'DO NOT USE: ...', so that the mark survives in a pasted table
    const auto k = t.indexOf(':');
    return k > 0 ? t.left(k).toUpper() + t.mid(k) : t.startsWith("Will change") ? "WILL CHANGE" + t.mid(11) : t;
}
S num(double v) { return std::isnan(v) ? S("–") : f1(v); }
}  // namespace
QString atText(const TotalRow &r) { return std::isnan(r.alone) ? num(r.at) : "(" + f1(r.alone) + ")"; }
namespace {
S rowsText(const Assessment &a) {
    const bool tab = std::any_of(a.totals.cbegin(), a.totals.cend(), [](const TotalRow &r) { return !std::isnan(r.table); });
    S o = S("Line\tat.%\t") + (tab ? "at.% in your table\t" : "") + "Note\n";
    for (const TotalRow &r : a.totals) o += r.line + "\t" + atText(r) + "\t" + (tab ? num(r.table) + "\t" : S()) + loud(r.text) + "\n";
    return o;
}
}  // namespace

QString amountsTable(const Assessment &a) { return a.sample + ": " + answerWords(a.amounts.level) + ". " + withTodo(a.amounts) + "\n" + rowsText(a); }

QString answersText(const Assessment &a) {
    S o = a.sample + "\nAMOUNTS: " + answerWords(a.amounts.level) + ". " + withTodo(a.amounts) + "\nSPECIES: " + answerWords(a.species.level) + ". " + withTodo(a.species) + "\n"
        + a.checked + "\n\n" + rowsText(a);
    static const QVector<QPair<S, S>> parts{{"sample", "Sample"}, {"line", "Lines"}, {"component", "Peaks"}, {"band", "Overlaps"}, {"survey", "Survey"}};
    for (const auto &p : parts) {
        bool head = false;
        for (const Mark &m : a.marks) {
            if (m.place != p.first) continue;
            if (!head) o += "\n" + p.second + "\n", head = true;
            o += "  ";
            if (!m.line.isEmpty()) o += (p.first == "component" ? m.component : m.line) + (p.first == "band" ? " " + f0(m.from) + "–" + f0(m.to) + " eV" : S()) + ": ";
            o += (m.level == Level::No ? "Do not use" : m.level == Level::Check ? "Check" : "Will change") + S(". ") + m.text + "\n";
        }
    }
    if (!a.notes.isEmpty()) o += "\nAlso seen\n  " + a.notes.join("\n  ") + "\n";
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
        if (!std::isnan(r.alone)) o["at_alone"] = r.alone, o["counted_from"] = r.counted;   // a second line of an element, not in the 100 at.%
        ts << o;
    }
    QJsonArray over;
    for (const auto &q : a.correctedFor) over << QJsonObject{{"line", q.line}, {"shares", QJsonArray{q.low, q.high}}, {"times", QJsonArray{q.timesLow, q.timesHigh}}, {"whole", q.whole}};
    QJsonObject ends;
    for (auto it = a.corrected.cbegin(); it != a.corrected.cend(); ++it) ends[it.key()] = QJsonArray{it.value().first, it.value().second};
    QJsonObject expl;
    for (auto it = a.explained.cbegin(); it != a.explained.cend(); ++it) expl[it.key()] = it.value();
    return {{"sample", a.sample}, {"explained", expl}, {"corrected_for", over}, {"corrected", ends}, {"amounts", QJsonObject{{"level", lev(a.amounts.level)}, {"text", a.amounts.text}, {"todo", a.amounts.todo}}},
            {"species", QJsonObject{{"level", lev(a.species.level)}, {"text", a.species.text}, {"todo", a.species.todo}}}, {"checked", a.checked}, {"notes", QJsonArray::fromStringList(a.notes)}, {"marks", ms}, {"totals", ts}};
}

}  // namespace xps
