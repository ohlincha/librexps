#include "core/checks.h"
#include "core/summary.h"

#include <QRegularExpression>
#include <QSet>
#include <algorithm>

namespace xps {

// spin-orbit splitting (eV) and area ratio; checked against the Thermo Fisher XPS reference pages
// (thermofisher.com ... learning-center/periodic-table/<group>/<element>.html: P 2p 0.87, Si 2p 0.63, S 2p 1.16, Mn 2p metal 11.2).
// Mn 2p of the oxides 11.8: NIST XPS Database (SRD 20), MnO2, doublet separation 11.80 eV, from Oku, Hirokawa & Ikeda,
// J. Electron Spectrosc. Relat. Phenom. 7 (1975) 465, doi:10.1016/0368-2048(75)85010-9
const QMap<QString, Doublet> &doubletTable() {
    static const QMap<QString, Doublet> t{
        {"P 2p", {0.87, 0.5}}, {"Al 2p", {0.44, 0.5}}, {"Si 2p", {0.63, 0.5}}, {"S 2p", {1.16, 0.5}},
        {"Cu 2p", {19.8, 0.5}}, {"Fe 2p", {13.1, 0.5}}, {"Ni 2p", {17.3, 0.5}}, {"Co 2p", {15.0, 0.5}},
        {"Mn 2p", {11.8, 0.5}}, {"V 2p", {7.4, 0.5}}, {"Ti 2p", {5.7, 0.5}}, {"Nb 3d", {2.78, 0.667}},
        {"W 4f", {2.17, 0.75}}, {"Bi 4f", {5.3, 0.75}}, {"Cd 3d", {6.8, 0.667}}, {"K 2p", {2.8, 0.5}},
        {"Cl 2p", {1.6, 0.5}}, {"Ca 2p", {3.5, 0.5}}, {"Zn 2p", {23.0, 0.5}}, {"Br 3d", {1.04, 0.667}}, {"I 3d", {11.5, 0.667}},
        {"Zr 3d", {2.4, 0.667}}, {"Mo 3d", {3.15, 0.667}}};
    return t;
}

Doublet doubletAt(const QString &orb, double be) {
    const Doublet d = doubletTable().value(orb, Doublet{0, 0});
    return orb == QLatin1String("Mn 2p") && std::isfinite(be) && be < 639.8 ? Doublet{11.2, d.ratio} : d;
}

const QSet<QString> &elements() {
    static const QSet<QString> kElements = [] {
    QSet<QString> s;
    for (const QString &e : QStringLiteral("H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga "
                                           "Ge As Se Br Rb Sr Y Zr Nb Mo Ru Rh Pd Ag Cd In Sn Sb Te I Cs Ba La Ce Hf Ta W Re Ir "
                                           "Pt Au Hg Pb Bi").split(QLatin1Char(' ')))
        s.insert(e);
    return s;
    }();
    return kElements;
}

const QSet<QString> &periodicTable() {   // Z = 1 to 103, the same list as PERIODIC in librexps.py: which names are lines (linePart)
    static const QSet<QString> kAll = [] {
        QSet<QString> s;
        for (const QString &e : QStringLiteral("H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se "
                                               "Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb "
                                               "Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm "
                                               "Bk Cf Es Fm Md No Lr").split(QLatin1Char(' ')))
            s.insert(e);
        return s;
    }();
    return kAll;
}

namespace {

void add(QVector<Finding> &out, Finding::Level l, const QString &where, const QString &what, const QString &todo, const QString &means = QString(), const QString &topic = QString()) {
    out.append(Finding{l, where, what, todo, means, topic});
}

}  // namespace

// a line written 'K2p', 'K2p3/2' or 'K 2p3/2' at the start of a name -> 'K 2p', 'K 2p 3/2'; other names as they are
QString spaced(const QString &name) {
    static const QRegularExpression re(QStringLiteral("^\\s*([A-Z][a-z]?)(\\s*)([0-9][spdf])([0-9]/2)?(?=\\s|$)"));
    const auto m = re.match(name);
    if (!m.hasMatch() || !elements().contains(m.captured(1)) || (!m.captured(2).isEmpty() && m.captured(4).isEmpty())) return name;
    return m.captured(1) + QLatin1Char(' ') + m.captured(3) + (m.captured(4).isEmpty() ? QString() : QLatin1Char(' ') + m.captured(4)) + name.mid(m.capturedEnd(0));
}

QString orbitalOf(const QString &comp, const QString &region) {   // linePart: the one reading of names ("K 2p3 / 2 A", "K\t2p 3/2 A" are K 2p)
    static const QRegularExpression auger(QStringLiteral("^((?:Ni|Co) LMM|F KLL)( |$)"));   // the Auger lines that overlap a measured line
    if (const LinePart p = linePart(comp); !p.line.isEmpty()) return p.line;
    const auto m = auger.match(comp.simplified());
    return m.hasMatch() ? m.captured(1) : regionLine(region);
}

const QMap<QString, Sigma> &sigmas() {
    static const QMap<QString, Sigma> m{{"Mn", {4.74 + 9.17, 0.485 + 0.938, 641.0, 49.0}}, {"Fe", {5.60 + 10.82, 0.569 + 1.10, 711.0, 55.0}},
                                  {"Co", {6.54 + 12.62, 0.660 + 1.27, 780.0, 60.5}}, {"Ni", {7.57 + 14.61, 0.757 + 1.46, 855.0, 67.5}},
                                  {"Cu", {8.66 + 16.73, 0.848 + 1.63, 933.0, 75.0}}};
    return m;
}
QString xrays(const QVector<Region> &regions) {
    for (const Region &r : regions)
        if (std::isfinite(r.photon)) return std::abs(r.photon - 1486.6) < 30 ? QStringLiteral("Al") : std::abs(r.photon - 1253.6) < 30 ? QStringLiteral("Mg") : QStringLiteral("other");
    return {};
}

QMap<QString, DoubletPairs> doubletPairs(const QVector<Component> &cs, const QString &region) {
    QMap<QString, QVector<int>> groups;
    for (int i = 0; i < cs.size(); ++i) groups[orbitalOf(cs[i].name, region)] << i;
    QMap<QString, DoubletPairs> out;
    for (auto g = groups.cbegin(); g != groups.cend(); ++g) {
        const QString orb = g.key();
        if (!doubletTable().contains(orb)) continue;
        const double split = doubletTable()[orb].split, win = std::max(1.5, 0.25 * split);
        const QChar l = orb.back();
        const QString j1 = l == 'p' ? "3/2" : l == 'd' ? "5/2" : "7/2", j2 = l == 'p' ? "1/2" : l == 'd' ? "3/2" : "5/2";
        auto tail = [&](int i) { return cs[i].name.startsWith(orb) ? cs[i].name.mid(orb.size()) : cs[i].name; };
        QVector<int> mains, parts, freeIdx;
        for (int i : g.value()) {
            if (tail(i).contains(j1)) mains << i;
            else if (tail(i).contains(j2)) parts << i;
            else freeIdx << i;
        }
        struct C { double d; int a, b; };
        QVector<C> cand;
        for (int a : mains)
            for (int b : parts)
                if (const double s = doubletAt(orb, cs[a].centre).split; std::abs(cs[b].centre - cs[a].centre - s) <= win) cand << C{std::abs(cs[b].centre - cs[a].centre - s), a, b};
        std::sort(cand.begin(), cand.end(), [](const C &x, const C &y) { return x.d < y.d; });
        DoubletPairs p;
        QSet<int> used;
        for (const C &c : cand)
            if (!used.contains(c.a) && !used.contains(c.b)) p.pairs << qMakePair(c.a, c.b), used << c.a << c.b;
        for (int a : mains)
            if (!used.contains(a)) p.lone << a;
        std::sort(freeIdx.begin(), freeIdx.end(), [&](int x, int y) { return cs[x].centre < cs[y].centre; });
        for (int j = 0; j + 1 < freeIdx.size();) {
            const int a = freeIdx[j], b = freeIdx[j + 1];
            if (cs[b].centre > cs[a].centre && std::abs(cs[b].centre - cs[a].centre - doubletAt(orb, cs[a].centre).split) <= win) p.pairs << qMakePair(a, b), j += 2;
            else ++j;
        }
        out[orb] = p;
    }
    return out;
}

namespace {

QString f1(double v) { return fixed(v, 1); }

// Na KLL (Auger) with Al Kα, "about 535 eV" (Thermo Fisher XPS reference pages, O), before charge referencing
constexpr double AugerFrom = 534.5, AugerTo = 538.5;
bool isAuger(double be) { return be >= AugerFrom && be <= AugerTo; }

void findAuger(QVector<Region> &regions) {
    const bool na = std::any_of(regions.cbegin(), regions.cend(), [](const Region &r) { return base(r.name).section(' ', 0, 0) == QLatin1String("Na") && (r.hasFit() ? !r.comps.isEmpty() : !r.lumps().isEmpty()); });
    for (Region &r : regions) {
        r.auger = NAN;
        const QString rays = xrays({r});   // with other X-rays Na KLL lies elsewhere
        if (!na || base(r.name) != QLatin1String("O 1s") || !r.hasFit() || !(rays.isEmpty() || rays == QLatin1String("Al"))) continue;
        double net = 0, a = 0;
        for (int i : r.fitted()) net += (r.spec[i] - r.bg[i]) * r.step;
        for (const auto &l : r.lumps()) if (isAuger(l.be)) a += l.area;
        if (net > 0 && a / net > 0.02) r.auger = AugerFrom;
    }
}

void checkRegion(const Region &r, const QVector<Component> &comps, QVector<Finding> &out) {
    const QVector<int> fit = r.fitted();
    if (fit.isEmpty()) return;
    QStringList empty;
    for (int k = 0; k < r.comps.size(); ++k)
        if (!std::isfinite(r.component(k).centre)) empty << r.comps[k].first;
    if (!empty.isEmpty())
        add(out, Finding::Warning, r.name, QStringLiteral("No intensity above the background in %1.").arg(empty.join(QStringLiteral(", "))),
            QStringLiteral("Remove the empty components or fit them again."), QStringLiteral("No effect on the numbers."), QStringLiteral("empty"));
    double net = 0;
    for (int i : fit) net += r.spec[i] - r.bg[i];
    net *= r.step;
    QVector<Region::Lump> found = r.lumps();
    std::sort(found.begin(), found.end(), [](const auto &a, const auto &b) { return a.area > b.area; });
    if (std::isfinite(r.auger)) {
        QVector<Region::Lump> rest;
        double top = NAN;
        for (const auto &l : found) {
            if (!isAuger(l.be)) { rest << l; continue; }
            if (std::isnan(top)) top = l.be;
            net -= l.area;
        }
        add(out, Finding::Note, r.name, QStringLiteral("The peak near %1 eV is probably Na KLL (Auger), not O. Do not count it as O.").arg(f1(top)),
            QStringLiteral("Compare with Na 1s, or fit as Na KLL. Do not name it an O species."),
            QStringLiteral("Counted as O, it makes the O 1s amount too high."), QStringLiteral("auger"));
        found = rest;
    }
    double left = 0;
    for (const auto &l : found) left += l.area;
    QStringList w;
    for (int k = 0; k < std::min(3, int(found.size())); ++k) w << QStringLiteral("%1 eV (%2σ)").arg(f1(found[k].be)).arg(fixed(found[k].z, 0));
    const QString where = w.join(QStringLiteral(", "));
    if (!r.hasFit()) {
        if (!found.isEmpty())
            add(out, Finding::Warning, r.name, QStringLiteral("Not fitted, but a peak above the noise: %1.").arg(where),
                QStringLiteral("Fit it or name it. Do not report it as below detection limit."), QStringLiteral("Clear peak not reported. Every other at.% is too high."), QStringLiteral("unfitted"));
        else add(out, Finding::Note, r.name, QStringLiteral("Measured, not fitted; no peak above the noise."), QStringLiteral("Report as below detection limit."), QStringLiteral("No measurable signal."), QStringLiteral("detection"));
        return;
    }
    if (net > 0 && left / net > 0.08)
        add(out, Finding::Warning, r.name, QStringLiteral("%1 % of the signal above background is not fitted (at %2).").arg(fixed(100 * left / net, 0)).arg(where),
            QStringLiteral("Add the missing component, or state why it is left out."), QStringLiteral("This at.% is too low, the others are too high."), QStringLiteral("unfitted"));
    if (std::isfinite(r.exposure) && !comps.isEmpty() && net > 0) {
        int i = fit[0];
        for (int q : fit)
            if (r.env[q] - r.bg[q] > r.env[i] - r.bg[i]) i = q;
        const double snr = (r.env[i] - r.bg[i]) / r.sigma(i);
        double var = 0;
        for (int q : fit) var += r.sigma(q) * r.sigma(q);
        const double err = std::sqrt(var) * r.step / net;
        if (snr < 10)
            add(out, Finding::Warning, r.name,
                QStringLiteral("Weak signal: main peak %1× the noise per point, area ±%2 %%3")
                    .arg(fixed(snr, 0)).arg(fixed(100 * err, 0))
                    .arg(comps.size() > 2 ? QStringLiteral(". Fit follows the noise with %1 components.").arg(comps.size()) : QStringLiteral(". Fit follows the noise.")),
                QStringLiteral("Count longer, or report a trace: one peak or doublet of fixed width."), QStringLiteral("Use only the total with its ±, not the components or their positions."), QStringLiteral("weak"));
    }
    const double chi = r.chi2();
    if (chi > 4) {
        // strong lines count so well that the shape of a good fit's peaks already shows: only a deviation that matters is a warning
        double high = 0, dev = 0;
        QVector<double> res;
        double sum = 0, least = 0, most = 0;   // the largest area of the residual over neighbouring points
        for (int i : fit) {
            high = std::max(high, r.env[i] - r.bg[i]);
            if (!(r.be[i] >= r.auger && r.be[i] <= r.auger + 4)) res << r.spec[i] - r.env[i], sum += res.last() * r.step, least = std::min(least, sum), most = std::max(most, sum);
        }
        for (int j = 1; j + 1 < res.size(); ++j) dev = std::max(dev, std::sqrt((res[j - 1] * res[j - 1] + res[j] * res[j] + res[j + 1] * res[j + 1]) / 3));
        dev = high > 0 ? dev / high : 1.0;
        const bool small = dev < 0.05;
        add(out, small ? Finding::Note : Finding::Warning, r.name,
            QStringLiteral("Residual %1× the counting noise (reduced χ² %2%3).%4").arg(fixed(std::sqrt(chi), 1)).arg(fixed(chi, 1))
                .arg(std::isfinite(r.exposure) ? QString() : QStringLiteral("; noise estimated from cps, no counting time in the file"),
                     small ? QStringLiteral(" Largest deviation: %1 % of the peak height, up to %2 % of the area in one place.").arg(fixed(100 * dev, 0), net > 0 ? fixed(100 * (most - least) / net, 1) : QStringLiteral("?")) : QString()),
            QStringLiteral("Look at the residual. Correct the components or the background."), QStringLiteral("Positions and shares of the components may be wrong. The total is usually close."), QStringLiteral("residual"));
    }
    double lo = INFINITY, hi = -INFINITY;
    for (int i : fit) lo = std::min(lo, r.be[i]), hi = std::max(hi, r.be[i]);
    for (const Component &c : comps)
        if (c.centre <= lo + 2.001 * r.step || c.centre >= hi - 2.001 * r.step)   // two steps, whatever the rounding
            add(out, Finding::Stop, r.name,
                QStringLiteral("Component %1 peaks at the edge of the fitted window (%2 eV). Position and area unreliable.").arg(c.name, f1(c.centre)),
                QStringLiteral("Remove it or widen the measured window."), QStringLiteral("Peak not shown by the data. Do not report its species or amount."), QStringLiteral("edge"));
    QStringList why;   // all that makes the split into species unreliable: one finding
    const bool many = comps.size() > 6;
    bool lone = false;
    QStringList orbs;   // the lines whose doublets are wrong (K 2p in a C 1s window)
    const auto ds = doubletPairs(comps, base(r.name));
    for (auto it = ds.cbegin(); it != ds.cend(); ++it) {
        for (const auto &pr : it.value().pairs) {
            const Component &a = comps[pr.first], &b = comps[pr.second];
            const Doublet d = doubletAt(it.key(), a.centre);
            const double gap = b.centre - a.centre, ratio = a.area ? b.area / a.area : 0;
            const bool loose = it.key() == QLatin1String("V 2p");   // 2p1/2 broadened (Coster-Kronig)
            if (std::abs(gap - d.split) > std::max(0.15, 0.05 * d.split) || (std::abs(ratio - d.ratio) > 0.15 && !(loose && ratio > 0.35 && ratio < 0.8)))
                orbs << it.key(), why << QStringLiteral("%1/%2 splitting %3 eV (expected %4), area ratio %5 (second to first, expected %6)")
                           .arg(a.name, b.name).arg(fixed(gap, 2)).arg(fixed(d.split, 2)).arg(fixed(ratio, 2)).arg(fixed(d.ratio, 2));
        }
        for (int a : it.value().lone)
            if (const Doublet d = doubletAt(it.key(), comps[a].centre); lo + r.step <= comps[a].centre + d.split && comps[a].centre + d.split <= hi - r.step)
                lone = true, orbs << it.key(), why << QStringLiteral("%1 without spin-orbit partner at %2 eV").arg(comps[a].name, f1(comps[a].centre + d.split));
    }
    if (many || !why.isEmpty()) {
        static const QSet<QString> states{QStringLiteral("Cu 2p"), QStringLiteral("Fe 2p"), QStringLiteral("Ni 2p"), QStringLiteral("Mn 2p"),
                                          QStringLiteral("Co 2p"), QStringLiteral("V 2p"), QStringLiteral("Ti 2p"), QStringLiteral("Nb 3d")};
        orbs.removeDuplicates();
        const QString line = !many && orbs.size() == 1 ? orbs.first() : base(r.name);
        const bool off = lone || std::any_of(out.cbegin(), out.cend(), [&](const Finding &f) {
            return f.where == r.name && f.level != Finding::Note && (f.topic == QLatin1String("unfitted") || f.topic == QLatin1String("edge")); });
        add(out, Finding::Warning, r.name,
            // the cause first, in the Help section's words
            QStringLiteral("%1\n%2The species and their shares%3 are likely to be incorrect.%4%5")
                .arg(!many ? QStringLiteral("Doublets fitted wrongly.") : why.isEmpty() ? QStringLiteral("Too many components (%1).").arg(comps.size())
                                                                                        : QStringLiteral("Too many components (%1), doublets fitted wrongly.").arg(comps.size()),
                     many ? QStringLiteral("Many different fits match %1 equally well. ").arg(line) : QString(),
                     states.contains(line) ? QStringLiteral(", and the oxidation states,") : QString(),
                     off ? QStringLiteral(" The total may be off too: partner missing or peak at the edge.") : QString(),
                     why.isEmpty() ? QString() : QStringLiteral("\nDoublets: %1.").arg(why.join(QStringLiteral("; ")))),
            orbs.isEmpty() ? QStringLiteral("Fit again with as few components as the residual allows.")
                           : QStringLiteral("Fix the spacing and area ratio of every doublet. Use as few components as the residual allows."), QString(),
            many ? QStringLiteral("components") : QStringLiteral("doublets"));
    }
    if (base(r.name) == QLatin1String("Cu 2p") && lo <= 940 && hi >= 946) {
        double sat = 0, var = 0;
        for (int i : fit)
            if (r.be[i] >= 940 && r.be[i] <= 946) sat += r.spec[i] - r.bg[i], var += r.sigma(i) * r.sigma(i);
        if (std::any_of(comps.cbegin(), comps.cend(), [](const Component &c) { return c.centre > 933.5 && c.centre < 950; }) && sat <= 3 * std::sqrt(var))
            add(out, Finding::Warning, r.name, QStringLiteral("Cu²⁺ component without shake-up satellites (940-946 eV)."),
                QStringLiteral("Do not name it Cu²⁺ without satellites."), QStringLiteral("Probably Cu⁺ or Cu metal."), QStringLiteral("cu"));
    }
}

}  // namespace

Ladder ladderTest(const QMap<QString, QVector<Component>> &fit) {
    Ladder res;
    QMap<QString, QVector<double>> lines;
    QMap<QString, QVector<int>> main;
    for (auto it = fit.cbegin(); it != fit.cend(); ++it) {
        QSet<int> skip;
        for (const auto &p : doubletPairs(it.value(), it.key())) for (const auto &pr : p.pairs) skip << pr.second;
        QVector<double> v;
        for (int i = 0; i < it.value().size(); ++i)
            if (!skip.contains(i)) v << it.value()[i].centre, main[it.key()] << i;
        std::sort(v.begin(), v.end());
        if (v.size() <= 30) lines[it.key()] = v;   // more is not a fit a ladder test can say anything about (and costs O(n³))
    }
    struct G { double g; QString n; };
    QVector<G> gaps;
    for (auto it = lines.cbegin(); it != lines.cend(); ++it)
        for (int a = 0; a < it.value().size(); ++a)
            for (int b = a + 1; b < it.value().size(); ++b) {
                const double d = it.value()[b] - it.value()[a];
                if (d > 0.8 && d < 4) gaps << G{d, it.key()};
            }
    auto rungs = [&](const QString &n, double g) {
        const auto &c = lines[n];
        for (int a = 0; a < c.size(); ++a)
            for (int b = a + 1; b < c.size(); ++b)
                for (int d = b + 1; d < c.size(); ++d)
                    if (std::abs(c[b] - c[a] - g) <= 0.2 && std::abs(c[d] - c[b] - g) <= 0.2) return true;
        return false;
    };
    int bestL = -1, bestH = -1;
    QStringList bestHit;
    double bestMean = 0, bestG = 0;
    bool beyondCO = false;   // a ladder outside C 1s and O 1s, where equal steps are common chemistry (C-C, C-O, C=O)
    for (const G &x : gaps) {
        QSet<QString> hit;
        double s = 0;
        int n = 0;
        for (const G &y : gaps)
            if (std::abs(y.g - x.g) <= 0.2) hit << y.n, s += y.g, ++n;
        if (hit.size() < 3) continue;
        int nl = 0;
        bool beyond = false;
        for (const QString &h : hit)
            if (rungs(h, x.g)) ++nl, beyond |= h != QLatin1String("C 1s") && h != QLatin1String("O 1s");
        if (nl > bestL || (nl == bestL && hit.size() > bestH)) {
            bestL = nl, bestH = hit.size(), bestMean = s / n, bestG = x.g, beyondCO = beyond;
            bestHit = QStringList(hit.cbegin(), hit.cend());
            bestHit.sort();
        }
    }
    if (bestL < 0) return res;
    res.found = true, res.sure = bestL >= 3 && beyondCO, res.rungLines = bestL, res.mean = bestMean, res.g = bestG, res.hit = bestHit;
    for (const QString &h : bestHit) res.main[h] = main[h];
    for (const QString &h : bestHit) {
        const auto &cs = fit[h];
        for (int i : main[h]) {
            int best = -1;
            double off = 0;
            for (int k : main[h]) {
                const double o = std::abs(cs[i].centre - cs[k].centre - bestG);
                if (o <= 0.2 && (best < 0 || o < off)) best = k, off = o;
            }
            if (best >= 0) res.copies[h] << Ladder::Copy{i, best, cs[best].area > 0 ? cs[i].area / cs[best].area : INFINITY, false};
        }
    }
    int agree = 0;
    for (auto it = res.copies.begin(); it != res.copies.end(); ++it) {
        bool any = false;
        for (Ladder::Copy &c : it.value()) {
            int n = 0;
            for (const auto &other : std::as_const(res.copies))
                n += std::any_of(other.cbegin(), other.cend(), [&](const Ladder::Copy &o) {
                    return o.ratio <= 1 && o.ratio > 0 && o.ratio <= 2 * c.ratio && c.ratio <= 2 * o.ratio; });
            c.ok = c.ratio <= 1 && n >= 3;
            any |= c.ok;
        }
        agree += any;
    }
    res.sure &= agree >= 3;
    return res;
}

namespace {
void ladders(const QMap<QString, QVector<Component>> &fit, QVector<Finding> &out) {
    const Ladder lad = ladderTest(fit);
    if (!lad.found) return;
    const QStringList &bestHit = lad.hit;
    const double bestMean = lad.mean, bestG = lad.g;
    const int bestL = lad.rungLines, bestH = int(lad.hit.size());
    QMap<QString, QVector<double>> lines;
    for (const QString &h : bestHit)
        for (int i : lad.main[h]) lines[h] << fit[h][i].centre;
    // which peaks may be copies, by name: what the reader has to stop trusting
    QStringList copies;
    for (const QString &h : bestHit) {
        QStringList pairs;
        for (const Component &c : fit[h]) {
            if (!lines[h].contains(c.centre)) continue;
            const auto &cp = lad.copies[h];
            if (lad.sure && std::none_of(cp.cbegin(), cp.cend(), [&](const Ladder::Copy &q) { return q.ok && fit[h][q.peak].centre == c.centre; })) continue;
            for (const Component &from : fit[h])
                if (lines[h].contains(from.centre) && std::abs(c.centre - from.centre - bestG) <= 0.2) {
                    auto label = [&](const Component &x) {
                        QString n = x.name;
                        if (n.startsWith(h)) n = n.mid(h.size()).trimmed();
                        return f1(x.centre) + (n.isEmpty() ? QString() : QStringLiteral(" (%1)").arg(n));
                    };
                    pairs << QStringLiteral("%1 may be %2 shifted by %3 eV").arg(label(c), label(from), f1(c.centre - from.centre));
                    break;
                }
        }
        if (!pairs.isEmpty()) copies << h + QStringLiteral(": ") + pairs.join(QStringLiteral("; "));
    }
    // too many components or doublets off in a laddered line: the extra peaks are in the spectrum, a refit does not help
    const bool sure = lad.sure;
    for (Finding &f : out) {
        if (!bestHit.contains(f.where) || (f.topic != QLatin1String("components") && f.topic != QLatin1String("doublets"))) continue;
        if (sure) {
            if (f.topic == QLatin1String("components"))
                f.what.insert(f.what.indexOf(QLatin1Char('\n')), QStringLiteral(" Laddering is the likely cause."));
            f.todo = QStringLiteral("Measure again with the charge neutraliser. Do not refit this spectrum.");
        } else
            f.todo += QStringLiteral(" Laddering possible: see its finding.");
    }
    if (sure)
        add(out, Finding::Stop, bestHit.join(QStringLiteral(", ")),
            QStringLiteral("Laddering due to charging detected. Rungs about %1 eV apart.\nDo not name species from the extra peaks.\nThe species and their shares are likely to be incorrect.")
                .arg(f1(bestMean)),
            QStringLiteral("Measure again. Turn on and adjust the charge neutraliser. Insulate the whole sample from the holder, or ground it."),
            copies.join(QStringLiteral(". ")) + QLatin1Char('.'), QStringLiteral("charging"));
    else
        add(out, bestL >= 2 ? Finding::Warning : Finding::Note, bestHit.join(QStringLiteral(", ")),
            QStringLiteral("Possible laddering due to charging: rungs about %1 eV apart in %2 regions. Ordinary chemistry also possible.").arg(f1(bestMean)).arg(bestH),
            QStringLiteral("Look for the compound's other elements. None found: adjust the charge neutraliser, measure again."),
            QStringLiteral("With uneven charging, one peak of each pair is no compound: %1.").arg(copies.join(QStringLiteral(". "))), QStringLiteral("charging"));
}
}  // namespace

void checkSample(Sample *s) {
    QVector<Finding> &out = s->findings;
    out.clear();
    QMap<QString, QVector<Component>> fit;
    findAuger(s->regions);
    for (const QString &k : s->skipped)
        add(out, Finding::Stop, k.section(QStringLiteral(": "), 0, 0), QStringLiteral("Not checked: %1.").arg(k.section(QStringLiteral(": "), 1)),
            QStringLiteral("Export the region again with Spectrum, Background, components and Envelope."), QStringLiteral("Fit of this region not readable. Nothing checked."), QStringLiteral("notchecked"));
    for (const Region &r : s->regions) {
        const QVector<Component> comps = r.components();
        if (r.hasFit() && r.fitted().size() < 5) {
            add(out, Finding::Stop, r.name, QStringLiteral("Fewer than 5 points with data, background and fit. Not checked."),
                QStringLiteral("Fit columns empty or not numbers. Export the region again."), QStringLiteral("Fit of this region not readable. Nothing checked."), QStringLiteral("notchecked"));
            continue;
        }
        checkRegion(r, comps, out);
        if (r.name == base(r.name)) fit[r.name] = comps;   // a repeated scan of a region is not a second region (ladder test)
        if (r.transMissing > 0 && r.hasFit())
            add(out, Finding::Warning, r.name, QStringLiteral("%1 points without a transmission value. Areas not corrected.").arg(r.transMissing),
                QStringLiteral("Export again with the transmission column, or use the instrument's areas."), QStringLiteral("At.% of this region wrong."), QStringLiteral("transmission"));
        if (!r.alignProblem.isEmpty())
        {
            if (r.alignProblem.startsWith(QLatin1String("offset taken")))
                add(out, Finding::Note, r.name, QStringLiteral("Offset between fit and data taken from the other regions."),
                    QStringLiteral("Check this region's fit by eye."), QStringLiteral("Offset estimated. Positions may be off."), QStringLiteral("alignment"));
            else
                add(out, Finding::Warning, r.name, QStringLiteral("Fit and data not lined up (%1). Positions as measured.").arg(r.alignProblem),
                    QStringLiteral("Check the export: flat envelope or charge correction too large."), QStringLiteral("Do not rely on the checks of this region."), QStringLiteral("alignment"));
        }
    }
    // one sample, one charge correction
    QMap<QString, double> corr;
    bool fine = false, own = false;   // own: a region keeps a correction of its own (refineSample)
    for (const Region &r : s->regions) own = own || r.ownShift;
    for (const Region &r : s->regions)
        if (std::isfinite(r.correction)) corr[r.name] = r.correction, fine = fine || r.between;
    if (!corr.isEmpty()) {
        double lo = INFINITY, hi = -INFINITY, sum = 0;
        for (double v : corr) lo = std::min(lo, v), hi = std::max(hi, v), sum += v;
        if (corr.size() > 1 && (own || hi - lo > 0.25)) {
            QStringList l;
            QVector<QPair<double, QString>> byValue;
            for (auto it = corr.cbegin(); it != corr.cend(); ++it) byValue << qMakePair(it.value(), it.key());
            std::stable_sort(byValue.begin(), byValue.end(), [](const auto &x, const auto &y) { return x.first < y.first; });
            for (const auto &v : byValue) l << QStringLiteral("%1 %2").arg(v.second, QString::asprintf("%+.*f", own ? 2 : 1, v.first));
            add(out, Finding::Warning, QStringLiteral("charge correction"),
                QStringLiteral("Regions of one sample corrected differently (%1 eV).").arg(l.join(QStringLiteral(", "))),
                QStringLiteral("Use one correction for the whole sample. Check for differential charging."), QStringLiteral("Do not compare these binding energies. Assignments may be wrong."), QStringLiteral("charging"));
        } else
            add(out, Finding::Note, QStringLiteral("charge correction"), QStringLiteral("All regions corrected by %1 eV.").arg(QString::asprintf("%+.*f", fine ? 2 : 1, sum / corr.size())),
                QStringLiteral("Report the reference used (e.g. C 1s 284.8 eV)."), QStringLiteral("Normal."), QStringLiteral("reference"));
    }
    ladders(fit, out);
    // overlaps: lines of one element in another region's window
    QSet<QString> names, present;
    for (const Region &r : s->regions) names << base(r.name), present << r.name.section(QLatin1Char(' '), 0, 0);
    for (const QString &l : s->surveyLabels) present << l.section(QLatin1Char(' '), 0, 0);
    QSet<QString> fittedLines;   // "Mn 2p/Ni LMM": region and line of each component
    for (const Region &r : s->regions) for (const auto &c : r.comps) fittedLines << base(r.name) + QLatin1Char('/') + orbitalOf(c.first, r.name);
    struct O { const char *el, *region, *why; };
    for (const O &o : {O{"Fe", "Li 1s", "Fe 3p (~53-56 eV) lies under Li 1s: fit Fe 3p with its area fixed from Fe 2p"},
                       O{"Mn", "Li 1s", "Mn 3p (~48-50 eV) lies near Li 1s"}, O{"Co", "Li 1s", "Co 3p (~60-61 eV) lies near Li 1s"},
                       O{"Ni", "Li 1s", "Ni 3p (~67-68 eV) lies near Li 1s"}, O{"F", "Ni 2p", "F KLL (Al Kα, ~830-870 eV BE) lies on Ni 2p"},
                       O{"Cu", "Al 2p", "Cu 3p (~75-77 eV) lies under Al 2p: fit Cu 3p with its area fixed from Cu 2p"},
                       O{"Ni", "Mn 2p", "Ni LMM (Al Kα, ~634-650 eV BE) lies under Mn 2p"}, O{"Ni", "Al 2p", "Ni 3p (~67-71 eV) lies near Al 2p"},
                       O{"Ni", "Fe 2p", "Ni LMM (Al Kα, ~703-722 eV BE) lies under Fe 2p"}, O{"Co", "Fe 2p", "Co LMM (Al Kα, ~713 eV BE) lies under Fe 2p"}}) {
        const QString why = QString::fromUtf8(o.why), other = why.section(QLatin1Char(' '), 0, 1), rays = xrays(s->regions), el = QLatin1String(o.el);
        if (((el == QLatin1String("Ni") || el == QLatin1String("Co")) && fittedLines.contains(QLatin1String(o.region) + QLatin1Char('/') + other))
            || (why.contains(QStringLiteral("Kα")) && (rays == QLatin1String("Mg") || rays == QLatin1String("other")))) continue;   // the fit has it; the Auger line is elsewhere
        if (names.contains(QLatin1String(o.region)) && present.contains(el)
            && !std::all_of(s->regions.cbegin(), s->regions.cend(), [&](const Region &r) { return base(r.name) != QLatin1String(o.region) || (!r.hasFit() && r.name != base(r.name)) || r.other(other); }))   // else done already, in our own fit
            add(out, Finding::Note, QLatin1String(o.region), why + QLatin1Char('.'), QStringLiteral("Check that the fit includes it."), QStringLiteral("Another element's line in this window. Not fitted, it counts as this element."), QStringLiteral("overlap"));
    }
    std::stable_sort(out.begin(), out.end(), [](const Finding &a, const Finding &b) { return a.level < b.level; });
}

QVector<Finding> checkAcross(const QVector<Sample> &samples) {
    QVector<Finding> out;
    for (int x = 0; x < samples.size(); ++x)
        for (int y = x + 1; y < samples.size(); ++y) {
            const Sample &a = samples[x], &b = samples[y];
            QMap<QString, QPair<double, double>> shifts;   // region -> (shift, BE in a)
            for (const Region &ra : a.regions)
                for (const Region &rb : b.regions) {
                    if (ra.name != rb.name) continue;
                    const auto ca = ra.components(), cb = rb.components();
                    if (ca.isEmpty() || cb.isEmpty()) continue;
                    const Component *ma = &ca[0];
                    for (const Component &c : ca) if (c.area > ma->area) ma = &c;
                    const Component *mb = nullptr;
                    for (const Component &c : cb) if (c.name == ma->name) mb = &c;
                    if (!mb) for (const Component &c : cb) if (!mb || std::abs(c.centre - ma->centre) < std::abs(mb->centre - ma->centre)) mb = &c;
                    if (std::abs(mb->centre - ma->centre) <= 2.0) shifts[ra.name] = {mb->centre - ma->centre, ma->centre};
                }
            QSet<QString> done;
            const QStringList keys = shifts.keys();
            for (const QString &n : keys) {
                const double s0 = shifts[n].first;
                QStringList group;
                for (const QString &m : keys) if (std::abs(shifts[m].first - s0) < 0.15) group << m;
                if (std::abs(s0) <= 0.3 || group.size() < 2 || done.contains(group.join('|'))) continue;
                done << group.join('|');
                QStringList moves, rest;
                for (const QString &m : group) moves << QStringLiteral("%1 %2").arg(m, QString::asprintf("%+.1f", shifts[m].first));
                for (const QString &m : keys) if (!group.contains(m)) rest << QStringLiteral("%1 %2").arg(m, QString::asprintf("%+.1f", shifts[m].first));
                const QString gap = f1(shifts[group[1]].second - shifts[group[0]].second);
                const QString ab = QStringLiteral("%1 → %2").arg(a.file, b.file);
                if (rest.isEmpty())
                    add(out, Finding::Warning, group.join(", "),
                        QStringLiteral("%1: all common regions moved by %2 eV, gaps unchanged (e.g. %3–%4 %5 eV). Rigid shift (charge referencing), no new species.")
                            .arg(ab, moves.join(", "), group[0], group[1], gap),
                        QStringLiteral("Reference both samples the same way first."), QStringLiteral("Do not call this shift a new species."), QStringLiteral("reference"));
                else
                    add(out, Finding::Warning, group.join(", "),
                        QStringLiteral("%1: %2 eV moved together (gap %3–%4 %5 eV unchanged), %6 eV did not. Probably differential charging or referencing, no new species.")
                            .arg(ab, moves.join(", "), group[0], group[1], gap, rest.join(", ")),
                        QStringLiteral("Vary the neutraliser settings. Reference both samples the same way."), QStringLiteral("Do not call these shifts new species."), QStringLiteral("charging"));
            }
            // the rest in one note, not one per pair of lines
            bool differ = false;
            for (const QString &i : keys)
                for (const QString &j : keys) differ |= std::abs(shifts[i].first - shifts[j].first) > 0.3 && std::min(std::abs(shifts[i].first), std::abs(shifts[j].first)) < 0.1;
            if (differ && done.isEmpty()) {
                QStringList moves;
                for (const QString &m : keys) moves << QStringLiteral("%1 %2").arg(m, QString::asprintf("%+.1f", shifts[m].first));
                add(out, Finding::Note, keys.join(", "), QStringLiteral("%1 → %2: the lines moved by different amounts: %3 eV.").arg(a.file, b.file, moves.join(", ")),
                    QStringLiteral("Measure with other neutraliser settings."), QStringLiteral("Chemistry or uneven charging: not decided."), QStringLiteral("charging"));
            }
        }
    return out;
}

}  // namespace xps
