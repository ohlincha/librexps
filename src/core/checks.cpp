#include "core/checks.h"

#include <QRegularExpression>
#include <QSet>
#include <algorithm>

namespace xps {

// spin-orbit splitting (eV) and area ratio; checked against the Thermo Fisher XPS reference pages
const QMap<QString, Doublet> &doubletTable() {
    static const QMap<QString, Doublet> t{
        {"P 2p", {0.84, 0.5}}, {"Al 2p", {0.44, 0.5}}, {"Si 2p", {0.61, 0.5}}, {"S 2p", {1.18, 0.5}},
        {"Cu 2p", {19.8, 0.5}}, {"Fe 2p", {13.1, 0.5}}, {"Ni 2p", {17.3, 0.5}}, {"Co 2p", {15.0, 0.5}},
        {"Mn 2p", {11.6, 0.5}}, {"V 2p", {7.4, 0.5}}, {"Ti 2p", {5.7, 0.5}}, {"Nb 3d", {2.78, 0.667}},
        {"W 4f", {2.17, 0.75}}, {"Bi 4f", {5.3, 0.75}}, {"Cd 3d", {6.8, 0.667}}, {"K 2p", {2.8, 0.5}}};
    return t;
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

QString orbitalOf(const QString &comp, const QString &region) {
    static const QRegularExpression re(QStringLiteral("^([A-Z][a-z]?\\s+\\d[spdf])(\\s|$)"));
    static const QRegularExpression half(QStringLiteral("^([A-Z][a-z]? [0-9][spdf]) [0-9]/2$"));
    const auto m = re.match(spaced(comp));
    return m.hasMatch() && elements().contains(m.captured(1).section(QLatin1Char(' '), 0, 0).trimmed())
               ? m.captured(1).simplified() : base(region).replace(half, QStringLiteral("\\1"));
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
                if (std::abs(cs[b].centre - cs[a].centre - split) <= win) cand << C{std::abs(cs[b].centre - cs[a].centre - split), a, b};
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
            if (cs[b].centre > cs[a].centre && std::abs(cs[b].centre - cs[a].centre - split) <= win) p.pairs << qMakePair(a, b), j += 2;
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
        if (!na || base(r.name) != QLatin1String("O 1s") || !r.hasFit()) continue;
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
            QStringLiteral("Remove the empty components or fit them again; they carry no area."), QStringLiteral("These components hold no area, so they change no number, but readers will take them as species that were found."), QStringLiteral("empty"));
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
        add(out, Finding::Note, r.name, QStringLiteral("The peak near %1 eV is probably Na KLL (Auger), not O. Leaving it out of the O amount is right.").arg(f1(top)),
            QStringLiteral("Compare it with the Na 1s signal, or fit it as Na KLL; do not name it as an O species."),
            QStringLiteral("Na gives an Auger line on the high-energy side of O 1s when the X-rays are Al Kα."), QStringLiteral("auger"));
        found = rest;
    }
    double left = 0;
    for (const auto &l : found) left += l.area;
    QStringList w;
    for (int k = 0; k < std::min(3, int(found.size())); ++k) w << QStringLiteral("%1 eV (%2σ)").arg(f1(found[k].be)).arg(fixed(found[k].z, 0));
    const QString where = w.join(QStringLiteral(", "));
    if (!r.hasFit()) {
        if (!found.isEmpty())
            add(out, Finding::Warning, r.name, QStringLiteral("Measured but not fitted, and it holds a peak above the noise: %1.").arg(where),
                QStringLiteral("Fit it or say what it is; 'below detection limit' does not apply to a peak this clear."), QStringLiteral("There is a clear peak but no species is reported for it: this element is missing from the composition, so every other at.% comes out too high."), QStringLiteral("unfitted"));
        else add(out, Finding::Note, r.name, QStringLiteral("Measured, not fitted; no peak above the noise."), QStringLiteral("Report as below detection limit."), QStringLiteral("Nothing measurable here; reporting it as below the detection limit is correct."), QStringLiteral("detection"));
        return;
    }
    if (net > 0 && left / net > 0.08)
        add(out, Finding::Warning, r.name, QStringLiteral("%1 % of the signal above background is not fitted (at %2).").arg(fixed(100 * left / net, 0)).arg(where),
            QStringLiteral("Add the missing component or explain why it is left out; the quantification misses it."), QStringLiteral("The composition counts only fitted signal. The unfitted part is lost, so this element's at.% is too low and the others' too high."), QStringLiteral("unfitted"));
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
                QStringLiteral("Weak signal: the main peak is %1× the counting noise per point; the area is ±%2 %%3")
                    .arg(fixed(snr, 0)).arg(fixed(100 * err, 0))
                    .arg(comps.size() > 2 ? QStringLiteral(" and the fit follows the noise with %1 components.").arg(comps.size()) : QStringLiteral(" and the fit follows the noise.")),
                QStringLiteral("Count longer (more sweeps) before fitting; otherwise report it as a trace: one peak (or one doublet) of fixed width."), QStringLiteral("The noise is as large as the features the fit draws. The fitted total can be used, within the ± given for the counting noise; the split into components and their positions cannot."), QStringLiteral("weak"));
    }
    const double chi = r.chi2();
    if (chi > 4) {
        // strong lines count so well that the shape of a good fit's peaks already shows: only a deviation that matters is a warning
        double high = 0, dev = 0;
        QVector<double> res;
        for (int i : fit) {
            high = std::max(high, r.env[i] - r.bg[i]);
            if (!(r.be[i] >= r.auger && r.be[i] <= r.auger + 4)) res << r.spec[i] - r.env[i];
        }
        for (int j = 1; j + 1 < res.size(); ++j) dev = std::max(dev, std::sqrt((res[j - 1] * res[j - 1] + res[j] * res[j] + res[j + 1] * res[j + 1]) / 3));
        dev = high > 0 ? dev / high : 1.0;
        const bool small = dev < 0.05;
        add(out, small ? Finding::Note : Finding::Warning, r.name,
            QStringLiteral("Residual %1× the counting noise (reduced χ² %2%3).%4").arg(fixed(std::sqrt(chi), 1)).arg(fixed(chi, 1))
                .arg(std::isfinite(r.exposure) ? QString() : QStringLiteral("; noise estimated from cps, the file gives no counting time"),
                     small ? QStringLiteral(" The largest deviation is %1 % of the peak height, too small to matter for the amounts.").arg(fixed(100 * dev, 0)) : QString()),
            QStringLiteral("Look at the residual: a missing or misplaced component, or a wrong background."), QStringLiteral("The fit misses something real in the spectrum. Unless signal is missing from the fit, the total area is usually close, but the positions and shares of the components may be wrong."), QStringLiteral("residual"));
    }
    double lo = INFINITY, hi = -INFINITY;
    for (int i : fit) lo = std::min(lo, r.be[i]), hi = std::max(hi, r.be[i]);
    for (const Component &c : comps)
        if (c.centre <= lo + 2 * r.step || c.centre >= hi - 2 * r.step)
            add(out, Finding::Stop, r.name,
                QStringLiteral("Component %1 peaks at the edge of the fitted window (%2 eV): its position and area are set by the window, not by the data.").arg(c.name, f1(c.centre)),
                QStringLiteral("Remove it or widen the measured window."), QStringLiteral("The data do not show this peak; the fit placed it where the measured window ends. Its position and area are invented by the fit, so any species or amount taken from it is not real."), QStringLiteral("edge"));
    QStringList why;   // all that makes the split into species unreliable: one finding
    const bool many = comps.size() > 6;
    bool lone = false;
    QStringList orbs;   // the lines whose doublets are wrong (K 2p in a C 1s window)
    const auto ds = doubletPairs(comps, base(r.name));
    for (auto it = ds.cbegin(); it != ds.cend(); ++it) {
        const Doublet d = doubletTable()[it.key()];
        for (const auto &pr : it.value().pairs) {
            const Component &a = comps[pr.first], &b = comps[pr.second];
            const double gap = b.centre - a.centre, ratio = a.area ? b.area / a.area : 0;
            const bool loose = it.key() == QLatin1String("V 2p");   // 2p1/2 broadened (Coster-Kronig)
            if (std::abs(gap - d.split) > std::max(0.15, 0.05 * d.split) || (std::abs(ratio - d.ratio) > 0.15 && !(loose && ratio > 0.35 && ratio < 0.8)))
                orbs << it.key(), why << QStringLiteral("doublet %1/%2 has splitting %3 eV (expected %4) and area ratio %5 (second to first, expected %6)")
                           .arg(a.name, b.name).arg(fixed(gap, 2)).arg(fixed(d.split, 2)).arg(fixed(ratio, 2)).arg(fixed(d.ratio, 2));
        }
        for (int a : it.value().lone)
            if (lo + r.step <= comps[a].centre + d.split && comps[a].centre + d.split <= hi - r.step)
                lone = true, orbs << it.key(), why << QStringLiteral("%1 has no spin-orbit partner, though %2 eV is in the window").arg(comps[a].name, f1(comps[a].centre + d.split));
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
            QStringLiteral("%1\n%2%3he species and their shares%4 are likely to be incorrect.%5")
                .arg(!many ? QStringLiteral("Doublets fitted wrongly.") : why.isEmpty() ? QStringLiteral("Too many components (%1).").arg(comps.size())
                                                                                        : QStringLiteral("Too many components (%1), and doublets fitted wrongly.").arg(comps.size()),
                     many ? QStringLiteral("Many different fits match equally well, so the split of %1 into species is not reliable. ").arg(line)
                          : QStringLiteral("The split of %1 into species is not reliable. ").arg(line),
                     off ? QStringLiteral("The total of this line may be off too, if a partner was left out of the fit or a peak lies at the edge; t") : QStringLiteral("T"),
                     states.contains(line) ? QStringLiteral(", and so the oxidation states,") : QString(),
                     why.isEmpty() ? QString() : QStringLiteral("\nDoublets: %1.").arg(why.join(QStringLiteral("; ")))),
            orbs.isEmpty() ? QStringLiteral("Refit with the fewest components the residual needs.")
                           : QStringLiteral("Refit: give every doublet its fixed spacing and area ratio, and use the fewest components the residual needs."), QString(),
            many ? QStringLiteral("components") : QStringLiteral("doublets"));
    }
    if (base(r.name) == QLatin1String("Cu 2p") && lo <= 940 && hi >= 946) {
        double sat = 0, var = 0;
        for (int i : fit)
            if (r.be[i] >= 940 && r.be[i] <= 946) sat += r.spec[i] - r.bg[i], var += r.sigma(i) * r.sigma(i);
        if (std::any_of(comps.cbegin(), comps.cend(), [](const Component &c) { return c.centre > 933.5 && c.centre < 950; }) && sat <= 3 * std::sqrt(var))
            add(out, Finding::Warning, r.name, QStringLiteral("A Cu²⁺ component without shake-up satellites (940-946 eV)."),
                QStringLiteral("Do not name it Cu²⁺ without satellites."), QStringLiteral("Cu²⁺ always shows strong satellites at 940-946 eV. Without them the component is probably Cu⁺ or Cu metal, so the oxidation state reported is probably wrong."), QStringLiteral("cu"));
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
                f.what.insert(f.what.indexOf(QLatin1Char('\n')), QStringLiteral(" Laddering is the likely cause: the fit needs extra components to follow the extra peaks."));
            f.todo = QStringLiteral("Remeasure with the charge neutraliser first (see the laddering finding). Refitting this spectrum will not make the species reliable.");
        } else
            f.todo += QStringLiteral(" If the spectrum really needs them all, laddering may be the cause (see the finding on it).");
    }
    if (sure)
        add(out, Finding::Stop, bestHit.join(QStringLiteral(", ")),
            QStringLiteral("Laddering due to charging detected. The distance between the rungs is about %1 eV.\nLaddering leads to extra peaks that are likely to be misinterpreted in terms of species. Please look up differential charging in XPS (Baer et al., J. Vac. Sci. Technol. A 38 (2020) 031204).\nThe species and their shares are likely to be incorrect.")
                .arg(f1(bestMean)),
            QStringLiteral("This sample needs to be remeasured with the charge neutraliser (flood gun) on and adjusted, and the sample mounted so that all of it charges equally: fully insulated from the holder, or well grounded if it conducts (ask the operator). If the distance between two peaks then changes, at least one of them was shifted by charging. Until then, do not report species."),
            copies.join(QStringLiteral(". ")) + QLatin1Char('.'), QStringLiteral("charging"));
    else
        add(out, bestL >= 2 ? Finding::Warning : Finding::Note, bestHit.join(QStringLiteral(", ")),
            QStringLiteral("Possible laddering due to charging: the distance between the rungs is about %1 eV, in %2 regions. Ordinary chemistry can do this too.").arg(f1(bestMean)).arg(bestH),
            QStringLiteral("Before naming a compound from one of these peaks only, look for its other elements at the matching energies and amounts. If they are missing, remeasure with the charge neutraliser adjusted: real peaks keep their distances."),
            QStringLiteral("If the sample charged unevenly, one peak of each pair is an extra one and not a compound: %1.").arg(copies.join(QStringLiteral(". "))), QStringLiteral("charging"));
}
}  // namespace

void checkSample(Sample *s) {
    QVector<Finding> &out = s->findings;
    out.clear();
    QMap<QString, QVector<Component>> fit;
    findAuger(s->regions);
    for (const QString &k : s->skipped)
        add(out, Finding::Stop, k.section(QStringLiteral(": "), 0, 0), QStringLiteral("Not checked: %1.").arg(k.section(QStringLiteral(": "), 1)),
            QStringLiteral("Export the region again with Spectrum, Background, the components and the Envelope."), QStringLiteral("LibreXPS could not read this region's fit, so nothing about it has been checked."), QStringLiteral("notchecked"));
    for (const Region &r : s->regions) {
        const QVector<Component> comps = r.components();
        if (r.hasFit() && r.fitted().size() < 5) {
            add(out, Finding::Stop, r.name, QStringLiteral("Fewer than 5 points have data, background and fit: not checked."),
                QStringLiteral("Export the region again; the fit columns are empty or not numbers."), QStringLiteral("LibreXPS could not read this region's fit, so nothing about it has been checked."), QStringLiteral("notchecked"));
            continue;
        }
        checkRegion(r, comps, out);
        if (r.name == base(r.name)) fit[r.name] = comps;   // a repeated scan of a region is not a second region (ladder test)
        if (r.transMissing > 0 && r.hasFit())
            add(out, Finding::Warning, r.name, QStringLiteral("%1 points have no transmission value; their areas are not corrected for it.").arg(r.transMissing),
                QStringLiteral("Export the region again with the transmission column, or quantify from the facility's own areas."), QStringLiteral("The spectrometer detects some energies more efficiently than others; the transmission value corrects for that. Without it these areas are not on the same scale as the other regions, so the at.% from them is off."), QStringLiteral("transmission"));
        if (!r.alignProblem.isEmpty())
        {
            if (r.alignProblem.startsWith(QLatin1String("offset taken")))
                add(out, Finding::Note, r.name, QStringLiteral("Fit lined up with the data using the other regions' charge correction (the region alone gives no clear offset)."),
                    QStringLiteral("Check this region's fit by eye."), QStringLiteral("The checks of this region rest on an estimate of where the fit lines up with the data."), QStringLiteral("alignment"));
            else
                add(out, Finding::Warning, r.name, QStringLiteral("Fit and data could not be lined up (%1); positions are on the measured scale.").arg(r.alignProblem),
                    QStringLiteral("Check the export: the envelope may be flat or the charge correction larger than the window allows."), QStringLiteral("The fit could not be matched to the data, so the checks of this region may mislead."), QStringLiteral("alignment"));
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
                QStringLiteral("The regions of one sample are corrected by different amounts (%1 eV).").arg(l.join(QStringLiteral(", "))),
                QStringLiteral("One sample takes one correction; different shifts mean differential charging or a region referenced on its own."), QStringLiteral("Charging moves every peak of a sample by the same amount, so one correction should fit all regions. Different amounts mean uneven charging or one region referenced on its own: those binding energies cannot be compared with the other regions or with the literature, and assignments based on them may be wrong."), QStringLiteral("charging"));
        } else
            add(out, Finding::Note, QStringLiteral("charge correction"), QStringLiteral("All regions corrected by %1 eV.").arg(QString::asprintf("%+.*f", fine ? 2 : 1, sum / corr.size())),
                QStringLiteral("Report the reference used (e.g. C 1s 284.8 eV)."), QStringLiteral("Normal. Readers need the reference to compare your binding energies with theirs."), QStringLiteral("reference"));
    }
    ladders(fit, out);
    // overlaps: lines of one element in another region's window
    QSet<QString> names, present;
    for (const Region &r : s->regions) names << base(r.name), present << r.name.section(QLatin1Char(' '), 0, 0);
    for (const QString &l : s->surveyLabels) present << l.section(QLatin1Char(' '), 0, 0);
    struct O { const char *el, *region, *why; };
    for (const O &o : {O{"Fe", "Li 1s", "Fe 3p (~53-56 eV) lies under Li 1s: fit Fe 3p with its area fixed from Fe 2p"},
                       O{"Mn", "Li 1s", "Mn 3p (~48-50 eV) lies near Li 1s"}, O{"Co", "Li 1s", "Co 3p (~60-61 eV) lies near Li 1s"},
                       O{"Ni", "Li 1s", "Ni 3p (~67-68 eV) lies near Li 1s"}, O{"F", "Ni 2p", "F KLL (Al Kα, ~830-870 eV BE) lies on Ni 2p"},
                       O{"Cu", "Al 2p", "Cu 3p (~75-77 eV) lies under Al 2p: fit Cu 3p with its area fixed from Cu 2p"}})
        if (names.contains(QLatin1String(o.region)) && present.contains(QLatin1String(o.el)))
            add(out, Finding::Note, QLatin1String(o.region), QLatin1String(o.why) + QLatin1Char('.'), QStringLiteral("Check the fit allows for it."), QStringLiteral("Another element's line lies in this window. If the fit does not include it, that signal is counted as this element."), QStringLiteral("overlap"));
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
                        QStringLiteral("%1: every common region moves the same (%2 eV); the gaps between them stay (e.g. %3–%4 %5 eV): a rigid shift (charge referencing), not a new species.")
                            .arg(ab, moves.join(", "), group[0], group[1], gap),
                        QStringLiteral("Reference both samples the same way before assigning a shift to chemistry."), QStringLiteral("All peaks moved together, which is what a different charge reference does, not a chemical change. Calling this shift a new species would be wrong."), QStringLiteral("reference"));
                else
                    add(out, Finding::Warning, group.join(", "),
                        QStringLiteral("%1: %2 eV move together (gap %3–%4 %5 eV stays) while %6 eV do not: probably part of the sample shifted as a whole (differential charging or referencing), not new species.")
                            .arg(ab, moves.join(", "), group[0], group[1], gap, rest.join(", ")),
                        QStringLiteral("Check with neutraliser settings and a common reference before assigning these shifts to chemistry."), QStringLiteral("Equal shifts in several lines usually come from charging or referencing, seldom from chemistry. They are no evidence of new species."), QStringLiteral("charging"));
            }
            for (int i = 0; i < keys.size(); ++i)
                for (int j = i + 1; j < keys.size(); ++j) {
                    const double s1 = shifts[keys[i]].first, s2 = shifts[keys[j]].first;
                    if (std::abs(s1 - s2) > 0.3 && std::min(std::abs(s1), std::abs(s2)) < 0.1)
                        add(out, Finding::Note, keys[i] + ", " + keys[j],
                            QStringLiteral("%1 → %2: %3 moves %4 eV, %5 %6 eV.").arg(a.file, b.file, keys[i], QString::asprintf("%+.1f", s1), keys[j], QString::asprintf("%+.1f", s2)),
                            QStringLiteral("One line moving while another stays can be differential charging; check with neutraliser settings."), QStringLiteral("This can be chemistry or uneven charging; it needs checking before it is interpreted."), QStringLiteral("charging"));
                }
        }
    return out;
}

}  // namespace xps
