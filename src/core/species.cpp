#include "core/species.h"

#include <QHash>
#include <QRegularExpression>
#include "core/checks.h"
#include "core/fit.h"
#include "core/summary.h"

#include <QFile>
#include <QJsonArray>
#include <QJsonDocument>
#include <QJsonObject>
#include <QMap>
#include <deque>
#include <algorithm>

namespace xps {
namespace {
QString el(const char *line) { return QString::fromUtf8(line).section(QLatin1Char(' '), 0, 0); }
QString ev(double v) { return fixed(v, 1) + QStringLiteral(" eV"); }
QString times(double v, bool exact = false) {   // measured: 2.9×, 0.45×; a formula's: 3×, 1.5×
    const QString s = exact && std::abs(v - std::round(v)) < 1e-9 ? QString::number(qRound(v)) : fixed(v, v < 0.95 ? 2 : 1);
    return s + QStringLiteral("×");
}
QString joinAnd(const QStringList &l) {
    if (l.size() < 2) return l.join(QString());
    return QStringList(l.mid(0, l.size() - 1)).join(QStringLiteral(", ")) + QStringLiteral(" and ") + l.last();
}
bool doubletTail(const Component &c, const QString &orb) {   // a lone 2p1/2, 3d3/2 or 4f5/2 component
    const QChar l = orb.isEmpty() ? QChar() : orb.back();
    const QString j2 = l == 'p' ? QStringLiteral("1/2") : l == 'd' ? QStringLiteral("3/2") : l == 'f' ? QStringLiteral("5/2") : QString();
    const QString j1 = l == 'p' ? QStringLiteral("3/2") : l == 'd' ? QStringLiteral("5/2") : QStringLiteral("7/2");   // "3/2+1/2": the whole doublet
    return !j2.isEmpty() && c.name.contains(j2) && !c.name.contains(j1);
}
}  // namespace

QSet<QString> measuredElements(const Sample &s) {
    QSet<QString> m;
    for (const Region &r : s.regions) {
        m << base(r.name).section(QLatin1Char(' '), 0, 0);
        for (const Component &c : r.components()) m << orbitalOf(c.name, r.name).section(QLatin1Char(' '), 0, 0);
    }
    return m;
}

QVector<Candidate> candidates(const QString &orbital, double be, const QSet<QString> &measured) {
    struct C { Candidate c; bool missing; };
    QVector<C> v;
    const auto &lib = speciesLibrary();
    for (int k = 0; k < lib.size(); ++k)
        for (int j = 0; j < lib[k].sites.size(); ++j) {
            const SpeciesSite &st = lib[k].sites[j];
            if (orbital != QLatin1String(st.line) || be < st.lo || be > st.hi) continue;
            bool missing = false;
            if (!measured.isEmpty())
                for (const SpeciesSite &o : lib[k].sites) missing |= !measured.contains(el(o.line));
            v << C{Candidate{k, j, std::abs(be - st.be)}, missing};
        }
    std::stable_sort(v.begin(), v.end(), [](const C &a, const C &b) { return a.missing != b.missing ? !a.missing : a.c.dist < b.c.dist; });
    QVector<Candidate> out;
    for (const C &c : v) out << c.c;
    return out;
}

QString siteName(const Candidate &c) {
    const SpeciesRef &s = speciesLibrary()[c.species];
    const QString label = QString::fromUtf8(s.sites[c.site].label);
    return label.isEmpty() ? QString::fromUtf8(s.name) : QStringLiteral("%1 (%2)").arg(QString::fromUtf8(s.name), label);
}

namespace {
// the candidates shown: the nearest and those within 0.35 eV of it (at most three), measured elements first
QVector<Candidate> shown(const QVector<Candidate> &c, const QSet<QString> &measured) {
    QVector<Candidate> out;
    if (c.isEmpty()) return out;
    auto missing = [&](const Candidate &x) {
        for (const SpeciesSite &o : speciesLibrary()[x.species].sites) if (!measured.isEmpty() && !measured.contains(el(o.line))) return true;
        return false;
    };
    const bool firstMissing = missing(c.first());
    for (const Candidate &x : c) {
        if (out.size() == 3 || missing(x) != firstMissing || x.dist > c.first().dist + 0.35) continue;
        bool dup = false;
        for (const Candidate &o : out) dup |= o.species == x.species;
        if (!dup) out << x;
    }
    return out;
}
}  // namespace

QVector<Candidate> byShape(const QVector<Candidate> &c, bool sp2) {
    QVector<Candidate> with, without;
    for (const Candidate &x : c) (QLatin1String(speciesLibrary()[x.species].name).startsWith(QLatin1String("graphite")) ? with : without) << x;
    return sp2 && with.isEmpty() ? c : sp2 ? with : without;
}

QString likelyText(const QVector<Candidate> &c) {
    if (c.isEmpty()) return QStringLiteral("?");
    QStringList n;
    for (const Candidate &x : c) n << siteName(x);
    return n.join(QStringLiteral(" or "));
}

// The files' charge reference against the library's (C 1s C-C/C-H at 284.8 eV). The main C 1s component, by its own
// label or, in our own fit, by its shape: C-C/C-H (or unlabelled) belongs at 284.8 eV, sp² carbon (graphite) at 284.5 eV; the difference is
// the shift. Only 0.15-0.8 eV is applied: less is within the library's ranges, more is a different peak, not a reference.
ChargeRef chargeRef(const Sample &s) {
    ChargeRef r;
    double top = 0;
    bool shape = false;   // its shape is that of graphite: a tail the data demand (our own fit)
    for (const Region &g : s.regions) {
        if (g.name != base(g.name)) continue;
        for (const Component &c : g.components()) {
            if (orbitalOf(c.name, g.name) != QLatin1String("C 1s") || !(c.centre > 283.8 && c.centre < 285.6) || !(c.areaT > top)) continue;
            top = c.areaT;
            r.be = c.centre, r.label = c.name, shape = !g.sp2.isEmpty() && c.name == g.sp2;
        }
    }
    if (std::isnan(r.be)) return r;
    const QString l = r.label.toLower();
    r.sp2 = shape || l.contains(QLatin1String("sp2")) || l.contains(QStringLiteral("sp²")) || l.contains(QLatin1String("graphit")) || l.contains(QLatin1String("carbon black"));
    r.libBe = r.sp2 ? 284.5 : 284.8;
    const double d = r.be - r.libBe;
    r.shift = std::abs(d) >= 0.15 && std::abs(d) <= 0.8 ? d : 0.0;
    return r;
}

QString hiddenUnder(const Region &r) {
    static const QRegularExpression said(QStringLiteral("hidden under (.+? 3p)"));   // our own fit: as its page says
    if (const auto m = said.match(r.names.text); m.hasMatch()) return m.captured(1);
    const QString line = base(r.name);
    if (line != QLatin1String("Al 2p") && line != QLatin1String("Li 1s")) return {};
    const QVector<Component> cs = r.components();
    for (const Component &c : cs) if (c.area > 0 && orbitalOf(c.name, r.name) == line)
        for (const Component &o : cs) if (const QString l = orbitalOf(o.name, r.name); l.endsWith(QLatin1String(" 3p")) && o.area > 0 && fit::covers(c.centre, o.centre, o.fwhm)) return l;
    return {};
}

QVector<Assigned> assignSample(const Sample &s) {
    const QSet<QString> meas = measuredElements(s);
    const ChargeRef cr = chargeRef(s);
    // a main C 1s labelled sp² fixes the scale; one labelled C-C/C-H at 284.5 eV may as well be sp² carbon (carbon
    // black, coatings) on the 284.8 scale, so both scales are tried and the nearer match wins
    auto cands = [&](const QString &orbital, double be) {
        QVector<Candidate> v = candidates(orbital, be - cr.shift, meas);
        if (cr.shift < 0 && !cr.sp2) {
            for (const Candidate &x : candidates(orbital, be, meas)) {
                bool dup = false;
                for (Candidate &y : v) if (y.species == x.species && y.site == x.site) { y.dist = std::min(y.dist, x.dist); dup = true; }
                if (!dup) v << x;
            }
            auto missing = [&](const Candidate &x) {
                for (const SpeciesSite &o : speciesLibrary()[x.species].sites) if (!meas.isEmpty() && !meas.contains(el(o.line))) return true;
                return false;
            };
            std::stable_sort(v.begin(), v.end(), [&](const Candidate &a, const Candidate &b) {
                return missing(a) != missing(b) ? !missing(a) : a.dist < b.dist;
            });
        }
        return v;
    };
    const QMap<QString, double> areas = lineAreas(s), at = quantify(areas, sampleFactors(s), countedLines(s));   // ratios: both lines of an element on one scale
    const OwnScans own(s);
    QVector<Assigned> out;
    for (const Region &r : s.regions) {
        const auto cs = r.components();
        QMap<int, int> mate, mainOf;
        for (const auto &p : doubletPairs(cs, r.name))
            for (const auto &pr : p.pairs) if (own.elsewhere(r, cs[pr.first]) == own.elsewhere(r, cs[pr.second])) mate[pr.first] = pr.second, mainOf[pr.second] = pr.first;   // else one of the two is counted in its own scan
        const int first = int(out.size());
        const QString over = hiddenUnder(r);
        for (int i = 0; i < cs.size(); ++i) {
            const Component &c = cs[i];
            Assigned a;
            a.region = r.name, a.orbital = orbitalOf(c.name, r.name), a.name = c.name, a.be = c.centre;
            if (mainOf.contains(i)) a.partnerOf = first + mainOf[i];
            else {
                const double tot = areas.value(a.orbital);
                if (r.name == base(r.name) && at.contains(a.orbital) && tot > 0 && !own.elsewhere(r, c))
                    a.at = at[a.orbital] * (c.areaT + (mate.contains(i) ? cs[mate[i]].areaT : 0)) / tot;
                static const QRegularExpression sat(QStringLiteral("\\bsat(ellite)?s?\\b"), QRegularExpression::CaseInsensitiveOption);
                if (!over.isEmpty() && a.orbital == base(r.name)) a.text = QStringLiteral("hidden under ") + over, a.link = false;
                else if (sat.match(c.name).hasMatch()) a.text = QStringLiteral("satellite"), a.link = false;
                else if (s.laddered() && !doubletTail(c, a.orbital)) a.text = QStringLiteral("uncertain (laddering)");
                else if (a.orbital == QLatin1String("Cu 2p") && ((c.centre > 937.5 && c.centre < 946.5) || (c.centre > 957.5 && c.centre < 965.5)))
                    // [B] Biesinger 2017: Cu(II) shake-up satellites ~939-945 eV (2p3/2), ~960-963 eV (2p1/2); Cu(0)/Cu(I) have none
                    a.text = QStringLiteral("probably a Cu²⁺ shake-up satellite"), a.link = false;
                else if (!r.sp2.isEmpty() && cr.sp2 && a.orbital == QLatin1String("C 1s") && c.centre > cr.be + 4.5 && c.fwhm > Sp2SatelliteWidth && !meas.contains(QStringLiteral("F")))
                    a.text = QStringLiteral("probably the π-π* satellite of sp² carbon"), a.link = false;
                else if (doubletTail(c, a.orbital)) a.text = QStringLiteral("partner peak, no main peak"), a.link = false;
                else {
                    a.cands = shown(cands(a.orbital, c.centre), meas);
                    if (!r.sp2.isEmpty() && c.name == r.sp2) a.cands = byShape(a.cands, true);
                    a.text = likelyText(a.cands);
                    if (!a.cands.isEmpty()) {
                        QStringList miss;
                        for (const SpeciesSite &o : speciesLibrary()[a.cands.first().species].sites)
                            if (!meas.contains(el(o.line)) && !miss.contains(el(o.line))) miss << el(o.line);
                        if (!miss.isEmpty()) a.text += QStringLiteral(" (no %1 measured)").arg(miss.join(QStringLiteral(", ")));
                    }
                }
            }
            out << a;
        }
        for (int k = first; k < out.size(); ++k)
            if (out[k].partnerOf >= 0) out[k].text = QStringLiteral("doublet partner of %1").arg(ev(out[out[k].partnerOf].be));
    }
    return out;
}

SpeciesReport speciesReport(const Sample &s) {
    SpeciesReport rep;
    const QVector<Assigned> as = assignSample(s);
    const QSet<QString> meas = measuredElements(s);
    const auto &lib = speciesLibrary();
    {   // the charge reference of these files against the library's
        const ChargeRef cr = chargeRef(s);
        const QString what = cr.sp2 ? QStringLiteral("sp² C") : QStringLiteral("C-C/C-H");
        rep.reference = std::isnan(cr.be) ? QStringLiteral("Library: C 1s C-C/C-H at 284.8 eV. No main C 1s component to compare.")
            : cr.shift != 0 && cr.sp2 ? QStringLiteral("Main C 1s (%1, sp² C) at %2, library 284.5 eV. Library shifted by %3 eV.")
                                  .arg(cr.label, ev(cr.be), QString::asprintf("%+.1f", cr.shift))
            : cr.shift > 0 ? QStringLiteral("Main C 1s (%1) at %2, library C-C/C-H 284.8 eV. Library shifted by %3 eV.")
                                 .arg(cr.label, ev(cr.be), QString::asprintf("%+.1f", cr.shift))
            : cr.shift != 0 ? QStringLiteral("Main C 1s (%1) at %2: C-C/C-H (284.8 eV) or sp² C (284.5 eV). Library compared as it is and shifted by %3 eV. Nearer match shown.")
                                  .arg(cr.label, ev(cr.be), QString::asprintf("%+.1f", cr.shift))
            : std::abs(cr.be - cr.libBe) > 0.8 ? QStringLiteral("Main C 1s (%1) at %2, far from %3 at %4 eV. Library not shifted. Check the charge correction.")
                                                     .arg(cr.label, ev(cr.be), what, QString::number(cr.libBe, 'f', 1))
            : QStringLiteral("C 1s reference agrees with the library (%1 at %2).").arg(what, ev(cr.be));
    }
    if (s.laddered()) {   // some peaks are shifted copies: no compound can be read from them
        rep.reference = QStringLiteral("Laddering due to charging: no compounds assigned. Measure the sample again.");
        return rep;
    }
    const ChargeRef scale = chargeRef(s);
    QVector<double> shifts{scale.shift};   // the scales assignSample tries
    if (scale.shift < 0 && !scale.sp2) shifts << 0.0;
    // compounds found: those shown for a component, through a site whose amount counts
    QVector<int> found;
    for (const Assigned &a : as)
        if (a.partnerOf < 0 && a.region == base(a.region))
            for (const Candidate &c : a.cands) {
                bool counted = false;
                for (const SpeciesSite &st : lib[c.species].sites) counted |= st.n > 0;
                const SpeciesSite &st = lib[c.species].sites[c.site];
                // O 1s holds oxides, carbonates, hydroxides, phosphates and organic O at once: it never starts a compound
                if ((st.n > 0 || !counted) && st.trigger && QLatin1String(st.line) != QLatin1String("O 1s") && !found.contains(c.species)) found << c.species;
            }
    std::sort(found.begin(), found.end());
    QSet<QString> lines;   // orbitals with a region, and those fitted
    QSet<QString> fittedLines;
    for (const Region &r : s.regions) {
        lines << base(r.name);
        if (r.hasFit()) fittedLines << base(r.name);
        for (const Component &c : r.components()) lines << orbitalOf(c.name, r.name), fittedLines << orbitalOf(c.name, r.name);
    }
    for (int k : found) {
        const SpeciesRef &sp = lib[k];
        const QString name = QString::fromUtf8(sp.name);
        struct Hit { double amount = 0; bool known = true; int best = -1; int count = 0; };
        QVector<Hit> hit;
        int bestSites = -1;
        double bestShift = 0, bestDist = 0;
        for (const double shift : shifts) {   // one scale for the whole compound: the one on which most of its lines are found
            QVector<Hit> h(sp.sites.size());
            int n = 0;
            double dist = 0;
            for (int j = 0; j < sp.sites.size(); ++j) {
                const SpeciesSite &st = sp.sites[j];
                for (int i = 0; i < as.size(); ++i) {
                    const Assigned &a = as[i];
                    if (!a.link || a.partnerOf >= 0 || a.region != base(a.region) || a.orbital != QLatin1String(st.line) || a.be - shift < st.lo || a.be - shift > st.hi) continue;
                    if (std::isfinite(a.at)) h[j].amount += a.at;
                    else h[j].known = false;
                    ++h[j].count;
                    if (h[j].best < 0 || (std::isfinite(a.at) && !(as[h[j].best].at >= a.at))) h[j].best = i;
                }
                n += h[j].best >= 0;
                if (h[j].best >= 0) dist += std::abs(as[h[j].best].be - shift - st.be);
            }
            if (n > bestSites || (n == bestSites && dist < bestDist)) bestSites = n, bestDist = dist, bestShift = shift, hit = h;
        }
        if (bestSites <= 0) continue;
        // a site's word in sentences: its element, or its label when two sites share the element
        auto word = [&](int j) {
            int same = 0;
            for (const SpeciesSite &o : sp.sites) same += el(o.line) == el(sp.sites[j].line);
            return same > 1 && *sp.sites[j].label ? QString::fromUtf8(sp.sites[j].label) : el(sp.sites[j].line);
        };
        auto at = [&](int j) {
            const QString w = QStringLiteral("%1 %2").arg(QLatin1String(sp.sites[j].line), ev(as[hit[j].best].be));
            return *sp.sites[j].label && word(j) != el(sp.sites[j].line) ? w + QStringLiteral(" (") + QString::fromUtf8(sp.sites[j].label) + QLatin1Char(')') : w;
        };
        SpeciesRow row;
        row.name = name;
        QSet<QString> distinct;
        for (const SpeciesSite &st : sp.sites) distinct << QLatin1String(st.line);
        for (int j = 0; j < sp.sites.size(); ++j) if (hit[j].best >= 0) row.where << at(j);
        if (distinct.size() < 2) {
            row.agreement = QStringLiteral("one line only: nothing to compare");
            rep.rows << row;
            continue;
        }
        int anchor = -1;
        for (int j = 0; j < sp.sites.size() && anchor < 0; ++j) if (hit[j].best >= 0 && sp.sites[j].n > 0 && sp.sites[j].trigger) anchor = j;
        for (int j = 0; j < sp.sites.size() && anchor < 0; ++j) if (hit[j].best >= 0 && sp.sites[j].n > 0) anchor = j;
        for (int j = 0; j < sp.sites.size() && anchor < 0; ++j) if (hit[j].best >= 0) anchor = j;
        QStringList problems, notes, ratios, shortText, missingLines;
        QStringList involved;
        for (int j = 0; j < sp.sites.size(); ++j) if (hit[j].best >= 0 && !involved.contains(QLatin1String(sp.sites[j].line))) involved << QLatin1String(sp.sites[j].line);
        for (int j = 0; j < sp.sites.size(); ++j) {
            if (hit[j].best >= 0) continue;
            const SpeciesSite &st = sp.sites[j];
            const QString line = QLatin1String(st.line);
            const QString what = *st.label && word(j) != el(st.line) ? QStringLiteral("%1 (%2)").arg(line, QString::fromUtf8(st.label)) : line;
            if (!lines.contains(line)) {
                notes << QStringLiteral("%1 not measured, %2 not checked").arg(line, el(st.line));
                shortText << QStringLiteral("%1 not measured").arg(line);
            } else if (!fittedLines.contains(line)) {
                notes << QStringLiteral("%1 measured but not fitted, %2 not checked").arg(line, el(st.line));
                shortText << QStringLiteral("%1 not fitted").arg(line);
            } else if (line == QLatin1String("O 1s")) {   // broad, shared components: a note, not a contradiction
                notes << QStringLiteral("O 1s has no component near %1 (broad line, not counted against it)").arg(ev(st.be + bestShift));
                shortText << QStringLiteral("no O 1s component near %1").arg(ev(st.be + bestShift));
            } else {
                problems << QStringLiteral("%1 has no component near %2").arg(what, ev(st.be + bestShift));
                shortText << QStringLiteral("no %1 component near %2").arg(what, ev(st.be + bestShift));
                missingLines << line;
                if (!involved.contains(line)) involved << line;
            }
        }
        const QStringList &rest = sp.notChecked;   // elements of the formula the library has no line for
        if (!rest.isEmpty()) {
            notes << QStringLiteral("%1 not checked").arg(joinAnd(rest));
            shortText << QStringLiteral("%1 not checked").arg(joinAnd(rest));
        }
        if (anchor >= 0 && sp.sites[anchor].n > 0)
            for (int j = 0; j < sp.sites.size(); ++j) {
                if (j == anchor || hit[j].best < 0 || sp.sites[j].n <= 0 || !sp.sites[j].trigger) continue;   // shared sites: position only
                if (!hit[j].known || !hit[anchor].known || !(hit[j].amount > 0) || !(hit[anchor].amount > 0)) {
                    const QString l = QLatin1String(!hit[j].known ? sp.sites[j].line : sp.sites[anchor].line);
                    notes << QStringLiteral("Amounts not compared: no sensitivity factor for %1").arg(l);
                    shortText << QStringLiteral("no factor for %1").arg(l);
                    continue;
                }
                const bool jBig = sp.sites[j].n >= sp.sites[anchor].n;
                const int big = jBig ? j : anchor, small = jBig ? anchor : j;
                const double got = hit[big].amount / hit[small].amount, need = double(sp.sites[big].n) / sp.sites[small].n, q = got / need;
                const QString r = QStringLiteral("%1 is %2 %3 (%4 needs %5)").arg(word(big), times(got), word(small), name, times(need, true));
                const QString rs = QStringLiteral("%1 %2 %3 (needs %4)").arg(word(big), times(got), word(small), times(need, true));
                if (q > 0.67 && q < 1.5) ratios << r, shortText << rs + QStringLiteral(": agrees");
                else {
                    const int extra = q >= 1.5 ? big : small;
                    problems << QStringLiteral("%1. Only part of the %2 component can be %3, the rest is another species%4")
                                    .arg(r, at(extra), name, hit[extra].count > 1 ? QStringLiteral(" (or one of the %1 components there is not %2)").arg(hit[extra].count).arg(name) : QString());
                    shortText << rs;
                }
            }
        QStringList pos;
        for (int j = 0; j < sp.sites.size(); ++j) if (hit[j].best >= 0) pos << at(j);
        row.checked = true;
        row.level = problems.isEmpty() ? Finding::Note : Finding::Warning;
        row.agreement = shortText.isEmpty() ? QStringLiteral("positions agree") : shortText.join(QStringLiteral("; "));
        row.partial = problems.isEmpty() && !notes.isEmpty();
        rep.rows << row;
        Finding f;
        f.level = row.level;
        std::sort(involved.begin(), involved.end());
        f.where = involved.join(QStringLiteral(", "));
        f.topic = QStringLiteral("species");
        if (problems.isEmpty()) {
            f.what = QStringLiteral("%1: %2%3%4.").arg(name, joinAnd(pos), ratios.isEmpty() ? QString() : QStringLiteral("; ") + ratios.join(QStringLiteral("; ")),
                                                        notes.isEmpty() ? QStringLiteral(": consistent") : QStringLiteral(". ") + notes.join(QStringLiteral(". ")));
            if (!ratios.isEmpty() && !notes.isEmpty()) f.what += QStringLiteral(" The rest agrees.");
            f.todo = notes.isEmpty() ? QStringLiteral("Suggestion from binding energies. Confirm by XRD, Raman or the synthesis.")
                                     : QStringLiteral("Check the missing elements, or confirm by another method.");
            f.means = notes.isEmpty() ? QStringLiteral("Every element of %1 found at its energy%2. Other compounds at these energies remain possible.")
                                            .arg(name, ratios.isEmpty() ? QString() : QStringLiteral(", amounts about right"))
                                      : QStringLiteral("%1 not fully checked. Assignment rests only on %2.").arg(name, joinAnd(pos));
        } else {
            const QString anchorAt = anchor >= 0 ? at(anchor) : pos.value(0);
            QStringList p = problems;
            if (!missingLines.isEmpty()) {
                f.what = QStringLiteral("%1: second element not found. %2 fits, but %3.")
                             .arg(name, anchorAt, p.takeFirst());
                for (const QString &x : p) f.what += QLatin1Char(' ') + x.left(1).toUpper() + x.mid(1) + QLatin1Char('.');
                f.todo = QStringLiteral("Look for a peak in %1. None there: rename the component.").arg(missingLines.first());
                f.means = QStringLiteral("Probably another species at this energy.");
            } else {
                f.what = QStringLiteral("%1: %2. %3.").arg(name, joinAnd(pos), p.join(QStringLiteral(". ")));
                f.todo = QStringLiteral("Count only that much as %1. Name the rest as another species.").arg(name);
                f.means = QStringLiteral("At most as much %1 as the scarcer element allows.").arg(name);
            }
            if (!notes.isEmpty()) f.what += QStringLiteral(" %1.").arg(notes.join(QStringLiteral(". ")));
        }
        rep.findings << f;
    }
    return rep;
}

QString speciesText(const Sample &s, const SpeciesReport &r) {
    QString o = QStringLiteral("\n%1: likely species (suggestions from binding energy)\n  %2\n").arg(s.name, r.reference);
    for (const Assigned &a : assignSample(s))
        o += QStringLiteral("  %1 %2: %3\n").arg(a.name, ev(a.be), a.text);
    if (!r.rows.isEmpty()) o += QStringLiteral("  Compounds:\n");
    for (const SpeciesRow &row : r.rows)
        o += QStringLiteral("    %1: %2 · %3\n").arg(row.name, row.where.join(QStringLiteral(", ")), row.agreement);
    return o;
}

}  // namespace xps

namespace xps {
// LIBRARY_START
// Reference library. Positions on the C 1s C-C/C-H = 284.8 eV scale (values from sources referenced to 284.6 eV are
// raised by 0.2 eV); ranges cover the cited values and their spread, at least ±0.3 eV. Sources: docs/species.md.
// [T]: Thermo Fisher XPS reference pages (thermofisher.com ... learning-center/periodic-table/<element>)
// [B]: Biesinger, xpsfitting.com reference pages (C 1s offsets; Cu; V: Appl. Surf. Sci. 257 (2010) 887)
// [Bi]: Biesinger, xpsfitting.com lithium/sodium/aluminium pages (standards and NIST compilations, C 1s 284.8)
// [WT]: Wood, Teeter, ACS Appl. Energy Mater. 1 (2018) 4493, Table I (compilation of reported values)
static const QVector<SpeciesRef> &builtIn() {
    static const QVector<SpeciesRef> lib{
        // carbon and organic groups
        {"C-C/C-H", {{"C 1s", "", 284.8, 284.5, 285.1, 0}}, "[T] C; [B] adventitious C"},
        {"graphite (sp²)", {{"C 1s", "", 284.5, 284.0, 284.7, 0}}, "[B] graphite 284.5 (NIST average 284.46); [T] sp2 ~284.1-284.5"},
        {"C-O", {{"C 1s", "", 286.3, 285.8, 286.7, 0}, {"O 1s", "", 533.0, 532.5, 533.5, 0}}, "[B] C-O 1.5 eV above C-C; [T] C-O ~286, O 1s organic C-O ~533"},
        {"C=O", {{"C 1s", "", 287.8, 287.4, 288.2, 0}, {"O 1s", "", 531.8, 531.3, 532.2, 0}}, "[B] C=O ~3 eV above C-C; [T] O 1s organic C=O 531.5-532"},
        {"O-C=O", {{"C 1s", "", 288.8, 288.4, 289.2, 0}}, "[B] O-C=O 3.8-4.3 eV above C-C; [T] ~288.5"},
        {"carbonate (CO₃)", {{"C 1s", "", 289.3, 288.7, 289.9, 0}, {"O 1s", "", 531.8, 531.3, 532.2, 0}}, "[B] carbonates 289.3 ± 0.6; [T] O 1s metal carbonates 531.5-532"},
        // oxygen
        {"lattice O (metal oxide)", {{"O 1s", "", 529.8, 529.0, 530.6, 0}}, "[T] metal oxides 529-530"},
        // lithium compounds
        {"Li₂CO₃", {{"Li 1s", "", 55.3, 54.9, 55.8, 2}, {"C 1s", "", 289.9, 289.4, 290.4, 1}, {"O 1s", "", 531.8, 531.3, 532.2, 0}}, "[WT] Li 1s 55.1-55.5, C 1s 289.5-290.1, O 1s 531.5-532.0; [T] Li 1s 55.4"},
        {"Li₂O", {{"Li 1s", "", 53.9, 53.4, 54.3, 2}, {"O 1s", "", 528.6, 528.1, 529.0, 0}}, "[WT] O 1s 528.3-528.8, Li 1s 53.6-54.1"},
        {"LiOH", {{"Li 1s", "", 54.9, 54.4, 55.4, 1}, {"O 1s", "", 531.5, 531.0, 532.2, 0}}, "[WT] O 1s 531.1-532.1, Li 1s 54.5-55.3"},
        // aluminium
        {"Al metal", {{"Al 2p", "", 72.6, 72.0, 73.0, 0}}, "[T] 72.6; [Bi] 72.7 ± 0.3; NIST: Yan et al., Appl. Surf. Sci. 37 (1989) 395: 72.3"},
        {"Al₂O₃", {{"Al 2p", "", 74.7, 74.1, 75.3, 2}, {"O 1s", "", 531.1, 530.6, 531.6, 0}}, "[T] Al 2p 74.6, O 1s 531.1; NIST: Yan et al. 1989: 74.8"},
        // copper
        {"Cu or Cu₂O", {{"Cu 2p", "", 932.6, 932.2, 933.2, 0}}, "[B] Cu metal 932.62; [T] Cu and Cu2O 933 (not told apart by Cu 2p: use Cu LMM)"},
        {"CuO", {{"Cu 2p", "", 933.6, 933.2, 934.0, 0}}, "[T] Cu(II) oxide ~933.5"},
        {"Cu²⁺ carbonate-hydroxide", {{"Cu 2p", "", 934.7, 934.3, 935.2, 0}}, "[T] Cu(II) carbonate dihydroxide 934.7"},
        // iron
        {"Fe₂O₃", {{"Fe 2p", "", 710.8, 710.5, 711.2, 0}}, "[T] Fe2O3 710.8"},
        // nickel, manganese, cobalt
        {"NiO", {{"Ni 2p", "", 853.7, 853.4, 854.1, 0}}, "[T] NiO 853.7"},
        {"Ni(OH)₂", {{"Ni 2p", "", 855.6, 855.2, 856.0, 0}}, "[T] Ni(OH)2 855.6"},
        {"MnO₂", {{"Mn 2p", "", 641.8, 641.4, 642.2, 0}}, "[T] MnO2 641.8"},
        {"Mn₂O₃", {{"Mn 2p", "", 641.4, 641.0, 641.8, 0}}, "[T] Mn2O3 641.4"},
        {"Co₃O₄/CoO", {{"Co 2p", "", 779.7, 779.4, 780.1, 0}}, "[T] Co3O4 and CoO 779.7"},
        // vanadium, titanium, niobium
        {"V⁵⁺ (V₂O₅)", {{"V 2p", "", 517.2, 516.8, 517.5, 0}}, "[B] V2O5 517.16 (O 1s 530.0)"},
        {"V⁴⁺ (VO₂)", {{"V 2p", "", 515.6, 515.2, 516.0, 0}}, "[B] VO2 515.6 (O 1s 530.0)"},
        {"V³⁺ (V₂O₃)", {{"V 2p", "", 515.8, 515.4, 516.2, 0}}, "NIST: Horvath et al., Z. Anorg. Allg. Chem. 483 (1981) 181: 515.80"},
        {"TiO₂", {{"Ti 2p", "", 458.5, 458.2, 459.0, 0}}, "[T] TiO2 458.5"},
        {"Nb₂O₅", {{"Nb 3d", "", 207.1, 206.7, 207.6, 0}}, "[T] Nb2O5 207.1 (C 1s 284.8)"},
        // phosphates
        {"phosphate (PO₄)", {{"P 2p", "", 133.3, 132.7, 133.8, 0}}, "[T] metal phosphate ~133"},
        // fluorine
        {"organic F (C-F)", {{"F 1s", "", 688.5, 688.0, 689.0, 0}}, "[T] organic F 688-689"},
        // fluorides, carbonates, phosphates
        {"LiF", {{"F 1s", "", 685.1, 684.6, 685.6, 1}, {"Li 1s", "", 56.1, 55.7, 56.5, 1}}, "[Bi] F 1s 685.1 (standards), Li 1s 56.2; [T] Li 1s 56.1"},
        {"NaF", {{"F 1s", "", 684.5, 684.0, 685.0, 1}, {"Na 1s", "", 1071.4, 1070.9, 1071.9, 1}}, "NIST: Nefedov et al., J. Electron Spectrosc. 10 (1977) 121: F 1s 684.5, Na 1s 1071.3; [Bi] Na 1s 1071.5"},
        {"AlF₃", {{"Al 2p", "", 77.0, 76.4, 77.5, 1}, {"F 1s", "", 687.6, 687.1, 688.1, 3}}, "NIST: Hess et al., J. Catal. 148 (1994) 270: Al 2p 76.9/77.1, F 1s 687.5/687.8"},
        {"Na₂CO₃", {{"Na 1s", "", 1071.6, 1071.2, 1072.1, 2}, {"C 1s", "", 289.4, 289.0, 289.9, 1}, {"O 1s", "", 531.6, 531.2, 532.1, 0}},
         "NIST: Hammond et al., Corros. Sci. 21 (1981) 239: Na 1s 1071.7, C 1s 289.4, O 1s 531.5; Wagner et al., Anal. Chem. 52 (1980) 1445: O 1s 531.8; [Bi] Na 1s 1071.6"},
        {"Li₃PO₄", {{"Li 1s", "", 55.4, 55.0, 55.8, 3}, {"P 2p", "", 133.3, 132.9, 133.7, 1}, {"O 1s", "", 531.3, 530.9, 531.7, 0}}, "[Bi] P 2p3/2 133.3, O 1s 531.3, Li 1s 55.4 (standards)"},
    };
    return lib;
}
// LIBRARY_END

static QVector<SpeciesRef> &library() { static QVector<SpeciesRef> l = builtIn(); return l; }
static QVector<LabelRule> &rules() { static QVector<LabelRule> r; return r; }
static QVector<QStringList> &words() { static QVector<QStringList> w; return w; }
const QVector<SpeciesRef> &speciesLibrary() { return library(); }
const QVector<LabelRule> &labelRules() { return rules(); }
const QVector<QStringList> &sameWords() { return words(); }
const SpeciesRef *confirmed() {
    for (const SpeciesRef &r : speciesLibrary()) if (r.confirmLine >= 0) return &r;
    return nullptr;
}

bool loadSpeciesFile(const QString &path, QString *why) {
    if (path.isEmpty()) { library() = builtIn(), rules().clear(), words().clear(); return true; }
    QFile f(path);
    if (!f.open(QIODevice::ReadOnly)) { *why = QStringLiteral("cannot be opened"); return false; }
    const QByteArray text = f.readAll();
    auto lineAt = [&](qsizetype pos) { return QString::number(text.left(pos).count('\n') + 1); };
    QJsonParseError pe;
    const QJsonDocument d = QJsonDocument::fromJson(text, &pe);
    if (pe.error != QJsonParseError::NoError) { *why = QStringLiteral("line %1: %2").arg(lineAt(pe.offset), pe.errorString()); return false; }
    if (!d.object().value(QLatin1String("species")).isArray()) { *why = QStringLiteral("line 1: no list \"species\""); return false; }
    static std::deque<QByteArray> kept;   // the library holds pointers
    auto keep = [&](const QString &t) { kept.push_back(t.toUtf8()); return kept.back().constData(); };
    QVector<SpeciesRef> lib = builtIn();
    QVector<LabelRule> labels;
    QVector<QStringList> same;
    qsizetype pos = text.indexOf("\"species\"");
    static const QRegularExpression lineName(QStringLiteral("^[A-Z][a-z]? [1-7][spdf]$"));
    for (const QJsonValue &v : d.object().value(QLatin1String("species")).toArray()) {
        const QJsonObject o = v.toObject();
        const QString name = o.value(QLatin1String("name")).toString();
        if (const qsizetype p = text.indexOf(name.toUtf8(), pos + 1); p >= 0 && !name.isEmpty()) pos = p;
        auto bad = [&](const QString &t) { *why = QStringLiteral("line %1: %2%3").arg(lineAt(pos), name.isEmpty() ? QString() : name + QStringLiteral(": "), t); return false; };
        if (name.isEmpty()) return bad(QStringLiteral("a species without a name"));
        if (name.contains(QLatin1String(" or ")) || std::any_of(lib.cbegin(), lib.cend(), [&](const SpeciesRef &r) { return name == QString::fromUtf8(r.name); })) return bad(QStringLiteral("this name is taken or contains \" or \""));
        SpeciesRef r{keep(name), {}, keep(o.value(QLatin1String("source")).toString())};
        for (const QJsonValue &sv : o.value(QLatin1String("sites")).toArray()) {
            const QJsonObject t = sv.toObject();
            const QString line = t.value(QLatin1String("line")).toString();
            const double be = t.value(QLatin1String("be")).toDouble(NAN), lo = t.value(QLatin1String("lo")).toDouble(NAN), hi = t.value(QLatin1String("hi")).toDouble(NAN);
            const int n = t.value(QLatin1String("n")).toInt(-1);
            if (!lineName.match(line).hasMatch()) return bad(QStringLiteral("\"line\" must be a line such as C 1s"));
            if (!(lo > 0 && lo <= be && be <= hi && hi - lo < 20)) return bad(QStringLiteral("%1: \"lo\", \"be\", \"hi\" must be energies in eV in this order").arg(line));
            if (n < 0 && t.contains(QLatin1String("n"))) return bad(QStringLiteral("%1: \"n\" must be a whole number").arg(line));
            r.sites.push_back({keep(line), keep(t.value(QLatin1String("label")).toString()), be, lo, hi, std::max(0, n), t.value(QLatin1String("starts")).toBool(true)});
        }
        if (r.sites.isEmpty()) return bad(QStringLiteral("no \"sites\""));
        for (const QJsonValue &e : o.value(QLatin1String("not_checked")).toArray()) r.notChecked << e.toString();
        if (const QJsonObject c = o.value(QLatin1String("confirm")).toObject(); !c.isEmpty()) {
            for (int k = 0; k < r.sites.size(); ++k) {
                if (c.value(QLatin1String("line")).toString() == QLatin1String(r.sites[k].line)) r.confirmLine = k;
                if (c.value(QLatin1String("in")).toString() == QLatin1String(r.sites[k].line) && c.value(QLatin1String("site")).toString() == QString::fromUtf8(r.sites[k].label)) r.confirmIn = k;
            }
            if (r.confirmLine < 0 || r.confirmIn < 0 || QLatin1String(r.sites[r.confirmLine].line) != QLatin1String("F 1s") || QLatin1String(r.sites[r.confirmIn].line) != QLatin1String("C 1s") || r.sites[r.confirmLine].n < 1 || r.sites[r.confirmIn].n < 1)
                return bad(QStringLiteral("\"confirm\" needs a site in F 1s and one in C 1s, both with \"n\""));
        }
        if (const QJsonObject l = o.value(QLatin1String("label")).toObject(); !l.isEmpty()) {
            LabelRule rule{l.value(QLatin1String("name")).toString(), l.value(QLatin1String("pattern")).toString(), {}};
            const QJsonObject need = l.value(QLatin1String("needs")).toObject();
            for (auto it = need.begin(); it != need.end(); ++it) rule.need.push_back({it.key(), it.value().toDouble()});
            if (rule.name.isEmpty() || rule.pattern.isEmpty() || !QRegularExpression(rule.pattern).isValid() || rule.need.isEmpty()) return bad(QStringLiteral("\"label\" needs \"name\", \"pattern\" and \"needs\""));
            labels << rule;
        }
        QStringList w;
        for (const QJsonValue &e : o.value(QLatin1String("same_as")).toArray()) w << e.toString().toLower();
        if (w.size() > 1) same << w;
        const QString after = o.value(QLatin1String("after")).toString();   // the order decides between equally near energies
        const auto at = std::find_if(lib.begin(), lib.end(), [&](const SpeciesRef &x) { return after == QString::fromUtf8(x.name); });
        lib.insert(at == lib.end() ? lib.size() : at - lib.begin() + 1, r);
    }
    library() = lib, rules() = labels, words() = same;
    return true;
}
}  // namespace xps
