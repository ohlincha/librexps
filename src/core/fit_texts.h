#pragma once
// Every text the peak fitting can show, in one place: one plain sentence each, naming its line and saying what it means
// for the number. The window and the command line use the same texts.
#include "core/fit.h"

namespace xps {
namespace fit {
namespace texts {
inline QString s(const char *t) { return QString::fromUtf8(t); }

inline QString peaks(const QVector<int> &n) {   // peak 2; peaks 1, 2 and 4
    QStringList t;
    for (int i : n) t << QString::number(i);
    if (t.size() < 2) return s("peak ") + t.join(QString());
    const QString last = t.takeLast();
    return s("peaks ") + t.join(s(", ")) + s(" and ") + last;
}
inline QString element(const QString &line) { return line.section(' ', 0, 0); }
inline QString an(const QString &el) { return (QStringLiteral("AEFHILMNORSX").contains(el[0]) && (el.size() == 1 || QStringLiteral("AEIO").contains(el[0])) ? s("an ") : s("a ")) + el; }   // an Al, an F, a Li
inline QString percentText(double p) { return fixed(p, p < 10 ? 1 : 0); }

inline QString errText(double e, int d) {   // an uncertainty is never shown as zero: one digit more, then "< 0.001"
    if (!std::isfinite(e)) return QString();
    for (int n = d; n <= d + 1; ++n) if (const QString t = fixed(e, n); t.toDouble() > 0) return t;
    return s("< ") + fixed(std::pow(10., -d - 1), d + 1);
}
// value ± uncertainty; the value with as many digits as its uncertainty
inline QString pm(double v, double e, int d) {
    const QString u = errText(e, d);
    if (u.isEmpty()) return fixed(v, d);
    return fixed(v, std::max(d, int(u.section(QLatin1Char('.'), 1).size()))) + s(" ± ") + u;
}
inline QString listed(const QStringList &t) { return t.size() < 2 ? t.join(QString()) : t.mid(0, t.size() - 1).join(s(", ")) + s(" and ") + t.last(); }
// the at.% are of the elements measured, not of the sample; lines: C 1s, O 1s
inline QString ofOnly(const QStringList &in, const QStringList &lines) { return s("%1 only: %2 not measured.").arg(listed(in), listed(lines)+ (lines.size() > 1 ? s(" were") : s(" was"))); }
inline QString theseOnly(const QStringList &in, const QStringList &lines) { return s("At.% of ") + ofOnly(in, lines); }
inline QString measureOrRatio(const QStringList &lines, const QString &ratio) { return s("Measure %1, or report the ratio %2.").arg(listed(lines), ratio); }
inline QString chiValue(double x) { return fixed(x, x < 10 ? 2 : 0); }   // far from 1 the decimals say nothing
inline QString withRange(const QString &line) { return s("Report %1 with this range.").arg(element(line)); }
inline QString withErr(const QString &line) { return s("Report %1 only with its ±.").arg(element(line)); }
inline QString notDetected() { return s("not detected"); }
inline QString sigmas(double x) { return s("%1σ, 3σ are needed").arg(fixed(x, 1)); }
inline QString noneAgrees() { return s("no compound fits the other lines too"); }
inline QString agrees(const QStringList &lines) { return s("%1 %2").arg(lines.join(s(", ")), lines.size() > 1 ? s("agree") : s("agrees")); }
inline QString toDecide(const QStringList &lines) { return s("to decide, measure %1").arg(lines.join(s(", "))); }
// no fit
inline QString fewPoints(const QString &line, int n) { return s("%1: no area. Only %2 points in the range.").arg(line).arg(n); }
inline QString notCovered(const QString &line) { return s("%1: no area. Line not in the scan.").arg(line); }
inline QString noBackground(const QString &line) { return s("%1: no area. No background beside the peak.").arg(line); }
// the counts still rise where the scan ends
// near: the counts hardly rise any more there; low: the scan ends towards low binding energy
inline QString onFlank(const QString &line, double end, bool low, bool near) {
    return s("%1: no area. Scan ends at %2 eV, %3 the maximum. %4 missing.").arg(line, fixed(end, 1), near ? s("near") : s("before"), !near ? s("Most of the peak") : low ? s("Low-energy side") : s("High-energy side"));
}
inline Note without(const QStringList &lines, const QString &remedy) {
    QStringList el;
    for (const QString &l : lines) el << element(l);
    return {Topic::Amounts, Weight::Check, s("%1 %2 a peak but no area. Without %3, every at.% is too high.").arg(lines.join(s(" and ")), lines.size() > 1 ? s("have") : s("has"), el.join(s(" and "))), remedy, {}};
}
inline QString measureTo(double be) { return s("Measure to about %1 eV.").arg(fixed(be, 0)); }
inline QString widerRange() { return s("Measure again with a wider range."); }
inline QString moreBackground() { return s("Choose a range with one line and flat background on both sides, or measure it."); }
inline QString weak(const QString &line, double limit) { return s("%1: signal too weak for an area. Area below %2 cps eV.").arg(line, fixed(limit, 0)); }
inline QString cutOff(const QString &line) { return s("%1: no area. Scan ends inside the peak.").arg(line); }
// the counts rise towards an end of the scan where this line cannot be
inline QString otherLineBegins(const QString &line, double limit) {
    return (std::isfinite(limit) ? s("%1: not seen. Area below %2 cps eV.").arg(line, fixed(limit, 0)) : s("%1: no area.").arg(line)) + s(" Another line begins at the end of the scan.");
}
inline QString endBefore(double be) { return s("End the range at about %1 eV, before the counts rise.").arg(fixed(be, 0)); }
inline QString noPeak(const QString &line, double limit) {
    return std::isfinite(limit) ? s("%1: no peak above the noise. Area below %2 cps eV.").arg(line, fixed(limit, 0)) : s("%1: no peak above the noise.").arg(line);
}
inline QString failed(const QString &line) { return s("%1: no area. Fit found no solution. Try other start values.").arg(line); }
inline QString notSettled(const QString &line) { return s("%1: no area. Fit did not settle. Use fewer peaks or fix a width.").arg(line); }
inline QString stopped(const QString &line) { return s("%1: no area. Calculation stopped.").arg(line); }
inline QString noModel(const QString &line) { return s("%1: no area. No model and no fit in the file.").arg(line); }
inline QString followsMissing(const QString &line, const QString &other) { return s("%1: no area. It depends on %2. Fit %2 first.").arg(line, other); }
inline QString circle(const QString &line) { return s("%1: no area. Its area depends on a line that depends on %1.").arg(line); }

// what to know about a number
inline Note rangeCut(const QString &line, double lo, double hi, double below, double above) {   // the ends of the scan
    const bool a = below < lo, b = above > hi;
    const QString where = a && b ? s("below %1 and above %2 eV").arg(fixed(lo, 1), fixed(hi, 1)) : a ? s("below %1 eV").arg(fixed(lo, 1)) : s("above %1 eV").arg(fixed(hi, 1));
    return {Topic::ThisFit, Weight::Info, s("%1: fitted from %2 to %3 eV only. Counts are higher %4.").arg(line, fixed(lo, 1), fixed(hi, 1), where), QString(), {}};
}
inline Note partnerOutside(const QString &line) { return {Topic::Amounts, Weight::Info, s("%1: only one peak of the doublet measured. Area of the other is calculated.").arg(line), QString(), {}}; }
inline Note partlyCut(const QString &line, long percent) { return {Topic::Amounts, Weight::Check, s("%1: area uncertain. Signal at the end of the scan is still %2 % of the peak height.").arg(line).arg(percent), s("Measure again with a wider range."), {}}; }
inline QString unsaid() { return QStringLiteral(" "); }   // the brief text of a note whose other sentences say it already
inline Note misfit(const QString &line, double chi2r) {
    return {Topic::ThisFit, Weight::DoNotUse, s("%1: fit misses the data. Sum is on average %2 × the noise away from them.").arg(line, fixed(std::sqrt(chi2r), 1)), s("Add a peak at the largest residual, or change range or background."), {}, unsaid()};
}
// a fifth, as for every ±: below it the amount can be reported with its error
// how much an at.% changes when the area of its line is wrong by this fraction: less than the area, for the sample stays 100 %
inline double atOff(double at, double part) { const double w = std::min(part, 1.), x = at / 100; return x * w < 0.999 ? at * w * (1 - x) / (1 - x * w) : at; }
inline QString byPart(double percent) { return percent >= 100 ? s("100 % or more") : s("about %1 %").arg(percentText(percent)); }
inline QString atText(double at) { return at < 0.1 ? s("less than 0.1 at.%") : fixed(at, at < 10 ? 1 : 0) + s(" at.%"); }
inline QString shortAt(double at) { return atText(at).replace(s(".0 at.%"), s(" at.%")); }   // of an estimate: 6 at.%
inline QString improveFirst() { return s("Improve the fit first."); }
inline QString improveOrReport() { return s("Improve the fit, or report the amount with this error."); }
inline Note misfitAmounts(const QString &line, double percent, double at) {   // at: NAN without an at.%
    const bool lost = percent >= 19.5;   // as shown
    return {Topic::Amounts, lost ? Weight::DoNotUse : Weight::Check, s("%1: fit misses the data. %2.").arg(line, std::isfinite(at) ? s("Area may be wrong by %1, %2 by about %3").arg(byPart(percent), element(line), atText(atOff(at, percent / 100))) : s("Total may be wrong by %1").arg(byPart(percent))), lost ? improveFirst() : improveOrReport(), {},
            s("Fit misses the data. %1 may be wrong by %2.").arg(std::isfinite(at) ? element(line) : s("Total"), std::isfinite(at) ? shortAt(atOff(at, percent / 100)) : percentText(std::min(percent, 100.)) + (percent > 100 ? s(" % or more") : s(" %")))};
}
inline QString improve(const QString &from) { return s("Improve the fit of %1 first.").arg(from); }
// how far the total of a fit that misses its data may be wrong: the largest of the misfit, ± and the change with other backgrounds, one number for all of them
inline double offPercent(const Fit &f) {
    double by = std::max(f.wrongBy(), std::isfinite(f.totalErr) ? f.totalErr / f.total : 0.);
    if (std::isfinite(f.low) && std::isfinite(f.high)) by = std::max({by, 1 - f.low / f.total, f.high / f.total - 1});
    return 100 * by;
}
inline QString offBy(const Fit &f) { return s("may be wrong by about %1").arg(std::isfinite(f.at) ? atText(atOff(f.at, offPercent(f) / 100)) : percentText(offPercent(f)) + s(" %")); }
inline Note notDetermined(const QString &line, double lo, double hi) {   // at.%
    return {Topic::Amounts, Weight::DoNotUse, s("%1: amount not determined. Other backgrounds give %2 to %3 at.%.").arg(line, fixed(std::max(0., lo), 1), fixed(hi, 1)), s("Fit or measure a range with background on both sides of the peak."), {}};
}
inline Note misfitSpecies(const QString &line) {
    return {Topic::Species, Weight::DoNotUse, s("%1: fit misses the data. Its peaks do not show the compounds.").arg(line), s("Do not name species."), {}, s("Fit misses the data.")};
}
inline Note smallMisfit(const QString &line, double chi2r) {
    return {Topic::ThisFit, Weight::Check, s("%1: sum is on average %2 × the noise away from the data.").arg(line, fixed(std::sqrt(chi2r), 1)), s("Residual high at one place: add a peak. High and low across a peak: change its shape."), {}, unsaid()};
}
inline Note leaves(const QString &line, double be) {
    return {Topic::ThisFit, Weight::Check, s("%1: background leaves the data at %2 eV.").arg(line, fixed(be, 0)), s("Change the range."), {}, s("Background off at %1 eV.").arg(fixed(be, 0))};
}
inline Note several(const QString &line, int peak) {
    return {Topic::Species, Weight::Check, s("%1: peak %2 is too wide for a single species. It stands for several.").arg(line).arg(peak), s("Use its area only as their sum."), {peak}};
}
inline Note manyPeaks(const QString &line) { return {Topic::Species, Weight::Info, s("%1: one oxidation state gives several peaks. A single peak is not the amount of a species.").arg(line), s("Use the total. Find the oxidation state from the shape of the whole line."), {}}; }
// Na KLL at the high-energy end of O 1s; percent: its area relative to Na 1s
inline QString peaksAt(const QVector<int> &n, const QString &be) { return s("%1 (%2 eV)").arg(peaks(n), be); }
inline Note augerNot(const QVector<int> &n, const QString &be) {
    return {Topic::Amounts, Weight::Info, s("O 1s: %1 %2 counted as O, not as Na KLL. No Na 1s peak in this sample.").arg(peaksAt(n, be), n.size() > 1 ? s("are") : s("is")), QString(), n};
}
inline Note auger(const QVector<int> &n, const QString &be, double percent, double usual) {
    return {Topic::Amounts, Weight::Info, s("O 1s: %1 %2 counted as Na KLL, not as O. Area %3 % of Na 1s, expected about %4 %.").arg(peaksAt(n, be), n.size() > 1 ? s("are") : s("is"), percentText(percent), fixed(usual, 0)), QString(), n};
}
inline Note augerMore(const QVector<int> &n, const QString &be, double percent, double usual, double more) {   // more: NAN when no other O was found
    return {Topic::Amounts, Weight::Check, s("O 1s: %1 %2 counted as Na KLL, not as O. Area %3 % of Na 1s, expected only about %4 %. %5").arg(peaksAt(n, be), n.size() > 1 ? s("are") : s("is"), percentText(percent), fixed(usual, 0), std::isfinite(more) ? s("If the rest is O, the O area is %1 % larger.").arg(percentText(more)) : s("The rest may be O.")), std::isfinite(more) ? s("Report O up to this larger value, unless the sample cannot contain water or organic O.") : s("Check the sample for water and organic O before you report O."), n};
}
inline Note augerAlone(const QVector<int> &n, const QString &be, double more) {
    return {Topic::Amounts, Weight::Check, s("O 1s: %1 %2 counted as Na KLL, not as O. No Na 1s area to compare with.%3").arg(peaksAt(n, be), n.size() > 1 ? s("are") : s("is"), std::isfinite(more) ? s(" If this is O, the O area is %1 % larger.").arg(percentText(more)) : QString()), s("Measure Na 1s."), n};
}
inline Note augerPart(const QVector<int> &n, const QString &be, double percent, double limit, double part, double most, bool matters) {   // part, most: of the O area
    return {Topic::Amounts, matters ? Weight::Check : Weight::Info, s("O 1s: %1 %2 too large for Na KLL alone: %4 % of Na 1s, expected at most about %5 %. Not counted as O: %3 % of the O area, up to %6 % possible.").arg(peaksAt(n, be), n.size() > 1 ? s("are") : s("is"), percentText(part), percentText(percent), fixed(limit, 0), percentText(most)), matters ? s("Check the sample for water and organic O before you report O.") : QString(), n};
}
inline Note foreign(const QString &line, int peak, double be, const QString &other) {
    return {Topic::Amounts, Weight::Info, s("%1: peak %4 (%2 eV) is taken as %3, not counted in %1.").arg(line, fixed(be, 1), other).arg(peak), QString(), {peak}};
}
inline Note potassium(const QString &line, int peak, double be, double be2, bool k2s) {
    return {Topic::Amounts, Weight::Info, s("%1: peak %5 (%2 and %3 eV) is K 2p (2p₃/₂ and 2p₁/₂%4), not counted as C.").arg(line, fixed(be, 1), fixed(be2, 1), k2s ? s("; K 2s shows K") : QString()).arg(peak), QString(), {peak}};
}
inline QString count(int n) { return n == 1 ? s("1 peak") : s("%1 peaks").arg(n); }
// why the model has something that a simpler one lacks: the reduced chi-square without it
inline Note whyPotassium(const QString &line, int peak, double without) {
    return {Topic::ThisFit, Weight::Info, s("%1: reduced χ² without the K 2p doublet (peak %2) is %3.").arg(line).arg(peak).arg(chiValue(without)), QString(), {peak}, s("Without K 2p: %1.").arg(chiValue(without))};
}
inline Note whyTail(const QString &line, int peak, bool graphite, double chi, int n, double without, int m) {
    const QString tail = graphite ? s("the asymmetric tail of graphite") : s("an asymmetric tail"), x = fixed(without, 2);
    const QString why = without > chi + 0.02 ? s("Best fit with symmetric peaks only: reduced χ² %1").arg(x)
        : m > n ? s("Symmetric peaks fit as well (reduced χ² %1) only with %2 components instead of %3").arg(x).arg(m).arg(n)
        : s("Symmetric peaks fit about as well (reduced χ² %1)").arg(x);
    return {Topic::ThisFit, Weight::Info, s("%1: peak %2 has %3. %4.").arg(line).arg(peak).arg(tail, why), QString(), {peak},
            s("Without the %1tail: %2%3.").arg(graphite ? s("graphite ") : QString(), chiValue(without), !(without > chi + 0.02) && m > n ? s(" with %1").arg(count(m)) : QString())};
}
inline Note maybePotassium(const QString &line, int peak, double be, double be2, double percent) {
    return {Topic::Amounts, Weight::Check, s("%1: peak %5 (%2 eV) may be K 2p, not C. K 2p₁/₂ at %3 eV is uncertain. Counted as C: %4 % of the area.").arg(line, fixed(be, 1), fixed(be2, 1), percentText(percent)).arg(peak), s("Measure K 2s (378 eV)."), {peak}};
}
// a line of another element where the scan has its own; second: both peaks of its doublet are in the data; split: its other peak may be under the rest
inline Note otherElement(const QString &line, const QVector<int> &n, const QString &other, double split, bool second, double percent, const QString &strong, double be, double rest = NAN) {   // rest: % of the area left for the scan's own line when the other line is also under the main peak
    QStringList t;
    for (int k : n) t << QString::number(k);
    return {Topic::Amounts, Weight::Check, s("%1: %2 %3 may be %4, not %5.%6 Counted as %5: %7 % of the area.").arg(line, n.size() > 1 ? s("peaks") : s("peak"), t.join(s(" and ")), other, element(line),
            second ? s(" Both peaks of the doublet fit.") : split > 0 ? s(" Its second peak is then under the rest, %1 eV higher.").arg(fixed(split, 1)) : QString(), percentText(percent)) + (std::isfinite(rest) ? s(" More of it may be under the main peak: %1 is then only about %2 % of the area.").arg(element(line), fixed(rest, 0)) : QString()), s("Measure %1 (%2 eV).").arg(strong, fixed(be, 0)), n};
}
inline Note copies(const QString &line, double distance) {
    return {Topic::Species, Weight::Check, s("%1: peaks %2 eV apart may be copies from uneven charging. Use the total, not the components.").arg(line, fixed(distance, 1)), s("Measure again with better charge compensation."), {}};
}
inline Note equalSteps(const QString &line, double distance) {
    return {Topic::Species, Weight::Check, s("%1: peaks %2 eV apart occur in other lines too. Some may come from uneven charging. The total does not change.").arg(line, fixed(distance, 1)), s("Name only peaks that another line of the same compound confirms."), {}};
}
inline Note undecided(const QString &line, int n, double chi, int other, double chi2, const QString &positions) {
    return {Topic::ThisFit, Weight::Check, s("%1: undecided between %2 and %3 components (reduced χ² %5 and %6; the %3 are at %4 eV).").arg(line).arg(n).arg(other).arg(positions, chiValue(chi), chiValue(chi2)), s("Choose a model only when another line of the same compound supports it."), {},
            s("Reduced χ² %1 with %2, %3 with %4; ideal is 1.").arg(chiValue(chi), count(n), chiValue(chi2)).arg(other)};
}
inline QString nth(int n) {
    static const char *const t[] = {"a second", "a third", "a fourth", "a fifth"};
    return n >= 2 && n <= 5 ? s(t[n - 2]) : s("one more");
}
inline QString whichPeak(int n) { static const char *const t[] = {"Second", "Third", "Fourth", "Fifth", "Sixth"}; return n >= 2 && n <= 6 ? s(t[n - 2]) : s("Additional"); }
inline Note suffices(const QString &line, int n, const QStringList &at, double most) {   // at: the energies of the peaks that are not detected; most: their upper limit together (at.%)
    const QString more = at.size() > 1 ? s("others at %1 eV").arg(at.join(s(" and "))) : s("%1 at %2 eV").arg(nth(n + 1), at.value(0));
    return {Topic::ThisFit, Weight::Info, s("%1: %2 %3 the data; %4%5 cannot be excluded.").arg(line, count(n), n == 1 ? s("describes") : s("describe"), more, std::isfinite(most) ? s(", up to %1 at.%%2,").arg(fixed(most, 1), at.size() > 1 ? s(" together") : QString()) : QString()), QString(), {},
            (at.size() > 1 ? s("More peaks possible: %1 eV").arg(at.join(s(" and "))) : s("%1 peak possible: %2 eV").arg(whichPeak(n + 1), at.value(0))) + (std::isfinite(most) ? s(", %1up to %2 at.%.").arg(at.size() > 1 ? s("together ") : QString(), fixed(most, 1)) : s("."))};
}
inline QString eachShare(const QStringList &shares) {   // Peak 1: 48 %. Peak 2: 51 to 52 %.; more than two in one sentence
    QString t = shares.join(shares.size() > 2 ? s("; ") : s(". ")) + s(".");
    if (shares.size() > 2) t.replace(s("; Peak "), s("; peak "));
    return t;
}
// that peak could take more than a fifth of a peak beside it
inline Note sharesDepend(const QString &line, int n, const QStringList &at, const QStringList &shares) {
    return {Topic::Species, Weight::Check, s("%1: shares depend on %2 at %3 eV, not excluded. %4").arg(line, at.size() > 1 ? s("other peaks") : nth(n + 1) + s(" peak"), at.join(s(" and ")), eachShare(shares)), s("Report these ranges, or only the total."), {}, eachShare(shares)};
}
// the larger model, of n peaks, has only peaks more that are this small a part of the line
inline Note tiny(const QString &line, int n, const QStringList &at, const QVector<int> &shown, double percent, double sigma) {   // shown: their numbers when the model shown has them, else empty
    const bool more = at.size() > 1;
    return {Topic::ThisFit, Weight::Check, s("%1: the additional %2 at %3 eV %4 %5 % of the line (%6σ).").arg(line, more ? s("peaks") : s("peak"), at.join(s(" and ")), more ? s("are together") : s("is"), percentText(percent), fixed(sigma, 1)) + (more ? s(" Too little to be sure: not used.") : s(" Too little to be sure: not used.")),
            !shown.isEmpty() ? s("Do not report %1.").arg(peaks(shown)) : more ? s("Do not report these peaks.") : s("Do not report %1 peak.").arg(nth(n)), {},
            more ? s("%1 uncertain: %2 eV, together %3 % of the line.").arg(shown.isEmpty() ? s("Peaks") : QStringLiteral("P") + peaks(shown).mid(1), at.join(s(" and ")), percentText(percent))
                 : s("%1 uncertain: %2 eV, %3 % of the line.").arg(shown.isEmpty() ? whichPeak(n) + s(" peak") : s("Peak %1").arg(shown[0]), at.value(0), percentText(percent))};
}
inline Note undecidedTotal(const QString &line, double percent, bool matters, bool same, double other, bool at) {   // other: the total of the other model; same: within the ±
    return {Topic::Amounts, matters ? Weight::Check : Weight::Info, s("%1: total changes by %2 % of its value between the two models.").arg(line, fixed(percent, 1)), matters ? s("Report the total of both models, or choose one.") : QString(), {},
            same ? s("Same in both models.") : s("Other model: %1.").arg(fixed(other, at) + (at ? s(" at.%") : s(" cps eV")))};
}
inline Note undecidedShares(const QString &line, const QStringList &shares, const QVector<int> &n, bool tiny = false, const QVector<int> &shown = {}) {   // tiny: a peak is not to be reported; shown: its number when the model shown has it
    return {Topic::Species, Weight::Check, shares.isEmpty() ? s("%1: shares depend on the model.").arg(line) : line + s(": ") + (shown.isEmpty() ? QString() : s("%1 not proven. ").arg(peaks(shown))) + eachShare(shares), !tiny ? s("Report the shares of both models.") : s("Report %1 only.").arg(peaks(n)), n, QString(), false, false, NAN, NAN, QString(), shown};
}
inline QString share(int peak, double a, double b) { const QString x = fixed(std::min(a, b), 0), y = fixed(std::max(a, b), 0); return s("Peak %1: %2 %").arg(peak).arg(x == y ? x : x + s(" to ") + y); }
inline QString shareNot(const QString &what, double be, double sigma, double most) { return s("%1 (%2 eV): not detected (%3)").arg(what, fixed(be, 1), sigmas(sigma)) + (std::isfinite(most) ? s(", at most %1 at.%").arg(fixed(most, 1)) : s(", amount not determined")); }
inline QString shareOne(const QString &what, double be, double percent) { return s("%1 (%2 eV): 0 or %3 %").arg(what, fixed(be, 1), fixed(percent, 0)); }
inline Note atLimit(const QString &line, int peak, const QString &parameter, bool matters) {
    return {Topic::ThisFit, matters ? Weight::Check : Weight::Info, s("%1: %3 of peak %2 stopped at its limit.").arg(line).arg(peak).arg(parameter), matters ? s("Do not report this %1. Remove the peak if it is not plausible.").arg(parameter) : QString(), {peak}};
}
inline QString noShare() { return s("Fit misses the data. Do not use the areas of its peaks."); }
inline QString noAreaShort() { return s("no area"); }
inline Note noArea(const QString &line, int peak, double be) {   // the fit has put it to 0
    return {Topic::ThisFit, Weight::Info, s("%1: peak %2 (%3 eV) has no area.").arg(line).arg(peak).arg(fixed(be, 1)), s("Remove peak %1.").arg(peak), {peak}};
}
inline Note background(const QString &line, double lo, double hi, bool percent) {   // the lowest and highest value of all backgrounds, with ± on both sides
    const int d = percent ? 1 : 0;
    return {Topic::Amounts, Weight::Check, s("%1: with ± and other backgrounds: %2 to %3 %4.").arg(line, fixed(std::max(0., lo), d), fixed(hi, d), percent ? s("at.%") : s("cps eV")), withRange(line), {}, QString(), false, true};
}
inline Note backgroundOpen(const QString &line) {
    return {Topic::Amounts, Weight::Check, s("%1: no other background describes the data. ± does not contain the choice of background.").arg(line), s("Check that the background follows the data on both sides of the peak."), {}};
}
inline QString restsOn(const QString &line, const QString &from) { return s("%1 depends on %2, and that fit misses the data.").arg(element(line), from); }
inline QString wrongBy(const QString &line, double part, double at) { return s("%1 may be wrong by %2.").arg(element(line), std::isfinite(at) ? shortAt(at * part) : percentText(100 * part) + s(" %")); }
inline QString notReported() { return s("not to be reported"); }
inline QString lostSource(const QString &from) { return s("Do not report the amount from %1. See its tab.").arg(from); }
inline QString noAtOwn(const QString &line) { return s("%1 has a peak but no area and no at.%. All other at.% are too high.").arg(element(line)); }
inline Note expectedArea(const Expected &e, const QString &line) {
    const QString t = s("%1: from %2, %3 ± %4 cps eV of %5 expected; fitted: %6.").arg(line, e.from, fixed(e.area, 0), fixed(e.err, 0), e.line, fixed(e.fitted, 0));
    if (e.differs && !e.misses) return {Topic::Amounts, Weight::Check, t + s(" Difference above 2σ: %1 area uncertain.").arg(element(line)), s("Check the sum at the %1 peaks. Do not report %1 before it follows the data.").arg(element(line)), e.peaks,
                                       s("%1: %2 ± %3 cps eV expected from %4, %5 fitted. Difference above 2σ.").arg(e.line, fixed(e.area, 0), fixed(e.err, 0), e.from, fixed(e.fitted, 0))};
    return {Topic::Amounts, e.misses ? Weight::Check : Weight::Info, t, e.misses ? improve(e.from) : QString(), e.peaks, e.misses ? restsOn(line, e.from) : QString()};
}
// a line of another element in a saved model whose own strong line gives no area in this sample
inline Note notSeparable(const QString &line, const QString &other, const QString &from) {
    return {Topic::Amounts, Weight::Check, s("%1: %2 cannot be separated. This sample has no %3. Any %2 area is counted as %4.").arg(line, other, from, element(line)), s("Measure %1, or make sure that the sample contains no %2.").arg(from, from.section(' ', 0, 0)), {}};
}
inline Note notNeeded(const QString &line, const QString &other, const QString &from) {
    return {Topic::Amounts, Weight::Info, s("%1: %2 left out. %3 has no peak in this sample.").arg(line, other, from), QString(), {}};
}
inline Note sourceUnfitted(const QString &line, const QString &other, const QString &from) {
    return {Topic::Amounts, Weight::Check, s("%1: %2 cannot be separated. %3 has no fit. The %2 area is counted as %4.").arg(line, other, from, element(line)), s("Improve the fit of %1 first.").arg(from), {}};
}
inline QString onlyOthers(const QString &line) { return s("%1: all peaks of the model belong to lines that this sample does not have.").arg(line); }
inline Note known(const QString &line, const QString &other, int peak, double share, double err) {   // other: the line of the peak
    const QString who = other == line ? s("peak %1").arg(peak) : s("peak %1 (%2)").arg(peak).arg(other), not1 = other == line ? QString() : s(", not counted as %1").arg(element(line));
    return {Topic::Amounts, Weight::Info, s("%1: %2 is %3 % of the signal, from its known area%4. ± of %1 includes it.").arg(line, who, pm(share, err, 0), not1), QString(), {peak}};
}
inline Note tungsten5p(const QString &line, const QVector<int> &n) {
    return {Topic::Amounts, Weight::Info, s("%1: %2 %3 W 5p₃/₂, not part of the %1 area.").arg(line, peaks(n), n.size() > 1 ? s("are") : s("is")), QString(), n};
}
inline QString footer() {
    return s("± is 1σ from counting noise and peak shape, without background, sensitivity factors and energy scale.");
}

inline QString onlySum() { return s("Use only their sum."); }
inline Note oneShape(const QString &line, const QVector<int> &n) {
    return {Topic::Species, Weight::Check, s("%1: one peak with a tail fits about as well as %2. Different species not proven.").arg(line, peaks(n)), onlySum(), n};
}
// Why no compound is named. Larger: other lines at these energies are more than half of the signal; Beside: they are there, but not larger;
// MayBe: the data do not show that the peak is this line at all; Open: no compound can be named, without a reason that is known here
enum class Why { Larger, Beside, MayBe, Open };
// be: the energies of these peaks; other: the lines of other elements
// loose: the energy scale is not referenced either; the first reason, because it holds for every line
inline Note noSpecies(const QString &line, const QVector<int> &n, const QVector<double> &be, Why why, const QString &other, bool loose = false, bool whole = false) {   // whole: these are all peaks of the line
    const QString el = element(line), remedy = s(n.size() == 1 || why == Why::MayBe ? "Do not name %1 compound from this line." : "Use only their total. Do not name %1 compound from this line.").arg(an(el));
    const QString who = whole ? line : n.size() == 1 ? s("Peak %1").arg(n[0]) : s("P") + peaks(n).mid(1);
    const QString brief = (loose && (why == Why::Larger || why == Why::Beside) ? s("Energy scale not referenced. ") : QString())
        + (why == Why::Larger ? s("%1 hidden under %2.") : why == Why::Beside ? (whole || n.size() == 1 ? s("%1 overlaps with %2.") : s("%1 overlap with %2.")) : why == Why::MayBe ? s("%1 may be %2.") : s("%1: compound not identified.")).replace(s("%1"), who).replace(s("%2"), other);
    loose = loose && (why == Why::Larger || why == Why::Beside);
    if (loose && n.size() == 1)
        return {Topic::Species, Weight::Check, s("%1: energy scale not referenced, peak %2 %3 %4. %5 eV does not identify the %6 compound.").arg(line).arg(n[0]).arg(why == Why::Larger ? s("lies under the larger") : s("overlaps with"), other, fixed(be[0], 1), el), remedy, n, brief};
    if (loose)
        return {Topic::Species, Weight::Check, s("%1: energy scale not referenced, %2 %3 %4. Their energies do not identify the %5 compounds.").arg(line, peaks(n), why == Why::Larger ? s("lie under the larger") : s("overlap with"), other, el), remedy, n, brief};
    if (n.size() == 1)
        return {Topic::Species, Weight::Check, s("%1 (peak %2, %3 eV) ").arg(line).arg(n[0]).arg(fixed(be[0], 1))
                + (why == Why::Larger ? s("lies under the larger %2. Its energy does not identify the %1 compound.").arg(el, other)
                   : why == Why::Beside ? s("overlaps with %2. Its energy does not identify the %1 compound.").arg(el, other)
                   : why == Why::MayBe ? s("may be %2, not %1. It shows no %1 compound.").arg(el, other) : s("cannot be assigned to %1 compound.").arg(an(el))), remedy, n, brief};
    QStringList t;
    for (int i = 0; i < n.size(); ++i) t << s("%1 (%2 eV)").arg(n[i]).arg(fixed(be[i], 1));
    const QString last = t.takeLast();
    return {Topic::Species, Weight::Check, s("%1: peaks %2 and %3 ").arg(line, t.join(s(", ")), last) + (why == Why::Larger ? s("lie under the larger %2. Their energies do not identify the %1 compounds.").arg(el, other)
        : why == Why::Beside ? s("overlap with %2. Their energies do not identify the %1 compounds.").arg(el, other)
        : why == Why::MayBe ? s("may be %2, not %1. They show no %1 compound.").arg(el, other) : s("cannot be assigned to %1 compounds.").arg(el)), remedy, n, brief};
}
// names: of each of these peaks, "LiF or 2 other compounds"; lines: what would tell them apart
inline QString written(const QString &names) {   // A, B or C
    const QStringList n = names.split(s(" or "));
    return n.size() < 3 ? names : n.mid(0, n.size() - 1).join(s(", ")) + s(" or ") + n.last();
}
// the compound that C 1s confirms: what C 1s says about it; at: at.% of CF₂ there, alone: what it would be if the whole F 1s peak were this compound
inline QString cf2Seen(const QString &name, double be, double at, double alone) { return s("C 1s has a peak at %1 eV, as CF₂ of %4: %2. If this peak is all %4, CF₂ is %3.").arg(fixed(be, 1), atText(at), atText(alone), name); }
inline QString cf2None(double most) { return s("No CF₂ in C 1s: < %1 at.%.").arg(fixed(std::max(most, 0.1), 1)); }
inline QString cf2Hidden(const QString &name) { return s("C 1s cannot confirm %1. CF₂ would lie under the graphite satellite.").arg(name); }
inline Note severalNames(const QString &line, const QVector<int> &n, const QStringList &names, const QStringList &lines) {
    QStringList open, brief;
    for (int i = 0; i < n.size() && i < names.size(); ++i) open << s("peak %1 can be %2").arg(n[i]).arg(names[i]), brief << s("Peak %1: %2.").arg(n[i]).arg(names[i]);
    const QString which = lines.size() < 2 ? lines.join(QString()) : lines.mid(0, lines.size() - 1).join(s(", ")) + s(" or ") + lines.last();
    return {Topic::Species, Weight::Info, s("%1: several compounds have this energy: %2.").arg(line, open.join(s("; "))),
            lines.isEmpty() ? s("Choose from what the sample can contain.") : s("Measure %1.").arg(which), n, brief.join(QLatin1Char(' '))};
}
inline Note unknown(const QString &line, const QVector<int> &n) {
    return {Topic::Species, Weight::Info, s("%1: energy of %2 not in the compound list.").arg(line, peaks(n)), s("Check the energy scale with C 1s. Then look for a compound with this energy."), n};
}
inline Note cf2(const QString &line, int peak) {
    return {Topic::Species, Weight::Check, s("%1: CF₂ amount not visible. It lies under the graphite satellite (peak %2).").arg(line).arg(peak), s("Use the C-F peak in F 1s (near 688 eV)."), {peak}, s("CF₂ hidden under the graphite satellite.")};
}
inline QString sumOnly() { return s("their sum: not separable"); }
inline QString atMost(int peak, double most) { return !std::isfinite(most) ? s(" Peak %1: amount not determined.").arg(peak) : s(" Peak %1 at most %2 at.%.").arg(peak).arg(fixed(most, 1)); }
inline Note together(const QString &line, const QVector<int> &n, double area, double err, const QStringList &most = {}) {
    return {Topic::Species, Weight::Check, s("%1: %2 cannot be separated. Sum: %3 ± %4 cps eV.").arg(line, peaks(n), fixed(area, 0), fixed(err, 0)) + most.join(QString()), most.isEmpty() ? s("Report the sum.") : s("Report the sum only."), n};
}
inline Note smeared(const QString &line, double w) {
    return {Topic::Species, Weight::Info, s("%1: all peaks have the same tail to higher binding energy (about %2 eV), as from uneven charging.").arg(line, fixed(w, 1)), QString(), {}};
}
inline Note partlyCharged(const QString &line, int species, double be, double percent, double w) {
    if (species > 1) return {Topic::Species, Weight::Check, s("%1: %2 species, each with a tail to higher binding energy (about %3 % of the signal, about %4 eV), as from uneven charging. Use the sum of two components at one energy.").arg(line).arg(species).arg(fixed(percent, 0), fixed(w, 1)), s("Name them by the energy of the sharp component."), {}};
    return {Topic::Species, Weight::Check, s("%1: one species at %2 eV with a tail to higher binding energy (about %3 % of the signal, about %4 eV), as from uneven charging. Use the sum of the two components.").arg(line, fixed(be, 1), fixed(percent, 0), fixed(w, 1)), s("Name them by the energy of the sharp component."), {}};
}
inline Note maybeSp2(const QString &line) {
    return {Topic::Species, Weight::Check, s("%1: undecided between sp² carbon (graphite) and carbon without a tail. Energies assume a C-C/C-H main peak.").arg(line), s("Name the main peak from what the sample contains."), {}};
}
inline Note maybeWeakTail(const QString &line, double percent) {
    return {Topic::Amounts, Weight::Check, s("%1: weak tail to higher binding energy not excluded. With it the area is up to %2 % larger. Positions do not change.").arg(line, fixed(percent, 0)), s("Add this to the ± of the total."), {}};
}
inline Note sp2OrCharged(const QString &line) {
    return {Topic::Species, Weight::Check, s("%1: undecided between the tail of graphite and uneven charging. Energies assume a C-C/C-H main peak. ± of the area covers both.").arg(line), s("Name the main peak from what the sample contains."), {}};
}
inline QString sp2Satellite() { return s("graphite satellite (π-π*)"); }
inline QString confirmedMost(const QString &name, double percent, int peak) { return s("No CF₂ in C 1s: %3 at most %1 % of %2.").arg(std::ceil(percent), 0, 'f', 0).arg(peak > 0 ? s("peak %1").arg(peak) : s("these peaks"), name); }
inline QString mayContainCf2() { return sp2Satellite() + s("; may contain CF₂"); }
inline QString oneSpecies() { return s("their sum: one species"); }
inline QString drawnOut() { return s("same species, tail from charging"); }
inline Note broad(const QString &line, double w) {
    return {Topic::Species, Weight::Check, s("%1: main peak too wide for a single species (%2 eV). Uneven charging or several species.").arg(line, fixed(w, 1)), s("Use the total only."), {}};
}
inline Note singular(const QString &line) { return {Topic::Amounts, Weight::DoNotUse, s("%1: areas of these components cannot be separated. They have no ±.").arg(line), s("Remove a peak. Fit again."), {}}; }
inline QString notSeparated(const QString &line) { return s("%1: no area. No model of 1 to 6 peaks describes the signal.").arg(line); }
inline Note under3p(const QString &line, const QString &other, const QString &from, const QString &share) {
    return {Topic::Amounts, Weight::DoNotUse, s("%1: %2 not separated. From %3 it is %4 of this signal. The area is not %5 alone. All at.% of the sample are affected.").arg(line, other, from, share, line.section(' ', 0, 0)), s("Do not report %1 from this line.").arg(element(line)), {}};
}
// values the user fixed; the ± of a width that is fixed is part of the others (shapeSpread), that of a position or an area is not
inline QString held(bool position, bool width, bool area) {
    QStringList t;
    if (position) t << s("position");
    if (width) t << s("width");
    if (area) t << s("area");
    if (t.isEmpty()) return QString();
    return t.join(s(", ")) + (position || area ? s(" fixed: true ± is larger") : s(" fixed: ± allows for %1 % error").arg(fixed(100 * WidthSpread, 0)));
}
inline QString heldTip(double position, double width, double area) {   // NAN: not fixed
    QStringList t;
    if (std::isfinite(position)) t << s("the position at %1 eV").arg(fixed(position, 2));
    if (std::isfinite(width)) t << s("the width at %1 eV").arg(fixed(width, 2));
    if (std::isfinite(area)) t << s("the area at %1 cps eV").arg(fixed(area, 0));
    if (t.isEmpty()) return QString();
    const bool one = t.size() == 1, exact = std::isfinite(position) || std::isfinite(area);
    const QString last = t.takeLast(), within = s("within %1 %").arg(fixed(100 * WidthSpread, 0));
    const QString right = !std::isfinite(width) ? s(one ? "it is exactly right" : "they are exactly right") : !exact ? s("it is right ") + within
        : (std::isfinite(position) && std::isfinite(area) ? s("position and area are exactly right") : std::isfinite(position) ? s("the position is exactly right") : s("the area is exactly right")) + s(" and the width ") + within;
    return s("You fixed %1. ± of %2 assumes that %3. Otherwise the error is larger.").arg(t.isEmpty() ? last : t.join(s(", ")) + s(" and ") + last, std::isfinite(area) ? s("the other values") : s("area and at.%"), right);
}
// lo, hi: % of the signal expected to be the other line; beneath: at the energies of a peak counted as this line; sure: more than the model leaves uncounted
// a line of another element whose area is free: what the strong line of that element lets expect, beside what was fitted
inline Note free3p(const QVector<int> &n, const QString &other, const QString &from, double fitted, double lo, double hi) {
    const bool off = fitted < lo || fitted > hi;
    const QString have = s("%1 %2 % of the signal").arg(n.size() == 1 ? s("Peak %1 (%2) has").arg(n[0]).arg(other) : (n.size() == 2 ? s("Peaks %1 and %2 (%3) have") : s("Peaks %1 to %2 (%3) have")).arg(n.first()).arg(n.last()).arg(other), fixed(fitted, 0));
    return {Topic::Amounts, off ? Weight::Check : Weight::Info, have + s(", fitted freely. Expected from %3: %1 to %2 %.").arg(fixed(lo, 0), fixed(hi, 0), from), off ? s("Take the area from %1.").arg(from) : QString(), n, QString(), true};
}
inline Note lacks3p(const QString &line, const QString &other, double lo, double hi, bool beneath, bool sure) {
    const QString share = lo >= 95 ? s("all") : hi >= 95 ? s("%1 % to all").arg(fixed(lo, 0)) : fixed(lo, 0) == fixed(hi, 0) ? s("%1 %").arg(fixed(lo, 0)) : s("%1 to %2 %").arg(fixed(lo, 0), fixed(hi, 0));
    return {Topic::Amounts, lo > 20 && beneath && sure ? Weight::DoNotUse : Weight::Check,
            s("%1 %2 %3 is not in this fit. Expected: %4 of the signal.").arg(other, beneath ? s("under") : s("beside"), line, share)
                + (!beneath ? QString() : sure ? s(" %1 is too high.").arg(element(line)) : s(" %1 may be too high.").arg(element(line))),
            s("Add %1, or use Proposed.").arg(other), {}, QString(), true, false, lo, hi, other};
}
inline Note with3p(const QString &line, const QVector<int> &n, const QString &other, const QString &from, double share, double err, bool matters) {
    return {Topic::Amounts, matters ? Weight::Check : Weight::Info, s("%1: %2 (%6) at the same energies has its area from %3: %4 % of the signal, not counted as %5.").arg(line, other, from, pm(share, err, 0), element(line), peaks(n)), matters ? withErr(line) : QString(), n,
            s("%1 % of the signal, area from %2").arg(pm(share, err, 0), from), false, matters};
}
inline QString only3p(const QString &line, const QString &other, bool several, const QString &from, double limit) {
    return s("%1: no %2 found. %3 with the area expected from %4 %6 the signal%5.").arg(line, line.section(' ', 0, 0), other, from, std::isfinite(limit) ? s("; %1 is below %2 cps eV").arg(line, fixed(limit, 0)) : QString(), several ? s("describe") : s("describes"));
}
inline Note maybeOnly3p(const QString &line, const QString &other, bool several) {
    return {Topic::Amounts, Weight::DoNotUse, s("%1: %3 not proven. %2 with a tail %4 the signal about as well. Do not report %3 from this fit. All at.% of the sample are affected.").arg(line, other, line.section(' ', 0, 0), several ? s("describe") : s("describes")), QString(), {}};
}
inline Note notAssigned(const QString &line, const QVector<int> &n, const QString &be, const QString &other, double percent, const QStringList &from) {
    QStringList el;
    for (const QString &l : from) if (!el.contains(element(l))) el << element(l);
    const QString rest = from.isEmpty() ? QString() : s(" The %1 amount comes from %2 and does not change.").arg(el.join(s(" or ")), from.join(s(" and ")));
    return {Topic::Species, Weight::Check, s("%1: %6 (%2 eV) %7 not counted as %3. No %3 compound is known there. It may belong to %4. Counted as %3: %5 % more %3 area.").arg(line, be, element(line), other, fixed(percent, 0), peaks(n), n.size() > 1 ? s("are") : s("is")) + rest, s("If it is %1, change it in the column “Line”.").arg(element(line)), n};
}
inline QString leftOut(const QString &lines) { return s("At.% add to 100 % without %1. No usable area or no sensitivity factor.").arg(lines); }

// the three answers
inline QString topic(Topic t) { return t == Topic::ThisFit ? s("This fit") : t == Topic::Amounts ? s("Amounts") : s("Species"); }
inline QString heading(Topic t, Verdict v) {
    if (v == Verdict::Undecided) return s("Undecided");
    if (v == Verdict::Check) return s("Check first");
    if (v == Verdict::Several) return s("Can be named with the alternatives given");
    if (v == Verdict::Range) return s("Report with range");
    if (v == Verdict::NotDetected) return s("Not detected");
    if (v == Verdict::None) return t == Topic::Amounts ? s("Not determined") : s("No result");
    if (t == Topic::ThisFit) return v == Verdict::Good ? s("Describes the data") : s("Misses the data");
    if (t == Topic::Amounts) return v == Verdict::Good ? s("Can be reported") : s("Do not report");
    return v == Verdict::Good ? s("Names possible") : s("Do not name");
}
inline QString chi(double chi2r) {   // every number says whether it is good
    const QString t = s("Reduced χ² %1; ideal is 1").arg(chiValue(chi2r));
    return t + (chi2r < 0.5 ? s(". Noise estimated too high.") : chi2r > 1.5 ? s(", limit 4.") : s("."));
}
// a range with its unit: at.%, or the area of a line without at.%
inline QString span(double lo, double hi, bool at) { const int d = at + (at && fixed(std::max(0., lo), 1) == fixed(hi, 1)); return s("%1 to %2 %3").arg(fixed(std::max(0., lo), d), fixed(hi, d), at ? s("at.%") : s("cps eV")); }
inline bool same(double lo, double hi, bool at) { return fixed(lo, at) == fixed(hi, at); }
inline QString otherBackgrounds(double lo, double hi, bool at) { return same(lo, hi, at) ? s("Other backgrounds: the same.") : s("Other backgrounds: %1.").arg(span(lo, hi, at)); }
// in the table, where there is little room; its tooltip is the long one
inline QString otherBackgroundsShort(double lo, double hi, bool at) { return same(lo, hi, at) ? s("same with other backgrounds") : s("other backgrounds: %1").arg(at ? span(lo, hi, at).section(QLatin1Char(' '), 0, 2) : span(lo, hi, at)); }
// what lines whose own amount is not to be reported do to the at.% of another: one range, with everything that is known to change it
inline QString uncertain(const QStringList &from) { return listed(from) + (from.size() > 1 ? s(" are uncertain") : s(" is uncertain")); }
inline Note shaken(const QString &line, const QStringList &from, bool misses, double lo, double hi) {   // misses: the fit of this line, too
    const QStringList better = misses ? QStringList{line} + from : from;
    return {Topic::Amounts, Weight::Check, s("%1: %2 can be %3, with ± and other backgrounds.").arg(uncertain(from), element(line), span(lo, hi, true)), better.size() > 1 ? s("Improve the fits of %1 first.").arg(listed(better)) : improve(better[0]), {}};
}
// another line counts area that may be another element's (K 2p in C 1s): every at.% changes when that is known; as "Will change when ... known" of the checks
inline Note changesWhen(const QString &line, const QStringList &by, const QString &how) {
    return {Topic::Amounts, Weight::Check, s("%1 will change when %2 %3 known.").arg(element(line), listed(by), by.size() > 1 ? s("are") : s("is")), how, {}};
}
inline QString shakenShort(double lo, double hi) { return s("can be %1").arg(span(lo, hi, true)); }
// the same once for the sample. check: the elements whose at.% have that range
inline QString shakenNote(const QStringList &from, const QStringList &check) {
    return uncertain(from) + (check.isEmpty() ? s(": the other at.% change by less than their ranges.") : s(": check %1. The other at.% change by less than their ranges.").arg(listed(check)));
}
inline QString withBoth(double lo, double hi, bool at) { return s("With ± and other backgrounds: %1.").arg(span(lo, hi, at)); }   // of a "Check first"
inline QString report(const QString &line, double lo, double hi, bool at) { return at ? s("Report %1 %2.").arg(span(lo, hi, at), element(line)) : s("Report %1 area %2.").arg(line, span(lo, hi, at)); }
inline QString potassiumNot(int peak) { return s("K 2p (peak %1) not counted as C.").arg(peak); }
// how: the share of the other line, from with3p
inline QString detected(const QString &line, double sigma, const QString &other, const QString &how) { return s("%1 is detected at %2σ (3σ are needed) beside %3%4.").arg(element(line), fixed(sigma, 1), other, how.isEmpty() ? QString() : s(" (%1)").arg(how)); }
inline QString besideShare(const QString &other, const QString &how) { return s("%1 is %2.").arg(other, how.section(s(", "), 0, 0)); }
// the amount without its ±: that one says nothing when the amount is known to be wrong
inline QString amountWrong(const QString &line, double at) { return s("%1 here: %2 at.%.").arg(element(line), fixed(at, 1)); }
inline QString missingFrom(const QString &line, const QString &other, const QString &share, double lo, double hi) {   // share: 27 to 55 % of the signal; lo, hi: the at.% without it
    return s("%1 missing from this fit: %2. %3 without it: about %4 at.%.").arg(other, share, element(line), fixed(lo, 0) == fixed(hi, 0) ? fixed(lo, 0) : !(lo > 0) ? s("0 to ") + fixed(hi, 0) : fixed(lo, 0) + s(" to ") + fixed(hi, 0));
}
inline QString addLine(const QString &other) { return s("Add %1.").arg(other); }
inline QString missingAt(double be, const QString &other) { return s("Missing signal near %1 eV: %2 lies there.").arg(fixed(be, 0), other); }
inline QString movedBy(const QString &line, const QString &other) { return s("%1 lies at the same energies and is not in this fit. The %2 peak energy is not that of one compound.").arg(other, line); }
inline QString wideErr(const QString &from) { return s("Large ± comes from %1, not from this line.").arg(from); }
inline QString supports(const QString &line, const QString &name, int n, const QString &here, double be) {
    return s("Only %1 in the compound list has this %2 peak. Its %4 peak belongs near %3 eV. Model with %5 peaks used.").arg(name, line, fixed(be, 1), here).arg(n);
}
inline Note decided(const QString &line, const QString &why) { return {Topic::ThisFit, Weight::Info, s("%1: %2").arg(line, why), QString(), {}}; }
inline Note upperLimit(const QString &line, int peak, double be, double sigma, double most) {   // of a peak below 3 sigma
    if (!std::isfinite(most)) return {Topic::Species, Weight::Check, s("%1: peak %2 (%3 eV) is not detected (%4). Amount not determined.").arg(line).arg(peak).arg(fixed(be, 1), sigmas(sigma)), s("Do not report peak %1.").arg(peak), {peak}};
    return {Topic::Species, Weight::Check, s("%1: peak %2 (%3 eV) is not detected (%4). At most %5 at.%.").arg(line).arg(peak).arg(fixed(be, 1), sigmas(sigma), fixed(most, 1)), s("Report peak %1 as < %2 at.%.").arg(peak).arg(fixed(most, 1)), {peak}};
}
inline Note noLimits(const QString &line, const QVector<int> &n, const QStringList &be) {
    return {Topic::Species, Weight::Check, s("%1: %2 (%3 eV) are not detected. Amounts not determined.").arg(line, peaks(n), listed(be)), s("Do not report them."), n};
}
inline QString oneReport(const QString &remedy) {   // "Report the sum. Report peak 3 as < 1.0 at.%." is one instruction: "Report the sum, and peak 3 as < 1.0 at.%."
    static const QRegularExpression two(s("(Report (?:the sum(?: only)?|peak \\d+ as < [\\d.]+ at\\.%)[^A-Z]*)\\. Report (?=peak \\d+ as <)"));
    QString t = remedy;
    while (two.match(t).hasMatch()) t.replace(two, s("\\1, and "));
    return t;
}
inline QString notOnly() { return s("Other compounds have a peak there too. Still undecided."); }
inline QString cf2Most(double at) { return s("F 1s allows at most %1 at.% CF₂.").arg(fixed(at / 2, 1)); }
inline QString reportCf2Most(const QString &name, double at, const QStringList &lines) { return s("Report CF₂ as at most %1 at.%").arg(fixed(at, 1)) + (lines.isEmpty() ? s(".") : s(". Measure %1 to confirm %2.").arg(listed(lines), name)); }
// the same with the ± in one line, below the table
inline QString footer(const QStringList &in, const QStringList &without, const QString &factors, const QString &lost = QString(), const QStringList &which = {}) {   // in: "Al 29.1", "P < 0.5"; lost: why they are not to be reported; which: only these, the others are to be checked
    if (!lost.isEmpty() && !which.isEmpty()) return s("%1: %2 not to be reported; check the others.").arg(lost.left(1).toUpper() + lost.mid(1), which.join(s(", ")));
    if (!lost.isEmpty()) return s("At.% not to be reported: %1.").arg(lost);
    return (in.isEmpty() ? QString() : s("100 at.% = %1%2. ").arg(in.join(s(", ")), without.isEmpty() ? QString() : s(" (%1 not measured)").arg(without.join(s(" and ")))))
        + s("Sensitivity factors: %1. ±: 1σ of noise and fit only.").arg(factors);
}
inline QString hundred(const QStringList &lines, const QStringList &without) {
    return s("100 at.% = %1, the elements fitted in this sample.").arg(lines.join(s(" + "))) + (without.isEmpty() ? QString() : s(" %1 not measured. If present, every at.% is too high.").arg(without.join(s(" and ")) + (without.size() > 1 ? s(" were") : s(" was"))));
}
// high: the highest value of the other backgrounds with its ±, NAN when it needs no remark
inline QString below(const QString &line, double sigma, double most, double high, const QString &other, bool at) {
    const QString unit = at ? s("at.%") : s("cps eV");
    if (!std::isfinite(most)) return s("%1 is not detected%2 (%3). Amount not determined.").arg(at ? element(line) : line, other.isEmpty() ? QString() : s(" beside ") + other, sigmas(sigma));
    return s("%1 is not detected%2 (%3): at most %4 %6 (value + 3σ)%5.").arg(at ? element(line) : line, other.isEmpty() ? QString() : s(" beside ") + other, sigmas(sigma), fixed(most, at), high > most ? s(", with other backgrounds %1 %2").arg(fixed(high, at), unit) : QString(), unit);
}
inline QString otherLine(const QString &line, bool beside) { return beside ? s("Measure another line of %1.").arg(element(line)) : s("Measure %1 with less noise.").arg(line); }   // when no limit can be told
// at: what the line that is not detected takes of the 100 at.%
inline QString withoutIt(const QString &line, double at) { return s("The 100 at.% include %1 at.% %2. Without it, every other at.% is higher by %3 % of its value.").arg(fixed(at, 1), element(line), fixed(100 * at / (100 - at), 0)); }
inline QString gain(int big) { return s("Gain with %1 too small to decide.").arg(count(big)); }
inline QString gainTip(int n, double chi, double shape, double needed) {
    return s("%1 lower χ² by %2; with 1.5 % error of the peak shape by %3. Needed to decide: about %4.").arg(count(n)).arg(fixed(chi, 1), fixed(shape, 1), fixed(needed, 0));
}
inline QString seenIn(const QString &line, const QStringList &names, double be, const QStringList &not1) {
    return s("%1 has a peak at %2 eV, as %3 has%4.").arg(line, fixed(be, 1), names.join(s(" or ")), not1.isEmpty() ? QString() : s(", but no peak of %1").arg(not1.join(s(" or "))));
}
inline QString place(const QString &name, double lo, double hi) { return s("%1 (%2 to %3 eV)").arg(name, fixed(lo, 1), fixed(hi, 1)); }
inline QString notSeenIn(const QString &line, const QStringList &places) { return s("%1 has no peak of %2.").arg(line, places.join(s(" or "))); }
inline QString noneOf(const QString &name, const QString &line) { return s("%1 is at most a tenth of this peak (%2)").arg(name, line); }
inline QString confirmedF(const QString &name, double f, double c, const QStringList &without) { return s("%4 in F 1s%1: %2 at.% F, which is %3 at.% C as CF₂.").arg(without.isEmpty() ? QString() : s(" (%1)").arg(without.join(s("; "))), fixed(f, 1), fixed(c, 1), name); }
inline QString reportCf2() { return s("Report CF₂ from F 1s."); }
inline QString unreferenced(bool measured) { return s("Energy scale not referenced: ") + (measured ? s("no main C 1s peak from 283.8 to 285.6 eV") : s("C 1s not measured")); }
inline QString referenced(double be, double lib, double shift, bool sp2) {
    const QString what = s("Energy scale: C 1s at %1 eV").arg(fixed(be, 1));
    if (shift != 0) return what + s(". Shift for the names: %1 eV (C 1s to %2 eV).").arg(fixed(-shift, 1).replace(s("-"), s("−")), fixed(lib, 1));
    if (std::abs(be - lib) < 0.15) return what + s(" (%1). No shift.").arg(sp2 ? s("graphite") : s("C-C/C-H"));
    return what + s(", too far from %1 eV to be the reference. No shift.").arg(fixed(lib, 1));
}
inline QString amount(const QString &line, double at, double err) {
    return s("%1 %2 at.%.").arg(element(line), pm(at, err, 1));
}
inline QString areaOnly(const QString &line, double a, double err) { return s("%1 area %2 cps eV. No at.% for this line.").arg(line, pm(a, err, 0)); }
inline QString countedWith(const QString &line) { return s("counted with %1").arg(line); }
inline QString countedWithTip(const QString &line, const QString &with) { return s("%1 was measured with two lines. The 100 at.% include it once, from %2, without the area of %3.").arg(element(line), with, line); }
inline QString amountWith(const QString &line, const QString &with, double at, double err) {
    return s("%1 %2 at.%, counted with %3.").arg(element(line), pm(at, err, 1), with) + s(" %1 not added again.").arg(line);
}
inline QString named() { return s("The energies fit the names in the table."); }
inline QString lineTotal(const QString &line) { return s("%1 total").arg(element(line)); }
inline QString foreignTotal(const QString &line, const QString &from) { return s("%1 total").arg(element(line)) + (from.isEmpty() ? QString() : s(" (from %1)").arg(from)); }
inline QString more() { return s("Also"); }

// names and marks in the table
inline QString notKnown() { return s("compound not known"); }
inline QString noNumber() { return s("not known"); }
inline QString notC() { return s("not C"); }
inline QString antimony() { return s("or Sb 3d, not excluded"); }
inline QString antimonyTip(double end) { return s("Sb 3d₅/₂ lies at the same energy. Its second peak (540 eV) would show it, but the scan ends at %1 eV. If the sample may contain Sb: measure O 1s up to 545 eV.").arg(fixed(end, 0)); }
inline QString notCounted() { return s("not counted"); }
inline QString seeLine(const QString &element, const QString &from) { return s("%1; state: see %2").arg(element, from); }
inline QString areaFrom(const QString &line, const QString &from) { return s("not %1; area from %2").arg(element(line), from); }
inline QString splitHere(const QString &from) { return s("Only the total comes from %1: the split between the states is fitted here.").arg(from); }
inline QString totalFrom(const QString &line, const QString &from) { return s("not %1; total from %2").arg(element(line), from); }
inline QString splitDiffers(const QString &from) { return s("total from %1, but the split differs").arg(from); }
inline QString splits(const QString &line, const QStringList &here, const QString &from, const QStringList &there) { return s("States in %1: %2 %; in %3: %4 %. Difference larger than both ±. Do not name the states from %1.").arg(line, here.join(s(" : ")), from, there.join(s(" : "))); }
inline QString areaFromTip(const QString &from) {
    static const QMap<QString, QString> names{{"Cu", "Copper"}, {"Fe", "Iron"}, {"Mn", "Manganese"}, {"Co", "Cobalt"}, {"Ni", "Nickel"}, {"Nb", "Niobium"}, {"Na", "Sodium"}, {"K", "Potassium"}, {"W", "Tungsten"}};
    return s("%1 gives a signal here too. Its area comes from the %2 line of this sample, within the uncertainty.").arg(names.value(element(from), element(from)), from);
}
inline QString elementName(const QString &el) {
    static const QMap<QString, QString> names{{"Cu", "copper"}, {"Fe", "iron"}, {"Mn", "manganese"}, {"Co", "cobalt"}, {"Ni", "nickel"}, {"Nb", "niobium"}, {"Na", "sodium"}, {"K", "potassium"}, {"W", "tungsten"}};
    return names.value(el, el);
}
// the at.% beside a line of another element
inline QString foreignAt(const QString &line, const QString &from, int peaks) {
    return s("%1 in the whole sample, from %2. Not added again in the 100 at.%.").arg(element(line), from) + (peaks > 1 ? s(" The %1 peaks share it by their areas.").arg(line) : QString());
}
inline QString countedHere(const QString &line) { return s("%1 in the whole sample, from this %2.").arg(element(line), line); }
inline QString noSource(const QString &line) { return s("No other line of %1 with an at.% in this sample. %1 amount not known.").arg(element(line)); }
inline QString sourceNoAmount(const QString &line, const QString &from) { return s("%1 gives no at.% in this sample. %2 amount not known.").arg(from, element(line)); }
inline QString inLine(const QString &line) { return s("in %1").arg(line); }
inline QString inLineTip(const QString &line, const QString &own) { return s("%1 is another line of the same %2. Its amount is that of %3, not added again.").arg(line, element(line), own); }
inline QString inNoAmount() { return s("Peak counted for no element. Not in the 100 at.%."); }
// several peaks of one line of another element: states only where each is a whole doublet of a metal
inline QString stateOf(const QString &line, bool state, int n, int of) { return !state ? s("%1, component %2").arg(line).arg(n) : of == 2 ? element(line) + (n == 1 ? s(", lower energy") : s(", higher energy")) : s("%1, energy %2 of %3").arg(element(line)).arg(n).arg(of); }
inline QString stateSee(const QString &from) { return s("state: see %1").arg(from); }
inline QString atFrom(const QString &from) { return s("at.% from %1").arg(from); }
// Cu(II) shake-up satellites at 939 to 945 eV, strong; a weak one in Cu(I) oxide proves no Cu(II), so the main peak decides: M. C. Biesinger, Surf. Interface Anal. 2017, 49, 1325 (as in the checks of a fit)
inline QString cuSatellite() { return s("satellite; mostly Cu(II)"); }
inline QString cuSatelliteAlone() { return s("satellite; strong ones show Cu(II)"); }
inline QString cuSatelliteTip() { return s("Satellite of the main peak, not another species. Strong in Cu(II) compounds, at most weak in Cu(I) oxide."); }
inline QString stateTip(const QString &line, const QString &from, int n, int of, double split, const QString &name) {
    return s("State %1 of %2 of %3. ").arg(n).arg(of).arg(elementName(element(line)))
        + (split > 0 ? s("Each state is a doublet (%1₃/₂ and %1₁/₂, %2 eV apart). One curve can have two maxima. ").arg(line.section(' ', 1), fixed(split, 1)) : QString())
        + (!name.isEmpty() ? s("%1: number, order and shares of the states are those in %2.").arg(name, from) : from.isEmpty() ? s("State not known.") : s("%1 does not show the state. See %2.").arg(line, from));
}
inline QString componentTip(const QString &line, int n, int of) { return s("Component %1 of %2 of %3. Needed for the shape of this line. Different species not proven.").arg(n).arg(of).arg(line); }
inline QString missesToo(const QString &from) { return s("%1 fit bad").arg(from); }
inline QString noAmount() { return s("in no amount"); }
inline QString severalFit() { return s("several compounds fit"); }
inline QString secondMaximum(int peak, const QString &line, double be) { return s("Second maximum of peak %1 at %2 eV: %3 is a doublet. Same state, area counted in peak %1.").arg(peak).arg(fixed(be, 1), line); }
inline QString doubletPeak(const QString &line) {   // the stronger peak of a doublet: 3p₃/₂; empty: s has none
    const QString o = line.section(QLatin1Char(' '), 1);
    return o.endsWith(QLatin1Char('p')) ? o + s("₃/₂") : o.endsWith(QLatin1Char('d')) ? o + s("₅/₂") : o.endsWith(QLatin1Char('f')) ? o + s("₇/₂") : QString();
}
inline QString noneFits() { return s("energy not in the compound list"); }
inline QString few(const QString &names) {   // two names, or the first and how many more; the plot and the table say the same
    const QStringList n = names.split(s(" or "));
    return n.size() < 3 ? names : s("%1 or %2 other compounds").arg(n[0]).arg(n.size() - 1);
}
inline QString cf2Mark() { return s("may contain CF₂"); }
inline QString hidden(const QString &other) { return s("hidden under %1").arg(other); }
inline QString notSpecies() { return s("energy does not identify it"); }
inline QString notDescribed() { return s("fit misses the data"); }
inline QString mayBe(const QString &other) { return s("may be %1").arg(other); }
inline QString copyMark() { return s("may be a copy (charging)"); }
inline QString augerMark() { return s("Na Auger line"); }
inline QString tungstenMark() { return s("W 5p₃/₂, not in the W 4f area"); }
inline QString otherLine() { return s("not part of this line"); }
inline QString parameter(int i) {
    static const char *const n[] = {"position", "FWHM", "Lorentzian fraction m", "area", "tail α", "tail cut-off", "width of the second line"};
    return s(n[i]);
}
inline QString tableHead() { return s("Scan\tPeak\tLine\tPosition (eV)\t±\tFWHM (eV)\t±\tArea (cps eV)\t±\tChange with other background (cps eV)\tat.%\t±\tReduced χ²\tCompound or state"); }

// files
inline QString noRegion(const QString &line) { return line.isEmpty() ? s("No line to fit in these files.") : s("%1: not in these files.").arg(line); }
inline QString noComponents() { return s("no components in this model file"); }
inline QString noSamples() { return s("no fitted sample in this file"); }
inline QString noRegionName() { return s("a model without the name of its line"); }
inline QString newer() { return s("written by a newer LibreXPS"); }
inline QString noData(const QString &line) { return s("%1: no data in the file").arg(line); }
inline QString notWritten(const QString &why) { return s("not written: %1").arg(why); }
inline QString badBackground(const QString &t) { return s("unknown background '%1'").arg(t); }
inline QString badShape(const QString &t) { return s("unknown peak shape '%1'").arg(t); }
inline QString badName(const QString &t) { return s("every component needs a name of its own ('%1')").arg(t); }
inline QString noValue(const QString &c, const QString &p) { return s("%1: the %2 has no value").arg(c, p); }
inline QString badTie(const QString &c, const QString &to) { return s("%1: there is no '%2' it can follow").arg(c, to); }
}  // namespace texts
}  // namespace fit
}  // namespace xps
