#pragma once
// What the three answers of a line may never do: contradict their verdict, give two instructions that exclude each other,
// say a sentence twice, or number a peak differently from the table. Used by the fit test and the window test.
#include "core/fit.h"
#include "core/fit_texts.h"
#include "core/species.h"

#include <QRegularExpression>
#include <QSet>

inline QStringList contradictions(const xps::fit::SampleFit &s, int region, const xps::fit::FitAnswers &a) {
    using namespace xps::fit;
    QStringList out;
    const Fit &f = s.fits[region].fit;
    const auto has = [](const QString &t, const char *x) { return t.contains(QString::fromUtf8(x)); };
    static const QRegularExpression numbers(QStringLiteral("[Pp]eaks? (\\d+)((?:, \\d+)*)(?: (?:and|to) (\\d+))?")), sentence(QStringLiteral("(?<=\\.) (?=[A-Z])")),
        placed(QStringLiteral("[Pp]eak (\\d+)(?: uncertain: | \\((?:[^()]*, )?)(\\d+\\.\\d) eV")), report(QStringLiteral("(?:^|\\. |, or )[Rr]eport (?!CF)"));
    const auto of = [](const QString &t) {   // the numbers named
        QSet<int> n;
        for (auto i = numbers.globalMatch(t); i.hasNext();) for (const QString &x : i.next().captured().split(QRegularExpression(QStringLiteral("\\D+")), Qt::SkipEmptyParts)) n << x.toInt();
        return n;
    };
    for (const FitAnswer *x : {&a.fit, &a.amounts, &a.species}) {
        const QString &t = x->text, &r = x->remedy, both = t + QLatin1Char(' ') + r;
        const auto bad = [&](const char *why) { out << QString::fromUtf8(why) + QStringLiteral(": ") + x->heading + QStringLiteral(" | ") + t + QStringLiteral(" -> ") + r; };
        const bool lost = x->verdict == Verdict::DoNotUse;
        if (lost && x != &a.fit && r.contains(report)) bad("not to be reported, and reported");
        if (lost && x == &a.species && (has(r, "Choose") || has(both, " can be "))) bad("not to be named, and named");
        if (lost && x == &a.species) for (const Peak &k : f.model.peaks) if (k.suggestion.size() > 3 && k.line == s.data[region].name && !k.under && has(both, "Peak ") && both.contains(k.suggestion)) bad("not to be named, and named");
        if (x == &a.amounts && x->verdict == Verdict::Good && (has(both, "may be wrong") || has(r, "Do not report") || has(r, "Improve"))) bad("can be reported, and not");
        static const QRegularExpression wrong(QStringLiteral("^Fit misses the data\\. .*may be wrong by"));
        if (x == &a.amounts && t.contains(wrong) && (has(t, "±") || has(t, "ther backgrounds"))) bad("one estimate of the error, and another");
        const bool sum = has(r, "Use only the") || has(r, "Use the total");
        if (sum && r.contains(report)) bad("the sum only, and the shares");
        if (has(r, "Use only their sum") && has(r, "Use the total")) bad("two instructions of the same kind");
        if (r.count(QStringLiteral("Report ")) > 1) bad("two reports");
        static const QRegularExpression group(QStringLiteral("(Peaks [^.]*) cannot be separated")), single(QStringLiteral("(peak \\d+) as <"));
        for (auto i = group.globalMatch(t); i.hasNext();) for (int n : of(i.next().captured(1))) for (auto j = single.globalMatch(r); j.hasNext();) if (of(j.next().captured(1)).contains(n)) bad("the sum, and one of its peaks");
        if (has(r, "Improve") && has(r, ", or report the amount") && r.count(QStringLiteral("Improve")) > 1) bad("improve first, and report");
        const QStringList parts = both.split(sentence);
        if (QSet<QString>(parts.cbegin(), parts.cend()).size() != parts.size()) bad("said twice");
        for (int n : of(both)) if (n < 1 || n > f.model.peaks.size()) bad("no such peak");
        for (auto i = placed.globalMatch(both); i.hasNext();) {
            const auto m = i.next();
            bool there = false;
            for (int k = 0; k < f.model.peaks.size(); ++k) there = there || (numberOf(f, k) == m.captured(1).toInt() && std::abs(f.model.peaks[k].top - m.captured(2).toDouble()) < 0.11);
            if (!there) bad("the number of another peak");
        }
    }
    static const QRegularExpression no(QStringLiteral("Do not report (peaks? [^.]*)\\.")), yes(QStringLiteral("(?:Report|Use) (?:only )?(peaks? [^.]*)\\."));
    if (const auto m = yes.match(a.species.remedy); m.hasMatch()) for (auto i = no.globalMatch(a.fit.remedy); i.hasNext();) if (of(i.next().captured(1)).intersects(of(m.captured(1)))) out << QStringLiteral("one peak reported and not: ") + a.fit.remedy + QLatin1Char(' ') + a.species.remedy;
    return out;
}
