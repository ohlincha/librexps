// librexps-cli [--species] [--rsf FILE] [--rsf-from PATH... [--ref LINE] [--save-rsf FILE]] [PATH...]
// checks XPS fit exports (xlsx, text exports) against summary tables and prints one report per sample;
// the report: two answers, what to do, the table of amounts and the marks; --findings adds every finding with its numbers,
// --table prints only the table, --json everything as data
// --species adds the likely species of each component and the links between the elements of each compound
#include "core/assess.h"
#include "core/checks.h"
#include "core/load.h"
#include "core/species.h"
#include "core/summary.h"

#include <QCoreApplication>
#include <QFileInfo>
#include <QJsonArray>
#include <QJsonDocument>
#include <algorithm>
#include <cstdio>

namespace {
QVector<xps::Sample> run(const QStringList &paths, QVector<xps::TableMatch> *tables) {
    QStringList errors;
    int tableFiles = 0;
    for (const QString &p : paths) {   // nothing is left out silently
        const QFileInfo fi(p);
        const bool excel = fi.suffix().compare(QLatin1String("xlsx"), Qt::CaseInsensitive) == 0;
        if (excel) tableFiles += xps::isSummaryTable(p);
        else if (!fi.exists()) errors << fi.fileName() + QStringLiteral(": no such file");
        else if (!xps::isTextExport(p))
            errors << fi.fileName() + (fi.suffix().startsWith(QLatin1String("opj"), Qt::CaseInsensitive)
                ? QStringLiteral(": an Origin project, not read. Open the facility's Excel file with the same fits (.xlsx)")
                : QStringLiteral(": not a file LibreXPS reads (the facility's .xlsx or text export)"));
    }
    QVector<xps::Sample> samples = xps::loadSamples(paths, &errors);
    if (samples.isEmpty() && tableFiles) errors << QStringLiteral("Only a table of results: open the fit files too");
    for (const QString &e : errors) std::fprintf(stderr, "%s\n", qPrintable(e));
    for (auto &s : samples) xps::checkSample(&s);
    *tables = xps::applyTables(samples, paths);
    return samples;
}
}  // namespace

int main(int argc, char **argv) {
    QCoreApplication app(argc, argv);
    QStringList args = app.arguments().mid(1), paths, from;
    QString ref = QStringLiteral("F 1s"), save;
    bool species = false, findings = false, table = false, json = false;
    QStringList *into = &paths;
    for (int i = 0; i < args.size(); ++i) {
        const QString a = args[i];
        if (a == QLatin1String("--rsf") && i + 1 < args.size()) {
            QString e;
            if (!xps::loadRsf(args[++i], &e)) { std::fprintf(stderr, "%s: %s\n", qPrintable(args[i]), qPrintable(e)); return 2; }
        } else if (a == QLatin1String("--ref") && i + 1 < args.size()) ref = args[++i];
        else if (a == QLatin1String("--save-rsf") && i + 1 < args.size()) save = args[++i];
        else if (a == QLatin1String("--rsf-from")) into = &from;
        else if (a == QLatin1String("--species")) species = true;
        else if (a == QLatin1String("--findings")) findings = true;
        else if (a == QLatin1String("--table")) table = true;
        else if (a == QLatin1String("--json")) json = true;
        else if (a == QLatin1String("--")) into = &paths;
        else into->append(a);
    }
    if (paths.isEmpty() && from.isEmpty()) {
        std::fprintf(stderr, "librexps-cli [--findings] [--table] [--json] [--species] [--rsf FILE] [--rsf-from PATH... [--ref LINE] [--save-rsf FILE] --] PATH...\n");
        return 2;
    }
    if (!from.isEmpty()) {
        QVector<xps::TableMatch> t;
        const auto samples = run(xps::expandPaths(from), &t);
        QVector<QPair<xps::Sample, xps::TableEntry>> data;
        for (int k = 0; k < samples.size(); ++k) if (t[k].found) data << qMakePair(samples[k], t[k].entry);
        const auto rows = xps::estimateRsf(data, ref);
        std::printf("Sensitivity factors from %d samples (reference %s = %g)\n", int(data.size()), qPrintable(ref), xps::rsf().value(ref, NAN));
        std::printf("  %-7s %9s %8s %3s %9s\n", "line", "estimate", "± sd", "n", "published");
        for (const auto &r : rows)
            std::printf("  %-7s %9.3f %7.3f %3d %9s\n", r.line.toUtf8().constData(), r.mean, r.sd, r.n,
                        std::isfinite(r.published) ? qPrintable(QString::number(r.published, 'f', 3)) : "");
        if (!save.isEmpty() && !xps::saveRsf(save, rows)) {
            std::fprintf(stderr, "%s: not written\n", qPrintable(save));
            return 1;
        }
        if (paths.isEmpty()) return 0;
    }
    if (species)   // amounts in the links need every line's factor: the facility's for lines the table in use lacks
        for (auto it = xps::facilityRsf().cbegin(); it != xps::facilityRsf().cend(); ++it)
            if (!xps::rsf().contains(it.key())) xps::rsf().insert(it.key(), it.value());
    QVector<xps::TableMatch> t;
    QVector<xps::Sample> samples = run(xps::expandPaths(paths), &t);
    QString text;
    QJsonArray all;
    for (int k = 0; k < samples.size(); ++k) {
        const xps::Assessment a = xps::assess(samples[k], t[k]);
        if (json) all << xps::toJson(a);
        else text += (table ? xps::amountsTable(a) : xps::answersText(a)) + QLatin1Char('\n');
    }
    if (json) text = QString::fromUtf8(QJsonDocument(all).toJson());
    QVector<xps::SpeciesReport> reports;
    if (species)
        for (auto &s : samples) {
            reports << xps::speciesReport(s);
            s.findings += reports.last().findings;
            std::stable_sort(s.findings.begin(), s.findings.end(), [](const xps::Finding &a, const xps::Finding &b) { return a.level < b.level; });
        }
    const QVector<xps::Finding> across = samples.size() > 1 ? xps::checkAcross(samples) : QVector<xps::Finding>();
    if (json || table) species = false, reports.clear();
    else if (findings || species) text += xps::reportText(samples, across);
    else if (samples.size() > 1) text += xps::reportText({}, across, true);
    for (int k = 0; k < reports.size(); ++k) text += xps::speciesText(samples[k], reports[k]);
    const QByteArray out = text.toUtf8();   // UTF-8 on every platform (σ, →, χ²)
    std::fwrite(out.constData(), 1, size_t(out.size()), stdout);
    return samples.isEmpty() ? 1 : 0;   // 1: nothing could be checked
}
