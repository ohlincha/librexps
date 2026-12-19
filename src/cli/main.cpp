// librexps-cli [--rsf FILE] [--rsf-from PATH... [--ref LINE] [--save-rsf FILE]] [PATH...]
// checks XPS fit exports (xlsx, text exports) against summary tables and prints one report per sample
#include "core/checks.h"
#include "core/load.h"
#include "core/summary.h"

#include <QCoreApplication>
#include <QFileInfo>
#include <cstdio>

namespace {
QVector<xps::Sample> run(const QStringList &paths, QVector<xps::TableMatch> *tables) {
    QStringList errors;
    QVector<xps::Sample> samples = xps::loadSamples(paths, &errors);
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
    QStringList *into = &paths;
    for (int i = 0; i < args.size(); ++i) {
        const QString a = args[i];
        if (a == QLatin1String("--rsf") && i + 1 < args.size()) {
            QString e;
            if (!xps::loadRsf(args[++i], &e)) { std::fprintf(stderr, "%s: %s\n", qPrintable(args[i]), qPrintable(e)); return 2; }
        } else if (a == QLatin1String("--ref") && i + 1 < args.size()) ref = args[++i];
        else if (a == QLatin1String("--save-rsf") && i + 1 < args.size()) save = args[++i];
        else if (a == QLatin1String("--rsf-from")) into = &from;
        else if (a == QLatin1String("--")) into = &paths;
        else into->append(a);
    }
    if (paths.isEmpty() && from.isEmpty()) {
        std::fprintf(stderr, "librexps-cli [--rsf FILE] [--rsf-from PATH... [--ref LINE] [--save-rsf FILE] --] PATH...\n");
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
            std::printf("  %-7s %9.3f %7.3f %3d %9s\n", qPrintable(r.line), r.mean, r.sd, r.n,
                        std::isfinite(r.published) ? qPrintable(QString::number(r.published, 'f', 3)) : "");
        if (!save.isEmpty() && !xps::saveRsf(save, rows)) std::fprintf(stderr, "%s: not written\n", qPrintable(save));
        if (paths.isEmpty()) return 0;
    }
    QVector<xps::TableMatch> t;
    QVector<xps::Sample> samples = run(xps::expandPaths(paths), &t);
    const char *lv[] = {"Stop", "Warning", "Note"};
    auto print = [&](const QString &title, const QString &verdict, const QVector<xps::Finding> &fs) {
        std::printf("\n%s\n%s\n", qPrintable(title), qPrintable(verdict));
        for (const auto &f : fs)
            std::printf("  %-7s %s: %s\n          What to do: %s\n", lv[f.level], qPrintable(f.where), qPrintable(f.what), qPrintable(f.todo));
    };
    for (const auto &s : samples) print(s.name, s.verdict(), s.findings);
    if (samples.size() > 1) {
        xps::Sample across;
        across.findings = xps::checkAcross(samples);
        print(QStringLiteral("Across files"), across.verdict(), across.findings);
    }
    return 0;
}
