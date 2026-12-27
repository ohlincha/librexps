// librexps-cli [--species] [--species-file FILE] [--rsf FILE] [--rsf-from PATH... [--ref LINE] [--save-rsf FILE]] [PATH...]
// checks XPS fit exports (xlsx, text exports) against summary tables and prints one report per sample;
// the report: two answers, what to do, the table of amounts and the marks; --findings adds every finding with its numbers,
// --table prints only the table, --json everything as data
// --fit PATH... fits the peaks (docs/fitting.md): with --model FILE that model, with --from-fit the fit in the file as the start, else a proposed model;
//   --region NAME only that line, --save FILE.json the fit with all its settings, --table the table only
// --species adds the likely species of each component and the links between the elements of each compound
#include "core/assess.h"
#include "core/checks.h"
#include "core/fit.h"
#include "core/fit_texts.h"
#include "core/load.h"
#include "core/species.h"
#include "core/summary.h"

#include <QDir>
#include <QElapsedTimer>
#include <QJsonArray>
#include <QJsonDocument>
#include <QJsonObject>
#include <QLocalSocket>
#include <QCoreApplication>
#include <QFileInfo>
#include <QJsonArray>
#include <QJsonDocument>
#include <algorithm>
#include <cstdio>

namespace {
const char *usage =
    "librexps-cli [options] PATH...       checks XPS files (.xlsx, text exports, folders) and prints one report per sample\n"
    "  --findings   every finding with its numbers      --table   the amounts only      --json   everything as data\n"
    "  --species    likely species of every peak        --species-file FILE   your own list of species\n"
    "  --rsf FILE   your sensitivity factors            --rsf-from PATH... [--ref LINE] [--save-rsf FILE] --   factors from your own table\n"
    "librexps-cli --fit|--from-fit [--region NAME] [--model FILE.json] [--save FILE.json] [--table] PATH...   fits the peaks\n"
    "librexps-cli --remote COMMAND [arguments]   drives the open window; --remote help lists the commands\n"
    "librexps-cli --help | --version\n";
QString whyNot(const QString &path) {
    return QFileInfo(path).suffix().startsWith(QLatin1String("opj"), Qt::CaseInsensitive)
        ? QStringLiteral(": Origin project, not read. Open the instrument's Excel file with the same fits (.xlsx)")
        : QStringLiteral(": not a file LibreXPS reads (the instrument's .xlsx or text export)");
}
QVector<xps::Sample> run(const QStringList &paths, QVector<xps::TableMatch> *tables) {
    QStringList errors;
    int tableFiles = 0;
    for (const QString &p : paths) {   // nothing is left out silently
        const QFileInfo fi(p);
        const bool excel = fi.suffix().compare(QLatin1String("xlsx"), Qt::CaseInsensitive) == 0;
        if (excel) tableFiles += xps::isSummaryTable(p);
        else if (!fi.exists()) continue;   // said already
        else if (!xps::isTextExport(p) && !xps::fit::isFitFile(p))
            errors << fi.fileName() + whyNot(p);
    }
    QVector<xps::Sample> samples = xps::loadSamples(paths, &errors);
    if (samples.isEmpty() && tableFiles) errors << QStringLiteral("Only a table of results. Open the fit files too");
    for (const QString &e : errors) std::fprintf(stderr, "%s\n", qPrintable(e));
    for (auto &s : samples) xps::checkSample(&s);
    *tables = xps::applyTables(samples, paths);
    return samples;
}
}  // namespace

// --fit: 0 when every region asked for was fitted, 1 otherwise
int fitFiles(const QStringList &paths, const QString &region, const QString &modelFile, bool fromFit, const QString &save, bool tableOnly) {
    QStringList errors;
    QMap<QString, xps::fit::Model> models;
    QString e;
    if (!modelFile.isEmpty() && !xps::fit::loadModels(modelFile, &models, &e)) { std::fprintf(stderr, "%s: %s\n", qPrintable(modelFile), qPrintable(e)); return 2; }
    const auto samples = xps::loadSamples(xps::expandPaths(paths), &errors);
    QVector<xps::fit::SampleFit> fits;
    QString text;
    bool all = true;
    for (const xps::Sample &s : samples) {
        const auto f = xps::fit::fitSample(s, models, !fromFit, region);
        if (f.data.isEmpty()) continue;
        fits << f;
        for (const auto &p : f.fits) all &= p.fit.ok;
        text += xps::fit::table(f) + (tableOnly ? QString() : xps::fit::notes(f)) + QLatin1Char('\n');
        for (const QString &k : s.skipped) errors << s.name + QStringLiteral(": ") + k;
    }
    for (const QString &x : errors) std::fprintf(stderr, "%s\n", qPrintable(x));
    if (fits.isEmpty()) std::fprintf(stderr, "%s\n", qPrintable(xps::fit::texts::noRegion(region)));
    const QByteArray out = text.toUtf8();
    std::fwrite(out.constData(), 1, size_t(out.size()), stdout);
    if (!save.isEmpty() && !fits.isEmpty() && !xps::fit::save(save, fits, &e)) { std::fprintf(stderr, "%s: %s\n", qPrintable(save), qPrintable(e)); return 1; }
    return all && !fits.isEmpty() ? 0 : 1;
}

// --remote COMMAND [arguments]: to the window that is open; its answer as JSON. 0 done, 1 refused, 2 no window
static int remote(const QStringList &args) {
    const QString user = qEnvironmentVariable("USER", qEnvironmentVariable("USERNAME", "user"));
    QLocalSocket s;
    s.connectToServer(qEnvironmentVariable("LIBREXPS_REMOTE", QStringLiteral("librexps-") + user));
    if (!s.waitForConnected(3000)) { std::fprintf(stderr, "No LibreXPS window is open.\n"); return 2; }
    const QJsonObject q{{"cmd", args.value(0, QStringLiteral("help"))}, {"args", QJsonArray::fromStringList(args.mid(1))}, {"cwd", QDir::currentPath()}};
    s.write(QJsonDocument(q).toJson(QJsonDocument::Compact) + '\n');
    QElapsedTimer t;
    t.start();
    const bool wait = args.value(0) == QLatin1String("fit") && args.value(1) == QLatin1String("wait");
    const qint64 most = wait ? qint64(1000 * (args.size() > 2 ? args[2].toDouble() : 600)) + 30000 : 300000;
    while (!s.canReadLine() && t.elapsed() < most && s.state() == QLocalSocket::ConnectedState) s.waitForReadyRead(1000);
    const QJsonObject a = QJsonDocument::fromJson(s.readLine()).object();
    if (a.isEmpty()) { std::fprintf(stderr, "The window gave no answer.\n"); return 2; }
    std::fputs(QJsonDocument(a).toJson().constData(), stdout);
    return a["ok"].toBool() ? 0 : 1;
}

int main(int argc, char **argv) {
    QCoreApplication app(argc, argv);
    for (const QString &a : app.arguments().mid(1)) {
        if (a == QLatin1String("--")) break;
        if (a == QLatin1String("--remote")) break;   // its own help
        if (a == QLatin1String("--help") || a == QLatin1String("-h")) { std::fputs(usage, stdout); return 0; }
        if (a == QLatin1String("--version")) { std::printf("LibreXPS %s\n", LIBREXPS_VERSION); return 0; }
    }
    if (app.arguments().value(1) == QLatin1String("--remote")) return remote(app.arguments().mid(2));
    QStringList args = app.arguments().mid(1), paths, from;
    QString ref = QStringLiteral("F 1s"), save;
    bool species = false, findings = false, table = false, json = false, fit = false, fromFit = false;
    QString region, model, saveFit;
    QStringList *into = &paths;
    for (int i = 0; i < args.size(); ++i) {
        const QString a = args[i];
        if (a == QLatin1String("--rsf") && i + 1 < args.size()) {
            QString e;
            if (!xps::loadRsf(args[++i], &e)) { std::fprintf(stderr, "%s: %s\n", qPrintable(args[i]), qPrintable(e)); return 2; }
        } else if (a == QLatin1String("--species-file") && i + 1 < args.size()) {
            QString e;
            if (!xps::loadSpeciesFile(args[++i], &e)) { std::fprintf(stderr, "%s: %s\n", qPrintable(args[i]), qPrintable(e)); return 2; }
        } else if (a == QLatin1String("--ref") && i + 1 < args.size()) ref = args[++i];
        else if (a == QLatin1String("--save-rsf") && i + 1 < args.size()) save = args[++i];
        else if (a == QLatin1String("--rsf-from")) into = &from;
        else if (a == QLatin1String("--fit")) fit = true;
        else if (a == QLatin1String("--from-fit")) fit = fromFit = true;
        else if (a == QLatin1String("--region") && i + 1 < args.size()) region = args[++i];
        else if (a == QLatin1String("--model") && i + 1 < args.size()) model = args[++i];
        else if (a == QLatin1String("--save") && i + 1 < args.size()) saveFit = args[++i];
        else if (a == QLatin1String("--species")) species = true;
        else if (a == QLatin1String("--findings")) findings = true;
        else if (a == QLatin1String("--table")) table = true;
        else if (a == QLatin1String("--json")) json = true;
        else if (a == QLatin1String("--")) into = &paths;
        else if (a.startsWith(QLatin1Char('-')) && !QFileInfo::exists(a)) { std::fprintf(stderr, "%s: no such option, or its value is missing. --help lists the options.\n", qPrintable(a)); return 2; }
        else into->append(a);
    }
    if (paths.isEmpty() && from.isEmpty()) {
        std::fputs(usage, stderr);
        return 2;
    }
    bool missing = false;
    for (const QString &p : paths + from)
        if (!QFileInfo::exists(p)) {
            const QFileInfo fi(p);
            QString near;   // the name meant: a file of the folder that starts alike
            const auto there = fi.dir().entryList(QDir::Files | QDir::Dirs | QDir::NoDotAndDotDot);
            for (const QString &n : there) if (near.isEmpty() && fi.fileName().size() > 2 && n.startsWith(fi.fileName().left(std::max(3, int(fi.fileName().size()) / 2)), Qt::CaseInsensitive)) near = n;
            std::fprintf(stderr, "%s: no such file%s%s\n", qPrintable(p), fi.dir().exists() ? "" : ", and no such folder", near.isEmpty() ? "." : qPrintable(QStringLiteral(". Did you mean %1?").arg(near)));
            missing = true;
        }
    if (missing && std::none_of(paths.cbegin(), paths.cend(), [](const QString &p) { return QFileInfo::exists(p); }) && std::none_of(from.cbegin(), from.cend(), [](const QString &p) { return QFileInfo::exists(p); })) return 1;
    if (fit) return fitFiles(paths, region, model, fromFit, saveFit, table);
    if (!from.isEmpty()) {
        QVector<xps::TableMatch> t;
        const auto samples = run(xps::expandPaths(from), &t);
        QVector<QPair<xps::Sample, xps::TableEntry>> data;
        for (int k = 0; k < samples.size(); ++k) if (t[k].found) data << qMakePair(samples[k], t[k].entry);
        const auto rows = xps::estimateRsf(data, ref);
        std::printf("Sensitivity factors from %d samples (reference %s = %g)\n", int(data.size()), qPrintable(ref), xps::publishedRsf().value(ref, NAN));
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
    QVector<xps::TableMatch> t;
    QStringList left;
    QVector<xps::Sample> samples = run(xps::expandPaths(paths, &left), &t);
    for (const QString &f : left) std::fprintf(stderr, "%s%s\n", qPrintable(QFileInfo(f).fileName()), qPrintable(whyNot(f)));
    QString text;
    QJsonArray all;
    QVector<xps::Assessment> as;
    for (int k = 0; k < samples.size(); ++k) {
        const xps::Assessment a = xps::assess(samples[k], t[k]);
        as << a;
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
    if (samples.size() > 1 && !json && !table) {   // what changed most comes before the shifts
        QString t;
        for (int i = 0; i < samples.size(); ++i)
            for (int j = i + 1; j < samples.size(); ++j) if (const auto f = xps::changeBetween(samples[i], as[i], samples[j], as[j]); !f.what.isEmpty()) t += QStringLiteral("  ") + f.what + QLatin1Char('\n');
        if (!t.isEmpty()) text += QStringLiteral("Changes in amount\n") + t + QLatin1Char('\n');
    }
    if (json || table) species = false, reports.clear();
    else if (findings || species) text += xps::reportText(samples, across);
    else if (samples.size() > 1) text += xps::reportText({}, across, true);
    for (int k = 0; k < reports.size(); ++k) text += xps::speciesText(samples[k], reports[k]);
    const QByteArray out = text.toUtf8();   // UTF-8 on every platform (σ, →, χ²)
    std::fwrite(out.constData(), 1, size_t(out.size()), stdout);
    return samples.isEmpty() ? 1 : 0;   // 1: nothing could be checked
}
