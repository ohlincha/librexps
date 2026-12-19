// librexps-cli FILE...   checks XPS fit exports (xlsx, text exports) and prints one report per sample
#include "core/checks.h"
#include "core/load.h"

#include <QCoreApplication>
#include <QDir>
#include <QFileInfo>
#include <cstdio>

int main(int argc, char **argv) {
    QCoreApplication app(argc, argv);
    QStringList paths;
    for (const QString &a : app.arguments().mid(1)) {
        const QFileInfo fi(a);
        if (fi.isDir())
            for (const QFileInfo &f : QDir(a).entryInfoList(QDir::Files, QDir::Name)) paths << f.filePath();
        else paths << a;
    }
    if (paths.isEmpty()) {
        std::fprintf(stderr, "librexps-cli FILE...  (xlsx fit exports, text exports, folders)\n");
        return 2;
    }
    QStringList errors;
    QVector<xps::Sample> samples = xps::loadSamples(paths, &errors);
    for (const QString &e : errors) std::fprintf(stderr, "%s\n", qPrintable(e));
    const char *lv[] = {"Stop", "Warning", "Note"};
    auto print = [&](const QString &title, const QString &verdict, const QVector<xps::Finding> &fs) {
        std::printf("\n%s\n%s\n", qPrintable(title), qPrintable(verdict));
        for (const auto &f : fs)
            std::printf("  %-7s %s: %s\n          What to do: %s\n", lv[f.level], qPrintable(f.where), qPrintable(f.what), qPrintable(f.todo));
    };
    for (auto &s : samples) {
        xps::checkSample(&s);
        print(s.name, s.verdict(), s.findings);
    }
    if (samples.size() > 1) {
        xps::Sample across;
        across.findings = xps::checkAcross(samples);
        print(QStringLiteral("Across files"), across.verdict(), across.findings);
    }
    return 0;
}
