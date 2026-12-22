// The window's rules on files written by tests/test_librexps.py (class Window): librexps-windowtest FOLDER
#include "app/plot.h"
#include "gui/mainwindow.h"
#include "gui/marks.h"
#include "core/checks.h"
#include "core/load.h"

#include <QApplication>
#include <QListWidget>
#include <QTabBar>
#include <QTableWidget>
#include <cstdio>

static int bad = 0;
#define CHECK(x) do { if (!(x)) ++bad, std::printf("line %d: %s\n", __LINE__, #x); } while (0)

int main(int argc, char **argv) {
    QApplication app(argc, argv);
    QApplication::setOrganizationName(QStringLiteral("LibreXPS-test"));
    const QString dir = app.arguments().value(1);
    auto load = [&](const char *f) {
        QStringList e;
        auto s = xps::loadSamples({dir + QLatin1Char('/') + QLatin1String(f)}, &e);
        for (auto &q : s) xps::checkSample(&q);
        return s.value(0);
    };
    const xps::Sample bent = load("ladder.xlsx"), fine = load("clean.xlsx");
    const auto a = xps::assess(bent), ok = xps::assess(fine);
    CHECK(marks::lineLevel(a, "Li 1s") == xps::Level::No);
    CHECK(marks::lineLevel(ok, "C 1s") == xps::Level::Ok);
    CHECK(marks::lineText(a, "Li 1s").isEmpty());   // its peaks say it
    for (const auto &r : bent.regions) {
        if (r.name != "Li 1s") continue;
        int arrows = 0, bands = 0;
        for (const auto &n : marks::notes(a, r)) arrows += n.kind == Plot::Note::Arrow, bands += n.kind == Plot::Note::Band;
        CHECK(arrows == 2 && bands == 1);
        // no label is cut or lies on another one, down to a narrow plot
        for (const QSize size : {QSize(960, 480), QSize(620, 320), QSize(380, 300)}) {
            Plot p;
            p.setReverseX(true);
            Plot::Series d;
            for (int i = 0; i < r.be.size(); ++i) d.pts << QPointF(r.be[i], r.spec[i]);
            d.label = "Data";
            p.setSeries({d});
            auto n = marks::notes(a, r);
            n << Plot::Note{Plot::Note::Point, QPointF(60, 0), {}, Qt::red, "A long text about signal that is missing from the fit of this line", "near 60.0 eV", "x"};
            p.setNotes(n);
            p.resize(size);
            p.grab();
            const auto v = p.noteRects();
            CHECK(!v.isEmpty());
            for (int i = 0; i < v.size(); ++i) {
                CHECK(QRectF(QPointF(0, 0), QSizeF(size)).contains(v[i].first));
                for (int j = 0; j < i; ++j) CHECK(!v[i].first.intersects(v[j].first));
            }
        }
    }
    const QString page = marks::detailsHtml(a, bent);
    CHECK(page.count("Scofield") == 1);   // each explanation once
    CHECK(page.contains("sensitivity factor") && page.contains("help:charging"));
    xps::TableEntry t;
    for (const char *l : {"Li 1s", "C 1s", "F 1s"}) t.lines[l] << xps::TableRow{NAN, 10, QString()};
    QStringList left;
    const auto use = marks::usableForFactors({qMakePair(bent, t)}, {a}, &left);
    CHECK(!use[0].second.lines.contains("Li 1s") && use[0].second.lines.contains("C 1s"));
    CHECK(left.size() == 1 && left[0].contains("ladder, Li 1s: "));
    xps::TotalRow q;
    q.at = 12.34, q.level = xps::Level::No;
    CHECK(marks::amountCell(&q) == "do not use");
    q.level = xps::Level::Change;
    CHECK(marks::amountCell(&q) == "12.3, will change");

    MainWindow w;
    w.resize(1536, 864);
    w.show();
    w.openFiles({dir + "/clean.xlsx", dir + "/ladder.xlsx"});
    for (int m = 0; m < 5; ++m) w.findChild<QListWidget *>()->setCurrentRow(m), QApplication::processEvents(), w.grab();
    w.findChild<QListWidget *>()->setCurrentRow(0);
    auto *tabs = w.findChild<QTabBar *>();
    CHECK(tabs->count() == 4 && tabs->tabText(3) == "Survey");   // clean: no dots
    CHECK(!tabs->tabButton(0, QTabBar::RightSide));
    for (int k = 0; k < tabs->count(); ++k) tabs->setCurrentIndex(k), w.grab();
    w.resize(1100, 640);
    w.grab();
    std::printf("%s\n", bad ? "FAILED" : "ok");
    return bad != 0;
}
