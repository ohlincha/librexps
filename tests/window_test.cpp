// The window's rules on files written by tests/test_librexps.py (class Window): librexps-windowtest FOLDER
#include "app/plot.h"
#include "gui/mainwindow.h"
#include "gui/marks.h"
#include "core/checks.h"
#include "core/load.h"

#include <QApplication>
#include <QListWidget>
#include <QLabel>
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
    // Details: the answers, then numbered tables; sections without rows are left out
    CHECK(page.contains("Fe under Li 1s") && page.contains("May be a copy of (eV)") && page.contains("From area to at.%"));
    CHECK(page.contains("help:overlap") && page.contains("help:charging"));
    CHECK(!page.contains("Compounds the numbers do not support") && !page.contains("Doublets that are off"));
    CHECK(!page.contains("lement totals") && !page.contains("Lithium") && !page.contains(" iron"));
    for (const char *n : {"Li 1s", "Li 1s|Li 1s B", "C 1s", "Fe 2p"})   // where a click in the window lands
        CHECK(page.count(QStringLiteral("<a name='%1'></a>").arg(QLatin1String(n))) == 1);
    CHECK(!marks::detailsHtml(ok, fine).contains("copies made by charging"));
    const xps::Sample many = load("many.xlsx");
    const QString doublets = marks::detailsHtml(xps::assess(many), many);
    CHECK(doublets.contains("Doublets that are off") && doublets.contains("1.50") && doublets.contains("0.84"));
    CHECK(doublets.contains("&lt;A&gt;") && !doublets.contains("<A>"));   // names from files are text
    const QString text = marks::detailsText(a, bent);
    CHECK(text.contains("\nLine\tPeak (eV)\tNamed\t") && !text.contains("<td"));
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
    q.at = NAN, q.alone = 2.14, q.level = xps::Level::Ok;   // a second line of an element: not in the 100 at.%
    CHECK(marks::amountCell(&q) == "(2.1)");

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
    // eleven components: the table ends below a whole row
    MainWindow w2;
    w2.resize(1536, 864);
    w2.show();
    w2.openFiles({dir + "/many.xlsx"});
    for (int i = 0; i < 5; ++i) QApplication::processEvents(), w2.grab();
    int seen = 0;
    for (auto *t : w2.findChildren<QTableWidget *>()) {
        if (t->rowCount() != 11 || !t->isVisible()) continue;
        ++seen;
        int h = 0;
        for (int i = 0; i < t->rowCount() && h < t->viewport()->height(); ++i) h += t->rowHeight(i);
        CHECK(h <= t->viewport()->height());   // more: the last row shown is cut
    }
    CHECK(seen == 1);
    // a folder with other files: opened without a message box in the way; every file left out is named, by reason
    MainWindow w3;
    w3.resize(1536, 864);
    w3.show();
    w3.openFiles({dir + "/mixed"});   // (a message box would block here)
    QLabel *unread = nullptr;
    for (auto *l : w3.findChildren<QLabel *>()) if (l->text().contains("Not opened (")) unread = l;
    CHECK(unread && unread->isVisible() && unread->text().contains("Not opened (9)"));
    if (unread) {
        CHECK(unread->text().contains("a.opju, b.opj<br>") && unread->text().contains("Origin projects"));
        CHECK(unread->text().contains("and 4 more") && !unread->text().contains("text.docx"));
        emit unread->linkActivated("all:");
        CHECK(unread->text().contains("text.docx") && unread->text().contains("note.txt") && unread->text().contains("picture4.png"));
    }
    CHECK(w3.findChild<QTabBar *>()->count() == 3);
    w3.openFiles({dir + "/clean.xlsx"});   // the next opening: its own list
    CHECK(unread && !unread->isVisible());
    // the answers table: the narrow columns narrow, the sentence wide
    CHECK(page.contains("width='90'") && page.contains("width='130'") && !page.contains("width='1%'"));
    std::printf("%s\n", bad ? "FAILED" : "ok");
    return bad != 0;
}
