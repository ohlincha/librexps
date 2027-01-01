#include <random>
#include <array>
#include <QDir>
#include <QTextDocument>
// The window's rules on files written by tests/test_librexps.py (class Window): librexps-windowtest FOLDER
#include "consistent.h"
#include "app/plot.h"
#include "app/theme.h"
#include "gui/fitpage.h"
#include "gui/mainwindow.h"
#include "core/fit_texts.h"
#include "gui/marks.h"
#include "core/checks.h"
#include "core/load.h"
#include "core/species.h"

#include "gui/remote.h"
#ifdef __linux__
#include <sys/resource.h>
#include <sys/stat.h>
#include <unistd.h>
#endif
#include <QtWidgets>
#include <QJsonArray>
#include <QJsonDocument>
#include <QLocalSocket>
#include <QProcess>
#include <QTemporaryDir>
#include <QApplication>
#include <QCheckBox>
#include <QClipboard>
#include <QComboBox>
#include <QElapsedTimer>
#include <QFile>
#include <QJsonArray>
#include <QJsonDocument>
#include <QJsonObject>
#include <QListWidget>
#include <QMouseEvent>
#include <QPushButton>
#include <QRadioButton>
#include <QLabel>
#include <QLineEdit>
#include <QStyleOptionComboBox>
#include <QScrollBar>
#include <QTabBar>
#include <QTableWidget>
#include <QTimer>
#include <cstdio>
#include <memory>

static int bad = 0;
#define CHECK(x) do { if (!(x)) ++bad, std::printf("line %d: %s\n", __LINE__, #x); } while (0)

// Mode Fit, every control: librexps-windowtest fit FOLDER, with the files of "librexps-fittest demo FOLDER"
static QString longest(const QString &s) { QString o; for (const QString &l : s.split('\n')) if (l.size() > o.size()) o = l; return o; }
struct FitWindow {
    MainWindow w;
    FitPage *page;
    QListWidget *modes;
    QTabBar *tabs;
    QTableWidget *table;
    explicit FitWindow(const QStringList &files) {
        w.resize(1536, 864), w.show();
        page = w.findChild<FitPage *>(), modes = w.findChild<QListWidget *>(), tabs = w.findChild<QTabBar *>("fitTabs"), table = page->findChild<QTableWidget *>();
        if (!files.isEmpty()) w.openFiles(files);
        modes->setCurrentRow(1);
    }
    void wait() {
        QElapsedTimer t;
        t.start();
        do QApplication::processEvents(QEventLoop::AllEvents, 50); while (page->running() && t.elapsed() < 90000);
        CHECK(!page->running());
        for (int i = 0; i < 5; ++i) QApplication::processEvents();
    }
    template <class T> T *by(const QString &text) {   // the control whose text starts so
        for (T *b : w.findChildren<T *>()) if (b->text().startsWith(text) && b->isVisible()) return b;
        return nullptr;
    }
    template <class T> void press(const QString &text) { T *b = by<T>(text); if (!b || !b->isEnabled()) { ++bad, std::printf("no control \"%s\"\n", qPrintable(text)); return; } b->click(); }
    void propose() { wait(), press<QRadioButton>("Proposed"), wait(); }
    QString said() const { QString t; for (auto *l : page->right()->findChildren<QLabel *>()) if (l->isVisible()) t += l->text() + '\n'; return t.remove(QChar(0x2060)); }   // without the marks against a line break
    QLabel *link() const { for (auto *l : page->right()->findChildren<QLabel *>()) if (l->isVisible() && l->text().contains("<a href")) return l; return nullptr; }
    QString cell(int r, int c) const {   // of a table with lists: 0 number, 1 counted as, 2 assignment, 3 position ... 8 note; 9 shape
        if (table->columnCount() == 10) c = c == 9 ? 2 : c > 1 ? c + 1 : c;
        if (auto *b = qobject_cast<QComboBox *>(table->cellWidget(r, c))) return b->currentText();
        return table->item(r, c) ? table->item(r, c)->text() : QString(); }
    void tab(const QString &name) { for (int i = 0; i < tabs->count(); ++i) if (tabs->tabText(i) == name) tabs->setCurrentIndex(i); QApplication::processEvents(); }
    QComboBox *back() const { return page->left()->findChild<QComboBox *>(); }
    QVector<QComboBox *> combos() const { QVector<QComboBox *> v; for (auto *c : page->left()->findChildren<QComboBox *>()) if (c->isVisible()) v << c; return v; }   // background, position, width, area
    void choose(int k, int i) { auto *c = combos()[k]; c->setCurrentIndex(i), emit c->activated(i); }
    void select(int row) { emit table->cellClicked(row, 1), QApplication::processEvents(); }
    double number(int r, int c) const { return cell(r, c).section(' ', 0, 0).remove(',').toDouble(); }
    void type(int k, const QString &v) {   // into the field under the k-th list
        QVector<QLineEdit *> e;
        for (auto *l : page->left()->findChildren<QLineEdit *>()) if (l->isVisible()) e << l;
        if (k >= e.size()) { ++bad, std::printf("no field %d\n", k); return; }
        e[k]->setText(v), e[k]->setModified(true), emit e[k]->editingFinished();
    }
    void whole(int line) {   // no text of the table is cut, the footer and the scale stand on one line, nothing is zero
        QApplication::processEvents();
        for (int r = 0; r < table->rowCount(); ++r) for (int c = 0; c < table->columnCount(); ++c) if (!table->isColumnHidden(c))
            if (auto *b = qobject_cast<QComboBox *>(table->cellWidget(r, c))) {
                QStyleOptionComboBox o;
                o.initFrom(b);
                const int have = b->style()->subControlRect(QStyle::CC_ComboBox, &o, QStyle::SC_ComboBoxEditField, b).width(), need = QFontMetrics(b->font()).horizontalAdvance(b->currentText());
                if (need > have) ++bad, std::printf("line %d: list cut (%d of %d): %s\n", line, have, need, qPrintable(b->currentText()));
            } else if (auto *i = table->item(r, c)) {
                const int need = QFontMetrics(i->font().bold() ? i->font() : table->font()).horizontalAdvance(longest(i->text())) + 8;
                int have = 0;
                for (int j = 0; j < table->columnSpan(r, c); ++j) have += table->columnWidth(c + j);
                if (need > have || i->text().contains(QRegularExpression("± 0[.]?0*$"))) ++bad, std::printf("line %d: cut or zero (%d of %d): %s\n", line, have, need, qPrintable(i->text()));
            }
        for (auto *l : page->findChildren<QLabel *>()) if (l->isVisible() && (l->text().contains("± is 1σ") || l->text().startsWith("Energy scale"))) CHECK(QFontMetrics(l->font()).horizontalAdvance(l->text()) <= l->width() && l->height() < 24);
        for (auto *l : page->right()->findChildren<QLabel *>()) if (l->isVisible())
            if (const int need = l->heightForWidth(l->width()); need > l->height()) ++bad, std::printf("line %d: text cut in the right panel (%d of %d px high, %d wide), %s: %s\n", line, l->height(), need, l->width(), qPrintable(tabs->tabText(tabs->currentIndex())), qPrintable(l->text().left(300)));
        CHECK(w.width() == 1536 && w.height() == 864);
        for (auto *a : w.findChildren<QScrollBar *>()) if (a->isVisible() && a->maximum() > a->minimum()) ++bad, std::printf("line %d: something scrolls\n", line);
    }
};
// pictures of every state: librexps-windowtest shots FOLDER OUTPUT THEME [NAMES]
static int shots(const QString &dir, const QString &out, const QString &theme, const QString &only) {   // only: names, separated by commas
    const auto keep = [&](FitWindow &f, const char *name) { for (int i = 0; i < 5; ++i) QApplication::processEvents(); f.w.grab().save(out + '/' + QLatin1String(name) + '-' + theme + ".png"); };
    if (only.isEmpty() || only.contains("empty")) { FitWindow empty({}); keep(empty, "empty"); }
    const struct { const char *file, *line, *name; bool proposed; const char *press; } all[] = {
        {"overlap", "Al 2p", "overlap", true, nullptr}, {"overlap", "Al 2p", "from-file", false, nullptr}, {"overlap", "O 1s", "one-peak", true, nullptr}, {"overlap, Cu 2p missed", "Al 2p", "overlap-bad", true, nullptr}, {"overlap, Cu 2p missed", "Cu 2p", "bad-fit", true, nullptr},
        {"graphite", "C 1s", "graphite", true, nullptr}, {"third peak not detected", "F 1s", "third", true, nullptr}, {"two models", "F 1s", "choice", true, nullptr}, {"two models", "F 1s", "chosen", true, "Also possible"}, {"no fit", "F 1s", "error", true, nullptr}};
    for (const auto &q : all) {
        if (!only.isEmpty() && !only.split(',').contains(QLatin1String(q.name))) continue;
        FitWindow f({dir + "/Example " + q.file + ".json"});
        f.wait();
        if (q.proposed) f.press<QRadioButton>("Proposed");
        if (q.name == std::string("overlap")) {
            QElapsedTimer t;
            for (t.start(); t.elapsed() < 700;) QApplication::processEvents(QEventLoop::AllEvents, 50);
            keep(f, "running");
        }
        f.wait(), f.tab(q.line);
        if (q.press) f.by<QCheckBox>("Side by side")->click(), f.press<QRadioButton>(q.press);
        f.whole(__LINE__), keep(f, q.name);
    }
    const auto want = [&](const char *n) { return only.isEmpty() || only.split(',').contains(QLatin1String(n)); };
    const auto open = [&](const char *file) { auto f = std::make_unique<FitWindow>(QStringList{dir + "/Example " + file + ".json"}); f->wait(); return f; };
    const auto look = [&](FitWindow &f, const char *name) {   // and what every state must keep
        f.whole(__LINE__);
        if (const auto *s = f.page->now()) for (int i = 0; i < s->data.size(); ++i) for (const QString &t : contradictions(*s, i, xps::fit::answers(*s, i))) ++bad, std::printf("%s, %s: %s\n", name, qPrintable(s->data[i].name), qPrintable(t));
        for (auto *p : f.page->findChildren<Plot *>()) if (p->isVisible() && p->height() < (p->maximumHeight() < 1000 ? 100 : 250)) ++bad, std::printf("%s: plot %d px high\n", name, p->height());
        for (auto *b : f.page->left()->findChildren<QComboBox *>()) if (b->isVisible()) {
            QStyleOptionComboBox o;
            o.initFrom(b);
            const int have = b->style()->subControlRect(QStyle::CC_ComboBox, &o, QStyle::SC_ComboBoxEditField, b).width(), need = QFontMetrics(b->font()).horizontalAdvance(b->currentText());
            if (need > have) ++bad, std::printf("%s: list cut (%d of %d): %s\n", name, have, need, qPrintable(b->currentText()));
        }
        for (auto *a : f.w.findChildren<QScrollBar *>()) if (a->isVisible() && a->maximum() > a->minimum()) ++bad, std::printf("%s: something scrolls\n", name);
        keep(f, name);
    };
    if (want("edited")) {
        auto f = open("overlap");
        f->select(0), look(*f, "selected");
        f->choose(1, 1), f->wait(), look(*f, "fixed");
        f->choose(1, 2), f->wait(), f->choose(2, 2), f->wait(), f->choose(3, 2), f->wait(), look(*f, "tied");
        f->press<QPushButton>("Add peak"), look(*f, "add"), f->press<QPushButton>("Click in the plot");
        f->select(1), look(*f, "known");
        f->choose(1, 1), keep(*f, "refitting"), f->wait();
    }
    if (want("dragged")) {
        auto f = open("overlap");
        f->select(0), f->choose(1, 1), f->wait(), f->type(0, "74.00"), f->wait();
        Plot *p = f->page->findChild<Plot *>();
        for (const auto &g : p->grips()) if (g.id == "top") { emit p->gripMoved("top", g.at + QPointF(0.4, 1500)); break; }
        f->wait(), look(*f, "dragged");
        emit p->gripMoved("hi", QPointF(83, 0)), f->wait(), look(*f, "range");
    }
    if (want("left-out")) { auto f = open("left out"); look(*f, "left-out"); }
    if (want("tall")) { auto f = open("tall neighbour"); look(*f, "tall"); }
    if (want("six")) {
        auto f = open("graphite");
        f->press<QPushButton>("Add peak"), emit f->page->findChild<Plot *>()->clicked(QPointF(289.3, 0)), f->wait(), look(*f, "six");
        f->select(0), look(*f, "six-selected");
    }
    if (!want("stopped")) return bad != 0;
    FitWindow left({dir + "/Example overlap.json"});
    left.press<QPushButton>("Cancel"), keep(left, "stopped");
    return bad != 0;
}
static int fitPage(const QString &dir, const QString &only, const QString &shot) {   // only: one part alone; shot: a picture of an edited fit
    const auto part = [&](const char *n) { return only.isEmpty() || only == QLatin1String(n); };
    const QString path = dir + "/again.json";
    QString why;
    using namespace xps::fit;
    const auto demo = [&](const char *n) { return dir + "/Example " + n + ".json"; };
    {   // nothing open
        FitWindow e({});
        CHECK(e.w.grab().width() > 0 && !e.by<QPushButton>("Save fit") && !e.tabs->isVisible());
    }
    if (part("one")) {
    FitWindow f({demo("overlap")});
    CHECK(f.page->running() && f.by<QPushButton>("Cancel"));
    CHECK(!f.by<QPushButton>("Fit again")->isEnabled());
    f.press<QPushButton>("Cancel");   // before the first fit is there
    CHECK(!f.page->running() && !f.by<QPushButton>("Cancel"));
    f.press<QPushButton>("Fit again"), f.wait();
    CHECK(f.tabs->count() == 4 && f.tabs->tabText(0) == "Al 2p" && f.by<QRadioButton>("From the file")->isChecked());   // our own file: the fit saved in it
    f.whole(__LINE__);
    const QString kept = f.cell(0, 6);
    f.press<QRadioButton>("Proposed"), f.wait();
    CHECK(f.by<QRadioButton>("Proposed")->isChecked());
    QStringList lines;   // every peak has a row, then every element its total
    for (int r = 0; r < f.table->rowCount(); ++r) lines << f.cell(r, 1);
    CHECK(lines == QStringList({"Al 2p", "Cu 3p", "Cu 3p", "Al total", "Cu total"}));
    const QString proposed = f.cell(0, 6);   // the file was made with the same proposal; the ± of a proposal has in it the other models that were tried
    CHECK(proposed.section(' ', 0, 0) == kept.section(' ', 0, 0) && std::abs(proposed.section(' ', 2, 2).toDouble() - kept.section(' ', 2, 2).toDouble()) < 0.15);
    f.whole(__LINE__);
    CHECK(f.said().contains("Other backgrounds: ") && !f.said().contains("more than ±"));
    for (int i = 0; i < f.tabs->count(); ++i) f.tabs->setCurrentIndex(i), QApplication::processEvents(), f.whole(__LINE__);
    f.tab("Al 2p");
    // another background, stopped and done
    QComboBox *b = f.back();
    CHECK(b->currentData() == "shirley");
    b->setCurrentIndex(b->findData("linear")), emit b->activated(b->currentIndex());
    CHECK(f.page->running() && !f.page->left()->isEnabled());
    f.press<QPushButton>("Cancel");
    CHECK(f.table->isVisible() && b->currentData() == "shirley" && f.cell(0, 6) == proposed);   // the fit before
    f.press<QPushButton>("Fit again"), f.wait();
    CHECK(b->currentData() == "shirley" && f.cell(0, 6) == proposed);
    b->setCurrentIndex(b->findData("linear")), emit b->activated(b->currentIndex()), f.wait();
    CHECK(b->currentData() == "linear" && f.tabs->currentIndex() == 0 && f.cell(0, 6) != proposed);
    f.tab("O 1s");
    CHECK(b->currentData() == "shirley");   // that line only
    f.tab("Al 2p");
    // copy: the numbers on the screen
    f.press<QPushButton>("Copy table");
    const QString text = QApplication::clipboard()->text();
    CHECK(text.startsWith("Example overlap\nScan\tPeak\tLine\t") && text.contains("Al 2p\t1\tAl 2p\t") && text.contains("Cu total (from Cu 2p)") && text.contains("Amounts: "));
    CHECK(text.contains("\t" + f.cell(0, 6).section(' ', 0, 0) + "\t"));
    // other sensitivity factors: fitted again with the background chosen
    const QString linear = f.cell(0, 6);
    f.modes->setCurrentRow(4);
    for (auto *c : f.w.findChildren<QComboBox *>()) if (c->isVisible() && c->findData(QStringLiteral("Estimated from these files and their table"), Qt::ToolTipRole) >= 0) c->setCurrentIndex(2), emit c->activated(2);
    f.modes->setCurrentRow(1), f.wait();
    CHECK(b->currentData() == "linear" && f.cell(0, 6) == linear);   // no table beside the file: the factors stay
    // save, open again
    CHECK(f.page->saveTo(path, &why) && !f.page->saveTo(dir + "/none/x.json", &why) && !why.isEmpty());
    {
        FitWindow g({path});
        g.wait();
        CHECK(g.by<QRadioButton>("From the file")->isChecked() && g.back()->currentData() == "linear" && g.cell(0, 6) == linear);
        g.press<QPushButton>("Clear");
        CHECK(!g.tabs->isVisible() && !g.by<QPushButton>("Save fit"));
        g.w.openFiles({path});
        QApplication::processEvents(), g.wait();
        CHECK(g.tabs->isVisible() && g.cell(0, 6) == linear);
    }
    }
    if (part("missed")) {   // Al rests on Cu 2p, which misses its data: said first, with the way there
        FitWindow g({demo("overlap, Cu 2p missed")});
        g.propose();
        CHECK(g.link() && g.link()->text().startsWith("Al depends on <a href='Cu 2p'") && !g.said().contains("detected at"));
        g.whole(__LINE__);
        if (g.link()) emit g.link()->linkActivated("Cu 2p");
        CHECK(g.tabs->tabText(g.tabs->currentIndex()) == "Cu 2p" && g.said().contains("Misses the data") && !g.said().contains("not detected"));
        g.whole(__LINE__);
    }
    if (part("two")) {   // two models
        FitWindow g({demo("two models")});
        g.propose();
        CHECK(!g.by<QCheckBox>("Side by side"));   // C 1s is decided
        g.tab("F 1s");
        auto *both = g.by<QCheckBox>("Side by side");
        CHECK(both && both->isChecked() && g.table->columnCount() == 11 && g.said().contains("Undecided"));
        g.whole(__LINE__);
        int limits = 0;   // side by side: a peak that is not detected has an upper limit, never an amount below its own error
        for (int i = 0; i + 1 < g.table->rowCount(); ++i) for (int c : {4, 9}) {
            const QString at = g.cell(i, c), share = g.cell(i, c + 1);
            CHECK(at.startsWith("< ") == share.startsWith("< "));
            limits += at.startsWith("< ");
            if (at.contains(QString::fromUtf8(" ± "))) CHECK(at.section(' ', 0, 0).toDouble() + 0.05 > 2.5 * (at.section(' ', 2, 2).toDouble() - 0.05));   // both rounded
        }
        CHECK(limits == g.said().count("not detected"));
        if (both) both->click();
        CHECK(g.table->columnCount() == 10 && g.table->rowCount() == 3);
        g.whole(__LINE__);
        g.press<QRadioButton>("Also possible: 3");
        CHECK(g.table->rowCount() == 4 && g.by<QRadioButton>("Also possible")->isChecked());
        g.whole(__LINE__);
        g.press<QPushButton>("Copy table");
        CHECK(QApplication::clipboard()->text().contains("F 1s\t3\tF 1s"));
        g.tab("C 1s");
        CHECK(g.by<QRadioButton>("Proposed")->isChecked());
        g.tab("F 1s");
        CHECK(g.by<QRadioButton>("Also possible")->isChecked());   // the choice belongs to the line
        CHECK(g.page->saveTo(path, &why));
        QMap<QString, Model> first, second;
        CHECK(loadModels(path, &first, &why, &second) && first["F 1s"].peaks.size() == 3 && second["F 1s"].peaks.size() == 2 && second.size() == 1);
        FitWindow h({path});
        h.wait(), h.tab("F 1s");
        CHECK(h.by<QRadioButton>("From the file")->isChecked() && h.said().contains("Undecided") && h.said().contains("with 3 peaks, "));
        CHECK(h.table->columnCount() == 11);
        h.whole(__LINE__);
        if (auto *c = h.by<QCheckBox>("Side by side")) c->click();
        for (const char *line : {"F 1s", "C 1s"}) {   // every number (the ± of a line with one model is not saved to the last digit) as in the window where the model was chosen
            g.tab(line), h.tab(line);
            for (int r = 0; r < g.table->rowCount(); ++r) for (int c : {4, 5, 6, 7}) if (c != 5 || line == std::string("F 1s")) { CHECK(g.cell(r, c) == h.cell(r, c)); if (g.cell(r, c) != h.cell(r, c)) std::printf("%s row %d column %d: %s, opened again %s\n", line, r, c, qPrintable(g.cell(r, c)), qPrintable(h.cell(r, c))); }
        }
        g.tab("F 1s"), h.tab("F 1s");
        CHECK(h.table->rowCount() == 4 && h.cell(2, 5).section(' ', 0, 0) == g.cell(2, 5).section(' ', 0, 0));   // the third peak as saved
        g.press<QRadioButton>("Proposed");
        CHECK(g.table->rowCount() == 3 && g.page->saveTo(path, &why) && loadModels(path, &first, &why, &second) && first["F 1s"].peaks.size() == 2);
    }
    if (part("decided")) {   // two models, and P 2p shows which: one model, one conclusion
        CHECK(xps::loadSpeciesFile(QStringLiteral(SPECIES_TEST), &why));   // with a salt whose P 2p decides
        FitWindow g({demo("decided")});
        g.propose(), g.tab("F 1s");
        CHECK(!g.by<QCheckBox>("Side by side") && !g.by<QRadioButton>("Also possible") && g.table->columnCount() == 10 && g.table->rowCount() == 4);
        CHECK(g.said().contains("Model with 3 peaks used") && !g.said().contains("Undecided") && !g.said().contains("two models"));
        CHECK(g.link() && g.link()->text().contains(">P 2p</a>"));
        g.whole(__LINE__);
        CHECK(g.page->saveTo(path, &why));
        FitWindow h({path});
        h.wait(), h.tab("F 1s");
        CHECK(h.table->rowCount() == 4 && !h.by<QCheckBox>("Side by side") && h.said() == g.said());
        g.select(0), g.choose(1, 1), g.wait();   // edited: a model of the user's own, no choice of the program's
        CHECK(g.table->rowCount() == 4 && g.cell(0, 3).contains("fixed") && !g.said().contains("Model with 3 peaks used"));
        CHECK(xps::loadSpeciesFile(QString(), &why));
    }
    if (part("edit")) {   // select, fix, tie, add, remove, undo, cancel, save
        FitWindow g({demo("overlap")});
        g.wait();
        const QString first = g.cell(0, 3);
        const int rows = g.table->rowCount();
        CHECK(!g.by<QPushButton>("Remove")->isEnabled() && !g.by<QPushButton>("Undo")->isEnabled());
        emit g.table->cellClicked(0, 1);
        const auto combos = [&] { QVector<QComboBox *> v; for (auto *c : g.page->left()->findChildren<QComboBox *>()) if (c->isVisible()) v << c; return v; };
        const auto choose = [&](int k, int i) { auto *c = combos()[k]; c->setCurrentIndex(i), emit c->activated(i); };
        CHECK(combos().size() == 4 && g.by<QPushButton>("Remove")->isEnabled());   // background, position, width, area
        choose(1, 1);
        CHECK(g.page->running());
        g.press<QPushButton>("Cancel");
        CHECK(!g.by<QRadioButton>("Edited") && g.cell(0, 3) == first);
        choose(1, 1), g.wait();
        CHECK(g.by<QRadioButton>("Edited")->isChecked() && g.cell(0, 3) == first.section(' ', 0, 0) + QString::fromUtf8(" fixed (2p₃/₂)"));
        g.whole(__LINE__);
        if (!shot.isEmpty()) g.w.grab().save(shot);
        choose(2, 2), g.wait();
        CHECK(g.cell(0, 4).contains("= peak 2"));
        g.press<QPushButton>("Remove"), g.wait();
        CHECK(g.table->rowCount() == rows - 1);
        g.press<QPushButton>("Undo"), g.wait();
        CHECK(g.table->rowCount() == rows && g.cell(0, 4).contains("= peak 2"));
        g.press<QPushButton>("Undo"), g.wait();
        CHECK(!g.cell(0, 4).contains("peak") && g.cell(0, 3).contains("fixed"));
        CHECK(g.page->saveTo(path, &why));
        FitWindow h({path});
        h.wait();
        CHECK(h.cell(0, 3).contains("fixed") && h.cell(0, 6) == g.cell(0, 6));
        g.press<QPushButton>("Undo");
        CHECK(!g.page->running() && g.by<QRadioButton>("From the file")->isChecked() && g.cell(0, 3) == first && !g.by<QRadioButton>("Edited"));
        g.press<QPushButton>("Add peak");
        emit g.page->findChild<Plot *>()->clicked(QPointF(81, 0)), g.wait();
        CHECK(g.table->rowCount() == rows + 1 && g.by<QRadioButton>("Edited")->isChecked());
    }
    if (part("ties")) {   // ties, typed values, a click on a curve, only the edited line again
        FitWindow g({demo("overlap")});
        g.wait(), g.tab("Cu 2p");
        const QString copper = g.cell(0, 5);
        g.tab("Al 2p");
        const double d = g.number(1, 3) - g.number(0, 3), q = g.number(2, 5) / g.number(1, 5);
        g.select(2);
        CHECK(g.table->item(2, 1)->data(Qt::UserRole).isValid() && !g.table->item(0, 1)->data(Qt::UserRole).isValid());
        const auto wasBoth = g.number(1, 5);
        g.choose(3, 0), g.wait();   // the area of one Cu 3p peak free
        CHECK(g.said().contains(QRegularExpression("Peaks 2 and 3 [(]Cu 3p[)] have \\d+ % of the signal, fitted freely")) && !g.said().contains("area from Cu 2p"));
        g.choose(3, 3), g.wait();   // with peak 2: the ratio stays
        CHECK(std::abs(g.number(2, 5) / g.number(1, 5) - q) < 0.6 * q && wasBoth > 0);
        const double ratio = g.number(2, 5) / g.number(1, 5);
        CHECK(g.combos()[3]->currentText() == QString::fromUtf8("%1 × peak 2").arg(ratio, 0, 'f', 2));
        g.select(0), g.choose(1, 2), g.wait();   // position with peak 2
        CHECK(std::abs(g.number(1, 3) - g.number(0, 3) - d) < 0.03 && std::abs(g.number(2, 5) / g.number(1, 5) - ratio) < 0.02);
        g.whole(__LINE__);
        g.choose(1, 1), g.wait(), g.type(0, "74,60"), g.wait();
        CHECK(g.cell(0, 3) == QString::fromUtf8("74.60 fixed (2p₃/₂)") && g.cell(0, 8).count(QString::fromUtf8("position fixed: true ± is larger")) == 1 && !g.said().contains("by hand"));
        CHECK(g.table->item(0, 9)->toolTip().endsWith(QString::fromUtf8("You fixed the position at 74.60 eV. ± of area and at.% assumes that it is exactly right. Otherwise the error is larger.")));
        CHECK(g.table->item(1, 7)->toolTip() == "Cu in the whole sample, from Cu 2p. Not added again in the 100 at.%. The Cu 3p peaks share it by their areas.");
        for (const char *no : {"abc", "", "20", "-3", "1e999", "nan"}) { g.type(0, no); CHECK(!g.page->running() && g.cell(0, 3) == QString::fromUtf8("74.60 fixed (2p₃/₂)")); g.wait(); }
        g.choose(2, 1), g.wait(), g.type(1, "0"); CHECK(!g.page->running());
        g.type(1, "1.70"), g.wait();
        CHECK(g.cell(0, 4) == "1.70 fixed");
        g.whole(__LINE__);
        g.tab("Cu 2p");
        CHECK(g.cell(0, 5) == copper);
        g.tab("Al 2p");
        emit g.page->findChild<Plot *>()->clicked(QPointF(80.2, 5000));   // Cu 3p stands alone there
        CHECK(g.table->item(2, 1)->data(Qt::UserRole).isValid());
        g.back()->setCurrentIndex(g.back()->findData("linear")), emit g.back()->activated(g.back()->currentIndex()), g.wait();
        CHECK(g.by<QRadioButton>("Edited")->isChecked() && g.back()->currentData() == "linear" && g.cell(0, 3) == QString::fromUtf8("74.60 fixed (2p₃/₂)"));
        g.page->factorsChanged(), g.page->run(), g.wait();
        CHECK(g.back()->currentData() == "linear" && g.cell(0, 3) == QString::fromUtf8("74.60 fixed (2p₃/₂)") && g.cell(0, 4) == "1.70 fixed");
    }
    const auto drag = [](Plot *p, QPointF from, QPointF to, bool twice = false) {   // pixels
        QApplication::processEvents();
        const auto send = [&](QEvent::Type t, QPointF at, Qt::MouseButtons b) { QMouseEvent e(t, at, p->mapToGlobal(at), t == QEvent::MouseMove ? Qt::NoButton : Qt::LeftButton, b, Qt::NoModifier); QApplication::sendEvent(p, &e); };
        send(QEvent::MouseMove, from, Qt::NoButton), send(QEvent::MouseButtonPress, from, Qt::LeftButton);
        if (from != to) send(QEvent::MouseMove, (from + to) / 2, Qt::LeftButton), send(QEvent::MouseMove, to, Qt::LeftButton);
        send(QEvent::MouseButtonRelease, to, Qt::NoButton);
        if (twice) send(QEvent::MouseButtonDblClick, to, Qt::LeftButton), send(QEvent::MouseButtonRelease, to, Qt::NoButton);
        QApplication::processEvents();
    };
    const auto grip = [](Plot *p, const char *id) { for (const auto &g : p->grips()) if (g.id == QLatin1String(id)) return g; ++bad, std::printf("no handle %s\n", id); return Plot::Grip(); };
    if (part("range")) {   // the two handles of the range
        FitWindow g({demo("overlap")});
        g.wait();
        Plot *p = g.page->findChild<Plot *>();
        const double lo = grip(p, "lo").at.x(), hi = grip(p, "hi").at.x();
        const QString area = g.cell(0, 5);
        CHECK(p->grips().size() == 2 && lo < 70 && hi > 85);
        const auto x = [&](double be) { return QPointF(p->pixel({be, 0}).x(), p->height() / 2.0); };
        drag(p, x(hi), x(83.0));
        CHECK(g.page->running()); g.wait();
        CHECK(std::abs(grip(p, "hi").at.x() - 83) < 0.1 && grip(p, "lo").at.x() == lo && g.by<QRadioButton>("Edited")->isChecked() && g.cell(0, 5) != area);
        g.whole(__LINE__);
        if (!shot.isEmpty()) g.w.grab().save(shot);
        g.press<QPushButton>("Undo"), g.wait();
        CHECK(grip(p, "hi").at.x() == hi && g.cell(0, 5) == area);
        drag(p, x(lo), x(72.0)), g.wait(), drag(p, x(hi), x(82.0)), g.wait();
        CHECK(g.page->saveTo(path, &why));
        {
            FitWindow h({path});
            h.wait();
            CHECK(grip(h.page->findChild<Plot *>(), "hi").at.x() == grip(p, "hi").at.x() && h.cell(0, 5) == g.cell(0, 5));
        }
        drag(p, x(grip(p, "hi").at.x()), x(grip(p, "hi").at.x()), true), g.wait();   // double click: as before editing
        CHECK(grip(p, "hi").at.x() == hi && grip(p, "lo").at.x() == lo);
        const QString after = g.cell(0, 5);   // fitted again: the same area, its ± to a twentieth
        const auto err = [](const QString &c) { return c.section(' ', 2, 2).remove(',').toDouble(); };
        CHECK(after.section(' ', 0, 0) == area.section(' ', 0, 0) && std::abs(err(after) / err(area) - 1) < 0.05);
        drag(p, x(hi), x(60)), g.wait();   // never past a peak or below the points needed
        CHECK(grip(p, "hi").at.x() > g.number(0, 3) && g.table->isVisible() && !g.said().contains("No result"));
        drag(p, x(grip(p, "lo").at.x()), x(90)), g.wait();
        CHECK(grip(p, "lo").at.x() < g.number(0, 3) && g.table->isVisible() && !g.said().contains("No result"));
        g.whole(__LINE__);
        g.press<QPushButton>("Add peak");   // now a click on a handle is one in the plot
        const int rows = g.table->rowCount();
        drag(p, x(grip(p, "lo").at.x()), x(grip(p, "lo").at.x()));
        CHECK(!g.page->running() || g.table->rowCount() == rows); g.wait();
    }
    if (part("tall")) {   // a much taller line in the scan, outside the range: the scale is that of the range
        FitWindow g({demo("tall neighbour")});
        g.wait();
        Plot *p = g.page->findChild<Plot *>();
        const auto x = [&](double be) { return QPointF(p->pixel({be, 0}).x(), p->height() / 2.0); };
        double high = 0;
        for (const auto &r : p->noteRects()) high = std::max(high, r.first.top());
        CHECK(p->pixel({74.5, 0}).y() > 0 && grip(p, "hi").at.x() < 82 && high > 0);
        const auto t = [&] { g.select(0); QApplication::processEvents(); g.w.grab(); return p->pixel(grip(p, "top").at).y(); };
        CHECK(t() < 0.5 * p->height());   // the peak fills the plot
        if (!shot.isEmpty()) g.w.grab().save(shot);
        for (int i = 0; i < 3; ++i) drag(p, x(grip(p, "lo").at.x()), QPointF(p->width() - 1, p->height() / 2.0)), g.wait();
        CHECK(std::abs(grip(p, "lo").at.x() - 62) < 0.11);   // pulled out to the end of the scan
        CHECK(t() < 0.5 * p->height());
    }
    if (part("top")) {   // a peak's top
        FitWindow g({demo("overlap")});
        g.wait(), g.select(0);
        Plot *p = g.page->findChild<Plot *>();
        const auto move = [&](double be, double cps) { const auto t = grip(p, "top"); drag(p, p->pixel(t.at), p->pixel(t.at + QPointF(be, cps))), g.wait(); };
        const double at = g.number(0, 3), area = g.number(0, 5);
        move(0.4, 1500);
        CHECK(g.by<QRadioButton>("Edited")->isChecked() && std::abs(g.number(0, 3) - at) < 0.05 && std::abs(g.number(0, 5) / area - 1) < 0.05);   // fitted: back to the same minimum
        g.choose(1, 1), g.wait(), g.choose(3, 1), g.wait();   // both fixed
        const double fixedAt = g.number(0, 3), fixedArea = g.number(0, 5);
        move(-0.5, 0);   // stays the first in energy
        CHECK(std::abs(g.number(0, 3) - fixedAt + 0.5) < 0.06 && g.cell(0, 3).contains("fixed") && g.number(0, 5) == fixedArea);
        auto edits = [&] { QStringList v; for (auto *l : g.page->left()->findChildren<QLineEdit *>()) if (l->isVisible()) v << l->text(); return v; };
        CHECK(edits().value(0) == g.cell(0, 3).section(' ', 0, 0));
        g.whole(__LINE__);
        if (!shot.isEmpty()) g.w.grab().save(shot);
        const double here = g.number(0, 3);
        move(0, -2000);
        CHECK(g.number(0, 3) == here && g.number(0, 5) < 0.9 * fixedArea && g.cell(0, 5).contains("fixed") && edits().value(1).toDouble() == g.number(0, 5));
        g.choose(1, 2), g.wait();   // position with peak 2
        const double d = g.number(1, 3) - g.number(0, 3);
        move(-0.6, 0);
        CHECK(g.combos()[1]->currentText().startsWith(QString::fromUtf8("Peak 2 − ")) && std::abs(g.combos()[1]->currentText().section(' ', 3, 3).toDouble() - (g.number(1, 3) - g.number(0, 3))) < 0.011 && std::abs(g.number(1, 3) - g.number(0, 3) - d - 0.6) < 0.1);
        g.select(1);
        const QString copper = g.combos()[3]->currentText();
        CHECK(copper == "From Cu 2p");
        move(0.1, 3000);
        CHECK(g.combos()[3]->currentText() == copper);
        g.whole(__LINE__);
    }
    if (part("labels")) {   // each label at the maximum of its peak and over no other one; the second maximum of a doublet and the dots on the tabs explain themselves
        FitWindow g({demo("graphite")});
        g.propose();
        Plot *p = nullptr;
        for (Plot *q : g.page->findChildren<Plot *>()) if (q->isVisible() && !q->noteRects().isEmpty()) p = q;
        CHECK(p && p->tips().size() == 1);
        if (p) {
            const auto v = p->noteRects();
            for (int i = 0; i < v.size(); ++i) for (int r = 0; r < v.size(); ++r) {
                const double x = p->pixel({g.number(r, 3), 0}).x();
                const bool over = x > v[i].first.left() && x < v[i].first.right();
                if (over != (v[i].second.section(' ', 0, 0) == g.cell(r, 0))) ++bad, std::printf("line %d: label \"%s\" and peak %s\n", __LINE__, qPrintable(v[i].second), qPrintable(g.cell(r, 0)));
            }
            for (const Plot::Tip &t : p->tips()) {
                CHECK(std::abs(t.at.x() - 296.1) < 0.2 && t.text.startsWith("Second maximum of peak 5 at 296."));
                QMouseEvent on(QEvent::MouseMove, p->pixel(t.at), p->mapToGlobal(p->pixel(t.at)), Qt::NoButton, Qt::NoButton, Qt::NoModifier);
                QApplication::sendEvent(p, &on);
                CHECK(p->toolTip() == t.text);
            }
        }
        int dots = 0;
        for (int i = 0; i < g.tabs->count(); ++i) { const bool dot = !g.tabs->tabIcon(i).isNull(); dots += dot; CHECK(dot ? g.tabs->tabToolTip(i).contains(": Check first. ") : g.tabs->tabToolTip(i).isEmpty()); }
        CHECK(dots > 0);
        if (!shot.isEmpty()) g.w.grab().save(shot);
    }
    if (part("sodium")) {   // a model used on another sample, and edited there: Na KLL stays Na KLL, with the area its Na 1s gives
        FitWindow g({demo("other sample")});
        g.wait();
        const auto auger = [&] { for (int r = 0; r < g.table->rowCount(); ++r) if (g.cell(r, 1) == "Na KLL") return r; return -1; };
        g.tab("O 1s");
        CHECK(g.by<QRadioButton>("From the file")->isChecked() && auger() >= 0 && std::abs(g.number(auger(), 5) - 27) < 8);
        g.select(0), g.choose(2, 1), g.wait();   // a width fixed: the model goes through its written form
        CHECK(g.by<QRadioButton>("Edited")->isChecked() && auger() >= 0 && std::abs(g.number(auger(), 5) - 27) < 8);
        g.whole(__LINE__);
    }
    if (part("free")) {   // Cu 3p without its known area: fitted and expected side by side; Cu 2p edited: Al 2p follows
        FitWindow g({demo("overlap")});
        g.wait();
        g.select(1), g.choose(3, 0), g.wait();   // both peaks: the area known is their sum
        CHECK(g.said().contains("Expected from Cu 2p"));
        g.whole(__LINE__);
        if (!shot.isEmpty()) g.w.grab().save(shot);
        g.press<QRadioButton>("From the file");
        // this scan alone gives the area of Al 2p within 1 cps eV: its ± and its amount show the new fit (weak lines: fitting-edited)
        const auto al = [](FitWindow &w) { return QStringList{w.cell(0, 5), w.cell(0, 6)}; };
        const QStringList was = al(g);
        const double at = g.number(0, 6);
        g.tab("Cu 2p"), g.select(0), g.choose(3, 1), g.wait();
        const double a = g.number(0, 5);
        g.type(0, QString::number(0.8 * a, 'f', 0)), g.wait(), g.tab("Al 2p");
        const QStringList now = al(g);
        CHECK(now[0] != was[0] && g.number(0, 6) > at + 0.5);
        CHECK(g.page->saveTo(path, &why));
        {
            FitWindow h({path});
            h.wait(), h.tab("Al 2p");
            CHECK(al(h) == now);
        }
        g.press<QPushButton>("Undo"), g.wait(), g.tab("Al 2p");
        CHECK(al(g) == was);
    }
    if (part("unusable")) {   // a width no peak can have: the old one stays; in a file: opened all the same
        QElapsedTimer clock;
        clock.start();
        {
            FitWindow g({demo("overlap")});
            g.wait(), g.select(0), g.choose(2, 1), g.wait();
            const QString w = g.cell(0, 4);
            for (const char *no : {"0", "-1", "nan", "1e-300", "0.001", "inf", "1e300"}) { g.type(0, no), g.wait(); CHECK(g.cell(0, 4) == w); }
        }
        QFile in(demo("overlap"));
        CHECK(in.open(QIODevice::ReadOnly));
        const QString was = QString::fromUtf8(in.readAll());
        for (const char *no : {"0", "-1", "1e-300", "1e300", "null"}) {
            QString now = was;
            now.replace(QRegularExpression("(\"fwhm\": \\{[^}]*\"value\": )[-0-9.e+]+"), QStringLiteral("\\1") + no);
            CHECK(now != was);
            QFile out(path);
            CHECK(out.open(QIODevice::WriteOnly) && out.write(now.toUtf8()) > 0);
            out.close();
            FitWindow g({path});
            g.wait();
        }
        CHECK(clock.elapsed() < 100000);
    }
    if (part("count")) {   // counted as and shape
        FitWindow g({demo("overlap")});
        g.wait();
        const auto pick = [&](int r, int c, const char *what) { auto *b = qobject_cast<QComboBox *>(g.table->cellWidget(r, c)); const int j = b ? b->findText(what) : -1; CHECK(j >= 0); if (j >= 0) b->setCurrentIndex(j), emit b->activated(j); QApplication::processEvents(); g.wait(); };
        const QString al = g.cell(0, 6);
        pick(1, 1, "not counted");
        CHECK(g.cell(1, 1) == "not counted" && g.cell(1, 6) == "not counted" && g.cell(1, 7) == "not counted");
        g.whole(__LINE__);
        CHECK(g.page->saveTo(path, &why));
        {
            FitWindow h({path});
            h.wait();
            CHECK(h.cell(1, 1) == "not counted" && h.cell(0, 6) == g.cell(0, 6));
        }
        pick(1, 1, "Al 2p");
        CHECK(g.cell(1, 1) == "Al 2p" && g.cell(1, 6) != "–");
        g.whole(__LINE__);
        pick(1, 1, "Cu 3p");
        CHECK(g.cell(1, 1) == "Cu 3p");
        pick(0, 2, "Voigt");
        CHECK(g.cell(0, 9) == "Voigt");
        g.whole(__LINE__);
        g.press<QPushButton>("Undo"), g.wait();
        CHECK(g.cell(0, 9) != "Voigt");
        if (!shot.isEmpty()) g.select(1), g.w.grab().save(shot);
    }
    const auto pickIn = [](FitWindow &g, int r, int c, const char *what) { auto *b = qobject_cast<QComboBox *>(g.table->cellWidget(r, c)); const int j = b ? b->findText(what) : -1; if (j < 0) { ++bad, std::printf("no choice %s\n", what); return; } b->setCurrentIndex(j), emit b->activated(j), QApplication::processEvents(), g.wait(); };
    const auto fields = [](FitWindow &g) { QVector<QLineEdit *> v; for (auto *l : g.page->left()->findChildren<QLineEdit *>()) if (l->isVisible()) v << l; return v; };
    if (part("pair")) {   // splitting and ratio
        FitWindow g({demo("overlap")});
        g.wait(), g.select(0);
        CHECK(fields(g).size() == 2 && fields(g)[0]->text() == "0.44" && fields(g)[1]->text() == "0.500");
        g.type(0, "0,60"), g.wait();
        CHECK(fields(g)[0]->text() == "0.60" && g.by<QRadioButton>("Edited")->isChecked());
        g.type(1, "0.45"), g.wait();
        CHECK(fields(g)[1]->text() == "0.450" && fields(g)[0]->text() == "0.60");
        for (int k : {0, 1}) for (const char *no : {"abc", "", "0", "-1", "nan", "inf", "1e999", "500"}) { g.type(k, no); CHECK(!g.page->running()); g.wait(); CHECK(fields(g)[k]->text() == (k ? "0.450" : "0.60")); }
        g.whole(__LINE__);
        g.select(1);
        CHECK(fields(g)[0]->text() == "2.30");
    }
    if (part("carbon")) {   // C 1s with K 2p: the doublet belongs to the line
        FitWindow g({demo("graphite")});
        g.propose();
        const int last = g.table->rowCount() - 3;
        pickIn(g, last, 1, "K 2p"), g.select(last);
        CHECK(fields(g).size() == 2 && fields(g)[0]->text() == "2.80" && fields(g)[1]->text() == "0.500");
        g.whole(__LINE__);
        int k = -1;
        for (int r = 0; r <= last; ++r) if (g.cell(r, 1) == "K 2p") k = r;
        CHECK(k >= 0);
        pickIn(g, k, 1, "C 1s");
        CHECK(fields(g).isEmpty() && g.table->rowCount() == last + 2);   // no K: no K total
        g.whole(__LINE__);
    }
    if (part("source")) {   // Cu 3p by hand: its area from Cu 2p again
        FitWindow g({demo("overlap")});
        g.wait();
        {   // the notes stand below the table, whole, each once
            const auto *n = g.w.findChild<QLabel *>("peakNotes");
            QTextDocument d;
            d.setHtml(n ? n->text() : QString());
            const QString t = d.toPlainText();
            CHECK(n && n->isVisible() && t.contains("hidden under Cu 3p") && t.contains("Peaks 2, 3") && t.count("see Cu 2p") == 1 && !t.contains(QChar(0x2026)));
            CHECK(n && n->height() >= n->heightForWidth(n->width()) && g.table->isColumnHidden(9));
        }
        const double al = g.number(0, 5), cu = g.number(1, 5) + g.number(2, 5);
        const auto areas = [&] { QStringList v; auto *c = g.combos()[3]; for (int i = 0; i < c->count(); ++i) v << c->itemText(i); return v; };
        g.select(0);
        CHECK(!areas().contains("From Cu 2p"));
        pickIn(g, 1, 1, "not counted"), pickIn(g, 1, 1, "Cu 3p");
        CHECK(g.combos()[3]->currentText() == "Free" && areas().count("From Cu 2p") == 1 && fields(g).value(0)->text() == "2.30");
        g.choose(3, int(areas().indexOf("From Cu 2p"))), g.wait();
        CHECK(g.combos()[3]->currentText() == "From Cu 2p" && areas().count("From Cu 2p") == 1);
        CHECK(std::abs((g.number(1, 5) + g.number(2, 5)) / cu - 1) < 0.1 && std::abs(g.number(0, 5) / al - 1) < 0.2 && g.cell(1, 8).contains("state: see Cu 2p") && g.table->item(1, 9)->toolTip().contains("split between the states is fitted here"));
        if (!shot.isEmpty()) g.w.grab().save(shot);
        g.whole(__LINE__);
        CHECK(g.page->saveTo(path, &why));
        FitWindow h({path});
        h.wait(), h.select(1);
        CHECK(h.combos()[3]->currentText() == "From Cu 2p" && h.cell(0, 5) == g.cell(0, 5));
    }
    if (part("tails")) {   // shapes with a tail; tooltips
        FitWindow g({demo("overlap")});
        g.wait(), g.tab("O 1s");
        const QString area = g.cell(0, 5);
        for (const char *s : {"GL tail", "Voigt tail", "GL sum", "Voigt", "GL"}) {
            pickIn(g, 0, 2, s);
            CHECK(g.cell(0, 9) == s && std::abs(g.number(0, 5) / QString(area).section(' ', 0, 0).remove(',').toDouble() - 1) < 0.15 && !g.said().contains("No result"));
            CHECK(!g.table->cellWidget(0, 2)->toolTip().isEmpty());
            g.whole(__LINE__);
        }
        CHECK(g.table->cellWidget(0, 2)->toolTip() == "Gaussian-Lorentzian product");
    }
    if (part("rule")) {   // above every known Al compound: not counted, unless the user says so
        FitWindow g({demo("overlap")});
        g.wait();
        g.press<QPushButton>("Add peak");
        emit g.page->findChild<Plot *>()->clicked(QPointF(83.5, 0)), g.wait();
        int r = -1;
        for (int i = 0; i + 1 < g.table->rowCount(); ++i) if (g.number(i, 3) > 79) r = i;
        CHECK(r >= 0);
        if (r >= 0) {
            CHECK(g.cell(r, 1) == "not counted");
            pickIn(g, r, 1, "Al 2p");
            r = -1;
            for (const int i : {0, 1, 2, 3}) if (g.number(i, 3) > 79) r = i;
            CHECK(g.cell(r, 1) == "Al 2p");
            g.select(0), g.choose(1, 1), g.wait();   // another edit
            CHECK(g.cell(r, 1) == "Al 2p" && g.page->saveTo(path, &why));
            FitWindow h({path});
            h.wait();
            CHECK(h.cell(r, 1) == "Al 2p");
        }
    }
    if (part("keep")) {   // lines that do not rest on the edited one are not fitted again; other sensitivity factors: at.% only
        QStringList e;
        const auto s = xps::loadSamples({demo("overlap")}, &e).value(0);
        SampleFit a = fitSample(s);
        const auto at = [&](const SampleFit &f, const char *n) { for (int i = 0; i < f.data.size(); ++i) if (f.data[i].name == QLatin1String(n)) return i; return 0; };
        const int al = at(a, "Al 2p"), o = at(a, "O 1s"), cu = at(a, "Cu 2p");
        QMap<QString, Model> m;
        for (int i = 0; i < a.data.size(); ++i) m[a.data[i].name] = modelFromJson(toJson(a.fits[i].fit.model), nullptr);
        a.alone[o].fit.chi2r = 123, a.alone[cu].fit.chi2r = 124;   // marked: a new fit would not have these
        m["Al 2p"].peaks[0].p[Fwhm].value = 1.8, m["Al 2p"].peaks[0].p[Fwhm].fixed = true;
        const SampleFit b = fitSample(s, m, true, QString(), nullptr, nullptr, {}, &a, {"Al 2p"});
        CHECK(b.fits[o].fit.chi2r == 123 && b.fits[cu].fit.chi2r == 124 && b.fits[al].fit.chi2r != a.fits[al].fit.chi2r);
        CHECK(b.fits[o].fit.at != a.fits[o].fit.at);   // the at.% are those of all lines together
        const SampleFit c = fitSample(s, m, true, QString(), nullptr, nullptr, {}, &a, {"Cu 2p"});
        CHECK(c.fits[o].fit.chi2r == 123 && c.fits[cu].fit.chi2r != 124 && c.fits[al].fit.chi2r != a.fits[al].fit.chi2r);   // Al 2p rests on Cu 2p
        FitWindow g({demo("overlap")});
        g.wait(), g.select(0), g.choose(1, 1), g.wait();
        const QStringList was{g.cell(0, 5), g.cell(1, 5), g.cell(0, 6), g.cell(0, 3)};
        const double old = xps::rsf()["O 1s"];
        xps::rsf()["O 1s"] = 3 * old;
        g.page->factorsChanged(), g.page->run(), g.wait();
        CHECK(g.cell(0, 5) == was[0] && g.cell(1, 5) == was[1] && g.cell(0, 3) == was[3] && g.number(0, 6) > 1.1 * QString(was[2]).section(' ', 0, 0).toDouble());
        xps::rsf()["O 1s"] = old;
    }
    if (part("other")) {   // two models: the one shown is edited, no longer undecided
        FitWindow g({demo("two models")});
        g.propose(), g.tab("F 1s"), g.by<QCheckBox>("Side by side")->click(), g.press<QRadioButton>("Also possible");
        const int rows = g.table->rowCount();
        g.select(0), g.choose(1, 1), g.wait();
        CHECK(g.table->rowCount() == rows && g.cell(0, 3).contains("fixed") && !g.by<QCheckBox>("Side by side") && !g.said().contains("Undecided"));
        g.whole(__LINE__);
        g.press<QPushButton>("Undo"), QApplication::processEvents();
        CHECK(g.by<QRadioButton>("Also possible")->isChecked() && g.table->rowCount() == rows);
        g.tab("C 1s"), g.select(0), g.choose(1, 1), g.wait(), g.tab("F 1s");   // another line edited: the choice made here stays
        CHECK(g.table->rowCount() == rows);
    }
    if (part("antimony")) {   // Sb 3d5/2 lies at the energy of lattice O: only its second peak tells them apart
        for (const bool cut : {true, false}) {   // O 1s that ends before the second peak of Sb 3d: lattice O is not the only name
            xps::Sample s;
            s.name = "Example antimony";
            xps::Region o, c;
            std::mt19937 g(17);   // counting noise, or every fit is perfect and says that the noise is estimated too high
            const auto fill = [&](xps::Region &r, const char *name, double from, double to, const QVector<std::array<double, 3>> &peaks) {
                r.name = name, r.step = 0.1, r.exposure = 1;
                for (double e = to; e > from; e -= 0.1) {
                    double y = 800;
                    for (const auto &p : peaks) y += p[2] * std::exp(-2.7726 * std::pow((e - p[0]) / p[1], 2));
                    r.be << e, r.spec << std::max(0.0, std::round(y + std::normal_distribution<double>(0, std::sqrt(y))(g)));
                }
            };
            fill(o, "O 1s", 524, cut ? 537 : 546, {{530.5, 1.4, 12000}, {539.84, 1.4, 8000}, {531.6, 1.6, 6000}}), fill(c, "C 1s", 280, 294, {{284.8, 1.3, 9000}});
            xps::Region m;
            fill(m, "Ti 2p", 450, 472, {{458.7, 1.2, 15000}, {464.4, 2.0, 4500}});   // 2p1/2: half the area, broader
            s.regions << o << c << m;
            QString why;
            const QString file = QDir::temp().filePath(cut ? "librexps-antimony-cut.json" : "librexps-antimony.json");
            CHECK(xps::fit::save(file, {xps::fit::fitSample(s)}, &why));
            FitWindow q({file});
            q.wait(), q.modes->setCurrentRow(2), QApplication::processEvents();
            QString all;
            for (auto *t : q.w.findChildren<QTableWidget *>()) if (t->isVisible()) for (int r = 0; r < t->rowCount(); ++r) for (int k = 0; k < t->columnCount(); ++k) if (t->item(r, k)) all += t->item(r, k)->text() + '\n';
            CHECK(all.contains("or Sb 3d") == cut && all.contains("measure O 1s up to 545 eV") == cut);
            if (cut && !(all.contains("or Sb 3d"))) std::printf("%s\n", qPrintable(all));
        }
    }
    if (part("names")) {   // same name in the plot and the table
        FitWindow g({demo("graphite")});
        g.propose();
        g.whole(__LINE__);
        CHECK(g.cell(1, 2) == QString::fromUtf8("C-O"));
        for (const auto &[c, tip] : {std::pair{1, "whose amount"}, {4, "maximum"}, {5, "Full width at half maximum"}, {6, "Above the background"}, {7, "all elements fitted"}, {8, "line named in the row"}}) CHECK(g.table->horizontalHeaderItem(c)->toolTip().contains(tip));
        g.select(0);
        int fwhm = 0;
        for (auto *l : g.page->left()->findChildren<QLabel *>()) fwhm += l->isVisible() && l->text() == "FWHM" && l->toolTip() == "Full width at half maximum";
        CHECK(fwhm == 1 && g.combos()[2]->toolTip().isEmpty());
        CHECK(!g.by<QRadioButton>("From the file")->toolTip().isEmpty() && !g.by<QPushButton>("Clear")->toolTip().isEmpty());
    }
    if (part("nofit")) {   // lines without a fit
        FitWindow g({demo("no fit")});
        g.propose();
        g.tab("F 1s");
        CHECK(!g.table->isVisible() && g.said().contains("No result") && g.said().contains("AMOUNTS") && g.said().contains("Not determined") && g.said().contains("F 1s: no area"));
        CHECK(g.page->findChild<Plot *>()->isVisible());   // the data are there to look at
        g.press<QPushButton>("Copy table");
        CHECK(QApplication::clipboard()->text().contains("F 1s\tF 1s: no area"));
        CHECK(g.page->saveTo(path, &why));
        FitWindow h({path});
        h.wait();
        CHECK(h.tabs->count() == 4);
        h.tab("F 1s");
        CHECK(!h.table->isVisible() && h.said().contains("No result"));
    }
    if (part("broken")) {   // files that are no fit
        QFile q(dir + "/broken.json");
        CHECK(q.open(QIODevice::WriteOnly) && q.write("{\"librexps_fit\": 1, \"samples\": []}") > 0);
        q.close();
        QTimer::singleShot(0, [] { if (auto *m = QApplication::activeModalWidget()) m->close(); });
        FitWindow g({dir + "/broken.json"});
        QApplication::processEvents();
        CHECK(!g.page->running() && !g.tabs->isVisible() && !g.by<QPushButton>("Save fit"));
        bool named = false;
        for (auto *l : g.w.findChildren<QLabel *>()) named |= l->text().contains("broken.json");
        CHECK(named);
    }
    std::printf("%s\n", bad ? "FAILED" : "ok");
    return bad != 0;
}

// driven from outside: every control has a command; every command once, wrong arguments, two clients, while a fit runs
static int driven(const QString &dir, const QString &cli) {
    qputenv("LIBREXPS_REMOTE", "librexps-test-" + QByteArray::number(QCoreApplication::applicationPid()));
    QTemporaryDir tmp;
    MainWindow w, second;
    w.resize(1536, 864), w.show();
    QString why;
    int bad = 0;
    const auto must = [&](bool good, const QString &what) { if (!good) ++bad, std::printf("FAILED %s\n", qPrintable(what)); };
    must(w.remote()->listen(&why), "listens: " + why);
    must(!second.remote()->listen(&why) && why.contains("opened first"), "the second window says that the first has the commands");
    {   // the socket's folder: a folder (not a link), this user's, nobody else may do anything in it
        const QString folder = QFileInfo(Remote::socketName()).absolutePath();
        struct stat st;
        must(folder.endsWith("librexps-" + QString::number(::getuid())) && ::lstat(QFile::encodeName(folder).constData(), &st) == 0 && S_ISDIR(st.st_mode) &&
             st.st_uid == ::getuid() && (st.st_mode & 077) == 0, "the socket is in a private folder of the user: " + Remote::socketName());
        const QByteArray name = qgetenv("LIBREXPS_REMOTE");
        QDir(tmp.path()).mkpath("open/sub"), QDir(tmp.path()).mkpath("private");
        QFile::setPermissions(tmp.filePath("open"), QFileDevice::ReadOwner | QFileDevice::WriteOwner | QFileDevice::ExeOwner | QFileDevice::ReadGroup | QFileDevice::ExeGroup | QFileDevice::ReadOther | QFileDevice::ExeOther);
        QFile::setPermissions(tmp.filePath("private"), QFileDevice::ReadOwner | QFileDevice::WriteOwner | QFileDevice::ExeOwner);
        must(QFile::link(tmp.filePath("open/sub"), tmp.filePath("private/link")) && QFileInfo(tmp.filePath("private/link")).isSymLink() &&
             QFileInfo(tmp.filePath("private/link")).canonicalFilePath() == QFileInfo(tmp.filePath("open/sub")).canonicalFilePath(), "the link private/link leads to open/sub");
        qputenv("LIBREXPS_REMOTE", QFile::encodeName(tmp.filePath("open/sock")));
        must(Remote::socketName().isEmpty(), "an existing folder others may read is refused");
        qputenv("LIBREXPS_REMOTE", QFile::encodeName(tmp.filePath("private/link/../sock")));   // checked as private/, it would be open/
        must(Remote::socketName().isEmpty(), "a link and .. out of the private folder are refused: " + Remote::socketName());
        qputenv("LIBREXPS_REMOTE", QFile::encodeName(tmp.filePath("private/sock")));
        must(Remote::socketName() == QFileInfo(tmp.filePath("private")).canonicalFilePath() + "/sock", "a private folder: the socket in it " + Remote::socketName());
        qputenv("LIBREXPS_REMOTE", name);
    }
    QSet<QString> used;
    const auto start = [&](const QStringList &a) { auto *p = new QProcess(&w); p->setWorkingDirectory(tmp.path()), p->start(cli, QStringList{"--remote"} + a); used << a[0]; return p; };
    const auto end = [&](QProcess *p) {
        QElapsedTimer t;
        t.start();
        while (p->state() != QProcess::NotRunning && t.elapsed() < 100000) QApplication::processEvents(QEventLoop::AllEvents, 20);
        const QJsonObject o = QJsonDocument::fromJson(p->readAllStandardOutput()).object();
        must(!o.isEmpty() && p->exitCode() == (o["ok"].toBool() ? 0 : 1), "an answer: " + p->arguments().join(' '));
        return o;
    };
    const auto say = [&](const QStringList &a, bool good = true) {
        const QJsonObject o = end(start(a));
        must(o["ok"].toBool() == good, a.join(' ') + " -> " + QString::fromUtf8(QJsonDocument(o).toJson(QJsonDocument::Compact)).left(400));
        if (!good) must(!o["error"].toString().isEmpty(), a.join(' ') + ": says why");
        return o;
    };
    const auto fitted = [&](const QStringList &a) { say(a); const QJsonObject o = say({"fit", "wait", "90"}); must(!o["busy"].toBool(), a.join(' ') + ": done"); return o; };
    for (const QStringList &a : {QStringList{"nonsense"}, {"table"}, {"answers"}, {"check"}, {"save", "x.txt"}, {"open"}, {"open", "missing.xlsx"}, {"peak", "add", "1"}, {"fit", "cancel"}, {"fit", "start"}, {"page", "x"}, {"sample", "x"}, {"copy"}, {"theme", "pink"}, {"points"}, {"details"}, {"factors", "estimate"}, {"factors", "file", "missing.csv"}, {"picture"}}) say(a, false);
    const auto all = say({"help"})["commands"].toArray();
    for (const auto &c : all) must(!c.toObject()["help"].toString().isEmpty() && c.toObject()["example"].toString().contains("--remote " + c.toObject()["command"].toString()), "help and example of " + c.toObject()["command"].toString());
    say({"open", dir + "/Example two models.json"});
    must(say({"state"})["samples"].toArray().size() == 1, "one sample open");
    must(!w.remote()->uncovered().size(), "all pages closed: " + w.remote()->uncovered().join(", "));
    say({"peak", "add", "285"}, false);
    FitPage::hold = true;   // the fit runs until everything "while busy" is checked, however fast the computer is
    say({"page", "Fit"});
    QProcess *a = start({"fit", "wait", "90"}), *b = start({"state"});   // two clients at once, while the fit runs
    must(end(b)["busy"].toBool(), "the second client is answered while the fit runs");
    for (const QStringList &c : {QStringList{"fit", "wait", "0"}, {"table"}, {"undo"}, {"background", "linear"}}) {
        const QJsonObject o = end(start(c));
        must(!o["ok"].toBool() && !o["error"].toString().isEmpty() && !o["choices"].toArray().isEmpty(), c.join(' ') + ": refused while a fit runs, with choices");
    }
    must(end(start({"state"}))["busy"].toBool(), "the fit still ran");
    {
        const QJsonObject q = end(start({"quit"}));
        must(!q["ok"].toBool() && q["choices"].toArray().contains(QJsonValue("quit --anyway")) && q["choices"].toArray().contains(QJsonValue("fit wait")), "quit while a fit runs asks first");
    }
    {   // one wait per connection (any case): a second one on the same connection is refused at once; the first goes with the connection
        QLocalSocket two;
        two.connectToServer(Remote::socketName());
        two.write("{\"cmd\":\"fit\",\"args\":[\"wait\",\"90\"]}\n{\"cmd\":\"FIT\",\"args\":[\"WAIT\",\"90\"]}\n"), two.flush();
        for (int i = 0; i < 200 && !two.canReadLine(); ++i) QApplication::processEvents(QEventLoop::AllEvents, 20), two.waitForReadyRead(5);
        const QByteArray got = two.readLine();
        must(got.contains("\"ok\":false") && got.contains("open already"), "a second wait of one connection is refused: " + QString::fromUtf8(got));
        two.abort();
        QApplication::processEvents();
    }
    FitPage::hold = false;
    must(!end(a)["busy"].toBool(), "waited to the end");
    {   // FIT WAIT when no fit runs: answered as fit wait
        QLocalSocket idle;
        idle.connectToServer(Remote::socketName());
        idle.write("{\"cmd\":\"FIT\",\"args\":[\"WAIT\"]}\n"), idle.flush();
        for (int i = 0; i < 200 && !idle.canReadLine(); ++i) QApplication::processEvents(QEventLoop::AllEvents, 20), idle.waitForReadyRead(5);
        const QByteArray got = idle.readLine();
        must(got.contains("\"ok\":true") && got.contains("\"busy\":false"), "FIT WAIT while no fit runs: " + QString::fromUtf8(got.left(200)));
    }
    const auto combos = w.remote()->uncovered();   // now with the boxes of the peak table
    must(combos.isEmpty(), "every control has a command: " + combos.join(", "));
    fitted({"model", "proposed"});   // the file opens with the fit saved in it
    QString line;
    for (const auto &t : say({"state"})["tabs"].toArray()) { say({"tab", t.toString()}); if (say({"model", "none"}, false)["choices"].toArray().contains(QJsonValue("other"))) { line = t.toString(); break; } }
    must(!line.isEmpty(), "a line with two models");
    if (!line.isEmpty()) must(say({"model", "other"})["model"] == "other", "the other model"), say({"model", "both", "off"}), say({"model", "both", "on"}), must(say({"model", "proposed"})["model"] == "proposed", "the proposed model");
    const auto table = say({"table"});
    must(!table["rows"].toArray().isEmpty() && table["units"].toArray().contains(QJsonValue("eV")), "rows with units");
    must(say({"answers"})["answers"].toArray().size() == 3, "three answers");
    const auto range = say({"state"})["range"].toArray();
    const double lo = range.at(0).toDouble(), hi = range.at(1).toDouble();
    say({"peak", "add", "5"}, false), say({"peak", "set", "9", "width", "1"}, false), say({"peak", "set", "1", "colour", "1"}, false), say({"peak", "set", "1", "width", "-1"}, false), say({"peak", "set", "1", "shape", "x"}, false), say({"range", "x", "1"}, false), say({"background", "x"}, false), say({"zoom", "1"}, false), say({"undo"}, false);
    say({"zoom", QString::number(lo + 1), QString::number(hi - 1)}), say({"zoom", "reset"});
    must(say({"peak", "select", "1"})["peak"].toInt() == 1, "the peak chosen");
    must(fitted({"peak", "set", "1", "width", "1.30"})["model"] == "edited", "edited");
    bool there = false;
    for (const auto &c : say({"table"})["rows"].toArray().at(0).toArray()) there = there || c.toString().startsWith("1.3");
    must(there, "the width fixed stands in the table");
    fitted({"peak", "set", "1", "width", "free"}), fitted({"undo"}), fitted({"peak", "add", QString::number((lo + hi) / 2)}), fitted({"peak", "remove", "1"}), fitted({"background", "linear"}), fitted({"range", QString::number(lo + 0.5), QString::number(hi)}), fitted({"range", "reset"});
    for (const char *what : {"shape", "line"}) {   // another entry of the list in the table
        const auto names = say({"peak", "set", "1", what, "none"}, false)["choices"].toArray();
        bool done = names.size() < 2;
        for (const auto &n : names) if (!done && end(start({"peak", "set", "1", what, n.toString()}))["ok"].toBool()) done = true, say({"fit", "wait", "90"});
        must(done, QString("peak set 1 ") + what);
    }
    fitted({"peak", "move", "1", QString::number((lo + hi) / 2 + 0.3)}), fitted({"peak", "set", "1", "area", "fixed"});
    QFile csv(tmp.filePath("own.csv"));
    must(csv.open(QIODevice::WriteOnly) && csv.write("line,rsf\nC 1s,0.3\n") > 0, "a file of factors"), csv.close();
    must(say({"factors", "file", "own.csv"})["factors"].toObject()["C 1s"].toDouble() == 0.3, "factors from a file"), say({"fit", "wait", "90"}), say({"factors", "instrument"}), say({"fit", "wait", "90"});
    say({"fit", "start"}), say({"fit", "cancel"});
    say({"save", "f.json"}), must(say({"save", "f.json"}, false)["choices"].toArray().size() == 1, "an existing file is a question"), say({"save", "f.json", "--replace"}), say({"export", "t.txt"}), say({"copy", "table"}), say({"picture", "w.png"});
    must(!QImage(tmp.filePath("w.png")).isNull() && QFileInfo(tmp.filePath("t.txt")).size() > 50, "files written where the client stands");
    say({"export", "t.txt"}, false), say({"export", "t.txt", "--replace"});
    {   // a file replaced keeps its mode (a private one stays private); a new one gets the usual mode (0666 less the umask); never through a link
        struct stat st;
        const mode_t mask = ::umask(0);
        ::umask(mask);
        must(::stat(QFile::encodeName(tmp.filePath("f.json")).constData(), &st) == 0 && (st.st_mode & 07777) == (0666 & ~mask), "a new file: the usual mode");
        ::chmod(QFile::encodeName(tmp.filePath("f.json")).constData(), 0600);
        say({"save", "f.json", "--replace"});
        must(::stat(QFile::encodeName(tmp.filePath("f.json")).constData(), &st) == 0 && (st.st_mode & 07777) == 0600, "a private file replaced stays private");
        const QByteArray sentinel("sentinel bytes: never written through a link\n");   // unlike any table, so a write through the link shows
        QFile target(tmp.filePath("target.txt"));
        must(target.open(QIODevice::WriteOnly) && target.write(sentinel) == sentinel.size(), "the link's target"), target.close();
        must(QFile::link(tmp.filePath("target.txt"), tmp.filePath("link.txt")) && QFileInfo(tmp.filePath("link.txt")).isSymLink() &&
             QFileInfo(tmp.filePath("link.txt")).canonicalFilePath() == QFileInfo(tmp.filePath("target.txt")).canonicalFilePath(), "the link link.txt leads to target.txt");
        const QString why = say({"export", "link.txt", "--replace"}, false)["error"].toString();
        must(why.startsWith("This is a link to another file"), "a link is refused as a link: " + why);
        must(target.open(QIODevice::ReadOnly) && target.readAll() == sentinel, "the target of the link is untouched"), target.close();
        must(QFileInfo(tmp.filePath("link.txt")).isSymLink() && QFileInfo(tmp.filePath("link.txt")).canonicalFilePath() == QFileInfo(tmp.filePath("target.txt")).canonicalFilePath(),
             "the link is still the link to target.txt");
    }
    for (const char *p : {"Species", "Compare samples", "Quantify", "Estimate sensitivity factors", "Check fits"}) say({"page", p}), say({"answers"});
    must(say({"species-file", QStringLiteral(SPECIES_TEST)})["species_file"].toString().endsWith("species_test.json"), "own species from a file");
    say({"species-file", "missing.json"}, false);
    must(say({"species-file"})["species_file"].toString().endsWith("species_test.json"), "a file that cannot be read changes nothing");
    must(say({"species-file", "none"})["species_file"].toString().startsWith("none"), "built-in species only");
    say({"details"}), say({"help", "page"});   // the windows of details and help: their controls have commands too; close closes them
    must(say({"state"})["windows"].toArray().size() == 2, "two windows open");
    must(w.remote()->uncovered().isEmpty(), "with details and help open: " + w.remote()->uncovered().join(", "));
    say({"close"}), must(!say({"state"}).contains("windows"), "closed"), say({"close"}, false);
    say({"check"}), say({"save", "r.txt"}), say({"copy", "report"}), say({"factors"}), say({"factors", "instrument"}), say({"details"}), say({"help", "species"}), say({"theme", "light"}), say({"theme", "dark"}), say({"points", "on"}), say({"points", "off"}), say({"sample", say({"state"})["sample"].toString()});
    QLocalSocket raw;   // what is no command does not disturb the window
    raw.connectToServer(Remote::socketName()), raw.write("no json\n"), raw.flush();
    for (int i = 0; i < 100 && !raw.canReadLine(); ++i) QApplication::processEvents(QEventLoop::AllEvents, 20), raw.waitForReadyRead(10);
    must(raw.readLine().contains("\"ok\":false"), "no JSON is refused");
    {   // a dialog that is open: nothing is changed under it
        QDialog d(&w);
        d.setModal(true), d.show();
        must(say({"clear"}, false)["error"].toString().contains("dialog"), "nothing under a dialog"), must(!say({"state"})["files"].toArray().isEmpty(), "state under a dialog");
    }
    QLocalSocket flood;   // no end of the line
    flood.connectToServer(Remote::socketName());
    flood.write(QByteArray((1 << 20) + 5000, 'x')), flood.flush();
    for (int i = 0; i < 200 && !flood.canReadLine(); ++i) QApplication::processEvents(QEventLoop::AllEvents, 20), flood.waitForBytesWritten(1), flood.waitForReadyRead(5);
    must(flood.readAll().contains("too long"), "a command without an end is refused");
    {   // the 10 s for a whole command run on over parts of it: a sender of a byte now and then is dropped all the same
        QLocalSocket slow;
        slow.connectToServer(Remote::socketName());
        QElapsedTimer t;
        t.start();
        bool at9 = false;
        for (qint64 next = 0; slow.state() == QLocalSocket::ConnectedState && t.elapsed() < 15000;) {
            if (t.elapsed() >= next) slow.write(next ? " " : "{\"cmd\":"), slow.flush(), next += 2000;
            QApplication::processEvents(QEventLoop::AllEvents, 20);
            if (t.elapsed() >= 9700 && t.elapsed() < 9950) at9 = at9 || slow.state() == QLocalSocket::ConnectedState;
        }
        must(at9 && slow.state() != QLocalSocket::ConnectedState && t.elapsed() < 12000, QString("a command in parts is dropped after 10 s (%1 ms)").arg(t.elapsed()));
    }
    {   // the window held up past a connection's 10 s: a command that arrives then is dropped, not carried out, whichever of
        // its readyRead and the overdue timer the event loop handles first
        QLocalSocket held;
        held.connectToServer(Remote::socketName());
        held.write("{\"cmd\":\"state\"}\n"), held.flush();
        for (int i = 0; i < 200 && !held.canReadLine(); ++i) QApplication::processEvents(QEventLoop::AllEvents, 20), held.waitForReadyRead(5);
        must(held.readLine().contains("\"ok\":true"), "a first command in time");   // answered: the connection's 10 s start again
        QThread::msleep(10200);   // the window does nothing meanwhile
        held.write("{\"cmd\":\"state\"}\n"), held.flush();
        QElapsedTimer ht;
        ht.start();
        while (held.state() == QLocalSocket::ConnectedState && ht.elapsed() < 3000) QApplication::processEvents(QEventLoop::AllEvents, 20), held.waitForReadyRead(5);
        must(!held.canReadLine() && held.state() != QLocalSocket::ConnectedState, "a command after the 10 s is dropped, not answered");
    }
    must(say({"clear"})["files"].toArray().isEmpty(), "cleared");
    const auto run = [&](const QString &cmd, const QStringList &a = {}) { used << cmd; return w.remote()->handle({{"cmd", cmd}, {"args", QJsonArray::fromStringList(a)}, {"cwd", tmp.path()}}); };
    must(run("quit")["closing"].toBool(), "quit closes");
    must(run("page", {"Fit"})["error"].toString() == "closing" && run("state")["closing"].toBool() && run("help", {"quit"})["ok"].toBool(), "closing: only state and help");
    {
        QElapsedTimer t;
        t.start();
        while (w.isVisible() && t.elapsed() < 3000) QApplication::processEvents(QEventLoop::AllEvents, 20);
        must(!w.isVisible(), "quit closes the window");
    }
    {
        const QByteArray name = qgetenv("LIBREXPS_REMOTE");
        qputenv("LIBREXPS_REMOTE", "librexps-test-nobody");
        QProcess p;
        p.start(cli, {"--remote", "state"}), p.waitForFinished(10000);
        must(p.exitCode() == 2, "no window: exit code 2");
        qputenv("LIBREXPS_REMOTE", name);
    }
    for (const auto &c : all) must(used.contains(c.toObject()["command"].toString()), "tested: " + c.toObject()["command"].toString());
    std::printf("remote: %d commands, %d failed\n", int(all.size()), bad);
    return bad ? 1 : 0;
}

int main(int argc, char **argv) {
#ifdef __linux__
    const rlimit most{rlim_t(8) << 30, rlim_t(8) << 30};   // a loop without an end fails here and does not fill the computer's memory
    setrlimit(RLIMIT_AS, &most);
#endif
    QApplication app(argc, argv);
    QApplication::setOrganizationName(QStringLiteral("LibreXPS-test"));
    if (app.arguments().size() > 2) Theme::apply(&app, Theme::saved("LIBREXPS_THEME"));
    if (app.arguments().value(1) == QLatin1String("shots")) return shots(app.arguments().value(2), app.arguments().value(3), app.arguments().value(4), app.arguments().value(5));
    if (app.arguments().value(1) == QLatin1String("remote")) return driven(QFileInfo(app.arguments().value(2)).absoluteFilePath(), app.arguments().value(3));
    if (app.arguments().value(1) == QLatin1String("fit")) return fitPage(app.arguments().value(2), app.arguments().value(3), app.arguments().value(4));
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
    CHECK(doublets.contains("Doublets that are off") && doublets.contains("1.50") && doublets.contains("0.87"));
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
    for (int m = 0; m < 6; ++m) w.findChild<QListWidget *>()->setCurrentRow(m), QApplication::processEvents(), w.grab();
    w.findChild<QListWidget *>()->setCurrentRow(0);
    auto *tabs = w.findChild<QTabBar *>("lineTabs");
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
    CHECK(w3.findChild<QTabBar *>("lineTabs")->count() == 3);
    w3.openFiles({dir + "/clean.xlsx"});   // the next opening: its own list
    CHECK(unread && !unread->isVisible());
    // the answers table: the narrow columns narrow, the sentence wide
    CHECK(page.contains("width='90'") && page.contains("width='130'") && !page.contains("width='1%'"));
    std::printf("%s\n", bad ? "FAILED" : "ok");
    return bad != 0;
}
