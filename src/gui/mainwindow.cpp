#include "gui/mainwindow.h"
#include "app/plot.h"
#include "app/theme.h"
#include "gui/marks.h"
#include "core/checks.h"
#include "core/load.h"
#include "core/summary.h"

#include <QApplication>
#include <QClipboard>
#include <QDialog>
#include <QDir>
#include <QFile>
#include <QScrollBar>
#include <QSaveFile>
#include <QStackedWidget>
#include <QTextStream>
#include <QComboBox>
#include <QDragEnterEvent>
#include <QFileDialog>
#include <QHBoxLayout>
#include <QHeaderView>
#include <QLabel>
#include <QListWidget>
#include <QMenuBar>
#include <QMap>
#include <QMessageBox>
#include "gui/fitpage.h"
#include "gui/remote.h"
#include <QMimeData>
#include <QPushButton>
#include <QSettings>
#include <QScrollArea>
#include <QStyledItemDelegate>
#include <QTextDocument>
#include <QTimer>
#include <QToolButton>
#include <QPainter>
#include <QRegularExpression>
#include <QUrl>
#include <QStatusBar>
#include <QTabBar>
#include <QTableWidget>
#include <QTextBrowser>
#include <QVBoxLayout>

namespace {
QLabel *section(const QString &t, QWidget *p) {
    auto *l = new QLabel(t.toUpper(), p);
    l->setProperty("role", "section");
    return l;
}
// a table as tall as its rows (it scrolls only when the window is too low for them)
class RowTable : public QTableWidget {
public:
    using QTableWidget::QTableWidget;
    QSize sizeHint() const override {
        const int all = horizontalHeader()->sizeHint().height() + (rowCount() ? verticalHeader()->length() : 0) + 6 + (horizontalScrollBar()->maximum() > 0 ? 12 : 0);
        return {400, cap && all > cap ? wholeRows(cap) : all};
    }
    QSize minimumSizeHint() const override { return {200, std::min(sizeHint().height(), cap ? wholeRows(110) : 110)}; }
    int cap = 0;   // greatest height; a table with more rows ends below a whole row and scrolls by whole rows

private:
    int wholeRows(int most) const {   // the height of as many whole rows as fit, one at least
        int h = horizontalHeader()->sizeHint().height() + 2 * frameWidth();
        for (int i = 0; i < rowCount() && (i == 0 || h + rowHeight(i) <= most); ++i) h += rowHeight(i);
        return h;
    }

protected:
    void resizeEvent(QResizeEvent *e) override {   // narrower columns wrap onto more lines
        QTableWidget::resizeEvent(e);
        QMetaObject::invokeMethod(this, [this] { updateGeometry(); }, Qt::QueuedConnection);
    }
};
class WrapDelegate : public QStyledItemDelegate {   // rows high enough for wrapped text (the stylesheet's padding is not counted by Qt)
public:
    WrapDelegate(QTableWidget *t) : QStyledItemDelegate(t), t_(t) {}
    QSize sizeHint(const QStyleOptionViewItem &o, const QModelIndex &i) const override {
        const QSize q = QStyledItemDelegate::sizeHint(o, i);
        const int w = std::max(40, t_->columnWidth(i.column()) - 26);
        if (t_->horizontalHeader()->sectionResizeMode(i.column()) == QHeaderView::ResizeToContents) return q;
        return {q.width(), std::max(q.height(), t_->fontMetrics().boundingRect(QRect(0, 0, w, 9999), Qt::TextWordWrap, i.data().toString()).height() + 12)};
    }
private:
    QTableWidget *t_;
};
void plainTable(QTableWidget *t) {
    t->setItemDelegate(new WrapDelegate(t));
    t->verticalHeader()->hide();
    t->verticalHeader()->setMinimumSectionSize(34);
    t->verticalHeader()->setSectionResizeMode(QHeaderView::ResizeToContents);
    t->setEditTriggers(QAbstractItemView::NoEditTriggers);
    t->setSelectionMode(QAbstractItemView::NoSelection);
    t->setFocusPolicy(Qt::NoFocus);
    t->setShowGrid(false);
    t->setStyleSheet(QStringLiteral("QTableWidget::item { padding: 0 8px; } QHeaderView { background: transparent; } QHeaderView::section { background: transparent; padding: 6px 11px; }"));
    t->setWordWrap(true);
    t->setSizePolicy(QSizePolicy::Expanding, QSizePolicy::Maximum);
    QObject::connect(t->horizontalHeader(), &QHeaderView::sectionResized, t, [t] { t->resizeRowsToContents(), t->updateGeometry(); }, Qt::QueuedConnection);
}
QIcon dotIcon(const QColor &c) {
    QPixmap p(40, 40);
    p.fill(Qt::transparent);
    QPainter g(&p);
    g.setRenderHint(QPainter::Antialiasing);
    g.setPen(Qt::NoPen);
    g.setBrush(c);
    g.drawEllipse(QRectF(9, 9, 22, 22));
    return QIcon(p);
}
constexpr int AnchorRole = Qt::UserRole + 1;   // the place in Details a cell opens
enum Mode { CheckFits, FitPeaks, Species, Compare, Quantify, Estimate };
QString findingsHtml(const QVector<xps::Finding> &fs) {   // across the samples: what is different, and what to do
    const Theme &t = Theme::current();
    QString h;
    for (const auto &f : fs)
        h += QStringLiteral("<p style='margin:0 0 8px 0'><b>%1:</b> %2<br><span style='color:%3'>What to do:</span> %4%5</p>")
                 .arg(f.where.toHtmlEscaped(), f.what.toHtmlEscaped().replace(QLatin1Char('\n'), QStringLiteral("<br>")), t.accent.name(), f.todo.toHtmlEscaped(),
                      f.topic.isEmpty() ? QString() : QStringLiteral(" <a href='help:%1' style='color:%2'>More</a>").arg(f.topic, t.accent.name()));
    return h;
}
QString muted(const QString &t) { return QStringLiteral("<span style='color:%1'>%2</span>").arg(Theme::current().muted.name(), t); }
}  // namespace

MainWindow::MainWindow() {
    setWindowTitle(QStringLiteral("LibreXPS · XPS fits (analysis only)"));
    setAcceptDrops(true);
    setMinimumSize(1100, 640);   // the words beside a peak keep a readable width
    auto *root = new QWidget(this);
    auto *rl = new QVBoxLayout(root);
    rl->setContentsMargins(0, 0, 0, 0);
    rl->setSpacing(0);
    // header: the program and what it is
    auto *bar = new QFrame(root);
    bar->setObjectName(QStringLiteral("header"));
    auto *hl = new QHBoxLayout(bar);
    hl->setContentsMargins(16, 8, 16, 8);
    auto *brand = new QLabel(QStringLiteral("LibreXPS"), bar);
    brand->setProperty("role", "brand");
    hl->addWidget(brand);
    hl->addStretch(1);
    rl->addWidget(bar);

    auto *body = new QHBoxLayout;
    body->setContentsMargins(0, 0, 0, 0);
    body->setSpacing(0);
    rl->addLayout(body, 1);
    // left: modes
    auto *left = new QFrame(root);
    left->setObjectName(QStringLiteral("sidePanel"));
    left->setFixedWidth(220);
    auto *lv = new QVBoxLayout(left);
    lv->setContentsMargins(12, 12, 12, 12);
    lv->addWidget(section(QStringLiteral("Mode"), left));
    modes_ = new QListWidget(left);
    modes_->addItems({QStringLiteral("Check fits"), QStringLiteral("Fit"), QStringLiteral("Species"), QStringLiteral("Compare samples"), QStringLiteral("Quantify"), QStringLiteral("Estimate sensitivity factors")});
    modes_->setCurrentRow(0);
    lv->addWidget(modes_);
    modes_->setFrameShape(QFrame::NoFrame);
    modes_->setStyleSheet(QStringLiteral("QListWidget { background: transparent; border: 0; border-radius: 0; font-size: 14px; } QListWidget::item { min-height: 26px; padding: 0 4px; }"));
    modes_->setFixedHeight(6 * 26 + 6);
    factors_ = new QWidget(left);   // Quantify and Estimate only: the factors in use
    auto *fv = new QVBoxLayout(factors_);
    fv->setContentsMargins(0, 14, 0, 0);
    fv->addWidget(section(QStringLiteral("Sensitivity factors"), factors_));
    rsfSource_ = new QComboBox(factors_);
    rsfSource_->addItems({QStringLiteral("This spectrometer's"), QStringLiteral("From file…"), QStringLiteral("From these files")});
    rsfSource_->setItemData(0, QStringLiteral("The instrument's factors for its Kratos AXIS"), Qt::ToolTipRole);
    rsfSource_->setItemData(2, QStringLiteral("Estimated from these files and their table"), Qt::ToolTipRole);
    fv->addWidget(rsfSource_);
    lv->addWidget(factors_);
    fit_ = new FitPage(root);
    lv->addWidget(fit_->left());
    lv->addStretch(1);
    body->addWidget(left);
    // centre: region tabs, plot, components, findings
    auto *centre = new QWidget(root);
    auto *cv = new QVBoxLayout(centre);
    cv->setContentsMargins(10, 10, 10, 10);
    tabs_ = new QTabBar(centre);
    tabs_->setObjectName(QStringLiteral("lineTabs"));
    tabs_->setExpanding(false);
    tabs_->setDrawBase(false);
    plot_ = new Plot(centre);
    plot_->setReverseX(true);
    plot_->setLabels(QString(), QStringLiteral("Intensity (cps)"));
    plot_->setPlaceholder(QStringLiteral("Open fit files (xlsx or text exports) and the summary table."));
    resid_ = new Plot(centre);   // residual in units of the counting noise, under the spectrum
    resid_->setReverseX(true);
    resid_->setInteractionEnabled(false);
    resid_->setLabels(QStringLiteral("Binding energy (eV)"), QStringLiteral("Residual (σ)"));
    resid_->setYBand(true, -2, 2, QStringLiteral("±2σ of the counting noise"));
    resid_->setMinYSpan(8);
    resid_->setMinimumHeight(150);
    plot_->setFixedLeftMargin(96);
    resid_->setFixedLeftMargin(96);
    resid_->setMaximumHeight(150);
    auto *plots = new QWidget(centre);
    auto *pl = new QVBoxLayout(plots);
    pl->setContentsMargins(0, 0, 0, 0);
    pl->setSpacing(0);
    pl->addWidget(plot_, 1);
    pl->addWidget(resid_);
    lineNote_ = new QLabel(centre);   // what the line as a whole suffers from
    lineNote_->setWordWrap(true);
    lineNote_->setTextInteractionFlags(Qt::LinksAccessibleByMouse);
    lineNote_->setContentsMargins(4, 8, 4, 4);
    auto *rows = new RowTable(0, 5, centre);
    rows->cap = 320;   // many components: the list scrolls, the plot keeps its size
    table_ = rows;
    table_->setVerticalScrollMode(QAbstractItemView::ScrollPerItem);
    plainTable(table_);
    stack_ = new QStackedWidget(centre);
    auto *regionPage = new QWidget(stack_);
    auto *rp = new QVBoxLayout(regionPage);
    rp->setContentsMargins(0, 0, 0, 0);
    rp->addWidget(tabs_);
    rp->addWidget(plots, 1);
    rp->addWidget(lineNote_);
    rp->addWidget(table_);
    stack_->addWidget(regionPage);
    auto *gridPage = new QWidget(stack_);
    auto *gp = new QVBoxLayout(gridPage);
    gp->setContentsMargins(0, 0, 0, 0);
    grid_ = new RowTable(0, 0, gridPage);
    plainTable(grid_);
    gridNote_ = new QTextBrowser(gridPage);
    gridNote_->setFrameShape(QFrame::NoFrame);
    gridNote_->viewport()->setAutoFillBackground(false);
    gridNote_->setStyleSheet(QStringLiteral("background: transparent"));
    saveRsf_ = new QPushButton(QStringLiteral("Save factors…"), gridPage);
    copyTable_ = new QPushButton(QStringLiteral("Copy table"), gridPage);
    copyTable_->setToolTip(QStringLiteral("The table with its marks in words, to paste into a document or a spreadsheet"));
    auto *gr = new QHBoxLayout;
    gr->addWidget(copyTable_);
    gr->addWidget(saveRsf_);
    gr->addStretch(1);
    gp->addWidget(grid_);
    gp->addSpacing(8);
    gp->addLayout(gr);
    gp->addWidget(gridNote_, 1);
    stack_->addWidget(gridPage);
    stack_->addWidget(fit_);
    cv->addWidget(stack_, 1);
    body->addWidget(centre, 1);
    // right: sample, then the run controls, then the summary
    auto *right = new QFrame(root);
    right->setObjectName(QStringLiteral("sidePanel"));
    right->setFixedWidth(320);
    auto *rv = new QVBoxLayout(right);
    rv->setContentsMargins(16, 14, 16, 14);
    rv->setSpacing(6);
    rv->addWidget(section(QStringLiteral("Sample"), right));
    sample_ = new QComboBox(right);
    sample_->setEnabled(false);
    rv->addWidget(sample_);
    auto *row = new QHBoxLayout;
    row->setSpacing(6);
    const QString small = QStringLiteral("min-height: 28px; max-height: 28px; padding: 0 9px; font-size: 13px; font-weight: 600; border-radius: 7px");
    open_ = new QPushButton(QStringLiteral("Open files…"), right);
    open_->setProperty("primary", true);
    clear_ = new QPushButton(QStringLiteral("Clear"), right);
    clear_->setToolTip(QStringLiteral("Close all samples. Files are not changed"));
    again_ = new QPushButton(QStringLiteral("Check again"), right);
    for (QPushButton *b : {open_, clear_, again_}) b->setStyleSheet(small), row->addWidget(b);
    row->addStretch(1);
    rv->addLayout(row);
    // the two answers, one thing to do, what was checked
    answers_ = new QWidget(right);
    auto *av = new QVBoxLayout(answers_);
    av->setContentsMargins(0, 14, 0, 0);
    av->setSpacing(14);
    for (int k = 0; k < 2; ++k) {
        auto *box = new QFrame(answers_);
        box->setObjectName(QStringLiteral("answer"));
        auto *bv = new QVBoxLayout(box);
        bv->setContentsMargins(11, 0, 0, 0);
        bv->setSpacing(3);
        auto *head = new QLabel(k ? QStringLiteral("SPECIES") : QStringLiteral("AMOUNTS (at.%)"), box);
        head->setProperty("role", "section");
        bv->addWidget(head);
        answerWord_[k] = new QLabel(box);
        answerWord_[k]->setWordWrap(true);   // "Can be named with the alternatives given" is longer than the panel
        answerText_[k] = new QLabel(box);
        answerText_[k]->setWordWrap(true);
        answerText_[k]->setStyleSheet(QStringLiteral("font-size: 14px"));
        bv->addWidget(answerWord_[k]);
        bv->addWidget(answerText_[k]);
        answerTodo_[k] = new QLabel(box);   // what repairs this answer
        answerTodo_[k]->setWordWrap(true);
        bv->addWidget(answerTodo_[k]);
        answerBox_[k] = box;
        av->addWidget(box);
    }
    checked_ = new QLabel(answers_);
    checked_->setWordWrap(true);
    checked_->setStyleSheet(QStringLiteral("font-size: 13px"));
    av->addWidget(checked_);
    rv->addWidget(answers_);
    rv->addWidget(fit_->right());
    unread_ = new QLabel(right);
    unread_->setWordWrap(true);
    unread_->setTextFormat(Qt::RichText);
    unread_->setStyleSheet(QStringLiteral("font-size: 13px"));
    unread_->setContentsMargins(0, 14, 0, 0);
    unread_->hide();
    connect(unread_, &QLabel::linkActivated, this, [this] { allNotOpened_ = !allNotOpened_; showNotOpened(); });
    rv->addWidget(unread_);
    rv->addStretch(1);
    auto *scroll = new QScrollArea(root);   // scrolls only in a window lower than the text
    scroll->setWidgetResizable(true);
    scroll->setHorizontalScrollBarPolicy(Qt::ScrollBarAlwaysOff);
    scroll->setFixedWidth(320);
    scroll->setWidget(right);
    right->setFixedWidth(QWIDGETSIZE_MAX);
    right->setMinimumWidth(0);
    right->setMaximumWidth(320);
    body->addWidget(scroll);
    setCentralWidget(root);
    status_ = new QLabel(QStringLiteral("No files open"), this);
    statusBar()->addWidget(status_, 1);

    auto *file = menuBar()->addMenu(QStringLiteral("&File"));
    file->addAction(QStringLiteral("Open files…"), QKeySequence::Open, this, [this] { open_->click(); });
    file->addAction(QStringLiteral("Open folder…"), this, [this] {
        const QString d = QFileDialog::getExistingDirectory(this, QStringLiteral("Open folder"), QSettings().value("dir").toString());
        if (!d.isEmpty()) openFiles({d});
    });
    file->addSeparator();
    save_ = file->addAction(QStringLiteral("Save report…"), QKeySequence::Save, this, &MainWindow::saveReport);
    copy_ = file->addAction(QStringLiteral("Copy report"), QKeySequence(QStringLiteral("Ctrl+Shift+C")), this, [this] {
        QStringList t;
        for (const auto &a : assessed_) t << xps::answersText(a);
        QApplication::clipboard()->setText(t.join(QLatin1Char('\n')));
    });
    file->addSeparator();
    file->addAction(QStringLiteral("Quit"), QKeySequence::Quit, this, &QWidget::close);
    Theme::addAppearanceMenu(menuBar(), this);
    for (QAction *a : menuBar()->actions()) if (a->menu() && a->text().remove(QLatin1Char('&')) == QLatin1String("Settings")) {
        a->menu()->addSeparator();
        QAction *more = a->menu()->addAction(QStringLiteral("Add species file…"), this, [this] {
            const QString f = QFileDialog::getOpenFileName(this, QStringLiteral("Add species file"), QSettings().value("dir").toString(), QStringLiteral("Species file (*.json)"));
            if (!f.isEmpty()) useSpecies(f);
        });
        noSpecies_ = a->menu()->addAction(QStringLiteral("Remove species file"), this, [this] { useSpecies(QString()); });
        noSpecies_->setEnabled(false);
        for (QAction *x : {more, noSpecies_}) x->setProperty("commands", "species-file");
    }
    auto *help = menuBar()->addMenu(QStringLiteral("&Help"));
    help->addAction(QStringLiteral("What the marks mean"), this, [this] { showHelp(QString()); });
    help->addAction(QStringLiteral("How species are assigned"), this, [this] { showHelp(QStringLiteral("species")); });
    help->addAction(QStringLiteral("About LibreXPS"), this, &MainWindow::about);

    connect(open_, &QPushButton::clicked, this, [this] {
        const QStringList f = QFileDialog::getOpenFileNames(this, QStringLiteral("Open fit files"), QSettings().value("dir").toString(),
                                                            QStringLiteral("XPS fit exports (*.xlsx *);;All files (*)"));
        if (!f.isEmpty()) openFiles(f);
    });
    connect(clear_, &QPushButton::clicked, this, &MainWindow::clearAll);
    connect(again_, &QPushButton::clicked, this, [this] { if (modes_->currentRow() == FitPeaks) fit_->run(); else fit_->forget(), check(); });
    connect(sample_, &QComboBox::currentIndexChanged, this, [this] { if (modes_->currentRow() == FitPeaks) QTimer::singleShot(0, this, &MainWindow::showMode); });
    connect(fit_, &FitPage::changed, this, [this] {
        const bool on = fit_->running();
        rsfSource_->setEnabled(!on), again_->setEnabled(!on && !paths_.isEmpty());
        if (modes_->currentRow() == FitPeaks) status_->setText(on ? QStringLiteral("Fitting the peaks") : QStringLiteral("%1 sample%2").arg(samples_.size()).arg(samples_.size() == 1 ? QString() : QStringLiteral("s")));
    });
    connect(sample_, &QComboBox::currentIndexChanged, this, &MainWindow::showSample);
    connect(tabs_, &QTabBar::currentChanged, this, &MainWindow::showRegion);
    connect(modes_, &QListWidget::currentRowChanged, this, &MainWindow::showMode);
    connect(rsfSource_, &QComboBox::activated, this, &MainWindow::setRsfSource);
    gridNote_->setOpenLinks(false);
    auto link = [this](const QString &u) {   // details:PLACE, help:TOPIC
        if (u.startsWith(QLatin1String("help:"))) showHelp(u.mid(5));
        else if (u.startsWith(QLatin1String("details:"))) showDetails(QUrl::fromPercentEncoding(u.mid(8).toUtf8()));
    };
    connect(gridNote_, &QTextBrowser::anchorClicked, this, [link](const QUrl &u) { link(u.toString()); });
    connect(checked_, &QLabel::linkActivated, this, link);
    connect(lineNote_, &QLabel::linkActivated, this, link);
    for (QTableWidget *t : {table_, grid_})   // a mark opens its explanation
        connect(t, &QTableWidget::cellClicked, this, [this, t](int i, int j) {
            const auto *it = t->item(i, j);
            if (it && !it->data(AnchorRole).toString().isEmpty()) showDetails(it->data(AnchorRole).toString());
        });
    connect(plot_, &Plot::noteClicked, this, &MainWindow::showDetails);
    connect(copyTable_, &QPushButton::clicked, this, [this] {
        const int k = sample_->currentIndex();
        if (k >= 0 && k < assessed_.size()) QApplication::clipboard()->setText(xps::amountsTable(assessed_[k])), status_->setText(QStringLiteral("Table copied, with its marks in words"));
    });
    connect(plot_, &Plot::xRangeChanged, resid_, &Plot::lockX);   // the residual strip follows zoom and pan
    connect(saveRsf_, &QPushButton::clicked, this, [this] {
        const QString f = QFileDialog::getSaveFileName(this, QStringLiteral("Save factors"), QSettings().value("dir").toString() + "/rsf.csv",
                                                       QStringLiteral("CSV (*.csv)"));
        if (!f.isEmpty() && !xps::saveRsf(f, estimate_)) status_->setText(QStringLiteral("Not saved: ") + f);
    });
    // every menu entry names its command
    const std::pair<const char *, const char *> entries[] = {{"Open files…", "open"}, {"Open folder…", "open"}, {"Quit", "quit"}, {"What the marks mean", "help"}, {"How species are assigned", "help"}, {"About LibreXPS", "help"}};
    for (const auto &[text, command] : entries)
        for (QMenu *m : {file, help}) for (QAction *a : m->actions()) if (a->text() == QString::fromUtf8(text)) a->setProperty("commands", QString::fromLatin1(command));
    clearAll();
    remote_ = new Remote(this);
}

void MainWindow::openFiles(const QStringList &paths) {
    fit_->forget();
    for (const QString &p : paths) {
        const QFileInfo fi(p);
        QSettings().setValue("dir", fi.isDir() ? fi.filePath() : fi.path());
    }
    QStringList refused, fresh;   // everything that was not opened is named under the answers, never dropped silently
    notOpened_.clear();
    for (const QString &p : paths) {
        QStringList left;
        const QStringList found = xps::expandPaths({p}, &left);
        refused << left;
        if (found.isEmpty() && left.isEmpty()) notOpened_[QStringLiteral("An empty folder.")] << QFileInfo(p).fileName();
        for (const QString &f : found) fresh << QFileInfo(f).absoluteFilePath();
    }
    QStringList tables;
    QMap<QString, QStringList> noFit;   // table -> samples without a fit file beside it
    // a results table by itself: the samples it lists, from the fit files beside it
    const QStringList opened = fresh;
    for (const QString &p : opened) {
        const auto table = p.endsWith(QLatin1String(".xlsx"), Qt::CaseInsensitive) ? xps::loadSummary(p) : QMap<QString, xps::TableEntry>();
        if (table.isEmpty()) continue;
        tables << p;
        QStringList missing;
        for (const QString &name : table.keys()) {
            QString fit;
            for (const QFileInfo &x : QFileInfo(p).dir().entryInfoList({QStringLiteral("*.xlsx")}, QDir::Files))
                if (!x.fileName().startsWith(QLatin1String("~$")) && x.absoluteFilePath() != QFileInfo(p).absoluteFilePath() && xps::tableMatches(name, x.completeBaseName()))
                    fit = x.absoluteFilePath();
            if (fit.isEmpty() && std::any_of(samples_.cbegin(), samples_.cend(), [&](const xps::Sample &q) { return xps::tableMatches(name, q.name); })) continue;
            fit.isEmpty() ? missing << name : fresh << fit;
        }
        noFit[QFileInfo(p).fileName()] << missing;
    }
    if (!fresh.isEmpty()) {   // (nothing new: what is shown stays)
        paths_ << fresh;
        paths_.removeDuplicates();
        const QStringList errors = check();
        for (const QString &f : opened) {   // opened, but nothing of it is shown and no reason was given
            const bool shown = tables.contains(f) || std::any_of(samples_.cbegin(), samples_.cend(), [&](const xps::Sample &q) {
                return std::any_of(q.regions.cbegin(), q.regions.cend(), [&](const xps::Region &r) { return r.path == f; }) || q.surveyPath == f || q.file == QFileInfo(f).fileName(); });
            if (shown || std::any_of(errors.cbegin(), errors.cend(), [&](const QString &e) { return e.startsWith(QFileInfo(f).fileName()); })) continue;
            refused << f;
            paths_.removeAll(f);
        }
        // show what was just opened, not the sample that was open before
        for (int k = 0; k < samples_.size(); ++k)
            if (std::any_of(samples_[k].regions.cbegin(), samples_[k].regions.cend(), [&](const xps::Region &r) { return fresh.contains(r.path); })) {
                sample_->setCurrentIndex(k);
                break;
            }
    }
    for (auto it = noFit.cbegin(); it != noFit.cend(); ++it)   // the fits may have come from elsewhere in what was opened
        for (const QString &name : it.value())
            if (std::none_of(samples_.cbegin(), samples_.cend(), [&](const xps::Sample &q) { return xps::tableMatches(name, q.name); }))
                notOpened_[QStringLiteral("In the table of results %1, but no fit file beside it. Open the fit files too.").arg(it.key())] << name;
    for (const QString &f : refused)
        notOpened_[QFileInfo(f).suffix().startsWith(QLatin1String("opj"), Qt::CaseInsensitive)
                       ? QStringLiteral("Origin projects not read. Open the Excel file (.xlsx) with the same fits, or save the sheets as Excel or text.")
                       : QStringLiteral("No XPS fits found. Open Excel files (.xlsx) with the fits, or Kratos text exports with Binding Energy, Intensity and Background.")]
            << QFileInfo(f).fileName();
    allNotOpened_ = false;
    showNotOpened();
}

QStringList MainWindow::check() {
    QStringList errors;
    samples_ = xps::loadSamples(paths_, &errors);
    // the at.% table is usually a workbook of its own next to the fit files: look for it there too
    QStringList tablePaths = paths_;
    for (const QString &p : paths_) {
        const QDir dir = QFileInfo(p).dir();
        for (const QFileInfo &x : dir.entryInfoList({QStringLiteral("*.xlsx")}, QDir::Files))
            if (!x.fileName().startsWith(QLatin1String("~$"))) tablePaths << x.absoluteFilePath();
    }
    tablePaths.removeDuplicates();
    for (auto &s : samples_) xps::checkSample(&s);
    {   // the estimate from these files first (on the published scale), so "Estimated" uses this set's factors
        QVector<xps::Sample> copy = samples_;
        const auto t = xps::applyTables(copy, tablePaths);
        QVector<QPair<xps::Sample, xps::TableEntry>> data;
        QVector<xps::Assessment> as;
        const auto inUse = xps::rsf();
        xps::rsf() = xps::instrumentRsf();
        for (int k = 0; k < copy.size(); ++k) if (t[k].found) data << qMakePair(copy[k], t[k].entry), as << xps::assess(copy[k], t[k]);
        xps::rsf() = inUse;
        notLearned_.clear();
        estimate_ = xps::estimateRsf(marks::usableForFactors(data, as, &notLearned_));
    }
    applyRsf();
    tables_ = xps::applyTables(samples_, tablePaths);
    species_.clear();
    assigned_.clear();
    assessed_.clear();
    for (int k = 0; k < samples_.size(); ++k) assessed_ << xps::assess(samples_[k], tables_[k]);
    for (auto &s : samples_) {   // likely species and the links between elements, as findings of their own
        species_ << xps::speciesReport(s);
        assigned_ << xps::assignSample(s);
        s.findings += species_.last().findings;
        std::stable_sort(s.findings.begin(), s.findings.end(), [](const xps::Finding &a, const xps::Finding &b) { return a.level < b.level; });
    }
    across_.clear();
    for (int i = 0; i < samples_.size(); ++i)   // what changed most comes before the shifts
        for (int j = i + 1; j < samples_.size(); ++j)
            if (const auto f = xps::changeBetween(samples_[i], assessed_[i], samples_[j], assessed_[j]); !f.what.isEmpty()) across_ << f;
    if (samples_.size() > 1) across_ += xps::checkAcross(samples_);
    const QSignalBlocker b(sample_);
    sample_->clear();
    for (const auto &s : samples_) sample_->addItem(s.name);
    sample_->setEnabled(!samples_.isEmpty());
    clear_->setEnabled(!paths_.isEmpty());
    again_->setEnabled(!paths_.isEmpty());
    save_->setEnabled(!samples_.isEmpty());
    copy_->setEnabled(!samples_.isEmpty());
    status_->setText(samples_.isEmpty() ? QStringLiteral("No fit files among those opened")
                                        : QStringLiteral("%1 sample(s), %2 file(s)%3").arg(samples_.size()).arg(paths_.size())
                                              .arg(rsfMode_ == 2 && estimate_.isEmpty() ? QStringLiteral(" · no estimate from these files: the instrument's factors in use") : QString()));
    errors_ = errors;
    showNotOpened();
    showSample(samples_.isEmpty() ? -1 : 0);
    showMode();
    return errors;
}

// the files that were not opened, by reason: below the answers, never in the way
void MainWindow::showNotOpened() {
    QMap<QString, QStringList> why = notOpened_;
    for (const QString &e : errors_) why[e.section(QStringLiteral(": "), 1)] << e.section(QStringLiteral(": "), 0, 0);
    int n = 0;
    QString t;
    bool more = false;
    for (auto it = why.cbegin(); it != why.cend(); ++it) {
        n += int(it->size());
        QStringList names;
        for (const QString &f : allNotOpened_ ? *it : it->mid(0, 3)) names << f.toHtmlEscaped();
        more |= it->size() > 3;
        if (it->size() > names.size()) names << QStringLiteral("and %1 more").arg(it->size() - names.size());
        t += QStringLiteral("<p style='margin:4px 0 0 0'>") + names.join(QStringLiteral(", ")) + QStringLiteral("<br>") + muted((it.key().left(1).toUpper() + it.key().mid(1)).toHtmlEscaped()) + QStringLiteral("</p>");
    }
    const QString link = Theme::current().accent.name();
    if (more) t += QStringLiteral("<p style='margin:4px 0 0 0'><a href='all:' style='color:%1'>%2</a></p>").arg(link, allNotOpened_ ? QStringLiteral("Show fewer") : QStringLiteral("Show all %1").arg(n));
    unread_->setText(QStringLiteral("<b>Not opened (%1)</b>").arg(n) + t);
    unread_->setVisible(n > 0);
}

void MainWindow::showSample(int k) {
    const QSignalBlocker b(tabs_);
    while (tabs_->count()) tabs_->removeTab(0);
    if (k >= 0 && k < samples_.size()) {
        for (const auto &r : samples_[k].regions) {
            const int t = tabs_->addTab(r.name);
            const xps::Level l = marks::lineLevel(assessed_[k], r.name);
            tabs_->setTabToolTip(t, (l >= xps::Level::Check ? marks::word(l) + QStringLiteral(" · ") : QString()) + r.path);
            if (l < xps::Level::Check) continue;
            auto *dot = new QToolButton(tabs_);
            dot->setIcon(dotIcon(marks::colour(l)));
            dot->setIconSize({16, 16});
            dot->setStyleSheet(QStringLiteral("border: 0; background: transparent; padding: 0"));
            dot->setToolTip(marks::word(l));
            dot->setAccessibleName(marks::word(l));
            const QString name = r.name;
            connect(dot, &QToolButton::clicked, this, [this, t, name] { tabs_->setCurrentIndex(t), showDetails(name); });
            tabs_->setTabButton(t, QTabBar::RightSide, dot);
        }
        if (samples_[k].survey.size() > 50) tabs_->addTab(QStringLiteral("Survey"));
    }
    updateAnswers();
    if (details_ && details_->isVisible()) showDetails(QString());
    showMode();
}

void MainWindow::showSurvey() {
    const int s = sample_->currentIndex();
    const Theme &th = Theme::current();
    Plot::Series d;
    for (const auto &q : samples_[s].survey) d.pts << QPointF(q.first, q.second);
    d.color = th.text, d.line = true, d.markers = false;
    plot_->setLabels(QStringLiteral("Binding energy (eV)"), QStringLiteral("Intensity"));
    plot_->resetView();
    plot_->setSeries({d});
    plot_->setNotes(marks::surveyNotes(assessed_[s], samples_[s]));
    resid_->hide();
    lineNote_->hide();
    QVector<xps::Mark> v;
    for (const auto &m : assessed_[s].marks) if (m.place == QLatin1String("survey")) v << m;
    table_->clear();
    table_->setColumnCount(2);
    table_->setHorizontalHeaderLabels({QStringLiteral("Line"), v.isEmpty() ? QStringLiteral("No unmeasured elements") : QStringLiteral("In the survey, but not measured")});
    table_->horizontalHeaderItem(1)->setTextAlignment(Qt::AlignLeft | Qt::AlignVCenter);
    table_->horizontalHeader()->setSectionResizeMode(QHeaderView::ResizeToContents);
    table_->horizontalHeader()->setSectionResizeMode(1, QHeaderView::Stretch);
    table_->setRowCount(int(v.size()));
    for (int i = 0; i < v.size(); ++i) {
        const QStringList t{v[i].line, v[i].text};
        for (int j = 0; j < 2; ++j) {
            auto *it = new QTableWidgetItem(t[j]);
            it->setData(AnchorRole, marks::anchor(v[i].line));
            if (j) it->setForeground(marks::colour(v[i].level));
            table_->setItem(i, j, it);
        }
    }
    table_->updateGeometry();
}

void MainWindow::showRegion(int k) {
    const int s = sample_->currentIndex();
    plot_->setNotes({});
    if (s >= 0 && s < samples_.size() && k == samples_[s].regions.size() && samples_[s].survey.size() > 50) return showSurvey();
    resid_->show();
    plot_->setLabels(QString(), QStringLiteral("Intensity (cps)"));
    table_->clear();
    table_->setColumnCount(5);
    table_->setHorizontalHeaderLabels({QStringLiteral("Component"), QStringLiteral("BE (eV)"), QStringLiteral("FWHM (eV)"), QStringLiteral("Area"), QStringLiteral("Before you name it")});
    for (int j = 1; j < 4; ++j) table_->horizontalHeaderItem(j)->setTextAlignment(Qt::AlignRight | Qt::AlignVCenter);
    for (int j : {0, 4}) table_->horizontalHeaderItem(j)->setTextAlignment(Qt::AlignLeft | Qt::AlignVCenter);
    table_->horizontalHeader()->setSectionResizeMode(QHeaderView::Fixed);
    table_->horizontalHeader()->setSectionResizeMode(0, QHeaderView::ResizeToContents);
    table_->horizontalHeader()->setSectionResizeMode(4, QHeaderView::Stretch);
    for (int j = 1; j < 4; ++j) table_->setColumnWidth(j, j == 2 ? 100 : 82);
    table_->setRowCount(0);
    lineNote_->hide();
    const bool open = s >= 0 && s < samples_.size() && k >= 0 && k < samples_[s].regions.size();
    table_->setVisible(open);
    if (!open) {
        plot_->clear();
        resid_->clear();
        return;
    }
    const xps::Region &r = samples_[s].regions[k];
    const xps::Assessment &a = assessed_[s];
    const Theme &th = Theme::current();
    QVector<Plot::Series> ser;
    auto series = [&](const QVector<double> &y, const QColor &c, bool line, const QString &label) {
        Plot::Series p;
        for (int i = 0; i < r.be.size(); ++i)
            if (std::isfinite(y[i])) p.pts << QPointF(r.be[i], y[i]);
        p.color = c, p.line = line, p.markers = !line, p.label = label, p.size = line ? 0 : 2;
        return p;
    };
    const auto comps = r.components();
    ser << series(r.spec, th.text, false, QStringLiteral("Data"));
    ser << series(r.bg, th.muted, true, QStringLiteral("Background"));
    for (int c = 0; c < r.comps.size(); ++c) {
        ser << series(r.comps[c].second, th.series(2 + c % 6), true, QString());
        const xps::Mark *m = marks::component(a, r.name, r.comps[c].first);
        ser.last().dashed = m && !m->partner.isEmpty();   // a suspected copy
    }
    ser << series(r.env, th.accent, true, QStringLiteral("Fit"));
    plot_->resetView();
    plot_->setSeries(ser);
    const auto notes = marks::notes(a, r);
    plot_->setNotes(notes);
    Plot::Series res;
    for (int i : r.fitted()) res.pts << QPointF(r.be[i], (r.spec[i] - r.env[i]) / r.sigma(i));
    res.color = th.accent, res.size = 2;
    Plot::Series zero;   // the zero line over the whole window, so both plots span the same energies
    zero.pts = {QPointF(r.be.first(), 0), QPointF(r.be.last(), 0)};
    zero.color = th.muted, zero.line = true, zero.markers = false;
    resid_->setSeries(res.pts.isEmpty() ? QVector<Plot::Series>() : QVector<Plot::Series>{zero, res});
    // the line's own mark, unless the plot points at it
    const QString lt = marks::lineText(a, r.name);
    const bool pointed = std::any_of(notes.cbegin(), notes.cend(), [](const Plot::Note &n) { return n.kind == Plot::Note::Point; });
    if (!lt.isEmpty() && !pointed) {
        lineNote_->setText(QStringLiteral("<a href='details:%1' style='color:%2; text-decoration:none'>%3: %4</a>")
                               .arg(QString::fromUtf8(QUrl::toPercentEncoding(r.name)), marks::colour(marks::lineLevel(a, r.name)).name(), r.name.toHtmlEscaped(), lt.toHtmlEscaped()));
        lineNote_->show();
    }
    QVector<xps::Assigned> here;   // this region's components, in the same order
    for (const auto &q : assigned_.value(s)) if (q.region == r.name) here << q;
    table_->setRowCount(int(comps.size()));
    for (int i = 0; i < comps.size(); ++i) {
        const auto &c = comps[i];
        const xps::Mark *m = marks::component(a, r.name, c.name);
        // no mark: which compounds have a peak here (Species compares their other elements)
        QString sp = i < here.size() ? here[i].text : QString();
        if (sp.startsWith(QLatin1String("uncertain"))) sp = QStringLiteral("Uncertain: the sample charged unevenly");
        else if (sp.startsWith(QLatin1String("doublet")) || sp.startsWith(QLatin1String("hidden"))) sp[0] = sp[0].toUpper();
        const QString say = m ? m->text : sp.isEmpty() ? QString() : sp == QLatin1String("?") ? QStringLiteral("No compound in the library at this energy")
                            : here[i].cands.isEmpty() ? sp : QStringLiteral("Energy fits ") + sp;
        const QStringList v{c.name, QString::number(c.centre, 'f', 1), QString::number(c.fwhm, 'f', 1), QString::number(c.area, 'f', 0), say};
        for (int j = 0; j < 5; ++j) {
            auto *it = new QTableWidgetItem(v[j]);
            if (j && j < 4) it->setTextAlignment(Qt::AlignRight | Qt::AlignVCenter);
            if (m) it->setData(AnchorRole, marks::anchor(r.name, c.name));
            if (j == 4) {
                QStringList tip;
                if (m) tip << QStringLiteral("Click for details");
                else if (i < here.size())
                    for (const auto &cd : here[i].cands)
                        tip << QStringLiteral("%1: reference %2 eV, %3 eV away").arg(xps::siteName(cd))
                                   .arg(xps::speciesLibrary()[cd.species].sites[cd.site].be, 0, 'f', 1).arg(cd.dist, 0, 'f', 1);
                it->setToolTip(tip.join(QLatin1Char('\n')));
                it->setForeground(m ? marks::colour(m->level) : th.muted);
            }
            table_->setItem(i, j, it);
        }
    }
    table_->updateGeometry();
}

void MainWindow::updateAnswers() {
    const int s = sample_->currentIndex();
    answers_->setVisible(modes_->currentRow() != FitPeaks && s >= 0 && s < assessed_.size());
    if (s < 0 || s >= assessed_.size()) return;
    const auto &a = assessed_[s];
    const QString link = Theme::current().accent.name();
    for (int k = 0; k < 2; ++k) {
        const xps::Answer &w = k ? a.species : a.amounts;
        const QString c = marks::colour(w.level).name();
        answerBox_[k]->setStyleSheet(QStringLiteral("QFrame#answer { border: 0; border-left: 4px solid %1; }").arg(c));
        answerWord_[k]->setText(xps::answerWords(w));
        answerWord_[k]->setStyleSheet(QStringLiteral("color: %1; font-size: 19px; font-weight: 700").arg(c));
        answerText_[k]->setText(w.text);
        answerTodo_[k]->setText(w.todo);
        answerTodo_[k]->setStyleSheet(QStringLiteral("color: %1; font-size: 14px").arg(link));
        answerTodo_[k]->setVisible(!w.todo.isEmpty());
    }
    checked_->setText(muted(marks::shortChecked(a).toHtmlEscaped()) + QStringLiteral(" <a href='details:' style='color:%1'>Details</a>").arg(link));
}

void MainWindow::showDetails(const QString &anchor) {
    const int s = sample_->currentIndex();
    if (s < 0 || s >= assessed_.size()) return;
    if (!details_) {
        details_ = new QDialog(this);
        details_->resize(860, 720);
        auto *l = new QVBoxLayout(details_);
        detailsText_ = new QTextBrowser(details_);
        detailsText_->setOpenLinks(false);
        detailsText_->setFrameShape(QFrame::NoFrame);
        detailsText_->setProperty("commands", QStringLiteral("details|close"));   // librexps-cli --remote
        connect(detailsText_, &QTextBrowser::anchorClicked, this, [this](const QUrl &u) { showHelp(u.path()); });
        l->addWidget(detailsText_);
    }
    details_->setWindowTitle(QStringLiteral("Details: %1").arg(samples_[s].name));
    detailsText_->setHtml(marks::detailsHtml(assessed_[s], samples_[s]));
    details_->show();
    details_->raise();
    detailsText_->scrollToAnchor(anchor.isEmpty() ? QStringLiteral("top") : anchor);
}

void MainWindow::changeEvent(QEvent *e) {
    QMainWindow::changeEvent(e);
    if (e->type() != QEvent::PaletteChange || !sample_ || !stack_ || !unread_) return;
    QTimer::singleShot(0, this, [this] { showNotOpened(), fit_->redraw(); });
    if (assessed_.isEmpty()) return;
    QTimer::singleShot(0, this, [this] {
        const int t = tabs_->currentIndex();
        showSample(sample_->currentIndex());
        tabs_->setCurrentIndex(t);
    });
}

void MainWindow::clearAll() {
    fit_->forget();
    resid_->unlockX();
    paths_.clear();
    samples_.clear();
    across_.clear();
    sample_->clear();
    sample_->setEnabled(false);
    clear_->setEnabled(false);
    again_->setEnabled(false);
    save_->setEnabled(false);
    copy_->setEnabled(false);
    status_->setText(QStringLiteral("No files open"));
    notOpened_.clear();
    errors_.clear();
    showNotOpened();
    tables_.clear();
    assessed_.clear();
    notLearned_.clear();
    if (details_) details_->hide();
    estimate_.clear();
    species_.clear();
    assigned_.clear();
    applyRsf();
    showSample(-1);
    showMode();
}

void MainWindow::showMode() {
    const int m = modes_->currentRow();
    stack_->setCurrentIndex(m == CheckFits ? 0 : m == FitPeaks ? 2 : 1);
    fit_->left()->setVisible(m == FitPeaks), fit_->right()->setVisible(m == FitPeaks), answers_->setVisible(m != FitPeaks && !assessed_.isEmpty());
    again_->setText(m == FitPeaks ? QStringLiteral("Fit again") : QStringLiteral("Check again"));
    if (m == FitPeaks) {
        const int k = sample_->currentIndex();
        fit_->setSample(k >= 0 && k < samples_.size() ? &samples_[k] : nullptr), fit_->redraw();
        return;
    }
    saveRsf_->setVisible(m == Estimate);
    copyTable_->setVisible(m == Quantify && !assessed_.isEmpty());
    factors_->setVisible(m >= Quantify);
    if (m != CheckFits) grid_->clear(), grid_->setRowCount(0), gridNote_->clear();
    if (m == Quantify) fillQuant();
    else if (m == Estimate) fillRsf();
    else if (m == Species) fillSpecies();
    else if (m == Compare) fillCompare();
    else showRegion(tabs_->currentIndex());
    grid_->setVisible(grid_->rowCount() > 0);
    grid_->updateGeometry();
}

namespace {
QTableWidgetItem *cell(QTableWidget *t, int r, int j, const QString &v, bool right = false) {
    auto *it = new QTableWidgetItem(v);
    if (right) it->setTextAlignment(Qt::AlignRight | Qt::AlignVCenter);
    t->setItem(r, j, it);
    return it;
}
void columns(QTableWidget *t, const QStringList &heads, int stretch, const QVector<int> &right) {
    t->setColumnCount(int(heads.size()));
    t->setHorizontalHeaderLabels(heads);
    t->horizontalHeader()->setSectionResizeMode(QHeaderView::ResizeToContents);
    if (stretch >= 0) t->horizontalHeader()->setSectionResizeMode(stretch, QHeaderView::Stretch);
    for (int j = 0; j < heads.size(); ++j) t->horizontalHeaderItem(j)->setTextAlignment((right.contains(j) ? Qt::AlignRight : Qt::AlignLeft) | Qt::AlignVCenter);
}
QString num(double v, int d) { return std::isfinite(v) ? QString::number(v, 'f', d) : QStringLiteral("–"); }
}  // namespace

void MainWindow::fillQuant() {
    const int s = sample_->currentIndex();
    if (s < 0 || s >= assessed_.size()) return gridNote_->setHtml(muted(QStringLiteral("Open fit files to see the amounts.")));
    const auto &tot = assessed_[s].totals;
    const bool own = std::any_of(tot.cbegin(), tot.cend(), [](const xps::TotalRow &r) { return std::isfinite(r.table); });
    const int last = own ? 3 : 2;
    columns(grid_, own ? QStringList{QStringLiteral("Line"), QStringLiteral("at.% ± total"), QStringLiteral("at.% in your table"), QString()} : QStringList{QStringLiteral("Line"), QStringLiteral("at.% ± total"), QString()}, last, {1, 2 - (own ? 0 : 1)});
    for (int j = 0; j < last; ++j) grid_->horizontalHeader()->setSectionResizeMode(j, QHeaderView::Fixed), grid_->setColumnWidth(j, j == 2 ? 170 : 105);
    grid_->setRowCount(int(tot.size()));
    const bool second = std::any_of(tot.cbegin(), tot.cend(), [](const xps::TotalRow &r) { return std::isfinite(r.alone); });
    gridNote_->setHtml(muted(assessed_[s].sigmaText + (second ? QStringLiteral(" In brackets: second line of an element, not in the 100 at.%. Value from this line alone.") : QString())));
    for (int i = 0; i < tot.size(); ++i) {
        const auto &t = tot[i];
        const QColor c = t.level == xps::Level::Ok ? Theme::current().text : marks::colour(t.level);
        cell(grid_, i, 0, t.line);
        QVector<QTableWidgetItem *> it{cell(grid_, i, 1, xps::atText(t), true)};
        if (own) it << cell(grid_, i, 2, num(t.table, 1), true);
        for (auto *q : it) {
            q->setForeground(c);
            if (t.level == xps::Level::No) { QFont f = grid_->font(); f.setBold(true); q->setFont(f); }
        }
        auto *w = cell(grid_, i, last, xps::noteText(t));
        w->setForeground(t.level == xps::Level::Ok ? Theme::current().muted : c);
        w->setToolTip(QStringLiteral("Click for details"));
        for (int j = 0; j <= last; ++j) grid_->item(i, j)->setData(AnchorRole, marks::anchor(t.line));
    }
}

void MainWindow::fillSpecies() {
    const int s = sample_->currentIndex();
    if (s < 0 || s >= samples_.size()) return gridNote_->setHtml(muted(QStringLiteral("Open fit files to see which compounds the peaks fit.")));
    const auto &rep = species_.value(s);
    const auto &a = assessed_[s];
    const QString how = QStringLiteral(" <a href='help:species' style='color:%1'>How it works</a>").arg(Theme::current().accent.name());
    if (samples_[s].laddered()) {   // which peaks can still be named, and which not
        QVector<QPair<QString, const xps::Mark *>> v;
        columns(grid_, {QStringLiteral("Peak"), QStringLiteral("Before you name it")}, 1, {});
        for (const auto &r : samples_[s].regions)
            for (const auto &c : r.comps)
                if (const auto *m = marks::component(a, r.name, c.first)) v << qMakePair(c.first, m);
        grid_->setRowCount(int(v.size()));
        for (int i = 0; i < v.size(); ++i) {
            cell(grid_, i, 0, v[i].first);
            cell(grid_, i, 1, v[i].second->text)->setForeground(marks::colour(v[i].second->level));
            for (int j = 0; j < 2; ++j) grid_->item(i, j)->setData(AnchorRole, marks::anchor(v[i].second->line, v[i].second->component));
        }
        return gridNote_->setHtml(QStringLiteral("<p>No compounds suggested. Charging may have moved the peaks. Peaks not listed here may be real.%1</p>").arg(how));
    }
    QVector<xps::SpeciesRow> rows;   // compounds with links first, then single-element species
    for (const auto &r : rep.rows) if (r.checked) rows << r;
    for (const auto &r : rep.rows) if (!r.checked) rows << r;
    columns(grid_, {QStringLiteral("Likely compound"), QStringLiteral("Found at"), QStringLiteral("Do its elements agree?")}, 2, {});
    grid_->horizontalHeader()->setSectionResizeMode(1, QHeaderView::Stretch);
    double end = NAN, lattice = NAN;   // Sb 3d5/2 lies at the energy of an oxide's O 1s: only its other peak, at 540 eV, tells them apart
    for (const auto &g : samples_[s].regions) {
        if (g.name == QLatin1String("O 1s") && !g.be.isEmpty()) {
            end = std::max(g.be.first(), g.be.last());
            for (const auto &c : g.components()) if (c.centre >= 529 && c.centre <= 531 && !(lattice >= c.centre)) lattice = c.centre;   // lattice O of a metal oxide
        }
        if (g.name.startsWith(QLatin1String("Sb "))) { end = NAN; break; }
    }
    // O 1s starts no compound: lattice O has no row of its own, so the reserve gets one
    const bool reserve = end < 541 && std::isfinite(lattice) && std::none_of(rows.cbegin(), rows.cend(), [](const xps::SpeciesRow &r) { return r.name.startsWith(QLatin1String("lattice O")); });
    if (reserve) {
        xps::SpeciesRow r;
        r.name = QStringLiteral("lattice O (metal oxide)"), r.where << QStringLiteral("O 1s %1 eV").arg(xps::fixed(lattice, 1)), r.agreement = QStringLiteral("one line only: nothing to compare");
        rows << r;
    }
    grid_->setRowCount(int(rows.size() + a.polymers.size()));
    for (int k = 0; k < a.polymers.size(); ++k) {   // what C 1s, F 1s and Na 1s say about polymers and coatings
        const auto &q = a.polymers[k];
        const int r = int(rows.size()) + k;
        cell(grid_, r, 0, q.name);
        cell(grid_, r, 1, std::isfinite(q.be) ? QStringLiteral("C 1s %1 eV").arg(xps::fixed(q.be, 1)) : QStringLiteral("–"));
        const bool sure = q.verdict == QLatin1String("supported");
        cell(grid_, r, 2, (q.verdict == QLatin1String("undecided") ? QStringLiteral("Cannot be decided") : q.verdict.left(1).toUpper() + q.verdict.mid(1)) + QStringLiteral(": ") + q.why
             + (q.other.isEmpty() ? QString() : QStringLiteral(" Other causes: ") + q.other + QLatin1Char('.')))->setForeground(marks::colour(sure ? xps::Level::Ok : xps::Level::Change));
        for (int j = 0; j < 3; ++j) grid_->item(r, j)->setData(AnchorRole, QString());
    }
    for (int r = 0; r < rows.size(); ++r) {
        const auto &row = rows[r];
        const bool antimony = end < 541 && row.name.startsWith(QLatin1String("lattice O"));
        QString say = !row.checked ? QStringLiteral("One line only: nothing to compare")
                      : (row.level == xps::Finding::Warning ? QStringLiteral("No: ") : row.partial ? QStringLiteral("Not fully checked: ") : QStringLiteral("Yes: ")) + row.agreement;
        xps::Level l = !row.checked || row.partial ? xps::Level::Change : row.level == xps::Finding::Warning ? xps::Level::Check : xps::Level::Ok;
        QString at;
        // a peak it rests on is marked itself: that comes first
        for (const auto &g : samples_[s].regions)
            for (const auto &c : g.components())
                if (const auto *m = marks::component(a, g.name, c.name))
                    for (const QString &w : row.where)
                        if (at.isEmpty() && w.startsWith(xps::base(g.name)) && w.contains(QStringLiteral(" %1 eV").arg(xps::fixed(c.centre, 1))))
                            say = QStringLiteral("%1, %2: %3").arg(marks::word(m->level), c.name, m->text), l = m->level, at = marks::anchor(m->line, m->component);
        if (antimony) say += QStringLiteral(". Sb 3d not excluded: measure O 1s up to 545 eV"), l = std::max(l, xps::Level::Change);
        cell(grid_, r, 0, antimony ? row.name + QStringLiteral(" or Sb 3d") : row.name);
        cell(grid_, r, 1, row.where.join(QStringLiteral(", ")));
        cell(grid_, r, 2, say)->setForeground(marks::colour(l));
        for (int j = 0; j < 3; ++j) grid_->item(r, j)->setData(AnchorRole, at);
    }
    gridNote_->setHtml(muted(QStringLiteral("Suggestions from the binding energy, no proof. ") + rep.reference.toHtmlEscaped()) + how);
}

void MainWindow::fillCompare() {
    if (samples_.size() < 2) return gridNote_->setHtml(muted(QStringLiteral("Open two or more samples to compare.")));
    QStringList heads{QStringLiteral("at.% ± total")}, lines;
    for (const auto &a : assessed_) {
        heads << a.sample;
        for (const auto &t : a.totals) if (!lines.contains(t.line)) lines << t.line;
    }
    lines.sort();
    QVector<int> right;
    for (int k = 1; k < heads.size(); ++k) right << k;
    columns(grid_, heads, heads.size() < 6 ? int(heads.size()) - 1 : -1, right);
    if (heads.size() < 6) grid_->horizontalHeader()->setSectionResizeMode(QHeaderView::Stretch);
    grid_->setRowCount(int(lines.size()));
    for (int i = 0; i < lines.size(); ++i) {
        cell(grid_, i, 0, lines[i]);
        for (int k = 0; k < assessed_.size(); ++k) {
            const xps::TotalRow *t = nullptr;
            for (const auto &q : assessed_[k].totals) if (q.line == lines[i]) t = &q;
            auto *it = cell(grid_, i, k + 1, marks::amountCell(t), true);
            if (t) it->setToolTip(xps::noteText(*t));
            it->setForeground(!t ? Theme::current().muted : t->level == xps::Level::Ok ? Theme::current().text : marks::colour(t->level));
        }
    }
    QString twice;
    for (const auto &a : assessed_)
        for (const auto &t : a.totals)
            if (std::isfinite(t.alone)) twice = QStringLiteral("In brackets: second line of an element, not in the 100 at.%.");
    if (!twice.isEmpty()) twice = QStringLiteral("<p>") + muted(twice) + QStringLiteral("</p>");
    gridNote_->setHtml(twice + (across_.isEmpty() ? muted(QStringLiteral("Nothing else differs between the samples.")) : findingsHtml(across_)));
}

void MainWindow::fillRsf() {
    saveRsf_->setEnabled(!estimate_.isEmpty());
    QStringList left;
    for (const QString &t : notLearned_) left << t.toHtmlEscaped();
    const QString refused = left.isEmpty() ? QString() : QStringLiteral("<p><b style='color:%1'>Not used, amount not reliable:</b><br>%2</p>").arg(marks::colour(xps::Level::Check).name(), left.join(QStringLiteral("<br>")));
    if (estimate_.isEmpty())
        return gridNote_->setHtml((refused.isEmpty() ? muted(QStringLiteral("At.% table missing. Put the workbook next to the fit files.")) : QStringLiteral("<p>No factor from these files.</p>")) + refused);
    columns(grid_, {QStringLiteral("Line"), QStringLiteral("Estimate"), QStringLiteral("± sd"), QStringLiteral("Samples"), QStringLiteral("Published")}, -1, {1, 2, 3, 4});
    grid_->horizontalHeader()->setSectionResizeMode(QHeaderView::Stretch);
    grid_->setRowCount(int(estimate_.size()));
    for (int r = 0; r < estimate_.size(); ++r) {
        const auto &e = estimate_[r];
        const QStringList v{e.line, num(e.mean, 3), e.n > 1 ? num(e.sd, 3) : QStringLiteral("–"), QString::number(e.n), num(e.published, 3)};
        for (int j = 0; j < 5; ++j) cell(grid_, r, j, v[j], j > 0);
    }
    gridNote_->setHtml(refused + muted(QStringLiteral("Fit area ÷ at.% in the table, scaled to the published factor of F 1s (or C 1s). Large spread or far from the published value: check fit and table.")));
}

QString MainWindow::rsfLabel() const {
    if (rsfMode_ == 1) return QStringLiteral("from ") + QFileInfo(rsfFile_).fileName() + QStringLiteral(" (the instrument's for lines it lacks)");
    if (rsfMode_ == 2) return estimate_.isEmpty() ? QStringLiteral("this instrument's; no estimate from these files")
                                                  : QStringLiteral("estimated from these files (the instrument's for lines without an estimate)");
    return QStringLiteral("one Kratos AXIS spectrometer");
}

void MainWindow::applyRsf() {
    fit_->factorsChanged();   // its at.% were made with the factors before
    xps::rsf() = xps::instrumentRsf();
    xps::rsfName() = rsfMode_ == 1 ? QFileInfo(rsfFile_).fileName() : rsfMode_ == 2 && !estimate_.isEmpty() ? QStringLiteral("from these files") : QStringLiteral("Kratos AXIS");
    if (rsfMode_ == 1)
        for (auto it = fileRsf_.cbegin(); it != fileRsf_.cend(); ++it) xps::rsf()[it.key()] = it.value();
    else if (rsfMode_ == 2)
        for (const auto &e : estimate_) xps::rsf()[e.line] = e.mean;
}

// more species from a file, remembered; "": the built-in ones only
bool MainWindow::useSpecies(const QString &f) {
    if (fit_ && fit_->running()) { status_->setText(QStringLiteral("A fit is running. Add the species file when it has finished.")); return false; }
    QString why;
    if (!xps::loadSpeciesFile(f, &why)) { status_->setText(QStringLiteral("Species file %1 not read: %2").arg(QFileInfo(f).fileName(), why)); return false; }
    QSettings().setValue("speciesFile", f);
    if (noSpecies_) noSpecies_->setEnabled(!f.isEmpty()), noSpecies_->setToolTip(f);
    if (!paths_.isEmpty()) check();
    status_->setText(f.isEmpty() ? QStringLiteral("Built-in species only.") : QStringLiteral("Species added from %1.").arg(QFileInfo(f).fileName()));
    return true;
}

void MainWindow::setRsfSource(int k) {
    QString f, why;
    if (k == 1) f = QFileDialog::getOpenFileName(this, QStringLiteral("Sensitivity factors"), QSettings().value("dir").toString(), QStringLiteral("CSV (*.csv)"));
    if ((k == 1 && f.isEmpty()) || !useRsf(k, f, &why)) {
        if (!f.isEmpty()) status_->setText(QStringLiteral("Not read: ") + why);
        rsfSource_->setCurrentIndex(rsfMode_);
    }
}
bool MainWindow::useRsf(int k, const QString &f, QString *why) {
    if (k == 1) {   // a new file every time this is picked; nothing changes unless it reads
        QMap<QString, double> m;
        QString e;
        if (!xps::readRsf(f, &m, &e)) { *why = QStringLiteral("%1 (%2)").arg(QFileInfo(f).fileName(), e); return false; }
        fileRsf_ = m;
        rsfFile_ = f;
        rsfSource_->setToolTip(f);
    } else rsfSource_->setToolTip(QString());
    rsfMode_ = k;
    if (paths_.isEmpty()) applyRsf();
    else check();
    return true;
}

void MainWindow::showHelp(const QString &topic) {
    if (!help_) {
        help_ = new QDialog(this);
        help_->setWindowTitle(QStringLiteral("What the marks mean"));
        help_->resize(720, 640);
        auto *l = new QVBoxLayout(help_);
        helpText_ = new QTextBrowser(help_);
        helpText_->setProperty("commands", QStringLiteral("help|close"));
        QFile h(QStringLiteral(":/help/problems.html"));
        helpText_->setHtml(h.open(QIODevice::ReadOnly) ? QString::fromUtf8(h.readAll()) : QString());
        l->addWidget(helpText_);
    }
    help_->show();
    help_->raise();
    if (topic.isEmpty() || topic == QLatin1String("levels")) helpText_->verticalScrollBar()->setValue(0);
    else helpText_->scrollToAnchor(topic);
}

void MainWindow::saveReport() {
    const QString f = QFileDialog::getSaveFileName(this, QStringLiteral("Save report"), QSettings().value("dir").toString() + "/librexps-report.txt",
                                                   QStringLiteral("Text (*.txt)"));
    QString why;
    if (!f.isEmpty() && !saveReportTo(f, &why)) status_->setText(QStringLiteral("Not saved: ") + why);
}
QString MainWindow::reportText() const {
    QString t = QStringLiteral("LibreXPS %1 · sensitivity factors: %2\n").arg(QStringLiteral(LIBREXPS_VERSION), rsfLabel()) + QStringLiteral("\n");
    for (int k = 0; k < samples_.size(); ++k)
        t += xps::answersText(assessed_[k]) + QStringLiteral("\nDETAILS\n") + marks::detailsText(assessed_[k], samples_[k]) + QStringLiteral("\n") + xps::speciesText(samples_[k], species_.value(k)) + QStringLiteral("\n");
    if (!across_.isEmpty()) {
        QTextDocument d;
        d.setHtml(findingsHtml(across_).remove(QRegularExpression(QStringLiteral(" <a href='help:[^>]*>More</a>"))));
        t += QStringLiteral("ACROSS THE SAMPLES\n") + d.toPlainText() + QStringLiteral("\n");
    }
    return t;
}
bool MainWindow::saveReportTo(const QString &f, QString *why) {
    QSaveFile out(f);   // the old file stays until the new one is complete
    if (!out.open(QIODevice::WriteOnly | QIODevice::Text)) {
        *why = out.errorString();
        return false;
    }
    QTextStream ts(&out);
    ts << reportText();
    ts.flush();
    if (ts.status() != QTextStream::Ok || !out.commit()) { *why = out.errorString(); return false; }
    status_->setText(QStringLiteral("Report saved: ") + f);
    return true;
}

void MainWindow::about() {
    QMessageBox::about(this, QStringLiteral("About LibreXPS"),
                       QStringLiteral("<h3>LibreXPS %1</h3><p>Fits XPS spectra and checks peak fits: analysis only, no instrument control.</p>"
                                      "<p>Reads XPS fit exports (xlsx, text exports) and reports what is wrong with a fit and what to do.</p>"
                                      "<p>C. André Ohlin, Umeå University</p><p>MIT licence · github.com/ohlincha/librexps</p>")
                           .arg(QStringLiteral(LIBREXPS_VERSION)));
}

void MainWindow::dragEnterEvent(QDragEnterEvent *e) {
    if (e->mimeData()->hasUrls()) e->acceptProposedAction();
}

void MainWindow::dropEvent(QDropEvent *e) {
    QStringList p;
    for (const QUrl &u : e->mimeData()->urls()) p << u.toLocalFile();
    openFiles(p);
}
