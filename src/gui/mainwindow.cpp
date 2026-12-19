#include "gui/mainwindow.h"
#include "app/plot.h"
#include "app/theme.h"
#include "core/checks.h"
#include "core/load.h"

#include <QApplication>
#include <QComboBox>
#include <QDragEnterEvent>
#include <QFileDialog>
#include <QHBoxLayout>
#include <QHeaderView>
#include <QLabel>
#include <QListWidget>
#include <QMenuBar>
#include <QMessageBox>
#include <QMimeData>
#include <QPushButton>
#include <QSettings>
#include <QSplitter>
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
QString levelColour(xps::Finding::Level l) {
    return l == xps::Finding::Stop ? QStringLiteral("#e5534b") : l == xps::Finding::Warning ? QStringLiteral("#d4a72c") : QStringLiteral("#8b949e");
}
QString levelWord(xps::Finding::Level l) {
    return l == xps::Finding::Stop ? QStringLiteral("Stop") : l == xps::Finding::Warning ? QStringLiteral("Warning") : QStringLiteral("Note");
}
QString html(const QVector<xps::Finding> &fs, const QString &only = QString()) {
    QString h;
    for (const auto &f : fs) {
        if (!only.isEmpty() && !f.where.split(QStringLiteral(", ")).contains(only)) continue;
        h += QStringLiteral("<p style='margin:0 0 6px 0'><b style='color:%1'>%2</b> %3%4<br><span style='color:#4493f8'>What to do:</span> %5</p>")
                 .arg(levelColour(f.level), levelWord(f.level), only.isEmpty() ? QStringLiteral("<b>%1:</b> ").arg(f.where.toHtmlEscaped()) : QString(),
                      f.what.toHtmlEscaped(), f.todo.toHtmlEscaped());
    }
    return h;
}
}  // namespace

MainWindow::MainWindow() {
    setWindowTitle(QStringLiteral("LibreXPS · XPS fit checker (analysis only)"));
    setAcceptDrops(true);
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
    auto *sub = new QLabel(QStringLiteral("XPS fit checker · analysis only"), bar);
    sub->setProperty("role", "muted");
    hl->addWidget(brand);
    hl->addSpacing(10);
    hl->addWidget(sub);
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
    modes_->addItems({QStringLiteral("Check fits"), QStringLiteral("Compare samples")});
    modes_->setCurrentRow(0);
    lv->addWidget(modes_, 1);
    body->addWidget(left);
    // centre: region tabs, plot, components, findings
    auto *centre = new QWidget(root);
    auto *cv = new QVBoxLayout(centre);
    cv->setContentsMargins(10, 10, 10, 10);
    tabs_ = new QTabBar(centre);
    tabs_->setExpanding(false);
    cv->addWidget(tabs_);
    plot_ = new Plot(centre);
    plot_->setReverseX(true);
    plot_->setInteractionEnabled(false);
    plot_->setLabels(QStringLiteral("Binding energy (eV)"), QStringLiteral("Intensity (cps)"));
    plot_->setPlaceholder(QStringLiteral("Open fit files (xlsx or text exports); a folder of text exports works too."));
    auto *split = new QSplitter(Qt::Vertical, centre);
    split->addWidget(plot_);
    auto *lower = new QSplitter(Qt::Horizontal, split);
    table_ = new QTableWidget(0, 4, lower);
    table_->setHorizontalHeaderLabels({QStringLiteral("Component"), QStringLiteral("BE (eV)"), QStringLiteral("FWHM (eV)"), QStringLiteral("Area")});
    table_->verticalHeader()->hide();
    table_->horizontalHeader()->setSectionResizeMode(0, QHeaderView::Stretch);
    table_->setEditTriggers(QAbstractItemView::NoEditTriggers);
    findings_ = new QTextBrowser(lower);
    lower->addWidget(table_);
    lower->addWidget(findings_);
    lower->setSizes({380, 520});
    split->addWidget(lower);
    split->setSizes({480, 260});
    cv->addWidget(split, 1);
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
    open_ = new QPushButton(QStringLiteral("Open files…"), right);
    open_->setObjectName(QStringLiteral("measure"));
    rv->addWidget(open_);
    auto *row = new QHBoxLayout;
    clear_ = new QPushButton(QStringLiteral("Clear"), right);
    clear_->setObjectName(QStringLiteral("clear"));
    again_ = new QPushButton(QStringLiteral("Check again"), right);
    again_->setObjectName(QStringLiteral("clear"));
    row->addWidget(clear_);
    row->addWidget(again_);
    rv->addLayout(row);
    rv->addSpacing(10);
    rv->addWidget(section(QStringLiteral("Summary"), right));
    verdict_ = new QLabel(right);
    verdict_->setProperty("role", "title");
    summary_ = new QLabel(right);
    summary_->setWordWrap(true);
    summary_->setTextFormat(Qt::RichText);
    summary_->setAlignment(Qt::AlignTop | Qt::AlignLeft);
    rv->addWidget(verdict_);
    rv->addWidget(summary_, 1);
    body->addWidget(right);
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
    file->addAction(QStringLiteral("Quit"), QKeySequence::Quit, this, &QWidget::close);
    Theme::addAppearanceMenu(menuBar(), this);
    auto *help = menuBar()->addMenu(QStringLiteral("&Help"));
    help->addAction(QStringLiteral("About LibreXPS"), this, &MainWindow::about);

    connect(open_, &QPushButton::clicked, this, [this] {
        const QStringList f = QFileDialog::getOpenFileNames(this, QStringLiteral("Open fit files"), QSettings().value("dir").toString(),
                                                            QStringLiteral("XPS fit exports (*.xlsx *);;All files (*)"));
        if (!f.isEmpty()) openFiles(f);
    });
    connect(clear_, &QPushButton::clicked, this, &MainWindow::clearAll);
    connect(again_, &QPushButton::clicked, this, &MainWindow::check);
    connect(sample_, &QComboBox::currentIndexChanged, this, &MainWindow::showSample);
    connect(tabs_, &QTabBar::currentChanged, this, &MainWindow::showRegion);
    connect(modes_, &QListWidget::currentRowChanged, this, [this] { showRegion(tabs_->currentIndex()); });
    clearAll();
}

void MainWindow::openFiles(const QStringList &paths) {
    for (const QString &p : paths) {
        const QFileInfo fi(p);
        QSettings().setValue("dir", fi.isDir() ? fi.filePath() : fi.path());
        if (fi.isDir())
            for (const QFileInfo &f : QDir(p).entryInfoList(QDir::Files, QDir::Name)) paths_ << f.filePath();
        else paths_ << p;
    }
    paths_.removeDuplicates();
    check();
}

void MainWindow::check() {
    QStringList errors;
    samples_ = xps::loadSamples(paths_, &errors);
    for (auto &s : samples_) xps::checkSample(&s);
    across_ = samples_.size() > 1 ? xps::checkAcross(samples_) : QVector<xps::Finding>();
    const QSignalBlocker b(sample_);
    sample_->clear();
    for (const auto &s : samples_) sample_->addItem(s.name);
    sample_->setEnabled(!samples_.isEmpty());
    clear_->setEnabled(!paths_.isEmpty());
    again_->setEnabled(!paths_.isEmpty());
    status_->setText(samples_.isEmpty() ? QStringLiteral("No fit files among those opened")
                                        : QStringLiteral("%1 sample(s), %2 file(s)%3").arg(samples_.size()).arg(paths_.size())
                                              .arg(errors.isEmpty() ? QString() : QStringLiteral(" · not read: ") + errors.join(QStringLiteral("; "))));
    showSample(samples_.isEmpty() ? -1 : 0);
}

void MainWindow::showSample(int k) {
    const QSignalBlocker b(tabs_);
    while (tabs_->count()) tabs_->removeTab(0);
    if (k >= 0 && k < samples_.size())
        for (const auto &r : samples_[k].regions) {
            xps::Finding::Level worst = xps::Finding::Note;
            bool any = false;
            for (const auto &f : samples_[k].findings)
                if (f.where.split(QStringLiteral(", ")).contains(r.name)) worst = any ? std::min(worst, f.level) : f.level, any = true;
            const int t = tabs_->addTab(r.name + (any && worst == xps::Finding::Stop ? QStringLiteral(" ✕") : any && worst == xps::Finding::Warning ? QStringLiteral(" ⚠") : QString()));
            tabs_->setTabToolTip(t, r.path);
        }
    updateSummary();
    showRegion(tabs_->count() ? 0 : -1);
}

void MainWindow::showRegion(int k) {
    const int s = sample_->currentIndex();
    table_->setRowCount(0);
    if (s < 0 || s >= samples_.size() || k < 0 || k >= samples_[s].regions.size()) {
        plot_->clear();
        findings_->setHtml(modes_->currentRow() == 1 && !across_.isEmpty() ? html(across_) : QString());
        return;
    }
    const xps::Region &r = samples_[s].regions[k];
    const Theme &th = Theme::current();
    QVector<Plot::Series> ser;
    auto series = [&](const QVector<double> &y, const QColor &c, bool line, const QString &label) {
        Plot::Series p;
        for (int i = 0; i < r.be.size(); ++i)
            if (std::isfinite(y[i])) p.pts << QPointF(r.be[i], y[i]);
        p.color = c, p.line = line, p.markers = !line, p.label = label, p.size = line ? 0 : 2;
        return p;
    };
    ser << series(r.spec, th.text, false, QStringLiteral("Data"));
    ser << series(r.bg, th.muted, true, QStringLiteral("Background"));
    for (int c = 0; c < r.comps.size(); ++c) ser << series(r.comps[c].second, th.series(2 + c % 6), true, QString());
    ser << series(r.env, th.accent, true, QStringLiteral("Fit"));
    plot_->setSeries(ser);
    const auto comps = r.components();
    table_->setRowCount(comps.size());
    for (int i = 0; i < comps.size(); ++i) {
        const auto &c = comps[i];
        const QStringList v{c.name, QString::number(c.centre, 'f', 2), QString::number(c.fwhm, 'f', 2), QString::number(c.area, 'f', 0)};
        for (int j = 0; j < 4; ++j) {
            auto *it = new QTableWidgetItem(v[j]);
            if (j) it->setTextAlignment(Qt::AlignRight | Qt::AlignVCenter);
            table_->setItem(i, j, it);
        }
    }
    if (modes_->currentRow() == 1) findings_->setHtml(across_.isEmpty() ? QStringLiteral("Open two or more samples to compare them.") : html(across_));
    else {
        const QString h = html(samples_[s].findings, r.name);
        findings_->setHtml(h.isEmpty() ? QStringLiteral("<span style='color:#8b949e'>Nothing to note about %1.</span>").arg(r.name.toHtmlEscaped()) : h);
    }
}

void MainWindow::updateSummary() {
    const int s = sample_->currentIndex();
    if (s < 0 || s >= samples_.size()) {
        verdict_->clear();
        summary_->clear();
        return;
    }
    const auto &smp = samples_[s];
    const QString v = smp.verdict();
    verdict_->setText(v);
    verdict_->setStyleSheet(QStringLiteral("color:%1").arg(v.startsWith(QLatin1String("Not")) ? "#e5534b" : v.contains(QLatin1String("care")) ? "#d4a72c" : "#3fb950"));
    summary_->setText(html(smp.findings.mid(0, 3)) + (smp.findings.size() > 3 ? QStringLiteral("<p style='color:#8b949e'>%1 more in the region tabs.</p>").arg(smp.findings.size() - 3) : QString()));
}

void MainWindow::clearAll() {
    paths_.clear();
    samples_.clear();
    across_.clear();
    sample_->clear();
    sample_->setEnabled(false);
    clear_->setEnabled(false);
    again_->setEnabled(false);
    status_->setText(QStringLiteral("No files open"));
    showSample(-1);
}

void MainWindow::about() {
    QMessageBox::about(this, QStringLiteral("About LibreXPS"),
                       QStringLiteral("<h3>LibreXPS %1</h3><p>XPS fit checker: analysis only, no instrument control.</p>"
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
