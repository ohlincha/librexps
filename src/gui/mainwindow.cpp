#include "gui/mainwindow.h"
#include "app/plot.h"
#include "app/theme.h"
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
enum Mode { CheckFits, Species, Compare, Quantify, Estimate };
bool concerns(const xps::Finding &f, const QString &region) {
    for (const QString &w : f.where.split(QStringLiteral(", ")))
        if (w == region || w.endsWith(QLatin1Char(' ') + region)) return true;
    return false;
}
QString html(const QVector<xps::Finding> &fs, const QString &only = QString()) {
    QString h;
    for (const auto &f : fs) {
        if (!only.isEmpty() && !concerns(f, only)) continue;
        h += QStringLiteral("<p style='margin:0 0 8px 0'><b style='color:%1'>%2</b> %3%4")
                 .arg(levelColour(f.level), levelWord(f.level), only.isEmpty() ? QStringLiteral("<b>%1:</b> ").arg(f.where.toHtmlEscaped()) : QString(),
                      f.what.toHtmlEscaped().replace(QLatin1Char('\n'), QStringLiteral("<br>")));
        if (!f.means.isEmpty())
            h += QStringLiteral("<br><span style='color:#8b949e'>%1:</span> %2").arg(xps::meansLabel(f), f.means.toHtmlEscaped());
        h += QStringLiteral("<br><span style='color:#4493f8'>What to do:</span> %1").arg(f.todo.toHtmlEscaped());
        if (!f.topic.isEmpty()) h += QStringLiteral(" <a href='help:%1' style='color:#4493f8'>More…</a>").arg(f.topic);
        h += QStringLiteral("</p>");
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
    modes_->addItems({QStringLiteral("Check fits"), QStringLiteral("Species"), QStringLiteral("Compare samples"), QStringLiteral("Quantify"), QStringLiteral("Estimate sensitivity factors")});
    modes_->setCurrentRow(0);
    lv->addWidget(modes_, 1);
    body->addWidget(left);
    // centre: region tabs, plot, components, findings
    auto *centre = new QWidget(root);
    auto *cv = new QVBoxLayout(centre);
    cv->setContentsMargins(10, 10, 10, 10);
    tabs_ = new QTabBar(centre);
    tabs_->setExpanding(false);
    plot_ = new Plot(centre);
    plot_->setReverseX(true);
    plot_->setLabels(QString(), QStringLiteral("Intensity (cps)"));
    plot_->setPlaceholder(QStringLiteral("Open fit files (xlsx or text exports) and, if you have it, the summary table."));
    resid_ = new Plot(centre);   // residual in units of the counting noise, under the spectrum
    resid_->setReverseX(true);
    resid_->setInteractionEnabled(false);
    resid_->setLabels(QStringLiteral("Binding energy (eV)"), QStringLiteral("Residual (σ)"));
    resid_->setYBand(true, -2, 2, QStringLiteral("±2σ of the counting noise"));
    resid_->setMinYSpan(8);
    resid_->setMinimumHeight(120);
    plot_->setFixedLeftMargin(96);
    resid_->setFixedLeftMargin(96);
    resid_->setMaximumHeight(150);
    auto *plots = new QWidget(centre);
    auto *pl = new QVBoxLayout(plots);
    pl->setContentsMargins(0, 0, 0, 0);
    pl->setSpacing(0);
    pl->addWidget(plot_, 1);
    pl->addWidget(resid_);
    auto *split = new QSplitter(Qt::Vertical, centre);
    split->addWidget(plots);
    auto *lower = new QSplitter(Qt::Horizontal, split);
    table_ = new QTableWidget(0, 5, lower);
    table_->setHorizontalHeaderLabels({QStringLiteral("Component"), QStringLiteral("BE (eV)"), QStringLiteral("FWHM (eV)"), QStringLiteral("Area"), QStringLiteral("Likely species")});
    table_->horizontalHeaderItem(4)->setToolTip(QStringLiteral("Compounds whose reference binding energy range holds this component, nearest first. A suggestion: see Help ▸ Species."));
    table_->verticalHeader()->hide();
    table_->horizontalHeader()->setSectionResizeMode(0, QHeaderView::ResizeToContents);
    table_->horizontalHeader()->setSectionResizeMode(4, QHeaderView::Stretch);
    table_->setWordWrap(false);   // a long species name fills its cell instead of breaking after the first word
    table_->setEditTriggers(QAbstractItemView::NoEditTriggers);
    findings_ = new QTextBrowser(lower);
    lower->addWidget(table_);
    lower->addWidget(findings_);
    lower->setSizes({520, 420});
    split->addWidget(lower);
    split->setSizes({480, 260});
    stack_ = new QStackedWidget(centre);
    auto *regionPage = new QWidget(stack_);
    auto *rp = new QVBoxLayout(regionPage);
    rp->setContentsMargins(0, 0, 0, 0);
    rp->addWidget(tabs_);
    rp->addWidget(split, 1);
    stack_->addWidget(regionPage);
    auto *gridPage = new QWidget(stack_);
    auto *gp = new QVBoxLayout(gridPage);
    gp->setContentsMargins(0, 0, 0, 0);
    grid_ = new QTableWidget(0, 0, gridPage);
    grid_->verticalHeader()->hide();
    grid_->setEditTriggers(QAbstractItemView::NoEditTriggers);
    gridNote_ = new QTextBrowser(gridPage);
    gridNote_->setMaximumHeight(200);
    saveRsf_ = new QPushButton(QStringLiteral("Save factors…"), gridPage);
    auto *gr = new QHBoxLayout;
    gr->addStretch(1);
    gr->addWidget(saveRsf_);
    gp->addWidget(grid_, 1);
    gp->addWidget(gridNote_);
    gp->addLayout(gr);
    stack_->addWidget(gridPage);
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
    rv->addWidget(section(QStringLiteral("Sensitivity factors"), right));
    rsfSource_ = new QComboBox(right);
    rsfSource_->addItems({QStringLiteral("This facility's spectrometer"), QStringLiteral("From file…"), QStringLiteral("Estimated from these files")});
    rv->addWidget(rsfSource_);
    rv->addSpacing(10);
    rv->addWidget(section(QStringLiteral("Summary"), right));
    verdict_ = new QLabel(right);
    verdict_->setProperty("role", "title");
    verdict_->setWordWrap(true);
    summary_ = new QTextBrowser(right);   // long findings stay inside the panel
    summary_->setOpenLinks(false);
    summary_->setFrameShape(QFrame::NoFrame);
    summary_->viewport()->setAutoFillBackground(false);
    summary_->setStyleSheet(QStringLiteral("background: transparent"));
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
    save_ = file->addAction(QStringLiteral("Save report…"), QKeySequence::Save, this, &MainWindow::saveReport);
    copy_ = file->addAction(QStringLiteral("Copy result"), QKeySequence(QStringLiteral("Ctrl+Shift+C")), this, [this] {
        QApplication::clipboard()->setText(xps::reportText(samples_, across_));
    });
    file->addSeparator();
    file->addAction(QStringLiteral("Quit"), QKeySequence::Quit, this, &QWidget::close);
    Theme::addAppearanceMenu(menuBar(), this);
    auto *help = menuBar()->addMenu(QStringLiteral("&Help"));
    help->addAction(QStringLiteral("What the findings mean"), this, [this] { showHelp(QString()); });
    help->addAction(QStringLiteral("How species are assigned"), this, [this] { showHelp(QStringLiteral("species")); });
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
    connect(modes_, &QListWidget::currentRowChanged, this, &MainWindow::showMode);
    connect(rsfSource_, &QComboBox::activated, this, &MainWindow::setRsfSource);
    for (QTextBrowser *b : {summary_, findings_, gridNote_}) {   // "More…" opens Help at that finding's explanation
        b->setOpenLinks(false);
        connect(b, &QTextBrowser::anchorClicked, this, [this](const QUrl &u) {
            if (u.scheme() == QLatin1String("help")) showHelp(u.path());
            else if (u.scheme() == QLatin1String("mode")) modes_->setCurrentRow(u.path().toInt());
        });
    }
    connect(plot_, &Plot::xRangeChanged, resid_, &Plot::lockX);   // the residual strip follows zoom and pan
    connect(saveRsf_, &QPushButton::clicked, this, [this] {
        const QString f = QFileDialog::getSaveFileName(this, QStringLiteral("Save factors"), QSettings().value("dir").toString() + "/rsf.csv",
                                                       QStringLiteral("CSV (*.csv)"));
        if (!f.isEmpty() && !xps::saveRsf(f, estimate_)) status_->setText(QStringLiteral("Not saved: ") + f);
    });
    clearAll();
}

void MainWindow::openFiles(const QStringList &paths) {
    for (const QString &p : paths) {
        const QFileInfo fi(p);
        QSettings().setValue("dir", fi.isDir() ? fi.filePath() : fi.path());
    }
    QStringList refused, fresh, notes;   // everything that was not opened is named, never dropped silently
    for (const QString &p : paths) {
        const QStringList found = xps::expandPaths({p});
        if (found.isEmpty()) refused << p;
        fresh << found;
    }
    QStringList tables;
    // a results table by itself: the samples it lists, from the fit files beside it
    const QStringList opened = fresh;
    for (const QString &p : opened) {
        const auto table = p.endsWith(QLatin1String(".xlsx"), Qt::CaseInsensitive) ? xps::loadSummary(p) : QMap<QString, xps::TableEntry>();
        if (table.isEmpty()) continue;
        tables << p;
        QStringList have, missing;
        for (const QString &name : table.keys()) {
            QString fit;
            for (const QFileInfo &x : QFileInfo(p).dir().entryInfoList({QStringLiteral("*.xlsx")}, QDir::Files))
                if (!x.fileName().startsWith(QLatin1String("~$")) && x.absoluteFilePath() != QFileInfo(p).absoluteFilePath() && xps::tableMatches(name, x.completeBaseName()))
                    fit = x.absoluteFilePath();
            if (fit.isEmpty() && std::any_of(samples_.cbegin(), samples_.cend(), [&](const xps::Sample &q) { return xps::tableMatches(name, q.name); })) continue;
            fit.isEmpty() ? missing << name : have << name;
            if (!fit.isEmpty()) fresh << fit;
        }
        if (!missing.isEmpty())
            notes << QStringLiteral("%1 is a table of results. %2\nNo fit file beside it for: %3. Open those files too, and they are compared with the table.")
                         .arg(QFileInfo(p).fileName(), have.isEmpty() ? QString() : QStringLiteral("Opened with its fit file: %1.").arg(have.join(QStringLiteral(", "))), missing.join(QStringLiteral(", ")));
    }
    if (!fresh.isEmpty()) {   // (nothing new: what is shown stays)
        paths_ << fresh;
        paths_.removeDuplicates();
        const QStringList errors = check();
        for (const QString &e : errors)   // only for the files opened now; the status line has them all
            if (std::any_of(fresh.cbegin(), fresh.cend(), [&](const QString &f) { return e.startsWith(QFileInfo(f).fileName()); })) notes << QStringLiteral("Not read: %1").arg(e);
        for (const QString &f : opened) {   // opened, but nothing of it is shown and no reason was given
            const bool shown = tables.contains(f) || std::any_of(samples_.cbegin(), samples_.cend(), [&](const xps::Sample &q) {
                return std::any_of(q.regions.cbegin(), q.regions.cend(), [&](const xps::Region &r) { return r.path == f; }) || q.file == QFileInfo(f).fileName(); });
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
    if (!refused.isEmpty()) {
        QStringList names;
        bool origin = false;
        for (const QString &f : refused) names << QFileInfo(f).fileName(), origin |= QFileInfo(f).suffix().startsWith(QLatin1String("opj"), Qt::CaseInsensitive);
        notes << QStringLiteral("LibreXPS cannot read:\n%1\n\n%2")
                     .arg(names.mid(0, 8).join(QLatin1Char('\n')) + (names.size() > 8 ? QStringLiteral("\n… and %1 more").arg(names.size() - 8) : QString()),
                          origin ? QStringLiteral("These are Origin projects. Open the facility's Excel file with the same fits (.xlsx), or save the sheets from Origin as Excel or text.")
                                 : QStringLiteral("It reads the facility's Excel files with the fits (.xlsx) and text exports with Binding energy, Spectrum and Background."));
    }
    if (!notes.isEmpty()) QMessageBox::information(this, QStringLiteral("Not everything was opened"), notes.join(QStringLiteral("\n\n")));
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
        for (int k = 0; k < copy.size(); ++k) if (t[k].found) data << qMakePair(copy[k], t[k].entry);
        estimate_ = xps::estimateRsf(data);
    }
    applyRsf();
    tables_ = xps::applyTables(samples_, tablePaths);
    species_.clear();
    assigned_.clear();
    for (auto &s : samples_) {   // likely species and the links between elements, as findings of their own
        species_ << xps::speciesReport(s);
        assigned_ << xps::assignSample(s);
        s.findings += species_.last().findings;
        std::stable_sort(s.findings.begin(), s.findings.end(), [](const xps::Finding &a, const xps::Finding &b) { return a.level < b.level; });
    }
    across_ = samples_.size() > 1 ? xps::checkAcross(samples_) : QVector<xps::Finding>();
    const QSignalBlocker b(sample_);
    sample_->clear();
    for (const auto &s : samples_) sample_->addItem(s.name);
    sample_->setEnabled(!samples_.isEmpty());
    clear_->setEnabled(!paths_.isEmpty());
    again_->setEnabled(!paths_.isEmpty());
    save_->setEnabled(!samples_.isEmpty());
    copy_->setEnabled(!samples_.isEmpty());
    status_->setText(samples_.isEmpty() ? QStringLiteral("No fit files among those opened")
                                        : QStringLiteral("%1 sample(s), %2 file(s)%3%4").arg(samples_.size()).arg(paths_.size())
                                              .arg(rsfMode_ == 2 && estimate_.isEmpty() ? QStringLiteral(" · no estimate from these files: the facility's factors in use") : QString(),
                                                   errors.isEmpty() ? QString() : QStringLiteral(" · not read: ") + errors.join(QStringLiteral("; "))));
    showSample(samples_.isEmpty() ? -1 : 0);
    showMode();
    return errors;
}

void MainWindow::showSample(int k) {
    const QSignalBlocker b(tabs_);
    while (tabs_->count()) tabs_->removeTab(0);
    if (k >= 0 && k < samples_.size())
        for (const auto &r : samples_[k].regions) {
            xps::Finding::Level worst = xps::Finding::Note;
            bool any = false;
            for (const auto &f : samples_[k].findings)
                if (concerns(f, r.name)) worst = any ? std::min(worst, f.level) : f.level, any = true;
            const int t = tabs_->addTab(r.name + (any && worst == xps::Finding::Stop ? QStringLiteral(" ✕") : any && worst == xps::Finding::Warning ? QStringLiteral(" ⚠") : QString()));
            tabs_->setTabToolTip(t, r.path);
        }
    updateSummary();
    showRegion(tabs_->count() ? 0 : -1);
    if (modes_->currentRow() == Quantify) fillQuant();
    else if (modes_->currentRow() == Species) fillSpecies();
}

void MainWindow::showRegion(int k) {
    const int s = sample_->currentIndex();
    table_->setRowCount(0);
    if (s < 0 || s >= samples_.size() || k < 0 || k >= samples_[s].regions.size()) {
        plot_->clear();
        resid_->clear();
        if (modes_ && modes_->currentRow() == Compare) findings_->setHtml(compareText());
        else findings_->setHtml(s >= 0 && s < samples_.size() ? html(samples_[s].findings) : QString());   // e.g. every sheet unreadable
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
    plot_->resetView();
    plot_->setSeries(ser);
    Plot::Series res;
    for (int i : r.fitted()) res.pts << QPointF(r.be[i], (r.spec[i] - r.env[i]) / r.sigma(i));
    res.color = th.accent, res.size = 2;
    Plot::Series zero;   // the zero line over the whole window, so both plots span the same energies
    zero.pts = {QPointF(r.be.first(), 0), QPointF(r.be.last(), 0)};
    zero.color = th.muted, zero.line = true, zero.markers = false;
    resid_->setSeries(res.pts.isEmpty() ? QVector<Plot::Series>() : QVector<Plot::Series>{zero, res});
    const auto comps = r.components();
    QVector<xps::Assigned> here;   // this region's components, in the same order
    for (const auto &a : assigned_.value(s)) if (a.region == r.name) here << a;
    table_->setRowCount(comps.size());
    for (int i = 0; i < comps.size(); ++i) {
        const auto &c = comps[i];
        const QString sp = i < here.size() ? here[i].text : QString();
        const QStringList v{c.name, QString::number(c.centre, 'f', 2), QString::number(c.fwhm, 'f', 2), QString::number(c.area, 'f', 0), sp};
        for (int j = 0; j < 5; ++j) {
            auto *it = new QTableWidgetItem(v[j]);
            if (j && j < 4) it->setTextAlignment(Qt::AlignRight | Qt::AlignVCenter);
            if (j == 4 && i < here.size()) {
                QStringList tip;
                for (const auto &cd : here[i].cands)
                    tip << QStringLiteral("%1: reference %2 eV, %3 eV away").arg(xps::siteName(cd))
                               .arg(xps::speciesLibrary()[cd.species].sites[cd.site].be, 0, 'f', 1).arg(cd.dist, 0, 'f', 1);
                it->setToolTip(tip.isEmpty() ? (sp == QLatin1String("?") ? QStringLiteral("No compound in the reference library has this line at this energy.") : QString())
                                             : tip.join(QLatin1Char('\n')));
                if (sp == QLatin1String("?")) it->setForeground(QColor(0x8b, 0x94, 0x9e));
            }
            table_->setItem(i, j, it);
        }
    }
    if (modes_->currentRow() == Compare) findings_->setHtml(compareText());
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
    const bool ladder = smp.laddered();   // the finding says it; and no compounds are suggested from such peaks
    const QString why = ladder ? QString()
                        : v.startsWith(QLatin1String("Not")) ? QStringLiteral("At least one problem makes the numbers wrong as they stand (Stop). Fix those first.")
                        : v.contains(QLatin1String("care")) ? QStringLiteral("The numbers can be used, but the warnings say which parts may be off.")
                                                            : QStringLiteral("No problems found.");
    QStringList found;   // the compounds with two or more elements, and whether they agree
    for (const auto &row : species_.value(s).rows)
        if (row.checked)
            found << QStringLiteral("<span style='color:%1'>%2</span>").arg(row.level == xps::Finding::Warning ? "#d4a72c" : row.partial ? "#8b949e" : "#3fb950", row.name.toHtmlEscaped());
    const QString sp = found.isEmpty() || ladder ? QString()
        : QStringLiteral("<p style='margin:0 0 8px 0'>Likely compounds: %1 <a href='mode:%2' style='color:#4493f8'>Species…</a></p>").arg(found.join(QStringLiteral(", "))).arg(int(Species));
    summary_->setHtml((ladder ? QString() : QStringLiteral("<p style='color:#8b949e;margin:0 0 8px 0'>%1 <a href='help:levels' style='color:#4493f8'>More…</a></p>").arg(why))
                      + sp + html(smp.findings));   // every finding; the panel scrolls
}

QString MainWindow::compareText() const {
    if (samples_.size() < 2) return QStringLiteral("<span style='color:#8b949e'>Open two or more samples to compare.</span>");
    return across_.isEmpty() ? QStringLiteral("<span style='color:#8b949e'>Nothing to note across the samples.</span>") : html(across_);
}

void MainWindow::clearAll() {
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
    tables_.clear();
    estimate_.clear();
    species_.clear();
    assigned_.clear();
    applyRsf();
    showSample(-1);
    showMode();
}

void MainWindow::showMode() {
    const int m = modes_->currentRow();
    stack_->setCurrentIndex(m == Species || m >= Quantify ? 1 : 0);
    saveRsf_->setVisible(m == Estimate);
    grid_->setMaximumHeight(QWIDGETSIZE_MAX);   // Species: the list as tall as its rows, the explanations take the rest
    gridNote_->setMaximumHeight(m == Species ? QWIDGETSIZE_MAX : 200);
    if (m == Quantify) fillQuant();
    else if (m == Estimate) fillRsf();
    else if (m == Species) fillSpecies();
    else showRegion(tabs_->currentIndex());
}

namespace {
void setRow(QTableWidget *t, int r, const QStringList &v) {
    for (int j = 0; j < v.size(); ++j) {
        auto *it = new QTableWidgetItem(v[j]);
        if (j) it->setTextAlignment(Qt::AlignRight | Qt::AlignVCenter);
        t->setItem(r, j, it);
    }
}
QString num(double v, int d) { return std::isfinite(v) ? QString::number(v, 'f', d) : QStringLiteral("—"); }
}  // namespace

void MainWindow::fillQuant() {
    const int s = sample_->currentIndex();
    grid_->clear();
    grid_->setColumnCount(5);
    grid_->setHorizontalHeaderLabels({QStringLiteral("Line"), QStringLiteral("Area ÷ T"), QStringLiteral("Factor"), QStringLiteral("At.% (areas)"), QStringLiteral("At.% (table)")});
    grid_->horizontalHeader()->setSectionResizeMode(QHeaderView::Stretch);
    grid_->setRowCount(0);
    if (s < 0 || s >= samples_.size()) {
        gridNote_->clear();
        return;
    }
    const auto areas = xps::lineAreas(samples_[s]);
    const auto calc = xps::quantify(areas);
    const auto table = tables_.value(s).found ? xps::tableAt(tables_[s].entry) : QMap<QString, double>();
    double tt = 0, tc = 0;   // the table's at.% over the lines both have, scaled to the same total
    for (auto it = calc.cbegin(); it != calc.cend(); ++it) if (table.value(it.key()) > 0) tt += table[it.key()], tc += it.value();
    grid_->setRowCount(areas.size());
    int r = 0;
    for (auto it = areas.cbegin(); it != areas.cend(); ++it, ++r)
        setRow(grid_, r, {it.key(), num(it.value(), 0), xps::rsf().contains(it.key()) ? num(xps::rsf()[it.key()], 3) : QStringLiteral("none"),
                          num(calc.value(it.key(), NAN), 1), tt > 0 && table.value(it.key()) > 0 && calc.contains(it.key()) ? num(table[it.key()] / tt * tc, 1) : QStringLiteral("—")});
    QString note = tables_.value(s).found ? QStringLiteral("Table: %1. Its at.% is scaled to the lines both list.").arg(tables_[s].name.toHtmlEscaped())
                                           : QStringLiteral("No summary table for this sample.");
    QVector<xps::Finding> q;
    for (const auto &f : samples_[s].findings)
        if ((f.level != xps::Finding::Note && (f.topic == QLatin1String("unfitted") || f.topic == QLatin1String("notchecked") || f.topic == QLatin1String("edge")
                                               || f.topic == QLatin1String("weak") || f.topic == QLatin1String("transmission") || f.topic == QLatin1String("alignment") || f.topic == QLatin1String("charging")))
            || f.where.endsWith(QLatin1String("quantification")) || f.where.startsWith(QLatin1String("fit areas")) || f.where.contains(QLatin1String("oxide O"))
            || f.what.contains(QLatin1String(" in the components labelled ")) || f.what.contains(QLatin1String(" is named (")))
            q << f;
    gridNote_->setHtml(QStringLiteral("<p style='color:#8b949e'>%1</p>").arg(note) + html(q));
}

void MainWindow::fillSpecies() {
    const int s = sample_->currentIndex();
    grid_->clear();
    grid_->setColumnCount(3);
    grid_->setHorizontalHeaderLabels({QStringLiteral("Likely compound"), QStringLiteral("Found at"), QStringLiteral("Do its elements agree?")});
    grid_->horizontalHeader()->setSectionResizeMode(0, QHeaderView::ResizeToContents);
    grid_->horizontalHeader()->setSectionResizeMode(1, QHeaderView::Stretch);
    grid_->horizontalHeader()->setSectionResizeMode(2, QHeaderView::Stretch);
    grid_->setRowCount(0);
    if (s < 0 || s >= samples_.size()) {
        gridNote_->setHtml(QStringLiteral("<span style='color:#8b949e'>Open fit files to see which compounds the fitted components most likely are.</span>"));
        return;
    }
    const auto &rep = species_.value(s);
    QVector<xps::SpeciesRow> rows;   // compounds with links first, then single-element species
    for (const auto &r : rep.rows) if (r.checked) rows << r;
    for (const auto &r : rep.rows) if (!r.checked) rows << r;
    grid_->setRowCount(rows.size());
    grid_->setMaximumHeight(std::max(120, grid_->horizontalHeader()->sizeHint().height() + int(rows.size()) * grid_->verticalHeader()->defaultSectionSize() + 6));
    for (int r = 0; r < rows.size(); ++r) {
        const auto &row = rows[r];
        const QString agree = !row.checked ? QStringLiteral("one line only: nothing to compare")
                              : (row.level == xps::Finding::Warning ? QStringLiteral("No: ") : row.partial ? QStringLiteral("Not fully checked: ") : QStringLiteral("Yes: ")) + row.agreement;
        const QStringList v{row.name, row.where.join(QStringLiteral(", ")), agree};
        for (int j = 0; j < 3; ++j) {
            auto *it = new QTableWidgetItem(v[j]);
            it->setToolTip(v[j]);
            if (j == 2) it->setForeground(!row.checked || row.partial ? QColor(0x8b, 0x94, 0x9e) : row.level == xps::Finding::Warning ? QColor(0xd4, 0xa7, 0x2c) : QColor(0x3f, 0xb9, 0x50));
            grid_->setItem(r, j, it);
        }
    }
    gridNote_->setHtml(QStringLiteral("<p style='color:#8b949e;margin:0 0 6px 0'>%1 "
                                      "<a href='help:species' style='color:#4493f8'>How it works…</a></p>").arg((samples_[s].laddered() ? QString() : QStringLiteral("Suggestions from binding energy alone, never a proof. ")) + rep.reference.toHtmlEscaped())
                       + html(rep.findings));
}

void MainWindow::fillRsf() {
    grid_->clear();
    grid_->setColumnCount(5);
    grid_->setHorizontalHeaderLabels({QStringLiteral("Line"), QStringLiteral("Estimate"), QStringLiteral("± sd"), QStringLiteral("Samples"), QStringLiteral("Published")});
    grid_->horizontalHeader()->setSectionResizeMode(QHeaderView::Stretch);
    grid_->setRowCount(estimate_.size());
    for (int r = 0; r < estimate_.size(); ++r) {
        const auto &e = estimate_[r];
        setRow(grid_, r, {e.line, num(e.mean, 3), e.n > 1 ? num(e.sd, 3) : QStringLiteral("—"), QString::number(e.n), num(e.published, 3)});
    }
    saveRsf_->setEnabled(!estimate_.isEmpty());
    int n = 0;
    for (const auto &t : tables_) n += t.found;
    gridNote_->setHtml(estimate_.isEmpty()
        ? QStringLiteral("<span style='color:#8b949e'>Needs the analyst's summary table (the at.% per sample), a workbook next to the fit files. None was found for these samples.</span>")
        : QStringLiteral("<p>From %1 sample(s) with a table: area ÷ at.% per line, scaled so that F 1s (or C 1s) keeps its published factor.</p>"
                         "<p style='color:#8b949e'>A single sample gives no spread; lines with a large spread or far from the published factor point to "
                         "a fit or table problem rather than a new factor.</p>").arg(n));
}

QString MainWindow::rsfLabel() const {
    if (rsfMode_ == 1) return QStringLiteral("from ") + QFileInfo(rsfFile_).fileName() + QStringLiteral(" (the facility's for lines it lacks)");
    if (rsfMode_ == 2) return estimate_.isEmpty() ? QStringLiteral("this facility's; no estimate from these files")
                                                  : QStringLiteral("estimated from these files (the facility's for lines without an estimate)");
    return QStringLiteral("this facility's spectrometer");
}

void MainWindow::applyRsf() {
    xps::rsf() = xps::facilityRsf();
    if (rsfMode_ == 1)
        for (auto it = fileRsf_.cbegin(); it != fileRsf_.cend(); ++it) xps::rsf()[it.key()] = it.value();
    else if (rsfMode_ == 2)
        for (const auto &e : estimate_) xps::rsf()[e.line] = e.mean;
}

void MainWindow::setRsfSource(int k) {
    if (k == 1) {   // a new file every time this is picked; nothing changes unless it reads
        const QString f = QFileDialog::getOpenFileName(this, QStringLiteral("Sensitivity factors"), QSettings().value("dir").toString(), QStringLiteral("CSV (*.csv)"));
        QMap<QString, double> m;
        QString e;
        if (f.isEmpty() || !xps::readRsf(f, &m, &e)) {
            if (!f.isEmpty()) status_->setText(QStringLiteral("Not read: %1 (%2)").arg(QFileInfo(f).fileName(), e));
            rsfSource_->setCurrentIndex(rsfMode_);
            return;
        }
        fileRsf_ = m;
        rsfFile_ = f;
        rsfSource_->setToolTip(f);
    } else rsfSource_->setToolTip(QString());
    rsfMode_ = k;
    if (paths_.isEmpty()) applyRsf();
    else check();
}

void MainWindow::showHelp(const QString &topic) {
    if (!help_) {
        help_ = new QDialog(this);
        help_->setWindowTitle(QStringLiteral("What the findings mean"));
        help_->resize(720, 640);
        auto *l = new QVBoxLayout(help_);
        helpText_ = new QTextBrowser(help_);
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
    if (f.isEmpty()) return;
    QSaveFile out(f);   // the old file stays until the new one is complete
    if (!out.open(QIODevice::WriteOnly | QIODevice::Text)) {
        status_->setText(QStringLiteral("Not saved: ") + out.errorString());
        return;
    }
    QTextStream ts(&out);
    ts << QStringLiteral("LibreXPS %1 · sensitivity factors: %2\n").arg(QStringLiteral(LIBREXPS_VERSION), rsfLabel())
       << xps::reportText(samples_, across_);
    for (int k = 0; k < samples_.size(); ++k) ts << xps::speciesText(samples_[k], species_.value(k));
    ts.flush();
    if (ts.status() != QTextStream::Ok || !out.commit()) status_->setText(QStringLiteral("Not saved: ") + out.errorString());
    else status_->setText(QStringLiteral("Report saved: ") + f);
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
