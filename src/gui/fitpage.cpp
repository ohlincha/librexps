#include "gui/fitpage.h"
#include "app/plot.h"
#include "app/theme.h"
#include "core/checks.h"
#include "core/fit_texts.h"

#include <QRegularExpression>
#include <QAbstractItemView>
#include <QApplication>
#include <QCheckBox>
#include <QClipboard>
#include <QComboBox>
#include <QFileDialog>
#include <QHBoxLayout>
#include <QHeaderView>
#include <QLabel>
#include <QLineEdit>
#include <QMessageBox>
#include <QPainter>
#include <QProgressBar>
#include <QPushButton>
#include <QRadioButton>
#include <QTabBar>
#include <QStyledItemDelegate>
#include <QTableWidget>
#include <QThread>
#include <QTimer>

using namespace xps;
using namespace xps::fit;
namespace {
QLabel *head(const QString &t, QWidget *p) {
    auto *l = new QLabel(t, p);
    l->setProperty("role", "section");
    return l;
}
QColor colourOf(Verdict v) {
    const Theme &t = Theme::current();
    return v == Verdict::Good || v == Verdict::Range ? t.green : v == Verdict::DoNotUse ? t.bad : v == Verdict::None || v == Verdict::NotDetected ? t.muted : t.warn;
}
QIcon dot(const QColor &c) {
    QPixmap p(40, 40);
    p.fill(Qt::transparent);
    QPainter g(&p);
    g.setRenderHint(QPainter::Antialiasing);
    g.setPen(Qt::NoPen);
    g.setBrush(c);
    g.drawEllipse(QRectF(9, 9, 22, 22));
    return QIcon(p);
}
QString thousands(double v) { return std::isfinite(v) ? QLocale(QLocale::English).toString(v, 'f', 0) : QStringLiteral("–"); }
using texts::pm;
QString energy(double v, double e) { return fixed(v, 2) + (!std::isfinite(e) ? QString() : e < 0.005 ? QStringLiteral(" ± 0.01") : QStringLiteral(" ± ") + fixed(e, 2)); }   // eV: more digits than the scale has say nothing
QString with(const QString &v, const QString &e) { return e.isEmpty() ? v : v + QStringLiteral(" ± ") + e; }
QTableWidgetItem *put(QTableWidget *t, int r, int c, const QString &v, bool right = true) {
    auto *i = new QTableWidgetItem(v);
    i->setTextAlignment((right ? Qt::AlignRight : Qt::AlignLeft) | Qt::AlignVCenter);
    t->setItem(r, c, i);
    return i;
}
void heads(QTableWidget *t, const QStringList &h, int stretch, const QVector<int> &leftOnes) {
    t->clear(), t->setColumnCount(int(h.size())), t->setHorizontalHeaderLabels(h);
    for (int j = 0; j < h.size(); ++j) {
        t->horizontalHeader()->setSectionResizeMode(j, j == stretch ? QHeaderView::Stretch : QHeaderView::ResizeToContents);
        t->horizontalHeaderItem(j)->setTextAlignment((leftOnes.contains(j) ? Qt::AlignLeft : Qt::AlignRight) | Qt::AlignVCenter);
    }
}
class Rows : public QStyledItemDelegate {   // the selected row; the theme's rule for cells hides a background set on them
public:
    using QStyledItemDelegate::QStyledItemDelegate;
    void paint(QPainter *g, const QStyleOptionViewItem &o, const QModelIndex &i) const override {
        if (const QVariant c = i.data(Qt::UserRole); c.isValid()) g->fillRect(o.rect, c.value<QColor>());
        QStyledItemDelegate::paint(g, o, i);
    }
};
QString tieText(const Fit &f, int k, int q) {   // the tie with its number: "Peak 1 + 1.40 eV", "0.50 × peak 1"; empty without one
    const Peak &p = f.model.peaks[k];
    for (int j = 0; j < f.model.peaks.size(); ++j) {
        const Peak &o = f.model.peaks[j];
        if (p.p[q].tie != o.name || !p.p[q].tieRegion.isEmpty() || j == k) continue;
        const QString n = QString::number(numberOf(f, j));
        if (q == Centre) return QStringLiteral("Peak %1 %2 %3 eV").arg(n, p.top < o.top ? QStringLiteral("−") : QStringLiteral("+"), fixed(std::abs(p.top - o.top), 2));
        const double by = o.p[q].value > 0 ? p.p[q].value / o.p[q].value : p.p[q].by;
        return q == Fwhm && std::abs(by - 1) < 5e-4 ? QStringLiteral("As peak %1").arg(n) : QStringLiteral("%1 × peak %2").arg(fixed(by, 2), n);
    }
    return QString();
}
QString nameOf(const Peak &p) { return (p.line == QLatin1String("not assigned") ? QString() : p.line + QStringLiteral(", ")) + fixed(p.top, 1) + QStringLiteral(" eV"); }   // Cu 3p, 75.1 eV
QString tieTip(const Fit &f, int k, int q) {   // the same with the line and energy of the other peak
    const QString t = tieText(f, k, q);
    for (const Peak &o : f.model.peaks) if (!t.isEmpty() && o.name == f.model.peaks[k].p[q].tie) return t + QStringLiteral(" (peak %1: %2)").arg(numberOf(f, int(&o - f.model.peaks.constData()))).arg(nameOf(o));
    return t;
}
int components(const Fit &f) { return int(f.model.peaks.size()); }
}  // namespace

FitPage::FitPage(QWidget *parent) : QWidget(parent) {
    // left: which model, which background
    left_ = new QWidget;
    auto *lv = new QVBoxLayout(left_);
    lv->setContentsMargins(0, 10, 0, 0), lv->setSpacing(6);
    modelBox_ = new QWidget(left_);
    auto *mv = new QVBoxLayout(modelBox_);
    mv->setContentsMargins(0, 0, 0, 8), mv->setSpacing(6);
    mv->addWidget(head(QStringLiteral("MODEL"), modelBox_));
    proposed_ = new QRadioButton(QStringLiteral("Proposed"), modelBox_), other_ = new QRadioButton(modelBox_), file_ = new QRadioButton(QStringLiteral("From the file"), modelBox_);
    edit_ = new QRadioButton(QStringLiteral("Edited"), modelBox_);
    both_ = new QCheckBox(QStringLiteral("Side by side"), modelBox_);
    proposed_->setChecked(true), both_->setChecked(true);
    file_->setToolTip(QStringLiteral("The peaks fitted and stored in the file"));
    other_->setToolTip(QStringLiteral("Use this model instead"));
    for (QWidget *w : std::initializer_list<QWidget *>{proposed_, other_, file_, edit_, both_}) mv->addWidget(w);
    backBox_ = new QWidget(left_);
    auto *bv = new QVBoxLayout(backBox_);
    bv->setContentsMargins(0, 0, 0, 0), bv->setSpacing(6);
    bv->addWidget(head(QStringLiteral("BACKGROUND"), backBox_));
    back_ = new QComboBox(backBox_);
    for (const auto &[text, id] : {std::pair{"Shirley", "shirley"}, {"Shirley, static", "shirley-static"}, {"Linear", "linear"}, {"Tougaard", "tougaard"}}) back_->addItem(QLatin1String(text), QLatin1String(id));
    bv->addWidget(back_);
    peakBox_ = new QWidget(left_);
    auto *pg = new QGridLayout(peakBox_);
    pg->setContentsMargins(0, 8, 0, 0), pg->setSpacing(6), pg->setColumnStretch(1, 1);
    pg->addWidget(peakHead_ = head(QString(), peakBox_), 0, 0, 1, 2);
    for (int k = 0; k < 3; ++k) {
        pg->addWidget(new QLabel(QLatin1String(k == 0 ? "Position" : k == 1 ? "FWHM" : "Area"), peakBox_), 1 + 2 * k, 0);
        pg->addWidget(how_[k] = new QComboBox(peakBox_), 1 + 2 * k, 1), pg->addWidget(value_[k] = new QLineEdit(peakBox_), 2 + 2 * k, 1);
        how_[k]->setSizeAdjustPolicy(QComboBox::AdjustToMinimumContentsLengthWithIcon), how_[k]->setMinimumContentsLength(6);
        if (k == 1) pg->itemAtPosition(3, 0)->widget()->setToolTip(QStringLiteral("Full width at half maximum"));
        value_[k]->setToolTip(QLatin1String(k == 2 ? "cps eV" : "eV"));
        connect(how_[k], &QComboBox::activated, this, [this, k](int i) { setParam(k, i); });
        connect(value_[k], &QLineEdit::editingFinished, this, [this, k] { if (value_[k]->isModified()) value_[k]->setModified(false), setParam(k, 1); });
    }
    for (int k = 0; k < 2; ++k) {   // the partner of a doublet
        pg->addWidget(pairName_[k] = new QLabel(QLatin1String(k ? "Ratio" : "Splitting"), peakBox_), 7 + k, 0), pg->addWidget(pair_[k] = new QLineEdit(peakBox_), 7 + k, 1);
        pair_[k]->setToolTip(QLatin1String(k ? "Area of the partner ÷ area of this peak" : "Distance to the partner at higher energy (eV)"));
        connect(pair_[k], &QLineEdit::editingFinished, this, [this, k] { if (pair_[k]->isModified()) pair_[k]->setModified(false), setPair(k); });
    }
    peakBox_->setStyleSheet(QStringLiteral("QLineEdit { font-size: 14px; padding: 0 8px; } QComboBox { padding: 0 2px 0 8px; font-size: 13px; } QComboBox::drop-down { width: 0; border: 0; }"));   // room for "Peak 1 + 1.40 eV"
    lv->addWidget(modelBox_), lv->addWidget(backBox_), lv->addWidget(peakBox_);
    // centre
    auto *cv = new QVBoxLayout(this);
    cv->setContentsMargins(0, 0, 0, 0), cv->setSpacing(4);
    tabs_ = new QTabBar(this);
    tabs_->setObjectName(QStringLiteral("fitTabs")), tabs_->setExpanding(false), tabs_->setDrawBase(false);
    cv->addWidget(tabs_, 0, Qt::AlignLeft);
    message_ = new QLabel(this);
    message_->setAlignment(Qt::AlignCenter), message_->setWordWrap(true);
    progress_ = new QProgressBar(this);
    progress_->setTextVisible(false), progress_->setFixedSize(320, 8);
    cancel_ = new QPushButton(QStringLiteral("Cancel"), this);
    cv->addStretch(1), cv->addWidget(message_), cv->addWidget(progress_, 0, Qt::AlignHCenter), cv->addWidget(cancel_, 0, Qt::AlignHCenter), cv->addStretch(1);
    view_ = new QWidget(this);
    auto *vv = new QVBoxLayout(view_);
    vv->setContentsMargins(0, 0, 0, 0), vv->setSpacing(4);
    auto *pair = new QHBoxLayout;
    for (int k = 0; k < 2; ++k) {
        auto *w = new QWidget(view_);
        auto *pv = new QVBoxLayout(w);
        pv->setContentsMargins(0, 0, 0, 0), pv->setSpacing(0);
        title_[k] = new QLabel(w), plot_[k] = new Plot(w), resid_[k] = new Plot(w);
        Plot *a = plot_[k], *b = resid_[k];
        a->setReverseX(true), b->setReverseX(true), b->setInteractionEnabled(false);
        a->setLabels(QString(), QStringLiteral("Intensity (cps)")), b->setLabels(QStringLiteral("Binding energy (eV)"), QStringLiteral("Residual (σ)"));
        b->setYBand(true, -2, 2, QStringLiteral("±2σ of the counting noise")), b->setMinYSpan(8), b->setFixedHeight(148);
        a->setFixedLeftMargin(96), b->setFixedLeftMargin(96);
        connect(a, &Plot::xRangeChanged, b, [b](double lo, double hi) { b->lockX(lo, hi); });
        pv->addWidget(title_[k]), pv->addWidget(a, 1), pv->addWidget(b);
        pair->addWidget(w, 1);
        if (k) second_ = w;
    }
    vv->addLayout(pair, 1);
    scale_ = new QLabel(view_);
    auto *tools = new QHBoxLayout;
    add_ = new QPushButton(QStringLiteral("Add peak"), view_), remove_ = new QPushButton(QStringLiteral("Remove"), view_), undoButton_ = new QPushButton(QStringLiteral("Undo"), view_);
    add_->setCheckable(true);
    tools->addWidget(scale_, 0, Qt::AlignVCenter), tools->addStretch(1);
    for (QPushButton *b : {add_, remove_, undoButton_}) tools->addWidget(b);
    vv->addLayout(tools);
    connect(add_, &QPushButton::toggled, this, [this](bool on) {
        adding_ = on, plot_[0]->setGripsOn(!on), plot_[0]->setCursor(on ? Qt::CrossCursor : Qt::ArrowCursor);
        add_->setText(on ? QStringLiteral("Click in the plot") : QStringLiteral("Add peak"));
    });
    connect(remove_, &QPushButton::clicked, this, [this] { removePeak(); });
    connect(undoButton_, &QPushButton::clicked, this, [this] { undo(); });
    connect(plot_[0], &Plot::clicked, this, [this](QPointF at) { clickPlot(at); });
    connect(plot_[0], &Plot::noteClicked, this, [this](const QString &name) { if (!adding_) select(name); });
    connect(plot_[0], &Plot::gripMoved, this, [this](const QString &id, QPointF to) {
        const Fit *f = shown();
        if (!f) return;
        if (id == QLatin1String("top")) moveTop(to);
        else if (id == QLatin1String("lo")) setRange(to.x(), f->be.last());
        else setRange(f->be.first(), to.x());
    });
    connect(plot_[0], &Plot::gripReset, this, [this](const QString &id) {
        if (id == QLatin1String("top") || kind() != Edited || !shown()) return;
        if (const auto r = range_.constFind(now()->data[line_].name); r != range_.cend()) setRange(r->first, r->second);
    }, Qt::QueuedConnection);
    table_ = new QTableWidget(view_);
    table_->verticalHeader()->hide(), table_->verticalHeader()->setDefaultSectionSize(26), table_->verticalHeader()->setMinimumSectionSize(20);
    table_->setEditTriggers(QAbstractItemView::NoEditTriggers), table_->setSelectionMode(QAbstractItemView::NoSelection), table_->setFocusPolicy(Qt::NoFocus);
    table_->horizontalHeader()->setMinimumSectionSize(18), table_->setShowGrid(false), table_->setWordWrap(false), table_->setFrameShape(QFrame::NoFrame);
    table_->setStyleSheet(QStringLiteral("QTableWidget { font-size: 13px; } QTableWidget::item { padding: 0 1px; } QHeaderView, QHeaderView::section { background: transparent; } QHeaderView::section { padding: 4px 3px; font-size: 12px; }"));
    table_->setItemDelegate(new Rows(table_));
    vv->addWidget(table_);
    connect(table_, &QTableWidget::cellClicked, this, [this](int row, int) {
        const Fit *f = shown();
        if (f && !second_->isVisible() && row < f->model.peaks.size()) select(f->model.peaks[byEnergy(*f)[row]].name);
    });
    notes_ = new QLabel(view_);
    notes_->setObjectName(QStringLiteral("peakNotes")), notes_->setWordWrap(true), notes_->setTextFormat(Qt::RichText), notes_->setStyleSheet(QStringLiteral("font-size: 13px"));
    vv->addWidget(notes_);
    footer_ = new QLabel(texts::footer(), view_);
    footer_->setWordWrap(true);
    vv->addWidget(footer_);
    cv->addWidget(view_, 100);
    // right: the three answers
    right_ = new QWidget;
    auto *rv = new QVBoxLayout(right_);
    rv->setContentsMargins(0, 6, 0, 0), rv->setSpacing(12);
    for (int k = 0; k < 3; ++k) {
        box_[k] = new QFrame(right_);
        box_[k]->setObjectName(QStringLiteral("answer"));
        auto *v = new QVBoxLayout(box_[k]);
        v->setContentsMargins(11, 0, 0, 0), v->setSpacing(2);
        v->addWidget(head(k == 0 ? QStringLiteral("THIS FIT") : k == 1 ? QStringLiteral("AMOUNTS (at.%)") : QStringLiteral("SPECIES"), box_[k]));
        word_[k] = new QLabel(box_[k]), text_[k] = new QLabel(box_[k]), todo_[k] = new QLabel(box_[k]);
        for (QLabel *l : {word_[k], text_[k], todo_[k]}) l->setWordWrap(true), v->addWidget(l);
        connect(text_[k], &QLabel::linkActivated, this, [this](const QString &line) {
            for (int i = 0; now() && i < now()->data.size(); ++i) if (now()->data[i].name == line) tabs_->setCurrentIndex(i);
        });
        rv->addWidget(box_[k]);
    }
    auto *row = new QHBoxLayout;
    save_ = new QPushButton(QStringLiteral("Save fit…"), right_), copy_ = new QPushButton(QStringLiteral("Copy table"), right_);
    row->addWidget(save_), row->addWidget(copy_), row->addStretch(1);
    rv->addLayout(row);

    timer_ = new QTimer(this);
    connect(timer_, &QTimer::timeout, this, [this] {
        const int n = finished_ ? finished_->load() : 0;
        progress_->setValue(n);
        message_->setText(QStringLiteral("Fitting: %1 of %2 lines done").arg(n).arg(progress_->maximum()));
    });
    connect(cancel_, &QPushButton::clicked, this, [this] {   // back to the fit before, with its background
        stop(), given_[kind()] = before_[kind()];
        if (kind() == Edited && cancelled_) std::exchange(cancelled_, nullptr)();
        show(line_), emit changed();
    });
    connect(tabs_, &QTabBar::currentChanged, this, [this](int i) { if (!running()) show(i); });
    connect(file_, &QRadioButton::toggled, this, [this] { if (!now()) run(); else show(line_); });
    connect(edit_, &QRadioButton::toggled, this, [this] { if (!now()) run(); else show(line_); });
    connect(proposed_, &QRadioButton::clicked, this, [this] { choose(false); });
    connect(other_, &QRadioButton::clicked, this, [this] { choose(true); });
    connect(both_, &QCheckBox::toggled, this, [this] { show(line_); });
    connect(back_, &QComboBox::activated, this, [this](int k) {
        const int i = tabs_->currentIndex();
        if (!now() || i < 0) return;
        Model m = now()->fits[i].fit.model;
        if (m.back.type == back_->itemData(k).toString()) return;
        m.back = Background();
        m.back.type = back_->itemData(k).toString();
        if (m.back.type == QLatin1String("linear")) m.back.p[Slope].fixed = false;
        if (kind() == Edited) { edit([back = m.back](Model &x) { x.back = back; }); return; }
        given_[kind()][now()->data[i].name] = m;
        run();
    });
    connect(copy_, &QPushButton::clicked, this, [this] {   // of the models chosen
        if (!now()) return;
        const SampleFit f = seen(-1);
        QApplication::clipboard()->setText(table(f) + QLatin1Char('\n') + notes(f));
    });
    connect(save_, &QPushButton::clicked, this, [this] {
        if (!now()) return;
        QString p = QFileDialog::getSaveFileName(this, QStringLiteral("Save fit"), now()->sample + QStringLiteral(" fit.json"), QStringLiteral("LibreXPS fit (*.json)")), why;
        if (!p.isEmpty() && !saveTo(p, &why)) QMessageBox::warning(this, QStringLiteral("Save fit"), why);
    });
    show(-1);
}
FitPage::~FitPage() { stop(); }

FitPage::Kind FitPage::kind() const { return edit_->isChecked() ? Edited : file_->isChecked() ? FromFile : Proposed; }
const SampleFit *FitPage::now() const { return fits_[kind()].get(); }
bool FitPage::chosen(const QString &line) const { return kind() == Proposed && chosen_.contains(line); }   // from the file: the choice is its first model
SampleFit FitPage::seen(int line, bool other) const {
    if (kind() == Proposed && seenOf_ != fits_[kind()]) seenOf_ = fits_[kind()], seenAs_.clear();
    SampleFit f = *now();
    QVector<int> take;
    for (int i = 0; i < f.fits.size(); ++i) if (i != line && chosen(f.data[i].name)) take << i;
    if (other) take << line;
    QString key;
    for (int i : take) {
        if (!f.fits[i].undecided) continue;
        key += QString::number(i) + QLatin1Char(' ');
        const auto had = seenAs_.constFind(key);
        f = had != seenAs_.constEnd() ? *had : *seenAs_.insert(key, otherModel(f, i));
    }
    return f;
}
void FitPage::choose(bool other) {
    if (!now() || line_ < 0 || line_ >= now()->data.size()) return;
    const QString line = now()->data[line_].name;
    if (other) chosen_ << line; else chosen_.remove(line);
    show(line_);
}
bool FitPage::saveTo(const QString &path, QString *why) {
    if (!now()) return false;
    const SampleFit f = seen(-1);   // the model chosen is the result, the other one the alternative
    return save(path, {f}, why);
}

void FitPage::stop() {
    if (!worker_) return;
    *stop_ = true;
    worker_->wait();   // the engine returns within 0.1 s
    worker_->deleteLater(), worker_ = nullptr;
    timer_->stop();
}
void FitPage::forget() {
    stop();
    for (int k = 0; k < 3; ++k) fits_[k].reset(), given_[k].clear(), before_[k].clear();
    undo_.clear(), cancelled_ = nullptr, peak_.clear(), add_->setChecked(false), chosen_.clear(), has_ = false, line_ = 0;
    { const QSignalBlocker a(file_), b(proposed_); proposed_->setChecked(true); }
    show(-1);
}
void FitPage::setSample(const Sample *s) {
    if (!s) return forget();
    if (has_ && s->name == sample_.name && s->file == sample_.file) {
        if (std::exchange(stale_, false)) run();
        return;
    }
    forget();
    sample_ = lineNames(*s), has_ = true, stale_ = false;
    if (saved()) { const QSignalBlocker a(file_); file_->setChecked(true); }   // our own file opens with the fit saved in it
    run();
}
bool FitPage::saved() const { return !sample_.regions.isEmpty() && isFitFile(sample_.regions[0].path); }
void FitPage::factorsChanged() {
    stop();
    fits_[0].reset(), fits_[1].reset(), fits_[2].reset(), stale_ = true;
    show(line_);
}
void FitPage::run(const QSet<QString> &edited) {
    if (!has_) return;
    stop();
    const Kind k = kind();
    const auto before = edited.isEmpty() ? nullptr : base_ ? base_ : fits_[k];
    base_.reset();
    const bool own = k == Proposed || (k == Edited && edited_.own);
    QMap<QString, Model> models = given_[k], others;
    if (k == Edited) others = edited_.others;
    if (k == FromFile && saved()) {   // our own file holds the whole model, not only its curves
        QMap<QString, Model> mine, second;
        QVector<Sample> all;
        QString why;
        const QString path = sample_.regions[0].path;
        if (loadFits(path, &all, &why) && all.size() == 1 && loadModels(path, &mine, &why, &second))
            for (auto i = mine.cbegin(); i != mine.cend(); ++i) {
                if (models.contains(i.key())) continue;
                models[i.key()] = i.value();
                if (second.contains(i.key())) others[i.key()] = second[i.key()];
            }
    }
    stop_ = std::make_shared<std::atomic_bool>(false), finished_ = std::make_shared<std::atomic_int>(0);
    progress_->setRange(0, std::max(1, int(sample_.regions.size())));
    auto result = std::make_shared<SampleFit>();
    worker_ = QThread::create([s = sample_, models, others, own, before, edited, stop = stop_, finished = finished_, result] { *result = fitSample(s, models, own, QString(), stop.get(), finished.get(), others, before.get(), edited); while (hold && !stop->load()) QThread::msleep(5); });
    QThread *mine = worker_;
    connect(worker_, &QThread::finished, this, [this, mine, result, k] {
        if (mine != worker_) return;   // cancelled meanwhile
        worker_->deleteLater(), worker_ = nullptr;
        timer_->stop();
        done(*result, k);
    });
    worker_->start();
    timer_->start(200);
    show(line_);
    message_->setText(QStringLiteral("Fitting: 0 of %1 lines done").arg(progress_->maximum())), progress_->setValue(0);
    emit changed();
}
void FitPage::done(const SampleFit &f, Kind k) {
    fits_[k] = std::make_shared<const SampleFit>(f), before_[k] = given_[k], cancelled_ = nullptr;
    show(line_);
    emit changed();
}
void FitPage::redraw() { show(line_); }

void FitPage::show(int line) {
    const SampleFit *s = running() ? nullptr : now();
    const Theme &t = Theme::current();
    if (s) seen_ = seen(-1);
    {   // the lines, each with the worst of its three answers
        const QSignalBlocker b(tabs_);
        while (tabs_->count()) tabs_->removeTab(0);
        for (int i = 0; s && i < s->data.size(); ++i) {
            const FitAnswers a = answers(seen_, i);
            tabs_->addTab(s->data[i].name);
            for (const FitAnswer *x : {&a.species, &a.amounts, &a.fit}) {
                const bool red = x->verdict == Verdict::DoNotUse || x->verdict == Verdict::None;
                if (!red && (x->verdict == Verdict::Good || x->verdict == Verdict::Range || x->verdict == Verdict::NotDetected || x->verdict == Verdict::Several ||   // open names change no number: said on the page, no dot
                     (!tabs_->tabToolTip(i).isEmpty() && tabs_->tabData(i).toBool()))) continue;
                tabs_->setTabIcon(i, dot(red ? t.bad : t.warn)), tabs_->setTabData(i, red);
                tabs_->setTabToolTip(i, texts::topic(x->topic) + QStringLiteral(": ") + x->heading + QStringLiteral(". ") + x->text.section(QStringLiteral(". "), 0, 1));
            }
        }
        if (s) tabs_->setCurrentIndex(line = line_ = std::clamp(line, 0, std::max(0, tabs_->count() - 1)));
    }
    const bool any = s && line >= 0 && line < s->fits.size(), good = any && s->fits[line].fit.ok, open = good && seen_.fits[line].undecided;
    tabs_->setVisible(s), view_->setVisible(any), right_->setVisible(any);
    progress_->setVisible(running()), cancel_->setVisible(running()), message_->setVisible(!any);
    const bool stored = std::any_of(sample_.regions.cbegin(), sample_.regions.cend(), [](const Region &r) { return r.hasFit(); });
    left_->setVisible(has_), left_->setEnabled(!running());
    const bool some = s && std::any_of(s->fits.cbegin(), s->fits.cend(), [](const Proposal &p) { return p.fit.ok; });   // else there is nothing to save or copy
    save_->setEnabled(some), copy_->setEnabled(some);
    edit_->setVisible(fits_[Edited] || kind() == Edited), peakBox_->hide();
    file_->setVisible(stored), other_->setVisible(open && kind() == Proposed), both_->setVisible(open), backBox_->setVisible(good);
    message_->setStyleSheet(QStringLiteral("color: %1; font-size: 15px").arg(t.muted.name()));
    if (!running() && !any) message_->setText(has_ ? QStringLiteral("Stopped. “Fit again” starts from the beginning.") : QStringLiteral("Open files with XPS scans."));
    if (!any) return;
    const FitAnswers a = answers(seen_, line);   // of the model shown, with its numbers
    int k = 0;
    for (const FitAnswer *x : {&a.fit, &a.amounts, &a.species}) {
        const QString c = colourOf(x->verdict).name();
        QString text = x->text.toHtmlEscaped();
        QString todo = x->remedy;
        for (QString *q : {&text, &todo}) q->replace(QStringLiteral("/₂"), QStringLiteral("\u2060/\u2060₂")).replace(QStringLiteral("at.%"), QStringLiteral("at.\u2060%"));   // never on two lines
        if (!x->link.isEmpty()) text.replace(text.indexOf(x->link), x->link.size(), QStringLiteral("<a href='%1' style='color:%2'>%1</a>").arg(x->link, t.accent.name()));
        box_[k]->setVisible(x->verdict != Verdict::None || k == 0 || !x->text.isEmpty());
        box_[k]->setStyleSheet(QStringLiteral("QFrame#answer { border: 0; border-left: 4px solid %1; }").arg(c));
        word_[k]->setText(x->heading), word_[k]->setStyleSheet(QStringLiteral("color: %1; font-size: 17px; font-weight: 700").arg(c));
        text_[k]->setText(text), text_[k]->setToolTip(x->tip), text_[k]->setStyleSheet(QStringLiteral("font-size: 13px"));
        todo_[k]->setText(todo), todo_[k]->setVisible(!x->remedy.isEmpty()), todo_[k]->setStyleSheet(QStringLiteral("color: %1; font-size: 13px").arg(t.accent.name()));
        ++k;
    }
    QTimer::singleShot(0, right_, [this] {   // the scroll area around the answers has measured them before the new text was laid out: a text would lose its last line
        for (QWidget *w = right_; w && w->layout(); w = w->parentWidget()) w->layout()->invalidate(), w->updateGeometry();
    });
    for (QWidget *w : std::initializer_list<QWidget *>{resid_[0], table_, notes_, footer_, scale_, add_, remove_, undoButton_}) w->setVisible(good);
    plot_[0]->setLabels(good ? QString() : QStringLiteral("Binding energy (eV)"), QStringLiteral("Intensity (cps)"));   // else it stands under the residual
    if (!good) {   // the data alone
        second_->hide(), title_[0]->hide();
        Fit none;
        none.be = s->data[line].be;
        curves(plot_[0], resid_[0], none, line);
        return;
    }
    const SampleFit pair = seen(line);
    const Proposal &p = pair.fits[line];   // its two models, with the models chosen of the other lines
    proposed_->setText(open ? QStringLiteral("Proposed: %1 peaks").arg(components(p.fit)) : QStringLiteral("Proposed"));
    other_->setText(QStringLiteral("Also possible: %1 peaks").arg(components(p.other)));
    const bool take = open && chosen(s->data[line].name), both = open && both_->isChecked();
    const Fit &f = seen_.fits[line].fit;
    if (kind() == Proposed) {
        const QSignalBlocker b1(proposed_), b2(other_), b3(file_);
        (take ? other_ : proposed_)->setChecked(true);
    }
    back_->setCurrentIndex(back_->findData(f.model.back.type));
    second_->setVisible(both), title_[0]->setVisible(both);
    if (both || std::none_of(f.model.peaks.cbegin(), f.model.peaks.cend(), [&](const Peak &k) { return k.name == peak_; })) peak_.clear();
    if (both) add_->setChecked(false);
    add_->setVisible(!both), remove_->setVisible(!both), undoButton_->setVisible(!both);   // side by side is for looking
    remove_->setEnabled(!peak_.isEmpty() && f.model.peaks.size() > 1), undoButton_->setEnabled(kind() == Edited && !undo_.isEmpty());
    showPeak(f);
    curves(plot_[0], resid_[0], both ? p.fit : f, line);
    if (both) {
        curves(plot_[1], resid_[1], p.other, line);
        const QString one = QStringLiteral("<b>%1 peaks%2</b> &nbsp; reduced χ² %3");
        const QString first = kind() == FromFile ? QStringLiteral(" (from the file)") : QStringLiteral(" (proposed)");
        title_[0]->setText(one.arg(components(p.fit)).arg(first, texts::chiValue(p.fit.chi2r))), title_[1]->setText(one.arg(components(p.other)).arg(take ? QStringLiteral(" (chosen)") : QString(), texts::chiValue(p.other.chi2r)));
        table_->setColumnHidden(9, false), notes_->hide(), fillBoth(line);
    } else fillTable(f, line);
    int h = table_->horizontalHeader()->sizeHint().height() + 4;
    for (int i = 0; i < table_->rowCount(); ++i) h += table_->rowHeight(i);
    table_->setFixedHeight(h);
    footer_->setText(footer(seen_)), footer_->setToolTip((texts::footer() + QLatin1Char('\n') + measured100(seen_)).trimmed());
    scale_->setText(reference(seen_)), scale_->setStyleSheet(QStringLiteral("color: %1; font-size: 12px").arg(t.muted.name())), footer_->setStyleSheet(scale_->styleSheet());
}

void FitPage::curves(Plot *plot, Plot *resid, const Fit &f, int line) {
    const Theme &t = Theme::current();
    const Region &r = now()->data[line];
    Plot::Series sum, back, points, miss;
    points.color = t.text, points.size = 1.7, points.label = QStringLiteral("Data");
    sum.color = t.accent, sum.line = true, sum.markers = false, sum.label = QStringLiteral("Sum");
    back.color = t.muted, back.line = true, back.markers = false, back.label = QStringLiteral("Background");
    miss.color = t.accent, miss.size = 1.6;
    QMap<double, double> counts;
    for (int i = 0; i < r.be.size(); ++i) counts[r.be[i]] = r.spec[i];
    for (int i = 0; i < f.be.size(); ++i) {
        if (f.ok) sum.pts << QPointF(f.be[i], f.env[i]), back.pts << QPointF(f.be[i], f.bg[i]);
        const auto c = counts.constFind(f.be[i]);
        if (c == counts.cend()) continue;
        if (f.noise.value(i) > 0) miss.pts << QPointF(f.be[i], (*c - f.env[i]) / f.noise[i]);
    }
    for (auto c = counts.cbegin(); c != counts.cend(); ++c) {   // those outside the range are not fitted
        points.pts << QPointF(c.key(), *c);
        points.faded << (!f.be.isEmpty() && (c.key() < f.be.first() || c.key() > f.be.last()));
    }
    plot->setGrips({}), plot->setTips({}), plot->setYFrom(-INFINITY, INFINITY);
    if (!f.ok) {
        plot->setSeries({points}), plot->setNotes({}), resid->setSeries({});
        if (const auto [lo, hi] = std::minmax_element(f.be.cbegin(), f.be.cend()); !f.be.isEmpty()) plot->lockX(*lo, *hi);
        return;
    }
    QVector<Plot::Series> all{back};
    QVector<Plot::Note> names;
    QVector<Plot::Tip> tips;
    int n = 0;
    for (int k : byEnergy(f)) {
        Plot::Series c;
        c.color = t.series(++n), c.line = true, c.markers = false;
        if (!peak_.isEmpty() && f.model.peaks[k].name != peak_) c.color.setAlpha(90);   // the selected one stands out
        QPointF high(0, -1);
        double most = -INFINITY;
        for (int i = 0; i < f.be.size(); ++i) {
            c.pts << QPointF(f.be[i], f.bg[i] + f.curves[k][i]);
            if (f.curves[k][i] > most) most = f.curves[k][i], high = c.pts.last();   // of the peak itself: the background can rise faster than a weak peak falls
        }
        if (const double top = f.model.peaks[k].top; std::isfinite(top)) high.setX(std::clamp(top, high.x() - 0.2, high.x() + 0.2));   // between two points
        if (const Peak &p = f.model.peaks[k]; p.split > 0 && p.ratio > 0) {   // the second maximum of a doublet, where there is one
            const auto &y = f.curves[k];
            for (int i = 2; i + 2 < y.size(); ++i) if (std::abs(f.be[i] - p.top - p.split) < 0.3 * p.split && y[i] > y[i - 1] && y[i] >= y[i + 1] && y[i] > y[i - 2] && y[i] > y[i + 2]) {
                tips << Plot::Tip{c.pts[i], texts::secondMaximum(n, p.line, f.be[i])};
                break;
            }
        }
        if (noArea(f.model.peaks[k])) for (int i = 1; i < f.be.size(); ++i) if (std::abs(f.be[i] - f.model.peaks[k].top) < std::abs(high.x() - f.model.peaks[k].top)) high = QPointF(f.be[i], f.env[i]);   // no maximum of its own: at its energy
        all << c;
        Plot::Note a;
        a.kind = Plot::Note::Label, a.from = high, a.color = t.series(n), a.id = f.model.peaks[k].name, a.title = QStringLiteral("%1 %2").arg(n).arg(peakText(*now(), line, f, k).label);
        names << a;
    }
    all << sum << points;
    plot->setTips(tips);
    plot->setSeries(all), plot->setNotes(names), resid->setSeries({miss});
    if (f.be.isEmpty() || counts.isEmpty()) return;
    // the range fitted and a third of it on either side, so that its ends can be pulled outwards (again and again, up to the
    // ends of the scan); a taller line beside it runs out of the plot
    const double by = 0.02 * (counts.lastKey() - counts.firstKey()), side = 0.33 * (f.be.last() - f.be.first());
    plot->setYFrom(f.be.first(), f.be.last());
    for (Plot *p : {plot, resid}) p->lockX(std::max(counts.firstKey() - by, f.be.first() - side), std::min(counts.lastKey() + by, f.be.last() + side));
    if (second_->isVisibleTo(view_)) return;   // side by side is for looking
    QVector<Plot::Grip> grips;
    for (const bool low : {true, false}) {
        Plot::Grip g;
        g.at = QPointF(low ? f.be.first() : f.be.last(), 0), g.color = t.accent, g.id = QLatin1String(low ? "lo" : "hi");
        g.tip = QStringLiteral("End of the fitted range. Drag to move; double click: the range before editing");
        grips << g;
    }
    for (int k = 0; k < f.model.peaks.size(); ++k) if (f.model.peaks[k].name == peak_ && !peak_.isEmpty()) {
        Plot::Grip g;
        g.kind = Plot::Grip::Spot, g.at = top_ = names[numberOf(f, k) - 1].from, g.color = names[numberOf(f, k) - 1].color, g.id = QStringLiteral("top");
        g.tip = QStringLiteral("Drag to set new start values. Fixed values move and stay fixed");
        grips << g;
    }
    plot->setGrips(grips);
}

void FitPage::fillTable(const Fit &f, int line) {
    const Theme &t = Theme::current();
    const QString name = seen_.data[line].name, own = base(name);
    heads(table_, {QString(), QStringLiteral("Line"), QStringLiteral("Shape"), QStringLiteral("Compound or state"), QStringLiteral("Position (eV)"), QStringLiteral("FWHM (eV)"), QStringLiteral("Area (cps eV)"), partOnly(seen_).isEmpty() ? QStringLiteral("at.% of\nsample ± fit") : QStringLiteral("at.% of\n") + partOnly(seen_) + QStringLiteral(" ± fit"), QStringLiteral("Share\nof line"), QStringLiteral("Note")}, 3, {0, 1, 2, 3, 9});
    for (const auto &[c, tip] : {std::pair{1, "The line whose amount this peak belongs to"}, {4, "Binding energy of the maximum; in a doublet of the stronger peak"}, {5, "Full width at half maximum"}, {6, "Above the background; in a doublet both peaks together"}, {7, "At.% of the element in the whole sample. 100 % = all elements fitted"}, {8, "Percent of the area of the line named in the row (all its peaks in this scan)"}, {3, "From the energy and the other lines of the sample"}}) table_->horizontalHeaderItem(c)->setToolTip(QLatin1String(tip));
    const QVector<Foreign> others = foreign(seen_, line, f);
    const int totals = 1 + int(std::count_if(others.cbegin(), others.cend(), [](const Foreign &o) { return !o.same; }));
    table_->clearSpans(), table_->setRowCount(components(f) + totals);
    QMap<int, int> shares;   // of each line its own 100 %
    for (int k : byEnergy(f)) {
        const QString l = f.model.peaks[k].line;
        QVector<int> of;
        QVector<double> x;
        double sum = 0;
        for (int j = 0; j < components(f); ++j) if (f.model.peaks[j].line == l) of << j, sum += f.model.peaks[j].p[Area].value;
        for (int j : of) x << f.model.peaks[j].p[Area].value / sum;
        for (int j = 0; j < of.size(); ++j) shares[of[j]] = int(std::lround(100 * x[j]));
        const PeakText w = peakText(seen_, line, f, k);
    }
    int r = 0;
    const bool lost = answers(seen_, line).amounts.verdict == Verdict::DoNotUse, wrong = f.misses() || lost;   // its ± would say nothing
    const bool miss = f.misses();   // the peaks are not those of the data: no ±, no amount and no share of a single one
    for (int k : byEnergy(f)) {
        const Peak &p = f.model.peaks[k];
        const PeakText w = peakText(seen_, line, f, k);
        const auto tied = [&](int q, double v, double e, int d) {   // follows another peak: "= peak 2"
            for (int j = 0; j < f.model.peaks.size(); ++j) if (!p.p[q].tie.isEmpty() && p.p[q].tieRegion.isEmpty() && f.model.peaks[j].name == p.p[q].tie && (q == Centre || p.p[q].by == 1)) return fixed(v, d) + (q == Fwhm ? QStringLiteral(" = peak %1").arg(numberOf(f, j)) : QString());
            return d == 2 ? energy(v, miss ? NAN : e) : pm(v, miss ? NAN : e, d);
        };
        put(table_, r, 0, QString::number(r + 1))->setForeground(t.series(r + 1));
        put(table_, r, 1, QString(), false), put(table_, r, 2, QString(), false);
        const auto list = [&](int c, const QStringList &texts, const QStringList &tips, int at, const std::function<void(int)> &chosen) {
            auto *b = new QComboBox(table_);
            b->setProperty("commands", QStringLiteral("peak"));
            b->addItems(texts), b->setCurrentIndex(at), b->setMinimumContentsLength(1);
            for (int j = 0; j < tips.size(); ++j) b->setItemData(j, tips[j], Qt::ToolTipRole);
            b->setToolTip(tips.value(at));
            b->setStyleSheet(QStringLiteral("QComboBox { font-size: 13px; padding: 0 2px 0 4px; min-width: 0; min-height: 20px; max-height: 20px; margin: %1px 2px; } QComboBox::drop-down { width: 0; border: 0; }").arg(1));
            table_->setCellWidget(r, c, b), table_->item(r, c)->setData(Qt::SizeHintRole, QSize(QFontMetrics(table_->font()).horizontalAdvance(texts[at]) + 23, 24));
            b->view()->setMinimumWidth(b->sizeHint().width() + 60), b->ensurePolished(), b->setMaximumWidth(QFontMetrics(b->font()).horizontalAdvance(texts[at]) + 24);   // the open list is as wide as its longest text
            connect(b, &QComboBox::activated, this, [=](int j) { if (j != at) chosen(j); }, Qt::QueuedConnection);   // the table is made anew by it
        };
        QStringList lines = linesAt(sample_, seen_.data[line]);
        if (!lines.contains(p.line)) lines << p.line;
        QStringList shown = lines;
        shown.replaceInStrings(QStringLiteral("not assigned"), texts::notCounted());
        list(1, shown, {}, int(lines.indexOf(p.line)), [this, lines, n = p.name](int j) { count(n, lines[j]); });
        list(2, {QStringLiteral("GL"), QStringLiteral("GL sum"), QStringLiteral("Voigt"), QStringLiteral("GL tail"), QStringLiteral("Voigt tail")},
             {QStringLiteral("Gaussian-Lorentzian product"), QStringLiteral("Gaussian-Lorentzian sum"), QStringLiteral("Voigt function: Gaussian convoluted with a Lorentzian"), QStringLiteral("Gaussian-Lorentzian product with a tail to higher binding energy, as in graphite and metals"), QStringLiteral("Voigt function with a tail to higher binding energy, as in graphite and metals")}, int(p.shape), [this, n = p.name](int j) { shape(n, Shape(j)); });
        put(table_, r, 3, texts::few(w.assignment), false)->setToolTip(w.what.isEmpty() ? w.assignment : w.what);
        const auto held = [&](int q, int c) {   // fixed: no ±
            if (!p.p[q].fixed || p.p[q].err > 0) return;
            table_->item(r, c)->setText(table_->item(r, c)->text() + QStringLiteral(" fixed"));
        };
        put(table_, r, 4, energy(p.top, miss ? NAN : p.p[Centre].err)), held(Centre, 4);
        if (const QString main = p.split > 0 && p.ratio > 0 && p.line.contains(QLatin1Char(' ')) ? texts::doubletPeak(p.line) : QString(); !main.isEmpty())
            table_->item(r, 4)->setText(table_->item(r, 4)->text() + QStringLiteral(" (") + main + QLatin1Char(')')), table_->item(r, 4)->setToolTip(QStringLiteral("Position of %1; the other peak of the doublet is at %2 eV").arg(main, fixed(p.top + p.split, 2)));
        put(table_, r, 5, tied(Fwhm, p.topFwhm, p.p[Fwhm].err, 2)), held(Fwhm, 5);
        put(table_, r, 6, with(thousands(p.p[Area].value), p.p[Area].err > 0 && !miss ? thousands(p.p[Area].err) : QString())), held(Area, 6);
        for (const auto &[q, c] : {std::pair{int(Centre), 4}, {int(Fwhm), 5}, {int(Area), 6}}) if (const QString tie = tieTip(f, k, q); !tie.isEmpty()) table_->item(r, c)->setToolTip(tie);
        const bool empty = noArea(p) && p.line == own, none = !empty && w.assignment == texts::notDetected();   // the most it can be: value + 3σ
        put(table_, r, 7, !std::isfinite(p.at) || lost ? texts::noNumber() : none && std::isfinite(p.atErr) ? (std::isfinite(upperLimit(f, p)) ? QStringLiteral("< ") + fixed(upperLimit(f, p), 1) : texts::noNumber()) : pm(p.at, wrong ? NAN : p.atErr, 1));
        put(table_, r, 8, none && ((noneDetected(f, own) && p.line == own) || (std::isfinite(p.at) && !std::isfinite(upperLimit(f, p)))) ? QStringLiteral("–") : none ? QStringLiteral("< ") + fixed(100 * (p.p[Area].value + 3 * p.p[Area].err) / f.total, 0) + QStringLiteral(" %") : QString::number(shares[k]) + QStringLiteral(" %"));
        if (empty) for (int c : {7, 8}) table_->item(r, c)->setText(QStringLiteral("–"));   // nothing is known about an amount
        auto *note = put(table_, r, 9, w.note, false);
        note->setToolTip(w.tip.isEmpty() ? w.note : w.tip);
        if (p.line == own && !empty && !f.countedWith.isEmpty()) table_->item(r, 7)->setText(pm(countedElsewhere(f, own).atOf(f, k), countedElsewhere(f, own).atErrOf(f, k), 1)), table_->item(r, 7)->setToolTip(texts::countedWithTip(own, f.countedWith));
        if (p.line == QLatin1String("not assigned")) for (int c : {7, 8}) table_->item(r, c)->setText(texts::notCounted()), table_->item(r, c)->setToolTip(texts::inNoAmount());
        for (const Foreign &o : others) if (o.line == p.line) {
            const double at = o.atOf(f, k);
            table_->item(r, 7)->setText(o.same ? texts::inLine(own) : std::isfinite(at) && !(lost && o.counted) ? pm(at, wrong && o.counted ? NAN : o.atErrOf(f, k), 1) : texts::noNumber());
            table_->item(r, 7)->setToolTip(o.same ? texts::inLineTip(o.line, own) : !o.why.isEmpty() ? o.why : o.counted ? texts::countedHere(o.line) : texts::foreignAt(o.line, o.from, int(o.peaks.size())));
        }
        if (miss && p.line != QLatin1String("not assigned")) for (int c : {7, 8}) table_->item(r, c)->setText(QStringLiteral("–")), table_->item(r, c)->setToolTip(texts::noShare());
        if (w.warn) note->setForeground(t.warn);
        if (QColor c = t.accent; p.name == peak_) { c.setAlpha(55); for (int j = 0; j < 10; ++j) table_->item(r, j)->setData(Qt::UserRole, c); }
        table_->setRowHeight(r, 26);
        ++r;
    }
    const bool away = !f.countedWith.isEmpty(), nothing = !wrong && noneDetected(f, own);
    const Shaken shaken = shakenBy(seen_, line);
    put(table_, r, 1, away ? texts::foreignTotal(own, f.countedWith) : texts::lineTotal(own), false);
    put(table_, r, 6, with(thousands(f.total), f.totalErr > 0 && !wrong ? thousands(f.totalErr) : QString()));   // wrong: how much, the answer says
    put(table_, r, 7, away ? pm(f.withAt, f.withErr, 1) : nothing && std::isfinite(f.at) ? (std::isfinite(upperLimit(f)) ? QStringLiteral("< ") + fixed(upperLimit(f), 1) : texts::noNumber()) : std::isfinite(f.at) && !lost ? pm(f.at, wrong ? NAN : f.atErr, 1) : texts::noNumber());
    put(table_, r, 8, nothing ? QStringLiteral("–") : QStringLiteral("100 %"));
    if (away) put(table_, r, 9, texts::countedWith(f.countedWith), false)->setToolTip(texts::countedWithTip(own, f.countedWith));
    else if (wrong) put(table_, r, 9, lost ? texts::notReported() : texts::offBy(f), false)->setForeground(t.warn);
    else if (nothing) put(table_, r, 9, texts::notDetected(), false);
    else if (shaken.more) put(table_, r, 9, texts::shakenShort(shaken.lo, shaken.hi), false)->setForeground(t.warn);
    else if (f.low < f.high) put(table_, r, 9, std::isfinite(f.atLow) ? texts::otherBackgroundsShort(f.atLow, f.atHigh, true) : texts::otherBackgroundsShort(f.low, f.high, false), false)->setToolTip(std::isfinite(f.atLow) ? texts::otherBackgrounds(f.atLow, f.atHigh, true) : texts::otherBackgrounds(f.low, f.high, false));
    QFont b = table_->font();
    b.setBold(true);
    table_->setRowHeight(r, 26);
    const int first = r++;
    for (const Foreign &o : others) {
        if (o.same) continue;
        put(table_, r, 1, texts::lineTotal(o.line), false);
        if (!o.from.isEmpty()) put(table_, r, 9, texts::atFrom(o.from), false);
        put(table_, r, 6, with(thousands(o.area), o.areaErr > 0 ? thousands(o.areaErr) : QString()));
        put(table_, r, 7, std::isfinite(o.at) && !(lost && o.counted) ? pm(o.at, wrong && o.counted ? NAN : o.atErr, 1) : texts::noNumber())->setToolTip(!o.why.isEmpty() ? o.why : o.counted ? texts::countedHere(o.line) : texts::foreignAt(o.line, o.from, 1));
        put(table_, r, 8, QStringLiteral("100 %"));
        table_->setRowHeight(r++, 26);
    }
    for (int i = first; i < r; ++i) {
        table_->setSpan(i, 1, 1, 3);
        for (int j = 1; j < 9; ++j) if (auto *c = table_->item(i, j)) c->setFont(b);
    }
    table_->setColumnHidden(9, true), fillNotes();
}

void FitPage::fillNotes() {   // below the table, each note once with its peaks: a column has no room for them at 1366 px
    QStringList order;
    QMap<QString, QStringList> peaks, whole;
    QSet<QString> warned;
    const QColor warn = Theme::current().warn;
    for (int r = 0; r < table_->rowCount(); ++r) {
        const auto *c = table_->item(r, 9);
        const QString note = c ? c->text().simplified() : QString();
        if (note.isEmpty()) continue;
        if (!order.contains(note)) order << note;
        const QString number = table_->item(r, 0) ? table_->item(r, 0)->text() : QString();
        if (number.isEmpty()) whole[note] << table_->item(r, 1)->text();
        else peaks[note] << number;
        if (c->foreground().color() == warn) warned << note;
    }
    QStringList out;
    for (const QString &n : order) {
        QStringList who;
        if (const QStringList k = peaks.value(n); !k.isEmpty()) who << (k.size() > 1 ? QStringLiteral("Peaks ") : QStringLiteral("Peak ")) + k.join(QStringLiteral(", "));
        who << whole.value(n);
        const QString text = n.toHtmlEscaped();
        out << QStringLiteral("<b>%1</b>&nbsp; %2").arg(who.join(QStringLiteral(", ")).toHtmlEscaped(), warned.contains(n) ? QStringLiteral("<span style=\"color:%1\">%2</span>").arg(warn.name(), text) : text);
    }
    notes_->setText(out.join(QStringLiteral("&nbsp;&nbsp;&nbsp;&nbsp; "))), notes_->setVisible(!out.isEmpty());
}

void FitPage::fillBoth(int line) {   // the peaks of both models, those at the same energy in one row
    const Theme &t = Theme::current();
    const SampleFit one = seen(line), two = seen(line, true);   // the other lines with their models chosen
    const Proposal &p = one.fits[line];
    const Fit *f[2] = {&p.fit, &two.fits[line].fit};
    const QString own = base(one.data[line].name);
    struct Row { double be; int k[2]; };
    QVector<Row> rows;
    for (int k : byEnergy(p.fit)) rows << Row{p.fit.model.peaks[k].top, {k, -1}};
    QVector<int> open = byEnergy(p.other);
    for (Row &r : rows) {   // the nearest one within half the width
        int best = -1;
        for (int k : open) if (const double d = std::abs(p.other.model.peaks[k].top - r.be); d < 0.5 * p.fit.model.peaks[r.k[0]].topFwhm && (best < 0 || d < std::abs(p.other.model.peaks[best].top - r.be))) best = k;
        if (best >= 0) r.k[1] = best, open.removeOne(best);
    }
    for (int k : open) rows << Row{p.other.model.peaks[k].top, {-1, k}};
    std::sort(rows.begin(), rows.end(), [](const Row &a, const Row &b) { return a.be < b.be; });
    QStringList h{QStringLiteral("Compound or state")};
    for (const Fit *x : f) for (const char *c : {"position (eV)", "FWHM\n(eV)", "area\n(cps eV)", "at.%", "share"}) h << QStringLiteral("%1 peaks: %2").arg(components(*x)).arg(QLatin1String(c)).replace(QLatin1String(c), QString(QLatin1Char('\n')) + QLatin1String(c));
    if (const QString of = partOnly(one); !of.isEmpty()) h.replaceInStrings(QStringLiteral("at.%"), QStringLiteral("at.% of ") + of);
    h.replaceInStrings(QRegularExpression(QStringLiteral("(at\\.%.*)$")), QStringLiteral("\\1 ± fit"));   // not the ± of Quantify
    heads(table_, h, 0, {0});
    table_->clearSpans(), table_->setRowCount(int(rows.size()) + 1);
    const bool lost[2] = {lostBy(one, line) > 0, lostBy(two, line) > 0};
    for (int r = 0; r <= rows.size(); ++r) {
        const bool all = r == rows.size();
        if (all) put(table_, r, 0, p.fit.countedWith.isEmpty() ? texts::lineTotal(own) : texts::foreignTotal(own, p.fit.countedWith), false);
        for (int m = 0; m < 2; ++m) {
            const int k = all ? -1 : rows[r].k[m], c = 1 + 5 * m;
            if (!all && k < 0) { for (int j = 0; j < 5; ++j) put(table_, r, c + j, QStringLiteral("–")); continue; }
            const Peak *g = all ? nullptr : &f[m]->model.peaks[k];
            if (g && (m == 0 || rows[r].k[0] < 0)) {
                const QString w = peakText(m ? two : one, line, *f[m], k).assignment;
                put(table_, r, 0, texts::few(w).replace(QStringLiteral(" other compounds"), QStringLiteral(" others")), false)->setToolTip(w);   // little room beside two models
            }
            if (g) put(table_, r, c, QStringLiteral("%1: ").arg(numberOf(*f[m], k)) + pm(g->top, f[m]->misses() ? NAN : g->p[Centre].err, 2))->setForeground(t.series(numberOf(*f[m], k))), put(table_, r, c + 1, fixed(g->topFwhm, 2));
            put(table_, r, c + 2, with(thousands(g ? g->p[Area].value : f[m]->total), f[m]->misses() ? QString() : thousands(g ? g->p[Area].err : f[m]->totalErr)));
            double at = g ? g->at : f[m]->at, err = g ? g->atErr : f[m]->atErr, whole = f[m]->total;
            if (!f[m]->countedWith.isEmpty() && (!g || g->line == own)) at = g ? countedElsewhere(*f[m], own).atOf(*f[m], k) : f[m]->withAt, err = g ? countedElsewhere(*f[m], own).atErrOf(*f[m], k) : f[m]->withErr;
            bool same = false;
            if (g && g->line != own) for (const Foreign &o : foreign(m ? two : one, line, *f[m])) if (o.line == g->line) at = o.atOf(*f[m], k), err = o.atErrOf(*f[m], k), whole = o.area, same = o.same;
            if (lost[m] && std::isfinite(g ? g->at : f[m]->at)) at = err = NAN;
            const bool none = g && g->line == QLatin1String("not assigned"), w0 = g && g->suggestion == texts::notDetected() && std::isfinite(err);   // below 3σ: the most it can be
            put(table_, r, c + 3, none ? texts::notCounted() : same ? texts::inLine(own) : g && w0 ? QStringLiteral("< ") + fixed(at + 3 * err, 1) : std::isfinite(at) ? pm(at, err, 1) : texts::noNumber());
            put(table_, r, c + 4, w0 ? QStringLiteral("< ") + fixed(100 * (g->p[Area].value + 3 * g->p[Area].err) / whole, 0) + QStringLiteral(" %") : none ? texts::notCounted() : g ? fixed(100 * g->p[Area].value / whole, 0) + QStringLiteral(" %") : QStringLiteral("100 %"));
            if (!g && f[m]->misses() && std::isfinite(at)) put(table_, r, c + 3, pm(at, NAN, 1));
            if (g && ((noArea(*g) && g->line == own) || (f[m]->misses() && !none))) for (int j : {3, 4}) put(table_, r, c + j, QStringLiteral("–"));
        }
    }
}

// ---- editing
namespace {
const int params[3] = {Centre, Fwhm, Area};
void release(Peak *k, int q) {   // free, from the value it has
    const double v = k->p[q].value;
    k->p[q] = q == Centre ? Param::free(v, v - 1.5, v + 1.5) : q == Fwhm ? Param::free(v, std::min(0.4, v), std::max(6.0, v)) : Param::free(v, 0, std::numeric_limits<double>::infinity());
    if (q == Area) k->from.clear(), k->under = false;
}
bool follows(const Peak &k, int q, const QString &name) { return k.p[q].tie == name && k.p[q].tieRegion.isEmpty(); }
}  // namespace

const Fit *FitPage::shown() const {
    if (running() || !now() || line_ < 0 || line_ >= now()->fits.size()) return nullptr;
    return line_ < seen_.fits.size() && seen_.fits[line_].fit.ok ? &seen_.fits[line_].fit : nullptr;
}
void FitPage::setKind(Kind k) {
    const QSignalBlocker a(proposed_), b(file_), c(edit_), d(other_);
    (k == Edited ? edit_ : k == FromFile ? file_ : proposed_)->setChecked(true);
}
void FitPage::edit(const std::function<void(Model &)> &change) {
    if (!shown()) return;
    const QString line = now()->data[line_].name;
    const State old{given_[Edited], edited_.others, line, kind(), edited_.own, peak_};
    QSet<QString> changed{line};
    base_ = fits_[kind()];
    if (kind() != Edited) {   // starts from what is shown, all lines
        given_[Edited].clear(), range_.clear(), edited_ = State(), edited_.own = kind() == Proposed;
        for (int i = 0; i < now()->data.size(); ++i) {
            const Proposal &p = seen_.fits[i];   // the models chosen
            if (!p.fit.ok) continue;
            const QString name = now()->data[i].name;
            range_[name] = {p.fit.be.first(), p.fit.be.last()};
            if (chosen(name)) changed << name;
            given_[Edited][name] = modelFromJson(toJson(p.fit.model), nullptr);
            if (p.undecided || p.decided) edited_.others[name] = modelFromJson(toJson(p.other.model), nullptr);
        }
    } else given_[Edited][line] = modelFromJson(toJson(shown()->model), nullptr);
    change(given_[Edited][line]);
    given_[Edited][line].choice = ChoiceSpread();   // the models tried say nothing about the user's own
    edited_.others.remove(line);   // the user's own model is not one of two
    undo_ << old;
    cancelled_ = [this, old] { undo_.removeLast(), given_[Edited] = old.models, edited_.others = old.others, edited_.own = old.own, peak_ = old.peak, setKind(old.from); if (old.from != Edited) fits_[Edited].reset(); };
    setKind(Edited);
    run(changed);
}
void FitPage::undo() {
    if (undo_.isEmpty() || running()) return;
    const State old = undo_.takeLast(), here{given_[Edited], edited_.others, old.line, Edited, edited_.own, peak_};
    given_[Edited] = old.models, edited_.others = old.others, edited_.own = old.own, peak_ = old.peak;
    if (old.from != Edited) { fits_[Edited].reset(), setKind(old.from), show(line_); return; }
    cancelled_ = [this, old, here] { undo_ << old, given_[Edited] = here.models, edited_.others = here.others, edited_.own = here.own, peak_ = here.peak; };
    run({old.line});
}
void FitPage::select(const QString &peak) { if (!second_->isVisible()) peak_ = peak, show(line_); }
void FitPage::clickPlot(QPointF at) {
    const Fit *f = shown();
    if (!f || second_->isVisible()) return;
    if (adding_) { add_->setChecked(false), addPeak(at.x()); return; }
    int i = 0, best = -1;
    for (int j = 0; j < f->be.size(); ++j) if (std::abs(f->be[j] - at.x()) < std::abs(f->be[i] - at.x())) i = j;
    double least = INFINITY;
    for (int k = 0; k < f->curves.size(); ++k)   // the nearest curve, where it stands above the background
        if (const double c = f->curves[k][i], d = std::abs(f->bg[i] + c - at.y()); d < least && c > 0.05 * *std::max_element(f->curves[k].cbegin(), f->curves[k].cend())) least = d, best = k;
    select(best < 0 ? QString() : f->model.peaks[best].name);
}
void FitPage::addPeak(double be) {
    const Fit *f = shown();
    if (!f || be < f->be.first() || be > f->be.last()) return;
    const QString own = base(now()->data[line_].name);
    int like = 0;   // shape and doublet of the largest peak of this line
    const auto &ps = f->model.peaks;
    for (int k = 0; k < ps.size(); ++k) if (ps[k].line == own && (ps[like].line != own || ps[k].p[Area].value > ps[like].p[Area].value)) like = k;
    Peak n;
    if (ps[like].line == own) n.shape = ps[like].shape == Shape::Tail ? Shape::Product : ps[like].shape == Shape::VoigtTail ? Shape::Voigt : ps[like].shape, n.split = ps[like].split, n.ratio = ps[like].ratio;
    n.line = own;
    for (int i = 1; n.name.isEmpty() || std::any_of(ps.cbegin(), ps.cend(), [&](const Peak &k) { return k.name == n.name; }); ++i) n.name = QStringLiteral("%1 %2").arg(own).arg(i);
    const double w = ps[like].line == own ? ps[like].p[Fwhm].value : 1.5;
    n.p[Centre] = Param::free(be, be - 1.5, be + 1.5), n.p[Fwhm] = Param::free(w, 0.4, std::max(6.0, w));
    n.p[Mix] = Param::fix(ps[like].line == own ? ps[like].p[Mix].value : 0.3);
    n.p[Area] = Param::free(0.2 * f->total, 0, std::numeric_limits<double>::infinity());
    edit([n](Model &m) { m.peaks << n; });
    peak_ = n.name;
}
void FitPage::removePeak() {
    if (peak_.isEmpty()) return;
    edit([name = peak_](Model &m) {
        m.peaks.removeIf([&](const Peak &k) { return k.name == name; });
        for (Peak &k : m.peaks) for (int q = 0; q < NParam; ++q) if (follows(k, q, name)) { if (q <= Fwhm || q == Area) release(&k, q); else k.p[q] = Param::fix(k.p[q].value); }
    });
}
void FitPage::showPeak(const Fit &f) {
    int n = -1;
    for (int k = 0; k < f.model.peaks.size(); ++k) if (f.model.peaks[k].name == peak_ && !peak_.isEmpty()) n = k;
    peakBox_->setVisible(n >= 0);
    if (n < 0) return;
    const Peak &p = f.model.peaks[n];
    peakHead_->setText(QStringLiteral("PEAK %1 (%2)").arg(QString::number(numberOf(f, n)), nameOf(p)));
    const QChar orbital = p.line.section(' ', 1).at(std::min<qsizetype>(1, p.line.section(' ', 1).size() - 1));
    pairName_[0]->setText(QStringLiteral("Splitting\n(eV)"));
    pairName_[1]->setText(QStringLiteral("Areas\n") + (orbital == QLatin1Char('d') ? QStringLiteral("3/2 : 5/2") : orbital == QLatin1Char('f') ? QStringLiteral("5/2 : 7/2") : QStringLiteral("1/2 : 3/2")));
    for (int k = 0; k < 2; ++k) pairName_[k]->setVisible(p.ratio > 0), pair_[k]->setVisible(p.ratio > 0), pair_[k]->setText(fixed(k ? p.ratio : p.split, k ? 3 : 2)), pair_[k]->setModified(false);
    for (int k = 0; k < 3; ++k) {
        const int q = params[k];
        const Param &a = p.p[q];
        how_[k]->clear();
        how_[k]->addItem(QStringLiteral("Free")), how_[k]->addItem(QStringLiteral("Fixed"));
        const bool leads = std::any_of(f.model.peaks.cbegin(), f.model.peaks.cend(), [&](const Peak &o) { return follows(o, q, p.name); });
        int now = a.fixed ? 1 : 0;
        for (int j : byEnergy(f)) {   // no chains: only peaks that follow none themselves
            const Peak &o = f.model.peaks[j];
            const bool this1 = follows(p, q, o.name);
            if (j == n || (!this1 && (leads || !o.p[q].tie.isEmpty()))) continue;
            how_[k]->addItem(q == Fwhm ? QStringLiteral("As peak %1").arg(numberOf(f, j)) : QStringLiteral("With peak %1").arg(numberOf(f, j)), o.name);
            how_[k]->setItemData(how_[k]->count() - 1, (q == Centre ? QStringLiteral("Keeps the distance to %1") : q == Area ? QStringLiteral("Keeps the ratio to the area of %1") : QStringLiteral("Same width as %1")).arg(nameOf(o)), Qt::ToolTipRole);
            if (this1) now = how_[k]->count() - 1, how_[k]->setItemText(now, tieText(f, n, q));
        }
        if (q == Area && std::isfinite(a.prior)) how_[k]->addItem(p.from.isEmpty() || p.from == QLatin1String("given") ? QStringLiteral("Known") : QStringLiteral("From ") + p.from, QStringLiteral("\n")), now = how_[k]->count() - 1;
        else if (const QString from = q == Area ? areaSource(*this->now(), line_, p.line) : QString(); !from.isEmpty()) {
            how_[k]->addItem(QStringLiteral("From ") + from, QStringLiteral("\n\n"));
            how_[k]->setItemData(how_[k]->count() - 1, QStringLiteral("Total area of the %1 peaks comes from %2").arg(p.line, from), Qt::ToolTipRole);
        }
        how_[k]->setCurrentIndex(now);
        value_[k]->setVisible(now == 1), value_[k]->setText(q == Centre ? fixed(p.top, 2) : q == Fwhm ? fixed(p.topFwhm, 2) : fixed(a.value, 0)), value_[k]->setModified(false);
    }
}
void FitPage::setRange(double lo, double hi) {
    const Fit *f = shown();
    if (!f) return;
    const Region &r = now()->data[line_];
    QVector<double> e;
    for (int i = 0; i < r.be.size(); ++i) if (std::isfinite(r.be[i]) && std::isfinite(r.spec[i])) e << r.be[i];
    std::sort(e.begin(), e.end());
    const auto at = [&](double v) { int k = 0; for (int i = 0; i < e.size(); ++i) if (std::abs(e[i] - v) < std::abs(e[k] - v)) k = i; return k; };
    const int was[2] = {at(f->be.first()), at(f->be.last())};
    int a = at(lo), b = at(hi);
    for (const Peak &p : f->model.peaks) {   // the top of every peak that is fitted freely stays inside: without it the peak has no position
        if (p.under || p.top < e[was[0]] || p.top > e[was[1]]) continue;
        while (a > was[0] && e[a] > p.top) --a;
        while (b < was[1] && e[b] < p.top) ++b;
    }
    const int need = std::max(10, f->nfree + 1);   // points
    if (b - a + 1 < need) { if (a != was[0]) a = std::max(0, b - need + 1); else b = std::min(int(e.size()) - 1, a + need - 1); }
    if ((a == was[0] && b == was[1]) || b - a + 1 < need) { show(line_); return; }
    edit([lo = e[a], hi = e[b]](Model &m) { m.lo = lo, m.hi = hi; });
}
void FitPage::moveTop(QPointF to) {
    const Fit *f = shown();
    if (!f || peak_.isEmpty()) return;
    int n = -1, i = 0;
    for (int k = 0; k < f->model.peaks.size(); ++k) if (f->model.peaks[k].name == peak_) n = k;
    if (n < 0) return;
    for (int j = 0; j < f->be.size(); ++j) if (f->curves[n][j] > f->curves[n][i]) i = j;   // where the ring stands
    const double by = std::clamp(to.x(), f->be.first(), f->be.last()) - top_.x(), high = f->curves[n][i];
    const double times = high > 0 ? std::max(0.02, (to.y() - f->bg[i]) / high) : 1;
    edit([=, name = peak_](Model &m) {
        for (Peak &p : m.peaks) {
            if (p.name != name) continue;
            Param &c = p.p[Centre], &a = p.p[Area];
            if (by != 0) {
                if (!c.tie.isEmpty()) c.by += by;   // still tied, at another distance
                else if (c.fixed) c.value += by;
                else if (p.under) c.value = std::clamp(c.value + by, c.lo, c.hi);   // only where this line can be
                else c.value += by, c.lo = std::min(c.lo, c.value - 1.5), c.hi = std::max(c.hi, c.value + 1.5);
            }
            if (times != 1 && !std::isfinite(a.known)) {   // an area known from another line stays as it is
                if (!a.tie.isEmpty()) a.by *= times; else a.value *= times;
            }
        }
    });
}
void FitPage::setPair(int which) {
    bool ok = false;
    const double v = pair_[which]->text().trimmed().replace(QLatin1Char(','), QLatin1Char('.')).toDouble(&ok);
    if (!ok || !(v > 0) || v > (which ? 2 : 100)) { show(line_); return; }
    edit([=, name = peak_](Model &m) { for (Peak &p : m.peaks) if (p.name == name) (which ? p.ratio : p.split) = v; });
}
void FitPage::count(const QString &peak, const QString &line) {   // the user says which line a peak is
    QString to;
    const Doublet d = doubletOf(line, now()->data[line_].name);
    edit([&](Model &m) {
        for (int i = 1; to.isEmpty() || std::any_of(m.peaks.cbegin(), m.peaks.cend(), [&](const Peak &k) { return k.name == to; }); ++i) to = QStringLiteral("%1 %2").arg(line).arg(i);
        for (Peak &p : m.peaks) {
            if (p.name == peak) {
                if (std::isfinite(p.p[Area].known) || !p.p[Area].tieRegion.isEmpty()) release(&p, Area);   // the area known was that of the other line
                for (const Peak &o : m.peaks) if (follows(p, Area, o.name) && o.line != line) { release(&p, Area); break; }
                if (line != QLatin1String("not assigned") && line != p.line) p.split = d.split, p.ratio = d.ratio, p.p[WidthRatio] = Param::fix(1);   // the doublet of that line
                p.name = to, p.line = line, p.byHand = true, p.from.clear();
            }
            for (Param &c : p.p) if (c.tie == peak && c.tieRegion.isEmpty()) c.tie = to;
        }
        for (Peak &p : m.peaks) if (p.p[Area].tie == to && p.line != line) release(&p, Area);   // no longer the same line
    });
    peak_ = to;
}
void FitPage::shape(const QString &peak, Shape s) {
    edit([=](Model &m) {
        for (Peak &p : m.peaks) if (p.name == peak) {
            if (hasTail(s) && !hasTail(p.shape)) p.p[Alpha] = Param::free(0.05, 0, 1), p.p[Cut] = Param::fix(10);
            p.shape = s, p.sp2 = p.sp2 && hasTail(s);
        }
    });
    peak_ = peak;
}
void FitPage::setParam(int row, int choice) {
    const Fit *f = shown();
    if (!f || peak_.isEmpty()) return;
    const int q = params[row];
    const QString to = how_[row]->itemData(choice).toString();
    if (to == QLatin1String("\n")) return;   // as it is
    if (to == QLatin1String("\n\n")) { edit([name = peak_](Model &m) { takeArea(&m, name); }); return; }
    bool ok = false;
    double v = value_[row]->text().trimmed().replace(QLatin1Char(','), QLatin1Char('.')).toDouble(&ok);
    for (const Peak &p : f->model.peaks) if (p.name == peak_) {
        if (!ok || !std::isfinite(v) || (q != Centre && !(v > 0)) || (q == Centre && (v < f->be.first() || v > f->be.last()))) { show(line_); return; }   // not a value for this: the old one stays
        if (q == Centre) v += p.p[Centre].value - p.top;   // of a peak with a tail the maximum is shown
        if (q == Fwhm) v *= p.p[Fwhm].value / p.topFwhm;
        if (!std::isfinite(v) || (q == Fwhm && (v < 0.05 || v > f->be.last() - f->be.first()))) { show(line_); return; }   // 0.05 eV: the least a saved model has
    }
    edit([=, name = peak_](Model &m) {
        for (Peak &p : m.peaks) {
            if (p.name != name) continue;
            const bool known = q == Area && std::any_of(m.peaks.cbegin(), m.peaks.cend(), [&](const Peak &o) { return o.line == p.line && std::isfinite(o.p[Area].known); });
            release(&p, q);
            if (known) for (Peak &o : m.peaks)   // the area known is that of all peaks of this line together
                if (o.line == p.line) { if (o.p[Area].tie.isEmpty()) release(&o, Area); else o.from.clear(); }
            if (choice == 1) p.p[q] = Param::fix(v);
            for (const Peak &o : m.peaks) if (choice > 1 && o.name == to) p.p[q] = Param::tied(to, q == Centre ? p.p[q].value - o.p[q].value : q == Fwhm ? 1 : p.p[q].value / std::max(1e-9, o.p[q].value));
        }
    });
}
