#pragma once
// Mode "Fit": shows the peak fit of one sample. Three parts for the window's left, centre and right.
#include "core/fit.h"

#include <QWidget>
#include <atomic>
#include <functional>
#include <memory>

class Plot;
class QCheckBox;
class QComboBox;
class QFrame;
class QLabel;
class QLineEdit;
class QProgressBar;
class QPushButton;
class QRadioButton;
class QTabBar;
class QTableWidget;
class QThread;
class QTimer;

class FitPage : public QWidget {   // itself the centre
    Q_OBJECT
    friend class Remote;
public:
    const xps::fit::SampleFit *now() const;   // the sample shown
    static inline std::atomic_bool hold{false};   // for the tests: a fit does not end while this is set, unless it is cancelled
    explicit FitPage(QWidget *parent = nullptr);
    ~FitPage() override;
    QWidget *left() const { return left_; }
    QWidget *right() const { return right_; }
    void setSample(const xps::Sample *s);   // nullptr: none; the same sample keeps its fit
    void forget();                          // stops, and drops all fits
    void run(const QSet<QString> &edited = {});                             // fit (again); edited: only these lines and those that rest on them
    bool running() const { return worker_ != nullptr; }
    void redraw();                          // another theme
    void factorsChanged();                  // other sensitivity factors: fitted again when next shown, with the backgrounds and choices made here
    bool saveTo(const QString &path, QString *why);   // what "Save fit…" writes

signals:
    void changed();                         // starts, ends

private:
    enum Kind { Proposed, FromFile, Edited };
    void stop();
    void done(const xps::fit::SampleFit &f, Kind k);
    void show(int line);
    void curves(Plot *plot, Plot *resid, const xps::fit::Fit &f, int line);
    void fillTable(const xps::fit::Fit &f, int line);
    void fillNotes();
    void fillBoth(int line);
    void choose(bool other);                          // the user's choice between two models of the line shown
    xps::fit::SampleFit seen(int line, bool other = false) const;   // the sample with the models chosen; this line keeps its two in their order, or takes the other one
    mutable std::shared_ptr<const xps::fit::SampleFit> seenOf_;   // the fit that seenAs_ was made from
    mutable QMap<QString, xps::fit::SampleFit> seenAs_;           // the choices made so far: lines that rest on the chosen one were fitted again
    bool chosen(const QString &line) const;           // it is the other one
    bool saved() const;                               // the sample is a fit saved by this program
    Kind kind() const;
    void setKind(Kind k);                             // without a new fit
    // editing: every change makes a new model of the line shown and fits again
    struct State { QMap<QString, xps::fit::Model> models, others; QString line; Kind from = Proposed; bool own = true; QString peak; };
    void edit(const std::function<void(xps::fit::Model &)> &change);
    void undo();
    void clickPlot(QPointF at);
    void addPeak(double be);
    void removePeak();
    void select(const QString &peak);                 // its name; empty: none
    void showPeak(const xps::fit::Fit &f);            // the panel "Selected peak"
    void setParam(int row, int choice);
    void setRange(double lo, double hi);              // of the line shown; as far as the fit allows
    void moveTop(QPointF to);                         // of the selected peak: other start values, or another fixed value
    void setPair(int which);                          // splitting, ratio
    void count(const QString &peak, const QString &line);
    void shape(const QString &peak, xps::fit::Shape s);
    const xps::fit::Fit *shown() const;               // the fit of the line shown, the model chosen
    QWidget *left_, *right_, *view_, *second_, *modelBox_, *backBox_;
    QTabBar *tabs_;
    QLabel *message_, *scale_, *notes_, *footer_, *title_[2], *word_[3], *text_[3], *todo_[3];
    QFrame *box_[3];
    Plot *plot_[2], *resid_[2];
    QTableWidget *table_;
    QRadioButton *proposed_, *other_, *file_;
    QCheckBox *both_;
    QComboBox *back_;
    QProgressBar *progress_;
    QPushButton *cancel_, *save_, *copy_;
    QTimer *timer_;
    QThread *worker_ = nullptr;
    std::shared_ptr<std::atomic_bool> stop_;
    std::shared_ptr<std::atomic_int> finished_;
    bool has_ = false, stale_ = false;
    int line_ = 0;                                    // the line shown, also while the next fit runs
    xps::Sample sample_;
    std::shared_ptr<const xps::fit::SampleFit> fits_[3];
    QMap<QString, xps::fit::Model> given_[3], before_[3];   // lines with a background chosen here; before_: as in the fit shown last
    std::shared_ptr<const xps::fit::SampleFit> base_;    // the fit an edited one starts from
    State edited_;                                       // what the edited fit was made from
    QMap<QString, QPair<double, double>> range_;         // of every line before editing
    QVector<State> undo_;
    std::function<void()> cancelled_;                    // brings back the state before the change that is being fitted
    QString peak_;
    QPointF top_;                                        // of the selected peak, as drawn
    bool adding_ = false;
    QWidget *peakBox_;
    QLabel *peakHead_;
    QComboBox *how_[3];
    QLineEdit *value_[3], *pair_[2];
    QLabel *pairName_[2];
    QPushButton *add_, *remove_, *undoButton_;
    QRadioButton *edit_;
    xps::fit::SampleFit seen_;                          // the sample as shown, every line with its model chosen
    QSet<QString> chosen_;                               // undecided lines where the user takes the other model
};
