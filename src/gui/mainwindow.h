#pragma once
#include "core/model.h"
#include "core/summary.h"
#include "core/species.h"
#include "core/assess.h"

#include <QMainWindow>

class Plot;
class QLabel;
class QListWidget;
class QPushButton;
class QTabBar;
class QTableWidget;
class QTextBrowser;
class QDialog;
class QComboBox;
class QAction;
class QStackedWidget;
class QFrame;
class FitPage;
class Remote;

class MainWindow : public QMainWindow {
    Q_OBJECT
    friend class Remote;
public:
    MainWindow();
    void openFiles(const QStringList &paths);
    Remote *remote() const { return remote_; }   // the commands from outside
    void showDetails(const QString &anchor);   // everything about the sample, at a line or component

protected:
    void changeEvent(QEvent *e) override;   // another theme: draw again
    void dragEnterEvent(QDragEnterEvent *e) override;
    void dropEvent(QDropEvent *e) override;

private:
    QDialog *help_ = nullptr;
    QTextBrowser *helpText_ = nullptr;
    QStringList check();   // what could not be read             // all checks on what is open
    void showSample(int k);   // its regions as tabs
    void showRegion(int k);
    void clearAll();
    void showSurvey();        // the last tab, when the files have one
    void updateAnswers();
    void fillCompare();
    void about();
    void showHelp(const QString &topic);   // Help ▸ What the findings mean, at a topic
    void showMode();          // the centre for the mode chosen on the left
    void fillQuant();
    void fillSpecies();
    void fillRsf();
    void setRsfSource(int k); // 0 the instrument's, 1 from file, 2 estimated from these files
    void saveReport();
    bool saveReportTo(const QString &path, QString *why);
    QString reportText() const;   // what Save report writes
    bool useRsf(int k, const QString &file, QString *why);   // as setRsfSource, without a question
    Remote *remote_ = nullptr;
    QStringList paths_;
    QVector<xps::Sample> samples_;
    QVector<xps::Finding> across_;
    QVector<xps::TableMatch> tables_;
    QVector<xps::Assessment> assessed_;              // per sample: the answers and the marks
    QStringList notLearned_;                         // amounts too doubtful to learn factors from
    QVector<xps::RsfEstimate> estimate_;
    QVector<xps::SpeciesReport> species_;            // per sample
    QVector<QVector<xps::Assigned>> assigned_;       // per sample: every component with its likely species
    QString rsfFile_;
    QMap<QString, double> fileRsf_;
    int rsfMode_ = 0;      // 0 the instrument's, 1 from file, 2 estimated from the open files
    void applyRsf();      // the factors in use from the mode
    QStackedWidget *stack_ = nullptr;
public:
    bool useSpecies(const QString &file);   // more species from a file; "": none
private:
    QAction *noSpecies_ = nullptr;
    FitPage *fit_ = nullptr;
    QTableWidget *grid_ = nullptr;      // Quantify / Estimate
    QTextBrowser *gridNote_ = nullptr;
    QPushButton *saveRsf_ = nullptr;
    QComboBox *rsfSource_ = nullptr;
    QAction *save_ = nullptr, *copy_ = nullptr;
    QListWidget *modes_ = nullptr;
    QComboBox *sample_ = nullptr;
    QPushButton *open_ = nullptr, *clear_ = nullptr, *again_ = nullptr;
    QLabel *status_ = nullptr;
    QLabel *unread_ = nullptr;                       // the files not opened, by reason
    QMap<QString, QStringList> notOpened_;           // reason -> files, of the last opening
    QStringList errors_;                             // "file: reason" from reading the files open
    bool allNotOpened_ = false;
    void showNotOpened();
    QWidget *answers_ = nullptr, *factors_ = nullptr;
    QFrame *answerBox_[2] = {};
    QLabel *answerWord_[2] = {}, *answerText_[2] = {}, *answerTodo_[2] = {}, *checked_ = nullptr, *lineNote_ = nullptr;
    QPushButton *copyTable_ = nullptr;
    QDialog *details_ = nullptr;
    QTextBrowser *detailsText_ = nullptr;
    QString rsfLabel() const;
   // the factors actually in use, for the report and the status line
    QTabBar *tabs_ = nullptr;
    Plot *plot_ = nullptr, *resid_ = nullptr;
    QTableWidget *table_ = nullptr;
};
