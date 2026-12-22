#pragma once
#include "core/model.h"
#include "core/summary.h"
#include "core/species.h"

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

class MainWindow : public QMainWindow {
    Q_OBJECT
public:
    MainWindow();
    void openFiles(const QStringList &paths);

protected:
    void dragEnterEvent(QDragEnterEvent *e) override;
    void dropEvent(QDropEvent *e) override;

private:
    QDialog *help_ = nullptr;
    QTextBrowser *helpText_ = nullptr;
    QStringList check();   // what could not be read             // all checks on what is open
    void showSample(int k);   // its regions as tabs
    void showRegion(int k);
    void clearAll();
    void updateSummary();
    void about();
    void showHelp(const QString &topic);   // Help ▸ What the findings mean, at a topic
    void showMode();          // the centre for the mode chosen on the left
    void fillQuant();
    void fillSpecies();
    void fillRsf();
    void setRsfSource(int k); // 0 published, 1 from file, 2 estimated from these files
    void saveReport();
    QStringList paths_;
    QVector<xps::Sample> samples_;
    QVector<xps::Finding> across_;
    QVector<xps::TableMatch> tables_;
    QVector<xps::RsfEstimate> estimate_;
    QVector<xps::SpeciesReport> species_;            // per sample
    QVector<QVector<xps::Assigned>> assigned_;       // per sample: every component with its likely species
    QString rsfFile_;
    QMap<QString, double> fileRsf_;
    int rsfMode_ = 0;      // 0 published, 1 from file, 2 estimated from the open files
    void applyRsf();      // the factors in use from the mode
    QStackedWidget *stack_ = nullptr;
    QTableWidget *grid_ = nullptr;      // Quantify / Estimate
    QTextBrowser *gridNote_ = nullptr;
    QPushButton *saveRsf_ = nullptr;
    QComboBox *rsfSource_ = nullptr;
    QAction *save_ = nullptr, *copy_ = nullptr;
    QListWidget *modes_ = nullptr;
    QComboBox *sample_ = nullptr;
    QPushButton *open_ = nullptr, *clear_ = nullptr, *again_ = nullptr;
    QLabel *verdict_ = nullptr, *status_ = nullptr;
    QTextBrowser *summary_ = nullptr;
    QString rsfLabel() const;
    QString compareText() const;   // the factors actually in use, for the report and the status line
    QTabBar *tabs_ = nullptr;
    Plot *plot_ = nullptr, *resid_ = nullptr;
    QTableWidget *table_ = nullptr;
    QTextBrowser *findings_ = nullptr;
};
