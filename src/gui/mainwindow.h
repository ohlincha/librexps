#pragma once
#include "core/model.h"

#include <QMainWindow>

class Plot;
class QLabel;
class QListWidget;
class QPushButton;
class QTabBar;
class QTableWidget;
class QTextBrowser;
class QComboBox;

class MainWindow : public QMainWindow {
    Q_OBJECT
public:
    MainWindow();
    void openFiles(const QStringList &paths);

protected:
    void dragEnterEvent(QDragEnterEvent *e) override;
    void dropEvent(QDropEvent *e) override;

private:
    void check();             // all checks on what is open
    void showSample(int k);   // its regions as tabs
    void showRegion(int k);
    void clearAll();
    void updateSummary();
    void about();
    QStringList paths_;
    QVector<xps::Sample> samples_;
    QVector<xps::Finding> across_;
    QListWidget *modes_ = nullptr;
    QComboBox *sample_ = nullptr;
    QPushButton *open_ = nullptr, *clear_ = nullptr, *again_ = nullptr;
    QLabel *verdict_ = nullptr, *summary_ = nullptr, *status_ = nullptr;
    QTabBar *tabs_ = nullptr;
    Plot *plot_ = nullptr;
    QTableWidget *table_ = nullptr;
    QTextBrowser *findings_ = nullptr;
};
