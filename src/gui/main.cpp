// LibreXPS: the window.  LibreXPS [FILE|FOLDER...];  LIBREXPS_SHOT=out.png[,SECONDS[,TAB]] saves a screenshot and quits
#include "app/theme.h"
#include "gui/mainwindow.h"

#include <QApplication>
#include <QIcon>
#include <QListWidget>
#include <QTabBar>
#include <QTimer>

int main(int argc, char **argv) {
    QApplication app(argc, argv);
    QApplication::setOrganizationName(QStringLiteral("LibreXPS"));
    QApplication::setApplicationName(QStringLiteral("LibreXPS"));
    QApplication::setApplicationVersion(QStringLiteral(LIBREXPS_VERSION));
    Theme::apply(&app, Theme::saved("LIBREXPS_THEME"));
    QApplication::setWindowIcon(QIcon(QStringLiteral(":/icon.png")));
    MainWindow w;
    w.resize(1536, 864);
    w.show();
    if (app.arguments().size() > 1) w.openFiles(app.arguments().mid(1));
    if (qEnvironmentVariableIsSet("LIBREXPS_MODE"))
        if (auto *m = w.findChild<QListWidget *>()) m->setCurrentRow(qEnvironmentVariableIntValue("LIBREXPS_MODE"));
    const QString shot = qEnvironmentVariable("LIBREXPS_SHOT");
    if (!shot.isEmpty()) {
        const int tab = shot.section(',', 2, 2).isEmpty() ? -1 : shot.section(',', 2, 2).toInt();
        if (tab >= 0) QTimer::singleShot(500, &w, [&w, tab] { if (auto *t = w.findChild<QTabBar *>()) t->setCurrentIndex(tab); });
        QTimer::singleShot(int(1000 * (shot.section(',', 1, 1).isEmpty() ? 2 : shot.section(',', 1, 1).toDouble())), &w, [&w, shot] {
            w.grab().save(shot.section(',', 0, 0));
            QApplication::quit();
        });
    }
    return app.exec();
}
