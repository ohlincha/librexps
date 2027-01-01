// LibreXPS: the window.  LibreXPS [FILE|FOLDER...];  LIBREXPS_SHOT=out.png[,SECONDS[,TAB]] saves a screenshot and quits
#include "app/theme.h"
#include "gui/mainwindow.h"
#include "gui/remote.h"

#include <QSettings>
#include <QApplication>
#include "app/plot.h"

#include <QDialog>
#include <QIcon>
#include <QMouseEvent>
#include <QLabel>
#include <QListWidget>
#include <QStatusBar>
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
    if (const QString f = QSettings().value("speciesFile").toString(); !f.isEmpty()) w.useSpecies(f);
    const QStringList size = qEnvironmentVariable("LIBREXPS_SIZE", "1536x864").split(QLatin1Char('x'));
    w.resize(size.value(0).toInt(), size.value(1).toInt());
    w.show();
    // librexps-cli --remote: the window listens from the start (not for a screenshot run); when it cannot, the status line says why
    if (QString why; qEnvironmentVariable("LIBREXPS_SHOT").isEmpty() && !w.remote()->listen(&why)) w.statusBar()->addPermanentWidget(new QLabel(why, &w));
    if (app.arguments().size() > 1) w.openFiles(app.arguments().mid(1));
    if (qEnvironmentVariableIsSet("LIBREXPS_MODE"))
        if (auto *m = w.findChild<QListWidget *>()) m->setCurrentRow(qEnvironmentVariableIntValue("LIBREXPS_MODE"));
    if (qEnvironmentVariableIsSet("LIBREXPS_BOX"))   // test: right-drag a box over the plot from x0 to x1 (fractions of its width)
        QTimer::singleShot(1200, &w, [&w] {
            auto *p = w.findChild<Plot *>();
            if (!p) return;
            const QString b = qEnvironmentVariable("LIBREXPS_BOX");
            const QPointF a(p->width() * b.section(',', 0, 0).toDouble(), p->height() * 0.1), c(p->width() * b.section(',', 1, 1).toDouble(), p->height() * 0.8);
            QMouseEvent press(QEvent::MouseButtonPress, a, p->mapToGlobal(a), Qt::RightButton, Qt::RightButton, Qt::NoModifier);
            QMouseEvent move(QEvent::MouseMove, c, p->mapToGlobal(c), Qt::NoButton, Qt::RightButton, Qt::NoModifier);
            QMouseEvent release(QEvent::MouseButtonRelease, c, p->mapToGlobal(c), Qt::RightButton, Qt::NoButton, Qt::NoModifier);
            QApplication::sendEvent(p, &press);
            QApplication::sendEvent(p, &move);
            QApplication::sendEvent(p, &release);
        });
    const QString shot = qEnvironmentVariable("LIBREXPS_SHOT");
    if (!shot.isEmpty()) {
        const int tab = shot.section(',', 2, 2).isEmpty() ? -1 : shot.section(',', 2, 2).toInt();
        if (tab >= 0) QTimer::singleShot(500, &w, [&w, tab] { if (auto *t = w.findChild<QTabBar *>(QStringLiteral("lineTabs"))) t->setCurrentIndex(tab); });
        QTimer::singleShot(int(1000 * (shot.section(',', 1, 1).isEmpty() ? 2 : shot.section(',', 1, 1).toDouble())), &w, [&w, shot] {
            QWidget *top = &w;   // LIBREXPS_DETAILS=PLACE: the Details page instead
            if (qEnvironmentVariableIsSet("LIBREXPS_DETAILS")) {
                w.showDetails(qEnvironmentVariable("LIBREXPS_DETAILS"));
                if (auto *d = w.findChild<QDialog *>()) top = d;
                QApplication::processEvents();
            }
            top->grab().save(shot.section(',', 0, 0));
            QApplication::quit();
        });
    }
    return app.exec();
}
