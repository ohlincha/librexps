#include "gui/remote.h"

#include "app/plot.h"
#include "app/theme.h"
#include "core/fit_texts.h"
#include "gui/fitpage.h"
#include "gui/mainwindow.h"
#include "gui/remoteclient.h"

#include <QtWidgets>
#include <QJsonArray>
#include <QJsonDocument>
#include <QLocalServer>
#include <QLocalSocket>
#include <QDeadlineTimer>
#include <QRandomGenerator>
#include <QThread>

#include <algorithm>
#include <cerrno>
#include <cstring>
#include <limits>
#include <string>
#ifdef Q_OS_WIN
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#else
#include <fcntl.h>
#include <sys/stat.h>
#include <unistd.h>
#endif

namespace {
QString u(const char *t) { return QString::fromUtf8(t); }
QJsonArray list(const QStringList &l) { return QJsonArray::fromStringList(l); }
QJsonObject ok(QJsonObject o = {}) { o["ok"] = true; return o; }
QJsonObject no(const QString &why, const QStringList &choices = {}) {   // a question of the program is an answer with its choices
    QJsonObject o{{"ok", false}, {"error", why}};
    if (!choices.isEmpty()) o["choices"] = list(choices);
    return o;
}
QString plain(const QString &t) { return (Qt::mightBeRichText(t) ? QTextDocumentFragment::fromHtml(t).toPlainText() : t).trimmed(); }
QString said(const QLabel *l) { return l->isHidden() ? QString() : plain(l->text()); }
QStringList items(const QComboBox *c) { QStringList t; for (int i = 0; i < c->count(); ++i) t << c->itemText(i); return t; }
int find(const QStringList &names, const QString &what) {   // the whole name first, then the only one that begins so
    int hit = -1;
    for (int i = 0; i < names.size(); ++i) if (!names[i].compare(what, Qt::CaseInsensitive)) return i;
    for (int i = 0; i < names.size(); ++i) if (!what.isEmpty() && names[i].startsWith(what, Qt::CaseInsensitive)) { if (hit >= 0) return -1; hit = i; }
    return hit;
}
bool number(const QString &t, double *v) {
    bool good = false;
    *v = QString(t).replace(QLatin1Char(','), QLatin1Char('.')).toDouble(&good);
    return good && std::isfinite(*v);
}
void name(QObject *o, const char *commands) { o->setProperty("commands", QString::fromLatin1(commands)); }
#ifndef Q_OS_WIN
const mode_t kUmask = [] { const mode_t m = ::umask(0); ::umask(m); return m; }();   // read once at start: never toggled while others may make files
#endif
}  // namespace

QString Remote::socketName() { return xpsSocketName(); }

QJsonObject Remote::target(QStringList a, const QString &cmd, QString *file, bool *replace_) const {
    const bool replace = a.removeAll(u("--replace"));
    *replace_ = replace;
    const QString f = path(a.join(' '));
    if (f.isEmpty()) return no(u("Which file?"), {cmd + u(" FILE")});
    if (QFileInfo(f).isDir()) return no(u("This is a folder: ") + f);
    if (QFileInfo(f).isSymLink()) return no(u("This is a link to another file: ") + f + u(". Give the file itself."));
    if (!replace && QFileInfo::exists(f)) return no(u("%1 exists. Replace it?").arg(f), {cmd + QLatin1Char(' ') + f + u(" --replace")});
    *file = f;
    return {};
}

#ifndef Q_OS_WIN
static bool writeAll(int fd, const QByteArray &data) {
    for (qsizetype at = 0; at < data.size();) {
        const ssize_t n = ::write(fd, data.constData() + at, size_t(data.size() - at));
        if (n < 0 && errno == EINTR) continue;
        if (n <= 0) return false;
        at += n;
    }
    return ::fsync(fd) == 0;
}
#endif

// The data go into a file made new beside f (never through a link: O_EXCL | O_NOFOLLOW), written through the descriptor it
// was made with, and that file is then put at f's name. replace: rename(2), which replaces a link at f, never follows it.
// Else link(2), which fails when the name is taken (also by a link); where there are no hard links (a FAT stick) the data
// are written into f made new (O_EXCL: also refused when a link is there).
// In a folder others may write to, another program could put its own file at the temporary name before it is moved: after
// the move the file at f must be the very file written (same device and inode; on Windows same volume and file index),
// else nothing is removed and the answer says so.
bool Remote::place(const QString &f, bool replace, const QByteArray &data, QString *why) {
    const QFileInfo fi(f);
    const QString stem = fi.absolutePath() + u("/.") + fi.fileName() + QLatin1Char('.');
    const auto exists = [&] { *why = u("%1 exists. Replace it?").arg(f); return false; };
    const auto changed = [&] { *why = u("Not written: the file was changed by another program"); return false; };
#ifdef Q_OS_WIN
    // MoveFileEx puts the file made here at the name; with REPLACE_EXISTING a link there is replaced itself, not its target.
    // The file is made with our own handle (CREATE_NEW: never an existing name) and that handle is closed before the move:
    // Qt's QTemporaryFile keeps its handle open without FILE_SHARE_DELETE, and MoveFileEx then fails
    const std::wstring to = QDir::toNativeSeparators(f).toStdWString();
    std::wstring at;
    HANDLE h = INVALID_HANDLE_VALUE;
    for (int i = 0; i < 100 && h == INVALID_HANDLE_VALUE; ++i) {
        at = QDir::toNativeSeparators(stem + QString::number(QRandomGenerator::global()->generate64(), 36)).toStdWString();
        h = CreateFileW(at.c_str(), GENERIC_WRITE, 0, nullptr, CREATE_NEW, FILE_ATTRIBUTE_NORMAL, nullptr);
        if (h == INVALID_HANDLE_VALUE && GetLastError() != ERROR_FILE_EXISTS && GetLastError() != ERROR_ALREADY_EXISTS) break;
    }
    if (h == INVALID_HANDLE_VALUE) return *why = u("Not written: ") + f, false;
    bool written = true;
    for (qsizetype done = 0; written && done < data.size();) {
        DWORD n = 0;
        const DWORD part = DWORD(std::min<qsizetype>(data.size() - done, 1 << 24));
        written = WriteFile(h, data.constData() + done, part, &n, nullptr) && n > 0;
        done += n;
    }
    written = written && FlushFileBuffers(h);
    BY_HANDLE_FILE_INFORMATION mine{};   // which file it is: compared with the one at the name after the move
    written = written && GetFileInformationByHandle(h, &mine);
    written = CloseHandle(h) && written;   // closed before the move, also when writing failed
    if (!written) { DeleteFileW(at.c_str()); return *why = u("Not written: ") + f, false; }
    if (MoveFileExW(at.c_str(), to.c_str(), MOVEFILE_WRITE_THROUGH | (replace ? MOVEFILE_REPLACE_EXISTING : 0))) {
        // the name itself (a link there is not followed), opened for its attributes only: no other program is kept out
        const HANDLE t = CreateFileW(to.c_str(), FILE_READ_ATTRIBUTES, FILE_SHARE_READ | FILE_SHARE_WRITE | FILE_SHARE_DELETE, nullptr, OPEN_EXISTING,
                                     FILE_FLAG_OPEN_REPARSE_POINT | FILE_FLAG_BACKUP_SEMANTICS, nullptr);
        BY_HANDLE_FILE_INFORMATION now{};
        const bool same = t != INVALID_HANDLE_VALUE && GetFileInformationByHandle(t, &now) && now.dwVolumeSerialNumber == mine.dwVolumeSerialNumber &&
                          now.nFileIndexHigh == mine.nFileIndexHigh && now.nFileIndexLow == mine.nFileIndexLow;
        if (t != INVALID_HANDLE_VALUE) CloseHandle(t);
        return same || changed();
    }
    const DWORD e = GetLastError();
    DeleteFileW(at.c_str());
    if (!replace && (e == ERROR_ALREADY_EXISTS || e == ERROR_FILE_EXISTS)) return exists();
    *why = u("Not written: ") + f;
    return false;
#else
    // is the file at the name p still the one open as s (compared by device and inode; a link at p is not followed)?
    const auto same = [](const QByteArray &p, const struct stat &s) { struct stat now; return ::lstat(p.constData(), &now) == 0 && now.st_dev == s.st_dev && now.st_ino == s.st_ino; };
    QByteArray at;
    int fd = -1;
    for (int i = 0; i < 100 && fd < 0; ++i) {
        at = QFile::encodeName(stem + QString::number(QRandomGenerator::global()->generate64(), 36));
        fd = ::open(at.constData(), O_WRONLY | O_CREAT | O_EXCL | O_NOFOLLOW | O_CLOEXEC, 0600);   // nobody else reads it while written
        if (fd < 0 && errno != EEXIST) break;
    }
    if (fd < 0) return *why = QString::fromLocal8Bit(std::strerror(errno)), false;
    struct stat mine;   // the file written: kept open until it is known to be at f
    if (::fstat(fd, &mine) != 0) { const int e = errno; ::close(fd), ::unlink(at.constData()); return *why = QString::fromLocal8Bit(std::strerror(e)), false; }
    const QByteArray to = QFile::encodeName(f);
    // the mode it gets: that of the file replaced (a private file stays private), else the usual one (0666 less the umask)
    mode_t mode = 0;
    struct stat old;
    if (replace && ::lstat(to.constData(), &old) == 0 && S_ISREG(old.st_mode)) mode = old.st_mode & 07777;
    else mode = 0666 & ~kUmask;
    // a drive without modes (FAT, exFAT, some network drives) refuses fchmod: the file is written all the same
    const auto modeSet = [&] { return ::fchmod(fd, mode) == 0 || errno == EPERM || errno == EOPNOTSUPP || errno == ENOTSUP || errno == ENOSYS; };
    const bool written = writeAll(fd, data) && modeSet();
    bool done = false;
    int err = 0;
    if (written) {
        done = (replace ? ::rename(at.constData(), to.constData()) : ::link(at.constData(), to.constData())) == 0;
        err = errno;
    }
    if (done) {
        const bool ours = same(to, mine);
        if (!replace && same(at, mine)) ::unlink(at.constData());   // the second name, only while it is still the file written (renamed: gone already)
        ::close(fd);
        return ours || changed();   // another file at f: it is left as it is, and so is the temporary name
    }
    if (same(at, mine)) ::unlink(at.constData());   // only the file written, never one put there by another program
    ::close(fd);
    if (!written) return *why = u("Not written: ") + f, false;
    if (err == EEXIST) return exists();
    if (replace) return *why = QString::fromLocal8Bit(std::strerror(err)), false;
    // only where the drive has no hard links; any other failure of link(2) is said as it is
    if (err != EPERM && err != ENOTSUP && err != EOPNOTSUPP && err != ENOSYS && err != EXDEV && err != EMLINK) return *why = QString::fromLocal8Bit(std::strerror(err)), false;
    const int out = ::open(to.constData(), O_WRONLY | O_CREAT | O_EXCL | O_NOFOLLOW | O_CLOEXEC, 0666);
    if (out < 0) return errno == EEXIST ? exists() : (*why = QString::fromLocal8Bit(std::strerror(errno)), false);
    struct stat made;
    const bool known = ::fstat(out, &made) == 0;
    done = known && writeAll(out, data);
    // a failed write: f removed only while it is still the file made here (another program may have put its own there)
    if (!done && known && same(to, made)) ::unlink(to.constData());
    const bool ours = done && same(to, made);
    ::close(out);
    if (!done) return *why = u("Not written: ") + f, false;
    return ours || changed();
#endif
}
QJsonObject Remote::written(const QString &f, bool replace, QByteArray data, const QString &cmd, bool text) const {
#ifdef Q_OS_WIN
    if (text) data.replace("\n", "\r\n");   // as the window writes a text file
#else
    Q_UNUSED(text);
#endif
    QString why;
    if (!place(f, replace, data, &why)) return why.endsWith('?') ? no(why, {cmd + QLatin1Char(' ') + f + u(" --replace")}) : no(u("Not saved: ") + why);
    return ok({{"file", f}});
}
QString Remote::path(const QString &p) const { return p.isEmpty() ? p : QDir::cleanPath(QDir(cwd_.isEmpty() ? QDir::currentPath() : cwd_).absoluteFilePath(p)); }

void Remote::add(const QString &n, const QString &args, const QString &help, const QString &example, std::function<QJsonObject(const QStringList &)> run) {
    commands_ << Command{n, args, help, example, std::move(run)};
}

Remote::Remote(MainWindow *w) : QObject(w), w_(w), f_(w->fit_) {
    waitTimer_.setSingleShot(true);
    waitTimer_.setTimerType(Qt::PreciseTimer);   // a coarse timer may fire early (then set again) or up to 5 % late
    connect(&waitTimer_, &QTimer::timeout, this, &Remote::answerWaiting);
    qApp->installEventFilter(this);   // the modal dialogs shown: busy()
    const auto pages = [this] { QStringList t; for (int i = 0; i < w_->modes_->count(); ++i) t << w_->modes_->item(i)->text(); return t; };
    add("help", "[COMMAND | page | marks | species | about]", "All commands; or a text of the Help menu, opened in the window (close it with: close)", "help species", [this](const QStringList &a) {
        const QString t = a.value(0).toLower();
        if (t == "about") return ok({{"text", u("LibreXPS %1. Fits XPS spectra and checks peak fits: analysis only, no instrument control. MIT licence.").arg(QLatin1String(LIBREXPS_VERSION))}});
        if (t == "page" || t == "marks" || t == "species") {
            w_->showHelp(t == "species" ? t : t == "page" && a.size() > 1 ? a.mid(1).join(' ').toLower() : QString());
            return ok({{"text", w_->helpText_->toPlainText()}, {"next", "close"}});
        }
        QJsonArray all;
        for (const Command &c : commands_) if (t.isEmpty() || c.name == t) all << QJsonObject{{"command", c.name}, {"arguments", c.args}, {"help", c.help}, {"example", u("librexps-cli --remote ") + c.example}};
        return all.isEmpty() ? no(u("No command ") + t, {"help"}) : ok({{"commands", all}});
    });
    add("state", "", "Files, sample, page, line, model, verdicts, messages, and whether a fit runs", "state", [this](const QStringList &) { return ok(state()); });
    add("open", "FILE|FOLDER...", "Opens fit files, spectra, saved fits or whole folders beside those open", "open sample.xlsx", [this](const QStringList &a) {
        QStringList f;
        for (const QString &p : a) if (f << path(p); !QFileInfo::exists(f.last())) return no(u("No such file: ") + f.last());
        if (f.isEmpty()) return no(u("Which files?"), {"open FILE"});
        w_->openFiles(f), w_->showMode();
        QJsonObject o = state();
        if (!w_->notOpened_.isEmpty() && w_->samples_.isEmpty()) return o["error"] = u("Nothing opened"), o["ok"] = false, o;
        return ok(o);
    });
    add("clear", "", "Closes all samples. Files are not changed", "clear", [this](const QStringList &) { w_->clear_->click(); return ok(state()); });
    add("page", "NAME", "Shows a page (mode)", "page Fit", [this, pages](const QStringList &a) {
        const int k = find(pages(), a.join(' '));
        if (k < 0) return no(u("Which page?"), pages());
        w_->modes_->setCurrentRow(k);
        return ok(state());
    });
    add("sample", "NAME", "Shows a sample", "sample Example", [this](const QStringList &a) {
        const int k = find(items(w_->sample_), a.join(' '));
        if (k < 0) return no(w_->samples_.isEmpty() ? u("No files open") : u("Which sample?"), items(w_->sample_));
        w_->sample_->setCurrentIndex(k), w_->showMode();
        return ok(state());
    });
    add("tab", "LINE", "Shows a line of the sample (pages Check fits and Fit)", "tab \"C 1s\"", [this](const QStringList &a) {
        const int m = w_->modes_->currentRow();
        if (m > 1) return no(u("This page has no lines."), {"page Check fits", "page Fit"});
        if (m == 1) if (const QJsonObject e = needFit(false); !e.isEmpty()) return e;
        QTabBar *t = m ? f_->tabs_ : w_->tabs_;
        QStringList n;
        for (int i = 0; i < t->count(); ++i) n << plain(t->tabText(i)).remove('&');
        const int k = find(n, a.join(' '));
        if (k < 0) return no(u("Which line?"), n);
        t->setCurrentIndex(k);
        return ok(state());
    });
    addFit();
    add("table", "", "The table of the page: columns, units, rows", "table", [this](const QStringList &) { return tableNow(); });
    add("answers", "", "What the page says on the right: verdict, text, what to do", "answers", [this](const QStringList &) { return answersNow(); });
    add("details", "[PLACE]", "Page Check fits: opens the details of the checks, at a line", "details \"C 1s\"", [this](const QStringList &a) {
        if (w_->assessed_.isEmpty()) return no(u("No files open"));
        w_->showDetails(a.join(' '));
        return ok({{"text", w_->detailsText_ ? w_->detailsText_->toPlainText() : QString()}, {"next", "close"}});
    });
    add("close", "", "Closes the dialog or the window of help or details that is open", "close", [this](const QStringList &) {
        if (auto *d = qobject_cast<QDialog *>(QApplication::activeModalWidget())) { d->reject(); return ok(state()); }
        bool closed = false;
        for (QDialog *d : {w_->details_, w_->help_}) if (d && d->isVisible()) d->close(), closed = true;
        return closed ? ok(state()) : no(u("No dialog is open."));
    });
    add("save", "FILE [--replace]", "FILE.json: the fit (page Fit). Any other name: the report of all samples as text", "save report.txt", [this](const QStringList &a) {
        QStringList rest = a;
        rest.removeAll(u("--replace"));
        const bool fit = rest.join(' ').endsWith(".json", Qt::CaseInsensitive);
        if (fit) if (const QJsonObject e = needFit(false); !e.isEmpty()) return e;
        if (!fit && w_->samples_.isEmpty()) return no(u("No files open"), {"open FILE"});
        QString f;
        bool replace = false;
        if (const QJsonObject e = target(a, u("save"), &f, &replace); !e.isEmpty()) return e;
        const QJsonObject o = fit ? written(f, replace, xps::fit::saveBytes({f_->seen(-1)}), u("save"), false) : written(f, replace, w_->reportText().toUtf8(), u("save"), true);
        if (o["ok"].toBool() && !fit) w_->status_->setText(u("Report saved: ") + f);
        return o;
    });
    add("export", "FILE [--replace]", "The table of the page as text with tabs", "export table.txt", [this](const QStringList &a) {
        const QJsonObject t = tableNow();
        if (!t["ok"].toBool()) return t;
        QString f;
        bool replace = false;
        if (const QJsonObject e = target(a, u("export"), &f, &replace); !e.isEmpty()) return e;
        return written(f, replace, t["text"].toString().toUtf8(), u("export"), false);
    });
    add("copy", "table|report", "To the clipboard: the table of the page, or the report", "copy table", [this](const QStringList &a) {
        if (a.value(0) == "report") { if (!w_->copy_->isEnabled()) return no(u("No files open")); w_->copy_->trigger(); return ok(); }
        if (a.value(0) != "table") return no(u("Copy what?"), {"copy table", "copy report"});
        const QJsonObject t = tableNow();
        if (t["ok"].toBool()) QApplication::clipboard()->setText(t["text"].toString());
        return t["ok"].toBool() ? ok() : t;
    });
    add("species-file", "[FILE.json | none]", "Your own species: which file is in use, another one, or the built-in species only", "species-file mine.json", [this](QStringList a) {
        if (a.size() == 1) {
            const bool none = a[0].compare(QLatin1String("none"), Qt::CaseInsensitive) == 0;
            if (!w_->useSpecies(none ? QString() : path(a[0]))) return no(w_->status_->text());
        } else if (!a.isEmpty()) return no(u("One file, or: none."), {"species-file mine.json", "species-file none"});
        const QString f = QSettings().value("speciesFile").toString();
        return ok({{"species_file", f.isEmpty() ? u("none, built-in species only") : f}});
    });
    add("factors", "[instrument | file FILE.csv | estimate | save FILE.csv [--replace]]", "Sensitivity factors: list, choose, estimate from the open files, save the estimate", "factors file rsf.csv", [this](QStringList a) {
        const QString what = a.isEmpty() ? QString() : a.takeFirst();
        if (what == "save") {
            if (w_->estimate_.isEmpty()) return no(u("No factors can be estimated from the files open."));
            QString f;
            bool replace = false;
            if (const QJsonObject e = target(a, u("factors save"), &f, &replace); !e.isEmpty()) return e;
            return written(f, replace, xps::rsfCsv(w_->estimate_).toUtf8(), u("factors save"), true);
        }
        a.removeAll(u("--replace"));
        const QString f = path(a.join(' '));
        if (!what.isEmpty()) {
            if (f_->running()) return no(u("A fit is running."), {"fit wait", "fit cancel"});
            const int k = QStringList{"instrument", "file", "estimate"}.indexOf(what);
            if (k < 0) return no(u("Which factors?"), {"factors instrument", "factors file FILE", "factors estimate"});
            if (k == 1 && f.isEmpty()) return no(u("Which file?"), {"factors file FILE"});
            if (k == 2 && w_->estimate_.isEmpty()) return no(u("No factors can be estimated from the files open."));
            QString why;
            if (!w_->useRsf(k, f, &why)) return no(u("Not read: ") + why);
            w_->rsfSource_->setCurrentIndex(k), w_->showMode();
        }
        QJsonObject v;
        for (auto i = xps::rsf().cbegin(); i != xps::rsf().cend(); ++i) v[i.key()] = i.value();
        return ok({{"in_use", w_->rsfLabel()}, {"factors", v}});
    });
    add("check", "", "Checks the files again", "check", [this](const QStringList &) {
        if (w_->modes_->currentRow() == 1) return no(u("On the page Fit this button fits again."), {"fit start"});
        if (!w_->again_->isEnabled()) return no(u("No files open"));
        w_->again_->click();
        return ok(state());
    });
    add("theme", "light|dark|system", "Appearance of the window", "theme light", [this](const QStringList &a) {
        for (QAction *x : w_->menuBar()->findChildren<QAction *>()) if (x->isCheckable() && !a.isEmpty() && x->property("theme").toString() == a[0]) { x->trigger(); return ok({{"theme", a[0]}}); }
        return no(u("Which theme?"), {"light", "dark", "system"});
    });
    add("points", "on|off", "A marker at each measured point", "points on", [this](const QStringList &a) {
        if (a.value(0) != "on" && a.value(0) != "off") return no(u("On or off?"), {"on", "off"});
        for (QAction *x : w_->menuBar()->findChildren<QAction *>()) if (x->property("commands").toString() == "points") x->setChecked(a[0] == "on");
        return ok({{"points", a[0]}});
    });
    add("zoom", "LO HI | reset", "The energies shown in the plot (eV)", "zoom 280 292", [this](const QStringList &a) {
        const int m = w_->modes_->currentRow();
        if (m > 1) return no(u("This page has no plot."), {"page Check fits", "page Fit"});
        Plot *p = m ? f_->plot_[0] : w_->plot_;
        double lo = 0, hi = 0;
        if (a.value(0) == "reset") p->resetView();
        else if (a.size() != 2 || !number(a[0], &lo) || !number(a[1], &hi) || lo == hi) return no(u("From where to where?"), {"zoom LO HI", "zoom reset"});
        else p->showX(std::min(lo, hi), std::max(lo, hi));
        return ok();
    });
    add("picture", "FILE.png [--replace]", "The window, or the dialog that is open, as a picture", "picture window.png", [this](const QStringList &a) {
        QString f;
        bool replace = false;
        if (const QJsonObject e = target(a, u("picture"), &f, &replace); !e.isEmpty()) return e;
        QWidget *shown = QApplication::activeModalWidget() ? QApplication::activeModalWidget() : w_;
        QByteArray png;
        QBuffer buffer(&png);
        if (!buffer.open(QIODevice::WriteOnly) || !shown->grab().save(&buffer, "PNG")) return no(u("Not saved: ") + f);
        return written(f, replace, png, u("picture"), false);
    });
    // the window closes without a question; here a fit under way is asked about, as it would be lost
    add("quit", "[--anyway]", "Closes the program. While a fit runs it asks first: --anyway closes all the same. A fit not saved is lost", "quit", [this](const QStringList &a) {
        if (f_->running() && !a.contains(u("--anyway"))) return no(u("A fit is running and is lost when the program closes. Quit all the same?"), {"fit wait", "quit --anyway"});
        if (f_->running()) f_->cancel_->click();
        quitting_ = true, quitWhy_.clear();
        QTimer::singleShot(100, this, [this] {
            quitting_ = false;
            if (QApplication::activeModalWidget() || busy()) { quitWhy_ = u("Not closed: a dialog was open."); return; }
            if (!w_->close()) { quitWhy_ = u("Not closed."); return; }
            QApplication::quit();
        });
        return ok({{"closing", true}});
    });
    bind();
    connect(f_, &FitPage::changed, this, &Remote::answerWaiting);
}

QJsonObject Remote::needFit(bool peaks) {
    if (w_->samples_.isEmpty()) return no(u("No files open"), {"open FILE"});
    if (w_->modes_->currentRow() != 1) return no(u("This belongs to the page Fit."), {"page Fit"});
    if (f_->running()) return no(u("A fit is running."), {"fit wait", "fit cancel"});
    if (!f_->now()) return no(u("There is no fit."), {"fit start"});
    if (peaks && !f_->shown()) return no(u("This line has no fit."), {"tab LINE"});
    return {};
}
QJsonObject Remote::edited(const QString &why) const {   // after a change that fits again
    if (!f_->running()) return no(u("Not changed: ") + why);
    return ok({{"busy", true}, {"next", "fit wait"}});
}
QJsonObject Remote::selectPeak(const QString &n) {
    const xps::fit::Fit *f = f_->shown();
    const int k = n.toInt();
    if (k < 1 || k > f->model.peaks.size()) { QStringList c; for (int i = 1; i <= f->model.peaks.size(); ++i) c << QString::number(i); return no(u("Which peak? The number in the table."), c); }
    f_->both_->setChecked(false);   // peaks are changed in one plot
    f = f_->shown();                // unticking can put another fit on show: the one read before may be gone
    if (!f || k > f->model.peaks.size()) return no(u("Which peak? The number in the table."), {});
    for (int i = 0; i < f->model.peaks.size(); ++i) if (xps::fit::numberOf(*f, i) == k) { f_->select(f->model.peaks[i].name); break; }
    return {};
}
QJsonObject Remote::peakSet(const QStringList &a) {   // N PROPERTY VALUE
    const QStringList props{"line", "shape", "position", "width", "area", "splitting", "ratio"};
    if (const QJsonObject e = selectPeak(a.value(0)); !e.isEmpty()) return e;
    const int what = find(props, a.value(1));
    if (what < 0) return no(u("Which property?"), props);
    const QString v = a.mid(2).join(' ');
    if (what < 2) {   // the lists in the table
        auto *c = qobject_cast<QComboBox *>(f_->table_->cellWidget(a[0].toInt() - 1, what + 1));
        if (!c) return no(u("This peak has no such list."));
        QStringList names = items(c), tips;
        for (int i = 0; i < c->count(); ++i) tips << c->itemData(i, Qt::ToolTipRole).toString();
        int k = find(names, v);
        if (k < 0) k = find(tips, v);
        if (k < 0) return no(u("Which %1?").arg(props[what]), names);
        if (k == c->currentIndex()) return no(u("Not changed: it is so already."));
        emit c->activated(k);
        QCoreApplication::sendPostedEvents(f_);
        return edited(u("not possible for this peak."));
    }
    double x = 0;
    if (what >= 5) {
        QLineEdit *e = f_->pair_[what - 5];
        if (e->isHidden()) return no(u("This peak is no doublet."));
        if (!number(v, &x)) return no(u("Which value?"));
        e->setText(v), f_->setPair(what - 5);
        return edited(u("not a value for this."));
    }
    QComboBox *how = f_->how_[what - 2];
    QLineEdit *value = f_->value_[what - 2];
    int k = v == "fixed" ? 1 : find(items(how), v);
    if (number(v, &x)) k = 1, value->setText(QString(v).replace(',', '.'));
    if (k < 0) return no(u("A number (then fixed), or one of these:"), items(how));
    f_->setParam(what - 2, k);
    return edited(u("not a value for this, or it is so already."));
}

void Remote::addFit() {
    add("fit", "start | wait [SECONDS] | cancel", "Fits again; waits until the fit is done (600 s when no limit is given); stops it", "fit wait 120", [this](const QStringList &a) {
        const QString t = a.value(0).toLower();   // as read() takes a wait: any case
        if (t == "wait") return ok(state());   // the socket answers when the fit is done
        if (t == "cancel") { if (!f_->running()) return no(u("No fit is running.")); f_->cancel_->click(); return ok(state()); }
        if (t != "start") return no(u("What?"), {"fit start", "fit wait", "fit cancel"});
        if (const QJsonObject e = needFit(false); !e.isEmpty() && (f_->running() || w_->samples_.isEmpty() || w_->modes_->currentRow() != 1)) return e;
        w_->again_->click();
        return edited(u("nothing to fit."));
    });
    add("model", "proposed|other|file|edited [both on|off]", "Which model of the line is used; both: the two models side by side", "model other", [this](const QStringList &a) {
        if (const QJsonObject e = needFit(false); !e.isEmpty()) return e;
        const QStringList names{"proposed", "other", "file", "edited"};
        QRadioButton *b[4] = {f_->proposed_, f_->other_, f_->file_, f_->edit_};
        QStringList there;
        for (int i = 0; i < 4; ++i) if (!b[i]->isHidden() && b[i]->isEnabled()) there << names[i];
        const bool both = !f_->both_->isHidden();
        if (both) there << "both on" << "both off";
        if (a.value(0) == "both" && both && (a.value(1) == "on" || a.value(1) == "off")) { f_->both_->setChecked(a[1] == "on"); return ok(state()); }
        if (a.size() != 1 || !there.contains(a[0])) return no(u("Which model?"), there);
        b[names.indexOf(a[0])]->click();
        return ok(state());
    });
    add("background", "TYPE", "Background of the line: shirley, shirley-static, linear, tougaard", "background linear", [this](const QStringList &a) {
        if (const QJsonObject e = needFit(); !e.isEmpty()) return e;
        QStringList ids;
        for (int i = 0; i < f_->back_->count(); ++i) ids << f_->back_->itemData(i).toString();
        const int k = ids.indexOf(a.join('-').toLower());
        if (k < 0) return no(u("Which background?"), ids);
        f_->back_->setCurrentIndex(k);
        emit f_->back_->activated(k);
        return edited(u("it is so already."));
    });
    add("range", "LO HI | reset", "The energies fitted (eV)", "range 280 294", [this](const QStringList &a) {
        if (const QJsonObject e = needFit(); !e.isEmpty()) return e;
        double lo = 0, hi = 0;
        if (a.value(0) == "reset") {
            const auto r = f_->range_.constFind(f_->now()->data[f_->line_].name);
            if (f_->kind() != FitPage::Edited || r == f_->range_.cend()) return no(u("Not changed: it is as it was."));
            lo = r->first, hi = r->second;
        } else if (a.size() != 2 || !number(a[0], &lo) || !number(a[1], &hi)) return no(u("From where to where?"), {"range LO HI", "range reset"});
        f_->setRange(std::min(lo, hi), std::max(lo, hi));
        return edited(u("the same range, too few points, or a peak would lie outside."));
    });
    add("peak", "add BE | remove N | select N | set N line|shape|position|width|area|splitting|ratio VALUE | move N BE", "Changes the peaks of the line; N as in the table. VALUE of position, width, area: a number (fixed), fixed, free, or \"with peak 2\"",
        "peak set 2 position 286.4", [this](const QStringList &a) {
        if (const QJsonObject e = needFit(); !e.isEmpty()) return e;
        const QString t = a.value(0);
        double be = 0;
        if (t == "add") {
            const xps::fit::Fit *f = f_->shown();
            if (!number(a.value(1), &be) || be < f->be.first() || be > f->be.last()) return no(u("At which energy? %1 to %2 eV.").arg(f->be.first(), 0, 'f', 1).arg(f->be.last(), 0, 'f', 1));
            f_->both_->setChecked(false), f_->addPeak(be);
            return edited(u("no fit."));
        }
        if (t == "set") return peakSet(a.mid(1));
        if (t != "remove" && t != "select" && t != "move") return no(u("What?"), {"peak add BE", "peak remove N", "peak select N", "peak set N PROPERTY VALUE", "peak move N BE"});
        if (t == "move" && !number(a.value(2), &be)) return no(u("To which energy?"));
        if (const QJsonObject e = selectPeak(a.value(1)); !e.isEmpty()) return e;
        if (t == "select") return ok(state());
        if (t == "move") f_->moveTop(QPointF(be, f_->top_.y()));
        else if (f_->remove_->isEnabled()) f_->removePeak();
        return edited(u("the last peak stays."));
    });
    add("undo", "", "Takes back the last change of the model", "undo", [this](const QStringList &) {
        if (const QJsonObject e = needFit(false); !e.isEmpty()) return e;
        if (f_->undo_.isEmpty()) return no(u("Nothing to undo."));
        f_->undoButton_->click();
        return ok(state());
    });
}

QJsonObject Remote::state() const {
    const bool fit = w_->modes_->currentRow() == 1;
    QStringList messages;
    for (const QLabel *l : {w_->status_, w_->unread_, static_cast<QLabel *>(fit ? f_->message_ : w_->lineNote_)}) if (const QString t = said(l); !t.isEmpty()) messages << t;
    QJsonObject o{{"version", LIBREXPS_VERSION}, {"files", list(w_->paths_)}, {"samples", list(items(w_->sample_))}, {"sample", w_->sample_->currentText()},
                  {"page", w_->modes_->currentItem() ? w_->modes_->currentItem()->text() : QString()}, {"factors", w_->rsfLabel()}, {"busy", f_->running()}, {"messages", list(messages)}};
    if (f_->running()) o["lines_done"] = f_->finished_->load(), o["lines"] = f_->progress_->maximum();
    if (w_->modes_->currentRow() < 2) {
        QTabBar *t = fit ? f_->tabs_ : w_->tabs_;
        QStringList n;
        for (int i = 0; i < t->count(); ++i) n << plain(t->tabText(i)).remove('&');
        o["tabs"] = list(n), o["tab"] = n.value(t->currentIndex());
    }
    if (fit && f_->now() && !f_->running()) {
        o["model"] = f_->kind() == FitPage::Edited ? "edited" : f_->kind() == FitPage::FromFile ? "file" : f_->line_ >= 0 && f_->line_ < f_->now()->data.size() && f_->chosen(f_->now()->data[f_->line_].name) ? "other" : "proposed";
        o["background"] = f_->back_->currentData().toString();
        if (const auto *s = f_->shown(); s && !s->be.isEmpty()) {
            o["range"] = QJsonArray{s->be.first(), s->be.last()};
            for (int i = 0; i < s->model.peaks.size(); ++i) if (s->model.peaks[i].name == f_->peak_) o["peak"] = xps::fit::numberOf(*s, i);
        }
        o["can_undo"] = !f_->undo_.isEmpty();
    }
    if (const QJsonObject a = answersNow(); a["ok"].toBool()) o["answers"] = a["answers"];
    if (quitting_) o["closing"] = true;
    if (!quitWhy_.isEmpty()) o["quit"] = quitWhy_;
    QJsonArray bad;   // every file left out, by reason (the window shows a few, and the rest on a click)
    for (auto i = w_->notOpened_.cbegin(); i != w_->notOpened_.cend(); ++i) bad << QJsonObject{{"reason", i.key()}, {"files", list(*i)}};
    if (!bad.isEmpty()) o["not_opened"] = bad;
    if (const QWidget *d = QApplication::activeModalWidget()) o["dialog"] = d->windowTitle();
    QStringList shown;   // the windows of help and details (close: close)
    for (const QDialog *d : {w_->details_, w_->help_}) if (d && d->isVisible()) shown << d->windowTitle();
    if (!shown.isEmpty()) o["windows"] = list(shown);
    return o;
}
QJsonObject Remote::answersNow() const {
    if (w_->samples_.isEmpty()) return no(u("No files open"), {"open FILE"});
    QJsonArray all;
    const auto put = [&](const QString &about, const QLabel *word, const QLabel *text, const QLabel *todo) { all << QJsonObject{{"about", about}, {"verdict", said(word)}, {"text", said(text)}, {"to_do", said(todo)}}; };
    if (w_->modes_->currentRow() == 1) {
        if (f_->running()) return no(u("A fit is running."), {"fit wait", "fit cancel"});
        for (int k = 0; k < 3; ++k) if (!f_->box_[k]->isHidden()) put(QStringList{"this fit", "amounts", "species"}[k], f_->word_[k], f_->text_[k], f_->todo_[k]);
        return ok({{"answers", all}});
    }
    for (int k = 0; k < 2; ++k) if (!w_->answerBox_[k]->isHidden()) put(k ? "species" : "amounts", w_->answerWord_[k], w_->answerText_[k], w_->answerTodo_[k]);
    QJsonObject o{{"answers", all}, {"checked", said(w_->checked_)}};
    if (w_->modes_->currentRow() > 1) o["note"] = w_->gridNote_->toPlainText();
    return ok(o);
}
QJsonObject Remote::tableNow() const {
    if (w_->samples_.isEmpty()) return no(u("No files open"), {"open FILE"});
    const int m = w_->modes_->currentRow();
    if (m == 1 && f_->running()) return no(u("A fit is running."), {"fit wait", "fit cancel"});
    const QTableWidget *t = m == 0 ? w_->table_ : m == 1 ? f_->table_ : w_->grid_;
    if (!t->rowCount()) return no(u("This page has no table."));
    static const QRegularExpression unit(u("^(.*\\S)\\s*\\((eV|cps eV|at\\.%|%|σ)\\)$"));
    QStringList heads, units, text;
    for (int c = 0; c < t->columnCount(); ++c) {
        const auto *h = t->horizontalHeaderItem(c);
        const QString s = h ? h->text().simplified() : QString();
        const auto x = unit.match(s);
        heads << (x.hasMatch() ? x.captured(1) : s), units << (x.hasMatch() ? x.captured(2) : s == u("at.%") || s == u("eV") ? s : QString());
    }
    QJsonArray rows;
    for (int r = 0; r < t->rowCount(); ++r) {
        QStringList row;
        for (int c = 0; c < t->columnCount(); ++c) {
            const auto *b = qobject_cast<const QComboBox *>(t->cellWidget(r, c));
            const auto *l = qobject_cast<const QLabel *>(t->cellWidget(r, c));
            const auto *i = t->item(r, c);
            row << (b ? b->currentText() : l ? plain(l->text()) : i ? i->text().isEmpty() ? i->toolTip() : i->text() : QString()).simplified();
        }
        rows << list(row), text << row.join('\t');
    }
    QString all = heads.join('\t') + '\n' + text.join('\n') + '\n';   // what "Copy table" copies, where the page has it
    if (m == 1) { const auto f = f_->seen(-1); all = xps::fit::table(f) + '\n' + xps::fit::notes(f); }
    if (const int k = w_->sample_->currentIndex(); m == 4 && k >= 0 && k < w_->assessed_.size()) all = xps::amountsTable(w_->assessed_[k]);
    return ok({{"columns", list(heads)}, {"units", list(units)}, {"rows", rows}, {"text", all}});
}

bool Remote::eventFilter(QObject *o, QEvent *e) {
    if (e->type() == QEvent::Show && o->isWidgetType()) {
        auto *d = static_cast<QWidget *>(o);
        if (d->isWindow() && d->isModal()) modal_ << qMakePair(QPointer<QWidget>(d), QThread::currentThread()->loopLevel());
    }
    return false;
}

bool Remote::busy() {
    // a modal dialog counts while it is shown, and after that while its event loop runs (exec has not returned)
    const int now = QThread::currentThread()->loopLevel();
    modal_.erase(std::remove_if(modal_.begin(), modal_.end(), [now](const auto &m) { return (!m.first || m.first->isHidden()) && now <= m.second; }), modal_.end());
    return !modal_.isEmpty();
}

// whether a command may be carried out now (also a wait, which read() keeps open itself); empty: it may
QJsonObject Remote::refused(const QString &n, const QStringList &a) {
    // what only informs (state, the list of commands, the About text) may come at any time; help that opens a window may not
    const bool info = n == "state" || (n == "help" && !QStringList{"page", "marks", "species"}.contains(a.value(0).toLower()));
    if (quitting_ && !info) return no(u("closing"));
    if (f_->running() && QStringList{"open", "clear", "sample", "check"}.contains(n)) return no(u("A fit is running."), {"fit wait", "fit cancel"});
    const bool dialogToo = info || n == "picture" || n == "close" || (n == "fit" && a.value(0).toLower() == "wait");   // help that opens a window: not over a dialog
    if (QApplication::activeModalWidget() && !dialogToo) return no(u("A dialog is open. Close it first."), {"close"});
    // a dialog closed, but the window action that showed it has not returned yet
    if (!dialogToo && busy()) return no(u("busy"), {"state"});
    if (depth_ > 0 && !info) return no(u("Another command is carried out. Try again."));
    return {};
}
QJsonObject Remote::handle(const QJsonObject &q) {
    const QString n = q["cmd"].toString().toLower();
    QStringList a, names;
    for (const auto &v : q["args"].toArray()) a << v.toVariant().toString();
    if (const QJsonObject e = refused(n, a); !e.isEmpty()) return e;
    for (const Command &c : commands_) {
        names << c.name;
        if (c.name != n) continue;
        const QString before = cwd_;
        cwd_ = q["cwd"].toString();
        const QPointer<Remote> self(this);
        ++depth_;
        QJsonObject o = c.run(a);
        if (self) --depth_, cwd_ = before;
        return o;
    }
    return no(n.isEmpty() ? u("Which command?") : u("No command ") + n, names);
}

static constexpr qint64 kLongest = 1 << 20;   // bytes of one command
static constexpr int kClients = 8;            // connections at once
static constexpr int kWaitMs = 10000;         // for a whole command: else the connection is dropped

// The clock of a connection: its timer drops the connection at the end, and read() checks the same monotonic end before
// it takes a complete command (when the window was held up, a readyRead may be handled before the overdue timer).
static void clockOn(QLocalSocket *s) {
    if (auto *t = s->findChild<QTimer *>(u("wait"))) t->start(kWaitMs);
    s->setProperty("deadline", QDeadlineTimer(kWaitMs, Qt::PreciseTimer).deadlineNSecs());
}
static void clockOff(QLocalSocket *s) {
    if (auto *t = s->findChild<QTimer *>(u("wait"))) t->stop();
    s->setProperty("deadline", QVariant());
}
static bool late(const QLocalSocket *s) {
    const QVariant d = s->property("deadline");
    return d.isValid() && QDeadlineTimer::current(Qt::PreciseTimer).deadlineNSecs() >= d.toLongLong();
}
static void send(QLocalSocket *s, const QJsonObject &o) { s->write(QJsonDocument(o).toJson(QJsonDocument::Compact) + '\n'), s->flush(); }

Remote::~Remote() {
    if (server_) server_->close();   // the socket goes before the lock is let go
}

bool Remote::listen(QString *why) {
    if (server_ && server_->isListening()) return true;
    const QString another = u("Commands (librexps-cli --remote) go to the window opened first");
    const auto refuse = [&](const QString &e) {
        *why = e;
        lock_.reset();
        return false;
    };
    QString err;
    const QString name = xpsSocketName(&err, true);
    if (name.isEmpty()) return refuse(u("No commands from outside: ") + err);
    // one window per user: the lock first, before anything at the socket is touched. It is held as long as the window
    // lives, so a busy window is not taken for a crashed one
    if (!lock_) {
        auto lock = std::make_unique<QLockFile>(remoteLockPath(name));
        lock->setStaleLockTime(0);   // stale only when its program is gone
        if (!lock->tryLock(0))
            return refuse(lock->error() == QLockFile::LockFailedError ? another : u("No commands from outside: cannot lock ") + remoteLockPath(name));
        lock_ = std::move(lock);
    }
#ifdef Q_OS_UNIX
    // something at the socket's place while we hold the lock: removed only when it is our own socket and nobody answers
    // (left by a crash); a live one or anything else stays, and we refuse
    {
        const QByteArray at = QFile::encodeName(name);
        struct stat st;
        if (::lstat(at.constData(), &st) == 0) {
            if (!S_ISSOCK(st.st_mode) || st.st_uid != ::getuid()) return refuse(u("No commands from outside: %1 is in the way").arg(name));
            QLocalSocket other;
            other.connectToServer(name);
            if (other.waitForConnected(1000)) return refuse(another);
            if (other.error() != QLocalSocket::ConnectionRefusedError) return refuse(u("No commands from outside: %1: %2").arg(name, other.errorString()));
            QLocalServer::removeServer(name);
        }
    }
#else
    // whoever answers at the name already keeps it: Windows lets a second listener share a pipe name, so this is the check there
    {
        QLocalSocket other;
        other.connectToServer(name);
        if (other.waitForConnected(300)) return refuse(another);
        if (other.error() != QLocalSocket::ServerNotFoundError) return refuse(u("No commands from outside: %1: %2").arg(name, other.errorString()));
    }
#endif
    if (!server_) {
        server_ = new QLocalServer(this);
        connect(server_, &QLocalServer::newConnection, this, [this] {
            while (QLocalSocket *s = server_->nextPendingConnection()) {
                connect(s, &QLocalSocket::disconnected, s, &QObject::deleteLater);
                if (clients_ >= kClients) {
                    send(s, no(u("Too many connections at once. Try again.")));
                    s->disconnectFromServer();
                    continue;
                }
                ++clients_;
                s->setProperty("counted", true);
                const auto gone = [this, s] { if (s->property("counted").toBool()) s->setProperty("counted", false), --clients_; };
                connect(s, &QLocalSocket::disconnected, this, gone);
                connect(s, &QObject::destroyed, this, [this](QObject *x) { if (x->property("counted").toBool()) --clients_; });
                connect(s, &QLocalSocket::disconnected, this, [this, s] {   // its open wait goes with it
                    const auto n = waiting_.size();
                    waiting_.erase(std::remove_if(waiting_.begin(), waiting_.end(), [s](const Waiting &x) { return !x.socket || x.socket == s; }), waiting_.end());
                    if (waiting_.size() != n) scheduleWait();
                });
                s->setReadBufferSize(kLongest);
                auto *wait = new QTimer(s);   // a command not complete in time: the connection goes
                wait->setObjectName(u("wait"));
                wait->setSingleShot(true);
                wait->setTimerType(Qt::PreciseTimer);   // a coarse timer may fire up to 5 % early: a command in time would be dropped
                connect(wait, &QTimer::timeout, s, [s] { s->abort(); });
                clockOn(s);
                connect(s, &QLocalSocket::readyRead, this, [this, s] { read(s); });
                read(s);
            }
        });
    }
#ifdef Q_OS_WIN
    server_->setSocketOptions(QLocalServer::UserAccessOption);   // the pipe: this user only
#else
    // the socket's folder is this user's alone (remotename.h); no options: Qt would put a new socket over an old one
    server_->setSocketOptions(QLocalServer::NoOptions);
#endif
    if (!server_->listen(name)) return refuse(u("No commands from outside: ") + server_->errorString());
    return true;
}

void Remote::read(QLocalSocket *s) {
    const QPointer<QLocalSocket> there = s;
    // too long: said once, the rest is read and dropped. Hanging up while the sender still writes loses the answer on macOS
    if (s->property("dropped").toBool()) { s->readAll(); return; }
    if (s->bytesAvailable() >= kLongest && !s->canReadLine()) { s->setProperty("dropped", true), s->readAll(), send(s, no(u("The command is too long."))); return; }
    // the clock of the connection (10 s for a whole command) runs on over parts of a command; it starts again after each
    // command answered, and stops while one is carried out or a wait is open
    auto *timer = s->findChild<QTimer *>(u("wait"));
    bool answered = false;
    while (there && s->canReadLine()) {
        if (late(s)) return s->abort();   // as the timer would have done
        clockOff(s);
        answered = true;
        QJsonParseError e;
        const auto d = QJsonDocument::fromJson(s->readLine(), &e);
        if (!d.isObject()) { send(s, no(u("No JSON object: ") + e.errorString())); continue; }
        const QJsonObject q = d.object();
        const auto a = q["args"].toArray();
        if (q["cmd"].toString().toLower() == "fit" && a.at(0).toString().toLower() == "wait" && !quitting_) {
            double t = 600;
            if (a.size() > 1 && (!number(a.at(1).toVariant().toString(), &t) || t < 0 || t > 86400)) { send(s, no(u("How many seconds?"), {"fit wait 600"})); continue; }
            if (f_->running()) {
                QStringList args;
                for (const auto &v : a) args << v.toVariant().toString();
                if (const QJsonObject why = refused(q["cmd"].toString().toLower(), args); !why.isEmpty()) { send(s, why); continue; }
                if (waitsOn(s)) { send(s, no(u("A wait of this connection is open already."))); continue; }   // one at a time
                waiting_ << Waiting{s, QDeadlineTimer(qint64(t * 1000), Qt::PreciseTimer)};
                scheduleWait();
                continue;
            }
        }
        s->setProperty("inCommand", s->property("inCommand").toInt() + 1);   // this connection's own command is carried out
        const QJsonObject o = handle(q);
        if (!there) return;
        s->setProperty("inCommand", s->property("inCommand").toInt() - 1);
        send(s, o);
    }
    // the next command in time: from this connection's own state (a command of another one carried out meanwhile does not matter)
    if (there && timer && answered && s->property("inCommand").toInt() == 0 && !waitsOn(s)) clockOn(s);
}
bool Remote::waitsOn(const QLocalSocket *s) const {
    for (const Waiting &x : waiting_) if (x.socket == s) return true;
    return false;
}
// the one timer of the open waits: at the soonest end (monotonic, precise); answerWaiting sets it again for the rest
void Remote::scheduleWait() {
    qint64 soonest = -1;
    for (const Waiting &x : waiting_) if (x.socket) { const qint64 r = x.until.remainingTime(); if (soonest < 0 || r < soonest) soonest = r; }
    if (soonest < 0) return waitTimer_.stop();
    waitTimer_.start(int(std::min<qint64>(soonest, std::numeric_limits<int>::max())));
}
void Remote::answerWaiting() {
    const auto all = std::exchange(waiting_, {});
    const bool busy = f_->running();
    for (const Waiting &x : all) {
        if (!x.socket) continue;
        const auto again = [&x] { clockOn(x.socket); };   // answered: the connection's clock again
        if (!busy) send(x.socket, ok(state())), again();
        else if (!x.until.hasExpired()) waiting_ << x;
        else { QJsonObject o = state(); o["ok"] = false, o["error"] = u("The fit is still running."), o["choices"] = list({"fit wait", "fit cancel"}); send(x.socket, o), again(); }
    }
    for (const Waiting &x : waiting_) if (x.socket) clockOff(x.socket);   // another wait of it still open
    scheduleWait();
}

void Remote::bind() {
    MainWindow &w = *w_;
    FitPage &f = *f_;
    name(w.open_, "open"), name(w.clear_, "clear"), name(w.again_, "check|fit"), name(w.modes_, "page"), name(w.sample_, "sample"), name(w.tabs_, "tab");
    name(w.rsfSource_, "factors"), name(w.saveRsf_, "factors"), name(w.copyTable_, "copy"), name(w.table_, "table|details"), name(w.grid_, "table|details");
    name(w.gridNote_, "answers|help|details"), name(w.plot_, "zoom|details"), name(w.resid_, "zoom"), name(w.save_, "save"), name(w.copy_, "copy");
    name(f.proposed_, "model"), name(f.other_, "model"), name(f.file_, "model"), name(f.edit_, "model"), name(f.both_, "model"), name(f.back_, "background");
    name(f.add_, "peak"), name(f.remove_, "peak"), name(f.undoButton_, "undo"), name(f.tabs_, "tab"), name(f.table_, "table|peak"), name(f.save_, "save"), name(f.copy_, "copy"), name(f.cancel_, "fit");
    for (int k = 0; k < 3; ++k) name(f.how_[k], "peak"), name(f.value_[k], "peak");
    for (int k = 0; k < 2; ++k) name(f.pair_[k], "peak"), name(f.plot_[k], "zoom|peak|range"), name(f.resid_[k], "zoom");
}
QStringList Remote::uncovered() const {
    QStringList out, names;
    for (const Command &c : commands_) names << c.name;
    const auto look = [&](const QObject *o, const QString &what) {
        const QStringList mine = o->property("commands").toString().split('|', Qt::SkipEmptyParts);
        if (mine.isEmpty()) out << what + u(" has no command");
        for (const QString &m : mine) if (!names.contains(m)) out << what + u(": no command ") + m;
    };
    const std::function<void(const QList<QAction *> &)> menu = [&](const QList<QAction *> &l) {
        for (const QAction *a : l) if (a->menu()) menu(a->menu()->actions()); else if (!a->isSeparator()) look(a, u("Menu ") + a->text());
    };
    menu(w_->menuBar()->actions());
    QList<QWidget *> all = w_->centralWidget()->findChildren<QWidget *>();
    for (const QDialog *d : w_->findChildren<QDialog *>()) all += d->findChildren<QWidget *>();   // the dialogs made so far (help, details)
    for (const QWidget *x : all) {
        const bool button = qobject_cast<const QAbstractButton *>(x), text = qobject_cast<const QTextBrowser *>(x);
        const bool other = qobject_cast<const QComboBox *>(x) || qobject_cast<const QLineEdit *>(x) || qobject_cast<const QAbstractSpinBox *>(x) || qobject_cast<const QTabBar *>(x) || qobject_cast<const QAbstractItemView *>(x) || qobject_cast<const Plot *>(x);
        if (!button && !text && !other) continue;
        bool inner = x->objectName().startsWith("qt_");   // the parts Qt makes of a box, a row of tabs or a table
        for (const QObject *p = x->parent(); p; p = p->parent()) inner = inner || qobject_cast<const QHeaderView *>(x) || qobject_cast<const QComboBox *>(p) || (button && (qobject_cast<const QTabBar *>(p) || (qobject_cast<const QTableView *>(p) && x->parent() == p)));
        if (!inner) look(x, QString::fromLatin1(x->metaObject()->className()) + ' ' + (button ? static_cast<const QAbstractButton *>(x)->text() : x->objectName() + x->toolTip()));
    }
    return out;
}
