// Reading the measurement files: synthetic C 1s of graphite (one peak at 284.5 eV), written in the layouts the readers take.
// librexps-filestest encoding   a text export with a byte-order mark (UTF-8, UTF-16) or old Mac line ends reads as the plain one
// librexps-filestest step       a point missing near the start of a scan does not change the energy step (areas, charge correction)
#include "core/load.h"

#include <QCoreApplication>
#include <QDir>
#include <QFile>
#include <QStringEncoder>
#include <QTemporaryDir>
#include <cmath>
#include <cstdio>
#include <functional>
#include <map>

using namespace xps;

static int failures = 0;
static void check(bool ok, const QString &what) {
    if (!ok) ++failures;
    std::printf("%s %s\n", ok ? "ok  " : "FAIL", qPrintable(what));
}

namespace {
constexpr double kBg = 1000, kTop = 284.5, kFwhm = 1.0, kHeight = 5000;
double peak(double e) { return kHeight * std::exp(-4 * std::log(2.0) * (e - kTop) * (e - kTop) / (kFwhm * kFwhm)); }
QVector<double> energies() { QVector<double> be; for (int i = 0; i <= 100; ++i) be << 290.0 - 0.1 * i; return be; }

// a text export as the instrument writes it: measured BE; component and envelope net of background, rows moved by `rows`
// (the charge correction); `blank`: the row whose intensity is left empty
QString textExport(int rows, int blank = -1, const QString &eol = QStringLiteral("\r\n")) {
    const QVector<double> be = energies();
    QString t = QStringLiteral("Dataset C 1s:1(test)") + eol + QStringLiteral("Dwell Time (s)\t0.1") + eol + QStringLiteral("Number of sweeps\t10") + eol;
    t += QStringLiteral("Kinetic Energy(eV)\tBinding Energy(eV)\tIntensity(cps)\tTransmission Value\tBackground(cps)\tC 1s(cps)\tEnvelope(cps)") + eol;
    for (int i = 0; i < be.size(); ++i) {
        const int j = i + rows;
        const double c = j >= 0 && j < be.size() ? peak(be[j]) : 0.0;
        t += QStringLiteral("%1\t%2\t%3\t0.5\t%4\t%5\t%5").arg(1486.6 - be[i], 0, 'f', 6).arg(be[i], 0, 'f', 6)
                 .arg(i == blank ? QString() : QString::number(kBg + peak(be[i]), 'f', 6)).arg(kBg, 0, 'f', 6).arg(c, 0, 'f', 6) + eol;
    }
    return t;
}
bool write(const QString &path, const QByteArray &b) {
    QFile f(path);
    return f.open(QIODevice::WriteOnly) && f.write(b) == b.size();
}

// a minimal .xlsx (stored zip): one region sheet, header as inline strings
quint32 crc(const QByteArray &d) {
    quint32 c = 0xffffffffu;
    for (uchar b : d) { c ^= b; for (int k = 0; k < 8; ++k) c = (c >> 1) ^ (0xedb88320u & (0u - (c & 1u))); }
    return ~c;
}
QByteArray zip(const QVector<QPair<QString, QByteArray>> &files) {
    QByteArray out, cd;
    auto u16 = [](QByteArray &b, quint16 v) { b.append(char(v & 0xff)).append(char(v >> 8)); };
    auto u32 = [&](QByteArray &b, quint32 v) { u16(b, quint16(v & 0xffff)), u16(b, quint16(v >> 16)); };
    for (const auto &[name, data] : files) {
        const quint32 at = quint32(out.size()), c = crc(data);
        const QByteArray n = name.toUtf8();
        u32(out, 0x04034b50u), u16(out, 20), u16(out, 0), u16(out, 0), u16(out, 0), u16(out, 0), u32(out, c), u32(out, quint32(data.size())), u32(out, quint32(data.size())), u16(out, quint16(n.size())), u16(out, 0);
        out += n + data;
        u32(cd, 0x02014b50u), u16(cd, 20), u16(cd, 20), u16(cd, 0), u16(cd, 0), u16(cd, 0), u16(cd, 0), u32(cd, c), u32(cd, quint32(data.size())), u32(cd, quint32(data.size())), u16(cd, quint16(n.size())), u16(cd, 0), u16(cd, 0), u16(cd, 0), u16(cd, 0), u32(cd, 0), u32(cd, at);
        cd += n;
    }
    const quint32 cdAt = quint32(out.size());
    out += cd;
    u32(out, 0x06054b50u), u16(out, 0), u16(out, 0), u16(out, quint16(files.size())), u16(out, quint16(files.size())), u32(out, quint32(cd.size())), u32(out, cdAt), u16(out, 0);
    return out;
}
QByteArray xlsx(const QString &sheet, const QStringList &head, const QVector<QVector<double>> &rows) {
    QString x = QStringLiteral("<?xml version=\"1.0\" encoding=\"UTF-8\"?><worksheet xmlns=\"http://schemas.openxmlformats.org/spreadsheetml/2006/main\"><sheetData><row r=\"1\">");
    for (const QString &h : head) x += QStringLiteral("<c t=\"inlineStr\"><is><t>%1</t></is></c>").arg(h);
    x += QStringLiteral("</row>");
    for (int r = 0; r < rows.size(); ++r) {
        x += QStringLiteral("<row r=\"%1\">").arg(r + 2);
        for (double v : rows[r]) x += std::isfinite(v) ? QStringLiteral("<c><v>%1</v></c>").arg(v, 0, 'g', 17) : QStringLiteral("<c/>");
        x += QStringLiteral("</row>");
    }
    x += QStringLiteral("</sheetData></worksheet>");
    const QByteArray wb = QStringLiteral("<?xml version=\"1.0\" encoding=\"UTF-8\"?><workbook xmlns=\"http://schemas.openxmlformats.org/spreadsheetml/2006/main\" xmlns:r=\"http://schemas.openxmlformats.org/officeDocument/2006/relationships\"><sheets><sheet name=\"%1\" sheetId=\"1\" r:id=\"rId1\"/></sheets></workbook>").arg(sheet).toUtf8();
    const QByteArray rels = "<?xml version=\"1.0\" encoding=\"UTF-8\"?><Relationships xmlns=\"http://schemas.openxmlformats.org/package/2006/relationships\"><Relationship Id=\"rId1\" Type=\"http://schemas.openxmlformats.org/officeDocument/2006/relationships/worksheet\" Target=\"worksheets/sheet1.xml\"/></Relationships>";
    return zip({{QStringLiteral("xl/workbook.xml"), wb}, {QStringLiteral("xl/_rels/workbook.xml.rels"), rels}, {QStringLiteral("xl/worksheets/sheet1.xml"), x.toUtf8()}});
}
double netArea(const Region &r) {   // as the checks count it: (spectrum - background) × step
    double a = 0;
    for (int i = 0; i < r.spec.size(); ++i) a += (r.spec[i] - r.bg[i]) * r.step;
    return a;
}
}  // namespace

static void encoding() {
    QTemporaryDir dir;
    const QString plainPath = dir.path() + "/A_C 1s.txt";
    write(plainPath, textExport(3).toUtf8());
    Region plain;
    QString e;
    check(loadText(plainPath, &plain, &e) && plain.be.size() == 101, "plain UTF-8 text export read (" + e + ")");
    const QString t = textExport(3);
    QStringEncoder le(QStringConverter::Utf16LE, QStringConverter::Flag::WriteBom), be16(QStringConverter::Utf16BE, QStringConverter::Flag::WriteBom);
    const QVector<QPair<QString, QByteArray>> kinds{
        {"UTF-8 with byte-order mark", QByteArray("\xEF\xBB\xBF") + t.toUtf8()},
        {"UTF-16 LE with byte-order mark", QByteArray(le(t))},
        {"UTF-16 BE with byte-order mark", QByteArray(be16(t))},
        {"lines ending in CR only", textExport(3, -1, QStringLiteral("\r")).toUtf8()}};
    int k = 0;
    for (const auto &[what, bytes] : kinds) {
        const QString sub = dir.path() + QStringLiteral("/%1").arg(++k);
        QDir().mkpath(sub);
        const QString path = sub + "/B_C 1s.txt";
        write(path, bytes);
        check(isTextExport(path), what + ": recognised as a text export");
        Region r;
        e.clear();
        const bool ok = loadText(path, &r, &e);
        check(ok && r.name == plain.name && r.be == plain.be && r.spec == plain.spec && r.bg == plain.bg && r.correction == plain.correction
                  && r.exposure == plain.exposure && r.trans == plain.trans,
              what + QStringLiteral(": read as the plain file (%1 points, correction %2 eV; plain %3, %4 eV) %5").arg(r.be.size()).arg(r.correction).arg(plain.be.size()).arg(plain.correction).arg(e));
        QStringList errors;
        const QVector<Sample> s = loadSamples({path}, &errors);
        check(s.size() == 1 && s[0].regions.size() == 1, what + ": opened as a sample with one region (" + errors.join("; ") + ")");
        // the same as a survey: its points all read
        const QString surveyPath = sub + "/B survey.txt";
        write(surveyPath, bytes);
        QVector<QPair<double, double>> sv;
        e.clear();
        check(isTextSurvey(surveyPath) && loadTextSurvey(surveyPath, &sv, &e) && sv.size() == 101, what + QStringLiteral(": survey, %1 of 101 points %2").arg(sv.size()).arg(e));
    }
}

static void step() {
    QTemporaryDir dir;
    // text export, charge correction 0.3 eV (3 rows); the intensity of the second row left empty
    const QString whole = dir.path() + "/A_C 1s.txt", gap = dir.path() + "/B_C 1s.txt";
    write(whole, textExport(3).toUtf8());
    write(gap, textExport(3, 1).toUtf8());
    Region a, b;
    QString e;
    check(loadText(whole, &a, &e) && std::abs(a.step - 0.1) < 1e-9 && std::abs(a.correction - 0.3) < 1e-9, QStringLiteral("text export: step %1 eV, correction %2 eV").arg(a.step).arg(a.correction));
    check(loadText(gap, &b, &e) && b.be.size() == 100, QStringLiteral("text export, second point empty: %1 points").arg(b.be.size()));
    check(std::abs(b.step - 0.1) < 1e-9, QStringLiteral("text export, second point empty: step %1 eV (0.1)").arg(b.step));
    check(std::abs(b.correction - 0.3) < 1e-9, QStringLiteral("text export, second point empty: charge correction %1 eV (0.3)").arg(b.correction));
    check(std::abs(netArea(b) / netArea(a) - 1) < 0.01, QStringLiteral("text export, second point empty: net area %1 (whole scan %2)").arg(netArea(b)).arg(netArea(a)));

    // .xlsx fit export: the same scan, the spectrum of the second row left empty
    const QVector<double> be = energies();
    QVector<QVector<double>> rows;
    for (int i = 0; i < be.size(); ++i) rows << QVector<double>{be[i], i == 1 ? NAN : kBg + peak(be[i]), kBg, kBg + peak(be[i])};
    const QString xl = dir.path() + "/C.xlsx";
    write(xl, xlsx(QStringLiteral("C 1s"), {"Binding energy (eV)", "Spectrum", "Background", "C 1s"}, rows));
    QVector<Region> rs;
    QStringList labels, skipped;
    e.clear();
    check(loadXlsxFit(xl, &rs, &labels, &e, &skipped) && rs.size() == 1 && rs[0].be.size() == 100, QStringLiteral(".xlsx, second point empty: read (%1) %2").arg(rs.value(0).be.size()).arg(e));
    if (!rs.isEmpty()) {
        check(std::abs(rs[0].step - 0.1) < 1e-9, QStringLiteral(".xlsx, second point empty: step %1 eV (0.1)").arg(rs[0].step));
        check(std::abs(netArea(rs[0]) / netArea(a) - 1) < 0.01, QStringLiteral(".xlsx, second point empty: net area %1 (whole scan %2)").arg(netArea(rs[0])).arg(netArea(a)));
    }
}

int main(int argc, char **argv) {
    QCoreApplication app(argc, argv);
    const QString mode = argc > 1 ? QString::fromLocal8Bit(argv[1]) : QString();
    const std::map<QString, std::function<void()>> modes{{"encoding", encoding}, {"step", step}};
    if (!modes.count(mode)) { std::printf("modes: encoding step\n"); return 2; }
    modes.at(mode)();
    std::printf(failures ? "%d FAILED\n" : "all passed\n", failures);
    return failures ? 1 : 0;
}
