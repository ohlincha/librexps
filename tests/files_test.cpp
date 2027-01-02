// Reading the measurement files: synthetic C 1s of graphite (one peak at 284.5 eV), written in the layouts the readers take.
// librexps-filestest encoding   a text export with a byte-order mark (UTF-8, UTF-16) or old Mac line ends reads as the plain one
// librexps-filestest step       a point missing near the start of a scan does not change the energy step (areas, charge correction)
#include "core/fit.h"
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

    // .xlsx, a regular 1 eV scan with two intensities empty (codex 01-01, case 3): the step stays 1 eV
    {
        QVector<QVector<double>> u;
        for (int i = 0; i < 7; ++i) u << QVector<double>{290.0 - i, i == 2 || i == 5 ? NAN : 110.0, 100, 110};
        const QString p = dir.path() + "/B2.xlsx";
        write(p, xlsx(QStringLiteral("C 1s"), {"Binding energy (eV)", "Spectrum", "Background", "C 1s"}, u));
        QVector<Region> got;
        QStringList l, sk;
        check(loadXlsxFit(p, &got, &l, &e, &sk) && got.size() == 1 && got[0].be.size() == 5 && got[0].step == 1.0,
              QStringLiteral(".xlsx, two intensities empty: step %1 eV (1)").arg(got.value(0).step));
        // and a blank energy between two known ones: filled from them, the point kept
        u[3][0] = NAN;
        write(p, xlsx(QStringLiteral("C 1s"), {"Binding energy (eV)", "Spectrum", "Background", "C 1s"}, u));
        got.clear();
        check(loadXlsxFit(p, &got, &l, &e, &sk) && got.size() == 1 && got[0].be.size() == 5 && got[0].be[2] == 287.0 && got[0].step == 1.0,
              QStringLiteral(".xlsx, a blank energy: filled (%1 points)").arg(got.value(0).be.size()));
    }

    // text exports written row by row: KE, BE, intensity, background, envelope (empty cells as NaN)
    auto text = [&](const QString &name, const QVector<QVector<double>> &rows) {
        QString x = QStringLiteral("Dataset C 1s:1(test)\r\nKinetic Energy(eV)\tBinding Energy(eV)\tIntensity(cps)\tBackground(cps)\tEnvelope(cps)\r\n");
        for (const auto &r : rows) {
            QStringList c;
            for (double v : r) c << (std::isnan(v) ? QString() : QString::number(v, 'f', 2));
            x += c.join('\t') + "\r\n";
        }
        const QString p = dir.path() + "/" + name + "_C 1s.txt";
        write(p, x.toUtf8());
        return p;
    };
    {   // the fit two rows from the data (-0.2 eV), the intensity between the measured and the fitted top empty
        const double in[7] = {110, NAN, 100, 100, 100, 100, 100}, fit[7] = {0, 0, 10, 0, 0, 0, 0};
        QVector<QVector<double>> rows;
        for (int i = 0; i < 7; ++i) rows << QVector<double>{1486.6 - (290.0 - 0.1 * i), 290.0 - 0.1 * i, in[i], 100, fit[i]};
        Region g;
        check(loadText(text("G", rows), &g, &e) && g.be.size() == 6 && std::abs(g.correction + 0.2) < 1e-9,
              QStringLiteral("text export, empty intensity next to the top: correction %1 eV (-0.2), %2 points").arg(g.correction).arg(g.be.size()));
        // codex case 4: the binding energy of that row empty, its kinetic energy there
        rows[1] = QVector<double>{1486.6 - 289.9, NAN, 100, 100, 0};
        Region h;
        check(loadText(text("C4", rows), &h, &e) && h.be.size() == 7 && std::abs(h.correction + 0.2) < 1e-9,
              QStringLiteral("text export, empty binding energy: from the kinetic energy, correction %1 eV (-0.2)").arg(h.correction));
    }
    {   // codex case 5: the envelope empty at 289.7 eV, the fit one row from the data: that measurement kept, the gap moves with the fit
        QVector<QVector<double>> rows;
        for (int i = 0; i < 7; ++i) rows << QVector<double>{1486.6 - (290.0 - 0.1 * i), 290.0 - 0.1 * i, 101.0 + i, 100, i == 3 ? NAN : double(i)};
        Region g;
        const bool ok = loadText(text("D5", rows), &g, &e);
        int gaps = 0, at = -1;
        for (int i = 0; i < g.env.size(); ++i) if (std::isnan(g.env[i])) ++gaps, at = i;
        check(ok && g.be.size() == 7 && g.spec[3] == 104, QStringLiteral("text export, empty envelope cell: all 7 measurements kept (%1)").arg(g.be.size()));
        check(ok && std::abs(g.correction + 0.1) < 1e-9 && g.env.size() == 7 && std::isfinite(g.env[3]) && std::abs(g.env[3] - 104) < 1e-9,
              QStringLiteral("text export, empty envelope cell: the envelope at the 4th point %1 (104), correction %2").arg(g.env.value(3)).arg(g.correction));
        check(gaps >= 1 && at != 3, QStringLiteral("text export, empty envelope cell: the gap moved with the fit (at %1)").arg(at));
    }
    // codex 01-02 cases, read as a sample (charge correction of the sample, refinement)
    auto opened = [&](const QString &p) {
        QStringList errs;
        const QVector<Sample> s = loadSamples({p}, &errs);
        return s.size() == 1 && s[0].regions.size() == 1 ? s[0].regions[0] : Region{};
    };
    {   // 1: every other intensity empty: aligned by a whole row (-1 eV), not refined on the thinned grid
        QVector<QVector<double>> rows;
        for (int i = 0; i < 17; ++i)
            rows << QVector<double>{1486.6 - (290.0 - i), 290.0 - i, i % 2 ? NAN : 101.0 + i, 100, i % 2 ? double(i) : i + 0.6};
        const Region g = opened(text("P1", rows));
        check(g.gaps && std::abs(g.correction + 1) < 1e-9, QStringLiteral("every other intensity empty: correction %1 eV (-1)").arg(g.correction));
    }
    {   // 2: the fit moved out of the scan: the region's own correction is not added twice
        const double in[5] = {102, 102, 102, 100, 100}, fit[5] = {10, NAN, 0, 0, 0};
        QVector<QVector<double>> rows;
        for (int i = 0; i < 5; ++i) rows << QVector<double>{1486.6 - (290.0 - i), 290.0 - i, in[i], 100, fit[i]};
        const Region g = opened(text("P2", rows));
        check(!g.be.isEmpty() && std::abs(g.be[0] - (290.0 + g.correction)) < 1e-9,
              QStringLiteral("fit moved out: first energy %1 with correction %2").arg(g.be.value(0)).arg(g.correction));
    }
    {   // 4: an empty envelope cell does not stop the refinement below one step (-0.25 eV)
        QVector<QVector<double>> rows;
        for (int i = 0; i < 15; ++i) rows << QVector<double>{1486.6 - (290.0 - i), 290.0 - i, 100.25 + i, 100, i == 7 ? NAN : double(i)};
        const Region g = opened(text("P4", rows));
        check(std::abs(g.correction + 0.25) < 0.01, QStringLiteral("empty envelope cell, refinement: correction %1 eV (-0.25)").arg(g.correction));
    }
    {   // 5: the photon energy as the median of an even number of KE + BE: a blank second energy from it (289.9)
        QVector<QVector<double>> rows{{1196.5, 290.0, 101, 100, 0}, {1196.7, NAN, 102, 100, 0}, {1196.7, 289.8, 103, 100, 0},
                                      {1197.0, 289.7, 104, 100, 0}, {1197.1, 289.6, 105, 100, 0}, {NAN, 289.5, 106, 100, 0}};
        Region g;
        check(loadText(text("P5", rows), &g, &e) && g.be.size() == 6 && std::abs(g.be[1] - 289.9) < 1e-9,
              QStringLiteral("blank energy from the median photon energy: %1 (289.9) %2").arg(g.be.value(1)).arg(e));
    }
    {   // 3: numbers below the table of an .xlsx sheet: no measurement made up
        QVector<QVector<double>> u;
        for (int i = 0; i < 5; ++i) u << QVector<double>{290.0 - i, 110, 100, 110};
        u << QVector<double>{NAN, 999, 100, NAN} << QVector<double>{1, NAN, NAN, NAN};
        const QString p = dir.path() + "/F3.xlsx";
        write(p, xlsx(QStringLiteral("C 1s"), {"Binding energy (eV)", "Spectrum", "Background", "C 1s"}, u));
        QVector<Region> got;
        QStringList l, sk;
        check(loadXlsxFit(p, &got, &l, &e, &sk) && got.size() == 1 && got[0].be.size() == 5, QStringLiteral(".xlsx, numbers below the table: %1 points (5)").arg(got.value(0).be.size()));
    }
    {   // agy 01-02, 3: a stray number above the table and a blank row: the step from the scan (1 eV), not across the gap
        QVector<QVector<double>> u{{1, NAN, NAN, NAN}, {NAN, NAN, NAN, NAN}};
        for (int i = 0; i < 5; ++i) u << QVector<double>{290.0 - i, 110, 100, 110};
        const QString p = dir.path() + "/F4.xlsx";
        write(p, xlsx(QStringLiteral("C 1s"), {"Binding energy (eV)", "Spectrum", "Background", "C 1s"}, u));
        QVector<Region> got;
        QStringList l, sk;
        check(loadXlsxFit(p, &got, &l, &e, &sk) && got.size() == 1 && got[0].be.size() == 5 && got[0].step == 1.0,
              QStringLiteral(".xlsx, a number above the table: step %1 eV (1)").arg(got.value(0).step));
        // 5: alternate blank energies at the start: filled from the scan's step
        QVector<QVector<double>> w;
        const double bes[7] = {290, NAN, 288, NAN, 286, 285, 284};
        for (int i = 0; i < 7; ++i) w << QVector<double>{bes[i], 110, 100, 110};
        write(p, xlsx(QStringLiteral("C 1s"), {"Binding energy (eV)", "Spectrum", "Background", "C 1s"}, w));
        got.clear();
        check(loadXlsxFit(p, &got, &l, &e, &sk) && got.size() == 1 && got[0].be.size() == 7 && got[0].step == 1.0 && got[0].be[3] == 287.0,
              QStringLiteral(".xlsx, alternate blank energies: %1 points, step %2").arg(got.value(0).be.size()).arg(got.value(0).step));
    }
    {   // agy 2: a footer line with a number in the first (kinetic energy) column: not a row of the scan
        QVector<QVector<double>> rows;
        for (int i = 0; i < 10; ++i) rows << QVector<double>{1486.6 - (290.0 - 0.1 * i), 290.0 - 0.1 * i, 101.0 + i, 100, double(1 + i)};
        rows << QVector<double>{1.05, NAN, NAN, NAN, NAN};
        Region g;
        check(loadText(text("A2", rows), &g, &e) && g.be.size() == 10 && !g.gaps && std::abs(g.correction) < 1e-9,
              QStringLiteral("text export, a number below the table: %1 points (10), gaps %2").arg(g.be.size()).arg(g.gaps));
    }
    {   // agy 1: the second half has no measurement: an offset over two baseline points does not win (the fit is in place)
        QVector<QVector<double>> rows;
        for (int i = 0; i < 20; ++i) {
            const double pk = i < 10 ? 50 * std::exp(-0.5 * (i - 4.5) * (i - 4.5)) : NAN;
            rows << QVector<double>{1486.6 - (290.0 - 0.1 * i), 290.0 - 0.1 * i, i < 10 ? 100 + pk + (i % 2 ? 0.3 : -0.3) : NAN, i < 10 ? 100 : NAN, i < 10 ? pk : NAN};
        }
        Region g;
        check(loadText(text("A1", rows), &g, &e) && std::abs(g.correction) < 1e-9, QStringLiteral("text export, half without measurement: correction %1 (0)").arg(g.correction));
    }
}

// the same 0.1 eV scan from an .xlsx and from our own fit file: the same step to the last digit. Region::lumps() rounds
// 0.25 eV / step = 2.5 points, so a step that differs in the 14th digit smoothed the residual over 2 points, then over 3
static void rounding() {
    QTemporaryDir dir;
    QVector<QVector<double>> rows;
    QString bes, cps;
    for (int i = 0; i <= 100; ++i) {
        const double e = QString::number(290.0 - 0.1 * i, 'f', 2).toDouble();
        rows << QVector<double>{e, kBg + peak(e), kBg, kBg + peak(e)};
        bes += (i ? "," : "") + QString::number(e, 'g', 17), cps += (i ? "," : "") + QString::number(kBg + peak(e), 'g', 17);
    }
    write(dir.path() + "/E.xlsx", xlsx(QStringLiteral("C 1s"), {"Binding energy (eV)", "Spectrum", "Background", "C 1s"}, rows));
    QStringList errors;
    const QVector<Sample> xs = loadSamples({dir.path() + "/E.xlsx"}, &errors);
    QString why;
    const bool saved = xs.size() == 1 && xs[0].regions.size() == 1 && xps::fit::save(dir.path() + "/E.json", {xps::fit::fitSample(xs[0])}, &why);
    const QVector<Sample> js = loadSamples({dir.path() + "/E.json"}, &errors);
    const double a = xs.value(0).regions.value(0).step, b = js.value(0).regions.value(0).step;
    check(saved && a == b, QStringLiteral("saved and opened: step %1 from the .xlsx, %2 from the fit file %3 %4").arg(a, 0, 'g', 17).arg(b, 0, 'g', 17).arg(why, errors.join("; ")));

    // a charge-corrected text export across 256 eV, fitted, saved and opened again: the same step
    QString t = QStringLiteral("Dataset C 1s:1(test)\r\nKinetic Energy(eV)\tBinding Energy(eV)\tIntensity(cps)\tBackground(cps)\tEnvelope(cps)\r\n");
    for (int i = 0; i < 7; ++i) {
        const double e = 256.0 - 0.1 * i;
        t += QStringLiteral("%1\t%2\t%3\t100\t%4\r\n").arg(1486.6 - e, 0, 'f', 2).arg(e, 0, 'f', 1).arg(101 + i).arg(2 + i);
    }
    write(dir.path() + "/H_C 1s.txt", t.toUtf8());
    errors.clear();
    const QVector<Sample> read = loadSamples({dir.path() + "/H_C 1s.txt"}, &errors);
    const bool saved2 = read.size() == 1 && read[0].regions.size() == 1 && xps::fit::save(dir.path() + "/H.json", {xps::fit::fitSample(read[0])}, &why);
    const QVector<Sample> again = loadSamples({dir.path() + "/H.json"}, &errors);
    const double c = read.value(0).regions.value(0).step, d = again.value(0).regions.value(0).step;
    check(saved2 && c == d, QStringLiteral("charge-corrected text export saved and opened: step %1, opened %2 %3").arg(c, 0, 'g', 17).arg(d, 0, 'g', 17).arg(why));

    // a fit file saved before 0.3.5 (no energy_step): the step from the energies as before (codex case 1)
    write(dir.path() + "/old.json", QStringLiteral("{\"librexps_fit\": 1, \"samples\": [{\"sample\": \"A\", \"regions\": [{\"region\": \"C 1s\", "
                                                  "\"data\": {\"binding_energy\": [%1], \"cps\": [%2]}, \"result\": {\"fitted\": false}}]}]}").arg(bes, cps).toUtf8());
    const QVector<Sample> old = loadSamples({dir.path() + "/old.json"}, &errors);
    const double o = old.value(0).regions.value(0).step, want = std::abs(rows.last()[0] - rows.first()[0]) / 100;
    check(o == want, QStringLiteral("fit file without energy_step: step %1 as in 0.3.4 (%2)").arg(o, 0, 'g', 17).arg(want, 0, 'g', 17));
}

int main(int argc, char **argv) {
    QCoreApplication app(argc, argv);
    const QString mode = argc > 1 ? QString::fromLocal8Bit(argv[1]) : QString();
    const std::map<QString, std::function<void()>> modes{{"encoding", encoding}, {"step", step}, {"rounding", rounding}};
    if (!modes.count(mode)) { std::printf("modes: encoding step rounding\n"); return 2; }
    modes.at(mode)();
    std::printf(failures ? "%d FAILED\n" : "all passed\n", failures);
    return failures ? 1 : 0;
}
