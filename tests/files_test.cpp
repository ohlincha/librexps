// Reading the measurement files: synthetic C 1s of graphite (one peak at 284.5 eV), written in the layouts the readers take.
// librexps-filestest encoding   a text export with a byte-order mark (UTF-8, UTF-16) or old Mac line ends reads as the plain one
// librexps-filestest step       a point missing near the start of a scan does not change the energy step (areas, charge correction)
// librexps-filestest single ID  a doublet's first line measured alone (Cu 2p3/2): its own factor in every at.% (one ID per known fault)
#include "core/fit.h"
#include "core/load.h"
#include "core/assess.h"
#include "core/checks.h"
#include "core/species.h"
#include "core/summary.h"
#include <algorithm>
#include <tuple>
#include <vector>

#include <QCoreApplication>
#include <QDir>
#include <QJsonArray>
#include <QJsonDocument>
#include <QJsonObject>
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

// A doublet's first line measured alone: a single peak "Cu 2p 3/2 A" in a scan that ends before 2p1/2. It is counted with its own
// factor (Kratos Table 1: Cu 2p 5.321 whole, 2p3/2 3.547) in every at.%, under the key "Cu 2p". Areas: Cu 35470 = 3.547 x 10000,
// C 1s 2780 = 0.278 x 10000, so Cu is 50 at.%. Both lines: 35470 + 17740 = 5.321 x 10000, also 50 at.%. IDs: the faults of the two
// earlier attempts (a1-N, a2-N) and the one in 0.3.5 (pre).
namespace single_line {
using Peaks = QVector<std::tuple<QString, double, double>>;   // name, centre (eV), area (cps eV)
struct Scan { QString name; double hi, lo; Peaks peaks; };
Scan carbon(double area = 2780) { return {QStringLiteral("C 1s"), 292, 280, {{QStringLiteral("C 1s A"), 284.8, area}}}; }
Scan alone(const QString &peak = QStringLiteral("Cu 2p 3/2 A"), double lo = 925, double area = 35470) { return {QStringLiteral("Cu 2p"), 945, lo, {{peak, 933.0, area}}}; }
Scan both() { return {QStringLiteral("Cu 2p"), 962, 925, {{QStringLiteral("Cu 2p 3/2 A"), 933.0, 35470}, {QStringLiteral("Cu 2p 1/2 A"), 952.8, 17740}}}; }
Scan other(const QString &line, double centre, double area) { return {line, centre + 7, centre - 7, {{line + QStringLiteral(" A"), centre, area}}}; }

// text exports, one per scan: Gaussian components (FWHM 1.2 eV) net of 1000 cps, 0.1 eV steps, transmission 0.5; checked as on opening
Sample load(const QString &name, const QVector<Scan> &scans) {
    static QTemporaryDir dir;
    QStringList paths;
    for (const Scan &sc : scans) {
        QString x = QStringLiteral("Dataset %1:1(test)\r\nDwell Time (s)\t0.1\r\nNumber of sweeps\t10\r\n"
                                   "Kinetic Energy(eV)\tBinding Energy(eV)\tIntensity(cps)\tTransmission Value\tBackground(cps)").arg(sc.name);
        for (const auto &p : sc.peaks) x += QLatin1Char('\t') + std::get<0>(p) + QStringLiteral("(cps)");
        x += QStringLiteral("\tEnvelope(cps)\r\n");
        const double w = 1.2 / 2.3548;
        const int n = int(std::lround((sc.hi - sc.lo) / 0.1));
        for (int i = 0; i <= n; ++i) {
            const double e = sc.hi - 0.1 * i;
            double sum = 0;
            QStringList c;
            for (const auto &p : sc.peaks) {   // a Gaussian of area A: height A / (w sqrt(2 pi))
                const double v = std::get<2>(p) / (w * std::sqrt(2 * M_PI)) * std::exp(-0.5 * std::pow((e - std::get<1>(p)) / w, 2));
                sum += v, c << QString::number(v, 'f', 4);
            }
            x += QStringLiteral("%1\t%2\t%3\t0.5\t1000\t%4\t%5\r\n").arg(1486.6 - e, 0, 'f', 2).arg(e, 0, 'f', 2).arg(1000 + sum, 0, 'f', 4).arg(c.join(QLatin1Char('\t'))).arg(sum, 0, 'f', 4);
        }
        paths << dir.path() + QStringLiteral("/%1_%2.txt").arg(name, QString(sc.name).replace(QLatin1Char('/'), QLatin1Char('-')));   // "Mn 2p 3/2"
        write(paths.last(), x.toUtf8());
    }
    QStringList errors;
    QVector<Sample> got = loadSamples(paths, &errors);
    if (got.size() != 1) { check(false, name + QStringLiteral(": not read as one sample (") + errors.join(QStringLiteral("; ")) + ")"); return Sample(); }
    checkSample(&got[0]);
    return got[0];
}
TotalRow rowOf(const Assessment &a, const QString &line) {
    for (const TotalRow &r : a.totals) if (r.line == line) return r;
    return TotalRow();
}
double atOf(const Sample &s, const QString &line) { return rowOf(assess(s), line).at; }
bool within(double got, double want, double tol = 0.5) { return std::isfinite(got) && std::abs(got - want) <= tol; }
QString num(double v) { return QString::number(v, 'f', 2); }
// the user's file of factors (readRsf, loadRsf), in use until the end of the block
struct Factors {
    QMap<QString, double> was = rsf();
    QTemporaryDir dir;
    explicit Factors(const QString &csv) {
        QString why;
        write(dir.path() + "/own.csv", csv.toUtf8());
        check(loadRsf(dir.path() + "/own.csv", &why), QStringLiteral("factor file read ") + why);
    }
    ~Factors() { rsf() = was; }
};
QMap<QString, double> readFactors(const QString &csv) {   // readRsf of this text
    QTemporaryDir dir;
    write(dir.path() + "/f.csv", csv.toUtf8());
    QMap<QString, double> m;
    QString why;
    readRsf(dir.path() + "/f.csv", &m, &why);
    return m;
}
bool quantWarning(const Sample &s, double cu, double c) {   // compareQuant against a table with these at.%
    TableEntry t;
    t.lines[QStringLiteral("Cu 2p")] << TableRow{933.0, cu, QString()};
    t.lines[QStringLiteral("C 1s")] << TableRow{284.8, c, QString()};
    QVector<Finding> out;
    compareQuant(QStringLiteral("table"), t, s, out);
    return std::any_of(out.cbegin(), out.cend(), [](const Finding &f) { return f.topic == QLatin1String("quant"); });
}

const std::map<std::string, std::function<void()>> &tests() {
    static const std::map<std::string, std::function<void()>> t{
        // attempt 1, fault 1: a species' share uses the same factor as the line (component table and table from the areas)
        {"a1-1-species-share", [] {
            for (const bool pair : {false, true}) {
                const Sample s = load(pair ? "a1-1-both" : "a1-1-alone", {carbon(), pair ? both() : alone()});
                double comp = NAN;
                for (const Assigned &a : assignSample(s)) if (a.name == QLatin1String("Cu 2p 3/2 A")) comp = a.at;
                const TableEntry e = tableFromAreas(s);
                const double row = e.lines.value(QStringLiteral("Cu 2p")).isEmpty() ? NAN : e.lines.value(QStringLiteral("Cu 2p")).first().at;
                check(within(comp, 50) && within(row, 50), QStringLiteral("%1: species Cu 50 %: component %2, table from the areas %3").arg(QLatin1String(pair ? "both lines" : "2p3/2 alone"), num(comp), num(row)));
            }
        }},
        // attempt 1, fault 2: the user's whole-doublet factor (Cu 2p 10.642, twice 5.321) halves the Cu amount whether one line or both were measured
        {"a1-2-whole-factor-file", [] {
            const Factors f(QStringLiteral("Cu 2p,10.642\n"));
            const double b = atOf(load("a1-2-both", {carbon(), both()}), "Cu 2p"), a = atOf(load("a1-2-alone", {carbon(), alone()}), "Cu 2p");
            check(within(b, 100.0 / 3), "both lines with Cu 2p 10.642: Cu 33.33 at.%, got " + num(b));
            check(within(a, 100.0 / 3), "2p3/2 alone with Cu 2p 10.642 (its own factor 10.642 x 3.547/5.321 = 7.094): Cu 33.33 at.%, got " + num(a));
        }},
        // attempt 1, fault 3: the table comparison. Calculated Cu 20 / C 80 (C 1s area 11120)
        {"a1-3-table-comparison", [] {
            const Sample s = load("a1-3", {carbon(11120), alone()});
            check(within(atOf(s, "Cu 2p"), 20), "2p3/2 alone: Cu 20 at.%, got " + num(atOf(s, "Cu 2p")));
            check(!quantWarning(s, 20, 80), "table Cu 20 / C 80 (right): no quantification warning");
            check(quantWarning(s, 14.286, 85.714), "table Cu 14.3 / C 85.7 (whole-doublet factor on the 2p3/2 area): quantification warning");
            check(quantWarning(s, 27.273, 72.727), "table Cu 27.3 / C 72.7 (Cu 1.5 times too high against C): quantification warning");
        }},
        // attempt 1, fault 5 (kept as a regression test): two Mn metal doublets, 11.2 eV each, are paired as fitted
        {"a1-5-mn-metal-pairs", [] {
            QVector<Component> cs;
            const std::vector<std::pair<const char *, double>> peaks{{"Mn 2p3/2 A", 638.8}, {"Mn 2p1/2 A", 650.0}, {"Mn 2p3/2 B", 639.4}, {"Mn 2p1/2 B", 650.6}};
            for (const auto &p : peaks) {
                Component c;
                c.name = QLatin1String(p.first), c.centre = p.second, c.area = c.areaT = c.name.contains(QLatin1String("3/2")) ? 2 : 1;
                cs << c;
            }
            auto pairs = doubletPairs(cs, QStringLiteral("Mn 2p")).value(QStringLiteral("Mn 2p")).pairs;
            std::sort(pairs.begin(), pairs.end());
            check(pairs == QVector<QPair<int, int>>{{0, 1}, {2, 3}}, QStringLiteral("Mn metal doublets paired A-A, B-B (%1 pairs)").arg(pairs.size()));
        }},
        // attempt 1, fault 6: the compact spelling Cu2p3/2 is the first line too; a malformed 3/20 is not
        {"a1-6-compact-name", [] {
            const double c = atOf(load("a1-6-compact", {carbon(), alone(QStringLiteral("Cu2p3/2 A"))}), "Cu 2p");
            const double m = atOf(load("a1-6-malformed", {carbon(), alone(QStringLiteral("Cu 2p 3/20 A"))}), "Cu 2p");
            check(within(c, 50), "Cu2p3/2 A alone: Cu 50 at.%, got " + num(c));
            check(within(m, 100 * (35470 / 5.321) / (35470 / 5.321 + 10000)), "Cu 2p 3/20 A: not the first line, whole factor: Cu 40 at.%, got " + num(m));
        }},
        // attempt 2, fault 1: a whole factor from the user's file also sets the first line's factor (Cu 2p 6.0 -> 2p3/2 3.9996), and a whole doublet
        // keeps the whole factor
        {"a2-1-user-whole-factor", [] {
            const Factors f(QStringLiteral("Cu 2p,6.0\n"));
            const double want = 100 * (35470 / 3.9996) / (35470 / 3.9996 + 10000);   // 46.99
            const double a = atOf(load("a2-1-alone", {carbon(), alone()}), "Cu 2p"), b = atOf(load("a2-1-both", {carbon(), both()}), "Cu 2p");
            check(within(a, want), QStringLiteral("2p3/2 alone with Cu 2p 6.0: Cu %1 at.%, got %2").arg(num(want), num(a)));
            check(within(b, want), QStringLiteral("both lines with Cu 2p 6.0: Cu %1 at.%, got %2").arg(num(want), num(b)));
        }},
        // attempt 2, fault 2: a peak at the edge of the scan: no reportable Cu amount under any key
        {"a2-2-edge-verdict", [] {
            const Assessment a = assess(load("a2-2", {carbon(), alone(QStringLiteral("Cu 2p 3/2 A"), 932.9)}));
            bool no = false, free = false;
            for (const TotalRow &r : a.totals) if (r.line.startsWith(QLatin1String("Cu"))) no |= r.level == Level::No, free |= std::isfinite(r.at) && r.level != Level::No;
            check(no && !free, "Cu 2p3/2 at the lower edge of the scan: every Cu row \"Do not use\"");
        }},
        // attempt 2, fault 6: Cu 2p3/2 alone and Cu 3p (factor 0.8): the less noisy Cu 2p counts, and the two agree; a factor of two is said
        {"a2-6-two-lines", [] {
            const QMap<QString, double> was = rsf();
            rsf()[QStringLiteral("Cu 3p")] = 0.8;
            for (const double times : {1.0, 2.0}) {   // C 60, F 20, Cu 20 at.%
                const Assessment a = assess(load(times > 1 ? "a2-6-twice" : "a2-6", {carbon(16680), other(QStringLiteral("F 1s"), 685.0, 20000), alone(QStringLiteral("Cu 2p 3/2 A"), 925, 70940),
                                                                                  other(QStringLiteral("Cu 3p"), 76.0, 16000 * times)}));
                const TotalRow cu = rowOf(a, "Cu 2p"), p = rowOf(a, "Cu 3p");
                check(p.counted == QLatin1String("Cu 2p") && within(cu.at, 20), QStringLiteral("Cu counted from Cu 2p: 20 at.%, got %1 from %2").arg(num(cu.at), p.counted));
                if (times == 1) check(p.text.contains(QLatin1String("The two lines agree.")), "Cu 3p agrees with Cu 2p3/2 alone: " + p.text);
                else check(cu.text.contains(QLatin1String("more than the uncertainties allow")), "Cu 3p twice Cu 2p3/2: said: " + cu.text);
            }
            rsf() = was;
        }},
        // attempt 2, fault 7: the species of the Cu line are in the component table and in the table from the areas at all
        {"a2-7-species-present", [] {
            const Sample s = load("a2-7", {carbon(), alone()});
            bool comp = false;
            for (const Assigned &a : assignSample(s)) comp |= a.name == QLatin1String("Cu 2p 3/2 A") && std::isfinite(a.at);
            check(comp && !tableFromAreas(s).lines.value(QStringLiteral("Cu 2p")).isEmpty(), "Cu species present: component at.% and a row of the table from the areas");
        }},
        // attempt 2, fault 8: factors from a table with --ref "Cu 2p" on 2p3/2 alone + O 1s (Cu 50, O 50 at.%): the reference is kept, on its own factor
        {"a2-8-factor-reference", [] {
            const Sample s = load("a2-8", {other(QStringLiteral("O 1s"), 531.0, 7800), alone()});
            TableEntry t;
            t.lines[QStringLiteral("Cu 2p")] << TableRow{933.0, 50, QString()};
            t.lines[QStringLiteral("O 1s")] << TableRow{531.0, 50, QString()};
            double o = NAN;
            for (const RsfEstimate &e : estimateRsf({qMakePair(s, t)}, QStringLiteral("Cu 2p"))) if (e.line == QLatin1String("O 1s")) o = e.mean;
            check(within(o, 0.780, 0.008), "O 1s estimated against Cu 2p3/2 alone (3.547): 0.780, got " + QString::number(o, 'f', 3));
        }},
        // 0.3.5: "Cu 2p3/2,4.0" in the user's file is the first line's own factor: it does not replace the whole Cu 2p factor
        {"pre-user-single-factor", [] {
            const Factors f(QStringLiteral("Cu 2p3/2,4.0\n"));
            check(std::abs(rsf().value(QStringLiteral("Cu 2p")) - 5.321) < 1e-9, "Cu 2p factor after reading Cu 2p3/2,4.0: 5.321, got " + QString::number(rsf().value(QStringLiteral("Cu 2p"))));
            const double b = atOf(load("pre-both", {carbon(), both()}), "Cu 2p"), a = atOf(load("pre-alone", {carbon(), alone()}), "Cu 2p");
            check(within(b, 50), "both lines: whole factor 5.321, Cu 50 at.%, got " + num(b));
            const double want = 100 * (35470 / 4.0) / (35470 / 4.0 + 10000);   // 46.99
            check(within(a, want), QStringLiteral("2p3/2 alone: the file's 4.0, Cu %1 at.%, got %2").arg(num(want), num(a)));
        }},
        // review of the fix, fault 2: a user's "I 3d5/2,4.0" without a whole I 3d entry counts I 3d5/2 measured alone (I 50 at.%)
        {"sf-2-first-factor-only", [] {
            const Factors f(QStringLiteral("I 3d5/2,4.0\n"));
            const Sample s = load("sf-2", {carbon(), {QStringLiteral("I 3d"), 625, 612, {{QStringLiteral("I 3d5/2 A"), 619.0, 40000}}}});
            check(within(atOf(s, "I 3d"), 50), "I 3d5/2 alone with only I 3d5/2,4.0 in the file: I 50 at.%, got " + num(atOf(s, "I 3d")));
        }},
        // review of the fix, fault 3: samples that are not a first line measured alone give the numbers of 0.3.5 (Python engine of 0.3.5 on
        // the same text exports): Ni 2p1/2 alone under Mn 2p, both Cu lines, an unnamed single Cu peak over Cu 3p in Al 2p, Fe 2p with O and C
        {"sf-3-as-035", [] {
            struct Want { const char *line; double at; Level level; double lo, hi; };
            const auto same = [](const QString &name, const QVector<Scan> &scans, const QVector<Want> &want) {
                const Assessment a = assess(load(name, scans));
                const QJsonObject ends = toJson(a)["corrected"].toObject();
                for (const Want &w : want) {
                    const TotalRow r = rowOf(a, QLatin1String(w.line));
                    check(within(r.at, w.at, 0.01) && r.level == w.level, QStringLiteral("%1 %2: %3 at.% as in 0.3.5, got %4 (level %5)").arg(name, QLatin1String(w.line), num(w.at), num(r.at)).arg(int(r.level)));
                    if (std::isnan(w.lo)) continue;
                    const QJsonArray e = ends[QLatin1String(w.line)].toArray();
                    check(e.size() == 2 && within(e[0].toDouble(), w.lo, 0.01) && within(e[1].toDouble(), w.hi, 0.01),
                          QStringLiteral("%1 %2: corrected %3-%4 as in 0.3.5, got %5-%6").arg(name, QLatin1String(w.line), num(w.lo), num(w.hi), num(e[0].toDouble()), num(e[1].toDouble())));
                }
            };
            same("v-ni-half", {carbon(), {QStringLiteral("Ni 2p"), 880, 866, {{QStringLiteral("Ni 2p1/2 A"), 872.0, 10000}}},
                               {QStringLiteral("Mn 2p"), 662, 634, {{QStringLiteral("Mn 2p 3/2 A"), 641.0, 20000}, {QStringLiteral("Mn 2p 1/2 A"), 652.8, 10000}}}},
                 {{"Mn 2p", 47.495, Level::No, 20.741, 34.357}, {"Ni 2p", 10.409, Level::Change, 27.579, 33.299}, {"C 1s", 42.096, Level::Change, 38.064, 45.960}});
            same("v-cu-both", {carbon(), both()}, {{"Cu 2p", 50.0, Level::Ok, NAN, NAN}, {"C 1s", 50.0, Level::Ok, NAN, NAN}});
            same("v-cu-unnamed", {carbon(), alone(QStringLiteral("Cu 2p A")), {QStringLiteral("Al 2p"), 82, 66, {{QStringLiteral("Al 2p A"), 74.0, 3000}}}},
                 {{"Al 2p", 51.283, Level::No, 0, 0}, {"Cu 2p", 19.486, Level::Change, 39.998, 39.998}, {"C 1s", 29.231, Level::Change, 60.002, 60.002}});
            same("v-fe", {carbon(), other(QStringLiteral("O 1s"), 531.0, 7800), {QStringLiteral("Fe 2p"), 735, 700, {{QStringLiteral("Fe 2p 3/2 A"), 711.0, 20000}, {QStringLiteral("Fe 2p 1/2 A"), 724.6, 10000}}}},
                 {{"Fe 2p", 33.655, Level::Ok, NAN, NAN}, {"O 1s", 33.173, Level::Ok, NAN, NAN}, {"C 1s", 33.173, Level::Ok, NAN, NAN}});
        }},
        // review of the fix, fault 6: spaces inside the name change nothing (Cu 50 at.%)
        {"sf-6-spacing", [] {
            for (const char *n : {"Cu 2p  3/2 A", "Cu  2p 3/2 A", " Cu 2p 3/2 A"}) {
                const double a = atOf(load(QStringLiteral("sf-6-%1").arg(QString::fromLatin1(n).count(QLatin1Char(' '))), {carbon(), alone(QLatin1String(n))}), "Cu 2p");
                check(within(a, 50), QStringLiteral("\"%1\" alone: Cu 50 at.%, got %2").arg(QLatin1String(n), num(a)));
            }
        }},
        // review of the fix, fault 7: a component named as both lines in one is the whole doublet: whole factor (area 5.321 x 10000, Cu 50 at.%)
        {"sf-7-combined-name", [] {
            for (const char *n : {"Cu 2p 3/2 + 1/2 A", "Cu 2p3/2+2p1/2 A", "Cu 2p 3/2&1/2 A"}) {
                const double a = atOf(load(QStringLiteral("sf-7-%1").arg(QString::fromLatin1(n).size()), {carbon(), alone(QLatin1String(n), 925, 53210)}), "Cu 2p");
                check(within(a, 50), QStringLiteral("\"%1\": whole factor, Cu 50 at.%, got %2").arg(QLatin1String(n), num(a)));
            }
        }},
        // review of the fix, fault 8: quoted rows of a factor file read as without quotes (as Python's csv module)
        {"sf-8-quoted-csv", [] {
            const Factors f(QStringLiteral("\"Cu 2p3/2\",4.0\n\"C 1s\",\"0.278\"\n"));
            check(std::abs(rsf().value(QStringLiteral("Cu 2p3/2")) - 4.0) < 1e-9 && std::abs(rsf().value(QStringLiteral("Cu 2p")) - 5.321) < 1e-9, "\"Cu 2p3/2\",4.0: the first line's own 4.0, Cu 2p stays 5.321");
            const double a = atOf(load("sf-8", {carbon(), alone()}), "Cu 2p"), want = 100 * (35470 / 4.0) / (35470 / 4.0 + 10000);
            check(within(a, want), QStringLiteral("2p3/2 alone: the file's 4.0, Cu %1 at.%, got %2").arg(num(want), num(a)));
        }},
        // review of the fix, fault 9: the reference factor the estimate took, for the heading: Cu 2p3/2 3.547 for --ref "Cu 2p" measured alone
        {"sf-9-reference-said", [] {
            const Sample s = load("sf-9", {other(QStringLiteral("O 1s"), 531.0, 7800), alone()}), b = load("sf-9-both", {other(QStringLiteral("O 1s"), 531.0, 7800), both()});
            TableEntry t;
            t.lines[QStringLiteral("Cu 2p")] << TableRow{933.0, 50, QString()};
            t.lines[QStringLiteral("O 1s")] << TableRow{531.0, 50, QString()};
            QMap<QString, double> used, whole;
            estimateRsf({qMakePair(s, t)}, QStringLiteral("Cu 2p"), &used);
            estimateRsf({qMakePair(b, t)}, QStringLiteral("Cu 2p"), &whole);
            check(used.size() == 1 && std::abs(used.value(QStringLiteral("Cu 2p3/2")) - 3.547) < 1e-9, QStringLiteral("2p3/2 alone: reference Cu 2p3/2 = 3.547 (%1)").arg(QStringList(used.keys()).join(QLatin1Char(','))));
            check(whole.size() == 1 && std::abs(whole.value(QStringLiteral("Cu 2p")) - 5.321) < 1e-9, "both lines: reference Cu 2p = 5.321");
        }},
        // second review (agy 5 + codex 8 faults); agy 1, 3 and codex 4, 5 are of the Fit page (librexps-fittest single r2-N)
        // codex 1: Ni 2p1/2 alone, Ni 3s counted (the user's table): the Ni LMM correction of Mn 2p makes up no Ni 2p amount
        {"r2-codex1-ni-other-line", [] {
            const QMap<QString, double> was = rsf();
            rsf()[QStringLiteral("Ni 3s")] = 1.0;
            const Sample s = load("r2-c1", {carbon(11120), {QStringLiteral("Ni 2p"), 880, 866, {{QStringLiteral("Ni 2p1/2 A"), 872.0, 10000}}}, other(QStringLiteral("Ni 3s"), 111.0, 10000),
                                            {QStringLiteral("Mn 2p"), 662, 634, {{QStringLiteral("Mn 2p 3/2 A"), 641.0, 20000}, {QStringLiteral("Mn 2p 1/2 A"), 652.8, 10000}}}});
            TableMatch t;
            t.found = true, t.name = QStringLiteral("table");
            t.entry.lines[QStringLiteral("C 1s")] << TableRow{284.8, 60, QString()};
            t.entry.lines[QStringLiteral("Mn 2p")] << TableRow{641.0, 20, QString()};
            t.entry.lines[QStringLiteral("Ni 3s")] << TableRow{111.0, 20, QString()};
            const Assessment a = assess(s, t);
            const QJsonObject ends = toJson(a)["corrected"].toObject();
            check(rowOf(a, "Ni 2p").counted == QLatin1String("Ni 3s"), "Ni counted from Ni 3s, got " + rowOf(a, "Ni 2p").counted);
            check(!ends.contains(QLatin1String("Ni 2p")), "no corrected Ni 2p amount (it is not counted)");
            rsf() = was;
        }},
        // codex 2: I 3d5/2 (only its own factor 4 in the file) and I 4d (1): iodine counted once, I and C 50 at.% each
        {"r2-codex2-counted-once", [] {
            const Factors f(QStringLiteral("I 3d5/2,4\nI 4d,1\n"));
            const Assessment a = assess(load("r2-c2", {carbon(), {QStringLiteral("I 3d"), 625, 612, {{QStringLiteral("I 3d5/2 A"), 619.0, 40000}}}, other(QStringLiteral("I 4d"), 50.0, 10000)}));
            check(within(rowOf(a, "C 1s").at, 50), "C 50 at.% (iodine once), got " + num(rowOf(a, "C 1s").at));
            check(!rowOf(a, "I 4d").counted.isEmpty() || !rowOf(a, "I 3d").counted.isEmpty(), "one of the two iodine lines counts for the other");
        }},
        // codex 3: a chemical label after the first line keeps it the first line (Cu 50 at.%); only the partner's fraction makes it whole
        {"r2-codex3-chemical-label", [] {
            for (const char *n : {"Cu 2p 3/2 Cu2+", "Cu 2p3/2 Cu(II) sat", "Cu 2p 3/2 C-C/C-O"}) {
                check(namedFirst(QLatin1String(n), QStringLiteral("Cu 2p")), QStringLiteral("\"%1\" is the first line").arg(QLatin1String(n)));
                const double a = atOf(load(QStringLiteral("r2-c3-%1").arg(QString::fromLatin1(n).size()), {carbon(), alone(QLatin1String(n))}), "Cu 2p");
                check(within(a, 50), QStringLiteral("\"%1\" alone: Cu 50 at.%, got %2").arg(QLatin1String(n), num(a)));
            }
            check(namedFirst(QStringLiteral("Fe 2p3/2 Fe3+ sat"), QStringLiteral("Fe 2p")), "\"Fe 2p3/2 Fe3+ sat\" is the first line");
            for (const char *n : {"Cu 2p 3/2 + 1/2", "Cu 2p3/2+1/2", "Cu 2p 3/2 & 1/2", "Cu 2p3/2/2p1/2"})
                check(linePart(QLatin1String(n)).part == LinePart::Both && linePart(QLatin1String(n)).line == QLatin1String("Cu 2p"), QStringLiteral("\"%1\": both lines").arg(QLatin1String(n)));
        }},
        // agy 2: a factor file's combined row is the whole line; a label with a slash ("C 1s C-C/C-O") is C 1s
        {"r2-agy2-combined-row", [] {
            const QMap<QString, double> m = readFactors(QStringLiteral("Cu 2p 3/2 + 1/2,6.0\nC 1s C-C/C-O,0.278\nCu 2p3/2 & 1/2,6.0\n"));
            check(m == QMap<QString, double>{{QStringLiteral("Cu 2p"), 6.0}, {QStringLiteral("C 1s"), 0.278}}, "rows read as Cu 2p 6.0, C 1s 0.278: " + QStringList(m.keys()).join(QLatin1Char(',')));
            const Factors f(QStringLiteral("Cu 2p 3/2 + 1/2,6.0\n"));
            const double a = atOf(load("r2-a2", {carbon(), alone()}), "Cu 2p"), want = 100 * (35470 / 3.9996) / (35470 / 3.9996 + 10000);
            check(within(a, want), QStringLiteral("2p3/2 alone with the whole 6.0: Cu %1 at.%, got %2").arg(num(want), num(a)));
        }},
        // codex 6: user factors outside the splitting table are kept; Au 4f7/2 counts a line named so and measured alone, not one with its partner
        {"r2-codex6-outside-table", [] {
            const QMap<QString, double> m = readFactors(QStringLiteral("Au 4f7/2,4\nAg 3d5/2,3\n"));
            check(m == QMap<QString, double>{{QStringLiteral("Au 4f7/2"), 4.0}, {QStringLiteral("Ag 3d5/2"), 3.0}}, "Au 4f7/2 and Ag 3d5/2 kept: " + QStringList(m.keys()).join(QLatin1Char(',')));
            const Factors f(QStringLiteral("Au 4f7/2,4\n"));
            const double a = atOf(load("r2-c6", {carbon(), {QStringLiteral("Au 4f"), 88, 80, {{QStringLiteral("Au 4f7/2 A"), 84.0, 40000}}}}), "Au 4f");
            check(within(a, 50), "Au 4f7/2 alone with Au 4f7/2,4: Au 50 at.%, got " + num(a));
            const double b = atOf(load("r2-c6-both", {carbon(), {QStringLiteral("Au 4f"), 92, 78, {{QStringLiteral("Au 4f7/2 A"), 84.0, 40000}, {QStringLiteral("Au 4f5/2 A"), 87.7, 30000}}}}), "Au 4f");
            check(std::isnan(b), "Au 4f7/2 and 4f5/2 named: no factor for the whole, got " + num(b));
        }},
        // codex 7: "Cu 2p 3 / 2" is Cu 2p3/2 in a factor file and in a name
        {"r2-codex7-fraction-spaces", [] {
            const QMap<QString, double> m = readFactors(QStringLiteral("Cu 2p 3 / 2,4\n"));
            check(m == QMap<QString, double>{{QStringLiteral("Cu 2p3/2"), 4.0}}, "Cu 2p 3 / 2,4 read as Cu 2p3/2: " + QStringList(m.keys()).join(QLatin1Char(',')));
            const double a = atOf(load("r2-c7", {carbon(), alone(QStringLiteral("Cu 2p 3 / 2 A"))}), "Cu 2p");
            check(within(a, 50), "\"Cu 2p 3 / 2 A\" alone: Cu 50 at.%, got " + num(a));
        }},
        // codex 8: a quoted field over lines is one field (Python's csv module)
        {"r2-codex8-csv-multiline", [] {
            const QMap<QString, double> m = readFactors(QStringLiteral("\"Cu 2p3/2\",4,\"note\nCu 2p,8\nend\"\n"));
            check(m == QMap<QString, double>{{QStringLiteral("Cu 2p3/2"), 4.0}}, "only Cu 2p3/2 4: " + QStringList(m.keys()).join(QLatin1Char(',')));
        }},
        // agy 4: a quote after a space is a character (Python's csv module): no line in that row
        {"r2-agy4-csv-space-quote", [] {
            const QMap<QString, double> m = readFactors(QStringLiteral(" \"Cu 2p3/2\", 4.0\nC 1s,0.278\n\"ab\"c,1\n"));
            check(m == QMap<QString, double>{{QStringLiteral("C 1s"), 0.278}}, "only C 1s: " + QStringList(m.keys()).join(QLatin1Char(',')));
        }},
        // agy 5: the factor column shows the factor the at.% was calculated with, also where the set in use lacks the line (the instrument's)
        {"r2-agy5-factor-column", [] {
            const QMap<QString, double> was = rsf();
            rsf() = {{QStringLiteral("C 1s"), 0.278}, {QStringLiteral("O 1s"), 0.78}};
            const TotalRow r = rowOf(assess(load("r2-a5", {carbon(), alone()})), "Cu 2p");
            rsf() = was;
            check(within(r.rsf, 3.547, 1e-6) && !r.factor.isEmpty() && within(r.at, 50), QStringLiteral("Cu 2p: factor 3.547 (the first line's), %1 at.%; got %2").arg(num(r.at), QString::number(r.rsf)));
        }},
        // third review (codex 9 + agy 3 faults); codex 6, 7 are of the Fit page (librexps-fittest single r3-N)
        // the one reading of names: the same table as the Python test test_r3_parser_table (tests/line_names.json)
        {"r3-parser-table", [] {
            QFile f(QStringLiteral(LINE_NAMES));
            check(f.open(QIODevice::ReadOnly), "tests/line_names.json read");
            const QJsonObject t = QJsonDocument::fromJson(f.readAll()).object();
            static const QMap<QString, LinePart::Part> parts{{"whole", LinePart::Whole}, {"first", LinePart::First}, {"second", LinePart::Second}, {"both", LinePart::Both}};
            int n = 0;
            for (const QJsonValue &v : t["names"].toArray()) {
                const QJsonArray a = v.toArray();
                const QString name = a[0].toString(), line = a[1].toString(), orb = a[3].toString();
                const LinePart::Part part = a[2].isNull() ? LinePart::None : parts.value(a[2].toString());
                const LinePart p = linePart(name);
                check(p.line == line && p.part == part, QStringLiteral("\"%1\": %2 %3, got %4 %5").arg(name, line).arg(int(part)).arg(p.line).arg(int(p.part)));
                check(orbitalOf(name, QStringLiteral("C 1s")) == orb, QStringLiteral("\"%1\" in C 1s belongs to %2, got %3").arg(name, orb, orbitalOf(name, QStringLiteral("C 1s"))));
                ++n;
            }
            for (const QJsonValue &v : t["regions"].toArray())
                check(regionLine(v.toArray()[0].toString()) == v.toArray()[1].toString(), QStringLiteral("region \"%1\": %2, got %3").arg(v.toArray()[0].toString(), v.toArray()[1].toString(), regionLine(v.toArray()[0].toString())));
            check(n >= 25, QStringLiteral("%1 names").arg(n));
        }},
        // codex 1, agy 2: F 2p3/2 with only its own factor (a line the splitting table lacks), Ni 2p3/2 alone: the F KLL estimate completes
        // F 2p by the statistical share (2/3 p, 3/5 d, 4/7 f), no NaN
        {"r3-codex1-share-outside-table", [] {
            check(within(completion(QStringLiteral("F 2p"), {{QStringLiteral("F 2p3/2"), 1.0}}), 1.5, 1e-12), "F 2p completed by 3/2");
            check(within(firstShare(QStringLiteral("Au 4f")), 4.0 / 7, 1e-12) && within(firstShare(QStringLiteral("Ag 3d")), 3.0 / 5, 1e-12), "Au 4f 4/7, Ag 3d 3/5");
            const Factors f(QStringLiteral("F 2p3/2,1\n"));
            const Assessment a = assess(load("r3-c1", {carbon(11120), {QStringLiteral("F 2p"), 14, 2, {{QStringLiteral("F 2p3/2 A"), 8.0, 20000}}},
                                                       {QStringLiteral("Ni 2p"), 861, 849, {{QStringLiteral("Ni 2p3/2 A"), 855.0, 107840}}}}));
            const QJsonObject ends = toJson(a)["corrected"].toObject();
            for (auto it = ends.begin(); it != ends.end(); ++it)
                check(std::isfinite(it.value().toArray()[0].toDouble()) && std::isfinite(it.value().toArray()[1].toDouble()), it.key() + ": corrected range finite");
            for (const auto &q : a.correctedFor) check(std::isfinite(q.timesLow) && std::isfinite(q.timesHigh), q.line + ": completion finite");
        }},
        // codex 2, agy 1: names of both lines that repeat the element or take a hyphen are the whole line, in a factor file and in a name
        {"r3-codex2-combined-rows", [] {
            const QMap<QString, double> m = readFactors(QStringLiteral("Cu 2p3/2 + Cu 2p1/2,6\n\"Cu 2p 3/2, Cu 2p 1/2\",6\nCu 2p 3/2-1/2,6\nCu 2p 3/2 and 1/2,6\n"));
            check(m == QMap<QString, double>{{QStringLiteral("Cu 2p"), 6.0}}, "all four rows are Cu 2p: " + QStringList(m.keys()).join(QLatin1Char(',')));
            const double a = atOf(load("r3-c2", {carbon(), alone(QStringLiteral("Cu 2p3/2 + Cu 2p1/2 A"), 925, 53210)}), "Cu 2p");
            check(within(a, 50), "\"Cu 2p3/2 + Cu 2p1/2 A\": whole factor, Cu 50 at.%, got " + num(a));
        }},
        // codex 3: "K 2p3 / 2 A" in a C 1s scan is potassium (K 2p3/2 alone, 0.977): K and C 50 at.% each
        {"r3-codex3-fraction-spelling", [] {
            const Assessment a = assess(load("r3-c3", {{QStringLiteral("C 1s"), 295, 280, {{QStringLiteral("C 1s A"), 284.8, 2780}, {QStringLiteral("K 2p3 / 2 A"), 293.0, 9770}}}}));
            check(within(rowOf(a, "C 1s").at, 50) && within(rowOf(a, "K 2p").at, 50), QStringLiteral("C %1, K %2 at.%, want 50 each").arg(num(rowOf(a, "C 1s").at), num(rowOf(a, "K 2p").at)));
        }},
        // codex 4: Au 4f7/2,4 in use, Au 4f7/2 alone at 4 x the area of F 1s at equal at.%: the estimate is written as Au 4f7/2 4
        {"r3-codex4-estimate-key", [] {
            const Factors f(QStringLiteral("Au 4f7/2,4\n"));
            const Sample s = load("r3-c4", {other(QStringLiteral("F 1s"), 685.0, 10000), {QStringLiteral("Au 4f"), 88, 80, {{QStringLiteral("Au 4f7/2 A"), 84.0, 40000}}}});
            TableEntry t;
            t.lines[QStringLiteral("F 1s")] << TableRow{685.0, 50, QString()};
            t.lines[QStringLiteral("Au 4f")] << TableRow{84.0, 50, QString()};
            double au = NAN;
            bool whole = false;
            for (const RsfEstimate &e : estimateRsf({qMakePair(s, t)}, QStringLiteral("F 1s"))) au = e.line == QLatin1String("Au 4f7/2") ? e.mean : au, whole |= e.line == QLatin1String("Au 4f");
            check(!whole && within(au, 4.0, 0.05), "estimate Au 4f7/2 4.0, got " + QString::number(au, 'f', 3) + (whole ? " and Au 4f" : ""));
        }},
        // codex 5: the Ni LMM correction of Mn 2p is the same whether the scan is named "Mn 2p" or "Mn 2p 3/2"
        {"r3-codex5-region-name", [] {
            QJsonObject got[2];
            for (int k = 0; k < 2; ++k) {
                const QString name = k ? QStringLiteral("Mn 2p 3/2") : QStringLiteral("Mn 2p");
                const Assessment a = assess(load(QStringLiteral("r3-c5-%1").arg(k), {carbon(11120), {QStringLiteral("Ni 2p"), 861, 849, {{QStringLiteral("Ni 2p3/2 A"), 855.0, 26960}}},
                                                                                {name, 647, 635, {{QStringLiteral("Mn 2p3/2 A"), 641.0, 17730}}}}));
                got[k] = toJson(a)["corrected"].toObject();
            }
            check(!got[0].isEmpty(), "a correction with the scan named Mn 2p");
            check(got[0] == got[1], QStringLiteral("the same correction: %1 against %2").arg(QString::fromUtf8(QJsonDocument(got[0]).toJson(QJsonDocument::Compact)), QString::fromUtf8(QJsonDocument(got[1]).toJson(QJsonDocument::Compact))));
        }},
        // codex 8: "C 1s1/2,0.5" is C 1s's factor again (as in 0.3.5)
        {"r3-codex8-s-fraction", [] {
            const QMap<QString, double> m = readFactors(QStringLiteral("C 1s1/2,0.5\nO 1s,0.780\n"));
            check(m == QMap<QString, double>{{QStringLiteral("C 1s"), 0.5}, {QStringLiteral("O 1s"), 0.78}}, "C 1s 0.5, O 1s 0.78: " + QStringList(m.keys()).join(QLatin1Char(',')));
        }},
        // agy 3: rows of no element ("A 2p", "M 2p") are no factors; a file of only such rows has none
        {"r3-agy3-elements-only", [] {
            check(readFactors(QStringLiteral("A 2p,1.0\nC 1s,0.278\n")) == QMap<QString, double>{{QStringLiteral("C 1s"), 0.278}}, "only C 1s");
            QTemporaryDir dir;
            write(dir.path() + "/m.csv", QByteArray("M 2p,1.0\n"));
            QMap<QString, double> m;
            QString why;
            check(!readRsf(dir.path() + "/m.csv", &m, &why) && why == QLatin1String("no line,rsf rows"), "M 2p only: no line, got " + why);
            check(!sampleFactors(Sample(), {{QStringLiteral("A 2p"), 1.0}, {QStringLiteral("C 1s"), 0.278}}).contains(QStringLiteral("A 2p")), "A 2p no factor of a sample");
        }},
        // fourth review (codex 6 + agy 2 faults; codex 3, 4, agy 2 are of the Fit page: librexps-fittest single r4-N)
        // codex 1, agy 1: a scan named "C 1s1/2" or "C 1s 1/2" is C 1s (as 0.3.5): components named "A", C 1s 0.278, O 1s 0.780, areas in the
        // same proportion: C and O 50 at.% each
        {"r4-codex1-s-region", [] {
            const Factors f(QStringLiteral("C 1s,0.278\nO 1s,0.780\n"));
            for (const char *n : {"C 1s1/2", "C 1s 1/2"}) {
                check(regionLine(QLatin1String(n)) == QLatin1String("C 1s") && orbitalOf(QStringLiteral("A"), QLatin1String(n)) == QLatin1String("C 1s"), QStringLiteral("region \"%1\" is C 1s").arg(QLatin1String(n)));
                const Assessment a = assess(load(QStringLiteral("r4-c1-%1").arg(QString::fromLatin1(n).size()), {{QLatin1String(n), 292, 280, {{QStringLiteral("A"), 284.8, 2780}}}, {QStringLiteral("O 1s"), 539, 525, {{QStringLiteral("A"), 532.0, 7800}}}}));
                check(within(rowOf(a, "C 1s").at, 50) && within(rowOf(a, "O 1s").at, 50), QStringLiteral("\"%1\": C %2, O %3 at.%, want 50 each").arg(QLatin1String(n), num(rowOf(a, "C 1s").at), num(rowOf(a, "O 1s").at)));
            }
        }},
        // codex 2: whole-line factors of every element are kept (Nd 3d, U 4f, Xe 3d), not only of the elements the checks know
        {"r4-codex2-all-elements", [] {
            const QMap<QString, double> m = readFactors(QStringLiteral("Nd 3d,5\nU 4f,6\nC 1s,0.278\nXe 3d5/2,4\n"));
            check(m == QMap<QString, double>{{QStringLiteral("Nd 3d"), 5.0}, {QStringLiteral("U 4f"), 6.0}, {QStringLiteral("C 1s"), 0.278}, {QStringLiteral("Xe 3d5/2"), 4.0}}, "Nd 3d, U 4f, C 1s, Xe 3d5/2 kept: " + QStringList(m.keys()).join(QLatin1Char(',')));
            const QMap<QString, double> s = sampleFactors(Sample(), m);
            check(s.contains(QStringLiteral("Nd 3d")) && s.contains(QStringLiteral("U 4f")), "Nd 3d and U 4f factors of a sample");
            check(periodicTable().size() == 103 && periodicTable().contains(QStringLiteral("Lr")) && periodicTable().contains(QStringLiteral("H")), "Z = 1 to 103");
        }},
        // codex 5: fitted Ni 2p 1/2 (871-880 eV) and Ni 2p 3/2 (849-861 eV) scans and F 1s, Al X-rays: F KLL (830-870 eV) in the 3/2 scan is
        // found whatever the order of the scans
        {"r4-codex5-scan-order", [] {
            const Scan half{QStringLiteral("Ni 2p 1/2"), 880, 871, {{QStringLiteral("Ni 2p1/2 A"), 875.0, 13480}}}, first{QStringLiteral("Ni 2p 3/2"), 861, 849, {{QStringLiteral("Ni 2p3/2 A"), 855.0, 26960}}};
            QStringList got[2];
            for (int k = 0; k < 2; ++k) {
                const Assessment a = assess(load(QStringLiteral("r4-c5-%1").arg(k), k ? QVector<Scan>{carbon(11120), first, half, other(QStringLiteral("F 1s"), 685.0, 10000)}
                                                                                      : QVector<Scan>{carbon(11120), half, first, other(QStringLiteral("F 1s"), 685.0, 10000)}));
                for (const Mark &m : a.marks) if (m.other == QLatin1String("F KLL")) got[k] << m.place + ":" + m.line + ":" + m.share;
                got[k].sort();
            }
            check(!got[0].isEmpty(), "F KLL in Ni 2p found with the 1/2 scan first");
            check(got[0] == got[1], QStringLiteral("the same whatever the order: %1 against %2").arg(got[0].join(QLatin1Char(';')), got[1].join(QLatin1Char(';'))));
        }},
        // fifth review: two scans of Ni 2p reach the F KLL band; the 1/2 scan has F KLL fitted, the 3/2 scan has not:
        // the 3/2 scan is still doubted, whatever the order and spelling of the scans
        {"r5-two-scans-one-band", [] {
            QStringList got[4];
            for (int k = 0; k < 4; ++k) {
                const QString hn = k < 2 ? QStringLiteral("Ni 2p 1/2") : QStringLiteral("Ni 2p1/2");
                const Scan half{hn, 884, 862, {{QStringLiteral("Ni 2p1/2 A"), 875.0, 13480}, {QStringLiteral("F KLL"), 866.0, 2000}}},
                    first{QStringLiteral("Ni 2p 3/2"), 861, 845, {{QStringLiteral("Ni 2p3/2 A"), 855.0, 26960}}};
                const Assessment a = assess(load(QStringLiteral("r5-%1").arg(k), k % 2 ? QVector<Scan>{carbon(11120), first, half, other(QStringLiteral("F 1s"), 685.0, 10000)}
                                                                                      : QVector<Scan>{carbon(11120), half, first, other(QStringLiteral("F 1s"), 685.0, 10000)}));
                for (const Mark &m : a.marks) if (m.other == QLatin1String("F KLL")) got[k] << m.line + ":" + m.share;
                got[k].sort();
            }
            check(!got[0].isEmpty(), "F KLL doubted in the 3/2 scan");
            for (int k = 1; k < 4; ++k) check(got[k] == got[0], QStringLiteral("the same whatever the order and spelling: %1 against %2").arg(got[k].join(QLatin1Char(';')), got[0].join(QLatin1Char(';'))));
        }},
        // codex 6: full-width digits are no fraction: "K 2p３/２" in a C 1s scan is not a line name, it is counted as C 1s (as in Python)
        {"r4-codex6-ascii-digits", [] {
            const QString n = QStringLiteral("K 2p\uFF13/\uFF12");
            check(linePart(n).part == LinePart::None && linePart(n).line.isEmpty() && orbitalOf(n, QStringLiteral("C 1s")) == QLatin1String("C 1s"), "not a line: C 1s");
            const Assessment a = assess(load(QStringLiteral("r4-c6"), {{QStringLiteral("C 1s"), 295, 280, {{QStringLiteral("C 1s A"), 284.8, 2780}, {n, 293.0, 9770}}}}));
            check(rowOf(a, "K 2p").line.isEmpty(), "no K 2p row");
        }},
    };
    return t;
}
}  // namespace single_line

static int single(const std::string &id) {
    const auto &t = single_line::tests();
    if (!t.count(id)) {
        std::printf("single: one of");
        for (const auto &k : t) std::printf(" %s", k.first.c_str());
        std::printf("\n");
        return 2;
    }
    t.at(id)();
    std::printf(failures ? "%d FAILED\n" : "all passed\n", failures);
    return failures ? 1 : 0;
}

int main(int argc, char **argv) {
    QCoreApplication app(argc, argv);
    const QString mode = argc > 1 ? QString::fromLocal8Bit(argv[1]) : QString();
    if (mode == QLatin1String("single")) return single(argc > 2 ? argv[2] : "");
    const std::map<QString, std::function<void()>> modes{{"encoding", encoding}, {"step", step}, {"rounding", rounding}};
    if (!modes.count(mode)) { std::printf("modes: encoding step rounding\n"); return 2; }
    modes.at(mode)();
    std::printf(failures ? "%d FAILED\n" : "all passed\n", failures);
    return failures ? 1 : 0;
}
