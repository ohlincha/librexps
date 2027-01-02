#include "core/checks.h"
#include "core/load.h"

#include "core/fit.h"
#include "core/xlsx.h"

#include <QDirIterator>
#include <QFile>
#include <QFileInfo>
#include <QMap>
#include <QRegularExpression>
#include <QStringDecoder>
#include <algorithm>
#include <climits>

namespace xps {
namespace {
// binding energies with a blank cell between two known ones filled in by the row order (a scan is a regular grid):
// only where the gap fits the scan's step (the median of adjacent known pairs); blanks at either end stay NaN
void fillEnergyGaps(QVector<double> *be) {
    QVector<double> &b = *be;
    const QVector<double> known = b;
    QVector<double> steps;
    for (int i = 1; i < known.size(); ++i) if (std::isfinite(known[i]) && std::isfinite(known[i - 1])) steps << known[i] - known[i - 1];
    if (steps.isEmpty()) return;
    std::sort(steps.begin(), steps.end());
    const double ls = steps.size() % 2 ? steps[steps.size() / 2] : (steps[steps.size() / 2 - 1] + steps[steps.size() / 2]) / 2;
    if (ls == 0) return;
    int last = -1;
    for (int i = 0; i < b.size(); ++i) {
        if (!std::isfinite(known[i])) continue;
        if (last >= 0 && i - last > 1) {
            const double st = (known[i] - known[last]) / (i - last);
            if (std::abs(st - ls) <= 0.1 * std::abs(ls))
                for (int j = last + 1; j < i; ++j) b[j] = known[last] + (known[i] - known[last]) * (j - last) / (i - last);
        }
        last = i;
    }
}

double num(const QVariant &v) {
    bool ok = false;
    const double d = v.toDouble(&ok);
    return ok && std::isfinite(d) && v.isValid() && !(v.typeId() == QMetaType::QString && v.toString().trimmed().isEmpty()) ? d : NAN;
}

// whole-step offset k with env[i + k] ≈ net[i], mean squared misfit over each offset's full overlap; INT_MIN when
// there is no clear minimum (flat envelope, best hardly better than typical, a second minimum nearly as good)
int align(const QVector<double> &net, const QVector<double> &env, int hint) {
    const int n = net.size();
    const int kmax = std::min(60, n / 2);
    if (kmax < 1) return INT_MIN;
    QMap<int, double> cost;
    for (int k = -kmax; k <= kmax; ++k) {
        double s = 0;
        int c = 0, all = 0;
        for (int i = std::max(0, -k); i < std::min(n, n - k); ++i, ++all)
            if (std::isfinite(net[i]) && std::isfinite(env[i + k])) s += (net[i] - env[i + k]) * (net[i] - env[i + k]), ++c;   // an empty cell: that pair left out
        if (c && 2 * c >= all) cost[k] = s / c;   // an offset with empty cells in most of its overlap is not tried
    }
    if (cost.isEmpty()) return INT_MIN;
    QVector<double> vals = cost.values().toVector();
    std::sort(vals.begin(), vals.end());
    const double med = vals[vals.size() / 2];
    int best = cost.firstKey();
    for (auto it = cost.cbegin(); it != cost.cend(); ++it)
        if (it.value() < cost[best]) best = it.key();
    const double depth = med - cost[best];
    if (hint != INT_MIN && cost.contains(hint) && cost[hint] - cost[best] <= 0.5 * std::max(depth, 0.0)) return hint;
    if (med <= 0 || depth < 0.3 * med || std::abs(best) == kmax) return INT_MIN;
    const QList<int> ks = cost.keys();
    for (int j = 0; j < ks.size(); ++j) {
        const int k = ks[j];
        if (k == best || std::abs(k - best) <= 1) continue;
        const bool minimum = cost[k] <= cost[ks[std::max(0, j - 1)]] && cost[k] <= cost[ks[std::min(int(ks.size()) - 1, j + 1)]];
        if (minimum && cost[k] - cost[best] < 0.2 * depth) return INT_MIN;
    }
    return best;
}

// value of column v at the (fractional) index q: cubic through the four points around it (Catmull-Rom), which keeps the area
double between(const QVector<double> &v, double q) {
    const int j = int(std::floor(q + 1e-9)), n = v.size();
    const double t = q - j;
    if (t < 1e-6) return j >= 0 && j < n ? v[j] : NAN;
    if (j < 0 || j + 1 >= n || std::isnan(v[j]) || std::isnan(v[j + 1])) return NAN;
    const double b = v[j], c = v[j + 1];
    const double a = j > 0 && !std::isnan(v[j - 1]) ? v[j - 1] : 2 * b - c, d = j + 2 < n && !std::isnan(v[j + 2]) ? v[j + 2] : 2 * c - b;
    return b + 0.5 * t * (c - a + t * (2 * a - 5 * b + 4 * c - d + t * (3 * (b - c) + d - a)));
}

// put the fit of a text export on its data with the charge correction corr (eV): the fit's smooth columns are read between
// their points, the data stay as measured
void place(Region &r, double corr) {
    const int n = r.rawBe.size();
    const double k = -corr / (r.rawBe[0] - r.rawBe[1]);
    r.between = std::abs(k - std::floor(k + 0.5)) > 1e-6;
    auto move = [&](const QVector<double> &v) {
        QVector<double> o(n);
        for (int i = 0; i < n; ++i) o[i] = between(v, i + k) + r.bg[i];
        return o;
    };
    for (int i = 0; i < n; ++i) r.be[i] = r.rawBe[i] + corr;
    for (int c = 0; c < r.comps.size(); ++c) r.comps[c].second = move(r.rawComps[c]);
    r.env = move(r.rawEnv);
}

// equal steps all along: with rows missing nothing can be read between the points
bool even(const QVector<double> &be) {
    if (be.size() < 2 || be[0] == be[1]) return false;
    const double step = be[0] - be[1];
    for (int i = 1; i < be.size(); ++i) if (std::abs(be[i - 1] - be[i] - step) > 0.1 * std::abs(step)) return false;
    return true;
}

// the correction with the part below one step: least χ² within one step of the whole-step offset, and its uncertainty
void refine(Region &r) {
    const int n = r.rawBe.size();
    const double step = r.rawBe[0] - r.rawBe[1];
    if (step == 0) return;
    const int k = int(std::floor(-r.correction / step + 0.5));
    const int from = std::max(0, 1 - k), to = std::min(n, n - 1 - k);   // the same points for every offset tried
    if (to - from < 5) return;
    QVector<int> use;   // points whose fit is defined for every offset tried (an empty envelope cell leaves a few out)
    for (int i = from; i < to; ++i) {
        bool ok = true;
        for (int j = i + k - 2; j <= i + k + 2 && ok; ++j) ok = j < 0 || j >= n || std::isfinite(r.rawEnv[j]);
        if (ok) use << i;
    }
    if (use.size() < 5) return;
    QVector<double> cost(201, 0.0);
    int m = 0;
    for (int q = 0; q < 201; ++q) {
        for (int i : use) {
            const double d = (r.spec[i] - r.bg[i] - between(r.rawEnv, i + k + (q - 100) / 100.0)) / r.sigma(i);
            cost[q] += d * d;
        }
        if (cost[q] < cost[m]) m = q;
    }
    if (m == 0 || m == 200) return;
    const double bend = cost[m - 1] - 2 * cost[m] + cost[m + 1];
    if (!(bend > 0)) return;
    const double top = m - 100 + 0.5 * (cost[m - 1] - cost[m + 1]) / bend;
    r.fine = -(k + top / 100) * step;
    r.fineErr = std::max(0.005, std::sqrt(2 * cost[m] / use.size() / bend) / 100 * std::abs(step));
}

// one sample has one charge correction: the weighted mean of its regions' exact ones. A region that clearly has another (over
// 0.05 eV and three times its uncertainty) keeps its own
void refineSample(QVector<Region> &rs) {
    QVector<QPair<double, double>> f;
    for (Region &r : rs)
        if (std::isfinite(r.correction) && (!r.gaps && even(r.rawBe))) {
            refine(r);
            if (std::isfinite(r.fine)) f << qMakePair(r.fineErr, r.fine);
        }
    if (f.isEmpty()) return;
    // the middle of the largest group that agrees; of equal groups the one with the better known shift
    std::sort(f.begin(), f.end());
    double mid = 0;
    qsizetype most = 0;
    for (const auto &c : f) {
        const auto n = std::count_if(f.cbegin(), f.cend(), [&c](const auto &q) { return std::abs(q.second - c.second) <= 0.05; });
        if (n > most) most = n, mid = c.second;
    }
    double a = 0, w = 0;
    for (const Region &r : rs)
        if (std::isfinite(r.fine) && std::abs(r.fine - mid) <= 0.05) a += r.fine / (r.fineErr * r.fineErr), w += 1 / (r.fineErr * r.fineErr);
    const double common = a / w;
    for (Region &r : rs) {
        if (!std::isfinite(r.correction) || !(!r.gaps && even(r.rawBe))) continue;
        const bool fine = std::isfinite(r.fine);
        if (std::abs(r.correction - common) > 0.1 + 1e-6 && !fine) continue;
        r.ownShift = fine && std::abs(r.fine - common) > std::max(0.05, 3 * r.fineErr);
        const double c = r.ownShift ? r.fine : common;
        if (std::abs(c - r.correction) > 0.005) place(r, c), r.correction = c;   // else the whole step is right
    }
}

// the lines of a text file: UTF-8, or UTF-16/32 with a byte-order mark (Windows "Unicode"); lines end in \n, \r\n or \r
QStringList textLines(const QByteArray &b) {
    QString t;
    if (const auto enc = QStringConverter::encodingForData(b); enc && *enc != QStringConverter::Utf8) t = QStringDecoder(*enc).decode(b);
    else t = QString::fromUtf8(b);
    if (t.startsWith(QChar(0xFEFF))) t.remove(0, 1);
    static const QRegularExpression eol(QStringLiteral("\r\n|\r|\n"));
    return t.split(eol);
}

QString strip(QString c) { return c.remove(QStringLiteral("(cps)")).remove(QStringLiteral("(eV)")).trimmed(); }
}  // namespace

bool loadXlsxFit(const QString &path, QVector<Region> *regions, QStringList *surveyLabels, QString *error, QStringList *skipped, QVector<QPair<double, double>> *survey) {
    QVector<Sheet> sheets;
    if (!readXlsx(path, &sheets, error)) return false;
    for (const Sheet &s : sheets) {
        int hi = -1;
        for (int r = 0; r < s.rows.size() && hi < 0; ++r)
            if (s.at(r, 0).toString().trimmed() == QLatin1String("Binding energy (eV)")) hi = r;
        if (hi < 0) continue;
        QStringList head;
        for (const QVariant &v : s.rows[hi]) head << (v.typeId() == QMetaType::QString ? v.toString().trimmed() : QString());
        if (s.name.toLower().startsWith(QLatin1String("survey")) || !head.contains(QLatin1String("Background"))) {
            const int iy = std::max(head.indexOf(QLatin1String("Counts per second")), head.indexOf(QLatin1String("Spectrum")));
            int it = -1;
            for (int c = 0; c < head.size() && it < 0; ++c) if (head[c].startsWith(QLatin1String("Trans"))) it = c;
            if (survey && survey->isEmpty() && iy >= 0 && s.name.toLower().startsWith(QLatin1String("survey")))
                for (int r = hi + 1; r < s.rows.size(); ++r) {
                    const double b = num(s.at(r, 0)), v = num(s.at(r, iy)), tr = it < 0 ? 1.0 : num(s.at(r, it));
                    if (std::isfinite(b) && std::isfinite(v) && tr > 0) *survey << qMakePair(b, v / tr);
                }
            for (const auto &row : s.rows)   // labels written on the survey
                if (row.size() > 7 && row[5].typeId() == QMetaType::QString && row[5].toString() != QLatin1String("Label")
                    && !row[5].toString().trimmed().isEmpty())
                    *surveyLabels << row[5].toString().trimmed();
            continue;
        }
        const int isp = head.indexOf(QLatin1String("Spectrum")), ibg = head.indexOf(QLatin1String("Background")),
                  ienv = head.indexOf(QLatin1String("Envelope"));
        auto skip = [&](const QString &why) { if (skipped) *skipped << QStringLiteral("%1: %2").arg(s.name.trimmed(), why); };
        if (isp < 0) { skip(QStringLiteral("no 'Spectrum' column")); continue; }
        // the scan's rows: from the header down to the last row with a binding energy; an interior blank energy is filled
        // from its neighbours, so that the step comes from the grid, not from the rows that happen to have an intensity
        int lastRow = hi;
        int firstRow = -1;   // from the first to the last row with an energy and an intensity: numbers around the table are not the scan
        for (int r = hi + 1; r < s.rows.size(); ++r)
            if (std::isfinite(num(s.at(r, 0))) && std::isfinite(num(s.at(r, isp)))) lastRow = r, firstRow = firstRow < 0 ? r : firstRow;
        if (firstRow < 0) firstRow = hi + 1;
        QVector<double> gridBe;
        for (int r = firstRow; r <= lastRow; ++r) gridBe << num(s.at(r, 0));
        fillEnergyGaps(&gridBe);
        QVector<int> rows;
        for (int r = firstRow; r <= lastRow; ++r)
            if (std::isfinite(gridBe[r - firstRow]) && std::isfinite(num(s.at(r, isp)))) rows << r;
        if (rows.size() < 5) { skip(QStringLiteral("fewer than 5 points with a binding energy and an intensity")); continue; }
        auto col = [&](int c) {
            QVector<double> v;
            for (int r : rows) v << num(s.at(r, c));
            return v;
        };
        Region g;
        g.name = s.name.trimmed();
        g.path = path;
        g.spec = col(isp), g.bg = col(ibg);
        for (int r : rows) g.be << gridBe[r - firstRow];
        QMap<QString, int> seen;
        for (int c = 1; c < head.size(); ++c) {
            if (c == isp || c == ibg || c == ienv || head[c].isEmpty()) continue;
            const int k = ++seen[head[c]];
            g.comps.append({k == 1 ? head[c] : QStringLiteral("%1 (%2)").arg(head[c]).arg(k), col(c)});
        }
        if (ienv >= 0) g.env = col(ienv);
        else if (g.comps.size() == 1) g.env = g.comps[0].second;   // one component: it is the envelope
        else if (g.comps.isEmpty()) g.env = g.bg;                   // measured, not fitted
        else { skip(QStringLiteral("several components but no 'Envelope' column")); continue; }
        g.step = 0.1;   // the first two adjacent energies of the grid, as before when no cell is blank
        for (int i = 1; i < gridBe.size(); ++i)
            if (std::isfinite(gridBe[i]) && std::isfinite(gridBe[i - 1])) { g.step = std::abs(gridBe[i] - gridBe[i - 1]); break; }
        regions->append(g);
    }
    return true;
}

bool loadText(const QString &path, Region *r, QString *error, int hint) {
    QFile f(path);
    if (!f.open(QIODevice::ReadOnly)) {
        if (error) *error = f.errorString();
        return false;
    }
    const QStringList lines = textLines(f.readAll());
    auto fail = [&](const QString &e) { if (error) *error = e; return false; };
    if (lines.isEmpty() || !lines[0].startsWith(QLatin1String("Dataset"))) return fail(QStringLiteral("not a region text export"));
    r->name = lines[0].section(QLatin1Char(':'), 0, 0).remove(QStringLiteral("Dataset")).trimmed();
    QMap<QString, QString> meta;
    for (int k = 1; k < std::min(4, int(lines.size())); ++k)
        if (lines[k].contains(QLatin1Char('\t'))) meta[lines[k].section(QLatin1Char('\t'), 0, 0)] = lines[k].section(QLatin1Char('\t'), 1).trimmed();
    int head = -1;
    for (int k = 0; k < lines.size() && head < 0; ++k)
        if (lines[k].startsWith(QLatin1String("Kinetic Energy"))) head = k;
    if (head < 0) return fail(QStringLiteral("no column header"));
    QStringList cols;
    QString hl = lines[head];
    if (hl.endsWith(QLatin1Char('\r'))) hl.chop(1);
    for (const QString &c : hl.split(QLatin1Char('\t'))) cols << strip(c);
    while (!cols.isEmpty() && cols.last().isEmpty()) cols.removeLast();
    for (const char *need : {"Binding Energy", "Intensity", "Background"})
        if (!cols.contains(QLatin1String(need))) return fail(QStringLiteral("no '%1' column").arg(QLatin1String(need)));
    QVector<QVector<double>> data;   // every line with a number: an empty cell keeps its place on the energy axis
    QVector<bool> keep;              // the rows that are measurements (an intensity and a background)
    const int ibe = cols.indexOf(QLatin1String("Binding Energy")), ike0 = cols.indexOf(QLatin1String("Kinetic Energy"));
    for (int k = head + 1; k < lines.size(); ++k) {
        QString l = lines[k];
        if (l.endsWith(QLatin1Char('\r'))) l.chop(1);
        const QStringList p = l.split(QLatin1Char('\t'));
        QVector<double> row;
        for (int c = 0; c < cols.size(); ++c) {   // a blank or non-numeric cell is NaN
            bool ok = false;
            const double v = p.value(c).trimmed().toDouble(&ok);
            row << (ok && std::isfinite(v) ? v : NAN);
        }
        if (std::any_of(row.cbegin(), row.cend(), [](double v) { return std::isfinite(v); })) data << row;
    }
    const int iy0 = cols.indexOf(QLatin1String("Intensity")), ibg0 = cols.indexOf(QLatin1String("Background"));
    bool holes = false;   // a row inside the scan left out for want of an energy: the rows are no longer a regular grid
    {   // only from the first to the last measurement (an intensity and a background): lines around the table are not the scan
        int a = -1, z = -1;
        for (int i = 0; i < data.size(); ++i)
            if (std::isfinite(data[i][iy0]) && std::isfinite(data[i][ibg0])) z = i, a = a < 0 ? i : a;
        data = a < 0 ? QVector<QVector<double>>{} : data.mid(a, z - a + 1);
    }
    {   // a blank binding energy: from the kinetic energy (KE + BE is the photon energy of the other rows), else between its
        // neighbours; rows still without one (at the ends) are left out
        QVector<double> hv;
        if (ike0 >= 0)
            for (const auto &row : data) if (std::isfinite(row[ike0]) && std::isfinite(row[ibe])) hv << row[ike0] + row[ibe];
        std::sort(hv.begin(), hv.end());
        QVector<double> be;
        for (auto &row : data) {
            const double mid = hv.isEmpty() ? NAN : hv.size() % 2 ? hv[hv.size() / 2] : (hv[hv.size() / 2 - 1] + hv[hv.size() / 2]) / 2;
            if (!std::isfinite(row[ibe]) && std::isfinite(mid) && std::isfinite(row[ike0])) row[ibe] = mid - row[ike0];
            be << row[ibe];
        }
        fillEnergyGaps(&be);
        QVector<QVector<double>> d;
        for (int i = 0; i < data.size(); ++i)
            if (std::isfinite(be[i])) data[i][ibe] = be[i], d << data[i];
            else holes = true;   // between the first and the last measurement, so inside the scan
        data = d;
    }
    for (const auto &row : data) keep << (std::isfinite(row[iy0]) && std::isfinite(row[ibg0]));   // the envelope may be empty
    if (std::count(keep.cbegin(), keep.cend(), true) < 5) return fail(QStringLiteral("fewer than 5 data rows"));
    auto col = [&](int c) {
        QVector<double> v;
        for (const auto &row : data) v << row[c];
        return v;
    };
    const int n = data.size();
    r->be = col(cols.indexOf(QLatin1String("Binding Energy")));
    r->spec = col(cols.indexOf(QLatin1String("Intensity")));
    r->bg = col(cols.indexOf(QLatin1String("Background")));
    const QStringList fixed{QStringLiteral("Kinetic Energy"), QStringLiteral("Binding Energy"), QStringLiteral("Intensity"),
                            QStringLiteral("Transmission Value"), QStringLiteral("Background"), QStringLiteral("Envelope")};
    QVector<QPair<QString, QVector<double>>> comps;
    QMap<QString, int> seen;
    for (int c = 0; c < cols.size(); ++c) {
        if (cols[c].isEmpty() || fixed.contains(cols[c])) continue;
        const int k = ++seen[cols[c]];
        comps.append({k == 1 ? cols[c] : QStringLiteral("%1 (%2)").arg(cols[c]).arg(k), col(c)});
    }
    const int ienv = cols.indexOf(QLatin1String("Envelope"));
    QVector<double> env = ienv >= 0 ? col(ienv) : QVector<double>(n, 0.0);
    const bool any = std::any_of(env.cbegin(), env.cend(), [](double v) { return std::isfinite(v) && v != 0; });
    // the fit is stored on the charge-corrected scale, the spectrum on the measured one: line them up, move the
    // fit back onto the data; points the moved fit does not cover are left out
    int k = 0;
    if (any) {
        QVector<double> net(n);
        for (int i = 0; i < n; ++i) net[i] = r->spec[i] - r->bg[i];
        k = align(net, env, hint);
        if (k == INT_MIN) r->alignProblem = QStringLiteral("no clear offset between the fit and the data"), k = 0;
    }
    auto shift = [&](const QVector<double> &v) {
        QVector<double> o(n, NAN);
        for (int i = 0; i < n; ++i)
            if (i + k >= 0 && i + k < n) o[i] = v[i + k] + r->bg[i];   // net -> absolute
        return o;
    };
    r->rawBe = r->be, r->rawEnv = env;
    for (const auto &c : comps) r->rawComps << c.second;
    r->env = shift(env);
    for (auto &c : comps) r->comps.append({c.first, shift(c.second)});
    const double step = n > 1 ? r->be[0] - r->be[1] : 0.1;
    const double corr = -k * step;
    for (double &b : r->be) b += corr;
    r->step = std::abs(step);
    if (const int ike = cols.indexOf(QLatin1String("Kinetic Energy")); ike >= 0) {   // from every row, before any is left out
        QVector<double> e;
        for (const auto &row : data) if (std::isfinite(row[ike])) e << row[ike] + row[ibe];
        if (!e.isEmpty()) r->photon = e[e.size() / 2];
    }
    r->gaps = holes;
    if (keep.contains(false)) {   // the rows without a measurement left out, now that the fit is in its place
        r->gaps = true;
        auto counted = [&](QVector<double> &v) {
            QVector<double> o;
            for (int i = 0; i < n; ++i) if (keep[i]) o << v[i];
            v = o;
        };
        for (QVector<double> *v : {&r->be, &r->spec, &r->bg, &r->env, &r->rawBe, &r->rawEnv}) counted(*v);
        for (auto &c : r->comps) counted(c.second);
        for (auto &c : r->rawComps) counted(c);
        QVector<QVector<double>> d;
        for (int i = 0; i < n; ++i) if (keep[i]) d << data[i];
        data = d;
    }
    r->correction = any && r->alignProblem.isEmpty() ? corr : NAN;
    r->path = path;
    r->fromText = true;
    if (cols.contains(QLatin1String("Transmission Value"))) {
        r->trans = col(cols.indexOf(QLatin1String("Transmission Value")));   // a point without one is left uncorrected
        r->transMissing = int(std::count_if(r->trans.cbegin(), r->trans.cend(), [](double v) { return !(v > 0); }));
    }
    bool okD = false, okS = false;
    const double dwell = meta.value(QStringLiteral("Dwell Time (s)")).toDouble(&okD),
                 sweeps = meta.value(QStringLiteral("Number of sweeps")).toDouble(&okS);
    if (okD && okS && dwell > 0 && sweeps > 0) r->exposure = dwell * sweeps;
    return true;
}

bool isSummaryTable(const QString &path) {
    if (!path.endsWith(QLatin1String(".xlsx"), Qt::CaseInsensitive)) return false;
    QVector<Sheet> sheets;
    if (!readXlsx(path, &sheets, nullptr)) return false;
    bool table = false;   // a summary table has a 'BE, eV' column header; a fit export a 'Binding energy (eV)' sheet
    for (const Sheet &s : sheets)
        for (int r = 0; r < s.rows.size(); ++r) {
            if (r < 40 && s.at(r, 0).toString().trimmed() == QLatin1String("Binding energy (eV)")) return false;
            for (int c = 0; c < s.rows[r].size() && !table; ++c)
                table = s.rows[r][c].typeId() == QMetaType::QString && s.rows[r][c].toString().trimmed().startsWith(QLatin1String("BE, eV"));
        }
    return table;
}

bool isTextExport(const QString &path) {
    QFile f(path);
    if (!f.open(QIODevice::ReadOnly)) return false;
    const QString head = textLines(f.read(1024)).value(0);
    return head.startsWith(QLatin1String("Dataset"));
}

bool isTextSurvey(const QString &path) {
    QFile f(path);
    if (!f.open(QIODevice::ReadOnly)) return false;
    const QString head = textLines(f.read(1024)).value(0);
    return head.startsWith(QLatin1String("Dataset"))
        && (head.startsWith(QLatin1String("Dataset wide")) || QFileInfo(path).fileName().contains(QLatin1String("survey"), Qt::CaseInsensitive));
}

bool loadTextSurvey(const QString &path, QVector<QPair<double, double>> *survey, QString *error) {
    QFile f(path);
    if (!f.open(QIODevice::ReadOnly)) {
        if (error) *error = f.errorString();
        return false;
    }
    int b = -1, y = -1, t = -1;
    for (const QString &line : textLines(f.readAll())) {
        const QStringList c = line.split(QLatin1Char('\t'));
        if (b < 0) {
            if (!c[0].startsWith(QLatin1String("Kinetic Energy"))) continue;
            QStringList cols;
            for (const QString &q : c) cols << strip(q.trimmed());
            b = cols.indexOf(QStringLiteral("Binding Energy")), y = cols.indexOf(QStringLiteral("Intensity")), t = cols.indexOf(QStringLiteral("Transmission Value"));
            if (b < 0 || y < 0) break;
            continue;
        }
        auto num = [&](int k) { bool ok = false; const double v = k < c.size() ? c[k].trimmed().toDouble(&ok) : 0; return ok ? v : NAN; };
        const double e = num(b), v = num(y), tr = t < 0 ? 1.0 : num(t);
        if (std::isfinite(e) && std::isfinite(v) && tr > 0) *survey << qMakePair(e, v / tr);
    }
    if (b < 0 || y < 0) {
        if (error) *error = QStringLiteral("no 'Binding Energy' and 'Intensity' columns");
        return false;
    }
    return true;
}

QStringList expandPaths(const QStringList &paths, QStringList *left) {
    QStringList out;
    for (const QString &a : paths) {
        if (!QFileInfo(a).isDir()) { out << a; continue; }
        QStringList found;
        QDirIterator it(a, QDir::Files, QDirIterator::Subdirectories);
        while (it.hasNext()) {
            const QString f = it.next();
            const QString n = QFileInfo(f).fileName();
            if (n.startsWith(QLatin1String("~$"))) continue;
            if (n.endsWith(QLatin1String(".xlsx"), Qt::CaseInsensitive)) found << f;
            else if ((n.endsWith(QLatin1String(".txt"), Qt::CaseInsensitive) || !n.contains('.')) && isTextExport(f)) found << f;
            else if (fit::isFitFile(f)) found << f;
            else if (left) *left << f;
        }
        found.sort();
        if (left) left->sort();
        out << found;
    }
    return out;
}

namespace {
// a text export's sample: the file name without its region ('S1_C1s', 'S1_Nb_3d.txt', 'S1 survey' -> 'S1'),
// kept apart per folder (as the Python engine's sample_key)
QString sampleKey(const QFileInfo &fi) {
    QString b = fi.fileName();
    if (b.endsWith(QLatin1String(".txt"), Qt::CaseInsensitive)) b.chop(4);
    static const QRegularExpression re(QStringLiteral("^(.+?)[_ \\-]+([A-Z][a-z]?[_ ]?\\d[spdf](\\d/\\d)?|survey)$"));
    const auto m = re.match(b);
    return m.hasMatch() ? m.captured(1) : b.contains(QLatin1Char('_')) ? b.section(QLatin1Char('_'), 0, -2) : b;
}
void uniqueNames(QVector<Region> &rs) {   // two exports of one region (or two sheets of one name) stay apart
    QMap<QString, int> seen;
    for (Region &r : rs) {
        r.name = spaced(r.name);
        const int k = ++seen[r.name];
        if (k > 1) r.name = QStringLiteral("%1 (%2)").arg(r.name).arg(k);
    }
}
}  // namespace

QVector<Sample> loadSamples(const QStringList &paths, QStringList *errors) {
    QVector<Sample> out;
    QMap<QString, QStringList> groups;   // folder + sample key -> text exports
    QMap<QString, QString> names;
    QStringList order;
    for (const QString &p : paths) {
        const QFileInfo fi(p);
        if (fit::isFitFile(p)) {   // our own fit
            QString e;
            if (!fit::loadFits(p, &out, &e)) errors->append(QStringLiteral("%1: %2").arg(fi.fileName(), e));
            continue;
        }
        if (fi.suffix().compare(QLatin1String("xlsx"), Qt::CaseInsensitive) == 0) {
            if (isSummaryTable(p)) continue;   // tables are read by the summary check
            Sample s;
            s.name = fi.completeBaseName();
            s.file = fi.fileName();
            QString e;
            if (!loadXlsxFit(p, &s.regions, &s.surveyLabels, &e, &s.skipped, &s.survey)) errors->append(QStringLiteral("%1: %2").arg(fi.fileName(), e));
            else if (s.regions.isEmpty() && s.skipped.isEmpty()) errors->append(QStringLiteral("%1: no fitted regions").arg(fi.fileName()));
            else {
                uniqueNames(s.regions);
                out << s;
            }
            continue;
        }
        const QString key = sampleKey(fi), full = fi.absolutePath() + QLatin1Char('/') + key;
        if (!groups.contains(full)) order << full, names[full] = key;
        groups[full] << p;
    }
    for (const QString &full : order) {
        Sample s;
        s.name = names[full];
        s.file = names[full];
        QVector<Region> rs;
        for (const QString &p : groups[full]) {
            Region r;
            QString e;
            if (isTextSurvey(p)) {
                if (!s.survey.isEmpty()) continue;
                if (loadTextSurvey(p, &s.survey, &e)) s.surveyPath = p;
                else errors->append(QStringLiteral("%1: %2").arg(QFileInfo(p).fileName(), e));
                continue;
            }
            if (loadText(p, &r, &e)) rs << r;
            else if (!e.startsWith(QLatin1String("not a region"))) errors->append(QStringLiteral("%1: %2").arg(QFileInfo(p).fileName(), e));
        }
        uniqueNames(rs);
        // regions with no clear offset take the sample's common correction (median, in eV) when their data agree
        QVector<double> known;
        for (const Region &r : rs) if (std::isfinite(r.correction)) known << r.correction;
        std::sort(known.begin(), known.end());
        if (!known.isEmpty()) {
            double mid = known.size() % 2 ? known[known.size() / 2] : (known[known.size() / 2 - 1] + known[known.size() / 2]) / 2;   // median
            for (Region &r : rs)
                if (!r.alignProblem.isEmpty() && r.be.size() > 1 && r.be.first() != r.be.last() && r.step > 0) {
                    const double signedStep = std::copysign(r.step, r.be.first() - r.be.last());   // as loadText: correction = -k × step
                    Region again;
                    QString e;
                    if (loadText(r.path, &again, &e, int(std::lround(-mid / signedStep))) && again.alignProblem.isEmpty()) {
                        again.name = r.name;
                        again.alignProblem = QStringLiteral("offset taken from the sample's other regions");
                        again.guess = again.correction, again.correction = NAN;
                        r = again;
                    }
                }
            refineSample(rs);
            QVector<double> exact;
            for (const Region &r : rs) if (std::isfinite(r.correction)) exact << r.correction;
            std::sort(exact.begin(), exact.end());
            mid = exact.size() % 2 ? exact[exact.size() / 2] : (exact[exact.size() / 2 - 1] + exact[exact.size() / 2]) / 2;
            for (Region &r : rs)
                if (r.alignProblem.startsWith(QLatin1String("offset taken")) && (!r.gaps && even(r.rawBe)) && std::abs(mid - r.guess) > 0.005) place(r, mid);
            for (auto &q : s.survey) q.first += mid;   // measured scale as well
            for (Region &r : rs)
                if (!r.hasFit() && r.fromText && !std::isfinite(r.correction))   // a region aligned on its own is not moved again
                    for (double &b : r.be) b += mid;
        }
        s.regions = rs;
        if (!rs.isEmpty()) out << s;
        else if (!s.surveyPath.isEmpty())
            errors->append(QStringLiteral("%1: a survey without the measured lines. Open it together with the sample's regions").arg(QFileInfo(s.surveyPath).fileName()));
    }
    return out;
}

}  // namespace xps
