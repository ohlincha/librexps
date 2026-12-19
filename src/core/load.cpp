#include "core/load.h"
#include "core/xlsx.h"

#include <QDirIterator>
#include <QFile>
#include <QFileInfo>
#include <QMap>
#include <algorithm>
#include <climits>

namespace xps {
namespace {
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
        int c = 0;
        for (int i = std::max(0, -k); i < std::min(n, n - k); ++i) s += (net[i] - env[i + k]) * (net[i] - env[i + k]), ++c;
        cost[k] = s / std::max(1, c);
    }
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

QString strip(QString c) { return c.remove(QStringLiteral("(cps)")).remove(QStringLiteral("(eV)")).trimmed(); }
}  // namespace

bool loadXlsxFit(const QString &path, QVector<Region> *regions, QStringList *surveyLabels, QString *error) {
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
            for (const auto &row : s.rows)   // labels written on the survey
                if (row.size() > 7 && row[5].typeId() == QMetaType::QString && row[5].toString() != QLatin1String("Label")
                    && !row[5].toString().trimmed().isEmpty())
                    *surveyLabels << row[5].toString().trimmed();
            continue;
        }
        const int isp = head.indexOf(QLatin1String("Spectrum")), ibg = head.indexOf(QLatin1String("Background")),
                  ienv = head.indexOf(QLatin1String("Envelope"));
        if (isp < 0) continue;
        QVector<int> rows;
        for (int r = hi + 1; r < s.rows.size(); ++r)
            if (std::isfinite(num(s.at(r, 0)))) rows << r;
        if (rows.size() < 5) continue;
        auto col = [&](int c) {
            QVector<double> v;
            for (int r : rows) v << num(s.at(r, c));
            return v;
        };
        Region g;
        g.name = s.name.trimmed();
        g.path = path;
        g.be = col(0), g.spec = col(isp), g.bg = col(ibg);
        QMap<QString, int> seen;
        for (int c = 1; c < head.size(); ++c) {
            if (c == isp || c == ibg || c == ienv || head[c].isEmpty()) continue;
            const int k = ++seen[head[c]];
            g.comps.append({k == 1 ? head[c] : QStringLiteral("%1 (%2)").arg(head[c]).arg(k), col(c)});
        }
        if (ienv >= 0) g.env = col(ienv);
        else if (g.comps.size() == 1) g.env = g.comps[0].second;   // one component: it is the envelope
        else if (g.comps.isEmpty()) g.env = g.bg;                   // measured, not fitted
        else continue;
        g.step = g.be.size() > 1 ? std::abs(g.be[1] - g.be[0]) : 0.1;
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
    const QStringList lines = QString::fromUtf8(f.readAll()).split(QLatin1Char('\n'));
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
    for (const QString &c : lines[head].split(QLatin1Char('\t'))) cols << strip(c);
    for (const char *need : {"Binding Energy", "Intensity", "Background"})
        if (!cols.contains(QLatin1String(need))) return fail(QStringLiteral("no '%1' column").arg(QLatin1String(need)));
    QVector<QVector<double>> data;
    for (int k = head + 1; k < lines.size(); ++k) {
        const QStringList p = lines[k].trimmed().split(QLatin1Char('\t'));
        if (p.size() < cols.size()) continue;
        QVector<double> row;
        bool ok = true;
        for (int c = 0; c < cols.size() && ok; ++c) row << p[c].toDouble(&ok);
        if (ok) data << row;
    }
    if (data.size() < 5) return fail(QStringLiteral("fewer than 5 data rows"));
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
    const bool any = std::any_of(env.cbegin(), env.cend(), [](double v) { return v != 0; });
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
    r->env = shift(env);
    for (auto &c : comps) r->comps.append({c.first, shift(c.second)});
    const double step = n > 1 ? r->be[0] - r->be[1] : 0.1;
    const double corr = -k * step;
    for (double &b : r->be) b += corr;
    r->step = std::abs(step);
    r->correction = any && r->alignProblem.isEmpty() ? corr : NAN;
    r->path = path;
    r->fromText = true;
    if (cols.contains(QLatin1String("Transmission Value"))) {
        const QVector<double> t = col(cols.indexOf(QLatin1String("Transmission Value")));
        if (std::all_of(t.cbegin(), t.cend(), [](double v) { return v > 0; })) r->trans = t;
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
    for (const Sheet &s : sheets)
        for (int r = 0; r < std::min(40, int(s.rows.size())); ++r)
            if (s.at(r, 0).toString().trimmed() == QLatin1String("Binding energy (eV)")) return false;
    return true;
}

bool isTextExport(const QString &path) {
    QFile f(path);
    if (!f.open(QIODevice::ReadOnly)) return false;
    const QString head = QString::fromUtf8(f.readLine(512));
    return head.startsWith(QLatin1String("Dataset")) && !head.startsWith(QLatin1String("Dataset wide"))
        && !QFileInfo(path).fileName().contains(QLatin1String("survey"), Qt::CaseInsensitive);
}

QStringList expandPaths(const QStringList &paths) {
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
        }
        found.sort();
        out << found;
    }
    return out;
}

QVector<Sample> loadSamples(const QStringList &paths, QStringList *errors) {
    QVector<Sample> out;
    QMap<QString, QStringList> groups;   // sample key -> text exports
    QStringList order;
    for (const QString &p : paths) {
        const QFileInfo fi(p);
        if (fi.suffix().compare(QLatin1String("xlsx"), Qt::CaseInsensitive) == 0) {
            if (isSummaryTable(p)) continue;   // tables are read by the summary check
            Sample s;
            s.name = fi.completeBaseName();
            s.file = fi.fileName();
            QString e;
            if (!loadXlsxFit(p, &s.regions, &s.surveyLabels, &e)) errors->append(QStringLiteral("%1: %2").arg(fi.fileName(), e));
            else if (s.regions.isEmpty()) errors->append(QStringLiteral("%1: no fitted regions").arg(fi.fileName()));
            else out << s;
            continue;
        }
        const QString name = fi.fileName();
        const QString key = name.contains(QLatin1Char('_')) ? name.section(QLatin1Char('_'), 0, -2) : name;
        if (!groups.contains(key)) order << key;
        groups[key] << p;
    }
    for (const QString &key : order) {
        Sample s;
        s.name = key;
        s.file = key;
        QVector<Region> rs;
        for (const QString &p : groups[key]) {
            Region r;
            QString e;
            if (loadText(p, &r, &e)) rs << r;
            else if (!e.startsWith(QLatin1String("not a region"))) errors->append(QStringLiteral("%1: %2").arg(QFileInfo(p).fileName(), e));
        }
        // regions with no clear offset take the sample's common one when their data agree
        QMap<int, int> votes;
        for (const Region &r : rs)
            if (std::isfinite(r.correction) && r.step > 0) ++votes[int(std::lround(r.correction / r.step))];
        if (!votes.isEmpty()) {
            int best = votes.firstKey();
            for (auto it = votes.cbegin(); it != votes.cend(); ++it)
                if (it.value() > votes[best]) best = it.key();
            for (Region &r : rs)
                if (!r.alignProblem.isEmpty()) {
                    Region again;
                    QString e;
                    if (loadText(r.path, &again, &e, -best) && again.alignProblem.isEmpty()) {
                        again.alignProblem = QStringLiteral("offset taken from the sample's other regions");
                        again.correction = NAN;
                        r = again;
                    }
                }
        }
        QVector<double> known;
        for (const Region &r : rs) if (std::isfinite(r.correction)) known << r.correction;
        std::sort(known.begin(), known.end());
        for (Region &r : rs)
            if (!r.hasFit() && r.fromText && !known.isEmpty())
                for (double &b : r.be) b += known[known.size() / 2];
        s.regions = rs;
        if (!rs.isEmpty()) out << s;
    }
    return out;
}

}  // namespace xps
