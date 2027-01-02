#include "core/summary.h"
#include "core/species.h"
#include "core/checks.h"
#include "core/xlsx.h"

#include <QFile>
#include <QFileInfo>
#include <QSaveFile>
#include <QRegularExpression>
#include <QTextStream>
#include <algorithm>
#include <cstdio>

namespace xps {
namespace {
void add(QVector<Finding> &out, Finding::Level l, const QString &where, const QString &what, const QString &todo, const QString &means = QString(), const QString &topic = QString()) {
    out.append(Finding{l, where, what, todo, means, topic});
}
bool isText(const QVariant &v) { return v.typeId() == QMetaType::QString; }
QString first(const QVariant &v) {
    return isText(v) ? v.toString().simplified().section(QLatin1Char(' '), 0, 0) : QString();
}
bool isLine(const QVariant &v) {
    static const QRegularExpression re(QStringLiteral("^\\s*[A-Z][a-z]?\\s+\\d[spdf](\\s|$)"));
    return isText(v) && re.match(v.toString()).hasMatch();
}
double number(const QVariant &v) {
    if (!v.isValid()) return NAN;
    if (!isText(v)) {
        bool ok = false;
        const double d = v.toDouble(&ok);
        return ok ? d : NAN;
    }
    QString s = v.toString().trimmed();
    while (s.endsWith(QLatin1Char('*'))) s.chop(1);
    bool ok = false;
    const double d = s.trimmed().toDouble(&ok);
    return ok ? d : NAN;
}
QString norm(const QString &n) {
    QString o;
    const QString t = n.toLower().remove(QStringLiteral("sample"));
    for (QChar c : t)
        if (c.isLetterOrNumber()) o += c;
    return o;
}
QString lineOrb(const QString &line) { return line.simplified().section(QLatin1Char(' '), 0, 1); }

// the chemical label in a component name ('C 1s C-O' -> 'C-O'); '' for letters and numbers
QString tag(const QString &comp, const QString &line) {
    QStringList w = comp.simplified().split(QLatin1Char(' '));
    QStringList drop = line.simplified().split(QLatin1Char(' '));
    drop << "3/2" << "1/2" << "5/2" << "7/2";
    for (const QString &p : drop)
        if (!w.isEmpty() && w.first() == p) w.removeFirst();
    const QString rest = w.join(QLatin1Char(' ')).trimmed();
    bool digits = true;
    const QString compact = QString(rest).remove(QLatin1Char(' '));
    for (QChar c : compact) digits &= c.isDigit();
    return rest.size() <= 1 || digits || rest.toLower() == QLatin1String("main") ? QString() : rest;
}

QSet<QString> parts(const QString &label) {
    QString t = label.toLower().remove(QLatin1Char('?')).remove(QLatin1Char('*')).remove(QLatin1Char('(')).remove(QLatin1Char(')'));
    t.replace(QRegularExpression(QStringLiteral("\\s+(and|or)\\s+")), QStringLiteral(","));
    QSet<QString> out;
    for (const QString &p : t.split(QRegularExpression(QStringLiteral("[,;/]")), Qt::SkipEmptyParts))
        if (!p.trimmed().isEmpty()) out << QString(p).remove(QLatin1Char(' '));
    out << label.toLower().remove(QLatin1Char('?')).remove(QLatin1Char(' '));
    return out;
}

bool sameLabel(const QString &a, const QString &b) {
    const QString la = a.toLower(), lb = b.toLower();
    static const QVector<QRegularExpression> words{
        QRegularExpression(QStringLiteral("\\bsat(ellite)?s?\\b|π|\\bshake|\\bexc?itation|\\bplasmon")),
        QRegularExpression(QStringLiteral("\\boxides?\\b|\\blattice\\b"))};
    for (const auto &g : words)
        if (g.match(la).hasMatch() && g.match(lb).hasMatch()) return true;
    auto wset = [](const QString &x) {
        QSet<QString> s;
        for (const QString &w : x.toLower().remove(QLatin1Char('?')).remove(QLatin1Char('*')).split(QRegularExpression(QStringLiteral("[\\s;/]+")), Qt::SkipEmptyParts)) s << w;
        return s;
    };
    const QSet<QString> wa = wset(a), wb = wset(b);
    if (!wa.isEmpty() && !wb.isEmpty() && (wb.contains(wa) || wa.contains(wb))) return true;
    const QSet<QString> pa = parts(a), pb = parts(b);
    if (pa.intersects(pb)) return true;
    static const QVector<QStringList> tokens{
        {"ox", "m=o", "m-o", "me-oxide", "nb=o", "w=o", "ti=o", "v=o", "metaloxide", "oxide"},
        {"c-c,h", "c-(c,h)", "c-c", "c-h", "c-c/c-h", "cc,h", "c-c,c-h", "adventitiouscarbon", "sp3"},
        {"c-f", "cf2", "-cf2-", "c-f2", "fluorinatedcarboncf2", "fluorinatedcarbon"},
        {"lif", "li-f", "f-li"}, {"c-o", "c-oh", "c-o-c"}, {"cooh", "coo", "o-c=o"}, {"co3", "co32-", "co3 2-", "carbonate"}};
    for (const QStringList &g : tokens + sameWords()) {
        const QSet<QString> gs(g.cbegin(), g.cend());
        if (pa.intersects(gs) && pb.intersects(gs)) return true;
    }
    return false;
}
}  // namespace

QMap<QString, TableEntry> loadSummary(const QString &path) {
    QMap<QString, TableEntry> out;
    QVector<Sheet> sheets;
    if (!readXlsx(path, &sheets, nullptr) || sheets.isEmpty()) return out;
    const Sheet &sh = sheets[0];
    int width = 0;
    for (const auto &r : sh.rows) width = std::max(width, int(r.size()));
    auto cell = [&](int r, int c) { return sh.at(r, c); };
    int hi = -1;
    for (int r = 0; r < sh.rows.size() && hi < 0; ++r)
        for (int c = 0; c < sh.rows[r].size(); ++c)
            if (isText(cell(r, c)) && cell(r, c).toString().trimmed().startsWith(QLatin1String("BE, eV"))) { hi = r; break; }
    if (hi <= 0) return out;
    QVector<int> becols;
    for (int c = 0; c < width; ++c)
        if (isText(cell(hi, c)) && cell(hi, c).toString().trimmed().startsWith(QLatin1String("BE, eV"))) becols << c;
    struct Block { QString sample; int lc, b, end; };
    QVector<Block> blocks;
    for (int n = 0; n < becols.size(); ++n) {
        const int b = becols[n];
        QString sample;
        for (int k = b; k < b + 3 && sample.isEmpty(); ++k) {
            const QVariant v = cell(hi - 1, k);
            if (v.isValid() && v.toString().trimmed() != QLatin1String("Line") && !v.toString().trimmed().isEmpty()) sample = v.toString().trimmed();
        }
        const int lc = b > 0 && cell(hi - 1, b - 1).toString() == QLatin1String("Line") ? b - 1 : 0;
        int end = n + 1 < becols.size() ? becols[n + 1] : width;
        if (n + 1 < becols.size() && end > 0 && cell(hi - 1, end - 1).toString() == QLatin1String("Line")) --end;
        if (!sample.isEmpty()) blocks << Block{sample, lc, b, end}, out[sample] = TableEntry();
    }
    // does each block have its own label column, or does one after the last block serve all?
    bool own = false;
    for (int r = hi + 1; r < sh.rows.size() && !own; ++r)
        for (int n = 0; n + 1 < blocks.size() && !own; ++n)
            for (int k = blocks[n].b + 3; k < blocks[n].end; ++k) {
                const QVariant v = cell(r, k);
                if (isText(v) && std::isnan(number(v)) && !first(v).isEmpty() && !isLine(v) && v.toString() != QLatin1String("Line")) own = true;
            }
    auto pick = [&](int r, int from, int to) {
        QStringList l;
        for (int k = from; k < to; ++k) {
            const QVariant v = cell(r, k);
            if (isText(v) && std::isnan(number(v)) && !first(v).isEmpty() && !isLine(v) && v.toString().trimmed() != QLatin1String("Line")
                && v.toString().trimmed() != QLatin1String("-"))
                l << v.toString().trimmed();
        }
        return l.join(QLatin1Char(' '));
    };
    for (int n = 0; n < blocks.size(); ++n) {
        const Block &bl = blocks[n];
        TableEntry &d = out[bl.sample];
        QString line;
        for (int r = hi + 1; r < sh.rows.size(); ++r) {
            QStringList words;
            for (int k = bl.b; k < bl.end; ++k)
                if (isText(cell(r, k)) && !cell(r, k).toString().trimmed().isEmpty()) words << cell(r, k).toString().trimmed();
            if (isText(cell(r, bl.lc)) && !cell(r, bl.lc).toString().trimmed().isEmpty()) words << cell(r, bl.lc).toString().trimmed();
            const QString text = words.join(QLatin1Char(' ')), low = text.toLower();
            const QString lcText = cell(r, bl.lc).toString().toLower();
            if ((!words.isEmpty() && (words[0].toLower().startsWith(QLatin1String("be shift")) || words[0].toLower().startsWith(QLatin1String("shift"))))
                || lcText.startsWith(QLatin1String("be shift")) || lcText.startsWith(QLatin1String("shift"))) {
                // unsigned = eV added to the measured BE; a sign written on the number is kept
                QStringList sw;
                for (const QString &w : words) if (w.toLower().contains(QLatin1String("shift"))) sw << w;
                const QString tail = sw.join(QLatin1Char(' ')).toLower().section(QStringLiteral("shift"), 1);
                const auto m = QRegularExpression(QStringLiteral("(?<![\\w.])([+-]?\\d+(?:\\.\\d+)?)")).match(tail);
                if (m.hasMatch()) d.shift = m.captured(1).toDouble();
                else if (std::isfinite(number(cell(r, bl.b)))) d.shift = number(cell(r, bl.b));
                line.clear();
                continue;
            }
            if (low.startsWith(QLatin1String("traces")) || low.startsWith(QLatin1String("contamination")) || lcText.startsWith(QLatin1String("traces"))
                || lcText.startsWith(QLatin1String("contamination"))) {
                for (QString t : QString(text).replace(QLatin1Char(','), QLatin1Char(' ')).replace(QLatin1Char(':'), QLatin1Char(' ')).split(QLatin1Char(' '), Qt::SkipEmptyParts)) {
                    t.remove(QRegularExpression(QStringLiteral("[ ?().]")));
                    if (elements().contains(t)) d.traces << t;
                }
                line.clear();
                continue;
            }
            const QVariant lcv = cell(r, bl.lc);
            if (isText(lcv) && elements().contains(first(spaced(lcv.toString())))) line = spaced(lcv.toString()).simplified();
            else if (isText(lcv) && !lcv.toString().trimmed().isEmpty()) { line.clear(); continue; }
            if (line.isEmpty()) continue;
            const QString el = line.section(QLatin1Char(' '), 0, 0);
            const double be = number(cell(r, bl.b)), ac = number(cell(r, bl.b + 2));
            QString label = pick(r, bl.b + 3, bl.end);
            if (label.isEmpty() && !own && n < blocks.size() - 1) label = pick(r, blocks.last().b + 3, width + 4);
            if (std::isfinite(be)) d.lines[line].append(TableRow{be, ac, label});
            else {
                QString w;
                for (int k = bl.b; k < bl.b + 3; ++k) if (isText(cell(r, k))) w += cell(r, k).toString().toLower() + ' ';
                if (w.contains(QLatin1String("trace"))) d.traces << el;
                else if (w.contains(QLatin1String("not")) || w.contains(QLatin1String("bdl"))) d.absent << el;
            }
        }
    }
    return out;
}

bool tableMatches(const QString &tableSample, const QString &sampleName) {
    const QString want = norm(tableSample);
    QStringList words;
    for (const QString &w : sampleName.split(QRegularExpression(QStringLiteral("[^0-9A-Za-z]+")), Qt::SkipEmptyParts)) words << w.toLower();
    for (int k = 0; k < words.size(); ++k)
        if (norm(words.mid(k).join(QString())) == want) return !want.isEmpty();   // 'sample' dropped on both sides
    return false;
}

void compareSummary(const QString &name, const TableEntry &t, const Sample &s, QVector<Finding> &out) {
    for (auto it = t.lines.cbegin(); it != t.lines.cend(); ++it) {
        const QString line = it.key(), orb = lineOrb(line);
        struct Cand { Component c; int id; };
        QVector<Cand> cands;
        QMap<int, Component> mate;   // main id -> partner
        QSet<int> second;
        int id = 0;
        for (const Region &r : s.regions) {
            if (r.name != base(r.name)) continue;
            QVector<Component> mine;
            for (const Component &c : r.components()) if (orbitalOf(c.name, r.name) == orb) mine << c;
            const int start = id;
            for (const Component &c : mine) cands << Cand{c, id++};
            for (const auto &p : doubletPairs(mine, r.name))
                for (const auto &pr : p.pairs) mate[start + pr.first] = mine[pr.second], second << start + pr.second;
        }
        if (cands.isEmpty()) continue;
        const bool hasD = doubletTable().contains(orb);
        const QString j2 = !hasD ? QString() : orb.endsWith('p') ? "1/2" : orb.endsWith('d') ? "3/2" : "5/2";
        QVector<Cand> mains;
        for (const Cand &c : cands) {
            const QString tail = c.c.name.startsWith(orb) ? c.c.name.mid(orb.size()) : c.c.name;
            if (!second.contains(c.id) && !(hasD && tail.contains(j2))) mains << c;
        }
        QVector<TableRow> rows = it.value();
        std::sort(rows.begin(), rows.end(), [](const TableRow &a, const TableRow &b) { return a.be < b.be; });
        struct P { TableRow row; Cand c; };
        QVector<P> pairs;
        QStringList missing;
        QSet<int> taken;
        for (const TableRow &row : rows) {
            const Cand *best = nullptr;
            for (const Cand &c : mains)
                if (!taken.contains(c.id) && (!best || std::abs(c.c.centre - row.be) < std::abs(best->c.centre - row.be))) best = &c;
            if (best && std::abs(best->c.centre - row.be) <= 0.15) pairs << P{row, *best}, taken << best->id;
            else missing << fixed(row.be, 1);
        }
        const QString where = QStringLiteral("%1 %2").arg(name, line);
        if (!missing.isEmpty())
            add(out, Finding::Warning, where, QStringLiteral("In the table but not in the fit: %1 eV.").arg(missing.join(", ")),
                QStringLiteral("Use one fit for table and figures. Check the table's positions."), QStringLiteral("Table and figures disagree. At least one is wrong."), QStringLiteral("table"));
        QStringList extra;
        for (const Cand &c : mains) if (!taken.contains(c.id)) extra << QStringLiteral("%1 %2").arg(c.c.name).arg(fixed(c.c.centre, 1));
        if (!extra.isEmpty() && !pairs.isEmpty())
            add(out, Finding::Note, where, QStringLiteral("In the fit but not in the table: %1 eV.").arg(extra.join(", ")),
                QStringLiteral("Report every component or remove it from the fit."), QStringLiteral("Shares in the table wrong: a fitted component is missing."), QStringLiteral("table"));
        QStringList bad;
        int shifted = 0;
        for (int k = 0; k < pairs.size(); ++k) {
            const QString tg = tag(pairs[k].c.c.name, line), lab = pairs[k].row.label;
            if (!tg.isEmpty() && !lab.isEmpty() && !sameLabel(tg, lab)) {
                bad << QStringLiteral("%1 eV fit '%2', table '%3'").arg(fixed(pairs[k].row.be, 1)).arg(tg, lab);
                for (int j : {k - 1, k + 1})
                    if (j >= 0 && j < pairs.size() && sameLabel(tag(pairs[j].c.c.name, line), lab)) { ++shifted; break; }
            }
        }
        if (!bad.isEmpty())
            add(out, Finding::Warning, where, QStringLiteral("Labels differ: %1.%2").arg(bad.join("; "), shifted ? QStringLiteral(" Table labels one row off.") : QString()),
                QStringLiteral("Decide which label is right. Correct the other."), QStringLiteral("Species of this peak unclear.") + (shifted ? QStringLiteral(" Every species in the table may be misnamed.") : QString()), QStringLiteral("table"));
        auto area = [&](const Cand &c) { return c.c.area + (mate.contains(c.id) ? mate[c.id].area : 0.0); };
        double totT = 0, totF = 0;
        bool allAt = true;
        for (const P &p : pairs) std::isfinite(p.row.at) ? totT += p.row.at : allAt = false;
        for (const Cand &c : mains) totF += area(c);
        if (totT > 0 && totF > 0 && pairs.size() > 1 && allAt && pairs.size() == rows.size() && extra.isEmpty()) {
            QStringList off;
            for (const P &p : pairs) {
                const double a = 100 * p.row.at / totT, b = 100 * area(p.c) / totF;
                if (std::abs(a - b) > 5 && std::abs(a - b) > 0.25 * std::max(a, b))
                    off << QStringLiteral("%1 eV table %2 %, fit %3 %").arg(fixed(p.row.be, 1)).arg(fixed(a, 0)).arg(fixed(b, 0));
            }
            if (!off.isEmpty())
                add(out, Finding::Warning, where, QStringLiteral("Shares of the line differ: %1.").arg(off.join("; ")), QStringLiteral("Recalculate the table from the final fit."), QStringLiteral("Shares in the table come from another fit."), QStringLiteral("table"));
        }
    }
    QVector<double> corr;
    for (const Region &r : s.regions) if (std::isfinite(r.correction)) corr << r.correction;
    std::sort(corr.begin(), corr.end());
    if (std::isfinite(t.shift) && !corr.isEmpty()) {
        const double mid = corr.size() % 2 ? corr[corr.size() / 2] : (corr[corr.size() / 2 - 1] + corr[corr.size() / 2]) / 2;   // median
        if (std::abs(t.shift - mid) > (std::all_of(s.regions.cbegin(), s.regions.cend(), [](const Region &r) { return r.between || !std::isfinite(r.correction); }) ? 0.05 : 0.12))
            add(out, Finding::Warning, name + QStringLiteral(" charge correction"),
                QStringLiteral("BE shift: %1 eV in the table, %2 eV in the fit files.")
                    .arg(QString::asprintf("%+.2f", t.shift), QString::asprintf("%+.2f", mid)),
                QStringLiteral("Check which correction the table uses."), QStringLiteral("Binding energies may be off by this difference. Assignments may be wrong."), QStringLiteral("reference"));
    }
}

// of an element's lines (line -> at.%) the one that stands for it: the counted one, one with a factor, the largest
static QString oneLine(const QMap<QString, double> &v, const QMap<QString, QString> &counted) {
    if (v.size() < 2) return v.isEmpty() ? QString() : v.firstKey();
    const QString c = counted.value(v.firstKey().section(' ', 0, 0));
    if (v.contains(c)) return c;
    QString best;
    for (auto it = v.cbegin(); it != v.cend(); ++it) {
        const bool f = rsf().contains(it.key()), g = rsf().contains(best);
        if (best.isEmpty() || (f != g ? f : it.value() > v[best])) best = it.key();
    }
    return best;
}

void speciesChecks(const QString &name, const TableEntry &t, const Sample &s, QVector<Finding> &out) {
    const auto counted = countedLines(s, &t);
    using Sp = LabelRule;   // 0: needed, ratio varies
    static const QVector<Sp> builtIn{
        {"LiF", "\\bLiF\\b|Li-F|F-Li", {{"Li", 1}, {"F", 1}}}, {"CaF2", "CaF2", {{"Ca", 1}, {"F", 2}}},
        {"AlF3", "AlF3", {{"Al", 1}, {"F", 3}}}, {"Li2CO3", "Li2CO3", {{"Li", 2}, {"C", 1}}},
        {"Li3PO4", "Li3PO4|Li-phosphate", {{"Li", 3}, {"P", 1}}},
        {"Cu(OH)2", "Cu\\(OH\\)2", {{"Cu", 1}}}, {"NaHCO3", "NaHCO3", {{"Na", 1}}},
        {"TiO2", "TiO2", {{"Ti", 1}}}, {"Nb2O5", "Nb2O5", {{"Nb", 2}}}, {"WO3", "WO3|W18O49", {{"W", 1}}},
        {"CF2", "CF2", {{"F", 2}, {"C", 1}}}};
    const QVector<Sp> species = builtIn + labelRules();
    QSet<QString> have;
    for (auto it = t.lines.cbegin(); it != t.lines.cend(); ++it) have << it.key().section(' ', 0, 0);
    for (const Region &r : s.regions) if (r.hasFit()) have << r.name.section(' ', 0, 0);
    for (const Sp &sp : species) {
        const QRegularExpression rx(sp.pattern);
        QStringList where;
        for (auto it = t.lines.cbegin(); it != t.lines.cend(); ++it)
            for (const TableRow &row : it.value())
                if (!row.label.isEmpty() && rx.match(row.label).hasMatch()) where << QStringLiteral("%1 %2 eV").arg(it.key()).arg(fixed(row.be, 1));
        if (where.isEmpty()) continue;
        const QString w = QStringLiteral("%1 %2").arg(name, sp.name);
        for (const auto &n : sp.need) {
            if (have.contains(n.first)) continue;
            const bool trace = t.traces.contains(n.first);
            add(out, trace ? Finding::Note : Finding::Warning, w,
                QStringLiteral("%1 named (%2), but %3 %4 signal.").arg(sp.name, where.join(", "), trace ? QStringLiteral("only a trace of") : QStringLiteral("no fitted"), n.first),
                QStringLiteral("Measure %1 or rename the component.").arg(n.first), QStringLiteral("Assignment not supported by the other element."), QStringLiteral("unsupported"));
        }
        QMap<QString, double> amount;
        QMap<QString, QMap<QString, double>> byLine;   // an element labelled in two of its lines is counted from one
        bool mixed = false;
        for (const auto &n : sp.need)
            for (auto it = t.lines.cbegin(); it != t.lines.cend(); ++it)
                if (it.key().section(' ', 0, 0) == n.first)
                    for (const TableRow &row : it.value())
                        if (!row.label.isEmpty() && std::isfinite(row.at) && row.at > 0 && rx.match(row.label).hasMatch()) {
                            byLine[n.first][lineOrb(it.key())] += row.at;
                            mixed |= row.label.contains('/') || row.label.contains(" or ") || row.label.contains(',') || row.label.contains(" and ");
                        }
        for (auto it = byLine.cbegin(); it != byLine.cend(); ++it) amount[it.key()] = it.value()[oneLine(it.value(), counted)];
        bool ratioKnown = true;
        for (const auto &n : sp.need) if (amount.contains(n.first) && n.second == 0) ratioKnown = false;
        if (amount.size() < 2 || !ratioKnown) continue;
        auto want = [&](const QString &e) { for (const auto &n : sp.need) if (n.first == e) return n.second; return 0.0; };
        const QStringList els = amount.keys();
        for (int i = 0; i < els.size(); ++i)
            for (int j = i + 1; j < els.size(); ++j) {
                const double got = amount[els[j]] / amount[els[i]], exp = want(els[j]) / want(els[i]);
                if (got / exp > 0.67 && got / exp < 1.5) continue;
                add(out, Finding::Warning, w,
                    QStringLiteral("%3: %1:%2 is %4, expected %5%6.").arg(els[j], els[i], sp.name)
                        .arg(fixed(got, 2)).arg(fixed(exp, 2)).arg(mixed ? QStringLiteral(". Label names a mixture") : QString()),
                    QStringLiteral("Split the peak or rename it."), QStringLiteral("Amount of %1 too high.").arg(sp.name), QStringLiteral("stoichiometry"));
            }
    }
    // oxides: lattice O (529-531 eV) against the metals assigned to an oxide
    struct Ox { const char *rx, *el; double o; };
    static const QVector<Ox> oxides{{"Nb2O5", "Nb", 2.5}, {"NbO2", "Nb", 2.0}, {"\\bNbO\\b", "Nb", 1.0}, {"WO3", "W", 3.0}, {"W18O49", "W", 49.0 / 18},
                                    {"WO2", "W", 2.0}, {"TiO2", "Ti", 2.0}, {"V2O5", "V", 2.5}, {"VO2", "V", 2.0}, {"MoO3", "Mo", 3.0}};
    QMap<QString, QMap<QString, double>> metals;
    for (auto it = t.lines.cbegin(); it != t.lines.cend(); ++it)
        for (const TableRow &row : it.value()) if (std::isfinite(row.at) && row.at > 0) metals[it.key().section(' ', 0, 0)][lineOrb(it.key())] += row.at;
    double oLat = 0, needO = 0;
    bool unassigned = false;
    for (auto it = t.lines.cbegin(); it != t.lines.cend(); ++it) {
        const QString el = it.key().section(' ', 0, 0);
        for (const TableRow &row : it.value()) {
            if (!std::isfinite(row.at) || row.at <= 0) continue;
            if (it.key().startsWith(QLatin1String("O 1s")) && row.be >= 529 && row.be <= 531) oLat += row.at;
            bool metal = false;
            for (const Ox &o : oxides) metal |= el == QLatin1String(o.el);
            if (!metal || lineOrb(it.key()) != oneLine(metals[el], counted)) continue;
            double f = NAN;
            for (const Ox &o : oxides)
                if (el == QLatin1String(o.el) && !row.label.isEmpty() && QRegularExpression(QLatin1String(o.rx)).match(row.label).hasMatch()) { f = o.o; break; }
            if (std::isnan(f) && QRegularExpression(QStringLiteral("metal|\\(0\\)"), QRegularExpression::CaseInsensitiveOption).match(row.label).hasMatch()) f = 0;
            if (std::isnan(f)) unassigned = true;
            else needO += f * row.at;
        }
    }
    if (!unassigned && oLat > 0 && needO > 0 && !(oLat / needO > 0.67 && oLat / needO < 1.5))
        add(out, Finding::Note, name + QStringLiteral(" oxide O"),
            QStringLiteral("Lattice O (529-531 eV): %1 at.%. The named oxides need about %2 at.% (O/metal %3 of the formula).").arg(fixed(oLat, 1)).arg(fixed(needO, 1)).arg(fixed(oLat / needO, 2)),
            QStringLiteral("Check the oxide name. Look for a missing metal or other O in this window."), QStringLiteral("The named oxide or its amount is probably wrong."), QStringLiteral("oxide"));
}

// Kratos AXIS library scale, F 1s = 1.000, whole doublets for 2p/3d/4f. Sources: C, N, O, F, B, S, P, Cl 2p: Phys. Chem.
// Chem. Phys. 2014, 16, 15278, Table 2 ("Kratos Library"); K, Ca, Ti, V, Mn, Fe, Co, Ni, Cu, Zn 2p, Zr, Nb, Mo, Cd 3d, W, Bi 4f:
// xpsfitting.com/2009/04/relative-sensitivity-factors-rsf.html, Table 1. Li 1s, Na 1s, Al 2p, Si 2p: no confirmed source.
const QMap<QString, double> &publishedRsf() {
    static const QMap<QString, double> t{
        {"C 1s", 0.278}, {"N 1s", 0.477}, {"O 1s", 0.780}, {"F 1s", 1.000}, {"B 1s", 0.159}, {"S 2p", 0.668}, {"P 2p", 0.486},
        {"Cl 2p", 0.891}, {"K 2p", 1.466}, {"Ca 2p", 1.833}, {"Ti 2p", 2.001}, {"V 2p", 2.116}, {"Mn 2p", 2.659}, {"Fe 2p", 2.957},
        {"Co 2p", 3.590}, {"Ni 2p", 4.044}, {"Cu 2p", 5.321}, {"Zn 2p", 5.589}, {"Zr 3d", 2.576}, {"Nb 3d", 2.921}, {"Mo 3d", 3.321},
        {"Cd 3d", 6.623}, {"W 4f", 3.523}, {"Bi 4f", 9.140}};
    return t;
}

const QMap<QString, double> &instrumentRsf() {
    static const QMap<QString, double> t = [] {
        QMap<QString, double> m = publishedRsf();
        m.insert({{"Li 1s", 0.022}, {"Na 1s", 1.685}, {"Al 2p", 0.171}, {"Si 2p", 0.328}, {"P 2p", 0.454}});
        return m;
    }();
    return t;
}

QString &rsfName() {
    static QString n = QStringLiteral("Kratos AXIS");
    return n;
}
QMap<QString, double> &rsf() {
    static QMap<QString, double> t = instrumentRsf();   // as the window starts with
    return t;
}

// Kratos Table 1 (xpsfitting.com/2009/04/relative-sensitivity-factors-rsf.html, the same source as the whole lines above): the
// doublet's first line alone (2p3/2, 3d5/2, 4f7/2), keyed by the whole line
const QMap<QString, double> &publishedFirstRsf() {
    static const QMap<QString, double> t{
        {"S 2p", 0.445}, {"K 2p", 0.977}, {"Ca 2p", 1.222}, {"Ti 2p", 1.334}, {"V 2p", 1.411}, {"Mn 2p", 1.773}, {"Fe 2p", 1.971},
        {"Co 2p", 2.393}, {"Ni 2p", 2.696}, {"Cu 2p", 3.547}, {"Zn 2p", 3.726}, {"Zr 3d", 1.546}, {"Nb 3d", 1.753}, {"Mo 3d", 1.993},
        {"Cd 3d", 3.974}, {"W 4f", 2.013}, {"Bi 4f", 5.223}};
    return t;
}

QString firstKey(const QString &line) {
    static const QRegularExpression re(QStringLiteral("^[A-Z][a-z]? [0-9][pdf]$"));
    if (!re.match(line).hasMatch()) return QString();
    const QChar l = line.back();
    return line + (l == 'p' ? "3/2" : l == 'd' ? "5/2" : "7/2");
}

QString firstLine(const QString &line) { return doubletTable().contains(line) ? firstKey(line) : QString(); }

QString lineName(const QString &name) {
    static const QRegularExpression frac(QStringLiteral("([0-9]) ?/ ?([0-9])"));
    return spaced(name.simplified().replace(frac, QStringLiteral("\\1/\\2")));
}

LinePart linePart(const QString &name) {
    static const QRegularExpression head(QStringLiteral("^([A-Z][a-z]?) ?([0-9][spdf])(.*)$"), QRegularExpression::DotMatchesEverythingOption),
        frac(QStringLiteral("^([0-9]+/[0-9]+)")), frac0(QStringLiteral("([0-9]) ?/ ?([0-9])"));
    LinePart out;
    const QString n = name.simplified().replace(frac0, QStringLiteral("\\1/\\2"));   // tabs and repeated spaces are one; "Cu 2p 3 / 2" -> "Cu 2p 3/2"
    const auto m = head.match(n);
    if (!m.hasMatch() || !periodicTable().contains(m.captured(1))) return out;
    QString rest = m.captured(3);
    if (!rest.isEmpty() && !rest[0].isSpace() && !(rest[0] >= QLatin1Char('0') && rest[0] <= QLatin1Char('9'))) return out;   // "Cu 2pA", "K 2p３/２": not a line (ASCII digits only)
    const QString el = m.captured(1), orb = m.captured(2);
    out.line = el + QLatin1Char(' ') + orb;
    if (rest.startsWith(QLatin1Char(' '))) rest = rest.mid(1);
    const auto j = frac.match(rest);
    if (!j.hasMatch()) { out.part = LinePart::Whole; return out; }   // "C 1s C-C/C-O", "C 1s 1": a label
    const QString got = j.captured(1), after = rest.mid(got.size());
    const QChar o = orb.back();
    if (o == 's') { if (got == QLatin1String("1/2")) out.part = LinePart::Whole; return out; }   // "C 1s1/2" is C 1s
    const QString first = o == 'p' ? "3/2" : o == 'd' ? "5/2" : "7/2", second = o == 'p' ? "1/2" : o == 'd' ? "3/2" : "5/2";
    if (got != first && got != second) return out;   // "Cu 2p 3/20"
    // the partner's fraction named after it: both lines in one ("3/2 + 1/2", "3/2&1/2", "2p3/2/2p1/2", "3/2 + Cu 2p 1/2", "3/2-1/2", "3/2 and 1/2")
    const QRegularExpression partner(QStringLiteral("^ ?(?:[-+&/,]|and)? ?(?:%1 ?)?(?:%2 ?)?%3(?![0-9])").arg(el, orb, QRegularExpression::escape(got == first ? second : first)));
    out.part = partner.match(after).hasMatch() ? LinePart::Both : got == first ? LinePart::First : LinePart::Second;
    return out;
}

QString regionLine(const QString &region) {
    const QString b = base(region);
    const LinePart p = linePart(b);
    static const QRegularExpression sHalf(QStringLiteral("^[A-Z][a-z]? ?[0-9]s ?1 ?/ ?2$"));   // "C 1s 1/2", "C 1s1/2": C 1s (as 0.3.5)
    const bool half = p.part == LinePart::Whole && sHalf.match(b.simplified()).hasMatch();
    return half || p.part == LinePart::First || p.part == LinePart::Second || p.part == LinePart::Both ? p.line : b;
}

bool namedFirst(const QString &comp, const QString &line) {
    const LinePart p = linePart(comp);
    return p.part == LinePart::First && p.line == line;
}

bool hasFactor(const QString &line) { return rsf().contains(line) || (!firstKey(line).isEmpty() && rsf().contains(firstKey(line))); }

QSet<QString> aloneLines(const Sample &s, const QMap<QString, double> &table) {
    QMap<QString, bool> ok;   // line -> every component of it is a first line whose partner lies beyond the scan
    const OwnScans own(s);
    for (const Region &r : s.regions) {
        if (r.name != base(r.name) || r.be.isEmpty()) continue;
        const double top = *std::max_element(r.be.cbegin(), r.be.cend());
        for (const Component &c : r.components()) {
            const QString line = orbitalOf(c.name, r.name);
            if (own.elsewhere(r, c)) continue;
            bool one = false;
            if (doubletTable().contains(line)) one = namedFirst(c.name, line) && top < c.centre + doubletAt(line, c.centre).split;
            else if (!firstKey(line).isEmpty() && table.contains(firstKey(line))) one = namedFirst(c.name, line);   // splitting unknown: named so, no partner named
            else continue;
            ok[line] = ok.value(line, true) && one;
        }
    }
    QSet<QString> out;
    for (auto it = ok.cbegin(); it != ok.cend(); ++it) if (it.value()) out << it.key();
    return out;
}

double firstShare(const QString &line) {
    if (publishedFirstRsf().contains(line)) return publishedFirstRsf()[line] / publishedRsf()[line];
    if (doubletTable().contains(line)) return 1 / (1 + doubletTable()[line].ratio);
    if (firstKey(line).isEmpty()) return NAN;
    const QChar o = line.back();   // a line the splitting table lacks: the statistical share
    return o == 'p' ? 2.0 / 3 : o == 'd' ? 3.0 / 5 : 4.0 / 7;
}

double firstFactor(const QString &line, const QMap<QString, double> &table) {
    if (const QString f = firstKey(line); !f.isEmpty() && table.contains(f)) return table[f];   // the user's own
    if (!table.contains(line) || firstLine(line).isEmpty()) return NAN;
    return table[line] * firstShare(line);
}

QMap<QString, double> wholeRsf() {
    QMap<QString, double> t = rsf();
    for (auto it = instrumentRsf().cbegin(); it != instrumentRsf().cend(); ++it) if (!t.contains(it.key())) t[it.key()] = it.value();
    return t;
}

double completion(const QString &line, const QMap<QString, double> &table) {
    const double f = firstFactor(line, table);
    return table.value(line) > 0 && f > 0 ? table[line] / f : 1 / firstShare(line);
}

QMap<QString, double> sampleFactors(const Sample &s, const QMap<QString, double> &table) {
    QMap<QString, double> out;
    for (auto it = table.cbegin(); it != table.cend(); ++it) if (const LinePart p = linePart(it.key()); p.part == LinePart::Whole && p.line == it.key()) out[it.key()] = it.value();
    for (const QString &l : aloneLines(s, table))   // a user's "I 3d5/2" counts the line measured alone even without a whole "I 3d" entry
        if (const double f = firstFactor(l, table); f > 0) out[l] = f;
    return out;
}

QString factorNote(const QString &line, const QMap<QString, double> &factors, const QSet<QString> &alone) {
    if (!alone.contains(line) || !factors.contains(line)) return QString();
    return QStringLiteral("Only %1 measured, counted with its own factor %2.").arg(firstKey(line), fixed(factors[line], 3));
}

// the rows of a CSV text as Python's csv.reader reads them: a double quote at the start of a field opens a quoted field, which may hold
// commas and line ends ("" is a quote in it); a quote elsewhere is a character
static QVector<QStringList> csvRows(const QString &text) {
    QVector<QStringList> rows;
    QStringList row;
    QString field;
    enum { Start, Plain, Quoted, AfterQuote } st = Start;
    auto endRow = [&] { row << field, rows << row, row.clear(), field.clear(), st = Start; };
    for (int i = 0; i < text.size(); ++i) {
        const QChar c = text[i];
        const bool eol = c == QLatin1Char('\n') || c == QLatin1Char('\r');
        if (st == Quoted) {
            if (c == QLatin1Char('"')) st = AfterQuote;
            else field += c;
            continue;
        }
        if (st == AfterQuote && c == QLatin1Char('"')) { field += c, st = Quoted; continue; }
        if (st == Start && c == QLatin1Char('"')) { st = Quoted; continue; }
        if (c == QLatin1Char(',')) { row << field, field.clear(), st = Start; continue; }
        if (eol) {
            if (c == QLatin1Char('\r') && i + 1 < text.size() && text[i + 1] == QLatin1Char('\n')) ++i;
            endRow();
            continue;
        }
        field += c, st = Plain;
    }
    if (st != Start || !field.isEmpty() || !row.isEmpty()) endRow();
    return rows;
}

bool readRsf(const QString &path, QMap<QString, double> *out, QString *error) {
    QFile f(path);
    if (!f.open(QIODevice::ReadOnly)) {
        if (error) *error = f.errorString();
        return false;
    }
    QMap<QString, double> m;
    for (const QStringList &p : csvRows(QString::fromUtf8(f.readAll()))) {
        bool ok = false;
        const double v = p.value(1).toDouble(&ok);
        if (p.size() < 2 || !ok || !std::isfinite(v) || !(v > 0)) continue;
        // "Cu 2p3/2": the first line's own factor, for it measured alone; the whole line's stays. Both lines in one ("Cu 2p 3/2 + 1/2") are
        // the whole line; a second line alone is no line's factor
        const LinePart l = linePart(p[0]);
        if (l.part == LinePart::Whole || l.part == LinePart::Both) m[l.line] = v;
        else if (l.part == LinePart::First) m[firstKey(l.line)] = v;
    }
    if (m.isEmpty()) {
        if (error) *error = QStringLiteral("no line,rsf rows");
        return false;
    }
    *out = m;
    return true;
}

bool loadRsf(const QString &path, QString *error) {
    QMap<QString, double> m;
    if (!readRsf(path, &m, error)) return false;
    for (auto it = m.cbegin(); it != m.cend(); ++it) rsf()[it.key()] = it.value();
    return true;
}

OwnScans::OwnScans(const Sample &s) {
    for (const Region &r : s.regions) {
        if (r.name != base(r.name)) continue;
        Range &o = own[r.name];
        for (int i : r.fitted()) o.lo = std::min(o.lo, r.be[i]), o.hi = std::max(o.hi, r.be[i]);
        for (const Component &c : r.components()) o.found |= orbitalOf(c.name, r.name) == r.name && c.area > 0;
    }
}
bool OwnScans::elsewhere(const Region &r, const Component &c) const {
    const QString line = orbitalOf(c.name, r.name);
    const Range o = own.value(line);
    return line != r.name && o.found && c.centre >= o.lo && c.centre <= o.hi;
}

QMap<QString, double> lineAreas(const Sample &s, bool transmission) {
    QMap<QString, double> out;
    const OwnScans own(s);
    for (const Region &r : s.regions) {
        if (r.name != base(r.name)) continue;
        for (const Component &c : r.components())
            if (!own.elsewhere(r, c)) out[orbitalOf(c.name, r.name)] += transmission ? c.areaT : c.area;
    }
    return out;
}

QMap<QString, double> tableAt(const TableEntry &t) {
    QMap<QString, double> out;
    for (auto it = t.lines.cbegin(); it != t.lines.cend(); ++it)
        for (const TableRow &r : it.value())
            if (std::isfinite(r.at)) out[lineOrb(it.key())] += r.at;
    return out;
}
bool isCounted(const QMap<QString, QString> &counted, const QString &line) {
    const auto it = counted.constFind(line.section(QLatin1Char(' '), 0, 0));
    return it == counted.cend() || *it == line;
}

QMap<QString, double> quantify(const QMap<QString, double> &areas, const QMap<QString, double> &factors, const QMap<QString, QString> &counted) {
    QMap<QString, double> x;
    double tot = 0;
    for (auto it = areas.cbegin(); it != areas.cend(); ++it)
        if (factors.contains(it.key()) && it.value() > 0) {
            x[it.key()] = it.value() / factors[it.key()];
            if (isCounted(counted, it.key())) tot += x[it.key()];
        }
    for (double &v : x) v = tot > 0 ? 100 * v / tot : 0;
    return x;
}

QString reportText(const QVector<Sample> &samples, const QVector<Finding> &across, bool acrossToo) {
    QString o;
    const char *lv[] = {"Stop", "Warning", "Note"};
    auto one = [&](const QString &title, const QVector<Finding> &fs) {
        o += QStringLiteral("\n%1\nAll findings\n").arg(title);   // the verdicts are the two answers
        for (const auto &f : fs)
            {
                o += QStringLiteral("  %1 %2: %3\n").arg(QLatin1String(lv[f.level]), -7).arg(f.where, QString(f.what).replace(QLatin1Char('\n'), QStringLiteral("\n          ")));
                if (!f.means.isEmpty()) o += QStringLiteral("          %1: %2\n").arg(meansLabel(f), f.means);
                o += QStringLiteral("          What to do: %1\n").arg(f.todo);
            }
    };
    for (const auto &s : samples) one(s.name, s.findings);
    if (samples.size() > 1 || acrossToo) one(QStringLiteral("Across files"), across);
    return o;
}

// does the fit hold both peaks of this line's doublet?
static bool wholeDoublet(const Sample &s, const QString &line) {
    for (const Region &r : s.regions)
        if (!doubletPairs(r.components(), base(r.name)).value(line).pairs.isEmpty()) return true;
    return false;
}

void compareQuant(const QString &name, const TableEntry &t, const Sample &s, QVector<Finding> &out, double tol) {
    const QMap<QString, double> have = tableAt(t);
    QMap<QString, double> areas;
    const auto all = lineAreas(s);
    for (auto it = all.cbegin(); it != all.cend(); ++it) if (have.contains(it.key())) areas[it.key()] = it.value();
    const auto counted = countedLines(s, &t);
    const QSet<QString> alone = aloneLines(s);
    const QMap<QString, double> factors = sampleFactors(s), calc = quantify(areas, factors, counted);
    QStringList common;
    for (auto it = calc.cbegin(); it != calc.cend(); ++it) if (have.value(it.key()) > 0) common << it.key();
    if (common.size() < 2) return;
    double tt = 0, tc = 0;
    for (const QString &l : common)   // an element with two lines in the table is in both sums once
        if (isCounted(counted, l) || !common.contains(counted[l.section(QLatin1Char(' '), 0, 0)])) tt += have[l], tc += calc[l];
    QStringList bad, missing;
    for (const QString &l : common) {   // a doublet quantified with the main peak's factor for the whole doublet comes out
        const double a = 100 * have[l] / tt, b = 100 * calc[l] / tc;   // too high by total/main (2p 3/2, 3d 5/3, 4f 7/4)
        const double main = l.endsWith(QLatin1String("p")) ? 2.0 / 3 : l.endsWith(QLatin1String("d")) ? 3.0 / 5 : l.endsWith(QLatin1String("f")) ? 4.0 / 7 : 1;
        // against the other lines, singlets if there are any: at.% itself is renormalised by the error
        QVector<double> ref, any;
        for (const QString &o : common) if (o != l && calc[o] > 0) any << have[o] / calc[o], o.endsWith(QLatin1Char('s')) ? void(ref << any.last()) : void();
        if (ref.isEmpty()) ref = any;
        std::sort(ref.begin(), ref.end());
        const double med = ref.isEmpty() ? NAN : (ref[(ref.size() - 1) / 2] + ref[ref.size() / 2]) / 2;
        const double rel = calc[l] > 0 && med > 0 ? have[l] / calc[l] / med : 0;
        // a first line measured alone is already counted with its own factor here: a table differing from that is compared as any other
        const bool near = main < 1 && std::abs(rel * main - 1) < 0.08 && !alone.contains(l);
        if (near && !wholeDoublet(s, l)) continue;   // only the main peak was fitted, and the table used its factor: right
        if (near && std::abs(a - b) > 0.5) {
            add(out, Finding::Warning, name + QStringLiteral(" quantification"),
                QStringLiteral("%1: table has %2× the amount from the fit areas (table %3 %, areas %4 %). Factor of the main peak alone (%5) probably used for the whole doublet.").arg(l, fixed(rel, 2), fixed(a, 1), fixed(b, 1),
                                                                     l.section(QLatin1Char(' '), -1) + (l.endsWith(QLatin1String("p")) ? QStringLiteral("3/2") : l.endsWith(QLatin1String("d")) ? QStringLiteral("5/2") : QStringLiteral("7/2"))),
                QStringLiteral("Use the whole line's factor with the whole doublet's area."),
                QStringLiteral("This element is probably %1× too high. Every ratio with it is off by as much.").arg(fixed(1 / main, 2)),
                QStringLiteral("quant"));
            continue;
        }
        if (std::abs(a - b) > 0.5 && std::abs(a - b) > tol * std::max(a, b)) bad << QStringLiteral("%1 table %2 %%4, areas/RSF %3 %").arg(l, fixed(have[l], 1), fixed(b, 1), fixed(a, 1) == fixed(have[l], 1) ? QString() : QStringLiteral(" (%1 % scaled to 100)").arg(fixed(a, 1)));
    }
    for (auto it = areas.cbegin(); it != areas.cend(); ++it) if (!factors.contains(it.key())) missing << it.key();
    double sum = 0;   // of the user's table, an element with two lines once
    for (auto it = have.cbegin(); it != have.cend(); ++it)
        if (const QString other = counted.value(it.key().section(QLatin1Char(' '), 0, 0)); other.isEmpty() || other == it.key() || !have.contains(other)) sum += it.value();
    if (!bad.isEmpty())
        add(out, Finding::Warning, name + QStringLiteral(" quantification"),
            QStringLiteral("At.% differs from fit areas / sensitivity factors by more than %1 %: %2.%3").arg(fixed(100 * tol, 0)).arg(bad.join("; "),
                missing.isEmpty() ? QString() : QStringLiteral(" No factor for %1: left out.").arg(missing.join(", "))) + (sum < 99 || sum > 101 ? QStringLiteral(" Your table adds up to %1 %. Check it.").arg(fixed(sum, 0)) : QString()),
            QStringLiteral("Recalculate from the final fit. Check factors and transmission correction."), QStringLiteral("At.% may be wrong by this difference."), QStringLiteral("quant"));
}

TableEntry tableFromAreas(const Sample &s) {
    TableEntry t;
    const QMap<QString, double> areas = lineAreas(s), at = quantify(areas, sampleFactors(s), countedLines(s));
    const OwnScans own(s);
    for (const Region &r : s.regions) {
        if (r.name != base(r.name)) continue;
        const auto cs = r.components();
        // a doublet is one species: the partner's area goes to the main peak, as in a table, and has no row of its own
        QMap<int, int> mate;
        QSet<int> partner;
        for (const auto &p : doubletPairs(cs, r.name))
            for (const auto &pr : p.pairs) if (own.elsewhere(r, cs[pr.first]) == own.elsewhere(r, cs[pr.second])) mate[pr.first] = pr.second, partner << pr.second;   // else one of the two is counted in its own scan
        for (int i = 0; i < cs.size(); ++i) {
            if (partner.contains(i) || own.elsewhere(r, cs[i])) continue;
            const Component &c = cs[i];
            const QString orb = orbitalOf(c.name, r.name);
            const double tot = areas.value(orb);   // the whole sample's area of this line (it may span regions)
            const double a = c.areaT + (mate.contains(i) ? cs[mate[i]].areaT : 0);
            QString label = tag(c.name, orb);
            if (label.isEmpty() && mate.contains(i)) label = tag(cs[mate[i]].name, orb);   // the species may be named on either peak
            if (at.contains(orb) && tot > 0) t.lines[orb].append(TableRow{c.centre, at[orb] * a / tot, label});
        }
    }
    return t;
}

QVector<RsfEstimate> estimateRsf(const QVector<QPair<Sample, TableEntry>> &data, const QString &ref, QMap<QString, double> *used) {
    QMap<QString, QVector<double>> est;
    for (const auto &d : data) {
        const QMap<QString, double> have = tableAt(d.second), areas = lineAreas(d.first);
        const QSet<QString> alone = aloneLines(d.first, publishedRsf()), named = alone + aloneLines(d.first, rsf());   // named: the key of each estimate, "Au 4f7/2" for a line the user's file counts so
        // the published scale, whatever factors are in use; a line measured as its first line alone on that line's own factor
        const QMap<QString, double> published = sampleFactors(d.first, publishedRsf());
        QMap<QString, double> raw;
        for (auto it = have.cbegin(); it != have.cend(); ++it)
            if (areas.value(it.key()) > 0 && it.value() > 0) raw[it.key()] = areas[it.key()] / it.value();
        const QString r0 = raw.contains(ref) ? ref : raw.contains(QStringLiteral("C 1s")) ? QStringLiteral("C 1s") : QString();
        if (r0.isEmpty() || !published.contains(r0)) continue;
        if (used) (*used)[alone.contains(r0) ? firstKey(r0) : r0] = published[r0];
        for (auto it = raw.cbegin(); it != raw.cend(); ++it) est[named.contains(it.key()) ? firstKey(it.key()) : it.key()] << it.value() / raw[r0] * published[r0];   // "Cu 2p3/2": its own factor
    }
    QVector<RsfEstimate> rows;
    for (auto it = est.cbegin(); it != est.cend(); ++it) {
        const auto &v = it.value();
        double m = 0, ss = 0;
        for (double x : v) m += x;
        m /= v.size();
        for (double x : v) ss += (x - m) * (x - m);
        const QString line = it.key().contains(QLatin1Char('/')) ? it.key().left(it.key().indexOf(QLatin1Char('/')) - 1) : it.key();   // "Cu 2p3/2" -> "Cu 2p"
        const double published = line == it.key() ? publishedRsf().value(line, NAN) : publishedFirstRsf().value(line, NAN);
        rows << RsfEstimate{it.key(), m, v.size() > 1 ? std::sqrt(ss / (v.size() - 1)) : 0.0, int(v.size()), published};
    }
    return rows;
}

QString rsfCsv(const QVector<RsfEstimate> &rows) {
    QString t = QStringLiteral("line,rsf,sd,n,published\n");
    for (const auto &r : rows)
        t += r.line + QLatin1Char(',') + QString::number(r.mean, 'g', 4) + QLatin1Char(',') + QString::number(r.sd, 'g', 3) + QLatin1Char(',') + QString::number(r.n) + QLatin1Char(',') +
             (std::isfinite(r.published) ? QString::number(r.published) : QString()) + QLatin1Char('\n');
    return t;
}
bool saveRsf(const QString &path, const QVector<RsfEstimate> &rows) {
    QSaveFile f(path);   // an existing file is replaced only when the new one is complete
    if (!f.open(QIODevice::WriteOnly | QIODevice::Text)) return false;
    QTextStream o(&f);
    o << rsfCsv(rows);
    o.flush();
    return o.status() == QTextStream::Ok && f.commit();
}

QVector<TableMatch> applyTables(QVector<Sample> &samples, const QStringList &paths) {
    struct T { QString dir, name; TableEntry e; };
    QVector<T> tables;
    for (const QString &p : paths) {
        if (!p.endsWith(QLatin1String(".xlsx"), Qt::CaseInsensitive)) continue;
        const auto m = loadSummary(p);
        for (auto it = m.cbegin(); it != m.cend(); ++it) tables << T{QFileInfo(p).absolutePath(), it.key(), it.value()};
    }
    QVector<TableMatch> out(samples.size());
    for (int k = 0; k < samples.size(); ++k) {
        Sample &s = samples[k];
        const QString here = s.regions.isEmpty() ? QString() : QFileInfo(s.regions.first().path).absolutePath();
        const T *best = nullptr;
        int bestNear = -1;   // length of the table's folder when it contains the sample's folder (closest wins)
        for (const T &t : tables) {
            if (!tableMatches(t.name, s.name)) continue;
            const int near = here == t.dir || here.startsWith(t.dir + QLatin1Char('/')) ? int(t.dir.size()) : -1;
            if (!best || near > bestNear || (near == bestNear && norm(t.name).size() > norm(best->name).size())) best = &t, bestNear = near;
        }
        if (best) {
            out[k] = TableMatch{best->name, best->e, true};
            compareSummary(best->name, best->e, s, s.findings);
            speciesChecks(best->name, best->e, s, s.findings);
            compareQuant(best->name, best->e, s, s.findings);
        } else speciesChecks(QStringLiteral("fit areas"), tableFromAreas(s), s, s.findings);
        std::stable_sort(s.findings.begin(), s.findings.end(), [](const Finding &a, const Finding &b) { return a.level < b.level; });
    }
    return out;
}

}  // namespace xps
