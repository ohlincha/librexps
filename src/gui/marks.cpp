#include "gui/marks.h"
#include "app/theme.h"

#include <QRegularExpression>
#include <QSet>
#include <algorithm>

namespace marks {
namespace {
QString f1(double v) { return xps::fixed(v, 1); }
QString plain(const QString &t) { return t.endsWith(QLatin1Char('.')) ? t.left(t.size() - 1) : t; }
// the value and energy of the highest point of component k (background included)
QPointF top(const xps::Region &r, int k) {
    const xps::Component c = r.component(k);
    QPointF best(c.centre, NAN);
    const auto &y = r.comps[k].second;
    double d = 1e9;
    for (int i = 0; i < r.be.size() && i < y.size(); ++i)
        if (std::isfinite(y[i]) && std::abs(r.be[i] - c.centre) < d) d = std::abs(r.be[i] - c.centre), best = QPointF(r.be[i], y[i]);
    return best;
}
double nearEv(const QString &text) {   // "... near 77.0 eV."
    static const QRegularExpression rx(QStringLiteral("near (-?[\\d.]+) eV"));
    const auto m = rx.match(text);
    return m.hasMatch() ? m.captured(1).toDouble() : NAN;
}
const xps::TotalRow *total(const Assessment &a, const QString &line) {
    for (const auto &t : a.totals) if (t.line == line) return &t;
    return nullptr;
}
const xps::Mark *lineMark(const Assessment &a, const QString &region) {
    for (const auto &m : a.marks) if (m.place == QLatin1String("line") && m.line == region) return &m;
    return nullptr;
}
}  // namespace

QColor colour(Level l) {
    const bool light = Theme::current().name == QLatin1String("light");
    return l == Level::No ? QColor(light ? "#C0271F" : "#FF6B61") : l == Level::Check ? QColor(light ? "#8F5600" : "#F2A33A")
           : l == Level::Ok ? QColor(light ? "#1F7A50" : "#4CC38A") : Theme::current().muted;
}

QString word(Level l) {
    return l == Level::No ? QStringLiteral("Do not use") : l == Level::Check ? QStringLiteral("Check") : l == Level::Change ? QStringLiteral("Will change") : QString();
}

QString anchor(const QString &line, const QString &component) { return component.isEmpty() ? line : line + QLatin1Char('|') + component; }

Level lineLevel(const Assessment &a, const QString &region) {
    Level w = Level::Ok;
    for (const auto &m : a.marks) {
        const bool here = m.place == QLatin1String("total") ? m.line == xps::base(region) : m.place != QLatin1String("survey") && m.line == region;
        if (here && m.level != Level::Change) w = std::max(w, m.level);
    }
    return w;
}

const xps::Mark *component(const Assessment &a, const QString &region, const QString &name) {
    const xps::Mark *w = nullptr;
    for (const auto &m : a.marks)
        if (m.place == QLatin1String("component") && m.line == region && m.component == name && (!w || m.level > w->level)) w = &m;
    return w;
}

QString lineText(const Assessment &a, const QString &region) {
    const xps::Mark *m = lineMark(a, region);
    if (!m) return QString();
    for (const auto &c : a.marks)   // the same cause on its peaks already
        if (c.place == QLatin1String("component") && c.line == region && c.topic == m->topic) return QString();
    return m->text;
}

QVector<Plot::Note> notes(const Assessment &a, const xps::Region &r) {
    using N = Plot::Note;
    QVector<N> out;
    QStringList names;
    for (const auto &c : r.comps) names << c.first;
    double lo = 1e9, hi = 0;
    QPointF first;
    QColor red;
    for (const auto &m : a.marks) {
        if (m.line != r.name) continue;
        if (m.place == QLatin1String("band")) {   // "Fe 3p falls here: about 20–90 % of the signal."
            const QString t = m.text.section(QStringLiteral(": "), 0, 0), rest = plain(m.text.section(QStringLiteral(": "), 1));
            out << N{N::Band, QPointF(m.from, 0), QPointF(m.to, 0), colour(m.level), t, rest, anchor(m.line)};
        } else if (m.place == QLatin1String("component") && !m.partner.isEmpty()) {
            const auto to = names.indexOf(m.component), from = names.indexOf(m.partner);
            if (to < 0 || from < 0) continue;
            out << N{N::Arrow, top(r, int(from)), top(r, int(to)), colour(m.level), QString(), QStringLiteral("%1 eV").arg(f1(m.distance)), anchor(m.line, m.component)};
            if (hi == 0) first = top(r, int(to)), red = colour(m.level);
            lo = std::min(lo, m.distance), hi = std::max(hi, m.distance);
        }
    }
    if (hi > 0)
        out << N{N::Label, first, {}, red, QStringLiteral("Copies from charging?"),
                 lo == hi ? QStringLiteral("%1 eV higher").arg(f1(hi)) : QStringLiteral("each %1–%2 eV higher").arg(f1(lo), f1(hi)), anchor(r.name)};
    if (const xps::Mark *m = lineMark(a, r.name)) {   // signal the fit leaves out: point at it
        const double be = nearEv(m->text);
        if (std::isfinite(be)) out << N{N::Point, QPointF(be, 0), {}, colour(lineLevel(a, r.name)), m->text.section(QStringLiteral(", near "), 0, 0), QStringLiteral("near %1 eV").arg(f1(be)), anchor(r.name)};
    }
    return out;
}

QVector<Plot::Note> surveyNotes(const Assessment &a, const xps::Sample &s) {
    QVector<Plot::Note> out;
    double top = 0, lo = 1e9, hi = -1e9;
    for (const auto &q : s.survey) top = std::max(top, q.second), lo = std::min(lo, q.first), hi = std::max(hi, q.first);
    for (const auto &m : a.marks) {
        if (m.place != QLatin1String("survey") || !std::isfinite(m.from)) continue;
        QPointF best(NAN, -1);   // the highest point where the line should be
        for (const auto &q : s.survey) if (q.first >= m.from && q.first <= m.to && q.second > best.y()) best = QPointF(q.first, q.second);
        if (std::isfinite(best.x())) out << Plot::Note{Plot::Note::Point, best, {}, colour(m.level), m.line, QStringLiteral("not measured"), anchor(m.line)};
    }
    return out;
}

QString shortChecked(const Assessment &a) {
    const QString done = plain(a.checked.section(QStringLiteral(" Not checked: "), 0, 0));
    QStringList rest = plain(a.checked.section(QStringLiteral(" Not checked: "), 1)).split(QStringLiteral("; "), Qt::SkipEmptyParts);
    rest.removeIf([](const QString &q) { return q.startsWith(QLatin1String("the exact noise")); });   // in Details
    return QStringLiteral("Checked: %1.").arg(done.section(QStringLiteral(": "), 1, 1)) + (rest.isEmpty() ? QString() : QStringLiteral(" Not checked: %1.").arg(rest.join(QStringLiteral("; "))));
}

// ---- the Details page: numbered sections, each one line of explanation and one table; shown as HTML and as text ----
namespace {
struct Cell { QString text; Level level = Level::Ok; bool right = false, grey = false; QStringList anchors; QString topic; };
struct Part { QString title, intro, topic, link, foot; QVector<Cell> heads; QVector<QVector<Cell>> rows; };
using Row = QVector<Cell>;
Cell c(const QString &t, Level l = Level::Ok) { Cell q; q.text = t, q.level = l; return q; }
Cell num(const QString &t, Level l = Level::Ok) { Cell q = c(t, l); q.right = true; return q; }
Cell greyed(Cell q) { q.grey = true; return q; }
Cell about(const QString &t, const QString &topic, Level l = Level::Ok) { Cell q = c(t, l); q.topic = topic; return q; }
QString own(const QString &name, const QString &line) {   // "Li 1s A" -> "A"
    const QString n = name.startsWith(line) ? name.mid(line.size()).trimmed() : name;
    return n.isEmpty() ? QStringLiteral("–") : n;
}
QString upper(const QString &t) { return t.left(1).toUpper() + t.mid(1); }

QVector<Part> parts(const Assessment &a, const xps::Sample &s) {
    QVector<Part> out;
    QStringList lines;   // in the order of the tabs, then what was only seen in the survey or in the table
    for (const auto &r : s.regions) if (!lines.contains(r.name)) lines << r.name;
    for (const auto &t : a.totals) if (!lines.contains(t.line)) lines << t.line;
    for (const auto &m : a.marks) if (!m.line.isEmpty() && !lines.contains(m.line)) lines << m.line;
    auto linesOf = [&](const xps::Finding &f) {
        QStringList v;
        for (const QString &w : f.where.split(QStringLiteral(", ")))
            for (const QString &l : lines) if ((w == l || w.endsWith(QLatin1Char(' ') + l) || w.startsWith(l + QLatin1Char(' '))) && !v.contains(l)) v << l;
        return v;
    };
    QSet<QString> placed;   // each anchor once, at the first row that speaks about it
    auto at = [&](Cell q, const QString &line, const QStringList &comps = {}) {
        for (const QString &n : QStringList{QString()} + comps) {
            const QString k = anchor(line, n);
            if (!placed.contains(k)) placed << k, q.anchors << k;
        }
        return q;
    };
    auto marksOf = [&](const char *place, const QString &line) {
        QVector<xps::Mark> v;
        for (const auto &m : a.marks) if (m.place == QLatin1String(place) && m.line == line) v << m;
        return v;
    };
    QVector<bool> told(s.findings.size(), false);   // what no table holds comes at the end: nothing is left out silently

    // lines of one element under another's
    Part o;
    o.heads = {c("Line"), num("at.% as fitted"), c("Overlapping line"), c("Share of the signal"), c("To settle it")};
    QStringList places;
    for (const QString &l : lines)
        for (const auto &m : marksOf("band", l)) {
            const auto *t = total(a, l);
            QStringList comps;
            for (const auto &k : marksOf("component", l)) if (k.topic == QLatin1String("overlap") && k.element == m.element) comps << k.component;
            o.rows << Row{at(c(l), l, comps), num(t && std::isfinite(t->at) ? f1(t->at) : QStringLiteral("–")), c(QStringLiteral("%1, %2–%3 eV").arg(m.other).arg(m.from).arg(m.to)),
                          c(m.share.isEmpty() ? QStringLiteral("unknown") : upper(m.share), m.level), c(m.todo)};
            places << QStringLiteral("%1 lies in the same place as %2. %3").arg(m.other, l, m.basis);
            o.title = o.rows.size() == 1 ? QStringLiteral("%1 under %2").arg(m.element, l) : QStringLiteral("Overlapping lines");
            for (int k = 0; k < s.findings.size(); ++k)
                if (s.findings[k].topic == QLatin1String("overlap") && s.findings[k].where == l && s.findings[k].what.contains(m.other)) told[k] = true;
        }
    o.intro = places.join(QLatin1Char(' ')), o.topic = QStringLiteral("overlap"), o.link = QStringLiteral("How?");
    if (!o.rows.isEmpty()) out << o;

    // copies made by charging
    Part p;
    p.title = QStringLiteral("Peaks that may be copies made by charging");
    p.topic = QStringLiteral("charging"), p.link = QStringLiteral("What is this?");
    p.heads = {c("Line"), num("Peak (eV)"), c("Named"), num("May be a copy of (eV)"), c("Named"), num("Distance (eV)")};
    int hit = 0;
    for (const auto &r : s.regions) {
        const auto comps = r.components();
        auto centre = [&](const QString &n) { for (const auto &q : comps) if (q.name == n) return f1(q.centre); return QStringLiteral("–"); };
        bool head = true;
        for (const auto &m : marksOf("component", r.name)) {
            if (m.partner.isEmpty()) continue;
            p.rows << Row{at(c(head ? r.name : QString()), r.name, {m.component}), num(centre(m.component)), c(own(m.component, r.name)), num(centre(m.partner)), c(own(m.partner, r.name)), num(f1(m.distance))};
            hit += head, head = false;
        }
    }
    static const QRegularExpression gap(QStringLiteral("[Rr]ungs about ([\\d.]+) eV"));
    for (int k = 0; k < s.findings.size(); ++k) {
        const auto &f = s.findings[k];
        if (f.topic != QLatin1String("charging")) continue;
        if (f.what.startsWith(QLatin1String("Possible laddering"))) told[k] = true;   // a.notes has its sentence
        if (f.level != xps::Finding::Stop || p.rows.isEmpty()) continue;
        told[k] = true;
        p.intro = QStringLiteral("In %1 lines, peaks repeat about %2 eV higher (laddering). Change the neutraliser setting. Copies move, real peaks keep their distance.").arg(hit).arg(gap.match(f.what).captured(1));
    }
    const int copies = p.rows.isEmpty() ? 0 : int(out.size()) + 1;
    if (copies) out << p;

    // compounds
    Part q;
    q.title = QStringLiteral("Compounds the numbers do not support"), q.topic = QStringLiteral("stoichiometry"), q.link = QStringLiteral("More");
    q.intro = QStringLiteral("Amounts do not follow the formula.");
    q.heads = {c("Named"), c("Should be"), c("Found"), c("So")};
    static const QRegularExpression ratio(QStringLiteral("^(.+?): ([A-Z][a-z]?):([A-Z][a-z]?) is ([\\d.]+), expected ([\\d.]+)\\.( Label names a mixture)?")),
        missing(QStringLiteral("^(.+?) named \\((.*)\\), but (no fitted|only a trace of) (\\S+) signal")),
        oxide(QStringLiteral("^Lattice O .*: ([\\d.]+) at\\.%\\. .* about ([\\d.]+) at\\.%"));
    for (int k = 0; k < s.findings.size(); ++k) {
        const auto &f = s.findings[k];
        const bool link = f.topic == QLatin1String("species");
        if (link && f.level == xps::Finding::Note) { told[k] = true; continue; }   // what agrees is in the Species mode
        if (!link && f.topic != QLatin1String("stoichiometry") && f.topic != QLatin1String("unsupported") && f.topic != QLatin1String("oxide")) continue;
        told[k] = true;
        if (const auto m = ratio.match(f.what); m.hasMatch()) {
            const double got = m.captured(4).toDouble(), want = m.captured(5).toDouble(), over = got > want ? got / want : got > 0 ? want / got : 99;
            q.rows << Row{c(m.captured(1)), c(QStringLiteral("%1 : %2 = %3").arg(m.captured(2), m.captured(3), m.captured(5))), c(m.captured(4), Level::Check),
                          c(QStringLiteral("%1 of this %2 is something else%3").arg(over > 2 ? QStringLiteral("Most") : QStringLiteral("Part"), got > want ? m.captured(2) : m.captured(3),
                                                                                   m.captured(6).isEmpty() ? QString() : QStringLiteral(" (label names a mixture)")))};
        } else if (const auto n = missing.match(f.what); n.hasMatch()) {
            const QString el = n.captured(4);
            const bool survey = std::any_of(a.marks.cbegin(), a.marks.cend(), [&](const xps::Mark &x) { return x.place == QLatin1String("survey") && x.element == el; });
            q.rows << Row{c(QStringLiteral("%1 (%2)").arg(n.captured(1), n.captured(2))), c(el + QStringLiteral(" measured")),
                          c(survey ? QStringLiteral("only in the survey") : n.captured(3).startsWith(QLatin1String("no")) ? QStringLiteral("no fitted %1 signal").arg(el) : QStringLiteral("only traces of %1").arg(el), Level::Check),
                          c(QStringLiteral("Cannot be confirmed without %1").arg(el))};
        } else if (const auto x = oxide.match(f.what); x.hasMatch())
            q.rows << Row{c(QStringLiteral("Oxides")), c(QStringLiteral("lattice O about %1 at.%").arg(x.captured(2))), c(QStringLiteral("%1 at.%").arg(x.captured(1)), Level::Check), c(f.todo)};
        else   // the links between a compound's elements: "LiF in F 1s 685.0 eV, but ...", "AlF₃: ...; F is 8.0× Al (...)"
            q.rows << Row{c(f.what.section(QRegularExpression(QStringLiteral("(: | in )")), 0, 0)), c(QStringLiteral("its elements at their energies and in proportion")), c(f.what, Level::Check), c(f.todo)};
    }
    if (!q.rows.isEmpty()) out << q;

    // the fits, and the doublets that are off
    Part t, d;
    t.title = QStringLiteral("The fits");
    t.heads = {c("Line"), num("Components"), num("Residual"), c("Note")};
    d.title = QStringLiteral("Doublets that are off"), d.topic = QStringLiteral("doublets"), d.link = QStringLiteral("More");
    d.intro = QStringLiteral("The two peaks of a doublet have a fixed distance and area ratio.");
    d.heads = {c("Line"), c("Peaks"), num("Distance (eV)"), num("Should be"), num("Area ratio"), num("Should be")};
    static const QRegularExpression pair(QStringLiteral("^(.+) splitting (\\S+) eV \\(expected (\\S+)\\), area ratio (\\S+) \\(second to first, expected (\\S+)\\)$")),
        lone(QStringLiteral("^(.+) without spin-orbit partner at (\\S+) eV$"));
    static const QStringList ofFit{"unfitted", "edge", "notchecked", "alignment", "transmission", "weak", "detection", "cu", "empty", "residual", "components", "doublets"};
    QStringList fine;
    Cell fineLine;
    double lo = INFINITY, hi = -INFINITY;
    bool guess = false;
    for (const auto &r : s.regions) {
        QStringList note;
        QString topic;
        Level worst = Level::Ok;
        const double res = std::sqrt(r.chi2());
        for (int k = 0; k < s.findings.size(); ++k) {
            const auto &f = s.findings[k];
            if (!ofFit.contains(f.topic) || linesOf(f) != QStringList{r.name}) continue;
            told[k] = true;
            if (a.explained.contains(r.name) && (f.topic == QLatin1String("unfitted") || (f.topic == QLatin1String("residual") && !xps::fitAbove(r)))) {   // one cause, said once
                worst = Level::Check;
                if (topic.isEmpty()) topic = QStringLiteral("overlap");
                if (!note.contains(a.explained[r.name])) note << a.explained[r.name];
                continue;
            }
            if (topic.isEmpty()) topic = f.topic;
            if (f.level != xps::Finding::Note) worst = Level::Check;
            if (f.topic == QLatin1String("residual")) note << QStringLiteral("Fit misses the data. Shares of the components uncertain. ") + f.todo;
            else if (f.topic == QLatin1String("components") || f.topic == QLatin1String("doublets")) {
                int off = 0, single = 0;
                const QString list = plain(f.what.section(QStringLiteral("\nDoublets: "), 1));
                for (const QString &w : list.split(QStringLiteral("; "), Qt::SkipEmptyParts)) {
                    const auto m = pair.match(w), n = lone.match(w);
                    if (m.hasMatch()) ++off, d.rows << Row{c(r.name), c(m.captured(1)), num(m.captured(2)), num(m.captured(3)), num(m.captured(4)), num(m.captured(5))};
                    else if (n.hasMatch()) ++single, d.rows << Row{c(r.name), c(n.captured(1)), num(QStringLiteral("no partner")), num(QStringLiteral("one at %1 eV").arg(n.captured(2))), num(QStringLiteral("–")), num(QStringLiteral("–"))};
                    else d.rows << Row{c(r.name), c(w), num(QString()), num(QString()), num(QString()), num(QString())};
                }
                const bool copied = copies && std::any_of(p.rows.cbegin(), p.rows.cend(), [&](const Row &w) { return w[0].anchors.contains(anchor(r.name)) || w[0].text == r.name; });
                if (f.topic == QLatin1String("components"))
                    note << (copied ? QStringLiteral("Extra components probably follow the copies in section %1").arg(copies) : QStringLiteral("Too many components. Do not rely on the species"));
                if (off) note << QStringLiteral("%1 doublet%2 not at %3 fixed distance or ratio").arg(off).arg(off == 1 ? QString() : QStringLiteral("s"), off == 1 ? QStringLiteral("its") : QStringLiteral("their"));
                if (single) note << QStringLiteral("%1 peak%2 without a doublet partner. Total of this line may be wrong").arg(single).arg(single == 1 ? QString() : QStringLiteral("s"));
                if (!copied) note << plain(f.todo);
            } else note << plain(f.what) + QStringLiteral(". ") + plain(f.todo);
        }
        QStringList comps;
        for (const auto &m : marksOf("component", r.name)) comps << m.component;
        guess |= std::isfinite(res) && !std::isfinite(r.exposure);
        if (note.isEmpty() && std::isfinite(res)) {
            const Cell k = at(Cell(), r.name, comps);
            fine << r.name, fineLine.anchors << k.anchors, lo = std::min(lo, res), hi = std::max(hi, res);
            continue;
        }
        for (QString &w : note) w = plain(w);
        t.rows << Row{at(c(r.name), r.name, comps), num(r.comps.isEmpty() ? QStringLiteral("–") : QString::number(r.comps.size())),
                      num(std::isfinite(res) ? f1(res) + QStringLiteral(" ×") : QStringLiteral("–"), res > 2 ? Level::Check : Level::Ok),
                      about(note.isEmpty() ? QStringLiteral("Not fitted") : note.join(QStringLiteral(".\n")) + QLatin1Char('.'), topic, worst)};
    }
    if (!fine.isEmpty()) {
        fineLine.text = fine.join(QStringLiteral(", ")), fineLine.grey = true;
        const QString l = f1(lo), h = f1(hi);
        t.rows << Row{fineLine, num(QString()), greyed(num((l == h ? l : l + QStringLiteral("–") + h) + QStringLiteral(" ×"))), greyed(c(QStringLiteral("Nothing more to note")))};
    }
    t.foot = QStringLiteral("Residual: 1 × is pure counting noise.") + (guess ? QStringLiteral(" Estimated: no counting time in the file.") : QString());
    if (!t.rows.isEmpty()) out << t;
    if (!d.rows.isEmpty()) out << d;

    // in the survey, not measured
    Part v;
    v.title = QStringLiteral("In the survey, but not measured"), v.topic = QStringLiteral("survey"), v.link = QStringLiteral("More");
    v.intro = QStringLiteral("These elements are missing from the percentages.");
    v.heads = {c("Line"), c("What is known"), c("What to do")};
    for (const auto &m : a.marks)
        if (m.place == QLatin1String("survey"))
            v.rows << Row{at(c(m.line), m.line), c(m.details.section(QStringLiteral("\nWhat to do: "), 0, 0), m.level == Level::No ? m.level : Level::Ok), c(m.details.section(QStringLiteral("\nWhat to do: "), 1))};
    if (!v.rows.isEmpty()) out << v;

    // from area to at.%
    Part n;
    n.title = QStringLiteral("From area to at.%");
    n.intro = QStringLiteral("at.% = area ÷ sensitivity factor, scaled to 100 %. ") + a.sigmaText, n.topic = QStringLiteral("quant"), n.link = QStringLiteral("More");
    const bool mine = std::any_of(a.totals.cbegin(), a.totals.cend(), [](const xps::TotalRow &r) { return std::isfinite(r.table); });
    n.heads = {c("Line"), num("at.% ± total"), num("Area ÷ transmission"), num("Factor"), c("Note")};
    if (mine) n.heads.insert(2, num("at.% in your table"));
    if (std::any_of(a.totals.cbegin(), a.totals.cend(), [](const xps::TotalRow &r) { return std::isfinite(r.alone); }))
        n.foot = QStringLiteral("In brackets: second line of an element, not in the 100 at.%. Value from this line alone.");
    const auto areas = xps::lineAreas(s);
    const auto fs = xps::sampleFactors(s);   // the factor used: a first line measured alone its own, named beside it
    const auto alone = xps::aloneLines(s);
    for (const QString &l : lines) {
        const auto *r = total(a, l);
        if (!r) continue;
        const QString f = fs.contains(l) ? xps::fixed(fs[l], 3) + (alone.contains(l) ? QStringLiteral(" (%1)").arg(xps::firstLine(l)) : QString()) : areas.contains(l) ? QStringLiteral("none") : QStringLiteral("–");
        Row w{at(c(l), l), num(xps::atText(*r)), num(areas.contains(l) ? xps::fixed(areas[l], 0) : QStringLiteral("–")), num(f), about(xps::noteText(*r), r->topic, r->level)};   // as in Quantify and the report
        if (mine) w.insert(2, num(std::isfinite(r->table) ? f1(r->table) : QStringLiteral("–")));
        n.rows << w;
    }
    if (!n.rows.isEmpty()) out << n;

    // the table against the files, and all that has no place above
    Part y, z;
    y.title = QStringLiteral("Your table and the files"), z.title = QStringLiteral("Also seen");
    y.intro = QStringLiteral("Take both from the same final fit."), y.topic = QStringLiteral("table"), y.link = QStringLiteral("More");
    y.heads = z.heads = {c("Where"), c("What"), c("What to do")};
    for (int k = 0; k < s.findings.size(); ++k) {
        const auto &f = s.findings[k];
        if (told[k]) continue;
        const bool table = f.topic == QLatin1String("table") || f.topic == QLatin1String("quant");
        (table ? y : z).rows << Row{c(f.where), about(f.what, table ? QString() : f.topic, f.level == xps::Finding::Note ? Level::Ok : Level::Check), c(f.todo)};
    }
    for (const QString &w : a.names) z.rows << Row{c(QStringLiteral("Species")), about(w, QStringLiteral("overlap")), c(QString())};
    for (const QString &w : a.notes) z.rows << Row{c(QStringLiteral("Peaks")), about(w, w.contains(QStringLiteral("KLL")) ? QStringLiteral("auger") : QStringLiteral("charging")), c(QString())};
    for (const auto &w : a.polymers) z.rows << Row{c(QStringLiteral("C 1s")), about(w.text, QStringLiteral("polymer")), c(QString())};
    if (!a.limits.isEmpty()) z.rows << Row{c(QStringLiteral("Not seen")), about(xps::limitsText(a), QStringLiteral("survey")), c(QStringLiteral("Upper limits from the survey."))};
    if (!y.rows.isEmpty()) out << y;
    if (!z.rows.isEmpty()) out << z;
    return out;
}
// the panel's sentence, with how to mount the sample when it charged
QString speciesTodo(const Assessment &a) {
    const bool charged = std::any_of(a.marks.cbegin(), a.marks.cend(), [](const xps::Mark &m) { return m.place == QLatin1String("line") && m.topic == QLatin1String("charging"); });
    return a.species.todo + (charged ? QStringLiteral(" Insulate the whole sample from the holder, or ground it. Until then, do not report species.") : QString());
}
}  // namespace

QString detailsHtml(const Assessment &a, const xps::Sample &s) {
    const QString grey = Theme::current().muted.name(), link = Theme::current().accent.name(), rule = Theme::current().border.name();
    auto esc = [](const QString &t) { return t.toHtmlEscaped().replace(QLatin1Char('\n'), QStringLiteral("<br>")); };
    auto more = [&](const QString &topic, const QString &word) { return topic.isEmpty() ? QString() : QStringLiteral(" <a href='help:%1' style='color:%2'>%3</a>").arg(topic, link, word); };
    auto cell = [&](const QString &inside, bool right, bool head, const char *width = "") {
        return QStringLiteral("<td %4 valign='top' align='%1' style='padding:5px 14px 5px 0; border-bottom:1px solid %2'>%3</td>")
            .arg(right ? QStringLiteral("right") : QStringLiteral("left"), rule, head ? QStringLiteral("<span style='color:%1'>%2</span>").arg(grey, inside) : inside, QLatin1String(width));
    };
    const QString open = QStringLiteral("<table width='100%' cellspacing='0' cellpadding='0' style='border-collapse:collapse'>");
    // joined, never arg() over arg(): a name from a file may hold "%1"
    QString h = QStringLiteral("<a name='top'></a><h2>") + esc(s.name) + QStringLiteral("</h2>") + open;
    auto answer = [&](const QString &what, const xps::Answer &w, const QString &todo) {
        h += QStringLiteral("<tr>") + cell(what, false, false, "width='90'") + cell(QStringLiteral("<b style='color:") + colour(w.level).name() + QStringLiteral("'>") + xps::answerWords(w).replace(QLatin1Char(' '), QStringLiteral("&nbsp;")) + QStringLiteral("</b>"), false, false, "width='130'")
             + cell(esc(w.text) + (todo.isEmpty() ? QString() : QStringLiteral("<br><span style='color:") + link + QStringLiteral("'>") + esc(todo) + QStringLiteral("</span>")), false, false) + QStringLiteral("</tr>");
    };
    answer(QStringLiteral("Amounts"), a.amounts, a.amounts.todo);
    answer(QStringLiteral("Species"), a.species, speciesTodo(a));
    h += QStringLiteral("</table><p style='color:%1'>").arg(grey) + esc(a.checked) + QStringLiteral("</p>");
    int k = 0;
    for (const Part &p : parts(a, s)) {
        h += QStringLiteral("<h3 style='margin-top:22px; margin-bottom:2px'>%1&nbsp; ").arg(++k) + esc(p.title) + QStringLiteral("</h3>");
        if (!p.intro.isEmpty()) h += QStringLiteral("<p style='color:%1; margin:0 0 6px 0'>").arg(grey) + esc(p.intro) + more(p.topic, p.link) + QStringLiteral("</p>");
        h += open + QStringLiteral("<tr>");
        for (const Cell &q : p.heads) h += cell(esc(q.text), q.right, true);
        h += QStringLiteral("</tr>");
        for (const auto &r : p.rows) {
            h += QStringLiteral("<tr>");
            for (const Cell &q : r) {
                QString in;
                for (const QString &n : q.anchors) in += QStringLiteral("<a name='") + n.toHtmlEscaped().replace(QLatin1Char('\''), QStringLiteral("&#39;")) + QStringLiteral("'></a>");
                const QString col = q.grey ? grey : q.level != Level::Ok ? colour(q.level).name() : QString();
                in += col.isEmpty() ? esc(q.text) : QStringLiteral("<span style='color:") + col + QStringLiteral("'>") + esc(q.text) + QStringLiteral("</span>");
                h += cell(in + more(q.topic, QStringLiteral("More")), q.right, false);
            }
            h += QStringLiteral("</tr>");
        }
        h += QStringLiteral("</table>");
        if (!p.foot.isEmpty()) h += QStringLiteral("<p style='color:%1; margin-top:4px'>").arg(grey) + esc(p.foot) + QStringLiteral("</p>");
    }
    return h;
}

QString detailsText(const Assessment &a, const xps::Sample &s) {
    QString o;
    if (!a.amounts.todo.isEmpty()) o += QStringLiteral("Amounts: ") + a.amounts.todo + QLatin1Char('\n');
    if (!a.species.todo.isEmpty()) o += QStringLiteral("Species: ") + speciesTodo(a) + QLatin1Char('\n');
    int k = 0;
    for (const Part &p : parts(a, s)) {
        o += QStringLiteral("\n%1  ").arg(++k) + p.title + QLatin1Char('\n') + (p.intro.isEmpty() ? QString() : p.intro + QLatin1Char('\n'));
        auto line = [&](const Row &r) {
            QStringList w;
            for (const Cell &q : r) w << QString(q.text).replace(QLatin1Char('\n'), QLatin1Char(' '));
            o += w.join(QLatin1Char('\t')) + QLatin1Char('\n');
        };
        line(p.heads);
        for (const auto &r : p.rows) line(r);
        if (!p.foot.isEmpty()) o += p.foot + QLatin1Char('\n');
    }
    return o;
}

QVector<QPair<xps::Sample, xps::TableEntry>> usableForFactors(const QVector<QPair<xps::Sample, xps::TableEntry>> &data, const QVector<Assessment> &a, QStringList *left) {
    QVector<QPair<xps::Sample, xps::TableEntry>> out;
    for (int k = 0; k < data.size(); ++k) {
        auto d = data[k];
        for (const auto &t : a.value(k).totals) {
            // a disagreement with the table is what a new factor would settle; a table without a fit gives no factor anyway
            if (t.level < Level::Check || !std::isfinite(t.at) || !d.second.lines.contains(t.line) || t.topic == QLatin1String("quant") || t.topic == QLatin1String("table")) continue;
            d.second.lines.remove(t.line);
            if (left) *left << QStringLiteral("%1, %2: %3").arg(d.first.name, t.line, t.text.section(QStringLiteral(": "), -1));
        }
        out << d;
    }
    return out;
}

QString amountCell(const xps::TotalRow *r) {
    if (!r) return QStringLiteral("–");
    if (std::isfinite(r->alone)) return r->level == Level::No ? QStringLiteral("(do not use)") : xps::atText(*r);
    if (!std::isfinite(r->at)) return r->topic == QLatin1String("detection") ? (std::isfinite(r->limit) ? xps::atText(*r) : QStringLiteral("not found")) : QStringLiteral("not measured");
    if (std::isfinite(r->lo)) return xps::atText(*r) + QStringLiteral(", corrected");
    return r->level == Level::No ? QStringLiteral("do not use") : xps::atText(*r) + (r->level == Level::Check ? QStringLiteral(", check") : r->level == Level::Change ? QStringLiteral(", will change") : QString());
}
}  // namespace marks
