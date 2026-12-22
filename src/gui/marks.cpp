#include "gui/marks.h"
#include "app/theme.h"

#include <QRegularExpression>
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
    static const QRegularExpression rx(QStringLiteral("near ([\\d.]+) eV"));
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
        if (m.place == QLatin1String("band")) {   // "Iron (Fe 3p) falls here: about 20–90 % of the signal."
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

QString detailsHtml(const Assessment &a, const xps::Sample &s) {
    const QString grey = Theme::current().muted.name(), link = Theme::current().accent.name();
    auto esc = [](const QString &t) { return t.toHtmlEscaped().replace(QLatin1Char('\n'), QStringLiteral("<br>")); };
    auto col = [&](Level l, const QString &t) { return QStringLiteral("<b style='color:%1'>%2</b>").arg(colour(l).name(), t.toHtmlEscaped()); };
    auto more = [&](const QString &topic) { return topic.isEmpty() ? QString() : QStringLiteral(" <a href='help:%1' style='color:%2'>More</a>").arg(topic, link); };
    auto full = [](const xps::Finding &f) { return f.what + QStringLiteral("\nWhat to do: ") + f.todo; };
    auto isPossible = [](const xps::Finding &f) { return f.what.startsWith(QLatin1String("Possible laddering")); };   // a.notes has its sentence
    QSet<QString> said;
    auto para = [&](const QString &t, const QString &topic) {   // each explanation once
        if (t.isEmpty() || said.contains(t)) return QString();
        said << t;
        QString means;
        for (const auto &f : s.findings) if (full(f) == t && !f.means.isEmpty()) means = QStringLiteral("<br><span style='color:%1'>%2:</span> %3").arg(grey, xps::meansLabel(f), esc(f.means));
        return QStringLiteral("<p style='margin:4px 0 10px 0'>%1%2%3</p>").arg(esc(t), means, more(topic));
    };
    QString h = QStringLiteral("<a name='top'></a><h2>%1</h2>").arg(s.name.toHtmlEscaped());
    h += QStringLiteral("<p><b>Amounts (at.%):</b> %1. %2<br><b>Species:</b> %3. %4%5<br>%6</p>")
             .arg(col(a.amounts.level, xps::answerWords(a.amounts.level)), esc(a.amounts.text), col(a.species.level, xps::answerWords(a.species.level)), esc(a.species.text),
                  a.todo.isEmpty() ? QString() : QStringLiteral("<br><b>What to do:</b> ") + esc(a.todo), esc(a.checked));
    // the lines in the order of the tabs, then what was only seen in the survey or in the table
    QStringList lines;
    for (const auto &r : s.regions) lines << r.name;
    for (const auto &t : a.totals) if (!lines.contains(t.line)) lines << t.line;
    for (const auto &m : a.marks) if (!m.line.isEmpty() && !lines.contains(m.line)) lines << m.line;
    auto linesOf = [&](const xps::Finding &f) {
        QStringList v;
        for (const QString &w : f.where.split(QStringLiteral(", ")))
            for (const QString &l : lines) if ((w == l || w.endsWith(QLatin1Char(' ') + l) || w.startsWith(l + QLatin1Char(' '))) && !v.contains(l)) v << l;
        return v;
    };
    // the whole sample: what concerns no line, or several at once
    QString whole;
    for (const auto &f : s.findings) if (f.level == xps::Finding::Stop && linesOf(f).size() != 1) whole += para(full(f), f.topic);   // the common cause first
    for (const auto &m : a.marks) if (m.place == QLatin1String("sample")) whole += m.details.startsWith(m.text) ? para(m.details, m.topic) : QStringLiteral("<p style='margin:0'>%1 %2</p>").arg(col(m.level, word(m.level) + QLatin1Char('.')), esc(m.text)) + para(m.details, m.topic);
    for (const auto &f : s.findings) if (!isPossible(f) && linesOf(f).size() != 1) whole += para(full(f), f.topic);
    for (const QString &n : a.notes) whole += para(n, QStringLiteral("charging"));
    if (!whole.isEmpty()) h += QStringLiteral("<h3>The whole sample</h3>") + whole;
    const auto areas = xps::lineAreas(s);
    for (const QString &l : lines) {
        QString q;
        for (const char *place : {"line", "band", "component", "total", "survey"})
            for (const auto &m : a.marks) {
                if (m.place != QLatin1String(place) || m.line != l) continue;
                const bool comp = m.place == QLatin1String("component");
                const QString lead = comp ? m.component : m.place == QLatin1String("total") ? QStringLiteral("Amount") : m.place == QLatin1String("band") ? QStringLiteral("%1–%2 eV").arg(m.from).arg(m.to) : QString();
                QString t = m.text;   // "Do not use: too low ..." -> the word is written in front already
                const auto k = t.indexOf(QStringLiteral(": "));
                if (m.place == QLatin1String("total") && k > 0 && t.left(k) == word(m.level)) t = t.mid(k + 2);
                q += QStringLiteral("<p style='margin:0'>%1%2 %3%4</p>").arg(comp ? QStringLiteral("<a name='%1'></a>").arg(anchor(l, m.component).toHtmlEscaped()) : QString(),
                         col(m.level, word(m.level) + QLatin1Char('.')), lead.isEmpty() ? QString() : QStringLiteral("<b>%1:</b> ").arg(lead.toHtmlEscaped()), esc(t));
                for (const QString &d : m.details.split(QStringLiteral("\n\n"))) q += para(d, m.topic);
            }
        for (const auto &f : s.findings) if (!isPossible(f) && linesOf(f) == QStringList{l}) q += para(full(f), f.topic);
        QStringList numbers;
        if (const auto *t = total(a, l)) {
            if (std::isfinite(t->at)) numbers << QStringLiteral("%1 at.%").arg(f1(t->at));
            if (std::isfinite(t->table)) numbers << QStringLiteral("%1 at.% in your table").arg(f1(t->table));
        }
        if (areas.contains(l)) numbers << QStringLiteral("area ÷ transmission %1").arg(xps::fixed(areas[l], 0)) << (xps::rsf().contains(l) ? QStringLiteral("sensitivity factor %1").arg(xps::fixed(xps::rsf()[l], 3)) : QStringLiteral("no sensitivity factor"));
        h += QStringLiteral("<h3><a name='%1'></a>%1</h3>").arg(l.toHtmlEscaped())
             + (numbers.isEmpty() ? QString() : QStringLiteral("<p style='color:%1;margin:0 0 6px 0'>%2</p>").arg(grey, numbers.join(QStringLiteral(" · "))))
             + (q.isEmpty() ? QStringLiteral("<p>No problem found.</p>") : q);
    }
    return h;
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
    if (!std::isfinite(r->at)) return r->topic == QLatin1String("detection") ? QStringLiteral("not found") : QStringLiteral("not measured");
    return r->level == Level::No ? QStringLiteral("do not use") : f1(r->at) + (r->level == Level::Check ? QStringLiteral(", check") : r->level == Level::Change ? QStringLiteral(", will change") : QString());
}
}  // namespace marks
