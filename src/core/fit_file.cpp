// Our own fits as JSON (docs/fitting.md) and as a table.
#include "core/fit.h"
#include "core/species.h"
#include "core/fit_texts.h"
#include "core/summary.h"
#include "core/species.h"

#include <QRegularExpression>
#include <QFile>
#include <QJsonArray>
#include <QJsonDocument>
#include <QSaveFile>

namespace xps {
namespace fit {
namespace {
QString notAssigned() { return QStringLiteral("not assigned"); }
const char *const PeakKeys[NParam] = {"position", "fwhm", "m", "area", "alpha", "cutoff", "partner_width"};
const char *const BackKeys[] = {"level", "step", "slope"};   // a model never has the curve

QJsonValue num(double v) { return std::isfinite(v) ? QJsonValue(v) : QJsonValue(); }
double num(const QJsonValue &v) { return v.isDouble() ? v.toDouble() : NAN; }
QJsonArray list(const QVector<double> &v) { QJsonArray a; for (double x : v) a << num(x); return a; }
QVector<double> list(const QJsonValue &v) { QVector<double> o; for (const QJsonValue &x : v.toArray()) o << num(x); return o; }

QJsonObject paramJson(const Param &p) {
    QJsonObject o;
    o["value"] = num(p.value);
    if (!p.tie.isEmpty()) {
        o["follows"] = p.tie, o["by"] = p.by;
        if (!p.tieRegion.isEmpty()) o["region"] = p.tieRegion;
        if (p.byErr > 0) o["by_uncertainty"] = p.byErr;
    } else if (std::isfinite(p.known)) {
        o["known"] = p.known, o["known_uncertainty"] = p.knownErr, o["by"] = p.by;
        if (p.byErr > 0) o["by_uncertainty"] = p.byErr;
    } else if (p.fixed) o["fixed"] = true;
    else {
        if (std::isfinite(p.lo)) o["min"] = p.lo;
        if (std::isfinite(p.hi)) o["max"] = p.hi;
        if (p.priorErr > 0) o["expected"] = p.prior, o["expected_uncertainty"] = p.priorErr;
    }
    if (std::isfinite(p.err)) o["uncertainty"] = p.err;
    if (p.atLimit) o["at_limit"] = true;
    return o;
}
void readParam(const QJsonValue &v, Param *p) {
    if (v.isUndefined()) return;
    if (v.isDouble()) { p->value = v.toDouble(); return; }   // only a start value
    const QJsonObject o = v.toObject();
    const double inf = std::numeric_limits<double>::infinity();
    if (o.contains("value")) p->value = num(o["value"]);
    p->tie = o["follows"].toString(), p->tieRegion = o["region"].toString();
    p->known = num(o["known"]), p->knownErr = o["known_uncertainty"].toDouble();
    p->by = o["by"].toDouble(std::isfinite(p->known) ? 1 : 0), p->byErr = o["by_uncertainty"].toDouble();
    p->fixed = o["fixed"].toBool();
    p->lo = o["min"].toDouble(-inf), p->hi = o["max"].toDouble(inf);
    p->prior = num(o["expected"]), p->priorErr = num(o["expected_uncertainty"]);
    p->err = NAN, p->atLimit = false;
}
QString unc(double v, double e, int d) { return std::isfinite(v) ? texts::pm(v, e, d).section(QStringLiteral(" ± "), 0, 0) + QLatin1Char('\t') + texts::errText(e, d) : QStringLiteral("\t"); }
}  // namespace

QJsonObject toJson(const Model &m) {
    QJsonObject o, b;
    o["region"] = m.region;
    o["range"] = QJsonArray{num(m.lo), num(m.hi)};
    b["type"] = m.back.type;
    for (int i : {Level, Step, Slope}) b[BackKeys[i]] = paramJson(m.back.p[i]);
    if (m.back.type == QLatin1String("tougaard")) b["C"] = m.back.c;
    o["background"] = b;
    QJsonArray ps;
    for (const Peak &k : m.peaks) {
        QJsonObject p;
        p["name"] = k.name, p["line"] = k.line, p["shape"] = shapeName(k.shape);
        for (int i = 0; i < NParam; ++i)
            if ((i != WidthRatio || k.ratio > 0) && ((i != Alpha && i != Cut) || hasTail(k.shape))) p[PeakKeys[i]] = paramJson(k.p[i]);
        if (k.sp2 && hasTail(k.shape)) p["sp2"] = true;
        if (k.byHand) p["line_by_user"] = true;
        if (!k.from.isEmpty()) p["from"] = k.from;   // on another sample its area is taken from this line there
        if (k.ratio > 0) p["doublet"] = QJsonObject{{"distance", k.split}, {"area_ratio", k.ratio}};
        ps << p;
    }
    o["components"] = ps;
    if (const ChoiceSpread &c = m.choice; !m.peaks.isEmpty() && c.area.size() == m.peaks.size()) {
        auto rows = [](const QVector<QVector<double>> &x) { QJsonArray a; for (const auto &v : x) a << list(v); return a; };
        o["choice_of_model"] = QJsonObject{{"area_covariance", rows(c.area)}, {"area_covariance_noise", rows(c.noise)}, {"position_variance", list(c.centre)}, {"fwhm_variance", list(c.width)}, {"sum_of_cps", num(c.cps)},
                                           {"search", QJsonObject{{"tail_area", c.tail}, {"sp2", c.sp2}, {"symmetric_reduced_chi2", num(c.plain)}, {"symmetric_components", c.plainPeaks}, {"signal_at_end", num(c.cut)}, {"half_doublet", c.half}, {"others_alone", QJsonArray::fromStringList(c.alone)}}}};
    }
    return o;
}

Model modelFromJson(const QJsonObject &o, QString *error) {
    Model m;
    auto fail = [&](const QString &e) { if (error && error->isEmpty()) *error = e; };
    m.region = o["region"].toString();
    const QJsonArray r = o["range"].toArray();
    if (r.size() == 2) m.lo = std::min(num(r[0]), num(r[1])), m.hi = std::max(num(r[0]), num(r[1]));
    const QJsonObject b = o["background"].toObject();
    if (b.contains("type")) m.back.type = b["type"].toString();
    if (!QStringList{"shirley", "shirley-static", "linear", "tougaard", "none"}.contains(m.back.type)) fail(texts::badBackground(m.back.type));
    for (int i : {Level, Step, Slope}) readParam(b[BackKeys[i]], &m.back.p[i]);
    m.back.c = b["C"].toDouble(1643);
    QSet<QString> names;
    for (const QJsonValue &v : o["components"].toArray()) {
        const QJsonObject p = v.toObject();
        Peak k;
        k.name = p["name"].toString(), k.line = p["line"].toString(base(m.region));
        if (k.line.startsWith(base(m.region) + QLatin1Char(' '))) k.line = base(m.region);   // "Cu 2p 1/2", fitted as a peak of its own, is Cu 2p; "Na KLL" in O 1s stays what it is
        if (k.name.isEmpty() || names.contains(k.name)) fail(texts::badName(k.name));
        names << k.name;
        const QString s = p["shape"].toString(QStringLiteral("GLP"));
        if (s == QLatin1String("GLS")) k.shape = Shape::Sum;
        else if (s == QLatin1String("VOIGT")) k.shape = Shape::Voigt;
        else if (s == QLatin1String("TAIL")) k.shape = Shape::Tail;
        else if (s == QLatin1String("VOIGT TAIL")) k.shape = Shape::VoigtTail;
        else if (s != QLatin1String("GLP")) fail(texts::badShape(s));
        for (int i = 0; i < NParam; ++i) readParam(p[PeakKeys[i]], &k.p[i]);
        Param &w = k.p[Fwhm], &mix = k.p[Mix], &a = k.p[Area];
        w.lo = std::max(w.lo, 0.05), mix.lo = std::max(mix.lo, 0.0), mix.hi = std::min(mix.hi, 1.0), a.lo = std::max(a.lo, 0.0);
        k.p[Alpha].lo = std::max(k.p[Alpha].lo, 0.0), k.p[Alpha].hi = std::min(k.p[Alpha].hi, 1.0), k.p[Cut].lo = std::max(k.p[Cut].lo, 0.1), k.p[WidthRatio].lo = std::max(k.p[WidthRatio].lo, 0.1);
        for (Param &q : k.p) {   // limits the right way round, fixed values within them
            if (q.lo > q.hi) std::swap(q.lo, q.hi);
            if (q.tie.isEmpty() && std::isfinite(q.value)) q.value = std::clamp(q.value, q.lo, q.hi);
        }
        k.sp2 = p["sp2"].toBool() && hasTail(k.shape);
        k.from = p["from"].toString(), k.byHand = p["line_by_user"].toBool();
        const QJsonObject d = p["doublet"].toObject();
        k.split = d["distance"].toDouble(), k.ratio = d["area_ratio"].toDouble();
        if (k.p[Centre].tie.isEmpty() && !std::isfinite(k.p[Centre].value)) fail(texts::noValue(k.name, texts::parameter(Centre)));
        if (k.p[Fwhm].tie.isEmpty() && !std::isfinite(k.p[Fwhm].value)) k.p[Fwhm].value = 1.4;
        m.peaks << k;
    }
    if (const QJsonObject c = o["choice_of_model"].toObject(); !c.isEmpty()) {
        ChoiceSpread x;
        auto rows = [&](const char *key) { QVector<QVector<double>> a; for (const QJsonValue &v : c[QLatin1String(key)].toArray()) a << list(v); return a; };
        x.area = rows("area_covariance"), x.noise = rows("area_covariance_noise"), x.centre = list(c["position_variance"]), x.width = list(c["fwhm_variance"]), x.cps = num(c["sum_of_cps"]);
        const QJsonObject q = c["search"].toObject();
        x.tail = q["tail_area"].toDouble(), x.sp2 = q["sp2"].toInt(), x.plain = num(q["symmetric_reduced_chi2"]), x.plainPeaks = q["symmetric_components"].toInt(), x.cut = q["signal_at_end"].toDouble(), x.half = q["half_doublet"].toBool();
        for (const QJsonValue &v : q["others_alone"].toArray()) x.alone << v.toString();
        const auto n = m.peaks.size();
        bool whole = x.noise.size() == n && x.area.size() == n && x.centre.size() == n && x.width.size() == n;
        for (const auto *a : {&x.area, &x.noise}) for (const auto &row : *a) whole = whole && row.size() == n && std::all_of(row.cbegin(), row.cend(), [](double v) { return std::isfinite(v); });
        for (const auto *a : {&x.centre, &x.width}) whole = whole && std::all_of(a->cbegin(), a->cend(), [](double v) { return std::isfinite(v); });
        if (whole) m.choice = x;
    }
    for (const Peak &k : m.peaks)
        for (int i = 0; i < NParam; ++i) {   // a tie must lead to a free or fixed value
            const Param *q = &k.p[i];
            int hops = 0;
            while (!q->tie.isEmpty() && (q->tieRegion.isEmpty() || q->tieRegion == m.region)) {
                const Param *next = nullptr;
                for (const Peak &g : m.peaks) if (g.name == q->tie) next = &g.p[i];
                if (!next || ++hops > 5) { fail(texts::badTie(k.name, q->tie)); break; }
                q = next;
            }
            if (q->tie.isEmpty() && !std::isfinite(q->value) && i != Area) fail(texts::noValue(k.name, texts::parameter(i)));
        }
    return m;
}

// a peak number never stands alone: "peak 1 (Al 2p, 74.5 eV)", "(peak 5, 293.3 eV)", "peaks 2 (75.1 eV) and 3 (77.4 eV)"
static QString withEnergies(const QString &text, const Fit &f) {
    static const QRegularExpression one(QStringLiteral("\\b([Pp]eaks?) (\\d+(?:(?:, | and | to )\\d+)*)(?![\\d.,]*\\d| \\([^)]* eV|, [\\d.]+ eV)"));
    static const QRegularExpression number(QStringLiteral("\\d+"));
    const QVector<int> order = byEnergy(f);
    QString out;
    int from = 0;
    for (auto i = one.globalMatch(text); i.hasNext();) {
        const auto m = i.next();
        const bool several = m.captured(1).endsWith(QLatin1Char('s'));
        QString list = m.captured(2);
        out += text.mid(from, m.capturedStart(2) - from), from = int(m.capturedEnd(2));
        int at = 0;
        for (auto k = number.globalMatch(list); k.hasNext();) {
            const auto q = k.next();
            const int n = q.captured().toInt();
            out += list.mid(at, q.capturedEnd() - at), at = int(q.capturedEnd());
            if (n < 1 || n > order.size()) continue;
            const Peak &p = f.model.peaks[order[n - 1]];
            const QString be = fixed(p.top, 1) + QStringLiteral(" eV"), its = QStringLiteral(" (") + p.line + QLatin1Char(')');
            if (!several && text.mid(from).startsWith(its)) { out += its.chopped(1) + QStringLiteral(", ") + be + QLatin1Char(')'), from += int(its.size()); continue; }   // "peak 2 (Cu 3p)"
            if (!several && m.capturedStart() > 0 && text[m.capturedStart() - 1] == QLatin1Char('(') && text.mid(from, 1) == QStringLiteral(")")) { out += QStringLiteral(", ") + be; continue; }
            out += QStringLiteral(" (") + (several || p.line == QLatin1String("not assigned") ? QString() : p.line + QStringLiteral(", ")) + be + QLatin1Char(')');
        }
        out += list.mid(at);
    }
    return out + text.mid(from);
}
QJsonObject toJson(const SampleFit &asked) {
    SampleFit f = asked;   // the model the user has chosen is the result, the other one the alternative
    for (int i = 0; i < f.fits.size(); ++i) if (f.fits[i].chosen) f = otherModel(f, i);
    QJsonObject o;
    o["sample"] = f.sample;
    QJsonArray rs;
    for (int i = 0; i < f.data.size(); ++i) {
        const Region &d = f.data[i];
        const Proposal &p = f.fits[i];
        const Region seen = toRegion(d, p.fit, p.doubt);   // as the checks see it
        QJsonObject r = toJson(p.fit.model);
        r["region"] = d.name;
        r["data"] = QJsonObject{{"binding_energy", list(d.be)}, {"cps", list(d.spec)}, {"transmission", list(d.trans)}, {"seconds_per_point", num(d.exposure)}, {"charge_correction", num(d.correction)}, {"counts_per_cps", num(seen.exposure)}, {"energy_step", num(d.step)}};
        if (std::isfinite(d.photon)) {
            QJsonObject data = r["data"].toObject();
            data["photon_energy"] = d.photon, r["data"] = data;   // the Auger lines lie elsewhere with other X-rays
        }
        QJsonArray notes, tried;
        for (const Note &n : fit::notes(d.name, p)) notes << (p.fit.ok ? withEnergies(n.text, p.fit) : n.text);
        for (const auto &t : p.tried) tried << QJsonArray{t.first, num(t.second)};
        QJsonObject res{{"fitted", p.fit.ok}, {"problem", p.fit.problem}, {"notes", notes}, {"models_tried_bic", tried}};
        if (p.fit.ok) {
            res["points"] = p.fit.points, res["free_parameters"] = p.fit.nfree, res["chi2"] = num(p.fit.chi2), res["reduced_chi2"] = num(p.fit.chi2r);
            res["residual_area"] = num(p.fit.residual), res["residual_area_noise"] = num(p.fit.residualNoise), res["largest_deviation"] = num(p.fit.deviation);
            res["area_of_line"] = num(p.fit.total), res["area_of_line_uncertainty"] = num(p.fit.totalErr);
            QJsonArray cs;
            for (const Peak &k : p.fit.model.peaks)
                cs << QJsonObject{{"name", k.name}, {"number", numberOf(p.fit, int(&k - p.fit.model.peaks.constData()))}, {"position", num(k.top)}, {"fwhm", num(k.topFwhm)}, {"area", num(k.p[Area].value)}, {"area_uncertainty", num(k.p[Area].err)},
                                  {"area_background", num(k.backShift)}, {"at_percent", num(k.at)}, {"at_percent_uncertainty", num(k.atErr)}, {"suggestion", k.suggestion}};
            res["components"] = cs;
            res["at_percent_of_line"] = num(p.fit.at), res["at_percent_of_line_uncertainty"] = num(p.fit.atErr);
            if (p.fit.low <= p.fit.high) res["area_of_line_all_backgrounds"] = QJsonArray{num(p.fit.low), num(p.fit.high)}, res["at_percent_of_line_all_backgrounds"] = QJsonArray{num(p.fit.atLow), num(p.fit.atHigh)};
            const FitAnswers a = answers(f, i);
            QJsonObject said;
            for (const auto &[key, x] : {std::pair("fit", &a.fit), std::pair("amounts", &a.amounts), std::pair("species", &a.species)}) {
                QJsonArray n;
                for (int k : x->peaks) n << k;
                said[QLatin1String(key)] = QJsonObject{{"verdict", x->heading}, {"text", x->text}, {"remedy", x->remedy}, {"peaks", n}};
            }
            res["answers"] = said;
            QJsonArray curves, others;   // the curves for other programs; here they are calculated again from the values
            for (const auto &c : seen.comps) curves << QJsonObject{{"name", c.first}, {"cps", list(c.second)}};
            r["curves"] = QJsonObject{{"background", list(seen.bg)}, {"envelope", list(seen.env)}, {"components", curves}};
            for (const Region::Other &o : seen.others) others << QJsonObject{{"line", o.line}, {"area_by_transmission", num(o.areaT)}, {"uncertainty", num(o.err)}};
            if (!others.isEmpty()) r["other_lines_fitted"] = others;
            if (seen.doubt) r["others_describe_signal_alone"] = true;
        }
        r["result"] = res;
        if (p.undecided || p.decided) {
            r["alternative"] = toJson(p.other.model);
        }
        rs << r;
    }
    o["regions"] = rs;
    if (!f.survey.isEmpty()) {
        QVector<double> e, y;
        for (const auto &q : f.survey) e << q.first, y << q.second;
        o["survey"] = QJsonObject{{"binding_energy", list(e)}, {"cps_by_transmission", list(y)}, {"labels", QJsonArray::fromStringList(f.surveyLabels)}};
    }
    return o;
}

bool isFitFile(const QString &path) {
    if (!path.endsWith(QLatin1String(".json"), Qt::CaseInsensitive)) return false;
    QFile f(path);
    if (!f.open(QIODevice::ReadOnly)) return false;
    return QJsonDocument::fromJson(f.readAll()).object().contains("librexps_fit");
}

QByteArray saveBytes(const QVector<SampleFit> &fits) {
    QJsonObject o{{"librexps_fit", 1}, {"program", QStringLiteral("LibreXPS " LIBREXPS_VERSION)}};
    QJsonArray s;
    for (const SampleFit &f : fits) s << toJson(f);
    o["samples"] = s;
    return QJsonDocument(o).toJson();
}
bool save(const QString &path, const QVector<SampleFit> &fits, QString *error) {
    QSaveFile f(path);
    if (f.open(QIODevice::WriteOnly) && f.write(saveBytes(fits)) > 0 && f.commit()) return true;
    if (error) *error = texts::notWritten(f.errorString());
    return false;
}

static bool open(const QString &path, QJsonObject *o, QString *error) {
    QFile f(path);
    if (!f.open(QIODevice::ReadOnly)) { *error = f.errorString(); return false; }
    QJsonParseError e;
    *o = QJsonDocument::fromJson(f.readAll(), &e).object();
    if (e.error != QJsonParseError::NoError) { *error = e.errorString(); return false; }
    if (o->contains("librexps_fit") && o->value("librexps_fit").toInt() > 1) { *error = texts::newer(); return false; }
    return true;
}

// an earlier form of the file: the result of the proposed model, and this mark
static bool otherChosen(const QJsonObject &region) { return region["alternative"].toObject()["chosen"].toBool(); }

bool loadModels(const QString &path, QMap<QString, Model> *models, QString *error, QMap<QString, Model> *others) {
    QJsonObject o;
    if (!open(path, &o, error)) return false;
    QJsonArray regions;   // a saved fit, {"regions": [...]}, or one region
    if (o.contains("samples")) regions = o["samples"].toArray().first().toObject()["regions"].toArray();
    else if (o.contains("regions")) regions = o["regions"].toArray();
    else regions << o;
    error->clear();
    for (const QJsonValue &v : regions) {
        const Model m = modelFromJson(v.toObject(), error);
        if (m.region.isEmpty() && error->isEmpty()) *error = texts::noRegionName();
        if (m.peaks.isEmpty()) continue;   // regions that were refused have none
        Model other;
        if (const QJsonObject alt = v.toObject()["alternative"].toObject(); !alt.isEmpty()) other = modelFromJson(alt, error), other.region = m.region;
        const bool swap = otherChosen(v.toObject()) && !other.peaks.isEmpty();   // the user's choice comes first
        (*models)[m.region] = swap ? other : m;
        if (others && !other.peaks.isEmpty()) (*others)[m.region] = swap ? m : other;
    }
    if (error->isEmpty() && models->isEmpty()) *error = texts::noComponents();
    return error->isEmpty();
}

bool loadFits(const QString &path, QVector<Sample> *samples, QString *error) {
    QJsonObject o;
    if (!open(path, &o, error)) return false;
    if (o["samples"].toArray().isEmpty()) { *error = texts::noSamples(); return false; }
    for (const QJsonValue &v : o["samples"].toArray()) {
        Sample s;
        s.name = v.toObject()["sample"].toString();
        s.file = path.section('/', -1);
        const QJsonObject wide = v.toObject()["survey"].toObject();
        const QVector<double> we = list(wide["binding_energy"]), wy = list(wide["cps_by_transmission"]);
        for (int i = 0; i < std::min(we.size(), wy.size()); ++i) s.survey << qMakePair(we[i], wy[i]);
        for (const QJsonValue &l : wide["labels"].toArray()) s.surveyLabels << l.toString();
        for (const QJsonValue &w : v.toObject()["regions"].toArray()) {
            const QJsonObject r = w.toObject(), d = r["data"].toObject();
            Region g;
            g.name = r["region"].toString(), g.path = path;
            g.be = list(d["binding_energy"]), g.spec = list(d["cps"]), g.trans = list(d["transmission"]);
            g.exposure = num(d["seconds_per_point"]), g.correction = num(d["charge_correction"]), g.photon = num(d["photon_energy"]);
            if (g.be.size() < 5 || g.spec.size() != g.be.size()) { s.skipped << texts::noData(g.name); continue; }
            // the step of the file it came from, to the last digit (Region::lumps rounds 0.25 eV / step); files saved before
            // 0.3.5: from the energies, as before
            g.step = num(d["energy_step"]) > 0 ? num(d["energy_step"]) : std::abs(g.be.last() - g.be.first()) / (g.be.size() - 1);
            for (double t : g.trans) g.transMissing += !(t > 0);
            Fit f;
            if (r["result"].toObject()["fitted"].toBool()) {   // the curves again from the saved values
                Model m = modelFromJson(otherChosen(r) ? r["alternative"].toObject() : r, error);
                if (!error->isEmpty()) return false;
                for (Peak &k : m.peaks) for (Param &p : k.p) p.fixed = true, p.tie.clear(), p.known = NAN;
                for (Param &p : m.back.p) p.fixed = true;
                f = fitRegion(g, m);
            }
            Region back = toRegion(g, f);
            back.others.clear();   // from the file: the values were held here, so their uncertainty is only there
            for (const QJsonValue &v : r["other_lines_fitted"].toArray()) {
                const QJsonObject q = v.toObject();
                back.others << Region::Other{q["line"].toString(), q["area_by_transmission"].toDouble(), num(q["uncertainty"])};
            }
            back.doubt = r["others_describe_signal_alone"].toBool() && !back.others.isEmpty();
            if (const QJsonObject said = r["result"].toObject()["answers"].toObject()["amounts"].toObject(); f.ok && !said.isEmpty()) {   // the amount, too
                const QString v = said["verdict"].toString();
                using U = Region::Said::Use;
                const U use = v == texts::heading(Topic::Amounts, Verdict::Good) ? U::Report : v == texts::heading(Topic::Amounts, Verdict::Range) ? U::Range
                            : v == texts::heading(Topic::Amounts, Verdict::DoNotUse) ? U::Not : v == texts::heading(Topic::Amounts, Verdict::Check) ? U::Check : U::None;
                back.amount = {use, said["text"].toString(), said["remedy"].toString()};
                static const QRegularExpression span(QStringLiteral("Report ([0-9.]+) to ([0-9.]+) at\\.%"));
                if (const auto m = span.match(back.amount.todo); use == U::Range && m.hasMatch()) back.amount.from = m.captured(1).toDouble(), back.amount.to = m.captured(2).toDouble();
                else if (use == U::Range) back.amount.use = U::None;
            }
            if (const QJsonObject said = r["result"].toObject()["answers"].toObject()["species"].toObject(); f.ok && !said.isEmpty())   // the checks say what the Fit page says
                if (const QString v = said["verdict"].toString(); v != texts::heading(Topic::Species, Verdict::None)) {
                    const bool good = v == texts::heading(Topic::Species, Verdict::Good) || v == texts::heading(Topic::Species, Verdict::Several) || v == QLatin1String("Several compounds fit");   // alternatives: a remark at the species, no verdict (0.2 files wrote the last)
                    if (!good || (!said["text"].toString().isEmpty() && said["text"].toString() != texts::named())) back.names = {said["text"].toString(), good ? QString() : said["remedy"].toString(), v == texts::heading(Topic::Species, Verdict::DoNotUse), good, good && v != texts::heading(Topic::Species, Verdict::Good)};
                }
            s.regions << back;
        }
        if (!s.regions.isEmpty()) *samples << s;
    }
    return true;
}

struct Together { QVector<int> peaks; double area = 0, err = NAN, at = NAN, atErr = NAN; };
QVector<Together> together(const Fit &g) {   // the sums of components that cannot be separated
    QVector<Together> out;
    const auto &ps = g.model.peaks;
    for (int q = 1; q <= ps.size(); ++q) {
        Together s;
        double var = 0, at = 0;
        for (int i = 0; i < ps.size(); ++i) {
            if (ps[i].group != q) continue;
            s.peaks << numberOf(g, i), s.area += ps[i].p[Area].value, at += ps[i].at;
            for (int j = 0; j < ps.size(); ++j) if (ps[j].group == q && !g.areaCov.isEmpty()) var += g.areaCov[i][j];
        }
        if (s.peaks.size() < 2) continue;
        std::sort(s.peaks.begin(), s.peaks.end());
        s.err = var > 0 ? std::sqrt(var) : NAN, s.at = at, s.atErr = NAN;   // needs the uncertainties of the other lines: not given
        out << s;
    }
    return out;
}

QVector<int> byEnergy(const Fit &f) {
    QVector<int> at;
    for (int i = 0; i < f.model.peaks.size(); ++i) at << i;
    auto be = [&](int i) { const Peak &k = f.model.peaks[i]; return std::isfinite(k.top) ? k.top : k.p[Centre].value; };
    std::stable_sort(at.begin(), at.end(), [&](int a, int b) { const bool x = f.model.peaks[a].added, y = f.model.peaks[b].added; return x != y ? y : be(a) < be(b); });
    return at;
}
QVector<int> onlyIn(const Fit &big, const Fit &small) {
    const auto &ps = big.model.peaks;
    QVector<int> left;
    for (int i = 0; i < ps.size(); ++i) left << i;
    for (const Peak &g : small.model.peaks) {
        int same = -1;
        for (int i : left) if (const double d = std::abs(g.top - ps[i].top); ps[i].line == g.line && d < 0.5 * g.topFwhm && (same < 0 || d < std::abs(g.top - ps[same].top))) same = i;
        if (same < 0) return {};
        left.removeOne(same);
    }
    return left;
}
int numberOf(const Fit &f, int peak) { return int(byEnergy(f).indexOf(peak)) + 1; }

namespace {
QString countedAs(const Peak &k) {   // the line; a name of the user's own stays
    static const QRegularExpression number(QStringLiteral("^( \\d+| \\(\\d+\\))?$"));
    return k.name.startsWith(k.line) && number.match(k.name.mid(k.line.size())).hasMatch() ? k.line : k.name;
}
QString atText(const Foreign &o, double at, double err, const QString &own) {   // two cells: at.% and its ±
    return o.same ? texts::inLine(own) + QLatin1Char('\t') : std::isfinite(at) ? unc(at, err, 1) : texts::noNumber() + QLatin1Char('\t');
}
QString list(const Fit &f, const QVector<int> &n) { QStringList t; for (int i : n) t << QStringLiteral("%1 (%2 eV)").arg(QString::number(i), fixed(f.model.peaks[byEnergy(f)[i - 1]].top, 1)); return t.join(QStringLiteral(" + ")); }
}  // namespace

static QString limitText(double most) { return std::isfinite(most) ? QStringLiteral("< ") + fixed(most, 1) : texts::noNumber(); }
QString table(const SampleFit &f) {
    QString t = f.sample + QLatin1Char('\n') + texts::tableHead() + QLatin1Char('\n');
    if (const QString of = partOnly(f); !of.isEmpty()) t.replace(QStringLiteral("\tat.%\t"), QStringLiteral("\tat.% of ") + of + QLatin1Char('\t'));
    for (int i = 0; i < f.data.size(); ++i) {
        const Fit &g = f.fits[i].fit;
        const QString name = f.data[i].name, chi = texts::chiValue(g.chi2r);
        const bool lost = lostBy(f, i) > 0, miss = g.misses(), none = noneDetected(g, base(name));   // miss: the peaks are not those of the data: no ± and no amount of a single one
        if (!g.ok) {
            t += name + QLatin1Char('\t') + g.problem + QLatin1Char('\n');
            continue;
        }
        auto shift = [](double x) { return std::isfinite(x) ? fixed(x, 0) : QString(); };
        int own = 0;
        const QVector<Foreign> others = foreign(f, i, g);
        for (int j : byEnergy(g)) {
            const Peak &k = g.model.peaks[j];
            own += k.line == base(name);
            const Foreign elsewhere = countedElsewhere(g, base(name));
            const bool with = k.line == base(name) && !g.countedWith.isEmpty();
            const auto of = std::find_if(others.cbegin(), others.cend(), [&](const Foreign &x) { return x.line == k.line; });
            const bool away = of != others.cend();
            t += QStringList{name, QString::number(numberOf(g, j)), countedAs(k), unc(k.top, miss ? NAN : k.p[Centre].err, 2), unc(k.topFwhm, miss ? NAN : k.p[Fwhm].err, 2), unc(k.p[Area].value, miss ? NAN : k.p[Area].err, 0),
                             shift(k.backShift), lost && !miss && std::isfinite(k.at) ? texts::noNumber() + QLatin1Char('\t') : miss || (noArea(k) && !away) ? unc(NAN, NAN, 1) : away ? atText(*of, of->atOf(g, j), of->atErrOf(g, j), base(name)) : k.line == notAssigned() ? texts::notCounted() + QLatin1Char('\t') : none && k.line == base(name) && std::isfinite(k.at) && std::isfinite(k.atErr) ? limitText(upperLimit(g, k)) + QLatin1Char('\t') : with ? unc(elsewhere.atOf(g, j), elsewhere.atErrOf(g, j), 1) : unc(k.at, k.atErr, 1), chi, k.line == base(name) ? k.suggestion : peakText(f, i, g, j).assignment}.join('\t') + QLatin1Char('\n');
        }
        if (!miss) for (const Together &q : together(g))
            t += QStringList{name, list(g, q.peaks), QString(), unc(NAN, NAN, 2), unc(NAN, NAN, 2), unc(q.area, q.err, 0), QString(), lost ? texts::noNumber() + QLatin1Char('\t') : unc(q.at, q.atErr, 1), chi, partlyCharged(g.model) ? texts::oneSpecies() : texts::sumOnly()}.join('\t') + QLatin1Char('\n');
        if (own > 1 || own < g.model.peaks.size() || !g.countedWith.isEmpty())
            t += QStringList{name, QString(), g.countedWith.isEmpty() ? texts::lineTotal(base(name)) : texts::foreignTotal(base(name), g.countedWith), unc(NAN, NAN, 2), unc(NAN, NAN, 2), unc(g.total, miss ? NAN : g.totalErr, 0), shift(g.backShift), lost ? texts::notReported() + QLatin1Char('\t') : g.countedWith.isEmpty() ? (none && std::isfinite(g.atErr) ? limitText(upperLimit(g)) + QLatin1Char('\t') : unc(g.at, miss ? NAN : g.atErr, 1)) : unc(g.withAt, g.withErr, 1), chi, g.countedWith.isEmpty() ? QString() : texts::countedWith(g.countedWith)}.join('\t') + QLatin1Char('\n');
        for (const Foreign &o : others)
            if (!o.same) t += QStringList{name, QString(), texts::foreignTotal(o.line, o.from), unc(NAN, NAN, 2), unc(NAN, NAN, 2), unc(o.area, miss ? NAN : o.areaErr, 0), QString(), lost && o.counted ? texts::noNumber() + QLatin1Char('\t') : atText(o, o.at, miss && o.counted ? NAN : o.atErr, base(name)), chi, QString()}.join('\t') + QLatin1Char('\n');
    }
    return t;
}

static int components(const Fit &f) { return int(f.model.peaks.size()); }
bool noArea(const Peak &k) {
    const Param &a = k.p[Area];
    return !k.under && a.atLimit && !a.fixed && !(a.priorErr > 0) && std::abs(a.lo) < 1e-9 && a.value < 1e-5;   // tolerance of the limit: 1e-6
}
bool notDetected(const Peak &k) { return noArea(k) || (k.p[Area].err > 0 && k.p[Area].value < 3 * k.p[Area].err); }
static bool noPeak(const Proposal &p) { return !p.fit.ok && !p.signal && std::isfinite(p.limit); }   // measured, and nothing above the noise
static QString cf2InCarbon(const SampleFit &s, const Fit &f, double *most = nullptr);
Evidence evidence(const SampleFit &s, int region, const Peak &k, const QString &compound, double shift, QStringList *lines, double part) {
    Evidence e = Evidence::NoWord;
    QMap<QString, double> fac;   // the sample's factors and its first lines measured alone, when needed
    QSet<QString> single;
    const auto &lib = speciesLibrary();
    const auto sp = std::find_if(lib.cbegin(), lib.cend(), [&](const SpeciesRef &r) { return compound == QString::fromUtf8(r.name); });
    if (sp == lib.cend()) return e;
    int here = 0;
    for (const SpeciesSite &t : sp->sites) if (k.line == QLatin1String(t.line)) here = std::max(here, t.n);
    for (const SpeciesSite &t : sp->sites) {
        const QString there = QLatin1String(t.line);
        if (!t.trigger || there == k.line || texts::element(there) == texts::element(k.line) || (t.n == 0 && there != QLatin1String("P 2p"))) continue;   // energies that other compounds share say nothing
        for (int i = 0; i < s.data.size(); ++i) {
            const Region &r = s.data[i];
            const Proposal &p = s.fits[i];
            const Fit &g = p.fit;
            if (i == region || r.name != there || r.be.isEmpty() || p.undecided || p.totalOnly || (g.ok ? g.misses() || partlyCharged(g.model) : !noPeak(p))) continue;
            const auto [from, to] = std::minmax_element(r.be.cbegin(), r.be.cend());
            if (*from > t.lo + shift - 1 || *to < t.hi + shift + 1) continue;   // not measured there
            double limit = p.limit;
            if (!g.ok) {   // that one is for the area found, which chance can make small: at least what the noise there allows
                double var = 0;
                for (int j = 1; j < r.be.size(); ++j) if (r.be[j] - shift > t.lo - 1 && r.be[j] - shift < t.hi + 1) var += std::pow(r.spec[j] - r.spec[j - 1], 2) / 2;
                limit = std::max(limit, 2 * 3 * std::sqrt(var) * std::abs(r.be[1] - r.be[0]));
            }
            if (g.ok) {
                bool seen = false, open = false;
                double var = 0;
                for (const Peak &q : g.model.peaks) {
                    const double be = q.top - shift;
                    if (q.line == there && be >= t.lo && be <= t.hi && !notDetected(q)) seen = true;
                    else if (be > t.lo - std::max(0.5, q.topFwhm / 2) && be < t.hi + std::max(0.5, q.topFwhm / 2)) open = true;   // one could hide under this peak
                }
                if (seen) { if (lines) *lines << there; if (e == Evidence::NoWord) e = Evidence::Seen; continue; }
                if (open || g.be.size() < 3) continue;
                const auto [low, high] = std::minmax_element(g.be.cbegin(), g.be.cend());
                if (*low > t.lo + shift - 1 || *high < t.hi + shift + 1) continue;   // outside the range fitted: too few points for a limit
                for (int j = 0; j < g.be.size(); ++j) if (g.be[j] - shift > t.lo - 1 && g.be[j] - shift < t.hi + 1) var += g.noise.value(j) * g.noise.value(j);
                limit = var > 0 ? 2 * 3 * std::sqrt(var) * std::abs(g.be[1] - g.be[0]) : NAN;   // 3 sigma of the counts there, twice for the background
            }
            if (confirmed() && compound == QString::fromUtf8(confirmed()->name) && k.line == QLatin1String("F 1s") && there == QLatin1String("C 1s")) {   // the limit that the text gives
                double most = NAN;
                cf2InCarbon(s, s.fits[region].fit, &most);
                limit = std::fmin(limit, most);
            }
            // the peak it must have there when it is only a part of this one; without a formula one atom for six (PF6)
            const double ratio = here > 0 && t.n > 0 ? double(t.n) / here : 1.0 / 6;
            if (fac.isEmpty()) { const Sample all = toSample(s); fac = sampleFactors(all), single = aloneLines(all); }   // this line's factor as Quantify takes it
            // (a user's first-line factor alone is one); `there` is not measured: whole
            if (!fac.contains(k.line) || !rsf().contains(there) || !std::isfinite(k.areaT)) continue;
            // a first line measured alone: its own factor on its own area, of a doublet model (ratio > 0) area / (1 + ratio) (setAmounts)
            const double own = fac[k.line] * (k.ratio > 0 && single.contains(k.line) ? 1 + k.ratio : 1);
            if (part * k.p[Area].value / own * ratio * rsf()[there] > limit) e = Evidence::Excluded;
        }
    }
    return e;
}
QStringList wouldDecide(const SampleFit &s, int region, const QString &names) {
    QStringList out;
    const QString line = base(s.data[region].name);
    for (const QString &name : names.split(QStringLiteral(" or ")))
        for (const SpeciesRef &r : speciesLibrary()) {
            if (name.section(QStringLiteral(" ("), 0, 0) != QString::fromUtf8(r.name).section(QStringLiteral(" ("), 0, 0)) continue;
            for (const SpeciesSite &t : r.sites)
                if (const QString there = QLatin1String(t.line); t.trigger && (t.n > 0 || there == QLatin1String("P 2p")) && texts::element(there) != texts::element(line) && !out.contains(there)
                    && std::none_of(s.data.cbegin(), s.data.cend(), [&](const Region &d) { return d.name == there; })) out << there;   // every line that evidence() can exclude it with
        }
    return out;
}
QStringList unmeasured(const SampleFit &s) {
    QStringList out, in;
    for (const Proposal &p : s.fits) if (p.fit.ok) for (const Peak &k : p.fit.model.peaks) if (std::isfinite(k.at)) in << texts::element(k.line);
    if (!in.isEmpty()) for (int i = 0; i < s.data.size(); ++i)
        if (const QString &n = s.data[i].name; !s.fits[i].fit.ok && (s.fits[i].signal || s.fits[i].cut) && !in.contains(texts::element(n)) && !out.contains(n)) out << n;
    return out;
}
// the survey covers this line and shows nothing there, not even one part in a hundred of what it shows of the lines that were measured
static bool noneInSurvey(const SampleFit &s, const QString &line) {
    struct Net { double area = NAN, err = NAN; };
    const auto net = [&](double lo, double hi) {   // above a straight line between the counts on both sides
        Net out;
        double a = 0, b = 0, sum = 0, var = 0, last = NAN;
        int na = 0, nb = 0, n = 0;
        for (const auto &[e, y] : s.survey) {
            if (e >= lo - 5 && e < lo) a += y, ++na;
            else if (e > hi && e <= hi + 5) b += y, ++nb;
            else if (e >= lo && e <= hi) { sum += y, ++n; if (std::isfinite(last)) var += (y - last) * (y - last) / 2; last = y; }
        }
        if (na < 3 || nb < 3 || n < 8) return out;
        const double step = (hi - lo) / n, one = var / (n - 1);   // of one point
        out.area = (sum - n * (a / na + b / nb) / 2) * step, out.err = step * std::sqrt(one * (n + n * double(n) / 4 * (1. / na + 1. / nb)));
        return out;
    };
    const auto window = [](double be) { return std::pair{be - 6, be + 8}; };   // charging moves the lines of a survey by some eV
    if (!rsf().contains(line)) return false;
    const auto [lo, hi] = window(line == QLatin1String("C 1s") ? 285 : 531.5);
    const Net here = net(lo, hi);
    if (!std::isfinite(here.area) || here.area > 3 * here.err) return false;
    double all = 0;
    for (int i = 0; i < s.fits.size(); ++i) {
        const Fit &f = s.fits[i].fit;
        const QString own = base(s.data[i].name);
        const Peak *big = nullptr;
        if (f.ok) for (const Peak &k : f.model.peaks) if (k.line == own && std::isfinite(k.at) && (!big || k.p[Area].value > big->p[Area].value)) big = &k;
        if (!big || !rsf().contains(own)) continue;
        const auto [l, h] = window(big->top);
        if (const Net n = net(l, h); n.area > 3 * n.err) all += n.area / rsf()[own];   // the survey holds the whole doublet: the whole factor
    }
    return (std::max(0., here.area) + 3 * here.err) / rsf()[line] < 0.01 * all;
}
bool clearlySeen(const Fit &f, const QString &line) {
    return f.ok && f.residualNoise > 0 && f.total >= 10 * f.residualNoise && std::all_of(f.model.peaks.cbegin(), f.model.peaks.cend(), [&](const Peak &k) { return k.line == line; });
}
static bool limitSays(const Fit &f, double area, double at) {   // of a line in noise alone the limit is always many times the value, and good
    double all = 0;
    bool any = false;
    for (const Peak &k : f.model.peaks) all += k.p[Area].value, any = any || k.p[Area].value >= 3 * k.p[Area].err;
    return !(at > 50) && !(any && area > 2 * all);
}
double upperLimit(const Fit &f, const Peak &k) { const double most = k.at + 3 * k.atErr; return limitSays(f, k.p[Area].value + 3 * k.p[Area].err, most) ? most : NAN; }
double upperLimit(const Fit &f) {
    const double area = f.total + 3 * f.totalErr, at = std::isfinite(f.at) ? f.at + 3 * f.atErr : NAN;
    return limitSays(f, area, at) ? std::isfinite(f.at) ? at : area : NAN;
}
bool noneDetected(const Fit &f, const QString &line) {
    if (!f.ok || f.misses() || !f.countedWith.isEmpty() || !(f.totalErr > 0) || f.total >= 3 * f.totalErr || clearlySeen(f, line)) return false;
    return std::none_of(f.model.peaks.cbegin(), f.model.peaks.cend(), [&](const Peak &k) { return k.line == line && k.p[Area].value >= 3 * k.p[Area].err; });
}
static QStringList hundred(const SampleFit &s, QStringList *without) {
    QStringList in;
    bool c = false, o = false;
    for (const Region &r : s.data) c = c || base(r.name) == QLatin1String("C 1s"), o = o || base(r.name) == QLatin1String("O 1s");
    for (const Proposal &p : s.fits) if (p.fit.ok) for (const Peak &k : p.fit.model.peaks) if (const QString e = texts::element(k.line); std::isfinite(k.at) && !in.contains(e)) in << e;
    if (!c && !noneInSurvey(s, QStringLiteral("C 1s"))) *without << QStringLiteral("C");
    if (!o && !noneInSurvey(s, QStringLiteral("O 1s"))) *without << QStringLiteral("O");
    return in;
}
QString partOnly(const SampleFit &s) {
    QStringList without;
    const QStringList in = hundred(s, &without);
    return in.size() < 2 || without.isEmpty() ? QString() : in.join(QStringLiteral(", "));   // of one element alone there are no at.%
}
QString measured100(const SampleFit &s) {
    QStringList without;
    const QStringList in = hundred(s, &without);
    return in.isEmpty() ? QString() : texts::hundred(in, without);
}
static QString elementsOf(const Fit &f);
QString footer(const SampleFit &s) {
    QStringList without;
    const QStringList in = hundred(s, &without);
    QStringList with;
    QStringList why;   // the lines that make the at.% unfit for a report
    QString lost;
    bool holds = false, shaken = false;
    for (int i = 0; i < s.fits.size(); ++i) {
        const Fit &f = s.fits[i].fit;
        if (lostBy(s, i) > 0) lost += elementsOf(f), why << (f.misses() ? texts::s("%1 fit misses the data") : texts::s("see %1")).arg(s.data[i].name);
        else if (f.ok && std::isfinite(f.at)) (shakenBy(s, i).more ? shaken : holds) = true;
    }
    for (const QString &e : in) {
        if (lost.contains(QLatin1Char(' ') + e + QLatin1Char(' '))) { with << e + QLatin1Char(' ') + texts::noNumber(); continue; }
        double at = 0, var = 0;
        bool none = false;
        for (const Proposal &p : s.fits) if (p.fit.ok) for (const Peak &k : p.fit.model.peaks) if (texts::element(k.line) == e && std::isfinite(k.at)) at += k.at;
        for (int i = 0; i < s.data.size(); ++i) if (const Fit &f = s.fits[i].fit; f.ok && texts::element(s.data[i].name) == e && std::isfinite(f.at) && noneDetected(f, base(s.data[i].name)) && std::isfinite(f.atErr)) var = upperLimit(f), none = true;
        with << e + QLatin1Char(' ') + (none ? limitText(var) : fixed(at, 1));
    }
    if ((holds || !shaken) && with.filter(texts::noNumber()).size() != with.size()) why.clear();   // the others hold
    if (const QStringList causes = why.filter(QStringLiteral(" fit misses the data")); !causes.isEmpty()) why = causes;   // the others follow from them
    QStringList not1;   // empty: none of them is to be reported; else the others are "Check first", with their range
    if (!why.isEmpty() && shaken) for (const QString &e : in) if (lost.contains(QLatin1Char(' ') + e + QLatin1Char(' '))) not1 << e;
    const QString note = why.isEmpty() ? shakenNote(s) : QString();
    return note + (note.isEmpty() ? QString() : QStringLiteral(" ")) + texts::footer(with, without, rsfName(), why.join(QStringLiteral(", ")), not1);
}

static bool oneName(const QString &s) {   // a single compound, and no remark
    return !s.isEmpty() && s != QLatin1String("?") && !s.contains(QLatin1String(" or ")) && std::any_of(speciesLibrary().cbegin(), speciesLibrary().cend(), [&](const SpeciesRef &r) { return s.startsWith(QString::fromUtf8(r.name)); });
}
// a peak below 3 sigma whose upper limit is told
static bool limited(const Proposal &p, int i) {
    const Peak &k = p.fit.model.peaks[i];
    return !p.undecided && k.suggestion == texts::notDetected() && !noArea(k) && std::isfinite(k.at) && std::isfinite(k.atErr);
}
Notes notes(const QString &line, const Proposal &p) {
    Notes t = p.notes;
    if (!p.fit.ok) return t;
    const Fit &f = p.fit;
    const auto &ps = f.model.peaks;
    if (f.misses()) t.prepend(texts::misfitSpecies(line)), t.prepend(texts::misfit(line, f.chi2r));
    else if (f.chi2r > Misfit) t.prepend(texts::smallMisfit(line, f.chi2r));
    if (std::isfinite(f.leaves)) {
        Note n = texts::leaves(line, f.leaves);
        if (f.misses()) n.remedy.clear();   // the advice on the misfit has it
        t.insert(f.chi2r > Misfit ? 1 : 0, n);
    }
    if (f.misses() || f.totalDoubtful()) t << texts::misfitAmounts(line, texts::offPercent(f), f.at);   // one number for the error, the larger one
    if (f.areaCov.isEmpty()) t << texts::singular(line);
    if (!partlyCharged(f.model) && !f.misses()) for (const Together &q : together(f)) {
        QStringList most;   // one instruction for the group: a member's limit stands beside the sum
        for (int i : byEnergy(f)) if (q.peaks.contains(numberOf(f, i)) && limited(p, i)) most << texts::atMost(numberOf(f, i), upperLimit(f, ps[i]));
        t << texts::together(line, q.peaks, q.area, q.err, most);
    }
    for (int i : byEnergy(f)) {
        if (noArea(ps[i]) && ps[i].line == base(line)) { t << texts::noArea(line, numberOf(f, i), ps[i].top); continue; }   // its energy and width say nothing then
        for (int q = 0; q < NParam; ++q)
            if (const Param &x = ps[i].p[q]; x.atLimit && x.tie.isEmpty() && !(x.priorErr > 0)) t << texts::atLimit(line, numberOf(f, i), texts::parameter(q), q == Centre || q == Fwhm || q == Area);
    }
    if (p.undecided) {
        const Fit &o = p.other;
        QStringList s, shares;
        QVector<int> about;
        QVector<const Peak *> met;
        int own = 0;   // the 3p line of another element is in both
        const auto counts = [](const Peak &k) { return !k.under && !std::isfinite(k.p[Area].prior); };   // nor the part of a peak that is Na KLL
        for (const Peak &k : ps) own += counts(k);
        for (int i : byEnergy(o)) if (counts(o.model.peaks[i])) s << fixed(o.model.peaks[i].top, 1);
        // the peaks that only the larger model has: a twentieth of the line or less, while no other peak changes by more than that
        QStringList tiny;
        const Fit &big = o.model.peaks.size() > ps.size() ? o : f, &small = &big == &o ? f : o;
        double part = 0, var = 0;
        QVector<int> extra = onlyIn(big, small), shown;   // shown: their numbers, when this model has them
        std::sort(extra.begin(), extra.end(), [&](int a, int b) { return numberOf(big, a) < numberOf(big, b); });
        for (int i : extra) {
            if (&big == &f) shown << numberOf(f, i);
            const Param &a = big.model.peaks[i].p[Area];
            tiny << fixed(big.model.peaks[i].top, 1), part += a.value / big.total, var += a.err * a.err;
        }
        bool hold = !tiny.isEmpty() && part <= 0.05 && var > 0;
        for (const Peak &k : small.model.peaks) {
            double near = 1;
            for (const Peak &g : big.model.peaks) if (g.line == k.line && std::abs(g.top - k.top) < 0.5 * k.topFwhm) near = std::min(near, std::abs(g.p[Area].value / big.total - k.p[Area].value / small.total));
            hold = hold && (k.line != base(line) || near <= 0.05);
        }
        if (!hold) tiny.clear(), shown.clear();
        t << texts::undecided(line, own, f.chi2r, int(s.size()), o.chi2r, s.join(QStringLiteral(", ")));
        if (hold) t.last().remedy.clear(), t << texts::tiny(line, int(s.size()), tiny, shown, 100 * part, part * big.total / std::sqrt(var));
        for (int i : byEnergy(f)) {   // the same peak in the other model: the nearest, within half its width
            const Peak &k = ps[i], *same = nullptr;
            if (k.line != base(line)) continue;
            for (const Peak &g : o.model.peaks) if (g.line == k.line && std::abs(g.top - k.top) < 0.5 * k.topFwhm && (!same || std::abs(g.top - k.top) < std::abs(same->top - k.top))) same = &g;
            if (noArea(k)) { if (same) met << same; continue; }
            if (!same && !tiny.isEmpty()) continue;   // not to be reported
            about << numberOf(f, i);
            if (k.suggestion == texts::notDetected()) { shares << texts::shareNot(texts::s("Peak %1").arg(numberOf(f, i)), k.top, k.p[Area].value / k.p[Area].err, upperLimit(f, k)); if (same) met << same; continue; }
            if (same) shares << texts::share(numberOf(f, i), 100 * k.p[Area].value / f.total, 100 * same->p[Area].value / o.total), met << same;
            else shares << texts::shareOne(texts::s("Peak %1").arg(numberOf(f, i)), k.top, 100 * k.p[Area].value / f.total);
        }
        if (tiny.isEmpty()) for (int i : byEnergy(o))   // and those that only the other model has
            if (const Peak &g = o.model.peaks[i]; g.line == base(line) && !met.contains(&g) && !noArea(g)) {
                if (g.suggestion == texts::notDetected()) shares << texts::shareNot(texts::s("A peak"), g.top, g.p[Area].value / g.p[Area].err, upperLimit(p.other, g));
                else shares << texts::shareOne(oneName(g.suggestion) ? g.suggestion : texts::s("A peak"), g.top, 100 * g.p[Area].value / o.total);
            }
        const double change = std::abs(o.total / f.total - 1);
        t << texts::undecidedTotal(line, 100 * change, change > std::max(0.05, f.totalErr / f.total), change <= f.totalErr / f.total,
                                    std::isfinite(f.at) ? 100 * f.at * o.total / (f.at * o.total + (100 - f.at) * f.total) : o.total, std::isfinite(f.at));
        if (!f.misses()) t << texts::undecidedShares(line, shares, about, !tiny.isEmpty(), shown);
    }
    else if (p.suffices) {
        QStringList at;
        double most = 0;
        for (int i : onlyIn(p.other, f)) {
            const Peak &k = p.other.model.peaks[i];
            at << fixed(k.top, 1), most += upperLimit(p.other, k);
        }
        const auto own = std::count_if(ps.cbegin(), ps.cend(), [](const Peak &k) { return !k.under && !std::isfinite(k.p[Area].prior); });
        t << texts::suffices(line, int(own), at, most);
        QStringList shares;
        bool depends = false;
        for (int i : byEnergy(f)) {
            const Peak &k = ps[i], *same = nullptr;
            if (k.line != base(line) || noArea(k)) continue;
            for (int j : onlyIn(p.other, f))
                if (const Peak &q = p.other.model.peaks[j]; std::abs(q.top - k.top) < 0.5 * (q.topFwhm + k.topFwhm)) depends = depends || q.p[Area].value + 3 * q.p[Area].err > 0.2 * k.p[Area].value;
            for (const Peak &g : p.other.model.peaks) if (g.line == k.line && std::abs(g.top - k.top) < 0.5 * k.topFwhm && (!same || std::abs(g.top - k.top) < std::abs(same->top - k.top))) same = &g;
            if (same) shares << texts::share(numberOf(f, i), 100 * k.p[Area].value / f.total, 100 * same->p[Area].value / p.other.total);
        }
        if (depends && shares.size() > 1 && !f.misses()) t << texts::sharesDepend(line, int(own), at, shares);
    }
    QSet<int> summed;
    if (!partlyCharged(f.model) && !f.misses()) for (const Together &q : together(f)) for (int n : q.peaks) summed << n;
    QVector<int> open;   // no limit can be told: one remark for all of them
    QStringList where;
    for (int i : byEnergy(f)) if (limited(p, i) && !summed.contains(numberOf(f, i)) && !std::isfinite(upperLimit(f, ps[i]))) open << numberOf(f, i), where << fixed(ps[i].top, 1);
    if (open.size() > 1) t << texts::noLimits(line, open, where);
    for (int i : byEnergy(f)) if (const Peak &k = ps[i]; limited(p, i) && !summed.contains(numberOf(f, i)) && !(open.size() > 1 && open.contains(numberOf(f, i)))) t << texts::upperLimit(line, numberOf(f, i), k.top, k.p[Area].value / k.p[Area].err, upperLimit(f, k));
    if (f.atHigh - f.atLow > 5 && f.atHigh > 3 * f.atLow) t << texts::notDetermined(line, f.atLow, f.atHigh);
    else if (!std::isfinite(f.backShift)) t << texts::backgroundOpen(line);
    else if (backgroundMatters(f)) {
        const bool at = std::isfinite(f.at) && std::isfinite(f.atErr);
        const double err = at ? f.atErr : std::isfinite(f.totalErr) ? f.totalErr : 0;
        t << texts::background(line, (at ? f.atLow : f.low) - err, (at ? f.atHigh : f.high) + err, at);
    }
    return t;
}

QVector<Expected> expected(const SampleFit &s, int region) {
    QVector<Expected> out;
    const Fit &f = s.fits[region].fit;
    const auto &ps = f.model.peaks;
    QMap<int, int> at;   // peak -> its line in out
    if (!f.ok) return out;
    auto add = [&](int i, int e, double area, double err) {
        at[i] = e, out[e].peaks << numberOf(f, i);
        out[e].area += area, out[e].err += err, out[e].fitted += ps[i].p[Area].value;   // one source: the errors add
    };
    for (int i = 0; i < ps.size(); ++i) {
        const Param &a = ps[i].p[Area];
        if (!std::isfinite(a.prior)) continue;
        const QString from = a.tieRegion.isEmpty() ? ps[i].from : a.tieRegion;
        int e = 0;
        while (e < out.size() && !(out[e].line == ps[i].line && out[e].from == from)) ++e;
        if (e == out.size()) out << Expected{ps[i].line, from, 0, 0, 0, NAN, false, false, {}};
        add(i, e, a.prior, a.priorErr);
    }
    for (int i = 0; i < ps.size(); ++i)   // a second state follows the first
        if (const Param &a = ps[i].p[Area]; !at.contains(i) && !a.tie.isEmpty() && a.tieRegion.isEmpty())
            for (int j = 0; j < ps.size(); ++j)
                if (ps[j].name == a.tie && std::isfinite(ps[j].p[Area].prior)) { add(i, at[j], a.by * ps[j].p[Area].prior, a.by * ps[j].p[Area].priorErr); break; }
    for (int e = 0; e < out.size(); ++e) {
        double var = 0;
        for (auto i = at.cbegin(); i != at.cend(); ++i) for (auto j = at.cbegin(); j != at.cend(); ++j)
            if (i.value() == e && j.value() == e && !f.areaCov.isEmpty()) var += f.areaCov[i.key()][j.key()];
        if (var > 0) out[e].fittedErr = std::sqrt(var);
        std::sort(out[e].peaks.begin(), out[e].peaks.end());
        out[e].differs = std::abs(out[e].fitted - out[e].area) > 2 * out[e].err;
        for (int i = 0; i < s.data.size(); ++i) if (s.data[i].name == out[e].from) out[e].misses = s.fits[i].fit.ok && (s.fits[i].fit.misses() || s.fits[i].fit.sumDoubtful());
    }
    return out;
}

static QString element(const QString &line) { return texts::element(line); }
// is this F 1s peak the compound that C 1s confirms, and nothing else? The other compounds at its energy must miss their peak in another measured line; without: which and where
static bool onlyConfirmed(const SampleFit &s, const QString &names, QStringList *without) {
    const SpeciesRef *rule = confirmed();
    if (!rule) return false;
    bool it = false;
    for (const QString &name : names.split(QStringLiteral(" or "))) {
        if (name.startsWith(QString::fromUtf8(rule->name))) { it = true; continue; }
        QString missing;
        for (const SpeciesRef &r : speciesLibrary()) {
            if (name != QString::fromUtf8(r.name)) continue;
            for (const SpeciesSite &t : r.sites)
                for (int i = 0; t.trigger && t.n > 0 && i < s.data.size(); ++i) {
                    const auto &be = s.data[i].be;
                    if (s.data[i].name == QLatin1String(t.line) && noPeak(s.fits[i]) && *std::min_element(be.cbegin(), be.cend()) < t.lo - 1 && *std::max_element(be.cbegin(), be.cend()) > t.hi + 1) missing = s.data[i].name;
                }
        }
        if (missing.isEmpty()) return false;
        *without << texts::noneOf(name, missing);
    }
    return it;
}
// undecided: the peak that only one model has, its first compound in the library, and whether the other lines of that compound have their peak
static QStringList elsewhere(const SampleFit &s, int region, QString *link, bool *decides) {
    QStringList out;
    const Fit &f = s.fits[region].fit, &o = s.fits[region].other, &big = o.model.peaks.size() > f.model.peaks.size() ? o : f, &small = &big == &o ? f : o;
    const Sample now = toSample(s);
    const ChargeRef ref = chargeRef(now);
    if (!std::isfinite(ref.be)) return out;   // no common energy scale
    const QString line = base(s.data[region].name);
    QSet<const Peak *> met;   // each peak of the smaller model has its nearest one in the other, within half its width
    for (const Peak &g : small.model.peaks) {
        const Peak *same = nullptr;
        for (const Peak &k : big.model.peaks) if (k.line == g.line && !met.contains(&k) && std::abs(g.top - k.top) < 0.5 * g.topFwhm && (!same || std::abs(g.top - k.top) < std::abs(g.top - same->top))) same = &k;
        if (same) met << same;
    }
    for (const Peak &k : big.model.peaks) {
        if (k.line != line || met.contains(&k)) continue;
        struct Seen { double at = NAN; QStringList names, missing, places; };
        QMap<int, Seen> seen;   // by line of the sample
        for (const Candidate &c : candidates(line, k.top - ref.shift, measuredElements(now))) {
            const SpeciesRef &sp = speciesLibrary()[c.species];
            const QString name = QString::fromUtf8(sp.name);
            for (const SpeciesSite &t : sp.sites) {
                const QString there = QLatin1String(t.line);
                if (!t.trigger || element(there) == element(line) || (t.n == 0 && there != QLatin1String("P 2p"))) continue;   // energies that other compounds share say nothing
                for (int i = 0; i < s.data.size(); ++i) {
                    const Region &r = s.data[i];
                    const Proposal &p = s.fits[i];
                    const Fit &g = p.fit;
                    if (r.name != there || p.undecided || (g.ok ? g.misses() : !noPeak(p))) continue;
                    const auto [from, to] = std::minmax_element(r.be.cbegin(), r.be.cend());
                    if (r.be.isEmpty() || *from > t.lo + ref.shift - 1 || *to < t.hi + ref.shift + 1) continue;   // not measured there
                    double at = NAN;
                    if (g.ok) for (const Peak &q : g.model.peaks) if (q.line == r.name && q.top - ref.shift >= t.lo && q.top - ref.shift <= t.hi) at = q.top;
                    Seen &o = seen[i];
                    if (std::isfinite(at)) o.at = at, o.names << name;
                    else o.missing << name, o.places << texts::place(name, t.lo + ref.shift, t.hi + ref.shift);
                }
            }
        }
        for (bool there : {true, false})   // at most two lines, those with a peak first
            for (auto i = seen.cbegin(); i != seen.cend(); ++i) {
                if (i->names.isEmpty() == there || out.size() == 2) continue;
                if (out.isEmpty()) *link = s.data[i.key()].name;
                out << (there ? texts::seenIn(s.data[i.key()].name, i->names, i->at, i->missing) : texts::notSeenIn(s.data[i.key()].name, i->places));
            }
        // a peak there that only compounds with this one have decides for the larger model
        for (auto i = seen.cbegin(); i != seen.cend(); ++i) {
            if (i->names.isEmpty()) continue;
            const auto c = candidates(s.data[i.key()].name, i->at - ref.shift, measuredElements(now));
            if (c.isEmpty() || std::any_of(c.cbegin(), c.cend(), [&](const Candidate &x) { return !i->names.contains(QString::fromUtf8(speciesLibrary()[x.species].name)); })) { out << texts::notOnly(); break; }
            out << texts::supports(s.data[i.key()].name, i->names.join(QStringLiteral(" or ")), int(big.model.peaks.size()), line, k.top);
            *decides = true;
            break;
        }
        if (!out.isEmpty()) break;
    }
    return out;
}

QString decides(const SampleFit &s, int region) {
    QString link;
    bool yes = false;
    const QStringList t = elsewhere(s, region, &link, &yes);
    return yes ? t.join(QLatin1Char(' ')) : QString();
}
QString reference(const SampleFit &f) {
    const ChargeRef r = chargeRef(toSample(f));
    return std::isfinite(r.be) ? texts::referenced(r.be, r.libBe, r.shift, r.sp2) : texts::unreferenced(std::any_of(f.data.cbegin(), f.data.cend(), [](const Region &q) { return base(q.name) == QLatin1String("C 1s"); }));
}

double Foreign::shareErr(const Fit &f, int peak) const {
    if (peaks.size() < 2) return 0;
    if (f.areaCov.isEmpty()) return NAN;
    const double x = share(f, peak);
    double var = 0;
    for (int i : peaks) for (int j : peaks) var += ((i == peak) - x) * ((j == peak) - x) * f.areaCov[i][j];
    return std::sqrt(std::max(0., var)) / area;
}
Foreign countedElsewhere(const Fit &f, const QString &line) {
    Foreign o;
    o.line = line, o.from = f.countedWith, o.at = f.withAt, o.atErr = f.withErr, o.area = f.total;
    for (int i : byEnergy(f)) if (f.model.peaks[i].line == line) o.peaks << i;
    return o;
}
static bool restsBadly(const SampleFit &s, int region) {   // on a line that misses its data, and more than a fifth may be wrong, as for every ±
    const Fit &f = s.fits[region].fit;
    const QString line = base(s.data[region].name);
    for (const Expected &e : expected(s, region)) if (e.misses && e.from != line) return (std::isfinite(f.at) ? f.atErr / f.at : f.totalErr / f.total) > 0.2;
    return false;
}
double lostBy(const SampleFit &s, int region) {
    const Fit &f = s.fits[region].fit;
    if (!f.ok || !std::isfinite(f.at)) return 0;
    double by = restsBadly(s, region) ? f.atErr / f.at : 0;
    for (const Note &n : notes(s.data[region].name, s.fits[region])) {
        if (n.topic != Topic::Amounts || n.weight != Weight::DoNotUse) continue;
        by = std::max(by, 1e-6);   // not to be reported for another reason than its size
        if (std::isfinite(n.hi)) by = std::max(by, std::min(100., n.hi) / 100);
        if (f.misses() || f.totalDoubtful()) by = std::max(by, texts::offPercent(f) / 100);
        if (f.atHigh - f.atLow > 5 && f.atHigh > 3 * f.atLow && f.at > 0) by = std::max({by, f.atHigh / f.at - 1, 1 - f.atLow / f.at});
    }
    return by;
}
Shaken shakenBy(const SampleFit &s, int region) {
    Shaken out;
    const Fit &f = s.fits[region].fit;
    const QString line = base(s.data[region].name);
    if (!f.ok || !std::isfinite(f.at) || noneDetected(f, line) || lostBy(s, region) > 0) return out;
    const QVector<Expected> rests = expected(s, region);
    QVector<QPair<double, int>> lines;
    double loses = 0, gains = 0;   // of the sum of all lines
    for (int j = 0; j < s.fits.size(); ++j) {
        if (j == region || element(s.data[j].name) == element(line)) continue;
        if (std::any_of(rests.cbegin(), rests.cend(), [&](const Expected &e) { return e.misses && e.from == s.data[j].name; })) continue;   // said already, and in its ±
        const double by = lostBy(s, j);
        if (!(by > 1e-5)) continue;   // 1e-6: not to be reported for another reason than its size
        const Fit &g = s.fits[j].fit;
        const double x = g.at / 100, less = x * std::min(by, 1.);
        double more = x * by;
        const double high = std::fmax(g.atHigh, g.at) + (std::isfinite(g.atErr) ? g.atErr : 0), taken = high < 100 && g.at < 100 ? (high - g.at) / (100 - g.at) : 1;   // taken from the others when it is the highest with other backgrounds
        if (by <= 1 ? !g.misses() && !g.totalDoubtful() : g.atHigh / g.at - 1 >= by) more = taken < 0.999 ? taken / (1 - taken) : 999;
        loses += less, gains += more, lines << qMakePair(-std::max(less, more), j);
    }
    if (lines.isEmpty()) return out;
    std::sort(lines.begin(), lines.end());
    for (const auto &q : lines) out.by << q.second;
    const double up = loses < 1 ? std::min(100., f.at / (1 - loses)) : 100, down = f.at / (1 + gains), err = std::isfinite(f.atErr) ? f.atErr : 0;
    const double low = std::fmin(f.atLow, f.at), high = std::fmax(f.atHigh, f.at);
    if (f.misses() || f.totalDoubtful()) {   // then ± and range say nothing
        const double off = texts::atOff(f.at, texts::offPercent(f) / 100);
        out.lo = std::min(down, f.at - off), out.hi = std::max(up, f.at + off), out.more = std::max(up - f.at, f.at - down) > std::max(off, 0.05);
    } else {
        out.lo = std::min(down, low) - err, out.hi = std::max(up, high) + err;
        out.more = std::max(up - f.at, f.at - down) > std::max({f.at - low + err, high - f.at + err, 0.05});   // not as rounded; 0.05: what one decimal does not show
    }
    out.lo = std::max(0., out.lo), out.hi = std::min(100., out.hi);
    return out;
}
QString shakenNote(const SampleFit &s) {
    QStringList from, check;
    for (int i = 0; i < s.fits.size(); ++i) {
        const Shaken q = shakenBy(s, i);
        for (int j : q.by) if (const QString e = element(s.data[j].name); !from.contains(e)) from << e;
        if (const QString e = element(s.data[i].name); q.more && !check.contains(e)) check << e;
    }
    return from.isEmpty() ? QString() : texts::shakenNote(from, check);
}
static QString elementsOf(const Fit &f) { QString t; for (const Peak &k : f.model.peaks) if (std::isfinite(k.at)) t += QLatin1Char(' ') + element(k.line) + QLatin1Char(' '); return t; }

QVector<Foreign> foreign(const SampleFit &s, int region, const Fit &f) {
    QVector<Foreign> out;
    const QString own = base(s.data[region].name);
    for (int i : byEnergy(f)) {
        const Peak &k = f.model.peaks[i];
        if (k.line == own || k.line == notAssigned()) continue;
        auto o = std::find_if(out.begin(), out.end(), [&](const Foreign &x) { return x.line == k.line; });
        if (o == out.end()) out << Foreign(), o = out.end() - 1, o->line = k.line;
        o->peaks << i, o->area += k.p[Area].value;
        for (const QString &from : {k.from, k.p[Area].tieRegion, areaSource(s, region, k.line)})
            if (o->from.isEmpty() && element(from) == element(k.line)) o->from = from;
        if (std::isfinite(k.at)) o->counted = true;
    }
    for (Foreign &o : out) {
        double var = 0;
        for (int i : o.peaks) for (int j : o.peaks) var += f.areaCov.isEmpty() ? NAN : f.areaCov[i][j];
        if (var > 0) o.areaErr = std::sqrt(var);
        o.same = element(o.line) == element(own);
        if (o.counted) {
            o.at = 0, o.from.clear();
            for (int i : o.peaks) o.at += f.model.peaks[i].at;
            if (o.peaks.size() == 1) o.atErr = f.model.peaks[o.peaks[0]].atErr;
            continue;
        }
        if (o.same) continue;
        for (int i = 0; i < s.data.size(); ++i) if (i != region && s.data[i].name == o.line && s.fits[i].fit.ok) o.from = o.line;   // this very line in a scan of its own
        bool measured = false;
        for (int i = 0; i < s.data.size(); ++i) {
            if (i == region || s.data[i].name != o.from) continue;
            measured = true;
            if (const Fit &g = s.fits[i].fit; g.ok && !g.countedWith.isEmpty()) o.at = g.withAt, o.atErr = g.withErr, o.from = g.countedWith;
            else if (g.ok && std::isfinite(g.at)) o.at = g.at, o.atErr = g.misses() ? NAN : g.atErr, o.open = g.misses();
            if (lostBy(s, i) > 0) o.at = o.atErr = NAN, o.why = texts::lostSource(o.from);
        }
        if (!std::isfinite(o.at) && o.why.isEmpty()) o.why = measured ? texts::sourceNoAmount(o.line, o.from) : texts::noSource(o.line), o.from = measured ? o.from : QString();
    }
    return out;
}
// the compound of one state of a metal, when its strong line has the same states: as many, each with one name, in the same order with the same shares
static QString stateName(const SampleFit &s, const Foreign &o, const Fit &f, int n) {
    for (int i = 0; i < s.data.size(); ++i) {
        const Fit &g = s.fits[i].fit;
        if (s.data[i].name != o.from || !g.ok || g.misses() || s.fits[i].undecided || g.model.peaks.size() != o.peaks.size()) continue;
        QStringList names;
        const QVector<int> there = byEnergy(g);
        for (int j = 0; j < there.size(); ++j) {
            const Peak &k = g.model.peaks[there[j]];
            const bool known = std::any_of(speciesLibrary().cbegin(), speciesLibrary().cend(), [&](const SpeciesRef &r) { return k.suggestion == QString::fromUtf8(r.name); });
            const double off = std::abs(k.p[Area].value / g.total - o.share(f, o.peaks[j])), err = std::hypot(k.p[Area].err / g.total, o.shareErr(f, o.peaks[j]));
            if (!known || names.contains(k.suggestion) || !(off < 2 * err) || err > 0.15) return QString();
            names << k.suggestion;
        }
        return names.value(n);
    }
    return QString();
}
static PeakText peakTextFree(const SampleFit &s, int region, const Fit &f, int peak);
PeakText peakText(const SampleFit &s, int region, const Fit &f, int peak) {
    PeakText t = peakTextFree(s, region, f, peak);
    const Peak &k = f.model.peaks[peak];
    const auto &q = k.p;   // fixed by the user: a value that the fit takes from another line follows that line or has an uncertainty
    const auto by = [&](int i) { return q[i].fixed && q[i].tie.isEmpty() && q[i].tieRegion.isEmpty() && !std::isfinite(q[i].err) && !std::isfinite(q[i].prior); };
    const QString held = texts::held(by(Centre), by(Fwhm), by(Area));
    if (!held.isEmpty()) {
        const QString full = texts::heldTip(by(Centre) ? k.top : NAN, by(Fwhm) ? k.topFwhm : NAN, by(Area) ? q[Area].value : NAN);
        t.tip = t.note.isEmpty() ? full : (t.tip.isEmpty() ? t.note : t.tip) + QLatin1Char('\n') + full;
        t.note = t.note.isEmpty() ? held : t.note + QLatin1Char('\n') + held;
    }
    if (k.line == base(s.data[region].name) || k.line == notAssigned()) return t;
    for (const Foreign &o : foreign(s, region, f)) {   // more than one peak of that line: which of them
        const int n = int(o.peaks.indexOf(peak)) + 1, of = int(o.peaks.size());
        if (o.line != k.line || of < 2) continue;
        // a metal in two states, each a doublet; K and Na have one state only, and single peaks may be the shape of one
        const bool state = k.split > 0 && k.ratio > 0 && element(k.line) != QLatin1String("K") && element(k.line) != QLatin1String("Na");
        const QString name = state ? stateName(s, o, f, n - 1) : QString();
        t.label = t.assignment = texts::stateOf(k.line, state, n, of);
        if (!name.isEmpty()) t.assignment = t.label + QStringLiteral(": ") + name;
        if (state && t.note == texts::totalFrom(base(s.data[region].name), o.from)) t.note = texts::stateSee(o.from);
        t.what = state ? texts::stateTip(k.line, o.from, n, of, k.split, name) : texts::componentTip(k.line, n, of);
    }
    return t;
}
static PeakText peakTextFree(const SampleFit &s, int region, const Fit &f, int peak) {
    PeakText t;
    const Peak &k = f.model.peaks[peak];
    const QString line = base(s.data[region].name), &say = k.suggestion;
    t.label = k.line;
    if (k.line == QLatin1String("not assigned")) return {texts::notCounted(), texts::notCounted(), (say == texts::otherLine() ? QString() : say + QLatin1Char('\n')) + texts::noAmount(), {}, {}, true};
    if (k.line == QLatin1String("K 2p") && line != k.line) return {k.line, QStringLiteral("K; ") + texts::notKnown(), texts::notC(), {}, {}, false};
    if (k.line != line) {
        const QString from = k.from.isEmpty() ? k.p[Area].tieRegion : k.from;
        const bool other = !from.isEmpty() && element(from) == element(k.line) && from != line;
        t.assignment = say == texts::augerMark() || say == texts::tungstenMark() ? say : other ? texts::seeLine(element(k.line), from) : element(k.line);
        if ((std::isfinite(k.p[Area].prior) || k.under) && other) {
            QVector<int> mine;
            for (int i : byEnergy(f)) if (f.model.peaks[i].line == k.line) mine << i;
            t.note = mine.size() > 1 ? texts::totalFrom(line, from) : texts::areaFrom(line, from), t.tip = texts::areaFromTip(from);
            if (mine.size() > 1) t.tip += QLatin1Char(' ') + texts::splitHere(from);
            if (mine.size() > 1) for (int i = 0; i < s.data.size(); ++i) {   // the same states in the strong line: do they have the same shares?
                const Fit &g = s.fits[i].fit;
                if (s.data[i].name != from || !g.ok || g.misses() || s.fits[i].undecided || g.model.peaks.size() != mine.size()) continue;
                double all = 0, worst = 0;
                QStringList here, there;
                for (int j : mine) all += f.model.peaks[j].p[Area].value;
                const QVector<int> order = byEnergy(g);
                for (int j = 0; j < mine.size(); ++j) {
                    const Param &a = f.model.peaks[mine[j]].p[Area], &b = g.model.peaks[order[j]].p[Area];
                    worst = std::max(worst, std::abs(a.value / all - b.value / g.total) / std::hypot(a.err / all, b.err / g.total));
                    here << fixed(100 * a.value / all, 0), there << fixed(100 * b.value / g.total, 0);
                }
                if (worst > 2) t.note = texts::splitDiffers(from), t.tip += QLatin1Char(' ') + texts::splits(k.line, here, from, there), t.warn = true;
            }
        }
        else if (say == texts::otherLine()) t.note = say;
        for (const Expected &e : expected(s, region)) if (&f == &s.fits[region].fit && e.line == k.line && e.misses) t.note = texts::missesToo(from), t.tip.clear(), t.warn = true;
        return t;
    }
    if (say.startsWith(texts::sp2Satellite())) return {texts::sp2Satellite(), texts::sp2Satellite(), say == texts::mayContainCf2() ? texts::cf2Mark() : QString(), {}, {}, say == texts::mayContainCf2()};
    const bool compound = std::any_of(speciesLibrary().cbegin(), speciesLibrary().cend(), [&](const SpeciesRef &r) { return say.startsWith(QString::fromUtf8(r.name)); });
    const Proposal &p = s.fits[region];
    if (say == texts::notDetected()) {
        t.label = t.assignment = say;
        t.note = noArea(k) ? texts::noAreaShort() : texts::sigmas(k.p[Area].value / k.p[Area].err);
        return t;
    }
    if (compound && std::any_of(p.notes.cbegin(), p.notes.cend(), [](const Note &n) { return !n.lacks.isEmpty() && n.weight == Weight::DoNotUse; }))
        return {k.line, texts::notKnown(), texts::hidden(std::find_if(p.notes.cbegin(), p.notes.cend(), [](const Note &n) { return !n.lacks.isEmpty() && n.weight == Weight::DoNotUse; })->lacks), {}, {}, true};
    if (say == texts::cuSatellite() || say == texts::cuSatelliteAlone())   // nothing follows from it unless a main peak has the energy of a Cu(II) compound
        return {texts::s("satellite"), texts::s("satellite"), say.section(QStringLiteral("; "), 1), texts::cuSatelliteTip(), {}, false};
    if (compound) {
        t.assignment = say;
        t.label = texts::few(say);
        if (!oneName(say)) {
            const QStringList w = wouldDecide(s, region, say);
            t.note = w.isEmpty() ? texts::severalFit() : texts::toDecide(w.mid(0, 2));
            t.tip = w.isEmpty() ? QString() : texts::severalFit() + QStringLiteral("; ") + texts::toDecide(w);
        } else if (const ChargeRef ref = chargeRef(toSample(s)); std::isfinite(ref.be)) {
            QStringList lines;
            evidence(s, region, k, say, ref.shift, &lines);
            lines.removeDuplicates();
            if (!lines.isEmpty()) t.note = texts::agrees(lines);
        }
        // Sb 3d5/2 lies at the energy of an oxide's O 1s; only its other peak (540 eV) tells them apart
        const QVector<double> &be = s.data[region].be;
        if (line == QLatin1String("O 1s") && say.contains(QLatin1String("lattice O")) && !be.isEmpty() && std::max(be.first(), be.last()) < 541
            && std::none_of(s.data.cbegin(), s.data.cend(), [](const Region &r) { return r.name.startsWith(QLatin1String("Sb ")); })) {
            t.tip = (t.tip.isEmpty() ? t.note : t.tip) + (t.note.isEmpty() ? QString() : QStringLiteral("\n")) + texts::antimonyTip(std::max(be.first(), be.last()));
            t.note = (t.note.isEmpty() ? QString() : t.note + QLatin1Char('\n')) + texts::antimony();
        }
        return t;
    }
    t.assignment = texts::notKnown(), t.warn = true;
    if (say == texts::notSpecies()) for (const Peak &g : f.model.peaks) if (g.under && g.line != line && covers(k.top, g.top, g.topFwhm)) { t.note = texts::hidden(g.line); return t; }
    t.note = say == QLatin1String("?") || say.isEmpty() ? texts::noneFits() : say;
    return t;
}

// a peak of F 1s that can be the compound with a rule "confirm": is its CF₂ seen in C 1s?
static QString cf2InCarbon(const SampleFit &s, const Fit &f, double *most) {   // most: only the largest area CF₂ can have in C 1s, before there are at.%; unchanged when there is no limit
    const SpeciesRef *rule = confirmed();
    if (!rule) return QString();
    const SpeciesSite &fs = rule->sites[rule->confirmLine], &cs = rule->sites[rule->confirmIn];
    const QString name = QString::fromUtf8(rule->name);
    const double per = double(fs.n) / cs.n;
    const ChargeRef ref = chargeRef(toSample(s));
    double f1 = 0;
    int only = -1, count = 0;
    for (const Peak &k : f.model.peaks) if (std::isfinite(k.at) && k.top - ref.shift >= fs.lo && k.top - ref.shift <= fs.hi) f1 += k.at, only = int(&k - f.model.peaks.constData()), ++count;
    if ((!most && !(f1 > 0)) || !std::isfinite(ref.be)) return QString();
    const double lo = cs.lo + ref.shift, hi = cs.hi + ref.shift, mid = (lo + hi) / 2;
    for (int i = 0; i < s.data.size(); ++i) {
        const Fit &g = s.fits[i].fit;
        if (s.data[i].name != QLatin1String("C 1s") || !g.ok || g.misses() || s.fits[i].undecided || (!most && !std::isfinite(g.at)) || g.be.size() < 3 || g.noise.size() != g.be.size() || g.be.first() > lo - 1.5 || g.be.last() < hi + 1.5) continue;
        double other = 0;   // what any other peak has there hides it
        for (const Peak &k : g.model.peaks) {
            if (k.suggestion.startsWith(texts::sp2Satellite()) && std::abs(k.top - mid) < k.topFwhm / 2 + 0.5) return texts::cf2Hidden(name);
            if (k.line != QLatin1String("C 1s") && std::abs(k.top - mid) < k.topFwhm) return QString();
            if (k.top > lo - 0.2 && k.top < hi + 0.2 && !notDetected(k)) return std::isfinite(k.at) ? texts::cf2Seen(name, k.top, k.at, f1 / per) : QString();
            if (std::abs(k.top - mid) < k.topFwhm) other += k.p[Area].value;
        }
        if (other > 0) return QString();   // a peak beside it holds a part of it: no limit
        double left = 0, var = 0;
        const auto &r = s.data[i];
        for (int j = 1; j + 1 < g.be.size(); ++j) if (std::abs(g.be[j] - mid) <= 1) {   // 1 eV on both sides hold five sixths of a peak 1.6 eV wide
            const double step = (g.be[j + 1] - g.be[j - 1]) / 2;
            for (int q = 0; q < r.be.size(); ++q) if (r.be[q] == g.be[j]) { left += (r.spec[q] - g.env[j]) * step; break; }
            var += g.noise[j] * g.noise[j] * step * step;
        }
        if (!(var > 0)) continue;
        const double area = (std::max(0., left) + 3 * std::sqrt(var * std::max(1., g.corr))) / 0.83, at = g.at * area / g.total;
        if (most) { *most = area; return QString(); }
        return at < f1 / per && std::max(at, 0.1) < f1 / per ? texts::confirmedMost(name, 100 * std::max(at, 0.1) / (f1 / per), count == 1 ? numberOf(f, only) : 0) : texts::cf2None(at);
    }
    return QString();
}
bool covers(double top, double other, double otherFwhm) { return std::abs(top - other) < otherFwhm; }

FitAnswers answers(const SampleFit &s, int region) {
    FitAnswers out;
    const Proposal &p = s.fits[region];
    const Fit &f = p.fit;
    const QString name = s.data[region].name, line = base(name);
    Notes all = notes(name, p);
    for (const Expected &e : expected(s, region)) {
        if (e.from != line || e.differs) all << texts::expectedArea(e, name);
        if (e.misses && e.from != line) out.amounts.link = e.from;
    }
    if (const QStringList w = unmeasured(s); !w.isEmpty() && f.ok && std::isfinite(f.at)) {
        QStringList how;
        for (int i = 0; i < s.data.size(); ++i) if (const QString &r = s.fits[i].fit.remedy; w.contains(s.data[i].name) && !r.isEmpty()) how << s.data[i].name + QStringLiteral(": ") + r[0].toLower() + r.mid(1);
        all.prepend(texts::without(w, how.join(QLatin1Char(' '))));
        out.amounts.link = w[0];
    }
    const Shaken shaken = shakenBy(s, region);
    if (shaken.more) {
        QStringList from;
        for (int j : shaken.by) from << s.data[j].name;
        for (Note &n : all) if (n.topic == Topic::Amounts && n.brief.startsWith(QLatin1String("Fit misses the data. "))) n.brief = QStringLiteral("Fit misses the data."), n.remedy.clear();   // how far it is off is in the range below
        all.prepend(texts::shaken(line, from, f.misses() || f.totalDoubtful(), shaken.lo, shaken.hi)), out.amounts.link = from[0];
    }
    if (!shaken.more && f.ok && std::isfinite(f.at) && !noneDetected(f, line)) {   // one rule with the checks: an amount another line may count wrongly is not settled
        static const QRegularExpression counted(QStringLiteral("Counted as \\S+: ([0-9.]+) % of the area"));
        QStringList by;
        QString how, from;
        for (int j = 0; j < s.data.size(); ++j) {
            const Fit &g = s.fits[j].fit;
            if (j == region || !g.ok || !std::isfinite(g.at) || element(s.data[j].name) == element(line)) continue;
            for (const Note &n : notes(s.data[j].name, s.fits[j]))
                if (const auto m = counted.match(n.text); n.topic == Topic::Amounts && n.weight == Weight::Check && m.hasMatch() && g.at * m.captured(1).toDouble() / 100 >= 1 && !by.contains(element(s.data[j].name)))
                    by << element(s.data[j].name), how = n.remedy, from = from.isEmpty() ? s.data[j].name : from;
        }
        if (!by.isEmpty()) all.prepend(texts::changesWhen(line, by, how)), out.amounts.link = from;
    }
    for (FitAnswer *a : {&out.fit, &out.amounts, &out.species}) {
        a->topic = a == &out.fit ? Topic::ThisFit : a == &out.amounts ? Topic::Amounts : Topic::Species;
        a->line = name;
        QStringList text;
        if (a == &out.fit) a->tip.clear();
        if (!f.ok) {
            if (a == &out.fit) text << f.problem, a->remedy = f.remedy;
            if (a == &out.amounts && unmeasured(s).contains(name)) text << texts::noAtOwn(line);
        } else {
            Notes mine;
            QStringList rests;
            Weight most = Weight::Info;
            bool only = true;   // what is to be checked is the range or the ± and nothing else
            for (const Note &n : all) if (n.topic == a->topic) most = std::max(most, n.weight), only = only && (n.weight == Weight::Info || n.range);
            double wrong = 0;   // of its value: the ± of an amount that rests on a line whose fit misses its data
            if (a == &out.amounts) for (const Expected &e : expected(s, region)) if (e.misses && e.from != line) wrong = std::isfinite(f.at) ? f.atErr / f.at : f.totalErr / f.total;
            const bool lost = a == &out.amounts && restsBadly(s, region);
            if (lost) most = Weight::DoNotUse;
            QStringList in, without;   // at.% of the elements measured are not those of the sample
            QString ratio;
            if (a == &out.amounts && most != Weight::DoNotUse && std::isfinite(f.at) && !partOnly(s).isEmpty()) {
                in = hundred(s, &without), without.replaceInStrings(QRegularExpression(QStringLiteral("$")), QStringLiteral(" 1s"));
                QString other;
                double big = -1;   // with the element there is most of
                for (int i = 0; i < s.data.size(); ++i) if (const Fit &g = s.fits[i].fit; g.ok && element(s.data[i].name) != element(line) && g.at > big) big = g.at, other = element(s.data[i].name);
                if (!(big > 0)) for (const Foreign &o : foreign(s, region, f)) if (o.counted && o.at > 0 && f.at > 0) {   // no other scan: with the element counted from this one (K 2p in C 1s)
                    const double q = std::min(f.at, o.at) / std::max(f.at, o.at), e = q * std::hypot(f.totalErr / f.total, o.areaErr / o.area);
                    ratio = (o.at > f.at ? element(line) + QLatin1Char('/') + element(o.line) : element(o.line) + QLatin1Char('/') + element(line)) + QStringLiteral(" = ") + texts::pm(q, e, 2);
                }
                if (big > 0) {
                    ratio = big > f.at ? element(line) + QLatin1Char('/') + other : other + QLatin1Char('/') + element(line);
                    for (int i = 0; i < s.data.size(); ++i) if (const Fit &g = s.fits[i].fit; g.ok && element(s.data[i].name) == other && g.at == big && !(lostBy(s, i) > 0) && f.at > 0) {
                        const double q = std::min(f.at, big) / std::max(f.at, big), e = q * std::hypot(f.totalErr / f.total, g.totalErr / g.total);
                        ratio += QStringLiteral(" = ") + texts::pm(q, e, 2);
                    }
                }
                else if (ratio.isEmpty()) in.clear();
            }
            const bool part = !in.isEmpty();
            if (part) most = std::max(most, Weight::Check);
            only = only && most == Weight::Check && !part;
            if (a == &out.species)   // a peak that is not proven: not also "one peak with a tail"
                for (const Note &q : Notes(all)) if (!q.doubtful.isEmpty()) all.removeIf([&](const Note &n) { return n.remedy == texts::onlySum() && std::any_of(n.peaks.cbegin(), n.peaks.cend(), [&](int k) { return q.doubtful.contains(k); }); });
            if (a == &out.species) std::stable_partition(all.begin(), all.end(), [](const Note &n) { return n.several; });   // the names with their alternatives first, then the remarks
            // at most two remarks, the heavier first; harmless ones only when there is nothing to check
            for (Weight w : {Weight::DoNotUse, Weight::Check, Weight::Info}) {
                if (w == Weight::Info && most != Weight::Info) break;
                if (a == &out.species && w == Weight::Check && most == Weight::DoNotUse) break;   // what the peaks are says nothing when the fit misses the data
                for (bool range : {false, true}) for (const Note &n : all) if (n.topic == a->topic && n.weight == w && n.range == range && mine.size() < 2) mine << n;
            }
            if (a == &out.species && std::any_of(mine.cbegin(), mine.cend(), [](const Note &n) { return n.remedy == texts::onlySum(); }))   // then the single shares are not to be reported
                for (Note &n : mine) if (n.remedy.startsWith(QLatin1String("Report "))) n.remedy.clear();
            a->verdict = most == Weight::DoNotUse ? Verdict::DoNotUse : a == &out.fit && p.undecided ? Verdict::Undecided : only ? Verdict::Range : most == Weight::Check ? Verdict::Check : Verdict::Good;
            if (a == &out.fit && !(p.undecided && f.chi2r >= 0.5 && f.chi2r <= 1.5)) text << texts::chi(f.chi2r);   // undecided: both are given below
            if (lost) mine.removeIf([](const Note &n) { return n.brief.contains(QLatin1String("of the signal")); });   // stays below the answers
            const auto lack = std::find_if(p.notes.cbegin(), p.notes.cend(), [](const Note &n) { return !n.lacks.isEmpty(); });
            const bool lacks = lack != p.notes.cend() && lack->weight == Weight::DoNotUse;
            QString instead;   // one cause, one advice: the line that is not in the fit
            if (a == &out.fit && f.misses() && lacks) {
                double worst = 0, sum = 0;
                for (int i = 2; i + 2 < f.be.size(); ++i) {   // where the smoothed data are highest above the sum
                    double d = 0;
                    for (int j = i - 2; j <= i + 2; ++j) { const auto &be = s.data[region].be; for (int q = 0; q < be.size(); ++q) if (be[q] == f.be[j]) { d += s.data[region].spec[q] - f.env[j]; break; } }
                    if (d > sum) sum = d, worst = f.be[i];
                }
                if (worst > 0) instead = texts::missingAt(worst, lack->lacks) + QLatin1Char(' ') + lack->remedy;
            }
            if (a == &out.species && lacks && a->verdict == Verdict::Good) mine.clear(), text << texts::movedBy(line, lack->lacks), a->verdict = Verdict::Check;
            if (a == &out.amounts) {
                for (const Expected &e : expected(s, region))   // before everything else: the line that this amount rests on
                    if (e.misses && e.from != line) rests << e.line, text << texts::restsOn(line, e.from) << (lost ? texts::wrongBy(line, wrong, f.at) : QString());
                text.removeAll(QString());
                for (const Note &n : p.notes) {
                    if (!n.first) continue;
                    text << n.text;
                    if (!a->remedy.contains(n.remedy)) a->remedy = (a->remedy + QLatin1Char(' ') + n.remedy).trimmed();
                    mine.removeIf([&](const Note &x) { return x.text == n.text; }), all.removeIf([&](const Note &x) { return x.text == n.text; });
                }
                QStringList beside;
                for (const Peak &k : f.model.peaks) if (k.under && k.line != QLatin1String("K 2p") && !beside.contains(k.line) && element(k.line) != element(line)) beside << k.line;
                const QString others = beside.join(QStringLiteral(" and "));
                constexpr double Near = 6;   // sigma: below it the reader is told how sure this line is
                Note share;
                QString how;   // the share of the other line: one sentence together with whether this line is there
                if (most != Weight::DoNotUse && beside.size() == 1)
                    for (const Note &n : p.notes) {
                        if (!n.brief.contains(QLatin1String("of the signal"))) continue;
                        how = n.brief, share = n;
                        mine.removeIf([&](const Note &x) { return x.text == n.text; }), all.removeIf([&](const Note &x) { return x.text == n.text; });
                        if (n.weight == most) a->peaks = n.peaks;
                        break;
                    }
                const double sigma = f.totalErr > 0 ? f.total / f.totalErr : NAN;
                const bool ranged = f.low < f.high, at = std::isfinite(f.at), wide = backgroundMatters(f);
                const double value = at ? f.at : f.total, known = at ? f.atErr : f.totalErr, err = std::isfinite(known) ? known : 0;
                const double low = at ? f.atLow : f.low, high = at ? f.atHigh : f.high, lo = std::fmin(low, value) - err, hi = std::fmax(high, value) + err;
                // what a note on the range asks for is said with the amount
                for (Notes *t : {&mine, &all}) if (t == &mine || most != Weight::DoNotUse) t->removeIf([&](const Note &x) { return x.remedy == texts::withRange(name); });
                for (Note &n : mine) if (n.range) n.remedy.clear();
                if (most != Weight::DoNotUse && noneDetected(f, line) && std::isfinite(known)) {
                    text << texts::below(line, sigma, upperLimit(f), wide ? hi : NAN, others, at);
                    if (!std::isfinite(upperLimit(f))) a->remedy = texts::otherLine(name, !others.isEmpty());
                    if (at && f.at < 100 && f.at / (100 - f.at) >= 0.02 && s.data.size() > 1) text << texts::withoutIt(line, f.at);
                    a->verdict = Verdict::NotDetected;
                    if (!how.isEmpty()) text << texts::besideShare(others, how);
                    if (part) text << texts::theseOnly(in, without);
                }
                else {
                    const bool bad = most == Weight::DoNotUse || f.misses(), wrong = at && bad;   // then ± and range say nothing: how far it may be off stands below
                    if (at && most == Weight::DoNotUse) {}   // no number to be copied: what follows says how much it may be wrong
                    else if (part && at) text << (wrong ? texts::amountWrong(line, f.at) : texts::amount(line, f.at, f.atErr)).chopped(1) + QStringLiteral(" of ") + texts::ofOnly(in, without);
                    else text << (wrong ? texts::amountWrong(line, f.at) : at ? texts::amount(line, f.at, f.atErr) : !f.countedWith.isEmpty() ? texts::amountWith(line, f.countedWith, f.withAt, f.withErr) : texts::areaOnly(line, f.total, bad ? NAN : f.totalErr));
                    if (wrong && lacks) {
                        const auto with = [&](double share) { const double q = f.at / 100 * (1 - share / 100); return 100 * q / (1 - f.at / 100 + q); };   // share: a part, never more than the whole
                        text.removeAll(lack->text);
                        text << texts::missingFrom(line, lack->lacks, lack->text.section(QLatin1String("Expected: "), 1).section(QLatin1Char('.'), 0, 0), with(std::min(100., lack->hi)), with(std::min(100., lack->lo)));
                        for (Notes *t : {&mine, &all}) t->removeIf([&](const Note &x) { return x.topic == Topic::Amounts && (x.text.contains(QLatin1String(": the sum leaves out")) || x.text.contains(QLatin1String(": fit misses the data."))); });
                        a->remedy = texts::addLine(lack->lacks);   // one cause, one advice
                    }
                    // a ± above a fifth of the amount is never simply reported
                    if (a->verdict == Verdict::Good && !at && f.countedWith.isEmpty() && err > 0.2 * f.total) a->verdict = Verdict::Range, a->remedy = (texts::report(line, lo, hi, at) + QLatin1Char(' ') + a->remedy).trimmed();
                    if (a->verdict == Verdict::Good && at && f.atErr > 0.2 * f.at) {
                        a->verdict = Verdict::Range;
                        QString worst;
                        double big = 0;
                        for (int i = 0; i < s.data.size(); ++i) if (const Fit &g = s.fits[i].fit; i != region && std::isfinite(g.at) && g.totalErr / g.total * g.at > big) big = g.totalErr / g.total * g.at, worst = s.data[i].name;
                        if (f.totalErr < 0.5 * f.atErr / f.at * f.total && !worst.isEmpty()) a->verdict = Verdict::Check, text << texts::wideErr(worst), a->remedy = texts::improve(worst), a->link = worst;
                        else a->remedy = (texts::report(line, lo, hi, at) + QLatin1Char(' ') + a->remedy).trimmed();
                    }
                    if (ranged && !bad && !shaken.more) text << texts::otherBackgrounds(low, high, at);
                    if (only) a->remedy = (texts::report(line, lo, hi, at) + QLatin1Char(' ') + a->remedy).trimmed();
                    else if (wide && !bad && !shaken.more) text << texts::withBoth(lo, hi, at);
                    else if (a->verdict == Verdict::Good && ranged && std::max(high - value, value - low) > err) a->remedy = (texts::report(line, lo, hi, at) + QLatin1Char(' ') + a->remedy).trimmed();   // another background moves it by more than ±
                    if (line == QLatin1String("C 1s") && !bad) for (int j = 0; j < f.model.peaks.size(); ++j) if (f.model.peaks[j].line == QLatin1String("K 2p") && !noArea(f.model.peaks[j])) {
                        text << texts::potassiumNot(numberOf(f, j));
                        for (Notes *t : {&mine, &all}) t->removeIf([&](const Note &x) { return x.topic == Topic::Amounts && x.weight == Weight::Info && x.text.contains(QStringLiteral("not counted as C")); });
                    }
                    if (!rests.isEmpty()) { if (!how.isEmpty()) text << texts::besideShare(others, how); }   // σ is no better than the fit it rests on
                    else if (most != Weight::DoNotUse && !others.isEmpty() && sigma >= 3 && sigma < Near) text << texts::detected(line, sigma, others, how);
                    else if (most != Weight::DoNotUse && !how.isEmpty() && sigma >= Near) all << share;   // the amount is fine: said below the answers only
                    else if (!how.isEmpty()) text << texts::besideShare(others, how);
                }
            }
            if (a == &out.species && mine.isEmpty() && !lacks) text << texts::named();
            QString cf2, cf2Most;
            if (a == &out.species && line == QLatin1String("C 1s"))
                for (int i = 0; i < s.data.size(); ++i) {   // CF2 from F 1s, when one peak there is the compound that C 1s confirms and nothing else
                    const Fit &g = s.fits[i].fit;
                    if (s.data[i].name != QLatin1String("F 1s") || !g.ok || g.misses() || s.fits[i].undecided) continue;
                    double at = 0;
                    QStringList without;
                    for (const Peak &k : g.model.peaks) if (QStringList w; std::isfinite(k.at) && onlyConfirmed(s, k.suggestion, &w)) {
                        at += k.at, without += w;
                        for (const Candidate &c : candidates(k.line, k.top - chargeRef(toSample(s)).shift, measuredElements(toSample(s))))   // and those that have left the list of names
                            if (const QString other = QString::fromUtf8(speciesLibrary()[c.species].name); !k.suggestion.contains(other)) onlyConfirmed(s, other, &without);
                    }
                    without.removeDuplicates();
                    const bool asked = std::any_of(mine.cbegin(), mine.cend(), [&](const Note &n) { return n.remedy == texts::cf2(name, 1).remedy; });   // else C 1s shows whether there is CF2
                    if (!(at > 0) && asked && confirmed()) for (const Peak &k : g.model.peaks) if (std::isfinite(k.at) && k.suggestion.contains(QString::fromUtf8(confirmed()->name))) {   // not alone: the largest amount it can be
                        cf2 = texts::cf2Most(k.at), a->link = s.data[i].name;
                        QStringList names{k.suggestion};   // the list of names is short: every compound with this energy has to be excluded
                        for (const Candidate &c : candidates(k.line, k.top - chargeRef(toSample(s)).shift, measuredElements(toSample(s)))) names << QString::fromUtf8(speciesLibrary()[c.species].name);
                        cf2Most = texts::reportCf2Most(QString::fromUtf8(confirmed()->name), k.at / (double(confirmed()->sites[confirmed()->confirmLine].n) / confirmed()->sites[confirmed()->confirmIn].n), wouldDecide(s, i, names.join(QStringLiteral(" or "))));
                    }
                    if (at > 0) cf2 = texts::confirmedF(QString::fromUtf8(confirmed()->name), at, at / (double(confirmed()->sites[confirmed()->confirmLine].n) / confirmed()->sites[confirmed()->confirmIn].n), without), a->link = s.data[i].name;
                }
            for (const Note &n : mine) {
                if (!rests.isEmpty() && n.brief.startsWith(element(line) + QStringLiteral(" depends on "))) {   // said already
                    if (!a->remedy.contains(n.remedy)) a->remedy = n.remedy + (a->remedy.isEmpty() ? QString() : QStringLiteral(" ")) + a->remedy;
                    all.removeIf([&](const Note &x) { return x.text == n.text; });
                    continue;
                }
                QString t = n.brief.isEmpty() ? n.text : n.brief;
                if (t.startsWith(name + QStringLiteral(": "))) t = t.mid(name.size() + 2), t[0] = t[0].toUpper();
                if (t != texts::unsaid()) text << t;
                if (!n.remedy.isEmpty() && !a->remedy.contains(n.remedy) && !(f.misses() && a == &out.fit && !a->remedy.isEmpty()))
                    for (const QString &x : n.remedy.split(QRegularExpression(QStringLiteral("(?<=\\.) (?=[A-Z])")))) if (!a->remedy.contains(x)) a->remedy += (a->remedy.isEmpty() ? QString() : QStringLiteral(" ")) + x;   // two remarks can ask for the same
                for (int k : n.peaks) if (!a->peaks.contains(k)) a->peaks << k;
                all.removeIf([&](const Note &x) { return x.text == n.text; });
            }
            if (part && !(a->verdict == Verdict::NotDetected && !std::isfinite(upperLimit(f)))) a->remedy += (a->remedy.isEmpty() ? QString() : QStringLiteral(" ")) + texts::measureOrRatio(without, ratio);
            if (!instead.isEmpty()) a->remedy = instead;
            if (a == &out.species) a->remedy = texts::oneReport(a->remedy);
            if (a == &out.amounts && a->verdict == Verdict::DoNotUse) a->remedy.replace(texts::improveOrReport(), texts::improveFirst());
            if (!cf2.isEmpty()) {   // calculated here, so not left to the reader
                text << cf2;
                for (const Note &n : mine) if (a->remedy.contains(n.remedy) && n.remedy == texts::cf2(name, 1).remedy) a->remedy.replace(n.remedy, cf2Most.isEmpty() ? texts::reportCf2() : cf2Most);
            }
        }
        if (f.ok && a == &out.fit && p.undecided) {
            const Fit &o = p.other, &big = components(o) > components(f) ? o : f, &small = &big == &o ? f : o;
            const double gain = small.chi2 - big.chi2, shape = small.select - big.select;
            double chat = INFINITY;   // as in the choice of the model
            for (const Fit *g : {&f, &o}) chat = std::min(chat, std::max(1.0, g->select / std::max(1, g->points - g->nfree)) * g->corr);
            const double needed = chat * (10 + (big.nfree - small.nfree) * std::log(double(f.points)));
            if (components(big) > components(small) && !text.join(QLatin1Char(' ')).contains(QLatin1String("uncertain: "))) text << texts::gain(components(big));   // else it would not be undecided
            if (components(big) > components(small) && shape > 0 && shape < needed)
                a->tip = texts::gainTip(int(std::count_if(big.model.peaks.cbegin(), big.model.peaks.cend(), [](const Peak &k) { return !k.under && !std::isfinite(k.p[Area].prior); })), gain, shape, needed);
            bool yes = false;
            text << elsewhere(s, region, &a->link, &yes);
        }
        if (f.ok && a == &out.fit && p.decided) {   // the way to the line that decided, when the text names it
            QString link;
            bool yes = false;
            const QString why = elsewhere(s, region, &link, &yes).join(QLatin1Char(' '));
            if (yes && text.join(QLatin1Char(' ')).contains(why)) a->link = link;
        }
        if (a == &out.species && a->verdict == Verdict::Good && std::any_of(p.notes.cbegin(), p.notes.cend(), [](const Note &n) { return n.several; })) a->verdict = Verdict::Several;
        if (a == &out.species && f.ok && line == QLatin1String("F 1s") && a->verdict != Verdict::DoNotUse) if (const QString t = cf2InCarbon(s, f); !t.isEmpty()) text << t;
        a->heading = texts::heading(a->topic, a->verdict);
        a->text = text.join(QLatin1Char(' '));
    }
    out.more = all;
    if (f.ok) for (Note &n : out.more) n.text = withEnergies(n.text, f), n.remedy = withEnergies(n.remedy, f);
    for (QString *t : {&out.species.text, &out.species.remedy}) t->replace(QStringLiteral("LixPOyFz"), QStringLiteral("fluorophosphate (LixPOyFz)"));   // the table has the short name
    return out;
}

QString notes(const SampleFit &f) {
    QString t;
    for (int i = 0; i < f.data.size(); ++i) {
        const FitAnswers a = answers(f, i);
        t += QLatin1Char('\n') + f.data[i].name + QLatin1Char('\n');
        for (const FitAnswer *x : {&a.fit, &a.amounts, &a.species}) {
            if (x->verdict == Verdict::None && x->text.isEmpty()) continue;
            t += QStringLiteral("  %1: %2. %3").arg(texts::topic(x->topic), x->heading, x->text) + (x->tip.isEmpty() ? QString() : QStringLiteral(" (") + x->tip + QLatin1Char(')')) + (x->remedy.isEmpty() ? QString() : QStringLiteral(" -> ") + x->remedy) + QLatin1Char('\n');
        }
        for (const Note &n : a.more) t += QStringLiteral("  %1: %2").arg(texts::more(), n.text) + QLatin1Char('\n');
    }
    QStringList none;   // lines left out of the at.%
    bool any = false;
    for (int i = 0; i < f.data.size(); ++i) {
        const auto &ps = f.fits[i].fit.model.peaks;
        const bool in = f.fits[i].fit.ok && std::any_of(ps.cbegin(), ps.cend(), [](const Peak &k) { return std::isfinite(k.at); });
        any = any || in;
        if (!in && f.data[i].name == base(f.data[i].name)) none << f.data[i].name;
    }
    t += QLatin1Char('\n');
    if (any && !none.isEmpty()) t += texts::leftOut(none.join(QStringLiteral(", "))) + QLatin1Char('\n');
    if (const QString note = shakenNote(f); !note.isEmpty()) t += note + QLatin1Char('\n');
    return t + texts::footer() + (measured100(f).isEmpty() ? QString() : QLatin1Char(' ') + measured100(f)) + QLatin1Char('\n');
}

}  // namespace fit
}  // namespace xps
