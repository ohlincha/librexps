#include "core/sigma.h"

#include "core/assess.h"
#include "core/checks.h"
#include "core/summary.h"

#include <numeric>

namespace xps {

double AtSigma::sigma(int i, int part) const {
    return std::sqrt(std::max(0., (part != 2 ? statistical[i][i] : 0) + (part != 1 ? systematic[i][i] : 0)));
}

AtSigma atSigma(const QVector<AmountPart> &parts, const QVector<SharedError> &shared) {
    AtSigma out;
    const int n = int(parts.size());
    double sum = 0;
    for (const AmountPart &p : parts) sum += p.amount;
    QVector<double> x(n), tilt(n);
    for (int i = 0; i < n; ++i) {
        out.lines << parts[i].line, out.at << 100 * parts[i].amount / sum, x[i] = parts[i].amount / sum;
        tilt[i] = parts[i].kinetic > 0 ? EnergySpread * std::log2(parts[i].kinetic / 1000) : 0;
    }
    // d at_i = 100 x_i (e_i - sum_k x_k e_k), e: relative error of the amount
    const auto cov = [&](auto var, double SharedError::*both, bool common) {
        QVector<QVector<double>> c(n, QVector<double>(n, 0.0));
        for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) {
            double v = 0, ti = tilt[i], tj = tilt[j];
            for (int k = 0; k < n; ++k) v += ((i == k) - x[k]) * ((j == k) - x[k]) * var(parts[k]), ti -= x[k] * tilt[k], tj -= x[k] * tilt[k];
            for (const SharedError &q : shared)
                for (const auto &[k, l] : {qMakePair(q.i, q.j), qMakePair(q.j, q.i)}) v += ((i == k) - x[k]) * ((j == l) - x[l]) * q.*both;
            c[i][j] = 1e4 * x[i] * x[j] * (v + (common ? ti * tj : 0));
        }
        return c;
    };
    const auto sq = [](double v) { return std::isfinite(v) ? v * v : 0; };
    out.statistical = cov([&](const AmountPart &p) { return sq(p.noise); }, &SharedError::noise, false);
    out.systematic = cov([&](const AmountPart &p) { return sq(p.area) + sq(p.factor); }, &SharedError::area, true);
    return out;
}

QString plusMinus(double v, double s) {
    if (!std::isfinite(v)) return QStringLiteral("–");
    if (!(s > 0)) return fixed(v, 1);
    const int d = s >= 1.95 ? 0 : s >= 0.095 ? 1 : 2;
    return fixed(v, d) + QStringLiteral(" ± ") + fixed(std::max(s, std::pow(10., -d)), d);
}

// how many points give the background its end i; 0: it does not run through the data there
static int averaged(const Region &r, int i) {
    double sum = r.spec[i];
    for (int h = 0; h < 6 && i - h >= 0 && i + h < r.spec.size(); ++h) {
        if (h) sum += r.spec[i - h] + r.spec[i + h];
        if (std::abs(sum / (2 * h + 1) - r.bg[i]) < 0.002 * r.sigma(i) + 1e-6 * std::abs(r.bg[i])) return 2 * h + 1;
    }
    return 0;
}

// A fit from elsewhere. Each line may be a little larger, move and broaden; what noise and background do to its area follows from a linear least-squares fit.
static Region::AreaErrors errorsOf(Region r) {
    Region::AreaErrors out;
    const QVector<int> at = r.fitted();
    const int n = int(at.size());
    if (n < 3) return out;
    QVector<QVector<double>> curves;
    for (int k = 0; k < r.comps.size(); ++k) {
        const QString line = orbitalOf(r.comps[k].first, r.name);
        int q = int(out.lines.indexOf(line));
        if (q < 0) q = int(out.lines.size()), out.lines << line, curves << QVector<double>(n, 0.0);
        for (int i = 0; i < n; ++i) if (const double v = r.comps[k].second[at[i]] - r.bg[at[i]]; std::isfinite(v)) curves[q][i] += v;
    }
    QVector<double> area;
    for (int q = int(curves.size()) - 1; q >= 0; --q) {
        const double a = std::accumulate(curves[q].cbegin(), curves[q].cend(), 0.0) * r.step;
        if (a > 0) area.prepend(a);
        else curves.removeAt(q), out.lines.removeAt(q);
    }
    if (curves.isEmpty()) return out;
    if (r.under.size() == r.bg.size()) {   // a fitted line of another element is no background: one more line, whose own error nobody asks for
        QVector<double> c(n);
        for (int i = 0; i < n; ++i) c[i] = r.under[at[i]];
        const double a = std::accumulate(c.cbegin(), c.cend(), 0.0) * r.step;
        for (int i = 0; i < r.bg.size(); ++i) r.bg[i] -= r.under[i];
        if (a > 0) curves << c, area << a;
    }
    const int m = int(curves.size());
    const int i0 = at.first(), i1 = at.last(), through0 = averaged(r, i0), through1 = averaged(r, i1), n0 = through0 ? through0 : EndPoints, n1 = through1 ? through1 : EndPoints;
    const double s0 = r.sigma(i0) / std::sqrt(n0), s1 = r.sigma(i1) / std::sqrt(n1);
    QVector<double> low(n), high(n), bent(n), rest(n), weight(n);   // the background when one end is 1 sigma higher; another type; the misfit
    QVector<double> tail(n);   // a background through the data where the lines have not ended is too high by what they have there
    double var = 0, chi2 = 0, all = 0, part = 0, most = 0;
    for (int k : at) all += std::max(0., r.spec[k] - r.bg[k]), most = std::max(most, std::abs(r.bg[k] - r.bg[i0] - (r.bg[i1] - r.bg[i0]) * (r.be[k] - r.be[i0]) / (r.be[i1] - r.be[i0])));
    const bool straight = most < 0.02 * std::abs(r.bg[i1] - r.bg[i0]);
    for (int i = 0; i < n; ++i) {
        const int k = at[i];
        const double t = (r.be[k] - r.be[i0]) / (r.be[i1] - r.be[i0]), s = r.sigma(k);
        low[i] = s0 * (1 - t), high[i] = s1 * t, rest[i] = r.spec[k] - r.env[k];
        // the other type: a straight line, or for a straight line a Shirley step; the truth equally likely anywhere between: 1 sigma is 1/sqrt(3) of the way
        part += std::max(0., r.spec[k] - r.bg[k]);
        bent[i] = (r.bg[k] - r.bg[i0] - (r.bg[i1] - r.bg[i0]) * (straight && all > 0 ? part / all : t)) / std::sqrt(3.);
        for (const auto &c : curves) tail[i] += (through0 ? c.first() * (1 - t) : 0) + (through1 ? c.last() * t : 0);
        weight[i] = s > 0 ? 1 / (s * s) : 0, var += s * s * r.step * r.step, chi2 += rest[i] * rest[i] * weight[i] / n;
    }
    const auto sum = [&](const QVector<double> &v) { return std::accumulate(v.cbegin(), v.cend(), 0.0) * r.step; };
    if (m == 1) {   // the area above the background: every point counts once, those that set its ends less
        const double both = n * r.step * r.step * (s0 * s0 * (n0 + 1) + s1 * s1 * (n1 + 1)) / 2;
        const double noise = std::max(var + std::pow(sum(low), 2) + std::pow(sum(high), 2) - both, var / 4), off = sum(rest);
        out.noise = {{noise / area[0] / area[0]}};
        out.shape = {{(std::pow(sum(bent), 2) + std::pow(sum(tail), 2) + std::max(0., off * off - var)) / area[0] / area[0] + BackgroundFloor * BackgroundFloor}};
        return out;
    }
    QVector<QVector<double>> col = curves;
    for (int kind = 0; kind < 2; ++kind) for (int q = 0; q < m; ++q) {   // moved by 1 eV; twice as wide
        double mean = 0;
        for (int i = 0; i < n; ++i) mean += curves[q][i] * r.be[at[i]] * r.step / area[q];
        QVector<double> c(n);
        for (int i = 0; i < n; ++i) {
            const int a = std::max(0, i - 1), b = std::min(n - 1, i + 1);
            const double d = (curves[q][b] - curves[q][a]) / (r.be[at[b]] - r.be[at[a]]);
            c[i] = kind ? -(r.be[at[i]] - mean) * d - curves[q][i] : -d;
        }
        col << c;
    }
    const int p = 3 * m;
    const double whole = std::accumulate(area.cbegin(), area.cend(), 0.0);
    QVector<QVector<double>> a(p, QVector<double>(2 * p, 0.0));   // normal equations and their inverse
    for (int i = 0; i < p; ++i) {
        for (int j = 0; j < p; ++j) for (int k = 0; k < n; ++k) a[i][j] += col[i][k] * col[j][k] * weight[k];
        a[i][i] += i < m ? 0.1 * std::pow(area[i] / whole, 2) : 1, a[i][p + i] = 1;   // no more than about 3 times all lines, 1 eV, 100 %: solvable for equal curves, too
    }
    for (int i = 0; i < p; ++i) {
        const double d = a[i][i];
        for (double &v : a[i]) v /= d;
        for (int j = 0; j < p; ++j) if (j != i) { const double q = a[j][i]; for (int k = 0; k < 2 * p; ++k) a[j][k] -= q * a[i][k]; }
    }
    const auto taken = [&](const QVector<double> &back) {   // by how much each line grows when this is added to the data
        QVector<double> v(m, 0.0);
        for (int j = 0; j < p; ++j) {
            double s = 0;
            for (int k = 0; k < n; ++k) s += col[j][k] * weight[k] * back[k];
            for (int q = 0; q < m; ++q) v[q] += a[q][p + j] * s;
        }
        return v;
    };
    const auto l = taken(low), h = taken(high), b = taken(bent), e = taken(tail);
    for (int q = 0; q < m; ++q) {
        double off = 0;
        for (int i = 0; i < n; ++i) {   // the misfit belongs to the line that has the signal there
            double all = 0;
            for (const auto &c : curves) all += std::max(0., c[i]);
            if (all > 0) off += rest[i] * std::max(0., curves[q][i]) / all * r.step;
        }
        QVector<double> noise, shape;
        for (int o = 0; o < m; ++o) {
            noise << a[q][p + o] + l[q] * l[o] + h[q] * h[o];
            shape << b[q] * b[o] + e[q] * e[o] + std::max(0., chi2 - 1) * a[q][p + o] + (o == q ? BackgroundFloor * BackgroundFloor + std::max(0., off * off - var) / area[q] / area[q] : 0);
        }
        if (q < out.lines.size()) noise.resize(out.lines.size()), shape.resize(out.lines.size()), out.noise << noise, out.shape << shape;
    }
    return out;
}

void addSigma(Assessment *a, const Sample &s) {
    QVector<AmountPart> parts;
    QStringList none;
    struct Scan { Region::AreaErrors e; QMap<QString, double> own; };
    QVector<Scan> scans;
    QMap<QString, double> area, mean, photon;
    const OwnScans counted(s);   // a line with a scan of its own is counted there only (lineAreas): its peaks in other scans stay in their fit, not in its amount
    for (const Region &r : s.regions) {
        if (r.name != base(r.name)) continue;
        Scan c;
        for (const Component &k : r.components())
            if (const QString line = orbitalOf(k.name, r.name); std::isfinite(k.area) && !counted.elsewhere(r, k)) c.own[line] += k.area, mean[line] += k.area * k.centre;
        c.e = r.errors;
        for (auto l = c.own.cbegin(); l != c.own.cend(); ++l) if (*l > 0 && !c.e.lines.contains(l.key())) { c.e = errorsOf(r); break; }
        for (auto l = c.own.cbegin(); l != c.own.cend(); ++l) if (c.e.lines.contains(l.key())) area[l.key()] += *l, photon[l.key()] = std::isfinite(r.photon) ? r.photon : 1486.6;
        scans << c;
    }
    const auto both = [&](const QString &x, const QString &y, auto matrix) {
        double v = 0;
        for (const Scan &c : scans)
            if (const auto i = c.e.lines.indexOf(x), j = c.e.lines.indexOf(y); i >= 0 && j >= 0) v += (c.e.*matrix)[i][j] * c.own.value(x) / area[x] * c.own.value(y) / area[y];
        return v;
    };
    using E = Region::AreaErrors;
    for (const TotalRow &t : a->totals) {
        if (!(t.at > 0)) continue;
        AmountPart p;
        p.line = t.line, p.amount = t.at;
        if (area.value(t.line) > 0) {
            p.noise = std::sqrt(both(t.line, t.line, &E::noise)), p.area = std::sqrt(both(t.line, t.line, &E::shape));
            p.kinetic = photon[t.line] - mean[t.line] / area[t.line];
        } else none << t.line;
        // an at.% that may be off by d: the relative error of the amount that gives it
        const auto relative = [&](double d) { return d / t.at / std::max(1e-3, 1 - t.at / 100); };
        for (const TotalRow &o : a->totals)   // the element's other line: half of the disagreement
            if (o.counted == t.line && o.alone > 0 && o.alone < 100) p.factor = std::max(p.factor, relative(std::abs(o.alone - t.at) / 2));
        if (const auto c = a->corrected.constFind(t.line); c != a->corrected.constEnd())   // a range is given: 2 sigma reach its far end
            p.area = std::hypot(std::isfinite(p.area) ? p.area : 0, relative(std::max(std::abs(c->first - t.at), std::abs(c->second - t.at)) / 2));
        parts << p;
    }
    QVector<SharedError> shared;
    for (int i = 0; i < parts.size(); ++i) for (int j = 0; j < i; ++j)
        if (area.value(parts[i].line) > 0 && area.value(parts[j].line) > 0) shared << SharedError{i, j, both(parts[i].line, parts[j].line, &E::noise), both(parts[i].line, parts[j].line, &E::shape)};
    if (parts.size() < 2) return;   // one line is 100 at.% whatever its area
    a->sigma = atSigma(parts, shared);
    for (TotalRow &t : a->totals)
        if (const auto i = a->sigma.lines.indexOf(t.line); i >= 0 && t.at > 0) t.sigma = a->sigma.sigma(int(i)), t.sigmaStat = a->sigma.sigma(int(i), 1), t.sigmaSys = a->sigma.sigma(int(i), 2);
    for (const AmountPart &q : parts) for (TotalRow &t : a->totals)
        if (t.line == q.line) t.own = std::hypot(std::hypot(std::isfinite(q.noise) ? q.noise : 0, std::isfinite(q.area) ? q.area : 0), q.factor);
    a->sigmaText = QStringLiteral("± is 1σ: counting noise, background and fit, sensitivity factors (10 %).");
    if (!none.isEmpty()) a->sigmaText += QStringLiteral(" No spectrum: noise and background of %1 are not in it.").arg(none.join(QStringLiteral(", ")));
    else a->sigmaText += QStringLiteral(" Not in it: surface layers, uneven samples, elements not measured.");
}

}  // namespace xps
