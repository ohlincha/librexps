#include "core/model.h"

#include <QRegularExpression>
#include <algorithm>

namespace xps {

QString base(const QString &region) {
    static const QRegularExpression re(QStringLiteral("\\s\\(\\d+\\)$"));
    return QString(region).remove(re);
}

QVector<int> Region::fitted() const {
    QVector<int> out;
    for (int i = 0; i < be.size(); ++i)
        if (std::isfinite(spec[i]) && std::isfinite(bg[i]) && std::isfinite(env[i])) out << i;
    return out;
}

bool Region::hasFit() const {
    for (int i = 0; i < be.size(); ++i)
        if (std::isfinite(env[i]) && std::isfinite(bg[i]) && env[i] != bg[i]) return true;
    return false;
}

double Region::sigma(int i) const {
    const double k = std::isfinite(exposure) && exposure > 0 ? exposure : 1.0;
    return std::sqrt(std::max(spec[i], 1 / k) / k);
}

double Region::chi2() const {
    const QVector<int> fit = fitted();
    if (fit.isEmpty()) return NAN;
    double chi = 0;
    int n = 0;
    for (int i : fit)
        if (!(be[i] >= auger && be[i] <= auger + 4)) chi += (spec[i] - env[i]) * (spec[i] - env[i]) / (sigma(i) * sigma(i)), ++n;
    return chi / std::max(1, n - 3 * int(comps.size()));
}

Component Region::component(int k) const {
    Component c;
    c.name = comps[k].first;
    const QVector<double> &y = comps[k].second;
    double top = -INFINITY;
    for (int i : fitted()) {
        if (!std::isfinite(y[i])) continue;
        const double v = y[i] - bg[i];
        if (v > top) top = v, c.centre = be[i];
        c.area += v;
        c.areaT += v / (trans.size() == be.size() && trans[i] > 0 ? trans[i] : 1.0);
    }
    if (!std::isfinite(c.centre)) return c;
    if (!(top > 0)) {   // nothing above the background: no position or width to speak of
        c.centre = NAN;
        return c;
    }
    c.height = top;
    double lo = INFINITY, hi = -INFINITY;
    for (int i : fitted())
        if (std::isfinite(y[i]) && y[i] - bg[i] >= top / 2) lo = std::min(lo, be[i]), hi = std::max(hi, be[i]);
    if (between && k < rawComps.size()) {   // position, height and width from the column itself, where the fit was calculated
        const QVector<double> &v = rawComps[k];
        int m = -1;
        for (int i = 0; i < v.size(); ++i) if (std::isfinite(v[i]) && (m < 0 || v[i] > v[m])) m = i;
        if (m >= 0 && std::abs(rawBe[m] - c.centre) <= 1.01 * step) {
            c.centre = rawBe[m], c.height = v[m], lo = INFINITY, hi = -INFINITY;
            for (int i = 0; i < v.size(); ++i) if (std::isfinite(v[i]) && v[i] >= v[m] / 2) lo = std::min(lo, rawBe[i]), hi = std::max(hi, rawBe[i]);
        }
    }
    c.fwhm = hi - lo;
    c.area *= step;
    c.areaT *= step;
    return c;
}

QVector<Component> Region::components() const {
    QVector<Component> out;
    for (int k = 0; k < comps.size(); ++k) {
        const Component c = component(k);
        if (std::isfinite(c.centre)) out << c;
    }
    return out;
}

QVector<Region::Lump> Region::lumps() const {
    const QVector<int> idx = fitted();
    const int n = idx.size();
    QVector<double> res(n), sig(n), sm(n);
    for (int j = 0; j < n; ++j) res[j] = spec[idx[j]] - env[idx[j]], sig[j] = sigma(idx[j]);
    const int m = step > 0 ? std::max(1, int(std::lround(0.25 / step))) : 1;
    for (int j = 0; j < n; ++j) {
        double s = 0;
        int c = 0;
        for (int q = std::max(0, j - m); q <= std::min(n - 1, j + m); ++q) s += res[q], ++c;
        sm[j] = s / c;
    }
    QVector<Lump> out;
    for (int j = 0; j < n; ++j) {
        if (!(sm[j] > 2 * sig[j] / std::sqrt(2.0 * m + 1))) continue;
        int k = j;
        while (k < n && sm[k] > 0) ++k;
        while (j > 0 && sm[j - 1] > 0) --j;
        double area = 0, var = 0;
        int top = j;
        for (int q = j; q < k; ++q) {
            area += res[q], var += sig[q] * sig[q];
            if (sm[q] > sm[top]) top = q;
        }
        const double z = var > 0 ? area / std::sqrt(var) : 0;
        if (z > 5) out << Lump{be[idx[top]], area * step, z};
        j = k;
    }
    return out;
}

bool Sample::laddered() const {
    for (const Finding &f : findings) if (f.level == Finding::Stop && f.topic == QLatin1String("charging")) return true;
    return false;
}

}  // namespace xps
