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

QStringList Sample::totalsOff() const {
    QStringList r;
    for (const Finding &f : findings)
        if (f.level != Finding::Note && (f.topic == QLatin1String("unfitted") || f.topic == QLatin1String("notchecked") || f.topic == QLatin1String("edge")
                                          || f.topic == QLatin1String("transmission") || f.topic == QLatin1String("alignment")) && !r.contains(f.where)) r << f.where;
    r.sort();
    return r;
}

QString Sample::verdict() const {
    bool warn = false, species = false;
    for (const Finding &f : findings) {
        if (f.level == Finding::Stop && f.topic != QLatin1String("charging")) return QStringLiteral("Not reportable");
        species |= f.level == Finding::Stop;
        warn |= f.level == Finding::Warning;
    }
    if (species) return totalsOff().isEmpty() ? QStringLiteral("Not reportable: species. Element totals can be used")
                                              : QStringLiteral("Not reportable: species. Element totals need care: ") + totalsOff().join(QStringLiteral(", "));
    return warn ? QStringLiteral("Usable, with care") : QStringLiteral("Usable");
}

}  // namespace xps
