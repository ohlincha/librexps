#include <QSettings>
#include <QApplication>
#include "app/plot.h"
#include "app/theme.h"

#include <QFontDatabase>
#include <QMouseEvent>
#include <QWheelEvent>
#include <QFontInfo>
#include <QPainter>
#include <QPainterPath>
#include <algorithm>
#include <cmath>

Plot::Plot(QWidget *parent) : QWidget(parent) {
    setMouseTracking(true);
    setAutoFillBackground(false);
}

void Plot::setSeries(const QVector<Series> &s) {
    m_s = s;
    update();
}
void Plot::setRightLabel(const QString &label) {
    m_rightLabel = label;
    update();
}

void Plot::showX(double lo, double hi) {
    m_view.reset(), anchorView();
    if (m_view) m_view->primary.setLeft(lo), m_view->primary.setRight(hi);
    update();
}
void Plot::resetView() {
    m_view.reset();
    update();
}

void Plot::setLabels(const QString &x, const QString &y) {
    m_xl = x;
    m_yl = y;
    update();
}
void Plot::setLog(bool x, bool y) {
    if (m_logX != x || m_logY != y) m_view.reset();
    m_logX = x;
    m_logY = y;
    update();
}
void Plot::setEqualScale(bool on) {
    m_equal = on;
    update();
}
void Plot::setXMax(double x) {
    m_xMax = x;
    update();
}
void Plot::setPlaceholder(const QString &t) {
    m_placeholder = t;
    update();
}
void Plot::setXCategories(const QStringList &c) {
    m_cat = c;
    update();
}
void Plot::clear() {
    m_s.clear();
    m_notes.clear();
    update();
}

QRectF Plot::area() const {
    const int right = m_rightLabel.isEmpty() ? 18 : m_rightMargin;
    return QRectF(m_leftMargin, 16, std::max(10, width() - m_leftMargin - right), std::max(10, height() - 62));
}

void Plot::updateMargins() {
    // room for the widest tick label beside the rotated axis title (long labels, e.g. -0.040018, need more than 78 px);
    // worked out once per paint (area() is called for every point), never more than a third of the width
    const int cap = std::max(78, width() / 3);
    m_leftMargin = m_fixedLeft > 0 ? m_fixedLeft : std::clamp(tickLabelWidth(m_y0, m_y1) + 8 + 30, 78, cap);
    m_rightMargin = std::clamp(tickLabelWidth(m_right0, m_right1) + 7 + 30, 78, cap);
}

bool Plot::usable(const QPointF &p, bool right) const {
    return std::isfinite(p.x()) && std::isfinite(p.y()) && (!m_logX || p.x() > 0) && (!m_logY || (right && m_rightLinear) || p.y() > 0);
}

void Plot::bounds() {
    boundsFree();
    if (m_xLock) m_x0 = tx(m_xLock->first), m_x1 = tx(m_xLock->second);
    if (m_x0 != m_lastX0 || m_x1 != m_lastX1) {   // tell a plot stacked under this one (after this paint)
        m_lastX0 = m_x0, m_lastX1 = m_x1;
        const double a = m_x0, b = m_x1;
        QMetaObject::invokeMethod(this, [this, a, b] { emit xRangeChanged(m_logX ? std::pow(10, a) : a, m_logX ? std::pow(10, b) : b); }, Qt::QueuedConnection);
    }
}

void Plot::boundsFree() {
    if (m_view) {
        m_x0 = m_view->primary.left();
        m_x1 = m_view->primary.right();
        m_y0 = m_view->primary.top();
        m_y1 = m_view->primary.bottom();
        m_right0 = m_view->rightLo;
        m_right1 = m_view->rightHi;
        return;
    }
    double a = INFINITY, b = -INFINITY, c = INFINITY, d = -INFINITY;
    double rightLo = INFINITY, rightHi = -INFINITY;
    for (const Series &s : m_s)
        for (const QPointF &p : s.pts) {
            if (!usable(p, s.rightAxis) || (m_xMax > 0 && p.x() > m_xMax)) continue;
            a = std::min(a, tx(p.x()));
            b = std::max(b, tx(p.x()));
            if (p.x() < m_yLo || p.x() > m_yHi) continue;
            double &lo = s.rightAxis ? rightLo : c;
            double &hi = s.rightAxis ? rightHi : d;
            lo = std::min(lo, tyAxis(p.y(), s.rightAxis));
            hi = std::max(hi, tyAxis(p.y(), s.rightAxis));
        }
    for (const Series &s : m_s)
        for (int i = 0; i < s.pts.size() && i < s.yErr.size(); ++i) {
            const QPointF p = s.pts[i];
            if (!usable(p) || !(s.yErr[i] > 0) || m_logY) continue;
            double &lo = s.rightAxis ? rightLo : c;
            double &hi = s.rightAxis ? rightHi : d;
            lo = std::min(lo, p.y() - s.yErr[i]);
            hi = std::max(hi, p.y() + s.yErr[i]);
        }
    if (!std::isfinite(a)) a = 0, b = 1;
    if (!std::isfinite(c)) c = 0, d = 1;
    if (!std::isfinite(rightLo)) rightLo = 0, rightHi = 1;
    if (rightHi - rightLo < 1e-12) rightLo -= 0.5, rightHi += 0.5;
    const double margin = (rightHi - rightLo) * 0.06;
    rightLo -= margin;
    rightHi += margin;
    if (m_xMax > 0) b = tx(m_xMax);
    if (b - a < 1e-12) a -= 0.5, b += 0.5;
    if (m_bandOn && !m_logY && std::isfinite(m_bandLo) && std::isfinite(m_bandHi)) {
        c = std::min(c, m_bandLo);
        d = std::max(d, m_bandHi);
    }
    if (m_minYSpan > 0 && !m_logY && d - c < m_minYSpan) {
        const double mid = (c + d) / 2;
        c = mid - m_minYSpan / 2, d = mid + m_minYSpan / 2;
    }
    // a log axis spans at least 0.2 decades: a flat |Z| (a resistor) looks flat, its 0.05 % noise is not blown up
    if (m_logY && d - c < 0.2) {
        const double mid = (c + d) / 2;
        c = mid - 0.1, d = mid + 0.1;
    }
    if (d - c < 1e-12) c -= 0.5, d += 0.5;
    if (m_equal) {   // Nyquist: from zero, same scale on both axes
        a = std::min(a, 0.0);
        c = std::min(c, 0.0);
        const QRectF r = area();
        if (m_xMax > 0) {   // zoomed: the x range sets the scale, y follows
            const double s = (b - a) / r.width();
            d = c + s * r.height();
        } else {
            const double sx = (b - a) / r.width(), sy = (d - c) / r.height(), s = std::max(sx, sy) * 1.06;
            b = a + s * r.width();
            d = c + s * r.height();
        }
    } else if (!m_cat.isEmpty()) {
        a = -0.5, b = m_cat.size() - 0.5;
        const double py = (d - c) * 0.08;
        c -= py, d += py;
    } else {
        const double px = (b - a) * 0.04, py = (d - c) * 0.06;
        a -= m_logX ? 0 : px, b += m_logX ? 0 : px;
        c -= py, d += py;
    }
    // room above the data for the arrows and the words
    if (std::any_of(m_notes.cbegin(), m_notes.cend(), [](const Note &n) { return n.kind != Note::Band; })) d += 0.3 * (d - c);
    m_x0 = a;
    m_x1 = b;
    m_y0 = c;
    m_y1 = d;
    m_right0 = rightLo;
    m_right1 = rightHi;
}

void Plot::anchorView() {
    if (m_view) return;
    bounds();
    m_view = ViewBounds{QRectF(QPointF(m_x0, m_y0), QPointF(m_x1, m_y1)), m_right0, m_right1};
}

void Plot::setYBand(bool on, double lo, double hi, const QString &tip) {
    m_bandOn = on, m_bandLo = std::min(lo, hi), m_bandHi = std::max(lo, hi), m_bandTip = tip;
    update();
}

double Plot::px(double x) const {
    const QRectF r = area();
    const double f = (tx(x) - m_x0) / (m_x1 - m_x0);
    return r.left() + (m_reverseX ? 1 - f : f) * r.width();
}
double Plot::py(double y, bool right) const {
    const QRectF r = area();
    const double lo = right ? m_right0 : m_y0, hi = right ? m_right1 : m_y1;
    return r.bottom() - (tyAxis(y, right) - lo) / (hi - lo) * r.height();
}

static QVector<double> linTicks(double a, double b, int want, int &decimals) {
    if (!std::isfinite(a) || !std::isfinite(b) || !(b > a) || want < 1) return {};
    const double raw = (b - a) / want;
    const double power = std::floor(std::log10(raw)), mag = std::pow(10.0, power);
    if (!(mag > 0) || !std::isfinite(mag)) return {};
    double step = mag;
    for (double m : {1.0, 2.0, 2.5, 5.0, 10.0})
        if (m == 10.0 || m * mag >= raw) {
            step = m * mag;
            decimals = std::clamp(int(-power) + (m == 2.5 ? 1 : m == 10.0 ? -1 : 0), 0, 330);
            break;
        }
    QVector<double> t;
    const double start = std::ceil(a / step - 1e-9) * step;
    for (int j = 0; j <= want; ++j) {
        const double v = start + j * step;
        if (v > b + step * 1e-9) break;
        if (t.isEmpty() || v > t.last()) t << (std::abs(v) < step * 1e-9 ? 0 : v);
    }
    return t;
}

static QVector<QPair<double, bool>> logTicks(double lo, double hi) {
    QVector<QPair<double, bool>> ticks;
    const int first = int(std::clamp(std::floor(lo), -323.0, 308.0));
    const int last = int(std::clamp(std::ceil(hi), -323.0, 308.0));
    int labelled = 0;
    for (int e = first; e <= last; ++e)
        for (int m = 1; m < 10; ++m) {
            const double v = e + std::log10(m);
            if (v < lo - 1e-9 || v > hi + 1e-9) continue;
            ticks << qMakePair(v, m == 1);
            labelled += m == 1;
        }
    if (labelled < 2)
        for (auto &[v, label] : ticks) {
            const double mant = std::pow(10.0, v - std::floor(v + 1e-9));
            if (std::abs(mant - 2) < 1e-6 || std::abs(mant - 5) < 1e-6) label = true;
        }
    return ticks;
}

// powers of ten written as a person writes them: 10⁵, 2×10⁻⁴ (never 1e+04)
static QString superscript(int n) {
    static const QString digits = QStringLiteral("⁰¹²³⁴⁵⁶⁷⁸⁹");
    QString t = n < 0 ? QStringLiteral("⁻") : QString();
    for (QChar c : QString::number(std::abs(n))) t += digits[c.digitValue()];
    return t;
}
static QString fmt(double v) {
    const double a = std::abs(v);
    if (a == 0) return QStringLiteral("0");
    if (a >= 1e5 || a < 1e-3) {
        const int e = int(std::floor(std::log10(a)));
        const double m = v / std::pow(10.0, e);
        const QString ms = QString::number(m, 'g', 2);
        return (ms == QLatin1String("1") ? QString() : ms == QLatin1String("-1") ? QStringLiteral("−") : ms + QStringLiteral("×")) +
               QStringLiteral("10") + superscript(e);
    }
    const QString t = QString::number(v, 'g', 4);
    return t.contains(QLatin1Char('e')) ? QString::number(v, 'g', 6) : t;   // 10000, not 1e+04
}

static QString tickLabel(double v, int decimals) {
    if (v == 0) return QStringLiteral("0");
    const int exponent = int(std::floor(std::log10(std::abs(v))));
    if (decimals > 7 || exponent > 6) return fmt(v);
    return QString::number(v, 'f', decimals);
}

int Plot::tickLabelWidth(double lo, double hi) const {
    if (!(std::isfinite(lo) && std::isfinite(hi)) || hi <= lo) return 0;
    QFont small = font();
    small.setPixelSize(std::max(9, int(QFontInfo(font()).pixelSize() * 0.9)));
    const QFontMetrics fm(small);
    int w = 0, decimals = 0;
    if (m_logY) {
        for (const auto &t : logTicks(lo, hi))
            if (t.second) w = std::max(w, fm.horizontalAdvance(fmt(std::pow(10.0, t.first))));
    } else {
        for (double v : linTicks(lo, hi, 5, decimals)) w = std::max(w, fm.horizontalAdvance(tickLabel(v, decimals)));
    }
    return w;
}

void Plot::paintEvent(QPaintEvent *) {
    QPainter p(this);
    p.setRenderHint(QPainter::Antialiasing);
    const QPalette pal = palette();
    const QColor bg = pal.color(QPalette::Base), fg = pal.color(QPalette::Text);
    QColor grid = fg, muted = fg;
    grid.setAlphaF(0.12);
    muted.setAlphaF(0.65);
    p.fillRect(rect(), bg);
    bounds();
    updateMargins();
    const QRectF r = area();
    QFont small = font();
    small.setPixelSize(std::max(9, int(QFontInfo(font()).pixelSize() * 0.9)));
    p.setFont(small);
    // axes: ticks and grid
    auto axis = [&](bool horizontal) {
        const bool log = horizontal ? m_logX : m_logY;
        const double lo = horizontal ? m_x0 : m_y0, hi = horizontal ? m_x1 : m_y1;
        QVector<QPair<double, bool>> t;   // position in axis units, labelled
        int decimals = 0;
        if (log) {
            t = logTicks(lo, hi);
        } else if (horizontal && !m_cat.isEmpty()) {
            for (int k = 0; k < m_cat.size(); ++k) t << qMakePair(double(k), true);
        } else {
            // a cycle axis counts: whole numbers only (no "0.75" cycle)
            const bool counts = horizontal && m_xl == QLatin1String("Cycle");
            const QVector<double> ticks = linTicks(lo, hi, horizontal ? std::clamp(int(r.width() / 62), 2, 8) : 5, decimals);
            for (double v : ticks)
                if (!counts || std::abs(v - std::round(v)) < 1e-9) t << qMakePair(v, true);
            if (counts && t.size() < 2) {   // zoomed inside one or two cycles: plain ticks give the scale
                t.clear();
                for (double v : ticks) t << qMakePair(v, true);
            }
            if (counts && std::all_of(t.cbegin(), t.cend(), [](const auto &q) { return std::abs(q.first - std::round(q.first)) < 1e-9; }))
                decimals = 0;
        }
        for (const auto &[v, lab] : t) {
            const double f = (v - lo) / (hi - lo);
            const double pos = horizontal ? r.left() + (m_reverseX ? 1 - f : f) * r.width() : r.bottom() - f * r.height();
            p.setPen(QPen(grid, lab ? 1 : 0.5));
            if (horizontal) p.drawLine(QPointF(pos, r.top()), QPointF(pos, r.bottom()));
            else p.drawLine(QPointF(r.left(), pos), QPointF(r.right(), pos));
            if (!lab) continue;
            p.setPen(muted);
            QString s = log ? fmt(std::pow(10.0, v)) : tickLabel(v, decimals);
            if (horizontal && !m_cat.isEmpty()) {
                const double w = r.width() / m_cat.size();
                s = p.fontMetrics().elidedText(m_cat.value(int(std::lround(v))), Qt::ElideRight, int(w) - 4);
                p.drawText(QRectF(pos - w / 2, r.bottom() + 4, w, 18), Qt::AlignHCenter | Qt::AlignTop, s);
                continue;
            }
            if (horizontal) p.drawText(QRectF(pos - 45, r.bottom() + 4, 90, 18), Qt::AlignHCenter | Qt::AlignTop, s);
            else p.drawText(QRectF(0, pos - 9, r.left() - 8, 18), Qt::AlignRight | Qt::AlignVCenter, s);
        }
    };
    axis(true);
    axis(false);
    if (!m_rightLabel.isEmpty()) {
        p.setPen(muted);
        QVector<QPair<double, bool>> ticks;
        int decimals = 0;
        if (m_logY && !m_rightLinear) ticks = logTicks(m_right0, m_right1);
        else for (double v : linTicks(m_right0, m_right1, 5, decimals)) ticks << qMakePair(v, true);
        for (const auto &[v, labelled] : ticks) {
            const double y = r.bottom() - (v - m_right0) / (m_right1 - m_right0) * r.height();
            p.drawLine(QPointF(r.right(), y), QPointF(r.right() + 4, y));
            if (labelled)
                p.drawText(QRectF(r.right() + 7, y - 9, std::max(53.0, width() - r.right() - 37), 18), Qt::AlignLeft | Qt::AlignVCenter,
                           m_logY && !m_rightLinear ? fmt(std::pow(10.0, v)) : tickLabel(v, decimals));
        }
    }
    p.setPen(QPen(muted, 1));
    p.setBrush(Qt::NoBrush);
    p.drawRect(r);
    p.setFont(font());
    p.drawText(QRectF(r.left(), r.bottom() + 22, r.width(), 22), Qt::AlignHCenter, m_xl);
    p.save();
    p.translate(16, r.center().y());
    p.rotate(-90);
    p.drawText(QRectF(-r.height() / 2, -11, r.height(), 22), Qt::AlignCenter, m_yl);
    p.restore();
    if (!m_rightLabel.isEmpty()) {
        p.save();
        p.translate(width() - 16, r.center().y());
        p.rotate(90);
        p.drawText(QRectF(-r.height() / 2, -11, r.height(), 22), Qt::AlignCenter, m_rightLabel);
        p.restore();
    }
    bool any = false;
    for (const Series &s : m_s) any |= !s.pts.isEmpty();
    if (!any) {
        p.setPen(muted);
        p.drawText(r, Qt::AlignCenter | Qt::TextWordWrap, m_placeholder);
        return;
    }
    p.setClipRect(r.adjusted(-5, -5, 5, 5));
    for (const Note &n : m_notes)
        if (n.kind == Note::Band) {
            QColor c = n.color;
            c.setAlpha(38);
            p.fillRect(QRectF(QPointF(px(n.from.x()), r.top()), QPointF(px(n.to.x()), r.bottom())).normalized().intersected(r), c);
        }
    const QColor bad(200, 30, 30);
    for (const Series &s : m_s) {
        if (s.line && s.pts.size() > 1) {
            QPainterPath path;
            bool started = false;
            for (const QPointF &q : s.pts) {
                if (!usable(q, s.rightAxis)) {
                    started = false;
                    continue;
                }
                const QPointF z(px(q.x()), py(q.y(), s.rightAxis));
                if (!started) path.moveTo(z), started = true;
                else path.lineTo(z);
            }
            p.setPen(s.dashed ? QPen(s.color, 2, Qt::CustomDashLine) : QPen(s.color, 2));
            if (s.dashed) {
                QPen d = p.pen();
                d.setDashPattern({4, 3});
                p.setPen(d);
            }
            p.setBrush(Qt::NoBrush);
            p.drawPath(path);
        }
        for (int i = 0; i < s.pts.size() && i < s.yErr.size(); ++i) {
            const QPointF q = s.pts[i];
            if (!usable(q, s.rightAxis) || !(s.yErr[i] > 0)) continue;
            const double x = px(q.x()), y0 = py(q.y() - s.yErr[i], s.rightAxis), y1 = py(q.y() + s.yErr[i], s.rightAxis);
            p.setPen(QPen(s.color, 1.4));
            p.drawLine(QPointF(x, y0), QPointF(x, y1));
            p.drawLine(QPointF(x - 5, y0), QPointF(x + 5, y0));
            p.drawLine(QPointF(x - 5, y1), QPointF(x + 5, y1));
        }
        for (int i = 0; i < s.pts.size() && i < s.text.size(); ++i) {
            const QPointF q = s.pts[i];
            if (!usable(q, s.rightAxis) || s.text[i].isEmpty()) continue;
            p.setPen(fg);
            p.drawText(QPointF(px(q.x()) + 10, py(q.y(), s.rightAxis) + 18), s.text[i]);
        }
        const bool asPoints = !s.markers && s.line && showPoints();   // Settings ▸ Show measured points
        if (!s.markers && !asPoints) continue;
        const double rad = s.size > 0 ? s.size : asPoints || s.pts.size() > 400 ? (s.pts.size() > 2000 ? 1.4 : 2.2) : 3.2;
        for (int i = 0; i < s.pts.size(); ++i) {
            const QPointF q = s.pts[i];
            if (!usable(q, s.rightAxis)) continue;
            const QPointF z(px(q.x()), py(q.y(), s.rightAxis));
            if (s.ring) {
                p.setPen(QPen(s.color, 2));
                p.setBrush(Qt::NoBrush);
                p.drawEllipse(z, rad, rad);
                continue;
            }
            const bool faded = i < s.faded.size() && s.faded[i];
            if (faded && !r.contains(z)) continue;   // runs out of the plot
            QColor c = i < s.pointColor.size() && s.pointColor[i].isValid() ? s.pointColor[i] : s.color;
            if (faded) c.setAlphaF(0.3);
            p.setPen(QPen(c, 1.2));
            p.setBrush(faded ? QBrush(Qt::NoBrush) : QBrush(c));
            p.drawEllipse(z, rad, rad);
            if (i < s.flagged.size() && s.flagged[i]) {
                p.setPen(QPen(bad, 1.6));
                p.setBrush(Qt::NoBrush);
                p.drawEllipse(z, rad + 3, rad + 3);
            }
        }
    }
    if (m_bandOn && std::isfinite(m_bandLo) && std::isfinite(m_bandHi)) {   // green bar with brackets on the y axis
        const QRectF r = area();
        const double y0 = py(m_bandHi), y1 = py(m_bandLo);
        QColor g = Theme::current().green;
        QColor fill = g;
        fill.setAlpha(70);
        p.fillRect(QRectF(r.left() + 1, y0, 8, y1 - y0), fill);
        QColor shade = g;
        shade.setAlpha(18);
        p.fillRect(QRectF(r.left() + 9, y0, r.width() - 9, y1 - y0), shade);
        p.setPen(QPen(g, 2));
        p.drawLine(QPointF(r.left() + 1, y0), QPointF(r.left() + 16, y0));
        p.drawLine(QPointF(r.left() + 1, y1), QPointF(r.left() + 16, y1));
        p.drawLine(QPointF(r.left() + 1, y0), QPointF(r.left() + 1, y1));
        if (!m_bandTip.isEmpty()) {
            p.setFont(Theme::ui(11));
            p.drawText(QPointF(r.left() + 20, y0 - 4), m_bandTip);
        }
    }
    if (m_boxing) {
        p.setPen(QPen(Theme::current().accent, 1, Qt::DashLine));
        QColor f = Theme::current().accent;
        f.setAlpha(30);
        p.setBrush(f);
        p.drawRect(QRectF(m_boxFrom, m_mouse).normalized());
        p.setBrush(Qt::NoBrush);
    }
    if (m_latestOn && usable(m_latest)) {   // the latest point, on top of everything
        const QPointF z(px(m_latest.x()), py(m_latest.y(), m_latestRight));
        p.setPen(QPen(QColor(230, 40, 40), 2.2));
        p.setBrush(Qt::NoBrush);
        p.drawEllipse(z, 7, 7);
    }
    p.setClipping(false);
    // legend on a box, in the corner with the fewest data under it (top left when that is free); entries wrap onto
    // more rows when one row would be wider than the plot (never cut at its edge)
    struct Entry { const Series *s; QPoint at; };
    QVector<Entry> entries;
    int lw = 0, rows = 0;
    {
        const int room = std::max(60, int(r.width()) - 8);
        int x = 0;
        for (const Series &s : m_s) {
            if (s.label.isEmpty()) continue;
            const int w = p.fontMetrics().horizontalAdvance(s.label) + 46;
            if (x > 0 && x + w - 6 > room) x = 0, ++rows;
            entries.push_back({&s, QPoint(x, rows * 22)});
            x += w;
            lw = std::max(lw, x);
        }
        if (!entries.isEmpty()) ++rows;
        lw = std::min(lw, room + 6);
    }
    QPointF lo(r.left(), r.top());   // the legend's top left, less the inner margin
    if (lw > 0) {
        const QSizeF size(lw - 6, 8 + 22 * rows);
        const QPointF corners[4] = {r.topLeft(), QPointF(r.right() - size.width(), r.top()),
                                    QPointF(r.left(), r.bottom() - size.height()),
                                    QPointF(r.right() - size.width(), r.bottom() - size.height())};
        int bestHits = -1;
        for (const QPointF &c : corners) {
            const QRectF box(c, size);
            int hits = 0;
            for (const Series &s : m_s) {
                QPointF prev;
                bool havePrev = false;
                for (const QPointF &q : s.pts) {
                    if (!usable(q, s.rightAxis)) {
                        havePrev = false;
                        continue;
                    }
                    const QPointF z(px(q.x()), py(q.y(), s.rightAxis));
                    if (box.contains(z)) ++hits;
                    else if (s.line && havePrev) {   // a line crossing the box between two points
                        const int steps = std::min(200, int(QLineF(prev, z).length() / 4));
                        for (int k = 1; k < steps; ++k)
                            if (box.contains(prev + (z - prev) * (double(k) / steps))) {
                                ++hits;
                                break;
                            }
                    }
                    prev = z;
                    havePrev = true;
                }
            }
            if (bestHits < 0 || hits < bestHits) bestHits = hits, lo = c;
            if (hits == 0) break;
        }
        QColor box = bg;
        box.setAlphaF(0.88);
        p.setPen(Qt::NoPen);
        p.setBrush(box);
        p.drawRoundedRect(QRectF(lo.x() + 4, lo.y() + 3, lw - 10, 22 * rows), 3, 3);
    }
    for (const Entry &e : entries) {
        const Series &s = *e.s;
        const int lx = int(lo.x()) + 10 + e.at.x(), ly = int(lo.y()) + e.at.y();
        p.setPen(QPen(s.color, 2));
        if (s.line) p.drawLine(lx, ly + 14, lx + 18, ly + 14);
        else if (s.ring) {
            p.setBrush(Qt::NoBrush);
            p.drawEllipse(QPointF(lx + 9, ly + 14), 4.5, 4.5);
        } else {
            p.setBrush(s.color);
            p.drawEllipse(QPointF(lx + 9, ly + 14), 3.2, 3.2);
        }
        p.setPen(muted);
        // a single entry wider than the plot: shortened, not cut
        const int room = std::max(20, int(r.right()) - (lx + 24) - 4);
        p.drawText(lx + 24, ly + 19, p.fontMetrics().elidedText(s.label, Qt::ElideRight, room));
    }
    const QRectF words = lw > 0 ? QRectF(lo.x(), lo.y(), lw - 6, 8 + 22 * rows) : QRectF();
    drawGrips(p, r, words);
    drawNotes(p, r, words);
    // readout
    if (r.contains(m_mouse)) {
        double best = 30;
        QString read;
        for (const Series &s : m_s) {
            if (!s.markers) continue;
            for (const QPointF &q : s.pts) {
                if (!usable(q, s.rightAxis)) continue;
                const double d = std::hypot(px(q.x()) - m_mouse.x(), py(q.y(), s.rightAxis) - m_mouse.y());
                if (d < best)
                    best = d, read = QStringLiteral("%1, %2").arg(m_cat.isEmpty() ? fmt(q.x()) : m_cat.value(int(std::lround(q.x()))), fmt(q.y()));
            }
        }
        if (!read.isEmpty()) {
            p.setPen(fg);
            p.drawText(QRectF(r.right() - 300, r.top() + 4, 294, 20), Qt::AlignRight, read);
        }
    }
    // zoomed: a button back to the automatic scale (a double-click does the same)
    m_resetRect = QRectF();
    if (m_view && m_interactive) {
        const QRectF r = area();
        p.setFont(Theme::ui(11, QFont::DemiBold));
        const QString t = QStringLiteral("Auto scale");
        const double w = p.fontMetrics().horizontalAdvance(t) + 16;
        m_resetRect = QRectF(r.right() - w - 4, r.bottom() - 26, w, 22);
        p.setPen(QPen(Theme::current().accent, 1));
        p.setBrush(Theme::current().panel);
        p.drawRoundedRect(m_resetRect, 6, 6);
        p.drawText(m_resetRect, Qt::AlignCenter, t);
        p.setBrush(Qt::NoBrush);
    }
}

int Plot::gripAt(const QPointF &q) const {
    if (!m_gripsOn || !area().adjusted(-8, -8, 8, 8).contains(q)) return -1;
    for (int pass = 0; pass < 2; ++pass)   // a spot lies over the lines
        for (int k = 0; k < m_grips.size(); ++k) {
            const QPointF d = q - gripPixel(k);
            if (m_grips[k].kind == Grip::Spot ? pass == 0 && std::hypot(d.x(), d.y()) < 10 : pass == 1 && std::abs(d.x()) < 6) return k;
        }
    return -1;
}
QPointF Plot::gripPixel(int k) const {
    const QRectF r = area();
    const Grip &g = m_grips[k];
    const bool moves = k == m_grip;
    const double x = std::clamp(moves ? m_mouse.x() : px(g.at.x()), r.left(), r.right());
    return {x, g.kind == Grip::Line ? r.center().y() : moves ? std::clamp(m_mouse.y(), r.top(), r.bottom()) : py(g.at.y())};
}
QPointF Plot::valueAt(const QPointF &q) const {
    const double x = px(m_x0), y = py(m_y0);
    return {m_x0 + (q.x() - x) / (px(m_x1) - x) * (m_x1 - m_x0), m_y0 + (q.y() - y) / (py(m_y1) - y) * (m_y1 - m_y0)};
}
void Plot::drawGrips(QPainter &p, const QRectF &r, const QRectF &legend) {
    m_gripTexts.clear();
    for (int k = 0; k < m_grips.size(); ++k) {
        const Grip &g = m_grips[k];
        const double x = px(g.at.x());
        if (k != m_grip && (x < r.left() - 1 || x > r.right() + 1)) continue;   // zoomed away from it
        const QPointF c = gripPixel(k);
        if (g.kind == Grip::Spot) {
            if (!r.adjusted(-1, -1, 1, 1).contains(c)) continue;
            p.setPen(QPen(g.color, 2)), p.setBrush(palette().color(QPalette::Base));
            p.drawEllipse(c, 5.5, 5.5);
            m_gripTexts << QRectF(c.x() - 9, c.y() - 9, 18, 18);
            continue;
        }
        QPen dash(g.color, 1.2, Qt::CustomDashLine);
        dash.setDashPattern({4, 3});
        p.setPen(dash), p.drawLine(QPointF(c.x(), c.x() > legend.left() && c.x() < legend.right() ? legend.bottom() : r.top()), QPointF(c.x(), r.bottom()));   // not through the legend
        p.setPen(Qt::NoPen), p.setBrush(g.color), p.drawRoundedRect(QRectF(c.x() - 3, c.y() - 17, 6, 34), 2, 2);
        const QString t = QStringLiteral("%1 eV").arg(k == m_grip ? valueAt(c).x() : g.at.x(), 0, 'f', g.decimals);
        const double w = p.fontMetrics().horizontalAdvance(t) + 6;
        const bool right = c.x() < r.center().x();   // towards the middle, where there is room
        const QRectF b(right ? c.x() + 7 : c.x() - 7 - w, c.y() - 10, w, 20);
        QColor back = palette().color(QPalette::Base);
        back.setAlphaF(0.88);
        p.fillRect(b, back), p.setPen(g.color), p.drawText(b, Qt::AlignCenter, t);
        m_gripTexts << b << QRectF(c.x() - 5, c.y() - 19, 10, 38);
    }
    p.setBrush(Qt::NoBrush);
}

void Plot::mouseMoveEvent(QMouseEvent *e) {
    if (m_grip >= 0) { m_mouse = e->position(), update(); return; }
    if (!m_dragging && !m_boxing && (!m_grips.isEmpty() || !m_tips.isEmpty())) {
        const int k = gripAt(e->position());
        if (k >= 0) setCursor(m_grips[k].kind == Grip::Line ? Qt::SizeHorCursor : Qt::SizeAllCursor), setToolTip(m_grips[k].tip);
        else {
            if (m_overGrip) unsetCursor();
            const auto t = std::find_if(m_tips.cbegin(), m_tips.cend(), [&](const Tip &q) { return QLineF(pixel(q.at), e->position()).length() < 14; });
            setToolTip(t == m_tips.cend() ? QString() : t->text);
        }
        m_overGrip = k >= 0;
    }
    if (m_dragging) {
        const QPointF delta = e->position() - m_mouse;
        const QRectF r = area();
        if (!delta.isNull()) {
            anchorView();
            auto &view = *m_view;
            const double y = delta.y() / r.height();
            view.primary.translate((m_reverseX ? 1 : -1) * delta.x() * view.primary.width() / r.width(), y * view.primary.height());
            const double rightShift = y * (view.rightHi - view.rightLo);
            view.rightLo += rightShift;
            view.rightHi += rightShift;
        }
    }
    m_mouse = e->position();
    update();
}
void Plot::leaveEvent(QEvent *) {
    if (!m_dragging) m_mouse = QPointF(-1, -1);
    update();
}

void Plot::wheelEvent(QWheelEvent *e) {
    const QRectF r = area();
    // Shift turns the wheel sideways on some systems: either delta counts
    const int steps = e->angleDelta().y() != 0 ? e->angleDelta().y() : e->angleDelta().x();
    if (!m_interactive || !r.contains(e->position()) || steps == 0) {
        QWidget::wheelEvent(e);
        return;
    }
    anchorView();
    auto &view = *m_view;
    const auto &p = view.primary;
    const double factor = std::pow(0.8, steps / 120.0);
    // Ctrl: the x axis only; Shift: the y axis only; neither: both
    const bool onlyX = e->modifiers() & Qt::ControlModifier, onlyY = e->modifiers() & Qt::ShiftModifier;
    const double fx = onlyY ? 1 : factor, fy = onlyX ? 1 : factor;
    const double width = p.width() * fx, height = p.height() * fy;
    const double rightSpan = view.rightHi - view.rightLo, rightHeight = rightSpan * fy;
    const double fxp = (e->position().x() - r.left()) / r.width();
    const double x = m_reverseX ? 1 - fxp : fxp;
    const double y = (r.bottom() - e->position().y()) / r.height();
    const QRectF next(p.x() + x * (p.width() - width), p.y() + y * (p.height() - height), width, height);
    const double rightLo = view.rightLo + y * (rightSpan - rightHeight), rightHi = rightLo + rightHeight;
    if (std::isfinite(next.right()) && std::isfinite(next.bottom()) && std::isfinite(rightHi) &&
        next.right() > next.left() && next.bottom() > next.top() && rightHi > rightLo)
        view = {next, rightLo, rightHi};
    e->accept();
    update();
}

void Plot::zoomTo(double x0, double x1, double y0, double y1) {
    anchorView();
    const QRectF next(QPointF(tx(std::min(x0, x1)), ty(std::min(y0, y1))), QPointF(tx(std::max(x0, x1)), ty(std::max(y0, y1))));
    if (next.width() > 0 && next.height() > 0 && std::isfinite(next.right()) && std::isfinite(next.bottom())) {
        const double k0 = (next.top() - m_view->primary.top()) / m_view->primary.height();
        const double k1 = (next.bottom() - m_view->primary.top()) / m_view->primary.height();
        const double span = m_view->rightHi - m_view->rightLo;
        *m_view = {next, m_view->rightLo + k0 * span, m_view->rightLo + k1 * span};
    }
    update();
}

QString Plot::noteAt(const QPointF &q) const {
    for (int k = int(m_noteHits.size()) - 1; k >= 0; --k)   // labels and arrows lie over the bands
        if (m_noteHits[k].first.contains(q)) return m_noteHits[k].second;
    return QString();
}

void Plot::drawNotes(QPainter &p, const QRectF &r, const QRectF &legend) {
    m_noteRects.clear();
    m_noteHits.clear();
    if (m_notes.isEmpty()) return;
    // how much is drawn in each 6 px cell, summed from the top left, so any rectangle is counted at once
    const double cell = 6;
    const int nx = int(r.width() / cell) + 2, ny = int(r.height() / cell) + 2;
    QVector<int> used((nx + 1) * (ny + 1), 0);
    auto dot = [&](const QPointF &z) {
        const int i = int((z.x() - r.left()) / cell), j = int((z.y() - r.top()) / cell);
        if (i >= 0 && j >= 0 && i < nx && j < ny) used[(j + 1) * (nx + 1) + i + 1] = 1;
    };
    for (const Series &s : m_s) {
        QPointF prev;
        bool have = false;
        for (const QPointF &q : s.pts) {
            if (!usable(q, s.rightAxis)) { have = false; continue; }
            const QPointF z(px(q.x()), py(q.y(), s.rightAxis));
            const int n = have && s.line ? std::clamp(int(QLineF(prev, z).length() / 4), 1, 200) : 1;
            for (int k = 1; k <= n; ++k) dot(n == 1 ? z : prev + (z - prev) * (double(k) / n));
            prev = z, have = true;
        }
    }
    QVector<QRectF> taken;   // nothing else may be written there
    if (!legend.isNull()) taken << legend;
    taken << m_gripTexts;
    if (m_view) taken << m_resetRect.adjusted(-4, -4, 4, 4);
    auto isFree = [&](const QRectF &b) {
        return r.adjusted(2, 2, -2, -2).contains(b) && std::none_of(taken.cbegin(), taken.cend(), [&](const QRectF &t) { return t.intersects(b); });
    };
    p.save();
    p.setClipRect(r);
    p.setBrush(Qt::NoBrush);
    auto hit = [&](const QPainterPath &path, const QString &id) { if (!id.isEmpty()) m_noteHits << qMakePair(path, id); };
    for (const Note &n : m_notes)
        if (n.kind == Note::Band) {
            QPainterPath b;
            b.addRect(QRectF(QPointF(px(n.from.x()), r.top()), QPointF(px(n.to.x()), r.bottom())).normalized().intersected(r));
            hit(b, n.id);
        }
    QFont tf = font(), sf = font();
    tf.setPixelSize(14), tf.setWeight(QFont::DemiBold);
    sf.setPixelSize(13);
    struct Tip { QPointF at; QString text; QColor color; };
    QVector<Tip> tips;
    for (const Note &n : m_notes) {
        if (n.kind != Note::Arrow) continue;
        const QPointF a(px(n.from.x()), py(n.from.y()) - 5), b(px(n.to.x()), py(n.to.y()) - 6);
        if (!r.contains(a) && !r.contains(b)) continue;
        const bool under = legend.left() < std::max(a.x(), b.x()) && legend.right() > std::min(a.x(), b.x()) && legend.top() < r.center().y();
        const double top = std::max(under ? legend.bottom() + 2 : r.top() + 4, std::min(a.y(), b.y()) - 46);
        QPainterPath arc(a);
        arc.cubicTo(QPointF(a.x() + (b.x() - a.x()) * 0.15, top), QPointF(b.x() - (b.x() - a.x()) * 0.15, top), b);
        p.setPen(QPen(n.color, 2));
        p.drawPath(arc);
        const double ang = std::atan2(b.y() - arc.pointAtPercent(0.9).y(), b.x() - arc.pointAtPercent(0.9).x());
        for (double d : {2.6, -2.6}) p.drawLine(b, b + 10 * QPointF(std::cos(ang + d), std::sin(ang + d)));
        QPainterPathStroker st;
        st.setWidth(12);
        hit(st.createStroke(arc), n.id);
        for (int k = 0; k <= 60; ++k) dot(arc.pointAtPercent(k / 60.0));
        tips << Tip{arc.pointAtPercent(0.5), n.text, n.color};
    }
    QColor back = palette().color(QPalette::Base);
    back.setAlphaF(0.88);
    p.setFont(sf);
    for (const Tip &t : tips) {   // the distance at the top of its arrow; left out when there is no room (the table has it)
        const QSizeF size(p.fontMetrics().horizontalAdvance(t.text) + 6, 17);
        for (double up : {20.0, 37.0, 54.0}) {
            const QRectF b(QPointF(t.at.x() - size.width() / 2, t.at.y() - up), size);
            if (!isFree(b)) continue;
            p.fillRect(b, back);
            p.setPen(t.color);
            p.drawText(b, Qt::AlignCenter, t.text);
            taken << b;
            m_noteRects << qMakePair(b, t.text);
            break;
        }
    }
    for (int j = 1; j <= ny; ++j)
        for (int i = 1; i <= nx; ++i) used[j * (nx + 1) + i] += used[(j - 1) * (nx + 1) + i] + used[j * (nx + 1) + i - 1] - used[(j - 1) * (nx + 1) + i - 1];
    auto covered = [&](const QRectF &b) {
        const int i0 = std::clamp(int((b.left() - r.left()) / cell), 0, nx), i1 = std::clamp(int((b.right() - r.left()) / cell) + 1, 0, nx);
        const int j0 = std::clamp(int((b.top() - r.top()) / cell), 0, ny), j1 = std::clamp(int((b.bottom() - r.top()) / cell) + 1, 0, ny);
        return used[j1 * (nx + 1) + i1] - used[j0 * (nx + 1) + i1] - used[j1 * (nx + 1) + i0] + used[j0 * (nx + 1) + i0];
    };
    auto onBand = [&](const QRectF &b) {   // words over a band read as if they were about it
        return std::any_of(m_notes.cbegin(), m_notes.cend(), [&](const Note &n) {
            return n.kind == Note::Band && b.right() > std::min(px(n.from.x()), px(n.to.x())) && b.left() < std::max(px(n.from.x()), px(n.to.x())); });
    };
    // a label that stands over the maximum of another peak, or beyond it, reads as if it were that one's
    auto overOther = [&](const QRectF &b, const Note &own) {
        return std::count_if(m_notes.cbegin(), m_notes.cend(), [&](const Note &n) { return &n != &own && n.kind == Note::Label && px(n.from.x()) > std::min(b.left(), px(own.from.x())) - 3 && px(n.from.x()) < std::max(b.right(), px(own.from.x())) + 3; });
    };
    for (const Note &n : m_notes) {
        if (n.title.isEmpty()) continue;
        double x = px(n.from.x()), y = r.top() + 40;
        double x1 = n.kind == Note::Band ? px(n.to.x()) : x;
        if (x > x1) std::swap(x, x1);
        if (x1 < r.left() || x > r.right()) continue;   // zoomed away from it
        if (n.kind == Note::Point) {   // the data there
            double best = 1e9;
            for (const Series &s : m_s)
                if (s.markers || s.line)
                    for (const QPointF &q : s.pts)
                        if (usable(q) && std::abs(q.x() - n.from.x()) < best) best = std::abs(q.x() - n.from.x()), y = py(q.y());
        } else if (n.kind == Note::Label) y = py(n.from.y());
        const QFontMetrics fm(tf), fs(sf);
        QRectF spot;
        QSizeF ts, ss;
        double cost = 1e18;
        for (double w : {260.0, 190.0, 130.0}) {
            w = std::min(w, r.width() - 24);
            ts = QSizeF(fm.boundingRect(QRect(0, 0, int(w), 999), Qt::TextWordWrap, n.title).size());
            ss = n.text.isEmpty() ? QSizeF(0, 0) : QSizeF(fs.boundingRect(QRect(0, 0, int(w), 999), Qt::TextWordWrap, n.text).size());
            const QSizeF size(std::max(ts.width(), ss.width()) + 14, ts.height() + ss.height() + 8);
            for (double cy = r.top() + 4; cy + size.height() < r.bottom() - 2; cy += 6)
                for (double cx = r.left() + 4; cx + size.width() < r.right() - 2; cx += 6) {
                    const QRectF b(QPointF(cx, cy), size);
                    if (!isFree(b)) continue;
                    const double dx = std::max({0.0, x - b.right(), b.left() - x1}), dy = std::max({0.0, y - b.bottom(), b.top() - y});
                    const double c = 60.0 * covered(b) + 1.0 * dx + 0.6 * dy + (n.kind == Note::Point && std::hypot(dx, dy) < 26 ? 200 : 0) + (w < 200 ? 30 : 0)
                        + (n.kind == Note::Band ? 0.5 * std::abs(b.center().x() - (x + x1) / 2) : 0) + (n.kind == Note::Label ? (onBand(b) ? 150 : 0) + 260.0 * overOther(b, n) + 0.1 * std::abs(b.center().x() - x) : 0);
                    if (c < cost) cost = c, spot = b;
                }
            if (!spot.isNull() && cost < 300 && !(n.kind == Note::Label && overOther(spot, n))) break;   // else try narrower
        }
        if (spot.isNull()) continue;   // no room at all: the words also stand under the plot
        if (n.kind == Note::Point) {
            const QPointF at(x, y), near(std::clamp(x, spot.left(), spot.right()), std::clamp(y, spot.top(), spot.bottom()));
            const QLineF l(near, at);
            if (l.length() > 14) {
                const QPointF tip = at - (at - near) * (7 / l.length());
                p.setPen(QPen(n.color, 2));
                p.drawLine(near, tip);
                const double ang = std::atan2(tip.y() - near.y(), tip.x() - near.x());
                for (double d : {2.6, -2.6}) p.drawLine(tip, tip + 9 * QPointF(std::cos(ang + d), std::sin(ang + d)));
            }
        }
        p.fillRect(spot, back);
        p.setFont(tf);
        p.setPen(n.color);
        const QRectF in = spot.adjusted(7, 4, -5, 0);
        p.drawText(in, Qt::TextWordWrap, n.title);
        p.setFont(sf);
        p.setPen(palette().color(QPalette::Text));
        p.drawText(in.translated(0, ts.height()), Qt::TextWordWrap, n.text);
        taken << spot;
        m_noteRects << qMakePair(spot, n.title);
        QPainterPath b;
        b.addRect(spot);
        hit(b, n.id);
    }
    p.restore();
    p.setFont(font());
}

void Plot::mousePressEvent(QMouseEvent *e) {
    if (m_interactive && e->button() == Qt::LeftButton && m_view && m_resetRect.contains(e->position())) {
        resetView();
        return;
    }
    const bool box = e->button() == Qt::RightButton || (e->button() == Qt::LeftButton && (e->modifiers() & Qt::ShiftModifier));
    if (m_interactive && box && area().contains(e->position())) {
        m_boxing = true;
        m_boxFrom = m_mouse = e->position();
        setCursor(Qt::CrossCursor);
        return;
    }
    if (e->button() == Qt::LeftButton)
        if (const int k = gripAt(e->position()); k >= 0) {
            m_pressed = m_mouse = e->position(), m_grip = k;
            update();
            return;
        }
    if (m_interactive && e->button() == Qt::LeftButton && area().contains(e->position())) {
        m_dragging = true;
        m_pressed = m_mouse = e->position();
        setCursor(Qt::ClosedHandCursor);
    } else {
        QWidget::mousePressEvent(e);
    }
}

void Plot::mouseReleaseEvent(QMouseEvent *e) {
    if (m_grip >= 0 && e->button() == Qt::LeftButton) {
        const QPointF d = e->position() - m_pressed;
        const Grip g = m_grips[m_grip];
        m_mouse = e->position();
        QPointF to = valueAt(gripPixel(m_grip));
        m_grip = -1, update();
        if (d.manhattanLength() < 4) return;
        if (std::abs(d.x()) < 4) to.setX(g.at.x());
        if (std::abs(d.y()) < 4 || g.kind == Grip::Line) to.setY(g.at.y());
        if (to != g.at) emit gripMoved(g.id, to);
        return;
    }
    if (e->button() == Qt::LeftButton && m_dragging && (e->position() - m_pressed).manhattanLength() < 4)
    {
        if (const QString id = noteAt(e->position()); !id.isEmpty()) emit noteClicked(id);
        else if (!m_logX && !m_logY) emit clicked(valueAt(e->position()));
    }
    if (m_boxing) {
        m_boxing = false;
        unsetCursor();
        const QRectF r = area();
        const QRectF b = QRectF(m_boxFrom, e->position()).normalized().intersected(r);
        if (b.width() > 6 && b.height() > 6) {   // pixels to axis units, both y axes
            anchorView();
            auto &v = *m_view;
            auto ax = [&](double x) {
                const double f = (x - r.left()) / r.width();
                return v.primary.left() + (m_reverseX ? 1 - f : f) * v.primary.width();
            };
            auto ky = [&](double y) { return (r.bottom() - y) / r.height(); };
            const double rs = v.rightHi - v.rightLo;
            const double y0 = v.primary.top() + ky(b.bottom()) * v.primary.height(), y1 = v.primary.top() + ky(b.top()) * v.primary.height();
            v = {QRectF(QPointF(std::min(ax(b.left()), ax(b.right())), y0), QPointF(std::max(ax(b.left()), ax(b.right())), y1)), v.rightLo + ky(b.bottom()) * rs, v.rightLo + ky(b.top()) * rs};
        }
        update();
        return;
    }
    if (m_dragging && e->button() == Qt::LeftButton) {
        m_dragging = false;
        unsetCursor();
    } else {
        QWidget::mouseReleaseEvent(e);
    }
}

void Plot::mouseDoubleClickEvent(QMouseEvent *e) {
    if (const int k = gripAt(e->position()); k >= 0 && e->button() == Qt::LeftButton) { emit gripReset(m_grips[k].id); return; }
    if (m_interactive && e->button() == Qt::LeftButton && area().contains(e->position())) resetView();
    else QWidget::mouseDoubleClickEvent(e);
}

void Plot::setLatest(bool on, QPointF at, bool rightAxis) {
    m_latestOn = on;
    m_latest = at;
    m_latestRight = rightAxis;
    update();
}

namespace {
int g_points = -1;   // -1: not read yet
}

bool Plot::showPoints() {
    if (g_points < 0) g_points = QSettings().value(QStringLiteral("gui/showPoints"), false).toBool() ? 1 : 0;
    return g_points == 1;
}

void Plot::setShowPoints(bool on) {
    g_points = on ? 1 : 0;
    QSettings().setValue(QStringLiteral("gui/showPoints"), on);
    for (QWidget *w : QApplication::allWidgets())
        if (auto *pl = qobject_cast<Plot *>(w)) pl->update();
}
