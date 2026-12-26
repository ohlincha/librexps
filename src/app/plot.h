#pragma once
// An x-y plot (QPainter): series of markers and/or lines, log axes, equal scaling (Nyquist), points marked as
// failing a check (a red ring), and a readout of the point under the mouse.
#include <QColor>
#include <QPainterPath>
#include <QPointF>
#include <QVector>
#include <QWidget>
#include <cmath>
#include <optional>

class Plot : public QWidget {
    Q_OBJECT
public:
    struct Series {
        QVector<QPointF> pts;
        QColor color;
        bool line = false, markers = true, dashed = false;
        QString label;
        QVector<bool> flagged;   // per point: ringed in red
        QVector<bool> faded;     // per point: drawn faint (outside the range used)
        QVector<double> yErr;    // per point: error bar (± this), 0 or missing: none
        QStringList text;        // per point: a short label next to it
        double size = 0;         // marker radius (0: automatic)
        bool ring = false;       // markers as open rings (a point read off another series)
        bool rightAxis = false;  // use the secondary vertical scale
        QVector<QColor> pointColor;   // per point: its own colour (e.g. a gradient by order); empty: the series colour
    };
    // what a check says about a place in the plot; a click on it emits noteClicked(id). Labels are placed where they cover
    // the least data, never over each other or the legend, and wrap inside a narrow plot.
    struct Note {
        enum Kind { Band, Arrow, Point, Label } kind = Label;   // shaded x range; from -> to; a pointer at the data near from.x; text only
        QPointF from, to;
        QColor color;
        QString title, text, id;   // the arrow's text (its distance) stands at its top
    };
    // something to drag with the left button: a dashed line over the whole height (Line) or a ring at a point (Spot)
    struct Grip {
        enum Kind { Line, Spot } kind = Line;
        QPointF at;
        QColor color;
        QString id, tip;
        int decimals = 1;        // of the energy beside the line
    };
    struct Tip { QPointF at; QString text; };   // shown when the mouse is near this point
    void setTips(const QVector<Tip> &t) { m_tips = t; }
    QVector<Tip> tips() const { return m_tips; }
    void setGrips(const QVector<Grip> &g) { m_grips = g, m_grip = -1; update(); }
    QVector<Grip> grips() const { return m_grips; }
    void setGripsOn(bool on) { m_gripsOn = on, m_grip = -1; }   // off: drawn, but every click is one in the plot
    QPointF pixel(QPointF at) const { return {px(at.x()), py(at.y())}; }   // where a point is drawn
    void setNotes(const QVector<Note> &n) { m_notes = n; update(); }
    QVector<QPair<QRectF, QString>> noteRects() const { return m_noteRects; }   // the labels as drawn, with their text (tests)
    explicit Plot(QWidget *parent = nullptr);
    void setSeries(const QVector<Series> &s);
    void setRightLabel(const QString &label);
    void setInteractionEnabled(bool enabled) { m_interactive = enabled; }
    void resetView();
    void showX(double lo, double hi);   // these x values, the y range as it is
    bool zoomed() const { return m_view.has_value(); }
    void zoomTo(double x0, double x1, double y0, double y1);   // axis units as drawn (remote control)
    void setLabels(const QString &x, const QString &y);
    void setLog(bool x, bool y);
    void lockX(double lo, double hi) { m_xLock = std::make_pair(lo, hi); update(); }   // x axis as another plot's
    void setYFrom(double lo, double hi) { m_yLo = lo, m_yHi = hi; update(); }   // the y axis follows the points with x in [lo, hi]; the others may run out of the plot
    void unlockX() { m_xLock.reset(); update(); }
    void setFixedLeftMargin(int px) { m_fixedLeft = px; update(); }   // > 0: plots stacked on one x axis line up
    void setReverseX(bool on) { m_reverseX = on; update(); }   // x grows to the left (XPS binding energy)
    void setRightLinear(bool on) { m_rightLinear = on; update(); }   // the right axis stays linear when y is log (Bode phase)
    void setEqualScale(bool on);   // same units per pixel on both axes (Nyquist)
    void setMinYSpan(double span) { m_minYSpan = span; update(); }   // > 0: the left y axis spans at least this (noise stays flat)
    // a green bar along the y axis over [lo, hi] (e.g. the range a resting potential may stay in and count as stable);
    // the y axis always shows all of it
    void setYBand(bool on, double lo = 0, double hi = 0, const QString &tip = QString());
    void setXMax(double x);        // > 0: the x axis ends there (zoom on the high-frequency part)
    void setPlaceholder(const QString &t);
    void setXCategories(const QStringList &c);   // x = 0, 1, 2 ... labelled with these (samples, layer counts)
    void clear();
    // a live plot: the latest point marked with a red open circle on top (seen where new data retraces old)
    void setLatest(bool on, QPointF at = {}, bool rightAxis = false);
    // Settings ▸ Show measured points: a marker at each point of every line, in every plot (remembered)
    static bool showPoints();
    static void setShowPoints(bool on);
    QSize sizeHint() const override { return {700, 420}; }
    QSize minimumSizeHint() const override { return {300, 200}; }

signals:
    void noteClicked(const QString &id);
    void gripMoved(const QString &id, QPointF to);   // let go at another place (data units); the axis along which it hardly moved keeps its value
    void gripReset(const QString &id);          // double click on it
    void clicked(QPointF at);                   // in data units, where no label is
    void xRangeChanged(double lo, double hi);   // the x axis as drawn (data units)

protected:
    void paintEvent(QPaintEvent *) override;
    void mouseMoveEvent(QMouseEvent *) override;
    void wheelEvent(QWheelEvent *e) override;
    void mousePressEvent(QMouseEvent *e) override;
    void mouseReleaseEvent(QMouseEvent *e) override;
    void mouseDoubleClickEvent(QMouseEvent *e) override;
    void leaveEvent(QEvent *) override;

private:
    QRectF area() const;
    int tickLabelWidth(double lo, double hi) const;   // px of the widest y tick label
    void updateMargins();
    int m_leftMargin = 78, m_rightMargin = 78, m_fixedLeft = 0;
    double tx(double v) const { return m_logX ? std::log10(v) : v; }
    double ty(double v) const { return m_logY ? std::log10(v) : v; }
    bool usable(const QPointF &p, bool right = false) const;
    double tyAxis(double v, bool right) const { return right && m_rightLinear ? v : ty(v); }
    void bounds();
    void boundsFree();
    double px(double x) const;
    double py(double y, bool right = false) const;
    struct ViewBounds {
        QRectF primary;
        double rightLo, rightHi;
    };
    void anchorView();
    void drawNotes(QPainter &p, const QRectF &r, const QRectF &legend);
    QString noteAt(const QPointF &p) const;
    QPointF valueAt(const QPointF &pixel) const;   // linear axes
    int gripAt(const QPointF &p) const;            // -1: none
    QPointF gripPixel(int k) const;                // the middle of its handle, while dragged the mouse
    void drawGrips(QPainter &p, const QRectF &r, const QRectF &legend);
    QVector<Tip> m_tips;
    QVector<Grip> m_grips;
    QVector<QRectF> m_gripTexts;                   // no label is written there
    int m_grip = -1;                               // the one being dragged
    bool m_gripsOn = true, m_overGrip = false;
    QVector<Series> m_s;
    QVector<Note> m_notes;
    QVector<QPair<QRectF, QString>> m_noteRects;
    QVector<QPair<QPainterPath, QString>> m_noteHits;   // where a click counts
    QPointF m_pressed;
    bool m_latestOn = false, m_latestRight = false;
    QPointF m_latest;
    QStringList m_cat;
    QString m_xl, m_yl, m_rightLabel, m_placeholder;
    bool m_logX = false, m_logY = false, m_equal = false, m_reverseX = false;
    double m_xMax = 0;
    double m_x0 = 0, m_x1 = 1, m_y0 = 0, m_y1 = 1;
    double m_right0 = 0, m_right1 = 1;
    bool m_interactive = true, m_dragging = false;   // zoom and pan in every plot (12-19)
    bool m_boxing = false;      // right-drag or Shift+drag: a box to zoom into
    QPointF m_boxFrom;
    QRectF m_resetRect;         // the "Auto scale" button, shown while zoomed
    std::optional<std::pair<double, double>> m_xLock;
    double m_yLo = -INFINITY, m_yHi = INFINITY;
    double m_lastX0 = NAN, m_lastX1 = NAN;
    std::optional<ViewBounds> m_view;   // axis units (log-transformed when applicable), y increasing upwards
    QPointF m_mouse{-1, -1};
    double m_minYSpan = 0;
    bool m_bandOn = false;
    double m_bandLo = 0, m_bandHi = 0;
    QString m_bandTip;
    bool m_rightLinear = false;
};
