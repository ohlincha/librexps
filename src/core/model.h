#pragma once
// LibreXPS data: one region (spectrum, background, fitted components, envelope) and the findings about it.
// Components and envelope are absolute (background included); a missing point is NaN.
#include <QMap>
#include <QString>
#include <QStringList>
#include <QVector>
#include <cmath>

namespace xps {

// v with d decimals, rounded as printf (and Python) do: exact halves to even, unlike QString::number
inline QString fixed(double v, int d) { return QString::asprintf("%.*f", d, v); }

struct Component {
    QString name;
    double centre = NAN, height = 0, area = 0, areaT = 0, fwhm = 0;   // areaT: area ÷ analyser transmission
};

struct Region {
    QString name, path, sample;
    QVector<double> be, spec, bg, env, trans;
    QVector<double> under;           // the part of bg that is a fitted line of another element (Cu 3p under Al 2p); empty: none
    QVector<QPair<QString, QVector<double>>> comps;   // in file order
    double step = 0.1;
    double correction = NAN;   // charge correction found in a text export (eV)
    double photon = NAN;       // kinetic + binding energy (eV): which X-rays were used; NaN: the file does not say
    QVector<double> rawBe, rawEnv;   // text exports: BE as measured and the fit's columns as in the file (net), see place()
    QVector<QVector<double>> rawComps;
    double fine = NAN, fineErr = NAN;   // correction with the part below one step, and its uncertainty (eV)
    bool between = false;      // the fit was moved by a part of a step
    bool gaps = false;         // text export with rows left out (an empty intensity or background): the fit is not moved again
    double guess = NAN;        // the correction taken from the other regions
    bool ownShift = false;     // its correction clearly differs from the sample's
    QString alignProblem;
    int transMissing = 0;      // points whose transmission is missing or not positive (areas there not corrected)
    double exposure = NAN;     // s per point (dwell × sweeps); NaN: cps taken as counts (noise estimated)
    bool fromText = false;
    struct AreaErrors { QStringList lines; QVector<QVector<double>> noise, shape; };   // covariances of the areas of these lines, relative: 1 is (100 %)²
    AreaErrors errors;         // our own fit only: from counting noise, and from background and peak shape
    struct Other { QString line; double areaT = 0, err = NAN; };
    QVector<Other> others;     // our own fit only: 3p and Auger lines of other elements fitted here (area ÷ transmission, 1σ); part of bg, not in comps
    struct Names { QString text, todo; bool never = false, note = false, alt = false; };   // alt: the note names the peaks with their alternatives   // never: no compound may be named at all; note: only a remark, names may be given
    Names names;               // our own fit only: what the Fit page says against naming species from this line; empty: nothing
    struct Said { enum Use { None, Report, Range, Check, Not } use = None; QString text, todo; double from = NAN, to = NAN; };
    Said amount;               // our own fit only: what the Fit page says of the amount of this line (from, to: the range it reports)
    QString sp2;               // our own fit only: the C 1s component with the shape of graphite
    bool doubt = false;        // these describe the signal without this region's own line about as well
    const Other *other(const QString &line) const { for (const Other &o : others) if (o.line == line) return &o; return nullptr; }

    QVector<int> fitted() const;   // points with spectrum, background and envelope
    bool hasFit() const;
    double sigma(int i) const;     // counting noise of point i (cps)
    double auger = NAN;       // above this BE a peak is Na KLL (Auger), not O 1s: not part of chi2 (set by checkSample)
    double chi2() const;           // reduced χ² of the fit; its root is the residual in units of the noise (NaN: no fit)
    Component component(int k) const;
    QVector<Component> components() const;
    struct Lump { double be, area, z; };
    QVector<Lump> lumps() const;   // stretches above the fit beyond the noise
};

struct Finding {
    enum Level { Stop, Warning, Note } level = Note;
    QString where, what, todo;
    QString means;   // for non-experts: why it matters and what goes wrong in the numbers if it is ignored
    QString topic;   // the Help section that explains it (problems.html#topic)
};

// "What it means", or for laddering the peaks it concerns
inline QString meansLabel(const Finding &f) {
    return f.topic == QLatin1String("charging") && f.level == Finding::Stop ? QStringLiteral("Possible extra peaks") : QStringLiteral("What it means");
}

struct Sample {
    QString name;
    QString file;   // shown across samples: the xlsx file's name, or the text exports' common stem
    QVector<Region> regions;
    QStringList surveyLabels;
    QString surveyPath;                      // a survey in a text export of its own
    QVector<QPair<double, double>> survey;   // BE as recorded, cps ÷ transmission
    QStringList skipped;   // region sheets that could not be checked, with the reason
    QVector<Finding> findings;
    bool laddered() const;                 // laddering found: species cannot be assigned from this fit
};

QString base(const QString &region);   // without the " (2)" of a second scan

}  // namespace xps
