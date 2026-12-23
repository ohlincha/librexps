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
    QVector<QPair<QString, QVector<double>>> comps;   // in file order
    double step = 0.1;
    double correction = NAN;   // charge correction found in a text export (eV)
    QVector<double> rawBe, rawEnv;   // text exports: BE as measured and the fit's columns as in the file (net), see place()
    QVector<QVector<double>> rawComps;
    double fine = NAN, fineErr = NAN;   // correction with the part below one step, and its uncertainty (eV)
    bool between = false;      // the fit was moved by a part of a step
    double guess = NAN;        // the correction taken from the other regions
    bool ownShift = false;     // its correction clearly differs from the sample's
    QString alignProblem;
    int transMissing = 0;      // points whose transmission is missing or not positive (areas there not corrected)
    double exposure = NAN;     // s per point (dwell × sweeps); NaN: cps taken as counts (noise estimated)
    bool fromText = false;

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
