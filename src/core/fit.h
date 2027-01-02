#pragma once
// Peak fitting: line shapes, backgrounds, least squares with constraints, and a model proposed by the program.
// Definitions and references: docs/fitting.md. Energies are binding energies as in Region::be.
#include "core/model.h"

#include <QJsonObject>
#include <QMap>
#include <QSet>
#include <algorithm>
#include <atomic>
#include <limits>

namespace xps {
struct Doublet;   // checks.h
namespace fit {

enum class Shape { Product, Sum, Voigt, Tail, VoigtTail };
inline bool hasTail(Shape s) { return s == Shape::Tail || s == Shape::VoigtTail; }
QString shapeName(Shape s);   // GLP, GLS, VOIGT, TAIL, VOIGT TAIL
// area 1; w = FWHM (Tail: of its symmetric part), m = Lorentzian fraction (docs/fitting.md)
QVector<double> shapeCurve(Shape s, const QVector<double> &e, double centre, double w, double m, double alpha = 0, double cut = 10);

struct Param {
    double value = NAN, lo = -std::numeric_limits<double>::infinity(), hi = std::numeric_limits<double>::infinity();
    bool fixed = false;
    QString tie, tieRegion;   // the peak (and region, when another) this one follows: its value + by (centre) or × by
    double by = 0, byErr = 0;   // byErr: 1 sigma of the factor
    double known = NAN, knownErr = 0;    // area only: the other line's area ÷ transmission, when it is not a region of this fit (survey)
    double prior = NAN, priorErr = NAN;  // set from these: the value expected and its 1 sigma; it takes part in the fit as one more measurement
    double err = NAN;         // 1 sigma; NaN: fixed or at a limit
    bool atLimit = false;
    static Param fix(double v) { Param p; p.value = v; p.fixed = true; return p; }
    static Param free(double v, double lo, double hi) { Param p; p.value = v; p.lo = lo; p.hi = hi; return p; }
    static Param tied(const QString &to, double by) { Param p; p.tie = to; p.by = by; return p; }
};

enum { Centre, Fwhm, Mix, Area, Alpha, Cut, WidthRatio, NParam };   // of a peak; WidthRatio: doublet partner ÷ main
enum { Level, Step, Slope, Curve, Twist, NBack };                          // of the background; Step: k (Shirley) or B (Tougaard); Curve, Twist (square, cube): only to try a bent background (backgroundSpread)

struct Peak {
    QString name, line;         // "C 1s 1", "C 1s"
    Shape shape = Shape::Product;
    Param p[NParam];
    double split = 0, ratio = 0;   // doublet: partner at centre + split, its area = ratio × the main one's (0: single)
    // results
    double top = NAN, topFwhm = NAN;     // maximum and FWHM of the (main) curve
    double backShift = NAN;              // largest change of the area with another background (cps eV)
    double areaT = NAN, at = NAN, atErr = NAN;   // area ÷ transmission; at.%
    bool merged = false;                 // one of several that a single peak with a tail replaces: no species
    bool sp2 = false;                    // a tail the data demand, as in graphite: the main peak is sp2 carbon, whatever its energy
    bool under = false;                  // the 3p line of another element, in every proposed model
    double perArea = 1;                  // areaT ÷ area
    int group = 0;                       // same number: they cannot be separated, their sum is the result (0: none)
    bool added = false;                  // only the larger of two models has it: it takes the last number, so the others have the same in both
    bool copy = false;                   // may be a copy of another peak, from uneven charging
    bool byHand = false;                 // the user said which line it is: no rule changes that
    QString suggestion;                  // species library
    QString from;                        // the line (of another region) that gives the area expected here; "given": the known area is the user's
    Peak();
};
struct Background {
    QString type = QStringLiteral("shirley");   // shirley, shirley-static, linear, tougaard, none
    Param p[NBack];
    double c = 1643;                            // Tougaard C (eV²)
    Background() { p[Slope] = p[Curve] = p[Twist] = Param::fix(0); }  // free slope: a straight line added to shirley or tougaard; always free in linear
};
// What the choice between the models tried adds to the uncertainties of a proposed one. It is saved with the model, because a saved fit is opened without the others
struct ChoiceSpread {
    QVector<QVector<double>> area, noise;   // added to Fit::areaCov and Fit::noiseCov
    QVector<double> centre, width;          // added to the variance of every position and width
    // what the search found, for the same remarks
    double tail = 0;                        // C 1s: how much larger (fraction) the area is with a weak tail that the data do not exclude
    int sp2 = 0;                            // C 1s: 1 graphite not excluded, 2 graphite or uneven charging, 3 graphite
    double plain = NAN;                     // reduced chi2 of the best fit with symmetric peaks only, when a tail was chosen
    int plainPeaks = 0;
    double cut = 0;                         // the signal at the end of the scan ÷ the height of the peak
    QStringList alone;                      // lines of other elements that describe the signal about as well without this line
    bool half = false;                      // only one peak of the doublet measured
    double cps = NAN;                       // the sum of the data it belongs to: on other data, or when the model is changed, it is not used
};
struct Model {
    QString region;
    double lo = NAN, hi = NAN;   // range (eV)
    Background back;
    QVector<Peak> peaks;
    ChoiceSpread choice;         // empty: only this model was fitted
};
struct Fit {
    bool ok = false;
    QString problem;             // why there is no (usable) fit
    QString remedy;              // and what to do
    bool stopped = false;        // by the caller: nothing else is set
    Model model;                 // with values and results
    QVector<double> be, bg, env; // the points of the range, increasing BE
    QVector<QVector<double>> curves;   // per peak, background not included
    double chi2 = NAN, chi2r = NAN, total = NAN, totalErr = NAN;   // total: area of the line itself
    double at = NAN, atErr = NAN;   // at.% of the line itself
    QString countedWith;         // the element is in the 100 at.% with this other line of it, not with this one: at is NaN
    double withAt = NAN, withErr = NAN;   // the at.% that line gives
    double backShift = NAN;      // largest change of the total with another background
    double low = NAN, high = NAN;       // the lowest and highest total among all backgrounds, this one included; NaN: not checked
    double atLow = NAN, atHigh = NAN;   // the same in at.%: with the other lines unchanged, and with one kind of background under all lines
    QMap<QString, double> byBack;       // the total with each other kind of background that the data allow
    QMap<QString, QVector<double>> byBackAreas;   // the same, each peak's area (a first line measured alone counts its doublet models' first lines)
    double select = NAN;         // chi2 with 1.5 % uncertainty of the shapes added, for choosing between models
    QVector<QVector<double>> areaCov;   // covariance of the components' areas (empty: singular)
    double noiseErr = NAN;       // totalErr without the uncertainty of the shape
    QVector<QVector<double>> noiseCov;  // areaCov without it (empty: the same)
    double corr = 1;             // factor on the variance of every parameter: neighbouring points share their noise
    int points = 0, nfree = 0;
    QString reject;              // proposal: why the data do not support a component of this model
    double deviation = 1;        // largest smoothed deviation from the data ÷ height of the signal
    double leaves = NAN;         // the end of the range (eV) where the background leaves the data: by more than 5 sigma of the noise and 2 %; NaN: it does not
    double residual = NAN;       // largest area the residual has over any stretch of the range (cps eV): what the fit leaves out or puts in excess in one place
    double residualNoise = NAN;  // 1 sigma of the noise in the residual, summed over the whole range (cps eV)
    double ownMiss = 0;          // the misfit under this line's own peaks (cps eV), whatever its sign, without the noise; 0: they describe the data there
    bool misses() const;         // the model does not describe the data: no amounts of components
    double totalOff() const { return 2 * residual / total; }   // how far the total may be wrong because of the misfit (fraction): the background hides about half of a missing peak
    double ownOff() const { return misses() || !(total > 0) ? 0 : std::min(0.19, 2 * ownMiss / total); }   // the same from ownMiss; below a fifth: part of it cancels, so alone it asks for a check only
    double wrongBy() const { return std::max(totalOff(), ownOff()); }
    bool sumDoubtful() const;    // the sum of the misfit is more than ± says, and more than the noise: what a line that takes its area from this one needs
    bool totalDoubtful() const;  // that, or the peaks themselves visibly miss the data: for the amount of this line
    bool shapeOnly = false;      // rejected as a species, yet a possible shape: counts in the uncertainty of the area
    QVector<double> noise;       // 1 sigma of each point, from the fitted curve
    // areas: of each of its peaks; peaks: which peak of this fit each is (empty: the same peaks in the same order). A background that
    // leaves peaks out is a model of its own: areasIn gives its areas on this fit's peaks, 0 for a peak it lacks; empty: not known
    struct Tried {
        double weight; QMap<QString, double> total; QVector<double> areas; QVector<int> peaks = {};
        QVector<double> areasIn(int n) const;
    };
    QVector<Tried> tried;        // the other backgrounds: how likely against this one, and the total of each line
    double backCov(const QString &a, const QString &b) const;   // covariance of two totals because of them
    double knownWeight = 1;      // weight of the known areas in the fit
};
// the model fitted to the region; ties to another region must have been made fixed values
// stop, here and below: set to true by another thread, it ends the calculation within 0.1 s; the result is then empty and says `stopped`
Fit fitRegion(const Region &r, const Model &m, const std::atomic_bool *stop = nullptr, bool retry = true);   // retry: once more from other start values when a peak ends at a limit; not for the many models of a proposal
void shapeSpread(const Region &r, Fit *f);   // adds to every uncertainty what the fit took as exactly known: shape, width relations, slope of the background
void addChoice(const Region &r, const ChoiceSpread &c, Fit *f);   // after shapeSpread: a saved model gets the uncertainty it had as a proposal
void setTotal(Fit *f, const QString &line);   // total and its uncertainty from the components that belong to this line
constexpr double WidthSpread = 0.10;   // what shapeSpread takes as the uncertainty of a width that was not fitted freely
constexpr double OwnMisfit = 2;   // chi2 per point under the own peaks of a line above which they visibly miss the data
constexpr double Misfit = 4;   // reduced chi2 above which the model does not describe the data: no amounts of components
// limits from the table "When the fit misses the data" in docs/fitting.md
inline bool Fit::misses() const { return chi2r > Misfit && (deviation >= 0.05 || totalOff() >= 0.05); }
inline bool Fit::sumDoubtful() const { return residual > 3 * residualNoise && totalOff() > std::max(0.025, totalErr / total); }
inline bool Fit::totalDoubtful() const { return sumDoubtful() || ownOff() > std::max(0.03, 0.5 * totalErr / total); }
// is the change with another background worth a remark? Limits from the table "Another background" in docs/fitting.md
inline bool backgroundMatters(const Fit &f) {
    // in at.%, as shown beside it; without a sensitivity factor the area
    const bool at = std::isfinite(f.at) && std::isfinite(f.atErr) && std::isfinite(f.atLow) && std::isfinite(f.atHigh);
    const double value = at ? f.at : f.total, e = at ? f.atErr : f.totalErr, err = std::isfinite(e) ? e : 0;
    const double shift = at ? std::max(f.at - f.atLow, f.atHigh - f.at) : f.backShift;
    return shift > 0.5 * err && shift + err > (at ? 0.09 : 0.125) * value && !(at && shift + err <= 0.4);
}
double countsPerCps(const Region &r);   // from the scatter between neighbouring points

// Every remark belongs to one of three questions: does this fit describe the data, can the amounts be reported, can the peaks be named?
enum class Topic { ThisFit, Amounts, Species };
enum class Weight { Info, Check, DoNotUse };   // what it does to the answer
struct Note {
    Topic topic = Topic::ThisFit;
    Weight weight = Weight::Info;
    QString text, remedy;        // remedy: what to do, empty when nothing is needed
    QVector<int> peaks;          // the numbers of the peaks it is about (numberOf); empty: the whole line
    QString brief = QString();   // what the answer says instead of the text, when it has said a part of it already
    bool first = false;          // stands before the amount
    bool range = false;          // asks for nothing but to report the amount with its ± or its range
    double lo = NAN, hi = NAN;   // the line of another element that is not in the fit: % of the signal expected to be it
    QString lacks = QString();   // which line that is
    QVector<int> doubtful = {};  // the numbers of peaks that are not to be reported, when the model shown has them
    bool distances = false;      // from the distances that several lines have in common: judged again when one of them takes its other model
    bool several = false;        // a peak of a tenth of the line or more has more than one name
};
struct Notes : QVector<Note> {
    QString join(const QString &with) const { QStringList t; for (const Note &n : *this) t << n.text; return t.join(with); }
};
int numberOf(const Fit &f, int peak);   // 1, 2, ... with increasing binding energy, all peaks of the scan counted; Peak::added after them
QVector<int> byEnergy(const Fit &f);    // the peaks in the order of their numbers
QVector<int> onlyIn(const Fit &big, const Fit &small);   // the peaks of the larger model that the smaller one does not have (nearest, within half the width); empty when the smaller one has some of its own, too

struct Proposal {
    Fit fit;                     // ok = false: refused, problem says why
    bool undecided = false;
    bool decided = false;        // the data allow two models and another line of the sample shows which: fit is that one, other the one left
    bool suffices = false;       // the peaks that only the larger model has are not detected: fit is the smaller one, other the larger one
    Fit other;                   // the model the data allow as well
    bool chosen = false;         // the user's choice is the other one: that one is saved as the result
    Notes notes;
    Notes otherNotes;            // the same for the other model, with its numbers of the peaks
    bool totalOnly = false;      // the components are no separate species: no names for them
    Fit bare;                    // refused with extra lines: these alone describe the data
    bool doubt = false;          // this line may not be there at all: the 3p line in another shape would do
    bool signal = false;         // refused although there is a signal
    bool cut = false;            // no area, because the scan ends inside the peak
    double limit = NAN;          // no peak: the area it could have at most (3 sigma)
    QVector<QPair<QString, double>> tried;   // model, BIC
};
// extra: lines of other elements that every model contains (Peak::under), their area known
Proposal propose(const Region &r, bool sodium = false, const QVector<Peak> &extra = {}, const std::atomic_bool *stop = nullptr);
QStringList linesAt(const Sample &s, const Region &r);   // what a peak of this scan can be counted as: its line, lines of other measured elements there, "not assigned"
Model modelFrom(const Region &r);          // an existing fit as the starting model
void backgroundSpread(const Region &r, Fit *f, const std::atomic_bool *stop = nullptr);   // stopped: as if not checked

struct SampleFit {
    bool stopped = false;        // no data and no fits then
    QString sample;
    QVector<Region> data;        // as read
    QVector<QPair<double, double>> survey;   // kept for the checks: elements seen there but not measured
    QStringList surveyLabels;
    QVector<Proposal> fits;      // one per data region
    QVector<Proposal> alone;     // the same before the lines were compared with each other: from here an edited sample goes on
    QMap<int, QString> doubtful; // of these, the 3p line that alone may be the whole signal
};
Doublet doubletOf(const QString &line, const QString &region);   // splitting and ratio of a line in this region, that of another element's 3p line too; 0, 0: one peak
QString areaSource(const SampleFit &f, int region, const QString &line);   // the fitted line of the sample that gives the area of this other element's line (Cu 3p in Al 2p: Cu 2p); empty: none
void takeArea(Model *m, const QString &peak);   // the area of all peaks of its line together comes from that line; the ratios among them stay
// models: region name -> model; other regions: from their own fit (own = false) or proposed
Sample lineNames(Sample s);   // scans named "K2p" or "K 2p3/2" are K 2p, unless there are several of it
SampleFit fitSample(const Sample &s, const QMap<QString, Model> &models = {}, bool own = true, const QString &only = QString(), const std::atomic_bool *stop = nullptr,
                    std::atomic_int *finished = nullptr, const QMap<QString, Model> &others = {},
                    const SampleFit *before = nullptr, const QSet<QString> &edited = {});   // finished: how many lines have their fit so far, for a progress display
                    // others: of a line in models, the model the data allow as well (from a saved fit)
                    // before: the fit of the same sample; only the edited lines and those that rest on them are fitted again
int partlyCharged(const Model &m);   // the number of species when only a part of the surface is charged: of each its drawn-out peak, then the sharp one at the same energy; 0: another model
Region toRegion(const Region &data, const Fit &f, bool doubt = false);   // for the checks: data + our background, components, envelope
Sample toSample(const SampleFit &f);
void amountsAgain(SampleFit *f);   // every at.% again from the fits as they are (after a fit was changed from outside)

QJsonObject toJson(const Model &m);
Model modelFromJson(const QJsonObject &o, QString *error);
QJsonObject toJson(const SampleFit &f);
bool isFitFile(const QString &path);
bool save(const QString &path, const QVector<SampleFit> &f, QString *error);
QByteArray saveBytes(const QVector<SampleFit> &f);   // what save writes
bool loadModels(const QString &path, QMap<QString, Model> *models, QString *error, QMap<QString, Model> *others = nullptr);   // others: the second model of an undecided line
bool loadFits(const QString &path, QVector<Sample> *samples, QString *error);   // data + curves, for the checks
QString table(const SampleFit &f);   // tab-separated, for copying
Notes notes(const QString &line, const Proposal &p);

// The area of one line that another line lets expect, and what the fit gave (cps eV)
struct Expected {
    QString line, from;          // Cu 3p, Cu 2p
    double area = NAN, err = NAN, fitted = NAN, fittedErr = NAN;
    bool misses = false;         // the fit of the other line does not describe its data
    bool differs = false;        // the fit is more than 2 sigma from the expected area
    QVector<int> peaks;
};
QVector<Expected> expected(const SampleFit &f, int region);

// Range: an amount to be reported as "from ... to", nothing else is to be done; None: no fit, so nothing to answer
enum class Verdict { Good, Range, NotDetected, Several, Check, Undecided, DoNotUse, None };   // Several: more than one compound has the energy of a peak that weighs
struct FitAnswer {
    Topic topic = Topic::ThisFit;
    Verdict verdict = Verdict::None;
    QString line, heading, text, remedy;
    QString tip;                 // the numbers behind the text
    QString link;                // another line of the sample that the text sends the reader to
    QVector<int> peaks;
};
struct FitAnswers {
    FitAnswer fit, amounts, species;
    Notes more;                  // remarks that the answers do not contain
};
FitAnswers answers(const SampleFit &f, int region);
bool covers(double top, double other, double otherFwhm);   // a peak of another line lies over this one: it says nothing about a compound
QString decides(const SampleFit &f, int region);   // two models: what another line says that decides for the larger one; empty: nothing decides
SampleFit otherModel(SampleFit f, int region);   // the user takes the other model of this undecided line: everything said is about it, and every at.% is calculated with it; lines whose area comes from this one are fitted again
// what another line of the sample says about a compound; NoWord: not measured there, or too weak to be seen
enum class Evidence { NoWord, Seen, Excluded };
Evidence evidence(const SampleFit &f, int region, const Peak &k, const QString &compound, double shift, QStringList *lines = nullptr, double part = 0.1);   // part: Excluded when even this part of the peak would be seen there
QStringList wouldDecide(const SampleFit &f, int region, const QString &names);   // lines not measured that would tell these compounds apart
bool clearlySeen(const Fit &f, const QString &line);   // only this line in the range, and its signal is far above the noise: a large ± then comes from the background and the shape, not from a missing line
bool noneDetected(const Fit &f, const QString &line);   // neither the total of this line nor one of its peaks reaches 3 sigma, and it is not clearly seen
double upperLimit(const Fit &f, const Peak &k);   // value + 3 sigma (at.%) of a peak that is not detected; NaN: it says nothing, more than half of the sample or more than twice the signal in the scan
double upperLimit(const Fit &f);   // of the line, without an at.% in cps eV
bool notDetected(const Peak &k);   // its area is below 3 sigma, or it has none
bool noArea(const Peak &k);   // the fit has put its area to 0, the limit: the data do not ask for this peak
QStringList unmeasured(const SampleFit &f);   // lines with a peak that has no area, of elements that no other line counts: every at.% is too high without them
double lostBy(const SampleFit &f, int region);   // the at.% of this line is not to be reported: the part of its area that may be wrong; 0: it can be reported, or it has none
// what the lines that lostBy() names do to the at.% of this one, all being normalised together
struct Shaken {
    QVector<int> by;             // these lines, the one that does most first
    double lo = NAN, hi = NAN;   // the at.% of this line with it, its ± and its other backgrounds
    bool more = false;           // it does more than ± and other backgrounds: to be checked
};
Shaken shakenBy(const SampleFit &f, int region);
QString shakenNote(const SampleFit &f);   // the same for the sample, in one sentence; empty: there is no such line
QString partOnly(const SampleFit &f);   // "C, K, F" when the at.% are of these only, because C 1s or O 1s was not measured and no survey shows that there is none; else empty
QString measured100(const SampleFit &f);   // what the 100 at.% are
QString footer(const SampleFit &f);   // the same with the ± in one line
QString reference(const SampleFit &f);   // what the binding energies are referenced to
// the line of another element in this scan (Cu 3p in Al 2p): its amount is that of the line it follows from (Cu 2p), shown here and added nowhere
struct Foreign {
    QString line, from;          // Cu 3p, Cu 2p
    QVector<int> peaks;          // places in the model, with increasing binding energy
    double area = 0, areaErr = NAN;
    double at = NAN, atErr = NAN;   // of the element; NaN: not known
    bool counted = false;        // the element is counted from here and nowhere else (K 2p in C 1s)
    bool open = false;           // its line misses the data: the amount is not good enough to be divided among the peaks
    bool same = false;           // another line of the element of this scan (W 5p in W 4f)
    QString why;                 // no amount: the reason
    // one peak of it: its part of the line and of the amount, by area
    double share(const Fit &f, int peak) const { return f.model.peaks[peak].p[Area].value / area; }
    double shareErr(const Fit &f, int peak) const;
    double atOf(const Fit &f, int peak) const { return counted ? f.model.peaks[peak].at : open && peaks.size() > 1 ? NAN : at * share(f, peak); }
    double atErrOf(const Fit &f, int peak) const { return counted ? f.model.peaks[peak].atErr : std::hypot(atErr * share(f, peak), at * shareErr(f, peak)); }
};
QVector<Foreign> foreign(const SampleFit &f, int region, const Fit &fit);
Foreign countedElsewhere(const Fit &f, const QString &line);   // the peaks of the line itself when its element is counted with another line: shares of that amount
// one peak in words, the same in the plot and the table
struct PeakText {
    QString label;               // short, for the plot: "Cu 3p", "LiF", "C-O"
    QString assignment, note;    // two notes: on two lines
    QString tip, what;           // the note in full, empty: it says all; the assignment in full, empty: it says all
    bool warn = false;           // the note concerns the use of the number
};
PeakText peakText(const SampleFit &f, int region, const Fit &fit, int peak);
QString notes(const SampleFit &f);   // the answers and the other remarks as text, for the command line

}  // namespace fit
}  // namespace xps
