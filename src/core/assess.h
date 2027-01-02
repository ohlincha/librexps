#pragma once
// The two answers per sample (amounts, species), one thing to do, and marks attached to the line, component, total,
// survey element or energy band they concern. Same rules and words as librexps_assess.py: change both together.
#include "core/model.h"
#include "core/sigma.h"
#include "core/summary.h"

#include <QJsonObject>

namespace xps {

enum class Level { Ok, Change, Check, No };   // Change: fine itself, but will change when another total is known

struct Mark {
    QString place;                   // sample, line, component, band, total, survey
    Level level = Level::Check;
    QString line;                    // region or line ("Li 1s")
    QString component, partner;      // component; what it may be a copy of (draw the arrow partner -> component)
    double distance = NAN;           // eV between the two
    double from = NAN, to = NAN;     // energy band of an overlap, or of a line in the survey (eV)
    QString element, text, details, topic;   // topic: Help section
    QString other, share, basis, todo;       // band: the line that lies there (Fe 3p), its share, where that comes from, what settles it
};
struct TotalRow {
    QString line;
    double at = NAN, table = NAN;    // NaN: not measured, or not in the 100 at.% / not in the table
    double alone = NAN;              // a second line of an element: the at.% if this line counted in place of the other one
    double sigma = NAN, sigmaStat = NAN, sigmaSys = NAN;   // 1 sigma of at; NaN: a second line, or the only line
    QString counted;                 // the line that counts for it
    QString factor;                  // a first line measured alone: which factor (factorNote), said in the note beside the at.%
    double rsf = NAN;                // the factor the at.% was calculated with (the window's column); NaN: none
    Level level = Level::Ok;
    QString text, details, topic;
    double lo = NAN, hi = NAN;       // at.% with an overlapping line of another element taken out, the least and the most
    double limit = NAN;              // nothing found, or not significant: at most this much (at.%)
    double own = NAN;                // 1 sigma of the amount itself, as a fraction, without what the other lines do to the sum
    double from = NAN, to = NAN;     // at.% within 2 sigma, never below 0 or above 100
    enum Use { NoAmount, Report, Ratio, Range, Limit, CheckFirst, Not } use = NoAmount;   // Ratio: only among the lines that are certain
    double ratio = NAN, ratioSigma = NAN;   // at.% among those lines alone
    QString why;                     // the reason for use, one sentence
    QString range;                   // the range as the Fit page writes it; empty: from the numbers here
    double effect = 0;               // at.% by which the other elements are affected
    QString answer, todo;            // internal
};
struct Answer { Level level = Level::Ok; QString text, todo = {}, word = {}; };   // todo: what repairs this answer; empty when it can be reported. word: in place of the usual word for the level
struct Assessment {
    QString sample;
    Answer amounts, species;
    Answer amountsBefore, speciesBefore;   // from the checks alone, without the uncertainties (as in Python)
    QString checked;
    // the composition with overlapping 3p lines taken out of Li 1s and Al 2p, at the low and the high end of their share; each adds to 100
    struct Overlap { QString line; double low, high, timesLow, timesHigh, whole; };   // share of the overlapped line's signal, and signal per atom relative to it, at each end; its whole signal / fitted area
    QVector<Overlap> correctedFor;
    QMap<QString, QPair<double, double>> corrected;   // line -> at.% at the two ends
    QMap<QString, QString> explained;   // region -> what of the signal missing from its fit another line can explain
    QStringList remarks;             // what the Fit page notes at a species without a verdict (energy not in the compound list): only in the details
    QStringList notes;               // seen, but no reason to mark anything: only in the details
    QStringList names;               // why species of a line are not to be named as they stand, one sentence or two for each line (see addNames)
    QVector<Mark> marks;
    QVector<TotalRow> totals;        // worst first
    AtSigma sigma;                   // of the at.%, with the covariances; empty: fewer than two lines
    struct Limit { QString line; double at; };
    QVector<Limit> limits;           // no scan, nothing in the survey: at most this much (at.%)
    struct Polymer { QString name, verdict; double be = NAN, lo = NAN, hi = NAN; QString why, other, text; };   // verdict: supported, possible, excluded, undecided
    QVector<Polymer> polymers;       // which polymer or coating the C 1s peaks can be
    QString sigmaText;               // what ± contains, two short sentences
};

// one overlap correction: the share of the line's signal that is another element's 3p line, at its two ends (s), the 3p signal
// per atom relative to the line's (t), the line's whole signal relative to the fitted; acquired: that element is counted from
// its own line; times > 1: one peak of its doublet was fitted
struct OverlapTerm { QString line, main; double s[2], t[2], whole = 1, times = 1; bool acquired = true; };
// the corrected composition, lowest and highest of each line over every combination of the ends of independent overlaps
// and where the shares of one line add to 1 (each term's share and signal per atom stay together); only: this line alone corrected
QMap<QString, QPair<double, double>> overlapEnds(const QMap<QString, double> &at, const QVector<OverlapTerm> &terms, const QString &only = {});
// each term's share of its line, lowest and highest, with the other terms on that line anywhere within their ranges
QVector<QPair<double, double>> overlapShares(const QVector<OverlapTerm> &terms);
// a window of a survey (BE, counts): the area above its background and that area's standard deviation, the noise of the
// background's ends included; (0, 0) when the survey does not cover the whole window
QPair<double, double> surveyArea(const QVector<QPair<double, double>> &points, double lo, double hi);
void decideAmounts(Assessment *a, const QMap<QString, Region::Said> &said = {});   // which amounts can be reported, which only as a ratio, range or limit; the headline says the same
bool fitAbove(const Region &r);   // a misfit that no missing signal explains
Assessment assess(const Sample &s, const TableMatch &table = TableMatch());   // after checkSample and applyTables
Finding changeBetween(const Sample &a, const Assessment &x, const Sample &b, const Assessment &y);   // the amounts that changed; empty: nothing to compare
QString answerWords(const Answer &a);
QString answerWords(Level l);                // Can be reported / Check first / Do not report
QString noteText(const TotalRow &r);           // the note beside the amount
QString atText(const TotalRow &r);             // at.% for a table; in brackets when it is not in the 100 at.%
QString limitsText(const Assessment &a);        // the elements not seen in the survey, with their limits
QString amountsTable(const Assessment &a);   // the copied table: the answer, then every row with its mark in words (tabs)
QString answersText(const Assessment &a);    // the report as text
QJsonObject toJson(const Assessment &a);

}  // namespace xps
