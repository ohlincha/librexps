#pragma once
// The two answers per sample (amounts, species), one thing to do, and marks attached to the line, component, total,
// survey element or energy band they concern. Same rules and words as librexps_assess.py: change both together.
#include "core/model.h"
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
    QString counted;                 // the line that counts for it
    Level level = Level::Ok;
    QString text, details, topic;
    double effect = 0;               // at.% by which the other elements are affected
    QString answer, todo;            // internal
};
struct Answer { Level level = Level::Ok; QString text, todo = {}; };   // todo: what repairs this answer; empty when it can be reported
struct Assessment {
    QString sample;
    Answer amounts, species;
    QString checked;
    // the composition with overlapping 3p lines taken out of Li 1s and Al 2p, at the low and the high end of their share; each adds to 100
    struct Overlap { QString line; double low, high, timesLow, timesHigh, whole; };   // share of the overlapped line's signal, and signal per atom relative to it, at each end; its whole signal / fitted area
    QVector<Overlap> correctedFor;
    QMap<QString, QPair<double, double>> corrected;   // line -> at.% at the two ends
    QMap<QString, QString> explained;   // region -> what of the signal missing from its fit another line can explain
    QStringList notes;               // seen, but no reason to mark anything: only in the details
    QVector<Mark> marks;
    QVector<TotalRow> totals;        // worst first
};

bool fitAbove(const Region &r);   // a misfit that no missing signal explains
Assessment assess(const Sample &s, const TableMatch &table = TableMatch());   // after checkSample and applyTables
QString answerWords(Level l);                // Can be reported / Check first / Do not report
QString atText(const TotalRow &r);             // at.% for a table; in brackets when it is not in the 100 at.%
QString amountsTable(const Assessment &a);   // the copied table: the answer, then every row with its mark in words (tabs)
QString answersText(const Assessment &a);    // the report as text
QJsonObject toJson(const Assessment &a);

}  // namespace xps
