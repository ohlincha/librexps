#pragma once
// The analyst's summary table (blocks of BE, FWHM, at.% per sample, a label after each block), the checks of a
// sample against it, and quantification with relative sensitivity factors (Kratos scale, F 1s = 1).
#include "core/model.h"

#include <QSet>

namespace xps {

struct TableRow { double be = NAN, at = NAN; QString label; };
struct TableEntry {
    QMap<QString, QVector<TableRow>> lines;   // "C 1s" -> rows
    QSet<QString> absent, traces;
    double shift = NAN;                         // stated BE shift (eV)
};
// sample name -> entry; empty when the workbook is not a summary table
QMap<QString, TableEntry> loadSummary(const QString &path);
bool tableMatches(const QString &tableSample, const QString &sampleName);   // 'A@B' fits 'X_A_B', not 'X_A'

void compareSummary(const QString &name, const TableEntry &t, const Sample &s, QVector<Finding> &out);
void speciesChecks(const QString &name, const TableEntry &t, const Sample &s, QVector<Finding> &out);
void compareQuant(const QString &name, const TableEntry &t, const Sample &s, QVector<Finding> &out, double tol = 0.25);
TableEntry tableFromAreas(const Sample &s);
QMap<QString, double> tableAt(const TableEntry &t);              // at.% per line (rows summed)
// An element measured with two lines that both have a factor is in the 100 at.% once. element -> the line that counts, only
// for such elements: the one in the user's table, else the one reported best, with the smaller noise, the stronger (assess.cpp)
QMap<QString, QString> countedLines(const Sample &s, const TableEntry *t = nullptr);
// The rule itself, for Quantify and for the Fit page: which of the lines of one element counts (index, -1: none). How good a line is
// (level: 0 the best) is judged by who asks; noise is lineNoise()
struct LineSeen { QString line; bool own = false; int level = 0; double noise = NAN, area = 0; };   // own: the one in the user's table
int countedLine(const QVector<LineSeen> &lines);
double lineNoise(const Sample &s, const QString &line);   // counting noise of a line's area, relative to it (one standard deviation)
bool isCounted(const QMap<QString, QString> &counted, const QString &line);
// at.% from areas ÷ the sample's factors (sampleFactors); the counted lines add to 100, the others are on the same scale
QMap<QString, double> quantify(const QMap<QString, double> &areas, const QMap<QString, double> &factors, const QMap<QString, QString> &counted = {});
// the list of all findings (acrossToo: the part across files even with fewer than two samples given)
QString reportText(const QVector<Sample> &samples, const QVector<Finding> &across, bool acrossToo = false);

// sensitivity factors
const QMap<QString, double> &publishedRsf();
// the instrument's spectrometer (Kratos AXIS): the published library, which its own analyses reproduce within 1.5 %, plus the
// lines the library lacks, back-calculated from the instrument's analyses (docs/rsf.md)
const QMap<QString, double> &instrumentRsf();
QString &rsfName();                                   // what the set in use is called
QMap<QString, double> &rsf();                         // the table in use (the instrument's unless replaced)
bool loadRsf(const QString &path, QString *error);    // CSV line,rsf[,...] into the table in use
bool readRsf(const QString &path, QMap<QString, double> *out, QString *error);   // the same, into *out only
// A doublet's first line measured alone (2p3/2, 3d5/2, 4f7/2): every component of the line is named as that line ("Cu 2p 3/2 A",
// "Cu2p3/2 A") and the scan ends before the second line would be. It keeps the line's key ("Cu 2p") and is counted with the first
// line's own factor: the entry "Cu 2p3/2" of the table in use when there is one (a user's file), else the whole line's factor in use
// times first/whole of Kratos Table 1 (the doublet's area share for lines the table lacks). An unnamed single peak keeps the whole
// factor. The same rule completes one peak of a doublet for the overlap estimates (assess.cpp).
const QMap<QString, double> &publishedFirstRsf();     // Kratos Table 1, the first line alone, keyed by the whole line ("Cu 2p" 3.547)
QString firstLine(const QString &line);               // "Cu 2p" -> "Cu 2p3/2"; empty for a line without a doublet
QString firstKey(const QString &line);                // "Au 4f" -> "Au 4f7/2", also for a line the splitting table lacks; empty for s lines
// what a name holds, the one predicate of names in data and rows of factor files: the line, and Whole (no fraction, or a label after it:
// "C 1s C-C/C-O"), First ("Cu 2p 3/2", "Cu 2p3/2 Cu2+"), Second ("Cu 2p 1/2"), Both (the partner's fraction named after it: "Cu 2p 3/2 + 1/2",
// "Cu 2p3/2/2p1/2"); None: not a line, or a fraction the line does not have ("Cu 2p 3/20")
struct LinePart { enum Part { None, Whole, First, Second, Both } part = None; QString line; };
LinePart linePart(const QString &name);
// the line of a region: a scan named as one line or both ("Mn 2p 3/2", "Mn 2p3/2") is the line's; other names as they are, without " (2)"
QString regionLine(const QString &region);
bool hasFactor(const QString &line);                  // the table in use has a factor for the line or for its first line
bool namedFirst(const QString &comp, const QString &line);   // the component is named as the first line of this line's doublet
// the lines of which only the first line was measured; a line the splitting table lacks only with a first-line entry in `table`, every
// component named as that line
QSet<QString> aloneLines(const Sample &s, const QMap<QString, double> &table = rsf());
QString lineName(const QString &name);                // spaces simplified, "Cu2p3/2" -> "Cu 2p 3/2", "3 / 2" -> "3/2"
double firstFactor(const QString &line, const QMap<QString, double> &table);   // NaN: no factor for the line
double firstShare(const QString &line);               // the first line's part of the doublet's signal (Kratos first/whole, else 1/(1+ratio), else 2/3 p, 3/5 d, 4/7 f; NaN for s)
// a first line measured alone, completed to the whole doublet: whole ÷ first factor of the table, 1/firstShare without a whole entry
double completion(const QString &line, const QMap<QString, double> &table);
QMap<QString, double> wholeRsf();                     // the factors in use, the instrument's own for lines they lack (as the assessment)
// the factors of one sample: whole lines only, a line measured as its first line alone with that line's factor
QMap<QString, double> sampleFactors(const Sample &s, const QMap<QString, double> &table = rsf());
QString factorNote(const QString &line, const QMap<QString, double> &factors, const QSet<QString> &alone);   // the note beside the at.%
// The scan of its own of each line that was found there. A peak of that line in another scan (K 2p beside C 1s) is the same signal: it is counted once, in its own scan
class OwnScans {
public:
    explicit OwnScans(const Sample &s);
    bool elsewhere(const Region &r, const Component &c) const;
private:
    struct Range { double lo = std::numeric_limits<double>::infinity(), hi = -std::numeric_limits<double>::infinity(); bool found = false; };
    QMap<QString, Range> own;
};
QMap<QString, double> lineAreas(const Sample &s, bool transmission = true);
struct RsfEstimate { QString line; double mean, sd; int n; double published; };
// used: the reference factors actually taken ("Cu 2p3/2" 3.547 for the reference measured as its first line alone, "C 1s" where it is missing)
QVector<RsfEstimate> estimateRsf(const QVector<QPair<Sample, TableEntry>> &data, const QString &ref = QStringLiteral("F 1s"), QMap<QString, double> *used = nullptr);
bool saveRsf(const QString &path, const QVector<RsfEstimate> &rows);
QString rsfCsv(const QVector<RsfEstimate> &rows);   // what saveRsf writes

// tables among the paths, matched to the samples (same folder tree first, the longest name); with the sample
// checks already run, adds the table checks (or, with no table, stoichiometry from the fit areas) and re-sorts
struct TableMatch { QString name; TableEntry entry; bool found = false; };
QVector<TableMatch> applyTables(QVector<Sample> &samples, const QStringList &paths);

}  // namespace xps
