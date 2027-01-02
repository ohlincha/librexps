#pragma once
#include "core/model.h"

#include <QSet>

namespace xps {

// All checks on one sample (fills s->findings) and across samples (returned).
void checkSample(Sample *s);
QVector<Finding> checkAcross(const QVector<Sample> &samples);

struct Doublet { double split, ratio; };
const QMap<QString, Doublet> &doubletTable();
// the doublet of a line whose first peak (2p3/2 ...) is at `be` (eV): as the table, but Mn 2p 11.2 eV for the metal
// (2p3/2 below 639.8 eV; Thermo Fisher XPS reference pages) against 11.8 eV for its oxides (the table)
Doublet doubletAt(const QString &orbital, double be);
const QSet<QString> &elements();
const QSet<QString> &periodicTable();   // every element, Z = 1 to 103

struct DoubletPairs { QVector<QPair<int, int>> pairs; QVector<int> lone; };   // indices into the components
// per orbital: named pairs (3/2+1/2, 5/2+3/2, 7/2+5/2) one to one, unnamed neighbours in BE order
QMap<QString, DoubletPairs> doubletPairs(const QVector<Component> &cs, const QString &region);
struct Ladder {   // equal spacings that recur in three or more lines
    bool found = false, sure = false;   // sure: laddering "detected", else only possible
    int rungLines = 0;
    double mean = 0, g = 0;             // mean spacing; the spacing pairs are matched with (±0.2 eV)
    QStringList hit;                    // the lines it is seen in
    // a peak at the ladder's spacing above another. A charged copy cannot be larger than its parent, and the charged part of the
    // sample is the same in every line: only then ok (docs: the same share within a factor of 2 in three or more lines)
    struct Copy { int peak, parent; double ratio; bool ok; };
    QMap<QString, QVector<Copy>> copies;
    QMap<QString, QVector<int>> main;   // per hit line: components that are not the second peak of a doublet
};
Ladder ladderTest(const QMap<QString, QVector<Component>> &fit);
QString spaced(const QString &name);   // 'K2p', 'K2p3/2', 'K 2p3/2' -> 'K 2p', 'K 2p 3/2'
QString orbitalOf(const QString &comp, const QString &region);   // 'K 2p 3/2' in a C 1s window -> K 2p
QString xrays(const QVector<Region> &regions);   // "Al", "Mg" (Auger lines then lie 233 eV lower), "other", or empty when no file says it

// constants of the overlapping lines, the same for the checks and for the fits
// photoionisation cross-sections at 1487 eV (C 1s = 1): J. H. Scofield, J. Electron Spectrosc. Relat. Phenom. 8 (1976)
// 129-137, Table 2, p1/2 + p3/2; and the binding energies (eV) used for the electrons' escape depth
struct Sigma {
    double s2, s3, e2, e3;
    double low() const { return s3 / s2; }   // 3p relative to 2p: cross-sections alone, and with the greater escape depth
    double high() const { return low() * std::pow((1486.6 - e3) / (1486.6 - e2), 0.75); }
};
const QMap<QString, Sigma> &sigmas();

}  // namespace xps
