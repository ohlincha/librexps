#pragma once
#include "core/model.h"

#include <QSet>

namespace xps {

// All checks on one sample (fills s->findings) and across samples (returned).
void checkSample(Sample *s);
QVector<Finding> checkAcross(const QVector<Sample> &samples);

struct Doublet { double split, ratio; };
const QMap<QString, Doublet> &doubletTable();
const QSet<QString> &elements();

struct DoubletPairs { QVector<QPair<int, int>> pairs; QVector<int> lone; };   // indices into the components
// per orbital: named pairs (3/2+1/2, 5/2+3/2, 7/2+5/2) one to one, unnamed neighbours in BE order
QMap<QString, DoubletPairs> doubletPairs(const QVector<Component> &cs, const QString &region);
struct Ladder {   // equal spacings that recur in three or more lines
    bool found = false, sure = false;   // sure: laddering "detected", else only possible
    int rungLines = 0;
    double mean = 0, g = 0;             // mean spacing; the spacing pairs are matched with (±0.2 eV)
    QStringList hit;                    // the lines it is seen in
    QMap<QString, QVector<int>> main;   // per hit line: components that are not the second peak of a doublet
};
Ladder ladderTest(const QMap<QString, QVector<Component>> &fit);
QString spaced(const QString &name);   // 'K2p', 'K2p3/2', 'K 2p3/2' -> 'K 2p', 'K 2p 3/2'
QString orbitalOf(const QString &comp, const QString &region);   // 'K 2p 3/2' in a C 1s window -> K 2p

}  // namespace xps
