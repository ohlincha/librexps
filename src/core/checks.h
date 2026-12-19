#pragma once
#include "core/model.h"

namespace xps {

// All checks on one sample (fills s->findings) and across samples (returned).
void checkSample(Sample *s);
QVector<Finding> checkAcross(const QVector<Sample> &samples);

struct Doublet { double split, ratio; };
const QMap<QString, Doublet> &doubletTable();

}  // namespace xps
