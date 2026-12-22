#pragma once
#include "core/model.h"

#include <climits>

namespace xps {

// A facility .xlsx export: one region per sheet (+ the survey's labels). Regions keep the sheet names.
bool loadXlsxFit(const QString &path, QVector<Region> *regions, QStringList *surveyLabels, QString *error, QStringList *skipped = nullptr, QVector<QPair<double, double>> *survey = nullptr);
// A text export, one region per file; hintSteps: the sample's offset from its other regions (or INT_MIN)
bool loadText(const QString &path, Region *r, QString *error, int hintSteps = INT_MIN);
// Files into samples: an .xlsx is one sample; text exports group by name without their last "_part"
QVector<Sample> loadSamples(const QStringList &paths, QStringList *errors);
bool isSummaryTable(const QString &path);
bool isTextExport(const QString &path);           // a region's text export ('Dataset ...'), not a survey
QStringList expandPaths(const QStringList &paths); // folders become the xlsx files and text exports in them (and below)   // an analyst's summary table, not a fit export

}  // namespace xps
