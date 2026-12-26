#pragma once
#include "core/model.h"

#include <climits>

namespace xps {

// A instrument .xlsx export: one region per sheet (+ the survey's labels). Regions keep the sheet names.
bool loadXlsxFit(const QString &path, QVector<Region> *regions, QStringList *surveyLabels, QString *error, QStringList *skipped = nullptr, QVector<QPair<double, double>> *survey = nullptr);
// A text export, one region per file; hintSteps: the sample's offset from its other regions (or INT_MIN)
bool loadText(const QString &path, Region *r, QString *error, int hintSteps = INT_MIN);
// Files into samples: an .xlsx is one sample; text exports group by name without their last "_part"
QVector<Sample> loadSamples(const QStringList &paths, QStringList *errors);
bool isSummaryTable(const QString &path);
bool isTextExport(const QString &path);           // a text export ('Dataset ...') of a region or a survey
bool isTextSurvey(const QString &path);
bool loadTextSurvey(const QString &path, QVector<QPair<double, double>> *survey, QString *error);   // BE as measured, cps ÷ transmission
QStringList expandPaths(const QStringList &paths, QStringList *left = nullptr);   // left: the files in the folders that are not read; // folders become the xlsx files and text exports in them (and below)   // an analyst's summary table, not a fit export

}  // namespace xps
