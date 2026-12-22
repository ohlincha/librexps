#pragma once
// From the engine's assessment (core/assess.h) to what the window shows: the mark on a tab, in the component table, on
// the plot, and the page behind Details. No widgets here, so the rules can be tested without a screen.
#include "app/plot.h"
#include "core/assess.h"

#include <QSet>

namespace marks {
using xps::Assessment;
using xps::Level;

QColor colour(Level l);                       // readable on the theme's background; Change: grey
QString word(Level l);                        // Do not use / Check / Will change
Level lineLevel(const Assessment &a, const QString &region);         // the dot on its tab: the worst mark on this line or its total
QString lineText(const Assessment &a, const QString &region);        // what the line as a whole suffers from ("" when its peaks say it)
const xps::Mark *component(const Assessment &a, const QString &region, const QString &name);
QVector<Plot::Note> notes(const Assessment &a, const xps::Region &r);   // bands, arrows and pointers for its plot; ids for Details
QVector<Plot::Note> surveyNotes(const Assessment &a, const xps::Sample &s);
QString shortChecked(const Assessment &a);    // the panel's line: how many lines, and what was left unchecked
QString detailsHtml(const Assessment &a, const xps::Sample &s);         // answers, then numbered tables; anchors: line, line|component
QString detailsText(const Assessment &a, const xps::Sample &s);         // the same tables for the report, tabs between the columns
QString anchor(const QString &line, const QString &component = QString());
// the samples and tables the factors may be learned from; left: what was refused ("S1, Li 1s: ...")
QVector<QPair<xps::Sample, xps::TableEntry>> usableForFactors(const QVector<QPair<xps::Sample, xps::TableEntry>> &data,
                                                              const QVector<Assessment> &a, QStringList *left);
QString amountCell(const xps::TotalRow *r);   // Compare: the value, or in words why there is none
}  // namespace marks
