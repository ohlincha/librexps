#pragma once
// A minimal .xlsx reader: sheet names and cell values (numbers as double, text as QString), enough for the XPS
// instrument's exports and summary tables. No formulas are evaluated (cached values are read).
#include <QString>
#include <QVariant>
#include <QVector>

namespace xps {

struct Sheet {
    QString name;
    QVector<QVector<QVariant>> rows;   // rows[r][c]; empty cells are invalid QVariants
    QVariant at(int r, int c) const { return r < rows.size() && c < rows[r].size() ? rows[r][c] : QVariant(); }
};

bool readXlsx(const QString &path, QVector<Sheet> *sheets, QString *error);

}  // namespace xps
