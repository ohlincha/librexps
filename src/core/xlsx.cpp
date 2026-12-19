#include "core/xlsx.h"
#include "core/inflate.h"

#include <QXmlStreamReader>
#include <cmath>

namespace xps {
namespace {
constexpr int kMaxRow = 1048576, kMaxCol = 16384;   // the format's own limits
QString text(const ZipReader &z, const QString &name, QString *error = nullptr) {
    QByteArray b;
    QString e;
    if (z.read(name, &b, &e)) return QString::fromUtf8(b);
    if (error) *error = QStringLiteral("%1: %2").arg(name, e.isEmpty() ? QStringLiteral("missing") : e);
    return QString();
}
int column(const QString &ref) {   // "AB12" -> 27; -1 when not a cell reference within the limits
    int c = 0, n = 0;
    for (QChar ch : ref) {
        if (!ch.isLetter()) break;
        const int d = ch.toUpper().unicode() - 'A' + 1;
        if (d < 1 || d > 26 || ++n > 3) return -1;
        c = c * 26 + d;
    }
    return c >= 1 && c <= kMaxCol ? c - 1 : -1;
}
}  // namespace

bool readXlsx(const QString &path, QVector<Sheet> *sheets, QString *error) {
    ZipReader z;
    if (!z.open(path, error)) return false;
    QStringList shared;
    {
        QXmlStreamReader x(text(z, QStringLiteral("xl/sharedStrings.xml")));
        QString cur;
        bool in = false;
        while (!x.atEnd()) {
            x.readNext();
            if (x.isStartElement() && x.name() == QLatin1String("si")) cur.clear(), in = true;
            else if (x.isStartElement() && x.name() == QLatin1String("t") && in) cur += x.readElementText();
            else if (x.isEndElement() && x.name() == QLatin1String("si")) shared << cur, in = false;
        }
    }
    // sheet names and their files, in workbook order
    QHash<QString, QString> target;
    {
        QXmlStreamReader x(text(z, QStringLiteral("xl/_rels/workbook.xml.rels")));
        while (!x.atEnd())
            if (x.readNext() == QXmlStreamReader::StartElement && x.name() == QLatin1String("Relationship")) {
                QString t = x.attributes().value(QLatin1String("Target")).toString();
                if (t.startsWith(QLatin1Char('/'))) t = t.mid(1);
                else t = QStringLiteral("xl/") + t;
                target[x.attributes().value(QLatin1String("Id")).toString()] = t;
            }
    }
    QXmlStreamReader wb(text(z, QStringLiteral("xl/workbook.xml")));
    while (!wb.atEnd()) {
        if (wb.readNext() != QXmlStreamReader::StartElement || wb.name() != QLatin1String("sheet")) continue;
        Sheet s;
        s.name = wb.attributes().value(QLatin1String("name")).toString();
        QString rid;
        for (const auto &a : wb.attributes())
            if (a.name() == QLatin1String("id")) rid = a.value().toString();
        QString e;
        const QString xml = text(z, target.value(rid), &e);
        if (!e.isEmpty()) {
            if (error) *error = QStringLiteral("worksheet '%1' not readable (%2)").arg(s.name, e);
            return false;
        }
        QXmlStreamReader x(xml);
        qint64 cells = 0;
        int r = -1, c = -1;
        QString type;
        while (!x.atEnd()) {
            x.readNext();
            if (!x.isStartElement()) continue;
            if (x.name() == QLatin1String("row")) {
                const auto ra = x.attributes().value(QLatin1String("r"));
                r = ra.isEmpty() ? r + 1 : ra.toInt() - 1;
                c = -1;
                if (r < 0 || r >= kMaxRow) {
                    if (error) *error = QStringLiteral("worksheet '%1': row number out of range").arg(s.name);
                    return false;
                }
            } else if (x.name() == QLatin1String("c")) {
                const QString ref = x.attributes().value(QLatin1String("r")).toString();
                c = ref.isEmpty() ? c + 1 : column(ref);
                if (c < 0 || c >= kMaxCol) {
                    if (error) *error = QStringLiteral("worksheet '%1': bad cell reference '%2'").arg(s.name, ref);
                    return false;
                }
                type = x.attributes().value(QLatin1String("t")).toString();
            } else if ((x.name() == QLatin1String("v") || x.name() == QLatin1String("t")) && r >= 0 && c >= 0) {
                const QString v = x.readElementText();
                QVariant val;
                if (type == QLatin1String("s")) val = shared.value(v.toInt());
                else if (type == QLatin1String("str") || type == QLatin1String("inlineStr")) val = v;
                else if (type == QLatin1String("b")) val = v.toInt();
                else {
                    bool ok = false;
                    const double d = v.toDouble(&ok);
                    val = ok && std::isfinite(d) ? QVariant(d) : QVariant(v);
                }
                if (++cells > 20000000) {   // far beyond any fit export: a damaged or hostile file
                    if (error) *error = QStringLiteral("worksheet '%1' too large").arg(s.name);
                    return false;
                }
                if (s.rows.size() <= r) s.rows.resize(r + 1);
                if (s.rows[r].size() <= c) s.rows[r].resize(c + 1);
                s.rows[r][c] = val;
            }
        }
        if (x.hasError()) {
            if (error) *error = QStringLiteral("worksheet '%1': %2").arg(s.name, x.errorString());
            return false;
        }
        sheets->append(s);
    }
    if (wb.hasError()) {
        if (error) *error = QStringLiteral("workbook: %1").arg(wb.errorString());
        return false;
    }
    if (sheets->isEmpty()) {
        if (error) *error = QStringLiteral("no worksheets");
        return false;
    }
    return true;
}

}  // namespace xps
