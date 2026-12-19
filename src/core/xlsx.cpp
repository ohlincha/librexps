#include "core/xlsx.h"
#include "core/inflate.h"

#include <QXmlStreamReader>

namespace xps {
namespace {
QString text(const ZipReader &z, const QString &name) {
    QByteArray b;
    QString e;
    return z.read(name, &b, &e) ? QString::fromUtf8(b) : QString();
}
int column(const QString &ref) {   // "AB12" -> 27
    int c = 0;
    for (QChar ch : ref) {
        if (!ch.isLetter()) break;
        c = c * 26 + (ch.toUpper().unicode() - 'A' + 1);
    }
    return c - 1;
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
        QXmlStreamReader x(text(z, target.value(rid)));
        int r = -1, c = -1;
        QString type;
        while (!x.atEnd()) {
            x.readNext();
            if (!x.isStartElement()) continue;
            if (x.name() == QLatin1String("row")) {
                r = x.attributes().value(QLatin1String("r")).toInt() - 1;
                c = -1;
            } else if (x.name() == QLatin1String("c")) {
                const QString ref = x.attributes().value(QLatin1String("r")).toString();
                c = ref.isEmpty() ? c + 1 : column(ref);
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
                    val = ok ? QVariant(d) : QVariant(v);
                }
                if (s.rows.size() <= r) s.rows.resize(r + 1);
                if (s.rows[r].size() <= c) s.rows[r].resize(c + 1);
                s.rows[r][c] = val;
            }
        }
        sheets->append(s);
    }
    if (sheets->isEmpty()) {
        if (error) *error = QStringLiteral("no worksheets");
        return false;
    }
    return true;
}

}  // namespace xps
