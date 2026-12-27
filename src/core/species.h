#pragma once
// Species assignment: a reference library of binding energies (charge-referenced to C 1s C-C/C-H at 284.8 eV, each
// value with its source, docs/species.md), the likely species of each fitted component, and the links between the
// elements of a compound (each element shows a component at the compound's energy, in the formula's proportions).
// Suggestions only: the analyst's components are never renamed or hidden.
#include "core/model.h"

#include <QSet>

namespace xps {

struct SpeciesSite {
    const char *line;    // "F 1s", "Al 2p" (2p3/2, 3d5/2 for doublets)
    const char *label;   // what the site is within the compound ("CF₂"), or "" for the compound's own name
    double be, lo, hi;   // eV; the range covers the cited values and their spread
    int n;               // atoms per formula unit whose amount is compared; 0: position only (shared lines such as O 1s)
    bool trigger = true; // a component here makes the compound one to check (not for sites other species share)
};
struct SpeciesRef {
    const char *name;     // shown: "AlF₃"
    QVector<SpeciesSite> sites;
    const char *source;   // short citation (full ones in docs/species.md)
    QStringList notChecked = {};              // elements of the formula without a line here
    int confirmLine = -1, confirmIn = -1;     // sites: a peak at the first (F 1s) must show the second (CF₂ in C 1s); -1: no such rule
};
const QVector<SpeciesRef> &speciesLibrary();   // the built-in entries and those of the species file
struct LabelRule { QString name, pattern; QVector<QPair<QString, double>> need; };   // a compound named in a table and the atoms it needs; 0: needed, ratio varies
const QVector<LabelRule> &labelRules();        // of the species file
const QVector<QStringList> &sameWords();       // of the species file: words for the same thing in labels
const SpeciesRef *confirmed();                 // the compound whose F 1s peak is confirmed in C 1s; null without one
bool loadSpeciesFile(const QString &path, QString *why);   // replaces the entries of an earlier file; nothing changes when it is refused; "": none. Not while a fit runs. docs/species.md

struct Candidate { int species, site; double dist; };
// species whose range holds be on this orbital, nearest first; those needing an element the sample lacks go last
QVector<Candidate> candidates(const QString &orbital, double be, const QSet<QString> &measured = {});
QString siteName(const Candidate &c);   // "AlF₃", "CF₂ (fluoropolymer)"
QVector<Candidate> byShape(const QVector<Candidate> &c, bool sp2);   // a C 1s peak with the tail of graphite: only that; one known to have none: everything else
QString likelyText(const QVector<Candidate> &c);   // "LiF or AlF₃"; "?" when nothing fits

// the sample's fitted components with their likely species (second scans and doublet partners included)
QString hiddenUnder(const Region &r);   // the 3p line of a metal that lies over the peaks of Al 2p or Li 1s: these name no compound; empty: none
struct Assigned {
    QString region, orbital, name;
    double be = NAN, at = NAN;   // at.%: the main peak with its doublet partner, NaN without a sensitivity factor
    int partnerOf = -1;          // index of the main peak this one is the doublet partner of
    QVector<Candidate> cands;
    QString text;                // for the component table
    bool link = true;            // false: a satellite or lone partner peak, no evidence for a compound
};
constexpr double Sp2SatelliteWidth = 2;   // eV: a peak at the energies of the satellite of graphite and wider than this is the satellite; an assumption, single species are 1.0-1.6
struct ChargeRef { double be = NAN, libBe = 284.8, shift = 0; QString label; bool sp2 = false; };
ChargeRef chargeRef(const Sample &s);   // the files' main C 1s and the shift that puts the library on their scale
QVector<Assigned> assignSample(const Sample &s);
QSet<QString> measuredElements(const Sample &s);

// the compounds found (best candidate of at least one component) and how their elements agree
struct SpeciesRow {
    QString name;
    QStringList where;      // "Al 2p 76.7 eV", "F 1s 686.9 eV"
    QString agreement;      // "F 2.9× Al (needs 3×)", "no Li 1s component", "one element"
    Finding::Level level = Finding::Note;
    bool checked = false;   // two or more elements compared
    bool partial = false;   // nothing against it, but an element could not be checked
};
struct SpeciesReport {
    QVector<SpeciesRow> rows;
    QVector<Finding> findings;   // one per compound with two or more elements (Note: consistent, Warning: not)
    QString reference;           // the files' C 1s against the library's, and the shift applied
};
SpeciesReport speciesReport(const Sample &s);
QString speciesText(const Sample &s, const SpeciesReport &r);   // librexps-cli --species

}  // namespace xps
