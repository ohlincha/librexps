# LibreXPS

(Called XPSChecker until December 2026.)

Checks XPS peak fits of battery materials and says what is wrong and what to do: unfitted signal, residuals,
components outside the data, doublet rules, satellites, line overlaps, replica peaks from differential charging,
and rigid shifts between samples. It flags; it never removes a species.

    python3 librexps.py [SUMMARY.xlsx] FIT.xlsx [FIT2.xlsx ...] [REGION_TEXT_EXPORTS ...]

Reads the facility's .xlsx fit exports, its text exports (one region per file) and the analyst's summary table,
and also compares the table with the fits: positions, labels, shares, stated charge correction, species named
without their element, and the stoichiometry of labelled species (LiF, CaF2, AlF3, Li2CO3, Li3PO4, LiFePO4,
PVDF CF2, oxide O).

    python3 -m unittest discover tests      synthetic tests

Status: command-line engine, tested on synthetic spectra and fit files; no GUI yet.

C. André Ohlin, Umeå University.
