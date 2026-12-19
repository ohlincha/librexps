# LibreXPS

(Called XPSChecker until December 2026.)

**XPS fit checker, analysis only.** It controls no instrument. It reads finished peak fits of battery materials
and says what is wrong and what to do: unfitted signal, residuals, components outside the data, doublet rules,
satellites, line overlaps, replica peaks from differential charging, and rigid shifts between samples. It flags;
it never removes or renames a species.

![LibreXPS checking a synthetic demo sample](docs/screenshot.png)

The screenshot shows synthetic data (`tests/make_demo.py`).

## What it reads

- The facility's .xlsx fit exports (one sheet per region).
- Kratos text exports, one region per file, grouped by sample. The fit is lined up with the data, which is
  stored on the measured scale.
- The analyst's summary table (.xlsx: BE, FWHM and at.% per sample). Each fit is compared with its table:
  positions, labels (including labels one row off), shares within a line, the stated charge correction, species
  named without their element, and the stoichiometry of labelled species (LiF, CaF2, AlF3, Li2CO3, Li3PO4,
  LiFePO4, PVDF CF2, oxide O).

## Sensitivity factors

Published Kratos-library factors (sources in `docs/rsf.md`) turn fit areas into at.%. The table's at.% is
checked against them, and stoichiometry is checked from the areas when there is no table. Factors can also be
estimated from your own fit files plus their tables, saved as CSV and used instead (see `docs/rsf.md`).

## Use

The window has four modes: Check fits, Compare samples, Quantify, and Estimate sensitivity factors. Open files
or a folder, or drag them onto the window. File ▸ Save report writes the findings as text.

On the command line:

    librexps-cli FOLDER|FILE ...                               one report per sample, then across samples
    librexps-cli --rsf-from FOLDER ... [--save-rsf rsf.csv]    estimate sensitivity factors
    librexps-cli --rsf rsf.csv FOLDER ...                      use your own factors

## Build

C++17 and Qt 6:

    cmake -B build -G Ninja && cmake --build build
    ctest --test-dir build      # synthetic tests (Python + openpyxl) run through both engines

`librexps.py` is the original Python engine. It is kept as the reference for the tests.

Latest release: [v0.1.0](https://github.com/ohlincha/librexps/releases/tag/v0.1.0): installers for Windows, macOS and Linux (.deb; also in the APT repository).

Status: tested on synthetic spectra and fit files.

C. André Ohlin, Umeå University.
