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

## Likely species

Each fitted component gets a *Likely species* suggestion from a reference library of binding energies for battery
materials (electrode materials, current collectors, binder, SEI/CEI products; 44 species, every value with its
published source in `docs/species.md`). The Species mode lists the compounds found and checks that their elements
agree: each element shows a component at the compound's energy, in about the formula's proportions (AlF₃: F 3× Al).
These are suggestions, never proof; the analyst's names are kept.

![Species mode (synthetic demo sample)](docs/species.png)

## Sensitivity factors

The facility's factors, which are the published Kratos library with five lines of its own (`docs/rsf.md`), turn fit areas into at.%. The table's at.% is
checked against them, and stoichiometry is checked from the areas when there is no table. Factors can also be
estimated from your own fit files plus their tables, saved as CSV and used instead (see `docs/rsf.md`).

## Use

The window has five modes: Check fits, Species, Compare samples, Quantify, and Estimate sensitivity factors. Open files
or a folder, or drag them onto the window. Files in a folder that LibreXPS does not read are listed below the answers. File ▸ Save report writes the findings as text.

On the command line:

    librexps-cli FOLDER|FILE ...                               one report per sample, then across samples
    librexps-cli --rsf-from FOLDER ... [--save-rsf rsf.csv]    estimate sensitivity factors
    librexps-cli --rsf rsf.csv FOLDER ...                      use your own factors
    librexps-cli --species FOLDER ...                          also likely species and links between elements

## Build

C++17 and Qt 6:

    cmake -B build -G Ninja && cmake --build build
    ctest --test-dir build      # synthetic tests (Python + openpyxl) run through both engines

`librexps.py` is the original Python engine. It is kept as the reference for the tests.

Latest release: [v0.1.7](https://github.com/ohlincha/librexps/releases/tag/v0.1.7): installers for Windows, macOS and Linux (.deb; also in the APT repository).

New in 0.1.7: an element with sensitivity factors for two of its lines (K 2p and K 2s) is in the 100 at.% once; the second line is shown in brackets as a check. This changes at.% only with factors of your own (a file, or estimated from samples). Line names written as K2p or K 2p3/2 are read as K 2p.

New in 0.1.6: the charge correction of a text export is found to a hundredth of an eV (one per sample), so a good fit of a strong line no longer looks like a misfit; weak lines of other elements in the survey are no longer taken for Li.

New in 0.1.5: two answers per sample (amounts, species), each with what to do; every warning at the peak or number it concerns; a Details page; surveys in text exports are used; files that cannot be opened are named.

Status: tested on synthetic spectra and fit files from the instrument software.

C. André Ohlin, Umeå University.
