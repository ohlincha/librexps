# LibreXPS

(Called XPSChecker until December 2026.)

**Fits XPS spectra and checks peak fits; analysis only.** It controls no instrument. It fits spectra on the Fit page, reads finished peak fits of any material
and says what is wrong and what to do: unfitted signal, residuals, components outside the data, doublet rules,
satellites, line overlaps, replica peaks from differential charging, and rigid shifts between samples. It flags;
it never removes or renames a species.

![LibreXPS checking a synthetic demo sample](docs/screenshot.png)

The screenshot shows synthetic data (`tests/make_demo.py`).

## What it reads

- .xlsx fit exports (one sheet per region).
- Kratos text exports, one region per file, grouped by sample. The fit is lined up with the data, which is
  stored on the measured scale.
- The analyst's summary table (.xlsx: BE, FWHM and at.% per sample). Each fit is compared with its table:
  positions, labels (including labels one row off), shares within a line, the stated charge correction, species
  named without their element, and the stoichiometry of labelled species (such as CaF2, AlF3, TiO2, oxide O).

## Fitting

The Fit page proposes the peaks and the background of each line, fits them and gives the at.% with one standard deviation (counting noise and peak shape, not the sensitivity factors).
Above each amount it says whether it can be reported, and what to check if not. When the data allow two models, both are shown and you choose. Peaks can be added, removed and changed, and the fit saved.
Lines of other elements at the same energy are included when they were measured: here K 2p beside C 1s of potassium hydrogen phthalate. How it works: `docs/fitting.md`.

![Fit page: C 1s with K 2p (synthetic data)](docs/fit.png)

## Likely species

Each fitted component gets a *Likely species* suggestion from a reference library of binding energies of common
compounds (every value with its published source in `docs/species.md`). Own species can be added from a file (Settings ▸ Add species file…, or `--species-file FILE`). The Species mode lists the compounds found and checks that their elements
agree: each element shows a component at the compound's energy, in about the formula's proportions (AlF₃: F 3× Al).
These are suggestions, never proof; the analyst's names are kept.

![Species mode (synthetic demo sample)](docs/species.png)

## Sensitivity factors

The built-in factors, which are the published Kratos library with five lines measured on the instrument (`docs/rsf.md`), turn fit areas into at.%. The table's at.% is
checked against them, and stoichiometry is checked from the areas when there is no table. Factors can also be
estimated from your own fit files plus their tables, saved as CSV and used instead (see `docs/rsf.md`).

## Use

The window has six modes: Check fits, Fit, Species, Compare samples, Quantify, and Estimate sensitivity factors. Open files
or a folder, or drag them onto the window. Files in a folder that LibreXPS does not read are listed below the answers. File ▸ Save report writes the findings as text.

On the command line:

    librexps-cli FOLDER|FILE ...                               one report per sample, then across samples
    librexps-cli --rsf-from FOLDER ... [--save-rsf rsf.csv]    estimate sensitivity factors
    librexps-cli --rsf rsf.csv FOLDER ...                      use your own factors
    librexps-cli --species FOLDER ...                          also likely species and links between elements
    librexps-cli --fit [--region "C 1s"] [--save fit.json] FILE ...    fit the peaks (docs/fitting.md)
    librexps-cli --from-fit FILE ...                           the same, starting from the fit in the file

The open window can be driven from the command line, by scripts and by AI agents: `librexps-cli --remote open sample.xlsx`, then
`--remote page Fit`, `--remote fit wait`, `--remote answers`. `--remote help` lists all commands ([AGENTS.md](AGENTS.md)).
The window listens from the start, only for the same user on the same computer; the window opened first takes the commands.

`--fit` proposes the peaks of each line, fits them together with the background, and gives areas, positions and widths with ±. The ± contains the counting noise and the
uncertainty of the peak shape, not the sensitivity factors; how far another background moves the area is given beside it. It says so when the data do not decide
between two models, and gives no area when it finds no usable one. Names of species are suggestions. Known limits, from synthetic spectra: when about a quarter of the
surface is charged and the peaks are drawn out over about 3 eV, the area comes out about 10 % low; whether a weak tail in C 1s is graphite may stay undecided;
beside a fluoropolymer the satellite of graphite is counted in CF₂. Check every fit by eye. Details: docs/fitting.md.

## Build

C++17 and Qt 6:

    cmake -B build -G Ninja && cmake --build build
    ctest --test-dir build      # synthetic tests (Python + openpyxl) run through both engines

`librexps.py` is the original Python engine. It is kept as the reference for the tests.

Latest release: [v0.3.2](https://github.com/ohlincha/librexps/releases/tag/v0.3.2): installers for Windows, macOS and Linux (.deb; also in the APT repository).

New in 0.3.0: every at.% has an uncertainty (1σ; `docs/uncertainty.md`). K 2p beside C 1s is found in more cases, and peaks that may be a line of another element (Ru 3d, Sb 3d, Ba 3d, Cu 3p and others) are marked. Overlaps give a corrected range, elements not seen a limit, and C 1s says whether a fluoropolymer or a sodium carboxylate fits the other lines. Two samples: what changed most comes first.

New in 0.2.1: Examples and the built-in species are common standard compounds; own species can be added from a file.

New in 0.2.0: the Fit page proposes, fits and judges the peaks of each line, and saves the fit.

New in 0.1.7: an element with sensitivity factors for two of its lines (K 2p and K 2s) is in the 100 at.% once; the second line is shown in brackets as a check. This changes at.% only with factors of your own (a file, or estimated from samples). Line names written as K2p or K 2p3/2 are read as K 2p.

New in 0.1.6: the charge correction of a text export is found to a hundredth of an eV (one per sample), so a good fit of a strong line no longer looks like a misfit; weak lines of other elements in the survey are no longer taken for Li.

New in 0.1.5: two answers per sample (amounts, species), each with what to do; every warning at the peak or number it concerns; a Details page; surveys in text exports are used; files that cannot be opened are named.

Status: tested on synthetic spectra and fit files.

C. André Ohlin, Umeå University.
