# Changelog

## 0.3.0
- Species: when several compounds have the energy of a peak, the alternatives are named at that peak ("C–O or fluoropolymer CH2"); this no longer makes the whole spectrum "Check first". Only overlap with another element, unsettled charging, a fit that misses the data or a line not found does.
- One statement and one interval for every amount on Fit, Check fits, the reports and the JSON ("Only a range: 20.3–25.9 at.%").
- O 1s with Sb 3d not excluded: "lattice O" has a row of its own, with the reserve.
- Check fits, the reports and `--json` say the same about naming species as the Fit page: a peak hidden under a line of another element names no compound, also on Species. `species_notes` in the JSON gives the reason for each line.
- Fit: the notes stand below the table, whole, each once with its peaks.
- What can be reported: the headline names every element once, with its at.%, as a range, as a limit, or as a ratio without the uncertain elements. Ranges stay between 0 and 100 at.%; a certain line beside uncertain ones reaches up to 100 at.% when the others may be absent. A range on the Fit page or an overlap correction elsewhere does not make a line reportable that the checks say to check first or not to use; a problem of the whole sample is not hidden by a second line of an element.
- `--json`: for every line `report`, `report_as` and `report_why`; polymers with verdict and reason.
- Species: polymers, with what else can cause the line.
- Charging: a peak larger than the one it would copy, or a share not repeated in three lines, is a species, no longer a "charged copy".
- Polymers: CF2 groups (fluoropolymer) supported, possible or excluded, from the distance to F 1s, the F needed and found, and O for carbonate. Carboxyl with the Na it needs. C–H polymers cannot be told from surface carbon.
- Limits: elements not seen in the survey, and lines not found in their scan, have an upper limit in at.%, with the sensitivity factors in use (also a table loaded by the user).
- Li 1s with Fe 3p, Al 2p with Cu 3p: the at.% of every element is the corrected range; the uncorrected value is in the details. For Al 2p also from Al 2s and Cu 3s in the survey.
- Compare samples and reports: first the amounts that changed beyond their uncertainty; shifts of all lines in one note.
- `librexps-cli --help`, `--version`; a mistyped file name or option is said clearly.
- Every at.% of the checks has an uncertainty (1σ): counting noise, background and fit, sensitivity factors. In the window, the reports, the copied table, `--remote table` and the JSON, there with the statistical and systematic parts and the covariances. Method, literature and study: `docs/uncertainty.md`.
- Lines of two elements in one scan have their own errors and a covariance.
- Compare samples shows ±.
- K 2p in the C 1s scan: found also when the counts rise behind it, when carbonate is the strongest C 1s peak, and when C-C and C-O are one peak. In 0.2.0-0.2.1 it could be counted as carbon in these cases.
- Peaks that may be a line of another element (Ru 3d, Sb 3d, Ba 3d, Cu 3p, Ru 3p, Se 3p, Bi 4f, Mo 3p) are marked, with their share of the area and what to measure; also when the other element's strong line is measured and present (then: fit the peak as that line).
- The same marks for fits made with other programs or opened from a file: on Check fits, Quantify, Compare samples, in the reports and the JSON.
- Cu 3p beside Al 2p: when more of it may be under the main peak, no Al compound is named and the area left for Al is given. O 1s scans that end before 541 eV: "lattice O" with the note that Sb 3d is not excluded.
- A weak line without a usable model: "signal too weak for an area" and a limit, no longer "no model describes the signal". Limits are those of a peak of usual width.
- "± fit" on Fit is noise and fit only; "± total" on Quantify has background and factors, too.
