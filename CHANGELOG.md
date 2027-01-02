# Changelog

## 0.3.6 (2 January 2027)

- A doublet of which only the first line was measured (for example Cu 2p3/2 alone, the scan ending before Cu 2p1/2) is now
  counted with that line's own sensitivity factor (Kratos Table 1: Cu 2p3/2 3.547 against 5.321 for the whole doublet). Its
  at.% was about a third too low before; it is now right, and the same on Quantify, on the Fit page, in the species shares,
  the table comparison, the two-line check, the limits and the factor estimates. The note beside the at.% and the Details
  table name the factor used. The line keeps its name (Cu 2p).
- This holds when every peak of the line is named as the first line (Cu 2p 3/2, Cu2p3/2, Cu 2p 3/2 Cu2+; extra spaces change
  nothing, also in 3 / 2; a name with both lines, Cu 2p 3/2 + 1/2, is the whole doublet) and the scan ends before the second
  line. An unnamed single peak, a second line measured alone (Ni 2p1/2) and every doublet measured whole keep the whole
  doublet's factor and the completion of 0.3.5: their numbers do not change. On the Fit page the first line's factor is taken
  on the first line's area (of a doublet model, whose area holds both lines, its first line), so Fit and Quantify agree also
  with a factor of your own for the first line.
- Factor files: "Cu 2p3/2,X" is the first line's own factor, used only for that line measured alone; it no longer replaces
  the Cu 2p factor; with no whole entry at all ("I 3d5/2,X" alone) the line measured alone is counted with it. A file with only
  "Cu 2p,X" also scales the first line's factor (X x 3.547/5.321); a row with both lines (Cu 2p 3/2 + 1/2, Cu 2p3/2 + Cu 2p1/2,
  Cu 2p 3/2-1/2, 3/2 and 1/2) is the whole line. Only rows of real elements are read; "C 1s1/2" is C 1s, as before.
  First-line factors of lines without a known splitting (Au 4f7/2) are kept and used for a line named so and measured alone.
  Both programs read the file by the same CSV rules (quoted rows, quoted fields over several lines).
  Factor estimates from a table list a line measured alone as "Cu 2p3/2", and the heading names the reference factor taken.
- Overlap estimates (Cu 3p, Ni LMM, ...) and the Cu 3p the fit expects under Al 2p complete a first line measured alone to the
  whole doublet by the same rule and the factors; the survey keeps the whole doublet's factors. A scan named "Mn 2p 3/2" is
  Mn 2p for these estimates, as one named "Mn 2p".
- Names are read the same way everywhere: a component "K 2p3 / 2 A" or one with a tab in it belongs to potassium, also in a
  C 1s scan. A scan named "C 1s1/2" or "C 1s 1/2" is C 1s, as in 0.3.5. Every element (hydrogen to lawrencium) can name a
  line, so factors of your own for Nd 3d, U 4f or Xe 3d are kept. Only the digits 0-9 make a fraction.
- Overlaps (F KLL under Ni 2p, ...) are looked for in every scan of the line that reaches them, whatever their order in the file.
- The range of a first line measured alone over the backgrounds, and its background uncertainty on Quantify, also count the
  simpler models that leave a peak out, each on the peaks it keeps.

## 0.3.5 (2 January 2027)
- Scans with an empty cell: every line of a text export keeps its place on the energy axis, so the energy step and the
  charge correction stay right when an intensity, a background or a binding energy is missing. A missing binding energy is
  taken from the kinetic energy, else from its neighbours. An empty envelope cell no longer drops the measurement: the fit
  is simply not defined there. In .xlsx exports the step comes from the energy column, also where an intensity is empty.
  Files without empty cells read exactly as before.
- A saved fit keeps the energy step of the file it came from, so the smoothing of the residual does not change when the fit
  is opened again. Fits saved before keep the step from their energies, as before.
- Remote control: `peak set` and `peak select` while both models are shown read the fit shown after unticking both,
  not the one before (it could be gone, and the window then stopped).

## 0.3.4 (2 January 2027)
- Mn 2p spin-orbit splitting 11.2 eV for the metal (2p3/2 below 639.8 eV; Thermo Fisher XPS reference pages) and 11.8 eV for
  its oxides (NIST XPS Database, MnO2, from Oku, Hirokawa & Ikeda 1975); was 11.6 eV for both. New fits, proposed fits and the
  doublet checks use them; a saved fit keeps its distance.

## 0.3.3 (1 January 2027)
- Spin-orbit splittings as on the Thermo Fisher XPS reference pages: P 2p 0.87 eV (was 0.84), Si 2p 0.63 eV (was 0.61), S 2p
  1.16 eV (was 1.18). New fits use them; a saved fit keeps the distance it was saved with, also when it is fitted again.
- Sensitivity factors for Zn 2p 5.589, Zr 3d 2.576 and Mo 3d 3.321 (whole doublets), from the same Kratos table as the others:
  these lines now get an at.%.
- Text exports in UTF-16 with a byte-order mark, or with lines ending in CR only, are read.

## 0.3.2 (1 January 2027)
- Driven from outside as LibreMaterials: the socket lies in a private folder of the user, only the first window listens, at most 8
  connections and 10 s for a command, files are never written through links or over files that appeared meanwhile, `quit` asks while
  a fit runs (`quit --anyway`); new command `close` (dialogs, help and details windows).

## 0.3.1
Faults of 0.3.0 found by a review; look again at the results concerned.
- Corrected ranges with two overlaps at once (for example Fe 3p under Li 1s and Cu 3p under Al 2p): only the two extreme combinations were tried, so the true at.% could lie outside the range (Li 41 at.% against 31–35 in a calculated case). Now every combination counts, and also the points where the shares of two overlaps on one line add to the whole line; the ranges get wider.
- The share of each overlap shown beside the corrected composition: with two overlaps on one line it could be too narrow or turned round (40–25 %). Now each is given with the other at its opposite end.
- A survey that ends inside an element's window no longer gives an upper limit for it (a 0.2 at.% limit for Na was possible with Na 1s outside the survey).
- Upper limits from the survey now include the noise of the background ends; before, "3 sigma" was about 2.1 sigma, so limits were about 30 % too low. The share of Al taken from Al 2s in the survey, and in the Python engine whether an element shows in the survey, now use the same standard deviation.
- A line with a scan of its own takes its noise from that scan only; a second fit of the same line in another scan made the uncertainty about half as large as it is.
- Charging in other lines no longer switches off the check for a line of another element (K 2p in C 1s could be counted as carbon).
- The Python engine no longer approves amounts; it says "Not decided here" and leaves the verdict to the program.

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
