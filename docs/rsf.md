# Relative sensitivity factors

LibreXPS quantifies fitted areas as at.% ∝ (area ÷ transmission) ÷ RSF, on the Kratos AXIS library scale
(F 1s = 1.000; 2p, 3d and 4f factors are for the whole doublet).

## Published values used (`PUBLISHED_RSF` in librexps.py)

| Line | RSF | Source |
|---|---|---|
| C 1s, N 1s, O 1s, F 1s, B 1s, S 2p, P 2p, Cl 2p | 0.278, 0.477, 0.780, 1.000, 0.159, 0.668, 0.486, 0.891 | "Kratos Library" row of Table 2, Phys. Chem. Chem. Phys. 2014, 16, 15278 ([link](https://pubs.rsc.org/en/content/articlelanding/2014/cp/c4cp01901f)); C 1s 0.278 also in the [UMD SAC CasaXPS workflow](https://sac.umd.edu/workflow-for-xps-analysis/) |
| K 2p, Ca 2p, Ti 2p, V 2p, Mn 2p, Fe 2p, Co 2p, Ni 2p, Cu 2p | 1.466, 1.833, 2.001, 2.116, 2.659, 2.957, 3.590, 4.044, 5.321 | Table 1, [XPS Reference Pages: Relative Sensitivity Factors](http://www.xpsfitting.com/2009/04/relative-sensitivity-factors-rsf.html) (CasaXPS / Kratos Supra, Ultra, Nova) |
| Zn 2p, Zr 3d, Nb 3d, Mo 3d, Cd 3d, W 4f, Bi 4f | 5.589, 2.576, 2.921, 3.321, 6.623, 3.523, 9.140 | same Table 1 (whole doublets; the table gives 2p3/2 or 3d5/2 alone on separate rows) |
| Li 1s, Na 1s, Al 2p, Si 2p | — | no citable published value found; estimate them (below) or give them with `--rsf` |

Transmission: the instrument's text exports give the spectrum in cps *not* corrected for the analyser
transmission and a `Transmission Value` column. Dividing the areas by it reproduces the analyst's at.% to
within 1 % (without it the factors scatter by 5-25 %), so the instrument software quantifies area ÷ T ÷ RSF.
The .xlsx fit exports tested reproduce their tables without a transmission column: their areas are taken as
already corrected.

## Two lines of one element

When two lines of an element have a factor and a fitted area (K 2p and K 2s, Al 2p and Al 2s, Cu 2p and Cu 3p), one of them counts in the
100 at.%. It is the line in the user's table of at.%, if the table has only one of them; otherwise the line without a mark ("Check" for an
overlap or another problem, "Do not use"), then the one with the smaller counting noise, then the stronger. The other line is shown in
brackets, with the at.% the element would have if that line counted instead; in the JSON output its `at` is null, and `at_alone` and
`counted_from` hold the value and the line that counts. The two are compared: twice the root of the sum of
squares of both counting noises and 10 % for each factor (an assumption) is allowed, a ratio of at least 0.75 to 1.33. A larger difference is marked "Check", unless the
second line is marked already. A layer on top is named as a cause only when the kinetic energies differ by more than 20 % and the line at
the higher binding energy gives less.

## Built in: one Kratos AXIS spectrometer (the default)

The window, the command line and librexps.py quantify with the instrument's own factors by default: the published Kratos library (which the instrument's
analyses reproduce within 1.5 % for every line it lists) plus the four lines the library lacks, back-calculated from
the instrument's own analyses: Li 1s 0.022, Na 1s 1.685, Al 2p 0.171, Si 2p 0.328, P 2p 0.454. `--rsf` replaces
the factors of the lines in its file.

## Estimating factors from your own data

    python3 librexps.py --rsf-from FOLDER [FOLDER ...] [--ref "F 1s"] [--save-rsf rsf.csv]
    python3 librexps.py --rsf rsf.csv FIT ...

For every sample with a summary table, area ÷ table at.% is proportional to the factor the table used; each
sample is scaled so the reference line keeps its published value (C 1s when the sample has no F 1s).


## Share of a 3p line under Li 1s or Al 2p

Cross-sections at 1487 eV, C 1s = 1: J. H. Scofield, J. Electron Spectrosc. Relat. Phenom. 8 (1976) 129-137, Table 2
(read from the paper's table): Li 1s 0.0568; 2p (1/2 + 3/2) and 3p: Mn 4.74 + 9.17, 0.485 + 0.938; Fe 5.60 + 10.82,
0.569 + 1.10; Co 6.54 + 12.62, 0.660 + 1.27; Ni 7.57 + 14.61, 0.757 + 1.46; Cu 8.66 + 16.73, 0.848 + 1.63.
The ratios 3p/2p agree within 1 % with the cross-sections at 1.5 keV of J. H. Scofield, UCRL-51326 (1973, https://www.osti.gov/biblio/4545040).

Nb 4p under W 4f, from UCRL-51326, Z = 41, 1.5 keV (barn): Nb 4p 5325.8 + 10268, Nb 3d 44452 + 64443, so 4p/3d = 0.143; with the escape depth as below 0.157.

Lower value: 3p/2p of the cross-sections. Upper value: that times (kinetic energy ratio)^0.75 for the escape depth (the
exponent is an assumption, a common approximation). For Fe 0.10 to 0.16, for Cu (Cu 3p under Al 2p) 0.10 to 0.20. From a survey, the upper value takes all signal above a Shirley background
between 702 and 735 eV as Fe 2p (Cu LMM and F 1s losses included); the lower value only the sharp rise at the Fe 2p3/2
edge, taken as a 2.5 eV wide peak plus half of it for 2p1/2.

Cu 3p (about 75-77 eV) lies beside Al 2p, where a fit often leaves it out. The share is therefore of all signal in the
Al 2p window, fitted or not, and signal missing from the fit between 74.5 and 79 eV is put down to Cu 3p up to the
upper value; what is left over is reported when it is more than 8 % of the signal without Cu 3p. The Al range counts
everything that is not Cu 3p as Al. When only one peak of Cu 2p was fitted, the other is added by the cross-sections.
From a survey, Cu 2p is taken between 928 and 966 eV and the Al 2p window between 68 and 82 eV.

## Ni in mixed oxides with Mn: Ni LMM and Ni 3p

| Overlap | What the program says | Sources |
|---|---|---|
| Ni LMM (634-650 eV, Al Kα) under Mn 2p | share from Ni 2p: 24-56 % of the whole Ni 2p area | [Azmi], [Haasch], [Marchesini] |
| Ni 3p (67.6 eV; satellites 70.4 eV) beside Al 2p | the part of Ni 3p above the lowest Al peak minus 1 eV; area from Scofield as above | [Haasch] |
| Ni 3p beside Li 1s | only when a peak named Li 1s lies near 67 eV; Ni 3p that the fit leaves out is not reported as missing Li | [Haasch] |
| Ni LMM (703-722 eV, Al Kα) under Fe 2p | share unknown, no number | [Thermo], [Klewe]; position read from the survey spectra of [Haasch] |
| Co LMM (713 eV, Al Kα) under Fe 2p | share unknown, no number | [Thermo] |

- [Azmi] R. Azmi, dissertation, Karlsruhe Institute of Technology, 2018 ([PDF](https://publikationen.bibliothek.kit.edu/1000086921/18931776)),
  section 4.2.3 and Figures 4-10, 4-11, 4-18, Table 4-5: Ni LMM at 637.3, 640.7 and 644.6 eV; the area ratio Ni 2p / Ni LMM of NiO is 1.8.
- [Haasch] R. T. Haasch, Surf. Sci. Spectra 26 (2019), mixed Ni oxides ([doi](https://doi.org/10.1116/1.5080234)),
  ([doi](https://doi.org/10.1116/1.5080235)), ([doi](https://doi.org/10.1116/1.5080237)); Kratos Axis Ultra, Al Kα.
- [Marchesini] S. Marchesini et al., accepted manuscript ([PDF](https://discovery.ucl.ac.uk/id/eprint/10159779/)): with Al Kα,
  Ni LMM makes the areas of Mn 2p and Co 2p hard to determine; no Auger line lies in the 3p region.
- [Thermo] Thermo Fisher XPS reference pages, Fe ("Fe2p overlaps strongly with Ni LMM Auger peaks") and Co ("Co LMM Auger peak (713eV)").
- [Klewe] C. Klewe et al., NiFe2O4 films, [arXiv:1312.1086](https://arxiv.org/abs/1312.1086): Ni L3M23M45 overlaps Fe 2p with Al Kα, not with Mg Kα.

**The range 24-56 %.** The figure of [Azmi] shows Ni 2p3/2 only. If 1.8 counts that peak alone, Ni LMM is 0.37 of the whole Ni 2p;
if it counts both peaks, 0.56: the upper value. The lower value comes from our own reading of the published curves of [Haasch]: Ni 2p and
Mn 2p + Ni LMM above a Shirley background, less Mn 2p as calculated from Mn 3p, give 0.24-0.45, depending on where
the background starts and ends. It is an estimate for oxides, not for Ni metal.

F KLL lies under Ni 2p. When the sample holds F and the fit has no component F KLL, the Ni 2p area can be too large, so the lower end of the
share is set to zero, and no corrected at.% is given: the amount of Ni is open too.

**Ni 3p outside the fit.** Signal between 66.5 and 71.5 eV is neither Al nor Li. It is put down to Ni 3p up to 3 times the upper value: carbon on top
weakens Ni 2p (kinetic energy 630 eV) more than Ni 3p (1420 eV), about 3 times more for 4-5 nm (attenuation lengths of 1.9 and 3.5 nm, an
estimate). What is beyond that is reported as missing from the fit.

**X-rays.** With Mg Kα the Auger lines lie 233 eV lower and none of these overlaps exists. The text exports give kinetic and
binding energy; their sum is the photon energy. The .xlsx exports do not say it: Al Kα is assumed, and the details say so.

**Under Fe 2p** no ratio is reported. In the survey spectra of [Haasch] the hump at 696-726 eV is 0.17-0.25 of Ni 2p for a Ni-rich mixed oxide (Co LMM included). The warning
is left out when 0.25 of the Ni 2p area is less than 5 % of the Fe 2p area. For Co the same limit is an assumption.

**Not included.** Ni LMM under Co 2p (772 and 779.6 eV): very weak [Azmi]; no ratio found. Mn LMM under Ni 2p: needed
when Mn exceeds Ni, but not for Mn/Ni up to 1 [Azmi]; no ratio found. Fe LMM near Co 2p, and Ni, Co or Mn Auger lines under F 1s: no source found.

## Weak lines in the survey where Li 1s and Al 2p are looked for

Na 2s (63.5 eV), Nb 4s (56.4), Ti 3s (58.7), V 3s (66.3) and Mo 4s (63.2) lie near Li 1s (54.7), W 5s (75.6) under Al 2p;
in oxides they lie up to about 4 eV higher. Energies: X-ray Data Booklet, Lawrence Berkeley National Laboratory, Table 1-1
(https://xdb.lbl.gov/Section1/Table_1-1.pdf). Their strength is taken from the element's main line in the survey with the
cross-sections (barn) at 1.5 keV of J. H. Scofield, UCRL-51326 (1973, https://www.osti.gov/biblio/4545040): Na 2s/1s 5634/113560;
Nb 4s/3d 5389/108895; Ti 3s/2p 6333/105106; V 3s/2p 7199/128481; Mo 4s/3d 5907/126338; W 5s/4f 5151/129935. The upper value
allows for the escape depth as above. How much of each lies inside the area taken for Li is an assumption (at most 10 % of Na 2s,
all of Nb 4s and Ti 3s).

Li is reported as seen only when its peak lies in the Li range and is clearly larger than these lines give. An amount above
20 atoms per 100 measured ones must also find anions: more than twice the charge that O, F, Cl, S and N have left after the
measured cations (each at its lowest usual charge) is not reported as an amount.
