# Peak fitting: design and definitions

LibreXPS fits the peaks of one line over one energy range: peaks and background together, by least squares weighted
with the counting noise. Code: `src/core/fit.h`, `fit.cpp`. Command line: `librexps-cli --fit FILE [--region NAME]
[--model model.json] [--save out.json]`. In the window: mode Fit, where peaks can also be added, removed and changed.

## Line shapes
x is the distance from the centre E₀, w the width. **w is always the real FWHM of the shape, m the Lorentzian fraction from 0 to 1.**
Every shape is scaled to area 1, so the parameter "area" is the whole area of the line (cps·eV), also outside the range.

| Name | Definition | Note |
|---|---|---|
| `GLP`, product | exp(−4 ln2 (1−m) x²/v²) / (1 + 4 m x²/v²) | v = w ÷ s(m), so that w is the FWHM. The usual product formula uses v itself as "FWHM", so its real FWHM is smaller: for m = 0.3 by 3.9 %. Multiply w by 1.040 to get v |
| `GLS`, sum | (1−m)·G(x) + m·L(x), both with FWHM w and **height** 1 | m is a fraction of the height, not of the area |
| `VOIGT` | Gaussian (FWHM g) convolved with Lorentzian (FWHM l), l = m·w, g = √((w − 0.5346 l)² − 0.2166 l²) | w is the FWHM to 0.02 % [1]; m is a ratio of widths. Computed after [2] |
| `TAIL`, asymmetric | the product shape (E₀, w, m) convolved with t^(α−1) e^(−t/ξ) / (Γ(α) ξ^α), t ≥ 0 towards higher BE | metals; graphite |
| `VOIGT TAIL` | the same with the Voigt shape | graphite and other sp² carbon |

Why `TAIL`: in a metal or graphite a core hole excites conduction electrons, which gives a tail to higher BE [3, 4].
The Doniach-Šunjić shape has this tail without an end, so its area is infinite and depends on the range. Here the tail
is cut off at an energy ξ (default 10 eV, about a band width), its area is exactly the parameter, and α = 0 gives back
the symmetric shape. w is then the width of the symmetric part; the FWHM and the position (top of the peak) in the result table are read from the
curve.

## Background
E is binding energy; E_low the low-BE end of the range. b₀ is the level there. With `"slope"` a straight line through E_low is added.
- `shirley`: b₀ + k ∫(peaks) from E_low to E [5]. "Active" [6]: the peaks of the fit are used, k and b₀ are fitted with
  them; no iteration and no fixed end points. The classic iterative one (`shirley-static`) is computed from the data
  first, end levels from the mean of five points, and then kept.
- `linear`: b₀ + slope.
- `tougaard`: b₀ + B ∫ T/(C + T²)² [j(E−T) − b₀] dT, j the measured spectrum, C = 1643 eV² (universal) [7]. B is fitted from
  2866 eV²; the universal B holds for a homogeneous solid and a range of 50 eV or more. On short ranges it is hardly curved.
- `none`: b₀ only.

## Least squares
- Weights 1/σ², σ from `Region::sigma` (counts = cps × dwell × sweeps); after the first pass σ is taken from the fitted curve
  instead of the noisy points (otherwise areas come out too small at few counts). Files without dwell and sweeps: counts per cps
  estimated from the scatter of every third point.
- Each of position, FWHM, m and area can be free (with limits), fixed, or tied to the same parameter of another component:
  position at a distance, the others by a factor. An area may be tied to a component of another region (Fe 3p from Fe 2p), which is
  then fitted first; the areas are compared after division by the transmission. When the other line is only known from elsewhere (a survey):
  `"area": {"known": 2500, "known_uncertainty": 300, "by": 0.1, "by_uncertainty": 0.01}`, known = its area ÷ transmission. With `"from": "given"` beside `"area"` it stays as given; else see "File". The expected area
  takes part in the fit as one more measurement with that uncertainty, so the uncertainty reaches Li 1s; `0 ± u` serves for an upper limit.
  A free parameter can have an expected value too: `"position": {"value": 35.7, "min": 34.5, "max": 36.9, "expected": 35.7, "expected_uncertainty": 0.5}`.
- A doublet is one component: fixed area ratio and distance (`doubletTable()`), same width unless `widthRatio` says otherwise. Area = both lines.
  Distances from the Thermo Fisher XPS reference pages (P 2p 0.87, Si 2p 0.63, S 2p 1.16, Cl 2p 1.6, Ca 2p 3.5 (carbonate), Zn 2p 23 (metal), Br 3d 1.04, I 3d 11.5, Zr 3d 2.4 (metal), Mo 3d 3.15 eV); area ratios 1:2 (p), 2:3 (d), 3:4 (f).
  Cr 2p is not in the table: its distance changes with the compound (metal 9.3 eV). When the scan ends before the second line and the distance is above 1.5 eV, the program says that only one peak of the doublet was measured.
- Uncertainties (1σ) from the covariance matrix, multiplied by √χ²ᵣ when the reduced χ² is above 1, and by √(1 + 2Σρ) when neighbouring residuals are
  correlated (ρ over one to three points; at most √3): smoothed or resampled spectra share noise between neighbouring points. They contain the shape (next section), not the choice of
  background nor the sensitivity factors. The program therefore also fits with the other backgrounds and
  states how far each area moves (section "Another background"). A parameter at its limit has no uncertainty and is marked.

## Uncertainty of the shape
A fit holds some things fixed that nobody knows exactly. They get an expected value (the one in the fit) and an uncertainty (1σ), and one linear step at the
best fit gives the covariance of all parameters together (`shapeSpread`). So the data narrow them where they can; where they cannot, the uncertainty reaches area, position and width.
**The values themselves stay those of the fit.** Where the data would move them, the squared distance is added to the variance (at most twice the uncertainty in the table).
It applies to every fit, also one started from your own model; what a model leaves free needs no expected value.

| Held in the fit | 1σ | Where from |
|---|---|---|
| Lorentzian fraction m, when fixed or at its limit (never beyond 0 and 1) | 0.25 | typical starting values for the product shape in [13]: 0.5 for compounds, above 0.8 for metals. 0.3 (usual, GL(30)) ± 0.25 reaches the first within 1σ, the second at 2σ |
| product or Voigt | 0.7 of the way from one to the other | either as likely: √(1/2) |
| width of a component ÷ that of the one it is linked to, or a width that is fixed or at its limit | 10 % | assumption |
| widths within a doublet, when held equal or at the limit | 5 % | assumption; [13]: they can differ |
| C 1s with a tail: α at the end of its range; ξ | 0.03; 50 % | α: spread of the values in [16]; ξ: assumption |
| slope of the background, when there is none in the fit | 1 % of its level per eV | assumption: a tenth over a scan of 10 eV |

A Voigt tail grows much more with m than that of the product, so the uncertainty of m is taken in both shapes, half of its variance with each.
The components of a line with one fixed m keep it in common; every 3p line has its own. The straight line of the slope is added to any type of background. A model with every value fixed has no uncertainty.
Not contained: other shapes (an asymmetric peak in a line that is not a metal), a different m for each component, components that are not in the model, sensitivity factors, transmission.
Also in the ±: a position at its limit (1σ: half the distance between the limits), the uncertainty of a ratio of areas within one line, and exponent and end of the tail for metals as for carbon (assumption).
Synthetic, 300 spectra each (`librexps-fittest uncertainty`), true area within ± and twice ±: peak 0.1 eV beyond its limit 0 and 0 % before, 31 and 98 % now; ratio 0.5 ± 0.05: 38 and 66 %, now 66 and 98 %; metal with a tail, the scan ends 3 eV above the peak: 3 and 7 %, now 55 and 95 %.
A fit with several peaks that ends with a peak at a limit of its position or width is tried once more from the middle of the limits. When χ² still falls after 300 more steps: "The fit did not settle".

An area known from another line of the sample (3p from 2p) counts with the noise of that line only, so that ± cannot change the fit; its shape would add a few % beside the range of about ±25 % of the factor.
In a metal `TAIL` is not compared with the Voigt form and its cut-off, when fixed, is taken as exact; in C 1s both are in ±. A peak recognised as Na KLL or another element's line shares the shape of the line it was fitted with.

Measured on synthetic spectra (`librexps-fittest 25 mixed` and `ideal`, seeds 101, 202, 303, 404: 100 spectra per case, so ±2 to 4 points; same spectra before and after), true area within 2σ, and the median σ of the total:

| Spectrum | shapes at random: total, before → now | components, before → now | σ of the total | shapes as assumed: total | σ of the total |
|---|---|---|---|---|---|
| one strong peak | 95 → 99 % | 95 → 99 % | 0.35 → 0.58 % | 99 → 100 % | 0.24 → 0.64 % |
| one weak peak | 82 → 90 % | 82 → 90 % | 6.3 → 10.0 % | 99 → 100 % | 7.5 → 12.0 % |
| two, 1.4 eV apart | 94 → 99 % | 81 → 98 % | 0.48 → 0.86 % | 98 → 100 % | 0.34 → 1.07 % |
| two, 0.8 eV apart | 81 → 96 % | 51 → 91 % | 0.46 → 1.10 % | 97 → 99 % | 0.36 → 1.01 % |
| three, one weak | 92 → 100 % | 80 → 99 % | 0.61 → 0.94 % | 94 → 99 % | 0.40 → 0.88 % |
| two P 2p doublets | 96 → 98 % | 85 → 99 % | 1.08 → 1.61 % | 95 → 100 % | 0.71 → 1.58 % |
| few counts | 91 → 95 % | 91 → 95 % | 7.0 → 9.7 % | 94 → 99 % | 6.0 → 8.8 % |

With m in both shapes (400 spectra per case, seeds as above, before → now): weak peak at random shapes 86 → 90 %, few counts 94 → 95 %, all others 97-100 %; σ of the total as assumed: strong peak 0.64 → 0.71 %, weak peak 12 → 13 %.
Weak peaks are missed on one side only: the area is too small, never too large (another 800 spectra: 89 → 94 % within 2σ, mean −0.6σ). A true Voigt peak with m above 0.35 has 17 % of its area in tails that look like background; there 78 % are within 2σ (65 % before), in all other cases 98-100 %.
With the true shape and a free slope in the fit the mean is −0.1σ and 95 % are within 2σ, so the likelihood and the noise are not the cause, nor is the background or a limit. What remains is that such an error has one sign and ± has two. The value is not moved, because the data cannot show these tails.

Total: of the spectra with a fit. Components: only where their number came out right (at random shapes 67 % of the spectra with two peaks 0.8 eV apart, nearly all others), a wrong number is not in ±.
At random: product or Voigt equally often, m evenly from 0 to 0.7, each width up to 7.5 % from its nominal value, slope evenly from 0 to 1 % of the level per eV.
Not in this test: `TAIL`, 3p lines, noise shared by neighbouring points, falling backgrounds, unequal widths within a doublet, position and width.
The uncertainties in the table above were set before these runs and not adjusted to them, but they are not independent in everything: "product or Voigt, equally likely" is also how the test draws; m, widths and slope are wider in the table
(the test's m has mean 0.35 and standard deviation 0.20, the ratio of two widths 6 %, the slope at most 1 %). Real peaks can differ from both.
Most of the increase for strong peaks comes from "product or Voigt" (without it 0.30 instead of 0.62 % for the strong peak, 20 spectra): at the same m a Voigt peak has much longer tails.

## The model the program proposes
`ctest` runs `librexps-fittest rules`, one small synthetic spectrum per rule of this section with strict limits, and `librexps-fittest stop`.
The statistics on many spectra (`librexps-fittest study`, many minutes) run only when `LIBREXPS_FIT_STUDY=1` is set and are skipped with a message otherwise.

1. Refuses: fewer than 20 points; no peak above 5 σ; a peak that is cut off by the end of the range (no background there).
2. Range: the whole scan, cut at the lowest point when the counts rise towards an end (a neighbouring line).
3. One component (a doublet in 2p, 3d and 4f), then one more at a time, at the energies where the residual is largest and where the species
   library has values. Per number of components: linked widths with a fixed shape (product, m = 0.3; later that of the model before); linked widths with m free, product and Voigt; free widths; a sloping background. For metals (and W 4f when its first peak is at 30.7-32.2 eV, W metal) also `TAIL` for the lowest peak; W metal with widths and m free (a tail beside the m of a model without one drew the metal's area into extra components), and also with m of W 5p free when the exponent is above 0.02 and above 5 times its uncertainty. C 1s: see "Graphite" below.
4. Chosen by the Bayesian information criterion [8], BIC = χ²/ĉ + p ln n, ĉ = χ²ᵣ of the best model tried, at least 1 [9]:
   χ² here with 1.5 % of the local peak height added to the noise, because no peak shape is known better; when no model reaches the noise, the misfit is counted as noise. An extra component must lower BIC by more than 10 ("very strong", [10]), have an area
   of more than 5 of its σ, more than 1 % of the line, a width within limits, and be at least 0.4 FWHM from its neighbours.
5. Fewer components, or more with a lower BIC, within 10 of the chosen model are given as the alternative: "the data do not decide". One more component that hardly lowers BIC is not mentioned.
   Components are no species (use the total, or the sum of those named) when the largest peak with a tail replaces those on its high-BE side with a misfit of less than 1.5 times (1.5 % shape uncertainty included), when the main peak is wider than 2.5 eV (3 eV for
   metals; limits are assumptions), or when the reduced χ² is above 4 (then the fit does not describe the data; smaller misfits: "When fit misses the data" below).
   A 3p line of another element (Cu under Al 2p; Fe, Mn, Co, Ni under Li 1s) is part of every model when the element's 2p line was measured and can give more than 5 % of the signal.
   Its area is expected from the 2p area: the middle of the range in rsf.md (Cu 0.098 to 0.197), half the range as 1σ, together with the uncertainty of the 2p area (10 % added when that fit misses the data, an assumption).
   Cu 3p: Voigt, mostly Lorentzian as in [11] (m = 0.7 is an assumption), 3/2 and 1/2 line 2.3 eV apart (metal: 75.1 and 77.3 eV [12]; other values up to 2.4 eV), area ratio 2:1, FWHM 1.8-4 eV.
   Two oxidation states give two such doublets, taken when clearly better. The others are one peak, Ni two (1.8 eV apart [12]). Their energy and width limits are assumptions around [12].
   Areas relative to 2p are those of the checks (rsf.md): one table for both. The shape of Ni 3p differs: for the share of its tail under Al 2p or Li 1s the checks take the peak and the satellites of a mixed Ni oxide (67.6 and 70.4 eV, rsf.md), the fit a doublet of free width.
   On synthetic spectra of Li 1s this doublet gave the Li area within 2σ for a true metal doublet and for the shape in a mixed oxide (all of 187 and 46 fits with Ni 3p), with the satellites in the model a true doublet gave 290-380 cps·eV too much Li (mostly beyond 2σ).
   A weaker peak more than 1 eV above every compound of the line in the species library (without a C 1s reference: farther from the main peak than any two compounds are apart) is
   "not assigned" and not counted: the 3p model has no satellites or multiplets, and Al has no line there. The text says how much it would add.
   The 3p line alone is tried as well. When it describes the signal, no Li (or Al) is reported, with a limit: the largest area + 3σ of a peak 1.4 or 2.2 eV wide at any energy of the known compounds.
   In Li 1s the 3p line alone is also fitted with a tail, because its exact shape is not known. When that misfits less than 1.5 times as much as the model with Li, the text says not to report Li, and the saved fit says it to the checks (`others_describe_signal_alone`).
   Of several 3p lines, one that stops at the limit of its energies is left out and named, the others stay.
   When the 3p line stops at the limit of its energies, or the model misses the data, the line is fitted without it and the text says that they could not be separated.
   The uncertainties of a proposed model contain the choice between models: those with a BIC within 10 count with the weight exp(−ΔBIC/2), variance = Σ w (own variance + squared difference to the chosen one).
   Models that differ only in shape, widths or slope are partly in the uncertainty of the shape already, so this counts twice: ± is rather too large than too small. The choice itself goes by the noise alone.
   A saved model is opened as a given one: positions, widths and areas are the same, and this part of ± is in the file as `choice_of_model` (see "File"), so ± is that of the proposal.
   **K 2p in the C 1s scan.** K 2p3/2 lies at 292.9 (KCl) and 293.2 eV (KBr) with C 1s at 284.8 eV, K 2p1/2 2.8 eV higher [14]; area ratio 1.35 : 2.62 [15], taken as 1:2. CF₂, CF₃ and the satellites of aromatic carbon lie nearby.
   Only when the model has a peak near these energies, or there is no model, a second one is made with this doublet as one more line: 7.2 to 9.6 eV above the largest C 1s peak (an assumption around [14]), FWHM 0.6 to 2.8 eV, area free.
   Shape: the usual product with m = 0.3, or a Voigt line with an m of its own (0 to 0.9) when that lowers BIC, with or without the C peaks within 3 eV of K 2p; all peaks are then proposed again with it. With the usual shape alone the flanks of a line with m = 0.7 went to the background and to C peaks that were not there, and K came out about 24 % low. Without a clear answer from BIC the usual shape stays, and what the free m changes in the areas is added to ±.
   It is K 2p when both of these hold: the K 2p1/2 peak is in the data (one peak of any width up to 6 eV instead of the doublet raises BIC by more than 10, and the scan reaches 0.5 eV beyond it; the range fitted then includes K 2p1/2), and the model without K has no lower BIC.
   When K 2s was measured and has a peak, that shows K: the K 2p area is then expected from it (3.97 ÷ 2.27 [15] with the escape depth as for 3p, ± 15 %, an assumption) and the model without K must be better by more than 10 to be kept.
   A K 2s scan without a peak whose limit is less than half of what the peak would need: C. Otherwise, when the models are within 10 (few counts, or a scan that ends before K 2p1/2), the peak stays C and the text says that it may be K 2p, with its share.
   K 2p is not in the C area; it has its own at.% unless K is counted with another line of it ("One line per element", below). When the scan ends before K 2p1/2, the checks of a saved fit count the measured K 2p3/2 only, two thirds of K. K 2s in a survey is not read. More peaks than these near 293 eV, or K with two chemical states, are not tried.
   Synthetic spectra (`librexps-fittest 6 K SEED`, 16 seeds, 96 per case, C 1s of 16000 cps·eV with K 2p and CF₃ at nearly one energy, shapes at random as below): without K never called K (CF₃, CF₂ and CF₃, satellite of graphite); K of 900 and more always found,
   of 300 in 40 %; K beside CF₂ and CF₃ always; beside graphite with its satellite 98 %. True C area within 2σ in 96-100 %, K area in 87-100 %. These numbers are from the version before the tail of graphite was added; since then only 2 spectra per case were run (`potassium(2, 5)` in the quick test, all right).
   Scan ending at 295 eV: K "may be K 2p" in 98 %, CF₃ in 20 %, never decided; with K 2s measured always right (one of 6 further spectra: C).
   **What a component needs besides a lower BIC.** (a) Signal at its own energy: the data must lie above their lower hull there (straight pieces below all points), at least half as much as the component claims. A weak broad peak on a convex background is
   therefore refused too. (b) Background beyond it at both ends of the scan (its height there below 20 %). (c) An energy that the line can have. (d) A tail that stops at the limit of its range while the data want it outside, a tail at the lower end of the range (0.048) whose BIC is not lower by more than 50, or a symmetric part wider than 1.5 eV, is no evidence for sp² carbon;
   such a model counts only in ±. (e) A peak wider than 2.2 eV and 1.5 times the narrowest is taken only when BIC is lower by 20 more, and is named as several species. (f) Components whose areas cannot be separated are given with their sum.
   Uneven charging is a model of its own: all peaks of a line are drawn out to higher BE by the same exponential. It is chosen only when BIC is lower by more than 10 than without. In C 1s there is a second one, see "Partly charged surface". A background that bends inside the scan
   (counts rising again by 2 % of the peak and 8 σ) ends the fitted range there. All these limits are assumptions.
   Cu 3p is then fitted again, alone and with Al 2p, with its Lorentzian part (0-1), Voigt or product form, the ratio of its widths (1-1.3) and the distance of its lines (2.1-2.5 eV) free. When it does as well alone (BIC), Al is "not detected"; the most it could have is the first step of its area (2 to 40 % of Cu 3p) that every such shape excludes by 3 σ. When Cu 3p alone is worse by at most 10 in BIC, or misfits at most 1.5 times as much, or has less than half of the least area expected, Al is doubted. Else Al stays, and the shapes within 10 are in its ±. A second Al peak stays only when it lowers BIC by more than 10 against one Al peak with such a Cu 3p, or when it lies 1.5 eV or more from the first and both lie below Cu 3p (metal and oxide). The free shape is in the ±: a part of it that stops at the end of its range, or that has to be held because Al and Cu 3p cannot be separated, is changed in steps over its range, and the largest change of the area is added (divided by n when the data exclude it at n σ). The limits are assumptions from synthetic spectra.
   Fe, Mn, Co or Ni 3p left out of the fit, or fitted with less than half of the least area expected: Li 1s is "Check first", there may be no Li.

   Total area on synthetic spectra with uneven charging (0.5-2 eV) and bending backgrounds (`librexps-fittest 2 U SEED`, seeds 501-518, 36 spectra per case, run once; afterwards only the cut before a neighbouring line was corrected).
   A false component lies more than 0.8 eV outside the energies of the signal:

   | Spectrum | within 2σ | mean error | median σ | false component |
   |---|---|---|---|---|
   | C 1s, three species, smeared / in two parts | 97 / 100 % | −0.1 / +0.2 % | 2.1 / 3.4 % | 0 / 0 % |
   | the same with sp², smeared / in two parts | 92 / 75 % | −3.2 / −4.2 % | 5.7 / 5.4 % | 0 / 0 % |
   | C 1s, slope begins inside; smeared as well | 100 / 100 % | +0.5 / −0.3 % | 4.7 / 4.2 % | 0 / 0 % |
   | C 1s, step inside / falling to a bend | 89 / 78 % | −1.9 / −3.5 % | 5.9 / 5.4 % | 11 / 0 % |
   | C 1s, short scan; smeared; with sp² | 100 / 100 / 100 % | +0.5 / −0.8 / −1.5 % | 5.8 / 5.2 / 5.1 % | 0 / 0 / 0 % |
   | O 1s, smeared / slope begins inside | 92 / 92 % | +0.1 / −2.2 % | 1.7 / 4.5 % | 14 / 3 % |
   | F 1s, one species, smeared | 97 % | 0.0 % | 1.6 % | 14 % |

   **Nb 4p under W 4f.** The two lines of Nb 4p, area 2:1, are part of every W 4f model when Nb 3d was measured. Their area is 0.15 ± 0.02 of Nb 3d: 0.143 from the cross-sections at 1.5 keV [18], 0.157 with the escape depth as for 3p, and the middle taken; the ± is an assumption.
   Two lines, not one: they are listed 1.8 eV apart for the metal (30.8 and 32.6 eV [19]), and spectra of the metal show the 4p1/2 line, clearly broader than 4p3/2 because its hole also decays by a super-Coster-Kronig process [20, 21]. It is not washed out in Nb: the natural widths in use are 1.0 eV (4p3/2) and 1.5 eV (4p1/2) [22]. (One handbook gives a single value, 31 eV, at the resolution of a survey [23].)
   In the model 4p1/2 is 1.2 times as wide as 4p3/2 (the natural widths with a resolution of about 1 eV), the shape is `VOIGT` with m = 0.7, and the FWHM of 4p3/2 is 1.5-3.5 eV: assumptions. The distance is 1.8 or 2.1 eV; the model with the lower BIC is used, and the difference in W 4f is part of its ±. 2.1 eV is an assumption, for the uncertainty of the listed energies and for oxides.
   Position of 4p3/2: 171.7 ± 0.5 eV below Nb 3d5/2 of the same measurement (with several Nb species: of the largest), used as one more measurement in the fit, and never more than 1.2 eV from there. Both are core levels of one atom, so their distance hardly changes with the compound, and charging moves both. In the metal it is 171.5 eV (202.3 and 30.8 eV [19]); no published value for an oxide was found, so the 0.2 eV more and the ± are assumptions.
   A lower limit of the FWHM from that of Nb 3d and the natural widths was tried as well; it made the fits of synthetic spectra no better, so 1.5 eV stays. When the FWHM stops there, the program says so.
   **W 5p3/2 beside W 4f.** It is part of every W 4f model when the scan reaches to 1 eV below it, once for each group of W 4f peaks (metal, oxide; groups more than 1.5 eV apart, with at least 10 % of the area). It belongs to W, but the sensitivity factor is that of W 4f alone, so its area is not in the W 4f total.
   Area 0.085 ± 0.025 of W 4f, from a fit without this line: 0.084 from the cross-sections at 1.5 keV (10899 to 57281 + 72654 barn, Z = 74 [18]), 0.148 of W 4f7/2 = 0.085 of W 4f in published fits (arXiv 2106.07366). Position 5.7 eV above W 4f7/2 (same fits), in the metal (below 33 eV) 5.5 eV (31.4 and 36.9 eV, arXiv 2109.04761, Table V), ± 0.3 eV and never more than 1.2 eV from there.
   FWHM 2.1 ± 0.6 eV (1.7 eV in the metal, same source), 1.2-4 eV; `VOIGT` with m = 0.7. The ± and the shape are assumptions. A saved model takes area and position from W 4f of the sample at hand.
   Synthetic spectra, two each, error of the W 4f area without and with this line: metal with 9 % oxide +8.9, +10.8 / +1.6, +2.1 %; metal and oxide +2.7, +0.5 / +1.3, −2.1 %; three oxides +4.6, +2.4 / +1.5, +0.2 %. With metal, oxide and Nb 4p W 4f comes out about 4 % too large (± 2-3 %), as in the same spectra without W 5p.

   Synthetic spectra, five each, Nb 4p 2100 cps·eV; error of the W 4f area, mean (largest):

   | Nb 4p in the spectrum | W = 0.5 × Nb 4p | W = 1.4 × Nb 4p | W = 4.8 × Nb 4p |
   |---|---|---|---|
   | two lines 1.8 eV apart, 2.0 and 2.4 eV wide | −1 (11) % | 0 (4) % | −2 (4) % |
   | two lines 2.1 eV apart, 1.6 and 2.0 eV wide | −9 (18) % | −4 (7) % | −2 (3) % |
   | two lines 1.8 eV apart, both 3 eV wide | 0 (17) % | +1 (7) % | +1 (3) % |
   | one peak 4 eV wide, `VOIGT` | −11 (17) % | −3 (5) % | +1 (2) % |
   | one peak 4 eV wide, `PRODUCT` with m = 0.3 | +82 (90) % | +13 (22) % | +4 (5) % |
   | first row, the sample charged by 3 eV | −10 (29) % | −3 (8) % | −1 (3) % |

   The true area was within 2σ in 89 of 90. Known limits: with one peak nearly Gaussian in shape and less W than Nb 4p the W area is far too high, though its ± is then about half of it. With 4p1/2 3.5 eV wide beside a 4p3/2 of 2 eV, W was 17 % too low at 1.4 × Nb 4p, more than twice its ± (five spectra). When W 4f is weaker than Nb 4p, its area is a rough value only.

   **Graphite (sp² carbon) in C 1s.** Its line has a tail to higher BE and a broad satellite (π-π*, around 291 eV [17]). The exponent α of the tail is 0.048 to 0.10 in graphite and 0.11 in metallic nanotubes; semiconducting nanotubes have none ([16], Table 1).
   The program therefore also fits models in which the main peak is `TAIL` or `VOIGT TAIL` with α between 0.048 and 0.11 and its own width and m; the other peaks are symmetric and share width and m (or have widths of their own); more than 4.5 eV above the main peak each has its own width, up to 5 eV.
   Such a model is chosen only when its BIC is lower by more than 10 than that of every model with symmetric peaks. This holds for each asymmetric model by itself. Within 10 the symmetric one stays, and the difference is in ±. A model whose satellite is hidden by another peak counts in ±, never with more weight than the chosen one; a model reached twice counts once. Beside a tail a component must have 3 σ, the satellite 2 σ (elsewhere 5), because their areas depend on that of the tail; the limit of 10 in BIC stays.
   No other line that is not a metal gets a tail of this kind. Total C area on synthetic spectra (`librexps-fittest 13 C SEED`, `6 C SEED`, seeds 601-606, 36 spectra per case, run once):

   | Spectrum | within 2σ | mean error | median σ | with a tail |
   |---|---|---|---|---|
   | graphite and satellite | 100 % | +0.2 % | 3.5 % | 100 % |
   | the same with C-O, C=O, O-C=O | 100 % | −0.4 % | 2.7 % | 100 % |
   | graphite and a fluoropolymer | 86 % | −1.5 % | 1.8 % | 72 % |
   | fine sp² carbon (peak 0.9-1.3 eV wide), little C-O and O-C=O | 97 % | +0.4 % | 4.2 % | 100 % |
   | adventitious carbon, no sp² | 100 % | 0.0 % | 1.7 % | 0 % |
   | one symmetric peak | 100 % | 0.0 % | 0.6 % | 0 % |

   In these spectra α is drawn from 0.048 to 0.11, the range the program allows, so they do not test a line outside it; ξ from 5 to 15 eV (the program has 10), product or Voigt, m from 0 to 0.6.
   Left: with a fluoropolymer the CF₂ peak (290.5 eV) covers the satellite. The CF₂ area then contains it and is within 2σ in 30 % only (11 % before); do not take F : CF₂ from such a fit. How strong the satellite is relative to the main peak would have to be known.
   **Name and energy scale.** When the main (largest) C 1s peak has this tail, and no model without it or with uneven charging comes within 10 in BIC (20 when α stops at a limit), it is named graphite (sp²) whatever its energy, and the energies are compared with sp² C at 284.5 eV instead of C-C/C-H at 284.8 eV.
   A symmetric peak at 284.4 eV stays C-C/C-H on a scale 0.4 eV lower. When the data do not decide, the text says so and the scale is that of C-C/C-H. A peak wider than 2 eV and more than 4.5 eV above is named as the satellite, with CF₂ as the other possibility when F was measured.

   **Partly charged surface.** Where a part of the surface is unevenly charged, each species gives a sharp peak and, at the same energy, one drawn out to higher BE by an exponential. For C 1s this is a model of its own with one to three species; the length and the ratio drawn-out : sharp are the same for all of them.
   The two peaks of a species are given with their sum, which is the result. Without this model the drawn-out part was taken for the tail of graphite with α at its limit of 0.11, and the area was 12 % too small. It competes with the tail of graphite by BIC, like every other model.
   `librexps-fittest 12 shapes`, 12 noise seeds per case. "Charged" is the part of the surface and the length of the exponential:

   | Spectrum | named sp² | partly charged | no tail | area / true, mean (lowest-highest) | within 2σ |
   |---|---|---|---|---|---|
   | graphite: α 0.08; α 0.055, weak; α 0.10, weak; α 0.11 | 48 of 48 | 0 | 0 | 0.998 (0.980-1.027) | 48 |
   | graphite with C-O and O-C=O: α 0.055; α 0.10, 1.2 eV wide | 24 of 24 | 0 | 0 | 0.999 (0.986-1.017) | 24 |
   | 73 % charged, 2.0 eV | 0 | 12 of 12 | 0 | 0.995 (0.956-1.017) | 11 |
   | 76 % charged, 2.4 eV | 0 | 12 of 12 | 0 | 0.990 (0.919-1.033) | 11 |
   | 50 % charged, 2.0 eV | 0 | 12 of 12 | 0 | 0.993 (0.972-1.002) | 11 |
   | 60 % charged, 3.0 eV | 0 | 12 of 12 | 0 | 0.976 (0.872-1.045) | 10 |
   | two species, 70 %, 2.0 eV | 0 | 12 of 12 | 0 | 0.989 (0.964-1.011) | 12 |
   | three species, 60 %, 1.5 eV | 0 | 11 of 12 | 1 | 1.005 (0.924-1.027) | 12 |
   | two species, 25 %, 3.0 eV | 1 of 12 | 5 of 12 | 6 | 0.904 (0.852-0.996) | 6 |
   | one or three symmetric peaks | 0 | 0 | 24 of 24 | 1.002 (0.995-1.025) | 24 |

   Left: a small part drawn out over a long distance (25 %, 3 eV) disappears in the background. The area is then about 10 % too small, with a ± that covers it in half of the spectra only, and the text says that a weak tail is not excluded and how much larger the area would be. These spectra have the exponential the model assumes; charging of another form was tried only with two cases:
   spread evenly over 3 eV it gives symmetric peaks, and gathered around 2.5 eV above it was named graphite in 1 of 12, the area right in both. The two larger tables above (uneven charging, graphite) are from before these rules; since then 10 spectra of each of the first three graphite cases and 8 of each of the first four with uneven charging were compared with the version before: no clear change.
6. Components at equal distances in three or more lines (`ladderTest`) are marked as possible copies from uneven charging; they count in the total, not as species.
Peaks where another measured element has a line (V 2p1/2 in O 1s) get that line's name and are not counted.
Na KLL in O 1s (Al Kα only; when no file gives the photon energy, Al Kα is assumed): all peaks at 534.5-539 eV together (shifted with Na 1s when it lies 1.5 eV or more from 1071.5 eV) are compared with Na 1s, both divided by the transmission.
Expected are 9 ± 4 % of the Na 1s area, at most 20 % (assumption: no published ratio was found).
- Up to 20 %: Na KLL, not counted. Above 13 %, when the part above 9 % is more than 5 % of the O area: "Check first" with that part.
- More: O, less the area expected of Na KLL. That is a component of its own with the position and shape of the largest of these peaks; only its expected area tells the two apart, and the 4 % are in the ± of O.
  "Check first" with the most that Na KLL could be, when that is above 1 % of the O area.
- No Na 1s area: Na KLL, "Check first" with the change of O if it were O.

Synthetic, O 1s 6000 at 531.5 eV and 3000 at 535.0 eV, Na 1s 900 cps eV with Na KLL 9 %: O 8960 ± 81 (true 9000). No peak at 535 eV, Na 1s 12000: O 6042 ± 86 (true 6000).
Names come from the species library: suggestions, not proof. In Fe, Mn, Co, Ni and Cu 2p one oxidation state gives several peaks (multiplets, satellites):
the components describe the area there, not the species.
A component whose area is below 3σ is "not detected": no name, and value + 3σ as the most it can be, in the area share, in at.% and in the text; the same for both of two models side by side.
When the smaller model describes the data, the additional peak "cannot be excluded" up to that limit; if this is over a fifth of a peak it overlaps with, the shares depend on it.
An additional peak that is detected but at most a twentieth of the line, while the others stay the same within 5 % of the line, is not reported.
A Cu 2p peak at 939 to 945 eV is a satellite. It counts as Cu and names no compound. Strong ones belong to Cu(II) (Biesinger 2017); Cu(I) oxide can have a weak one, so the table says "mostly Cu(II)" only when a main peak lies above 933.2 eV.
For a peak of F 1s at the energy of a fluoropolymer that the species file describes (docs/species.md) the program looks for CF₂ in C 1s (290.1 to 291.0 eV): seen, not seen with a 3σ limit, or hidden under the graphite satellite.
The total of a line with no other element in its model (and its component, when there is only one) counts as seen, whatever its ±, when the area is ten times the noise summed over the range (ten is an assumption). Its ± can then be above a third from the background and the shape, and a range is given instead of an upper limit.
Of two components that cannot be separated, one below 3σ is "not detected" when the other is above; when neither is, only their sum is given.

**A line that rests on another one.** When Cu 2p misses its data, what its area may be wrong by goes into the ± of the at.% of all other lines. An amount beside Cu 3p is then "Check first", and "Do not report" when that ± is more than a fifth of the amount. The area of Cu 3p itself needs no more: Cu 2p lets it expect that only within a third, and the data of the scan say more. With several states only the total comes from Cu 2p; the split is fitted in the scan, and the at.% of each state are given only while the Cu 2p fit describes its data. When both lines have as many peaks and their shares differ by more than 2σ, the note says so.

**Two models.** When the data allow two, one is proposed, the other is shown beside it, and the verdict is "Undecided", unless another line of the sample decides: it has a peak at an energy that only compounds of the additional peak have. Without that, a peak that only the larger model has and whose area is below 3σ there is not a reason for two models: the smaller one is used, and the text gives the most the additional peak can be. "Undecided" is left for an additional peak that is detected while the gain is small, and for two models that differ otherwise. The peaks of both models have the same numbers; the additional one has the last.
Then the model with the additional peak is the proposed one, with its own shares and remarks, and the other is kept in the saved file only. This needs an energy reference, and a fit of the other line that describes its data and is not itself undecided.

When the two models stay undecided, the user chooses with "Proposed" or "Also possible". Every at.% on the page, in the copied table and in the saved file is calculated with the models chosen. The file has the chosen model as the result (`result`, `curves`) and the other one as `alternative`.
A line that takes its area from this one (Cu 3p in Al 2p from Cu 2p) is fitted again with the model chosen, so the page shows what the saved file gives when it is opened.
That the other line has no peak there decides nothing: the additional peak may be a compound that the list does not have.

A name leaves the list when another line of the sample excludes the compound (`evidence()`). The area its peak would have there is calculated from the formula and the sensitivity factors
(no formula in the list: one atom for six, as P for F in KPF₆), as if only a tenth of this component were the compound. That must be above the limit of the other line: 3σ of the counts within 1 eV of the energies of the compound, twice for the background (when nothing was found there: no lower than its own limit).
Nothing is excluded when the energies there were not measured, when another peak lies there or within half its width of there, when the fit there misses its data or is undecided, or without an energy reference. In doubt the name stays.

Synthetic, F 1s at 687.1 eV and P 2p, KPF₆ as a part of the F 1s component, 5 spectra each, how often the salt was excluded:

| F 1s (cps eV) | 0 % | 2 % | 5 % | 10 % | 25 % | 100 % |
|---|---|---|---|---|---|---|
| 3000 | 0 | | 0 | 0 | 0 | 0 |
| 20000 | 5 | 5 | 1 | 0 | 0 | 0 |
| 150000 | 5 | 0 | 0 | 0 | 0 | 0 |

So a compound that makes up a tenth or more of the component keeps its name; one that is a smaller part can lose it when its own peak is too weak to be seen. With the whole component as the compound (100 % in place of a tenth) it was lost at 10 % in every spectrum with F 1s 3000 and at 25 % in half of them.

## Another background
The model is fitted again with every other background: `shirley` with and without a straight line, `shirley-static`, `linear`, `tougaard`, and one that bends (a second-order term added, zero at both ends).
When the range was cut because the counts are higher beyond, the bent one is also fitted to the whole scan. Components can stand for a bend as well: a bent background (third-order term, free step) is fitted without each
component beside the largest, without all on one side of it, and without all; this counts when BIC is at most 10 higher than with them.
Left out are backgrounds with a reduced χ² above 1.5 times that of the model (or above 1.5, when the model's is below 1), and those equal to the one in the fit within 2 % of the noise: `shirley` without a step is a straight line, and a change of 0 would only mean that nothing was tried.
The largest change of the area is given. When no other background is left, the text says that the choice was not checked, and the amount is "Check first".
The bend only tests the result: it is never the background of the model.

Synthetic: one C 1s peak or one P 2p doublet (FWHM 1.3 eV, 2 s per point), backgrounds of 1500 to 3000 cps over 15 eV, areas in cps eV. Spectra of 5 whose true area is within 1 ± plus this change, before → now:

| background | C 1s 3000 | C 1s 10000 | P 2p 3000 | mean error of the area, same order |
|---|---|---|---|---|
| flat | 5 → 5 | 5 → 5 | 5 → 5 | +1.1 %, +0.4 %, −0.0 % |
| falling, straight | 2 → 5 | 4 → 5 | 2 → 5 | +5.7 %, +0.9 %, +10.5 % |
| rising, straight | 5 → 5 | 5 → 5 | 5 → 5 | +0.8 %, +0.6 %, +5.0 % |
| falling, convex | 0 → 5 | 1 → 5 | 1 → 5 | +29.9 %, +5.2 %, +30.8 % |
| falling, concave | 1 → 5 | 3 → 4 | 1 → 2 | +79.4 %, +17.0 %, +80.4 % |
| rising, convex | 4 → 4 | 5 → 5 | 4 → 4 | +8.1 %, +0.1 %, +11.9 % |
| rising, concave | 2 → 5 | 2 → 5 | 1 → 5 | +58.6 %, +17.4 %, +68.4 % |

All 105 spectra: 63 → 99 covered; "Can be reported" beside an area that is not covered: 35 → 1. The rules were chosen with these spectra; 105 new ones: 98 covered, 6 of the other 7 with "Can be reported" (all on straight sloping backgrounds).
The error itself stays: on a bent background the area of a weak line can be up to twice the true one, and "Check first" gives the size of the change. A wider range beside the peak helps.

## A line that a given model leaves out
A given, saved or edited model without a component for a line of the table above (Cu 3p under Al 2p, Fe, Mn, Co or Ni 3p at Li 1s, Nb 4p under W 4f) is told so when the element's strong line was measured and its area is above 3 σ.
The expected share is that area × the range of the ratio, ± its noise, ÷ the area of the whole model. Nothing is said when it is at most 5 % (as for a proposed model).
"Too high" needs a share above what the model already leaves uncounted; without that "may be too high". From 20 % on: do not use (the limit is an assumption).

## When the fit misses the data

- An amount that is not to be reported (a fifth or more may be wrong) stands nowhere as a number, and neither does one that is taken from it.
  All at.% are normalised together: another at.% that changes by 2 % of its value or more says so. A line that weighs less touches no other line.
Two questions with separate answers: does the fit describe the data, and is the total right within its ±. Reduced χ² answers only the first: it grows with the counts.
For the second the residual is summed over neighbouring points; its largest sum over any stretch is the area that the fit leaves out, or puts in excess, in one place ("residual area", `residual_area` in the file).
The background hides about half of a missing peak, so the total may be wrong by about twice this area. The answer gives one number: the largest of this, ± and the change with other backgrounds, without a ± beside it.
- Reduced χ² above 4: "Check first"; also a deviation of 5 % of the peak height or twice the residual area above 5 % of the total: "Misses the data", and the amount is "Do not report".
- Twice the residual area above 2.5 % of the total, above ± and the area itself above 3 times its noise: the amount is "Check first", whatever χ² is, with the percentage.
- A neighbouring line or the background can make up for a misfit, and then its sum is small. So where χ² per point under the line's own peaks is above 2, the misfit there also counts without its sign, twice its area and at most 19 %: above 3 % of the total and above half of ±, the amount is "Check first". The limits are assumptions from synthetic graphite beside a stronger K 2p.
- One number is given for the error: twice the residual area or ±, the larger one. Beside an amount that is not to be reported there is no ± and no range.
  With 5 and 11 % of the area missing (21,000 and 22,500 cps eV) the text says 6.8 and 17 %; 6.5 and 16 % are missing.

One peak, all its parameters free, fitted to synthetic C 1s spectra (FWHM 1.2 eV, background 500 cps, 2 s per point; means of 8 spectra; area in cps eV). The limits were chosen from this table:

| spectrum | area | total − true | ± | reduced χ² | residual area | deviation | this fit | amounts |
|---|---|---|---|---|---|---|---|---|
| right model | 3000 | +0.1 % | 1.1 % | 0.9 | 0.6 % | 2.2 % | Describes the data | Can be reported |
| 2 % missing, 1.2 eV away | 3000 | +1.5 % | 1.4 % | 1.0 | 0.7 % | 2.3 % | Describes the data | Can be reported |
| 5 % missing, 1.2 eV away | 3000 | +3.5 % | 2.7 % | 1.4 | 1.2 % | 2.9 % | Describes the data | Can be reported |
| 10 % missing, 1.2 eV away | 3000 | +6.5 % | 5.0 % | 2.7 | 2.1 % | 5.0 % | Describes the data | Can be reported or Check first |
| 2 % missing, 4 eV away | 3000 | −2.5 % | 1.9 % | 1.3 | 1.5 % | 2.5 % | Describes the data | Can be reported or Check first |
| 5 % missing, 4 eV away | 3000 | −6.3 % | 3.3 % | 2.8 | 3.4 % | 4.5 % | Describes the data | Check first |
| 10 % missing, 4 eV away | 3000 | −13.0 % | 5.7 % | 7.9 | 7.1 % | 9.3 % | Misses the data | Do not report |
| shape: drawn out by 0.3 eV | 3000 | +1.9 % | 2.3 % | 1.3 | 1.1 % | 3.4 % | Describes the data | Can be reported |
| shape: two widths | 3000 | +1.5 % | 1.3 % | 1.0 | 0.6 % | 2.2 % | Describes the data | Can be reported |
| four overlapping lines | 3000 | +9.7 % | 7.8 % | 9.3 | 4.9 % | 14.6 % | Misses the data | Do not report |
| right model | 20000 | +0.1 % | 0.3 % | 1.0 | 0.1 % | 0.8 % | Describes the data | Can be reported |
| 2 % missing, 1.2 eV away | 20000 | +1.1 % | 0.8 % | 2.3 | 0.5 % | 1.2 % | Describes the data | Can be reported |
| 5 % missing, 1.2 eV away | 20000 | +2.5 % | 1.5 % | 9.2 | 1.1 % | 2.6 % | Check first | Can be reported |
| 10 % missing, 1.2 eV away | 20000 | +4.3 % | 2.7 % | 29.6 | 2.1 % | 5.7 % | Misses the data | Do not report |
| 2 % missing, 4 eV away | 20000 | −2.3 % | 1.3 % | 9.7 | 1.3 % | 1.7 % | Check first | Can be reported or Check first |
| 5 % missing, 4 eV away | 20000 | −6.0 % | 3.0 % | 50.5 | 3.2 % | 4.3 % | Misses the data | Do not report |
| 10 % missing, 4 eV away | 20000 | −12.3 % | 5.8 % | 175.5 | 6.8 % | 9.1 % | Misses the data | Do not report |
| shape: drawn out by 0.3 eV | 20000 | +1.1 % | 1.2 % | 6.6 | 1.1 % | 3.2 % | Check first | Can be reported |
| shape: two widths | 20000 | +1.1 % | 0.5 % | 1.2 | 0.2 % | 0.9 % | Describes the data | Can be reported |
| four overlapping lines | 20000 | +5.8 % | 5.5 % | 125.5 | 4.9 % | 18.7 % | Misses the data | Do not report |

Errors above 5 % of the total get "Check first" when the counts show them; a missing peak hardly above the noise (area 600 cps eV: 10 % missing 4 eV away, total 13 % too low, reduced χ² 1.3) is found in some of the spectra only.
A missing peak close to the main one is taken up by its width: the total is then right within about 2 ±, the species are not.
These are fits with a given model. With the model the program proposes, reduced χ² was below 1.3 in all these cases (3 spectra each, peaks missing 4 eV away and shapes), and the total was right within 1.4 ± on average.

The background at the two ends of the range is looked at apart (mean of five points each): when the sum lies beside the data there, or the background above them, by more than
5σ of the noise and 2 %, "This fit" says that the background leaves the data at that energy. It changes no value. Below the data the background may well be: the flank of a peak can reach the end.
Synthetic spectra of the study (566 fits that describe the data): at the ends never more than 3.2σ. The limits are assumptions.

## Texts
All in `src/core/fit_texts.h`: one sentence each, naming the line and what it means for the number, with its remedy.
`answers()` puts them under three questions: does this fit describe the data, can the amounts be reported, can the peaks be named.
Each answer has a verdict, at most two remarks (the heavier first), what to do, and the numbers of the peaks it is about; the other remarks follow as "Also".
**Lines of other elements.** Where a scan can hold a line of an element nobody looked for, the peak is marked "may be ...", with its share of the area and the line to measure. Energies of the elements: [19]; compounds up to 4 eV higher (an assumption); splitting: [19]; ratio: 1:2, 2:3 or 3:4.

| Scan | Other line | Marked when |
|---|---|---|
| C 1s | K 2p | see "K 2p in the C 1s scan" |
| C 1s | Ru 3d | a peak at 279.3-282.3 eV, or both peaks of the doublet |
| O 1s | Sb 3d | 3d3/2 is in the scan (9.3 eV higher), or Sb was measured. A scan that ends before 540 eV cannot tell: no mark |
| Co 2p | Ba 3d | the Ba 3d doublet alone describes the scan better than the Co 2p model (15.2 and 15.0 eV apart, ratio 2:3 and 1:2) |
| Ti 2p | Ru 3p | a peak of its own at 460.6-463.9 eV |
| Al 2p | Cu 3p | both peaks, or a peak at 75.9-78.5 eV that no known Al compound has. Cu 2p measured: Cu 3p is in the fit |
| S 2p | Se 3p, Bi 4f | both peaks; Bi 4f also from 156.5-159.8 eV |
| N 1s | Mo 3p | both peaks |

No mark when the other element's strong line was measured and is not there. Test: `librexps-fittest elements`. Not marked: Br 3p (182 eV) does not lie on Si 2p; the Al plasmon and Mg KLL (Auger) are not recognized, the fit names no compound there.

**One line per element.** An element measured with several lines (K 2s and K 2p, Al 2p and Al 2s with a factor of the user's own) is in the 100 at.% once.
The rule is that of the Quantify page: the line in the best order comes first, of equally good ones the one with the smaller counting noise relative to its area, then the larger area.
Here the order is: free of lines of other elements; with such a line in its fit; with one known to lie there that the fit does not hold (Cu 3s under Al 2s before Cu 3p under Al 2p); the fit bad or leaves signal out; not detected (3σ).
Quantify takes the order from its own checks. The two can therefore differ for a line near 3σ, and for overlapping lines: Quantify does not know of Cu 3s under Al 2s. If your table holds one of the lines, Quantify counts that one.
The other lines show the same at.% and "counted with ...".

**Verdict on an amount.** The limits here are assumptions, except 3σ.
- "Can be reported": nothing below applies.
- "Report with range": nothing is to be checked, but another background changes the amount (below), or ± is more than a fifth of it.
- "Check first": when ± is that large mainly because of another line of the 100 at.% (± of this line's own area is less than half of it), with the name of that line; or for a reason given in the text.
- "Do not report": the fit bad; or other backgrounds give a range over a factor of 3 and wider than 5 at.%: such a scan does not determine the amount.

Peaks are numbered by binding energy, all peaks of a scan together. "Another background" is said when the change of the at.% and its ± together are more than 9 % of the at.% and more than 0.4 at.%, and the change is more than half of ± (without a sensitivity factor: 12.5 % of the area). The text gives the lowest and highest at.% of all backgrounds and the range with ± as well. A change of the area that hardly changes the at.% is not said.
Synthetic samples of four lines, 0.3-50 at.%, straight and bent backgrounds, 416 amounts, of which 95 are wrong by more than ± and more than 10 % (spectra not used for the choice of the limits; in brackets the 747 amounts used for it, 126 wrong):

| Another background | Said | Of these the amount is right | Wrong, and no warning of any kind | Of these wrong by more than 1 at.% |
|---|---|---|---|---|
| before: > 5 % and > ±, or > 20 % | 176 (301) | 93 (194) | 11 (19) | 4 (9) |
| > 10 %, > ± and > 1 at.% | 103 (144) | 42 (71) | 28 (51) | 12 (17) |
| area: > 12.5 % with ± | 145 (226) | 66 (120) | 14 (19) | 3 (9) |

The same rule and the present one, in the present program (416 amounts, 95 wrong; in brackets 684 used for the choice of the limits, 113 wrong):

| Another background | Said | Of these the amount is right | Wrong, and no warning of any kind | Of these wrong by more than 1 at.% |
|---|---|---|---|---|
| area: > 12.5 % with ± | 146 (207) | 66 (111) | 13 (16) | 3 (8) |
| in use, at.%: > 9 % with ± | 157 (224) | 74 (127) | 11 (16) | 4 (8) |

`expected()` gives the area that another line lets expect beside the fitted one.

## File
`--save` writes JSON: `"librexps_fit": 1`, then per region the settings (range, background, every parameter with value, limits, fixed or tie), the data and the results.
It opens again as a sample ("Check fits" works on it; peaks of other lines, such as Na KLL or Fe 3p, are part of the background there) and as `--model`.
`"from"` names the line of another region that gives the area of this component (Cu 2p for Cu 3p, Nb 3d for Nb 4p, Na 1s for Na KLL). When the model is used on another sample, this area,
and for Nb 4p the position as well, is taken again from that line in the sample at hand. Without such a peak in that sample the component is left out, and the program says so; the peak of a free area named Na KLL is then counted as O.
`"choice_of_model"`, in a region and in its `alternative`: what the choice between the models tried adds to the uncertainties. `area_covariance` (cps eV)², one row per component in their order,
`area_covariance_noise` (the same without the uncertainty of the shape), `position_variance` and `fwhm_variance` (eV²). `search` has what the search for the model found, for the same remarks: how much larger the area is with a weak tail (fraction), sp2 (1 not excluded, 2 or uneven charging, 3 found), the best fit with symmetric peaks, the signal at the end of the scan ÷ the height of the peak, whether only one peak of the doublet was measured, and the lines of other elements that describe the signal about as well alone. It is added when the model is opened with the same data (`sum_of_cps`) and the same number of components.
An edited line loses it in the window; remove it when you change a model by hand. A file without it opens as before; its ± can then be smaller than in the proposal.
Models saved before `"from"` existed: the line is found by the name of the component. A fitted area more than 2σ from the expected one is said at that number, with "Check first".
`"other_lines_fitted"`: the 3p and Auger lines (Ni and Co LMM, F KLL) of other elements fitted in this region, each with its area ÷ transmission and 1σ. The checks compare 3p lines, and Ni LMM in Mn 2p, with the 2p line and do not
count them again. They warn when the area, with 2σ (at most the area itself), is more than 1.5 times outside the range the 2p line gives (rsf.md; 1.5 is an assumption;
Ni 3p may be up to 3 times the upper value, because a layer on top weakens Ni 2p more, rsf.md):
too small, the rest may still be in this line; too large, some of this line may be counted there. `"photon_energy"`: when the measured file gives it; with Mg Kα the Auger lines lie elsewhere. `"curves"`: background, envelope and components as the checks see them,
for other programs (the Python engine reads them; LibreXPS calculates them again from the values).

## References
[1] Olivero, Longbothum, J. Quant. Spectrosc. Radiat. Transfer 17 (1977) 233. [2] Weideman, SIAM J. Numer. Anal. 31 (1994) 1497.
[3] Doniach, Šunjić, J. Phys. C 3 (1970) 285. [4] Mahan, Phys. Rev. B 11 (1975) 4814.
[5] Shirley, Phys. Rev. B 5 (1972) 4709. [6] Herrera-Gomez et al., Surf. Interface Anal. 46 (2014) 897.
[7] Tougaard, Surf. Interface Anal. 25 (1997) 137. [8] Schwarz, Ann. Stat. 6 (1978) 461.
[9] Lebreton et al., Ecol. Monogr. 62 (1992) 67. [10] Kass, Raftery, J. Am. Stat. Assoc. 90 (1995) 773.
[11] Saini et al., Surf. Interface Anal. 57 (2025) 455. [12] Fuggle, Mårtensson, J. Electron Spectrosc. Relat. Phenom. 21 (1980) 275.
[16] Susi, Pichler, Ayala, Beilstein J. Nanotechnol. 6 (2015) 177, Table 1. [17] Morgan, C 7 (2021) 51, Sec. 3.1. [18] Scofield, UCRL-51326 (1973), table for Z = 41 (https://www.osti.gov/biblio/4545040). [19] X-ray Data Booklet, Lawrence Berkeley National Laboratory, Table 1-1 (https://xdb.lbl.gov/Section1/Table_1-1.pdf). [13] Major et al., J. Vac. Sci. Technol. A 38 (2020) 061203, Sec. IV D. [14] Thermo Fisher Scientific, XPS reference page "Potassium". [15] Scofield, J. Electron Spectrosc. Relat. Phenom. 8 (1976) 129, Table 2. More: Engelhard et al., J. Vac. Sci. Technol. A 38 (2020) 063203 (backgrounds). [20] Nyholm, Mårtensson, Chem. Phys. Lett. 74 (1980) 337 (abstract). [21] Mårtensson, Nyholm, Phys. Rev. B 24 (1981) 7121 (abstract). [22] xraylib, data/atomiclevelswidth.dat (https://github.com/tschoonj/xraylib). [23] Moulder et al., Handbook of X-ray Photoelectron Spectroscopy, Perkin-Elmer (1992), p. 110.

## What the short messages leave out
The messages say what is wrong and what to do. The reasons:
- Na KLL: Na 1s shows how large it can be. The O 1s signal beyond that is O of water or of organic compounds.
- K 2s (378 eV) shows whether the sample has K at all; the K 2p doublet lies in the C 1s scan.
- Copies from uneven charging: the total stays right, for the copy has only moved; the shares of the components do not.
- A peak that is a few percent of a line can also come from the peak shape or the background: it is not used.
- A parameter at its limit has the value of the limit, not one that the data give.
- A line with several peaks for one oxidation state (multiplets), or a component needed only for the shape: a single peak is not the amount of a species.
- A peak under or beside the line of another element: its fitted energy depends on that line and does not identify a compound.
- The ± does not contain an error of values that the user fixed, the choice of background, the sensitivity factors or the energy scale.
- An element without an area, or not measured, makes every other at.% too high, because the sum is always 100 %.
