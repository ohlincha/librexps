# The uncertainty of an at.%

"12.3 ± 0.9": one standard deviation (1σ). Amount x = area ÷ factor, at.% = 100 x ÷ Σx. Code: `src/core/sigma.cpp`.

| Part | Estimate | Kind |
|---|---|---|
| Counting noise | our fit: its covariance (overlapping peaks included); a fit from elsewhere: noise of the points and of the ends of the background, with as many points as were averaged there (compared with the data; 3 when that does not show) | statistical |
| Background | our fit: every background tried, weighted by exp(−ΔBIC/2); elsewhere: the difference to another type (straight line, or a Shirley step for a straight line) ÷ √3, because the truth is taken as equally likely anywhere between; what the peaks still have at its ends; 2 % of the area (assumption) | systematic |
| Peak shape, misfit | our fit: `docs/fitting.md`, at least 1 %; elsewhere: the residual under the line, less its noise | systematic |
| Sensitivity factor | 10 % each, independent [1]; an element with two lines: half of their disagreement when that is more | systematic |
| Transmission, escape depth | 5 % per factor of 2 in kinetic energy, common to all lines (assumption; compare [2]) | systematic |
| Range for an overlapped line | 2σ reach the far end of the range | systematic |

Lines of two elements in one scan: each has its own error and both have a covariance. In a fit from elsewhere it follows from a linear least-squares fit in which each
line may change its area, position and width. The area of Cu 3p taken from Cu 2p is not correlated with Cu 2p here.
The signed difference between two backgrounds is used on purpose: what they differ on one side of a peak and regain on the other does not change its area.

Because the at.% add to 100, δat_i = at_i (e_i − Σ x_k e_k) with e the relative error of each amount. A main element has a small error, a trace a large
relative one, and the errors are correlated: the JSON has both covariance matrices (`uncertainty`), each row adding to 0. This is linear, so it is rough above about 30 %.
One line alone is 100 at.% and gets no ±. Without a spectrum, noise and background are unknown; the text says so.

**Not in it:** a contamination layer, uneven samples, charging, elements not measured.
The Fit page has another one, "± fit": noise and fit only, without background and factors. The one here is "± total".

## What the literature says
- Measured and calculated sensitivity factors scatter by about 10 %; without reference materials this is the best accuracy to expect of routine work, although changes below 1 at.% can be seen [1]. An earlier comparison: 11 % [3].
- Better than 5 % needs pure reference materials of the phases themselves [1].
- Instruments whose intensity scale was calibrated with a polymer instead of gold: the two calibrations differ by 3 % and, over the energy range, by ±6.5 %, average of an interlaboratory study [2].
- Wrong backgrounds and layers on the surface can cost 25-100 % of an area [1]; that is not in ±.

[1] Shard, J. Vac. Sci. Technol. A 38 (2020) 041201. [2] Interlaboratory study of the Versailles Project on intensity calibration with polyethylene, J. Vac. Sci. Technol. A 38 (2020), doi 10.1116/6.0000577 (accepted manuscript).
[3] Seah, Gilmore, Spencer, abstract AS-MoA3, AVS symposium 2001.

## Study
Synthetic samples of 3-7 elements, Poisson noise, Shirley and sloped backgrounds, Gaussian peaks, one or two per line; in a third of the samples K 2p under C 1s, or Cu 3p under Al 2p with Cu 2p
measured. The factors are off by the errors assumed above, so the study tests the propagation and the area errors, not those assumptions. Share of true values within 1σ and 2σ (wanted: 68 and 95 %),
samples not used while the method was made:

| Areas | Class | Values | 1σ | 2σ |
|---|---|---|---|---|
| above a drawn background, 402 samples | all | 1984 | 68 % | 96 % |
| | strong / weak signal | 1139 / 845 | 64 / 74 % | 95 / 97 % |
| | below 3 / 3-20 / above 20 at.% | 292 / 902 / 790 | 71 / 69 / 67 % | 96 / 96 / 95 % |
| | one / two peaks per line | 970 / 1014 | 69 / 68 % | 96 / 95 % |
| | overlapping lines of two elements | 269 | 64 % | 92 % |
| our own fit, 281 samples | all | 1138 | 79 % | 98 % |
| | signal below 20 / 20-60 / 60-200 / above 200 times the noise | 263 / 382 / 368 / 125 | 79 / 83 / 78 / 74 % | 97 / 98 / 98 / 99 % |
| | below 3 / 3-20 / above 20 at.% | 80 / 526 / 532 | 74 / 82 / 77 % | 94 / 98 / 98 % |

With Gaussian peaks our own fit is a little wide (79 / 98 %), because of the allowance for unknown widths and shapes. With other shapes (Lorentzian share of 0-60 %, half of the Al 2p lines with the tail of a metal;
284 new samples, 1110 values) the at.% are right in 74 / 95 %, the areas in 65 / 92 %; with the noise alone the areas would be in 49 / 74 %. The allowance is needed and stays. Repeat: `SHAPES=1 librexps-sigmatest study 34 61000 fit`.

**Lines not found.** 209 in these 281 samples, 199 of them below 15 times the noise of the counts under them. Below about 15 times the noise the area is under three times its own error once position, width and slope of the background are free. The others: Al 2p under Cu 3p, whose
expected area is known to a third only; K 2p taken for carbon; a line cut by the end of the scan.

Repeat: `librexps-sigmatest study 134 21000`, `study 34 31000 fit`; `each` at the end: every line.

## What can be reported

One rule for the headline, the table, the reports and the JSON (`decideAmounts`):

- 1σ up to a fifth of the at.%: the at.% with its ±.
- Above a fifth, from the line itself: a range of 2σ. An amount n that may be wrong by the fraction q is n(1 ± q) in the sum, so a range stays between 0 and 100 at.%.
- The same, 2σ reaches 0 and counting noise is the larger part: a limit.
- Above a fifth, only because another element in the sum is uncertain: the ratio among the certain elements, scaled to 100 without the uncertain ones.
- An overlap whose share is known: the corrected range. A problem that no range covers: "Check first" or not at all.

A line of another element that is fitted in the scan (Cu 3p under Al 2p) is no background: its area is free in the calculation of ±, and the comparison with another type of background leaves it out.
