# LibreXPS window: layout plan (draft, 2026-12-19)

Analysis only: no instrument control. Title bar and first window say so: "LibreXPS · XPS fit checker (analysis
only)". About: "C. André Ohlin, Umeå University", the same in every program. C++/Qt6 like the other Libre* programs;
the Python engine is ported to C++ or run as-is behind it (to decide).
Follows ../../knowledge/design/gui-guidelines.md; fits 1536×864 without scrolling.

## Right (permanent), top to bottom
- Sample name (from the files; editable).
- **Open files…** (big button), then **Clear** | **Check again**. These keep their place in every mode.
- Sensitivity factors: Published (Kratos) / From file… / Estimated from these files.
- Charge reference: As in the files / C 1s at [284.8 eV].
- Summary: verdict (Usable / Usable, with care / Not reportable) and the 3 most important findings.

## Left (collapsible): modes
1. **Check fits**: one sample, region by region.
2. **Compare samples**: rigid shifts, label rows, charge corrections across files.
3. **Quantify**: at.% from areas ÷ RSF next to the table's at.%; stoichiometry of named species.
4. **Estimate RSFs**: from fit files + their tables; mean ± spread per line; Save table…
Each mode's own settings sit under its name (e.g. tolerance for "table vs areas", ladder spacing range).

## Centre
- Region tabs (Survey, C 1s, O 1s, …), each with a ⚠/✕ mark when it has a finding.
- Plot: data (points), background, components, envelope, residual strip under it (±2σ band from the counting
  noise); unfitted stretches shaded; flagged components outlined. Zoom like LibreEchem's plots.
- Under the plot: component table (name, BE, FWHM, area, at.%, table label) and the findings for this region,
  each with "What to do".

## Files
- Opens the facility's .xlsx exports, Kratos text exports (one region per file, grouped by sample), summary
  tables (.xlsx); more formats (VAMAS .vms) when data come in that form. Drag and drop.
- File ▸ Save report… (PDF/text) and Copy result, as in LibreEchem/LibreCycler.

## Empty state
Centre: "Open fit files (xlsx or text exports) and, if you have it, the summary table." Buttons that need
data are disabled.
