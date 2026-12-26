# Species reference library

LibreXPS suggests what each fitted component most likely is (column *Likely species*, mode *Species*) from the
binding energies below (`src/core/species.cpp`). All positions are on the C 1s C-C/C-H = 284.8 eV scale: values from
sources referenced to C 1s 285.0 eV are lowered by 0.2 eV, those referenced to 284.6 eV raised by 0.2 eV; sources
referenced to graphite (284.4-284.6 eV) or not stated are taken as they are and widen the range. The range covers the
cited values and their spread, at least ±0.3 eV. For doublets the value is the 2p3/2 or 3d5/2 peak.

*n*: atoms per formula unit whose amount (at.% from area ÷ sensitivity factor) is compared with the other elements'
(the links). "-": position only, for lines shared by many species (O 1s) or compounds of variable composition.
A shared site is compared by position only and does not by itself make a compound one to check.

Every value was read from the source named (web pages and papers opened 2026-12-20). A compound whose values could
not be confirmed is left out (e.g. Cu(OH)₂ from Biesinger's tables). Values from old or single sources
(NIST entries from the 1970s-1990s, theses) carry ±0.2-0.3 eV of reference uncertainty on top of the range.

## Sources

- **[T]** Thermo Fisher Scientific, XPS reference pages (periodic table), thermofisher.com/…/learning-center/periodic-table/<group>/<element>.html: lithium, carbon, oxygen, fluorine, aluminium, phosphorus, sodium, copper, iron, nickel, manganese, cobalt, titanium, niobium. Charge reference C 1s 284.8 eV where stated.
- **[B]** M. C. Biesinger, XPS Reference Pages, xpsfitting.com: carbon (C 1s offsets from C-C/C-H at 284.8 eV; carbonates 289.3 ± 0.6 eV; graphite 284.5 eV), copper (Cu metal 932.62 eV), vanadium (Biesinger et al., Appl. Surf. Sci. 257 (2010) 887: V₂O₅ 517.16, VO₂ 515.6 eV, O 1s 530.0 eV).
- **[Bi]** M. C. Biesinger, xpsfitting.com lithium, sodium and aluminium pages (standard samples and NIST compilations).
- **[WT]** K. N. Wood, G. Teeter, ACS Appl. Energy Mater. 1 (2018) 4493, Table I (compilation of reported values), arXiv:1809.06412.
- **NIST**: NIST X-ray Photoelectron Spectroscopy Database (SRD 20), srdata.nist.gov/xps, entries as named in the table.

## Library

| Species | Line | BE (eV) | Range (eV) | n | Source |
|---|---|---|---|---|---|
| C-C/C-H | C 1s | 284.8 | 284.5-285.1 | - | [T] C; [B] adventitious C |
| graphite (sp²) | C 1s | 284.5 | 284.0-284.7 | - | [B] graphite 284.5 (NIST average 284.46); [T] sp2 ~284.1-284.5 |
| C-O | C 1s | 286.3 | 285.8-286.7 | - | [B] C-O 1.5 eV above C-C; [T] C-O ~286, O 1s organic C-O ~533 |
|  | O 1s | 533.0 | 532.5-533.5 | - |  |
| C=O | C 1s | 287.8 | 287.4-288.2 | - | [B] C=O ~3 eV above C-C; [T] O 1s organic C=O 531.5-532 |
|  | O 1s | 531.8 | 531.3-532.2 | - |  |
| O-C=O | C 1s | 288.8 | 288.4-289.2 | - | [B] O-C=O 3.8-4.3 eV above C-C; [T] ~288.5 |
| carbonate (CO₃) | C 1s | 289.3 | 288.7-289.9 | - | [B] carbonates 289.3 ± 0.6; [T] O 1s metal carbonates 531.5-532 |
|  | O 1s | 531.8 | 531.3-532.2 | - |  |
| lattice O (metal oxide) | O 1s | 529.8 | 529.0-530.6 | - | [T] metal oxides 529-530 |
| Li₂CO₃ | Li 1s | 55.3 | 54.9-55.8 | 2 | [WT] Li 1s 55.1-55.5, C 1s 289.5-290.1, O 1s 531.5-532.0; [T] Li 1s 55.4 |
|  | C 1s | 289.9 | 289.4-290.4 | 1 |  |
|  | O 1s | 531.8 | 531.3-532.2 | - |  |
| Li₂O | Li 1s | 53.9 | 53.4-54.3 | 2 | [WT] O 1s 528.3-528.8, Li 1s 53.6-54.1 |
|  | O 1s | 528.6 | 528.1-529.0 | - |  |
| LiOH | Li 1s | 54.9 | 54.4-55.4 | 1 | [WT] O 1s 531.1-532.1, Li 1s 54.5-55.3 |
|  | O 1s | 531.5 | 531.0-532.2 | - |  |
| Al metal | Al 2p | 72.6 | 72.0-73.0 | - | [T] 72.6; [Bi] 72.7 ± 0.3; NIST: Yan et al., Appl. Surf. Sci. 37 (1989) 395: 72.3 |
| Al₂O₃ | Al 2p | 74.7 | 74.1-75.3 | 2 | [T] Al 2p 74.6, O 1s 531.1; NIST: Yan et al. 1989: 74.8 |
|  | O 1s | 531.1 | 530.6-531.6 | - |  |
| Cu or Cu₂O | Cu 2p | 932.6 | 932.2-933.2 | - | [B] Cu metal 932.62; [T] Cu and Cu2O 933 (not told apart by Cu 2p: use Cu LMM) |
| CuO | Cu 2p | 933.6 | 933.2-934.0 | - | [T] Cu(II) oxide ~933.5 |
| Cu²⁺ carbonate-hydroxide | Cu 2p | 934.7 | 934.3-935.2 | - | [T] Cu(II) carbonate dihydroxide 934.7 |
| Fe₂O₃ | Fe 2p | 710.8 | 710.5-711.2 | - | [T] Fe2O3 710.8 |
| NiO | Ni 2p | 853.7 | 853.4-854.1 | - | [T] NiO 853.7 |
| Ni(OH)₂ | Ni 2p | 855.6 | 855.2-856.0 | - | [T] Ni(OH)2 855.6 |
| MnO₂ | Mn 2p | 641.8 | 641.4-642.2 | - | [T] MnO2 641.8 |
| Mn₂O₃ | Mn 2p | 641.4 | 641.0-641.8 | - | [T] Mn2O3 641.4 |
| Co₃O₄/CoO | Co 2p | 779.7 | 779.4-780.1 | - | [T] Co3O4 and CoO 779.7 |
| V⁵⁺ (V₂O₅) | V 2p | 517.2 | 516.8-517.5 | - | [B] V2O5 517.16 (O 1s 530.0) |
| V⁴⁺ (VO₂) | V 2p | 515.6 | 515.2-516.0 | - | [B] VO2 515.6 (O 1s 530.0) |
| V³⁺ (V₂O₃) | V 2p | 515.8 | 515.4-516.2 | - | NIST: Horvath et al., Z. Anorg. Allg. Chem. 483 (1981) 181: 515.80 |
| TiO₂ | Ti 2p | 458.5 | 458.2-459.0 | - | [T] TiO2 458.5 |
| Nb₂O₅ | Nb 3d | 207.1 | 206.7-207.6 | - | [T] Nb2O5 207.1 (C 1s 284.8) |
| phosphate (PO₄) | P 2p | 133.3 | 132.7-133.8 | - | [T] metal phosphate ~133 |
| organic F (C-F) | F 1s | 688.5 | 688.0-689.0 | - | [T] organic fluorine 688-689 |
| LiF | F 1s | 685.1 | 684.6-685.6 | 1 | [Bi] F 1s 685.1 (standards), Li 1s 56.2; [T] Li 1s 56.1 |
|  | Li 1s | 56.1 | 55.7-56.5 | 1 |  |
| NaF | F 1s | 684.5 | 684.0-685.0 | 1 | NIST: Nefedov et al., J. Electron Spectrosc. 10 (1977) 121: F 1s 684.5, Na 1s 1071.3; [Bi] Na 1s 1071.5 |
|  | Na 1s | 1071.4 | 1070.9-1071.9 | 1 |  |
| AlF₃ | Al 2p | 77.0 | 76.4-77.5 | 1 | NIST: Hess et al., J. Catal. 148 (1994) 270: Al 2p 76.9/77.1, F 1s 687.5/687.8 |
|  | F 1s | 687.6 | 687.1-688.1 | 3 |  |
| Na₂CO₃ | Na 1s | 1071.6 | 1071.2-1072.1 | 2 | NIST: Hammond et al., Corros. Sci. 21 (1981) 239: Na 1s 1071.7, C 1s 289.4, O 1s 531.5; Wagner et al., Anal. Chem. 52 (1980) 1445: O 1s 531.8; [Bi] Na 1s 1071.6 |
|  | C 1s | 289.4 | 289.0-289.9 | 1 |  |
|  | O 1s | 531.6 | 531.2-532.1 | - |  |
| Li₃PO₄ | Li 1s | 55.4 | 55.0-55.8 | 3 | [Bi] P 2p3/2 133.3, O 1s 531.3, Li 1s 55.4 (standards) |
|  | P 2p | 133.3 | 132.9-133.7 | 1 |  |
|  | O 1s | 531.3 | 530.9-531.7 | - |  |

## Known overlaps

Binding energy alone cannot separate: Cu metal and Cu₂O (use Cu LMM); LiF and NaF; Li₂CO₃ and Li₃PO₄ in Li 1s; AlF₃ and
organic F in F 1s; V³⁺ and V⁴⁺. Li 1s also lies on Fe 3p, and Mn 2p on Ni LMM with Al Kα (docs/rsf.md).
The program lists all candidates within 0.35 eV of the nearest and checks each compound's other elements.

## Your own species

Settings ▸ Add species file… adds the entries of a JSON file to the library and remembers the file; `librexps-cli
--species-file FILE` does the same for one run. A file with an error is refused, with the line of the error.

    {"species": [
      {"name": "My standard", "source": "own measurement",
       "sites": [{"line": "F 1s", "be": 690.0, "lo": 689.5, "hi": 690.5, "n": 2},
                 {"line": "C 1s", "label": "CF₂", "be": 293.0, "lo": 292.5, "hi": 293.5, "n": 1}]}
    ]}

The numbers only show the format: enter those of your own standard, on the scale C-C/C-H = 284.8 eV. `n` is as in the table; without it only the position is compared. Optional fields:

- `after`: the entry it follows in the list; the order decides between equally near energies.
- `starts` (of a site): false when a peak there does not by itself make the compound one to check.
- `not_checked`: elements of the formula without a line in the entry.
- `confirm`: `{"line": "F 1s", "in": "C 1s", "site": "CF₂"}`: a peak in F 1s must show this CF₂ in C 1s. The first entry with it is used.
- `label`: `{"name": "CaF2", "pattern": "CaF2", "needs": {"Ca": 1, "F": 2}}`: a compound named in a table and the atoms it needs (0: any amount).
- `same_as`: words that mean the same in labels.
