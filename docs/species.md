# Species reference library

LibreXPS suggests what each fitted component most likely is (column *Likely species*, mode *Species*) from the
binding energies below (`src/core/species.cpp`). All positions are on the C 1s C-C/C-H = 284.8 eV scale: values from
sources referenced to C 1s 285.0 eV are lowered by 0.2 eV, those referenced to 284.6 eV raised by 0.2 eV; sources
referenced to graphite (284.4-284.6 eV) or not stated are taken as they are and widen the range. The range covers the
cited values and their spread, at least ±0.3 eV. For doublets the value is the 2p3/2 or 3d5/2 peak.

*n*: atoms per formula unit whose amount (at.% from area ÷ sensitivity factor) is compared with the other elements'
(the links). "-": position only, for lines shared by many species (O 1s) or compounds of variable composition.
A shared site (PVDF's CH₂) is compared by position only and does not by itself make a compound one to check.

Every value was read from the source named (web pages and papers opened 2026-12-20). A compound whose values could
not be confirmed is left out (e.g. Cu(OH)₂ from Biesinger's tables, NVPF P 2p). Values from old or single sources
(NIST entries from the 1970s-1990s, theses) carry ±0.2-0.3 eV of reference uncertainty on top of the range.

## Sources

- **[T]** Thermo Fisher Scientific, XPS reference pages (periodic table), thermofisher.com/…/learning-center/periodic-table/<group>/<element>.html: lithium, carbon, oxygen, fluorine, aluminium, phosphorus, sodium, copper, iron, nickel, manganese, cobalt, titanium, niobium. Charge reference C 1s 284.8 eV where stated.
- **[B]** M. C. Biesinger, XPS Reference Pages, xpsfitting.com: carbon (C 1s offsets from C-C/C-H at 284.8 eV; carbonates 289.3 ± 0.6 eV; graphite 284.5 eV), copper (Cu metal 932.62 eV), vanadium (Biesinger et al., Appl. Surf. Sci. 257 (2010) 887: V₂O₅ 517.16, VO₂ 515.6 eV, O 1s 530.0 eV).
- **[Bi]** M. C. Biesinger, xpsfitting.com lithium, sodium and aluminium pages (standard samples and NIST compilations).
- **[WT]** K. N. Wood, G. Teeter, ACS Appl. Energy Mater. 1 (2018) 4493, Table I (compilation of reported values), arXiv:1809.06412.
- **[Ge]** L. Gehrlein, PhD thesis, KIT 2022, Table 4 (compiled from Dedryvère et al., J. Electrochem. Soc. 152 (2005) A689 and J. Phys. Chem. B 109 (2005) 15868; C 1s 285.0 eV).
- **[He]** A. M. Herstedt, D. P. Abraham, J. B. Kerr, K. Edström, Electrochim. Acta 49 (2004) 5097 (graphite 284.5 eV).
- **[Sh]** V. Sharova, PhD thesis, KIT 2017 (graphite 284.6 eV).
- **[Ma]** A. N. Mansour et al., J. Electrochem. Soc. 163 (2016) A2911, doi:10.1149/2.0331614jes.
- **NIST**: NIST X-ray Photoelectron Spectroscopy Database (SRD 20), srdata.nist.gov/xps, entries as named in the table.
- Luo et al., Materials 14 (2021) 2826, doi:10.3390/ma14112826 (LiFePO₄). Yi et al., ACS Omega 5 (2020) 9752, doi:10.1021/acsomega.9b04165. Meng et al., Chem. Eng. J. (2025) 167099, doi:10.1016/j.cej.2025.167099.
- Li X. et al., Micromachines 14 (2023) 907, doi:10.3390/mi14050907 (NCM811; C 1s 284.6 eV). Bekzhanov et al., Nanomaterials 12 (2022) 2188, doi:10.3390/nano12132188. Xiao et al., Molecules 29 (2024) 1414, doi:10.3390/molecules29061414.
- Akhtar et al., J. Mater. Chem. A 11 (2023) 25650, doi:10.1039/D3TA04239A (Na₃V₂(PO₄)₂F₃; C 1s 284.8 eV). Guo et al., Front. Chem. 7 (2019) 689, doi:10.3389/fchem.2019.00689. Abraham et al., Int. J. Mol. Sci. 22 (2021) 12045, doi:10.3390/ijms222112045.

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
| lattice O (metal oxide) | O 1s | 529.8 | 529.0-530.6 | - | [T] metal oxides 529-530; NMC811 529.8 (Li 2023), LiCoO2 529.4-529.7 |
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
| LiFePO₄ | Fe 2p (Fe²⁺) | 710.3 | 709.6-710.8 | 1 | Luo et al., Materials 14 (2021) 2826: Fe2+ 709.8, P 2p 133.9, O 1s 531.4; Yi et al., ACS Omega 5 (2020) 9752: Fe 2p 710.4, P 2p 133.91, O 1s 532.15; Meng et al., Chem. Eng. J. (2025) 167099: 710.31 |
|  | P 2p | 133.9 | 133.4-134.4 | 1 |  |
|  | O 1s | 531.7 | 531.2-532.3 | - |  |
| Fe³⁺ (FePO₄) | Fe 2p | 712.1 | 711.5-712.7 | - | Luo 2021: Fe3+ 711.9; Meng 2025: delithiated 712.35 |
| Fe₂O₃ | Fe 2p | 710.8 | 710.5-711.2 | - | [T] Fe2O3 710.8 |
| Ni²⁺ (NMC) | Ni 2p | 854.5 | 854.0-855.0 | - | Li et al., Micromachines 14 (2023) 907 (NCM811, C 1s 284.6): 854.29 |
| Ni³⁺ (NMC) | Ni 2p | 855.7 | 855.3-856.1 | - | Li 2023: 855.46 |
| NiO | Ni 2p | 853.7 | 853.4-854.1 | - | [T] NiO 853.7 |
| Ni(OH)₂ | Ni 2p | 855.6 | 855.2-856.0 | - | [T] Ni(OH)2 855.6 |
| Mn⁴⁺ (NMC) | Mn 2p | 642.5 | 642.0-643.0 | - | Li 2023: 642.3 |
| MnO₂ | Mn 2p | 641.8 | 641.4-642.2 | - | [T] MnO2 641.8 |
| Mn₂O₃ | Mn 2p | 641.4 | 641.0-641.8 | - | [T] Mn2O3 641.4 |
| Co³⁺ (NMC, LiCoO₂) | Co 2p | 779.8 | 779.4-780.2 | - | Li 2023: 779.6; Bekzhanov et al., Nanomaterials 12 (2022) 2188: 779.7; Xiao et al., Molecules 29 (2024) 1414: 779.82 |
| Co₃O₄/CoO | Co 2p | 779.7 | 779.4-780.1 | - | [T] Co3O4 and CoO 779.7 |
| V⁵⁺ (V₂O₅) | V 2p | 517.2 | 516.8-517.5 | - | [B] V2O5 517.16 (O 1s 530.0) |
| V⁴⁺ (VO₂) | V 2p | 515.6 | 515.2-516.0 | - | [B] VO2 515.6 (O 1s 530.0) |
| V³⁺ (V₂O₃) | V 2p | 515.8 | 515.4-516.2 | - | NIST: Horvath et al., Z. Anorg. Allg. Chem. 483 (1981) 181: 515.80 |
| Na₃V₂(PO₄)₂F₃ | V 2p (V³⁺) | 516.6 | 515.6-517.3 | 2 | Akhtar et al., J. Mater. Chem. A 11 (2023) 25650: V3+ 516.98 (C 1s 284.8); Guo et al., Front. Chem. 7 (2019) 689: 515.7 (284.8); Abraham et al., Int. J. Mol. Sci. 22 (2021) 12045: F 1s ~685 |
|  | F 1s | 685.0 | 684.5-685.5 | 3 |  |
| TiO₂ | Ti 2p | 458.5 | 458.2-459.0 | - | [T] TiO2 458.5 |
| Nb₂O₅ | Nb 3d | 207.1 | 206.7-207.6 | - | [T] Nb2O5 207.1 (C 1s 284.8) |
| phosphate (PO₄) | P 2p | 133.3 | 132.7-133.8 | - | [T] metal phosphate ~133 |
| organic F (C-F) | F 1s | 688.5 | 688.0-689.0 | - | [T] organic fluorine 688-689 |
| LiF | F 1s | 685.1 | 684.6-685.6 | 1 | [Bi] F 1s 685.1 (standards), Li 1s 56.2; [T] Li 1s 56.1; [Ge] F 1s 684.9-685.2 |
|  | Li 1s | 56.1 | 55.7-56.5 | 1 |  |
| NaF | F 1s | 684.5 | 684.0-685.0 | 1 | NIST: Nefedov et al., J. Electron Spectrosc. 10 (1977) 121: F 1s 684.5, Na 1s 1071.3; [Bi] Na 1s 1071.5 |
|  | Na 1s | 1071.4 | 1070.9-1071.9 | 1 |  |
| AlF₃ | Al 2p | 77.0 | 76.4-77.5 | 1 | NIST: Hess et al., J. Catal. 148 (1994) 270: Al 2p 76.9/77.1, F 1s 687.5/687.8 |
|  | F 1s | 687.6 | 687.1-688.1 | 3 |  |
| Na₂CO₃ | Na 1s | 1071.6 | 1071.2-1072.1 | 2 | NIST: Hammond et al., Corros. Sci. 21 (1981) 239: Na 1s 1071.7, C 1s 289.4, O 1s 531.5; Wagner et al., Anal. Chem. 52 (1980) 1445: O 1s 531.8; [Bi] Na 1s 1071.6 |
|  | C 1s | 289.4 | 289.0-289.9 | 1 |  |
|  | O 1s | 531.6 | 531.2-532.1 | - |  |
| ROCO₂Li (alkyl carbonate) | Li 1s | 55.3 | 54.9-55.8 | 1 | [Ge] after Dedryvère et al., J. Phys. Chem. B 109 (2005) 15868: C 1s 290.1, O 1s 532.5, Li 1s 55.5 (C 1s 285.0) |
|  | C 1s | 289.9 | 289.5-290.5 | 1 |  |
|  | O 1s | 532.3 | 531.9-532.8 | - |  |
| LiPF₆ | F 1s | 687.0 | 686.5-687.5 | 6 | [Ge] F 1s 687.2, P 2p 137.2-137.5 (285.0); [He] P 2p3/2 ~137.1; [Sh] F 1s 686.8, P 2p 137 |
|  | P 2p | 137.1 | 136.6-137.6 | 1 |  |
| LixPOyFz | F 1s | 687.3 | 686.8-687.9 | - | [Ge] F 1s 688, P 2p 134.5 (285.0); [He] P 2p3/2 ~134.6; [Sh] P 2p 134.2; [Ma] F 1s 686.5-686.8 (284.4) |
|  | P 2p | 134.3 | 133.9-134.9 | - |  |
| Li₃PO₄ | Li 1s | 55.4 | 55.0-55.8 | 3 | [Bi] P 2p3/2 133.3, O 1s 531.3, Li 1s 55.4 (standards) |
|  | P 2p | 133.3 | 132.9-133.7 | 1 |  |
|  | O 1s | 531.3 | 530.9-531.7 | - |  |
| PVDF | C 1s (CH₂) | 286.0 | 285.7-286.4 | 1 | NIST: Clark, Brennan, J. Electron Spectrosc. 47 (1988) 93: CH2 286.1, CF2 290.6; [Ma] 286, 290.6, F 1s 687.6-687.8 (285.0); [He] F 1s 687.8 |
|  | C 1s (CF₂) | 290.5 | 290.1-291.0 | 1 |  |
|  | F 1s | 687.7 | 687.2-688.1 | 2 |  |

## Known overlaps

Binding energy alone cannot separate: Cu metal and Cu₂O (use Cu LMM); LiF and NaF; Li₂CO₃, ROCO₂Li and Li₃PO₄ in
Li 1s; AlF₃, PVDF and LixPOyFz in F 1s; V³⁺ and V⁴⁺; Co³⁺ in NMC and Co₃O₄. Li 1s also lies on Fe 3p (LiFePO₄), and
Mn 2p on Ni LMM with Al Kα (NMC; docs/rsf.md).
The program lists all candidates within 0.35 eV of the nearest and checks each compound's other elements.
