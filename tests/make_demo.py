"""Writes synthetic demo samples (no measured data) for screenshots: python3 tests/make_demo.py FOLDER
An alumina powder with sodium carbonate and adventitious carbon, and potassium hydrogen phthalate (KHP)."""
import os
import sys

sys.path.insert(0, os.path.dirname(__file__))
from test_librexps import spectrum, write_xlsx, write_summary  # noqa: E402

out = sys.argv[1]
os.makedirs(out, exist_ok=True)
c1s = {"C 1s C-C": (284.8, 1.2, 6000), "C 1s C-O": (286.4, 1.2, 1500), "C 1s CO3": (289.4, 1.2, 2000)}
o1s_true = {"O 1s Al2O3": (531.1, 1.5, 9000), "O 1s H2O": (533.4, 1.6, 2600)}
o1s_fit = {"O 1s Al2O3": (531.1, 1.5, 9000)}   # one component left out
al2p = {"Al 2p Al2O3": (74.7, 1.5, 1500)}
na1s = {"Na 1s Na2CO3": (1071.6, 1.5, 2 * 2000 * 1.2 / 1.5 * 1.685 / 0.278)}   # at.% Na = 2 C of the carbonate (factors: Na 1s 1.685, C 1s 0.278)
regions = {"C 1s": spectrum(280, 294, c1s, scale=4),
           "O 1s": spectrum(525, 539, o1s_true, o1s_fit, seed=2, scale=4),
           "Al 2p": spectrum(68, 82, al2p, seed=3, scale=4),
           "Na 1s": spectrum(1064, 1079, na1s, seed=4, scale=4)}
write_xlsx(os.path.join(out, "Demo_alumina.xlsx"), regions)
write_summary(os.path.join(out, "summary.xlsx"), {"Demo alumina": {"lines": [
    ("C 1s", 284.8, 25.0, "C-C,H"), (None, 286.4, 6.0, "C-O"), (None, 289.4, 8.0, "CO3"),
    ("O 1s", 531.1, 24.0, "Al2O3"), ("Al 2p", 74.7, 20.0, "Al2O3"), ("Na 1s", 1071.6, 17.0, "Na2CO3")], "shift": None}})
# KHP: C 1s and K 2p in one region, 8 C for one K; factors C 1s 0.278, K 2p 1.466
k = 8000 * 1.2 * (4 / 3) / 8 * 1.466 / 0.278 / 1.3   # height of the whole K 2p, 1.3 eV wide
khp = {"C 1s C-C": (284.8, 1.2, 8000), "C 1s O-C=O": (288.6, 1.2, 8000 / 3),
       "K 2p3/2": (292.9, 1.3, k * 2 / 3), "K 2p1/2": (295.7, 1.3, k / 3)}
khpo = {"O 1s O-C=O": (531.6, 1.5, 6000), "O 1s C-OH": (533.2, 1.5, 6000)}
write_xlsx(os.path.join(out, "KHP.xlsx"), {"C 1s": spectrum(278, 301, khp, seed=5, scale=4), "O 1s": spectrum(525, 540, khpo, seed=6, scale=4)})
