"""Writes a synthetic demo sample (no measured data) for screenshots: python3 tests/make_demo.py FOLDER"""
import os
import sys

sys.path.insert(0, os.path.dirname(__file__))
from test_librexps import spectrum, write_xlsx, write_summary  # noqa: E402

out = sys.argv[1]
os.makedirs(out, exist_ok=True)
c1s = {"C 1s C-C": (284.8, 1.1, 9000), "C 1s C-O": (286.4, 1.2, 2500), "C 1s O-C=O": (288.8, 1.2, 1200)}
o1s_true = {"O 1s M-O": (529.8, 1.1, 7000), "O 1s C-O": (531.6, 1.4, 5000), "O 1s H2O": (533.4, 1.5, 1800)}
o1s_fit = {"O 1s M-O": (529.8, 1.1, 7000), "O 1s C-O": (531.6, 1.4, 5000)}   # one component left out
f1s = {"F 1s LiF": (685.0, 1.6, 6000), "F 1s C-F": (687.8, 1.7, 2600)}
li1s = {"Li 1s LiF": (55.9, 1.6, 0.022 * 6000)}   # at.% Li = F of LiF (factors: Li 1s 0.022, F 1s 1.000)
regions = {"C 1s": spectrum(280, 294, c1s, scale=4),
           "O 1s": spectrum(525, 539, o1s_true, o1s_fit, seed=2, scale=4),
           "F 1s": spectrum(680, 694, f1s, seed=3, scale=4),
           "Li 1s": spectrum(50, 62, li1s, seed=4, scale=4)}
write_xlsx(os.path.join(out, "Demo_cathode.xlsx"), regions)
write_summary(os.path.join(out, "summary.xlsx"), {"Demo cathode": {"lines": [
    ("C 1s", 284.8, 40.0, "C-C,H"), (None, 286.4, 12.0, "C-O"), (None, 288.8, 6.0, "O-C=O"),
    ("O 1s", 529.8, 10.0, "M-O"), (None, 531.6, 9.0, "C-O"),
    ("F 1s", 685.0, 15.0, "LiF"), (None, 687.8, 8.0, "C-F"), ("Li 1s", 55.9, 15.0, "LiF")], "shift": None}})
