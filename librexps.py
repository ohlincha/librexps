#!/usr/bin/env python3
"""LibreXPS (formerly XPSChecker): checks XPS peak fits. Reads the instrument's .xlsx fit exports (one sheet per
region: Binding energy, Spectrum, Background, one column per component, Envelope; components include the
background), its text exports (one region per file) and the analyst's summary table. It flags problems; it never
removes or renames a species.

    python3 librexps.py [SUMMARY.xlsx] FIT.xlsx [FIT2.xlsx ...] [TEXT_EXPORTS ...]
        one report per sample, then checks across files
"""
import json
import math
import os
import re
import statistics
import sys
from itertools import combinations

import openpyxl

# spin-orbit splitting (eV) and area ratio of doublets in regions fitted as pairs; checked against the Thermo
# Fisher XPS reference pages (W 2.17, Bi 5.3, Cd >=6.8, K 2.8 (chloride), V 7.4 (V2O5; 7.6 metal), Nb 2.78, P 0.87, Si 0.63,
# S 1.16)
DOUBLETS = {"P 2p": (0.87, 0.5), "Al 2p": (0.44, 0.5), "Si 2p": (0.63, 0.5), "S 2p": (1.16, 0.5),
            "Cu 2p": (19.8, 0.5), "Fe 2p": (13.1, 0.5), "Ni 2p": (17.3, 0.5), "Co 2p": (15.0, 0.5),
            "Mn 2p": (11.8, 0.5), "V 2p": (7.4, 0.5), "Ti 2p": (5.7, 0.5), "Nb 3d": (2.78, 0.667),
            "W 4f": (2.17, 0.75), "Bi 4f": (5.3, 0.75), "Cd 3d": (6.8, 0.667), "K 2p": (2.8, 0.5),
            "Cl 2p": (1.6, 0.5), "Ca 2p": (3.5, 0.5), "Zn 2p": (23.0, 0.5), "Br 3d": (1.04, 0.667), "I 3d": (11.5, 0.667),
            "Zr 3d": (2.4, 0.667), "Mo 3d": (3.15, 0.667)}
# V 2p 1/2 is much broader than 2p 3/2 (Coster-Kronig): its area ratio is not 1:2 unless fitted with O 1s
LOOSE_RATIO = {"V 2p"}
# lines that fall in another region's window (element that causes it, region it lands in, what to do)
OVERLAPS = [("Fe", "Li 1s", "Fe 3p (~53-56 eV) lies under Li 1s: fit Fe 3p with its area fixed from Fe 2p"),
            ("Mn", "Li 1s", "Mn 3p (~48-50 eV) lies near Li 1s"),
            ("Co", "Li 1s", "Co 3p (~60-61 eV) lies near Li 1s"),
            ("Ni", "Li 1s", "Ni 3p (~67-68 eV) lies near Li 1s"),
            ("F", "Ni 2p", "F KLL (Al Kα, ~830-870 eV BE) lies on Ni 2p"),
            ("Cu", "Al 2p", "Cu 3p (~75-77 eV) lies under Al 2p: fit Cu 3p with its area fixed from Cu 2p"),
            ("Ni", "Mn 2p", "Ni LMM (Al Kα, ~634-650 eV BE) lies under Mn 2p"),
            ("Ni", "Al 2p", "Ni 3p (~67-71 eV) lies near Al 2p"),
            ("Ni", "Fe 2p", "Ni LMM (Al Kα, ~703-722 eV BE) lies under Fe 2p"),
            ("Co", "Fe 2p", "Co LMM (Al Kα, ~713 eV BE) lies under Fe 2p")]
# 2+ states that need shake-up satellites when claimed
SATELLITE_REGIONS = {"Cu 2p": (940.0, 946.0), "Ni 2p": (860.0, 866.0), "Co 2p": (785.0, 790.0)}


class Region:
    def __init__(self, name, be, spec, bg, comps, env):
        self.name, self.be, self.spec, self.bg, self.comps, self.env = name, be, spec, bg, comps, env
        self.fitted = [i for i in range(len(be)) if spec[i] is not None and bg[i] is not None and env[i] is not None]
        self.step = abs(be[1] - be[0]) if len(be) > 1 else 0.1
        self.correction = None   # charge correction (eV) found in a text export
        self.align = None   # why a text export's fit could not be lined up with its data
        self.raw = None   # text exports: (measured BE, component and envelope columns as in the file), see place()
        self.fine = None   # (correction with the part below one step, its uncertainty), eV
        self.guess = False   # placed with the other regions' correction
        self.between = False   # the fit was moved by a part of a step
        self.from_text, self.path = False, None
        self.others = {}   # our own fit only: 3p and Auger lines of other elements fitted here: line -> (area ÷ transmission, 1 sigma); in bg, not in comps
        self.doubt = False   # these describe the signal without this region's own line about as well
        self.photon = None   # kinetic + binding energy (eV): which X-rays were used; None: the file does not say
        self.trans = None   # analyser transmission per point (text exports), for quantification
        self.exposure = None   # s per point (dwell × sweeps) when the file gives it; else cps is taken as counts
                               # and the noise is only an estimate
        self.has_fit = any(env[i] is not None and bg[i] is not None and env[i] != bg[i] for i in range(len(be)))

    def sigma(self, i):
        """counting noise of point i in cps"""
        k = self.exposure if self.exposure and self.exposure == self.exposure else 1.0
        return (max(self.spec[i], 1 / k) / k) ** 0.5

    def fit_above(self):
        """where the fit lies above the data: farther than the noise explains (as reduced chi2, over 4)? No missing signal explains that"""
        v = [((self.env[i] - self.spec[i]) / self.sigma(i)) ** 2 for i in self.fitted if self.env[i] > self.spec[i]]
        return len(v) >= 5 and sum(v) / len(v) > 4

    def lumps(self):
        """stretches where the data stay above the fit (or the background where there is no fit) beyond the
        counting noise, after smoothing over about 0.5 eV: (BE of the top, area, significance in sigma)"""
        idx = self.fitted
        res = [self.spec[i] - self.env[i] for i in idx]
        sig = [self.sigma(i) for i in idx]
        m = max(1, int(0.25 / self.step + 0.5)) if self.step else 1
        sm = [sum(res[max(0, j - m):j + m + 1]) / len(res[max(0, j - m):j + m + 1]) for j in range(len(res))]
        out, j = [], 0
        while j < len(res):
            if sm[j] > 2 * sig[j] / (2 * m + 1) ** 0.5:
                k = j
                while k < len(res) and sm[k] > 0:
                    k += 1
                while j > 0 and sm[j - 1] > 0:
                    j -= 1
                area = sum(res[j:k])
                z = area / sum(v * v for v in sig[j:k]) ** 0.5
                top = max(range(j, k), key=lambda q: sm[q])
                if z > 5:
                    out.append((self.be[idx[top]], area * self.step, z))
                j = k
            j += 1
        return out

    def component(self, name):
        """centre (BE at the maximum above background), area above background, FWHM"""
        y = [(self.be[i], self.comps[name][i] - self.bg[i]) for i in self.fitted if self.comps[name][i] is not None]
        if not y:
            return None
        top = max(y, key=lambda p: p[1])
        if not top[1] > 0:   # nothing above the background: no position or width to speak of
            return None
        half = [b for b, v in y if v >= top[1] / 2]
        area = sum(v for _, v in y) * self.step
        if self.between:   # position, height and width from the column itself, where the fit was calculated
            col = [(b, v) for b, v in zip(self.raw[0], self.raw[1][name]) if v is not None]
            peak = max(col, key=lambda p: p[1])
            if abs(peak[0] - top[0]) <= 1.01 * self.step:
                top, half = peak, [b for b, v in col if v >= peak[1] / 2]
        t = self.trans or [1.0] * len(self.be)   # area divided by the analyser transmission where the file gives it
        area_t = sum((self.comps[name][i] - self.bg[i]) / (t[i] or 1.0) for i in self.fitted
                     if self.comps[name][i] is not None) * self.step
        return {"name": name, "centre": top[0], "height": top[1], "area": area, "area_t": area_t,
                "fwhm": (max(half) - min(half)) if half else 0.0}


def finite(v):
    """a finite float, or None"""
    try:
        v = float(v)
    except (TypeError, ValueError):
        return None
    return v if v == v and abs(v) != float("inf") else None


def align(net, env, kmax=60, hint=None):
    """whole-step offset k with env[i + k] ≈ net[i]: mean squared misfit over each offset's full overlap (at least
    half the scan). None when there is no clear minimum: a flat or featureless envelope, a best offset hardly better
    than a typical one, or a second distinct minimum nearly as good"""
    n = len(net)
    kmax = min(kmax, n // 2)
    if kmax < 1 or not any(env):
        return None
    cost = {}
    for k in range(-kmax, kmax + 1):
        idx = range(max(0, -k), min(n, n - k))
        cost[k] = sum((net[i] - env[i + k]) ** 2 for i in idx) / len(idx)
    ks = sorted(cost)
    best = min(ks, key=cost.get)
    med = sorted(cost.values())[len(cost) // 2]
    depth = med - cost[best]
    if hint is not None and hint in cost and cost[hint] - cost[best] <= 0.5 * max(depth, 0.0):
        return hint   # the sample's other regions give this offset and the data do not contradict it
    if med <= 0 or depth < 0.3 * med or abs(best) == kmax:
        return None
    minima = [k for j, k in enumerate(ks) if k != best and abs(k - best) > 1
              and cost[k] <= cost[ks[max(0, j - 1)]] and cost[k] <= cost[ks[min(len(ks) - 1, j + 1)]]]
    if any(cost[k] - cost[best] < 0.2 * depth for k in minima):
        return None
    return best


def between(v, q):
    """value of column v at the (fractional) index q: cubic through the four points around it (Catmull-Rom), which keeps
    the area; None outside the column"""
    j = math.floor(q + 1e-9)
    t = q - j
    if t < 1e-6:
        return v[j] if 0 <= j < len(v) else None
    if j < 0 or j + 1 >= len(v) or v[j] is None or v[j + 1] is None:
        return None
    b, c = v[j], v[j + 1]
    a = v[j - 1] if j > 0 and v[j - 1] is not None else 2 * b - c
    d = v[j + 2] if j + 2 < len(v) and v[j + 2] is not None else 2 * c - b
    return b + 0.5 * t * (c - a + t * (2 * a - 5 * b + 4 * c - d + t * (3 * (b - c) + d - a)))


def place(r, corr):
    """put the fit of a text export on its data with the charge correction corr (eV): the fit's smooth columns are read
    between their points, the data stay as measured"""
    be, comps, env = r.raw
    n, step = len(be), be[0] - be[1]
    k = -corr / step
    r.between = abs(k - math.floor(k + 0.5)) > 1e-6
    move = lambda v: [None if (q := between(v, i + k)) is None else q + r.bg[i] for i in range(n)]
    r.be = [x + corr for x in be]
    r.comps, r.env, r.correction = {c: move(v) for c, v in comps.items()}, move(env), corr
    r.fitted = [i for i in range(n) if r.env[i] is not None]


def even(be):
    """equal steps all along: with rows missing nothing can be read between the points"""
    step = be[0] - be[1]
    return step != 0 and all(abs(a - b - step) <= 0.1 * abs(step) for a, b in zip(be, be[1:]))


def refine(r):
    """the correction with the part below one step: least χ² within one step of the whole-step offset, and its uncertainty
    (Δχ² = reduced χ²)"""
    be, _, env = r.raw
    n, step = len(be), be[0] - be[1]
    if not step:
        return
    k = math.floor(-r.correction / step + 0.5)
    net = [y - b for y, b in zip(r.spec, r.bg)]
    w = [1 / r.sigma(i) ** 2 for i in range(n)]
    idx = range(max(0, 1 - k), min(n, n - 1 - k))   # the same points for every offset tried
    if len(idx) < 5:
        return
    cost = [sum(w[i] * (net[i] - between(env, i + k + q / 100)) ** 2 for i in idx) for q in range(-100, 101)]
    m = min(range(201), key=cost.__getitem__)
    if m in (0, 200):
        return
    bend = cost[m - 1] - 2 * cost[m] + cost[m + 1]
    if not bend > 0:
        return
    top = m - 100 + 0.5 * (cost[m - 1] - cost[m + 1]) / bend
    r.fine = (-(k + top / 100) * step, max(0.005, (2 * cost[m] / len(idx) / bend) ** 0.5 / 100 * abs(step)))


def refine_sample(regions):
    """One sample has one charge correction: the weighted mean of its regions' exact ones. A region that clearly has
    another (over 0.05 eV and three times its uncertainty) keeps its own; returns the names of those."""
    fit = [r for r in regions if r.raw and r.correction is not None and even(r.raw[0])]
    for r in fit:
        refine(r)
    good = [r for r in fit if r.fine]
    if not good:
        return []
    # the middle of the largest group that agrees; of equal groups the one with the better known shift
    mid = min(good, key=lambda r: (-sum(abs(q.fine[0] - r.fine[0]) <= 0.05 for q in good), r.fine[1], r.fine[0])).fine[0]
    near = [r for r in good if abs(r.fine[0] - mid) <= 0.05]
    common = sum(r.fine[0] / r.fine[1] ** 2 for r in near) / sum(1 / r.fine[1] ** 2 for r in near)
    own = []
    for r in fit:
        c = common
        if abs(r.correction - common) > 0.1 + 1e-6 and not r.fine:
            continue
        if r.fine and abs(r.fine[0] - common) > max(0.05, 3 * r.fine[1]):
            c = r.fine[0]
            own.append(r.name)
        if abs(c - r.correction) > 0.005:   # else the whole step is right
            place(r, c)
    return own


def text_head(path):
    """first line of a text export ('Dataset ...'), or ''"""
    try:
        with open(path, encoding="utf-8", errors="replace") as h:
            head = h.readline()
    except OSError:
        return ""
    return head if head.startswith("Dataset") else ""


def is_text_survey(path):
    return bool(text_head(path)) and ("survey" in os.path.basename(path).lower() or text_head(path).startswith("Dataset wide"))


def load_text_survey(path):
    """a survey's text export: (BE as measured, cps ÷ transmission); its background, if any, is not a fit"""
    with open(path, encoding="utf-8", errors="replace") as f:
        lines = f.read().splitlines()
    head = next((k for k, l in enumerate(lines) if l.startswith("Kinetic Energy")), None)
    cols = [c.replace("(cps)", "").replace("(eV)", "").strip() for c in lines[head].split("\t")] if head is not None else []
    if "Binding Energy" not in cols or "Intensity" not in cols:
        raise ValueError("no 'Binding Energy' and 'Intensity' columns")
    b, y = cols.index("Binding Energy"), cols.index("Intensity")
    t = cols.index("Transmission Value") if "Transmission Value" in cols else None
    out = []
    for l in lines[head + 1:]:
        row = [finite(v) for v in l.split("\t")]
        be, v, tr = (row[k] if k is not None and k < len(row) else None for k in (b, y, t))
        if be is not None and v is not None and (t is None or (tr or 0) > 0):
            out.append((be, v / tr if t is not None else v))
    return out


def load_text(path, hint=None):
    """the instrument's text export, one region per file: 'Dataset Nb 3d:6(sample)', dwell time, sweeps, then columns
    Kinetic Energy, Binding Energy, Intensity(cps), Transmission, Background(cps), components (net), Envelope (net)"""
    with open(path, encoding="utf-8", errors="replace") as f:
        lines = f.read().splitlines()
    if not lines or not lines[0].startswith("Dataset"):
        raise ValueError("not a region text export (no 'Dataset' line)")
    name = lines[0].split(":", 1)[0].replace("Dataset", "").strip()
    meta = dict(l.split("\t", 1) for l in lines[1:4] if "\t" in l)
    head = next((k for k, l in enumerate(lines) if l.startswith("Kinetic Energy")), None)
    if head is None:
        raise ValueError("no column header")
    cols = [c.replace("(cps)", "").replace("(eV)", "").strip() for c in lines[head].split("\t")]
    while cols and not cols[-1]:
        cols.pop()
    for need in ("Binding Energy", "Intensity", "Background"):
        if need not in cols:
            raise ValueError(f"no '{need}' column")
    data = []
    for l in lines[head + 1:]:
        row = [finite(x) for x in l.split("\t")][:len(cols)]
        row += [None] * (len(cols) - len(row))   # a blank or non-numeric cell is None
        if all(row[cols.index(c)] is not None for c in ("Binding Energy", "Intensity", "Background", "Envelope") if c in cols):
            data.append(row)
    if len(data) < 5:
        raise ValueError("fewer than 5 data rows")
    col = lambda c: [r[cols.index(c)] for r in data]
    be, bg, spec = col("Binding Energy"), col("Background"), col("Intensity")
    names = [c for k, c in enumerate(cols) if c and c not in ("Kinetic Energy", "Binding Energy", "Intensity",
                                                              "Transmission Value", "Background", "Envelope")]
    comps, seen = {}, {}
    for k, c in enumerate(cols):   # by column index: two components of one name stay apart
        if c in names:
            seen[c] = seen.get(c, 0) + 1
            comps[c if seen[c] == 1 else f"{c} ({seen[c]})"] = [r[k] for r in data]
    env = col("Envelope") if "Envelope" in cols else [0.0] * len(be)   # measured but not fitted: envelope = background
    n = len(be)
    # the fit is stored on the charge-corrected scale, the spectrum on the measured one: find the offset (whole
    # steps) that lines the envelope up with the data above background, and move the fit back onto the data;
    # points the moved fit does not cover are left out (None), not set to zero
    k = align([y - b for y, b in zip(spec, bg)], env, hint=hint) if any(env) else None
    problem = None
    if any(env) and k is None:
        problem, k = "no clear offset between the fit and the data", 0
    k = k or 0
    raw = (be, dict(comps), env)
    shift = lambda v: [v[i + k] if 0 <= i + k < n else None for i in range(n)]
    env, comps = shift(env), {c: shift(v) for c, v in comps.items()}
    step = be[0] - be[1] if n > 1 else 0.1   # BE falls along the file
    # components and envelope are written net of the background: make them absolute like the .xlsx export
    corr = -k * step   # eV the analyst added to the measured BE (charge correction); report on that scale
    add = lambda v, b: None if v is None else v + b
    r = Region(name, [x + corr for x in be], spec, bg, {c: [add(v, b) for v, b in zip(vs, bg)] for c, vs in comps.items()},
               [add(v, b) for v, b in zip(env, bg)])
    r.correction = corr if any(env) and problem is None else None   # no fit: unknown (taken from the other regions)
    r.align = problem
    r.path, r.from_text, r.raw = path, True, raw
    if "Kinetic Energy" in cols:
        ke = [(a, b) for a, b in zip(col("Kinetic Energy"), col("Binding Energy")) if a is not None]
        r.photon = sum(ke[len(ke) // 2]) if ke else None
    if "Transmission Value" in cols:
        t = col("Transmission Value")
        r.trans = [v if v and v > 0 else None for v in t]   # per point; a missing value leaves that point uncorrected
        if not any(r.trans):
            r.trans = None
    dwell, sweeps = finite(meta.get("Dwell Time (s)")), finite(meta.get("Number of sweeps"))
    if dwell and sweeps and dwell > 0 and sweeps > 0:   # counts per point = cps × dwell × sweeps: the true Poisson noise
        r.exposure = dwell * sweeps
    return r


def load(path, survey=None, skipped=None):
    """regions and survey labels; survey: a list that receives the survey's (BE, cps ÷ transmission); skipped: a list that
    receives (region, reason) for each region sheet that could not be checked"""
    if not path.lower().endswith((".xlsx", ".xlsm")):
        if is_text_survey(path):
            if survey is not None and not survey:
                survey += load_text_survey(path)
            return [], []
        r = load_text(path)
        return [r], []
    wb = openpyxl.load_workbook(path, read_only=True, data_only=True)
    sheets = [(ws.title, list(ws.iter_rows(values_only=True))) for ws in wb.worksheets]
    wb.close()   # read-only workbooks keep the file open (Windows cannot delete it then)
    regions, survey_labels = [], []
    for title, rows in sheets:
        head = next((r for r in rows if r and isinstance(r[0], str) and r[0].strip() == "Binding energy (eV)"), None)
        if head is None:
            continue
        hi = rows.index(head)
        head = [c.strip() if isinstance(c, str) else c for c in head]
        if title.lower().startswith("survey") or "Background" not in head:
            for r in rows:   # labels written on the survey
                if r and len(r) > 7 and isinstance(r[5], str) and r[5] != "Label":
                    survey_labels.append(r[5].strip())
            if survey is not None and not survey and title.lower().startswith("survey"):
                y = max((head.index(c) for c in ("Counts per second", "Spectrum") if c in head), default=None)   # as in the C++ engine
                t = next((k for k, c in enumerate(head) if isinstance(c, str) and c.startswith("Trans")), None)
                for r in rows[hi + 1:] if y is not None else []:
                    b, v, tr = (finite(r[k]) if k is not None and k < len(r) else None for k in (0, y, t))
                    if b is not None and v is not None and (t is None or (tr or 0) > 0):
                        survey.append((b, v / tr if t is not None else v))
            continue
        isp, ibg = head.index("Spectrum") if "Spectrum" in head else None, head.index("Background")
        def skip(why):
            if skipped is not None:
                skipped.append((title.strip(), why))
        if isp is None:
            skip("no 'Spectrum' column")
            continue
        ienv = head.index("Envelope") if "Envelope" in head else None   # one component: it is the envelope
        names = [(k, c) for k, c in enumerate(head) if k not in (0, isp, ibg, ienv) and isinstance(c, str) and c]
        data = [r for r in rows[hi + 1:] if len(r) > isp and finite(r[0]) is not None and finite(r[isp]) is not None]
        col = lambda k: [finite(r[k]) if k < len(r) else None for r in data]
        env = col(ienv) if ienv is not None else col(names[0][0]) if len(names) == 1 else col(ibg) if not names else None
        if len(data) < 5:
            skip("fewer than 5 points with a binding energy and an intensity")
            continue
        if env is None:
            skip("several components but no 'Envelope' column")
            continue
        comps, seen = {}, {}
        for k, c in names:   # duplicate component names stay apart
            seen[c] = seen.get(c, 0) + 1
            comps[c if seen[c] == 1 else f"{c} ({seen[c]})"] = col(k)
        regions.append(Region(title.strip(), col(0), col(isp), col(ibg), comps, env))
    return regions, survey_labels


def base(region):
    """the region without the ' (2)' that keeps a second scan of it apart"""
    import re
    return re.sub(r"\s\(\d+\)$", "", region)


def spaced(name):
    """a line written 'K2p', 'K2p3/2' or 'K 2p3/2' at the start of a name -> 'K 2p', 'K 2p 3/2'; other names as they are"""
    import re
    m = re.match(r"\s*([A-Z][a-z]?)(\s*)([0-9][spdf])([0-9]/2)?(?=\s|$)", name)
    if not m or m.group(1) not in ELEMENTS or m.group(2) and not m.group(4):
        return name
    return f"{m.group(1)} {m.group(3)}" + (f" {m.group(4)}" if m.group(4) else "") + name[m.end():]


def orbital(comp, region):
    """the line a component belongs to: from its name when it starts with one ('K 2p 3/2' in a C 1s window, 'K 2p3 / 2 A',
    'Fe 3p A' in Li 1s; line_part, the one reading of names), else the region's line (region_line)"""
    import re
    line, _ = line_part(comp)
    if line:
        return line
    m = re.match(r"((?:Ni|Co) LMM|F KLL)(\s|$)", " ".join(comp.split()))   # the Auger lines that overlap a measured line
    return m.group(1) if m else region_line(region)


def region_line(region):
    """the line of a region: a scan named as one line or both ('Mn 2p 3/2', 'Mn 2p3/2', 'Cu 2p 3/2 + 1/2') is the line's; other
    names as they are, without ' (2)' (as regionLine in C++)"""
    import re
    b = base(region)
    line, part = line_part(b)
    half = part == WHOLE and re.match(r"[A-Z][a-z]? ?[0-9]s ?1 ?/ ?2$", " ".join(b.split()))   # 'C 1s 1/2', 'C 1s1/2': C 1s (as 0.3.5)
    return line if half or part in (FIRST, SECOND, BOTH) else b


def doublet_at(orb, be):
    """as DOUBLETS, but Mn 2p 11.2 eV for the metal (2p3/2 below 639.8 eV) against 11.8 eV for its oxides (as the C++ core)"""
    d = DOUBLETS[orb]
    return (11.2, d[1]) if orb == "Mn 2p" and be is not None and be < 639.8 else d


def doublets(comps, region):
    """{orbital: (pairs [(main, partner)], mains without a partner)}; each partner used once. Named components
    (3/2 with 1/2, 5/2 with 3/2, 7/2 with 5/2) pair by name; unnamed ones when a larger one sits one splitting below"""
    out = {}
    groups = {}
    for c in comps:
        groups.setdefault(orbital(c["name"], region), []).append(c)
    for orb, cs in groups.items():
        if orb not in DOUBLETS:
            continue
        split = DOUBLETS[orb][0]
        j1, j2 = {"p": ("3/2", "1/2"), "d": ("5/2", "3/2"), "f": ("7/2", "5/2")}[orb[-1]]
        tail = lambda c: c["name"][len(orb):] if c["name"].startswith(orb) else c["name"]
        mains = [c for c in cs if j1 in tail(c)]
        parts = [c for c in cs if j2 in tail(c) and c not in mains]
        free = [c for c in cs if c not in mains and c not in parts]
        pairs, used = [], set()
        sp = lambda a: doublet_at(orb, a["centre"])[0]
        cand = sorted(((abs(b["centre"] - a["centre"] - sp(a)), id(a), id(b), a, b) for a in mains for b in parts
                       if abs(b["centre"] - a["centre"] - sp(a)) <= max(1.5, 0.25 * split)), key=lambda x: x[:3])
        for _, ia, ib, a, b in cand:
            if ia not in used and ib not in used:
                pairs.append((a, b))
                used |= {ia, ib}
        lone = [a for a in mains if id(a) not in used]
        free = sorted(free, key=lambda c: c["centre"])   # unnamed: neighbours in BE order, same window as named
        j = 0
        while j + 1 < len(free):
            a, b = free[j], free[j + 1]
            if abs(b["centre"] - a["centre"] - sp(a)) <= max(1.5, 0.25 * split) and b["centre"] > a["centre"]:
                pairs.append((a, b))
                used |= {id(a), id(b)}
                j += 2
            else:
                j += 1
        out[orb] = (pairs, lone)
    return out


def partners(comps, region):
    """ids of the components that are the second line of a doublet"""
    return {id(b) for pairs, _ in doublets(comps, region).values() for _, b in pairs}


NA_KLL = (534.5, 538.5)   # Na KLL (Auger) with Al K-alpha, "about 535 eV" (Thermo Fisher XPS reference pages, O), before charge referencing


def check_region(r, out, measured=()):
    comps = [c for c in (r.component(n) for n in r.comps) if c]
    if not r.fitted:
        return comps
    empty = [n for n in r.comps if not r.component(n)]
    if empty:
        out.append(("Warning", r.name, f"No intensity above the background in {', '.join(empty)}.",
                    "Remove the empty components or fit them again."))
    net = sum(r.spec[i] - r.bg[i] for i in r.fitted) * r.step
    found = r.lumps()
    auger = [l for l in found if NA_KLL[0] <= l[0] <= NA_KLL[1]] if base(r.name) == "O 1s" and "Na" in measured and r.has_fit and xrays([r]) in ("", "Al") else []
    if auger and net > 0 and sum(a for _, a, _ in auger) / net > 0.02:
        out.append(("Note", r.name, f"The peak near {max(auger, key=lambda l: l[1])[0]:.1f} eV is probably Na KLL (Auger), not O. Do not count it as O.",
                    "Compare with Na 1s, or fit as Na KLL. Do not name it an O species."))
        found = [l for l in found if l not in auger]
        net -= sum(a for _, a, _ in auger)
    else:
        auger = []
    left = sum(a for _, a, _ in found)
    where = ", ".join(f"{b:.1f} eV ({z:.0f}σ)" for b, _, z in sorted(found, key=lambda x: -x[1])[:3])
    if not r.has_fit:
        if found:
            out.append(("Warning", r.name, f"Not fitted, but a peak above the noise: {where}.",
                        "Fit it or name it. Do not report it as below detection limit."))
        else:
            out.append(("Note", r.name, "Measured, not fitted; no peak above the noise.", "Report as below detection limit."))
        return comps
    if net > 0 and left / net > 0.08:
        out.append(("Warning", r.name, f"{100 * left / net:.0f} % of the signal above background is not fitted (at {where}).",
                    "Add the missing component, or state why it is left out."))
    if r.exposure and comps:
        i = max(r.fitted, key=lambda q: r.env[q] - r.bg[q])
        snr = (r.env[i] - r.bg[i]) / r.sigma(i)
        err = sum(r.sigma(q) ** 2 for q in r.fitted) ** 0.5 * r.step / net if net > 0 else 1
        if snr < 10:
            out.append(("Warning", r.name, f"Weak signal: main peak {snr:.0f}× the noise per point, area "
                        f"±{100 * err:.0f} %. Fit follows the noise" + (f" with {len(comps)} components." if len(comps) > 2 else "."),
                        "Count longer, or report a trace: one peak or doublet of fixed width."))
    # reduced χ² with the fit's degrees of freedom (about 3 parameters per component); the residual is reported
    # as a multiple of the counting noise, i.e. sqrt(χ²)
    pts = [i for i in r.fitted if not auger or not NA_KLL[0] <= r.be[i] <= NA_KLL[1]]
    dof = max(1, len(pts) - 3 * len(comps))
    chi = sum((r.spec[i] - r.env[i]) ** 2 / r.sigma(i) ** 2 for i in pts) / dof
    if chi > 4:
        est = "" if r.exposure else "; noise estimated from cps, no counting time in the file"
        # strong lines count so well that the shape of a good fit's peaks already shows: only a deviation that matters is a warning
        high = max(r.env[i] - r.bg[i] for i in r.fitted)
        res = [r.spec[i] - r.env[i] for i in pts]
        dev = max(((sum(q * q for q in res[j - 1:j + 2]) / 3) ** 0.5 for j in range(1, len(res) - 1)), default=0.0) / high if high > 0 else 1.0
        small = dev < 0.05
        run = [0.0]   # the largest area of the residual over neighbouring points
        for q in res:
            run.append(run[-1] + q * r.step)
        left = f"{100 * (max(run) - min(run)) / net:.1f}" if net > 0 else "?"
        out.append(("Note" if small else "Warning", r.name, f"Residual {chi ** 0.5:.1f}× the counting noise (reduced χ² {chi:.1f}{est})."
                    + (f" Largest deviation: {100 * dev:.0f} % of the peak height, up to {left} % of the area in one place." if small else ""),
                    "Look at the residual. Correct the components or the background."))
    lo, hi = min(r.be[i] for i in r.fitted), max(r.be[i] for i in r.fitted)
    for c in comps:
        if c["centre"] <= lo + 2.001 * r.step or c["centre"] >= hi - 2.001 * r.step:   # two steps, whatever the rounding
            out.append(("Stop", r.name, f"Component {c['name']} peaks at the edge of the fitted window ({c['centre']:.1f} eV). Position and area unreliable.",
                        "Remove it or widen the measured window."))
    why, many = [], len(comps) > 6
    orbs, alone = set(), False   # the lines whose doublets are wrong (K 2p in a C 1s window)
    for orb, (pairs, lone) in doublets(comps, base(r.name)).items():
        for a, b in pairs:
            d = doublet_at(orb, a["centre"])
            gap, ratio = b["centre"] - a["centre"], b["area"] / a["area"] if a["area"] else 0
            loose = orb in LOOSE_RATIO
            if abs(gap - d[0]) > max(0.15, 0.05 * d[0]) or (abs(ratio - d[1]) > 0.15 and not (loose and 0.35 < ratio < 0.8)):
                orbs.add(orb)
                why.append(f"{a['name']}/{b['name']} splitting {gap:.2f} eV (expected {d[0]:.2f}), area ratio {ratio:.2f} (second to first, expected {d[1]:.2f})")
        for a in lone:
            d = doublet_at(orb, a["centre"])
            if lo + r.step <= a["centre"] + d[0] <= hi - r.step:
                orbs.add(orb)
                alone = True
                why.append(f"{a['name']} without spin-orbit partner at {a['centre'] + d[0]:.1f} eV")
    if many or why:
        line = next(iter(orbs)) if len(comps) <= 6 and len(orbs) == 1 else base(r.name)
        states = line in ("Cu 2p", "Fe 2p", "Ni 2p", "Mn 2p", "Co 2p", "V 2p", "Ti 2p", "Nb 3d")
        off = alone or any(w == r.name and level != "Note" and ("is not fitted (at" in what or "at the edge of the fitted window" in what)
                           for level, w, what, _ in out)
        total = " The total may be off too: partner missing or peak at the edge." if off else ""
        # the cause first, in the Help section's words
        head = ("Doublets fitted wrongly." if not many else f"Too many components ({len(comps)})."
                if not why else f"Too many components ({len(comps)}), doublets fitted wrongly.")
        out.append(("Warning", r.name, head + "\n"
                    + (f"Many different fits match {line} equally well. " if many else "")
                    + f"The species and their shares{', and the oxidation states,' if states else ''} "
                    f"are likely to be incorrect.{total}" + (f"\nDoublets: {'; '.join(why)}." if why else ""),
                    "Fix the spacing and area ratio of every doublet. Use as few components as the residual allows."
                    if orbs else "Fit again with as few components as the residual allows."))
    if base(r.name) in SATELLITE_REGIONS:
        s0, s1 = SATELLITE_REGIONS[base(r.name)]
        win = [i for i in r.fitted if s0 <= r.be[i] <= s1]
        covered = lo <= s0 and hi >= s1
        sat = sum(r.spec[i] - r.bg[i] for i in win)
        noise = sum(r.sigma(i) ** 2 for i in win) ** 0.5
        if covered and any(950 > c["centre"] > 933.5 for c in comps) and base(r.name) == "Cu 2p" and sat <= 3 * noise:
            out.append(("Warning", r.name, "Cu²⁺ component without shake-up satellites (940-946 eV).",
                        "Do not name it Cu²⁺ without satellites."))
    return comps


def ladder_test(fit):
    """equal spacings between components that recur in three or more regions: replicas from differential charging.
    Spin-orbit partners are left out first; every candidate spacing is tested for ladders (three or more rungs)
    before the best is chosen, since single pairs at ~1.4-1.8 eV are often chemistry (C-C/C-O, oxide/hydroxide)"""
    lines = {}
    for name, comps in sorted(fit.items()):
        skip = partners(comps, name)
        v = sorted(c["centre"] for c in comps if id(c) not in skip)
        if len(v) <= 30:   # more is not a fit a ladder test can say anything about
            lines[name] = v
    gaps = [(b - a, name) for name, cs in lines.items() for a, b in combinations(cs, 2) if 0.8 < b - a < 4]
    def rungs(name, g):
        return any(abs(b - a - g) <= 0.2 and abs(c - b - g) <= 0.2 for a, b, c in combinations(lines[name], 3))
    cands = []
    for g, _ in gaps:
        near = [(x, n) for x, n in gaps if abs(x - g) <= 0.2]
        hit = {n for _, n in near}
        if len(hit) >= 3:
            laddered = {n for n in hit if rungs(n, g)}
            cands.append((len(laddered), len(hit), bool(laddered - {"C 1s", "O 1s"}), hit, sum(x for x, _ in near) / len(near), g))
    if not cands:
        return None
    nl, nh, beyond, hit, mean, g = max(cands, key=lambda c: c[:2])
    ids = {id(c) for n in hit for c in fit[n] if id(c) not in partners(fit[n], n)}
    # a charged copy cannot be larger than its parent, and the charged part of the sample is the same in every line
    copies = {}
    for n in sorted(hit):
        cs = [c for c in fit[n] if id(c) in ids]
        for c in cs:
            near = [(abs(c["centre"] - q["centre"] - g), k) for k, q in enumerate(cs) if abs(c["centre"] - q["centre"] - g) <= 0.2]
            if near:
                q = cs[min(near)[1]]
                copies.setdefault(n, []).append([c, q, c["area"] / q["area"] if q["area"] > 0 else math.inf, False])
    for v in copies.values():
        for c in v:
            c[3] = c[2] <= 1 and sum(any(0 < o[2] <= 1 and o[2] <= 2 * c[2] and c[2] <= 2 * o[2] for o in w) for w in copies.values()) >= 3
    agree = sum(any(c[3] for c in v) for v in copies.values())
    return {"nl": nl, "nh": nh, "hit": sorted(hit), "mean": mean, "g": g, "sure": nl >= 3 and beyond and agree >= 3, "ids": ids, "copies": copies}


def ladders(fit, out):
    lad = ladder_test(fit)
    if not lad:
        return
    nl, nh, hit, mean, sure = (lad[k] for k in ("nl", "nh", "hit", "mean", "sure"))
    # too many components or doublets off in a laddered line: the extra peaks are in the spectrum, a refit does not help
    for i, (level, where, what, todo) in enumerate(out):
        many = what.startswith("Too many components")
        if where not in hit or not (many or what.startswith("Doublets fitted wrongly")):
            continue
        if sure:
            if many:
                what = what.replace("\n", " Laddering is the likely cause.\n", 1)
            todo = ("Measure again with the charge neutraliser. Do not refit this spectrum.")
        else:
            todo += " Laddering possible: see its finding."
        out[i] = (level, where, what, todo)
    if sure:   # equal steps are common chemistry in C 1s and O 1s (C-C, C-O, C=O)
        out.append(("Stop", ", ".join(sorted(hit)), f"Laddering due to charging detected. Rungs about {mean:.1f} eV apart.\nDo not name species from the extra peaks.\nThe species and their shares are likely to be incorrect.",
                    "Measure again. Turn on and adjust the charge neutraliser. Insulate the whole sample from the holder, or ground it."))
    else:
        out.append(("Warning" if nl >= 2 else "Note", ", ".join(sorted(hit)),
                    f"Possible laddering due to charging: rungs about {mean:.1f} eV apart in {nh} regions. Ordinary chemistry also possible.",
                    "Look for the compound's other elements. None found: adjust the charge neutraliser, measure again."))


def xrays(regions):
    """"Al", "Mg" (Auger lines then lie 233 eV lower), "other", or "" when no file says it; charging moves the sum little"""
    e = next((r.photon for r in regions if r.photon), None)
    return "" if e is None else "Al" if abs(e - 1486.6) < 30 else "Mg" if abs(e - 1253.6) < 30 else "other"


def overlaps(regions, labels, out):
    names = {base(r.name) for r in regions}
    present = {r.name.split()[0] for r in regions} | {l.split()[0] for l in labels if l}
    fitted = {(base(r.name), orbital(c, r.name)) for r in regions for c in r.comps}
    for el, region, why in OVERLAPS:
        other = " ".join(why.split()[:2])
        if el in ("Ni", "Co") and (region, other) in fitted or "Kα" in why and xrays(regions) in ("Mg", "other"):
            continue   # the fit has it; the Auger line is elsewhere
        done = all(other in r.others for r in regions if base(r.name) == region and (r.has_fit or r.name == region))   # in our own fit
        if region in names and (el in present or any(l.startswith(el + " ") for l in labels)) and not done:
            out.append(("Note", region, why + ".", "Check that the fit includes it."))


def rigid(files, out):
    """shifts between two samples, region by region, of equivalent components (same name, else the one nearest
    the first sample's main peak); regions that move together while the others stay are named as such"""
    for (fa, a), (fb, b) in combinations(files.items(), 2):
        shifts = {}
        for n in sorted(set(a) & set(b)):
            if not a[n] or not b[n]:
                continue
            ma = max(a[n], key=lambda c: c["area"])
            mb = next((c for c in b[n] if c["name"] == ma["name"]), None) or min(b[n], key=lambda c: abs(c["centre"] - ma["centre"]))
            if abs(mb["centre"] - ma["centre"]) <= 2.0:
                shifts[n] = (mb["centre"] - ma["centre"], ma["centre"])
        done = set()
        for n in shifts:   # groups of regions that move by the same amount (> 0.3 eV)
            s0 = shifts[n][0]
            group = [m for m in shifts if abs(shifts[m][0] - s0) < 0.15]
            if abs(s0) <= 0.3 or len(group) < 2 or frozenset(group) in done:
                continue
            done.add(frozenset(group))
            rest = [m for m in shifts if m not in group]
            moves = ", ".join(f"{m} {shifts[m][0]:+.1f}" for m in group)
            gap = f"{shifts[group[1]][1] - shifts[group[0]][1]:.1f}"
            if not rest:
                out.append(("Warning", ", ".join(group), f"{fa} → {fb}: all common regions moved by {moves} eV, gaps unchanged (e.g. {group[0]}–{group[1]} {gap} eV). Rigid shift (charge referencing), no new species.",
                            "Reference both samples the same way first."))
            else:
                out.append(("Warning", ", ".join(group), f"{fa} → {fb}: {moves} eV moved together (gap {group[0]}–{group[1]} {gap} eV unchanged), "
                            f"while " + ", ".join(f"{m} {shifts[m][0]:+.1f}" for m in rest) + " eV did not. Probably differential charging or referencing, no new species.",
                            "Vary the neutraliser settings. Reference both samples the same way."))
        ns = sorted(shifts)   # the rest in one note, not one per pair of lines
        if not done and any(abs(shifts[p][0] - shifts[q][0]) > 0.3 and min(abs(shifts[p][0]), abs(shifts[q][0])) < 0.1 for p, q in combinations(ns, 2)):
            moves = ", ".join(f"{m} {shifts[m][0]:+.1f}" for m in ns)
            out.append(("Note", ", ".join(ns), f"{fa} → {fb}: the lines moved by different amounts: {moves} eV.", "Measure with other neutraliser settings."))


# --- the analyst's summary table: blocks of BE, FWHM, at.% per sample, a label after each block -------------
ELEMENTS = set("H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Rb Sr Y "
               "Zr Nb Mo Ru Rh Pd Ag Cd In Sn Sb Te I Cs Ba La Ce Hf Ta W Re Ir Pt Au Hg Pb Bi".split())
# every element, Z = 1 to 103 (as periodicTable in C++): which names are lines (line_part)
PERIODIC = set("H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc "
               "Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po "
               "At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr".split())


def first(v):
    """first word of a text cell; '' for numbers, blanks and empty cells"""
    return v.split()[0] if isinstance(v, str) and v.split() else ""


def is_line(v):
    """a line name such as 'C 1s' or 'Nb 3d 5/2' (not a label such as 'Nb metal')"""
    import re
    return isinstance(v, str) and re.match(r"\s*[A-Z][a-z]?\s+\d[spdf](\s|$)", v) is not None


def number(v):
    if isinstance(v, (int, float)):
        return float(v)
    try:
        return float(str(v).strip().rstrip("*").strip())
    except ValueError:
        return None


def norm(name):
    return "".join(ch for ch in str(name).lower().replace("sample", "") if ch.isalnum())


def load_summary(path):
    """{sample: {"lines": {line: [(BE, at.%, label)]}, "absent": set, "traces": set, "shift": eV or None}};
    None when the workbook is not a summary table"""
    wb = openpyxl.load_workbook(path, read_only=True, data_only=True)
    rows = [list(r) for r in wb.worksheets[0].iter_rows(values_only=True)]
    wb.close()
    hi = next((k for k, r in enumerate(rows) if any(isinstance(c, str) and c.strip().startswith("BE, eV") for c in r)), None)
    if hi is None or hi == 0:
        return None
    becols = [k for k, c in enumerate(rows[hi]) if isinstance(c, str) and c.strip().startswith("BE, eV")]
    names = rows[hi - 1]
    out, blocks = {}, []
    for n, b in enumerate(becols):   # the sample name sits above the block; the line name left of it or in column 0
        sample = next((str(names[k]).strip() for k in range(b, min(b + 3, len(names))) if names[k] and names[k] != "Line"), None)
        linecol = b - 1 if 0 < b <= len(names) and names[b - 1] == "Line" else 0
        end = becols[n + 1] if n + 1 < len(becols) else max(len(r) for r in rows)
        if n + 1 < len(becols) and 0 < end <= len(names) and names[end - 1] == "Line":
            end -= 1   # the next sample's own Line column is not part of this block
        if sample:
            blocks.append((sample, linecol, b, end))
            out[sample] = {"lines": {}, "absent": set(), "traces": set(), "shift": None}
    width = max(len(r) for r in rows)
    own = any(isinstance(r[k], str) and number(r[k]) is None for r in rows[hi + 1:] for _, _, b, end in blocks[:-1]
              for k in range(b + 3, min(end, len(r))) if first(r[k]) and not is_line(r[k]) and r[k] != "Line")
    for n, (sample, lc, b, end) in enumerate(blocks):
        d, line = out[sample], None
        for r in rows[hi + 1:]:
            r = r + [None] * (width + 4 - len(r))
            words = [str(c).strip() for c in r[b:end] + [r[lc]] if isinstance(c, str) and c.strip()]   # own cells first
            text = " ".join(words)
            low = text.lower()
            if any(w.lower().startswith(("be shift", "shift")) for w in words[:1] + [str(r[lc])]):
                # 'BE shift - 1.23 eV', 'BE shift = 1.234 eV', or 'BE shift' with the number in its own cell:
                # unsigned = eV added to the measured BE; a sign written on the number ('-1.23', '+1.23') is kept
                import re
                tail = " ".join(w for w in words if "shift" in w.lower()).lower().split("shift", 1)[1]
                m = re.search(r"(?<![\w.])([+-]?\d+(?:\.\d+)?)", tail)
                d["shift"] = float(m.group(1)) if m else number(r[b]) if number(r[b]) is not None else d["shift"]
                line = None
                continue
            if low.startswith(("traces", "contamination")) or (r[lc] or "").__str__().lower().startswith(("traces", "contamination")):
                d["traces"] |= {t.strip(" ?().") for t in text.replace(",", " ").replace(":", " ").split()} & ELEMENTS
                line = None
                continue
            cell = spaced(r[lc]) if isinstance(r[lc], str) else r[lc]
            if first(cell) in ELEMENTS:
                line = cell.strip()
            elif isinstance(cell, str) and cell.strip():
                line = None
                continue
            if line is None:
                continue
            el = line.split()[0]
            be, ac = number(r[b]), number(r[b + 2])
            pick = lambda cols: " ".join(str(c).strip() for c in cols if isinstance(c, str) and number(c) is None
                                         and first(c) and not is_line(c) and c.strip() not in ("Line", "-"))
            label = pick(r[b + 3:end])
            if not label and not own and n < len(blocks) - 1:   # one label column after the last block serves all
                label = pick(r[blocks[-1][2] + 3:])
            if be is not None:
                d["lines"].setdefault(line, []).append((be, ac, label))
            elif any(isinstance(c, str) for c in r[b:b + 3]):
                w = " ".join(c for c in r[b:b + 3] if isinstance(c, str)).lower()
                (d["traces"] if "trace" in w else d["absent"] if ("not" in w or "bdl" in w) else set()).add(el)
    return out


def element(comp, region):
    t = comp.split()[0] if comp else ""
    return t if t in ELEMENTS else region.split()[0]


def tag(comp, line):
    """the chemical label in a component name ('C 1s C-O' -> 'C-O'); '' for letters and numbers"""
    rest = comp
    for p in line.split() + ["3/2", "1/2", "5/2", "7/2"]:
        rest = rest.replace(p, " ", 1) if rest.split() and rest.split()[0] == p else rest
    rest = rest.strip()
    return "" if len(rest) <= 1 or rest.replace(" ", "").isdigit() or rest.lower() == "main" else rest


# names for the same thing in fit files and tables. WORDS match anywhere in a label; TOKENS must be a whole
# label part (parts split at , ; / 'and' 'or'), so C-O, C=O and COO stay different
WORDS = [r"\bsat(ellite)?s?\b|π|\bshake|\bexc?itation|\bplasmon", r"\boxides?\b|\blattice\b"]   # whole words
TOKENS = [("ox", "m=o", "m-o", "me-oxide", "nb=o", "w=o", "ti=o", "v=o", "metaloxide", "oxide"),
          ("c-c,h", "c-(c,h)", "c-c", "c-h", "c-c/c-h", "cc,h", "c-c,c-h", "adventitiouscarbon", "sp3"),
          ("c-f", "cf2", "-cf2-", "c-f2", "fluorinatedcarboncf2", "fluorinatedcarbon"),
          ("lif", "li-f", "f-li"), ("c-o", "c-oh", "c-o-c"), ("cooh", "coo", "o-c=o"), ("co3", "co32-", "co3 2-", "carbonate")]


def parts(label):
    import re
    t = re.sub(r"\s+(and|or)\s+", ",", label.lower().replace("?", "").replace("*", "").replace("(", "").replace(")", ""))
    return {p.replace(" ", "") for p in re.split(r"[,;/]", t) if p.strip()} | {label.lower().replace("?", "").replace(" ", "")}


def same_label(a, b):
    la, lb = a.lower(), b.lower()
    import re
    if any(re.search(g, la) and re.search(g, lb) for g in WORDS):
        return True
    import re
    wa, wb = ({w for w in re.split(r"[\s;/]+", x.lower().replace("?", "").replace("*", "")) if w} for x in (a, b))
    if wa and wb and (wa <= wb or wb <= wa):   # 'sp2' and 'sp2 carbon', 'charging?' and 'charging artifact?'
        return True
    pa, pb = parts(a), parts(b)
    if pa & pb:
        return True
    return any(pa & set(g) and pb & set(g) for g in TOKENS)


def compare_summary(sample, s, regions, fit, out):
    """the table against the fit: positions, labels, shares within a line, the stated BE shift"""
    for line, rows in s["lines"].items():
        orb = " ".join(line.split()[:2])
        cands, mate = [], {}
        for r in regions:   # this orbital only (a K 2p doublet inside the C 1s window counts for K 2p); a second
            if r.name != base(r.name):   # scan of a region is not added to the first
                continue
            mine = [c for c in fit.get(r.name, []) if orbital(c["name"], r.name) == orb]
            cands += [(c, r) for c in mine]
            for pairs, _ in doublets(mine, r.name).values():
                mate.update({id(a): b for a, b in pairs})
        if not cands:
            continue
        d = DOUBLETS.get(orb)
        j2 = {"p": "1/2", "d": "3/2", "f": "5/2"}.get(orb[-1]) if d else None
        second = {id(b) for b in mate.values()}
        tail = lambda c: c["name"][len(orb):] if c["name"].startswith(orb) else c["name"]
        partner = lambda c: id(c) in second or (j2 is not None and j2 in tail(c))
        mains = [c for c, _ in cands if not partner(c)]
        pairs, missing, taken = [], [], set()
        for be, ac, label in sorted(rows, key=lambda x: x[0]):
            c = min((c for c in mains if id(c) not in taken), key=lambda c: abs(c["centre"] - be), default=None)
            if c and abs(c["centre"] - be) <= 0.15:
                pairs.append((be, ac, label, c))
                taken.add(id(c))
            else:
                missing.append(be)
        if missing:
            out.append(("Warning", f"{sample} {line}", "In the table but not in the fit: " + ", ".join(f"{b:.1f}" for b in missing) + " eV.",
                        "Use one fit for table and figures. Check the table's positions."))
        extra = [c for c in mains if all(c is not p[3] for p in pairs)]
        if extra and pairs:
            out.append(("Note", f"{sample} {line}", "In the fit but not in the table: " + ", ".join(f"{c['name']} {c['centre']:.1f}" for c in extra) + " eV.",
                        "Report every component or remove it from the fit."))
        # labels: compare where both name a species
        pairs.sort(key=lambda p: p[0])
        bad, shifted = [], 0
        for k, (be, ac, label, c) in enumerate(pairs):
            t = tag(c["name"], line)
            if t and label and not same_label(t, label):
                bad.append(f"{be:.1f} eV fit '{t}', table '{label}'")
                shifted += any(same_label(tag(pairs[j][3]["name"], line), label) for j in (k - 1, k + 1) if 0 <= j < len(pairs))
        if bad:
            out.append(("Warning", f"{sample} {line}", "Labels differ: " + "; ".join(bad) + "."
                        + (" Table labels one row off." if shifted else ""),
                        "Decide which label is right. Correct the other."))
        # shares within the line: table at.% against fitted areas (same region, so no sensitivity factors needed)
        tot_t = sum(p[1] for p in pairs if p[1])
        def area(c):
            return c["area"] + (mate[id(c)]["area"] if id(c) in mate else 0.0)
        tot_f = sum(area(c) for c in mains)
        if tot_t and tot_f and len(pairs) > 1 and all(p[1] is not None for p in pairs) and len(pairs) == len(rows) and not extra:
            off = [(be, 100 * ac / tot_t, 100 * area(c) / tot_f) for be, ac, _, c in pairs if ac is not None]
            off = [o for o in off if abs(o[1] - o[2]) > 5 and abs(o[1] - o[2]) > 0.25 * max(o[1], o[2])]
            if off:
                out.append(("Warning", f"{sample} {line}", "Shares of the line differ: " + "; ".join(
                    f"{be:.1f} eV table {a:.0f} %, fit {b:.0f} %" for be, a, b in off) + ".",
                    "Recalculate the table from the final fit."))
    corr = sorted(r.correction for r in regions if r.correction is not None and not r.guess)
    if s["shift"] is not None and corr:
        mid = statistics.median(corr)
        if abs(s["shift"] - mid) > (0.05 if all(r.between for r in regions if r.correction is not None and not r.guess) else 0.12):
            out.append(("Warning", f"{sample} charge correction", f"BE shift: {s['shift']:+.2f} eV in the table, {mid:+.2f} eV in the fit files.", "Check which correction the table uses."))


# species named in labels and the elements they need, with the atoms per formula unit (stoichiometry)
SPECIES = [("LiF", r"\bLiF\b|Li-F|F-Li", {"Li": 1, "F": 1}), ("CaF2", r"CaF2", {"Ca": 1, "F": 2}),
           ("AlF3", r"AlF3", {"Al": 1, "F": 3}), ("Li2CO3", r"Li2CO3", {"Li": 2, "C": 1}),
           ("Li3PO4", r"Li3PO4|Li-phosphate", {"Li": 3, "P": 1}),
           ("Cu(OH)2", r"Cu\(OH\)2", {"Cu": 1}), ("NaHCO3", r"NaHCO3", {"Na": 1}),
           ("TiO2", r"TiO2", {"Ti": 1}), ("Nb2O5", r"Nb2O5", {"Nb": 2}), ("WO3", r"WO3|W18O49", {"W": 1}),
           ("CF2", r"CF2", {"F": 2, "C": 1})]


def load_species(path):
    """label rules and words of a species file (docs/species.md); the binding energies are used by the C++ engine only"""
    with open(path, encoding="utf-8") as f:
        for e in json.load(f)["species"]:
            if "label" in e:   # in the order of the C++ engine; 0 becomes None: needed, ratio varies
                SPECIES.append((e["label"]["name"], e["label"]["pattern"], {k: v or None for k, v in sorted(e["label"]["needs"].items())}))
            if len(e.get("same_as", [])) > 1:
                TOKENS.append(tuple(e["same_as"]))
# oxygen per metal atom in the oxides named in labels: lattice O (≈529-531 eV) against the metals
OXIDES = [(r"Nb2O5", "Nb", 2.5), (r"NbO2", "Nb", 2.0), (r"\bNbO\b", "Nb", 1.0), (r"WO3", "W", 3.0), (r"W18O49", "W", 49 / 18),
          (r"WO2", "W", 2.0), (r"TiO2", "Ti", 2.0), (r"V2O5", "V", 2.5), (r"VO2", "V", 2.0), (r"MoO3", "Mo", 3.0)]


def species_checks(sample, s, regions, out, counted={}):
    import re
    lines = s["lines"]
    have = {l.split()[0] for l in lines} | {r.name.split()[0] for r in regions if r.has_fit}
    for name, rx, need in SPECIES:
        claimed = [(l, be, ac) for l, rows in lines.items() for be, ac, lab in rows if lab and re.search(rx, lab)]
        if not claimed:
            continue
        where = ", ".join(f"{l} {be:.1f} eV" for l, be, _ in claimed)
        for el in need:
            if el in have:
                continue
            state = "only a trace of" if el in s["traces"] else "no fitted"
            out.append(("Warning" if state == "no fitted" else "Note", f"{sample} {name}",
                        f"{name} named ({where}), but {state} {el} signal.",
                        f"Measure {el} or rename the component."))
        # stoichiometry from the table's at.% of the components labelled with this species
        amount = {}
        for el in need:
            v = {}   # an element labelled in two of its lines is counted from one
            for l, rows in lines.items():
                for be, ac, lab in rows:
                    if l.split()[0] == el and lab and ac and re.search(rx, lab):
                        orb = " ".join(l.split()[:2])
                        v[orb] = v.get(orb, 0) + ac
            if v:
                amount[el] = v[one_line(v, counted)]
        if len(amount) >= 2 and all(need[e] for e in amount):
            for a, b in combinations(sorted(amount), 2):   # every pair of elements
                got, want = amount[b] / amount[a], need[b] / need[a]
                if 0.67 < got / want < 1.5:
                    continue
                mixed = any(any(w in lab for w in ("/", " or ", ",", " and ")) for rows in lines.values() for _, _, lab in rows if lab and re.search(rx, lab))
                out.append(("Warning", f"{sample} {name}", f"{name}: {b}:{a} is {got:.2f}, expected {want:.2f}"
                            + (". Label names a mixture" if mixed else "") + ".",
                            f"Split the peak or rename it."))
    # oxides: lattice oxygen against the metals labelled as oxides
    o_lat = sum(ac for l, rows in lines.items() if l.startswith("O 1s") for be, ac, _ in rows if ac and 529.0 <= be <= 531.0)
    need_o, unassigned, metals = 0.0, False, {}
    for l, rows in lines.items():
        for be, ac, lab in rows:
            if ac:
                m, orb = metals.setdefault(l.split()[0], {}), " ".join(l.split()[:2])
                m[orb] = m.get(orb, 0) + ac
    for l, rows in lines.items():   # only metal components assigned to an oxide, at that oxide's O/metal
        for be, ac, lab in rows:
            if not ac or l.split()[0] not in {el for _, el, _ in OXIDES} or " ".join(l.split()[:2]) != one_line(metals[l.split()[0]], counted):
                continue
            f = next((o for rx, el, o in OXIDES if el == l.split()[0] and lab and re.search(rx, lab)), None)
            if f is None and lab and re.search(r"metal|\(0\)", lab, re.I):   # metallic: needs no oxygen
                f = 0.0
            need_o += f * ac if f is not None else 0.0
            unassigned |= f is None
    if unassigned:   # a metal component with no oxide named: its O demand is unknown, so no comparison
        need_o = 0.0
    if o_lat and need_o and not 0.67 < o_lat / need_o < 1.5:
        out.append(("Note", f"{sample} oxide O", f"Lattice O (529-531 eV): {o_lat:.1f} at.%. The named oxides need about {need_o:.1f} at.% (O/metal {o_lat / need_o:.2f} of the formula).",
                    "Check the oxide name. Look for a missing metal or other O in this window."))


# --- relative sensitivity factors (Kratos AXIS library scale, F 1s = 1.000; whole doublets for 2p/3d/4f) -------------
# C 1s, N 1s, O 1s, F 1s, B 1s, S 2p, P 2p, Cl 2p: "Kratos Library" row of Table 2 in Phys. Chem. Chem. Phys. 2014, 16,
#   15278 (https://pubs.rsc.org/en/content/articlelanding/2014/cp/c4cp01901f); C 1s 0.278 also in the University of
#   Maryland SAC CasaXPS workflow (https://sac.umd.edu/workflow-for-xps-analysis/).
# K, Ca, Ti, V, Mn, Fe, Co, Ni, Cu, Zn 2p, Zr, Nb, Mo, Cd 3d, W, Bi 4f: Table 1 of "Relative Sensitivity Factors" for
#   CasaXPS / Kratos Supra, Ultra, Nova, XPS Reference Pages (http://www.xpsfitting.com/2009/04/relative-sensitivity-factors-rsf.html).
# Not confirmed from a citable source (no published value used): Li 1s, Na 1s, Al 2p, Si 2p. Estimate them from
#   your own data with --rsf-from, or give a table with --rsf.
PUBLISHED_RSF = {"C 1s": 0.278, "N 1s": 0.477, "O 1s": 0.780, "F 1s": 1.000, "B 1s": 0.159, "S 2p": 0.668,
                 "P 2p": 0.486, "Cl 2p": 0.891, "K 2p": 1.466, "Ca 2p": 1.833, "Ti 2p": 2.001, "V 2p": 2.116,
                 "Mn 2p": 2.659, "Fe 2p": 2.957, "Co 2p": 3.590, "Ni 2p": 4.044, "Cu 2p": 5.321, "Zn 2p": 5.589,
                 "Zr 3d": 2.576, "Nb 3d": 2.921, "Mo 3d": 3.321, "Cd 3d": 6.623, "W 4f": 3.523, "Bi 4f": 9.140}
# the instrument's own factors where they differ from, or are missing in, the published table (docs/rsf.md)
FACILITY = {"Li 1s": 0.022, "Na 1s": 1.685, "Al 2p": 0.171, "Si 2p": 0.328, "P 2p": 0.454}
RSF = {**PUBLISHED_RSF, **FACILITY}   # the table in use, as in the window; --rsf FILE replaces entries


# Kratos Table 1 (the same source as the whole lines): the doublet's first line alone (2p3/2, 3d5/2, 4f7/2), keyed by the whole line
PUBLISHED_FIRST = {"S 2p": 0.445, "K 2p": 0.977, "Ca 2p": 1.222, "Ti 2p": 1.334, "V 2p": 1.411, "Mn 2p": 1.773, "Fe 2p": 1.971,
                   "Co 2p": 2.393, "Ni 2p": 2.696, "Cu 2p": 3.547, "Zn 2p": 3.726, "Zr 3d": 1.546, "Nb 3d": 1.753, "Mo 3d": 1.993,
                   "Cd 3d": 3.974, "W 4f": 2.013, "Bi 4f": 5.223}


def first_key(line):
    """'Au 4f' -> 'Au 4f7/2', also for a line the splitting table lacks; '' for s lines (as firstKey in C++)"""
    import re
    return line + {"p": "3/2", "d": "5/2", "f": "7/2"}[line[-1]] if re.fullmatch(r"[A-Z][a-z]? [0-9][pdf]", line) else ""


def first_line(line):
    """'Cu 2p' -> 'Cu 2p3/2'; '' for a line without a doublet"""
    return first_key(line) if line in DOUBLETS else ""


def line_name(name):
    """spaces simplified, 'Cu2p3/2' -> 'Cu 2p 3/2', '3 / 2' -> '3/2' (as lineName in C++)"""
    import re
    return spaced(re.sub(r"([0-9]) ?/ ?([0-9])", r"\1/\2", " ".join(name.split())))


WHOLE, FIRST, SECOND, BOTH = "whole", "first", "second", "both"


def line_part(name):
    """what a name holds, the one reading of names in data, region names and rows of factor files (as linePart in C++): (line, part)
    with part WHOLE (no fraction, or a label after it: 'C 1s C-C/C-O'; an s line's 1/2: 'C 1s1/2'), FIRST ('Cu 2p 3/2', 'Cu 2p3/2
    Cu2+'), SECOND ('Cu 2p 1/2'), BOTH (the partner's fraction named after it: 'Cu 2p 3/2 + 1/2', 'Cu 2p3/2/2p1/2', 'Cu 2p 3/2 + Cu 2p
    1/2', 'Cu 2p 3/2-1/2', '3/2 and 1/2'); (line, None): a fraction the line does not have; (None, None): not a line (also not an
    element). Tabs and repeated spaces are one space, '3 / 2' is '3/2'"""
    import re
    n = re.sub(r"([0-9]) ?/ ?([0-9])", r"\1/\2", " ".join(name.split()))   # 'Cu 2p 3 / 2' -> 'Cu 2p 3/2'
    m = re.match(r"([A-Z][a-z]?) ?([0-9][spdf])(.*)$", n, re.S)
    if not m or m.group(1) not in PERIODIC:
        return None, None
    rest = m.group(3)
    if rest and not rest[0].isspace() and not rest[0] in "0123456789":   # 'Cu 2pA': not a line
        return None, None
    el, orb = m.group(1), m.group(2)
    line = f"{el} {orb}"
    rest = rest[1:] if rest.startswith(" ") else rest
    j = re.match(r"[0-9]+/[0-9]+", rest)
    if not j:
        return line, WHOLE
    got = j.group(0)
    if orb[-1] == "s":   # 'C 1s1/2' is C 1s
        return line, WHOLE if got == "1/2" else None
    first, second = {"p": ("3/2", "1/2"), "d": ("5/2", "3/2"), "f": ("7/2", "5/2")}[orb[-1]]
    if got not in (first, second):   # 'Cu 2p 3/20'
        return line, None
    partner = second if got == first else first
    if re.match(r" ?(?:[-+&/,]|and)? ?(?:" + el + r" ?)?(?:" + orb + r" ?)?" + re.escape(partner) + r"(?![0-9])", rest[len(got):]):
        return line, BOTH
    return line, FIRST if got == first else SECOND


def named_first(comp, line):
    """the component is named as the first line of this line's doublet ('Cu 2p 3/2 A', 'Cu2p3/2 A', 'Cu 2p 3/2 Cu2+'; not
    'Cu 2p 3/20', nor both lines in one: 'Cu 2p 3/2 + 1/2')"""
    return line_part(comp) == (line, FIRST)


def alone_lines(regions, fit, table=None):
    """the lines of which only the first line was measured: every component of the line named as that line, and the scan ends
    before the second line would be. They keep the line's key and take the first line's own factor (sample_factors); an unnamed
    single peak keeps the whole factor. The same rule completes one peak of a doublet for the overlap estimates. A line the
    splitting table lacks only with a first-line entry in table, every component named as that line"""
    table = RSF if table is None else table
    ok, own = {}, own_scans(regions, fit)
    for r in regions:
        if r.name != base(r.name) or not r.be:
            continue
        top = max(r.be)
        for c in fit.get(r.name, []):
            line = orbital(c["name"], r.name)
            if elsewhere(own, r.name, c):
                continue
            if line in DOUBLETS:
                one = named_first(c["name"], line) and top < c["centre"] + doublet_at(line, c["centre"])[0]
            elif first_key(line) and first_key(line) in table:   # splitting unknown: named so, no partner named
                one = named_first(c["name"], line)
            else:
                continue
            ok[line] = ok.get(line, True) and one
    return {l for l, v in ok.items() if v}


def first_share(line):
    """the first line's part of the doublet's signal: first/whole of Kratos Table 1, else 1/(1 + ratio); a line the splitting
    table lacks the statistical share (2/3 p, 3/5 d, 4/7 f); NaN for s lines (as firstShare in C++)"""
    if line in PUBLISHED_FIRST:
        return PUBLISHED_FIRST[line] / PUBLISHED_RSF[line]
    if line in DOUBLETS:
        return 1 / (1 + DOUBLETS[line][1])
    return {"p": 2 / 3, "d": 3 / 5, "f": 4 / 7}[line[-1]] if first_key(line) else float("nan")


def first_factor(line, table):
    """the first line's own factor: the table's 'Cu 2p3/2' (a user's file), else the whole line's factor times first_share;
    None without a factor"""
    f = first_key(line)
    if f and f in table:
        return table[f]
    if not first_line(line) or line not in table:
        return None
    return table[line] * first_share(line)


def completion(line, table):
    """a first line measured alone, completed to the whole doublet: whole / first factor, 1/first_share without a whole entry"""
    f = first_factor(line, table)
    return table[line] / f if table.get(line, 0) > 0 and f else 1 / first_share(line)


def sample_factors(regions, fit, table=None):
    """the factors of one sample: whole lines only; a line measured as its first line alone takes that line's factor"""
    table = RSF if table is None else table
    out = {l: v for l, v in table.items() if line_part(l) == (l, WHOLE)}
    for l in alone_lines(regions, fit, table):   # a user's 'I 3d5/2' counts the line measured alone even without a whole 'I 3d' entry
        if (f := first_factor(l, table)) and f > 0:
            out[l] = f
    return out


def factor_note(line, factors, alone):
    """the note beside the at.% of a first line measured alone"""
    return f"Only {first_key(line)} measured, counted with its own factor {factors[line]:.3f}." if line in alone and line in factors else ""


def load_rsf(path):
    """CSV 'line,rsf[,...]' (as written by --save-rsf) -> {line: rsf}. 'Cu 2p3/2' is the first line's own factor, for it measured
    alone; the whole line's stays. Both lines in one ('Cu 2p 3/2 + 1/2') are the whole line; a second line alone is no line's factor"""
    import csv
    out = {}
    with open(path, newline="") as f:
        for row in csv.reader(f):
            if len(row) >= 2 and finite(row[1]) and float(row[1]) > 0:
                line, part = line_part(row[0])
                if part in (WHOLE, BOTH):
                    out[line] = float(row[1])
                elif part == FIRST:
                    out[first_key(line)] = float(row[1])
    return out


def own_scans(regions, fit):
    """{line: fitted range of its own scan, where it was found}"""
    own = {}
    for r in regions:   # fitted range of each line's own scan in which the line was found
        if r.name == base(r.name) and r.fitted and any(orbital(c["name"], r.name) == r.name and c["area"] > 0 for c in fit.get(r.name, [])):
            own[r.name] = min(r.be[i] for i in r.fitted), max(r.be[i] for i in r.fitted)
    return own


def elsewhere(own, region, c):
    """the same peak is in the line's own scan (K 2p beside C 1s): counted there"""
    orb = orbital(c["name"], region)
    return orb != region and orb in own and own[orb][0] <= c["centre"] <= own[orb][1]


def line_areas(regions, fit, use_t=True):
    """{orbital: summed component area (÷ transmission where known)} over a sample's first scan of each region"""
    out, own = {}, own_scans(regions, fit)
    for r in regions:
        if r.name != base(r.name):
            continue
        for c in fit.get(r.name, []):
            orb = orbital(c["name"], r.name)
            if elsewhere(own, r.name, c):
                continue
            out[orb] = out.get(orb, 0.0) + (c["area_t"] if use_t else c["area"])
    return out


def table_atpct(s):
    """{orbital: at.% summed over the table's rows of that line}"""
    out = {}
    for line, rows in s["lines"].items():
        v = [ac for _, ac, _ in rows if ac is not None]
        if v:
            orb = " ".join(line.split()[:2])
            out[orb] = out.get(orb, 0.0) + sum(v)
    return out


def is_counted(counted, line):
    return counted.get(line.split()[0], line) == line


def line_noise(regions, fit, line):
    """counting noise of a line's area, relative to it (one standard deviation); the same estimate as for a weak signal"""
    var = area = 0.0
    for r in regions:
        own = sum(c["area"] for c in fit.get(r.name, []) if orbital(c["name"], r.name) == line) if r.name == base(r.name) else 0.0
        if own > 0:
            area += own
            var += sum((r.sigma(i) * r.step) ** 2 for i in r.fitted)
    return math.sqrt(var) / area if area > 0 else math.inf


def counted_lines(regions, fit, out, labels=(), survey=(), table=None):
    """{element: the line that counts}, only for an element measured with two lines that both have a factor: it is in the
    100 at.% once. The one in the user's table, else the one reported best, with the smaller noise, the stronger."""
    lines = {}
    areas = line_areas(regions, fit)
    factors = sample_factors(regions, fit)   # a line with only its first line's factor (a user's 'I 3d5/2') has one too
    for l in sorted(areas):
        if areas[l] > 0 and l in factors:
            lines.setdefault(l.split()[0], []).append(l)
    lines = {el: v for el, v in lines.items() if len(v) > 1}
    if not lines:
        return {}
    import librexps_assess
    rank = librexps_assess.line_ranks(regions, fit, out, labels, survey)
    have = table_atpct(table) if table else {}
    counted = {}
    for el, v in lines.items():
        noise = {l: line_noise(regions, fit, l) for l in v}
        best = None
        for l in [q for q in v if have.get(q, 0) > 0] or v:   # the user's own choice first
            if best is None or (rank[l] < rank[best] if rank[l] != rank[best] else noise[l] < noise[best] if abs(noise[l] - noise[best]) > 1e-9 else areas[l] > areas[best]):
                best = l
        counted[el] = best
    return counted


def one_line(v, counted):
    """of an element's lines {line: at.%} the one that stands for it: the counted one, one with a factor, the largest"""
    c = counted.get(next(iter(v)).split()[0])
    return c if c in v else min(v, key=lambda l: (l not in RSF, -v[l], l))


def quantify(areas, rsf, counted={}):
    """at.% from line areas and sensitivity factors; lines without a factor are left out.
    The counted lines add to 100, the others are on the same scale"""
    x = {l: a / rsf[l] for l, a in areas.items() if l in rsf and a > 0}
    tot = sum(v for l, v in x.items() if is_counted(counted, l))
    return {l: 100 * v / tot for l, v in x.items()} if tot else {}


def compare_quant(sample, s, regions, fit, out, tol=0.25, counted={}):
    """the table's at.% against the fit areas divided by the sensitivity factors in use"""
    have = table_atpct(s)
    areas = {l: a for l, a in line_areas(regions, fit).items() if l in have}
    alone = alone_lines(regions, fit)
    factors = sample_factors(regions, fit)
    calc = quantify(areas, factors, counted)
    common = sorted(l for l in calc if have.get(l))
    if len(common) < 2:
        return
    once = [l for l in common if is_counted(counted, l) or counted[l.split()[0]] not in common]   # an element with two lines in the table is in both sums once
    tt = sum(have[l] for l in once)
    tc = sum(calc[l] for l in once)
    bad = []
    for l in common:
        a, b = 100 * have[l] / tt, 100 * calc[l] / tc
        # a doublet quantified with the main peak's factor for the whole doublet: too high by total/main
        # (against the other lines, singlets if there are any: at.% itself is renormalised by the error)
        k = {o: have[o] / calc[o] for o in common if o != l and calc[o] > 0}
        ref = [v for o, v in k.items() if o.endswith("s")] or list(k.values())
        rel = have[l] / calc[l] / statistics.median(ref) if ref and calc[l] > 0 else 0
        main = 2 / 3 if l.endswith("p") else 3 / 5 if l.endswith("d") else 4 / 7 if l.endswith("f") else 1
        near = main < 1 and abs(rel * main - 1) < 0.08 and l not in alone   # a first line measured alone is counted with its own factor here
        if near and not any(doublets(fit.get(r.name, []), base(r.name)).get(l, ((), ()))[0] for r in regions):
            continue   # only the main peak was fitted, and the table used its factor: right
        if near and abs(a - b) > 0.5:
            peak = l.split()[-1] + ("3/2" if l.endswith("p") else "5/2" if l.endswith("d") else "7/2")
            out.append(("Warning", f"{sample} quantification",
f"{l}: table has {rel:.2f}× the amount from the fit areas (table {a:.1f} %, areas {b:.1f} %). Factor of the main peak alone ({peak}) probably used for the whole doublet.",
                        "Use the whole line's factor with the whole doublet's area."))
            continue
        if abs(a - b) > 0.5 and abs(a - b) > tol * max(a, b):
            own = f"{have[l]:.1f}"
            bad.append(f"{l} table {own} %{'' if own == f'{a:.1f}' else f' ({a:.1f} % scaled to 100)'}, areas/RSF {b:.1f} %")
    if bad:
        total = sum(v for l, v in have.items() if v and (counted.get(l.split()[0], l) == l or counted[l.split()[0]] not in have))   # an element with two lines once
        missing = sorted(set(areas) - set(factors))
        out.append(("Warning", f"{sample} quantification", "At.% differs from fit areas / sensitivity factors "
                    f"by more than {100 * tol:.0f} %: " + "; ".join(bad) + "."
                    + (f" No factor for {', '.join(missing)}: left out." if missing else "")
                    + ("" if 99 <= total <= 101 else f" Your table adds up to {total:.0f} %. Check it."),
                    "Recalculate from the final fit. Check factors and transmission correction."))


def estimate_rsf(samples, ref="F 1s", use_t=True, used=None):
    """RSF per line from fit areas and the table's at.% (area / at.% ∝ RSF), each sample scaled so that the
    reference line has its published value (C 1s when a sample has no reference line).
    samples: [(title, regions, fit, table entry)] -> {line: [(title, rsf)]}"""
    est = {}
    for title, regions, fit, s in samples:
        have = table_atpct(s)
        areas = line_areas(regions, fit, use_t)
        raw = {l: areas[l] / have[l] for l in have if areas.get(l, 0) > 0 and have[l] > 0}
        r0 = ref if ref in raw else "C 1s" if "C 1s" in raw else None
        # the published scale, whatever factors are in use; a line measured as its first line alone on that line's own factor
        alone, published = alone_lines(regions, fit, PUBLISHED_RSF), sample_factors(regions, fit, PUBLISHED_RSF)
        named = alone | alone_lines(regions, fit, RSF)   # the key of each estimate: 'Au 4f7/2' for a line the user's file counts so
        if r0 is None or r0 not in published:
            continue
        if used is not None:   # the reference factors taken: 'Cu 2p3/2' 3.547 for the reference measured as its first line alone
            used[first_key(r0) if r0 in alone else r0] = published[r0]
        for l, v in raw.items():
            est.setdefault(first_key(l) if l in named else l, []).append((title, v / raw[r0] * published[r0]))   # 'Cu 2p3/2': its own factor
    return est


def rsf_table(est):
    """[(line, mean, sd, n, published)] sorted by line"""
    rows = []
    for l in sorted(est):
        v = [x for _, x in est[l]]
        m = sum(v) / len(v)
        sd = (sum((x - m) ** 2 for x in v) / (len(v) - 1)) ** 0.5 if len(v) > 1 else 0.0
        rows.append((l, m, sd, len(v), PUBLISHED_FIRST.get(l[:l.index("/") - 1]) if "/" in l else PUBLISHED_RSF.get(l)))
    return rows


def save_rsf(path, rows):
    import csv
    with open(path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["line", "rsf", "sd", "n", "published"])
        for l, m, sd, n, pub in rows:
            w.writerow([l, f"{m:.4g}", f"{sd:.3g}", n, "" if pub is None else pub])


def report(path, out):
    order = {"Stop": 0, "Warning": 1, "Note": 2}
    out.sort(key=lambda f: order[f[0]])
    print(f"\n{path}\nAll findings")   # the verdicts are the two answers
    for level, where, what, todo in out:
        what = what.replace("\n", "\n          ")
        print(f"  {level:7} {where}: {what}\n          What to do: {todo}")


def stem(path):
    """file name without folder and without .xlsx/.xlsm/.txt (other dots are part of the name: 'cell_1.5V_C1s')"""
    b = os.path.basename(path)
    return b[:-5] if b.lower().endswith((".xlsx", ".xlsm")) else b[:-4] if b.lower().endswith(".txt") else b


def sample_key(path):
    """a text export's sample: the file name without its region ('S1_C1s', 'S1_Nb_3d.txt', 'S1 survey' -> 'S1')"""
    import re
    b = stem(path)
    m = re.match(r"(.+?)[_ \-]+([A-Z][a-z]?[_ ]?\d[spdf](\d/\d)?|survey)$", b)
    key = m.group(1) if m else b.rsplit("_", 1)[0] if "_" in b else b
    return os.path.join(os.path.dirname(path), key)


def matches(sample, path):
    """the table's sample name is the whole file name or its last parts ('A@B' fits 'X_A_B', not 'X_A')"""
    import re
    want = norm(sample)
    words = [w.lower() for w in re.split(r"[^0-9A-Za-z]+", stem(path)) if w]
    return bool(want) and any(norm("".join(words[k:])) == want for k in range(len(words)))   # 'sample' dropped on both sides


def expand(paths):
    """folders become the fit exports, text exports and tables in them (and below); other files are skipped"""
    out = []
    for p in paths:
        if not os.path.isdir(p):
            out.append(p)
            continue
        for d, _, names in sorted(os.walk(p)):
            for n in sorted(names):
                f = os.path.join(d, n)
                if n.lower().endswith((".xlsx", ".xlsm")) and not n.startswith("~$") or is_fit_file(f):
                    out.append(f)
                elif "." not in n or n.lower().endswith(".txt"):
                    if text_head(f):
                        out.append(f)
    return out


def is_fit_file(path):
    """our own fit (docs/fitting.md)"""
    import json
    if not path.lower().endswith(".json"):
        return False
    try:
        with open(path, encoding="utf-8") as f:
            d = json.load(f)
            return isinstance(d, dict) and "librexps_fit" in d
    except (OSError, ValueError, TypeError):
        return False


def load_fits(path):
    """our own fit: [(sample, regions, survey labels, survey, skipped regions)]"""
    import json
    with open(path, encoding="utf-8") as f:
        data = json.load(f)
    if data["librexps_fit"] > 1:
        raise ValueError("written by a newer LibreXPS")
    out = []
    for s in data["samples"]:
        regions, skipped, sv = [], [], s.get("survey", {})
        for q in s["regions"]:
            d, c = q["data"], q.get("curves")
            if len(d["binding_energy"]) < 5 or len(d["cps"]) != len(d["binding_energy"]):
                skipped.append((q["region"], "no data in the file"))
                continue
            none = [None] * len(d["cps"])
            r = Region(q["region"], d["binding_energy"], d["cps"], c["background"] if c else none, {k["name"]: k["cps"] for k in c["components"]} if c else {}, c["envelope"] if c else none)
            r.trans, r.exposure, r.correction, r.path = d["transmission"] or None, d["counts_per_cps"], d["charge_correction"], path
            r.photon = d.get("photon_energy")
            if (d.get("energy_step") or 0) > 0:   # saved since 0.3.5: the step of the file it came from
                r.step = d["energy_step"]
            r.others = {k["line"]: (k["area_by_transmission"] or 0.0, k["uncertainty"]) for k in q.get("other_lines_fitted", [])}
            r.doubt = bool(q.get("others_describe_signal_alone")) and bool(r.others)
            regions.append(r)
        out.append((s["sample"], regions, sv.get("labels", []), list(zip(sv.get("binding_energy", []), sv.get("cps_by_transmission", []))), skipped))
    return out


class Findings(list):
    """a sample's findings; assessment: the two answers and the marks (librexps_assess.py)"""
    assessment = None


def run(paths, keep=None):
    """[(title, findings)] for each sample, then 'Across files'. A file that cannot be read gets its own report.
    keep: a list that receives (title, regions, fit, table entry or None) per sample"""
    paths, results = expand(paths), []
    files, groups, summaries = {}, {}, {}
    for p in list(paths):
        if p.lower().endswith((".xlsx", ".xlsm")):
            try:
                left = []
                if load(p, None, left)[0] or left:
                    continue
                table = load_summary(p)
            except Exception as e:   # noqa: BLE001  (a broken file must not stop the batch)
                table, why = None, f"{type(e).__name__}: {e}"
            else:
                why = "neither a fit export (no sheet with 'Binding energy (eV)', 'Spectrum', 'Background') nor a summary table"
            paths.remove(p)
            if table:
                summaries.update({(os.path.dirname(os.path.abspath(p)), k): v for k, v in table.items()})
            else:
                results.append((p, [("Stop", "file", f"Not read: {why}.", "Give the instrument's fit export or the summary table.")]))
    fits, fit_names = {}, {}   # our own fits: a path of the sample's own -> its content
    for p in [p for p in paths if is_fit_file(p)]:
        paths.remove(p)
        try:
            for s in load_fits(p):
                key = os.path.join(os.path.dirname(p), s[0])
                while key in fits or key in groups:   # the same name in another file
                    key += " "
                fits[key], fit_names[key] = s[1:], s[0]
                groups[key] = []
        except Exception as e:   # noqa: BLE001
            results.append((p, [("Stop", "file", f"Not read: {type(e).__name__}: {e}.", "Check the file is a complete export.")]))
    for p in paths:   # text exports come one region per file: a sample's files make one report
        key = p if p.lower().endswith((".xlsx", ".xlsm")) else sample_key(p)
        groups.setdefault(key, []).append(p)
    for p, members in groups.items():
        regions, labels, out, survey = [], [], Findings(), []
        if p in fits:
            regions, labels, survey, left = fits[p]
            out += [("Stop", n, f"Not checked: {why}.", "Export the region again with Spectrum, Background, components and Envelope.") for n, why in left]
        for m in members:
            try:
                left = []
                rr, ll = load(m, survey, left)
            except Exception as e:   # noqa: BLE001
                out.append(("Stop", os.path.basename(m), f"Not read: {type(e).__name__}: {e}.", "Check the file is a complete export."))
                continue
            regions += rr
            labels += ll
            out += [("Stop", n, f"Not checked: {why}.", "Export the region again with Spectrum, Background, components and Envelope.") for n, why in left]
        if survey and not regions and not out:
            out.append(("Stop", os.path.basename(members[0]), "Not read: a survey without the measured lines.", "Open it together with the sample's regions."))
        seen = {}
        for r in regions:   # two exports of one region (or two sheets of one name) stay apart
            r.name = spaced(r.name)
            seen[r.name] = seen.get(r.name, 0) + 1
            if seen[r.name] > 1:
                r.name = f"{r.name} ({seen[r.name]})"
        known = sorted(r.correction for r in regions if r.correction is not None)
        for j, r in enumerate(regions):   # no clear offset: try the one the sample's other regions give
            if r.align and known and r.raw[0][0] != r.raw[0][1]:
                h = -statistics.median(known) / (r.raw[0][0] - r.raw[0][1])
                r2 = load_text(r.path, hint=int(math.copysign(math.floor(abs(h) + 0.5), h)))   # halves away from zero, as C++ lround
                if r2.align is None:
                    r2.name = r.name
                    r2.guess = True
                    regions[j] = r2
                    out.append(("Note", r.name, "Offset between fit and data taken from the other regions.", "Check this region's fit by eye."))
        own = refine_sample([r for r in regions if not r.guess])
        known = sorted(r.correction for r in regions if r.correction is not None and not r.guess)
        for r in regions:
            if r.guess and even(r.raw[0]) and abs(statistics.median(known) - r.correction) > 0.005:
                place(r, statistics.median(known))
        if known and any(r.from_text for r in regions):   # a text survey is on the measured scale as well
            survey = [(b + statistics.median(known), y) for b, y in survey]
        for r in regions:   # an unfitted text export: put it on the sample's corrected scale
            if not r.has_fit and known and r.from_text:
                r.be = [x + statistics.median(known) for x in r.be]
            if r.align:
                out.append(("Warning", r.name, f"Fit and data not lined up ({r.align}). Positions as measured.",
                            "Check the export: flat envelope or charge correction too large."))
        fit = {}
        every = {}
        for r in regions:
            comps = every[r.name] = check_region(r, out, {base(q.name).split()[0] for q in regions if (q.comps if q.has_fit else q.lumps())})   # seen, not only measured
            if not re.search(r" \(\d+\)$", r.name):   # a repeated scan of a region is not a second region (ladder test)
                fit[r.name] = comps
        corr = {r.name: r.correction for r in regions if r.correction is not None and not r.guess}
        fine = any(r.between for r in regions)
        if len(corr) > 1 and (own or max(corr.values()) - min(corr.values()) > 0.25):
            listing = ", ".join(f"{k} {v:+.{2 if own else 1}f}" for k, v in sorted(corr.items(), key=lambda x: (x[1], x[0])))
            out.append(("Warning", "charge correction", f"Regions of one sample corrected differently ({listing} eV).",
                        "Use one correction for the whole sample. Check for differential charging."))
        elif corr:
            out.append(("Note", "charge correction", f"All regions corrected by {sum(corr.values()) / len(corr):+.{2 if fine else 1}f} eV.", "Report the reference used (e.g. C 1s 284.8 eV)."))
        ladders(fit, out)
        overlaps(regions, labels, out)
        here = os.path.dirname(os.path.abspath(p))
        cands = [k for k in summaries if matches(k[1], p)]
        near = [k for k in cands if here == k[0] or here.startswith(k[0] + os.sep)]   # a table in the same folder tree first
        match = max(near or cands, key=lambda k: (len(k[0]) if near else 0, len(norm(k[1]))), default=None)   # the closest folder
        counted = counted_lines(regions, every, out, labels, survey, summaries[match] if match else None)
        if match:
            compare_summary(match[1], summaries[match], regions, fit, out)
            species_checks(match[1], summaries[match], regions, out, counted)
            compare_quant(match[1], summaries[match], regions, fit, out, counted=counted)
        else:   # no table: stoichiometry from the fit areas and the sensitivity factors
            at = quantify(line_areas(regions, fit), sample_factors(regions, fit), counted)
            fake = {"lines": {}, "absent": set(), "traces": set(), "shift": None}
            areas, own = line_areas(regions, fit), own_scans(regions, fit)   # a line may span regions: share it by the sample's total
            for r in regions:
                if r.name != base(r.name):
                    continue
                cs = fit.get(r.name, [])
                mate = {id(a): b for pairs, _ in doublets(cs, r.name).values() for a, b in pairs
                        if elsewhere(own, r.name, a) == elsewhere(own, r.name, b)}   # else one of the two is counted in its own scan
                taken = {id(b) for b in mate.values()}   # a doublet is one species: one row, both areas
                for c in cs:
                    if id(c) in taken or elsewhere(own, r.name, c):
                        continue
                    orb = orbital(c["name"], r.name)
                    tot = areas.get(orb, 0.0)
                    if orb in at and tot > 0:
                        m = mate.get(id(c))
                        area = c["area_t"] + (m["area_t"] if m else 0)
                        label = tag(c["name"], orb) or (tag(m["name"], orb) if m else "")
                        fake["lines"].setdefault(orb, []).append((c["centre"], at[orb] * area / tot, label))
            species_checks("fit areas", fake, regions, out, counted)
        import librexps_assess
        out.assessment = librexps_assess.assess(fit_names.get(p, stem(p)), regions, fit, every, out, labels, survey, summaries[match] if match else None, counted)
        if keep is not None:
            keep.append((p, regions, fit, summaries[match] if match else None))
        results.append((p, out))
        name = os.path.basename(p)
        files[name if name not in files else p] = fit
    if len(files) > 1:
        out = []
        rigid(files, out)
        results.append(("Across files", out))
    return results


def main(argv):
    import argparse
    ap = argparse.ArgumentParser(prog="librexps.py", description="Checks XPS peak fits; estimates sensitivity factors.")
    ap.add_argument("paths", nargs="*", help="fit exports, text exports, summary tables, or folders of them")
    ap.add_argument("--species-file", metavar="FILE", type=load_species, help="more species (docs/species.md); only their labels are used here")
    ap.add_argument("--rsf", metavar="FILE", help="sensitivity factors to use (CSV line,rsf), replacing the published ones")
    ap.add_argument("--rsf-from", nargs="+", metavar="PATH", help="estimate sensitivity factors from fit files and their "
                    "summary tables (files or folders, any number of sessions) and print them")
    ap.add_argument("--ref", default="F 1s", help="line that keeps its published factor when estimating (default F 1s)")
    ap.add_argument("--save-rsf", metavar="FILE", help="write the estimated factors as CSV (use later with --rsf)")
    ap.add_argument("--no-transmission", action="store_true", help="estimate from areas not divided by the transmission")
    ap.add_argument("--findings", action="store_true", help="add the list of all findings with their numbers")
    ap.add_argument("--table", action="store_true", help="print only the table of amounts, each row with its mark")
    ap.add_argument("--json", action="store_true", help="answers, marks and table of amounts as JSON")
    a = ap.parse_args(argv)
    if a.rsf:
        RSF.update(load_rsf(a.rsf))
    if a.rsf_from:
        keep = []
        run(a.rsf_from, keep)
        used = {}
        est = estimate_rsf([k for k in keep if k[3]], a.ref, not a.no_transmission, used)
        rows = rsf_table(est)
        said = ", ".join(f"{l} = {v:g}" for l, v in sorted(used.items())) or f"{a.ref} = {PUBLISHED_RSF.get(a.ref, float('nan')):g}"
        print(f"Sensitivity factors from {len({k[0] for k in keep if k[3]})} samples (reference {said})")
        print(f"  {'line':7} {'estimate':>9} {'± sd':>7} {'n':>3} {'published':>9}")
        for l, m, sd, n, pub in rows:
            print(f"  {l:7} {m:9.3f} {sd:7.3f} {n:3d} {'' if pub is None else f'{pub:9.3f}':>9}")
        if a.save_rsf:
            save_rsf(a.save_rsf, rows)
        if not a.paths:
            return
    if not a.paths:
        ap.print_help()
        return
    import json
    import librexps_assess as assess
    results = run(a.paths)
    if a.json:
        print(json.dumps([out.assessment for _, out in results if getattr(out, "assessment", None)], ensure_ascii=False, indent=1))
        return
    for title, out in results:
        if getattr(out, "assessment", None) and not a.table:
            print(assess.report_text(out.assessment))
        elif getattr(out, "assessment", None):
            print(assess.table_text(out.assessment))
        elif not a.table:
            report(title, out)
    if a.findings:
        for title, out in results:
            report(title, out)


if __name__ == "__main__":
    sys.modules["librexps"] = sys.modules["__main__"]   # librexps_assess uses this module's functions and factors
    main(sys.argv[1:])
