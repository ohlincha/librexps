"""LibreXPS: the two answers per sample (amounts, species), one thing to do, and marks attached to the line, component,
total, survey element or energy band they concern. Built from the findings of librexps.py; the C++ twin is
src/core/assess.cpp (same rules, same words: change both together)."""
import math
import re

import librexps as x

LEVELS = {"ok": "Can be reported", "check": "Check first", "no": "Do not report"}
# the final answer on the amounts when every check here passed (see the end of assess)
UNDECIDED = "Not decided here: the uncertainties are calculated by the program (librexps-cli or the window)."
RANK = {"ok": 0, "change": 1, "check": 2, "no": 3}
# the instrument's own factors for lines the published library lacks (docs/rsf.md)
# photoionisation cross-sections at 1487 eV (C 1s = 1): J. H. Scofield, J. Electron Spectrosc. Relat. Phenom. 8 (1976)
# 129-137, Table 2, p1/2 + p3/2; and the binding energies (eV) used for the electrons' escape depth
SIGMA = {"Mn": (4.74 + 9.17, 0.485 + 0.938, 641.0, 49.0), "Fe": (5.60 + 10.82, 0.569 + 1.10, 711.0, 55.0),
         "Co": (6.54 + 12.62, 0.660 + 1.27, 780.0, 60.5), "Ni": (7.57 + 14.61, 0.757 + 1.46, 855.0, 67.5),
         "Cu": (8.66 + 16.73, 0.848 + 1.63, 933.0, 75.0)}
APART = 1.5   # a fitted 3p area this far outside the range its 2p line gives is wrong (an assumption: a thin layer on top changes the ratio)
BANDS = {("Fe", "Li 1s"): ("Fe 3p", 53.0, 56.0), ("Mn", "Li 1s"): ("Mn 3p", 48.0, 50.0), ("Co", "Li 1s"): ("Co 3p", 60.0, 61.0),
         ("Ni", "Li 1s"): ("Ni 3p", 67.0, 71.0), ("F", "Ni 2p"): ("F KLL", 830.0, 870.0), ("Cu", "Al 2p"): ("Cu 3p", 75.0, 77.0),
         ("Ni", "Mn 2p"): ("Ni LMM", 634.0, 650.0), ("Ni", "Al 2p"): ("Ni 3p", 67.0, 71.0), ("Ni", "Fe 2p"): ("Ni LMM", 703.0, 722.0),
         ("Co", "Fe 2p"): ("Co LMM", 711.0, 715.0)}
# Ni LMM under Mn 2p relative to the whole Ni 2p, Al Kα: from published spectra of NiO and mixed Ni oxides (docs/rsf.md)
LMM = (0.24, 0.56)
# the Auger lines under Fe 2p have no ratio to report; they are at most about this part of the element's 2p (docs/rsf.md), and
# are not mentioned when even that is under 5 % of Fe 2p
LMM_FE = 0.25
# 2p1/2 and 2p3/2 cross-sections (Scofield), an energy between the two peaks, and the distance below which only one was fitted:
# the two are 20, 17 and 15 eV apart, a satellite at most 13 eV from its peak. Not for a first line measured alone (alone_lines),
# which is completed by its factors and is in the at.% whole already
HALVES = {"Cu": (8.66, 16.73, 947.0, 15.0), "Ni": (7.57, 14.61, 867.0, 15.0), "Co": (6.54, 12.62, 787.5, 14.0)}


# lines of another element at the energies of this one, for the components of any fit; the same table as in src/core/assess.cpp:
# line, other, energies of its stronger peak, its doublet (split, ratio), where one narrow component alone is suspicious, its strong line
RIVALS = (("C 1s", "K 2p", 291.0, 294.6, 2.8, 0.5, 292.3, 294.6, "K 2s", 378), ("C 1s", "Ru 3d", 279.3, 282.3, 4.2, 0.667, 279.3, 281.0, "Ru 3p", 461),
          ("Co 2p", "Ba 3d", 778.5, 782.0, 0, 0, 0, 0, "Ba 4d", 90), ("O 1s", "Sb 3d", 527.5, 532.0, 9.3, 0.667, 0, 0, "Sb 3p", 766),
          ("Ti 2p", "Ru 3p", 460.6, 463.9, 22.1, 0.5, 0, 0, "Ru 3d", 280), ("Al 2p", "Cu 3p", 74.0, 77.8, 2.2, 0.5, 75.9, 78.5, "Cu 2p", 933),
          ("S 2p", "Se 3p", 160.0, 163.5, 5.8, 0.5, 0, 0, "Se 3d", 55), ("S 2p", "Bi 4f", 156.5, 160.5, 5.3, 0.75, 156.5, 159.8, "Bi 4d", 440),
          ("N 1s", "Mo 3p", 393.5, 399.5, 17.6, 0.5, 0, 0, "Mo 3d", 229))


def ni3p(cut, above):
    """the part of Ni 3p on one side of an energy: without and with its satellites. Peak 67.6 eV, 3.0 eV wide, 62 % of the
    area; satellites 70.4 eV, 5.3 eV wide (mixed oxide: R. T. Haasch, Surf. Sci. Spectra 26 (2019), docs/rsf.md)"""
    side = lambda c, w: 0.5 * math.erfc((cut - c if above else c - cut) / (w / 2.3548 * 2 ** 0.5))
    main = 0.62 * side(67.6, 3.0)
    return main, main + 0.38 * side(70.4, 5.3)


def with_what(other, line):
    """how the overlapping line is held in the fit"""
    el = other.split()[0]
    return f" with its shape from a {el} oxide without {line.split()[0]}" if other.endswith("LMM") else f" with its area fixed from {el} 2p"


# main lines looked for in the survey: line, range of the (2p3/2, 3d5/2) peak, width of the whole line above it, and the
# elements whose Auger, core or energy-loss lines lie there too (then the signal alone does not prove the element)
SURVEY = [("Li 1s", 53.0, 58.0, 5.0, "Fe Mn Co Cu Al Mg Zr Ag"), ("Al 2p", 72.0, 77.0, 5.0, "Cu Cr In Ta Pt"), ("Si 2p", 98.0, 104.0, 5.0, "Co"),
          ("P 2p", 129.0, 136.0, 5.0, "Al Pb"), ("S 2p", 161.0, 170.0, 6.0, "Bi Se"), ("Cl 2p", 198.0, 201.0, 6.0, "P"),
          ("Ca 2p", 346.0, 349.0, 9.0, "Mg"), ("N 1s", 396.0, 404.0, 5.0, "Cd Mo Ta"), ("Ti 2p", 454.0, 460.0, 11.0, ""),
          ("Mn 2p", 639.0, 643.0, 17.0, "Cu Ni"), ("F 1s", 684.0, 690.0, 6.0, ""), ("Fe 2p", 706.0, 712.0, 23.0, "Cu Ni Co F"),
          ("Co 2p", 778.0, 782.0, 22.0, "Fe Ni Ba"), ("Ni 2p", 852.0, 857.0, 25.0, "F Mn La"), ("Cu 2p", 932.0, 936.0, 30.0, ""),
          ("Zn 2p", 1021.0, 1024.0, 27.0, ""), ("Na 1s", 1070.0, 1074.0, 6.0, ""),
          ("C 1s", 283.0, 286.0, 6.0, ""), ("O 1s", 529.0, 533.0, 6.0, "")]
# weak lines under a looked-for line whose size is known from the element's main line: (element, its strength relative to the
# main line, the least and the most of it inside the area taken, from, to and width of the main line). Energies: X-ray Data Booklet (LBNL), Table 1-1; strengths: Scofield, UCRL-51326
# (1973), at 1.5 keV (docs/rsf.md)
WEAK = {"Li 1s": [("Na", "Na 2s", 5634 / 113560, 0.0, 0.1, 1070.0, 1074.0, 6.0), ("Nb", "Nb 4s", 5389 / 108895, 0.05, 1.0, 202.0, 208.0, 6.0),
                  ("Ti", "Ti 3s", 6333 / 105106, 0.05, 1.0, 454.0, 460.0, 11.0), ("V", "V 3s", 7199 / 128481, 0.0, 0.1, 512.0, 518.0, 11.0),
                  ("Mo", "Mo 4s", 5907 / 126338, 0.0, 0.2, 226.0, 233.0, 7.0)],
        "Al 2p": [("W", "W 5s", 5151 / 129935, 0.5, 1.0, 31.0, 36.5, 5.0)]}
NEXT = {"Cl 2p": ("Nb", 203.5)}   # a strong line of another element beside the peak: the area is taken up to here
# lowest charge of the elements in their compounds: what the anions must balance
CHARGE = {"O": -2, "F": -1, "Cl": -1, "S": -2, "N": -3, "Na": 1, "K": 1, "Mg": 2, "Ca": 2, "Al": 3, "Ti": 3, "V": 3, "Cr": 3, "Mn": 2,
          "Fe": 2, "Co": 2, "Ni": 2, "Cu": 1, "Zn": 2, "Zr": 4, "Nb": 4, "Mo": 4, "Cd": 2, "W": 4, "Bi": 3}


def topic(what):
    """the Help section of a finding, from its words (the C++ engine stores it)"""
    for t, keys in (("auger", ("Na KLL (Auger)",)), ("charging", ("Laddering due", "Possible laddering", "corrected differently", "moved together")),
                    ("notchecked", ("Not checked:", "Not read:", "Fewer than 5 points")), ("unfitted", ("is not fitted (at", "Not fitted, but")),
                    ("edge", ("at the edge of the fitted window",)), ("components", ("Too many components",)),
                    ("doublets", ("Doublets fitted wrongly",)), ("residual", ("Residual ",)), ("weak", ("Weak signal",)),
                    ("empty", ("No intensity above",)), ("detection", ("Measured, not fitted",)), ("cu", ("without shake-up",)),
                    ("alignment", ("lined up",)), ("transmission", ("without a transmission value",)), ("overlap", (" lies under ", " lies near ", " lies on ")),
                    ("reference", ("All regions corrected", "BE shift:")),
                    ("table", ("In the table but", "In the fit but", "Labels differ", "Shares of the line")),
                    ("unsupported", ("only a trace of", "no fitted")), ("stoichiometry", (", expected ",)), ("oxide", ("Lattice O",)),
                    ("quant", (": table has ", "At.% differs from"))):
        if any(k in what for k in keys):
            return t
    return ""


def f1(v):
    return f"{v:.1f}"


def join(words):
    return words[0] if len(words) == 1 else ", ".join(words[:-1]) + " and " + words[-1] if words else ""


def short(name, line, centre):
    """'Li 1s A' -> 'A'; a component without a name of its own is called by its energy"""
    n = name[len(line):].strip() if name.startswith(line) else name
    return n if n and not re.match(r"\d/\d", n) else f"the {f1(centre)} eV peak"   # '3/2 A' says too little


class Survey:
    """the survey spectrum, on the energy scale of the measured lines, divided by the transmission"""

    def __init__(self, points, regions, fit):
        self.p = sorted(points)
        d = []
        for r in regions:   # each line's strongest component against the survey's top near it
            cs = fit.get(r.name, [])
            if cs:
                c = max(cs, key=lambda q: q["height"])["centre"]
                near = [q for q in self.p if abs(q[0] - c) <= 6]
                if near:
                    d.append(c - max(near, key=lambda q: q[1])[0])
        d.sort()
        s = 0.0 if not d else (d[(len(d) - 1) // 2] + d[len(d) // 2]) / 2
        self.p = [(b + s, y) for b, y in self.p]
        self.step = (self.p[-1][0] - self.p[0][0]) / (len(self.p) - 1)

    def cut(self, lo, hi):
        return [y for b, y in self.p if lo <= b <= hi]

    def noise(self, lo, hi):
        """scatter of the points themselves: median of the second differences, ±40 eV around"""
        y = self.cut(lo - 40, hi + 40)
        d = sorted(abs(y[i - 1] - 2 * y[i] + y[i + 1]) for i in range(1, len(y) - 1))
        return d[len(d) // 2] / (0.6745 * 6 ** 0.5) if d else 0.0

    @staticmethod
    def net(y):
        """the sum above a Shirley background whose ends are the means of three points"""
        n = len(y)
        a, b = sum(y[:3]) / 3, sum(y[-3:]) / 3
        bg = [a + (b - a) * i / (n - 1) for i in range(n)]
        if b > a:
            for _ in range(30):
                run, cum = 0.0, []
                for i in range(n):
                    run += max(0.0, y[i] - bg[i])
                    cum.append(run)
                if run <= 0:
                    break
                bg = [a + (b - a) * c / run for c in cum]
        return sum(y[i] - bg[i] for i in range(n))

    def covers(self, lo, hi):
        """the whole window, both background ends included: a part of it says nothing about the rest"""
        return bool(self.p) and self.p[0][0] <= lo + self.step / 2 and self.p[-1][0] >= hi - self.step / 2

    def area(self, lo, hi):
        """(area above a Shirley background, its standard deviation)"""
        if not self.covers(lo, hi):
            return 0.0, 0.0
        y = self.cut(lo, hi)
        if len(y) < 8:
            return 0.0, 0.0
        return self.net(y) * self.step, self.area_sigma(lo, hi)

    def area_sigma(self, lo, hi):
        """the standard deviation of that area with the noise of the background's ends: they are taken from the same points, so
        each point's weight in the area is found by moving it (a straight background: -n/6 + 1 for the six end points)"""
        if not self.covers(lo, hi):
            return 0.0
        y, s = self.cut(lo, hi), self.noise(lo, hi)
        if len(y) < 8 or not s > 0:
            return 0.0
        var = 0.0
        for i, y0 in enumerate(y):
            y[i] = y0 + s
            up = self.net(y)
            y[i] = y0 - s
            down = self.net(y)
            y[i] = y0
            var += ((up - down) / (2 * s)) ** 2
        return s * var ** 0.5 * self.step

    def flat(self, lo, hi):
        """(area above the level on the low-energy side, its noise)"""
        y = self.cut(lo, hi)
        if len(y) < 4:
            return 0.0, 0.0
        base = sum(y[:3]) / 3
        return sum(v - base for v in y) * self.step, self.noise(lo, hi) * len(y) ** 0.5 * self.step

    def top(self, lo, hi):
        """energy of the highest point (mean of three): a peak outside the element's range is another element's"""
        i = [k for k in range(1, len(self.p) - 1) if lo <= self.p[k][0] <= hi]
        return self.p[max(i, key=lambda k: self.p[k - 1][1] + self.p[k][1] + self.p[k + 1][1])][0] if i else -1.0

    def edge(self, lo, hi):
        """the sharp rise on the low-energy side of a photoelectron peak, above the slope before it, when the signal
        falls again behind the peak; broad Auger and energy-loss humps rise slowly and give nothing. 0: none"""
        best, s = 0.0, self.noise(lo, hi)
        w = lambda c, h: (lambda v: sum(v) / len(v) if v else None)(self.cut(c - h, c + h))
        b = lo - 4
        while b <= hi:
            q = [w(b - 6, 1.01), w(b, 0.51), w(b + 3.5, 1.01)]
            if None not in q and q[1] > 0:
                r = q[2] - q[1] - max(0.0, (q[1] - q[0]) / 6 * 3.5)
                back = [v for v in (w(b + k, 1.01) for k in (8, 10, 12)) if v is not None]
                if r > best and r > 8 * s and r > 0.03 * q[1] and back and min(back) < q[2] - 0.25 * r and lo - 1 <= self.top(b, b + 7) <= hi + 1:
                    best = r
            b += 0.5
        return best


NO_GAP = {"own": 0.0, "whole": 1.0, "all": 0.0, "here": 0.0, "away": 0.0, "be_here": None, "be_away": None}


def gap_of(r, comps, b0, b1):
    """the signal the fit leaves out: all of it relative to the fitted area, what of it lies where another line falls
    (b0-b1), and the largest piece elsewhere"""
    g, own, top = dict(NO_GAP), sum(c["area"] for c in comps), 0.0
    g["own"] = sum(c["area_t"] for c in comps)   # the fitted area, transmission taken out
    if not own > 0:
        return g
    for be, area, _ in r.lumps():
        a = area / own
        g["all"] += a
        if b0 - 0.5 <= be <= b1 + 2:   # chemistry and the 3p1/2 part put it higher, not lower
            g["here"] += a
            if a > top:
                top, g["be_here"] = a, be
        elif a > g["away"]:
            g["away"], g["be_away"] = a, be
    g["whole"] = 1 + g["all"]
    return g


def tens(lo, hi):
    """a share as it is said: outward to whole tens of a percent"""
    return math.floor(10 * min(lo, 1.0) + 1e-9) * 10, math.ceil(10 * min(hi, 1.0) - 1e-9) * 10


def amount_range(lo, hi):
    lo, hi = min(lo, hi), max(lo, hi)
    f = (lambda v: f"{v:.0f}") if hi >= 9.95 else f1
    return "less than 0.1 at.%" if hi < 0.05 else f"up to {f(hi)} at.%" if lo < 0.05 else f"about {f(hi)} at.%" if f(lo) == f(hi) else f"about {f(lo)}–{f(hi)} at.%"


def percent_range(lo, hi):
    a, b = tens(lo, hi)
    if a >= 90:
        return "most or all"
    if a < 10:
        return "up to all" if b >= 100 else f"up to about {b} %"
    return f"about {a} % or more" if b >= 100 else f"about {a}–{b} %"


def line_energy(regions, fit, line):
    """mean binding energy (eV), by area"""
    v = [(c["area"], c["centre"]) for r in regions if r.name == x.base(r.name) for c in fit.get(r.name, []) if x.orbital(c["name"], r.name) == line and c["area"] > 0]
    return sum(a * e for a, e in v) / sum(a for a, _ in v)


def line_ranks(regions, fit, out, labels, survey):
    """{line: 0, 1 (check) or 2 (do not use)}: how good each line is by itself, without what depends on the amounts or on a table"""
    fit1 = {n: c for n, c in fit.items() if not re.search(r" \(\d+\)$", n)}
    plain = [f for f in out if topic(f[2]) not in ("table", "quant", "stoichiometry", "unsupported", "oxide")]
    return {r["line"]: {"no": 2, "check": 1}.get(r["level"], 0) for r in assess("", regions, fit1, fit, plain, labels, survey, None)["totals"]}


def overlap_ends(at, terms, only=None):
    """the corrected composition, [lowest, highest] of each line over every combination of the ends of independent overlaps and
    where the shares of one line add to 1 (each term's share and signal per atom stay together; the at.% is monotonic in each
    share where a line's shares add to less than 1 and where they add to more, not across, so the extremes lie there).
    terms: (line, main, shares[2], signal per atom[2], whole, times, acquired); only: this line alone corrected"""
    use = [q for q in terms if not only or q[0] == only]
    n = min(len(use), 16)
    out = {}

    def evaluate(s, t):
        comp = {l: v for l, v in at.items() if v is not None and math.isfinite(v)}
        much = {}
        for q, v in zip(use, s):
            much[q[0]] = much.get(q[0], 0.0) + v
        part = [v / max(1.0, much[q[0]]) for q, v in zip(use, s)]   # no more than the whole line
        total = {}
        for q, p in zip(use, part):
            total[q[0]] = total.get(q[0], 0.0) + p
        for q, tq, p in zip(use, t, part):
            l, main, _, _, w, times, acquired = q
            comp[l] = at[l] * w * (1 - total[l])
            if not acquired:   # not acquired: its atoms, from the share and the signal per atom
                comp[main] = p * at[l] * w / tq
            elif times > 1 and main in at:   # one peak of the doublet: all of Ni (when Ni 2p counts, not Ni 3s)
                comp[main] = at[main] * times
        whole = sum(comp.values())
        for l, v in comp.items():
            v = 100 * v / whole if whole > 0 else 0.0
            o = out.setdefault(l, [v, v])
            o[0], o[1] = min(o[0], v), max(o[1], v)

    for mask in range(1 << n):
        k = [(mask >> min(j, n - 1)) & 1 if n else 0 for j in range(len(use))]
        s = [q[2][e] for q, e in zip(use, k)]
        t = [q[3][e] for q, e in zip(use, k)]
        evaluate(s, t)
        for j, q in enumerate(use):   # this term takes what the others on its line leave of 1, when that lies within its range
            rest = 1.0 - sum(v for i, (r, v) in enumerate(zip(use, s)) if i != j and r[0] == q[0])
            if rest == s[j] or not min(q[2]) < rest < max(q[2]):
                continue
            for tj in q[3]:
                evaluate(s[:j] + [rest] + s[j + 1:], t[:j] + [tj] + t[j + 1:])
    return out


def overlap_shares(terms):
    """each term's share of its line, [lowest, highest], with the other terms on that line anywhere within their ranges: lowest at
    its own lowest share with the others at their highest, highest the other way round (together no more than the whole line)"""
    out = []
    for j, q in enumerate(terms):
        lo = q[2][0] + sum(r[2][1] for i, r in enumerate(terms) if i != j and r[0] == q[0])
        hi = q[2][1] + sum(r[2][0] for i, r in enumerate(terms) if i != j and r[0] == q[0])
        out.append((q[2][0] / max(1.0, lo), q[2][1] / max(1.0, hi)))
    return out


def assess(sample, regions, fit1, fit, out, labels, survey, table, counted={}):
    marks, rows, whole_f = [], {}, {**x.FACILITY, **x.RSF}   # whole_f: where the signal is the whole doublet (survey, a completed area)
    order = {"Stop": 0, "Warning": 1, "Note": 2}
    found = sorted(((f, topic(f[2])) for f in out), key=lambda q: (order[q[0][0]], q[0][1], q[1], q[0][2]))
    full = lambda f: f"{f[2]}\nWhat to do: {f[3]}"

    def mark(place, level, line, text, details, topic, **k):
        marks.append({"place": place, "level": level, "line": line, "component": "", "partner": "", "distance": None, "from": None,
                      "to": None, "element": "", "other": "", "share": "", "basis": "", "todo": "", "text": text, "details": details, "topic": topic, **k})

    names = [r.name for r in regions]
    measured = {o.split()[0] for r in regions for c in fit.get(r.name, []) for o in [x.orbital(c["name"], r.name)] if o[-1] in "spdf"} | {n.split()[0] for n in names}
    first = [r for r in regions if r.name == x.base(r.name)]
    areas = x.line_areas(first, fit)
    alone_set = x.alone_lines(first, fit, whole_f)   # measured as their first line alone: that line's own factor
    rsf = x.sample_factors(first, fit, whole_f)
    amounts_of = {l: a / rsf[l] for l, a in areas.items() if l in rsf and a > 0}
    tot = sum(v for l, v in amounts_of.items() if x.is_counted(counted, l))
    at = {l: v for l, v in x.quantify(areas, rsf, counted).items() if x.is_counted(counted, l)}
    # the second lines of an element: their at.% if they counted in place of the other
    alone = {l: 100 * v / (tot - amounts_of[counted[l.split()[0]]] + v) for l, v in sorted(amounts_of.items()) if not x.is_counted(counted, l)}
    have = x.table_atpct(table) if table else {}
    for l in sorted(set(areas) | set(have)):
        if areas.get(l, 0) > 0 or l in have:
            rows[l] = {"line": l, "at": at.get(l), "table": have.get(l), "level": "ok", "text": "No problem found.", "details": "", "topic": "",
                       "effect": 0.0, "answer": "", "todo": ""}
            if note := x.factor_note(l, rsf, alone_set):
                rows[l]["factor"] = note
            if l in alone:
                rows[l].update(at_alone=alone[l], counted_from=counted[l.split()[0]])

    def row(line, level, text, details, topic, effect=0.0, answer="", todo=""):
        """the worst mark of a total is shown, the others go to its details"""
        r = rows.setdefault(line, {"line": line, "at": None, "table": have.get(line), "level": "ok", "text": "", "details": "", "topic": "",
                                   "effect": 0.0, "answer": "", "todo": ""})
        if RANK[level] > RANK[r["level"]]:
            details = "\n\n".join(d for d in (details, r["details"]) if d)
            r.update(level=level, text=text, topic=topic, answer=answer, todo=todo)
        else:
            details = "\n\n".join(d for d in (r["details"], details) if d)
        r["details"], r["effect"] = details, max(r["effect"], math.floor(effect * 1e6 + 0.5) / 1e6)

    lad = x.ladder_test(fit1)   # first scans only
    sure = bool(lad and lad["sure"])
    lad_f = next((f for f, t in found if t == "charging" and "addering" in f[2]), None)

    # the survey: elements seen but not measured
    # only a survey over all the lines that matter clears a sample: from Li 1s to the end of Fe 2p
    whole_survey = len(survey) > 50 and min(p[0] for p in survey) <= 49 and max(p[0] for p in survey) >= 735
    sv = Survey(survey, first, fit) if whole_survey else None
    seen, edges, est = {}, {}, {}
    labelled = {}
    for l in labels:
        for w in l.split(" + "):
            el = w.split()[0] if w.split() else ""
            if el in x.ELEMENTS and re.match(r"[A-Z][a-z]?( traces\b| \d[spdf]\b| [KLM]{3}\b|$)", w.strip()):
                labelled.setdefault(el, l.strip())
    # the rough amounts always from the same factors, so that the window and the report give the same value whatever the
    # factors in use (P 2p differs between the published and the instrument's table: 1.50 became "1" in one, "2" in the other)
    rough = {**whole_f, **x.PUBLISHED_RSF, **x.FACILITY}
    total, share, crowded = 0.0, 0.0, set()
    if sv:
        for l, lo, hi, wide, _ in SURVEY:
            if l in areas and l in rough and x.is_counted(counted, l):
                total += max(0.0, sv.area(lo - 4, hi + wide)[0]) / rough[l]
                share += at.get(l, 0.0)
        if share > 30:
            total *= 100 / share   # the measured elements whose lines are not in the list
        room = -sum(v * CHARGE.get(l.split()[0], 0) for l, v in sorted(at.items()))   # anion charge the measured cations leave, per 100 atoms
        for l, lo, hi, wide, rivals in SURVEY:
            el = l.split()[0]
            e = sv.edge(lo, hi)
            edges[el] = e
            if el in measured:
                continue
            end = NEXT[l][1] if l in NEXT and NEXT[l][0] in measured else hi + wide
            a, na = sv.area(lo - 4, end)
            under0, under1, weak = 0.0, 0.0, []   # what weak lines of other elements give here
            for e2, _, s, p0, p1, m0, m1, mw in WEAK.get(l, []):
                if e2 in measured or e2 in labelled or sv.edge(m0, m1) > 0:
                    am = s * max(0.0, sv.area(m0 - 4, m1 + mw)[0])
                    under0, under1 = under0 + p0 * am, under1 + p1 * am * ((1486.6 - lo) / (1486.6 - m0)) ** 0.75
                    weak.append(e2)
            if weak:
                a, na = sv.flat(lo - 4, hi)   # their peaks lie on the high-energy side: no background can be taken there
            rival = [r for r in rivals.split() if r in measured or r in labelled]
            clear = a > 5 * na and (e > 0 or el in labelled)
            if clear and weak and a - under0 <= 5 * na:   # the other elements' lines explain the peak
                clear = False
            unsure = clear and bool(weak) and a - under1 <= max(5 * na, 0.3 * a)
            if clear:
                a = max(0.0, a - (under0 + under1) / 2)
            if clear and el not in labelled and rival:
                if (el not in ("Fe", "Mn", "Co") or "Li 1s" not in areas) and (el != "Ni" or "Mn 2p" not in areas):
                    continue   # the rivals explain it; it matters only where it could hide under Li 1s, or Ni LMM under Mn 2p
                seen[el] = (l, "maybe", rival)
            elif clear:
                v = a / rough[l] / total * 100 if total > 0 and l in rough else 0.0   # atoms per 100 measured
                if el == "Li" and v > 20 and v > 2 * max(0.0, room):
                    crowded.add(el)   # so much Li has no anions
                seen[el] = (l, "maybe" if "?" in labelled.get(el, "") or unsure or el in crowded else "seen", rival + [q for q in weak if q not in rival])
            elif el in labelled:
                seen[el] = (l, "label", rival)
            if clear and total > 0 and l in rough and a > 0 and el not in crowded:
                est[el] = a / rough[l]
        whole = total + sum(est.values())   # every element seen but not measured belongs to the whole
        est = {el: 100 * v / whole for el, v in est.items()}
    for el in sorted(labelled):
        if el not in measured and el not in seen:
            seen[el] = (next((l for l, *_ in SURVEY if l.split()[0] == el), el), "label", [])

    # lines of one element under another's
    none = {f[1].split()[0] for f, t in found if t == "detection"} - {x.orbital(c["name"], r.name).split()[0] for r in regions for c in fit.get(r.name, [])}   # scanned, nothing found
    unknown_overlap, present = [], (measured - none) | set(labelled) | {e for e, v in seen.items() if v[1] != "label"}
    regs, by_line = {r.name: r for r in first}, {}   # by_line: every first scan of a line (region_line): a scan named 'Mn 2p 3/2' is Mn 2p's
    for r in first:
        by_line.setdefault(x.region_line(r.name), []).append(r)
    for line, rs in by_line.items():   # the same whatever the order of the scans: the one named as the line first, then by name
        rs.sort(key=lambda r: (r.name != line, r.name))

    def scans_at(line, b0, b1, fitted=True):
        """every scan of the line (fitted: with components) whose fitted points reach from b0 to b1, in that order (as scansAt in C++)"""
        return [r for r in by_line.get(line, []) if r.fitted and (fit.get(r.name) or not fitted)
                and not (b1 < min(r.be[i] for i in r.fitted) or b0 > max(r.be[i] for i in r.fitted))]
    for el in ("Ni", "Co"):   # a scan of its 2p in which the fit found only other lines (F KLL)
        if fit.get(el + " 2p") and areas.get(el + " 2p", 0) <= 0 and el not in labelled and el not in seen:
            present.discard(el)
    causes_missing, taken = set(), []   # taken: (element, its 3p line, main line, shares at the two ends, signal per atom relative to the line's at each,
    # does it count, the line, the line's whole signal relative to the fitted)
    under, explained = {}, {}   # line -> [(the other line in it, from, to, its largest area)]: signal missing there is explained by it
    rays = x.xrays(regions)
    rays_said = "" if rays == "Al" else "Place for Al Kα X-rays. X-ray source not given in the file. "
    ni_open = areas.get("Ni 2p", 0) > 0 and {"Ni", "F"} <= present and rays not in ("Mg", "other")   # part of Ni 2p may be F KLL: no corrected at.% for any element
    if ni_open and "Ni 2p" in by_line:   # unless the scan at its energies has a component for it, or no scan reaches them; a scan elsewhere says nothing
        _, f0, f1_ = BANDS["F", "Ni 2p"]
        ni_open = any("F KLL" not in q.others and not any(x.orbital(c["name"], "Ni 2p") == "F KLL" for c in fit.get(q.name, []))
                      for q in scans_at("Ni 2p", f0, f1_, False))   # open while one scan reaching them has no component for it
    doubted = set()   # lines of which that has been said
    for (el, line), (other, b0, b1) in BANDS.items():
        # every scan of the line that reaches the band, whatever their order: the first in which the fit has no component
        # for it (or has it in its own background) is looked at; none such: nothing to say
        r = next((q for q in scans_at(line, b0, b1 + (2 if other == "Ni 3p" and line == "Al 2p" else 0))
                  if other in q.others or not any(x.orbital(c["name"], line) == other for c in fit.get(q.name, []))), None)
        if not r or el not in present or el == line.split()[0]:
            continue
        comps = fit[r.name]
        record = r.others.get(other)   # our own fit: this line was fitted and is in the background
        lmm, main = other.endswith("LMM"), el + " 2p"
        if (lmm or other.endswith("KLL")) and rays in ("Mg", "other"):
            continue   # the Auger line lies elsewhere
        known = el in SIGMA and not (lmm and line != "Mn 2p")   # its share can be calculated from 2p
        whole_main, half, times = areas.get(main, 0), False, 1.0
        first_only = whole_main > 0 and main in alone_set and main in rsf   # only its first line measured (the rule of the factors)
        if first_only:   # completed to both by the factors; its at.% is whole already
            half, times = True, x.completion(main, whole_f)
            whole_main *= times
        elif el in HALVES and whole_main > 0:   # a scan or fit of one peak of the doublet only: the other from the cross-sections (as in 0.3.5)
            side = [c["centre"] for q in first for c in fit.get(q.name, []) if x.orbital(c["name"], q.name) == main and c["area"] > 0]
            low, high, middle, apart = HALVES[el]
            half = max(side) - min(side) < apart
            if half:
                times = (low + high) / (high if min(side) < middle else low)
                whole_main *= times
        if record and r.doubt and line not in doubted and areas.get(line, 0) > 0:   # said once for all of them
            doubted.add(line)
            who = [o for (_, l), (o, *_) in BANDS.items() if l == line and o in r.others]   # those that lie under this line, in one order
            e0 = line.split()[0]
            text = f"{join(who)} alone {'fit' if len(who) > 1 else 'fits'} the signal about as well. There may be no {e0}."
            details = f"{text}\nWhat to do: Do not report {e0} from this line."
            mark("band", "check", line, text, details, "overlap", element=el, other=other, todo=f"Do not report {e0} from this line.", **{"from": b0, "to": b1})
            row(line, "check", "Check: " + text, details, "overlap", at.get(line) or 0, text, f"leave out {e0}")
        if record and (not known or not areas.get(line, 0) > 0):
            continue   # nothing to compare
        if lmm and not known:
            _, m0, m1, wide, _ = next(q for q in SURVEY if q[0] == main)
            _, l0, l1, over, _ = next(q for q in SURVEY if q[0] == line)
            if whole_main > 0:
                if LMM_FE * whole_main < 0.05 * areas.get(line, 0):
                    continue
            elif sv and LMM_FE * sv.area(m0 - 4, m1 + wide)[0] < 0.05 * sv.area(l0 - 4, l1 + over)[0]:
                continue
        done = 0.0   # what of it the fit has
        share, how = None, ""
        shape = f" The Li value also depends on the assumed shape of {other}." if line.split()[0] == "Li" and other.endswith("3p") else ""
        al = line in ("Al 2p", "Mn 2p")   # here the other line lies beside the peak, where a fit leaves it out
        far = other == "Ni 3p"   # beside the line, not under it: only its tail counts
        gap = gap_of(r, comps, b0, b1 - 1.5 if far else b1) if al or far else NO_GAP
        fraction, soft = (1.0, 1.0), False
        if other == "Cu 3p" and "Ni" in present:
            gap["whole"] -= gap_of(r, comps, 67.0, 69.5)["here"]   # that is Ni 3p, not Al
        if far:
            gap["whole"] -= gap["here"]   # Ni 3p left out of the fit does no harm
            own = [c["centre"] for c in comps if x.orbital(c["name"], line) == line and c["area"] > 0]
            if own:
                fraction = ni3p(min(own) - 1, True) if al else ni3p(max(own) + 1, False)
        if known and areas.get(line, 0) > 0:
            s2, s3, e2, e3 = SIGMA[el]
            r0 = s3 / s2
            r1 = r0 * ((1486.6 - e3) / (1486.6 - e2)) ** 0.75
            if lmm:
                r0, r1 = LMM
            if areas.get(main, 0) > 0:
                soft = el == "Ni" and ni_open   # F KLL counted as Ni 2p
                if record:
                    area, err = record
                    err = min(2 * err, area) if err is not None else 0.0
                    if area + err >= r0 * whole_main / APART and area - err <= (3 if far else APART) * r1 * whole_main:
                        continue   # as the 2p line says; Ni 3p up to 3 times, see below
                    if area > r1 * whole_main:   # too much: signal of this line may be counted there
                        text = f"{other} in the fit is larger than {main} allows. Part of it may be {line.split()[0]}."
                        todo = f"fit {other} in {line}{with_what(other, line)}"
                        details = f"{text}\nWhat to do: {todo[0].upper() + todo[1:]}."
                        mark("band", "check", line, text, details, "overlap", element=el, other=other, basis=f"Estimated from the measured {main}.", todo=todo[0].upper() + todo[1:] + ".", **{"from": b0, "to": b1})
                        row(line, "check", "Check: " + text, details, "overlap", (at.get(line) or 0) * min(1.0, (area - r1 * whole_main) / areas[line]), text, todo)
                        continue
                    done = area   # too little: the rest may be in this line
                share, how = (max(0.0, r0 * whole_main - done) / (areas[line] * gap["whole"]), (r1 * whole_main - done) / (areas[line] * gap["whole"])), f"the measured {main}" + (" (one peak of the doublet, completed to both)" if half else "")
            elif record:
                continue   # nothing to compare
            elif sv and seen.get(el, ("", ""))[1] in ("seen", "maybe"):
                _, m0, m1, wide, _ = next(q for q in SURVEY if q[0] == main)
                a, _ = sv.area(m0 - 4, m1 + wide)
                own, no = sv.area(630.0, 661.0) if lmm else sv.area(71.0 if far else 68.0, 82.0) if al else sv.area(48.0, 62.0)
                if own > 5 * no and a > 0:
                    sure_part = 0.0 if seen[el][1] == "maybe" else edges[el] * 1.06 * 2.5 * 1.5
                    share = (r0 * min(a, sure_part) / own, r1 * a / own)
                    how = f"{main} in the survey"
        if far:   # signal left out of the fit below 71.5 eV is Ni 3p, up to 3 times the upper value: a layer on top weakens Ni 2p more
            if share and (whole_main > 0 or seen[el][1] == "seen"):
                under.setdefault(line, []).append((other, b0, b1 - 1.5, 3 * share[1] * areas[line] * gap["whole"] + 2 * done))   # docs/rsf.md; less what the fit has
            if fraction[1] < 0.02:
                continue   # the line's own peaks are too far from it
        if share and (far or soft):
            share = (0.0 if soft else share[0] * fraction[0], share[1] * fraction[1])
        if share:
            rng = percent_range(*share)
            if not soft and (not far or whole_main > 0):   # with F KLL in Ni 2p the amount of Ni is open too; the tail of Ni 3p alone says little about it
                taken.append((el, other, main, [q / 100 if q >= 10 else 0.0 for q in tens(*share)], [r * (rsf[main] * times if first_only else whole_f[main]) / rsf[line] * v for r, v in zip((r0, r1), fraction)], share[1] > 0.05, line, gap["whole"], times if el == "Ni" and not first_only else 1.0))   # a 2p3/2 measured alone is in the at.% whole already (its own factor)
            details = (f"{other} lies at {b0:.0f}–{b1:.0f} eV. {rng[0].upper() + rng[1:]} of the {line} signal may be {el}, estimated from {how} ({other} is {100 * r0:.0f}–{100 * r1:.0f} % as strong as {main}). "
                       + (f"Lines of {join(v)} lie under {main} in the survey: highest value too high." if (v := (seen.get(el) or ("", "", []))[2])
                          else "Ni 2p may contain F KLL: share possibly lower." if soft
                          else f"{other} in the fit is smaller than {main} gives." if record
                          else "Place for Al Kα X-rays; source not given in the file." if lmm and rays_said
                          else f"Unfitted signal near {f1(gap['be_here'])} eV can be {other}." if gap["here"] > 0 and share[1] > 0.05
                          else f"Only the {'high' if al else 'low'}-energy side of {other} reaches {line}." if far
                          else "A thin layer on top raises the share.")
                       + f"\nWhat to do: {'' if areas.get(main, 0) > 0 else f'Measure {main}, then '}{'F' if areas.get(main, 0) > 0 else 'f'}it {other} in {line}{with_what(other, line)}.{shape}")
            basis = f"Estimated from {how}." + (" Ni 2p may contain F KLL: share possibly lower." if soft else "") + (f" Lines of {join(v)} lie under {main} there too: highest value too high." if v else "")
            level = "no" if share[1] > 0.25 else "check" if share[1] > 0.05 else "ok"
            if level == "no" and seen.get(el, ("", ""))[1] == "maybe":
                level = "check"
            if al and not far and level != "ok" and (areas.get(main, 0) > 0 or seen[el][1] == "seen"):
                under.setdefault(line, []).append((other, b0, b1, share[1] * areas[line] * gap["whole"]))
            size = f"{rng} of the {line} signal may be {el}"
        else:
            level = "check" if other != "Fe 3p" else "no"
            rng = ""
            size = f"an unknown share of the {line} signal may be {el}"
            details = (f"{other} lies at {b0:.0f}–{b1:.0f} eV. Share of the {line} signal unknown"
                       + (f": no ratio to another line of {el} is known" if lmm and not known else ": not calculable from another line of " + el if not known else f": no usable {el} 2p signal") + "."
                       + (" " + rays_said.strip() if lmm and rays_said else "") + "\n"
                       + f"What to do: {f'Measure {el} 2p, then f' if known else 'F'}it {other} in {line}{with_what(other, line) if lmm else ''}.")
            basis = f"Unknown: no usable {el} 2p signal." if known else f"Unknown: no ratio to another line of {el} is known." if lmm else f"Unknown: not calculable from another line of {el}."
            unknown_overlap.append(f"how much of {line} is {other}")
        if level == "ok":
            row(line, "ok", "", details, "overlap")
            continue
        mark("band", level, line, f"{other} falls here: " + (f"{rng} of the signal." if rng else "its share is unknown."), details,
             "overlap", element=el, other=other, share=rng, basis=basis,
             todo=("Fit " if areas.get(main, 0) > 0 or not known else f"Measure {main}, then fit ") + f"{other} in {line}"
                  + (with_what(other, line) if known or lmm else "") + "." + shape, **{"from": b0, "to": b1})
        for c in comps:
            if b0 - 0.5 <= c["centre"] <= b1 + 0.5:
                mark("component", level, line, f"{line.split()[0]}, {el} or both.", details, "overlap", component=c["name"], element=el)
        row(line, level, ("Do not use: " if level == "no" else "Check: ") + size + ".", details, "overlap",
            (at.get(line) or 0) * (min(1.0, share[1]) if share else 0.5),
            f"{el} {'is' if el in measured else 'may be' if seen.get(el, ('', ''))[1] in ('maybe', 'label') else 'is probably'} present and overlaps {line}: {size}.",
            f"measure {el} 2p too" if areas.get(main, 0) <= 0 and known else f"fit {other} in {line}" + (with_what(other, line) if al or lmm else ""))
        if el not in measured:
            causes_missing.add(el)

    # the composition with the overlapping 3p lines taken out of Li 1s and Al 2p, at the two ends of the shares: each end adds to 100
    ends, counts = {}, [q for q in taken if q[5] and (at.get(q[6]) or 0.0) > 0 and not ni_open]
    terms = [(l, main, q[3], t, w, times if areas.get(main, 0) > 0 else 1.0, areas.get(main, 0) > 0 or any(o.split()[0] == main.split()[0] for o in at))
             for q in counts for (_, _, main, _, t, _, l, w, times) in [q]]

    def compose(only=None):
        return overlap_ends(at, terms, only)
    if counts:
        ends = compose()
    for line in ("Al 2p", "Mn 2p"):
        others = [q[1] for q in counts if q[6] == line]
        if not others:
            continue
        left, todo = f"Without {join(others)}, {line.split()[0]} is {amount_range(*compose(line)[line])} (all other signal counted as {line.split()[0]}).", "\nWhat to do: "
        for m in marks:
            if m["line"] == line and m["topic"] == "overlap":
                m["details"] = m["details"].replace(todo, " " + left + todo)
                if m["place"] == "band":
                    m["basis"] += " " + left
        if line in rows:
            rows[line]["details"] = rows[line]["details"].replace(todo, " " + left + todo)   # only the overlap's text is there yet

    for el in sorted(seen):
        l, how, rival = seen[el]
        e = est.get(el)
        amount = None if e is None else "less than 1 at.%" if e < 1 else f"roughly {e:.0f} at.%" if e < 10 else f"roughly {10 * math.floor(e / 10 + 0.5)} at.%"
        trace, enough = "trace" in labelled.get(el, ""), ""
        if l in ends:   # the amount from the same estimate as the share of the overlapped line, both ends in the corrected composition
            amount = amount_range(*ends[l])
            band = next(m for m in marks if m["place"] == "band" and m["element"] == el and m["share"])
            enough = f" Enough to explain {band['share'].removeprefix('about ')} of the {band['line']} signal."
        words = {"seen": f"{el} seen in the survey, not measured.", "maybe": f"{el} may be in the survey" + (f". Lines of {join(rival)} lie there too." if rival else "."),
                 "label": f"{el} labelled in the survey, signal not clear."}[how]
        details = (words + (f" Label: \"{labelled[el]}\"." if el in labelled else "")
                   + (f" Estimated amount: {amount} from the survey, uncertain by a factor of two or more.{enough}" if amount else " Peak too large for the other elements found. Part of it may not be Li." if el in crowded else " The amount is unknown.")
                   + (f" Lines of {join(rival)} lie there too: possibly less." if rival and how == "seen" else "")
                   + (" Li signal is weak: a small peak can be much Li." if el == "Li" else "")
                   + f"\nWhat to do: Measure {l}.")
        big = e >= 2 if e is not None else not trace
        eff = 0.0 if not big else e if e is not None else 1.0
        lev = "check"
        mark("survey", lev, l, words, details, "overlap" if el in causes_missing else "survey", element=el,
             **next(({"from": k[1], "to": k[2]} for k in SURVEY if k[0] == l), {}))
        row(l, lev, {"seen": f"Not measured: seen in the survey{f', {amount}' if amount else ''}.{enough}", "maybe": f"Not measured: may be in the survey{f', {amount}' if amount else ''}.{enough}",
                     "label": "Not measured: labelled in the survey, signal not clear."}[how], details, "survey", eff if how != "maybe" or el in labelled else 0.0,
            f"{el} was not measured but {'is seen' if how == 'seen' else 'may be' if how == 'maybe' else 'is labelled'} in the survey"
            + (f" ({amount})" if amount else "") + "." if big else "", f"measure {l} too")

    # findings -> effect on amounts (rows) and species (line marks)
    lines = {}   # line -> [(rank in the line, level, text, details, topic, phrase)]
    hit = set(lad["hit"]) if sure else set()
    all_rows, repeat = row, False

    def row(line, *a, **k):   # the amounts come from first scans: a fault of a repeat stays on the repeat
        if not repeat:
            all_rows(line, *a, **k)
    extra, refit = [], []
    for f, t in found:
        level, where, what, todo = f
        repeat = x.base(where) != where or where in fit and where not in fit1
        line = where
        comps = fit.get(where, [])
        orb = x.base(where)
        net = max(at.get(orb) or 0, 0)
        if t == "unfitted":
            if "Not fitted, but" in what:
                # the size of the peak as this element, in the amounts of the others
                r, e = next((q for q in regions if q.name == where), None), None
                whole = sum(a / rsf[l] for l, a in areas.items() if l in rsf and a > 0 and x.is_counted(counted, l))
                if r and orb in rsf and whole > 0:
                    tr = [v for v in (r.trans or []) if v]
                    a = sum(q[1] for q in r.lumps()) / (sum(tr) / len(tr) if tr else 1.0) / rsf[orb]
                    e = 100 * a / (whole + a)
                small = e is not None and e < 1
                # the element is counted from another line: nothing is missing from the amounts
                other = max((l for l in at if l != orb and l.split()[0] == orb.split()[0]), default="") if e is not None else ""
                if other:
                    row(orb, "check", f"Check: clear peak not fitted. {orb.split()[0]} is counted from {other}.", full(f), t)
                else:
                    row(orb, "check", "Not in the percentages: clear peak not fitted" + (", less than 1 at.%." if small else "."), full(f), t, e if e is not None else 2.0, f"{orb} holds a clear peak, not fitted.", f"fit {orb}")
                lines.setdefault(line, []).append((2, "check", "Clear peak not fitted.", full(f), t, "a peak was not fitted in {}"))
                refit.append((0, where))
                continue
            p, be = float(what.split(" %")[0]), re.search(r"\(at (-?[\d.]+) eV", what).group(1)
            det, r = full(f), next((q for q in regions if q.name == where), None)
            # said by the overlap already; only what those lines cannot explain is still missing
            there = [(q, gap_of(r, comps, q[1], q[2])) for q in under.get(orb, []) if not any(x.orbital(c["name"], where) == q[0] for c in comps)] if r else []
            there = [(q, g) for q, g in there if g["here"] > 0]
            if there:
                own, every = there[0][1]["own"], there[0][1]["all"]
                left = [(g["here"] - min(g["here"], q[3] / own if own > 0 else 0.0), g["be_here"]) for q, g in there]
                away = [(g["away"], g["be_away"]) for _, g in there if g["be_away"] is not None and not any(q[1] - 0.5 <= g["be_away"] <= q[2] + 2 for q, _ in there)]
                other = join([q[0] for q, _ in there])
                u = every - sum(g["here"] for _, g in there) + sum(v for v, _ in left)
                rest = math.floor(100 * u / (1 + u) + 0.5)   # of the signal without those lines
                near = max(there, key=lambda q: q[1]["here"])[1]["be_here"]
                if rest <= 8:
                    explained[line] = f"{other} can explain the unfitted signal near {f1(near)} eV."
                    continue
                p, be = rest, f1(max(left + away, key=lambda q: q[0])[1])
                explained[line] = f"{other} explains only part of the unfitted signal: {p:.0f} % still missing, near {be} eV."
                det = f"Apart from {other}, {p:.0f} % of the signal is not in the fit.\n{det}"
            big = p >= 25
            row(orb, "no" if big else "check", ("Do not use: " if big else "Check: ") + f"{p:.0f} % of the signal is not in the fit. Too low if that is {orb.split()[0]}.", det, t,
                net * p / (100 - p) if p < 100 else 100.0, f"{p:.0f} % of the {orb} signal is not in the fit.", f"refit {orb} near {be} eV")
            lines.setdefault(line, []).append((2, "check", f"{p:.0f} % of the signal is not in the fit, near {be} eV.", det, t, "signal is missing from the fit of {}"))
            refit.append((0, f"{where} near {be} eV"))   # a repeat keeps its name
        elif t == "edge":
            nm = re.match(r"Component (.*) peaks at the edge", what).group(1)
            c = next((q for q in comps if q["name"] == nm), None)
            whole = sum(q["area"] for q in comps)
            sh = c["area"] / whole if c and whole > 0 else 0
            mark("component", "no", line, "Position set by the window, not by the data.", full(f), t, component=nm)
            if sh > 0.05:
                row(orb, "no" if sh > 0.25 else "check", ("Do not use: " if sh > 0.25 else "Check: ") + f"{100 * sh:.0f} % of it is a peak at the edge of the window.", full(f), t,
                    net * sh, f"{100 * sh:.0f} % of {orb} is a peak at the edge of the measured window.", f"refit {orb} without the peak at the edge")
            lines.setdefault(line, []).append((3, "check", "One peak sits at the edge of the measured window.", full(f), t, "a peak sits at the edge of the window in {}"))
            refit.append((1, where))
        elif t == "notchecked":
            row(orb, "check", "Not checked: this line could not be read.", full(f), t, 1.0, f"{orb} could not be checked.", f"export {orb} again")
            lines.setdefault(line, []).append((0, "check", "Not checked: this line could not be read.", full(f), t, "no check was possible in {}"))
        elif t == "alignment" and level != "Note":
            row(orb, "check", "Check: fit not lined up with the data.", full(f), t, 1.0, f"The {orb} fit could not be lined up with the data.", f"export {orb} again")
            lines.setdefault(line, []).append((1, "check", "Fit not lined up with the data.", full(f), t, "fit and data could not be lined up in {}"))
        elif t == "transmission":
            row(orb, "check", "Check: not corrected for the analyser transmission.", full(f), t, 1.0, f"{orb} is not corrected for the analyser transmission.", f"export {orb} again")
        elif t == "weak":
            err = float(re.search(r"±(\d+) %", what).group(1))
            if err > 10:
                row(orb, "check", f"Check: weak signal, ±{err:.0f} % of its area.", full(f), t, net * err / 100, f"{orb} is weak (±{err:.0f} %).", f"count longer on {orb}")
            lines.setdefault(line, []).append((6, "check", "Weak signal: the fit follows the noise.", full(f), t, "the signal is too weak to split into species in {}"))
        elif t == "detection" and not repeat:
            row(orb, "ok", "", full(f), t)
            if rows[orb]["level"] == "ok":
                rows[orb].update(text="Not found: no peak above the noise.", topic=t)
        elif t == "cu":
            for c in comps:
                if 933.5 < c["centre"] < 950:
                    mark("component", "check", line, "Probably not Cu²⁺: its satellites are missing.", full(f), t, component=c["name"])
            lines.setdefault(line, []).append((4, "check", "Probably not Cu²⁺: its satellites are missing.", full(f), t, "Cu²⁺ is not supported: no satellites in {}"))
        elif t in ("components", "doublets"):
            head = what.split("\n")[0].split(".")[0]
            lines.setdefault(line, []).append((5, "check", f"{head}.", full(f), t, ("too many components" if t == "components" else "doublets fitted wrongly") + " in {}"))
            if line not in hit:
                refit.append((2, where))
        elif t == "residual" and level != "Note":
            lines.setdefault(line, []).append((7, "check", "The fit does not follow the data.", full(f), t, "the fit does not follow the data in {}"))
        elif t == "empty":
            lines.setdefault(line, []).append((9, "check", "Some components hold no signal.", full(f), t, "some components are empty in {}"))
        elif t == "table":
            m = re.search(r"([A-Z][a-z]? \d[spdf])(?: \d/\d)?$", where)
            line = m.group(1) if m else where
            if level != "Note":
                lines.setdefault(line, []).append((8, "check", "The table and the fit disagree.", full(f), t, "the table and the fit disagree in {}"))
            else:
                lines.setdefault(line, []).append((10, "ok", "", full(f), t, ""))
        elif t in ("unsupported", "stoichiometry", "oxide") or (t in ("charging", "reference") and where.endswith("charge correction") and level != "Note"):
            if level != "Note":
                sp = where.split()[-1]
                extra.append({"charging": "the lines were charge-corrected by different amounts", "reference": "the table and the files are shifted by different amounts",
                              "unsupported": f"{sp} is named without all its elements"}.get(t, f"the amounts do not fit {sp}"))
                mark("sample", "check", "", what.split("\n")[0], full(f), t, element="" if t in ("charging", "reference") else sp)
        elif t == "quant":
            for l in re.findall(r"([A-Z][a-z]? \d[spdf])(?: table|: against)", what):
                d = abs((have.get(l) or 0) - (at.get(l) or 0))
                row(l, "check", "Check: your table and the fit areas disagree.", full(f), t, d, f"Your table and the fit areas disagree for {l}.",
                    "calculate the table again from the fit areas")

    repeat = False
    for line in explained:   # the misfit is the same signal, unless the fit also lies above the data
        if any(r.name == line and r.fit_above() for r in regions):
            continue
        lines[line] = [q for q in lines.get(line, []) if q[4] != "residual"]
        if not lines[line]:
            del lines[line]

    # components that may be a line of another element, whoever made the fit
    for line, other, lo, hi, split, ratio, lo1, hi1, strong, strong_be in RIVALS:
        had = strong in areas   # its strong line was measured: it decides when it finds nothing, or when the overlap is corrected from it
        if sure and line in lad["hit"] or line not in regs or had and (other.split()[0] in none or any(v[0] == other and k[1] == line for k, v in BANDS.items())):
            continue
        comps, el = fit.get(line, []), line.split()[0]
        if other in regs[line].others or any(x.orbital(c["name"], line) == other for c in comps):
            continue
        whole = sum(c["area"] for c in comps)
        who, held = [], 0.0
        for a in comps:
            if split > 0 and not who and a["area"] > 0.02 * whole and lo < a["centre"] < hi:
                for b in comps:
                    if not who and abs(b["centre"] - a["centre"] - split) < 0.35 and 0.6 * ratio * a["area"] < b["area"] < 1.5 * ratio * a["area"]:
                        who, held, be = [a["name"], b["name"]], a["area"] + b["area"], a["centre"]
        pair, there = bool(who), other.split()[0] in present and other.split()[0] not in none
        if not pair and (there or hi1 > 0 and not areas.get("F 1s", 0) > 0):   # CF2, CF3 and AlF3 have these energies
            for a in comps:
                partner = line == "Ti 2p" and any(5.2 < a["centre"] - b["centre"] < 6.3 and b["area"] > a["area"] for b in comps)
                if a["area"] > 0.02 * whole and (lo if there else lo1) < a["centre"] < (hi if there else hi1) and not partner and (there or a["fwhm"] < 2.6):
                    who.append(a["name"])
                    held, be = held + a["area"], a["centre"]
        if not who:
            continue
        sh = f"{100 * held / whole:.0f} %"
        why = f" Distance and ratio of the two peaks fit {other}, too." if pair else f" {other.split()[0]} is in the sample." if there else ""
        d = (f"{join(who)}: {other} has a peak at {f1(be)} eV.{why} It is counted as {el} here: {sh} of the area."
             + (f"\nWhat to do: {strong} ({strong_be} eV) is measured: fit this peak as {other} and leave it out of {el}." if had else
                f"\nWhat to do: Measure {strong} ({strong_be} eV). If it is {other}, fit it as {other} and leave it out of {el}."))
        for w in who:
            mark("component", "check", line, f"May be {other}, not {el}.", d, "element", component=w)
        row(line, "check", f"Check: {sh} of it may be {other}, not {el}.", d, "element", max(at.get(line) or 0, 0) * held / whole,
            f"{sh} of {line} may be {other}, not {el}.", f"fit it as {other}" if had else f"measure {strong} too")
        lines.setdefault(line, []).append((1, "check", f"Some of it may be {other}, not {el}.", d, "element", f"a peak may be {other}, not {el}, in {{}}"))

    # charging: which peaks may be copies of which. Only when laddering is detected: equal distances alone are common
    # chemistry, so a merely possible ladder marks nothing and is one sentence in the details.
    notes = []
    if lad and not sure:
        notes.append(f"Some peaks in {join(sorted(lad['hit']))} lie about {f1(lad['mean'])} eV apart. Ordinary chemistry or uneven charging.")
    notes += [f[2] for f, t in found if t == "auger"]
    if sure:
        for line in lad["hit"]:
            for c, q, ratio, ok in lad["copies"].get(line, []):
                d, name = c["centre"] - q["centre"], short(q["name"], line, q["centre"])
                why = "larger than " if ratio > 1 else "share not repeated in the other lines. No simple copy of "
                mark("component", "no" if ok else "check", line, f"May be {name}, shifted {f1(d)} eV by charging." if ok else f"Probably a species: {why}{name}. Position may be shifted by charging.",
                     full(lad_f) if lad_f else "", "charging", component=c["name"], partner=q["name"], distance=float(f1(d)))
    for line in sorted(set(lines) | hit):
        v = sorted(lines.get(line, []), key=lambda q: q[0])
        if line in hit:   # the cause; what follows from it is only in the details
            text, lev, t, details = "Some peaks may be copies made by charging.", "no", "charging", [full(lad_f)] + [q[3] for q in v]
        else:
            worst = next((q for q in v if q[1] != "ok"), None)
            if not worst:
                continue
            text, lev, t = worst[2], worst[1], worst[4]
            details = [worst[3]] + [q[3] for q in v if q is not worst]
        mark("line", lev, line, text, "\n\n".join(details), t)

    # an element with two lines: what the second one says about the first
    were_good = {l for l in rows if rows[l]["level"] == "ok"}
    for l in sorted(alone):
        el, main = l.split()[0], counted[l.split()[0]]
        both = f"{main} gives {f1(at[main])} at.%, {l} gives {f1(alone[l])} at.%."
        r, m = rows[l], rows[main]
        r.update(answer="", todo="", effect=0.0)   # not in the amounts, so it cannot spoil them
        good, main_good, first_one = r["level"] == "ok", main in were_good, m["level"] == "ok"
        a, b = amounts_of[main], amounts_of[l]
        may = 2 * math.sqrt(x.line_noise(regions, fit, main) ** 2 + x.line_noise(regions, fit, l) ** 2 + 2 * 0.1 * 0.1)
        off = abs(a - b) / ((a + b) / 2)
        same, high = off <= may, main if a > b else l
        d = (f"{both} Only {main} is in the 100 at.%. Area ÷ factor of {l}: {b / a:.2f} times that of {main}, ideal 1"
             + (f" ({(2 - may) / (2 + may):.2f} to {(2 + may) / (2 - may):.2f} within counting noise and 10 % per factor)" if may < 1.8 else "") + ".")
        why = ""
        if same:
            d += " They agree."
        else:
            bm, bl = line_energy(regions, fit, main), line_energy(regions, fit, l)
            # a layer weakens the line of the slower electrons more
            differ, less = (1486.6 - min(bm, bl)) / (1486.6 - max(bm, bl)) > 1.2, (bm > bl) == (a < b)
            why = f", another element's line under {high}, or a layer on top." if differ and less else f", or another element's line under {high}."
            d += (f" Possible causes: a wrong factor for {main} or {l}, {'' if differ and less else 'or '}another element's line under {high}"
                  + (", or a layer on top." if differ and less else ". A layer on top does not explain it.")
                  + f"\nWhat to do: Check the factors of {main} and {l}. Look for another element's line under {high}.")
        if good and not main_good:
            r.update(text=f"Not counted again: {el} is counted from {main}, the line in your table. {l} itself has no problem.", details=d, topic="quant")
        elif good and same:
            r.update(text=f"Not counted again: {el} is counted from {main}. The two lines agree.", details=d, topic="quant")
        elif good:
            row(l, "check", f"Check: {el} is counted from {main}. Difference from a wrong factor{why}", d, "quant")
        else:
            r["text"] += f" Not counted: {el} is counted from {main}."
            r["details"] = "\n\n".join(q for q in (r["details"], d) if q)
        if good and same:
            m["details"] = "\n\n".join(q for q in (m["details"], d) if q)
        elif good:
            row(main, "check", f"Check: {l} gives {f1(alone[l])} at.%, more than the uncertainties allow.", d, "quant", abs(alone[l] - at[main]),
                f"{both[:-1]}: difference larger than counting noise and 10 % per factor.", f"check the factors of {main} and {l} and look for another element's line under {high}")
            if not first_one:
                m["text"] += f" {l} gives {f1(alone[l])} at.%."
        if have.get(l, 0) > 0 and have.get(main, 0) > 0 and abs(sum(have.values()) - 100) < 1:
            row(main, "check", f"Check: your table counts {el} twice, from {main} and {l}.", f"Your table has {main} and {l} in its 100 at.%. {el} too high, all others too low."
                "\nWhat to do: Leave one of the two lines out. Scale to 100 at.% again.", "quant", 0.0,
                f"Your table counts {el} twice, from {main} and {l}.", "leave one of the two lines out of your table, scale to 100 at.% again")

    # lines without a factor cannot be in the percentages
    for l in rows:
        if l in alone:
            continue
        el, main = l.split()[0], "F 1s" if l == "F KLL" else l.split()[0] + " 2p"
        if rows[l]["at"] is None and areas.get(l, 0) > 0 and l.endswith((" 3p", " LMM", " KLL")) and (el in SIGMA or el == "F") and (at.get(main) or 0) > 0:   # fitted under another line, as asked
            if rows[l]["level"] == "ok":
                rows[l]["text"] = f"Not in the percentages: {el} is counted from {main}."
        elif rows[l]["at"] is None and areas.get(l, 0) > 0 and l.endswith((" LMM", " KLL")):   # an Auger line has no factor to give
            if rows[l]["level"] == "ok":
                rows[l]["text"] = f"Not in the percentages: {el} can only be counted from {main}."
        elif rows[l]["at"] is None and areas.get(l, 0) > 0 and (other := next((q for q in sorted(at) if q.split()[0] == el), None)):
            if rows[l]["level"] == "ok":
                rows[l]["text"] = f"{l} has no sensitivity factor; {el} is counted from {other}."
        elif rows[l]["at"] is None and areas.get(l, 0) > 0:
            row(l, "check", "Not in the percentages: no sensitivity factor for this line.", "Give a factor for this line in the table of sensitivity factors.", "quant", 1.0,
                f"{l} has no sensitivity factor and is not in the percentages.", "give the missing sensitivity factor")
        elif l not in areas and rows[l]["level"] == "ok" and rows[l]["topic"] != "detection":
            rows[l].update(text="In your table only: no fit here to check it.", level="check", details="", topic="table")

    # a wrong total changes every other percentage
    wrong = sorted((r for r in rows.values() if r["effect"] >= 1 and r["level"] in ("no", "check")), key=lambda r: (-RANK[r["level"]], -r["effect"], r["line"]))
    strong = [r for r in wrong if r["level"] == "no"] or wrong
    names_wrong = [r["line"].split()[0] for r in strong] + [e for e in sorted(causes_missing)]
    names_wrong = [n for k, n in enumerate(names_wrong) if n not in names_wrong[:k]]
    if names_wrong:
        for r in rows.values():
            others = [n for n in names_wrong if n != r["line"].split()[0]]
            if r["level"] == "ok" and r["at"] is not None and others:
                r.update(level="change", text=f"Will change when {join(others)} {'are' if len(others) > 1 else 'is'} known.", topic=strong[0]["topic"] if strong else "overlap")
    # answers
    bad = sorted((r for r in rows.values() if r["level"] in ("no", "check") and r["answer"]), key=lambda r: (-RANK[r["level"]], -r["effect"], r["line"]))
    no_survey = "No survey: other elements may be missed."
    if not bad:
        amounts = ("ok", "No problem found." if sv else f"No problem found. {no_survey}")
        if not sv and "Li 1s" in areas and not areas.get("Fe 2p") and "Fe" not in none:
            amounts = ("check", "No survey: Fe may lie under Li 1s.")
    else:
        w = bad[0]
        level = "no" if w["level"] == "no" and w["effect"] >= 1 else "check"
        text = w["answer"]
        if w["effect"] >= 1:
            text += " All percentages would change." if "may be in the survey" in text else " All percentages are affected."
        elif names_wrong:
            text += f" The percentages will change when {join(names_wrong)} {'are' if len(names_wrong) > 1 else 'is'} known."
        elif w["level"] == "no" or w["topic"] == "unfitted":
            text += " The other percentages hardly change."
        amounts = (level, text)
    recorded = lambda m: not m["share"] and m["line"] in regs and m["other"] in regs[m["line"]].others   # about a 3p line our own fit has: its own text
    if sure:
        species = ("no", "Sample probably charged unevenly. Some peaks may be copies of others.")
    else:
        ph, groups = [], {}
        for r, line, p in sorted((q[0], line, q[5]) for line, v in lines.items()
                                 for q in [min((w for w in v if w[1] != "ok"), key=lambda w: w[0], default=None)] if q):
            groups.setdefault(p, []).append(line)   # one phrase per kind, with its lines
        ph = [p.replace("{}", join(v)) for p, v in groups.items()] + extra
        if len(ph) > 3:
            ph = ph[:2] + ["more in Details"]
        band = [m for m in marks if m["place"] == "band"]
        if not ph and band:
            ph = [band[0]['text'][:-1] if recorded(band[0]) else f"part of {band[0]['line']} may be {band[0]['element']}"]
        s = "; ".join(ph)
        species = ("check", s[0].upper() + s[1:] + ".") if s else ("ok", "No problem found.")
    # what to do, under the answer it repairs: an overlap spoils the amounts, charging the species
    miss = []
    for r in bad:
        l = r["todo"][len("measure "):-len(" too")]
        if r["todo"].startswith("measure ") and l not in miss:
            miss.append(l)
    for m in marks:   # a line shows its worst mark only: every overlap that is not measured needs its scan
        l = m["element"] + " 2p"
        if m["place"] == "band" and m["element"] in SIGMA and areas.get(l, 0) <= 0 and l not in miss:
            miss.append(l)
    first = {}
    for _, q in sorted(refit):
        first.setdefault(q.split(" near ")[0], q)   # one place per line
    amounts_todo, species_todo = "", ""
    if amounts[0] != "ok":
        steps = [scans(miss)] if miss else []
        fix = [q for l, q in first.items() if any(r["line"] == l and r["todo"].startswith(("refit ", "fit ")) and r["topic"] != "overlap" for r in bad)]
        if fix:
            steps.append(f"refit {join(fix)}")
        for r in bad:
            if len(steps) < 2 and r["todo"] and r["todo"] not in steps and (not r["todo"].startswith(("measure ", "refit ", "fit ")) or r["topic"] == "overlap" and r["todo"].startswith("fit ")):
                steps.append(r["todo"])
        amounts_todo = sentence(steps or ["measure a survey too"])
    if sure:
        species_todo = "Measure with the charge neutraliser on."
    elif species[0] != "ok":
        of = lambda *t: sorted({l for l, v in lines.items() if any(q[4] in t and q[1] != "ok" for q in v)})
        peaks = sorted({m["line"] for m in marks if m["place"] == "component" and m["topic"] != "overlap"})
        steps = [f"refit {join(list(first.values()))}"] if first else []
        if of("notchecked", "alignment"):
            steps.append(f"export {join(of('notchecked', 'alignment'))} again")
        if not steps:
            steps = ([f"check the background and the components of {join(of('residual'))}"] if of("residual") else [f"compare your table with the fit of {join(of('table'))}"] if of("table")
                     else [f"count longer on {join(of('weak'))}"] if of("weak") else [f"check the peaks marked in {join(peaks)}"] if peaks
                     else [f"check the components of {join(of('empty'))}"] if of("empty") else ["check the marked assignments"] if extra
                     else [band[0]["todo"][0].lower() + band[0]["todo"][1:-1]] if band and recorded(band[0])
                     else [f"fit {band[0]['other']} in {band[0]['line']}" + (with_what(band[0]["other"], band[0]["line"]) if band[0]["other"].endswith("LMM") or band[0]["line"] == "Al 2p" and areas.get(band[0]["element"] + " 2p", 0) > 0 else "") if band[0]["element"] in measured or band[0]["element"] not in SIGMA else scans([band[0]["element"] + " 2p"])] if band else [])
        species_todo = sentence(steps)
    done = [r.name for r in regions if r.fitted and fit.get(r.name)]
    checked = f"Checked: {len(done)} line{'' if len(done) == 1 else 's'}{' and the survey' if sv else ''}{': ' + ', '.join(done) if done else ''}."
    skipped = ([] if sv else ["other elements (no survey)"]) + [f"{f[1]} (could not be read)" for f, t in found if t == "notchecked"] + unknown_overlap
    if any(r.has_fit and not r.exposure for r in regions):
        skipped.append("the exact noise (no counting time in the file)")
    if skipped:
        checked += " Not checked: " + "; ".join(skipped) + "."
    total_rows = sorted(rows.values(), key=lambda r: (-RANK[r["level"]], r["line"]))
    for r in total_rows:
        if r["level"] != "ok":
            mark("total", r["level"], r["line"], r["text"], r["details"], r["topic"])
    twice = {m["component"] for m in marks if m["place"] == "component" and m["topic"] == "charging"}
    marks = [m for m in marks if not (m["place"] == "component" and m["topic"] == "overlap" and m["component"] in twice)]
    place = ["sample", "line", "component", "band", "total", "survey"]
    marks.sort(key=lambda m: (place.index(m["place"]), m["line"]))
    checks = {"amounts": {"level": amounts[0], "text": amounts[1], "todo": amounts_todo}, "species": {"level": species[0], "text": species[1], "todo": species_todo}}
    # the uncertainties, and with them which amounts can be reported, as a range or as a limit, are calculated by the program
    # only (src/core/sigma.cpp, decideAmounts): what passed every check here is not approved, it is left to the program
    final = checks["amounts"] if amounts[0] != "ok" else {"level": "check", "text": UNDECIDED, "todo": ""}
    return {"sample": sample, "checks": checks, "amounts": final, "species": checks["species"],
            "explained": explained, "checked": checked, "notes": notes, "marks": marks, "corrected_for": [{"line": q[1], "shares": list(sh), "times": q[4], "whole": q[7]} for q, sh in zip(counts, overlap_shares(terms))] if ends else [],
            "corrected": ends, "totals": [{k: r[k] for k in ("line", "at", "table", "level", "text", "details", "topic", "at_alone", "counted_from", "factor") if k in r} for r in total_rows]}


def scans(lines):
    """'add an Fe 2p scan', 'add Fe 2p and N 1s scans'"""
    if len(lines) > 1:
        return f"add {join(lines)} scans"
    return f"add {'an' if lines[0][0] in 'AEFHILMNORSX' else 'a'} {lines[0]} scan"   # the symbol is read letter by letter


def sentence(steps):
    s = ", then ".join(steps[:2])
    return s[0].upper() + s[1:] + "." if s else ""


def loud(text):
    """'Do not use: ...' -> 'DO NOT USE: ...', so that the mark survives in a pasted table"""
    k = text.find(":")
    return text[:k].upper() + text[k:] if k > 0 else "WILL CHANGE" + text[11:] if text.startswith("Will change") else text


def head_text(a):
    o = [f"AMOUNTS: {LEVELS[a['amounts']['level']]}. {a['amounts']['text']} {a['amounts']['todo']}".rstrip(), f"SPECIES: {LEVELS[a['species']['level']]}. {a['species']['text']} {a['species']['todo']}".rstrip()]
    return o + [a["checked"]]


def at_text(r):
    """at.% for a table; in brackets when it is not in the 100 at.%"""
    return f"({f1(r['at_alone'])})" if "at_alone" in r else "–" if r["at"] is None else f1(r["at"])


def table_text(a):
    """the copied table: the sample's answer, then every row with its mark in words (tabs between the columns)"""
    tab = any(r["table"] is not None for r in a["totals"])
    v = lambda q: "–" if q is None else f1(q)
    o = [f"{a['sample']}: {LEVELS[a['amounts']['level']]}. {a['amounts']['text']} {a['amounts']['todo']}".rstrip(), "Line\tat.%\t" + ("at.% in your table\t" if tab else "") + "Note"]
    return "\n".join(o + [f"{r['line']}\t{at_text(r)}\t" + (f"{v(r['table'])}\t" if tab else "") + loud(r["text"]) for r in a["totals"]]) + "\n"


def report_text(a):
    o = [a["sample"], *head_text(a), "", *table_text(a).splitlines()[1:]]
    words = {"no": "Do not use", "check": "Check", "change": "Will change", "ok": ""}
    where = {"line": "Lines", "component": "Peaks", "band": "Overlaps", "survey": "Survey", "sample": "Sample"}
    for p in ("sample", "line", "component", "band", "survey"):
        ms = [m for m in a["marks"] if m["place"] == p]
        if ms:
            o += ["", where[p]] + ["  " + (f"{m['component'] if p == 'component' else m['line']}" + (f" {m['from']:.0f}–{m['to']:.0f} eV" if p == "band" else "") + ": " if m["line"] else "")
                                   + f"{words[m['level']]}. {m['text']}" for m in ms]
    if a["notes"]:
        o += ["", "Also seen"] + ["  " + n for n in a["notes"]]
    return "\n".join(o) + "\n"
