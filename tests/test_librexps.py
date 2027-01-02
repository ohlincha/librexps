"""Synthetic tests for LibreXPS: generated Gaussian spectra written as the instrument's .xlsx export, its text
export (one region per file) and an analyst summary table. No measured data.

    python3 -m unittest discover tests
"""
import contextlib
import io
import json
import re
import math
import os
import random
import subprocess
import sys
import tempfile
import unittest

import openpyxl

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
import librexps as x  # noqa: E402
import librexps_assess as xa  # noqa: E402

BG = 1000.0

# LIBREXPS_CLI=path/to/librexps-cli: every check run here also runs the C++ engine on the same files, and the
# two reports must agree line for line (titles aside: Python names the file, C++ the sample)
CLI = os.environ.get("LIBREXPS_CLI")


def _body(text):
    return sorted(l.rstrip() for l in text.splitlines() if (l.startswith(" " * 10) or l.startswith(("  Stop ", "  Warning ", "  Note "))) and "What it means:" not in l and "Possible extra peaks:" not in l or l in ("Usable", "Usable, with care", "Not reportable", "Not reportable: species"))


if CLI:
    _run = x.run
    _factors = dict(x.RSF)   # as at the start: the ones the C++ engine uses

    def _plain(text, found):
        """The C++ report without the uncertainties, which only C++ calculates: at.% with one decimal again."""
        at = iter(r["at"] for a in found for r in a["totals"] if r.get("sigma") is not None and " ± " in r["report_as"])
        text = re.sub(r"\t[\d.]+ ± [\d.]+(?=\t)", lambda m: "\t%.1f" % next(at), text)
        loud = lambda s: "WILL CHANGE" + s[11:] if s.startswith("Will change") else s.split(":")[0].upper() + s[len(s.split(":")[0]):] if ":" in s else s
        for a in found:   # the answers and notes before the uncertainties
            for name in ("amounts", "species"):
                for w in (a[name], a["checks"][name]):
                    w["said"] = f"{w.get('heading') or {'ok': 'Can be reported', 'check': 'Check first', 'no': 'Do not report'}[w['level']]}. {(w['text'] + ' ' + w['todo']).strip()}"
                text = text.replace(f"{name.upper()}: {a[name]['said']}", f"{name.upper()}: {a['checks'][name]['said']}").replace(f"{a['sample']}: {a[name]['said']}", f"{a['sample']}: {a['checks'][name]['said']}")
            for r in a["totals"]:
                text = re.sub(r"(?m)^(%s\t.*\t)%s$" % (re.escape(r["line"]), re.escape(loud(r["note"]))), lambda m: m[1] + loud(r["text"]), text)
            for m in a["marks"]:
                if m["place"] == "band":
                    text = text.replace(" eV: Corrected. " + m["text"], " eV: " + ("Do not use. " if m["level"] == "no" else "Check. ") + m["text"])
        for a in found:   # the ranges and limits, too
            for r in a["totals"]:
                if r["report_as"] and " ± " not in r["report_as"] and "at_alone" not in r:
                    text = re.sub(r"(?m)^(%s\t)[^\t]*" % re.escape(r["line"]), lambda m: m[1] + ("–" if r["at"] is None else "%.1f" % r["at"]), text)
        return re.sub(r"(?m)^(± is 1σ:|Ranges: ).*\n", "", text)

    def _same(a, b, where=""):
        """two assessments, numbers within rounding"""
        if isinstance(a, dict) and isinstance(b, dict):
            # the uncertainties are calculated in C++ only (tests/sigma_test.cpp)
            # so are the corrected ranges, the limits and what is said about polymers (class Chemist)
            if "checks" in b and "checks" in a:   # the answers before the uncertainties: these are the same in both
                _same(a["checks"], b["checks"], f"{where}/checks")
                # the final answer: Python approves nothing that needs the uncertainties; a fault it found stands in both
                fa, fb = a["amounts"], b["amounts"]
                if fa["level"] == "ok" or (fa["text"] == xa.UNDECIDED) != (a["checks"]["amounts"]["level"] == "ok") or fa["text"] != xa.UNDECIDED and fb["level"] == "ok":
                    raise AssertionError(f"{where}: final amounts: Python {fa}\nC++ {fb}")
                a, b = {**a, **a["checks"]}, {**b, **b["checks"]}
            elif "checks" in b and "checks" not in a:
                b = {**b, **b["checks"]}
            b = {k: re.sub(r"(^|\n+)(Not corrected|Calculated|Species): .*", "", v) if k == "details" else v for k, v in b.items() if k in a or k not in ("polymers", "species_notes", "species_remarks", "limits", "range", "limit", "checks", "element", "report", "report_as", "report_why", "note", "within_2_sigma", "at_among_certain", "sigma_among_certain", "uncertainty", "sigma", "sigma_statistical", "sigma_systematic")}
            if a.keys() != b.keys():
                raise AssertionError(f"{where}: {a.keys()} {b.keys()}")
            for k in a:
                _same(a[k], b[k], f"{where}/{k}")
        elif isinstance(a, list) and isinstance(b, list):
            if len(a) != len(b):
                raise AssertionError(f"{where}: Python {a}\nC++ {b}")
            for k, (q, r) in enumerate(zip(a, b)):
                _same(q, r, f"{where}/{k}")
        elif not (a == b or isinstance(a, (int, float)) and isinstance(b, (int, float)) and abs(a - b) < 1e-6 * max(1, abs(a))):
            raise AssertionError(f"{where}: Python {a!r}\nC++ {b!r}")

    def _parity_run(paths, keep=None):
        res = _run(paths, keep)
        if keep is None and x.RSF == _factors and not any(o and o[0][1] == "file" or any(f[2].startswith("Not read") for f in o) for _, o in res):
            buf = io.StringIO()
            with contextlib.redirect_stdout(buf):
                for t, out in res:
                    x.report(t, list(out))
            py = _body(buf.getvalue())
            cc = _body(subprocess.run([CLI, "--findings", *paths], capture_output=True, encoding="utf-8").stdout)
            if py != cc:
                raise AssertionError("C++ and Python differ:\n  only Python: %s\n  only C++: %s"
                                     % ([l for l in py if l not in cc], [l for l in cc if l not in py]))
            mine = sorted((o.assessment for _, o in res if getattr(o, "assessment", None)), key=lambda a: a["sample"])
            theirs = json.loads(subprocess.run([CLI, "--json", *paths], capture_output=True, encoding="utf-8").stdout)
            _same(mine, sorted(theirs, key=lambda a: a["sample"]))
            text = subprocess.run([CLI, *paths], capture_output=True, encoding="utf-8").stdout
            text = _plain(text, theirs)
            for a in mine:
                a = {**a, **a["checks"]}   # the C++ text above has the answers before the uncertainties again
                if xa.report_text(a) not in text:
                    raise AssertionError(f"reports differ:\n{xa.report_text(a)}\n---\n{text}")
        return res
    x.run = _parity_run


def checked(a):
    """the answers of the checks, before the uncertainties (the final answer on clean amounts is left to the program)"""
    return {**a, **a["checks"], "final": a["amounts"]}


def peak(e, c, w, h):
    return h * math.exp(-4 * math.log(2) * (e - c) ** 2 / w ** 2)


def spectrum(lo, hi, true, fitted=None, seed=1, scale=1.0):
    """BE falling along the file; true and fitted: {name: (centre, fwhm, height)}; returns be, spec, bg, comps"""
    rnd = random.Random(seed)
    n = round((hi - lo) / 0.1) + 1
    be = [round(hi - 0.1 * i, 2) for i in range(n)]
    clean = [BG + sum(peak(e, *p) for p in true.values()) for e in be]
    spec = [max(0.0, (y + rnd.gauss(0, math.sqrt(y / scale)))) for y in clean]
    comps = {k: [peak(e, *p) for e in be] for k, p in (fitted if fitted is not None else true).items()}
    return be, spec, [BG] * n, comps


def peak_row(e, c, h):
    return [peak(v, c, 1.5, h) for v in e]


def write_xlsx(path, regions):
    """regions: {sheet: (be, spec, bg, comps)}; components include the background, as the instrument's software writes them"""
    wb = openpyxl.Workbook()
    wb.remove(wb.active)
    for name, (be, spec, bg, comps) in regions.items():
        ws = wb.create_sheet(name)
        ws.append(["Binding energy (eV)", "Spectrum", "Background", *comps, "Envelope"])
        for i in range(len(be)):
            ws.append([be[i], spec[i], bg[i], *[v[i] + bg[i] for v in comps.values()],
                       bg[i] + sum(v[i] for v in comps.values())])
    wb.save(path)


def survey(peaks, labels=(), bg=800.0, seed=3, steps=()):
    """1 eV survey 1200 ... 0 eV; peaks [(BE, fwhm, height)], steps [(BE, height)] on the high-energy side"""
    rnd = random.Random(seed)
    out = []
    for e in range(1200, -1, -1):
        y = bg + sum(peak(e, *p) for p in peaks) + sum(h / (1 + math.exp(-(e - b) / 1.0)) for b, h in steps)
        out.append((e, 10 * (y + rnd.gauss(0, math.sqrt(y) / 3)), 10.0))
    return out, list(labels)


def add_survey(path, points, labels):
    wb = openpyxl.load_workbook(path)
    ws = wb.create_sheet("Survey", 0)
    ws.append([None, "test"] + [None] * 6)
    ws.append(["Binding energy (eV)", "Counts per second", "Trans Fn", None, None, "TEXT ANNOTATION", None, None])
    for i, p in enumerate(points):
        ws.append([*p, None, None, labels[i] if i < len(labels) else None, *([1.0, 1.0] if i < len(labels) else [None, None])])
    wb.save(path)


def write_text(path, region, be, spec, bg, comps, corr=0.0, dwell=1.0, sweeps=1, trans=0.5):
    """text export: measured BE, components and envelope net of background on the corrected scale"""
    k = round(corr / 0.1)   # rows the fit sits away from the data
    move = lambda v: [v[i + k] if 0 <= i + k < len(v) else 0.0 for i in range(len(v))]
    comps = {c: move(v) for c, v in comps.items()}
    env = [sum(v[i] for v in comps.values()) for i in range(len(be))]
    with open(path, "w") as f:
        f.write(f"Dataset {region}:1(test)\nDwell Time (s)\t{dwell}\nNumber of sweeps\t{sweeps}\n")
        cols = ["Kinetic Energy(eV)", "Binding Energy(eV)", "Intensity(cps)", "Transmission Value", "Background(cps)",
                *[c + "(cps)" for c in comps], *(["Envelope(cps)"] if comps else [])]
        f.write("\t".join(cols) + "\n")
        for i in range(len(be)):
            row = [1486.6 - be[i], be[i], spec[i], trans, bg[i], *[v[i] for v in comps.values()], *([env[i]] if comps else [])]
            f.write("\t".join(f"{v:.6f}" for v in row) + "\n")


def write_summary(path, blocks, shared_label=False):
    """blocks: {sample: {"lines": [(line or None, BE or text, at.%, label)], "shift": eV}}"""
    wb = openpyxl.Workbook()
    ws = wb.active
    ws.append(["Test summary"])
    head, sub = [], []
    for s in blocks:
        head += ["Line", s, None, None, None]
        sub += [None, "BE, eV", "FWHM, eV", "AC, at.%", None]
    ws.append(head)
    ws.append(sub)
    rows = max(len(b["lines"]) for b in blocks.values())
    for k in range(rows + 1):
        r = []
        for b in blocks.values():
            if k < len(b["lines"]):
                line, be, ac, label = b["lines"][k]
                r += [line, be, 1.2 if isinstance(be, float) else None, ac, label]
            else:
                r += ["BE shift", f"BE shift = {b['shift']} eV", None, None, None] if b.get("shift") is not None else [None] * 5
        ws.append(r)
    wb.save(path)


def texts(results):
    return {os.path.basename(t): [" ".join(f[:3]) for f in out] for t, out in results}


class Doublets(unittest.TestCase):
    def test_table(self):   # the two lines of one species are a pair, at the distances and ratios of the table
        for line, be, split, ratio in (("Cl 2p", 198.6, 1.6, 0.5), ("Ca 2p", 347.3, 3.5, 0.5), ("Zn 2p", 1022.0, 23.0, 0.5),
                                       ("Br 3d", 68.7, 1.04, 0.667), ("I 3d", 619.0, 11.5, 0.667)):
            comps = [{"name": f"{line} 1", "centre": be, "area": 100.0}, {"name": f"{line} 2", "centre": be + split, "area": 100.0 * ratio}]
            pairs, lone = x.doublets(comps, line)[line]
            self.assertEqual((len(pairs), len(lone)), (1, 0), line)


class Base(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.d = self.tmp.name

    def tearDown(self):
        self.tmp.cleanup()

    def path(self, name):
        return os.path.join(self.d, name)

    def run_xlsx(self, regions, name="s.xlsx", extra=()):
        write_xlsx(self.path(name), regions)
        return texts(x.run([self.path(name), *extra]))

    def has(self, found, *words):
        self.assertTrue(any(all(w in f for w in words) for f in found), f"{words} not in {found}")

    def lacks(self, found, *words):
        self.assertFalse(any(all(w in f for w in words) for f in found), f"{words} unexpectedly in {found}")


class RegionChecks(Base):
    def test_good_fit_is_usable(self):
        p = {"C 1s A": (284.8, 1.2, 3000), "C 1s B": (286.3, 1.3, 800)}
        f = self.run_xlsx({"C 1s": spectrum(280, 292, p)})["s.xlsx"]
        self.assertEqual([g for g in f if not g.startswith("Note")], [])

    def test_unfitted_signal(self):
        true = {"C 1s A": (284.8, 1.2, 3000), "C 1s B": (288.5, 1.3, 1500)}
        f = self.run_xlsx({"C 1s": spectrum(280, 292, true, {"C 1s A": true["C 1s A"]})})["s.xlsx"]
        self.has(f, "Warning", "not fitted", "288.5")

    def test_residual(self):
        true = {"O 1s A": (531.0, 1.4, 5000)}
        f = self.run_xlsx({"O 1s": spectrum(525, 538, true, {"O 1s A": (531.0, 1.9, 4300)})})["s.xlsx"]
        self.has(f, "Residual")

    def test_component_at_window_edge(self):
        true = {"C 1s A": (284.8, 1.2, 3000)}
        fit = dict(true, **{"C 1s edge": (292.0, 1.2, 5)})
        f = self.run_xlsx({"C 1s": spectrum(280, 292, true, fit)})["s.xlsx"]
        self.has(f, "Stop", "edge")

    def test_too_many_components(self):
        p = {f"C 1s {k}": (283 + 1.2 * k, 1.0, 500) for k in range(7)}
        self.has(self.run_xlsx({"C 1s": spectrum(278, 296, p)})["s.xlsx"], "Too many components (7)")

    def test_doublet_splitting_and_ratio(self):
        good = {"P 2p 3/2": (133.4, 1.1, 2000), "P 2p 1/2": (134.24, 1.1, 1000)}
        bad = {"P 2p 3/2": (133.4, 1.1, 2000), "P 2p 1/2": (134.8, 1.1, 2000)}
        self.lacks(self.run_xlsx({"P 2p": spectrum(128, 140, good)})["s.xlsx"], "doublet")
        self.has(self.run_xlsx({"P 2p": spectrum(128, 140, bad)}, "b.xlsx")["b.xlsx"], "splitting", "expected 0.87")

    def test_tables_splittings_and_factors(self):   # the Thermo pages; Kratos Table 1, whole doublets
        self.assertEqual((x.DOUBLETS["P 2p"][0], x.DOUBLETS["Si 2p"][0], x.DOUBLETS["S 2p"][0], x.DOUBLETS["Mn 2p"][0]), (0.87, 0.63, 1.16, 11.8))
        self.assertEqual((x.doublet_at("Mn 2p", 638.8)[0], x.doublet_at("Mn 2p", 641.5)[0]), (11.2, 11.8))   # metal, oxide
        two = [{"name": "Mn 2p3/2 A", "centre": 638.8, "area": 2}, {"name": "Mn 2p1/2 A", "centre": 650.0, "area": 1},
               {"name": "Mn 2p3/2 B", "centre": 639.4, "area": 2}, {"name": "Mn 2p1/2 B", "centre": 650.6, "area": 1}]
        pairs, lone = x.doublets(two, "Mn 2p")["Mn 2p"]   # two metal doublets, each 11.2 eV: paired as fitted, not across
        self.assertEqual(sorted((a["name"], b["name"]) for a, b in pairs), [("Mn 2p3/2 A", "Mn 2p1/2 A"), ("Mn 2p3/2 B", "Mn 2p1/2 B")])
        for line, f in (("Zn 2p", 5.589), ("Zr 3d", 2.576), ("Mo 3d", 3.321)):
            self.assertEqual((x.PUBLISHED_RSF[line], x.RSF[line]), (f, f))

    def test_d_doublet_pairs_5_2_with_3_2(self):
        p = {"Nb 3d 5/2 1": (207.5, 1.0, 3000), "Nb 3d 3/2 1": (210.28, 1.0, 2000),
             "Nb 3d 5/2 2": (206.4, 1.0, 600), "Nb 3d 3/2 2": (209.18, 1.0, 400)}
        self.lacks(self.run_xlsx({"Nb 3d": spectrum(200, 216, p)})["s.xlsx"], "doublet")

    def test_cu2_without_satellites(self):
        p = {"Cu 2p 3/2 A": (935.0, 2.5, 3000), "Cu 2p 1/2 A": (954.8, 2.5, 1500)}
        self.has(self.run_xlsx({"Cu 2p": spectrum(925, 965, p)})["s.xlsx"], "satellites")

    def test_overlap_fe3p_under_li1s(self):
        reg = {"Li 1s": spectrum(50, 62, {"Li 1s A": (55.5, 1.5, 300)}),
               "Fe 2p": spectrum(700, 735, {"Fe 2p 3/2": (711.0, 3, 900), "Fe 2p 1/2": (724.1, 3, 450)})}
        self.has(self.run_xlsx(reg)["s.xlsx"], "Fe 3p")

    def test_rival_with_its_strong_line_measured(self):   # Mo 3d measured and present: Mo 3p in N 1s is still said, and measuring Mo 3d is not asked for
        reg = {"N 1s": spectrum(388, 416, {"N 1s A": (394.6, 1.8, 600), "N 1s B": (398.4, 1.5, 500), "N 1s C": (412.2, 1.8, 300)}),
               "Mo 3d": spectrum(222, 240, {"Mo 3d 5/2": (229.0, 1.2, 900), "Mo 3d 3/2": (232.15, 1.2, 600)})}
        write_xlsx(self.path("s.xlsx"), reg)
        a = [f.assessment for _, f in x.run([self.path("s.xlsx")]) if getattr(f, "assessment", None)][0]
        self.assertEqual(sum(m["place"] == "component" and m["topic"] == "element" and "Mo 3p" in m["text"] for m in a["marks"]), 2, a["marks"])
        self.assertNotIn("Measure Mo 3d", repr(a))


class Charging(Base):
    def ladder_region(self, el, c0, rungs, gap=1.7):
        return spectrum(c0 - 6, c0 + 3 * gap + 6, {f"{el} {k}": (c0 + k * gap, 1.2, 2000 / (k + 1)) for k in range(rungs)})

    def test_ladder_is_charging(self):
        reg = {"C 1s": self.ladder_region("C 1s", 284.8, 3), "O 1s": self.ladder_region("O 1s", 531.0, 3),
               "F 1s": self.ladder_region("F 1s", 685.0, 3)}
        self.has(self.run_xlsx(reg)["s.xlsx"], "Stop", "Laddering due to charging detected")

    def test_single_pairs_are_only_noted(self):
        reg = {"C 1s": self.ladder_region("C 1s", 284.8, 2), "O 1s": self.ladder_region("O 1s", 531.0, 2),
               "F 1s": self.ladder_region("F 1s", 685.0, 2)}
        f = self.run_xlsx(reg)["s.xlsx"]
        self.lacks(f, "Stop")
        self.has(f, "Note", "Possible laddering", "in 3 regions")

    def test_equal_steps_in_c_and_o_are_only_possible(self):
        # C-C/C-O/C=O and oxide/hydroxide/water: ordinary chemistry in equal steps
        reg = {"C 1s": self.ladder_region("C 1s", 284.8, 3, 1.5), "O 1s": self.ladder_region("O 1s", 530.1, 3, 1.5),
               "F 1s": self.ladder_region("F 1s", 685.5, 2, 1.5)}
        f = self.run_xlsx(reg)["s.xlsx"]
        self.lacks(f, "Stop")
        self.has(f, "Warning", "Possible laddering")

    def test_laddering_speaks_only_about_species(self):
        reg = {"C 1s": self.ladder_region("C 1s", 284.8, 3), "O 1s": self.ladder_region("O 1s", 531.0, 3),
               "F 1s": self.ladder_region("F 1s", 685.0, 3),
               "Al 2p": spectrum(68, 84, {"Al 2p A": (74.0, 1.4, 2000), "X": (78.5, 1.4, 2000)}, {"Al 2p A": (74.0, 1.4, 2000)})}
        f = self.run_xlsx(reg)["s.xlsx"]
        self.has(f, "Laddering due to charging detected", "The species and their shares are likely to be incorrect")
        for w in ("lement totals", "likely to be correct"):   # whether the amounts hold is another question
            self.lacks(f, w)

    def test_rigid_shift_across_files(self):
        a = {"Al 2p": spectrum(70, 82, {"Al 2p A": (76.0, 1.6, 2000)}), "F 1s": spectrum(680, 692, {"F 1s A": (686.5, 1.8, 6000)})}
        b = {"Al 2p": spectrum(70, 82, {"Al 2p A": (75.1, 1.6, 2000)}), "F 1s": spectrum(680, 692, {"F 1s A": (685.6, 1.8, 6000)})}
        write_xlsx(self.path("a.xlsx"), a)
        write_xlsx(self.path("b.xlsx"), b)
        f = texts(x.run([self.path("a.xlsx"), self.path("b.xlsx")]))["Across files"]
        self.has(f, "Rigid shift", "610.5")


class ReviewFixes030(Base):
    def test_empty_component_is_flagged_not_an_edge_peak(self):
        p = {"C 1s A": (284.8, 1.2, 3000), "C 1s none": (286.0, 1.2, 0)}
        f = self.run_xlsx({"C 1s": spectrum(280, 292, p)})["s.xlsx"]
        self.has(f, "Warning", "No intensity above the background", "C 1s none")
        self.lacks(f, "edge")

    def test_table_name_with_sample_in_it(self):
        self.assertTrue(x.matches("Sample1", "/d/Sample1.xlsx"))
        self.assertTrue(x.matches("A@B", "/d/X_A_B.xlsx"))
        self.assertFalse(x.matches("A@B", "/d/X_A.xlsx"))

    def test_text_export_blank_cells_and_trailing_tab(self):
        tx = TextExport()
        tx.path = self.path
        p = tx.write("T", "C 1s", {"C 1s A": (282.3, 1.2, 3000)}, 2.5)
        with open(p) as fh:
            lines = fh.read().splitlines()
        head = next(k for k, l in enumerate(lines) if l.startswith("Kinetic"))
        out = lines[:head] + [lines[head] + "\t"]
        for k, l in enumerate(lines[head + 1:]):
            c = l.split("\t")
            if k % 7 == 3:
                c[3] = ""   # transmission missing here
            out.append("\t".join(c))
        with open(p, "w") as fh:
            fh.write("\n".join(out) + "\n")
        r = x.load_text(p)
        self.assertEqual(len(r.be), len(lines) - head - 1)
        self.assertAlmostEqual(r.correction, 2.5, places=6)


class TextExport(Base):
    def write(self, sample, region, true, corr, fitted=None, scale=10.0, lo=None, hi=None):
        c = list(true.values())[0][0] if true else 207.0
        be, spec, bg, comps = spectrum(lo or c - 8, hi or c + 8, true, fitted, scale=scale)
        p = self.path(f"{sample}_{region.replace(' ', '')}")
        write_text(p, region, be, spec, bg, comps if fitted is None else {k: [peak(e, *v) for e in be] for k, v in fitted.items()},
                   corr, dwell=1.0, sweeps=int(scale))
        return p

    def test_offset_found_and_reported_on_corrected_scale(self):
        # measured 282.3 eV, corrected by +2.5 eV to 284.8 eV
        p = self.write("T", "C 1s", {"C 1s A": (282.3, 1.2, 3000)}, 2.5)
        r = x.load_text(p)
        self.assertAlmostEqual(r.correction, 2.5, places=6)
        self.assertAlmostEqual(r.component("C 1s A")["centre"], 284.8, places=6)

    def test_survey_of_its_own(self):
        # Ca only in the survey file; everything measured 2.5 eV too low
        a = self.write("T", "C 1s", {"C 1s A": (282.3, 1.2, 3000)}, 2.5)
        b = self.write("T", "O 1s", {"O 1s A": (529.5, 1.4, 5000)}, 2.5)
        points, _ = survey([(282.3, 3, 9000), (529.5, 3, 20000), (344.8, 3, 9000), (348.3, 3, 4500)])
        s = self.path("T_survey")
        be, y = [q[0] for q in points], [q[1] for q in points]
        write_text(s, "wide", be, y, [0.0] * len(be), {}, trans=10.0)
        out = next(f for p, f in x.run([a, b, s]) if p.endswith("T"))
        self.assertIn("and the survey", out.assessment["checked"])
        ca = next(r for r in out.assessment["totals"] if r["line"] == "Ca 2p")
        self.assertIn("seen in the survey", ca["text"])
        self.has(texts(x.run([s]))["T"], "a survey without the measured lines")

    def test_na_auger_beside_o1s(self):
        o = {"O 1s A": (529.5, 1.6, 5000), "Na KLL": (533.5, 3.0, 800)}
        a = self.write("T", "O 1s", o, 2.5, fitted={"O 1s A": o["O 1s A"]})
        f = next(f for p, f in x.run([a]) if p.endswith("T"))
        self.has(texts([("T", f)])["T"], "is not fitted (at 53")   # without Na: a missing peak
        b = self.write("T", "Na 1s", {"Na 1s": (1069.0, 1.6, 5000)}, 2.5)
        f = next(f for p, f in x.run([a, b]) if p.endswith("T"))
        self.has(texts([("T", f)])["T"], "probably Na KLL (Auger), not O")
        self.lacks(texts([("T", f)])["T"], "is not fitted (at")
        self.assertEqual(next(r for r in f.assessment["totals"] if r["line"] == "O 1s")["level"], "ok")
        for p in (a, b):   # with Mg Kα there is no Na KLL here
            with open(p) as g:
                lines = g.read().splitlines()
            with open(p, "w") as g:
                g.write("\n".join(lines[:4] + ["\t".join([f"{float(l.split(chr(9))[0]) - 233:.6f}", *l.split("\t")[1:]]) for l in lines[4:]]) + "\n")
        f = next(f for p, f in x.run([a, b]) if p.endswith("T"))
        self.lacks(texts([("T", f)])["T"], "Na KLL")

    def test_small_unfitted_peak_changes_little(self):
        a = self.write("T", "O 1s", {"O 1s A": (529.5, 1.6, 30000)}, 2.5)
        be, spec, bg, _ = spectrum(195, 214, {"X": (204.0, 1.5, 100)}, scale=10.0)
        b = self.path("T_Nb3d")
        write_text(b, "Nb 3d", be, spec, bg, {}, 0, sweeps=10)
        out = checked(next(f for p, f in x.run([a, b]) if p.endswith("T")).assessment)
        self.assertIn("hardly change", out["amounts"]["text"])
        self.assertEqual({r["line"]: r["level"] for r in out["totals"]}, {"Nb 3d": "check", "O 1s": "ok"})

    @unittest.skipUnless(CLI, "needs LIBREXPS_CLI (the C++ engine)")
    def test_unreadable_files_are_named(self):
        p = self.path("fit.opju")
        with open(p, "wb") as f:
            f.write(b"CPYUA 4.3811 184\n")
        q = subprocess.run([CLI, "--table", p], capture_output=True, text=True, encoding="utf-8")
        self.assertEqual(q.returncode, 1)
        self.assertIn("fit.opju: Origin project, not read", q.stderr)

    def test_regions_corrected_differently(self):
        a = self.write("T", "C 1s", {"C 1s A": (282.3, 1.2, 3000)}, 2.5)
        b = self.write("T", "O 1s", {"O 1s A": (528.0, 1.4, 5000)}, 3.0)
        self.has(texts(x.run([a, b]))["T"], "corrected differently")

    def test_unfitted_region_with_a_peak(self):
        a = self.write("T", "C 1s", {"C 1s A": (282.3, 1.2, 3000)}, 2.5)
        be, spec, bg, _ = spectrum(195, 214, {"X": (199.0, 2.4, 60)}, scale=10.0)
        b = self.path("T_Nb3d")
        write_text(b, "Nb 3d", be, spec, bg, {}, 0, sweeps=10)
        f = texts(x.run([a, b]))["T"]
        self.has(f, "Not fitted, but a peak", " 201.")
        self.lacks(f, "corrected differently")

    def test_weak_signal(self):
        true = {"Nb 3d 5/2": (205.5, 1.2, 20), "Nb 3d 3/2": (208.28, 1.2, 13)}
        p = self.write("T", "Nb 3d", true, 2.2, scale=2.0, lo=198, hi=214)
        self.has(texts(x.run([p]))["T"], "Weak signal")


class SummaryTable(Base):
    def setUp(self):
        super().setUp()
        self.c1s = {"C 1s C-C": (284.5, 1.0, 3000), "C 1s C-O": (286.3, 1.2, 1000), "C 1s COO": (288.6, 1.2, 520)}   # not 5:2:1 in area (a 62.5 % share rounds either way)

    def sample(self, table, fit=None, shift=None, extra_regions=None):
        regions = {"C 1s": spectrum(280, 293, fit or self.c1s)}
        regions.update(extra_regions or {})
        write_xlsx(self.path("S1.xlsx"), regions)
        write_summary(self.path("table.xlsx"), {"S1": {"lines": table, "shift": shift}})
        return texts(x.run([self.path("table.xlsx"), self.path("S1.xlsx")]))["S1.xlsx"]


    def test_matching_table_is_quiet(self):
        f = self.sample([("C 1s", 284.5, 60.0, "C-C"), (None, 286.3, 23.0, "C-O"), (None, 288.6, 12.0, "COO")])
        self.lacks(f, "Labels differ")
        self.lacks(f, "not in the")

    def test_labels_shifted_one_row(self):
        f = self.sample([("C 1s", 284.5, 60.0, "sp2"), (None, 286.3, 23.0, "C-C"), (None, 288.6, 12.0, "C-O")])
        self.has(f, "Labels differ", "one row off")

    def test_missing_and_extra_components(self):
        f = self.sample([("C 1s", 284.5, 60.0, "C-C"), (None, 286.3, 23.0, "C-O"), (None, 290.0, 5.0, "CO3")])
        self.has(f, "In the table but not in the fit", "290.0")
        self.has(f, "In the fit but not in the table", "288.6")

    def test_shares_disagree(self):
        f = self.sample([("C 1s", 284.5, 20.0, "C-C"), (None, 286.3, 60.0, "C-O"), (None, 288.6, 12.0, "COO")])
        self.has(f, "Shares of the line differ")

    def test_stated_shift_against_text_export(self):
        be, spec, bg, comps = spectrum(274, 290, {"C 1s A": (282.6, 1.2, 3000)}, scale=10.0)
        write_text(self.path("X_P1_C1s"), "C 1s", be, spec, bg, comps, 2.2, sweeps=10)
        write_summary(self.path("t.xlsx"), {"P1": {"lines": [("C 1s", 284.8, 50.0, "C-C")], "shift": 2.42}})
        f = texts(x.run([self.path("t.xlsx"), self.path("X_P1_C1s")]))["X_P1"]
        self.has(f, "BE shift: +2.42", "+2.20")

    def test_species_without_its_element(self):
        f1s = {"F 1s": spectrum(680, 692, {"F 1s A": (684.6, 1.8, 2000)})}
        f = self.sample([("C 1s", 284.5, 60.0, "C-C"), (None, 286.3, 23.0, "C-O"), (None, 288.6, 12.0, "COO"),
                         ("F 1s", 684.6, 5.0, "CaF2"), ("Ca 2p 3/2", "not detected", None, None)], extra_regions=f1s)
        self.has(f, "CaF2 named", "no fitted Ca signal")

    def test_stoichiometry_lif(self):
        reg = {"F 1s": spectrum(680, 692, {"F 1s A": (685.0, 1.8, 2000)}), "Li 1s": spectrum(50, 62, {"Li 1s A": (56.0, 1.6, 300)})}
        table = [("C 1s", 284.5, 60.0, "C-C"), (None, 286.3, 23.0, "C-O"), (None, 288.6, 12.0, "COO"),
                 ("F 1s", 685.0, 6.0, "F-Li"), ("Li 1s", 56.0, 20.0, "LiF")]
        self.has(self.sample(table, extra_regions=reg), "LiF", "expected 1.00")

    def test_oxide_oxygen(self):
        reg = {"O 1s": spectrum(525, 538, {"O 1s A": (530.5, 1.3, 4000)}), "Nb 3d": spectrum(200, 216, {
            "Nb 3d 5/2": (207.5, 1.0, 3000), "Nb 3d 3/2": (210.28, 1.0, 2000)})}
        table = [("C 1s", 284.5, 60.0, "C-C"), (None, 286.3, 23.0, "C-O"), (None, 288.6, 12.0, "COO"),
                 ("O 1s", 530.5, 10.0, "Nb=O"), ("Nb 3d 5/2", 207.5, 20.0, "Nb2O5")]
        self.has(self.sample(table, extra_regions=reg), "Lattice O")


class ReviewFixes(Base):
    """one test per fix from the code review"""

    def text(self, name, region, true, corr, dwell="1.0", lo=None, hi=None, fitted=None):
        c = list(true.values())[0][0]
        be, spec, bg, comps = spectrum(lo or c - 8, hi or c + 8, true, fitted, scale=10.0)
        p = self.path(name)
        write_text(p, region, be, spec, bg, comps, corr, sweeps=10)
        if dwell != "1.0":
            body = open(p).read().replace("Dwell Time (s)\t1.0", f"Dwell Time (s)\t{dwell}")
            open(p, "w").write(body)
        return p

    def test_2_flat_envelope_gives_no_offset(self):
        n = 120
        self.assertIsNone(x.align([0.0] * n, [5.0] * n))
        be, spec, bg, _ = spectrum(280, 292, {"C 1s A": (286.0, 1.2, 2000)}, scale=10.0)
        p = self.path("T_C1s")
        write_text(p, "C 1s", be, spec, bg, {"C 1s A": [5.0] * len(be)}, 0, sweeps=10)
        r = x.load_text(p)
        self.assertIsNone(r.correction)
        self.has(texts(x.run([p]))["T"], "not lined up")

    def test_3_points_outside_the_moved_fit_are_masked(self):
        p = self.text("T_C1s", "C 1s", {"C 1s A": (284.0, 1.2, 3000)}, 2.5)
        r = x.load_text(p)
        self.assertIn(None, r.env)
        self.assertLess(len(r.fitted), len(r.be))
        self.lacks(texts(x.run([p]))["T"], "not fitted")

    def test_4_residual_is_sqrt_of_reduced_chi2(self):
        true = {"O 1s A": (531.0, 1.4, 5000)}
        f = self.run_xlsx({"O 1s": spectrum(525, 538, true, {"O 1s A": (531.0, 1.9, 4300)})})["s.xlsx"]
        msg = next(g for g in f if "Residual" in g)
        mult = float(msg.split("Residual ")[1].split("×")[0])
        chi = float(msg.split("reduced χ² ")[1].split(";")[0].split(")")[0])
        self.assertAlmostEqual(mult, chi ** 0.5, delta=0.06)

    def test_5_nan_exposure_is_not_used(self):
        p = self.text("T_Nb3d", "Nb 3d", {"Nb 3d 5/2": (205.5, 1.2, 20), "Nb 3d 3/2": (208.28, 1.2, 13)}, 2.2, dwell="nan")
        self.assertIsNone(x.load_text(p).exposure)
        self.lacks(texts(x.run([p]))["T"], "Weak signal")

    def test_6_every_spacing_is_tested_for_ladders(self):
        def reg(c0):   # an isolated 1.0 eV pair plus a 1.7 eV ladder
            return [{"name": f"X {k}", "centre": c, "area": 100} for k, c in enumerate([c0, c0 + 1.0, c0 + 5, c0 + 6.7, c0 + 8.4])]
        out = []
        x.ladders({"C 1s": reg(280), "O 1s": reg(528), "F 1s": reg(682)}, out)
        self.assertEqual(out[0][0], "Stop")
        self.assertIn("1.7", out[0][2])

    def test_7_spin_orbit_partners_are_not_rungs(self):
        def reg(orb, j1, j2, c0, split):
            return [{"name": f"{orb} {j} {t}", "centre": c, "area": a} for j, t, c, a in
                    [(j1, "A", c0, 300), (j2, "A", c0 + split, 200), (j1, "B", c0 + 2 * split, 150), (j2, "B", c0 + 3 * split, 100)]]
        fit = {"Nb 3d": reg("Nb 3d", "5/2", "3/2", 204.0, 2.78), "K 2p": reg("K 2p", "3/2", "1/2", 293.0, 2.8),
               "Nb 3d (2)": reg("Nb 3d", "5/2", "3/2", 214.0, 2.78)}
        out = []
        x.ladders(fit, out)
        self.assertFalse(any(f[0] == "Stop" for f in out), out)

    def test_8_rigid_shift_matches_components_by_name(self):
        a = {"C 1s": spectrum(280, 292, {"C 1s A": (284.8, 1.2, 3000), "C 1s B": (286.3, 1.2, 1000)}),
             "F 1s": spectrum(680, 692, {"F 1s A": (685.0, 1.6, 3000), "F 1s B": (686.5, 1.6, 1000)})}
        b = {"C 1s": spectrum(280, 292, {"C 1s A": (284.8, 1.2, 1000), "C 1s B": (286.3, 1.2, 3000)}),
             "F 1s": spectrum(680, 692, {"F 1s A": (685.0, 1.6, 1000), "F 1s B": (686.5, 1.6, 3000)})}
        write_xlsx(self.path("a.xlsx"), a)
        write_xlsx(self.path("b.xlsx"), b)
        self.lacks(texts(x.run([self.path("a.xlsx"), self.path("b.xlsx")]))["Across files"], "rigid")

    def test_9_metal_needs_no_oxide_oxygen(self):
        out = []
        s = {"lines": {"O 1s": [(530.5, 12.5, "Nb=O")], "Nb 3d 5/2": [(202.2, 10.0, "Nb metal"), (207.5, 5.0, "Nb2O5")]},
             "absent": set(), "traces": set(), "shift": None}
        x.species_checks("S", s, [], out)
        self.assertFalse(any("Lattice O" in f[2] for f in out), out)
        s["lines"]["Nb 3d 5/2"] = [(207.5, 15.0, "Nb2O5")]
        out = []
        x.species_checks("S", s, [], out)
        self.assertTrue(any("Lattice O" in f[2] for f in out), out)

    def test_10_mixed_oxide_has_no_fixed_ratio(self):
        x.SPECIES.append(("mixed oxide", "mixed oxide", {"Li": None, "Ni": None, "Mn": None, "Co": None}))
        self.addCleanup(x.SPECIES.pop)
        lines = {"Li 1s": [(54.0, 3.0, "mixed oxide")], "Ni 2p 3/2": [(855.0, 1.0, "mixed oxide")], "Mn 2p 3/2": [(642.0, 1.0, "mixed oxide")],
                 "Co 2p 3/2": [(780.0, 1.0, "mixed oxide")]}
        out = []
        x.species_checks("S", {"lines": lines, "absent": set(), "traces": set(), "shift": None}, [], out)
        self.assertEqual(out, [])
        del lines["Mn 2p 3/2"]
        out = []
        x.species_checks("S", {"lines": lines, "absent": set(), "traces": set(), "shift": None}, [], out)
        self.assertTrue(any("no fitted Mn signal" in f[2] for f in out), out)

    def test_11_doublet_partner_missing_and_used_once(self):
        f = self.run_xlsx({"P 2p": spectrum(128, 140, {"P 2p 3/2": (133.4, 1.1, 2000)})})["s.xlsx"]
        self.has(f, "without spin-orbit partner")
        comps = [{"name": "P 2p 3/2 A", "centre": 133.4, "area": 200}, {"name": "P 2p 3/2 B", "centre": 133.5, "area": 200},
                 {"name": "P 2p 1/2 A", "centre": 134.24, "area": 100}]
        pairs, lone = x.doublets(comps, "P 2p")["P 2p"]
        self.assertEqual((len(pairs), len(lone)), (1, 1))

    def test_12_cu_satellites_only_when_measured(self):
        p = {"Cu 2p 3/2 A": (935.0, 2.5, 3000)}
        self.lacks(self.run_xlsx({"Cu 2p": spectrum(925, 939, p)})["s.xlsx"], "satellites")

    def test_13_summary_matches_per_orbital(self):
        fe = {"Fe 2p": spectrum(700, 735, {"Fe 2p 3/2": (711.0, 3, 900), "Fe 2p 1/2": (724.1, 3, 450)}),
              "Fe 3p": spectrum(48, 62, {"Fe 3p A": (55.6, 2.0, 300)})}
        write_xlsx(self.path("S1.xlsx"), fe)
        write_summary(self.path("t.xlsx"), {"S1": {"lines": [("Fe 2p 3/2", 711.0, 5.0, "Fe3+")]}})
        f = texts(x.run([self.path("t.xlsx"), self.path("S1.xlsx")]))["S1.xlsx"]
        self.lacks(f, "not in the")

    def test_14_signed_shift_is_kept(self):
        be, spec, bg, comps = spectrum(274, 290, {"C 1s A": (282.6, 1.2, 3000)}, scale=10.0)
        write_text(self.path("X_P1_C1s"), "C 1s", be, spec, bg, comps, 2.2, sweeps=10)
        write_summary(self.path("t.xlsx"), {"P1": {"lines": [("C 1s", 284.8, 50.0, "C-C")], "shift": -2.2}})
        self.has(texts(x.run([self.path("t.xlsx"), self.path("X_P1_C1s")]))["X_P1"], "-2.20", "+2.20")

    def test_15_labels_keep_bond_order(self):
        self.assertFalse(x.same_label("C-O", "C=O"))
        self.assertFalse(x.same_label("C=O", "COO"))
        self.assertTrue(x.same_label("C-C,H", "C-(C,H)"))
        self.assertTrue(x.same_label("sp2", "sp2 carbon"))

    def test_16_odd_annotation_cells(self):
        rows = [("C 1s", 284.8, 50.0, "   "), (None, 286.3, 20.0, 42), (None, 288.6, 10.0, "C-O")]
        write_summary(self.path("t.xlsx"), {"S1": {"lines": rows}, "S2": {"lines": rows}})
        self.assertEqual(set(x.load_summary(self.path("t.xlsx"))), {"S1", "S2"})

    def test_17_broken_files_do_not_stop_the_batch(self):
        empty, nohead = self.path("T_C1s"), self.path("T_O1s")
        open(empty, "w").close()
        open(nohead, "w").write("Dataset O 1s:1(test)\n1\t2\t3\n")
        good = self.text("U_C1s", "C 1s", {"C 1s A": (282.3, 1.2, 3000)}, 2.5)
        res = texts(x.run([empty, nohead, good]))
        self.has(res["T"], "Not read")
        self.assertIn("U", res)
        be, spec, bg, comps = spectrum(280, 292, {"C 1s A": (284.8, 1.2, 3000)})
        spec[10] = None
        write_xlsx(self.path("blank.xlsx"), {"C 1s": (be, spec, bg, comps)})
        self.assertEqual(len(x.load(self.path("blank.xlsx"))[0][0].fitted), len(be) - 1)

    def test_18_unsupported_inputs_and_collisions(self):
        wb = openpyxl.Workbook()
        wb.active.append(["nothing here"])
        wb.save(self.path("other.xlsx"))
        self.has(texts(x.run([self.path("other.xlsx")]))["other.xlsx"], "Not read")
        a = self.text("T_C1s", "C 1s", {"C 1s A": (282.3, 1.2, 3000)}, 2.5)
        b = self.text("T_C1s2", "C 1s", {"C 1s A": (282.3, 1.2, 3000)}, 2.5)
        os.rename(b, self.path("T_C1s-repeat"))
        res = x.run([a, self.path("T_C1s-repeat")])
        os.makedirs(self.path("d1"))
        os.makedirs(self.path("d2"))
        for d in ("d1", "d2"):
            write_xlsx(os.path.join(self.d, d, "s.xlsx"), {"C 1s": spectrum(280, 292, {"C 1s A": (284.8, 1.2, 3000)})})
        res = x.run([os.path.join(self.d, "d1", "s.xlsx"), os.path.join(self.d, "d2", "s.xlsx")])
        self.assertEqual(len(res), 3)   # two samples and 'Across files'


@unittest.skipUnless(CLI, "needs LIBREXPS_CLI (the C++ engine)")
class Chemist(Base):
    """polymers, limits, corrected ranges, what changed; laddering that is no copy"""
    def cli(self, regions, sv=None, name="s.xlsx", more=()):
        p = os.path.join(self.d, name)
        write_xlsx(p, regions)
        if sv:
            add_survey(p, *sv)
        return subprocess.run([CLI, p, *more], capture_output=True, encoding="utf-8").stdout

    @staticmethod
    def line(lo, hi, **peaks):
        return spectrum(lo, hi, {k.replace("_", " "): v for k, v in peaks.items()})

    def test_fluoropolymer_on_oxide(self):
        c = self.line(278, 298, CC=(284.8, 1.3, 3000), CH2=(286.4, 1.3, 1000), CF2=(290.9, 1.3, 1000))
        o = self.line(524, 540, O=(530.2, 1.4, 1500))
        self.assertIn("CF2 groups (fluoropolymer with CH2) supported", self.cli({"C 1s": c, "O 1s": o, "F 1s": self.line(678, 696, F=(687.8, 1.6, 8000))}))
        self.assertIn("CF2 groups (fluoropolymer with CH2) excluded", self.cli({"C 1s": c, "O 1s": o, "F 1s": self.line(678, 696, F=(685.0, 1.6, 8000))}))
        self.assertIn("cannot be decided. F 1s was not measured", self.cli({"C 1s": c, "O 1s": o}))

    def test_sodium_carboxylate_and_limits(self):
        c = self.line(278, 298, CC=(284.8, 1.3, 3000), COO=(288.4, 1.3, 1500))
        o = self.line(524, 540, O=(531.5, 1.5, 5000))
        t = self.cli({"C 1s": c, "O 1s": o}, survey([(284.8, 2.5, 3000), (531.5, 2.5, 5000)]))
        self.assertRegex(t, r"sodium carboxylate excluded\. Na is below [0-9.]+ at")
        self.assertRegex(t, "At most, in at.%:.*S [0-9.]+.*Na [0-9.]+")
        self.assertIn("sodium carboxylate possible", self.cli({"C 1s": c, "O 1s": o, "Na 1s": self.line(1064, 1080, Na=(1071.3, 1.6, 8000))}))

    def data(self, regions, sv=None):
        a = json.loads(self.cli(regions, sv, more=["--json"]))[0]
        return a, {r["line"]: r for r in a["totals"]}

    def test_limit_of_a_scan(self):   # a line of known amount too weak to see: the limit is above it, and not far above
        c, o = self.line(278, 294, CC=(284.8, 1.3, 3000)), self.line(524, 540, O=(531.5, 1.5, 3000))
        for height in (0, 8, 15):
            n = spectrum(392, 408, {"N 1s": (400.0, 1.5, height)}, fitted={}, seed=9)
            _, t = self.data({"C 1s": c, "O 1s": o, "N 1s": n})
            areas = {"C 1s": 1.3 * 3000 / x.RSF["C 1s"], "O 1s": 1.5 * 3000 / x.RSF["O 1s"], "N 1s": 1.5 * height / x.RSF["N 1s"]}
            true = 100 * areas["N 1s"] / sum(areas.values())
            self.assertEqual((t["N 1s"]["report"], t["N 1s"]["report_as"][:2]), ("limit", "< "), t["N 1s"])
            self.assertTrue(true < t["N 1s"]["limit"] < 5, (true, t["N 1s"]["limit"]))

    def test_a_found_but_weak_line_is_a_limit(self):
        c, o = self.line(278, 294, CC=(284.8, 1.3, 3000)), self.line(524, 540, O=(531.5, 1.5, 3000))
        a, t = self.data({"C 1s": c, "O 1s": o, "N 1s": spectrum(392, 408, {"N 1s": (400.0, 1.5, 6)}, fitted={"N 1s": (400.0, 1.5, 12)}, seed=9)})
        n = t["N 1s"]
        self.assertNotIn("±", n["report_as"])
        self.assertTrue(n["report_as"].startswith("< ") and n["limit"] > n["at"] > 0, n)
        self.assertNotEqual(a["amounts"]["heading"], "Can be reported")

    def test_aluminium_from_al2s_and_cu3s(self):   # known amounts of Al and Cu; Al 2p is fitted as if all of it were Al
        for share in (0.3, 0.5, 0.8):
            for slope in (0, 40):   # a step in the survey under Al 2s and Cu 3s: a wrong background there
                al, k = 3000 * share, 3000 * (1 - share)   # Al 2p, Cu 3p
                r = {"Al 2p": spectrum(66, 88, {"Al": (74.6, 1.6, al), "Cu": (76.5, 3.5, k * 1.6 / 3.5)}, fitted={"Al 2p A": (74.6, 1.6, al), "Al 2p B": (76.5, 3.5, k * 1.6 / 3.5)}),
                     "Cu 2p": self.line(925, 945, Cu=(932.6, 1.6, k / 0.131)), "O 1s": self.line(524, 540, O=(531.5, 1.5, 9000)), "C 1s": self.line(278, 294, CC=(284.8, 1.3, 3000))}
                sv = survey([(74.6, 3, 2 * al), (76.5, 4, 1.5 * k), (119, 3, 2 * al * 0.753 / 0.537), (122.5, 4, 1.5 * k * 0.957 / 2.478), (531.5, 3, 9000), (284.8, 3, 3000), (932.6, 3, 2 * k / 0.131)], steps=[(120, slope)])
                _, t = self.data(r, sv)
                w = t["Al 2p"]
                m = re.search(r"(\d+)–(\d+) % of the Al 2p scan is Al", w["details"])
                self.assertTrue(m, w)
                self.assertTrue(int(m[1]) <= 100 * share <= int(m[2]), (share, slope, m[0]))
                n = {l: q["at"] * (share if l == "Al 2p" else 1) for l, q in t.items() if q["at"]}
                if "disagrees" not in w["details"]:
                    self.assertTrue(w["range"][0] - 0.5 <= 100 * n["Al 2p"] / sum(n.values()) <= w["range"][1] + 0.5, (share, slope, w["range"], n))

    def test_iron_under_lithium_is_a_range(self):
        r = {"Li 1s": self.line(48, 64, Li=(55.5, 1.5, 300)), "F 1s": self.line(678, 696, F=(685.0, 1.6, 9000)), "O 1s": self.line(524, 540, O=(530.2, 1.4, 5000)), "C 1s": self.line(278, 294, CC=(284.8, 1.3, 2000))}
        t = self.cli(r, survey(Answers.COMMON + Answers.FE + [(55.5, 3.0, 600)], ["Fe 2p"], steps=[(709, 300)]))
        self.assertRegex(t, r"(?m)^Li 1s\t[\d.]+–[\d.]+\t")
        self.assertIn("Ranges: corrected for Fe 3p", t)

    def test_what_changed_and_one_note_for_the_shifts(self):
        a = {"C 1s": self.line(278, 294, CC=(284.8, 1.3, 2000)), "F 1s": self.line(678, 696, F=(685.0, 1.6, 20000)), "O 1s": self.line(524, 540, O=(530.2, 1.4, 5000))}
        b = {"C 1s": a["C 1s"], "F 1s": self.line(678, 696, F=(686.0, 1.6, 2000)), "O 1s": self.line(524, 540, O=(531.7, 1.4, 5000))}
        self.cli(b, name="b.xlsx")
        t = self.cli(a, name="a.xlsx", more=[os.path.join(self.d, "b.xlsx")])
        self.assertRegex(t, r"a.xlsx → b.xlsx: F \d+ → [\d.]+ at.%")
        self.assertEqual(t.count("moved by"), 0 if "different amounts" not in t else 1)

    def test_a_larger_peak_is_no_charged_copy(self):
        up = lambda el, c0, h: spectrum(c0 - 6, c0 + 11, {f"{el} {k}": (c0 + 1.7 * k, 1.2, v) for k, v in enumerate(h)})
        t = self.cli({"C 1s": up("C 1s", 284.8, (800, 1500, 3000)), "O 1s": up("O 1s", 531.0, (800, 1600, 3000)), "F 1s": up("F 1s", 685.0, (700, 1500, 3200))})
        self.assertNotIn("May be ", t)
        self.assertIn("lie about 1.7 eV apart", t)

    def test_help_and_a_mistyped_name(self):
        r = subprocess.run([CLI, "--help"], capture_output=True, encoding="utf-8")
        self.assertEqual((r.returncode, r.stdout.startswith("librexps-cli")), (0, True))
        r = subprocess.run([CLI, os.path.join(self.d, "nothing.xlsx")], capture_output=True, encoding="utf-8")
        self.assertIn("no such file", r.stderr)
        self.assertEqual(r.returncode, 1)


class SecondReviewFixes(Base):
    """one test per fix from the second review"""

    def table(self, rows):
        wb = openpyxl.Workbook()
        for r in rows:
            wb.active.append(r)
        wb.save(self.path("t.xlsx"))
        return x.load_summary(self.path("t.xlsx"))

    def test_1_short_name_row(self):
        t = self.table([["T"], ["Line", "S1"], [None, "BE, eV", "FWHM, eV", "AC, at.%", None, None, "BE, eV", "FWHM, eV", "AC, at.%"],
                        ["C 1s", 284.8, 1.0, 50.0, "C-C", None, 284.9, 1.0, 40.0]])
        self.assertIn("S1", t)

    def test_2_blocks_do_not_bleed_and_element_labels_stay(self):
        t = self.table([["T"], ["Line", "S1", None, None, None, "Line", "S2"],
                        [None, "BE, eV", "FWHM, eV", "AC, at.%", None, None, "BE, eV", "FWHM, eV", "AC, at.%"],
                        ["Nb 3d 5/2", 202.2, 1.0, 5.0, "Nb metal", "BE shift", "BE shift = 2.0 eV"],
                        [None, 207.5, 1.0, 9.0, "Nb2O5"]])
        self.assertEqual([r[2] for r in t["S1"]["lines"]["Nb 3d 5/2"]], ["Nb metal", "Nb2O5"])
        self.assertIsNone(t["S1"]["shift"])
        self.assertEqual(t["S2"]["shift"], 2.0)

    def test_3_offset_found_for_a_peak_near_the_window_edge(self):
        be, spec, bg, comps = spectrum(280, 295, {"C 1s A": (282.3, 1.2, 3000)}, scale=10.0)
        write_text(self.path("T_C1s"), "C 1s", be, spec, bg, comps, 2.5, sweeps=10)
        self.assertAlmostEqual(x.load_text(self.path("T_C1s")).correction, 2.5, places=6)

    def test_4_hydroxide_is_not_oxide_and_saturated_is_not_satellite(self):
        self.assertFalse(x.same_label("hydroxide", "lattice O"))
        self.assertFalse(x.same_label("oxide", "hydroxide"))
        self.assertFalse(x.same_label("saturated", "sat"))
        self.assertTrue(x.same_label("sat", "π-π* excitation"))

    def test_5_every_element_of_a_ternary_is_checked(self):
        x.SPECIES.append(("alum", "alum", {"K": 1, "Al": 1, "S": 2}))
        self.addCleanup(x.SPECIES.pop)
        lines = {"K 2p 3/2": [(293.0, 5.0, "alum")], "Al 2p": [(74.7, 5.0, "alum")], "S 2p 3/2": [(169.0, 40.0, "alum")]}
        out = []
        x.species_checks("S", {"lines": lines, "absent": set(), "traces": set(), "shift": None}, [], out)
        self.assertTrue(any("S:" in f[2] or ":S" in f[2] for f in out), out)

    def test_6_duplicate_text_columns_stay_apart(self):
        be, spec, bg, comps = spectrum(276, 290, {"C 1s A": (282.3, 1.2, 3000), "C 1s B": (284.0, 1.2, 1000)}, scale=10.0)
        p = self.path("T_C1s")
        write_text(p, "C 1s", be, spec, bg, comps, 0.0, sweeps=10)
        body = open(p).read().replace("C 1s B(cps)", "C 1s A(cps)")
        open(p, "w").write(body)
        self.assertEqual(len(x.load_text(p).comps), 2)

    def test_7_unnamed_doublet_with_bad_ratio_is_checked(self):
        p = {"Ti 2p A": (458.8, 1.2, 1000), "Ti 2p B": (464.5, 1.2, 1500)}
        self.has(self.run_xlsx({"Ti 2p": spectrum(452, 472, p)})["s.xlsx"], "splitting", "area ratio")

    def test_8_summary_samples_match_whole_names(self):
        self.assertTrue(x.matches("A@B", "/d/X_A_B.xlsx"))
        self.assertFalse(x.matches("A", "/d/X_A_B.xlsx"))
        self.assertFalse(x.matches("Sample 1", "/d/S21.xlsx"))
        self.assertEqual(os.path.basename(x.sample_key("/d/cell_1.5V_C1s")), "cell_1.5V")
        self.assertEqual(os.path.basename(x.sample_key("/d/S1_Nb_3d.txt")), "S1")

    def test_9_shift_in_a_label_and_numeric_shift_cell(self):
        t = self.table([["T"], ["Line", "S1"], [None, "BE, eV", "FWHM, eV", "AC, at.%"],
                        ["C 1s", 284.8, 1.0, 50.0, "C-C"], [None, 286.0, 1.0, 10.0, "charging shift"],
                        [None, 288.6, 1.0, 5.0, "COO"], ["BE shift", 1.5]])
        self.assertEqual(len(t["S1"]["lines"]["C 1s"]), 3)
        self.assertEqual(t["S1"]["shift"], 1.5)

    def test_10_unfitted_text_export_without_counting_time_is_corrected(self):
        be, spec, bg, comps = spectrum(274, 290, {"C 1s A": (282.3, 1.2, 3000)}, scale=10.0)
        write_text(self.path("T_C1s"), "C 1s", be, spec, bg, comps, 2.5, sweeps=10)
        be, spec, bg, _ = spectrum(195, 214, {"X": (199.0, 2.4, 60)}, scale=10.0)
        write_text(self.path("T_Nb3d"), "Nb 3d", be, spec, bg, {}, 0, sweeps=10)
        body = open(self.path("T_Nb3d")).read().replace("Dwell Time (s)\t1.0", "Dwell Time (s)\tnan")
        open(self.path("T_Nb3d"), "w").write(body)
        self.has(texts(x.run([self.path("T_C1s"), self.path("T_Nb3d")]))["T"], "Not fitted, but a peak", " 201.")

    def test_11_padded_header_and_unfitted_sheet(self):
        wb = openpyxl.Workbook()
        ws = wb.active
        ws.title = "Nb 3d"
        ws.append(["Binding energy (eV)", "Spectrum ", "Background "])
        be, spec, bg, _ = spectrum(198, 214, {"X": (204.0, 2.0, 400)})
        for i in range(len(be)):
            ws.append([be[i], spec[i], bg[i]])
        wb.save(self.path("u.xlsx"))
        self.has(texts(x.run([self.path("u.xlsx")]))["u.xlsx"], "Not fitted, but a peak")

    def test_12_orbitals_in_other_windows_and_second_scans(self):
        self.assertEqual(x.orbital("Fe 3p A", "Li 1s"), "Fe 3p")
        self.assertEqual(x.orbital("Li 1s A", "Li 1s (2)"), "Li 1s")
        li = {"Li 1s A": (55.0, 1.5, 1000), "Fe 3p A": (57.5, 2.0, 300)}
        write_xlsx(self.path("S1.xlsx"), {"Li 1s": spectrum(48, 64, li)})
        write_summary(self.path("t.xlsx"), {"S1": {"lines": [("Li 1s", 55.0, 10.0, "LiF")]}})
        f = texts(x.run([self.path("t.xlsx"), self.path("S1.xlsx")]))["S1.xlsx"]
        self.lacks(f, "not in the table")
        cu = {"Cu 2p 3/2 A": (935.0, 2.5, 3000), "Cu 2p 1/2 A": (954.8, 2.5, 1500)}
        f = self.run_xlsx({"Cu 2p": spectrum(925, 965, cu), "Cu 2p (2)": spectrum(925, 965, cu)}, "c.xlsx")["c.xlsx"]
        self.assertEqual(sum("satellites" in g for g in f), 2)


class Sensitivity(Base):
    """sensitivity factors: transmission, quantification, comparison with the table, estimation, CSV"""
    W = 1.4   # FWHM of every synthetic line (eV)

    def sample(self, folder, name, atpct, rsf, trans=0.5, table=True, labels=None, scale=1000.0):
        """text exports of one sample whose areas ÷ transmission ÷ RSF follow atpct; plus a summary table"""
        os.makedirs(os.path.join(self.d, folder), exist_ok=True)
        centre = {"C 1s": 284.8, "O 1s": 531.0, "F 1s": 685.0, "Ca 2p": 347.5, "Nb 3d": 207.5, "Li 1s": 55.5}
        files = []
        for line, at in atpct.items():
            c = centre[line]
            h = at * rsf[line] * trans * scale / (self.W * 1.0645)
            tag = (labels or {}).get(line, "A")
            be, spec, bg, comps = spectrum(c - 8, c + 8, {f"{line} {tag}": (c, self.W, h)}, scale=10.0)
            f = os.path.join(self.d, folder, f"{name}_{line.replace(' ', '')}")
            write_text(f, line, be, spec, bg, comps, 0.0, sweeps=10, trans=trans)
            files.append(f)
        if table:
            write_summary(os.path.join(self.d, folder, "table.xlsx"),
                          {name: {"lines": [(l, centre[l], v, (labels or {}).get(l, "")) for l, v in atpct.items()]}})
        return files

    def test_area_is_divided_by_the_transmission(self):
        f = self.sample("a", "S1", {"C 1s": 50.0}, x.PUBLISHED_RSF, trans=0.25, table=False)[0]
        c = x.load_text(f).component("C 1s A")
        self.assertAlmostEqual(c["area_t"], c["area"] / 0.25, places=6)

    def test_quantify(self):
        at = x.quantify({"C 1s": 0.278 * 60, "O 1s": 0.780 * 40}, x.PUBLISHED_RSF)
        self.assertAlmostEqual(at["C 1s"], 60.0, places=6)

    def test_table_against_areas_over_rsf(self):
        good = self.sample("g", "S1", {"C 1s": 60.0, "O 1s": 40.0}, x.PUBLISHED_RSF)
        self.lacks(texts(x.run([os.path.join(self.d, "g")]))["S1"], "quantification")
        self.sample("b", "S1", {"C 1s": 60.0, "O 1s": 40.0}, x.PUBLISHED_RSF, table=False)
        write_summary(os.path.join(self.d, "b", "table.xlsx"), {"S1": {"lines": [("C 1s", 284.8, 30.0, ""), ("O 1s", 531.0, 70.0, "")]}})
        self.has(texts(x.run([os.path.join(self.d, "b")]))["S1"], "quantification", "O 1s table 70.0")
        self.assertTrue(good)

    def test_estimate_recovers_the_factors(self):
        true = dict(x.PUBLISHED_RSF, **{"Li 1s": 0.03})
        self.sample("s1", "S1", {"C 1s": 40.0, "O 1s": 30.0, "F 1s": 20.0, "Li 1s": 10.0}, true, trans=0.4)
        self.sample("s2", "S2", {"C 1s": 50.0, "F 1s": 25.0, "Li 1s": 25.0, "Nb 3d": 5.0}, true, trans=0.6)
        keep = []
        x.run([self.d], keep)
        rows = {l: (m, sd, n) for l, m, sd, n, _ in x.rsf_table(x.estimate_rsf([k for k in keep if k[3]]))}
        self.assertAlmostEqual(rows["Li 1s"][0], 0.03, delta=0.002)
        self.assertEqual(rows["Li 1s"][2], 2)
        self.assertAlmostEqual(rows["O 1s"][0], 0.780, delta=0.02)
        self.assertEqual(rows["F 1s"][:2], (1.0, 0.0))

    def test_command_line_saves_and_uses_the_table(self):
        true = dict(x.PUBLISHED_RSF, **{"Li 1s": 0.03})
        self.sample("s1", "S1", {"C 1s": 40.0, "F 1s": 30.0, "Li 1s": 30.0}, true)
        csv = self.path("rsf.csv")
        import contextlib
        import io
        saved = dict(x.RSF)
        try:
            with contextlib.redirect_stdout(io.StringIO()) as o:
                x.main(["--rsf-from", os.path.join(self.d, "s1"), "--save-rsf", csv])
            self.assertIn("Li 1s", o.getvalue())
            self.assertAlmostEqual(x.load_rsf(csv)["Li 1s"], 0.03, delta=0.002)
            with contextlib.redirect_stdout(io.StringIO()):
                x.main(["--rsf", csv, os.path.join(self.d, "s1", "S1_C1s")])
            self.assertAlmostEqual(x.RSF["Li 1s"], 0.03, delta=0.002)
        finally:
            x.RSF.clear()
            x.RSF.update(saved)

    def test_stoichiometry_from_fit_areas_without_a_table(self):
        lab = {"F 1s": "CaF2", "Ca 2p": "CaF2"}
        ok = self.sample("o", "S1", {"Ca 2p": 10.0, "F 1s": 20.0}, x.PUBLISHED_RSF, table=False, labels=lab)
        bad = self.sample("w", "S2", {"Ca 2p": 10.0, "F 1s": 60.0}, x.PUBLISHED_RSF, table=False, labels=lab)
        self.lacks(texts(x.run(ok))["S1"], "CaF2")
        self.has(texts(x.run(bad))["S2"], "F:Ca", "CaF2")


class CountedOnce(Base):
    """random samples: the counted at.% add to 100, each element is in them once, both engines agree"""
    LINES = {"C 1s": 284.8, "O 1s": 531.0, "F 1s": 685.0, "N 1s": 399.0, "K 2p": 292.8, "K 2s": 377.0, "K 3p": 17.0, "Al 2p": 74.5, "Al 2s": 119.0,
             "Cu 2p": 933.0, "Cu 3p": 76.0, "Si 2p": 102.0, "Si 2s": 153.0, "Cl 2p": 199.0, "Cl 2s": 270.0, "Na 1s": 1071.0, "Na 2s": 63.0, "S 2p": 168.0}
    OWN = {"K 2s": 0.45, "K 3p": 0.2, "Al 2s": 0.25, "Cu 3p": 0.8, "Si 2s": 0.3, "Cl 2s": 0.4, "Na 2s": 0.1, "Al 2p": 0.19, "K 2p": 1.4}

    def write(self, rnd, name):
        """one sample -> ({line: area sign}, {line: name in the table})"""
        els = {}
        for l in self.LINES:
            els.setdefault(l.split()[0], []).append(l)
        sheets, sign, wide = {}, {}, [k * 0.5 - 3 for k in range(13)]
        for el in rnd.sample(sorted(els), rnd.randint(3, 8)):
            for l in rnd.sample(els[el], rnd.randint(1, len(els[el]))):
                close, e0 = l.replace(" ", ""), self.LINES[l]
                for sheet in [rnd.choice([l, close])] + [l + " (2)"] * (rnd.random() < 0.2):
                    h = rnd.choice([0.0, -1.0]) if rnd.random() < 0.1 else rnd.uniform(0.2, 20)
                    if sheet[-1] != ")":
                        sign[l] = h
                    one = peak_row([e0 + d for d in wide], e0, 1000 * h)
                    comp = rnd.choice([l, close] + ([l + "3/2", close + "3/2"] if l[-1] == "p" else [])) + rnd.choice(["", " A"])
                    sheets[sheet] = ([e0 + d for d in wide], [500 + v + rnd.gauss(0, 5) for v in one], [500.0] * len(wide), {comp: one})
        write_xlsx(self.path(name + ".xlsx"), sheets)
        return sign, {l: rnd.choice([l, l.replace(" ", "")] + ([l + "3/2"] if l[-1] == "p" else [])) for l in sign if rnd.random() < 0.6}

    def test_random_samples(self):
        rnd, old, many, chosen = random.Random(17), dict(x.RSF), 0, 0
        for batch in range(50):   # small ones: files are compared in pairs
            files, truth, blocks, csv = [], {}, {}, self.path("own.csv")
            own = {l: v * rnd.uniform(0.7, 1.4) for l, v in self.OWN.items() if rnd.random() < 0.7}
            with open(csv, "w") as f:
                f.writelines(f"{rnd.choice([l, l.replace(' ', '')])},{v}\n" for l, v in own.items())
                f.write("Cu 2p,0\n")   # no factor: the table's own stays
            for k in range(10):
                name = f"q{batch:02d}{k}x"
                truth[name] = self.write(rnd, name)
                files.append(self.path(name + ".xlsx"))
                if len(truth[name][1]) and rnd.random() < 0.5:
                    blocks[name] = {"lines": [(n, self.LINES[l], 100 / len(truth[name][1]), "") for l, n in truth[name][1].items()]}
            write_summary(self.path("table.xlsx"), blocks)
            files.append(self.path("table.xlsx"))
            try:
                x.RSF.update(x.load_rsf(csv))
                keep = []
                found = {o.assessment["sample"]: checked(o.assessment) for _, o in x.run(files, keep) if getattr(o, "assessment", None)}
                rsf = dict(x.RSF)
            finally:
                x.RSF.clear()
                x.RSF.update(old)
            area = {os.path.basename(p)[:-5]: x.line_areas(r, fit) for p, r, fit, _ in keep}
            fac = {os.path.basename(p)[:-5]: x.sample_factors(r, fit, rsf) for p, r, fit, _ in keep}   # a Cu 2p3/2 alone in its narrow scan: its own factor
            self.assertEqual(set(found), set(truth))
            for name, (sign, listed) in truth.items():
                rows = {r["line"]: r for r in found[name]["totals"] if r["at"] is not None}
                want = {l for l, h in sign.items() if h > 0 and l in rsf}
                self.assertEqual(sorted(l.split()[0] for l in rows), sorted({l.split()[0] for l in want}), name)
                self.assertLessEqual(set(rows), want, name)
                if rows:
                    self.assertAlmostEqual(sum(r["at"] for r in rows.values()), 100, delta=1e-9)
                total = sum(area[name][l] / fac[name][l] for l in rows)
                for l, r in rows.items():
                    self.assertAlmostEqual(r["at"], 100 * area[name][l] / fac[name][l] / total, delta=1e-9, msg=name)
                    mine = {q for q in want if q.split()[0] == l.split()[0]}
                    many += len(mine) > 1
                    if name in blocks and mine & set(listed):   # the line in the user's table counts
                        chosen += len(mine) > 1
                        self.assertIn(l, listed, name)
            if CLI:
                r = subprocess.run([CLI, "--rsf", csv, "--json", *files], capture_output=True, encoding="utf-8")
                cpp = {a["sample"]: a for a in json.loads(r.stdout)}
                self.assertEqual(set(cpp), set(found))
                for name in found:
                    a, b = ({q["line"]: q for q in v[name]["totals"]} for v in (found, cpp))
                    self.assertEqual(set(a), set(b), name)
                    for l in a:
                        self.assertEqual(a[l]["text"], b[l]["text"], name)
                        for key in ("at", "at_alone", "table"):
                            u, v = a[l].get(key), b[l].get(key)
                            self.assertEqual(u is None, v is None, (name, l, key))
                            if u is not None:
                                self.assertAlmostEqual(u, v, delta=1e-9, msg=(name, l, key))
        self.assertGreater(many, 300)
        self.assertGreater(chosen, 50)


class TwoLines(Base):
    """factors for two lines of one element: it is in the 100 at.% once, the other line is a check"""
    CENTRE = {"C 1s": 284.8, "O 1s": 531.0, "F 1s": 685.0, "K 2p": 292.8, "K 2s": 377.0, "Al 2p": 74.5, "Al 2s": 119.0, "Cu 2p": 933.0, "Cu 3p": 76.0}
    KF = {"C 1s": 60.0, "F 1s": 20.0, "K 2p": 20.0, "K 2s": 20.0}   # at.% each line would show with the right factors
    FACTORS = {"K 2s": 0.45, "Al 2s": 0.25, "Cu 3p": 0.8}   # invented, as a user's file may hold

    def regions(self, atpct, scale=4.0, height=400.0, labels={}):
        f = {**x.RSF, **self.FACTORS}
        return {l: spectrum(self.CENTRE[l] - 6, self.CENTRE[l] + 6, {f"{l} {labels.get(l, 'A')}": (self.CENTRE[l], 1.5, at * f[l] * height)}, seed=k, scale=scale)
                for k, (l, at) in enumerate(atpct.items())}

    def ask(self, regions, factors=None, table=None, name="s.xlsx"):
        """the answers, from both engines, with a file of factors"""
        csv, old, files = self.path("own.csv"), dict(x.RSF), [self.path(name)]
        with open(csv, "w") as f:
            f.writelines(f"{l},{v}\n" for l, v in (self.FACTORS if factors is None else factors).items())
        write_xlsx(files[0], regions)
        if table:
            files.append(self.path("table.xlsx"))
            write_summary(files[1], {"s": {"lines": [(l, self.CENTRE[l], v, "") for l, v in table.items()]}})
        try:
            x.RSF.update(x.load_rsf(csv))
            out = next(o for _, o in x.run(files) if getattr(o, "assessment", None))
            a = checked(out.assessment)
            if CLI:
                call = lambda *q: subprocess.run([CLI, "--rsf", csv, *q, *files], capture_output=True, encoding="utf-8").stdout
                _same([out.assessment], json.loads(call("--json")))
                self.assertIn(xa.report_text(a), _plain(call(), json.loads(call("--json"))))
                buf = io.StringIO()
                with contextlib.redirect_stdout(buf):
                    x.report("s", list(out))
                self.assertEqual(_body(buf.getvalue()), _body(call("--findings")))
        finally:
            x.RSF.clear()
            x.RSF.update(old)
        self.found = " ".join(f[1] + ": " + f[2] for f in out)
        a["rows"] = {r["line"]: r for r in a["totals"]}
        self.assertAlmostEqual(sum(r["at"] or 0 for r in a["totals"]), 100, places=6)
        return a

    def test_the_element_is_counted_once(self):
        a = self.ask(self.regions(self.KF))
        for l, v in {"C 1s": 60, "F 1s": 20, "K 2p": 20}.items():
            self.assertAlmostEqual(a["rows"][l]["at"], v, delta=0.5)
        k = a["rows"]["K 2s"]
        self.assertIsNone(k["at"])
        self.assertAlmostEqual(k["at_alone"], 20, delta=0.5)
        self.assertEqual((k["counted_from"], k["level"], k["text"]), ("K 2p", "ok", "Not counted again: K is counted from K 2p. The two lines agree."))
        self.assertEqual(a["amounts"]["level"], "ok")
        self.assertIn("K 2s\t(2", xa.table_text(a))

    def test_no_factor_for_the_second_line(self):
        a = self.ask(self.regions(self.KF), {"C 1s": x.RSF["C 1s"]})
        self.assertEqual((a["rows"]["K 2s"]["level"], a["rows"]["K 2s"]["text"]), ("ok", "K 2s has no sensitivity factor; K is counted from K 2p."))
        self.assertAlmostEqual(a["rows"]["K 2p"]["at"], 20, delta=0.5)
        self.assertEqual(a["amounts"]["level"], "ok")

    def test_factors_that_are_not_positive_are_not_used(self):
        a = self.ask(self.regions(self.KF), {"K 2s": 0.0, "C 1s": -1.0, "K 2p": x.RSF["K 2p"]})
        self.assertAlmostEqual(a["rows"]["C 1s"]["at"], 60, delta=0.5)

    def test_line_names_without_a_space(self):
        for name in ("K 2p3/2", "K2p", "K2p3/2"):
            r = self.regions({"C 1s": 80.0, "K 2p": 20.0, "K 2s": 40.0})
            write_summary(self.path("t.xlsx"), {"s": {"lines": [("C 1s", 284.8, 80.0, ""), (name, 292.8, 20.0, "")]}})
            self.assertEqual(x.table_atpct(x.load_summary(self.path("t.xlsx"))["s"]), {"C 1s": 80.0, "K 2p": 20.0})
            self.CENTRE = {**self.CENTRE, name: 292.8}
            a = self.ask(r, table={"C 1s": 80.0, name: 20.0})
            self.assertAlmostEqual(a["rows"]["K 2p"]["at"], 20, delta=0.5)
            self.assertIsNone(a["rows"]["K 2s"]["at"])

    def test_no_second_factor_changes_nothing(self):
        r = self.regions({l: v for l, v in self.KF.items() if l != "K 2s"})
        a, b = self.ask(r), self.ask(r, {"K 2p": x.RSF["K 2p"]})
        self.assertEqual(a, b)
        self.assertNotIn("at_alone", str(a))

    def test_a_wrong_factor_is_said(self):
        a = self.ask(self.regions(self.KF), {"K 2s": 0.20})
        k, s = a["rows"]["K 2p"], a["rows"]["K 2s"]
        self.assertAlmostEqual(k["at"], 20, delta=0.5)
        self.assertEqual((k["level"], s["level"], a["amounts"]["level"]), ("check", "check", "check"))
        self.assertIn("more than the uncertainties allow", k["text"])
        self.assertIn("look for another element's line under K 2s", a["amounts"]["todo"])
        self.assertIn("A layer on top does not explain it", s["details"])

    def test_a_layer_on_top(self):
        a = self.ask(self.regions({"C 1s": 40.0, "O 1s": 30.0, "Cu 2p": 10.0, "Cu 3p": 20.0}))
        self.assertIn("or a layer on top.", a["rows"]["Cu 3p"]["text"])
        self.assertIn("a layer on top.", a["rows"]["Cu 3p"]["details"])
        a = self.ask(self.regions({"C 1s": 40.0, "O 1s": 30.0, "Cu 2p": 20.0, "Cu 3p": 10.0}))
        self.assertIn("A layer on top does not explain it", a["rows"]["Cu 3p"]["details"])

    def test_the_marked_line_does_not_count(self):
        r = self.regions({"C 1s": 50.0, "O 1s": 30.0, "K 2s": 20.0})
        c = self.CENTRE["K 2p"]
        h = 20 * x.RSF["K 2p"] * 400
        r["K 2p"] = spectrum(c - 6, c + 6, {"K 2p A": (c, 1.5, h), "K 2p B": (c + 3, 1.5, h)}, {"K 2p A": (c, 1.5, h)}, scale=4)   # half is not in the fit
        a = self.ask(r)
        self.assertAlmostEqual(a["rows"]["K 2s"]["at"], 20, delta=0.5)
        self.assertIn("Do not use", a["rows"]["K 2p"]["text"])
        self.assertIn("K is counted from K 2s", a["rows"]["K 2p"]["text"])
        self.assertEqual(a["amounts"]["level"], "ok")

    def test_overlapped_al2p(self):
        a = self.ask(self.regions({"C 1s": 40.0, "O 1s": 30.0, "Al 2p": 20.0, "Al 2s": 20.0, "Cu 2p": 10.0}))
        self.assertEqual(a["rows"]["Al 2p"]["counted_from"], "Al 2s")
        self.assertAlmostEqual(a["rows"]["Al 2s"]["at"], 20, delta=0.5)
        self.assertEqual(a["corrected"], {})

    def test_the_noisier_line_does_not_count(self):
        r = self.regions({"C 1s": 60.0, "F 1s": 20.0, "K 2s": 20.0}, height=40)
        r["K 2p"] = self.regions({"K 2p": 20.0}, height=40, scale=0.02)["K 2p"]
        self.assertEqual(self.ask(r)["rows"]["K 2p"]["counted_from"], "K 2s")

    def test_the_line_in_the_table_counts(self):
        a = self.ask(self.regions(self.KF), table={"C 1s": 60, "F 1s": 20, "K 2s": 20})
        self.assertEqual(a["rows"]["K 2p"]["counted_from"], "K 2s")
        self.assertEqual(a["amounts"]["level"], "ok")
        a = self.ask(self.regions(self.KF), table={"C 1s": 50, "F 1s": 16.7, "K 2p": 16.7, "K 2s": 16.6})
        self.assertAlmostEqual(a["rows"]["C 1s"]["at"], 60, delta=0.5)
        self.assertIn("Your table counts K twice, from K 2p and K 2s.", a["amounts"]["text"])

    def test_compounds_count_the_element_once(self):
        self.ask(self.regions({"F 1s": 60.0, "O 1s": 10.0, "Al 2p": 20.0, "Al 2s": 20.0}, labels={"F 1s": "AlF3", "Al 2p": "AlF3", "Al 2s": "AlF3"}))
        self.assertNotIn(", expected ", self.found)


def corner(a, line, k):
    """one overlap: the composition at the low (k=0) or high end of its share, from the ranges (the line falls as the share rises)"""
    return {l: v[1 - k] if l == line else v[k] for l, v in a["corrected"].items()}


class SingleLine(Base):
    """A doublet's first line measured alone (Cu 2p3/2, the scan ends before 2p1/2): counted with its own factor (Kratos Table 1:
    Cu 2p 5.321 whole, 2p3/2 3.547) in every at.%, under the key "Cu 2p". One test per known fault: a1_N and a2_N of the two earlier
    attempts, pre of 0.3.5. Heights: at.% x factor, the same width: the areas give these at.% with the right factors."""
    CENTRE = {"C 1s": 284.8, "O 1s": 531.0, "F 1s": 685.0, "Cu 2p": 933.0, "Cu 3p": 76.0}
    FACTORS = {"C 1s": 0.278}   # the same as in use: changes nothing
    H = 400.0
    ask = TwoLines.ask

    def scans(self, at, cu="Cu 2p 3/2 A", lo=927.0, both=False, cu3p=1.0):
        """at: {line: at.%}; Cu 2p3/2 alone from lo to 939 eV, or both lines (927-959 eV)"""
        out = {}
        for k, (l, v) in enumerate(at.items()):
            c = self.CENTRE[l]
            if l == "Cu 2p" and both:
                out[l] = spectrum(927, 959, {"Cu 2p 3/2 A": (c, 1.5, v * 3.547 * self.H), "Cu 2p 1/2 A": (c + 19.8, 1.5, v * 1.774 * self.H)}, seed=k, scale=4)
            elif l == "Cu 2p":
                out[l] = spectrum(lo, 939, {cu: (c, 1.5, v * 3.547 * self.H)}, seed=k, scale=4)
            else:
                f = 0.8 * cu3p if l == "Cu 3p" else x.RSF[l]
                out[l] = spectrum(c - 6, c + 6, {f"{l} A": (c, 1.5, v * f * self.H)}, seed=k, scale=4)
        return out

    def cu(self, regions, factors=None, **k):
        a = self.ask(regions, factors or self.FACTORS, **k)
        return a["rows"]["Cu 2p"]["at"]

    def fit_table(self, regions):
        """the table made from the fit areas when there is no table of the user's (species and stoichiometry)"""
        seen, real = [], x.species_checks
        def spy(name, s, *a, **k):
            if name == "fit areas":
                seen.append(s)
            return real(name, s, *a, **k)
        x.species_checks = spy
        try:
            self.ask(regions, self.FACTORS)
        finally:
            x.species_checks = real
        return seen[-1]["lines"] if seen else {}

    def test_single_a1_1_species_share(self):   # the Cu species: 50 %, as the line
        for both in (False, True):
            rows = self.fit_table(self.scans({"C 1s": 50, "Cu 2p": 50}, both=both))
            self.assertEqual(len(rows.get("Cu 2p", [])), 1, both)
            self.assertAlmostEqual(rows["Cu 2p"][0][1], 50, delta=0.5, msg=f"both lines: {both}")

    def test_single_a1_2_whole_factor_file(self):   # Cu 2p 10.642 (twice 5.321): Cu 33.3 at.%, one line (its factor 7.094) or both
        f = {"Cu 2p": 10.642}
        self.assertAlmostEqual(self.cu(self.scans({"C 1s": 50, "Cu 2p": 50}, both=True), f), 100 / 3, delta=0.5)
        self.assertAlmostEqual(self.cu(self.scans({"C 1s": 50, "Cu 2p": 50}), f), 100 / 3, delta=0.5)

    def test_single_a1_3_table_comparison(self):   # calculated Cu 20 / C 80
        r = self.scans({"C 1s": 80, "Cu 2p": 20})
        self.assertAlmostEqual(self.cu(r, table={"C 1s": 80, "Cu 2p": 20}), 20, delta=0.5)
        self.assertNotIn("quantification:", self.found)   # the table is right
        self.cu(r, table={"C 1s": 85.714, "Cu 2p": 14.286})   # the whole-doublet factor on the 2p3/2 area
        self.assertIn("quantification:", self.found)
        self.cu(r, table={"C 1s": 72.727, "Cu 2p": 27.273})   # Cu 1.5 times too high against C
        self.assertIn("quantification:", self.found)

    def test_single_a1_5_mn_metal_pairs(self):   # kept as a regression test: two Mn metal doublets, 11.2 eV each, paired as fitted
        two = [{"name": "Mn 2p3/2 A", "centre": 638.8, "area": 2}, {"name": "Mn 2p1/2 A", "centre": 650.0, "area": 1},
               {"name": "Mn 2p3/2 B", "centre": 639.4, "area": 2}, {"name": "Mn 2p1/2 B", "centre": 650.6, "area": 1}]
        pairs, lone = x.doublets(two, "Mn 2p")["Mn 2p"]
        self.assertEqual(sorted((a["name"], b["name"]) for a, b in pairs), [("Mn 2p3/2 A", "Mn 2p1/2 A"), ("Mn 2p3/2 B", "Mn 2p1/2 B")])

    def test_single_a1_6_compact_name(self):   # Cu2p3/2 is the first line; Cu 2p 3/20 is not: the whole factor, 40 at.%
        self.assertAlmostEqual(self.cu(self.scans({"C 1s": 50, "Cu 2p": 50}, cu="Cu2p3/2 A")), 50, delta=0.5)
        self.assertAlmostEqual(self.cu(self.scans({"C 1s": 50, "Cu 2p": 50}, cu="Cu 2p 3/20 A")), 100 * 3.547 / (3.547 + 5.321), delta=0.5)

    def test_single_a2_1_user_whole_factor(self):   # Cu 2p 6.0 alone in the file: 2p3/2 alone takes 6.0 x 3.547/5.321 = 4.0; both lines 6.0
        want = 100 * (3.547 / 4.0) / (3.547 / 4.0 + 1)   # 46.99
        self.assertAlmostEqual(self.cu(self.scans({"C 1s": 50, "Cu 2p": 50}), {"Cu 2p": 6.0}), want, delta=0.5)
        self.assertAlmostEqual(self.cu(self.scans({"C 1s": 50, "Cu 2p": 50}, both=True), {"Cu 2p": 6.0}), want, delta=0.5)

    def test_single_a2_2_edge_verdict(self):   # the peak at the lower edge of the scan: no reportable Cu amount under any key
        a = self.ask(self.scans({"C 1s": 50, "Cu 2p": 50}, lo=932.9), self.FACTORS)
        cu = [r for r in a["totals"] if r["line"].startswith("Cu")]
        self.assertTrue(any(r["level"] == "no" for r in cu), cu)
        self.assertFalse(any(r["at"] is not None and r["level"] != "no" for r in cu), cu)

    def test_single_a2_6_two_lines(self):   # Cu 2p3/2 alone and Cu 3p (0.8): Cu 2p counts, 20 at.%, and they agree; twice as much Cu 3p is said
        f = {"Cu 3p": 0.8}
        a = self.ask(self.scans({"C 1s": 60, "F 1s": 20, "Cu 2p": 20, "Cu 3p": 20}), f)
        self.assertEqual(a["rows"]["Cu 3p"]["counted_from"], "Cu 2p")
        self.assertAlmostEqual(a["rows"]["Cu 2p"]["at"], 20, delta=0.5)
        self.assertIn("The two lines agree.", a["rows"]["Cu 3p"]["text"])
        a = self.ask(self.scans({"C 1s": 60, "F 1s": 20, "Cu 2p": 20, "Cu 3p": 20}, cu3p=2.0), f)
        self.assertIn("more than the uncertainties allow", a["rows"]["Cu 2p"]["text"])

    def test_single_a2_7_species_present(self):   # the Cu species are in the table from the fit areas at all
        rows = self.fit_table(self.scans({"C 1s": 50, "Cu 2p": 50}))
        self.assertTrue(rows.get("Cu 2p") and rows["Cu 2p"][0][1] is not None, rows)

    def test_single_a2_8_factor_reference(self):   # --ref "Cu 2p" on 2p3/2 alone + O 1s (50/50): kept, on its own factor; O 1s 0.780
        files, keep = [self.path("s.xlsx"), self.path("table.xlsx")], []
        write_xlsx(files[0], self.scans({"O 1s": 50, "Cu 2p": 50}))
        write_summary(files[1], {"s": {"lines": [("O 1s", 531.0, 50.0, ""), ("Cu 2p", 933.0, 50.0, "")]}})
        x.run(files, keep)
        est = x.estimate_rsf([k for k in keep if k[3]], "Cu 2p")
        self.assertIn("O 1s", est)
        self.assertAlmostEqual(est["O 1s"][0][1], 0.780, delta=0.008)

    def test_single_pre_user_single_factor(self):   # "Cu 2p3/2,4.0" is the first line's own factor, not the whole Cu 2p one
        with open(self.path("f.csv"), "w") as f:
            f.write("Cu 2p3/2,4.0\n")
        self.assertNotEqual(x.load_rsf(self.path("f.csv")).get("Cu 2p"), 4.0)
        self.assertAlmostEqual(self.cu(self.scans({"C 1s": 50, "Cu 2p": 50}, both=True), {"Cu 2p3/2": 4.0}), 50, delta=0.5)
        self.assertAlmostEqual(self.cu(self.scans({"C 1s": 50, "Cu 2p": 50}), {"Cu 2p3/2": 4.0}), 100 * (3.547 / 4.0) / (3.547 / 4.0 + 1), delta=0.5)

    # review of the fix (codex, 9 faults); faults 1, 4, 5 are of the Fit page (C++ only: librexps-fittest single sf-N)
    def test_sf_2_first_factor_only(self):   # 'I 3d5/2,4.0' without a whole I 3d entry counts I 3d5/2 measured alone: I 50 at.%
        r = {"C 1s": spectrum(278.8, 290.8, {"C 1s A": (284.8, 1.5, 50 * 0.278 * self.H)}, seed=0, scale=4),
             "I 3d": spectrum(612, 625, {"I 3d5/2 A": (619.0, 1.5, 50 * 4.0 * self.H)}, seed=1, scale=4)}
        self.assertAlmostEqual(self.ask(r, {"C 1s": 0.278, "I 3d5/2": 4.0})["rows"]["I 3d"]["at"], 50, delta=0.5)

    SAME_035 = {   # samples that are not a first line measured alone: {line: (at.%, level, corrected range)} of the Python engine of 0.3.5
        "ni-half": {"Mn 2p": (20.989, "no", (8.719, 16.04)), "C 1s": (74.411, "change", (71.084, 77.282)), "Ni 2p": (4.600, "change", (12.876, 13.998))},
        "cu-unnamed": {"Al 2p": (24.753, "no", (0.0, 0.0)), "C 1s": (56.437, "change", (75.002, 75.002)), "Cu 2p": (18.810, "change", (24.998, 24.998))},
        "fe": {"C 1s": (44.373, "ok", None), "Fe 2p": (11.255, "ok", None), "O 1s": (44.373, "ok", None)}}

    def same_035(self):
        h, c = self.H, lambda k: spectrum(278.8, 290.8, {"C 1s A": (284.8, 1.5, 40 * 0.278 * self.H)}, seed=k, scale=4)
        return {"ni-half": {"C 1s": c(0), "Ni 2p": spectrum(866, 880, {"Ni 2p1/2 A": (872.0, 1.5, 10 * h)}, seed=1, scale=4),
                            "Mn 2p": spectrum(634, 662, {"Mn 2p 3/2 A": (641.0, 1.5, 20 * h), "Mn 2p 1/2 A": (652.8, 1.5, 10 * h)}, seed=2, scale=4)},
                "cu-unnamed": {"C 1s": c(0), "Cu 2p": spectrum(925, 945, {"Cu 2p A": (933.0, 1.5, 20 * 3.547 * h)}, seed=1, scale=4),
                               "Al 2p": spectrum(66, 82, {"Al 2p A": (74.0, 1.5, 3 * h)}, seed=2, scale=4)},
                "fe": {"C 1s": c(0), "O 1s": spectrum(524, 538, {"O 1s A": (531.0, 1.5, 40 * 0.78 * h)}, seed=1, scale=4),
                       "Fe 2p": spectrum(700, 735, {"Fe 2p 3/2 A": (711.0, 1.5, 20 * h), "Fe 2p 1/2 A": (724.6, 1.5, 10 * h)}, seed=2, scale=4)}}

    def test_sf_3_as_035(self):   # Ni 2p1/2 alone under Mn 2p, an unnamed single Cu peak over Cu 3p in Al 2p, Fe 2p: as in 0.3.5
        for name, r in self.same_035().items():
            a = self.ask(r, self.FACTORS, name=f"{name}.xlsx")
            ends = a["corrected"] or {}
            for l, (at, level, rng) in self.SAME_035[name].items():
                self.assertAlmostEqual(a["rows"][l]["at"], at, delta=0.01, msg=(name, l))
                self.assertEqual(a["rows"][l]["level"], level, (name, l))
                if rng:
                    self.assertAlmostEqual(ends[l][0], rng[0], delta=0.01, msg=(name, l))
                    self.assertAlmostEqual(ends[l][1], rng[1], delta=0.01, msg=(name, l))

    def test_sf_6_spacing(self):   # spaces inside the name change nothing: Cu 50 at.%
        for n in ("Cu 2p  3/2 A", "Cu  2p 3/2 A"):
            self.assertAlmostEqual(self.cu(self.scans({"C 1s": 50, "Cu 2p": 50}, cu=n)), 50, delta=0.5, msg=n)
            self.assertEqual(x.orbital(n, "Cu 2p"), "Cu 2p")

    def test_sf_7_combined_name(self):   # both lines in one name are the whole doublet: whole factor on an area of 5.321 x 10000, Cu 50 at.%
        for n in ("Cu 2p 3/2 + 1/2 A", "Cu 2p3/2+2p1/2 A", "Cu 2p 3/2&1/2 A"):
            self.assertFalse(x.named_first(n, "Cu 2p"), n)
            r = {"C 1s": spectrum(278.8, 290.8, {"C 1s A": (284.8, 1.5, 50 * 0.278 * self.H)}, seed=0, scale=4),
                 "Cu 2p": spectrum(927, 939, {n: (933.0, 1.5, 50 * 5.321 * self.H)}, seed=1, scale=4)}
            self.assertAlmostEqual(self.cu(r), 50, delta=0.5, msg=n)

    def test_sf_8_quoted_csv(self):   # quoted rows read as without quotes, in both engines
        with open(self.path("q.csv"), "w") as f:
            f.write('"Cu 2p3/2",4.0\n"C 1s","0.278"\n')
        self.assertEqual(x.load_rsf(self.path("q.csv")), {"Cu 2p3/2": 4.0, "C 1s": 0.278})
        if CLI:   # the C++ reader: the file's 4.0 for 2p3/2 alone, Cu 46.99 at.%
            write_xlsx(self.path("s.xlsx"), self.scans({"C 1s": 50, "Cu 2p": 50}))
            out = json.loads(subprocess.run([CLI, "--rsf", self.path("q.csv"), "--json", self.path("s.xlsx")], capture_output=True, encoding="utf-8").stdout)
            cu = next(r for r in out[0]["totals"] if r["line"] == "Cu 2p")
            self.assertAlmostEqual(cu["at"], 100 * (3.547 / 4.0) / (3.547 / 4.0 + 1), delta=0.5)

    def test_sf_9_reference_heading(self):   # --ref "Cu 2p" on 2p3/2 alone: the heading says the factor taken, Cu 2p3/2 = 3.547
        files = [self.path("s.xlsx"), self.path("table.xlsx")]
        write_xlsx(files[0], self.scans({"O 1s": 50, "Cu 2p": 50}))
        write_summary(files[1], {"s": {"lines": [("O 1s", 531.0, 50.0, ""), ("Cu 2p", 933.0, 50.0, "")]}})
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            x.main(["--rsf-from", *files, "--ref", "Cu 2p"])
        self.assertIn("(reference Cu 2p3/2 = 3.547)", out.getvalue())
        if CLI:
            said = subprocess.run([CLI, "--rsf-from", *files, "--ref", "Cu 2p"], capture_output=True, encoding="utf-8").stdout
            self.assertIn("(reference Cu 2p3/2 = 3.547)", said)

    # second review (agy 5 + codex 8 faults); agy 1, 3, 5 and codex 4, 5 are of the Fit page and the window (C++ only: single-r2-N)
    def one(self, line, name, centre, lo, hi, area, seed=1):
        return spectrum(lo, hi, {name: (centre, 1.5, area * self.H)}, seed=seed, scale=4)

    def carbon(self, at=50, seed=0):
        return self.one("C 1s", "C 1s A", 284.8, 278.8, 290.8, at * 0.278, seed)

    def rsf_file(self, text):
        with open(self.path("r2.csv"), "w", newline="") as f:
            f.write(text)
        return x.load_rsf(self.path("r2.csv"))

    def cli_factors(self, text):
        """the C++ reader of the same file: the factors the window would have (--rsf, then the factor list of --json is not there:
        the at.% of a Cu 2p3/2-alone sample tells the Cu factor)"""
        with open(self.path("r2.csv"), "w", newline="") as f:
            f.write(text)
        write_xlsx(self.path("r2.xlsx"), self.scans({"C 1s": 50, "Cu 2p": 50}))
        out = json.loads(subprocess.run([CLI, "--rsf", self.path("r2.csv"), "--json", self.path("r2.xlsx")], capture_output=True, encoding="utf-8").stdout)
        return next(r for r in out[0]["totals"] if r["line"] == "Cu 2p")["at"]

    def test_r2_codex1_ni_other_line(self):   # Ni 2p1/2 alone, Ni 3s counted (the table): the Ni LMM correction of Mn 2p does not need Ni 2p
        r = {"C 1s": self.carbon(40), "Ni 2p": self.one("Ni 2p", "Ni 2p1/2 A", 872.0, 866, 880, 10, 1),
             "Ni 3s": self.one("Ni 3s", "Ni 3s A", 111.0, 104, 118, 10, 2),
             "Mn 2p": spectrum(634, 662, {"Mn 2p 3/2 A": (641.0, 1.5, 20 * self.H), "Mn 2p 1/2 A": (652.8, 1.5, 10 * self.H)}, seed=3, scale=4)}
        self.CENTRE.update({"Ni 3s": 111.0, "Mn 2p": 641.0})
        a = self.ask(r, {"C 1s": 0.278, "Ni 3s": 1.0}, table={"C 1s": 60, "Mn 2p": 20, "Ni 3s": 20})
        self.assertEqual(a["rows"]["Ni 2p"].get("counted_from"), "Ni 3s")
        self.assertNotIn("Ni 2p", a["corrected"] or {})   # no Ni 2p amount made up

    def test_r2_codex2_counted_once(self):   # I 3d5/2 (4, its own factor only) and I 4d (1): iodine once, I and C 50 at.% each
        self.CENTRE.update({"I 3d": 619.0, "I 4d": 50.0})
        r = {"C 1s": self.carbon(), "I 3d": self.one("I 3d", "I 3d5/2 A", 619.0, 612, 625, 50 * 4.0),
             "I 4d": self.one("I 4d", "I 4d A", 50.0, 43, 57, 50 * 1.0, 2)}
        a = self.ask(r, {"C 1s": 0.278, "I 3d5/2": 4.0, "I 4d": 1.0})
        self.assertAlmostEqual(a["rows"]["C 1s"]["at"], 50, delta=0.5)
        self.assertIn(a["rows"]["I 4d"].get("counted_from", a["rows"]["I 3d"].get("counted_from")), ("I 3d", "I 4d"))

    def test_r2_codex3_chemical_label(self):   # a chemical label after the first line keeps it the first line: Cu 50 at.%
        for n in ("Cu 2p 3/2 Cu2+", "Cu 2p3/2 Cu(II) sat", "Cu 2p 3/2 C-C/C-O"):
            self.assertTrue(x.named_first(n, "Cu 2p"), n)
            self.assertAlmostEqual(self.cu(self.scans({"C 1s": 50, "Cu 2p": 50}, cu=n)), 50, delta=0.5, msg=n)
        self.assertTrue(x.named_first("Fe 2p3/2 Fe3+ sat", "Fe 2p"))
        for n in ("Cu 2p 3/2 + 1/2", "Cu 2p3/2+1/2", "Cu 2p 3/2 & 1/2", "Cu 2p3/2/2p1/2"):
            self.assertEqual(x.line_part(n), ("Cu 2p", x.BOTH), n)

    def test_r2_agy2_combined_row(self):   # a factor file's 'Cu 2p 3/2 + 1/2' is the whole line; 'C 1s C-C/C-O' is C 1s
        got = self.rsf_file("Cu 2p 3/2 + 1/2,6.0\nC 1s C-C/C-O,0.278\nCu 2p3/2 & 1/2,6.0\n")
        self.assertEqual(got, {"Cu 2p": 6.0, "C 1s": 0.278})
        want = 100 * (3.547 / 4.0) / (3.547 / 4.0 + 1)   # 2p3/2 alone: 6.0 x 3.547/5.321 = 4.0
        self.assertAlmostEqual(self.cu(self.scans({"C 1s": 50, "Cu 2p": 50}), got), want, delta=0.5)
        if CLI:
            self.assertAlmostEqual(self.cli_factors("Cu 2p 3/2 + 1/2,6.0\nC 1s C-C/C-O,0.278\n"), want, delta=0.5)

    def test_r2_codex6_outside_table(self):   # Au 4f7/2 and Ag 3d5/2 (no splitting known) are kept; Au 4f7/2 named so and alone counts with it
        self.assertEqual(self.rsf_file("Au 4f7/2,4\nAg 3d5/2,3\n"), {"Au 4f7/2": 4.0, "Ag 3d5/2": 3.0})
        self.CENTRE.update({"Au 4f": 84.0})
        alone = {"C 1s": self.carbon(), "Au 4f": self.one("Au 4f", "Au 4f7/2 A", 84.0, 80, 88, 50 * 4.0)}
        a = self.ask(alone, {"C 1s": 0.278, "Au 4f7/2": 4.0})
        self.assertAlmostEqual(a["rows"]["Au 4f"]["at"], 50, delta=0.5)
        both = {"C 1s": self.carbon(), "Au 4f": spectrum(78, 92, {"Au 4f7/2 A": (84.0, 1.5, 50 * 4.0 * self.H), "Au 4f5/2 A": (87.7, 1.5, 50 * 3.0 * self.H)}, seed=1, scale=4)}
        self.assertIsNone(self.ask(both, {"C 1s": 0.278, "Au 4f7/2": 4.0})["rows"]["Au 4f"]["at"])   # a partner named: not measured alone, no factor

    def test_r2_codex7_fraction_spaces(self):   # 'Cu 2p 3 / 2' is 'Cu 2p3/2': it never replaces the whole Cu 2p factor
        self.assertEqual(self.rsf_file("Cu 2p 3 / 2,4\n"), {"Cu 2p3/2": 4.0})
        self.assertEqual(x.line_name("Cu 2p 3 / 2"), "Cu 2p 3/2")
        self.assertAlmostEqual(self.cu(self.scans({"C 1s": 50, "Cu 2p": 50}, cu="Cu 2p 3 / 2 A")), 50, delta=0.5)
        if CLI:
            self.assertAlmostEqual(self.cli_factors("Cu 2p 3 / 2,4\n"), 100 * (3.547 / 4.0) / (3.547 / 4.0 + 1), delta=0.5)

    def test_r2_codex8_csv_rules(self):   # quotes only at the start of a field, quoted fields over lines: as Python's csv module, in both engines
        multi = '"Cu 2p3/2",4,"note\nCu 2p,8\nend"\n'
        self.assertEqual(self.rsf_file(multi), {"Cu 2p3/2": 4.0})
        space = ' "Cu 2p3/2", 4.0\nC 1s,0.278\n'   # agy 4: a space before the quote: the quote is a character, no line
        self.assertEqual(self.rsf_file(space), {"C 1s": 0.278})
        if CLI:
            self.assertAlmostEqual(self.cli_factors(multi), 100 * (3.547 / 4.0) / (3.547 / 4.0 + 1), delta=0.5)
            self.assertAlmostEqual(self.cli_factors(space), 50, delta=0.5)

    # third review (codex 9 + agy 3 faults); codex 6, 7 are of the Fit page (C++ only: single-r3-N)
    def test_r3_parser_table(self):   # the one reading of names, the same table as the C++ test single-r3-parser-table (tests/line_names.json)
        with open(os.path.join(os.path.dirname(__file__), "line_names.json"), encoding="utf-8") as f:
            t = json.load(f)
        for name, line, part, orb in t["names"]:
            self.assertEqual(x.line_part(name), (line, part), repr(name))
            self.assertEqual(x.orbital(name, "C 1s"), orb, repr(name))
        for region, line in t["regions"]:
            self.assertEqual(x.region_line(region), line, region)

    def test_r3_codex1_share_outside_table(self):   # F 2p3/2 with only its own factor, Ni 2p3/2 alone: no KeyError, the statistical share
        self.assertAlmostEqual(x.completion("F 2p", {"F 2p3/2": 1.0}), 1.5)
        self.assertAlmostEqual(x.first_share("Au 4f"), 4 / 7)
        self.assertAlmostEqual(x.first_share("Ag 3d"), 3 / 5)
        self.CENTRE.update({"F 2p": 8.0, "Ni 2p": 855.0})
        r = {"C 1s": self.carbon(40), "F 2p": self.one("F 2p", "F 2p3/2 A", 8.0, 2, 14, 20 * 1.0),
             "Ni 2p": self.one("Ni 2p", "Ni 2p3/2 A", 855.0, 849, 861, 40 * 2.696, 2)}
        a = self.ask(r, {"C 1s": 0.278, "F 2p3/2": 1.0})
        for l in ("C 1s", "F 2p", "Ni 2p"):
            self.assertTrue(a["rows"][l]["at"] is None or math.isfinite(a["rows"][l]["at"]), l)
        for l, (lo, hi) in (a["corrected"] or {}).items():
            self.assertTrue(math.isfinite(lo) and math.isfinite(hi), l)

    def test_r3_codex2_combined_rows(self):   # 'Cu 2p3/2 + Cu 2p1/2' and the like are the whole line, in a factor file and in a name
        rows = "Cu 2p3/2 + Cu 2p1/2,6\n\"Cu 2p 3/2, Cu 2p 1/2\",6\nCu 2p 3/2-1/2,6\nCu 2p 3/2 and 1/2,6\n"
        self.assertEqual(self.rsf_file(rows), {"Cu 2p": 6.0})
        r = {"C 1s": self.carbon(), "Cu 2p": self.one("Cu 2p", "Cu 2p3/2 + Cu 2p1/2 A", 933.0, 927, 939, 50 * 5.321)}
        self.assertAlmostEqual(self.cu(r), 50, delta=0.5)

    def test_r3_codex3_fraction_spelling(self):   # 'K 2p3 / 2 A' (and 'K<tab>2p 3/2 A', codex 9) in a C 1s scan is potassium: K and C 50 at.% each
        self.CENTRE.update({"K 2p": 293.0})
        for n in ("K 2p3 / 2 A", "K\t2p 3/2 A"):
            r = {"C 1s": spectrum(278.8, 295, {"C 1s A": (284.8, 1.5, 50 * 0.278 * self.H), n: (293.0, 1.5, 50 * 0.977 * self.H)}, seed=0, scale=4)}
            a = self.ask(r, self.FACTORS)
            self.assertAlmostEqual(a["rows"]["C 1s"]["at"], 50, delta=0.5, msg=repr(n))
            self.assertAlmostEqual(a["rows"]["K 2p"]["at"], 50, delta=0.5, msg=repr(n))

    def test_r3_codex4_estimate_key(self):   # Au 4f7/2,4 in use, Au 4f7/2 alone (area 4 x F's at equal at.%): the estimate is 'Au 4f7/2' 4
        files, keep = [self.path("s.xlsx"), self.path("table.xlsx")], []
        write_xlsx(files[0], {"F 1s": self.one("F 1s", "F 1s A", 685.0, 679, 691, 50 * 1.0),
                              "Au 4f": self.one("Au 4f", "Au 4f7/2 A", 84.0, 80, 88, 50 * 4.0, 2)})
        write_summary(files[1], {"s": {"lines": [("F 1s", 685.0, 50.0, ""), ("Au 4f", 84.0, 50.0, "")]}})
        old = dict(x.RSF)
        try:
            x.RSF["Au 4f7/2"] = 4.0
            x.run(files, keep)
            est = x.estimate_rsf([k for k in keep if k[3]], "F 1s")
        finally:
            x.RSF.clear()
            x.RSF.update(old)
        self.assertNotIn("Au 4f", est)
        self.assertAlmostEqual(est["Au 4f7/2"][0][1], 4.0, delta=0.05)

    def test_r3_codex5_region_name(self):   # the Ni LMM correction of Mn 2p is the same whether the scan is named 'Mn 2p' or 'Mn 2p 3/2'
        got = []
        for k, name in enumerate(("Mn 2p", "Mn 2p 3/2")):
            r = {"C 1s": self.carbon(40), "Ni 2p": self.one("Ni 2p", "Ni 2p3/2 A", 855.0, 849, 861, 26.96, 1),
                 name: self.one("Mn 2p", "Mn 2p3/2 A", 641.0, 635, 647, 17.73, 2)}
            files = []
            for n, (be, spec, bg, comps) in r.items():   # text exports: the region's name may hold a slash
                files.append(self.path(f"m{k}_{len(files)}.txt"))
                write_text(files[-1], n, be, spec, bg, comps)
            out = next(o for _, o in x.run(files) if getattr(o, "assessment", None))
            a = checked(out.assessment)
            if CLI:
                _same([out.assessment], json.loads(subprocess.run([CLI, "--json", *files], capture_output=True, encoding="utf-8").stdout))
            got.append({l: tuple(round(v, 6) for v in e) for l, e in (a["corrected"] or {}).items()})
        self.assertTrue(got[0], "a correction with the scan named Mn 2p")
        self.assertEqual(got[0], got[1])

    def test_r3_codex8_s_fraction(self):   # 'C 1s1/2,0.5' is C 1s's factor again (as in 0.3.5)
        self.assertEqual(self.rsf_file("C 1s1/2,0.5\nO 1s,0.780\n"), {"C 1s": 0.5, "O 1s": 0.78})

    def test_r3_agy3_elements_only(self):   # rows of no element ('A 2p', 'M 2p') are no factors; a file of only such rows has none
        self.assertEqual(self.rsf_file("A 2p,1.0\nC 1s,0.278\n"), {"C 1s": 0.278})
        self.assertEqual(self.rsf_file("M 2p,1.0\n"), {})
        self.assertNotIn("A 2p", x.sample_factors([], {}, {"A 2p": 1.0, "C 1s": 0.278}))

    # fourth review (codex 6 + agy 2); codex 3, 4 and agy 2 are of the Fit page (C++ only: librexps-fittest single r4-N)
    def test_r4_codex1_s_region(self):   # a scan named 'C 1s1/2' or 'C 1s 1/2' is C 1s (as 0.3.5): components 'A', C 0.278, O 0.780: 50 at.% each
        for n in ("C 1s1/2", "C 1s 1/2"):
            self.assertEqual((x.region_line(n), x.orbital("A", n)), ("C 1s", "C 1s"), n)
            r = {n: self.one("C 1s", "A", 284.8, 278.8, 290.8, 50 * 0.278), "O 1s": self.one("O 1s", "A", 531.0, 525, 537, 50 * 0.780, 2)}
            files, old = [], dict(x.RSF)
            for k, (name, (be, spec, bg, comps)) in enumerate(r.items()):   # text exports: a sheet name cannot hold a slash
                files.append(self.path(f"s{len(n)}_{k}.txt"))
                write_text(files[-1], name, be, spec, bg, comps)
            try:
                x.RSF.update({"C 1s": 0.278, "O 1s": 0.780})
                out = next(o for _, o in x.run(files) if getattr(o, "assessment", None))
            finally:
                x.RSF.clear()
                x.RSF.update(old)
            rows = {t["line"]: t["at"] for t in out.assessment["totals"]}
            self.assertAlmostEqual(rows.get("C 1s"), 50, delta=0.5, msg=n)
            self.assertAlmostEqual(rows.get("O 1s"), 50, delta=0.5, msg=n)

    def test_r4_codex2_all_elements(self):   # whole-line factors of every element are kept (Nd 3d, U 4f, Xe 3d5/2), Z = 1 to 103
        self.assertEqual(self.rsf_file("Nd 3d,5\nU 4f,6\nC 1s,0.278\nXe 3d5/2,4\n"), {"Nd 3d": 5.0, "U 4f": 6.0, "C 1s": 0.278, "Xe 3d5/2": 4.0})
        f = x.sample_factors([], {}, {"Nd 3d": 5.0, "U 4f": 6.0, "C 1s": 0.278})
        self.assertTrue("Nd 3d" in f and "U 4f" in f)
        self.assertEqual(len(x.PERIODIC), 103)
        self.assertTrue({"H", "Xe", "U", "Lr"} <= x.PERIODIC)

    def test_r4_codex5_scan_order(self):   # fitted Ni 2p 1/2 (871-880 eV), Ni 2p 3/2 (849-861 eV), F 1s, Al X-rays: F KLL (830-870 eV) found in either order
        half, first = ("Ni 2p 1/2", self.one("Ni 2p", "Ni 2p1/2 A", 875.0, 871, 880, 13.48, 1)), ("Ni 2p 3/2", self.one("Ni 2p", "Ni 2p3/2 A", 855.0, 849, 861, 26.96, 2))
        got = []
        for k, scans in enumerate(((half, first), (first, half))):
            r = {"C 1s": self.carbon(40), **dict(scans), "F 1s": self.one("F 1s", "F 1s A", 685.0, 679, 691, 10.0, 3)}
            files = []
            for n, (be, spec, bg, comps) in r.items():   # text exports: the region's name may hold a slash
                files.append(self.path(f"o{k}_{len(files)}.txt"))
                write_text(files[-1], n, be, spec, bg, comps)
            out = next(o for _, o in x.run(files) if getattr(o, "assessment", None))
            if CLI:
                _same([out.assessment], json.loads(subprocess.run([CLI, "--json", *files], capture_output=True, encoding="utf-8").stdout))
            got.append(sorted(f"{m['place']}:{m['line']}:{m['share']}" for m in out.assessment["marks"] if m["other"] == "F KLL"))
        self.assertTrue(got[0], "F KLL in Ni 2p found with the 1/2 scan first")
        self.assertEqual(got[0], got[1])

    def test_r5_two_scans_one_band(self):   # two Ni 2p scans reach the F KLL band, only the 1/2 scan has F KLL fitted: the 3/2 scan is still doubted, any order or spelling
        got = []
        for k in range(4):
            hn = "Ni 2p 1/2" if k < 2 else "Ni 2p1/2"
            half = (hn, spectrum(862, 884, {"Ni 2p1/2 A": (875.0, 1.5, 13.48 * self.H), "F KLL": (866.0, 1.5, 2.0 * self.H)}, seed=1, scale=4))
            first = ("Ni 2p 3/2", self.one("Ni 2p", "Ni 2p3/2 A", 855.0, 845, 861, 26.96, 2))
            scans = (first, half) if k % 2 else (half, first)
            r = {"C 1s": self.carbon(40), **dict(scans), "F 1s": self.one("F 1s", "F 1s A", 685.0, 679, 691, 10.0, 3)}
            files = []
            for n, (be_, spec_, bg_, comps_) in r.items():
                files.append(self.path(f"r5_{k}_{len(files)}.txt"))
                write_text(files[-1], n, be_, spec_, bg_, comps_)
            out = next(o for _, o in x.run(files) if getattr(o, "assessment", None))
            if CLI:
                _same([out.assessment], json.loads(subprocess.run([CLI, "--json", *files], capture_output=True, encoding="utf-8").stdout))
            got.append(sorted(f"{m['line']}:{m['share']}" for m in out.assessment["marks"] if m["other"] == "F KLL"))
        self.assertTrue(got[0], "F KLL doubted in the 3/2 scan")
        for g in got[1:]:
            self.assertEqual(g, got[0])

    def test_r4_codex6_ascii_digits(self):   # full-width digits are no fraction: 'K 2p３/２' in a C 1s scan is counted as C 1s, as in C++
        n = "K 2p\uff13/\uff12"
        self.assertEqual((x.line_part(n), x.orbital(n, "C 1s")), ((None, None), "C 1s"))
        r = {"C 1s": spectrum(278.8, 295, {"C 1s A": (284.8, 1.5, 50 * 0.278 * self.H), n: (293.0, 1.5, 50 * 0.977 * self.H)}, seed=0, scale=4)}
        a = self.ask(r, self.FACTORS)
        self.assertNotIn("K 2p", a["rows"])


class Answers(Base):
    """the two answers, what to do, and the marks at their place (librexps_assess.py, src/core/assess.cpp)"""
    # C 1s, O 1s, F 1s for the survey: heights that go with the regions below
    COMMON = [(284.8, 2.5, 3000), (531.0, 2.5, 5000), (685.0, 2.5, 6000)]
    FE = [(711.0, 4.0, 900), (724.1, 4.5, 400)]

    def ask(self, regions, sv=None, name="s.xlsx"):
        write_xlsx(self.path(name), regions)
        if sv:
            add_survey(self.path(name), *sv)
        a = checked(x.run([self.path(name)])[0][1].assessment)
        for w in ("amounts", "species"):   # every answer that is not clean says what to do for it, a clean one nothing
            self.assertEqual(bool(a[w]["todo"]), a[w]["level"] != "ok", a[w])
        self.assertNotIn("neutraliser", a["amounts"]["todo"])
        return a

    def path(self, name):
        return os.path.join(self.d, name)

    def marks(self, a, place, line=None):
        return [m for m in a["marks"] if m["place"] == place and line in (None, m["line"])]

    def row(self, a, line):
        return next(r for r in a["totals"] if r["line"] == line)

    def clean(self):
        return {"C 1s": spectrum(278, 292, {"C 1s A": (284.8, 1.4, 3000)}), "O 1s": spectrum(525, 538, {"O 1s A": (531.0, 1.6, 5000)}),
                "F 1s": spectrum(679, 692, {"F 1s A": (685.0, 1.8, 6000)})}

    def ladder(self, el, c0, rungs=3, h=3000):
        return spectrum(c0 - 6, c0 + 11, {f"{el} {'ABC'[k]}": (c0 + k * 1.7, 1.2, h / (k + 1)) for k in range(rungs)})

    def laddered(self):
        return {"C 1s": self.ladder("C 1s", 284.8), "O 1s": self.ladder("O 1s", 531.0, h=5000), "F 1s": self.ladder("F 1s", 685.0, h=6000),
                "Li 1s": self.ladder("Li 1s", 54.6, h=400)}

    def test_clean_with_survey(self):
        a = self.ask(self.clean(), survey(self.COMMON, ["C 1s", "O 1s", "F 1s"]))
        self.assertEqual((a["amounts"]["level"], a["species"]["level"], a["amounts"]["todo"], a["species"]["todo"], a["marks"]), ("ok", "ok", "", "", []))
        self.assertIn("3 lines and the survey", a["checked"])
        self.assertTrue(all(r["text"] == "No problem found." for r in a["totals"]))

    def test_clean_without_survey_says_so(self):
        a = self.ask(self.clean())
        self.assertEqual(a["amounts"]["level"], "ok")
        self.assertIn("No survey", a["amounts"]["text"])
        self.assertIn("Not checked: other elements (no survey)", a["checked"])
        b = self.ask({**self.clean(), "Li 1s": spectrum(48, 62, {"Li 1s A": (55.0, 1.5, 300)})}, name="li.xlsx")
        self.assertEqual(b["amounts"], {"level": "check", "text": "No survey: Fe may lie under Li 1s.", "todo": "Measure a survey too."})

    def test_a_possible_ladder_marks_nothing(self):
        """equal distances in ordinary chemistry: one sentence in the details, no mark, no word in the answers"""
        reg = {k: self.ladder(k, c, rungs=2, h=h) for k, c, h in (("C 1s", 284.8, 3000), ("O 1s", 531.0, 5000), ("F 1s", 685.0, 6000))}
        a = self.ask(reg, survey(self.COMMON, ["C 1s", "O 1s", "F 1s"]))
        self.assertEqual((a["species"], a["marks"]), ({"level": "ok", "text": "No problem found.", "todo": ""}, []))
        self.assertEqual(a["notes"], ["Some peaks in C 1s, F 1s and O 1s lie about 1.7 eV apart. Ordinary chemistry or uneven charging."])
        self.assertEqual(self.ask(self.laddered(), survey(self.COMMON, ["C 1s"]))["notes"], [])   # detected: marks, no note

    def test_ladder_with_fe_in_the_survey(self):
        a = self.ask(self.laddered(), survey(self.COMMON + self.FE + [(55.5, 3.0, 400)], ["C 1s", "Fe traces + Cu LMM"], steps=[(709, 300)]))
        self.assertEqual((a["amounts"]["level"], a["species"]["level"]), ("no", "no"))
        self.assertIn("Fe is probably present and overlaps Li 1s", a["amounts"]["text"])
        self.assertEqual(a["species"]["text"], "Sample probably charged unevenly. Some peaks may be copies of others.")
        self.assertEqual((a["amounts"]["todo"], a["species"]["todo"]), ("Add an Fe 2p scan.", "Measure with the charge neutraliser on."))
        band, = self.marks(a, "band")
        self.assertEqual((band["line"], band["from"], band["to"], band["element"]), ("Li 1s", 53, 56, "Fe"))
        self.assertIn("Fe 3p is 10–16 % as strong as Fe 2p", band["details"])
        self.assertTrue(band["text"].startswith("Fe 3p falls here: "))
        self.assertEqual((band["other"], band["basis"].split(".")[0]), ("Fe 3p", "Estimated from Fe 2p in the survey"))
        self.assertIn(band["share"], band["text"])
        self.assertEqual(band["todo"], "Measure Fe 2p, then fit Fe 3p in Li 1s with its area fixed from Fe 2p. The Li value also depends on the assumed shape of Fe 3p.")
        self.assertNotRegex(xa.report_text(a) + str(a), r"(?i)\b(iron|lithium|fluorine|nickel|cobalt|manganese)\b")   # symbols, not names
        b = next(m for m in self.marks(a, "component", "Li 1s") if m["component"] == "Li 1s B")
        self.assertEqual((b["text"], b["partner"], b["distance"]), ("May be A, shifted 1.7 eV by charging.", "Li 1s A", 1.7))
        self.assertIn("Rungs about 1.7 eV", b["details"])
        self.assertTrue(self.row(a, "Li 1s")["text"].startswith("Do not use: "))
        self.assertTrue(self.row(a, "Fe 2p")["text"].startswith("Not measured: seen in the survey"))
        self.assertEqual(self.row(a, "C 1s")["text"], "Will change when Li and Fe are known.")
        for r in a["totals"]:   # the amounts never mention charging
            self.assertNotIn("harging", r["text"])
        t = xa.table_text(a).splitlines()
        self.assertIn("Do not report", t[0])
        self.assertIn("DO NOT USE: ", t[2])
        self.assertTrue(all(l.split("\t")[-1] for l in t[2:]))

    def test_survey_estimate_does_not_depend_on_the_factors_in_use(self):
        """a rough amount from the survey does not follow a changed factor of another line"""
        reg = {**self.clean(), "P 2p": spectrum(127, 142, {"P 2p 3/2 A": (133.4, 1.1, 2000), "P 2p 1/2 A": (134.24, 1.1, 1000)})}
        sv = survey(self.COMMON + [(133.6, 2.5, 3000), (347.5, 2.5, 2500), (351.0, 2.5, 1250)])
        a = self.ask(reg, sv)
        old = dict(x.RSF)
        try:
            x.RSF.update({"P 2p": 0.2})
            b = self.ask(reg, sv, name="b.xlsx")
        finally:
            x.RSF.clear()
            x.RSF.update(old)
        self.assertRegex(self.row(a, "Ca 2p")["text"], "roughly")
        self.assertEqual(self.row(a, "Ca 2p")["text"], self.row(b, "Ca 2p")["text"])
        self.assertNotEqual(self.row(a, "P 2p")["at"], self.row(b, "P 2p")["at"])

    def test_share_from_a_measured_line(self):
        # Fe 3p is 0.10 to 0.16 of Fe 2p: Li 1s 300 x 1.5 against Fe 2p (900 + 450) x 3 gives 0.92 to 1.4; a tenth of the Fe 0.09 to 0.14
        reg = lambda k: {"Li 1s": spectrum(48, 62, {"Li 1s A": (55.5, 1.5, 300)}),
                         "Fe 2p": spectrum(700, 735, {"Fe 2p 3/2": (711.0, 3, 900 * k), "Fe 2p 1/2": (724.1, 3, 450 * k)})}
        self.assertIn("most or all of the Li 1s signal may be Fe", self.ask(reg(1))["amounts"]["text"])
        a = self.ask(reg(0.1), name="b.xlsx")
        self.assertEqual(a["amounts"]["level"], "check")
        self.assertIn("up to about 20 %", self.row(a, "Li 1s")["text"])

    def test_loss_hump_is_not_fe(self):
        a = self.ask({**self.clean(), "Li 1s": spectrum(48, 62, {"Li 1s A": (55.5, 1.5, 300)})},
                     survey(self.COMMON + [(710, 16, 900), (55.5, 3.0, 400)], ["F 1s"]))
        self.assertEqual((a["amounts"]["level"], self.marks(a, "survey"), self.marks(a, "band")), ("ok", [], []))

    def test_unmeasured_element(self):
        a = self.ask(self.clean(), survey(self.COMMON + [(347.5, 2.5, 2500), (351.0, 2.5, 1250)]))
        self.assertIn("Ca was not measured but is seen in the survey", a["amounts"]["text"])
        self.assertEqual((a["amounts"]["todo"], a["species"]["todo"]), ("Add a Ca 2p scan.", ""))
        self.assertEqual(self.row(a, "C 1s")["text"], "Will change when Ca is known.")

    def test_corrected_composition(self):
        """Fe 3p taken out of Li 1s at both ends of its share: each end adds to 100, and share and at.% convert into each other"""
        a = self.ask({**self.clean(), "Li 1s": spectrum(48, 62, {"Li 1s A": (55.5, 1.5, 300)})}, survey(self.COMMON + self.FE + [(55.5, 3.0, 600)], ["Fe 2p"], steps=[(709, 300)]))
        q, = a["corrected_for"]
        r0 = 1.669 / 16.42
        self.assertEqual(q["line"], "Fe 3p")
        for k, r in enumerate((r0, r0 * (1431.6 / 775.6) ** 0.75)):
            end = corner(a, "Li 1s", k)
            self.assertAlmostEqual(sum(end.values()), 100, 6)
            self.assertAlmostEqual(q["times"][k], r * x.RSF["Fe 2p"] / x.RSF["Li 1s"], 6)
            li = self.row(a, "Li 1s")["at"]
            left = end["Li 1s"] / end["C 1s"] * self.row(a, "C 1s")["at"]          # Li on the scale of the total as fitted
            fe = end["Fe 2p"] / end["C 1s"] * self.row(a, "C 1s")["at"]
            self.assertAlmostEqual(1 - left / li, q["shares"][k], 6)               # at.% -> share
            self.assertAlmostEqual(fe * q["times"][k] / li, q["shares"][k], 6)     # the Fe atoms give that share
        lo, hi = (f"{v:.1f}" for v in a["corrected"]["Fe 2p"])
        share = "–".join(f"{100 * v:.0f}" for v in q["shares"])
        self.assertEqual(self.row(a, "Fe 2p")["text"], f"Not measured: seen in the survey, about {lo}–{hi} at.%. Enough to explain {share} % of the Li 1s signal.")
        self.assertIn(f"about {share} % of the Li 1s signal may be Fe", self.row(a, "Li 1s")["text"])   # the same share in both rows
        b = self.ask(self.clean(), survey(self.COMMON), name="none.xlsx")
        self.assertEqual((b["corrected_for"], b["corrected"]), ([], {}))

    def al_cu(self, cu, tail=0.0, comp=0.0, extra=0.0):
        """Al 2p with Cu 3p beside it, not in the fit; Cu 2p areas in the ratio 0.10 to 0.20 to it"""
        true = {"Al 2p A": (74.4, 1.6, 2000), "Cu 3p A": (76.8, 3.0, tail or 1e-6), "X": (72.0, 1.2, extra or 1e-6)}
        fitted = {"Al 2p A": true["Al 2p A"], **({"Cu 3p A": (76.8, 3.0, comp)} if comp else {})}
        reg = {**self.clean(), "Al 2p": spectrum(66, 86, true, fitted)}
        if cu:
            reg["Cu 2p"] = spectrum(925, 965, {"Cu 2p 3/2 A": (932.7, 2.0, cu), "Cu 2p 1/2 A": (952.5, 2.0, cu / 2)})
        return reg

    def test_cu3p_beside_al2p(self):
        """signal missing where Cu 3p falls is said once, as the overlap; the corrected Al is in the details"""
        a = self.ask(self.al_cu(6000, tail=1000), survey(self.COMMON))
        band, = self.marks(a, "band")
        self.assertEqual((band["line"], band["other"], band["from"], band["to"], band["element"]), ("Al 2p", "Cu 3p", 75, 77, "Cu"))
        self.assertEqual(self.row(a, "Al 2p")["text"], f"Do not use: {band['share']} of the Al 2p signal may be Cu.")
        fix = "Fit Cu 3p in Al 2p with its area fixed from Cu 2p."
        self.assertEqual((band["todo"], a["amounts"]["todo"], a["species"]["todo"]), (fix, fix, fix))
        self.assertNotIn("not in the fit;", str(a))
        self.assertNotIn("Refit", str(a))
        self.assertEqual(self.marks(a, "line", "Al 2p"), [])
        self.assertEqual(list(a["explained"]), ["Al 2p"])
        q, = a["corrected_for"]
        al, whole = self.row(a, "Al 2p")["at"], 1 + 1000 * 3.0 / (2000 * 1.6)
        self.assertAlmostEqual(q["whole"], whole, delta=0.08)
        r0 = 2.478 / 25.39   # Cu 3p / Cu 2p
        share = [r * 6000 * 2.0 * 1.5 / (2000 * 1.6 * q["whole"]) for r in (r0, r0 * (1411.6 / 553.6) ** 0.75)]
        self.assertEqual([round(10 * v) for v in q["shares"]], [math.floor(10 * share[0]), math.ceil(10 * share[1])])
        for k in (0, 1):
            end = corner(a, "Al 2p", k)
            self.assertAlmostEqual(sum(end.values()), 100, 6)
            self.assertAlmostEqual(end["Al 2p"] / end["Cu 2p"] * self.row(a, "Cu 2p")["at"] / al, q["whole"] * (1 - q["shares"][k]), 6)
        lo, hi = sorted(a["corrected"]["Al 2p"])
        f = "{:.0f}" if hi >= 9.95 else "{:.1f}"
        said = f"Without Cu 3p, Al is about {f.format(lo)}–{f.format(hi)} at.% (all other signal counted as Al)."
        self.assertIn(said, band["basis"])
        self.assertIn(said, self.row(a, "Al 2p")["details"])

    def test_cu3p_does_not_hide_other_missing_signal(self):
        a = self.ask(self.al_cu(6000, tail=1000, extra=1500), survey(self.COMMON))   # a peak on the other side
        m, = self.marks(a, "line", "Al 2p")
        self.assertRegex(m["text"], r"^\d+ % of the signal is not in the fit, near 72\.\d eV\.$")
        self.assertRegex(a["species"]["todo"], r"^Refit Al 2p near 72\.\d eV\.$")
        self.assertTrue(self.marks(a, "band"))
        b = self.ask(self.al_cu(1500, tail=2000), survey(self.COMMON), name="b.xlsx")   # far more there than Cu can give
        self.assertEqual(self.row(b, "Al 2p")["level"], "no")
        self.assertRegex(self.marks(b, "line", "Al 2p")[0]["text"], r"^\d+ % of the signal is not in the fit, near 7[67]\.\d eV\.$")

    def test_cu3p_repeat_scan_and_half_a_doublet(self):
        reg = self.al_cu(6000, tail=1000)
        big = {"Al 2p A": (74.4, 1.6, 2000), "X": (76.8, 3.0, 9000)}   # a repeat with far more there than the measured Cu 2p can give
        a = self.ask({**reg, "Al 2p (2)": spectrum(66, 86, big, {"Al 2p A": big["Al 2p A"]})}, survey(self.COMMON))
        self.assertEqual(self.marks(a, "line", "Al 2p"), [])
        self.assertRegex(self.marks(a, "line", "Al 2p (2)")[0]["text"], "is not in the fit, near 7[67]")
        self.assertIn("explains only part", a["explained"]["Al 2p (2)"])
        half = spectrum(925, 945, {"Cu 2p 3/2 A": (932.7, 2.0, 6000)})   # 2p3/2 alone: two thirds of the line
        b = self.ask({**reg, "Cu 2p": half}, survey(self.COMMON), name="b.xlsx")
        self.assertEqual(self.marks(a, "band")[0]["share"], self.marks(b, "band")[0]["share"])
        self.assertIn("one peak of the doublet, completed to both", self.marks(b, "band")[0]["basis"])

    def test_cu3p_and_fe3p_together(self):   # the Al sentence is about Cu alone, the corrected composition about both
        fe = {"Li 1s": spectrum(48, 62, {"Li 1s A": (55.5, 1.5, 3000)}), "Fe 2p": spectrum(700, 735, {"Fe 2p 3/2": (711.0, 3, 2000), "Fe 2p 1/2": (724.1, 3, 1000)})}
        a = self.ask({**self.al_cu(6000, tail=1000), **fe}, survey(self.COMMON))
        self.assertEqual([q["line"] for q in a["corrected_for"]], ["Fe 3p", "Cu 3p"])
        for k in (0, 1):   # two independent overlaps: the ranges hold the compositions with both shares low and both high
            self.assertLessEqual(sum(v[0] for v in a["corrected"].values()), 100 + 1e-6)
            self.assertGreaterEqual(sum(v[1] for v in a["corrected"].values()), 100 - 1e-6)
        al, q = self.row(a, "Al 2p")["at"], a["corrected_for"][1]
        lo, hi = sorted(100 * v / (100 - al + v) for v in (al * q["whole"] * (1 - t) for t in q["shares"]))
        self.assertIn(f"Al is about {lo:.1f}–{hi:.1f} at.%" if hi < 9.95 else f"Al is about {lo:.0f}–{hi:.0f} at.%", self.marks(a, "band", "Al 2p")[0]["basis"])

    def test_cu3p_keeps_a_misfit_of_its_own(self):
        reg = self.al_cu(6000, tail=1000)
        be, spec, bg, comps = reg["Al 2p"]
        reg["Al 2p"] = be, [v - peak(e, 73.0, 1.0, 900) for e, v in zip(be, spec)], bg, comps   # the fit lies above the data on the other side
        a = self.ask(reg, survey(self.COMMON))
        self.assertEqual(self.marks(a, "line", "Al 2p")[0]["text"], "The fit does not follow the data.")

    def test_cu3p_in_the_fit(self):
        a = self.ask(self.al_cu(6000, tail=1000, comp=1000), survey(self.COMMON))
        self.assertEqual((self.marks(a, "band"), a["corrected"]), ([], {}))
        self.assertEqual((a["amounts"]["level"], a["species"]["level"]), ("ok", "ok"), a["amounts"])
        self.assertEqual(self.row(a, "Cu 3p")["text"], "Not in the percentages: Cu is counted from Cu 2p.")

    def test_al2p_without_cu(self):   # the same missing signal is Al that was not fitted, as before
        a = self.ask(self.al_cu(0, tail=1000), survey(self.COMMON))
        self.assertEqual(self.marks(a, "band"), [])
        self.assertRegex(self.row(a, "Al 2p")["text"], r"^Do not use: 4\d % of the signal is not in the fit. Too low if that is Al\.$")
        self.assertRegex(a["amounts"]["todo"], r"^Refit Al 2p near 7[67]\.\d eV\.$")

    def test_trace_cu_under_al2p(self):   # Cu 3p under 5 % of the signal: no warning
        a = self.ask(self.al_cu(230), survey(self.COMMON))
        self.assertEqual((self.marks(a, "band"), a["corrected"], a["amounts"]["level"]), ([], {}, "ok"), a["amounts"])
        b = self.ask(self.al_cu(230, tail=1000), survey(self.COMMON), name="b.xlsx")   # and it explains no missing signal
        self.assertRegex(self.row(b, "Al 2p")["text"], "Too low if that is Al")
        c = self.ask(self.al_cu(0), survey(self.COMMON + [(74.4, 2, 1500), (932.7, 3, 9000), (952.5, 3, 4500)]), name="c.xlsx")   # Cu 2p only in the survey
        band, = self.marks(c, "band")
        self.assertEqual(band["todo"], "Measure Cu 2p, then fit Cu 3p in Al 2p with its area fixed from Cu 2p.")
        self.assertIn(" of the Al 2p signal.", self.row(c, "Cu 2p")["text"])

    NI = {"Ni 2p 3/2 A": (854.9, 3.0, 3000), "Ni 2p 3/2 sat": (861.2, 4.5, 1200), "Ni 2p 1/2 A": (872.5, 3.0, 1500), "Ni 2p 1/2 sat": (878.5, 5.0, 600)}
    LMM = {"Ni LMM A": (637.3, 4.0, 370), "Ni LMM B": (640.7, 6.4, 470), "Ni LMM C": (644.5, 8.0, 620)}
    MN = {"Mn 2p 3/2 A": (642.2, 3.0, 2000), "Mn 2p 1/2 A": (653.9, 3.0, 1000)}

    def mixed(self, ni=1.0, mn=True, comp=False, f=False, scale=1.0):
        """a mixed Ni-Mn-Co oxide: Mn 2p with Ni LMM under it; comp: the fit has a component for it"""
        lmm = {k: (c, w, max(h * ni, 1e-6)) for k, (c, w, h) in self.LMM.items()}
        reg = {k: v for k, v in self.clean().items() if f or k != "F 1s"}
        if mn:
            reg["Mn 2p"] = spectrum(628, 664, {**self.MN, **lmm}, {**self.MN, **(lmm if comp else {})})
        if ni:
            reg["Ni 2p"] = spectrum(845, 890, {k: (c, w, h * ni * scale) for k, (c, w, h) in self.NI.items()})
        return reg

    PLAIN = [(284.8, 2.5, 3000), (531.0, 2.5, 5000)]

    def test_ni_lmm_under_mn2p(self):
        a = self.ask(self.mixed(), survey(self.PLAIN))
        band, = self.marks(a, "band")
        self.assertEqual((band["line"], band["other"], band["from"], band["to"], band["element"]), ("Mn 2p", "Ni LMM", 634, 650, "Ni"))
        self.assertRegex(band["share"], r"^about \d0(–\d0 %| % or more)$")
        self.assertEqual(self.row(a, "Mn 2p")["text"], f"Do not use: {band['share']} of the Mn 2p signal may be Ni.")
        fix = "Fit Ni LMM in Mn 2p with its shape from a Ni oxide without Mn."
        self.assertEqual((band["todo"], a["amounts"]["todo"], a["species"]["todo"]), (fix, fix, fix))
        self.assertNotIn("too low", str(a))   # the hump the fit leaves out is Ni LMM, not missing Mn
        self.assertIn("Without Ni LMM, Mn is ", band["basis"])
        self.assertIn("Place for Al Kα X-rays; source not given in the file.", band["details"])
        ni = sum(w * h for _, w, h in self.NI.values())
        q, = a["corrected_for"]
        whole = sum(w * h for _, w, h in self.MN.values()) * q["whole"]
        self.assertEqual([round(10 * v) for v in q["shares"]], [math.floor(10 * 0.24 * ni / whole), min(10, math.ceil(10 * 0.56 * ni / whole))])
        true = sum(w * h for _, w, h in self.LMM.values()) / whole
        self.assertTrue(q["shares"][0] <= true <= q["shares"][1], (q, true))
        for k in (0, 1):
            self.assertAlmostEqual(sum(corner(a, "Mn 2p", k).values()), 100, 6)

    def test_ni_lmm_only_when_it_can_matter(self):
        for name, reg in (("no Ni", self.mixed(ni=0)), ("no Mn", self.mixed(mn=False)), ("in the fit", self.mixed(comp=True)), ("trace", self.mixed(ni=0.02))):
            a = self.ask(reg, survey(self.PLAIN), name=name + ".xlsx")
            self.assertEqual((self.marks(a, "band"), a["corrected"], a["amounts"]["level"]), ([], {}, "ok"), (name, a["amounts"]))
        c = self.ask(self.mixed(comp=True), survey(self.PLAIN), name="c.xlsx")
        self.assertEqual(self.row(c, "Ni LMM")["text"], "Not in the percentages: Ni is counted from Ni 2p.")
        self.lacks(self.run_xlsx(self.mixed(comp=True)).get("s.xlsx", []), "Ni LMM")
        self.has(self.run_xlsx(self.mixed())["s.xlsx"], "Ni LMM", "lies under Mn 2p")

    def test_ni_lmm_with_f_and_half_a_doublet(self):
        a = self.ask(self.mixed(f=True), survey(self.COMMON))   # F KLL may be counted as Ni 2p
        band = self.marks(a, "band", "Mn 2p")[0]
        self.assertRegex(band["share"], "^up to ")
        self.assertIn("Ni 2p may contain F KLL", band["basis"])
        self.assertTrue(self.marks(a, "band", "Ni 2p"))
        self.assertEqual(a["corrected"], {})   # the amount of Ni is open too
        whole, reg = self.ask(self.mixed(), survey(self.PLAIN), name="w.xlsx"), self.mixed()
        reg["Ni 2p"] = spectrum(845, 868, {k: v for k, v in self.NI.items() if "3/2" in k})
        half = self.ask(reg, survey(self.PLAIN), name="h.xlsx")
        self.assertEqual(self.marks(whole, "band")[0]["share"], self.marks(half, "band")[0]["share"])
        self.assertIn("one peak of the doublet", self.marks(half, "band")[0]["basis"])
        # the completed Ni counts in the corrected composition. 2p3/2 alone takes its own factor (whole/1.5, Kratos); the synthetic
        # doublet is 1.521 times its 2p3/2 (wider satellite of 2p1/2): Ni from 2p3/2 alone is that much lower against the whole doublet
        area = lambda keep: sum(h * w for k, (_, w, h) in self.NI.items() if keep(k))
        ratio = area(lambda k: True) / area(lambda k: "3/2" in k) / 1.5
        for k in (0, 1):
            self.assertAlmostEqual(corner(whole, "Mn 2p", k)["Mn 2p"] / corner(whole, "Mn 2p", k)["Ni 2p"] * ratio, corner(half, "Mn 2p", k)["Mn 2p"] / corner(half, "Mn 2p", k)["Ni 2p"], delta=0.01)

    def test_ni_only_in_the_survey(self):
        peaks = self.PLAIN + [(642.2, 4, 2000), (653.9, 4, 1000), (642.0, 10, 1500), (854.9, 4, 3000), (861.2, 5, 1200), (872.5, 4, 1500)]
        a = self.ask({k: v for k, v in self.mixed().items() if k != "Ni 2p"}, survey(peaks, ["Ni 2p"]))
        band, = self.marks(a, "band")
        self.assertEqual(band["todo"], "Measure Ni 2p, then fit Ni LMM in Mn 2p with its shape from a Ni oxide without Mn.")
        self.assertIn("Add a", a["amounts"]["todo"])
        self.assertIn(" of the Mn 2p signal.", self.row(a, "Ni 2p")["text"])
        reg = {**self.clean(), "Mn 2p": spectrum(628, 664, self.MN)}
        b = self.ask(reg, survey(self.PLAIN, ["Ni 2p"]), name="label.xlsx")   # labelled, not clear
        self.assertEqual(self.row(b, "Mn 2p")["text"], "Check: an unknown share of the Mn 2p signal may be Ni.")

    def xray(self, shift):
        """the text exports of a mixed Ni-Mn-Co oxide; shift: what is taken off Al Kα"""
        out = []
        for n, (be, spec, bg, comps) in self.mixed().items():
            p = self.path(f"N_{n.replace(' ', '')}")
            write_text(p, n, be, spec, bg, {k: [v - b for v, b in zip(c, bg)] if c[0] >= BG else c for k, c in comps.items()}, sweeps=1)
            if shift:
                with open(p) as f:
                    lines = f.read().splitlines()
                with open(p, "w") as f:
                    f.write("\n".join(lines[:4] + ["\t".join([f"{float(l.split(chr(9))[0]) - shift:.6f}", *l.split("\t")[1:]]) for l in lines[4:]]) + "\n")
            out.append(p)
        return next(f for p, f in x.run(out) if p.endswith("N"))

    def test_xray_source(self):
        al, mg, ag = self.xray(0), self.xray(233.0), self.xray(-1497.7)
        band, = self.marks(al.assessment, "band")
        self.assertEqual(band["other"], "Ni LMM")
        self.assertNotIn("which X-rays", band["details"])   # the file says it
        for a in (mg, ag):   # the Auger lines are elsewhere
            self.assertEqual(self.marks(a.assessment, "band"), [])
            self.lacks(texts([("N", a)])["N"], "Ni LMM")

    def test_ni3p_beside_al2p(self):
        al = {"Al 2p A": (74.2, 1.6, 600)}
        ni3p = {"m": (67.6, 3.0, 1000), "s": (70.4, 5.3, 350)}
        reg = {**self.mixed(mn=False), "Al 2p": spectrum(62, 82, {**al, **ni3p}, al)}
        a = self.ask(reg, survey(self.PLAIN))
        band, = self.marks(a, "band")
        self.assertEqual((band["line"], band["other"], band["from"], band["to"]), ("Al 2p", "Ni 3p", 67, 71))
        self.assertRegex(self.row(a, "Al 2p")["text"], r"^(Check|Do not use): up to about \d0 % of the Al 2p signal may be Ni\.$")
        self.assertEqual(band["todo"], "Fit Ni 3p in Al 2p with its area fixed from Ni 2p.")
        self.assertNotIn("too low", str(a))   # Ni 3p outside the fit is not missing Al
        for name, r in (("fit", {**reg, "Al 2p": spectrum(62, 82, {**al, **ni3p}, {**al, "Ni 3p A": ni3p["m"], "Ni 3p sat": ni3p["s"]})}),
                        ("much Al", {**reg, "Al 2p": spectrum(62, 82, {"Al 2p A": (74.2, 1.6, 20000)})})):
            self.assertEqual(self.marks(self.ask(r, survey(self.PLAIN), name=name + ".xlsx"), "band"), [], name)
        c = self.ask({**reg, "Al 2p": spectrum(72, 82, {"Al 2p A": (74.2, 1.6, 100)})}, survey(self.PLAIN), name="narrow.xlsx")   # the scan starts above Ni 3p
        self.assertEqual(self.marks(c, "band")[0]["other"], "Ni 3p")
        wrong = {**reg, "Al 2p": spectrum(62, 82, {**al, **ni3p}, {**al, "Al 2p B": (67.8, 3.2, 1100)})}   # Ni 3p named as Al
        b = self.ask(wrong, survey(self.PLAIN), name="b.xlsx")
        self.assertEqual(self.row(b, "Al 2p")["level"], "no")
        self.assertEqual([m["component"] for m in self.marks(b, "component", "Al 2p") if m["topic"] == "overlap"], ["Al 2p B"])

    def test_ni3p_and_cu3p_beside_al2p(self):
        al, rest = {"Al 2p A": (74.2, 1.6, 2000)}, {"m": (67.6, 2.5, 1000), "s": (69.5, 2.5, 300), "c": (77.2, 2.2, 1000)}
        cu = {"Cu 2p 3/2 A": (932.7, 2.0, 6000), "Cu 2p 1/2 A": (952.5, 2.0, 3000)}
        reg = {**self.mixed(mn=False), "Cu 2p": spectrum(925, 965, cu), "Al 2p": spectrum(62, 86, {**al, **rest}, al)}
        a = self.ask(reg, survey(self.PLAIN))
        self.assertNotIn("too low", str(a))
        self.assertEqual({m["other"] for m in self.marks(a, "band", "Al 2p")} - {"Ni 3p"}, {"Cu 3p"})
        self.assertRegex(a["explained"]["Al 2p"], "^Cu 3p and Ni 3p can explain the unfitted signal")
        b = self.ask({k: v for k, v in reg.items() if k != "Ni 2p"} | {"Al 2p": spectrum(62, 86, {**al, "c": rest["c"]}, al)}, survey(self.PLAIN), name="b.xlsx")
        self.assertEqual(self.marks(a, "band", "Al 2p")[0]["share"], self.marks(b, "band", "Al 2p")[0]["share"])   # Ni 3p left out changes nothing for Cu

    def test_auger_components_in_the_fit(self):
        fkll = {"F KLL": (858.0, 6.0, 900)}
        a = self.ask({**self.mixed(f=True), "Ni 2p": spectrum(845, 890, {**self.NI, **fkll})}, survey(self.COMMON))
        self.assertEqual(self.row(a, "F KLL")["text"], "Not in the percentages: F is counted from F 1s.")
        self.assertEqual([m["other"] for m in self.marks(a, "band")], ["Ni LMM"])
        self.assertNotIn("may be F KLL", str(a))
        b = self.ask({**self.mixed(ni=0, f=True), "Ni 2p": spectrum(845, 890, fkll)}, survey(self.COMMON), name="b.xlsx")   # no Ni at all
        self.assertEqual(self.marks(b, "band"), [])
        c = self.ask({k: v for k, v in self.mixed(comp=True).items() if k != "Ni 2p"}, survey(self.PLAIN), name="c.xlsx")   # Ni LMM fitted, Ni 2p not measured
        self.assertEqual(self.row(c, "Ni LMM")["text"], "Not in the percentages: Ni can only be counted from Ni 2p.")

    def test_no_corrected_amounts_while_ni_is_open(self):   # F KLL may be in Ni 2p: Cu 3p under Al 2p alone gives no corrected composition either
        al, cu3p = {"Al 2p A": (74.4, 1.6, 2000)}, {"c": (76.2, 2.6, 700)}
        cu = {"Cu 2p 3/2 A": (932.7, 2.0, 6000), "Cu 2p 1/2 A": (952.5, 2.0, 3000)}
        more = {"Cu 2p": spectrum(925, 965, cu), "Al 2p": spectrum(70, 86, {**al, **cu3p}, al)}
        self.assertTrue(self.ask({**self.mixed(), **more}, survey(self.PLAIN))["corrected"])
        self.assertFalse(self.ask({**self.mixed(f=True), **more}, survey(self.COMMON), name="f.xlsx")["corrected"])

    def test_single_a2_3_ni_open(self):   # Ni 2p3/2 alone (845-865 eV, 2p1/2 not measured) with F: F KLL may be in it, no corrected composition
        al, cu3p = {"Al 2p A": (74.4, 1.6, 2000)}, {"c": (76.2, 2.6, 700)}
        cu = {"Cu 2p 3/2 A": (932.7, 2.0, 6000), "Cu 2p 1/2 A": (952.5, 2.0, 3000)}
        more = {"Cu 2p": spectrum(925, 965, cu), "Al 2p": spectrum(70, 86, {**al, **cu3p}, al)}
        ni = {"Ni 2p": spectrum(845, 865, {"Ni 2p 3/2 A": (854.9, 3.0, 3000), "Ni 2p 3/2 sat": (861.2, 4.5, 1200)})}
        self.assertTrue(self.ask({**self.mixed(ni=0), **ni, **more}, survey(self.PLAIN))["corrected"])
        self.assertFalse(self.ask({**self.mixed(ni=0, f=True), **ni, **more}, survey(self.COMMON), name="f.xlsx")["corrected"])

    def test_auger_line_in_another_scan_says_nothing_about_ni2p(self):
        far = {"F KLL": spectrum(590, 620, {"F KLL": (600.0, 6.0, 900)})}
        open_ = "Ni 2p may contain F KLL"
        self.assertIn(open_, str(self.ask(self.mixed(f=True), survey(self.COMMON))))
        self.assertIn(open_, str(self.ask({**self.mixed(f=True), **far}, survey(self.COMMON), name="b.xlsx")))

    def test_half_of_a_doublet_in_its_own_scan(self):   # K 2p3/2 counted in its own scan, K 2p1/2 in the C 1s scan: no area is lost
        k3, k1 = {"K 2p 3/2 A": (293.0, 1.4, 2000)}, {"K 2p 1/2 A": (295.8, 1.4, 1000)}
        c = {"C 1s A": (284.8, 1.4, 2000)}
        base = {n: v for n, v in self.clean().items() if n != "C 1s"}
        a = self.ask({**base, "C 1s": spectrum(278, 300, {**c, **k3, **k1}, {**c, **k3, **k1})}, survey(self.COMMON))
        b = self.ask({**base, "C 1s": spectrum(278, 300, {**c, **k3, **k1}, {**c, **k3, **k1}), "K 2p": spectrum(289, 295, k3, k3)}, survey(self.COMMON), name="b.xlsx")
        self.assertAlmostEqual(self.row(a, "K 2p")["at"], self.row(b, "K 2p")["at"], delta=0.05)

    def test_line_in_two_scans_is_counted_once(self):   # K 2p in the C 1s scan and in its own
        k = {"K 2p 3/2 A": (293.0, 1.4, 2000), "K 2p 1/2 A": (295.8, 1.4, 1000)}
        c = {"C 1s A": (284.8, 1.4, 2000)}
        base = {n: v for n, v in self.clean().items() if n != "C 1s"}
        a = self.ask({**base, "C 1s": spectrum(278, 300, {**c, **k}, {**c, **k})}, survey(self.COMMON))
        b = self.ask({**base, "C 1s": spectrum(278, 300, {**c, **k}, {**c, **k}), "K 2p": spectrum(289, 300, k, k)}, survey(self.COMMON), name="b.xlsx")
        self.assertAlmostEqual(self.row(a, "K 2p")["at"], self.row(b, "K 2p")["at"], delta=0.02)
        self.assertAlmostEqual(self.row(a, "O 1s")["at"], self.row(b, "O 1s")["at"], delta=0.02)

    def test_ni3p_beside_li1s(self):   # 12 eV away: only a Li peak near 67 eV can hold it
        li, ni3p = {"Li 1s A": (55.0, 1.6, 400)}, {"m": (67.6, 3.0, 1000), "s": (70.4, 5.3, 350)}
        reg = {**self.mixed(mn=False), "Li 1s": spectrum(48, 76, {**li, **ni3p}, li)}
        a = self.ask(reg, survey(self.PLAIN))
        self.assertEqual(self.marks(a, "band"), [])
        self.assertNotIn("too low", str(a))
        b = self.ask({**reg, "Li 1s": spectrum(48, 76, {**li, **ni3p}, {**li, "Li 1s B": (67.8, 3.2, 1100)})}, survey(self.PLAIN), name="b.xlsx")
        self.assertEqual(self.marks(b, "band")[0]["other"], "Ni 3p")

    def test_auger_lines_under_fe2p(self):
        fe = {"Fe 2p 3/2 A": (711.0, 3.0, 800), "Fe 2p 1/2 A": (724.1, 3.0, 400)}
        co = {"Co 2p 3/2 A": (780.0, 2.5, 3000), "Co 2p 1/2 A": (795.0, 2.5, 1500)}
        base = {k: v for k, v in self.clean().items() if k != "F 1s"}
        for el, more in (("Ni", {"Ni 2p": spectrum(845, 890, self.NI)}), ("Co", {"Co 2p": spectrum(770, 810, co)})):
            a = self.ask({**base, "Fe 2p": spectrum(700, 735, fe), **more}, survey(self.PLAIN), name=el + ".xlsx")
            self.assertEqual(self.row(a, "Fe 2p")["text"], f"Check: an unknown share of the Fe 2p signal may be {el}.")
            self.assertEqual(self.marks(a, "band")[0]["todo"], f"Fit {el} LMM in Fe 2p with its shape from a {el} oxide without Fe.")
            big = {k: (c, w, 60 * h) for k, (c, w, h) in fe.items()}   # mostly Fe: it cannot matter
            self.assertEqual(self.marks(self.ask({**base, "Fe 2p": spectrum(700, 735, big), **more}, survey(self.PLAIN), name=el + "2.xlsx"), "band"), [])

    def test_part_of_a_survey_clears_nothing(self):   # 0-60 eV says nothing about Fe 2p
        whole = survey(self.COMMON)
        a, part, none = (self.ask(self.clean(), q) for q in (whole, ([p for p in whole[0] if p[0] < 60], *whole[1:]), ([], *whole[1:])))
        self.assertGreater(len([p for p in whole[0] if p[0] < 60]), 50)
        self.assertEqual(part["amounts"], none["amounts"])
        self.assertNotEqual(part["amounts"], a["amounts"])

    def test_missing_signal_below_zero(self):   # charged sample: a position under 0 eV
        true = {"Al 2p A": (4.0, 1.4, 2000), "X": (-6.0, 1.4, 2000)}
        a = self.ask({**self.clean(), "Al 2p": spectrum(-14, 14, true, {"Al 2p A": true["Al 2p A"]})}, survey(self.COMMON))
        self.assertTrue(any("near -6" in m["text"] or "near -5" in m["text"] for m in self.marks(a, "line")))

    def test_repeat_scan_leaves_the_amounts(self):
        true = {"C 1s A": (284.8, 1.4, 2000), "X": (290.5, 1.4, 2000)}
        clean = self.clean()
        bad = spectrum(278, 296, true, {"C 1s A": true["C 1s A"]})
        a, b = self.ask(clean, survey(self.COMMON)), self.ask({**clean, "C 1s Scan 2": bad}, survey(self.COMMON))
        self.assertEqual(self.row(a, "C 1s")["text"], self.row(b, "C 1s")["text"])

        flat = spectrum(278, 296, {}, {"C 1s A": (284.8, 1.4, 0)})   # nothing found in the repeat: the first scan has its peak
        c = self.ask({**clean, "C 1s Scan 2": flat}, survey(self.COMMON))
        self.assertEqual(self.row(a, "C 1s")["text"], self.row(c, "C 1s")["text"])
        self.ask({"C 1s (2)": flat}, survey(self.COMMON))   # and no first scan at all

    def test_scanned_and_not_found(self):   # Fe 2p measured, no peak: Fe is not under Li 1s
        li = {"Li 1s": spectrum(48, 62, {"Li 1s A": (55.5, 1.4, 2000)}), "Fe 2p": spectrum(700, 740, {}, {"Fe 2p A": (711.0, 2.0, 0)})}
        a = self.ask({**self.clean(), **li}, survey(self.COMMON))
        self.assertFalse(self.marks(a, "band"), a["amounts"])
        self.assertNotIn("Fe", a["amounts"]["text"] + a["amounts"]["todo"])

    def test_refit_names_the_scan(self):   # signal missing at two places: each remedy keeps its own scan
        o = lambda extra, k: spectrum(520, 542, {"O 1s A": (532.0, 1.4, 4000), "X": (extra, 1.4, k)}, {"O 1s A": (532.0, 1.4, 4000)})
        a = self.ask({**self.clean(), "O 1s": o(537.0, 2000), "O 1s Scan 2": o(527.0, 1500)}, survey(self.COMMON))
        self.assertRegex(a["amounts"]["todo"], r"O 1s near 537\.\d eV\.$")
        self.assertRegex(a["species"]["todo"], r"^Refit O 1s Scan 2 near 52\d\.\d eV and O 1s near 537\.\d eV\.$")

    def test_missing_signal_absorbs_the_residual(self):
        true = {"Al 2p A": (74.0, 1.4, 2000), "X": (78.5, 1.4, 2000)}
        a = self.ask({**self.clean(), "Al 2p": spectrum(68, 84, true, {"Al 2p A": true["Al 2p A"]})}, survey(self.COMMON + [(74.0, 2, 2000)]))
        m, = self.marks(a, "line")
        self.assertRegex(m["text"], r"^5\d % of the signal is not in the fit, near 78\.\d eV\.$")
        self.assertIn("Residual", m["details"])
        self.assertEqual((a["amounts"]["level"], a["species"]["level"]), ("no", "check"))
        for w in ("amounts", "species"):   # signal missing from a fit spoils both
            self.assertRegex(a[w]["todo"], r"^Refit Al 2p near 78\.\d eV\.$")
        self.assertRegex(self.row(a, "Al 2p")["text"], "Do not use: .* Too low if that is Al")
        self.assertEqual(self.row(a, "O 1s")["text"], "Will change when Al is known.")

    def test_unreadable_regions_are_named(self):
        """a region sheet that cannot be checked is said to be so, with the reason, and the rest is still checked"""
        p = self.path("s.xlsx")
        write_xlsx(p, self.clean())
        wb = openpyxl.load_workbook(p)
        heads = {"N 1s": ["Binding energy (eV)", "Counts", "Background", "A", "Envelope"], "S 2p": ["Binding energy (eV)", "Spectrum", "Background", "A", "B"],
                 "B 1s": ["Binding energy (eV)", "Spectrum", "Background", "A", "Envelope"]}
        for name, head in heads.items():
            ws = wb.create_sheet(name)
            ws.append(head)
            for i in range(3 if name == "B 1s" else 40):
                ws.append([400 - 0.1 * i, 100, 90, 95, 95])
            if name == "B 1s":   # an energy without an intensity is no point
                for i in range(9):
                    ws.append([396 - 0.1 * i, None, 90, 95, 95])
        wb.save(p)
        out = [r for r in x.run([p]) if r[0] == p][0][1]
        why = {f[1]: f[2] for f in out if f[2].startswith("Not checked")}
        self.assertEqual(set(why), set(heads))
        self.assertIn("'Spectrum'", why["N 1s"])
        self.assertIn("'Envelope'", why["S 2p"])
        self.assertIn("fewer than 5", why["B 1s"])
        self.assertIn("N 1s (could not be read)", out.assessment["checked"])

    def test_default_factors_are_the_instruments(self):
        self.assertEqual((x.RSF["Li 1s"], x.RSF["P 2p"], x.RSF["F 1s"]), (0.022, 0.454, 1.0))   # the same in the window and librexps-cli

    def test_too_many_components_named_without_a_ladder(self):
        p = {f"C 1s {k}": (282.4 + d, 0.9, 900) for k, d in enumerate((0, 0.9, 2.3, 4.4, 5.8, 8.1, 9.3))}   # none where Ru 3d or K 2p lies
        a = self.ask({**self.clean(), "C 1s": spectrum(276, 296, p)}, survey(self.COMMON))
        self.assertEqual(a["species"], {"level": "check", "text": "Too many components in C 1s.", "todo": "Refit C 1s."})
        self.assertEqual((a["amounts"]["level"], a["amounts"]["todo"], a["species"]["todo"]), ("ok", "", "Refit C 1s."))
        self.assertEqual(self.marks(a, "line")[0]["topic"], "components")
        self.assertEqual(self.marks(a, "total"), [])

    def test_peak_that_may_be_another_element(self):
        p = {"C 1s A": (284.8, 1.3, 2000), "C 1s B": (293.0, 1.4, 1000), "C 1s C": (295.8, 1.4, 500)}
        a = self.ask({**self.clean(), "C 1s": spectrum(276, 300, p)}, survey(self.COMMON))
        self.assertEqual([m["component"] for m in self.marks(a, "component") if m["topic"] == "element"], ["C 1s B", "C 1s C"])
        self.assertIn("may be K 2p, not C", a["amounts"]["text"])

    def test_ladder_absorbs_components_doublets_and_residual(self):
        reg = self.laddered()
        p = {f"C 1s {k}": (284.8 + 1.7 * k, 1.2, 2000 / (k + 1)) for k in range(7)}
        reg["C 1s"] = spectrum(279, 302, {**p, "x": (286.0, 1.2, 1500)}, p)
        reg["P 2p"] = spectrum(127, 142, {"P 2p 3/2 A": (133.4, 1.1, 2000), "P 2p 1/2 A": (134.9, 1.1, 2000), "P 2p 3/2 B": (135.1, 1.1, 900)})
        a = self.ask(reg, survey(self.COMMON))
        c, = self.marks(a, "line", "C 1s")
        self.assertEqual((c["text"], c["topic"]), ("Some peaks may be copies made by charging.", "charging"))
        for w in ("Laddering due to charging detected", "Too many components (7)", "Residual"):
            self.assertIn(w, c["details"])
        self.assertIn("Doublets fitted wrongly", self.marks(a, "line", "P 2p")[0]["details"])
        self.assertEqual(self.marks(a, "line", "P 2p")[0]["topic"], "charging")


class PartOfAStep(Base):
    """text exports whose charge correction is not a whole number of steps (0.1 eV)"""

    def write(self, region, peaks, corr, fitted=None, seed=1, wide=6.0):
        """peaks on the corrected scale; the spectrum is measured corr eV lower, the fit's columns are on the corrected scale"""
        lo, hi = min(p[0] for p in peaks.values()) - wide - corr, max(p[0] for p in peaks.values()) + wide
        rnd, n = random.Random(seed), round((hi - lo) / 0.1) + 1
        be = [round(hi - 0.1 * i, 2) for i in range(n)]
        spec = [y + rnd.gauss(0, math.sqrt(y)) for y in (BG + sum(peak(e + corr, *p) for p in peaks.values()) for e in be)]
        path = os.path.join(self.d, "T_" + region.replace(" ", ""))
        write_text(path, region, be, spec, [BG] * n, {k: [peak(e, *p) for e in be] for k, p in (fitted or peaks).items()})
        return path

    O, C = {"O 1s A": (530.2, 1.1, 40000)}, {"C 1s A": (284.8, 1.2, 4000)}

    def region(self, keep, name):
        return next(r for r in keep[0][1] if r.name == name)

    def test_the_part_below_one_step_is_found(self):
        for corr in (1.251, 2.952, -0.349):
            keep = []
            out = texts(x.run([self.write("O 1s", self.O, corr), self.write("C 1s", self.C, corr, seed=2)], keep))["T"]
            self.lacks(out, "Residual")
            self.lacks(out, "corrected differently")
            for name, c in (("O 1s", 530.2), ("C 1s", 284.8)):
                self.assertAlmostEqual(self.region(keep, name).correction, corr, delta=0.006)
                self.assertAlmostEqual(keep[0][2][name][0]["centre"], c, delta=0.051)

    def test_moving_the_fit_keeps_its_area_and_the_data(self):
        r = x.load_text(self.write("O 1s", self.O, 1.251))
        spec, a = list(r.spec), r.component("O 1s A")
        x.refine_sample([r])
        b = r.component("O 1s A")
        self.assertTrue(r.between)
        self.assertEqual(spec, r.spec)
        self.assertAlmostEqual(b["area"] / a["area"], 1, delta=1e-4)
        self.assertAlmostEqual(b["fwhm"], a["fwhm"], delta=1e-6)

    def test_a_misplaced_component_still_shows(self):
        true = {"Nb 3d 5/2": (207.3, 1.0, 20000), "Nb 3d 3/2": (210.0, 1.0, 13500)}
        bad = {"Nb 3d 5/2": (207.3, 1.0, 20000), "Nb 3d 3/2": (210.2, 1.0, 13500)}
        out = texts(x.run([self.write("Nb 3d", true, 1.251, bad), self.write("O 1s", self.O, 1.251), self.write("C 1s", self.C, 1.251)]))["T"]
        self.has(out, "Residual")
        self.lacks(out, "The largest deviation is")

    def test_a_region_with_another_shift_is_told(self):
        out = texts(x.run([self.write("Nb 3d", {"Nb 3d 5/2": (207.3, 1.0, 20000), "Nb 3d 3/2": (210.0, 1.0, 13500)}, 1.35),
                           self.write("O 1s", self.O, 1.251), self.write("C 1s", self.C, 1.251), self.write("N 1s", {"N 1s A": (400.0, 1.2, 9000)}, 1.251)]))["T"]
        self.has(out, "corrected differently")
        self.has(out, "Nb 3d +1.35")

    def test_two_regions_that_disagree_are_told(self):
        out = texts(x.run([self.write("O 1s", self.O, 1.20), self.write("C 1s", self.C, 1.28)]))["T"]
        self.has(out, "corrected differently")

    def test_rows_missing_leave_the_whole_step(self):
        p = self.write("O 1s", self.O, 1.251)
        lines = open(p).read().split("\n")
        with open(p, "w") as f:
            f.write("\n".join(lines[:20] + lines[21:]))
        keep = []
        x.run([p], keep)
        self.assertFalse(keep[0][1][0].between)

    def test_a_small_deviation_in_a_strong_line_is_no_fault(self):
        true = {"O 1s A": (530.2, 1.1, 60000), "O 1s B": (531.6, 1.1, 1800)}
        res = x.run([self.write("O 1s", true, 0.0, {"O 1s A": (530.2, 1.1, 60000)})])
        self.has(texts(res)["T"], "of the area in one place")
        self.assertFalse([m for m in res[0][1].assessment["marks"] if m["topic"] == "residual"])


class LiWindow(Base):
    """Na 2s, Nb 4s and Ti 3s lie where Li 1s is looked for"""
    path, ask, marks, row = Answers.path, Answers.ask, Answers.marks, Answers.row
    NB, NA, TI = [(207.3, 3.0, 9000), (210.0, 3.0, 6000)], [(1071.5, 3.0, 8000)], [(458.6, 3.0, 2000), (464.3, 3.5, 1000)]
    WEAK = [(60.2, 4.0, 700), (63.6, 3.0, 900), (62.0, 3.0, 120)]   # Nb 4s, Na 2s, Ti 3s

    def oxide(self, extra=()):
        regions = {"C 1s": spectrum(278, 292, {"C 1s A": (284.8, 1.4, 1500)}), "O 1s": spectrum(525, 535, {"O 1s A": (530.2, 1.4, 20000)}),
                   "Na 1s": spectrum(1065, 1078, {"Na 1s A": (1071.5, 1.6, 8000)}),
                   "Nb 3d": spectrum(202, 215, {"Nb 3d 5/2": (207.3, 1.2, 9000), "Nb 3d 3/2": (210.0, 1.2, 6000)}),
                   "Ti 2p": spectrum(453, 470, {"Ti 2p 3/2": (458.6, 1.2, 2000), "Ti 2p 1/2": (464.3, 1.9, 630)})}
        return self.ask(regions, survey([(284.8, 2.5, 1500), (530.2, 2.5, 20000), *self.NB, *self.NA, *self.TI, *self.WEAK, *extra]))

    def test_no_li(self):
        a = self.oxide()
        self.assertFalse(self.marks(a, "survey"))
        self.assertEqual(a["amounts"]["level"], "ok")

    def test_li_beside_them(self):
        a = self.oxide([(55.4, 2.5, 900)])
        li = self.row(a, "Li 1s")
        self.assertIn("in the survey", li["text"])
        self.assertIn("Measure Li 1s", li["details"])

    def test_more_li_than_the_anions_allow_is_not_claimed(self):
        a = self.oxide([(55.4, 2.5, 9000)])
        li = self.row(a, "Li 1s")
        self.assertIn("may be in the survey", li["text"])
        self.assertNotIn("at.%", li["text"])
        self.assertIn("Part of it may not be Li", li["details"])

    def test_cl_beside_nb(self):
        a = self.oxide([(198.8, 2.5, 900), (200.4, 2.5, 450)])
        self.assertIn("seen in the survey", self.row(a, "Cl 2p")["text"])


@unittest.skipUnless(CLI, "needs LIBREXPS_CLI (the C++ engine)")
class OwnFits(Base):
    """our own saved fits: both engines open them, and a 3p line fitted under Al 2p is compared with the 2p line, not counted again"""

    def fit(self, cu3p, change=None):
        """Al 2p with Cu 3p of this part of the Cu 2p area fitted under it; all noise-free models"""
        import json
        import subprocess
        doublet = lambda n, c, w, a, d, r: {f"{n} 1": (c, w, a / w / 1.0645 / (1 + r)), f"{n} 2": (c + d, w, a * r / w / 1.0645 / (1 + r))}
        cu = 20000.0
        regs = {"Al 2p": spectrum(68, 86, {**doublet("Al 2p", 74.6, 1.5, 3000, 0.44, 0.5), **doublet("Cu 3p", 75.8, 2.6, 0.14 * cu, 2.3, 0.5)}, {}),
                "Cu 2p": spectrum(925, 965, doublet("Cu 2p", 933.0, 1.8, cu, 19.8, 0.5), {}),
                "C 1s": spectrum(280, 294, {"C": (284.8, 1.3, 3000)}, {})}
        write_xlsx(self.path("s.xlsx"), regs)
        fix = lambda v: {"value": v, "fixed": True}
        peak_ = lambda n, l, c, w, a, d=0.0: {"name": n, "line": l, "shape": "GLP", "position": fix(c), "fwhm": fix(w), "m": fix(0), "area": fix(a), **({"doublet": {"distance": d, "area_ratio": 0.5}} if d else {})}
        flat = {"type": "none", "level": fix(BG)}
        models = [{"region": "Al 2p", "background": flat, "components": [peak_("Al 2p 1", "Al 2p", 74.6, 1.5, 3000.0, 0.44), peak_("Cu 3p", "Cu 3p", 75.8, 2.6, cu3p * cu, 2.3)]},
                  {"region": "Cu 2p", "background": flat, "components": [peak_("Cu 2p 1", "Cu 2p", 933.0, 1.8, cu, 19.8)]},
                  {"region": "C 1s", "background": flat, "components": [peak_("C 1s 1", "C 1s", 284.8, 1.3, 4152.0)]}]
        with open(self.path("m.json"), "w") as f:
            json.dump({"regions": models}, f)
        r = subprocess.run([CLI, "--fit", "--model", self.path("m.json"), "--save", self.path("f.json"), self.path("s.xlsx")], capture_output=True, encoding="utf-8")
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        if change:
            with open(self.path("f.json"), encoding="utf-8") as f:
                d = json.load(f)
            change(d["samples"][0]["regions"][0])
            with open(self.path("f.json"), "w", encoding="utf-8") as f:
                json.dump(d, f)
        (_, out), = x.run([self.path("f.json")])   # compared with the C++ engine there
        return out, {m["line"]: m for m in out.assessment["marks"] if m["place"] == "band"}, next(r for r in out.assessment["totals"] if r["line"] == "Al 2p")

    def test_as_cu2p_says(self):
        out, bands, al = self.fit(0.14)
        self.assertEqual(bands, {})
        self.assertNotIn("Cu", al["text"])
        self.assertFalse([f for f in out if "Cu 3p" in f[2]])
        self.assertTrue(any(r["line"] == "Cu 2p" and r["at"] for r in out.assessment["totals"]))

    def test_too_little(self):   # 0.02 of Cu 2p instead of 0.098 to 0.197: the rest may be in Al 2p
        _, bands, al = self.fit(0.02)
        self.assertRegex(al["text"], r"^Do not use: about 20–70 % of the Al 2p signal may be Cu\.$")
        self.assertIn("Cu 3p in the fit is smaller than Cu 2p gives.", bands["Al 2p"]["details"])

    def test_too_much(self):
        _, bands, al = self.fit(0.45)
        self.assertEqual(al["text"], "Check: Cu 3p in the fit is larger than Cu 2p allows. Part of it may be Al.")
        self.assertEqual(bands["Al 2p"]["todo"], "Fit Cu 3p in Al 2p with its area fixed from Cu 2p.")

    def test_as_good_without(self):   # the 3p line with a tail describes the signal without this line
        _, bands, al = self.fit(0.14, lambda r: r.update(others_describe_signal_alone=True))
        self.assertEqual(al["text"], "Check: Cu 3p alone fits the signal about as well. There may be no Al.")
        self.assertEqual(bands["Al 2p"]["todo"], "Do not report Al from this line.")
        self.assertEqual((_.assessment["species"]["text"], _.assessment["species"]["todo"]), ("Cu 3p alone fits the signal about as well. There may be no Al.", "Do not report Al from this line."))

    def fit_ni(self, line, al, other):
        """our own fit of Al 2p (or Li 1s, Mn 2p) with a Ni line whose area is `other` times Ni 2p"""
        import json
        import subprocess
        ni = 20000.0
        fix = lambda v: {"value": v, "fixed": True}
        def peak_(n, l, c, w, a, d=0.0, r=0.5, wide=1.0):
            k = {"name": n, "line": l, "shape": "GLP", "position": fix(c), "fwhm": fix(w), "m": fix(0), "area": fix(a)}
            return {**k, "doublet": {"distance": d, "area_ratio": r}, "partner_width": fix(wide)} if d else k
        where, own, foreign = {"Al 2p": ((60, 84), (74.6, 1.5, 0.44), ("Ni 3p", 67.6, 3.0, 2.8, 0.38 / 0.62, 5.3 / 3.0)), "Li 1s": ((48, 78), (55.0, 1.5, 0), ("Ni 3p", 67.6, 3.0, 2.8, 0.38 / 0.62, 5.3 / 3.0)),
                               "Mn 2p": ((625, 668), (642.0, 2.5, 11.7), ("Ni LMM", 640.7, 7.0, 0, 0, 1))}[line]
        def two(n, c, w, a, d=0.0, r=0.5, wide=1.0):
            h = a / w / 1.0645 / (1 + r if d else 1)
            return {n: (c, w, h), **({n + " 2": (c + d, w * wide, h * r / wide)} if d else {})}
        name, c, w, d, r, wide = foreign
        regs = {line: spectrum(*where, {**two("a", own[0], own[1], al, own[2]), **two("b", c, w, other * ni, d, r, wide)}, {}),
                "Ni 2p": spectrum(845, 890, two("a", 855.0, 2.8, ni, 17.3), {}), "C 1s": spectrum(280, 294, two("a", 284.8, 1.3, 4000), {})}
        write_xlsx(self.path("n.xlsx"), regs)
        flat = {"type": "none", "level": fix(BG)}
        models = [{"region": line, "background": flat, "components": [peak_(line + " 1", line, own[0], own[1], al, own[2]), peak_(name, name, c, w, other * ni, d, r, wide)]},
                  {"region": "Ni 2p", "background": flat, "components": [peak_("Ni 2p 1", "Ni 2p", 855, 2.8, ni, 17.3)]},
                  {"region": "C 1s", "background": flat, "components": [peak_("C 1s 1", "C 1s", 284.8, 1.3, 4000)]}]
        with open(self.path("m.json"), "w") as f:
            json.dump({"regions": models}, f)
        r = subprocess.run([CLI, "--fit", "--model", self.path("m.json"), "--save", self.path("n.json"), self.path("n.xlsx")], capture_output=True, encoding="utf-8")
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)
        (_, out), = x.run([self.path("n.json")])   # compared with the C++ engine there
        return out, [m for m in out.assessment["marks"] if m["place"] == "band"], next(r for r in out.assessment["totals"] if r["line"] == line)

    def test_ni_as_ni2p_says(self):   # up to 3 times for Ni 3p: carbon on top weakens Ni 2p more
        for line, other, name in (("Al 2p", 0.14, "Ni 3p"), ("Al 2p", 0.5, "Ni 3p"), ("Li 1s", 0.14, "Ni 3p"), ("Mn 2p", 0.4, "Ni LMM")):
            out, bands, r = self.fit_ni(line, 500.0 if line != "Mn 2p" else 9000.0, other)
            self.assertEqual((bands, r["level"]), ([], "ok"), (line, other, r["text"]))
            self.assertFalse([f for f in out if name in f[2]])
            self.assertNotIn("Ni", r["text"])

    def test_ni_too_little(self):   # the rest may be in the line
        out, (band,), al = self.fit_ni("Al 2p", 400.0, 0.01)
        self.assertRegex(al["text"], r"^(Check|Do not use): up to about \d0 % of the Al 2p signal may be Ni\.$")
        self.assertIn("Ni 3p in the fit is smaller than Ni 2p gives.", band["details"])
        out, (band,), mn = self.fit_ni("Mn 2p", 9000.0, 0.05)
        self.assertRegex(mn["text"], r"^Do not use: about \d0.* % .*of the Mn 2p signal may be Ni\.$")
        self.assertIn("Ni LMM in the fit is smaller than Ni 2p gives.", band["details"])

    def test_ni_too_much(self):
        for line, other, what, fix in (("Al 2p", 0.8, "Ni 3p", "with its area fixed from Ni 2p"), ("Mn 2p", 1.0, "Ni LMM", "with its shape from a Ni oxide without Mn")):
            _, (band,), r = self.fit_ni(line, 9000.0, other)
            self.assertEqual(r["text"], f"Check: {what} in the fit is larger than Ni 2p allows. Part of it may be {line.split()[0]}.")
            self.assertEqual(band["todo"], f"Fit {what} in {line} {fix}.")

    def test_file_without_the_record(self):   # both engines take it from the file and warn as before
        _, bands, al = self.fit(0.14, lambda r: r.pop("other_lines_fitted"))
        self.assertIn("of the Al 2p signal may be Cu.", al["text"])
        self.assertNotIn("Cu 3p in the fit is smaller", bands["Al 2p"]["details"])

    def test_two_files_of_one_name(self):
        import shutil
        self.fit(0.14)
        shutil.copy(self.path("f.json"), self.path("g.json"))
        got = x.run([self.path("f.json"), self.path("g.json")])
        self.assertEqual([o.assessment["sample"] for _, o in got if getattr(o, "assessment", None)], [got[0][1].assessment["sample"]] * 2)

    def test_other_json(self):
        with open(self.path("l.json"), "w") as f:
            f.write('["librexps_fit"]')
        self.assertFalse(x.is_fit_file(self.path("l.json")))


@unittest.skipUnless(CLI, "needs LIBREXPS_CLI (the C++ engine)")
class SpeciesLinks(Base):
    """librexps-cli --species: likely species per component and the links between the elements of a compound"""

    def species(self, regions):
        import subprocess
        write_xlsx(self.path("s.xlsx"), regions)
        return subprocess.run([CLI, "--species", self.path("s.xlsx")], capture_output=True, encoding="utf-8").stdout

    def test_alf3_consistent(self):
        # at.% = area / factor (Al 2p 0.171, F 1s 1.000): F 1s area 3 / 0.171 times Al 2p's gives F = 3 × Al
        al = 300 * 1.6
        out = self.species({"Al 2p": spectrum(70, 82, {"Al 2p A": (77.0, 1.6, 300)}),
                            "F 1s": spectrum(680, 694, {"F 1s A": (687.6, 1.8, 3 * al / 0.171 / 1.8)})})
        self.assertIn("Al 2p A 77.0 eV: AlF₃", out)
        self.assertRegex(out, r"Note +Al 2p, F 1s: AlF₃: Al 2p 77\.0 eV and F 1s 687\.6 eV; F is 3\.0× Al \(AlF₃ needs 3×\): consistent")

    def test_alf3_short_of_f(self):
        al = 300 * 1.6
        out = self.species({"Al 2p": spectrum(70, 82, {"Al 2p A": (77.0, 1.6, 300)}),
                            "F 1s": spectrum(680, 694, {"F 1s A": (687.6, 1.8, al / 0.171 / 1.8)})})
        self.assertRegex(out, r"Warning Al 2p, F 1s: AlF₃: .*F is 1\.0× Al \(AlF₃ needs 3×\)\. Only part of the Al 2p 77\.0 eV component can be AlF₃")

    def test_lif_without_li(self):
        out = self.species({"F 1s": spectrum(680, 694, {"F 1s A": (685.0, 1.8, 3000)}),
                            "Li 1s": spectrum(48, 62, {"Li 1s A": (53.8, 1.6, 300)})})
        self.assertIn("F 1s A 685.0 eV: LiF", out)
        self.assertRegex(out, r"Warning F 1s, Li 1s: LiF: second element not found\. F 1s 685\.0 eV fits, but Li 1s has no component near 5\d\.\d eV\.")

    def test_unknown_energy_and_names_kept(self):
        out = self.species({"F 1s": spectrum(680, 698, {"F 1s my label": (695.0, 1.8, 3000)})})
        self.assertIn("F 1s my label 695.0 eV: ?", out)

    def test_default_report_has_no_species(self):
        import subprocess
        write_xlsx(self.path("s.xlsx"), {"F 1s": spectrum(680, 694, {"F 1s A": (685.0, 1.8, 3000)})})
        out = subprocess.run([CLI, self.path("s.xlsx")], capture_output=True, encoding="utf-8").stdout
        self.assertNotIn("likely species", out)
        self.assertNotIn("LiF", out)


@unittest.skipUnless(os.environ.get("LIBREXPS_WINDOWTEST"), "needs LIBREXPS_WINDOWTEST")
class Window(Answers):
    """the window's rules, offscreen (tests/window_test.cpp)"""
    def test_window(self):
        import subprocess
        self.ask(self.clean(), survey(self.COMMON, ["C 1s"]), name="clean.xlsx")
        self.ask(self.laddered(), survey(self.COMMON + self.FE + [(55.5, 3.0, 400)], ["C 1s", "Fe traces + Cu LMM"], steps=[(709, 300)]), name="ladder.xlsx")
        many = {f"C 1s {k}": (281 + 1.1 * k, 0.9, 900) for k in range(11)}
        self.ask({"C 1s": spectrum(276, 298, many),
                  "P 2p": spectrum(127, 142, {"P 2p 3/2 <A>": (133.4, 1.1, 2000), "P 2p 1/2 <A>": (134.9, 1.1, 2000)})}, name="many.xlsx")
        mixed = self.path("mixed")   # a folder with files of other programs in it
        os.makedirs(os.path.join(mixed, "below"))
        write_xlsx(os.path.join(mixed, "fit.xlsx"), self.clean())
        for n in ("a.opju", "b.opj", "text.docx", *(f"picture{k}.png" for k in range(5)), os.path.join("below", "note.txt")):
            with open(os.path.join(mixed, n), "w") as f:
                f.write("x")
        r = subprocess.run([os.environ["LIBREXPS_WINDOWTEST"], self.d], capture_output=True, encoding="utf-8", env={**os.environ, "QT_QPA_PLATFORM": "offscreen"})
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)


for _n in [n for n in dir(Window) if n.startswith("test_") and n != "test_window"]:
    setattr(Window, _n, None)   # only the helpers of Answers, not its tests again


if __name__ == "__main__":
    unittest.main()


class Review031(Base):
    """the faults a review of 0.3.0 found, with its numbers"""

    def test_1_independent_overlaps(self):   # 0.3.0: Li 30.8-35.0, Al 30.8-40.0; the true 41.14 and 27.22 lay outside
        at = {"Li 1s": 40, "Al 2p": 40, "Cu 2p": 15, "Fe 2p": 1, "O 1s": 4}
        terms = [("Li 1s", "Fe 2p", (0.3, 0.6), (1, 1), 1.0, 1.0, True), ("Al 2p", "Cu 2p", (0.2, 0.6), (1, 1), 1.0, 1.0, True)]
        e = xa.overlap_ends(at, terms)
        self.assertTrue(e["Li 1s"][0] <= 41.14 <= e["Li 1s"][1] and e["Al 2p"][0] <= 27.22 <= e["Al 2p"][1], e)
        self.assertAlmostEqual(e["Li 1s"][1], 43.75)
        self.assertAlmostEqual(e["Al 2p"][0], 25.0)
        alone = xa.overlap_ends(at, terms, "Al 2p")["Al 2p"]
        self.assertAlmostEqual(alone[0], 1600 / 76)
        self.assertAlmostEqual(alone[1], 3200 / 92)

    def test_2_survey_must_cover_the_window(self):   # 0.3.0: nine points of a survey ending at 1068 eV gave an area for Na 1s
        rnd = random.Random(31)
        sv = xa.Survey([(i * 0.25, 1000 + rnd.gauss(0, 10)) for i in range(4273)], [], {})
        self.assertEqual(sv.area(1066, 1080), (0.0, 0.0))
        self.assertNotEqual(sv.area(1050, 1064), (0.0, 0.0))

    def test_5_charging_elsewhere_keeps_the_rival_check(self):   # 0.3.0: ladders in O, N and F silenced K 2p in C 1s
        lad = lambda el, c0: spectrum(c0 - 6, c0 + 10, {f"{el} {k}": (c0 + 2.0 * k, 1.2, h) for k, h in enumerate((2000, 800, 320))})
        reg = {"O 1s": lad("O 1s", 531.0), "N 1s": lad("N 1s", 399.0), "F 1s": lad("F 1s", 685.0),
               "C 1s": spectrum(278, 302, {"C 1s A": (284.8, 1.2, 2780), "C 1s B": (292.9, 1.2, 1466), "C 1s C": (295.7, 1.2, 733)})}
        write_xlsx(self.path("s.xlsx"), reg)
        res = x.run([self.path("s.xlsx")])
        a = [f.assessment for _, f in res if getattr(f, "assessment", None)][0]
        self.assertIn("Laddering due to charging detected", repr(res))
        self.assertTrue(any(m["line"] == "C 1s" and m["topic"] == "element" and "K 2p" in m["text"] for m in a["marks"]))


class Review032(Base):
    """the faults a review of the 0.3.1 repairs found, with its numbers"""

    def inside(self, at, terms):   # any shares within the ranges give a composition within the corrected ranges
        r, rnd = xa.overlap_ends(at, terms), random.Random(32)
        for _ in range(3000):
            one = [(l, m, (v, v), t, w, ti, a) for (l, m, s, t, w, ti, a) in terms for v in [s[0] + (s[1] - s[0]) * rnd.random()]]
            for l, (v, _) in xa.overlap_ends(at, one).items():
                self.assertTrue(r[l][0] - 1e-9 <= v <= r[l][1] + 1e-9, (l, v, r[l]))

    def test_1_shares_of_a_line_add_to_1(self):   # 0.3.1: the corners alone gave O 1s at most 88.89; at 70 % and 30 % it is 93.02
        at = {"Al 2p": 50.0, "O 1s": 50.0}
        two = [("Al 2p", "Cu 2p", (0.2, 0.7), (1, 1), 1.0, 1.0, True), ("Al 2p", "Ni 2p", (0.2, 0.7), (4, 4), 1.0, 1.0, False)]
        e = xa.overlap_ends(at, two)
        self.assertAlmostEqual(e["O 1s"][1], 5000 / 53.75)
        self.assertAlmostEqual(e["O 1s"][0], 5000 / 82.5)
        self.inside(at, two)
        self.inside({"Al 2p": 40.0, "Li 1s": 30.0, "O 1s": 30.0},
                    [("Al 2p", "Cu 2p", (0.1, 0.6), (1, 1), 1.0, 1.0, True), ("Al 2p", "Ni 2p", (0.2, 0.7), (3, 3), 1.0, 1.0, False),
                     ("Al 2p", "Mg 2p", (0.1, 0.5), (0.5, 0.5), 1.0, 1.0, False), ("Li 1s", "Fe 2p", (0.3, 0.9), (2, 2), 1.0, 1.0, False)])

    def test_2_reported_shares(self):   # 0.3.1: 20-80 % beside 20-80 % gave 20-50 %; 40-50 % beside 20-150 % gave 40-25 %
        a = xa.overlap_shares([("Al 2p", "Cu 2p", (0.2, 0.8)), ("Al 2p", "Ni 2p", (0.2, 0.8))])
        self.assertAlmostEqual(a[0][0], 0.2)
        self.assertAlmostEqual(a[0][1], 0.8)
        b3 = [("Al 2p", "Cu 2p", (0.4, 0.5)), ("Al 2p", "Ni 2p", (0.2, 1.5)), ("Li 1s", "Fe 2p", (0.3, 0.6))]
        b = xa.overlap_shares(b3)
        for got, want in zip(b, [(0.4 / 1.9, 0.5), (0.2, 1.5 / 1.9), (0.3, 0.6)]):
            self.assertAlmostEqual(got[0], want[0])
            self.assertAlmostEqual(got[1], want[1])
        rnd = random.Random(33)
        for _ in range(3000):
            v = [q[2][0] + (q[2][1] - q[2][0]) * rnd.random() for q in b3]
            for i, p in enumerate([v[0] / max(1.0, v[0] + v[1]), v[1] / max(1.0, v[0] + v[1]), v[2] / max(1.0, v[2])]):
                self.assertTrue(b[i][0] - 1e-12 <= p <= b[i][1] + 1e-12)

    def test_3_survey_area_sigma(self):   # 0.3.1: Survey.area gave sqrt(41) = 6.40 times the noise for 41 points, not 15.47
        sv = xa.Survey([(i * 0.5, 5000 - 2.0 * i * 0.5 + (-5 if i % 2 else 5)) for i in range(401)], [], {})
        sd1 = 20 / (0.6745 * 6 ** 0.5)
        self.assertAlmostEqual(sv.noise(100, 120), sd1)
        self.assertAlmostEqual(sv.area(100, 120)[1], sd1 * (41 * 41 / 6 - 41) ** 0.5 * 0.5, places=6)
        self.assertEqual(sv.area(100, 120)[1], sv.area_sigma(100, 120))
