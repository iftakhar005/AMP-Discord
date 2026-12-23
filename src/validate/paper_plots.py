"""Two plain vector figures for the bound-substitution paper, written as SVG with no plotting library.

Figure 1  qmap_test_targets.svg
    Histogram of QMAP's released test labels (uM, log10 axis, bins 0.02 wide), stacked: labels whose
    (peptide, species) holds only ">X" rows in our DBAASP snapshot (bound-derived, dark) on top of the rest
    (value-derived, light). The sixteen fixed round ceilings of qmap_label_values.CEILINGS are marked.
    Population  QMAP labels in any of the five test splits, joined to our DBAASP snapshot
                (qmap_label_audit join), classes pure_bound and values_only/coexisting/bound_and_higher_values.
                Excluded: no_mic_row, sequence_differs (not classified), as in qmap_label_values.
    Join key    (DBAASP numeric id, sequence check, canonical species).
    Value       released consensus label in uM (third element of [min, max, mean]), 4 significant figures.
    The groups, their sizes and the on-ceiling counts are asserted equal to qmap_label_values.json.

Figure 2  uniform_window_sweep.svg
    One panel per source of the uniform run (uniform_bound_match.json, notes 39h): the match rate of
    pure-bound pairs at +-0.1%, +-1%, +-5% and +-11% (solid), with the permutation-null mean (dashed) and 97.5th
    percentile (dotted) of the same windows. Nothing is recomputed: rates, n and nulls are read from the artefact,
    whose commit and SHA-256 are recorded here.

Both figures and their data are written to outputs/figures/paper/ and outputs/tables/ref3_orgmap/paper_plots.json
(stamped). SVG output is deterministic: no timestamps, fixed number formatting.

    .venv\\Scripts\\python.exe -m src.validate.paper_plots
"""

from __future__ import annotations

import hashlib
import json
import math
from collections import Counter, defaultdict
from xml.sax.saxutils import escape

from ..utils.atomic import atomic_open
from ..utils.config import resolve_path
from ..utils.provenance import require_fixed_map, stamped

TABLES = resolve_path("tables") / "ref3_orgmap"
FIGS = resolve_path("figures") / "paper"
BIN = 0.02                      # histogram bin width, log10 uM
X_MIN_LOG10 = -2.0              # drawn range starts at 0.01 uM; labels below are counted and stated
DARK, LIGHT, GREY = "#222222", "#c4c4c4", "#777777"
FONT = "Helvetica, Arial, sans-serif"


# ------------------------------------------------------------------ tiny SVG writer
class Svg:
    def __init__(self, w, h, title, desc):
        self.w, self.h, self.parts = w, h, []
        self.head = (f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}" '
                     f'font-family="{FONT}">\n<title>{escape(title)}</title>\n<desc>{escape(desc)}</desc>\n'
                     f'<rect width="{w}" height="{h}" fill="#ffffff"/>')

    @staticmethod
    def f(x):
        return f"{x:.2f}".rstrip("0").rstrip(".")

    def line(self, x1, y1, x2, y2, stroke=DARK, sw=1, dash=None):
        d = f' stroke-dasharray="{dash}"' if dash else ""
        self.parts.append(f'<line x1="{self.f(x1)}" y1="{self.f(y1)}" x2="{self.f(x2)}" y2="{self.f(y2)}" '
                          f'stroke="{stroke}" stroke-width="{sw}"{d}/>')

    def rect(self, x, y, w, h, fill, stroke=None, sw=1):
        s = f' stroke="{stroke}" stroke-width="{sw}"' if stroke else ""
        self.parts.append(f'<rect x="{self.f(x)}" y="{self.f(y)}" width="{self.f(w)}" height="{self.f(h)}" '
                          f'fill="{fill}"{s} shape-rendering="crispEdges"/>')

    def poly(self, pts, stroke=DARK, sw=1.5, dash=None):
        d = f' stroke-dasharray="{dash}"' if dash else ""
        p = " ".join(f"{self.f(x)},{self.f(y)}" for x, y in pts)
        self.parts.append(f'<polyline points="{p}" fill="none" stroke="{stroke}" stroke-width="{sw}"{d}/>')

    def dot(self, x, y, r=3, fill=DARK):
        self.parts.append(f'<circle cx="{self.f(x)}" cy="{self.f(y)}" r="{r}" fill="{fill}"/>')

    def text(self, x, y, s, size=11, anchor="start", rot=None, fill=DARK, weight=None):
        t = f' transform="rotate({rot} {self.f(x)} {self.f(y)})"' if rot is not None else ""
        w = f' font-weight="{weight}"' if weight else ""
        self.parts.append(f'<text x="{self.f(x)}" y="{self.f(y)}" font-size="{size}" text-anchor="{anchor}" '
                          f'fill="{fill}"{w}{t}>{escape(s)}</text>')

    def render(self):
        return self.head + "\n" + "\n".join(self.parts) + "\n</svg>\n"


def nice_step(top, target=5):
    raw = top / target
    mag = 10 ** math.floor(math.log10(raw))
    for m in (1, 2, 5, 10):
        if raw <= m * mag:
            return m * mag


# ------------------------------------------------------------------ figure 1
def collect_test_labels():
    """-> (values by group, class counts). Same grouping and population as qmap_label_values.main (test scope)."""
    from .qmap_label_audit import classify, load_qmap, load_snapshot
    from .qmap_label_values import VALUE_DERIVED, sig
    q, splits = load_qmap()
    ours = load_snapshot()
    vals = {"bound_derived": [], "value_derived": []}
    n_cls = Counter()
    for e in q:
        if e["id"] not in splits:
            continue
        mine = ours.get(e["id"])
        for sp, lab in (e.get("targets") or {}).items():
            k = classify(mine, e["sequence"], sp)
            n_cls[k] += 1
            if k == "pure_bound":
                vals["bound_derived"].append(sig(float(lab[2])))
            elif k in VALUE_DERIVED:
                vals["value_derived"].append(sig(float(lab[2])))
    return vals, n_cls


def histogram_figure(vals, n_cls, ceilings, joined):
    allv = vals["bound_derived"] + vals["value_derived"]
    assert all(v > 0 for v in allv)
    lo = max(X_MIN_LOG10, math.floor(math.log10(min(allv)) / BIN + 1e-9) * BIN)
    hi = (math.floor(math.log10(max(allv)) / BIN + 1e-9) + 1) * BIN
    nb = int(round((hi - lo) / BIN))
    count = {g: [0] * nb for g in vals}
    below = {g: 0 for g in vals}        # labels under the drawn range: counted, not drawn
    for g, vs in vals.items():
        for v in vs:
            i = int(math.floor((math.log10(v) - lo) / BIN + 1e-9))
            if i < 0:
                below[g] += 1
            else:
                count[g][min(nb - 1, i)] += 1
    n_below = sum(below.values())
    stack = [count["bound_derived"][i] + count["value_derived"][i] for i in range(nb)]
    top = max(stack)
    step = nice_step(top)
    ytop = math.ceil(top / step) * step

    W, H, L, R, T, B = 900, 470, 74, 24, 92, 66
    pw, ph = W - L - R, H - T - B
    xs = lambda lg: L + (lg - lo) / (hi - lo) * pw
    ys = lambda c: T + ph - c / ytop * ph
    s = Svg(W, H, "QMAP test-split labels, histogram on a log10 axis, round ceilings marked",
            f"{len(allv)} released test labels in uM, bins {BIN} wide in log10; "
            f"{len(vals['bound_derived'])} bound-derived (dark), {len(vals['value_derived'])} value-derived (light).")
    # grid and y axis
    c = 0
    while c <= ytop + 1e-9:
        s.line(L, ys(c), W - R, ys(c), stroke="#e4e4e4", sw=0.7)
        s.text(L - 7, ys(c) + 3.5, f"{int(c):,}", 10.5, "end")
        c += step
    # ceiling markers: dotted guide + rotated label; ceilings within 0.03 log10 share a label
    groups, cur = [], []
    for ce in sorted(ceilings):
        if cur and math.log10(ce) - math.log10(cur[-1]) < 0.03:
            cur.append(ce)
        else:
            if cur:
                groups.append(cur)
            cur = [ce]
    groups.append(cur)
    for g in groups:
        for ce in g:
            s.line(xs(math.log10(ce)), T - 6, xs(math.log10(ce)), T + ph, stroke=GREY, sw=0.7, dash="2 3")
        label = "/".join(f"{int(ce):d}" for ce in g)
        s.text(xs(math.log10(g[0])) + 3.5, T - 10, label, 10, "start", rot=-90)
    # bars
    for i in range(nb):
        x0 = xs(lo + i * BIN)
        w = xs(lo + (i + 1) * BIN) - x0
        v, b = count["value_derived"][i], count["bound_derived"][i]
        if v:
            s.rect(x0, ys(v), w, ys(0) - ys(v), LIGHT)
        if b:
            s.rect(x0, ys(v + b), w, ys(v) - ys(v + b), DARK)
    # axes
    s.line(L, T + ph, W - R, T + ph, sw=1)
    s.line(L, T, L, T + ph, sw=1)
    k = math.ceil(lo)
    while k <= hi + 1e-9:
        s.line(xs(k), T + ph, xs(k), T + ph + 5)
        s.text(xs(k), T + ph + 19, f"{10 ** k:g}", 11, "middle")
        k += 1
    s.text(L + pw / 2, H - 22, "released label, \u00b5M (log scale; bins 0.02 wide in log\u2081\u2080)", 11.5, "middle")
    s.text(18, T + ph / 2, "labels per bin", 11.5, "middle", rot=-90)
    s.text(L, 16, f"QMAP test-split labels: {len(allv):,} of the {joined:,} joined test labels "
                  f"({n_cls['no_mic_row']} with no MIC row for the species excluded)", 13, weight="bold")
    note = "Dotted lines: the sixteen fixed round ceilings (10 to 1024 \u00b5M)."
    if n_below:
        note += f" {n_below} labels below {10 ** lo:g} \u00b5M are counted in n but not drawn."
    s.text(L, 32, note, 10.5, fill=GREY)
    # legend (left, where the axis is empty)
    lx, ly = L + 12, T + 14
    s.rect(lx, ly - 9, 11, 11, DARK)
    s.text(lx + 17, ly, f"bound-derived (only \u201c>X\u201d rows), n = {len(vals['bound_derived']):,}", 10.5)
    s.rect(lx, ly + 10, 11, 11, LIGHT)
    s.text(lx + 17, ly + 19, f"value-derived, n = {len(vals['value_derived']):,}", 10.5)
    return s.render(), {"lo_log10": lo, "hi_log10": hi, "bin_width_log10": BIN, "n_bins": nb,
                        "bound_derived_counts": count["bound_derived"], "value_derived_counts": count["value_derived"],
                        "max_stacked_bin": top,
                        "labels_below_drawn_range": below, "drawn_range_starts_uM": 10 ** lo}


# ------------------------------------------------------------------ figure 2
def sweep_figure(art):
    srcs = art["sources"]
    tols = ["0.001", "0.01", "0.05", "0.11"]
    PW, PH, ML, MT = 232, 150, 58, 92
    GX, GY = 28, 80
    W = 4 * PW + 3 * GX + ML + 20
    H = 2 * PH + GY + MT + 50
    s = Svg(W, H, "Match rate of pure-bound pairs across four tolerance windows, seven sources, with permutation nulls",
            "Observed rate (solid), null mean (dashed), null 97.5th percentile (dotted); windows +-0.1%, 1%, 5%, 11%.")
    s.text(ML, 20, "Stored value against \u201c>X\u201d bound: match rate by tolerance window, uniform rule", 13, weight="bold")
    s.text(ML, 36, "Pure-bound (sequence, species) pairs held by each source; \u00b5M; any stored value against any bound.",
           10.5, fill=GREY)
    xlo, xhi = math.log10(0.0008), math.log10(0.14)
    series = []
    for i, src in enumerate(srcs):
        col, row = i % 4, i // 4
        x0 = ML + col * (PW + GX)
        y0 = MT + row * (PH + GY)
        xs = lambda t: x0 + (math.log10(t) - xlo) / (xhi - xlo) * PW
        ys = lambda r: y0 + PH - r * PH
        w = src["windows"]
        for yv in (0, .25, .5, .75, 1.0):
            s.line(x0, ys(yv), x0 + PW, ys(yv), stroke="#e4e4e4", sw=0.7)
            if col == 0:
                s.text(x0 - 6, ys(yv) + 3.5, f"{int(yv * 100)}%", 10, "end")
        s.line(x0, y0 + PH, x0 + PW, y0 + PH)
        s.line(x0, y0, x0, y0 + PH)
        for t in tols:
            s.line(xs(float(t)), y0 + PH, xs(float(t)), y0 + PH + 4)
            s.text(xs(float(t)), y0 + PH + 16, f"\u00b1{float(t) * 100:g}%", 9.5, "middle")
        obs = [(xs(float(t)), ys(w[t]["rate"])) for t in tols]
        nm = [(xs(float(t)), ys(w[t]["null_rate_mean"])) for t in tols]
        n975 = [(xs(float(t)), ys(w[t]["null_rate_p97.5"])) for t in tols]
        s.poly(n975, stroke=GREY, sw=1.2, dash="1.5 3")
        s.poly(nm, stroke=GREY, sw=1.2, dash="5 3")
        s.poly(obs, stroke=DARK, sw=1.6)
        for x, y in obs:
            s.dot(x, y, 2.8)
        # title: two lines, broken at a space near 30 characters
        name = src["source"]
        if len(name) > 32:
            cut = name.rfind(" ", 0, 32)
            l1, l2 = name[:cut], name[cut + 1:]
        else:
            l1, l2 = name, ""
        s.text(x0, y0 - 24, l1, 10.5, weight="bold")
        if l2:
            s.text(x0, y0 - 12, l2, 10.5, weight="bold")
        s.text(x0 + PW / 2, y0 + PH + 31, f"n = {w['0.05']['n']:,} pairs at \u00b15%", 9.5, "middle", fill=GREY)
        series.append({"source": name, "n_by_window": {t: w[t]["n"] for t in tols},
                       "rate": {t: w[t]["rate"] for t in tols},
                       "null_mean": {t: w[t]["null_rate_mean"] for t in tols},
                       "null_p97.5": {t: w[t]["null_rate_p97.5"] for t in tols}})
    # key in the eighth cell
    kx, ky = ML + 3 * (PW + GX), MT + PH + GY + 20
    s.text(kx, ky, "Key", 11, weight="bold")
    s.poly([(kx, ky + 20), (kx + 34, ky + 20)], stroke=DARK, sw=1.6)
    s.dot(kx + 17, ky + 20, 2.8)
    s.text(kx + 42, ky + 24, "observed match rate", 10.5)
    s.poly([(kx, ky + 40), (kx + 34, ky + 40)], stroke=GREY, sw=1.2, dash="5 3")
    s.text(kx + 42, ky + 44, "permutation null, mean", 10.5)
    s.poly([(kx, ky + 60), (kx + 34, ky + 60)], stroke=GREY, sw=1.2, dash="1.5 3")
    s.text(kx + 42, ky + 64, "permutation null, 97.5th percentile", 10.5)
    for k, line in enumerate(("Null: stored-value lists shuffled among",
                              f"the same pairs, {art['sources'][0]['windows']['0.05']['draws']:,} draws,",
                              "same windows. Horizontal axis is log-scaled.")):
        s.text(kx, ky + 86 + 13 * k, line, 9.5, fill=GREY)
    return s.render(), series


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    from .recompute_orgmap import patch
    patch()
    require_fixed_map(__name__)
    from .qmap_label_values import CEILINGS

    vals, n_cls = collect_test_labels()
    ref = json.loads((TABLES / "qmap_label_values.json").read_text(encoding="utf-8"))
    tab = ref["released_label_concentration"]
    assert len(vals["bound_derived"]) == tab["test|bound_derived|any"]["n"] == n_cls["pure_bound"] == 8405
    assert len(vals["value_derived"]) == tab["test|value_derived|any"]["n"]
    on_b = sum(1 for v in vals["bound_derived"] if v in CEILINGS)
    on_v = sum(1 for v in vals["value_derived"] if v in CEILINGS)
    assert on_b == tab["test|bound_derived|any"]["on_fixed_ceiling_set"]
    assert on_v == tab["test|value_derived|any"]["on_fixed_ceiling_set"]
    aud = json.loads((TABLES / "qmap_label_audit.json").read_text(encoding="utf-8"))
    joined = aud["test_split_joined"]
    n_plot = len(vals["bound_derived"]) + len(vals["value_derived"])
    # Reconciliation, asserted: test labels -> joined (sequence matches) -> plotted (has a MIC row for the species).
    assert aud["test_split_labels"] == sum(n_cls.values())
    assert joined == aud["test_split_labels"] - n_cls["sequence_differs"]
    assert n_plot == joined - n_cls["no_mic_row"]
    svg1, hist = histogram_figure(vals, n_cls, CEILINGS, joined)

    ua = TABLES / "uniform_bound_match.json"
    art = json.loads(ua.read_text(encoding="utf-8"))
    assert art["provenance"].get("git_dirty") is False and art["provenance"].get("fixed_organism_map") is True
    svg2, series = sweep_figure(art)

    FIGS.mkdir(parents=True, exist_ok=True)
    files = {}
    for name, svg in (("qmap_test_targets.svg", svg1), ("uniform_window_sweep.svg", svg2)):
        with atomic_open(FIGS / name) as fh:
            fh.write(svg)
        files[name] = {"sha256": sha(FIGS / name), "bytes": (FIGS / name).stat().st_size}

    allr = [x["rate"][t] for x in series for t in x["rate"]]
    summary = {
        "histogram": {
            "population": "QMAP released labels in any of the five test splits, joined to our DBAASP snapshot "
                          "(qmap_label_audit join); classes pure_bound (bound-derived) and values_only, coexisting, "
                          "bound_and_higher_values (value-derived); no_mic_row and sequence_differs excluded",
            "join_key": "(DBAASP numeric id, sequence check, canonical species)",
            "value": "released consensus label in uM, 4 significant figures",
            "reconciliation": {
                "test_split_labels": aud["test_split_labels"], "less_sequence_differs": n_cls["sequence_differs"],
                "test_split_joined": joined, "less_no_mic_row": n_cls["no_mic_row"], "plotted": n_plot,
                "below_drawn_range_is_inside_plotted_and_joined": sum(hist["labels_below_drawn_range"].values()),
                "drawn_in_bars": n_plot - sum(hist["labels_below_drawn_range"].values())},
            "n_labels_plotted": n_plot,
            "n_bound_derived": len(vals["bound_derived"]),
            "n_value_derived": len(vals["value_derived"]),
            "test_class_counts": dict(n_cls),
            "ceilings_marked": list(CEILINGS),
            "bound_derived_on_ceiling_set": on_b, "value_derived_on_ceiling_set": on_v,
            "agrees_with_qmap_label_values_json": True, **hist},
        "sweep": {
            "population": "DBAASP pure-bound (sequence, canonical species) pairs held by each source "
                          "(uniform_bound_match.json, notes 39h)",
            "join_key": "(UPPER sequence, canonical species)",
            "read_from": {"artefact": "uniform_bound_match.json", "sha256": sha(ua),
                          "artefact_git_commit": art["provenance"].get("git_commit"),
                          "note": "values are read, not recomputed"},
            "n_panels": len(series), "n_points": sum(len(x["rate"]) for x in series),
            "min_observed_rate_over_all_points": min(allr),
            "max_null_p97_5_over_all_points": max(v for x in series for v in x["null_p97.5"].values()),
            "series": series},
        "files": files,
    }
    with atomic_open(TABLES / "paper_plots.json") as fh:
        json.dump(stamped(summary), fh, indent=2, ensure_ascii=False)
    print(f"histogram: n={summary['histogram']['n_labels_plotted']:,} bound={len(vals['bound_derived']):,} "
          f"value={len(vals['value_derived']):,}; on ceiling set bound={on_b:,} value={on_v:,}")
    print(f"sweep: {len(series)} panels, min observed rate {min(allr):.4f}, "
          f"max null p97.5 {summary['sweep']['max_null_p97_5_over_all_points']:.4f}")
    for k, v in files.items():
        print(k, v["bytes"], v["sha256"][:16])


if __name__ == "__main__":
    main()
