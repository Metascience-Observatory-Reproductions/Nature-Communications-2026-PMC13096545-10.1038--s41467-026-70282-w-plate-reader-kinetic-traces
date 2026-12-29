"""Compare the Source Data values with the published Figs. 5a, 5b, 5k, 6c and 6d.

Reads the article PDF (sources/s41467-026-70282-w.pdf, downloaded from nature.com; the figures
are vector graphics), source_data_kinetic_traces.csv and compare.csv (run replay.py first).

* Axis calibration: the tick marks are read from the PDF's vector paths (short black strokes on
  each axis). The tick labels are outlined glyphs in the PDF, so their values are transcribed
  below (Y_LABELS, X_LABELS) from the printed labels. Nothing is fitted to the data.
* Kinetic panels (5a, 5k, 6c): each group is one 73-vertex polyline (the mean trace, 0-360 min),
  followed in the PDF by its error-bar strokes. A vertex's height is the plotted mean; an error
  bar's length from the vertex is the plotted s.e.m. They are paired with the mean and s.e.m.
  of the three replicate columns in the file, read by read.
* Bar panels (5b, 6d): the filled circles are the plotted replicate values; the bar's visible
  end (outline plus half its stroke width) is the plotted mean; the error bar is the s.e.m.
* Agreement: a file value "has a mark" if the plotted mark lies within TOL (DeltaF/F0 units).
  Counts go to figure_comparison.csv, every mark to figure_points.csv.
* Images:
  - overlays/figure_<N>_replot.png (committed): the file's values replotted on the figure's own
    axis limits, group order and colours, with the positions measured from the published panel
    drawn as markers. No part of the published image is reproduced in them.
  - sources/overlays_local/figure_<N>_overlay.png (not committed: the article's licence,
    CC BY-NC-ND 4.0, does not allow sharing adapted material): the published panel, and the
    same panel with the file's values drawn on top in the figure's coordinates.
  Run with --ticks to add a short mark at every labelled tick to the local overlays (to check
  the calibration).
"""

import csv
import sys
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pymupdf

import fetch_sources

fetch_sources.fetch()   # downloads what this script reads into sources/, if it is not there

HERE = Path(__file__).resolve().parent
PDF = HERE / "sources" / "s41467-026-70282-w.pdf"
ZOOM = 6                     # pixels per PDF point in the local overlays
TOL = 0.002                  # DeltaF/F0 units (0.1 pt on these axes; drawing precision ~0.01 pt)
SHOW_TICKS = "--ticks" in sys.argv

BLACK, RED, GREEN, BLUE = "#000000", "#b6192a", "#00941e", "#0224c3"   # colours of the PDF paths
PDF_COLOURS = {(0.0, 0.0, 0.0): BLACK, (0.71, 0.1, 0.16): RED,
               (0.0, 0.58, 0.12): GREEN, (0.01, 0.14, 0.76): BLUE}

# box: where axes and marks are searched (PDF points); crop: the region shown in the images.
# Y_LABELS: the printed y tick labels, top to bottom. X_LABELS: printed x tick labels, left to
# right, in minutes ("3h" = 180, "6h" = 360); bar panels have one tick per group instead.
PANELS = {
    "5a": dict(kind="trace", page=8, sheet="Fig5a", box=(110, 60, 212, 175), crop=(82, 56, 282, 176),
               Y_LABELS=[0.5, 0.0, -0.5, -1.0], X_LABELS=[180, 360],
               groups=[("Control", BLACK, "Control"), ("a-MSH", RED, "+α-MSH"),
                       ("si-STIM1#1+a-MSH", GREEN, "si-Stim1#1+α-MSH"),
                       ("si-STIM1#2+a-MSH", BLUE, "si-Stim1#2+α-MSH")]),
    "5b": dict(kind="bar", page=8, sheet="Fig5b", box=(310, 60, 385, 152), crop=(286, 58, 386, 182),
               Y_LABELS=[0.0, -0.2, -0.4, -0.6, -0.8, -1.0],
               groups=[("Control", None, "si-NT, −"), ("a-MSH", None, "si-NT, +α-MSH"),
                       ("si-STIM1#1+a-MSH", None, "si-Stim1#1, +α-MSH"),
                       ("si-STIM1#2+a-MSH", None, "si-Stim1#2, +α-MSH")]),
    "5k": dict(kind="trace", page=8, sheet="Fig5k", box=(280, 550, 362, 650), crop=(236, 557, 446, 656),
               Y_LABELS=[0.5, 0.0, -0.5, -1.0], X_LABELS=[180, 360],
               groups=[("Control", BLACK, "Control"), ("a-MSH", RED, "+α-MSH"),
                       ("a-MSH+BAPTA-AM", GREEN, "+α-MSH/BAPTA-AM")]),
    "6c": dict(kind="trace", page=10, sheet="Fig6c", box=(128, 195, 245, 325), crop=(90, 194, 322, 326),
               Y_LABELS=[0.5, 0.0, -0.5, -1.0], X_LABELS=[180, 360],
               groups=[("Control", BLACK, "Control"), ("a-MSH", RED, "+α-MSH"),
                       ("oligomycin", GREEN, "+Oligomycin"),
                       ("a-MSH+oligomycin", BLUE, "+α-MSH/Oligomycin")]),
    "6d": dict(kind="bar", page=10, sheet="Fig6d", box=(395, 200, 482, 297), crop=(352, 196, 484, 324),
               Y_LABELS=[0.5, 0.0, -0.5, -1.0],
               groups=[("Control", None, "−/−"), ("a-MSH", None, "α-MSH"),
                       ("oligomycin", None, "Oligomycin"), ("a-MSH+oligomycin", None, "α-MSH+Oligomycin")]),
}
BAR_FILLS = ["#808080", "#b0b0b3", "#929292", "#dbdbdb"]   # the published bar fills, in group order


# ----------------------------------------------------------------------------- file values

def load_file():
    vals = defaultdict(dict)        # (sheet, group) -> {(rep, read): value}
    for r in csv.DictReader(open(HERE / "source_data_kinetic_traces.csv", encoding="utf-8")):
        vals[(r["sheet"], r["group"])][(int(r["replicate"]), int(r["time_min"]) // 5)] = float(r["value"])
    reproduced = set()              # (sheet, group, rep, read) with a generated value in compare.csv
    for r in csv.DictReader(open(HERE / "compare.csv", encoding="utf-8")):
        for k, v in r.items():
            if k.endswith("_generated") and v != "":
                sheet, rest = k[:-len("_generated")].split(" ", 1)
                group, rep = rest.rsplit(" ", 1)
                read = 36 if sheet in ("Fig5b", "Fig6d") else int(r["read"])
                if sheet in ("Fig5b", "Fig6d") and r["read"] != "36":
                    continue
                reproduced.add((sheet, group, int(rep), read))
    return vals, reproduced


# ----------------------------------------------------------------------------- PDF geometry

def segments(page, box, min_width=0.3):
    """Single straight black strokes inside box: (x0, y0, x1, y1, width, index)."""
    out = []
    for i, d in enumerate(page.get_drawings()):
        r = d["rect"]
        if d["type"] != "s" or len(d["items"]) != 1 or d["items"][0][0] != "l":
            continue
        if not (r.x0 >= box[0] and r.x1 <= box[2] and r.y0 >= box[1] and r.y1 <= box[3]):
            continue
        if tuple(round(c, 2) for c in d["color"]) != (0.0, 0.0, 0.0) or (d["width"] or 0) < min_width:
            continue
        a, b = d["items"][0][1], d["items"][0][2]
        out.append((a.x, a.y, b.x, b.y, d["width"], i))
    return out


def calibrate(page, p):
    segs = segments(page, p["box"])
    vert = [s for s in segs if abs(s[0] - s[2]) < 0.01]
    horiz = [s for s in segs if abs(s[1] - s[3]) < 0.01]
    yaxis = max(vert, key=lambda s: abs(s[3] - s[1]))
    ax_x = yaxis[0]
    ytk = sorted({round(s[1], 2) for s in horiz if abs(max(s[0], s[2]) - ax_x) < 0.05
                  and abs(s[2] - s[0]) < 5})
    assert len(ytk) == len(p["Y_LABELS"]), (p["sheet"], ytk)
    cal = dict(ax_x=ax_x, y_ticks=list(zip(p["Y_LABELS"], ytk)),
               y_top=min(yaxis[1], yaxis[3]), y_bottom=max(yaxis[1], yaxis[3]))
    (va, pa), (vb, pb) = cal["y_ticks"][0], cal["y_ticks"][-1]          # the two outermost ticks
    cal["y_scale"] = (vb - va) / (pb - pa)
    cal["y_res"] = max(abs(v - (va + (py - pa) * cal["y_scale"])) for v, py in cal["y_ticks"])
    if p["kind"] == "trace":
        xaxis = max(horiz, key=lambda s: abs(s[2] - s[0]))
        xtk = sorted(s[0] for s in vert if abs(min(s[1], s[3]) - xaxis[1]) < 0.05 and abs(s[3] - s[1]) < 3)
        assert len(xtk) == len(p["X_LABELS"]), (p["sheet"], xtk)
        cal["x_ticks"] = list(zip(p["X_LABELS"], xtk))
        (ma, qa), (mb, qb) = cal["x_ticks"]
        cal["x_scale"] = (mb - ma) / (qb - qa)                           # minutes per point
        cal["x_lim"] = tuple(ma + (q - qa) * cal["x_scale"] for q in (min(xaxis[0], xaxis[2]), max(xaxis[0], xaxis[2])))
    else:
        xtk = sorted(s[0] for s in vert if abs(min(s[1], s[3]) - cal["y_bottom"]) < 0.05 and abs(s[3] - s[1]) < 4)
        assert len(xtk) == len(p["groups"]), (p["sheet"], xtk)
        cal["group_x"] = xtk
    return cal


def y_val(cal, py):
    (va, pa) = cal["y_ticks"][0]
    return va + (py - pa) * cal["y_scale"]


def y_pt(cal, v):
    (va, pa) = cal["y_ticks"][0]
    return pa + (v - va) / cal["y_scale"]


def x_min(cal, px):
    (ma, qa) = cal["x_ticks"][0]
    return ma + (px - qa) * cal["x_scale"]


def x_pt(cal, m):
    (ma, qa) = cal["x_ticks"][0]
    return qa + (m - ma) / cal["x_scale"]


def trace_marks(page, p, cal):
    """{group: (vertices [(px, py)], sem bars {read: half-length in points})}"""
    draws = page.get_drawings()
    box = p["box"]
    lines = []
    for i, d in enumerate(draws):
        r = d["rect"]
        if (d["type"] == "s" and len(d["items"]) == 72 and r.x0 >= box[0] and r.x1 <= box[2]
                and r.y0 >= box[1] and r.y1 <= box[3]):
            lines.append((i, PDF_COLOURS[tuple(round(c, 2) for c in d["color"])]))
    by_colour = {c: g for g, c, _ in p["groups"]}
    out = {}
    for k, (i, colour) in enumerate(lines):
        d = draws[i]
        verts = [(d["items"][0][1].x, d["items"][0][1].y)] + [(it[2].x, it[2].y) for it in d["items"]]
        end = lines[k + 1][0] if k + 1 < len(lines) else len(draws)
        sem = {}
        for j in range(i + 1, end):            # the error bars drawn right after this trace
            e = draws[j]
            if e["type"] != "s" or len(e["items"]) != 1 or (e["width"] or 0) > 0.3:
                continue
            a, b = e["items"][0][1], e["items"][0][2]
            if abs(a.x - b.x) > 0.01:
                continue                        # caps
            read = int(np.argmin([abs(v[0] - a.x) for v in verts]))
            if abs(verts[read][0] - a.x) > 0.05:
                continue
            vy = verts[read][1]
            sem[read] = max(sem.get(read, 0), abs(a.y - vy), abs(b.y - vy))
        out[by_colour[colour]] = (verts, sem)
    return out


def bar_marks(page, p, cal):
    """{group: dict(dots=[(px, py)], bar=(x0, x1, end_py), err=(top, bottom) or None)}"""
    box = p["box"]
    zero = y_pt(cal, 0.0)
    gx = cal["group_x"]
    out = {g: dict(dots=[], bar=None, err=None) for g, _, _ in p["groups"]}
    names = [g for g, _, _ in p["groups"]]

    def group_of(x, tol):
        k = int(np.argmin([abs(x - q) for q in gx]))
        return names[k] if abs(x - gx[k]) <= tol else None

    for d in page.get_drawings():
        r = d["rect"]
        if not (r.x0 >= box[0] and r.x1 <= box[2] and r.y0 >= box[1] and r.y1 <= box[3]):
            continue
        kinds = [it[0] for it in d["items"]]
        if d["type"] == "f" and kinds == ["c"] * 4:                       # filled circle: a dot
            g = group_of((r.x0 + r.x1) / 2, 7)
            if g:
                out[g]["dots"].append(((r.x0 + r.x1) / 2, (r.y0 + r.y1) / 2))
        elif d["type"] == "s" and kinds == ["l"] * 3:                     # bar outline
            g = group_of((r.x0 + r.x1) / 2, 1)
            if g and r.x1 - r.x0 > 5 and min(abs(r.y0 - zero), abs(r.y1 - zero)) < 0.3:   # not a bracket
                half = d["width"] / 2
                end = r.y1 + half if abs(r.y0 - zero) < abs(r.y1 - zero) else r.y0 - half
                out[g]["bar"] = (r.x0, r.x1, end)
        elif d["type"] == "s" and kinds == ["l"]:
            a, b = d["items"][0][1], d["items"][0][2]
            if abs(a.x - b.x) < 0.01 and abs(max(a.y, b.y) - cal["y_bottom"]) > 0.05:
                g = group_of(a.x, 0.2)
                if g:                                                     # error bar
                    out[g]["err"] = (min(a.y, b.y), max(a.y, b.y))
    return out


# ----------------------------------------------------------------------------- comparison

def sem_of(x):
    return float(np.std(x, ddof=1) / np.sqrt(len(x)))


def compare_trace(key, p, cal, marks, vals, rep):
    pts, rows = [], []
    tot = dict(means=0, m_ok=0, m_rep=0, m_rep_ok=0, sem=0, s_ok=0, s_rep=0, s_rep_ok=0,
               verts=0, maxd=0.0, maxs=0.0, bars=0, no_bar=0)
    per_group = {}
    for g, colour, label in p["groups"]:
        verts, sem = marks[g]
        fv = vals[(p["sheet"], g)]
        reads = sorted({rd for _, rd in fv})
        tot["verts"] += len(verts)
        tot["bars"] += len(sem)
        stats = []
        for rd in reads:
            x = [fv[(r, rd)] for r in (1, 2, 3) if (r, rd) in fv]
            isrep = all((p["sheet"], g, r, rd) in rep for r in (1, 2, 3))
            m, s = float(np.mean(x)), sem_of(x)
            vx, vy = verts[rd]
            mv = y_val(cal, vy)
            ok = abs(mv - m) <= TOL
            tot["means"] += 1; tot["m_ok"] += ok
            tot["m_rep"] += isrep; tot["m_rep_ok"] += ok and isrep
            tot["maxd"] = max(tot["maxd"], abs(mv - m))
            ps = sem[rd] * abs(cal["y_scale"]) if rd in sem else None
            if rd > 0:
                tot["sem"] += 1
                # no bar drawn = a bar of length 0 (one Fig. 5k read, file s.e.m. 0.0003)
                sok = abs((ps or 0.0) - s) <= TOL
                tot["s_ok"] += sok; tot["s_rep"] += isrep; tot["s_rep_ok"] += sok and isrep
                tot["maxs"] = max(tot["maxs"], abs((ps or 0.0) - s))
                tot["no_bar"] += ps is None
            stats.append((rd, m, s, isrep, mv, ps))
            pts.append(dict(figure=key, group=g, mark="vertex (mean)", read=rd, minutes=f"{x_min(cal, vx):.2f}",
                            px=f"{vx:.2f}", py=f"{vy:.2f}", measured=f"{mv:.5f}", file=f"{m:.5f}",
                            diff=f"{mv - m:+.5f}", reproduced=int(isrep)))
            if ps is not None:
                pts.append(dict(figure=key, group=g, mark="error bar (s.e.m.)", read=rd,
                                minutes=f"{x_min(cal, vx):.2f}", px=f"{vx:.2f}", py=f"{vy:.2f}",
                                measured=f"{ps:.5f}", file=f"{s:.5f}", diff=f"{ps - s:+.5f}", reproduced=int(isrep)))
        per_group[g] = stats
    rows.append(dict(figure=key, sheet=p["sheet"], mark="mean trace vertices", plotted_marks=tot["verts"],
                     file_values=tot["means"], file_values_with_mark=tot["m_ok"],
                     reproduced_values=tot["m_rep"], reproduced_with_mark=tot["m_rep_ok"],
                     other_values=tot["means"] - tot["m_rep"], other_with_mark=tot["m_ok"] - tot["m_rep_ok"],
                     marks_without_file_value=tot["verts"] - tot["m_ok"], max_abs_diff=f"{tot['maxd']:.5f}",
                     tolerance=f"+-{TOL}"))
    rows.append(dict(figure=key, sheet=p["sheet"], mark="error bars (s.e.m.)", plotted_marks=tot["bars"],
                     file_values=tot["sem"], file_values_with_mark=tot["s_ok"],
                     reproduced_values=tot["s_rep"], reproduced_with_mark=tot["s_rep_ok"],
                     other_values=tot["sem"] - tot["s_rep"], other_with_mark=tot["s_ok"] - tot["s_rep_ok"],
                     marks_without_file_value=tot["bars"] + tot["no_bar"] - tot["s_ok"],
                     max_abs_diff=f"{tot['maxs']:.5f}",
                     tolerance=f"+-{TOL}"))
    return pts, rows, per_group


def compare_bar(key, p, cal, marks, vals, rep):
    pts = []
    t = dict(dots=0, d_file=0, d_ok=0, d_rep=0, d_rep_ok=0, maxd=0.0, bars_ok=0, maxb=0.0, err_ok=0, maxe=0.0)
    per_group = {}
    for g, _, label in p["groups"]:
        fv = vals[(p["sheet"], g)]
        x = [fv[(r, 36)] for r in (1, 2, 3)]
        isrep = [(p["sheet"], g, r, 36) in rep for r in (1, 2, 3)]
        mk = marks[g]
        dots = sorted(mk["dots"], key=lambda d: d[1])
        dv = [y_val(cal, d[1]) for d in dots]
        t["dots"] += len(dots); t["d_file"] += 3; t["d_rep"] += sum(isrep)
        used = set()
        for k, v in enumerate(x):                       # nearest unused dot of the same group
            cand = [j for j in range(len(dv)) if j not in used]
            j = min(cand, key=lambda j: abs(dv[j] - v))
            ok = abs(dv[j] - v) <= TOL
            if ok:
                used.add(j)
            t["d_ok"] += ok; t["d_rep_ok"] += ok and isrep[k]
            t["maxd"] = max(t["maxd"], abs(dv[j] - v))
            pts.append(dict(figure=key, group=g, mark=f"dot (replicate {k + 1})", read=36, minutes="180",
                            px=f"{dots[j][0]:.2f}", py=f"{dots[j][1]:.2f}", measured=f"{dv[j]:.5f}",
                            file=f"{v:.5f}", diff=f"{dv[j] - v:+.5f}", reproduced=int(isrep[k])))
        m, s = float(np.mean(x)), sem_of(x)
        bm = y_val(cal, mk["bar"][2])
        t["bars_ok"] += abs(bm - m) <= TOL; t["maxb"] = max(t["maxb"], abs(bm - m))
        pts.append(dict(figure=key, group=g, mark="bar end (mean)", read=36, minutes="180",
                        px=f"{(mk['bar'][0] + mk['bar'][1]) / 2:.2f}", py=f"{mk['bar'][2]:.2f}",
                        measured=f"{bm:.5f}", file=f"{m:.5f}", diff=f"{bm - m:+.5f}", reproduced=int(all(isrep))))
        es = (mk["err"][1] - mk["err"][0]) / 2 * abs(cal["y_scale"])
        t["err_ok"] += abs(es - s) <= TOL; t["maxe"] = max(t["maxe"], abs(es - s))
        pts.append(dict(figure=key, group=g, mark="error bar (s.e.m.)", read=36, minutes="180",
                        px=f"{cal['group_x'][[q for q, _, _ in p['groups']].index(g)]:.2f}",
                        py=f"{(mk['err'][0] + mk['err'][1]) / 2:.2f}", measured=f"{es:.5f}", file=f"{s:.5f}",
                        diff=f"{es - s:+.5f}", reproduced=int(all(isrep))))
        per_group[g] = dict(x=x, isrep=isrep, mean=m, sem=s, dots=dv, bar=bm, err=es)
    n = len(p["groups"])
    rows = [dict(figure=key, sheet=p["sheet"], mark="replicate dots", plotted_marks=t["dots"],
                 file_values=t["d_file"], file_values_with_mark=t["d_ok"],
                 reproduced_values=t["d_rep"], reproduced_with_mark=t["d_rep_ok"],
                 other_values=t["d_file"] - t["d_rep"], other_with_mark=t["d_ok"] - t["d_rep_ok"],
                 marks_without_file_value=t["dots"] - t["d_ok"], max_abs_diff=f"{t['maxd']:.5f}",
                 tolerance=f"+-{TOL}"),
            dict(figure=key, sheet=p["sheet"], mark="bar heights (mean)", plotted_marks=n, file_values=n,
                 file_values_with_mark=t["bars_ok"], reproduced_values="", reproduced_with_mark="",
                 other_values="", other_with_mark="", marks_without_file_value=n - t["bars_ok"],
                 max_abs_diff=f"{t['maxb']:.5f}", tolerance=f"+-{TOL}"),
            dict(figure=key, sheet=p["sheet"], mark="error bars (s.e.m.)", plotted_marks=n, file_values=n,
                 file_values_with_mark=t["err_ok"], reproduced_values="", reproduced_with_mark="",
                 other_values="", other_with_mark="", marks_without_file_value=n - t["err_ok"],
                 max_abs_diff=f"{t['maxe']:.5f}", tolerance=f"+-{TOL}")]
    return pts, rows, per_group


def title_line(key, rows):
    r = [x for x in rows if x["figure"] == key]
    if r[0]["mark"] == "mean trace vertices":
        return (f"Fig. {key}: {r[0]['file_values_with_mark']} of {r[0]['file_values']} plotted means and "
                f"{r[1]['file_values_with_mark']} of {r[1]['file_values']} error bars equal the "
                f"Source Data mean and s.e.m. (±{TOL})")
    return (f"Fig. {key}: {r[0]['file_values_with_mark']} of {r[0]['file_values']} dots, "
            f"{r[1]['file_values_with_mark']} of {r[1]['file_values']} bars and "
            f"{r[2]['file_values_with_mark']} of {r[2]['file_values']} error bars equal the Source Data (±{TOL})")


# ----------------------------------------------------------------------------- images

def draw_local(key, p, cal, per_group, rows, page, outdir):
    x0, y0, x1, y1 = p["crop"]
    pix = page.get_pixmap(matrix=pymupdf.Matrix(ZOOM, ZOOM), clip=pymupdf.Rect(x0, y0, x1, y1))
    img = np.frombuffer(pix.samples, dtype=np.uint8).reshape(pix.height, pix.width, pix.n)[..., :3]
    w, h = pix.width, pix.height
    fig, axes = plt.subplots(1, 2, figsize=(2 * w / 100, h / 100 + 0.9), dpi=100)
    for ax in axes:
        ax.imshow(img, extent=(x0, x1, y1, y0), interpolation="lanczos")
        ax.set_xlim(x0, x1); ax.set_ylim(y1, y0)
        ax.set_axis_off()
    ax = axes[1]
    if p["kind"] == "trace":
        for g, colour, label in p["groups"]:
            for rd, m, s, isrep, _, _ in per_group[g]:
                c = "red" if isrep else "blue"
                px, py = x_pt(cal, 5 * rd), y_pt(cal, m)
                ax.plot(px, py, "o", mfc="none", mec=c, ms=3.2, mew=0.8)
                if rd > 0:
                    for e in (m - s, m + s):
                        ax.plot([px - 0.35, px + 0.35], [y_pt(cal, e)] * 2, color=c, lw=0.8)
    else:
        for k, (g, _, _) in enumerate(p["groups"]):
            gx = cal["group_x"][k]
            d = per_group[g]
            for v, isrep in zip(d["x"], d["isrep"]):
                ax.plot([gx - 4, gx + 4], [y_pt(cal, v)] * 2, color="red" if isrep else "blue", lw=1.6)
            c = "red" if all(d["isrep"]) else "blue"
            ax.plot(gx + 5.5, y_pt(cal, d["mean"]), "o", mfc="none", mec=c, ms=7, mew=1.4)
            for e in (d["mean"] - d["sem"], d["mean"] + d["sem"]):
                ax.plot([gx + 3.5, gx + 7.5], [y_pt(cal, e)] * 2, color=c, lw=1.4)
            ax.plot([gx + 5.5] * 2, [y_pt(cal, d["mean"] - d["sem"]), y_pt(cal, d["mean"] + d["sem"])],
                    color=c, lw=0.8)
    if SHOW_TICKS:
        for v, _ in cal["y_ticks"]:
            ax.plot([cal["ax_x"] - 6, cal["ax_x"] - 1], [y_pt(cal, v)] * 2, color="magenta", lw=1)
        for m, _ in cal.get("x_ticks", []):
            ax.plot([x_pt(cal, m)] * 2, [y_pt(cal, 0) + 1, y_pt(cal, 0) + 5], color="magenta", lw=1)
    what = "mean (open circle) and ±s.e.m. (caps)" if p["kind"] == "trace" else \
        "replicate values (dashes), mean (circle), ±s.e.m. (caps)"
    ax.plot([], [], "o", mfc="none", mec="red", label=f"reproduced by replay.py: {what}")
    ax.plot([], [], "o", mfc="none", mec="blue", label="other Source Data cells")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, 0.0), fontsize=8, ncol=1, frameon=False)
    axes[0].set_title(f"Fig. {key} as published", fontsize=10)
    axes[1].set_title(f"with Source_data.xlsx sheet {p['sheet']} drawn on top", fontsize=10)
    fig.suptitle(title_line(key, rows), fontsize=10)
    fig.tight_layout()
    fig.savefig(outdir / f"figure_{key}_overlay.png")
    plt.close(fig)


def draw_replot(key, p, cal, per_group, rows, marks):
    fig, ax = plt.subplots(figsize=(6.6, 5.0), dpi=150)
    ylo, yhi = y_val(cal, cal["y_bottom"]), y_val(cal, cal["y_top"])
    if p["kind"] == "trace":
        for g, colour, label in p["groups"]:
            st = per_group[g]
            t = np.array([5 * s[0] for s in st]); m = np.array([s[1] for s in st]); e = np.array([s[2] for s in st])
            ax.errorbar(t, m, yerr=e, color=colour, lw=0.9, elinewidth=0.5, capsize=1.2,
                        label=f"{label}: file mean ± s.e.m.")
            verts, sem = marks[g]
            ax.plot([x_min(cal, v[0]) for v in verts], [y_val(cal, v[1]) for v in verts], "o", mfc="none",
                    mec=colour, ms=2.6, mew=0.6)
        ax.plot([], [], "o", mfc="none", mec="0.3", ms=4, label="vertex measured on the published panel")
        ax.set_xlim(*cal["x_lim"])
        ax.set_xticks([m for m, _ in cal["x_ticks"]], [f"{m // 60}h" for m, _ in cal["x_ticks"]])
        ax.set_xlabel("time")
        ax.legend(fontsize=7, loc="upper center", bbox_to_anchor=(0.5, -0.16), ncol=2, frameon=False)
    else:
        n = len(p["groups"])
        for k, (g, _, label) in enumerate(p["groups"]):
            d = per_group[g]
            ax.bar(k, d["mean"], width=0.64, color=BAR_FILLS[k], edgecolor="black", lw=0.6,
                   label="file mean ± s.e.m." if k == 0 else None)
            ax.errorbar(k, d["mean"], yerr=d["sem"], color="black", capsize=4, lw=0.8)
            for j, v in enumerate(d["x"]):
                ax.plot([k - 0.24, k + 0.24], [v, v], color="black", lw=1.3,
                        label="file replicate values" if k == 0 and j == 0 else None)
            mk = marks[g]
            ax.plot([k - 0.3, k + 0.3], [d["bar"]] * 2, color="red", lw=1.4,
                    label="bar end measured on the published panel" if k == 0 else None)
            for j, e in enumerate((d["bar"] - d["err"], d["bar"] + d["err"])):
                ax.plot([k - 0.06, k + 0.06], [e, e], color="red", lw=2.2,
                        label="error-bar ends measured on the published panel" if k == 0 and j == 0 else None)
            gx = cal["group_x"][k]
            dx = [(q[0] - gx) / (cal["group_x"][1] - cal["group_x"][0]) for q in mk["dots"]]
            ax.plot(k + np.array(dx), d["dots"], "x", color="red", ms=6, mew=1.3,
                    label="dot measured on the published panel" if k == 0 else None)
        ax.set_xticks(range(n), [lab for _, _, lab in p["groups"]], fontsize=7)
        ax.set_xlim(-0.6, n - 0.4)
        ax.axhline(0, color="black", lw=0.6)
        ax.legend(fontsize=7, loc="upper center", bbox_to_anchor=(0.5, -0.1), ncol=2, frameon=False)
    ax.set_ylim(ylo, yhi)
    ax.set_yticks([v for v, _ in cal["y_ticks"]])
    ax.set_ylabel("ΔF/F₀" if p["kind"] == "trace" else "ΔF/F₀ at 3h")
    ax.set_title(title_line(key, rows).replace(" equal", "\nequal") + f"; replotted from Source_data.xlsx sheet {p['sheet']}",
                 fontsize=8.5)
    ax.grid(alpha=0.2)
    fig.tight_layout()
    fig.savefig(HERE / "overlays" / f"figure_{key}_replot.png")
    plt.close(fig)


def main():
    vals, rep = load_file()
    doc = pymupdf.open(PDF)
    (HERE / "overlays").mkdir(exist_ok=True)
    local = HERE / "sources" / "overlays_local"
    local.mkdir(exist_ok=True)
    all_pts, all_rows = [], []
    for key, p in PANELS.items():
        page = doc[p["page"]]
        cal = calibrate(page, p)
        print(f"Fig. {key}: y ticks {cal['y_ticks']} (largest tick residual {cal['y_res']:.2g})"
              + (f"; x ticks {cal['x_ticks']}" if "x_ticks" in cal else f"; group x {cal['group_x']}"))
        if p["kind"] == "trace":
            marks = trace_marks(page, p, cal)
            pts, rows, per_group = compare_trace(key, p, cal, marks, vals, rep)
        else:
            marks = bar_marks(page, p, cal)
            pts, rows, per_group = compare_bar(key, p, cal, marks, vals, rep)
        all_pts += pts
        all_rows += rows
        draw_local(key, p, cal, per_group, rows, page, local)
        draw_replot(key, p, cal, per_group, rows, marks)
    with open(HERE / "figure_points.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, list(all_pts[0]))
        w.writeheader()
        w.writerows(all_pts)
    with open(HERE / "figure_comparison.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, list(all_rows[0]))
        w.writeheader()
        w.writerows(all_rows)
    for r in all_rows:
        print(f"Fig. {r['figure']} {r['mark']}: {r['file_values_with_mark']} of {r['file_values']} file values "
              f"have a plotted mark within {r['tolerance']} (largest difference {r['max_abs_diff']}); "
              f"{r['plotted_marks']} marks, {r['marks_without_file_value']} without a file value")


if __name__ == "__main__":
    main()
