import json
import math
import string
import sys
from pathlib import Path

import numpy as np
from input_data import load
from reportlab.lib import colors
from reportlab.lib.units import mm
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfgen import canvas

# The default follows the current captions. --legend is retained for earlier commands.
if len(sys.argv) not in (2, 3) or (
    len(sys.argv) == 3 and sys.argv[2] not in ("--legend", "--all-points")
):
    raise SystemExit("Usage: python figures.py INPUT.csv [--legend | --all-points]")
hide_outliers = "--all-points" not in sys.argv[2:]
rows, digest = load()
report = json.loads(Path("models.json").read_text(encoding="utf8"))
if report.get("schema") != "braincomms-2" or report.get("digest") != digest:
    raise ValueError("Input or model version mismatch. Run analysis.py on this file first.")
demo = report["synthetic_demo"] or Path(sys.argv[1]).name.lower() == "synthetic.csv"
CORRELATIONS, VOLUMES, ASYMMETRIES = [report[k] for k in ["correlation", "volumes", "asymmetry"]]
OUT = Path("plots" if hide_outliers else "plots_all_points")
OUT.mkdir(exist_ok=True)
fog = [r for r in rows if r["GROUP"] == 1]
audit = {"synthetic_demo": demo, "outliers_hidden": hide_outliers, "summaries": []}
pdfmetrics.registerFontFamily("Helvetica", normal="Helvetica", bold="Helvetica-Bold")
INK = colors.HexColor("#243341")
GRID = colors.HexColor("#e1e5e9")
ORANGE = colors.HexColor("#c85a11")
BLUE = colors.HexColor("#0072b2")
GREY = colors.HexColor("#6d7781")
PURPLE = colors.HexColor("#7d3c98")
GROUPS = [
    (1, "FOG+", ORANGE, "circle"),
    (2, "FOG-", BLUE, "square"),
    (3, "Control", GREY, "triangle"),
]
WIDTH = 170 * mm
HEIGHT = 193 * mm


def rank(a):
    a = np.asarray(a, float)
    order = np.argsort(a, kind="stable")
    r = np.empty(len(a), float)
    i = 0
    while i < len(a):
        j = i + 1
        while j < len(a) and a[order[j]] == a[order[i]]:
            j += 1
        r[order[i:j]] = (i + 1 + j) / 2
        i = j
    return r


control = np.column_stack(
    [np.ones(len(fog)), rank([r["AGE"] for r in fog]), rank([r["ICV"] for r in fog])]
)
freezing_rank = rank([r["FOG DEGREE"] for r in fog])
freezing_residual = (
    freezing_rank - control @ np.linalg.lstsq(control, freezing_rank, rcond=None)[0]
)
CORR = {r["measure"]: r for r in CORRELATIONS["results"]}
VOL = {r["label"]: r for r in VOLUMES["results"]}
ASYM = {r["measure"]: r for r in ASYMMETRIES["results"]}


def bh(values):
    values = np.asarray(values, float)
    order = np.argsort(values)
    q = np.empty(len(values))
    ordered = np.minimum.accumulate(
        (values[order] * len(values) / np.arange(1, len(values) + 1))[::-1]
    )[::-1]
    q[order] = np.minimum(ordered, 1)
    return q


for r, q in zip(ASYMMETRIES["results"], bh([r["p_omnibus"] for r in ASYMMETRIES["results"]])):
    assert np.isclose(r["q_bh"], q, atol=1e-12)
for r, q in zip(VOLUMES["results"], bh([r["p_omnibus"] for r in VOLUMES["results"]])):
    assert np.isclose(r["q_bh"], q, atol=1e-12)
for field, adj in [("p", "q"), ("kendall_p", "kendall_q")]:
    qvalues = bh([rec[field] for rec in CORRELATIONS["results"]])
    assert np.allclose(qvalues, [rec[adj] for rec in CORRELATIONS["results"]], atol=1e-12)
for name, r in CORR.items():
    raw = np.array([z[r["source_column"]] for z in fog])
    ranked = rank(raw)
    residual = ranked - control @ np.linalg.lstsq(control, ranked, rcond=None)[0]
    assert np.isclose(float(np.corrcoef(freezing_residual, residual)[0, 1]), r["rho"], atol=1e-11)
    r["plot_y"] = residual


def txt(c, x, y, text, size=8.5, bold=False, align="left", color=INK):
    c.setFillColor(color)
    c.setFont("Helvetica-Bold" if bold else "Helvetica", size)
    getattr(
        c, {"left": "drawString", "center": "drawCentredString", "right": "drawRightString"}[align]
    )(x, y, str(text))


def qstr(v):
    return "<0.001" if v < 0.001 else "=" + format(v, ".3f")


def fmt(v, step=None):
    if abs(v) < 1e-12:
        v = 0.0
    if step is not None:
        digs = max(
            0,
            int(math.ceil(-math.log10(abs(step))))
            + (1 if abs(step) / (10 ** math.floor(math.log10(abs(step)))) == 2.5 else 0),
        )
        return ("{:." + str(min(5, digs)) + "f}").format(v)
    return format(v, ".3g")


def limits(a, nonnegative=False):
    lo = float(np.min(a))
    hi = float(np.max(a))
    span = hi - lo or max(abs(hi), 1)
    low = lo - span * 0.07
    high = hi + span * 0.10
    if nonnegative and lo >= 0:
        low = max(0, low)
    return low, high


def ticks(lo, hi, target=4):
    raw = (hi - lo) / target
    base = 10 ** math.floor(math.log10(raw))
    normal = raw / base
    step = min([1, 2, 2.5, 5, 10], key=lambda x: abs(x - normal)) * base
    start = math.ceil(lo / step - 1e-10) * step
    vals = np.arange(start, hi + step * 1e-6, step)
    return [float(v) for v in vals], step


def frame(c, rect, xlim, ylim, xlabel, ylabel, xticks=None, grid=True):
    x, y, w, h = rect
    xx = lambda v: x + (float(v) - xlim[0]) / (xlim[1] - xlim[0]) * w
    yy = lambda v: y + (float(v) - ylim[0]) / (ylim[1] - ylim[0]) * h
    yt, ys = ticks(*ylim)
    for v in yt:
        py = yy(v)
        if grid:
            c.setStrokeColor(GRID)
            c.setLineWidth(0.5)
            c.line(x, py, x + w, py)
        txt(c, x - 4, py - 2.8, fmt(v, ys), 7.5, align="right")
    if xticks is None:
        xt, xs = ticks(*xlim)
        for v in xt:
            px = xx(v)
            txt(c, px, y - 12, fmt(v, xs), 7.5, align="center")
    else:
        for v, label in xticks:
            lines = label.split("\n")
            for j, line in enumerate(lines):
                txt(c, xx(v), y - 12 - 9 * j, line, 7.7, align="center")
    c.setLineWidth(0.65)
    c.setStrokeColor(INK)
    c.line(x, y, x, y + h)
    c.line(x, y, x + w, y)
    if xlabel:
        txt(c, x + w / 2, y - 31, xlabel, 8.1, align="center")
    if ylabel:
        c.saveState()
        c.translate(x - 34, y + h / 2)
        c.rotate(90)
        txt(c, 0, 0, ylabel, 8.1, align="center")
        c.restoreState()
    return xx, yy


def dot(c, x, y, color, shape="circle", size=4.9, alpha=0.75):
    c.saveState()
    c.setFillColor(color)
    c.setStrokeColor(colors.white)
    c.setLineWidth(0.5)
    c.setFillAlpha(alpha)
    if shape == "circle":
        c.circle(x, y, size / 2, stroke=1, fill=1)
    elif shape == "square":
        c.rect(x - size / 2, y - size / 2, size, size, stroke=1, fill=1)
    else:
        p = c.beginPath()
        p.moveTo(x, y + size * 0.57)
        p.lineTo(x - size * 0.55, y - size * 0.4)
        p.lineTo(x + size * 0.55, y - size * 0.4)
        p.close()
        c.drawPath(p, stroke=1, fill=1)
    c.restoreState()


def grid_layout(count, width=WIDTH, height=HEIGHT, columns=2, title_h=23 * mm, bottom=13 * mm):
    nrows = math.ceil(count / columns)
    outer_left = 17 * mm
    outer_right = 4 * mm
    gap_x = 17 * mm
    gap_y = 23 * mm
    top = height - title_h
    cell_w = (width - outer_left - outer_right - gap_x * (columns - 1)) / columns
    cell_h = (top - bottom - gap_y * (nrows - 1)) / nrows
    slots = []
    for i in range(count):
        ri, ci = divmod(i, columns)
        slots.append(
            (
                outer_left + ci * (cell_w + gap_x),
                top - (ri + 1) * cell_h - ri * gap_y,
                cell_w,
                cell_h,
            )
        )
    return slots


def panel_title(c, rect, letter, name):
    x, y, w, h = rect
    txt(c, x - 11 * mm, y + h + 5.2 * mm, letter, 12, bold=True)
    txt(c, x, y + h + 5.3 * mm, name, 8.5, bold=True)


def draw_box(c, rect, letter, name, column, unit, seed, q_value=None):
    all_values = np.array([r[column] for r in rows])
    labels = []
    for g, label, _, _ in GROUPS:
        a = np.array([r[column] for r in rows if r["GROUP"] == g])
        lower = f"Median {np.median(a):.2f}" if unit == "cm³" else f"n={len(a)}"
        labels.append((g, label + "\n" + lower))
    ylim = limits(
        all_values if unit == "cm³" else np.append(all_values, 0), nonnegative=unit == "cm³"
    )
    xx, yy = frame(
        c,
        rect,
        (0.45, 3.55),
        ylim,
        "",
        (
            "Volume (cm³)"
            if unit == "cm³"
            else ("Asymmetry (%)" if unit == "%" else "Lateralisation index")
        ),
        labels,
    )
    panel_title(c, rect, letter, name)
    if q_value is not None:
        txt(
            c,
            rect[0],
            rect[1] + rect[3] + 1.2 * mm,
            "Adjusted group effect: q" + qstr(q_value),
            7.3,
        )
    if unit != "cm³" and ylim[0] <= 0 <= ylim[1]:
        c.saveState()
        c.setDash(2, 2)
        c.setStrokeColor(colors.HexColor("#828a91"))
        c.setLineWidth(0.6)
        c.line(rect[0], yy(0), rect[0] + rect[2], yy(0))
        c.restoreState()
    for g, label, col, shape in GROUPS:
        a = np.array([r[column] for r in rows if r["GROUP"] == g])
        assert len(a) == 39
        q1, median, q3 = np.quantile(a, [0.25, 0.5, 0.75], method="linear")
        iqr = q3 - q1
        low = float(a[a >= q1 - 1.5 * iqr].min())
        high = float(a[a <= q3 + 1.5 * iqr].max())
        boxleft = xx(g - 0.23)
        boxright = xx(g + 0.23)
        c.saveState()
        c.setStrokeColor(col)
        c.setLineWidth(0.9)
        c.setFillColor(colors.Color(col.red, col.green, col.blue, alpha=0.12))
        c.rect(boxleft, yy(q1), boxright - boxleft, yy(q3) - yy(q1), stroke=1, fill=1)
        c.line(xx(g), yy(low), xx(g), yy(q1))
        c.line(xx(g), yy(q3), xx(g), yy(high))
        for v in (low, high):
            c.line(xx(g - 0.12), yy(v), xx(g + 0.12), yy(v))
        c.restoreState()
        jitter = np.random.default_rng(seed + g).uniform(-0.18, 0.18, len(a))
        for v, j in zip(a, jitter):
            if hide_outliers and (v < low or v > high):
                continue
            dot(c, xx(g + j), yy(v), col, shape, size=5.0, alpha=0.73)
        centre = float(np.mean(a)) if unit == "cm³" else float(median)
        audit["summaries"].append(
            dict(
                panel=letter,
                measure=name,
                group=label,
                n=len(a),
                shown=int(np.sum((a >= low) & (a <= high))) if hide_outliers else len(a),
                mean=float(np.mean(a)),
                median=float(median),
                line_value=centre,
                line="mean" if unit == "cm³" else "median",
                q1=float(q1),
                q3=float(q3),
                low=low,
                high=high,
                q=q_value,
            )
        )
        c.saveState()
        c.setStrokeColor(INK)
        c.setLineWidth(1.35)
        c.line(boxleft, yy(centre), boxright, yy(centre))
        c.restoreState()


def draw_partial(c, rect, letter, name):
    r = CORR[name]
    x = freezing_residual
    y = r["plot_y"]
    xx, yy = frame(
        c,
        rect,
        limits(x),
        limits(y),
        "",
        "LI (adjusted rank)" if name == "LI" else "Volume (adjusted rank)",
    )
    px, py, pw, ph = rect
    txt(c, px - 11 * mm, py + ph + 9.1 * mm, letter, 12, bold=True)
    txt(c, px, py + ph + 9.2 * mm, display_name(name), 9, bold=True)
    slope, intercept = np.polyfit(x, y, 1)
    c.setStrokeColor(PURPLE)
    c.setLineWidth(1.05)
    c.line(
        xx(float(x.min())),
        yy(slope * x.min() + intercept),
        xx(float(x.max())),
        yy(slope * x.max() + intercept),
    )
    for vx, vy in zip(x, y):
        dot(c, xx(vx), yy(vy), PURPLE, size=5, alpha=0.77)
    # Statistical labels are outside the plotting area: no marks obscure observations.
    txt(
        c,
        px,
        py + ph + 4.8 * mm,
        "Partial Spearman rho=" + format(r["rho"], ".3f") + ", q" + qstr(r["q"]),
        7.7,
    )
    txt(
        c,
        px,
        py + ph + 1.0 * mm,
        "95% CI: " + format(r["lower"], ".3f") + " to " + format(r["upper"], ".3f"),
        7.3,
    )


def display_name(s):
    return {
        "SMA": "Supplementary motor area",
        "Cerebral WM": "Cerebral white matter",
        "Cerebellar WM": "Cerebellar white matter",
        "Subcortical GM": "Subcortical grey matter",
        "Cortical GM": "Cortical grey matter",
        "Cerebellar GM": "Cerebellar grey matter",
        "Total GM": "Total grey matter",
        "Total WM": "Total white matter",
        "Whole brain": "Whole brain",
        "LI": "Cerebral lateralisation index",
        "Cerebral GM": "Cerebral grey matter",
    }.get(s, s)


vol_main = [
    ("Subthalamic nucleus", "NS_T"),
    ("Substantia nigra", "SN_T"),
    ("Putamen", "P_T"),
    ("SMA", "SMA_T"),
    ("Cerebral WM", "CEREBRUMWM_T"),
    ("Cerebellar WM", "CEREBELLUMWM_T"),
    ("Total GM", "TOTALGM"),
    ("Lateral ventricle", "LV_T"),
]
asym_main = [
    ("Substantia nigra", "AsymetrySN"),
    ("Cerebral GM", "AsymetryCEREBRUMGM"),
    ("LI", "LI"),
]
corr_main = ["Cerebellar WM", "Fourth ventricle"]


def newcanvas(path, size):
    cc = canvas.Canvas(str(path), pagesize=size, pageCompression=1)
    cc.setTitle(path.stem.replace("_", " "))
    cc.setAuthor("Source plots")
    if demo:
        txt(cc, size[0] - 4 * mm, size[1] - 7 * mm, "SYNTHETIC DATA", 8, True, "right", ORANGE)
    return cc


fig2 = OUT / "Figure_2_Volume_Distributions.pdf"
fig2_height = 210 * mm
cc = newcanvas(fig2, (WIDTH, fig2_height))
txt(
    cc,
    4 * mm,
    fig2_height - 7 * mm,
    "Motor, tissue and ventricular volume distributions",
    11,
    bold=True,
)
txt(
    cc,
    4 * mm,
    fig2_height - 12 * mm,
    "Mean lines and median labels. "
    + ("Points beyond whiskers hidden." if hide_outliers else "All points shown."),
    8,
)
for i, (rect, (name, col)) in enumerate(zip(grid_layout(8, height=fig2_height), vol_main)):
    draw_box(
        cc,
        rect,
        string.ascii_uppercase[i],
        display_name(name),
        col,
        "cm³",
        20261216 + i * 11,
        VOL[name]["q_bh"],
    )
cc.save()

fig3 = OUT / "Figure_3_Asymmetry_Distributions.pdf"
size3 = (WIDTH, 94 * mm)
cc = newcanvas(fig3, size3)
txt(cc, 4 * mm, size3[1] - 7 * mm, "Asymmetry and lateralisation measures", 11, bold=True)
txt(
    cc,
    4 * mm,
    size3[1] - 12 * mm,
    "Median lines and interquartile ranges. "
    + ("Points beyond whiskers hidden." if hide_outliers else "All points shown."),
    8,
)
for i, (rect, (name, col)) in enumerate(
    zip(
        grid_layout(
            3, width=size3[0], height=size3[1], columns=3, title_h=26 * mm, bottom=14 * mm
        ),
        asym_main,
    )
):
    draw_box(
        cc,
        rect,
        string.ascii_uppercase[i],
        (
            "Substantia nigra"
            if name == "Substantia nigra"
            else ("Cerebral grey matter" if name == "Cerebral GM" else "Cerebral LI")
        ),
        col,
        "ratio" if name == "LI" else "%",
        20262000 + i * 11,
        ASYM[name]["q_bh"],
    )
cc.save()

fig4 = OUT / "Figure_4_Partial_Correlations.pdf"
fig4_height = 105 * mm
cc = newcanvas(fig4, (WIDTH, fig4_height))
txt(cc, 4 * mm, fig4_height - 7 * mm, "Ziegler score and regional volumes", 11, bold=True)
txt(cc, 4 * mm, fig4_height - 12 * mm, "FOG+ only (n=39), partial Spearman correlations", 8)
for i, (rect, name) in enumerate(
    zip(grid_layout(2, height=fig4_height, title_h=31 * mm, bottom=17 * mm), corr_main)
):
    draw_partial(cc, rect, string.ascii_uppercase[i], name)
txt(cc, WIDTH / 2, 7.5 * mm, "Ziegler score (adjusted rank)", 9, align="center")
cc.save()

(OUT / "plot_checks.json").write_text(
    json.dumps(audit, indent=2, allow_nan=False), encoding="utf8"
)
