"""Workflow figure (Figure 1) for peptacular, drawn from data/stages.json.

compute.py makes every number here by calling peptacular, and this script only draws them.
Usage: python paper/figure/draw.py paper/figures/workflow
"""

import json
import pathlib
import re
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from matplotlib.patches import FancyBboxPatch

HERE = pathlib.Path(__file__).parent
SANS, MONO = "Inter", "JetBrains Mono"

# The figure is set in Inter and JetBrains Mono, the faces of the spxtacular figure it is
# paired with. matplotlib falls back to DejaVu Sans without a word when a family is
# missing, which would draw a different figure, so a missing face is an error here.
# `just paper-fonts` fetches both from their pinned releases into fonts/.
FONT_SOURCES = (
    (SANS, HERE / "fonts/i/extras/ttf", "Inter-*.ttf"),
    (MONO, HERE / "fonts/j/fonts/ttf", "JetBrainsMono-*.ttf"),
)
for family, directory, pattern in FONT_SOURCES:
    faces = [f for f in directory.glob(pattern) if "Italic" not in f.name and "NL" not in f.name]
    if not faces:
        raise SystemExit(f"no {family} faces in {directory}: run `just paper-fonts` first")
    for f in faces:
        fm.fontManager.addfont(str(f))
for family, _, _ in FONT_SOURCES:
    try:
        fm.findfont(fm.FontProperties(family=family), fallback_to_default=False)
    except ValueError as exc:
        raise SystemExit(f"matplotlib cannot resolve the font family {family!r}: {exc}") from exc
plt.rcParams.update({"font.family": SANS, "svg.fonttype": "none", "pdf.fonttype": 42})

D = json.load(open(HERE / "data/stages.json"))
INK, SUB, FAINT, HAIR, PANEL = "#111827", "#6B7280", "#C7CCD4", "#E5E7EB", "#F3F4F6"
BLUE, RED, MOD = "#0061FF", "#DC1D1D", "#E8710A"
# One colour per peptide in the digest band. They only separate neighbours, so three
# greys of the ink colour would do, but hues survive the 45% reduction on the page better.
PEPTIDE_COLORS = ("#0061FF", "#16A34A", "#7C3AED")
SUBSCRIPT = str.maketrans("0123456789", "₀₁₂₃₄₅₆₇₈₉")

W, H = 12.0, 11.2
# The figure prints at about 5.4 in wide on a JOSS page (45% of W), so text below 12 pt
# is enlarged by FS to stay legible there. Headers, titles and big numbers are not.
FS = 1.3


def S(size):
    return size * FS if size < 12 else size


fig = plt.figure(figsize=(W, H), dpi=300)
fig.patch.set_facecolor("white")


def T(x, y, s, size=10, color=INK, weight="regular", family=SANS, ha="left", va="baseline", **k):
    return fig.text(x / W, y / H, s, fontsize=S(size), color=color, fontweight=weight, fontfamily=family, ha=ha, va=va, **k)


def AX(x, y, w, h):
    ax = fig.add_axes([x / W, y / H, w / W, h / H])
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.spines["bottom"].set_color(INK)
    ax.spines["bottom"].set_linewidth(0.8)
    ax.set_yticks([])
    ax.patch.set_alpha(0)
    ax.tick_params(axis="x", colors=SUB, labelsize=S(9), length=2.5, width=0.7, pad=2)
    return ax


def line(x0, y0, x1, y1, color=HAIR, lw=0.8):
    fig.add_artist(plt.Line2D([x0 / W, x1 / W], [y0 / H, y1 / H], color=color, lw=lw, solid_capstyle="butt"))


def header(x, y, n, call, note):
    fig.add_artist(plt.Line2D([(x + 0.14) / W], [(y + 0.07) / H], marker="o", markersize=15, color=INK, transform=fig.transFigure))
    T(x + 0.14, y + 0.07, str(n), size=10, color="white", weight="bold", ha="center", va="center")
    T(x + 0.38, y, call, size=9.5, color=BLUE, weight="bold", family=MONO)
    T(x, y - 0.3, note, size=10, color=SUB)


def width(text):
    return text.get_window_extent(fig.canvas.get_renderer()).width / fig.dpi


def sequence_row(x0, step, y, residues, mod_sites=(), size=13):
    """Residue letters, modified residues in the modification colour. Returns residue centres."""
    centres = [x0 + (i + 0.5) * step for i in range(len(residues))]
    for i, (cx, aa) in enumerate(zip(centres, residues)):
        T(cx, y, aa, size=size, family=MONO, weight="bold" if i in mod_sites else "medium", color=MOD if i in mod_sites else INK, ha="center")
    return centres


L, RGT = 0.45, 11.6
MOD_COLORS = {"Carbamidomethyl": "#0E9F8E", "Oxidation": "#7C3AED", "Phospho": MOD}
SUPER = str.maketrans("0123456789", "⁰¹²³⁴⁵⁶⁷⁸⁹")


def formula_text(formula):
    """C80[13C4]H134 -> C₈₀¹³C₄H₁₃₄: isotope labels as superscripts, counts as subscripts."""
    out = ""
    for iso, sym, count in re.findall(r"\[?(\d*)([A-Z][a-z]?)(\d*)\]?", formula):
        out += iso.translate(SUPER) + sym + count.translate(SUBSCRIPT)
    return out


def changed(prev, cur):
    """Split cur into (head, new, tail) around the text that differs from prev."""
    i = 0
    while i < min(len(prev), len(cur)) and prev[i] == cur[i]:
        i += 1
    j = 0
    while j < min(len(prev), len(cur)) - i and prev[-1 - j] == cur[-1 - j]:
        j += 1
    return cur[:i], cur[i : len(cur) - j], cur[len(cur) - j :]


# ---------------------------------------------------------------- title
t = T(L, 10.9, "pep", size=34, color=BLUE, weight="bold")
T(L + width(t), 10.9, "tacular", size=34, color=RED, weight="bold")
T(L, 10.5, "Every call takes and returns ProForma annotations, so modifications carry through parsing, digestion, editing and calculation.", size=12, color=INK)

# ---------------------------------------------------------------- 1 parse, 2 digest (the protein)
residues = D["residues"]
n = len(residues)
x0, x1 = L + 0.95, RGT - 0.15
step = (x1 - x0) / n


def rx(i):
    """Centre of residue i on the page."""
    return x0 + (i + 0.5) * step


header(L, 9.8, 1, "protein = pt.parse(sequence)", f"{n} residues, {len(D['mods'])} modifications")
ys = 8.6
sequence_row(x0, step, ys, residues, {m["index"] for m in D["mods"] if m["index"] >= 0}, size=14)
for m in D["mods"]:
    i = m["index"]
    if i < 0:
        # An N-terminal modification is written before the first residue, as in ProForma.
        T(rx(0) - step * 0.55, ys, m["name"] + "-", size=9.5, color=MOD, weight="bold", ha="right")
        continue
    line(rx(i), ys + 0.3, rx(i), ys + 0.45, color=MOD, lw=1.4)
    T(rx(i), ys + 0.53, m["name"], size=9.5, color=MOD, weight="bold", ha="center")

header(6.0, 9.8, 2, f'spans = protein.digest_spans("{D["enzyme"]}")', f"{len(D['peptides'])} peptides, each a slice of the annotation")
yb = 8.1
for k, p in enumerate(D["peptides"]):
    chosen = k == D["chosen_index"]
    color = BLUE if chosen else FAINT
    a, b = rx(p["start"]) - step * 0.42, rx(p["end"] - 1) + step * 0.42
    line(a, yb + 0.1, b, yb + 0.1, color=color, lw=3.2)
    line(a, yb + 0.1, a, ys - 0.14, color=color, lw=0.9)
    line(b, yb + 0.1, b, ys - 0.14, color=color, lw=0.9)
    T((a + b) / 2, yb - 0.26, p["sequence"], size=9, family=MONO, color=BLUE if chosen else INK, weight="bold" if chosen else "regular", ha="center")

line(L, 7.45, RGT, 7.45)

# ---------------------------------------------------------------- the peptidoform every panel below uses
t = T(L, 7.08, "peptidoform = ", size=10.5, family=MONO, color=INK)
T(L + width(t), 7.08, D["edits"][0]["call"], size=10.5, family=MONO, color=BLUE, weight="bold")
T(RGT, 7.08, "the first peptide, an annotation that keeps its modifications, not parsed again", size=9.5, color=SUB, ha="right")

# ---------------------------------------------------------------- 3 edit
edits = D["edits"]
header(L, 6.45, 3, "peptidoform", "edited in place by chained method calls")
ey = 5.7
prev = ""
for k, e in enumerate(edits):
    y = ey - k * 0.55
    if k:
        T(L + 0.38, y + 0.2, e["call"], size=8, family=MONO, color=BLUE, weight="bold")
    head, new, tail = changed(prev, e["proforma"]) if k else ("", e["proforma"], "")
    x = L + 0.38
    for part, color, weight in ((head, SUB, "regular"), (new, MOD if k else INK, "bold" if k else "regular"), (tail, SUB, "regular")):
        if part:
            t = T(x, y - 0.06, part, size=8.5, family=MONO, color=color, weight=weight)
            x += width(t)
    prev = e["proforma"]

# ---------------------------------------------------------------- 4 calculate
xc = 6.6
header(xc, 6.45, 4, "neutral_mass, mz, comp", "calculated from the edited peptidoform")
for k, c in enumerate(D["calculations"]):
    y = 5.6 - k * 0.68
    T(xc + 0.38, y + 0.22, c["call"], size=8, family=MONO, color=BLUE, weight="bold")
    T(xc + 0.38, y - 0.08, c.get("value") or formula_text(c["formula"]), size=12, color=INK, weight="medium")

line(L, 3.55, RGT, 3.55)

# ---------------------------------------------------------------- 5 fragments
xf, xs = L, 6.45
header(xf, 3.1, 5, 'pt.fragment(peptidoform, ["b", "y"])', f"{len(D['fragments'])} fragment ions at charge 1")
fw = 5.6
ax = AX(xf + 0.3, 0.75, fw, 1.6)
ax.spines["bottom"].set_visible(False)
ax.axhline(0, color=INK, lw=0.8)
for f in D["fragments"]:
    up = f["ion"] == "b"
    ax.vlines(f["mz"], 0, 0.8 if up else -0.8, colors=BLUE if up else RED, linewidths=1.2)
    if f["position"] % 3 == 0:
        ax.text(f["mz"], 0.86 if up else -0.86, f"{f['ion']}{f['position']}", ha="center", va="bottom" if up else "top", fontsize=S(7.5), color=BLUE if up else RED)
top = max(f["mz"] for f in D["fragments"])
ax.set_ylim(-1.2, 1.2)
ax.set_xlim(0, top * 1.04)
ax.set_xticks([400, 800, 1200, 1600])
ax.tick_params(axis="x", length=0, pad=3)
T(xf + 0.22, 0.75 + 1.6 * 0.72, "b", size=10, color=BLUE, weight="bold", ha="right", va="center")
T(xf + 0.22, 0.75 + 1.6 * 0.28, "y", size=10, color=RED, weight="bold", ha="right", va="center")
T(xf + 0.3 + fw / 2, 0.22, "fragment m/z", size=9.5, color=SUB, ha="center")

# ---------------------------------------------------------------- 6 serialize
header(xs, 3.1, 6, "serialize, condense, strip", "the edited peptidoform written back out")
for k, w in enumerate(D["written"]):
    y = 2.25 - k * 0.68
    T(xs + 0.2, y + 0.22, w["call"], size=8, family=MONO, color=BLUE, weight="bold")
    T(xs + 0.2, y - 0.06, w["value"], size=8, family=MONO, color=INK)

# ---------------------------------------------------------------- footer: the protein
line(L, -0.15, RGT, -0.15)
t = T(L, -0.4, "COMPUTED WITH PEPTACULAR " + D["peptacular_version"] + "  \u00b7  sequence = ", size=8.5, weight="bold")
T(L + width(t), -0.4, D["protein"], size=8.5, color=SUB, family=MONO)

out = pathlib.Path(sys.argv[1])
out.parent.mkdir(parents=True, exist_ok=True)
fig.savefig(out.with_suffix(".png"), dpi=300, bbox_inches="tight", pad_inches=0.25)
fig.savefig(out.with_suffix(".pdf"), bbox_inches="tight", pad_inches=0.25)
print("wrote", out.with_suffix(".png"), out.with_suffix(".pdf"))
