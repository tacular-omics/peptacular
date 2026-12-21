"""Workflow figure (Figure 1) for peptacular, drawn from data/stages.json.

compute.py makes every number here by calling peptacular, and this script only draws them.
Usage: python paper/figure/draw.py paper/figures/workflow
"""

import json
import pathlib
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

W, H = 12.0, 10.9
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

# ---------------------------------------------------------------- title
t = T(L, 10.25, "pep", size=34, color=BLUE, weight="bold")
T(L + width(t), 10.25, "tacular", size=34, color=RED, weight="bold")
T(L, 9.85, "One chain of calls: parse a protein, digest it, calculate on a peptide, modify it and write it back out.", size=12, color=INK)

# ---------------------------------------------------------------- 1 parse, 2 digest (the protein)
residues = D["residues"]
n = len(residues)
x0, x1 = L + 0.95, RGT - 0.15
step = (x1 - x0) / n


def rx(i):
    """Centre of residue i on the page."""
    return x0 + (i + 0.5) * step


header(L, 9.15, 1, "pt.parse(protein)", f"{n} residues, {len(D['mods'])} modifications, {D['protein_mass']:.4f} Da")
ys = 7.95
sequence_row(x0, step, ys, residues, {m["index"] for m in D["mods"] if m["index"] >= 0}, size=14)
for m in D["mods"]:
    i = m["index"]
    if i < 0:
        # An N-terminal modification is written before the first residue, as in ProForma.
        T(rx(0) - step * 0.55, ys, m["name"] + "-", size=9.5, color=MOD, weight="bold", ha="right")
        continue
    line(rx(i), ys + 0.3, rx(i), ys + 0.45, color=MOD, lw=1.4)
    T(rx(i), ys + 0.53, m["name"], size=9.5, color=MOD, weight="bold", ha="center")

header(6.0, 9.15, 2, f'pt.digest(protein, enzyme="{D["enzyme"]}")', f"{len(D['peptides'])} peptides, each with its modifications, span and mass")
yb = 7.45
for k, p in enumerate(D["peptides"]):
    chosen = k == D["chosen_index"]
    color = BLUE if chosen else FAINT
    a, b = rx(p["start"]) - step * 0.42, rx(p["end"] - 1) + step * 0.42
    line(a, yb + 0.1, b, yb + 0.1, color=color, lw=3.2)
    line(a, yb + 0.1, a, ys - 0.14, color=color, lw=0.9)
    line(b, yb + 0.1, b, ys - 0.14, color=color, lw=0.9)
    T((a + b) / 2, yb - 0.24, p["sequence"], size=9, family=MONO, color=BLUE if chosen else INK, weight="bold" if chosen else "regular", ha="center")
    T((a + b) / 2, yb - 0.5, f"{p['mass']:.4f} Da", size=9, color=SUB, ha="center")

line(L, 6.6, RGT, 6.6)

# ---------------------------------------------------------------- the peptide every panel below uses
peptide = D["peptide"]
t = T(L, 6.22, "peptide = ", size=10.5, family=MONO, color=INK)
T(L + width(t), 6.22, f'"{peptide}"', size=10.5, family=MONO, color=BLUE, weight="bold")
T(RGT, 6.22, "the second tryptic peptide, unmodified, used by every call below", size=9.5, color=SUB, ha="right")

# ---------------------------------------------------------------- 3 mass, composition, properties
P = D["properties"]
xm, xe, xf = L, 3.75, 7.75
header(xm, 5.55, 3, "pt.mass(peptide)", f"{P['mass']:.4f} Da, and four more calls")
rows3 = [
    (f"pt.mz(peptide, charge={D['charge']})", f"{P['mz']:.4f}"),
    ("pt.chem_formula(pt.comp(peptide))", P["formula"].translate(SUBSCRIPT)),
    ("pt.pi(peptide)", f"{P['pi']:.2f}"),
    ("pt.hydrophobicity(peptide)", f"{P['hydrophobicity']:.2f}"),
]
for k, (call, value) in enumerate(rows3):
    y = 4.6 - k * 0.6
    T(xm, y + 0.2, call, size=7.5, family=MONO, color=SUB)
    T(xm, y - 0.04, value, size=12, color=INK, weight="medium")

# ---------------------------------------------------------------- 4 isotope envelope
header(xe, 5.55, 4, "pt.isotopic_distribution(peptide)", f"{len(D['envelope'])} isotope peaks, exact and estimated")
ax = AX(xe, 2.95, 3.6, 1.75)
idx = list(range(len(D["envelope"])))
exact = [e["abundance"] for e in D["envelope"]]
est = ([e["abundance"] for e in D["averagine"]] + [0.0] * len(idx))[: len(idx)]
ax.bar(idx, exact, width=0.62, color=BLUE, alpha=0.9, zorder=2)
ax.plot(idx, est, "o", markersize=6.5, markerfacecolor="white", markeredgecolor=INK, markeredgewidth=1.2, zorder=3)
for i, a, e in zip(idx, exact, est):
    if a >= 0.05:
        ax.text(i, max(a, e) + 0.07, f"{a * 100:.0f}%", ha="center", va="bottom", fontsize=S(8), color=SUB)
for g in (0.25, 0.5, 0.75, 1.0):
    ax.axhline(g, color=HAIR, lw=0.6, zorder=1)
ax.set_xlim(-0.6, len(idx) - 0.4)
ax.set_ylim(0, 1.22)
ax.set_xticks(idx)
ax.set_xticklabels(["M"] + [f"+{i}" for i in idx[1:]])
ly = 4.85
fig.add_artist(plt.Line2D([(xe + 1.95) / W], [(ly + 0.06) / H], marker="s", markersize=8, color=BLUE, transform=fig.transFigure))
T(xe + 2.07, ly, "from composition", size=8.5, color=INK)
fig.add_artist(plt.Line2D([(xe + 1.95) / W], [(ly - 0.2) / H], marker="o", markersize=6.5, markerfacecolor="white", markeredgecolor=INK, markeredgewidth=1.2, color=INK, transform=fig.transFigure))
T(xe + 2.07, ly - 0.26, "averagine, mass only", size=8.5, color=INK)
T(xe + 1.8, 2.45, "isotope peak (M = monoisotopic)", size=9.5, color=SUB, ha="center")

# ---------------------------------------------------------------- 5 fragments
header(xf, 5.55, 5, 'pt.fragment(peptide, ["b", "y"])', f"{len(D['fragments'])} fragment ions at charge 1")
fw = RGT - xf
fstep = (fw - 0.3) / len(peptide)
yl = 4.45
centres = sequence_row(xf + 0.15, fstep, yl, peptide, size=10.5)
for cx in centres[:-1]:
    bx = cx + fstep / 2
    line(bx, yl + 0.08, bx, yl + 0.32, color=BLUE, lw=1.0)
    line(bx, yl + 0.32, bx - 0.08, yl + 0.32, color=BLUE, lw=1.0)
    line(bx, yl + 0.08, bx, yl - 0.13, color=RED, lw=1.0)
    line(bx, yl - 0.13, bx + 0.08, yl - 0.13, color=RED, lw=1.0)
ax = AX(xf, 2.95, fw, 1.05)
ax.spines["bottom"].set_visible(False)
ax.axhline(0, color=INK, lw=0.8)
for f in D["fragments"]:
    up = f["ion"] == "b"
    ax.vlines(f["mz"], 0, 1 if up else -1, colors=BLUE if up else RED, linewidths=1.2)
top = max(f["mz"] for f in D["fragments"])
ax.set_ylim(-1.05, 1.05)
ax.set_xlim(0, top * 1.04)
ax.set_xticks([500, 1000, 1500])
ax.tick_params(axis="x", length=0, pad=3)
T(xf - 0.08, 2.95 + 1.05 * 0.76, "b", size=10, color=BLUE, weight="bold", ha="right", va="center")
T(xf - 0.08, 2.95 + 1.05 * 0.24, "y", size=10, color=RED, weight="bold", ha="right", va="center")
T(xf + fw / 2, 2.45, "fragment m/z", size=9.5, color=SUB, ha="center")

line(L, 2.15, RGT, 2.15)

# ---------------------------------------------------------------- 6 modify
forms = D["peptidoforms"]
ser = D["serialized"]
header(L, 1.7, 6, "pt.modify(peptide, static, variable)", f"{len(forms)} peptidoforms, at most 2 variable modifications each")
gstep = 0.29
gx0 = L + 0.05
gy0 = 0.95
for k, form in enumerate(forms):
    y = gy0 - k * 0.27
    if form["sequence"] == ser["peptidoform"]:
        fig.add_artist(FancyBboxPatch(((gx0 - 0.08) / W, (y - 0.08) / H), (len(peptide) * gstep + 1.55) / W, 0.25 / H,
                                      boxstyle="round,pad=0,rounding_size=0.004", facecolor=PANEL, edgecolor="none", transform=fig.transFigure, zorder=0))
    for i, aa in enumerate(peptide):
        name = form["mods"].get(str(i))
        T(gx0 + (i + 0.5) * gstep, y, aa, size=9.5, family=MONO, weight="bold" if name else "regular", color=MOD_COLORS.get(name, INK) if name else INK, ha="center")
    T(gx0 + len(peptide) * gstep + 1.35, y, f"{form['mass']:.4f} Da", size=8.5, color=SUB, ha="right")
lx = L + 0.05
ky = gy0 - len(forms) * 0.27 - 0.08
for name, kind in (("Carbamidomethyl", "static"), ("Oxidation", "variable"), ("Phospho", "variable")):
    t = T(lx, ky, f"{name}", size=8.5, color=MOD_COLORS[name], weight="bold")
    t2 = T(lx + width(t) + 0.05, ky, f"({kind})", size=8.5, color=SUB)
    lx += width(t) + width(t2) + 0.3

# ---------------------------------------------------------------- 7 serialize
xs = 6.35
header(xs, 1.7, 7, "pt.serialize(peptidoform)", "the shaded peptidoform, written back out")
rows7 = [
    ("pt.serialize(peptidoform)", ser["proforma"]),
    (f"pt.parse(peptidoform).set_charge({D['charge']}).serialize()", ser["proforma_charged"]),
    ("pt.to_ms2_pip(peptidoform)", f"{ser['ms2pip'][0]}  {ser['ms2pip'][1]}"),
]
for k, (call, value) in enumerate(rows7):
    y = 0.95 - k * 0.78
    T(xs, y + 0.2, call, size=7.5, family=MONO, color=SUB)
    T(xs, y - 0.04, value, size=8.5, family=MONO, color=INK)

# ---------------------------------------------------------------- footer: the protein
line(L, -1.15, RGT, -1.15)
t = T(L, -1.4, "COMPUTED WITH PEPTACULAR " + D["peptacular_version"] + "  \u00b7  protein = ", size=8.5, weight="bold")
T(L + width(t), -1.4, D["protein"], size=8.5, color=SUB, family=MONO)

out = pathlib.Path(sys.argv[1])
out.parent.mkdir(parents=True, exist_ok=True)
fig.savefig(out.with_suffix(".png"), dpi=300, bbox_inches="tight", pad_inches=0.25)
fig.savefig(out.with_suffix(".pdf"), bbox_inches="tight", pad_inches=0.25)
print("wrote", out.with_suffix(".png"), out.with_suffix(".pdf"))
