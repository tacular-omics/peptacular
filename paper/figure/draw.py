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

W, H = 12.0, 7.9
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
    fig.add_artist(plt.Line2D([x0 / W, x1 / W], [y0 / H, y1 / H], color=color, lw=lw))


def header(x, y, n, call, note):
    fig.add_artist(plt.Line2D([(x + 0.14) / W], [(y + 0.07) / H], marker="o", markersize=15, color=INK, transform=fig.transFigure))
    T(x + 0.14, y + 0.07, str(n), size=10, color="white", weight="bold", ha="center", va="center")
    T(x + 0.38, y, call, size=11, color=BLUE, weight="bold", family=MONO)
    T(x, y - 0.25, note, size=10.5, color=SUB)


L, RGT = 0.45, 11.6

# ---------------------------------------------------------------- title
T(L, 7.15, "pep", size=34, color=BLUE, weight="bold")
t = T(L, 7.15, "pep", size=34, color=BLUE, weight="bold", alpha=0)
pep_w = t.get_window_extent(fig.canvas.get_renderer()).width / fig.dpi
T(L + pep_w, 7.15, "tacular", size=34, color=RED, weight="bold")
T(L, 6.78, "One annotation, every operation: from a ProForma string to peptides, masses and fragment ions.", size=12, color=INK)

# ---------------------------------------------------------------- 1 parse, 2 digest
residues = D["residues"]
n = len(residues)
x0, x1 = L + 0.95, RGT - 0.15
step = (x1 - x0) / n


def rx(i):
    """Centre of residue i on the page."""
    return x0 + (i + 0.5) * step


header(L, 6.15, 1, "pt.parse(sequence)", f"{n} residues, {len(D['mods'])} modifications, {D['mass']:.4f} Da")
ys = 5.0
for i, aa in enumerate(residues):
    T(rx(i), ys, aa, size=15, family=MONO, weight="medium", ha="center")
for m in D["mods"]:
    i = m["index"]
    if i < 0:
        # An N-terminal modification is written before the first residue, as in ProForma.
        T(rx(0) - step * 0.55, ys, m["name"] + "-", size=9.5, color=MOD, weight="bold", ha="right")
        continue
    line(rx(i), ys + 0.27, rx(i), ys + 0.4, color=MOD, lw=1.4)
    T(rx(i), ys + 0.47, m["name"], size=9.5, color=MOD, weight="bold", ha="center")

header(6.0, 6.15, 2, f'pt.digest(sequence, enzyme="{D["enzyme"]}")', f"{len(D['peptides'])} peptides, each with its modifications and its mass")
yb = 4.55
for p, color in zip(D["peptides"], PEPTIDE_COLORS):
    a, b = rx(p["start"]) - step * 0.42, rx(p["end"] - 1) + step * 0.42
    line(a, yb + 0.1, b, yb + 0.1, color=color, lw=3.2)
    line(a, yb + 0.1, a, ys - 0.12, color=color, lw=0.9)
    line(b, yb + 0.1, b, ys - 0.12, color=color, lw=0.9)
    T((a + b) / 2, yb - 0.22, p["sequence"], size=9, family=MONO, color=INK, ha="center")
    T((a + b) / 2, yb - 0.47, f"{p['mass']:.4f} Da", size=9, color=SUB, ha="center")

line(L, 3.72, RGT, 3.72)

# ---------------------------------------------------------------- 3 mass and m/z
chosen = D["peptides"][0]
header(L, 3.3, 3, "pt.mass(peptide)", "the first peptide")
T(L, 2.35, f"{chosen['mass']:.4f}", size=20, weight="bold")
T(L, 2.1, "monoisotopic mass (Da)", size=9.5, color=SUB)
T(L, 1.5, f"{chosen['mz']:.4f}", size=20, weight="bold")
T(L, 1.25, f"m/z at charge {D['charge']}", size=9.5, color=SUB)
shift = chosen["mass"] - D["chosen_unmodified_mass"]
T(L, 0.72, f"+{shift:.4f} Da", size=9.5, color=MOD, weight="bold")
T(L, 0.5, "from its three modifications", size=9.5, color=MOD)

# ---------------------------------------------------------------- 4 isotope envelope
xe = 2.85
header(xe, 3.3, 4, "pt.isotopic_distribution(peptide)", f"{len(D['envelope'])} isotope peaks")
ax = AX(xe, 0.8, 3.6, 1.75)
masses = [e["mass"] for e in D["envelope"]]
ax.bar(masses, [e["abundance"] for e in D["envelope"]], width=0.34, color=INK)
ax.set_xlim(masses[0] - 0.7, masses[-1] + 0.7)
ax.set_ylim(0, 1.08)
ax.set_xticks(masses[::2])
ax.set_xticklabels([f"{m:.2f}" for m in masses[::2]])
T(xe + 1.8, 0.3, "mass (Da)", size=9.5, color=SUB, ha="center")

# ---------------------------------------------------------------- 5 fragments
xf = 7.75
header(xf, 3.3, 5, 'pt.fragment(peptide, ["b", "y"])', f"{len(D['fragments'])} fragment ions at charge 1")
cres = D["chosen_residues"]
fw = RGT - xf
fstep = (fw - 0.5) / len(cres)
yl = 2.3
for i, aa in enumerate(cres):
    cx = xf + 0.25 + (i + 0.5) * fstep
    T(cx, yl, aa, size=13, family=MONO, weight="medium", ha="center")
    if i < len(cres) - 1:
        bx = cx + fstep / 2
        line(bx, yl + 0.08, bx, yl + 0.36, color=BLUE, lw=1.1)
        line(bx, yl + 0.36, bx - 0.1, yl + 0.36, color=BLUE, lw=1.1)
        line(bx, yl + 0.08, bx, yl - 0.14, color=RED, lw=1.1)
        line(bx, yl - 0.14, bx + 0.1, yl - 0.14, color=RED, lw=1.1)
ax = AX(xf, 0.8, fw, 0.95)
ax.spines["bottom"].set_visible(False)
ax.axhline(0, color=INK, lw=0.8)
for f in D["fragments"]:
    up = f["ion"] == "b"
    ax.vlines(f["mz"], 0, 1 if up else -1, colors=BLUE if up else RED, linewidths=1.3)
ax.set_ylim(-1.05, 1.05)
ax.set_xlim(100, 1400)
ax.set_xticks([400, 800, 1200])
ax.tick_params(axis="x", length=0, pad=3)
T(xf - 0.08, 0.8 + 0.95 * 0.76, "b", size=10, color=BLUE, weight="bold", ha="right", va="center")
T(xf - 0.08, 0.8 + 0.95 * 0.24, "y", size=10, color=RED, weight="bold", ha="right", va="center")
T(xf + fw / 2, 0.3, "fragment m/z", size=9.5, color=SUB, ha="center")

# ---------------------------------------------------------------- footer
line(L, 0.12, RGT, 0.12)
T(L, -0.12, "COMPUTED WITH PEPTACULAR " + D["peptacular_version"], size=8.5, weight="bold")
T(L + 3.15, -0.12, "·  " + D["sequence"], size=8.5, color=SUB, family=MONO)

out = pathlib.Path(sys.argv[1])
out.parent.mkdir(parents=True, exist_ok=True)
fig.savefig(out.with_suffix(".png"), dpi=300, bbox_inches="tight", pad_inches=0.25)
fig.savefig(out.with_suffix(".pdf"), bbox_inches="tight", pad_inches=0.25)
print("wrote", out.with_suffix(".png"), out.with_suffix(".pdf"))
