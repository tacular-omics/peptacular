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

W, H = 12.0, 10.4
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

# ---------------------------------------------------------------- title
t = T(L, 9.75, "pep", size=34, color=BLUE, weight="bold")
T(L + width(t), 9.75, "tacular", size=34, color=RED, weight="bold")
T(L, 9.35, "One annotation, every operation: from a ProForma string to peptides, masses, fragment ions and localizations.", size=12, color=INK)

# ---------------------------------------------------------------- 1 parse, 2 digest
residues = D["residues"]
n = len(residues)
x0, x1 = L + 0.95, RGT - 0.15
step = (x1 - x0) / n


def rx(i):
    """Centre of residue i on the page."""
    return x0 + (i + 0.5) * step


n_mods = len(D["mods"]) + len(D["ranges"])
header(L, 8.65, 1, "pt.parse(sequence)", f"{n} residues, {n_mods} modifications, {D['mass']:.4f} Da")
ys = 7.4
range_residues = {i for r in D["ranges"] for i in range(r["start"], r["end"])}
sequence_row(x0, step, ys, residues, {m["index"] for m in D["mods"] if m["index"] >= 0} | range_residues, size=15)
for m in D["mods"]:
    i = m["index"]
    if i < 0:
        # An N-terminal modification is written before the first residue, as in ProForma.
        T(rx(0) - step * 0.55, ys, m["name"] + "-", size=9.5, color=MOD, weight="bold", ha="right")
        continue
    line(rx(i), ys + 0.3, rx(i), ys + 0.45, color=MOD, lw=1.4)
    T(rx(i), ys + 0.53, m["name"], size=9.5, color=MOD, weight="bold", ha="center")
for r in D["ranges"]:
    # A range modification: one bracket over every residue that could carry it.
    a, b = rx(r["start"]) - step * 0.3, rx(r["end"] - 1) + step * 0.3
    line(a, ys + 0.45, b, ys + 0.45, color=MOD, lw=1.4)
    line(a, ys + 0.3, a, ys + 0.45, color=MOD, lw=1.4)
    line(b, ys + 0.3, b, ys + 0.45, color=MOD, lw=1.4)
    T((a + b) / 2, ys + 0.53, r["name"] + "?", size=9.5, color=MOD, weight="bold", ha="center")

header(6.0, 8.65, 2, f'pt.digest(sequence, enzyme="{D["enzyme"]}")', f"{len(D['peptides'])} peptides, each with its modifications and its mass")
yb = 6.9
for p, color in zip(D["peptides"], PEPTIDE_COLORS):
    a, b = rx(p["start"]) - step * 0.42, rx(p["end"] - 1) + step * 0.42
    line(a, yb + 0.1, b, yb + 0.1, color=color, lw=3.2)
    line(a, yb + 0.1, a, ys - 0.14, color=color, lw=0.9)
    line(b, yb + 0.1, b, ys - 0.14, color=color, lw=0.9)
    T((a + b) / 2, yb - 0.24, p["sequence"], size=9, family=MONO, color=INK, ha="center")
    T((a + b) / 2, yb - 0.5, f"{p['mass']:.4f} Da", size=9, color=SUB, ha="center")

line(L, 5.95, RGT, 5.95)

# ---------------------------------------------------------------- 3 mass and m/z
chosen = D["peptides"][0]
n_chosen_mods = len(D["chosen_mod_sites"]) + int(D["chosen_has_nterm_mod"])
xm, xe, xf = L, 3.35, 7.75
header(xm, 5.5, 3, "pt.mass(peptide)", "the first peptide")
T(xm, 4.45, f"{chosen['mass']:.4f}", size=20, weight="bold", color=PEPTIDE_COLORS[0])
T(xm, 4.18, "monoisotopic mass (Da)", size=9.5, color=SUB)
T(xm, 3.55, f"{chosen['mz']:.4f}", size=20, weight="bold", color=PEPTIDE_COLORS[0])
T(xm, 3.28, f"m/z at charge {D['charge']}", size=9.5, color=SUB)
shift = chosen["mass"] - D["chosen_unmodified_mass"]
T(xm, 2.75, f"+{shift:.4f} Da", size=9.5, color=MOD, weight="bold")
T(xm, 2.5, f"from its {n_chosen_mods} modifications", size=9.5, color=MOD)

# ---------------------------------------------------------------- 4 isotope envelope
header(xe, 5.5, 4, "pt.isotopic_distribution(peptide)", f"{len(D['envelope'])} isotope peaks, exact and estimated")
ax = AX(xe, 2.8, 3.75, 1.85)
idx = list(range(len(D["envelope"])))
exact = [e["abundance"] for e in D["envelope"]]
est = [e["abundance"] for e in D["averagine"]][: len(idx)]
ax.bar(idx, exact, width=0.62, color=PEPTIDE_COLORS[0], alpha=0.9, zorder=2)
ax.plot(idx[: len(est)], est, "o", markersize=7, markerfacecolor="white", markeredgecolor=INK, markeredgewidth=1.3, zorder=3)
for i, a, e in zip(idx, exact, est):
    if a >= 0.05:
        ax.text(i, max(a, e) + 0.07, f"{a * 100:.0f}%", ha="center", va="bottom", fontsize=S(8.5), color=SUB)
for g in (0.25, 0.5, 0.75, 1.0):
    ax.axhline(g, color=HAIR, lw=0.6, zorder=1)
ax.set_xlim(-0.6, len(idx) - 0.4)
ax.set_ylim(0, 1.22)
ax.set_xticks(idx)
ax.set_xticklabels(["M"] + [f"+{i}" for i in idx[1:]])
# Legend, drawn as text so it sits in the panel's own type.
ly = 4.72
fig.add_artist(plt.Line2D([(xe + 2.05) / W], [(ly + 0.06) / H], marker="s", markersize=8, color=PEPTIDE_COLORS[0], transform=fig.transFigure))
T(xe + 2.17, ly, "from composition", size=8.5, color=INK)
fig.add_artist(plt.Line2D([(xe + 2.05) / W], [(ly - 0.2) / H], marker="o", markersize=7, markerfacecolor="white", markeredgecolor=INK, markeredgewidth=1.3, color=INK, transform=fig.transFigure))
T(xe + 2.17, ly - 0.26, "averagine, mass only", size=8.5, color=INK)
T(xe + 1.875, 2.3, "isotope peak (M = monoisotopic)", size=9.5, color=SUB, ha="center")

# ---------------------------------------------------------------- 5 fragments
header(xf, 5.5, 5, 'pt.fragment(peptide, ["b", "y"])', f"{len(D['fragments'])} fragment ions at charge 1")
cres = D["chosen_residues"]
fw = RGT - xf
fstep = (fw - 0.5) / len(cres)
yl = 4.3
centres = sequence_row(xf + 0.25, fstep, yl, cres, set(D["chosen_mod_sites"]))
if D["chosen_has_nterm_mod"]:
    T(centres[0] - fstep * 0.45, yl, "Ac-", size=8.5, color=MOD, weight="bold", ha="right")
for cx in centres[:-1]:
    bx = cx + fstep / 2
    line(bx, yl + 0.08, bx, yl + 0.36, color=BLUE, lw=1.1)
    line(bx, yl + 0.36, bx - 0.1, yl + 0.36, color=BLUE, lw=1.1)
    line(bx, yl + 0.08, bx, yl - 0.14, color=RED, lw=1.1)
    line(bx, yl - 0.14, bx + 0.1, yl - 0.14, color=RED, lw=1.1)
ax = AX(xf, 2.8, fw, 1.05)
ax.spines["bottom"].set_visible(False)
ax.axhline(0, color=INK, lw=0.8)
for f in D["fragments"]:
    up = f["ion"] == "b"
    ax.vlines(f["mz"], 0, 1 if up else -1, colors=BLUE if up else RED, linewidths=1.3)
ax.set_ylim(-1.05, 1.05)
ax.set_xlim(100, 1400)
ax.set_xticks([400, 800, 1200])
ax.tick_params(axis="x", length=0, pad=3)
T(xf - 0.08, 2.8 + 1.05 * 0.76, "b", size=10, color=BLUE, weight="bold", ha="right", va="center")
T(xf - 0.08, 2.8 + 1.05 * 0.24, "y", size=10, color=RED, weight="bold", ha="right", va="center")
T(xf + fw / 2, 2.3, "fragment m/z", size=9.5, color=SUB, ha="center")

line(L, 1.98, RGT, 1.98)

# ---------------------------------------------------------------- 6 localization
loc = D["localization"]
isos = loc["isomers"]
header(L, 1.55, 6, "pt.localization_isomers(peptide)", f"Phospho on T or S: {len(isos)} isomers")
lres = loc["residues"]
lstep = 0.36
lx0 = L + 0.25
rows = (0.72, 0.2)
# The cut that separates the candidate sites: the site-determining ions on either side of it.
cut = isos[0]["ions"][0]["position"]
for iso, yr in zip(isos, rows):
    cs = sequence_row(lx0, lstep, yr, lres, {iso["site"]}, size=12)
    line(cs[iso["site"]], yr + 0.25, cs[iso["site"]], yr + 0.36, color=MOD, lw=1.4)
bx = lx0 + cut * lstep
line(bx, rows[1] - 0.12, bx, rows[0] + 0.42, color=SUB, lw=0.9)
xt = 4.6
header(xt, 1.55, 7, "pt.site_determining_ions(isomers)", "the ions no other isomer can explain")
ions = [i["ion"] + str(i["position"]) for i in isos[0]["ions"]]
cols = [xt + 0.1 + k * 1.75 for k in range(len(ions))]
for iso, yr in zip(isos, rows):
    for c, ion in zip(cols, iso["ions"]):
        color = BLUE if ion["ion"] == "b" else RED
        T(c, yr, f"{ion['ion']}{ion['position']}", size=10, color=color, weight="bold")
        T(c + 0.38, yr, f"{ion['mz']:.4f}", size=10, family=MONO, color=INK)
delta = abs(isos[0]["ions"][0]["mz"] - isos[1]["ions"][0]["mz"])
T(cols[-1] + 1.65, 0.72, f"\u0394 {delta:.4f}", size=10, color=MOD, weight="bold")
T(cols[-1] + 1.65, 0.47, "the phosphate moves", size=9, color=SUB)
T(cols[-1] + 1.65, 0.24, "across the cut", size=9, color=SUB)

# ---------------------------------------------------------------- footer
line(L, -0.12, RGT, -0.12)
t = T(L, -0.36, "COMPUTED WITH PEPTACULAR " + D["peptacular_version"] + "  \u00b7  ", size=8.5, weight="bold")
T(L + width(t), -0.36, D["sequence"], size=8.5, color=SUB, family=MONO)

out = pathlib.Path(sys.argv[1])
out.parent.mkdir(parents=True, exist_ok=True)
fig.savefig(out.with_suffix(".png"), dpi=300, bbox_inches="tight", pad_inches=0.25)
fig.savefig(out.with_suffix(".pdf"), bbox_inches="tight", pad_inches=0.25)
print("wrote", out.with_suffix(".png"), out.with_suffix(".pdf"))
