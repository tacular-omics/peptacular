"""Workflow figure (Figure 1) for peptacular, drawn from data/stages.json.

compute.py makes every number here by calling peptacular, and this script only draws them.
Usage: python paper/figure/draw.py paper/figures/workflow
"""

import difflib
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
SUBSCRIPT = str.maketrans("0123456789", "₀₁₂₃₄₅₆₇₈₉")
SUPER = str.maketrans("0123456789", "⁰¹²³⁴⁵⁶⁷⁸⁹")
# One colour per modification, used for its residue tile, its tag, its ions and its ProForma text.
MODC = {"Acetyl": "#0E9F8E", "Phospho": "#E8710A", "Oxidation": "#7C3AED", "TMT6plex": "#DB2777"}

W, H = 12.0, 8.1
# The figure prints at about 5.4 in wide on a JOSS page (45% of W), so text below 12 pt
# is enlarged by FS to stay legible there. Headers, titles and big numbers are not.
FS = 1.3
L, RGT = 0.45, 11.6


def S(size):
    return size * FS if size < 12 else size


def tint(color, a):
    """Blend a hex colour toward white: a=1 is the colour, a=0 is white."""
    r, g, b = (int(color[i : i + 2], 16) for i in (1, 3, 5))
    return "#%02x%02x%02x" % tuple(round(255 - (255 - c) * a) for c in (r, g, b))


fig = plt.figure(figsize=(W, H), dpi=300)
fig.patch.set_facecolor("white")


def T(x, y, s, size=10, color=INK, weight="regular", family=SANS, ha="left", va="baseline", **k):
    return fig.text(x / W, y / H, s, fontsize=S(size), color=color, fontweight=weight, fontfamily=family, ha=ha, va=va, **k)


def width(text):
    return text.get_window_extent(fig.canvas.get_renderer()).width / fig.dpi


def line(x0, y0, x1, y1, color=HAIR, lw=0.8):
    fig.add_artist(plt.Line2D([x0 / W, x1 / W], [y0 / H, y1 / H], color=color, lw=lw, solid_capstyle="butt"))


def box(x, y, w, h, face, edge="none", lw=0.0, r=0.06, z=0):
    fig.add_artist(FancyBboxPatch((x / W, y / H), w / W, h / H, boxstyle=f"round,pad=0,rounding_size={r / W}", facecolor=face, edgecolor=edge, linewidth=lw, transform=fig.transFigure, zorder=z))


def AX(x, y, w, h):
    ax = fig.add_axes([x / W, y / H, w / W, h / H])
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.spines["bottom"].set_color(INK)
    ax.spines["bottom"].set_linewidth(0.8)
    ax.set_yticks([])
    ax.patch.set_alpha(0)
    ax.tick_params(axis="x", colors=SUB, labelsize=S(8.5), length=2.5, width=0.7, pad=2)
    return ax


def header(x, y, n, title, note):
    """Panel heading: number, a one-word title and a short note on one line. Code goes below."""
    fig.add_artist(plt.Line2D([(x + 0.14) / W], [(y + 0.07) / H], marker="o", markersize=15, color=INK, transform=fig.transFigure))
    T(x + 0.14, y + 0.07, str(n), size=10, color="white", weight="bold", ha="center", va="center")
    t = T(x + 0.38, y, title, size=12, color=INK, weight="bold")
    T(x + 0.38 + width(t) + 0.18, y, note, size=10, color=SUB)


def char_width(size):
    t = T(0, 0, "0" * 20, size=size, family=MONO)
    w = width(t) / 20
    t.remove()
    return w


TOKEN = re.compile(r"(?P<static><\[(?P<sname>[^\]]+)\]@[A-Z]+>)|(?P<mod>\[(?P<mname>[^\]]+)\])|(?P<charge>/\d+)|(?P<other>.)")


def proforma(x, y, text, size=8.5, new=None):
    """Draw a ProForma string with each modification in its colour. `new` lists (start, end)
    character ranges drawn on a tinted background, the text one edit added."""
    cw = char_width(size)
    for start, stop in new or ():
        box(x + start * cw - 0.03, y - 0.075, (stop - start) * cw + 0.06, 0.27, tint(MOD, 0.14), r=0.04, z=0)
    i = 0
    for m in TOKEN.finditer(text):
        tok = m.group(0)
        if m.group("static") or m.group("mod"):
            name = m.group("sname") or m.group("mname")
            T(x + i * cw, y, tok, size=size, family=MONO, color=MODC.get(name, MOD), weight="bold")
        elif m.group("charge"):
            T(x + i * cw, y, tok, size=size, family=MONO, color=INK, weight="bold")
        else:
            T(x + i * cw, y, tok, size=size, family=MONO, color=INK if tok.isalpha() else SUB)
        i += len(tok)
    return x + i * cw


def ribbon(x0, yc, residues, sites, nterm, charge, tile, size, tags=False, new=()):
    """Residues as tiles. A modified residue is tinted in its modification's colour; a new one
    has a heavier edge. The N-terminal modification is a pill before the first tile and the
    charge a badge after the last."""
    pitch = tile * 1.12
    if nterm:
        c = MODC.get(nterm, MOD)
        box(x0 - 0.3 * tile - 0.06, yc - tile * 0.32, 0.3 * tile, tile * 0.64, tint(c, 0.85), r=0.03)
        if tags:
            T(x0 - 0.15 * tile - 0.06, yc + tile * 0.62, nterm, size=9.5, color=c, weight="bold", ha="right")
    for i, aa in enumerate(residues):
        name = sites.get(str(i))
        cx = x0 + i * pitch
        c = MODC.get(name, MOD) if name else None
        face = tint(c, 0.2) if c else PANEL
        edge = c if c else "none"
        box(cx, yc - tile / 2, tile, tile, face, edge, lw=(2.0 if i in new else 1.1) if c else 0, r=tile * 0.18)
        T(cx + tile / 2, yc, aa, size=size, family=MONO, weight="bold" if c else "medium", color=c if c else INK, ha="center", va="center")
        if tags and c:
            line(cx + tile / 2, yc + tile / 2 + 0.04, cx + tile / 2, yc + tile / 2 + 0.16, color=c, lw=1.3)
            T(cx + tile / 2, yc + tile / 2 + 0.22, name, size=9.5, color=c, weight="bold", ha="center")
    end = x0 + len(residues) * pitch
    if charge:
        fig.add_artist(plt.Line2D([(end + tile * 0.3) / W], [yc / H], marker="o", markersize=tile * 40, color=INK, transform=fig.transFigure))
        T(end + tile * 0.3, yc, f"{charge}+", size=size * 0.62, color="white", weight="bold", ha="center", va="center")
    return end


def formula_text(formula):
    out = ""
    for iso, sym, count in re.findall(r"\[?(\d*)([A-Z][a-z]?)(\d*)\]?", formula):
        out += iso.translate(SUPER) + sym + count.translate(SUBSCRIPT)
    return out


def changed(prev, cur):
    """The character ranges of cur that an edit inserted or replaced, one per change."""
    ops = difflib.SequenceMatcher(None, prev, cur, autojunk=False).get_opcodes()
    return [(j1, j2) for tag, _, _, j1, j2 in ops if tag in ("insert", "replace")]


residues = D["residues"]
base = D["edits"][0]["state"]

# ---------------------------------------------------------------- title
t = T(L, 7.85, "pep", size=34, color=BLUE, weight="bold")
T(L + width(t), 7.85, "tacular", size=34, color=RED, weight="bold")
T(L, 7.47, "Parse a ProForma peptide, calculate on it, modify it and write it back out. Every call reads the modifications.", size=12, color=INK)

# ---------------------------------------------------------------- 1 parse: the call, its input string, and the annotation it returns
header(L, 6.95, 1, "Parse", "a ProForma string becomes an annotation")
yr = 6.38
t = T(L + 0.38, yr - 0.07, "peptide = pt.parse(", size=9.5, family=MONO, color=BLUE, weight="bold")
x = L + 0.38 + width(t)
t = T(x, yr - 0.07, '"', size=9.5, family=MONO, color=INK)
x = proforma(x + width(t), yr - 0.07, D["sequence"], size=9.5)
t = T(x, yr - 0.07, '"', size=9.5, family=MONO, color=INK)
x += width(t)
t = T(x, yr - 0.07, ")", size=9.5, family=MONO, color=BLUE, weight="bold")
ax0 = x + width(t) + 0.25
line(ax0, yr, ax0 + 0.45, yr, color=SUB, lw=1.2)
fig.add_artist(plt.Line2D([(ax0 + 0.45) / W], [yr / H], marker=">", markersize=7, color=SUB, transform=fig.transFigure))
ribbon(ax0 + 0.85, yr, residues, base["sites"], base["nterm"], None, tile=0.34, size=11, tags=True)

line(L, 5.95, RGT, 5.95)

# ---------------------------------------------------------------- 2 calculate
header(L, 5.6, 2, "Calculate", "every result counts both modifications")
for k, c in enumerate(D["calculations"]):
    y = 4.85 - k * 0.87
    T(L + 0.38, y + 0.21, c["call"].replace("pt.chem_formula(pt.comp(peptide))", "pt.comp(peptide)"), size=8, family=MONO, color=BLUE, weight="bold")
    T(L + 0.38, y - 0.08, c.get("value") or formula_text(c["formula"]), size=12, color=INK, weight="medium")

# isotope envelope
xi = 3.75
T(xi, 5.1, "pt.isotopic_distribution(peptide)", size=8, family=MONO, color=BLUE, weight="bold")
ax = AX(xi, 3.4, 2.85, 1.45)
env = D["envelope"]
idx = list(range(len(env)))
ab = [e["abundance"] for e in env]
ax.bar(idx, ab, width=0.66, color=[tint(BLUE, 0.35 + 0.65 * a) for a in ab], zorder=2)
for i, a in zip(idx, ab):
    if a >= 0.05:
        ax.text(i, a + 0.04, f"{a * 100:.0f}", ha="center", va="bottom", fontsize=S(7.5), color=SUB)
ax.set_xlim(-0.6, len(idx) - 0.4)
ax.set_ylim(0, 1.2)
ax.set_xticks(idx)
ax.set_xticklabels(["M"] + [f"+{i}" for i in idx[1:]])
T(xi + 1.42, 2.98, f"isotope peak, M = {env[0]['mass']:.2f} Da", size=8.5, color=SUB, ha="center")

# fragments: a ladder on the sequence above a mirrored stick spectrum
xf = 7.15
T(xf, 5.1, 'pt.fragment(peptide, ["b", "y"])', size=8, family=MONO, color=BLUE, weight="bold")
n = len(residues)
tile = 0.27
lx0 = xf + 0.55
ly = 4.62
ribbon(lx0, ly, residues, base["sites"], base["nterm"], None, tile=tile, size=8.5)
pitch = tile * 1.12
for i in range(1, n):
    bx = lx0 + i * pitch - (pitch - tile) / 2
    line(bx, ly + tile / 2 + 0.02, bx, ly + tile / 2 + 0.12, color=BLUE, lw=1.0)
    line(bx, ly + tile / 2 + 0.12, bx - 0.07, ly + tile / 2 + 0.12, color=BLUE, lw=1.0)
    line(bx, ly - tile / 2 - 0.02, bx, ly - tile / 2 - 0.12, color=RED, lw=1.0)
    line(bx, ly - tile / 2 - 0.12, bx + 0.07, ly - tile / 2 - 0.12, color=RED, lw=1.0)
ax = AX(xf + 0.3, 3.4, RGT - xf - 0.3, 0.95)
ax.spines["bottom"].set_visible(False)
ax.axhline(0, color=INK, lw=0.8)
frags = D["fragments"]
for f in frags:
    up = f["ion"] == "b"
    c = BLUE if up else RED
    tip = 0.78 if up else -0.78
    ax.vlines(f["mz"], 0, tip, colors=c, linewidths=1.2)
    if "Phospho" in f["carries"]:
        ax.plot([f["mz"]], [tip], "o", markersize=4.2, color=MODC["Phospho"], zorder=3)
ax.set_ylim(-1.1, 1.1)
ax.set_xlim(0, max(f["mz"] for f in frags) * 1.05)
ax.set_xticks([400, 800, 1200])
ax.tick_params(axis="x", length=0, pad=2)
T(xf + 0.22, 3.4 + 0.95 * 0.73, "b", size=9.5, color=BLUE, weight="bold", ha="right", va="center")
T(xf + 0.22, 3.4 + 0.95 * 0.27, "y", size=9.5, color=RED, weight="bold", ha="right", va="center")
n_phos = sum("Phospho" in f["carries"] for f in frags)
fig.add_artist(plt.Line2D([(xf + 0.4) / W], [3.05 / H], marker="o", markersize=4.2, color=MODC["Phospho"], transform=fig.transFigure))
T(xf + 0.5, 2.98, f"{n_phos} of {len(frags)} ions carry the phosphate", size=8.5, color=SUB)
T(RGT, 2.98, "fragment m/z", size=8.5, color=SUB, ha="right")

line(L, 2.7, RGT, 2.7)

# ---------------------------------------------------------------- 3 modify (tiles) -> 4 serialize (text), one row per edit
edits = D["edits"]
xs = 5.6
header(L, 2.25, 3, "Modify", "edited in place by chained methods")
header(xs, 2.25, 4, "Serialize", "written back to ProForma after each edit")
for k in range(1, len(edits)):
    e, prev = edits[k], edits[k - 1]
    y = 1.45 - (k - 1) * 0.72
    st = e["state"]
    new_sites = {int(i) for i in st["sites"]} - {int(i) for i in prev["state"]["sites"]}
    end = ribbon(L + 0.55, y, residues, st["sites"], st["nterm"], st["charge"], tile=0.27, size=8.5, new=new_sites)
    T(L + 0.38, y + 0.21, e["call"], size=8, family=MONO, color=BLUE, weight="bold")
    a0 = end + (0.32 if st["charge"] else 0.1)
    line(a0, y, xs + 0.2, y, color=FAINT, lw=1.1)
    fig.add_artist(plt.Line2D([(xs + 0.25) / W], [y / H], marker=">", markersize=6, color=FAINT, transform=fig.transFigure))
    T(xs + 0.38, y + 0.21, "peptide.serialize()", size=8, family=MONO, color=BLUE, weight="bold")
    proforma(xs + 0.38, y - 0.07, e["proforma"], size=8.5, new=changed(prev["proforma"], e["proforma"]))

# ---------------------------------------------------------------- footer
line(L, 0.38, RGT, 0.38)
t = T(L, 0.13, "COMPUTED WITH PEPTACULAR " + D["peptacular_version"], size=8.5, weight="bold")
lx = RGT
for name in reversed(list(MODC)):
    t = T(lx, 0.13, name, size=8.5, color=MODC[name], weight="bold", ha="right")
    lx -= width(t) + 0.25

out = pathlib.Path(sys.argv[1])
out.parent.mkdir(parents=True, exist_ok=True)
fig.savefig(out.with_suffix(".png"), dpi=300, bbox_inches="tight", pad_inches=0.25)
fig.savefig(out.with_suffix(".pdf"), bbox_inches="tight", pad_inches=0.25)
print("wrote", out.with_suffix(".png"), out.with_suffix(".pdf"))
