"""Compute the values drawn in the workflow figure (Figure 1) and cache them as JSON.

Every value in data/stages.json comes from a peptacular call made here, so the figure
shows what the library returns rather than what was typed into a drawing. Run it with the
released version the paper describes:

    uv run --isolated --no-project --with peptacular==5.2.0 python paper/figure/compute.py paper/figure/data

The figure follows one peptide: parse it, calculate on it, modify it and write it back out.
"""

import json
import pathlib
import sys

import peptacular as pt

SEQUENCE = "[Acetyl]-MAS[Phospho]PEPTIDEK"
CHARGE = 2
# Each edit is a method name and its arguments, applied in place to the parsed peptide.
EDITS = [
    ("append_internal_mod_at_index", 0, "Oxidation"),
    ("append_static_mod", "[TMT6plex]@K"),
    ("set_charge", CHARGE),
]

out = pathlib.Path(sys.argv[1])
out.mkdir(parents=True, exist_ok=True)

peptide = pt.parse(SEQUENCE)
mods = [{"index": -1, "name": next(iter(peptide.nterm_mods)).value.tags[0].name}] if peptide.nterm_mods else []
mods += [{"index": i, "name": next(iter(m)).value.tags[0].name} for i, m in sorted(peptide.internal_mods.items())]

calculations = [
    {"call": "pt.mass(peptide)", "value": f"{pt.mass(peptide):.4f} Da"},
    {"call": f"pt.mz(peptide, charge={CHARGE})", "value": f"{pt.mz(peptide, charge=CHARGE):.4f}"},
    {"call": "pt.chem_formula(pt.comp(peptide))", "formula": pt.chem_formula(pt.comp(peptide))},
]

edits = [{"call": "", "proforma": peptide.serialize()}]
for name, *args in EDITS:
    getattr(peptide, name)(*args)
    edits.append({"call": f".{name}({', '.join(json.dumps(a) for a in args)})", "proforma": peptide.serialize()})

written = [
    {"call": "peptide.serialize()", "value": peptide.serialize()},
    {"call": "pt.condense_static_mods(peptide)", "value": pt.condense_static_mods(peptide)},
    {"call": "pt.strip_mods(peptide)", "value": pt.strip_mods(peptide)},
]

stages = {
    "peptacular_version": pt.__version__,
    "sequence": SEQUENCE,
    "residues": pt.parse(SEQUENCE).stripped_sequence,
    "mods": mods,
    "charge": CHARGE,
    "calculations": calculations,
    "edits": edits,
    "written": written,
}
(out / "stages.json").write_text(json.dumps(stages, indent=1) + "\n")
print(f"peptacular {pt.__version__}: {len(mods)} modifications, {len(edits) - 1} edits")
