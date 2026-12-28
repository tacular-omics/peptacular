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
# Each edit is a chain of (method name, arguments) applied in place to the parsed peptide.
EDITS = [
    [("append_internal_mod_at_index", 0, "Oxidation")],
    [("append_static_mod", "[TMT6plex]@K"), ("set_charge", CHARGE)],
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

n = len(peptide.stripped_sequence)
envelope = [{"mass": p.mass, "abundance": p.abundance} for p in pt.isotopic_distribution(peptide)]


def carried(ion, position):
    """Names of the modifications on the residues a b or y ion contains."""
    covered = range(position) if ion == "b" else range(n - position, n)
    names = [m["name"] for m in mods if m["index"] in covered or (m["index"] < 0 and 0 in covered)]
    return names


# max_length leaves out b11 and y11: they span the whole peptide, so no backbone bond is cleaved
# (y11 is the intact [M+H]+ and b11 is that minus water).
fragments = [
    {"ion": str(f.ion_type), "position": f.position, "mz": f.mz, "carries": carried(str(f.ion_type), f.position)}
    for f in peptide.fragment(["b", "y"], charges=[1], max_length=len(peptide) - 1)
]

def state(annotation):
    """Which residues carry which modification, read back from the annotation itself."""
    sites = {str(i): next(iter(m)).value.tags[0].name for i, m in annotation.internal_mods.items()}
    for rule in annotation.static_mods or []:
        name = rule.value.modifications[0].tags[0].name if hasattr(rule.value.modifications[0], "tags") else str(rule.value.modifications[0])
        for i in rule.value.find_indexes(annotation.stripped_sequence):
            sites.setdefault(str(i), name)
    nterm = next(iter(annotation.nterm_mods)).value.tags[0].name if annotation.nterm_mods else None
    return {"sites": sites, "nterm": nterm, "charge": annotation.charge}


edits = [{"call": "", "proforma": peptide.serialize(), "state": state(peptide)}]
for chain in EDITS:
    for name, *args in chain:
        getattr(peptide, name)(*args)
    call = "".join(f".{name}({', '.join(json.dumps(a) for a in args)})" for name, *args in chain)
    edits.append({"call": call, "proforma": peptide.serialize(), "state": state(peptide)})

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
    "envelope": envelope,
    "fragments": fragments,
    "edits": edits,
    "written": written,
}
(out / "stages.json").write_text(json.dumps(stages, indent=1) + "\n")
print(f"peptacular {pt.__version__}: {len(mods)} modifications, {len(envelope)} isotope peaks, {len(fragments)} fragments, {len(edits) - 1} edits")
