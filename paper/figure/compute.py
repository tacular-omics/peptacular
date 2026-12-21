"""Compute the numbers drawn in the workflow figure (Figure 1) and cache them as JSON.

Every value in data/stages.json comes from a peptacular call made here, so the figure
shows what the library returns rather than what was typed into a drawing. Run it with the
released version the paper describes:

    uv run --isolated --no-project --with peptacular==5.2.0 python paper/figure/compute.py paper/figure/data

The figure follows one chain: parse a protein, digest it, take one peptide, edit it,
calculate on the edited peptidoform, fragment it and write it back out.
"""

import json
import pathlib
import sys

import peptacular as pt

PROTEIN = "[Acetyl]-MAS[Phospho]PEPTIDEKAVMDCLTSHNQWERGLYK"
ENZYME = "trypsin"
CHARGE = 2
# Each edit is a method name and its arguments, applied in place to the parsed peptide.
EDITS = [
    ("append_internal_mod_at_index", 0, "Oxidation"),
    ("append_static_mod", "[TMT6plex]@K"),
    ("set_charge", CHARGE),
]

out = pathlib.Path(sys.argv[1])
out.mkdir(parents=True, exist_ok=True)

protein = pt.parse(PROTEIN)
mods = [{"index": -1, "name": next(iter(protein.nterm_mods)).value.tags[0].name}] if protein.nterm_mods else []
mods += [{"index": i, "name": next(iter(m)).value.tags[0].name} for i, m in sorted(protein.internal_mods.items())]

# Digest the annotation: each span slices the protein into a peptide annotation that keeps
# its modifications, so nothing is parsed again.
spans = list(protein.digest_spans(ENZYME))
peptides = [{"sequence": protein[span].serialize(), "start": span.start, "end": span.end} for span in spans]

# The peptide the rest of the figure follows: the first product, which carries two modifications.
chosen_index = 0
annotation = protein[spans[chosen_index]]
peptide = annotation.serialize()
edits = [{"call": f"protein[spans[{chosen_index}]]", "proforma": peptide}]
for name, *args in EDITS:
    getattr(annotation, name)(*args)
    edits.append({"call": f".{name}({', '.join(json.dumps(a) for a in args)})", "proforma": annotation.serialize()})
peptidoform = annotation.serialize()

calculations = [
    {"call": "peptidoform.neutral_mass()", "value": f"{pt.parse(peptidoform).neutral_mass():.4f} Da"},
    {"call": "pt.mz(peptidoform)", "value": f"{pt.mz(peptidoform):.4f}"},
    {"call": "pt.chem_formula(pt.comp(peptidoform))", "formula": pt.chem_formula(pt.comp(peptidoform))},
]
fragments = [{"ion": str(f.ion_type), "position": f.position, "mz": f.mz} for f in pt.fragment(peptidoform, ion_types=["b", "y"], charges=[1])]
written = [
    {"call": "peptidoform.serialize()", "value": pt.serialize(pt.parse(peptidoform))},
    {"call": "pt.condense_static_mods(peptidoform)", "value": pt.condense_static_mods(peptidoform)},
    {"call": "pt.strip_mods(peptidoform)", "value": pt.strip_mods(peptidoform)},
]

stages = {
    "peptacular_version": pt.__version__,
    "protein": PROTEIN,
    "residues": protein.stripped_sequence,
    "mods": mods,
    "protein_mass": pt.mass(PROTEIN),
    "enzyme": ENZYME,
    "charge": CHARGE,
    "peptides": peptides,
    "chosen_index": chosen_index,
    "peptide": peptide,
    "edits": edits,
    "peptidoform": peptidoform,
    "calculations": calculations,
    "fragments": fragments,
    "written": written,
}
(out / "stages.json").write_text(json.dumps(stages, indent=1) + "\n")
print(f"peptacular {pt.__version__}: {len(peptides)} peptides, {len(edits) - 1} edits, {len(fragments)} fragments")
