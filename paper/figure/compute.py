"""Compute the numbers drawn in the workflow figure (Figure 1) and cache them as JSON.

Every value in data/stages.json comes from a peptacular call made here, so the figure
shows what the library returns rather than what was typed into a drawing. Run it with the
released version the paper describes:

    uv run --isolated --no-project --with peptacular==5.2.0 python paper/figure/compute.py paper/figure/data

The figure follows one chain: parse a protein, digest it, take one peptide, calculate its
mass, composition, properties, isotope envelope and fragment ions, enumerate its
modified peptidoforms, and write one of them back out.
"""

import json
import pathlib
import sys

import peptacular as pt

PROTEIN = "[Acetyl]-MAS[Phospho]PEPTIDEKAVMDCLTSHNQWERGLYK"
ENZYME = "trypsin"
CHARGE = 2
STATIC = {"C": ["Carbamidomethyl"]}
VARIABLE = {"M": ["Oxidation"], "S": ["Phospho"], "T": ["Phospho"]}

out = pathlib.Path(sys.argv[1])
out.mkdir(parents=True, exist_ok=True)

protein = pt.parse(PROTEIN)
mods = [{"index": -1, "name": next(iter(protein.nterm_mods)).value.tags[0].name}] if protein.nterm_mods else []
mods += [{"index": i, "name": next(iter(m)).value.tags[0].name} for i, m in sorted(protein.internal_mods.items())]

peptides = [
    {"sequence": seq, "start": span.start, "end": span.end, "mass": pt.mass(seq)}
    for seq, span in pt.digest(PROTEIN, enzyme=ENZYME)
]

# The peptide the rest of the figure follows: the product that carries a cysteine.
chosen_index = next(i for i, p in enumerate(peptides) if "C" in p["sequence"])
peptide = peptides[chosen_index]["sequence"]

# Edit the peptide one call at a time. Each step's ProForma string and mass are recorded.
EDITS = [
    ("append_static_mod", "[Carbamidomethyl]@C"),
    ("append_internal_mod_at_index", 7, "Phospho"),
    ("append_nterm_mod", "TMT6plex"),
    ("set_charge", CHARGE),
]
annotation = pt.parse(peptide)
edits = [{"call": "pt.parse(peptide)", "proforma": annotation.serialize(), "mass": pt.mass(annotation)}]
for name, *args in EDITS:
    getattr(annotation, name)(*args)
    edits.append({"call": f".{name}({', '.join(repr(a) for a in args)})", "proforma": annotation.serialize(), "mass": pt.mass(annotation), "mz": pt.mz(annotation)})
peptidoform = annotation.serialize()
calc = {
    "formula": pt.chem_formula(pt.comp(peptidoform)),
    "mz": pt.mz(peptidoform),
    "envelope": [{"mass": p.mass, "abundance": p.abundance} for p in pt.isotopic_distribution(peptidoform)],
    "fragments": [{"ion": str(f.ion_type), "position": f.position, "mz": f.mz} for f in pt.fragment(peptidoform, ion_types=["b", "y"], charges=[1])],
}

properties = {
    "mass": pt.mass(peptide),
    "mz": pt.mz(peptide, charge=CHARGE),
    "formula": pt.chem_formula(pt.comp(peptide)),
    "pi": pt.pi(peptide),
    "hydrophobicity": pt.hydrophobicity(peptide),
}
envelope = [{"mass": p.mass, "abundance": p.abundance} for p in pt.isotopic_distribution(peptide)]
# The averagine estimate from the neutral mass alone, the fallback for a sequence with no composition.
averagine = [{"mass": p.mass, "abundance": p.abundance} for p in pt.estimate_isotopic_distribution(pt.mass(peptide))]
fragments = [{"ion": str(f.ion_type), "position": f.position, "mz": f.mz} for f in pt.fragment(peptide, ion_types=["b", "y"], charges=[1])]

peptidoforms = []
for form in pt.modify(peptide, internal_static=STATIC, internal_variable=VARIABLE):
    annotation = pt.parse(form)
    peptidoforms.append(
        {
            "sequence": form,
            "mods": {str(i): next(iter(m)).value.tags[0].name for i, m in annotation.internal_mods.items()},
            "mass": pt.mass(form),
        }
    )

# The peptidoform written back out: one with an oxidation and a phosphoserine.
written = next(p["sequence"] for p in peptidoforms if "Oxidation" in p["sequence"] and "S[Phospho]" in p["sequence"])
ms2pip_sequence, ms2pip_mods = pt.to_ms2_pip(written)
serialized = {
    "peptidoform": written,
    "proforma": pt.serialize(pt.parse(written)),
    "proforma_charged": pt.parse(written).set_charge(CHARGE).serialize(),
    "ms2pip": [ms2pip_sequence, ms2pip_mods],
}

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
    "properties": properties,
    "envelope": envelope,
    "averagine": averagine,
    "fragments": fragments,
    "static": STATIC,
    "variable": VARIABLE,
    "peptidoforms": peptidoforms,
    "edits": edits,
    "peptidoform": peptidoform,
    "calc": calc,
    "serialized": serialized,
}
(out / "stages.json").write_text(json.dumps(stages, indent=1) + "\n")
print(f"peptacular {pt.__version__}: {len(peptides)} peptides, {len(envelope)} isotope peaks, {len(fragments)} fragments, {len(peptidoforms)} peptidoforms")
