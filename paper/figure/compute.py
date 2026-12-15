"""Compute the numbers drawn in the workflow figure (Figure 1) and cache them as JSON.

Every value in data/stages.json comes from a peptacular call made here, so the figure
shows what the library returns rather than what was typed into a drawing. Run it with the
released version the paper describes:

    uv run --isolated --no-project --with peptacular==5.2.0 python paper/figure/compute.py paper/figure/data
"""

import json
import pathlib
import sys

import peptacular as pt

SEQUENCE = "[Acetyl]-MAS[Phospho]PEPTIDEKLM[Oxidation]NQWERGAVFTSHCK"
ENZYME = "trypsin"
CHARGE = 2

out = pathlib.Path(sys.argv[1])
out.mkdir(parents=True, exist_ok=True)

annotation = pt.parse(SEQUENCE)
residues = annotation.stripped_sequence
mods = [{"index": -1, "name": "Acetyl"}]
mods += [{"index": i, "name": next(iter(m)).value.tags[0].name} for i, m in sorted(annotation.internal_mods.items())]

peptides = []
for peptide, span in pt.digest(SEQUENCE, enzyme=ENZYME):
    peptides.append(
        {
            "sequence": peptide,
            "start": span.start,
            "end": span.end,
            "mass": pt.mass(peptide),
            "mz": pt.mz(peptide, charge=CHARGE),
        }
    )

chosen = peptides[0]["sequence"]
envelope = [{"mass": p.mass, "abundance": p.abundance} for p in pt.isotopic_distribution(chosen)]
fragments = [
    {"ion": str(f.ion_type), "position": f.position, "mz": f.mz}
    for f in pt.fragment(chosen, ion_types=["b", "y"], charges=[1])
]

stages = {
    "peptacular_version": pt.__version__,
    "sequence": SEQUENCE,
    "residues": residues,
    "mods": mods,
    "mass": pt.mass(SEQUENCE),
    "enzyme": ENZYME,
    "charge": CHARGE,
    "peptides": peptides,
    "chosen": chosen,
    "chosen_residues": pt.parse(chosen).stripped_sequence,
    "chosen_unmodified_mass": pt.mass(pt.strip_mods(chosen)),
    "envelope": envelope,
    "fragments": fragments,
}
(out / "stages.json").write_text(json.dumps(stages, indent=1) + "\n")
print(f"peptacular {pt.__version__}: {len(peptides)} peptides, {len(envelope)} isotope peaks, {len(fragments)} fragments")
