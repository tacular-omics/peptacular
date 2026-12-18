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

SEQUENCE = "[Acetyl]-MAS[Phospho]PEPTIDEKLM[Oxidation]NQWERGAVF(TS)[Phospho]HCK"
ENZYME = "trypsin"
CHARGE = 2

out = pathlib.Path(sys.argv[1])
out.mkdir(parents=True, exist_ok=True)

annotation = pt.parse(SEQUENCE)
residues = annotation.stripped_sequence
mods = [{"index": -1, "name": "Acetyl"}]
mods += [{"index": i, "name": next(iter(m)).value.tags[0].name} for i, m in sorted(annotation.internal_mods.items())]
# A modification on a range of residues, (TS)[Phospho], whose site is not known.
ranges = [{"start": iv.start, "end": iv.end, "name": next(iter(iv.mods)).value.tags[0].name} for iv in annotation.intervals]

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
chosen_annotation = pt.parse(chosen)
envelope = [{"mass": p.mass, "abundance": p.abundance} for p in pt.isotopic_distribution(chosen)]
# The averagine estimate from the neutral mass alone, the fallback for a sequence with no composition.
averagine = [{"mass": p.mass, "abundance": p.abundance} for p in pt.estimate_isotopic_distribution(pt.mass(chosen))]
fragments = [
    {"ion": str(f.ion_type), "position": f.position, "mz": f.mz}
    for f in pt.fragment(chosen, ion_types=["b", "y"], charges=[1])
]

# The peptide that carries the range modification, expanded into one peptidoform per candidate site.
ambiguous = next(p["sequence"] for p in peptides if "(" in p["sequence"])
isomers = pt.localization_isomers(ambiguous)
site_ions = pt.site_determining_ions(isomers)
localization = {
    "peptide": ambiguous,
    "residues": pt.parse(ambiguous).stripped_sequence,
    "isomers": [
        {
            "sequence": iso.serialize(),
            "site": next(iter(iso.internal_mods)),
            "ions": [{"ion": str(f.ion_type), "position": f.position, "mz": f.mz} for f in ions],
        }
        for iso, ions in zip(isomers, site_ions)
    ],
}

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
    "chosen_residues": chosen_annotation.stripped_sequence,
    "chosen_mod_sites": sorted(chosen_annotation.internal_mods),
    "chosen_has_nterm_mod": bool(chosen_annotation.nterm_mods),
    "ranges": ranges,
    "chosen_unmodified_mass": pt.mass(pt.strip_mods(chosen)),
    "envelope": envelope,
    "averagine": averagine,
    "localization": localization,
    "fragments": fragments,
}
(out / "stages.json").write_text(json.dumps(stages, indent=1) + "\n")
print(f"peptacular {pt.__version__}: {len(peptides)} peptides, {len(envelope)} isotope peaks, {len(fragments)} fragments, {len(isomers)} isomers")
