---
title: 'Peptacular: A Python package for amino acid sequence analysis with ProForma 2.1'
tags:
  - Python
  - Proteomics
  - Mass Spectrometry
  - ProForma
  - Bioinformatics
authors:
  - name: Patrick T. Garrett
    orcid: 0000-0002-8434-9693
    affiliation: 1
  - given-names: John R.
    surname: Yates
    suffix: III
    orcid: 0000-0001-5267-1672
    corresponding: true
    affiliation: 1
affiliations:
  - name: 'The Scripps Research Institute, La Jolla, CA 92037, USA'
    index: 1
date: 14 December 2026
bibliography: paper.bib
---
# Summary

Mass spectrometry identifies and characterizes proteins by measuring molecules and their fragments. Interpreting these measurements requires software that accounts for chemical modifications, charge states, and isotope composition [@angel-2012]. peptacular is a Python library for representing and analyzing peptide and protein sequences written in ProForma, the standard notation for modified sequences in proteomics. It supports sequence editing, mass and mass-to-charge ratio (m/z) determination, elemental composition, isotope envelopes, enzymatic digestion, theoretical fragmentation, and physicochemical properties. Every operation reads and returns the same annotation object, so a modification, charge, or isotope label written in the input is still present in the output (\autoref{fig:workflow}). The chemical calculations operate on single peptide chains.

![One ProForma string followed through peptacular. Each panel is headed by the call that produced it: the parsed annotation with its three modifications, the tryptic peptides with their modifications and masses, the mass and m/z of the first peptide, its isotope envelope, and its b and y fragment ions. Every number was computed with peptacular 5.2.0 by `paper/figure/compute.py`.\label{fig:workflow}](figures/workflow.png)

# Statement of need

A proteomics workflow passes the same peptide sequence through many steps. Proteins are digested in silico to build a search space, precursor masses and m/z values are calculated to select candidates, theoretical fragment ions are generated to annotate and score spectra, and sequences are converted between the modified-sequence formats that search engines write and prediction models read. ProForma standardizes how such a sequence records modifications, charge, isotope labels, and ambiguous modification positions [@leduc-2022], and version 2.1 extends the notation with additional chemical and structural annotations [@proforma-2026]. The notation helps only if software carries it through every step. A script that removes modifications before digestion, or rewrites a sequence in a format that cannot express a modification of unknown position, loses that information without an error, and every mass calculated afterwards describes a different molecule. Developers then implement and test this bookkeeping themselves at each step. peptacular targets researchers building analysis scripts, theoretical peptide libraries, and proteomics software who need every operation to read the full ProForma annotation and preserve it.

# State of the field

Several packages overlap with peptacular's scope. `Pyteomics` [@goloborodko-2013; @levitsky-2019] supports ProForma parsing, mass and composition calculations, and fragment generation alongside its historical modX format [@pyteomics-docs]. `spectrum_utils` [@bittremieux-2023] reads ProForma to annotate fragment ions in spectra. `Biopython` [@cock-2009] provides general sequence analysis, including protein property calculations through its ProtParam module [@biopython-protparam]. `mzcore` and the related RustyMS libraries provide ProForma support, chemical representations, and theoretical fragmentation, with Python bindings for selected components [@Schulte_mzcore; @schulte-2025]. `pyOpenMS` [@rost-2014] exposes a broader mass spectrometry toolkit, and current `OpenMS` documentation describes ProForma parsing and conversion [@openms-proforma].

`Pyteomics` comes closest in scope. Its sequence parsing and mass functions predate ProForma and operate on modX strings. Its ProForma support is a separate module whose parsed object calculates mass, composition, and fragments but is not accepted by those functions. Giving every operation full ProForma support would have meant replacing that sequence model, a breaking change for existing users. We therefore built peptacular around one editable ProForma annotation shared by sequence transformations and chemical analysis, so charge, modification, and ambiguity handling are the same in every operation. peptacular is written in pure Python, so it installs without a compiler toolchain, including on free-threaded builds.

# Software design

peptacular is built around one data model. A `ProFormaAnnotation` holds a sequence and every annotation its ProForma string can carry: modifications on each residue and terminus, labile modifications, modifications of unknown position and ambiguous ranges, isotope labels, static modification rules, the charge state and its charge carriers, and peptidoform names. Two APIs share this model. In the object-oriented API, editing methods modify the annotation and return it, which makes chained edits cheap but leaves the object mutable and unhashable, and `inplace=False` returns a copy instead. The functional API accepts a ProForma string, an annotation, or a list of either, and returns plain values or lists that assign directly to `pandas` [@mckinney-2010] DataFrame columns. The object form suits building and inspecting one peptidoform step by step, and the functional form suits tables of sequences.

Reference data come from the companion package `tacular` [@garrett-2026-tacular], which embeds Unimod [@creasy-2004], PSI-MOD [@montecchi-palazzi-2008; @hupo-psi-mod], RESID [@garavelli-2004], XLMOD [@hupo-psi-xlmod], and GNOme [@gnome], together with the element, amino acid, protease, ion type, and neutral loss tables. Embedded data avoid runtime ontology downloads and keep results fixed for a given release, but the ontologies are only as current as the installed version. `tacular` is the only required dependency, and other packages, such as `NumPy` [@harris-2020], are installed only for optional features.

## Parsing

peptacular parses, validates, and serializes the notation of ProForma 2.1 [@proforma-2026] at levels 1, 2, and 3 and in the top-down and glycan extensions, and a parsed string serializes back to an equivalent string. The documentation lists every feature of the specification with an example and its status (<https://peptacular.readthedocs.io/en/latest/proforma_compliance.html>). Parsing checks syntax only. Each modification is stored as written and resolved against reference data when a calculation first needs it, and bounded caches make repeated modifications cheap. This keeps parsing fast and lets annotations that cannot be resolved still be stored, edited, and serialized. The cost is that an unknown modification raises at calculation time rather than at parse time, unless validation is requested when parsing or through `validate()`. Every error is a subclass of `PeptacularError`, so callers can tell a malformed string from an unknown modification or an unsupported operation. Two parts of the notation are stored but not acted on. Placement constraints on a modification are preserved but not applied. Cross-linked and branched peptidoforms are out of scope: inter-chain strings are not parsed, and an intra-chain cross-link parses and returns a precursor mass with the cross-linker counted once but refuses composition and fragmentation. Chimeric assignments, several peptidoforms joined by `+`, are parsed into one annotation per peptidoform through `parse_chimeric()`.

## Execution

Every functional operation can run sequentially, on threads, or on processes. Automatic functional calls use sequential processing below 1,000 inputs, avoiding worker startup costs for small batches. Larger batches use process-based execution on conventional GIL-enabled Python builds and threads on free-threaded builds, where threads run in parallel without the cost of copying inputs between processes. Explicit settings override this selection. A plain call raises on the first input that fails, which suits scripts in which every sequence is expected to be valid. For workflows in which some sequences are unresolved or unsuitable for the requested operation, `batch()` and `iter_batch()` return ordered results with optional per-item error collection, and `iter_batch()` accepts streaming input and reuses one executor across chunks. `diagnose()` runs one operation on one input and returns the diagnostic instead of raising.

## Mass calculation

Precursor mass and m/z have a scalar path that sums residue and modification masses directly, without building fragment objects or copying the annotation. A composition-based path is used when the sequence carries a global isotope label, or on request. In both paths, neutral losses are added to the listed modification masses, intrinsic modification charge and electron mass are accounted for, and protons use the CODATA 2018 mass [@tiesinga-2021]. Charge carriers other than protons, such as sodium adducts, are taken from the ProForma string. `mass()` includes the charge of the annotation, and `neutral_mass()` and `mz()` give the uncharged mass and the mass-to-charge ratio. Not every sequence that parses has a mass. The mass-ambiguous residues B and Z and a bare X have none, although X followed by a mass gap does. Delta-mass tags and bare-mass glycan components have a mass but no elemental composition, so they work with mass and m/z but not with composition.

## Isotope envelopes

BRAIN recurrences generate aggregated isotope envelopes from an elemental composition, with a probability-weighted center mass per nominal isotope peak [@claesen-2012; @dittwald-2014]. Aggregation keeps the calculation fast, but fine structure within a nominal peak is not reported. Global isotope labels, such as uniform carbon-13 labeling, change the composition before the envelope is calculated. Because an envelope needs a composition, a sequence with a delta-mass modification has none, and a separate averagine [@senko-1995] function estimates the envelope from mass alone. Envelopes can be truncated by peak count or by a minimum relative abundance.

## Fragmentation

`fragment()` generates theoretical ions of the terminal series a, b, c, x, y, and z, including the radical and hydrogen-shifted c and z ions of electron-based activation, along with precursor, immonium, internal, and side-chain d, v, and w ions, for any set of charge states, neutral losses, and isotope offsets. Labile modifications contribute to precursor mass and are omitted from fragment ions. Modifications of unknown position and ambiguous ranges prevent fragmentation until a localization is chosen, because the fragment masses depend on the site. Fragments come in three forms, each trading detail for speed. `Fragment` objects are immutable, record the ion type, position, charge, and losses of each ion, and write themselves as mzPAF annotations [@klein-2024]. `fast_fragment()` returns only m/z values grouped by ion type and charge. `fragment_arrays()` returns `NumPy` columns for vectorized matching. Presets give the ion types and neutral losses for seven activation methods: CID, HCD, ETD, ECD, EThcD, EAD, and UVPD, each with a citation to its primary literature.

## Digestion

Digestion takes one of 19 proteases from `tacular` by name, or a regular expression for a custom cleavage rule, and supports missed cleavages, semi-specific and non-specific digestion, and length limits. Each product is returned with a span recording its start, end, and number of missed cleavages in the parent sequence, so products can be mapped back to the protein and sequence coverage calculated. Products keep the modifications on their residues and termini, global isotope labels, and static modification rules. They drop the parent's charge, labile modifications, and modifications of unknown position, because a product is a different molecule and neither of those modification types names a residue. Slicing an annotation, by contrast, keeps all of them, since a slice is a view of the same molecule.

## Peptidoform enumeration

`modify()` builds peptidoforms from static and variable modifications given per residue for the N terminus, C terminus, residues, and labile positions, with a limit on the number of variable modifications per peptidoform, two by default, as search engines do when they build a search space. Localization isomers expand a modification of unknown position, an ambiguous range, or a group of candidate sites into one peptidoform per candidate residue, capped at 10,000 isomers by default. Candidate residues come from the ProForma string alone and not from residue specificity tables, so a phosphorylation of unknown position is tried on every residue. For each isomer, `site_determining_ions()` returns the fragment ions whose m/z no other isomer can explain within a tolerance, the ions on which a localization score depends.

## Physicochemical properties

peptacular calculates the isoelectric point, the net charge at a given pH, aromaticity, and secondary structure fractions, and averages any of 72 amino acid scales in nine families, among them 34 hydrophobicity and 4 HPLC retention scales, over a whole sequence or a sliding window. The scale values come from the Biopython ProtParam indices [@biopython-protparam]. Properties are calculated from the unmodified residue sequence, so a phosphorylated peptide has the isoelectric point and hydrophobicity of its unmodified form.

## Interoperability

Converters read the modified-sequence formats of IP2, DIA-NN [@demichev-2020], MaxQuant [@cox-2008], and Casanovo [@yilmaz-2024] into ProForma, and convert to and from the sequence and modification pair used by MS2PIP [@degroeve-2013]. Optional adapters convert annotations to and from the objects used by `Pyteomics`, `psm_utils` [@gabriels-2023], and `AlphaBase` [@zeng-2022]. Where the target cannot represent part of an annotation, such as a modification of unknown position, the adapter raises, warns, or drops it, as the caller chooses, so the caller decides what may be lost. A versioned JSON serialization preserves the annotation structure and validates input against a published schema with a closed set of supported types. FASTA files are read by the separate `fastatacular` package [@fastatacular-2026], whose entry objects, like any object with a `sequence` attribute, pass directly to sequence functions. An optional local Model Context Protocol server exposes the same sequence operations to agent clients.

## Testing

The test suite checks ProForma round trips, numerical agreement with `Pyteomics`, and BRAIN isotope envelopes against direct convolution. Property-based tests with `Hypothesis` [@maciver-2019] generate random modified sequences to check round trips, fragmentation, and digestion, and every docstring example runs as a test. Continuous integration runs tests, linting, type checks, and package builds on Linux with Python 3.12 to 3.14 and on macOS and Windows with Python 3.13.

# Research impact statement

peptacular has been used outside its development group. Malsagova and colleagues used it to match theoretical b- and y-ions, including water and ammonia losses, when presenting peptide identifications from plasma proteomics in a study of exercise intensity [@malsagova-2026, Figure 4]. The same group distributes DASMixer, a desktop application that merges de novo sequencing results with library search identifications, which uses peptacular to generate theoretical fragment ions and match them to observed peaks when it calculates the fragment ion coverage of an identification [@nikolsky-2026]. HUPO-PSI also lists peptacular among Python implementations of ProForma [@proforma-2026].

# AI usage disclosure

The authors used Claude Sonnet 5.5 and Claude Opus 5.5 (Claude Code), GPT-6.2 Astra (ChatGPT and Codex), and Gemini 4 Neon (Antigravity) for code implementation, refactoring, test scaffolding, documentation, and manuscript drafting and editing. The authors made all architectural and design decisions and reviewed, modified, and validated all AI-generated code and text.

# Acknowledgements

We thank Claire Delahunty for reading the manuscript. NIH grants R01 HL165168, R01 AG077046, R01 MH100175, and R01 AG075862 (J.R.Y.) and the Skaggs Graduate School of Chemical and Biological Sciences at Scripps Research (P.T.G.) supported this work. The funders had no role in designing, implementing, or describing the software.

# References
