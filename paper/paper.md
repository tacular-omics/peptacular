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

peptacular is a Python library for the representation, manipulation, and analysis of peptide and protein sequences and their modifications. It supports sequence editing, in silico digestion, and the calculation of physicochemical properties, including mass, elemental composition, isoelectric point, and hydrophobicity. For mass spectrometry applications, it computes theoretical isotope envelopes and the mass-to-charge ratios (m/z) of precursor and fragment ions. Sequences are expressed in ProForma 2.1, the Human Proteome Organization Proteomics Standards Initiative (HUPO-PSI) standard notation for proteoforms and peptidoforms [@leduc-2022; @proforma-2026]. \autoref{fig:workflow} illustrates a representative workflow in which a modified peptide is parsed, analyzed, further modified, and serialized.

![Representative peptacular workflow for a peptide with an N-terminal acetylation and a phosphoserine. (1) A ProForma string is parsed into an annotation. (2) Mass, m/z, elemental composition, isotope envelope, and b and y fragment ions are calculated, with dots marking the modifications on each fragment ion. (3) Chained method calls add modifications and a charge state. (4) The annotation is serialized to ProForma after each edit, with added text shaded.\label{fig:workflow}](figures/workflow.png){width=95%}

# Statement of need

Computational analysis of modified peptides and proteins requires a consistent representation of their modifications. Proteomics tools report modified sequences in different formats, so comparing or combining their results requires a separate parser for each format. Modifications that are lost or misinterpreted during conversion lead to incorrect masses and fragment ions. ProForma addresses this problem with a common notation for modifications, charge states, isotope labels, and ambiguous modification positions [@leduc-2022; @proforma-2026]. Applying the notation in practice requires software that can interpret it and perform calculations on it. peptacular provides this functionality in Python and converts the formats of several proteomics tools to ProForma. It is intended for researchers who write scripts to analyze peptide and protein sequences and for developers who need ProForma support in their own software.

# State of the field

\autoref{tab:compare} compares peptacular with related Python packages: `Biopython` [@cock-2009; @biopython-protparam], `psm_utils` [@gabriels-2023], `spectrum_utils` [@bittremieux-2023], `RustyMS` [@schulte-mzcore; @schulte-2025], `Pyteomics` [@goloborodko-2013; @levitsky-2019], and `pyOpenMS` [@rost-2014; @openms-proforma].

|Package|ProForma|Digestion|Properties|Isotopes|Fragments|Pure&nbsp;Python|
|:---------------|:--------:|:---------:|:----------:|:--------:|:---------:|:-----------:|
|Biopython|No|No|Yes|No|No|No|
|psm_utils|Yes|No|No|No|No|Yes|
|spectrum_utils|Read|No|No|No|Yes|Yes|
|RustyMS|Yes|No|No|No|Yes|No|
|Pyteomics|Yes|Partial|Yes|Yes|Yes|Yes|
|pyOpenMS|Yes|Yes|Yes|Yes|Yes|No|
|peptacular|Yes|Yes|Yes|Yes|Yes|Yes|

Table: Feature coverage of Python packages for peptide and protein sequences at the time of writing. Properties: physicochemical properties such as isoelectric point and hydrophobicity. Isotopes: theoretical isotope distributions. Read: parses but does not write. Partial: can misplace modifications in ProForma sequences. \label{tab:compare}

`Pyteomics` and `pyOpenMS` come closest. `Pyteomics` was designed around its own modX notation, and its digestion functions do not interpret ProForma [@pyteomics-docs]. Extending ProForma to every function would mean replacing modX, on which existing code depends. `pyOpenMS` covers every feature listed, but it is a large compiled framework that converts ProForma to its own sequence class for digestion. We therefore built a focused, pure-Python library in which all operations share one ProForma annotation.

# Software design

peptacular centers on one object, a `ProFormaAnnotation`, which holds a sequence with its modifications, isotope labels, charge, and every other annotation of its ProForma string. Sequence transformations and chemical calculations both work on this object. Two APIs expose it. The object-oriented API edits the annotation in place and returns it, which makes chained edits cheap at the cost of a mutable, unhashable object. Editing methods can return a copy instead. The functional API accepts a ProForma string, an annotation, or a list of either, and returns plain values or lists that assign directly to `pandas` [@mckinney-2010] DataFrame columns. The object-oriented API suits building and inspecting one peptidoform step by step. The functional API suits tables of sequences.

Reference data come from the companion package `tacular` [@garrett-2026-tacular], which embeds Unimod [@creasy-2004], PSI-MOD [@montecchi-palazzi-2008; @hupo-psi-mod], RESID [@garavelli-2004], XLMOD [@hupo-psi-xlmod], and GNOme [@gnome]. Embedding avoids runtime ontology downloads and keeps results consistent within a release, but ontologies are only as current as the installed version. `tacular` is the only required dependency.

## ProForma support

peptacular parses, validates, and serializes ProForma 2.1 [@proforma-2026] at levels 1, 2, and 3 and in the top-down and glycan extensions. Its documentation gives the status of every feature in the specification ([https://peptacular.readthedocs.io/en/latest/proforma_compliance.html](https://peptacular.readthedocs.io/en/latest/proforma_compliance.html)). Two parts of the notation are not fully supported. peptacular preserves placement constraints on a modification but does not apply them. Cross-linked and branched peptidoforms are out of scope. peptacular does not parse inter-chain strings. It parses an intra-chain cross-link and returns a precursor mass that counts the cross-linker once, but it refuses to calculate a composition or fragments for it.

## Late resolution

Parsing checks syntax only. peptacular stores each modification as written and resolves it against reference data when a calculation first needs it. Late resolution keeps parsing fast and lets a caller store, edit, and serialize a modification that matches no reference entry. The cost is that an unknown modification causes an error at calculation time, not at parse time, unless the caller requests validation. Each error type has its own class under one base class so that a caller can distinguish a malformed string from an unknown modification or an unsupported operation.

## Speed

Three choices keep calculation fast. Precursor mass and m/z use a scalar path that sums residue and modification masses directly, without building fragment objects or copying the annotation. A composition-based path takes over when the sequence carries a global isotope label or the caller requests it. Isotope envelopes come from the recurrences of the BRAIN algorithm (Baffling Recursive Algorithm for Isotopic distributioN) [@claesen-2012; @dittwald-2014], which give one aggregated peak per nominal mass with a probability-weighted center mass. Aggregation keeps the calculation fast at the cost of fine structure within a nominal peak. Fragments come in three forms that trade detail for speed. `Fragment` objects are immutable, record the ion type, position, charge, and losses of each ion, and write themselves as annotations in mzPAF, the HUPO-PSI peak annotation format [@klein-2024]. A second form holds only m/z values grouped by ion type and charge. A third holds `NumPy` [@harris-2020] columns for vectorized matching.

## Batch execution

Functional calls can run sequentially, on threads, or on processes. By default, batches with fewer than 1,000 inputs run sequentially to avoid worker startup costs. Larger batches use processes on Python builds with the global interpreter lock (GIL) and threads on free-threaded builds, where threads run in parallel without copying inputs between processes. A plain call raises an error on the first failing input, which suits scripts that expect every sequence to be valid. For data with unresolved sequences, a batch interface returns ordered results and can collect an error per item.

## Digestion and slicing

Digestion returns each product with a span that records its start, end, and missed cleavages in the parent, so a caller can map products back to the protein and calculate sequence coverage. Products keep the modifications on their residues and termini, global isotope labels, and static modification rules. They drop the parent's charge, labile modifications, and modifications of unknown position, because a product is a different molecule and neither modification type names a residue. A product's mass therefore excludes those modifications. A separate function attaches static and variable modifications to each product in every allowed combination, with a limit on the number of variable modifications per peptidoform, two by default. Slicing keeps the charge and both modification types, since a slice views the same molecule.

## Calculation limits

Not every calculation can use everything in a parsed sequence. The mass-ambiguous residues B and Z and a bare X have no mass, although X followed by a mass gap does. Delta-mass tags and bare-mass glycan components have a mass but no elemental composition. An isotope envelope needs a composition, so a separate averagine [@senko-1995] function estimates the envelope of such a sequence from mass alone. The property functions, whose amino acid scales come from the Biopython ProtParam indices [@biopython-protparam], read only the unmodified residue sequence, so a phosphorylated peptide gets the isoelectric point and hydrophobicity of its unmodified form. Fragment ions omit labile modifications, which still count toward precursor mass.

## Localization

Fragment masses depend on where a modification sits. peptacular therefore refuses to fragment a sequence that carries a modification of unknown position or an ambiguous range until the caller chooses a localization. The modification still counts toward precursor mass. It can expand such a modification into localization isomers, one peptidoform per candidate residue. Candidate residues come only from the ProForma string, not from residue specificity tables, so peptacular tries phosphorylation at an unknown position on every residue. For each isomer, peptacular returns the fragment ions whose m/z no other isomer can explain within tolerance, the ions that determine a localization score.

## Interoperability

Converters read the modified-sequence formats of DIA-NN [@demichev-2020], MaxQuant [@cox-2008], and Casanovo [@yilmaz-2024] into ProForma. Optional adapters convert annotations to and from the objects of `Pyteomics`, `psm_utils` [@gabriels-2023], and `AlphaBase` [@zeng-2022]. When a target cannot represent part of an annotation, such as a modification of unknown position, the adapter raises an error, warns, or drops that part, as the caller chooses.

# Research impact statement

peptacular has been used outside its development group. Malsagova and colleagues used it to match theoretical b- and y-ions, including water and ammonia losses, when presenting peptide identifications from plasma proteomics in a study of exercise intensity [@malsagova-2026, Figure 4]. The same group distributes DASMixer, a desktop application that merges de novo sequencing results with library search identifications [@nikolsky-2026]. DASMixer uses peptacular to generate theoretical fragment ions and match them to observed peaks when it calculates the fragment ion coverage of an identification. HUPO-PSI also lists peptacular among Python implementations of ProForma [@proforma-2026].

# AI usage disclosure

We used Claude Sonnet 5.5 and Claude Opus 5.5 (Claude Code), GPT-6.2 Astra (ChatGPT and Codex), and Gemini 4 Neon (Antigravity) for code implementation, refactoring, test scaffolding, documentation, and manuscript drafting and editing. We made all architectural and design decisions and reviewed all AI-generated code and text, modifying it where needed. Two checks compare the code with independent references: masses and fragment ions against Pyteomics, and BRAIN isotope envelopes against direct convolution. Property-based tests with Hypothesis [@maciver-2019] and every docstring example run in the same test suite. We checked each statement in the manuscript against the source code and the cited references.

# Acknowledgements

We thank Claire Delahunty for reading the manuscript. This work was supported by NIH grants R01 HL165168, R01 AG077046, R01 MH100175, and R01 AG075862 (J.R.Y.) and the Skaggs Graduate School of Chemical and Biological Sciences at Scripps Research (P.T.G.). The funders had no role in designing, implementing, or describing the software.

# References
