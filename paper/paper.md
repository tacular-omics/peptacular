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

Mass spectrometry-based proteomics identifies peptides and proteins from the mass-to-charge ratios (m/z) of their ions and fragments. Matching those values to an amino acid sequence requires calculating the theoretical m/z of the sequence and its fragments, which depends on its modifications, charge state, and isotope composition [@angel-2012]. peptacular is a Python library that performs these calculations on sequences written in ProForma 2.1, the standard notation of the Human Proteome Organization Proteomics Standards Initiative (HUPO-PSI) for peptides and proteins [@leduc-2022; @proforma-2026]. From the same sequence, it computes elemental composition, isotope envelopes, and physicochemical properties. Matching also needs candidate sequences, and peptacular produces them by digesting a protein into peptides and attaching modifications to each peptide in every allowed combination. Each of these sequences is itself valid ProForma, so the output of one operation is valid input to any other (\autoref{fig:workflow}).

![One chain of peptacular calls, each panel headed by the call that produced it. A protein with two modifications is parsed into an annotation (1) and digested with trypsin into spans (2). Each span slices the annotation into a peptide annotation that keeps its modifications, so the first peptide is used directly without parsing it again. Chained method calls add an oxidation, a fixed TMT6plex rule on lysine and a charge state, and the ProForma string after each call shows the change (3). The edited peptidoform gives its neutral mass, m/z and elemental composition, which includes the isotope labels of the TMT reagent (4), and its b and y fragment ions (5). It is then written back out as ProForma, with the fixed rule applied to its residue, and as the bare residue sequence (6). Every number was computed with peptacular 5.2.0 by `paper/figure/compute.py`.\label{fig:workflow}](figures/workflow.png)

# Statement of need

Checking and annotating an identified spectrum both depend on masses calculated from the reported peptide sequence and its modifications. Proteomics tools report these sequences in formats that vary by tool. A script that reads them needs a parser for each format. If a parser silently drops what it cannot read, such as a modification of unknown position, the resulting masses describe a different molecule. ProForma offers one standard notation for a sequence and its annotations, including modifications, charge, isotope labels, and ambiguous modification positions [@leduc-2022; @proforma-2026]. A notation protects a sequence only where software reads and writes it. Where software does not, each conversion to what that software accepts risks the same loss. peptacular reads several tool formats into ProForma and calculates on that notation directly. It keeps a modification of unknown position in the precursor mass and refuses to fragment the peptide until the caller chooses a site. It is intended for researchers who write scripts to check and annotate identifications and for developers whose tools combine results from several engines.

# State of the field

Several Python packages read ProForma, each built for a different job. spectrum_utils [@bittremieux-2023] annotates fragment ions in spectra. psm_utils [@gabriels-2023] reads identification files into ProForma and calculates mass and composition. mzcore and the related RustyMS libraries provide ProForma support, chemical representations, and theoretical fragmentation, with Python bindings for selected components [@schulte-mzcore; @schulte-2025]. pyOpenMS [@rost-2014] exposes the OpenMS toolkit, whose current documentation describes ProForma parsing and conversion [@openms-proforma]. Outside ProForma, Biopython [@cock-2009] calculates protein properties from plain sequences through its ProtParam module [@biopython-protparam].

Pyteomics [@goloborodko-2013; @levitsky-2019] comes closest in scope. It parses ProForma and calculates mass, composition, and fragments. Its documentation states that all of its sequence functions support the older modX format, and most support ProForma [@pyteomics-docs]. peptacular rests on one editable ProForma annotation that every operation reads. Reaching that design inside Pyteomics would mean replacing modX, which existing code depends on, so we built a separate library. Unlike the Rust and C++ libraries above, peptacular is pure Python and needs no compiled wheel for a new platform or a free-threaded build. It targets analysis scripts and leaves the inner loop of a search engine to those compiled libraries.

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
