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

## Annotation model

peptacular represents each sequence as a `ProFormaAnnotation`, an object that stores the residues together with their modifications, isotope labels, charge state, and other ProForma annotations. All operations share this object, so modifications do not need to be tracked separately from the sequence. An object-oriented interface edits annotations in place and supports method chaining, at the cost of making them mutable and therefore unhashable. A functional interface accepts strings, annotations, or lists of either, which suits tabular data [@mckinney-2010]. ProForma 2.1 is supported at levels 1 to 3 and in the top-down and glycan extensions, except for cross-linked and branched peptidoforms, which are largely unsupported. Converters import sequences from DIA-NN [@demichev-2020], MaxQuant [@cox-2008], and Casanovo [@yilmaz-2024], and optional adapters exchange annotations with `Pyteomics`, `psm_utils`, and `AlphaBase` [@zeng-2022].

## Late resolution

Parsing validates syntax only. Modifications are stored as written and resolved when a calculation requires their mass or composition. This design keeps parsing fast and allows unrecognized modifications to be stored, edited, and serialized, but it defers errors to calculation time unless validation is requested during parsing. Reference data are provided by the companion package `tacular` [@garrett-2026-tacular], which embeds Unimod [@creasy-2004], PSI-MOD [@montecchi-palazzi-2008; @hupo-psi-mod], RESID [@garavelli-2004], XLMOD [@hupo-psi-xlmod], and GNOme [@gnome]. Embedding removes the need for network access and keeps results consistent within a release, although the ontologies are only as current as the installed version.

## Performance

Precursor masses are calculated by summing residue and modification masses directly. The slower composition-based calculation is used only when required, such as for sequences with global isotope labels. Isotope envelopes are calculated with the BRAIN algorithm [@claesen-2012; @dittwald-2014], which reports one aggregated peak per nominal mass. Aggregation reduces computation at the cost of isotopic fine structure. Large batches are processed in parallel, by default with threads on free-threaded Python builds and with processes otherwise.

## Ambiguity

Some sequences do not contain enough information for every calculation. In these cases, peptacular raises an error rather than assuming the missing information. A modification of unknown position contributes to the precursor mass, but the sequence cannot be fragmented until a position is selected. Such a sequence can also be expanded into localization isomers, one per candidate residue, to identify the fragment ions that distinguish them. Mass-only modifications have no elemental composition, so isotope envelopes for sequences that carry them must be estimated from mass with an averagine model [@senko-1995]. Two operations discard information instead of raising an error. Digestion removes modifications of unknown position because they cannot be assigned to a product, and properties such as isoelectric point and hydrophobicity are calculated from the unmodified residues [@biopython-protparam].

# Research impact statement

peptacular has been used outside its development group. Malsagova and colleagues used it to match theoretical b- and y-ions, including water and ammonia losses, when presenting peptide identifications from plasma proteomics in a study of exercise intensity [@malsagova-2026, Figure 4]. The same group distributes DASMixer, a desktop application that merges de novo sequencing results with library search identifications [@nikolsky-2026]. DASMixer uses peptacular to generate theoretical fragment ions and match them to observed peaks when it calculates the fragment ion coverage of an identification. HUPO-PSI also lists peptacular among Python implementations of ProForma [@proforma-2026].

# AI usage disclosure

We used Claude Sonnet 5.5 and Claude Opus 5.5 (Claude Code), GPT-6.2 Astra (ChatGPT and Codex), and Gemini 4 Neon (Antigravity) for code implementation, refactoring, test scaffolding, documentation, and manuscript drafting and editing. We made all architectural and design decisions and reviewed all AI-generated code and text, modifying it where needed. Two checks compare the code with independent references: masses and fragment ions against Pyteomics, and BRAIN isotope envelopes against direct convolution. Property-based tests with Hypothesis [@maciver-2019] and every docstring example run in the same test suite. We checked each statement in the manuscript against the source code and the cited references.

# Acknowledgements

We thank Claire Delahunty for reading the manuscript. This work was supported by NIH grants R01 HL165168, R01 AG077046, R01 MH100175, and R01 AG075862 (J.R.Y.) and the Skaggs Graduate School of Chemical and Biological Sciences at Scripps Research (P.T.G.). The funders had no role in designing, implementing, or describing the software.

# References
