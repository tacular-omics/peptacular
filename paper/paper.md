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

Mass spectrometry identifies and characterizes proteins by measuring molecules and their fragments. Interpreting these measurements requires software that accounts for chemical modifications, charge states, and isotope composition [@angel-2012]. peptacular is a Python library for representing and analyzing peptide and protein sequences written in ProForma, the standard notation for modified sequences in proteomics. It supports sequence editing, mass and mass-to-charge ratio (m/z) determination, elemental composition, isotope envelopes, enzymatic digestion, theoretical fragmentation, and physicochemical properties. Every operation reads and returns the same annotation object, so a modification, charge, or isotope label written in the input is still present in the output. The chemical calculations operate on single peptide chains (\autoref{tab:notation}).

# Statement of need

ProForma standardizes how peptide and protein sequences describe modifications and ambiguity [@leduc-2022]. Version 2.1 extends this notation with additional chemical and structural annotations [@proforma-2026]. Proteomics developers still need to carry those annotations through sequence editing, digestion, and chemical analysis without silently discarding information. peptacular targets researchers building analysis scripts, theoretical peptide libraries, and proteomics software that require consistent behavior across these operations.

# State of the field

Several packages overlap with peptacular's scope. `Pyteomics` [@goloborodko-2013; @levitsky-2019] supports ProForma parsing, mass and composition calculations, and fragment generation alongside its historical modX format [@pyteomics-docs]. `spectrum_utils` [@bittremieux-2023] reads ProForma to annotate fragment ions in spectra. `Biopython` [@cock-2009] provides general sequence analysis, including protein property calculations through its ProtParam module [@biopython-protparam]. `mzcore` and the related RustyMS libraries provide ProForma support, chemical representations, and theoretical fragmentation, with Python bindings for selected components [@Schulte_mzcore; @schulte-2025]. `pyOpenMS` [@rost-2014] exposes a broader mass spectrometry toolkit, and current `OpenMS` documentation describes ProForma parsing and conversion [@openms-proforma].

`Pyteomics` comes closest in scope. Its sequence parsing and mass functions predate ProForma and operate on modX strings. Its ProForma support is a separate module whose parsed object calculates mass, composition, and fragments but is not accepted by those functions. Giving every operation full ProForma support would have meant replacing that sequence model, a breaking change for existing users. We therefore built peptacular around one editable ProForma annotation shared by sequence transformations and chemical analysis, so charge, modification, and ambiguity handling are the same in every operation. peptacular is written in pure Python, so it installs without a compiler toolchain, including on free-threaded builds. Optional adapters convert annotations to the objects used by `Pyteomics`, `psm_utils` [@gabriels-2023], and `AlphaBase` [@zeng-2022], and report what a conversion cannot carry.

# Software design

peptacular offers an object-oriented and a functional API over one data model. A `ProFormaAnnotation` holds the sequence and every annotation on it. Its editing methods modify the object and return it, which makes chained edits cheap but leaves the object mutable and unhashable, and `inplace=False` returns a copy instead. Functional operations accept strings, annotations, or batches of either, and their results assign directly to `pandas` [@mckinney-2010] DataFrame columns.

Parsing checks syntax only. Each modification is resolved against reference data when a calculation first needs it, and bounded caches make repeated modifications cheap. This keeps parsing fast and lets annotations that cannot be resolved still be stored, edited, and serialized. The cost is that an unknown modification raises at calculation time rather than at parse time, unless validation is requested. Diagnostics distinguish parsing, validation, and analysis failures.

Execution can be sequential, threaded, or process-based. Automatic functional calls use sequential processing below 1,000 inputs, avoiding worker startup costs for small batches. Larger batches use process-based execution on conventional GIL-enabled Python builds and threads on free-threaded builds. Explicit settings override this selection. `iter_batch()` accepts streaming input, reuses an executor across chunks, and returns ordered results with optional per-item error collection, for workflows in which some sequences are unresolved or unsuitable for the requested operation.

Direct residue mass lookups and a scalar path for ordinary precursor mass and m/z avoid unnecessary fragment objects and annotation copies. A composition-based path is used for global isotope labels or on request, while neutral losses are added to the listed modification masses and protons use the CODATA 2018 mass [@tiesinga-2021]. Both paths account for intrinsic modification charge and electron mass. BRAIN recurrences generate aggregated isotope envelopes with a probability-weighted center mass per nominal isotope peak [@claesen-2012; @dittwald-2014]. Fine structure is not resolved. A separate averagine [@senko-1995] API estimates envelopes from mass alone.

Reference data come from the companion package `tacular` [@garrett-2026-tacular], which embeds Unimod [@creasy-2004], PSI-MOD [@hupo-psi-mod], RESID [@resid], XLMOD [@hupo-psi-xlmod], and GNOme [@gnome]. Embedded data avoid runtime ontology downloads and keep results fixed for a given release, but the ontologies are only as current as the installed version. `tacular` is the only required dependency, and other packages are installed only for optional integrations.

Beyond the core calculations, peptacular enumerates localization isomers and their site-determining ions, provides fragmentation settings for common activation methods, and converts search-engine modified-sequence formats to and from ProForma. Versioned JSON serialization preserves annotation structure and validates input against a closed set of supported types. FASTA files are read by the separate `fastatacular` package [@fastatacular-2026], whose entry objects, like any object with a `sequence` attribute, pass directly to sequence functions. An optional local Model Context Protocol interface exposes the same sequence operations to agent clients.

The test suite checks ProForma round trips, numerical agreement with `Pyteomics`, and BRAIN isotope envelopes against direct convolution. Continuous integration runs tests, linting, type checks, and package builds on Linux with Python 3.12 to 3.14 and on macOS and Windows with Python 3.13.

# Example usage

```python
import peptacular as pt

peptide = pt.parse("PEM[Oxidation]TIDE")
peptide.mass()        # 849.343
peptide.mz(charge=2)  # 425.679

# Edits modify the annotation and return it, so they chain
peptide.set_charge(2).set_peptide_name("Peptacular").serialize()
# '(>Peptacular)PEM[Oxidation]TIDE/2'

# Functions accept one sequence or a batch
peptides = ["[Acetyl]-PEPTIDES", "<13C>ARE", "SICK/2"]
pt.mass(peptides)          # [928.4026, 388.2384, 451.2454]
pt.mz(peptides, charge=2)  # [465.2086, 195.1265, 225.6227]
```

# Notation support and operation limits

| S | Feature                    | Example                                      | § [Level] |
| - | -------------------------- | -------------------------------------------- | ----------- |
| Y | Amino acids (+UO)          | `AAHCFKUOT`                                  | 6.1 [1]     |
| Y | Unimod names               | `PEM[Oxidation]AT`                           | 6.2.1 [1]   |
| Y | PSI-MOD names              | `PEM[monohydroxylated residue]AT`            | 6.2.1 [1]   |
| Y | Unimod numbers             | `PEM[UNIMOD:35]AT`                           | 6.2.2 [1]   |
| Y | PSI-MOD numbers            | `PEM[MOD:00425]AT`                           | 6.2.2 [1]   |
| Y | Delta masses               | `PEM[+15.995]AT`                             | 6.2.3 [1]   |
| Y | N-terminal modifications   | `[Carbamyl]-QPEPTIDE`                        | 6.3 [1]    |
| Y | C-terminal modifications   | `PEPTIDEG-[Methyl]`                          | 6.3 [1]     |
| Y | Labile modifications       | `{Glycan:Hex}EM[U:Oxidation]EV`              | 6.4 [1]     |
| Y | Multiple modifications     | `MPGNW[Oxidation][Carboxymethyl]PESQE`       | 6.5 [1]     |
| Y | Information tags           | `ELV[INFO:AnyString]IS`                      | 6.6 [1]     |
| Y | Ambiguous amino acids      | `BZJX`                                       | 7.1  [2]    |
| Y | Prefixed delta masses      | `PEM[U:+15.995]AT`                           | 7.2  [2]    |
| Y | Mass gap                   | `PEX[+147.035]AT`                            | 7.3  [2]    |
| Y | Formulas                   | `PEM[Formula:O]AT`, `PEM[Formula:[17O1]]AT`  | 7.4  [2]    |
| Y | Mass with interpretation   | `PEM[+15.995|Oxidation]AT`                   | 7.5  [2]    |
| Y | Unknown mod position       | `[Oxidation]?PEMAT`                          | 7.6.1  [2]  |
| Y | Set of positions           | `PEP[Oxidation#1]M[#1]AT`                    | 7.6.2  [2]  |
| Y | Range of positions         | `PRT(ESFRMS)[+19.0523]ISK`                   | 7.6.3  [2]  |
| Y | Position scores            | `PEP[Oxidation#1(0.95)]M[#1(0.05)]AT`        | 7.6.4  [2]  |
| Y | Range position scores      | `(PEP)[Oxidation#1(0.95)]M[#1(0.05)]AT`      | 7.6.5  [2]  |
| Y | Amino acid ambiguity       | `(?VCH)AT`                                   | 7.7  [2]    |
| Y | Modification prefixes      | `PEPM[U:Oxidation]AS[M:O-phospho-L-serine]`  | 7.8  [2]    |
| Y | Labile locations           | `{Phospho#g1}EMEVS[#g1]`                    | 7.9 [2]    |
| Y | RESID modifications        | `EM[R:L-methionine sulfone]EM[RESID:AA0251]` | 8.1 [T]     |
| Y | Names                      | `(>Heavy chain)EVQLVESG`                     | 8.2 [T]     |
| Y | XL-MOD modifications       | `EVTK[X:DSS]LEK[XLMOD:02001]SEFD`     | 9.1 [X]     |
| N | Cross-linkers (intrachain) | `EVTK[X:DSS#XL1]LEK[#XL1]SEFD`               | 9.2.1 [X]   |
| N | Cross-linkers (interchain) | `EVTK[X:DSS#XL1]L//EK[#XL1]SEFD`             | 9.2.2 [X]   |
| N | Branches                   | `ED[MOD:00093#BRANCH]//D[#BRANCH]ATR`        | 9.3 [X]     |
| Y | GNO modifications          | `NEEYN[GNO:G59626AS]K`                       | 10.1 [G]    |
| Y | Glycan compositions        | `NEEYN[Glycan:Hex5HexNAc4NeuAc1]K`           | 10.2 [G]    |
| Y | Mixed glycan components    | `N[Glycan:Hex{H2O}{+204.068}]K`             | 10.2 [G]   |
| Y | Charged formulas           | `SEQUEN[Formula:Zn1:z+2]CE`                  | 11.1 [3]    |
| P | Controlling placement      | `PTI(MERMERME)[+32|Position:E]PTIDE`         | 11.2 [3]    |
| Y | Global isotope             | `<13C>PEPTIDE`                                | 11.3.1 [3]  |
| Y | Fixed modifications        | `<[Oxidation]@M>ATPEMILTCMGCLK`              | 11.3.2 [3]  |
| Y | Chimeric spectra           | `NEEYN+SEQUEN`                               | 11.4 [3]    |
| Y | Charges                    | `SEQUEN/2`, `SEQUEN/[Na:z+1,H:z+1]`          | 11.5 [3]    |
| Y | Ion notation               | `SEQUEN-[b-type-ion]`                        | 11.6 [3]    |

Table: Representative ProForma 2.1 notation support against the final specification [@proforma-2026]. In column S, Y marks notation that parses, validates, and serializes unchanged, P marks an annotation that is preserved without its placement constraint being applied, and N marks cross-link and branch notation, which the analysis functions do not support. Levels 1, 2, and 3 follow the specification, with top-down (T), cross-linking (X), and glycan (G) extensions. \label{tab:notation}

Notation support does not imply that every operation is available for every sequence. The mass-ambiguous residues B and Z and a bare X have no mass, although X followed by a mass gap does. Delta-mass tags and bare-mass glycan components have no elemental composition. Modifications of unknown position and ambiguous ranges prevent fragmentation until a localization is chosen. Labile modifications contribute to precursor mass and are omitted from fragment ions. Chimeric assignments are parsed into one annotation per peptidoform through `parse_chimeric()`. Cross-linked and branched peptidoforms are out of scope. Inter-chain strings are not parsed, and an intra-chain cross-link parses and returns a precursor mass with the cross-linker counted once but refuses composition and fragmentation. The component classes and the JSON schema define multi-chain structures, but no function parses or analyzes them. The documentation lists the limits of each operation.

# Research impact statement

peptacular has been used outside its development group. Malsagova and colleagues used it to match theoretical b- and y-ions, including water and ammonia losses, when presenting peptide identifications from plasma proteomics in a study of exercise intensity [@malsagova-2026, Figure 4]. HUPO-PSI also lists peptacular among Python implementations of ProForma [@proforma-2026]. Within the authors' software ecosystem, `spxtacular` uses peptacular's theoretical fragments in spectrum matching and scoring [@spxtacular-2026].

# AI usage disclosure

The authors used Claude Sonnet 5.5 and Claude Opus 5.5 (Claude Code), GPT-6.2 Astra (ChatGPT and Codex), and Gemini 4 Neon (Antigravity) for code implementation, refactoring, test scaffolding, documentation, and manuscript drafting and editing. The authors made all architectural and design decisions and reviewed, modified, and validated all AI-generated code and text.

# Acknowledgements

We thank Claire Delahunty for reading the manuscript. NIH grants R01 HL165168, R01 AG077046, R01 MH100175, and R01 AG075862 (J.R.Y.) and the Skaggs Graduate School of Chemical and Biological Sciences at Scripps Research (P.T.G.) supported this work. The funders had no role in designing, implementing, or describing the software.

# References
