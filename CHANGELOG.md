
# Changelog

All notable changes to this project will be documented in this file.

## [Unreleased]

### Changed

- The error for a bare `X` (an unknown residue with no mass-bearing modification) now says why and what to do: `X has no mass of its own. Attach a modification, for example X[+100], or X[+0] for zero mass.` It replaces `Mass not available for amino acid: X` in `mass()`, `mz()`, `comp()`, `fragment()`, `fast_fragment()`, `fragment_arrays()` and `isotopic_distribution()`, on the mass path and on the composition path alike. Refusing a bare `X` at all is a deliberate departure from ProForma 2.1 section 7.1, which reads "X: Any amino acid (see also section 7.3 (Specifying a gap of known mass), for the use of X). We note that the character X itself is assigned zero mass in this notation, and it SHOULD be followed by a modification to provide the residue's total mass". peptacular follows the recommendation in that sentence rather than the zero in front of it, because a sequence weighed with a zero `X` comes out about one residue light with nothing to say so. pyteomics 5.0.1 refuses the same input (`fast_mass("PEPXTIDE")` raises "No mass data for residue: X"). `X[+0]` is how to ask for zero mass, and `pt.mass("PEPX[+0]TIDE")` is 799.359964, the mass pyteomics 5.0.1 gives for `PEPTIDE`. `X[+100]`, `X[Formula:C2H3NO]`, a named modification, a static modification on `X` and a mass-bearing modification on an interval that contains it are unchanged: the modification provides the mass, as section 7.1 recommends. `B` and `Z` raise for a different reason, that section 7.1 gives each of them two possible masses and asks implementations to expand them combinatorially. `docs/mass_calculation.rst` now states the departure, its reason and the `X[+0]` spelling. The behaviour is the one 5.2.0 shipped, so no released call changes its result and only the message text differs.

- Validation checks the `#label` rules of ProForma 2.1, so four kinds of string that validated before are now reported. First, a label that is used but never defined: `pt.validate("PEPT[#g1]IDES[#g1]")` and `pt.validate("PEPK[#XL1]IDE")` are now False. Section 7.6.2 (ii) requires that "A single preferred location for the modification MUST be specified", written by attaching the modification to one of the positions, and section 9.2 that a crosslinked site "MUST be represented by immediately following the modification notation using the prefix #XL". Such a string can name no modification at all, and `mass()` returned the unmodified mass for it: `pt.mass("PEPT[#g1]IDES[#g1]")` is 886.391992, for example, which is the mass pyteomics 5.0.1 gives for `PEPTIDES`, so the modification was lost in silence. Second, two labels differing only in case: `pt.validate("PEPT[Phospho#g1]S[#g1]IDES[Formyl#G1]K[#G1]")` is now False, since section 7.6.2 states that "Labels that only differ in case MUST NOT be used". The comparison is `str.lower()` rather than `str.casefold()`, because a label is `ALPHANUMERIC = LETTER|DIGIT` in the Appendix I grammar, so `#ß` and `#ss` are two labels and not one. Third, a labile modification's label reused for another modification: `pt.validate("{Glycan:Hex#g1}PEPT[Phospho#g1]IDES[#g1]")` is now False, since section 7.9 requires that such a label "MUST not overlap with labels used for ambiguous modifications (section 7.6.2) or cross-linkers (section 9.2)". Referencing a labile label in the sequence is what 7.9 is for and stays valid, so `{HexNAc#g1}PEPN[#g1]ITE` and the other 7.9 examples are unchanged. Fourth, one label on two modifications, wherever they are written: the existing check that a label carries one concrete modification only ("These MUST use different labels", section 7.6.2) now reads labile and unknown-position modifications too, and counts a modification written twice as two, so `{Hex#g1}{HexNAc#g1}PEPT[#g1]IDE`, `{Hex#g1}{Hex#g1}PEPT[#g1]IDE`, `[Phospho#g1]?PEPT[Formyl#g1]IDE`, `[Oxidation#1]^2?PEPTIDE` and `PEPT[Phospho#g1][Phospho#g1]IDE` are now False.

- A label written as its own element of a pipe-separated bracket counts as the label of the modification in that bracket, so `pt.validate("PEPT[Phospho|#g1]IDES[#g1]")` and `pt.validate("PEPT[#g1|Phospho]IDES[#g1]")` stay True as they were, and `pt.mass` of both is 966.3583. The specification is of two minds about that spelling: section 6.6 prints `ELV[+42#g1|INFO:newly discovered]I[#g1|INFO:awesome]S` and `[+42#g1]?ELV[INFO:newly discovered|#g1]I[INFO:awesome|#g1]S`, where a label is an element of the list, while the Appendix I grammar admits a label only as a suffix inside an element (`modInternal = modSingle, [modLabel], {"|", modSingle, [modLabel]}`) or as the whole of a bracket (`modOrLabel = mod | ("[", modLabel, "]")`). No rule was invented for the disagreement. A bracket holding labels, scores and information tags only stays a reference, as 6.6 writes it, so `PEPT[Phospho#g1]IDES[INFO:a|#g1]` is valid and a label in a bracket of its own after a modification (`PEPT[Oxidation][#g1]IDE`) is a reference and needs its own definition.

- Where the label rules run. The three new rules read the whole annotation, so they run in `pt.validate`, in `ProFormaAnnotation.validate_annotation` and in the three new methods behind it (`validate_label_definitions`, `validate_label_case`, `validate_labile_label_overlap`), and so in `pt.batch("parse", sequences, validate=True)` and in the MCP `edit_peptides` tool, both of which call `validate_annotation`. They do not run in `pt.parse(..., validate=True)`, which validates each field as it is set and would otherwise have to refuse a label defined in an interval written after the positions that reference it, or a legitimate slice of a labelled group. The fourth rule, the one concrete modification per label, is an existing field-level check and does fire in `pt.parse(..., validate=True)`, now for the kinds of modification it did not read before.

- Who sees a difference. A string whose label is a reference only, which includes one half of an inter-chain cross-link or a branch written apart from its `//` partner (`EMEVTK[#XL1]SESPEK`, `GG-[#BRANCH]`); a string with `#g1` and `#G1`; a string reusing a labile label; and a string defining one label twice. `pt.batch("parse", sequences, validate=True)` and the MCP `edit_peptides` tool now fail on an input that already breaks a label rule, even when the edit asked for has nothing to do with the label, and on an edit that leaves a bare reference behind. The products of slicing and digesting can validate False for the same reason, where the parent validated True: `pt.parse("[Acetyl#g1]-PEPK[#g1]IDEK").slice(2, 6)` is `PK[#g1]ID`, and trypsin on `[Acetyl#g1]-PEPKIDEK[#g1]ES` gives `IDEK[#g1]` while on `{Glycan:Hex#g1}PEPT[#g1]IDEKES` it gives `PEPT[#g1]IDEK`, since a digest product drops the parent's labile modifications. Cutting a group whose definition and references are both inside the sequence already raised `PeptacularError` before this change, so that case is unaffected. Nothing in `mass()`, `comp()`, parsing or serialisation changed.

- Measured against the specification. Every label-bearing example string the ProForma 2.1 Final PDF presents as valid still validates, each one listed with its section in the `SPEC_VALID` table of `tests/test_validate_labels.py`, so the count is the table rather than a number typed here. Four label-bearing spec strings are refused on both sides of this change for the modification and not for the label, and they are listed in the same file: the two of 9.2.3 (iii), which the specification itself says SHOULD not be used because the term "is not present in the Unimod OBO file", `EVTK[X:formaldehyde#XL1]LEK[#XL1]SEF` of the 5.3.4 feature table, whose XL-MOD name is refused with or without a label, and `LEIK[N6-(L-asparagyl)-L-lysine#XL1]KIPHDN[#XL1]` of section 12.1, among the cases "NOT currently supported". Sweeping the 264 candidate strings this session extracted from the PDF's text layer, every string whose validity changes is one half of a `//` example, which peptacular cannot parse whole in any case; a second extraction of the same PDF by another reader picked a different number of such halves, so no count is quoted. The case rule is written in 7.6.2 for modifications of unknown position and is applied here to every label of a peptidoform, because section 9.2 says that "Any annotation made with the symbol # represents a way of linking different locations within the amino acid sequence", one namespace; no example the specification presents as valid writes two labels differing only in case.

- Validation checks every tag of a pipe-separated modification, not only the first. `pt.validate("PEPTM[INFO:a|NoSuchMod]IDE")` is now False where it was True, and `pt.parse(..., validate=True)` raises, for an unknown modification name or a malformed accession in any position of the list, on residue, terminal, labile, unknown-position, interval and static modifications alike. `ModificationTags.validate` defaults to `all_tags=True` for that; the parameter stays accepted and `all_tags=False` keeps the older check of the first tag alone. Who sees a difference: a sequence that validated only because the offending tag was not written first is now reported, which is the point. Validation is now stricter than `mass()`, deliberately: a bad tag written after the tag the mass comes from does not affect the mass, so `pt.mass("PEPTM[Oxidation|NoSuchMod]IDE")` is 946.395364 on both sides of this change while `pt.validate` of it goes from True to False. Validation answers whether every tag can be resolved, `mass()` what the modification weighs. One of the specification's own strings moves with it, correctly: `ELVIS[Phospho|INFO:newly|discovered]K` is now invalid, and ProForma 2.1 section 6.6 prints it among three comments that "would be invalid", "the last ... because of the use of the pipe character". Sweeping the example strings of the ProForma 2.1 Final PDF, that one string is the only one whose validity changes. (Two extractors run over the PDF's text layer by two of us picked different numbers of candidate strings, so no count is quoted here; both agreed on the single flip.)

### Fixed

- `brain_isotopic_distribution()` and `pt.isotopic_distribution()` no longer diverge or emit phantom gap peaks for elements whose isotope polynomial has roots inside or near the unit circle (such as Se in selenocysteine `U`, Fe, B, Gd, and Pt, whose lightest natural isotope is not dominant, as well as Br and Zn). Previously the Newton-Girard power-series recurrence ran for every element even when its isotope polynomial had roots inside or near the unit circle, making `pt.isotopic_distribution("PEPTUIDE")` return 90 peaks out to offset 143 and `pt.isotopic_distribution` on platinum- or gadolinium-bearing peptides raise `ArithmeticError` or report inverted masses. Elements that fail the Rouche root-radius bound (`sum_{k>=1} p_k * 2^k < p_0`) are now raised by non-negative polynomial convolution and combined with the BRAIN-stable subset, matching direct convolution across all natural elements while leaving CHNOPS envelopes unchanged.

- A numeric mass shift with a vocabulary prefix (`U:`, `M:`, `R:`, `X:`, `G:`) no longer loses its atoms in silence. `comp()` looks such a shift up by mass, and when no entry was within 0.005 Da, or the entry had no elemental composition, it left the modification out: `pt.comp("AM[U:+379.771]K")` was the composition of `AMK`, and `isotopic_distribution()` started at 348.1831 instead of raising. Both now raise `CompositionError`, as they do for `AM[+379.771]K`. `mass()` and `mz()` change only for a sequence with an isotope label, where they also lost the shift: `pt.mass("<13C>AM[U:+379.771]K")` is 742.0011 where it was 362.2301. A shift that matches one entry still takes that entry's composition.

- `ProFormaAnnotation.from_msfragger()` refuses a `Peptide` that ends in a newline. `from_msfragger("PEPTIDE\n", "")` returned an annotation whose sequence held the newline, and its `mass()` raised `KeyError`, because the check matched `^[A-Z]+$` with `re.match`, where `$` also matches before a final newline. It now uses `fullmatch`, as `from_ms2_pip()` does.

- `ProFormaAnnotation.to_skyline()` refuses a modification Skyline cannot read. Skyline reads each bracket only as a mass or as a UniMod accession, short name or full name (`ModificationMatcher.EnumerateMods` in Skyline's source) and throws for anything else, yet `pt.parse("PEPS[Phospho#g1]T[#g1]IDE").to_skyline()` returned the string unchanged. Group and cross-link labels, pipe-separated tag lists, and formula, glycan, observed-mass and non-UniMod CV tags (`U:Phospho`, `MOD:00046`) now raise `PeptacularError`. Masses, names and `UNIMOD:` accessions are written as before.

- `ProFormaAnnotation.shift()` and `pt.shift()` rotate the residues between the kept termini by `n` modulo that middle length (#146). With `keep_nterm` or `keep_cterm` set, the result could differ from 5.2.0 for an `n` larger than the sequence or a negative `n`: `pt.parse("PEPTIDE").shift(100, keep_nterm=2)` gives `PEPTIDE` where it gave `PEIDEPT`, and `shift(-6, keep_nterm=1, keep_cterm=1)` gives `PDEPTIE` where it gave `PPTIDEE`. An interval whose bounds meet the rotated region's edge is now shifted instead of refused, so `pt.parse("PE(PT)[Phospho]IDE").shift(4)` gives `IDEPE(PT)[Phospho]`.

- `pt.validate("EM[Oxidation#g1]EVT[+5|#g1]S")` is False where 5.2.0 gave True, and `[#g1|+5]` likewise. A bracket that holds a modification and a label defines that label, so this is a second definition of `g1`, which ProForma 2.1 section 7.6.2 rules out ("a single preferred location MUST be chosen for a modification"). A secondary site holds a label and an optional score only (Appendix II, `modification_ambiguous_secondary`, "Cannot contain additional properties"). `docs/mass_calculation.rst` described the string as a valid secondary site and now says it is not. `mass()` is unchanged at 715.279272.

- `ProFormaAnnotation.from_ms2_pip()` and `pt.from_ms2_pip()` now validate their inputs and accept a tuple of pairs as a batch (#137). Non-string or non-bare sequences (such as `" PEPTIDE "`, `"PEP[Phospho]TIDE"`, `"PEPTIDE/2"`, `"PEPTIDE\n"`, or `123`) and non-string modification strings (such as `None`) raise `PeptacularError` naming the rejected value instead of returning a corrupted sequence or raising `TypeError`/`AttributeError`, and a tuple of `(sequence, modifications)` pairs is processed as a batch like `pt.from_msfragger()`.

- The mass of a pipe-separated tag list comes from the first tag that carries a mass, not from the first tag written. `pt.mass("PEPTM[INFO:a|+10]IDE")` is 940.400449 where it was 930.400449, the unmodified mass, because the information tag was read as the whole modification and the `+10` was dropped in silence. `pt.mass("PEPTM[INFO:a|Oxidation]IDE")` is 946.395364 where it was 930.400449, and `pt.mass("PEPTM[#g1|+10]IDE")` is 940.400449 where it was 930.400449. Tags that carry no mass of their own, an information tag, a group or position label such as `#g1` with its optional localisation score, and the four placement tags of ProForma 2.1 section 11.2 (`Position:`, `Limit:`, `CoMKP`, `CoMUP`), which that section defines as "four ways to control the exact placement of modifications of unknown position" rather than as masses, are now skipped wherever they are written. ProForma 2.1 section 6.6 shows that a group label and an information tag may be written in either order inside one bracket (`ELV[+42#g1|INFO:newly discovered]I[#g1|INFO:awesome]S` and `[+42#g1]?ELV[INFO:newly discovered|#g1]I[INFO:awesome|#g1]S`), although in both of those the bracket beginning with `INFO:` holds no mass-bearing tag, so 6.6 shows that a massless tag may come first rather than that the notation writes one in front of a mass-bearing tag. What allows the mass to be read from a later tag is section 7.5, which leaves the choice to the reader: "It is however acknowledged that readers can choose to implement the parsing in different ways. Some tools may always take CV terms, others could take delta masses, and so on". Which tag wins among the tags that do carry a mass is unchanged, the first of those in written order, so `[Oxidation|+20]` is still 15.9949 and `[+20|Oxidation]` still 20, and tags are never summed. The rule covers `mass()`, `mz()`, `comp()`, `fragment()`, `fast_fragment()`, `fragment_arrays()` and `isotopic_distribution()`, on both calculation paths, for residue, terminal, labile, unknown-position, interval and static modifications, and the bare-`X` check, so `PEPX[INFO:a|+10]TIDE` is weighed exactly as `PEPX[+10|INFO:a]TIDE` is instead of being refused as a bare `X`. Who sees a difference beyond the corrected numbers: a caller of `comp()`, `isotopic_distribution()` or `calculate_with_composition=True` on a list whose winning tag is a delta mass (`[INFO:a|+10]`) now gets `CompositionError`, which is what the same list already gave written the other way round (`[+10|INFO:a]`), instead of the unmodified composition. Two more effects worth naming: `pt.mass("PEPTM[INFO:a|NotAMod]IDE")` raises `UnknownModificationError` where it returned the unmodified 930.400449, because the unknown name is now the tag the mass is asked of, and `pt.mass("PEPTM[Position:M|Oxidation]IDE")` is 946.395364 where it raised `PeptacularError: PlacementTag has no mass`. A list in which no tag carries a mass is unchanged, so `[Limit:2]` still raises that same error and `[INFO:a|Limit:2]` still weighs nothing. Serialisation keeps the tags in the order they were written, whichever one the mass came from.

### Added

- `ModificationTags.mass_tag` and `ModificationTags.has_mass_tag` say which tag of a pipe-separated modification the mass, composition and charge came from, and whether any tag in the list carries a mass at all. `ModificationTags.from_string("INFO:a|+10").mass_tag` is the `+10`, while `.first_tag` stays the `INFO:a` that was written first. `docs/mass_calculation.rst` has the rule and an example.

- `ProFormaAnnotation.to_skyline()`, `ProFormaAnnotation.from_skyline()` and `pt.convert_skyline_sequence()` read and write Skyline modified sequences (#117). Each modification is written in square brackets directly after its residue, as a signed delta mass or a modification name, so `PEPT[+79.9663]IDE` and `PEPC[Carbamidomethyl]IDE` are written unchanged. The reader matches balanced square brackets, reads `(unimod:N)` in round brackets without regard to case as `[UNIMOD:N]`, and adds the `+` ProForma requires to a bracket that holds an unsigned number, so `AAM[15.9949]Q[-0.98]R` reads as `AAM[+15.9949]Q[-0.98]R` and `GSMAFVPK(unimod:259)` as `GSMAFVPK[UNIMOD:259]`. `to_skyline()` raises `PeptacularError` for isotope labels, labile modifications, unknown-position modifications, intervals, charge or charge adducts, modification multipliers, any terminal modification (Skyline writes it onto the terminal residue, where the reader cannot tell it from a modification on that residue), more than one modification on one residue (Skyline's mass-delta forms sum them into one bracket, which the reader cannot tell from one modification of that mass; its name and UniMod forms write `[A][B]`, which the reader does read), an unsigned number as a modification name and a name with unbalanced square brackets. A bracket's text is stripped before those checks, so `PEPT[ 15.99]IDE` reads as the delta mass `PEPT[+15.99]IDE` rather than as a modification named `15.99`. A comma decimal is refused with a clear error: Skyline writes a mass in the writer's culture (`ModifiedSequence.cs:308`) and its own parser accepts a comma (`MassModification.cs:108`), so `PEPM[15,9949]K` could be one number or another and is not guessed at. Thanks to @ritanjay.

### Documentation

- `pt.mass()`, `pt.mz()`, the matching `ProFormaAnnotation` methods and `docs/mass_calculation.rst` say what a negative charge means and where that parts from the notation. A negative charge is deprotonation, so `PEPTIDE/-2` is the ion `[M-2H]2-` and `pt.mass("PEPTIDE/-2")` is 797.345411 against a neutral 799.359964. ProForma 2.1 section 11.5 words it the other way, "any negative charges are defined as addition of electrons e-", which would put the ion at 799.361061, heavier than the neutral peptide. The docs now quote that sentence, say that peptacular models the deprotonated ion because that is what negative-mode electrospray produces, and give the size of the difference: one neutral hydrogen atom per charge, `PROTON_MASS + ELECTRON_MASS`, about 1.007825 Da. They also record that there is no charge-carrier spelling for the electron reading, since a carrier is a charged formula of elements and an electron is not one (`PEPTIDE/[e:z-1]` raises `ProFormaFormatError`), so a caller who wants `[M+ne]n-` adds `n * pt.ELECTRON_MASS` to `neutral_mass()`. No behaviour or API change.

- `ProFormaAnnotation.charge_state` and `docs/mass_calculation.rst` say that it is the charge written after the slash and does not include a charge carried inside a `Formula` modification. ProForma 2.1 section 11.5 says that "if both localised charges and charge carriers are used all of these should be accounted for in the total charge of the peptidoform ion" and gives `PEPT[Formula:Zn:z+2]IDE/2` as an example whose total charge is +4: `charge_state` is 2 for it, while `mz()` divides by 4. No behaviour or API change.

- `ProFormaAnnotation.to_msfragger()`, `ProFormaAnnotation.from_msfragger()`, `pt.to_msfragger()` and `pt.from_msfragger()` convert peptides between ProForma and MSFragger / FragPipe's `(Peptide, Assigned Modifications)` pair format (#116). `Peptide` is the stripped sequence and `Assigned Modifications` holds one entry per modified site, `4M(15.9949), N-term(42.0106)`, with the position 1-based and a terminal entry written as `N-term` or `C-term`. The writer matches what Philosopher produces: every mass with four decimals (`fmt.Sprintf("%s%s(%.4f)", ...)`, `lib/rep/rep.go:596`) and the entries sorted as strings (`sort.Strings(assL)`, `lib/rep/psm.go:564`), so `10P(15.9949)` precedes `4P(15.9949)` and a residue entry precedes `N-term`. Fixed modifications belong in that column as well as variable ones, so static modifications are condensed onto their residues and written. The reader takes either separator, any precision, and two entries on one residue, which Philosopher's own test expects; it refuses a `Peptide` that is not a bare residue sequence, and reads `None` or a `NaN` as the empty cell pandas makes of an unmodified row. `to_msfragger()` raises `PeptacularError` for anything the pair cannot carry: a named modification, isotope labels, labile, unknown-position, intervals, charge, charge adducts, and multipliers. Two modifications on one site are written as one entry each at the same position, `16C(-32.0085), 16C(57.0214)` (#138). Thanks to @dianatofficial.

## [5.2.0] (2026-11-16)

### Fixed

- `pt.aliphatic_index()` no longer returns a diluted number for an ambiguous residue, and `pt.molar_extinction_coefficient()` no longer assumes an unspecified residue is not a chromophore. Both counted a residue they could not place as zero while still counting it in the length, so `pt.aliphatic_index("AJILAVIL")` gave 256.25 where `AVILAVIL` gives 292.5, although `J` is leucine or isoleucine and both occupy the same aliphatic volume. An ambiguous residue is now resolved when every amino acid it stands for contributes the same amount (`J` is 3.9 for the aliphatic index, and `B`, `J` and `Z` are exact zeros for both numbers, since none of aspartate, asparagine, leucine, isoleucine, glutamate or glutamine is aliphatic or absorbs at 280 nm), and refused with `PeptacularError` when they differ. `X` stands for any amino acid, so it is always refused: its aliphatic volume is unknown, and it could be tryptophan or tyrosine. A residue outside the twenty (`U`, `O`) is a determinate zero for both, because it is a defined residue that is neither aliphatic nor a chromophore. `pt.instability_index()` is unchanged and still refuses every residue with no `DIWV` entry, which is every one of these, because no ambiguity code can be resolved there: the two amino acids a code stands for have different `DIWV` values. So the aliphatic index of a peptide holding `J` is determined while its instability index is not, and the two now say so. The published benchmark values are unchanged.

- A charge carrier error in a comma-separated list now carries the position of the carrier that is wrong. `pt.parse("EMEVEESPEK/[Na:z+1,H:z+1^0]")` reported `Position 12`, the first carrier, while the bad multiplier is in the second at `Position 19`, which is where a malformed carrier in the same list already pointed. The message also no longer writes `Invalid charge carrier` twice when the carrier parser names the carrier itself: `/[Na:Z+1]` read `Invalid charge carrier 'Na:Z+1': Invalid charge carrier 'Na:Z+1': a charge carrier must be a bare charged formula`.

- **`pt.parse` is stricter about charge carriers.** `parse` now checks the syntax of each charge carrier between `/[` and `]` with the same function that resolves it for `mass()` and `mz()`, instead of copying any text through. A string whose carrier is impossible as written used to parse and serialize, then raised `ProFormaFormatError` the first time `charge_state` or `mz()` was used; now `pt.parse` raises that error up front, naming the carrier and its position. This covers `EMEVEESPEK/[]`, `EMEVEESPEK/[garbage]` and `EMEVEESPEK/[Na:zX]`, and also a carrier whose formula cannot be read, such as `/[M+2H]` or `/[+2Na+]`. Code that parsed such a string and never asked for a mass or m/z will now get an exception. `pt.validate` returns `False` for them as before. Valid carriers (`/2`, `/-1`, `/[Na:z+1]`, `/[Na:z+1,H:z+1]`, `/[H-2Na1:z+1]`, `/[Na:z+1^2]`) parse and give the same charge states and m/z as before, and modification names (`PEP[Foo]TIDE`) are still resolved lazily. The Pyteomics and psm-utils adapters report a target library's unreadable charge text as a failed round trip, as they did before.

- `pt.fragment()`, `pt.fast_fragment()`, `pt.fragment_arrays()` and `ProFormaAnnotation.frag()` raise `UnsupportedOperationError` for a cross-linked or branched peptidoform instead of returning the ions of the linear peptide. A `#XL` or `#BRANCH` label on two residues bonds those residues to each other, so a single backbone cleavage between them does not separate the two halves and the ions at those positions do not exist: `pt.fragment("EVTK[X:DSS#XL1]LEK[#XL1]SEFD", ion_types=("b",), charges=(1,))` returned b4, b5 and b6 at 596.329, 709.413 and 838.456 as if K4 and K7 were unlinked. That bond is not modelled (ProForma 2.1 section 9.2, see `PROFORMA_COMPLIANCE.md`), and the interchain form (`//`) is already refused when parsed, so the intrachain form is now refused too and `pt.diagnose(seq, "fragment")` reports it. `mass()`, `neutral_mass()`, `mz()` and `comp()` are unchanged and still describe the intact molecule. A label on one residue only is a dead-end linker, which bonds nothing and still fragments as an ordinary modification, and a localization group such as `#g1` is not affected.
- `count_residues` and `percent_residues` count the residues inside an interval instead of counting the interval as one residue. With an interval anywhere in the sequence the counts did not sum to the sequence length: `pt.count_residues("PEP(?TI)DE")` returned a `(?TI)` key and a total of 6 for a 7-residue peptide, and `(?PEP)TIDE` totalled 5 for 7 residues, so `percent_residues` was computed over the wrong total. Now `T` and `I` are counted individually. An interval without modifications adds no key of its own. An interval with modifications is written onto each residue it spans as a one-residue interval with the same modifications, so `PEP(?TI)[Phospho]DE` holds `(?T)[Phospho]` and `(?I)[Phospho]`, which keeps the modification visible and apart from a localised `T[Phospho]`. `include_mods=False` and `split` are unchanged.
- `count_residues` and `percent_residues` write interval keys that `pt.parse` reads back when the interval meets a terminal modification or a global isotope label. The residue's whole key was wrapped in the interval's parentheses, so `[Acetyl]-(?PEP)[Phospho]TIDE` gave `(?[Acetyl]-P)[Phospho]`, `PEPTID(?E)[Phospho]-[Amidated]` gave `(?E-[Amidated])[Phospho]` and `<13C>PEP(?TI)[Phospho]DE` gave `(?<13C>T)[Phospho]`, and all three raise `ProFormaFormatError` when parsed. The parentheses now hold the residue and its own modifications only, giving `[Acetyl]-(?P)[Phospho]`, `(?E)[Phospho]-[Amidated]` and `<13C>(?T)[Phospho]`. The counts are unchanged (#113).
- `pt.count_residues()` and `pt.percent_residues()` no longer carry the parent's annotations into their keys. Counting a charged peptide used to give `{'P/2': 2, 'E/2': 2, …}` instead of `{'P': 2, 'E': 2, …}`. A labile modification gave `{+79.966}P`, an unlocalised one `[Phospho]?P`, and a name `(>Name)P`. The keys now hold the residue and the modifications localised to it, including its own N- or C-terminal modification, so `pt.count_residues("PEPTIDE/2") == pt.count_residues("PEPTIDE")`. A global isotope label stays in the key, because it applies to every residue, so `pt.count_residues("<13C>PEPTIDE")` gives `{'<13C>P': 2, …}` (#105).
- `pt.split()` no longer refuses a peptide whose localization group spans more than one residue. The guard that stops a slice cutting a group fired on the per-residue slices a split makes, so `pt.split`, `pt.count_residues`, `pt.percent_residues`, `pt.permutations`, `pt.combinations`, `pt.combinations_with_replacement`, `pt.product` and `pt.sort` all raised `PeptacularError` on valid ProForma such as `PEPT[Phospho#g1]IDEK[#g1]`. A split keeps every position, so every member of the group is still present across the pieces and `pt.join(pt.split(seq))` returns the original, scores included. A partial slice, a digest or a coverage comparison that would cut a group still raises.
- Slicing or digesting an annotation whose localization group (a primary tag plus `#label` references) would be split between the slice and the rest now raises `PeptacularError` naming the group, instead of silently dropping the modification or leaving a dangling `#label` reference. A group wholly inside the slice is unchanged.
- `averagine_comp` no longer rounds each element on its own. It keeps the integer compositions within 1 Da of the requested monoisotopic mass and returns the one whose isotope envelope best matches the fractional averagine envelope. Independent rounding put `pt.averagine_comp(1000.0)` at 978.5134 Da, 21.49 Da short; it now lands within 0.5 Da. Element counts stay non-negative integers within 2 of `estimate_averagine_comp`.
- ProForma JSON non-finite-number errors consistently include the rejected value (`nan`, `inf`, or `-inf`) when encoding objects, decoding mappings, or parsing JSON constants.
- `pt.iter_batch()` and every function that takes `n_workers` or `chunksize` name the rejected value in the message instead of only the parameter. `pt.iter_batch("mass", sequences, errors="bogus")` said `errors must be 'raise' or 'collect'` and now says `errors must be 'raise' or 'collect', got 'bogus'`; `batch_size=0` says `batch_size must be a positive integer, got 0`. The validator is shared with the parallel helpers, so `pt.mass(sequences, n_workers=0)` reads `n_workers must be a positive integer, got 0` (#81).
- ProForma JSON type errors name the type they received. `pt.from_proforma_dict` on a document whose `sequence` is a number said `sequence must have type str | None` and now says `sequence must have type str | None, got int`. The same holds for the object checks (`names and modifications must be JSON objects, got names int and modifications dict`), the array check (`modifications.internal must be an array or null, got int`) and the modification-count check (`N-terminal modifications must map modification strings to integer counts, got str -> str`) (#80).
- `pt.fragment()`, `pt.fast_fragment()`, `pt.fragment_arrays()` and `ProFormaAnnotation.frag()` return the internal and satellite ions of a peptide whose localization group spans more than one residue, instead of raising `PeptacularError`. The guard that refuses a slice cutting a localization group fired on the per-ion slices the fragment engine makes, so `pt.fragment("PEPT[Phospho#g1]IDEK[#g1]", ion_types=("i",), charges=(1,))` raised `Localization group #g1 would be cut by slice [3:4]` where 5.1.0 gave 8 immonium ions. It affected the immonium, by, ay, w, d and v series and `fragment_arrays`, while a, b, c, x, y, z, the precursor and `fast_fragment` were unaffected. The engine's slices now carry the same exemption that a split has had since #113, because taking a peptide apart ion by ion divides a group between the pieces rather than losing it. The ions and their m/z are what 5.1.0 returned, to the last digit, for all thirteen ion types. Slicing an annotation across a group, and digesting or comparing coverage in a way that would cut one, still raise.
- `pt.averagine_comp()` and `pt.estimate_isotopic_distribution()` return a composition for a mass too small to show six isotope peaks, instead of raising `ValueError: zip() argument 2 is shorter than argument 1`. A candidate that small has fewer envelope peaks than the fractional reference it is compared against, and the comparison required equal lengths: `pt.averagine_comp(18.0106)` raised where 5.1.0 gave `{H: 2, O: 1}`, and 74 of the 128 masses on a quarter-dalton grid up to 32 Da were affected, none above. A peak the composition cannot produce now counts as the zero abundance it is, and a candidate carrying a peak the envelope does not have is rejected rather than compared. Compositions at every mass on that grid match 5.1.0, and masses above it are unchanged.
- `pt.fragmentation_preset(method, charge_state=...)` keeps the sign of the precursor charge. It took the magnitude, so `charge_state=-3` asked for charges 1 and 2 of a peptide carrying -3 and `pt.fragment("PEPTIDEK/-3", **pt.fragmentation_preset("cid", charge_state=-3))` returned the positive ions of a negative precursor, where the same call without the preset gives -2 and -1. `-3` now gives `charges=(-2, -1)` and `3` still gives `(1, 2)`: one charge per magnitude from 1 to `max(1, abs(charge_state) - 1)`, each with the sign of `charge_state`. The presets themselves are unchanged.
- `ProFormaAnnotation.to_ip2()` and `ProFormaAnnotation.to_diann()` raise `PeptacularError` instead of writing a terminal modification whose name holds a square bracket, such as `Formula:[13C2]H3`. Both readers find a terminal group with a bracket pattern that stops at the first `]`, so the written string either did not parse or parsed as something else: `pt.parse("EEN[Formula:[13C2]H3]-[UNIMOD:35]").to_ip2()` read back as `EEN[Formula:[13C2]H3][UNIMOD:35]`, moving the C-terminal modification onto the residue with no error, and `pt.parse("PEPTIDE-[Formula:[13C2]H3]").to_diann()` wrote a string `from_diann` rejects. `to_ip2` also refuses a C-terminal modification written after a last residue whose own name holds a bracket, which is the same ambiguity one position along. An internal modification name is read back unchanged and is still written, and so is every terminal name without a bracket.

### Changed

- `pt.averagine_comp()` caches its composition search per mass (`functools.lru_cache`, at most 1024 masses), so repeated calls with the same mass search once, and `pt.estimate_isotopic_distribution()`, which calls it on every call, no longer pays the search again. The cache holds an immutable tuple and every call returns a new `Counter`, so editing a returned composition cannot change what the next caller gets. Returned compositions are unchanged, including the 93.38% worst k=1..5 envelope error over the envelope test peptides. A mass that is new to the cache costs the same as before. The timings that measure the win are in the pull request (#107).
- Speed up `pt.coverage()`, `pt.percent_coverage()` and `find_indices()` on unmodified sequences by using `str.find` and direct slice assignment instead of regex matching and annotation slicing. The work it stops doing is one annotation slice per match: counting the calls on a 1600-residue protein with 444 tryptic peptides gives 3076 slices before this change and none after, for the same coverage vector. The coverage vector is unchanged for every combination of `accumulate`, `ignore_mods` and `ignore_ambiguity` on plain sequences, a modified protein, modified peptides, repeated and overlapping matches and ambiguous intervals, with the one exception in the next entry. The timings that measure the win are in the pull request (#86).
- `pt.coverage()`, `pt.percent_coverage()`, `pt.find_subsequence_indices()` and `pt.is_subsequence()` called with `ignore_mods=True` now return a result where they used to raise `PeptacularError`, when the protein holds an interval or a localization group that the match's slice would cut. The old path sliced the parent once per match even though the caller had asked for modifications to be ignored, and that slice refused the cut, so `pt.coverage("PE(PT)IDE", ["PEP"], ignore_mods=True)` raised instead of returning `[1, 1, 1, 0, 0, 0, 0]`. With `ignore_mods=False` the slice still runs and still refuses, which is what keeps the refusal meaningful (#86).

### Added

- Add ProtParam property calculations `pt.instability_index()`, `pt.aliphatic_index()` and `pt.molar_extinction_coefficient()` across `property/core.py`, `AnnotationProperties` and `sequence/properties.py`, with support for single sequences, `ProFormaAnnotation` instances, and lists with parallel execution (#114).
- `pt.fragmentation_preset(method, charge_state=...)` returns the `pt.fragment()` keyword arguments for an activation method, so naming the method replaces writing the ion series, the neutral losses and the charge rule by hand: `pt.fragment(seq, **pt.fragmentation_preset("hcd", charge_state=2))`. Seven presets, each with the primary literature it rests on: `cid` and `hcd` (b, y), `etd` and `ecd` (c, z.), `ethcd` (b, y, c, z.), `ead` (a, b, c, x, y, z.) and `uvpd` (a, b, c, x, y, z), with water and ammonia losses (water only for `uvpd`) and at most one loss per ion. `charge_state=z` sets `charges=(1, ..., max(1, z - 1))`, the same rule in every preset. `etd` carries no b or y series, because the b and y ions of an electron-transfer experiment come from collisional activation of the charge-reduced survivor, which is what `ethcd` is for. The table is public and writable as `pt.FRAGMENTATION_PRESETS` and the citations are `pt.FRAGMENTATION_PRESET_CITATIONS`. Each method has one spelling, matched without regard to case or surrounding spaces, and an instrument's own name for a method (PASEF, ETciD) is mapped to a preset by whatever reads the file. A preset is a default and not a measurement: it names the series a method usually gives, and the real series depend on the instrument, the activation energy and the peptide, so the returned dict is a fresh copy and the caller's key wins when one is overridden. An unknown method raises `PeptacularError` naming the valid names. `fast_fragment()` takes three of the four keys, so filter the preset before splatting it there.
- `ProFormaAnnotation.to_maxquant()`, `ProFormaAnnotation.from_maxquant()` and `pt.convert_maxquant_sequence()` read and write MaxQuant modified sequences, the `Modified sequence` column of `evidence.txt` and `msms.txt`. The sequence is enclosed in underscores and each modification is written in round brackets after its residue, so `[ac]-SM[ox]K` becomes `_(ac)SM(ox)K_` and `PEP[Phospho]TIDE-[Amidated]` becomes `_PEP(Phospho)TIDE(Amidated)_`. The reader matches nested parentheses, so full names such as `_ALTDM(Oxidation (M))PQM(Oxidation (M))R_` read as `ALTDM[Oxidation (M)]PQM[Oxidation (M)]R`; a leading group is N-terminal, a group after the last residue is C-terminal and every other group sits on the residue before it. `to_maxquant()` copies modification strings through unchanged and raises `PeptacularError` for isotope labels, labile modifications, unknown-position modifications, intervals, charge or charge adducts, modification multipliers, more than one modification at a terminus or on one residue, a modification on the last residue (it would be read back as a C-terminal modification) and a modification name with unbalanced parentheses.
- `ProFormaAnnotation.to_diann()` writes an annotation as a DIA-NN sequence instead of raising `NotImplementedError`. The sequence is enclosed in underscores, internal modifications are written in square brackets after the residue they sit on, N-terminal modifications are written inside the leading underscore, and C-terminal modifications trail after the closing underscore, so `[Acetyl]-PEP[Phospho]TIDE-[Amidated]` becomes `_[Acetyl]PEP[Phospho]TIDE_[Amidated]`. Modification strings are copied through unchanged; reading the result with `from_diann` gives back an equal annotation. It raises `PeptacularError` for what DIA-NN cannot express: isotope labels, labile modifications, unknown-position modifications, intervals, charge and charge adducts, or modification multipliers. It also refuses two cases that `from_diann` would not read back at all, because the reader gives only the leading bracket group a dash and rewrites only a single trailing group: more than one N-terminal modification, which would be written as `_[Acetyl][Phospho]PEPTIDE_`, and more than one C-terminal modification, which would be written as `_PEPTIDE_[Amidated][Phospho]`. Both of those strings raise `ProFormaFormatError` when read.
- `ProFormaAnnotation.to_casanovo()` writes an annotation as a Casanovo sequence string instead of raising `NotImplementedError`. Casanovo writes modifications as signed delta masses with no brackets directly after the modified residue, and N-terminal modifications as signed delta masses at the very start of the string, so `[+42.011]-PEPM[+15.995]IDEC[+57.021]` becomes `+42.011PEPM+15.995IDEC+57.021`. The delta mass number is copied through unchanged; reading the result with `from_casanovo` gives back an equal annotation. It raises `PeptacularError` for what Casanovo cannot express: modifications that are not signed delta masses, multiple modifications on one residue, multiple N-terminal modifications, C-terminal modifications, isotope labels, labile modifications, unknown-position modifications, intervals, charge or charge adducts, or modification multipliers.
- `ProFormaAnnotation.to_ip2()` writes an annotation as an IP2 sequence instead of raising `NotImplementedError`. Each modification goes in parentheses directly after its residue, N-terminal modifications lead as parenthesis groups, and C-terminal modifications trail after the last residue's own modification, so `PEPTIDE[Phospho]-[Amidated]` becomes `PEPTIDE(Phospho)(Amidated)`. The modification string is copied unchanged and no flanking residues are written; reading the result with `from_ip2_sequence` gives back an equal annotation. It raises `PeptacularError` for what IP2 cannot place: isotope labels, labile modifications, unknown-position modifications, intervals, charge and charge adducts, and a C-terminal modification on a last residue with no modification of its own. It also refuses two cases that `from_ip2_sequence` would read back differently: more than one modification on the last residue, which the reader would split into residue and C-terminal modifications, and a modification name containing parentheses.

### Documentation

- `PROFORMA_COMPLIANCE.md` says which digest `diagnose(sequence, "digest")` checks. The operation runs `ProFormaAnnotation.digest_spans`, which locates the cut sites without building the peptides, so it reports success for a sequence whose peptides `pt.digest` refuses to build: `diagnose("PRT(ESFRMS)[+19.0523]ISK", "digest", enzyme="trypsin")` returns `None` while `pt.digest` on that sequence raises `PeptacularError: Interval [3:9] would be cut by slice [2:7]`. `docs/streaming.rst` already said the batch `digest` operation returns spans rather than `pt.digest` pairs, and the compliance file sent readers to `diagnose` without that caveat.
- Add a runnable localization example to the examples gallery.
- Add executable examples for all 17 amino-acid property scale functions.

## [5.1.0] (2026-11-06)

### Fixed

- Every digest function now drops the parent's charge and its labile and unlocalised modifications from each product instead of copying them onto every peptide, which gave every product the wrong mass. A digestion product is a different molecule from the sequence it was cut out of: it does not carry the parent's charge, and neither a labile nor an unlocalised modification names the residue it sits on, so neither can be asserted of any one product. `pt.digest("PEPTIDEKTIDER/2", "trypsin")` returned `PEPTIDEK/2` and `TIDER/2`, each 2.014553 Da heavy by the parent's two protons, and `pt.digest("{Glycan:Hex}PEPTIDEKTIDER", "trypsin")` put the one Hex on both products, counting 162.0528 Da twice. Isotope labels and static modification rules are still copied, because a global label applies to every residue and a static rule applies to whichever products carry the residue it targets. This covers `digest`, `simple_digest`, `semi_digest`, `left_semi_digest`, `right_semi_digest` and `nonspecific_digest`. `ProFormaAnnotation.slice` is unchanged: slicing an annotation is not digesting it. That makes one previously true equality false, which is a visible change in what `digest` returns: for a parent carrying a charge, a labile modification or an unlocalised modification, a digest product is no longer the same string as the matching `annot[span].serialize()`, and it differs by exactly those three things. A test in this repository asserted that equality, so anyone who built on it was building on the wrong product masses this entry fixes.
- `estimate_isotopic_distribution` is importable from `peptacular.sequence`, which is where `docs/migration.rst` says the sequence-based estimate lives. It was listed in `peptacular.sequence.isotope.__all__` but left out of the package namespace, so only `ProFormaAnnotation.estimate_isotopic_distribution` or the submodule path reached it. The migration guide also read as though `pt.estimate_isotopic_distribution(annotations=...)` became `pt.estimate_isotopic_distribution(sequence=...)`. It never did: `pt.estimate_isotopic_distribution` takes a neutral mass in 4.x and 5.0 alike, and that row now names the paths that exist.

### Changed

- Optional-dependency floors are now the lowest release that actually passes the tests exercising them on Python 3.12, measured version by version instead of inherited. `mcp>=2.1.1,<2.4` becomes `mcp>=2.0.0,<3`: 2.0.0 is the first release with `mcp.server.MCPServer` (1.30.0 raises `ImportError`), and the old `<2.4` capped a version that has never been published. `pydantic>=2.13,<3` becomes `pydantic>=2.12,<3`, which is mcp's own minimum rather than ours. `alphabase>=1.9` becomes `alphabase>=1.0.3`: all 19 published releases below 1.0.3 install on Python 3.12 and all 19 fail the same terminal-modification round trip, leaving `Acetyl@Any_N-term` and `Amidated@Any_C-term` unregistered, and 1.0.3 is the first that passes. `psm-utils>=1.0` becomes `psm-utils>=0.9`: our surface is two API points and works back to 0.2.3, but 0.9 is the last pre-1.0 line and the oldest range we would actually fix. `numpy>=1.26` is unchanged and minimal, forced by cp312 wheel availability.
- `pyteomics>=5.0` is tightened to `pyteomics>=5.0.1`. Nothing was broken: pyteomics declares no unconditional dependencies at any version, and 5.0 declares exactly the same dependencies as 5.0.1, so 5.0 only reaches the interop path when `lxml` and `numpy` are already installed, which `peptacular[pyteomics]` does not provide. One resolution effect is worth naming: in the `interop` extra this floor resolves `psm-utils` 1.5.4 rather than 1.5.5, because `psm-utils` 1.5.5 caps `pyteomics<5` — by its own changelog a precaution against the next major release rather than a measured break. Nothing conflicts or fails, so the resolver takes the older `psm-utils` silently.
- The `alphabase` and `interop` extras now declare `pandas>=2.1.2`. The alphabase converters already imported pandas at run time without declaring it. 2.1.2 is the floor rather than 2.1.1, the first release with a cp312 wheel, because 2.1.1 requires `numpy>=1.26.0` with no upper bound: numpy 2.x then loads against a wheel built for the numpy 1.x C ABI and importing pandas raises `numpy.dtype size changed`. 2.1.2 added `numpy<2`, which sits inside our own `numpy>=1.26`. 2.2.2 is the first release to support the numpy 2 ABI.

## [5.0.2] (2026-10-26)

### Fixed

- `TagInfo` declares the `position_id` and `score` fields of `PositionScoreMixin`, which it inherited but never defined: reading either attribute raised `AttributeError`, and a ProForma info tag could not carry a position label or score. ProForma attaches both to any single modification, including `info`.

### Changed

- Updated development and test dependencies.

## [5.0.1] (2026-10-08)

**Behaviour change:** `Fragment.to_mzpaf()` now raises `PeptacularError` when the charge carriers do not agree with the fragment charge (#49); it used to write invalid mzPAF.

### Fixed

- A bare `X` (unknown residue with no mass-bearing modification) now raises `PeptacularError: Mass not available for amino acid: X` in `mass()`, `mz()`, `comp()`, `fragment()`, `fast_fragment()`, `fragment_arrays()` and `isotopic_distribution()`, as `B`, `J` and `Z` already did. It used to count as 0 Da, so `mass("PEPXTIDE")` came out about 110 Da light. `X[+100]`, `X[Formula:C2H3NO]`, `X[Phospho]` and static mods such as `<[+5]@X>` still give X its mass; an `INFO` or label tag alone does not. Digestion is unchanged.
- An unknown-position modification on `X` (`[+100]?X`) no longer gives X a mass, so it now raises `Mass not available for amino acid: X`. A mass-bearing modification on an interval that contains X (`PEP(X)[+10]K`, `(XX)[+10]K`) still gives the total a mass.
- `pi()` and `charge_at_ph()` no longer raise `Invalid amino acid` when a sequence starts or ends with selenocysteine (`U`) or pyrrolysine (`O`). The pKa scales have no U or O entries: a U side chain is now an acid with pKa 5.2 (selenol; Huber & Criddle 1967), an O side chain (amide) is not ionisable, and a terminal U or O uses the scale's generic (mean) terminal pKa. An internal `U` used to contribute no side-chain charge, so for example `pi("PEPUK")` is now 4.73.
- MCP server contracts now accept everything the library calculates with, derived from the library's own constants: `find_modifications` vocabularies add `resid` and `gnome` (all five resolvable CVs, not three); `fragment_peptides` accepts every tacular `IonType` (`z.`, `c-H`, immonium, internal and satellite ions), not only `a`-`z` and `p`; charges accept ProForma charge carriers (`"Na:z+1"`, `["Na:z+1", "H:z+1"]`) besides integers; `isotopes` accepts isotope-label objects (`{"15N": 1}`) besides 13C counts; `enumerate_modifications` rule residues accept every tacular residue code (`U`, `O`, ...), not only the 20 standard ones. Internal-ion rows report a null `position` with their span in `start`/`end`. A requested charge agrees with the encoded one when the carriers match in any order, with `n` and `n` × `H:z+1` equal; an agreeing request keeps the encoded carriers, so `PEPTIDE/[Na:z+1]` at charge 1 stays sodiated.
- MCP `fragment_peptides` now fragments with the encoded charge carriers: a sodiated precursor (`PEPTIDE/[Na:z+1]`) gave protonated fragments.
- `parse_chimeric()` no longer raises `Unsupported charge type: <class 'dict'>` when a chain carries charge carriers (`PEPTIDE+ELVIS/[Na:z+1]`, `PEPTIDE/[H:z+1^2]+ELVIS`). Only bare integer charges worked; each chain now gets the same charge as `parse()` gives it on its own, because both build the annotation through one code path.
- A negative charge carrier occurrence is now serialized as the negated carrier, so it parses back: `parse("PEPTIDEK").set_charge(frag.charge_adducts)` for a -2 fragment wrote `PEPTIDEK/[H:z+1^-2]`, which `parse()` rejects. It is now written `PEPTIDEK/[H-1:z-1^2]` (valid ProForma 2.1, same mass and charge). A bare `/-2` is unchanged.
- `Mods.to_dict()` (e.g. `parse("[MOD:1]?PEP").unknown_mods.to_dict()`) raised `TypeError: Unsupported ProForma JSON value: Mods`, as did `to_json`, `from_dict` and `from_json`. `Mods` now returns `{"mod_type": ..., "modifications": {modification: count}}` and restores from it.
- `set_charge()` with a carrier string or list of strings now writes a negative occurrence as the negated carrier, the same text as passing the `GlobalChargeCarrier` object: `set_charge("H:z+1^-2")` wrote `PEPTIDEK/[H:z+1^-2]`, which `parse()` rejects, and now writes `PEPTIDEK/[H-1:z-1^2]`. Strings that already parsed keep their exact spelling.
- `Mods.from_dict()` now raises `PeptacularError` for a modification count below 1. `{"mod_type": "charge", "modifications": {"H:z+1": -1}}` (or a count of 0) used to load, and `set_charge()` then wrote `PEPTIDEK/[]` with charge 0; a `Mods` whose carriers expand to nothing now clears the charge instead.
- The `Mods.to_dict()` docstring now says `mod_type` is the `ModType` value (`nterm`, `static`, `unknown`, ...), not the section names `ProFormaAnnotation.to_dict()` uses (`n_terminal`, `fixed`, `unlocalized`). The output is unchanged.
- `Fragment.to_mzpaf()` now raises `PeptacularError` when mzPAF would read the charge carriers with a different charge. A hydride carrier (`charge="H:z-1"`) was written `y3{IDE}[M+H]^-1`, which is invalid mzPAF (`[M+H]` is a proton, and section 4.7 requires the adducts to agree with the charge; mzPAF has no hydride notation). Carriers whose total differs from the fragment charge, such as `PEPT[Formula:Zn:z+2]IDE/[Na:z+1]` (written `[M+Na]^3`), raise too.

### Changed

- The source distribution now contains only the source, tests and the README, changelog, citation and license files: no paper, docs, lockfile or repository tooling.

## [5.0.0] (2026-09-24)

**Breaking:** major API cleanup (removed/renamed names, keyword-only options, `PeptacularError` exceptions, tacular 2.0). See `docs/migration.rst` for an old -> new table.

### Removed
- 82 names from the top-level `peptacular` namespace: 52 that belong to tacular and 30 that were internal or moved (the full list is in `docs/migration.rst`). The tacular lookups, `*Info`/`*Lookup` classes and literal types (`AA_LOOKUP`, `ELEMENT_LOOKUP`, `UNIMOD_LOOKUP`, `PSIMOD_LOOKUP`, `PROTEASE_LOOKUP`, `FRAGMENT_ION_LOOKUP`, `ElementInfo`, `FragmentIonInfo`, `IonTypeProperty`, `parse_composition`, ...) must be imported from tacular. `IonType`, `NeutralDelta` and `Protease` are still re-exported. Also removed: `Any`, `SEQUENCE_TYPE`, `MODIFICATION_*_TYPE`, `GLOBAL_CHARGE_TYPE`, `ModLocation`, `MassPropertyMixin`, `OboEntity`, `OntologyLookup`.
- The FASTA module: `peptacular.fasta`, `parse_fasta`, `parse_fasta_text`, `iter_fasta`, `FastaSequence`, `FASTA_INPUT_TYPE` and `FastaFormatError`. Read FASTA with fastatacular (`read_fasta`, `FastaReader`); its entries can be passed straight to peptacular's sequence functions (see `HasSequence` below).
- `peptacular.regex_utils`, `get_regex_match_indices` and `get_regex_match_range` (now private `peptacular._regex_utils`).
- `CV_TO_NAME_PREFIX`, `CV_TO_ACCESSION_PREFIX`, `CV_TO_MASS_PREFIX` (now private).
- `ReadableProtocol`, `SupportsStr`, `handle_number_and_intern_mod` and `utils.get_mods`.
- The deprecated `FLIXIBILITY_SCALES` alias; use `FLEXIBILITY_SCALES`.
- The `peptacular.isotope.isotopic_distribution` alias; use `brain_isotopic_distribution`. `pt.isotopic_distribution` is unchanged.
- The `enzyme_regex=` keyword of `digest`, `cleavage_sites` and `EnzymeConfig` (used by `sequential_digest`).

### Changed
- Requires `tacular>=2.0,<3` (was `>=1.2,<2`). The re-exported protease enum follows tacular's rename: `pt.Proteases` -> `pt.Protease`.
- `PROTON_MASS`, `ELECTRON_MASS` and `NEUTRON_MASS` are re-exported from `tacular.constants` (CODATA 2018) instead of being defined here, and `C13_NEUTRON_MASS` is `tacular.constants.C13_C12_MASS_DIFF` (unchanged, 1.00335483507). The values move slightly: `PROTON_MASS` 1.00727646688 -> 1.007276466621 (-2.6e-10 Da), `ELECTRON_MASS` 0.00054857990946 -> 0.000548579909065 (-4.0e-13 Da), `NEUTRON_MASS` 1.00866491597 -> 1.00866491595 (-2.0e-11 Da). An m/z at charge z shifts by at most 2.6e-10 Da, far below any instrument's resolution.
- The Da/ppm switch is named `tolerance_unit` everywhere, as across tacular-omics, and typed with `tacular.types.ToleranceUnit` (no local copies). Calls into tacular use its renamed `tolerance_unit=` keyword.
- Every public module declares `__all__`; `peptacular.__all__` is explicit and tested.
- `parallelMethod`/`parallelMethodLiteral` are renamed `ParallelMethod`/`ParallelMethodLiteral`.
- `n_workers`, `chunksize` and `method` are keyword-only on every parallel function.
- `isotopic_distribution` and `estimate_isotopic_distribution` take `sequence=` instead of `annotations=`.
- Digestion takes `enzyme=`, a protease name or a compiled `re.Pattern`. A string is only looked up as a protease name; an unknown name raises the new `UnknownEnzymeError` (a `PeptacularError`) instead of being used as a regex. `digestion.core.resolve_enzyme` does the lookup. `EnzymeConfig` has `enzyme` instead of `enzyme_regex` and is frozen.
- `ProFormaAnnotation.digest`/`simple_digest`/`sequential_digest` are renamed `digest_spans`/`simple_digest_spans`/`sequential_digest_spans`, since they return spans while the functional `pt.digest` returns sequence/span pairs. The batch `"digest"` operation calls `digest_spans`.
- `ProFormaAnnotation` is unhashable (`__hash__ = None`): it is mutable, so a hash could change while it sits in a set or dict. Key on `annot.serialize()`.
- The library raises `PeptacularError` subclasses instead of bare `ValueError`, and `InvalidPositionError` (still an `IndexError` subclass) instead of a bare `IndexError`. The ProForma component parsers raise `ProFormaFormatError`. The MCP layer still raises `ValueError` for pydantic.
- Optional parameters are keyword-only across the public API. Only the input, required arguments and a short list of natural second arguments (`charge` for `mass`/`mz`/`comp`/`isotopic_distribution`, ion type(s) and charge(s) for `frag`/`fragment`/`fast_fragment`, `mods`, `size`, `pH`, ...) stay positional. Every parallel option and every `inplace`/`validate` flag is keyword-only.
- Typo renames in `peptacular.property.data`: `AMIGUOUS_AMINO_ACID_MAP` -> `AMBIGUOUS_AMINO_ACID_MAP`, `surface_accessiblility_janin` -> `surface_accessibility_janin`, `hphob_agros` -> `hphob_argos` (enum member `AGROS` -> `ARGOS`), `hphob_adoberin` -> `hphob_aboderin` (`ADOBERIN` -> `ABODERIN`).
- `get_mod_type` and `_resolve_mod_types` raise `TypeError` (not `ValueError`) for an argument of the wrong type. A string naming no mod type still raises `PeptacularError`.
- `enzyme=""` no longer means a nonspecific digest; it raises `UnknownEnzymeError`. Use `enzyme="unspecific"` or `pt.nonspecific_digest`.
- `calculate_composition=` is renamed `calculate_with_composition=` wherever it appears (`mass`, `mz`, `fragment`, ...).
- `brain_isotopic_distribution(chemical_formula, ..., charge_state=)` is now `brain_isotopic_distribution(formula, *, ..., charge=)`.
- `coverage`, `percent_coverage` and `modification_coverage` methods take `subsequences=` instead of `annotations=`.
- `annot[int]` raises `UnsupportedOperationError` with a hint (`annot[i:i+1]` or `annot.stripped_sequence[i]`) instead of a bare `TypeError`.
- Bare `KeyError`/`ValueError`/`TypeError` from user input at entry points are `PeptacularError` subclasses. `Mods` snapshots its mapping so its hash stays stable. `BatchResult` is compared by value and is not hashable when it holds an annotation, list or dict.
- `Fragment` is immutable (`__slots__`; assignment raises `dataclasses.FrozenInstanceError`). Build a changed copy with `fragment.replace(mass=...)`, which takes the constructor names and rejects unknown keys. Fragments compare and hash by value (the cached composition is not part of the value). Pickle and copy still work.
- MCP (`peptacular-mcp`): tool arguments and fragment rows use the library's names, with no aliases. `fragment_peptides` takes `ion_types` (was `ion_series`) and `isotopes` (was `isotope_offsets`), and `include` offers `"mzpaf"` (was `"label"`). `enumerate_modifications` takes `max_variable_mods` (was `max_variable_modifications`). Fragment rows use `FRAGMENT_RECORD_KEYS` names: `ion_type`, `position`, `charge_state`, `mass`, `neutral_mass`, `mzpaf` (were `ion_series`, `ordinal`, `charge`, `ion_mass_da`, `neutral_mass_da`, `label`); `get_reference(topic="ions")` rows say `ion_type`. `analyze_peptides` and `compare_peptides` measurements and row keys, and `isotope_envelopes` axis values, are `neutral_mass` and `mass` (were `neutral_mass_da` and `ion_mass_da`); `find_modifications` rows use `mass` and `mass_error` (were `mass_da` and `mass_error_da`; `mass_error_ppm` is unchanged). No MCP name carries a `_da` suffix. The response `contract_version` is `"2.0"`. See the MCP table in `docs/migration.rst`.
- `Fragment.losses` is renamed `Fragment.deltas`, to match the constructor argument: the property, `asdict()`, the string form and the MCP fragment rows (`losses` -> `deltas`) all use `deltas`. `Fragment` options after `charge_state` are keyword-only.
- A monoisotopic proton charge carrier weighs CODATA `PROTON_MASS`, as mzPAF (section 4.4.1), pyteomics and OpenMS use; 4.x `fragment()` and `mass()` used H - e, 1.43e-8 Da lighter. Monoisotopic `mass()`, `mz()` and `fragment()` values move by +1.43e-8 Da per charge in mass and +1.43e-8 Da in m/z (-1.43e-8 Da for deprotonated ions), and `fast_fragment` (which already used `PROTON_MASS`) now matches `fragment()` to within 1e-9 Da. A mass summed from a charged composition adds `HYDROGEN_BINDING_MASS` per proton, so the composition and mass paths agree. Average masses still use average H minus an electron and are unchanged.
- Faster: `fragment()` terminal series sum a per-residue mass vector instead of slicing the annotation per ion, and build the isotope/delta/loss products and ion-type lookups once per series instead of once per ion (49 -> 1,298 peptides/s for modified peptides, b/y at charges 1 and 2: indicative, direct run on one core); digest functions return substrings for plain sequences and skip parsing plain strings; `comp` counts residues once and scales each residue composition. Composition mode, formula deltas, isotope swaps and static/isotope/charged mods still take the slicing path; results are equal to within 1e-9 Da.
- `multiprocessing` and `concurrent.futures` are imported lazily, which speeds up `import peptacular`.
- mzPAF neutral-loss labels use the canonical mzPAF names for the known losses (`-NH3`, `-H2O`, `-H3PO4`, `-HPO3`, `-HCONH2`, `-HCOOH`, ...) and write any other formula in Hill order (`+NaS`, `+[13C2]H2`). 4.2.0 wrote `-H3CON` and `-H2CO2`, and tacular 2.0 would have given `-H3N`; every other label equals 4.2.0 on a 400-peptide x 10-loss differential (`tests/reference/mzpaf_neutral_losses_4_2_0.json`).
- A `neutral_deltas=` loss that is impossible for an ion (H3PO4, HPO3 or SO3 from an unmodified S/T/Y) skips that ion instead of aborting the whole `fragment()` call with `InvalidAdjustmentError`. An explicit `deltas=` entry still raises.
- More keyword-only options: every `ProFormaAnnotation` constructor option after `sequence`; `Interval(ambiguous=, mods=, validate=)`; `validate`/`inplace` on `Interval.set_mods`/`append_mod`/`extend_mods`; `Fragment.to_mzpaf(include_sequence=)` and `serialize(format=, include_sequence=)`; the options of `AnnotationProperties.calc_property`/`property_windows`/`property_partitions`; `get_mass(*, monoisotopic=)` on `Mod`, `Mods` and every ProForma component class (as in tacular 2.0), and the options of `ChargedFormula.from_string`/`serialize`/`from_composition`, `FormulaElement.from_string` and `ModificationTags.validate`. `tests/test_v5_signatures.py` now walks every public class.
- `EnzymeConfig.semi_enzymatic` is renamed `semi` (the name `digest()` uses) and its options are keyword-only.
- `Interval.append_mod` returns the interval, or the new copy when `inplace=False` (it returned None).
- `pt.parse` raises a `TypeError` naming the accepted inputs for bytes, None or a number, and accepts an object with a str `sequence` (a FASTA entry).
- `fragment()` and `fast_fragment()` accept a single ion type, charge, isotope or neutral delta without a list. A multi-letter ion type string such as `"by"` is one ion type; 4.x iterated it letter by letter.
- `PeptidoformIon.get_mass` and `CompoundPeptidoformIon.get_mass` raise `UnsupportedOperationError` with a hint instead of a bare `NotImplementedError`; their dead `get_composition` methods are removed.
- `ProFormaAnnotation`'s mass and fragment internals moved to private modules. A subclass that overrides private methods (`_frag*`, `_fragment*`, `_base_*`, `_mass_and_charge`) is no longer called by `mass()`, `frag()` or `fragment()`; override the public methods instead.

### Added
- `fragment_arrays()` and `ProFormaAnnotation.fragment_arrays()`: the ions of `fragment()` as a dict of numpy columns (`FRAGMENT_ARRAY_KEYS`: `peptide_index`, `ion_type`, `position`, `end_position`, `charge_state`, `mz`, `mass`, `isotope`, `isotope_label`, `delta_label`, `delta_mass`), one row per ion, in the same order and with the same float values. `pl.DataFrame`/`pa.table`/`pd.DataFrame` take the dict as is. Plain a/b/c/x/y/z series are computed with numpy prefix sums (about 10x faster than `fragment()` plus a table for 10k peptides); other ions go through `fragment()`. Needs the new `numpy` extra (`pip install "peptacular[numpy]"`); without numpy it raises `MissingOptionalDependencyError` naming that command.
- `ProFormaAnnotation.map_isotopes()`: the global isotope labels as `{element: isotope}` (`<13C>PEP` gives `{C: 13C}`). It replaces the internal `_map_isotopes()`, which is removed (no alias).
- `HYDROGEN_BINDING_MASS` (`PROTON_MASS - (HYDROGEN_MASS - ELECTRON_MASS)`, 1.43e-8 Da), the term a composition-based charged mass adds per proton so it lands on `PROTON_MASS` (see `docs/mass_calculation.rst`).
- `Fragment.replace(**changes)`, `Fragment.__eq__` and `__hash__` (by value). `replace` and the `Fragment` constructor accept the values `deltas`, `isotopes` and `charge_adducts` return.
- `digest_records` and `fragment_records` return digest and fragment results as lists of plain dicts (one per peptide or ion) for `pandas.DataFrame(...)` or `polars.DataFrame(...)`; column names are in `DIGEST_RECORD_KEYS` and `FRAGMENT_RECORD_KEYS`. Every value is a str, int, float, bool or None, one type per column: an internal ion's span is split into `position` and `end_position`. Digest rows carry the input's `accession` (or a PEFF entry's `db_unique_id`); `digest_records` takes one protein, a list or a generator, and `fragment_records` takes one peptide's fragments or the nested list a batch `fragment` returns. peptacular does not depend on pandas or polars. See `docs/records.rst`.
- Localization isomers: `localization_isomers` (also an annotation method) expands unknown-position mods (including `^n`), ranges and `#label` groups into concrete placements, one mod per residue (a `#label` group that lists a residue already carrying another mod raises `PeptacularError`), keeping each group's label and score on the placed mod; `max_isomers=` caps the expansion (default `DEFAULT_MAX_ISOMERS` = 10,000, `None` for no limit). `candidate_sites(peptide, mod, *, residues)` places a mod on residues you name. `site_determining_ions` returns the fragments unique to each isomer against all others, and `pairwise_site_determining_ions` returns, for each ordered pair `(i, j)`, the ions of `i` that `j` cannot explain (the Ascore/PhosphoRS comparison). Both match within `tolerance` in `tolerance_unit` (`"da"` or `"ppm"`, typed `tacular.types.ToleranceUnit`). Candidate sites come only from the ProForma string. See `docs/localization.rst`.
- `PeptacularKeyError` (a `PeptacularError` and a `KeyError`) and its subclass `UnknownElementError`; `UnknownEnzymeError` now subclasses `PeptacularKeyError`.
- `HasSequence`: a protocol for any object with a `.sequence` string. Sequence functions, `batch`, `iter_batch` and `diagnose` accept such objects (fastatacular and PEFF entries) directly, with no dependency on those packages.

### Fixed
- MCP `fragment_peptides`: a formula delta that some ions cannot lose (`"H3PO4"` on y1 of `PEPS[Phospho]TIDE`) no longer fails the whole call. Those ions are skipped and listed in one short `impossible_ions_skipped` diagnostic. `"-H3PO4"` is accepted as the same loss, `"+HPO3"` is a gain, and a formula that does not parse is rejected up front with an actionable message. The tool description states the sign rule. An impossible adjustment elsewhere reports a one-line message instead of the full composition.
- Loss and isotope ions of peptides with named modifications keep the mods' listed database masses. With `deltas=` (formula losses such as `"H2O"`), `neutral_deltas=` or `isotopes=`, `frag()`, `fragment()` and `mass()` summed the mods' elemental compositions instead, so `PEM[Oxidation]TIDEK` y6-H2O was 3.8e-7 Da off the plain y6 minus water. A loss or isotope peak is now exactly the plain ion plus its delta. **Negative-mode masses change:** negative charges took the same composition path even for plain ions, so every negative-charge mass, m/z and fragment moves by up to about 3e-6 Da monoisotopic and about 1e-3 Da average (`PEM[Oxidation]TIDEK/-2` mass goes from 975.4230099731 to 975.4230103537, now exactly the neutral mass minus two protons, as in positive mode). Composition is still used for `calculate_with_composition=True` and under global isotope labels (`<13C>`).
- `Fragment.to_mzpaf` wrote a formula gain (`deltas={"H2O": -1}`) as a loss (`-H2O`); it now writes `+H2O`. A numeric mass delta is written as a signed fixed-point mass rounded to 6 decimals (`b2-34.0` for `{-17.0: 2}`, `+0.00001` for `1e-5`) instead of raising.
- `Fragment.to_mzpaf` and `serialize(format="mzpaf")` write a negative charge signed (`y3{IDE}^-1`, `b3{PEP}^-2`) instead of as a bare magnitude (`^1`), which parsed back as a positive ion 2 Da heavier per charge. This reverses the 4.x change. The new `signed_charge=False` keyword writes the magnitude only (mzPAF 1.0.1 section 4.8), matching paftacular's `serialize(signed_charge=False)`. That form is only valid alongside negative-mode spectrum metadata (at z=-1 it has no charge suffix).
- The mzPAF label of an immonium ion dropped a terminal modification on its residue, so the label's mass was wrong: `[Acetyl]-PEPTIDE` at position 1 gave `IP`. The terminal mod is now written as the immonium modification (`IP[Acetyl]`, `IE[Amidated]`), as paftacular 2.0 does. A global fixed mod that applies to the residue is folded in the same way (`<[Oxidation]@P>` gives `IP[Oxidation]`, not `IP`, which was 15.995 Da off). A global isotope label is written as isotope shifts, one per labelled atom of the final ion, counted after the immonium offset, formula deltas and any atoms a charge carrier removes (`<13C>P` gives `IP+4i13C`, not `IP`, which was 4.013 Da off; `<D>P` gives `IP+7i2H`, and `IP+6i2H^-1` at charge -1; `<15N>K` with an NH3 loss gives `IK-NH3+i15N`). Mass-only deltas, `+i` shifts and adduct atoms are not labelled, so a heavy carrier is counted once, in its adduct (`<2H>P` with `D:z+1` gives `IP+7i2H[M+[2H]]`). An isotope label plus a mass-only mod on the residue raises, since the atoms cannot be counted. More than one modification to write (for example `[Acetyl]-P[Oxidation]`) raises `PeptacularError`. The mod tag is now the plain name, so `P[U:Oxidation]` gives `IP[Oxidation]` (was `IP[U:Oxidation]`, same mass).
- Full-length satellite ions ignored the terminal modification on the residue whose side chain is cleaved: v, w, wa, wb (and their residue-specific variants) dropped the N-terminal mod, and d, da, db dropped the C-terminal mod, so `[Acetyl]-PPA` v3 had the same mass as `PPA` v3. The terminal mod sits on the backbone and now stays, so every full-length ion type carries both terminal mods like a/b/c/x/y/z. Shorter ions are unchanged.
- A hydride charge carrier (`charge="H:z-1"`) counted as a proton: `is_protonated` was True, so the fragment's mzPAF label was `y3{IDE}^-1`, which reads back as the deprotonated ion 2.016 Da lighter. `ChargedFormula.is_protonated` (and so `GlobalChargeCarrier.is_protonated`) is now True only for plain hydrogen carrying +1 per atom. A hydride is kept as an adduct and written `y3{IDE}[M+H]^-1` (`[M+2H]^-2` for two), which paftacular 2.0 parses to the same m/z. The fragment mass was already right. Charge carriers that sum to zero (`["H:z-1", "Na:z+1"]`) now make `to_mzpaf` raise `PeptacularError` instead of writing a label that reads as +1, as paftacular does.
- d, da, db, w, wa and wb ions of a residue that carries a modification (explicit, or from a global fixed mod such as `<[Oxidation]@V>`) were built as if the mod stayed on the side-chain remnant: `PEPV[Oxidation]K` d4 gave `d4{PEPV[Oxidation]}`. These ions keep part of the cleaved side chain, so they are not defined there: `frag()` raises `PeptacularError`, as paftacular 2.0 does, and `fragment()` leaves them out. v ions lose the whole side chain and still drop the mod.
- `fragment()` raised `InvalidAdjustmentError` for a whole series when one ion could not exist, such as the one-residue d1 of `V-[Amidated]` or a1 of `G-[Amidated]` at charge -1. Any series now leaves that ion out; an explicit `frag()` of it, or a `deltas=` the ion cannot take, still raises. An ion the caller's `isotopes=` do not fit (`{"15N": 3}` on b1) is left out too, and `fragment()` raises only when no requested ion is left.
- `Fragment.to_mzpaf` and `serialize(format="mzpaf")` of an uncharged fragment (charge 0, or `frag()` without a charge) wrote a label with no charge suffix, which reads as +1. They raise `PeptacularError`; build the ion with `charge=1`. `fragment_records` gives `mzpaf=None` for it.
- Several charge carriers on a labelled ion gave a composition that depended on their order (`["H-1:z-1", "H:z+1", ...]` on `<D>PEK` could raise). Carriers are summed per element before they are applied.
- Negative charge on a deuterium-labelled peptide (`<D>PEK`, `<2H>PEK`) raised `InvalidAdjustmentError`: deprotonation removed an ¹H the labelled composition did not hold. A charge carrier that removes atoms now takes the isotope the ion holds (a deuteron here), so the composition stays valid and matches the mass. A carrier that names an isotope (`D-1:z-1`) never takes a light atom instead: on `PEK` it still raises.
- The fixed offsets of the ax and bx internal ions are written in Hill order like every other delta: `-H2` and `+CO-H2` instead of `-2H` and `+CO-2H`. This matches paftacular.

## [4.2.0] (2026-09-23)

### Fixed
- `fast_fragment` put static N-terminal mods (`<[Carbamidomethyl]@N-term>`) on the last residue and C-terminal ones on the second-to-last. It now matches `frag()`.
- Immonium and internal fragments counted neutral-loss sites on the whole parent sequence instead of the fragment, so they got losses the fragment cannot have (or raised `InvalidAdjustmentError`).
- `simple_digest`/`generate_regex` dropped a site at the sequence ends when `restrict_before` (C-terminal cleavage) or `restrict_after` (N-terminal cleavage) was set: `KAAAKAAA` with K not after P now cleaves at 1 and 5.
- `sequential_digest` reported only the first enzyme's missed cleavages. The count is now the uncut sites of every enzyme inside the span.
- `is_subsequence(..., order=False)` raised `KeyError` when the subsequence had a residue the sequence lacks; it returns `False`.
- `ProFormaAnnotation.__hash__` depended on modification order while `==` did not, so equal annotations could hash differently. Comparing an annotation with a non-annotation now returns `False` instead of raising `NotImplementedError`.
- Modification names ending in `(...)` lost that suffix: it was read as a localisation score. `K[U:Label:13C(6)]` raised `UnknownModificationError`, `N[HexNAc(2)]` weighed as one HexNAc, and `C[L-cystine (cross-link)#XL1]` did not resolve. Per ProForma 2.0 a score only follows a `#group` label, so `(n)` is now part of the name unless it follows one.
- `isotopes=n` failed with `InvalidAdjustmentError` on ions with no light atoms left to swap (y1 of `K[Formula:[13C6]C-6]`) and was silently ignored under a global `<13C>` label. The offset is now added as a mass delta when no composition is requested; asking for more heavy atoms than the ion has still raises.
- The C-terminal pKa values of Glu and Gln were swapped (E 2.17, Q 2.19). They now match the cited table (E 2.19, Q 2.17), which shifts `charge_at_ph` and `pi` slightly for peptides ending in E or Q.
- `parse_chimeric` read cross-linked peptidoforms (`A//B`) as separate chimeric ions, so `serialize_chimeric` wrote them back as `A+B`, a different meaning. Cross-links are not supported, so it now raises `UnsupportedOperationError`.
- Satellite ions (d, v, w and the residue-specific da/db/wa/wb variants) summed every residue of the fragment and then added the side-chain remnant, counting the cleaved residue twice. They now use the mzPAF 1.0.1 sum of the other residues (n-1 for d, c-1 for v and w) plus the remnant; the cleaved residue's modifications leave with its side chain. Requesting `d` or `w` now also yields the generic ion (it returned only da/db or wa/wb, so `fragment("SAMPLER", ion_types=["d"])` was empty), db now forms on the last residue like da and wb on the first like wa, a residue-specific match no longer stops later positions in `fragment()`, and `frag(position=...)` checks the fragment's own terminal residue. Masses also follow tacular's corrected d/v/w offsets (tacular 5ffebec).
- `Fragment.to_mzpaf` wrote the Biemann z ion as mzPAF `z`, which mzPAF 1.0.1 defines as the z-dot radical, so the label parsed back 1.008 Da heavy; z-dot was written as `z.`, which is not mzPAF. z-dot is now `z`, and Biemann z, z+H and c-H are written as `z-H`, `z+H` and `c-H`, matching paftacular's `to_mzpaf`.
- `C13_NEUTRON_MASS` was rounded to 1.003350; it is now the AME2020 13C-12C difference, 1.00335483507.
- `parse` and `parse_chimeric` raised a bare `ValueError` for invalid ProForma, and `parse` raised `ValueError` for chimeric or cross-linked input. They now raise `ProFormaFormatError` (a `ValueError` subclass, so existing `except ValueError` still works) and `UnsupportedOperationError` respectively.
- `parse` looped forever on a `?` that does not follow a modification (`?[Phospho]PEPTIDE`). It now raises `ProFormaFormatError`.
- Malformed modification, glycan, isotope, static-mod and adduct strings parse lazily, so they surfaced from `mass()` as a bare `ValueError` (or `KeyError` for an unknown isotope such as `<113C>`). They now raise `ProFormaFormatError`. A non-numeric adduct multiplier (`/[Na:z+1^x]`) was read as `^1`; it is now a parse error.
- `pt.shift("PEPTIDE", "a")` raised `TypeError: not all arguments converted during string formatting`. A non-integer `n` now raises `TypeError: n must be an int`.
- `fragment(ion_types=["q"])`, `frag(ion_type="q")` and `mass(..., ion_type="q")` leaked the enum's `'q' is not a valid IonType`. They raise `UnsupportedOperationError` listing the valid ion types.
- `pt.digest(seq, "notanenzyme")` silently used an unknown protease name as a regex and returned the sequence uncut. A string that is neither a known protease nor contains regex metacharacters now emits a `UserWarning`; behaviour is otherwise unchanged.
- `append_mods` wrote a list or tuple value as one bracketed string (`pt.append_mods("PEMTIDE", {1: ["Oxidation"]})` gave `PE[['Oxidation']]MTIDE`, invalid ProForma), and `extend_mods` iterated a bare string character by character (`{1: "Oxidation"}` gave `PE[O][x][i]...`). `append_mods` now adds each item of a list/tuple (a `(mod, count)` pair is still one mod with a count), and `extend_mods` treats a string, number or `Mod` as one modification. The same applies to the `ProFormaAnnotation.append_*`/`extend_*` methods.
- Bare `ValueError`s on main public paths are now typed (all still `ValueError` subclasses): `mass("")` raises `CompositionError`; out-of-range slices and `frag(position=...)` raise `InvalidPositionError`; invalid `parse_fasta_text`/`iter_fasta` input raises `FastaFormatError`.

### Added
- `ProFormaFormatError`, raised for strings that are not valid ProForma.
- `PeptacularError(ValueError)`, the common base of `ProFormaFormatError`, `UnknownModificationError`, `CompositionError`, `InvalidAdjustmentError`, `UnsupportedOperationError` and the two new classes below. `except ValueError` still catches all of them.
- `InvalidPositionError` (slice index or fragment position outside the sequence) and `FastaFormatError` (invalid FASTA text), both `PeptacularError` subclasses.
- Docstrings for the property functions (`pi`, `charge_at_ph`, `hydrophobicity`, ...), `set_mods`/`append_mods`/`extend_mods`/`remove_mods`, `isotopic_distribution`, `left_semi_digest`/`right_semi_digest` and `ModType`; `set_start_method` has a `-> None` return annotation. The error classes are documented in the streaming guide, README, `llms.txt` and `llms-full.txt`.

### Changed
- Requires `tacular>=1.2,<2` (was `>=1.1.0`): tacular 1.2 bundles PSI-MOD 1.039.0 and the corrected d/v/w satellite-ion offsets.
- An unknown isotope label (`<113C>PEPTIDE`) now raises `ProFormaFormatError` instead of `KeyError`. Code that caught `KeyError` for this case must catch `ProFormaFormatError` (or `ValueError`).
- `Diagnostic.code` from `pt.diagnose`/`pt.batch(errors="collect")` follows the new types: an empty sequence reports `unavailable_composition` and an unknown ion type `unsupported_operation` (both were `calculation_error`).
- Reference-value tests (`tests/reference/`) against pyteomics, Biopython, ExPASy ProtScale and the ProForma 2.0 spec examples, and Hypothesis property tests (`hypothesis` added to the dev group).

## [4.1.0] (2026-09-23)

### Fixed
- `pt.get_mods` is the documented functional `get_mods(sequence, mods)` again. The internal `peptacular.utils.get_mods` (a `ModType` list helper) had shadowed it through the star imports.
- `chem`, `constants`, `regex_utils`, `spans` and `utils` define `__all__`, so `from peptacular import *` and `pt.` no longer expose stdlib/typing helpers (`re`, `sys`, `Counter`, `Sequence`, `Final`, ...).
- `POLARITY_SCALES` was defined twice in `property/data.py`; the unused string-keyed copy is removed. The enum-keyed table (the one already in effect) is unchanged.
- The MCP server instructions and `peptacular://conventions` resource name `spxtacular` (not "Spectacular") as the package for observed spectra.
- Added docstrings to `ProFormaAnnotation`, `Interval`, `Fragment` and `get_mod_type`.
- `just lint` now checks `tests/` as CI does, and `just check` runs the new `just format-check`.

### Deprecated
- `FLIXIBILITY_SCALES` is renamed `FLEXIBILITY_SCALES`. The old name still works and emits a `DeprecationWarning`.

## [4.0.1] (2026-09-23)

### Changed
- Capped the tacular requirement below the next major version (`tacular>=1.1.0,<2`) so a breaking tacular release cannot reach installs before it is tested.

### Maintenance
* Publish from GitHub Actions with PyPI trusted publishing (`publish.yml`);
  release metadata is checked against the tag.
* Keep `__version__`, `CITATION.cff` and `.zenodo.json` in sync with
  `scripts/release_version.py` (`just set-version X.Y.Z`).
* CI tests Python 3.12-3.14 on Linux plus macOS and Windows, the lowest
  direct dependency versions, and the built wheel.

## [4.0.0] (2026-09-13)

### Added
- Added one-command version synchronization for package and citation metadata, with CI checks for release tags, changelog dates, and built distribution versions.

### Changed
- Accelerated ordinary precursor and neutral mass/m/z calculations by avoiding fragment allocation and charge-override copies, and using direct residue mass lookups.
- Replaced exact-mass isotope fine-structure convolution with the BRAIN Newton-Girard recurrence. Isotope distributions now contain one aggregated peak per populated nominal neutron offset with an exact probability-weighted center mass.
- Isotope envelopes now use adaptive sizing when `max_isotopes` is omitted. Weak leading peaks are retained through the last peak that meets the relative-abundance threshold.
- Peptide averagine now subtracts the fixed terminal composition before applying mass-scaled elemental ratios.

### Fixed
- Validate isotope counts before cache lookup so cached integer counts cannot cause boolean or floating-point counts to be accepted.
- Report a clear validation error when calculating mass, m/z, composition, or fragments from an empty sequence.

### Removed
- Removed the `distribution_resolution`, `use_neutron_count`, and `conv_min_abundance_threshold` isotope arguments. Every `IsotopicData` result now provides both center mass and nominal neutron offset directly.
- Removed `IsotopeLookup`. BRAIN calculations use bounded internal caches and no longer require coarse 50 Da mass bins.

### Migration from 3.x
- Remove `distribution_resolution`, `use_neutron_count`, and `conv_min_abundance_threshold` from isotope calculation calls.
- Use each result's `mass` for its probability-weighted center mass and `neutron_count` for its nominal isotope position. Results are aggregated nominal peaks, so callers expecting exact-mass fine structure must use a different calculation method.
- Replace `IsotopeLookup` with direct isotope calculation calls. Existing mass and m/z APIs remain available.

## [3.3.0] (2026-09-04)

### Added
- Optional local MCP integration with 12 stateless tools for theoretical calculations, annotation transformations, and reference lookup. Small inline batches return bounded structured results with diagnostics.
- Optional Pyteomics, psm_utils, and AlphaBase interoperability adapters with separate installation extras.
- Versioned ProForma JSON serialization for annotations and structured components, with a bundled JSON Schema.
- Streaming `iter_fasta()` with gzip paths, encoding overrides, line-numbered structure errors, and caller-owned stream preservation.
- `batch()` and bounded `iter_batch()` APIs with ordered input indexes, opt-in error collection, reusable executors, and local multiprocessing contexts.
- `diagnose()` and structured diagnostics for parsing, validation, and calculation failures, with specific ValueError subclasses for common scientific errors.

### Fixed
- Materialized batch digestion spans so lazy failures are collected and process workers can serialize their results.
- Included intrinsic charge when applying electron-mass corrections to annotation isotope distributions.
- Hardened JSON field and number validation, expanded the bundled schema, and rejected duplicate JSON keys.
- Guarded optional conversions against annotation data loss, invalid element counts, and truncated AlphaBase charges.
- Precursor (`p`) and neutral (`n`) fragments generated through `fragment()` now leave their position unset, allowing the default lazy `.composition` and `.sequence` properties to represent the complete parent sequence instead of raising an invalid-position `ValueError`.
- Curly-brace glycan mass components now reject non-finite and malformed numeric values such as `{+nan}`, `{+inf}`, and `{1e309}` instead of propagating `NaN` or infinity through mass calculations.
- Programmatically constructed integer glycan masses are normalized to floats and serialize consistently instead of being mistaken for charged formulas.
- Corrected John R. Yates III's given name, surname, and suffix fields in the JATS paper metadata.
- Unified global isotope and elemental adjustment handling across mass and composition paths, including ion terminal atoms and impossible isotope or loss counts.
- Fast fragmentation now accounts for annotation isotope labels, intrinsic charges, labile precursor modifications, and average masses through regular-path fallbacks. Unsupported ion series and invalid charges now raise instead of returning misleading values.
- Derived ion mass offsets from elemental formulas so charge states share consistent mass precision.
- Forwarded `keep=False` correctly when filtering modifications on a copy.
- Protected cached delta and charge mappings against caller mutation, bounded helper caches, preserved negative charge-carrier atom counts, and rejected non-finite delta values and invalid counts.

### Changed
- Expanded package CI to cover pull requests and release-relevant configuration files, removed redundant test-suite executions, added package-build validation, and made the publishing workflow run lint, type, test, and build checks before uploading to PyPI.
- Small automatic batches run sequentially, worker counts are capped to available work, and worker/chunk settings are validated before execution.
- Added Python 3.13/3.14 and macOS/Windows CI coverage, documentation and example checks, an installed-wheel smoke check, and an explicit 79% branch coverage baseline with an 83% improvement target.
- Migrated development dependencies to standard dependency groups and resolved the new optional dependency extras.

### Deferred
- Cross-link calculations remain on the separate feature branch.
- Select random modifications from the reference databases.
- Review terminal modification handling for w, v, and d ions.
- Review string interning and modification cache reuse.

## [3.2.0]
### Added
- Glycan composition components given as a molecular formula or monoisotopic mass in curly braces, intermixed with named monosaccharides (ProForma 2.1 §10.2): `Glycan:{C8H13N1O5}1Hex2` (formula), `Glycan:{C8H13[15N1]O5}1Hex2` (isotope-labelled formula), `Glycan:{C8H13N1O5Na1:z+1}1Hex2` (charged formula, level 3), and `Glycan:{+203.079}1Hex2` (bare mass). Formula/charged-formula components contribute an elemental composition (and charge); a bare-mass component contributes mass and routes through the delta-mass path (so `mass()` works and `comp()` raises the same "cannot calculate composition with delta mass" error as any other bare-mass modification). `GlycanComponent` now accepts `Monosaccharide | ChargedFormula | float` — the previous `NotImplementedError` on a formula component is removed — and serializes formula components as `{...}` (no `Formula:` prefix) and masses as `{+m}`.

### Fixed
- `Fragment.composition` on the lazy path (`calculate_composition=False`) now applies the fragment's ion-type offset instead of returning the sub-sequence's *precursor* composition. A b-ion's lazily computed composition was heavier than its own `.mass` by a full water (e.g. `EVTKLE` `b4`: composition implied 476.27 Da vs the fragment's 458.26 Da); y-ions coincidentally matched because a y-ion's neutral composition equals its C-terminal sub-sequence's precursor. The lazy path now agrees element-for-element with the eager (`calculate_composition=True`) path across b/y/a/c/x/z ions, charges, mods, custom deltas and global isotope labels.
- Glycan compositions with whitespace between monosaccharide/count tokens (e.g. `Glycan:Hex5 HexNAc4`) are now parsed instead of raising `Could not parse glycan composition`. Per ProForma 2.1 §10.2 ("Spaces MAY be used around the names or numbers"), `_parse_glycan_composition` now skips whitespace between tokens and between a name and its count.

## [3.1.2]
### Changed
- Bumped the `tacular` dependency floor to `>=1.1.0`, which fixes several upstream data-consistency bugs: isotope-labelled modification compositions (e.g. `UNIMOD:536`, `Label:13C(2)15N(1)`) that dropped their isotope atoms while keeping the correct mass, all 9 internal-fragment-ion mass offsets (previously shifted so the default "by" internal fragment was `-CO` instead of `0`), and two neutral-loss formulas (Formic acid, Formamide) that were parsed with a dropped repeated-element count.

### Added
- Clearer, more actionable parse/validation error messages aimed at both humans and AI agents: they now name the offending value, state what was expected, and (for parse errors) point at the exact position. Unknown-modification errors include a hint listing valid ways to specify a modification (name, CV accession, formula, glycan, or delta mass).

### Fixed
- Repeated fragment charge carriers (e.g. `frag(..., charge=["Na:z+1", "Na:z+1"])`) no longer collapse to a single carrier: `adjust_mass_mz`/`adjust_comp` built the fragment's adduct tuple from `_mods.keys()`, dropping the per-carrier occurrence count, so the returned `Fragment` reported one Na (with a `neutral_mass` off by a full sodium) and serialized to `[M+Na]` where the mass reflected two. `Fragment.to_mzpaf` now also folds a carrier's collection-level count into the mzPAF repeat prefix, so a doubly-repeated carrier renders `[M+2Na]` consistently whether written as two list entries or as `Na:z+1^2`
- `Fragment.sequence` now serializes the fragment's external charge instead of `charge_state`, which includes charge intrinsic to an internal formula modification (e.g. `[Formula:CH2:z+1]`); a fragment with one external proton and an internal `+1` formula charge previously emitted `/2` (double-counting the internal charge) contradicting its own mass/mz and the `comp` property
- `SequenceElement.get_composition` now routes its modification merge through the negative-count-safe `add_composition` helper instead of `Counter` `+=`; a residue carrying an atom-removing mod (e.g. `N[Formula:O-1]`) previously kept the removed atom, giving a composition/mass too heavy by that atom (the parallel `comp()` path was already fixed)
- `GlobalChargeCarrier.to_mz_paf`/`Fragment.to_mzpaf` now include a repeated adduct's occurrence count (e.g. `[M+2Na]` for two sodium atoms, per mzPAF spec section 4.7's own example) instead of silently dropping it, and multiple distinct adducts are now alphabetized (`[M+H+Na]` rather than `[M+Na+H]`) as the spec recommends
- `Fragment.to_mzpaf` now raises a clear `ValueError` for a numeric neutral-loss/gain delta instead of emitting a bare mass (e.g. `y1{E}+15.99490`) that isn't valid mzPAF syntax; mzPAF neutral losses (spec section 4.5) must be a chemical formula or a named reference group, and there is no representation for an arbitrary unnamed mass delta
- `ChargedFormula.from_mz_paf` no longer requires a `Formula:` prefix (real mzPAF chemical formulas never carry one) and its negative-loss branch no longer relies on a "prepend a 0" trick that never actually parsed; `ChargedFormula.to_mz_paf`'s own output (e.g. `-H2O`) previously could not be round-tripped back through `from_mz_paf` at all
- `set_internal_mods`/`set_nterm_mods`/`set_cterm_mods`/etc. now strip whitespace from a modification string before storing/interning it; a padded value like `"  Oxidation  "` previously serialized to non-canonical ProForma (`PEP[  Oxidation  ]TIDE`) and, since it was interned as-is, prevented peptides using differently-padded-but-equivalent mod strings from sharing the same interned string and downstream parser cache entry
- Internal-fragment mzPAF labels (`_INTERNAL_MASS_DIFFS`) now match tacular>=1.1.0's corrected ion offsets; 5 of the 9 non-default internal ion types (`ax`, `bx`, `az`, `bz`, `cy`) previously carried a stale label whose implied mass no longer matched the actual computed fragment mass
- `GlycanComponent.get_composition` now multiplies by occurrence like `get_mass` does; a glycan monosaccharide count > 1 (e.g. `Glycan:Hex3`, or any real N-glycan) previously produced a composition whose mass disagreed with `mass()` by the count of dropped units
- Cached charge-carrier/delta/isotope-loss accessors (`ChargeCarrierInfo.composition`/`to_fragment_mapping`/`to_explicit_fragment_mapping`, `DeltaInfo.to_fragment_mapping`, `get_losses`) no longer return a shared mutable container from a process-wide `@cache` singleton; mutating a returned dict/Counter could previously corrupt every future caller with the same inputs
- `Fragment.neutral_mass` now undoes the per-charge electron-mass correction baked into `.mass`, so it is charge-invariant again (previously off by `charge * electron_mass`, with the sign flipping between positive and negative charge states)
- mzPAF serialization of negatively charged fragments no longer includes a minus sign (e.g. `y3{IDE}^1` instead of `y3{IDE}^-1`), per mzPAF spec section 4.8 ("the charge state component ... MUST NOT include the minus sign")
- `modify` now enumerates all positional isomers by default (previously the public API forced `unique_peptidoforms=True`, collapsing e.g. the 6 single-phospho placements on S/T/Y down to 2); the `unique_peptidoforms` flag is now exposed on the functional API
- `modify` now treats a bare string modification value as a single modification instead of shredding it into per-character mods (e.g. `{'S': 'Phospho'}` no longer becomes `S[P]`, `S[h]`, …)
- `condense_mods_to_intervals(inplace=False)` no longer mutates the original annotation; `copy()`/`update()` now deep-copy interval objects instead of sharing them
- Non-specific digestion now includes the full-length peptide, and a single-residue sequence now yields itself instead of an empty list (previously `build_non_enzymatic_spans` capped at length−1)
- Semi-enzymatic digestion no longer drops valid in-range peptides when `max_len` is smaller than a missed-cleavage parent span (the `max_len` filter was applied to parent spans before deriving semi sub-peptides)
- Charge carriers must now be a bare charged formula (e.g. `/[Na:z+1]`, `/[C2H6:z+2]`) per ProForma 2.1 §11.5; a `Formula:`/`Glycan:`-prefixed charge carrier (e.g. `/[Formula:C2H6:z+2]`) is now rejected with a clear message instead of parsing and then crashing with `Failed to parse element 'Fo'` on mass calculation. Corrected the `ChargedFormula`/`GlobalChargeCarrier` docstrings that advertised the invalid prefixed form.
- Unterminated modification brackets (e.g. `PEP[Oxidation`) are now rejected instead of being silently completed to `PEP[Oxidation]`
- Empty modifications (e.g. `PEP[]TIDE`, `[]-PEPTIDE`) are now rejected at parse time instead of producing an object that raised only later on mass/composition access
- A dangling charge separator (e.g. `PEPTIDE/` or `PEPTIDE/x`) is now rejected with a clear message instead of being silently ignored
- `mass()` and `mz()` now apply global isotope labels (`<13C>`, `<15N>`); previously the fast mass path ignored them and returned the unlabeled mass while `comp()` applied them
- `comp()` no longer drops atom-removing modifications (e.g. Amidated's `O:-1`); a `Counter` accumulation was silently discarding negative element counts, inflating the composition mass
- The `D`/`T` (deuterium/tritium) shorthands inside a chemical formula (e.g. `[Formula:CD3]`, `[Formula:T2]`) now keep their isotope (H-2 / H-3) instead of collapsing to protium; previously the formula parser mapped `D`/`T` to a bare `H` and dropped the isotope number, so a deuterated formula computed the natural-hydrogen mass (off by ~1.006 Da per D). The `<D>`/`<T>` global-isotope forms were already correct; this fixes only the `Formula:` path. Per ProForma 2.1 §11.3.1, `D`/`T` are the sanctioned shorthands for `2H`/`3H`
- `set_charge` now correctly accepts a `Mod`-wrapped charge carrier (an advertised input type): it serializes the wrapped carrier (e.g. `H:z+1^2`) instead of the raw dataclass repr, so the result matches passing the bare `GlobalChargeCarrier` and no longer produces an uncomputable charge like `PEPTIDE/[Mod(value=GlobalChargeCarrier(...))]`
- `set_charge(0)` now clears the charge to `None` (a charge of 0 is a neutral peptidoform per ProForma 2.1 §11.5) instead of storing a literal `0`, so a 0-charge peptide compares equal to an uncharged one; a `bool` (an `int` subclass) is now rejected instead of serializing as `PEPTIDE/True`
- `GlobalChargeCarrier.to_mz_paf` now renders the adduct sign correctly for a negatively charged (deprotonated) carrier — e.g. `charged_proton(-2)` serializes to `M-2H` instead of the malformed `M+-2H`; the +/- direction is the combination of the charged formula's own sign and the sign of the occurrence count
- `condense_ambiguity_to_xnotation` no longer adds a spurious proton (~1.007 Da) to each condensed region's mass
- `estimate_isotopic_distribution` (averagine) now anchors the monoisotopic peak to the requested mass instead of returning the averagine composition's own mass, which drifted by 10-34 Da; only the envelope shape comes from averagine
- `chem_formula` now handles a single formula string correctly (previously a `str` was treated as a batch of characters and raised `ValueError`)
- `isotopic_distribution` now applies the per-charge electron-mass correction for all formulas; `charge_state` was previously ignored for integer formulas, so every charge state returned identical masses
- `get_regex_match_indices` now uses the match end index for non-zero-length (multi-residue) enzyme patterns, fixing incorrect cleavage sites for motifs longer than one residue
- `SequenceRegion.from_string` now parses ambiguous regions (`(?...)`) correctly instead of raising (previously a residue was skipped for every element)
- `parse_modification` now routes cross-link definitions (e.g. `XLMOD:02001#XL1`, `#BRANCH`) to the cross-linker parser via the label rather than mis-classifying them as ambiguous modifications; modifications containing `|` are no longer misrouted to the cross-linker parser
- `isotopic_distribution` no longer aborts convolution early on a single low-abundance pairing (`break` → `continue`), which could drop significant isotope peaks
- Isoelectric point (`pi`) is no longer clamped to the `[4.05, 12.0]` range, so strongly acidic/basic peptides get correct values; the duplicated pI implementation in the functional API now delegates to the annotation property
- `get_cleavage_sites` now treats an empty enzyme pattern (from an empty/`None` `cleave_on`) as non-specific cleavage, consistent with the explicit `"()"` sentinel
- `TagMass` now preserves the `C:` custom-mass CV prefix through a parse -> serialize round trip (previously it was dropped, indistinguishable from a bare mass)
- Parallel processing now honours the documented auto-detection: with no `method` specified it selects threads on free-threaded (no-GIL) Python and processes otherwise, instead of always using processes
- Standardized the internal isotope convolution abundance threshold to a single value (`1e-14`) across all entry points (previously a mix of `10e-15` and `1e-15`)
- `comp()` now scales a repeated modification's composition by its occurrence count, matching `mass()`; applying the same modification 2-3x at one position previously left `comp()` unchanged, producing a composition off by thousands of Da for common exotic-mod peptides
- The functional `fragment()` API now matches `.fragment()`'s smart charge-state default instead of hardcoding `charges=(1,)`; it previously silently dropped higher-charge fragments and returned the wrong sign of charge for negative-mode precursors (e.g. `/-3` returned `charge_state=1` instead of `[-1, -2]`)
- `find_subsequence_indices`/`coverage`/`modification_coverage` now find overlapping subsequence matches (e.g. `'II'` in `'IIIII'`); a plain `re.finditer` call was skipping past each match and missing overlaps
- `count_residues`/`percent_residues` no longer mutate a caller-supplied `ProFormaAnnotation`; they combined a non-copying `get_annotation_input` with an in-place `condense_static_mods` call
- `convert_ip2_sequence` no longer crashes or produces unparseable output for modifications adjacent to other brackets; leading (N-terminal), trailing (C-terminal), and internal-residue bracket runs are now each handled with the correct dash placement instead of one blanket substitution
- Randomly generated ambiguity intervals (`ProFormaAnnotation.random`) can now reach the sequence's final residue; an off-by-one in the interval-generation range meant no randomly generated interval ever included the last residue
- `generate_partitions` no longer silently overlaps windows when `aa_overlap=0` is requested and the sequence doesn't divide evenly by `num_windows`; the "windows don't fit" fallback now honors the requested step for every window boundary, clamping any window (not just the last) whose start would otherwise run past the sequence end. Previously only the last window was clamped, so an interior window could collapse to an empty span and silently report a property value of `0.0`
- Fragment composition adjustment (`adjust_comp`) now merges ion-type and charge-adduct compositions element-by-element instead of via `Counter.__iadd__`, which silently discarded any element whose resulting count was <= 0; a charge adduct or ion type removing more atoms of an element than the base composition has is now correctly rejected with a `ValueError` instead of silently producing an incomplete composition
- `_validate_coverage_lengths` (used by `annotate_ambiguity`) now correctly rejects mismatched coverage-vector lengths; a chained comparison (`a != b != c`) meant forward/reverse coverage vectors that matched each other in length but disagreed with the sequence length were never caught
- `annotate_ambiguity`'s newly created ambiguity interval (for a mass shift with no pre-existing matching interval) now receives the mass shift as a modification; it previously hardcoded `mods=None`, silently dropping the shift
- `set_charge` and the `charge`/`charge_state`/`charge_adducts` accessors no longer collapse repeated identical charge carriers; keying adducts into a `{carrier: count}` dict with a hardcoded count of 1 meant two identical adducts (e.g. `set_charge(["Na:z+1", "Na:z+1"])`, or a `Mods`/`Mod` carrying an occurrence count > 1) were silently deduplicated to one, so `charge_state`, `mz()`, `mass()`, and serialization were all computed for a singly-charged ion. Repeated carriers are now tallied into their true occurrence count and serialize correctly (`PEPTIDE/[Na:z+1,Na:z+1]`)
- `Fragment.charge_adducts` likewise no longer collapses repeated identical adducts, so a fragment carrying two of the same carrier now reports the correct neutral mass and composition instead of subtracting only one carrier
- `set_charge(Mod(carrier, 0))` (a `Mod`-wrapped carrier with an occurrence count of 0) now clears the charge to `None` (a neutral peptidoform) instead of storing an empty list and serializing the malformed `PEPTIDE/[]` with a dangling slash
- `Mods.get_composition` now merges element compositions negative-count safe, so an atom-removing modification (e.g. `Formula:C2H-2`, Amidated's `O:-1`) no longer has its removed atoms silently dropped; the negative-safe merge is now a single shared helper (`add_composition`/`merge_compositions`) used by every additive composition merge instead of three divergent re-implementations
- ProForma header names (`(>name)`) containing an unbalanced parenthesis (e.g. `(>a(b)PEPTIDE`) parse again; the switch to balanced-parenthesis scanning (added so names like `(>my (special) peptide)` keep their inner parens) had inadvertently made a stray `(` raise `ValueError`. Balanced names still work and a name with no closing `)` at all is still an error
- `set_internal_mods_at_index(validate=True)` no longer re-scans the entire annotation on every single-index set, which made residue-by-residue construction O(n^2); the global ambiguous-label invariant is now only re-validated when the newly-set modifications actually introduce a concrete `#label` (unlabelled modifications cannot violate it)
- `Mods.mods` is cached again (it was briefly a plain `@property`), so the stored modification strings are parsed into `Mod` objects once per instance instead of on every mass/composition/charge access

## [3.1.1]
- Renamed `fragment_masses` to `fast_fragment` and updated related references
- Added mzPAF label serialization to Fragment class
- Updated logo URL and features in README
- Added CITATION.cff for software citation information
- Added Contributor Covenant Code of Conduct
- Added CONTRIBUTING.md with development setup, code style, testing, and PR guidelines
- Added `[project.urls]` to pyproject.toml (Homepage, Documentation, Repository, Issues, Changelog)

## [3.1.0]
- Fast fragment ion calculation
- Fixed slice and modification handling bugs

## [3.0.0]
- Major refactor / overhaul
- Proforma 2.1 compatible
- Proforma annotation methods now return proforma objects such that methods can be chained (factory pattern)
- Most functionality is now accessible through annotation objetcs
- Fasta reader
- Split now splits unambiguous segemnts of the annotation (intervals are not split)
- Extensive tests
- uv backend
- Decoy protein generation methods
- Auto multiproccessing/threading via functional api
- Improved copy perforamnce
- Mod objects are frozen and cached
- Proforma components dataclasses
- Removed custom errors
- Removed score / spectra (will make a seperate apckage termed spextacular)
- Added seperate tacular dependancy to handle element/aa/obo lookup/parsing

## [2.5.1]
- added ambiguity support to coverage funcs

## [2.5.0]
- Added features to annotate peptides depending on fragment ions
- moved convertor functions to peptacular.sequence.convertors
- formatting with black

## [2.4.0]
- added modification_coverage function to sequence_funcs.py
- bug fix for 'convert_ip2_sequence'

## [2.3.0]
- bug fixes for isotopes.py
- added support to isotopes.py for:
  - scaling the intensity of isotopic distribution by an intensity factor
  - custom neutron values
  - optionally return mass of isotopic distributions calculated with neutron offsets
  - merge_isotopic_distributions
- added C13_NEUTRON_MASS = 1.003350 & PEPTIDE_AVERAGINE_NEUTRON_MASS = 1.002856 to constants.py


## [2.2.1]
- removed labile mod check from pt.contains_sequence_ambiguity()

## [2.2.0]
### Added:
- condense_mods function to condense_to_mass_mods.py
- [potentially breaking] updated digestion and span functions to return generator objects
- added sequential_digest, digest_from_config and EnzymeConfig to digest.py
- regex strings which don't have the same start/end site will give a warning such as ([KR])
- fixed regex bug with nterm enzymes
- simplified supported enzyme regexes
- added simple fasta_parser since I kept recreating it in other projects, works with several input types
- some more tests
- added condense_to_mass_mods to mass_calc.py which condenses modifications to a single +/- mass value
- Fixed Docs
- Linting

## [2.0.0]
### Added:
- Full ProForma2.0 support
- proforma.py for handling ProForma strings (full support for ProForma2.0)
- Support for all types of internal fragment ions (ax, ay, bx, bx...)
- isotope.py for generating isotope distributions
- apply_static_mod and apply_variable_mods now support n/c term mods
- gno, resid, and xlmod support
- randomizer.py for generating random proforma sequences
- added mods module to handle loading obo files and finding mods
- added fragmenter to fragment.py

### Changed:
- Terminal modifications notation has been changed to use []- and -[] for N- and C-terminal modifications, respectively
- All internal modifications now use [] notation
- Element masses/isotopes are generated using physics.nist.gov db
- Move static/var mod builders to mod_builder.py
- Moved combinatorics funcs to combinatorics.py
- All public functions are accessible from peptacular base (suggest using import peptacular as pt)
- Most functions now support a ProFormaAnnotation object
- Improved digest and fragment performance
- Improved docs

## [1.3.0]
### Added:
- Permutation / Combination / Product functions in sequence.py
- Immonium Ion support to fragment.py

## [1.2.0] 
### Added:
- Added support for custom aa masses to mass.py and fragment.py

## [1.1.1] 
### Added:
- Added isotopes and loss to fragment.py

## [1.1.0] 
### Added:
- speed_test.py to examples and more examples!
- more term functions! pop_c_term & pop_n_term & _get_c_term_index & _get_n_term_index
- split_sequence function to sequence.py, which splits a sequence into a list of modified single residues
- pop_modifications function to sequence.py, since it's useful!

### Changed
- fragment.fragment now returns a list rather than a generator
- identify_cleavage_sites no longer returns cleavage sites at the beginning or end of the sequence (x)PEPTIDE(x)
- removed the x's appended onto sequence when calculating sites
- fixed bug with non-specific digestion
- made term functions more robust, using _get_c_term_index & _get_n_term_index when possible
- split term.py into term.modification and term.residue (it just got too large)

## [1.0.1] 

### Added:
- term.py - a module for handling terminal modifications
- readthedocs 'sphynx-style' documentation
- examples folder

### Changed:
- split up sequence module into sequence and digest
- split mass module into fragment and mass
- updated term modification notation to use square brackets
- renamed most functions... again
- updated documentation to be compatible with sphynx

## [0.3.0]

### Added:
- score.py - a module for scoring peptide matches

### Changes:
- made Fragment dataclass frozen

### Removed:
- removed indexing code from mass.py


## [0.2.0]

### Added:
- Fragmenter.py - an easier to use peptide fragmenter (returns dataclasses)
- Internal fragment ion support 

## Changes:
- fixed bug with C-Term PTMs

## [0.1.0]

### Added:
- spans.py to handle generating peptide spans from cleavage site info
- masses.py to handle generating peptide masses from sequences

### Removed:
- refseq module - was a dumb idea

## [0.0.6]

### Added:
- fragment ion
- peptide mass and mz functions

### Changes
- converted peptide.py to sequence.py (makes more sense since proteins are also sequences of amino acids)

## [0.0.5]

### Added:
- license
- changelog
- documentation

### Changes
- src-based layout
- pyproject.toml

### Removed
- removed fasta module -> independent FastaFrames package
- calculate_peptide_mass(
- moved streamlit components to root

## [0.0.3]

### Added
- added semi, and non-enzymatic digestion
