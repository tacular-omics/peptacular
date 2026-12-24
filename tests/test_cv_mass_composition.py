"""A numeric mass shift with a CV prefix never loses its atoms in silence.

``TagMass.get_composition`` looks the mass up in the prefixed vocabulary. When nothing matches,
or the match has no elemental composition, it raises, so ``comp()`` and
``isotopic_distribution()`` raise as they do for the same shift without a prefix.
"""

import pytest

import peptacular as pt
from peptacular.constants import CV
from peptacular.proforma_components.comps import TagMass

SHIFT = 379.771
NO_COMPOSITION = "Cannot calculate composition with delta mass changes"

# One string per place a modification can be written, each with the shift as ``{tag}``.
SITES = [
    "AM[{tag}]K",
    "[{tag}]-AMK",
    "AMK-[{tag}]",
    "[{tag}]?AMK",
    "{{{tag}}}AMK",
    "A(MK)[{tag}]",
    "<[{tag}]@K>AMK",
    "<[{tag}]@C-term:K>AMK",
    "AM[{tag}#g1]K[#g1]",
]


@pytest.mark.parametrize("cv", [CV.UNIMOD, CV.PSI_MOD, CV.RESID, CV.XL_MOD, CV.GNOME])
def test_tag_with_no_match_raises(cv: CV) -> None:
    with pytest.raises(pt.CompositionError, match="No modification found for mass"):
        TagMass(mass_str=str(SHIFT), cv=cv).get_composition()


def test_tag_whose_match_has_no_composition_raises() -> None:
    """XLMOD:01018 is the only XL-MOD entry at this mass, and XL-MOD gives it no formula."""
    with pytest.raises(pt.CompositionError, match="has no elemental composition"):
        TagMass(mass_str="197.032422395", cv=CV.XL_MOD).get_composition()


@pytest.mark.parametrize("prefix", ["U:", "M:", "R:", "X:", "G:", "Obs:", ""])
@pytest.mark.parametrize("site", SITES)
def test_composition_raises_and_mass_keeps_the_shift(site: str, prefix: str) -> None:
    seq = site.format(tag=f"{prefix}+{SHIFT}")
    with pytest.raises(pt.CompositionError, match=NO_COMPOSITION):
        pt.comp(seq)
    with pytest.raises(pt.CompositionError, match=NO_COMPOSITION):
        pt.isotopic_distribution(seq)
    assert pt.mass(seq) == pytest.approx(pt.mass("AMK") + SHIFT)
    assert pt.mz(seq, charge=2) == pytest.approx(pt.mz("AMK", charge=2) + SHIFT / 2)


def test_isotope_label_keeps_the_shift_in_the_mass() -> None:
    """An isotope label sends ``mass()`` through the composition, which dropped the shift."""
    assert pt.mass(f"<13C>AM[U:+{SHIFT}]K") == pytest.approx(pt.mass("<13C>AMK") + SHIFT)


def test_single_match_still_gives_its_composition() -> None:
    assert pt.comp("AM[U:+79.9663]K") == pt.comp("AM[Phospho]K")
