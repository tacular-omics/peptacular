"""Aggregated isotope envelopes calculated with the BRAIN recurrence.

The implementation uses Newton-Girard power-series identities to calculate
one peak per nominal neutron offset. It also calculates the exact
probability-weighted center mass of each aggregated peak. Isotope fine
structure is intentionally outside the scope of this module.

References
----------
Dittwald et al. (2014), BRAIN 2.0, doi:10.1007/s13361-013-0796-5.
"""

from collections import Counter
from collections.abc import Mapping
from dataclasses import dataclass
from functools import lru_cache
from math import ceil, floor, isfinite, sqrt
from typing import Final, cast

from tacular import ELEMENT_LOOKUP, FRAGMENT_ION_LOOKUP, ElementInfo, FragmentIonInfo, IonType, IonTypeLiteral

from . import constants
from .diagnostics import PeptacularError, UnsupportedOperationError, lookup_element

CARBON = ELEMENT_LOOKUP["C"]
HYDROGEN = ELEMENT_LOOKUP["H"]
NITROGEN = ELEMENT_LOOKUP["N"]
OXYGEN = ELEMENT_LOOKUP["O"]
SULFUR = ELEMENT_LOOKUP["S"]

AVERAGINE_RATIOS: Final[dict[ElementInfo, float]] = {
    CARBON: 0.044179,
    HYDROGEN: 0.069749,
    NITROGEN: 0.012344,
    OXYGEN: 0.013352,
    SULFUR: 0.0004,
}
DEFAULT_MIN_RELATIVE_ABUNDANCE: Final[float] = 0.001
MAX_ADAPTIVE_ISOTOPES: Final[int] = 4096
# Minimum root radius guaranteed for elements solved by the Newton-Girard power series.
# By Rouche's theorem, sum_{k>=1} p_k * r^k < p_0 guarantees every root of P(z) lies outside |z| <= r,
# so the power-series coefficients decay at least as r^-n. Elements failing this bound (e.g. Se, Fe,
# B, Zn, Pt, Gd) have roots inside or near the unit circle and are convolved directly without subtraction.
_BRAIN_STABLE_RADIUS: Final[float] = 2.0


@dataclass(frozen=True, slots=True)
class IsotopicData:
    """One aggregated nominal isotope peak.

    ``mass`` is the exact probability-weighted center mass,
    ``neutron_count`` is the nominal offset from the all-light composition,
    and ``abundance`` is relative to the most abundant returned peak.
    """

    mass: float
    neutron_count: int
    abundance: float


type ElementPattern = tuple[tuple[int, float, float], ...]
type CompositionSignature = tuple[tuple[str, int], ...]


def estimate_averagine_comp(neutral_mass: float, *, ion_type: str | IonType | IonTypeLiteral = "p") -> Mapping[ElementInfo, float]:
    """Estimate an elemental composition from molecular mass.

    The fragment ion composition is treated as a fixed component. Its mass is
    removed before the averagine ratios are applied, which avoids counting the
    terminal composition twice.
    """

    mass = float(neutral_mass)
    if not isfinite(mass) or mass < 0.0:
        raise PeptacularError(f"neutral_mass must be finite and non-negative, got {neutral_mass!r}")

    try:
        ion_info: FragmentIonInfo = FRAGMENT_ION_LOOKUP[ion_type]
    except KeyError:
        raise UnsupportedOperationError(f"Unknown ion type {ion_type!r}") from None
    fixed_mass = sum(element.get_mass(monoisotopic=True) * count for element, count in ion_info.composition.items())
    scalable_mass = max(0.0, mass - fixed_mass)
    composition: dict[ElementInfo, float] = {element: ratio * scalable_mass for element, ratio in AVERAGINE_RATIOS.items()}

    for element, count in ion_info.composition.items():
        composition[element] = composition.get(element, 0.0) + count

    return composition


_AVERAGINE_COUNT_WINDOW: Final[int] = 2
_AVERAGINE_MASS_TOLERANCE: Final[float] = 1.0
_AVERAGINE_ENVELOPE_PEAKS: Final[int] = 6
_AVERAGINE_CACHE_SIZE: Final[int] = 1024


def _envelope_ratios(composition: Mapping[ElementInfo, float]) -> list[float]:
    """Return the abundances of peaks k=1..5 relative to the monoisotopic peak."""

    distribution = brain_isotopic_distribution(
        cast(Mapping[str | ElementInfo, int | float], composition),
        max_isotopes=_AVERAGINE_ENVELOPE_PEAKS,
        min_abundance_threshold=0.0,
    )
    light = distribution[0].abundance
    ratios = [peak.abundance / light for peak in distribution[1:]]
    # A small composition has fewer peaks than the window. A peak it cannot produce has zero
    # abundance, which is a number the error below can use, where a missing entry is not: it
    # made the comparison raise for every mass whose candidates are that small.
    return ratios + [0.0] * (_AVERAGINE_ENVELOPE_PEAKS - 1 - len(ratios))


def _envelope_error(composition: Mapping[ElementInfo, int], reference: list[float]) -> float:
    """Sum of relative abundance errors of peaks k=1..5 against the fractional envelope."""

    if not any(composition.values()):
        return float("inf")
    total = 0.0
    for ratio, expected in zip(_envelope_ratios(composition), reference, strict=True):
        if expected == 0.0:
            # The envelope has no peak here. A candidate that has one does not match it.
            if ratio != 0.0:
                return float("inf")
            continue
        total += abs(ratio - expected) / expected
    return total


@lru_cache(maxsize=_AVERAGINE_CACHE_SIZE)
def _averagine_counts(target: float) -> tuple[tuple[ElementInfo, int], ...]:
    """Search the integer averagine composition for ``target`` and return it as immutable (element, count) pairs."""

    fractional = estimate_averagine_comp(target)
    elements = list(fractional)
    ideals = [fractional[element] for element in elements]
    masses = [element.get_mass(monoisotopic=True) for element in elements]
    # Each count is allowed to sit within the window of its own fractional estimate.
    windows = [range(max(0, ceil(ideal - _AVERAGINE_COUNT_WINDOW)), floor(ideal + _AVERAGINE_COUNT_WINDOW) + 1) for ideal in ideals]

    candidates: list[tuple[float, tuple[int, ...]]] = []

    def search(index: int, counts: list[int], mass: float) -> None:
        if index == len(elements):
            candidates.append((abs(mass - target), tuple(counts)))
            return
        for count in windows[index]:
            counts.append(count)
            search(index + 1, counts, mass + masses[index] * count)
            counts.pop()

    search(0, [], 0.0)
    feasible = [candidate for candidate in candidates if candidate[0] < _AVERAGINE_MASS_TOLERANCE]

    if not feasible:
        best_counts = min(candidates, key=lambda candidate: candidate[0])[1]
    elif len(feasible) == 1:
        best_counts = feasible[0][1]
    else:
        reference = _envelope_ratios(fractional)
        best_counts = min(
            feasible,
            key=lambda candidate: (_envelope_error(dict(zip(elements, candidate[1], strict=True)), reference), candidate[0]),
        )[1]

    return tuple((element, count) for element, count in zip(elements, best_counts, strict=True) if count != 0)


def averagine_comp(neutral_mass: float) -> Counter[ElementInfo]:
    """Return the integer averagine composition that best reproduces the averagine isotope envelope.

    Each element count is searched within two of its fractional estimate from
    ``estimate_averagine_comp`` and never goes negative. Candidates whose monoisotopic
    mass is within one dalton of ``neutral_mass`` are kept, and the one whose peaks k=1..5
    best match the fractional averagine envelope is returned. If no candidate is within
    one dalton, the candidate with the smallest mass error is returned.

    The search result is cached per mass (``functools.lru_cache``, at most 1024 masses),
    so repeated calls with the same mass do not search again. The cache holds an immutable
    tuple, and every call returns a new ``Counter`` that the caller may modify freely.

    >>> import peptacular as pt
    >>> comp = pt.averagine_comp(1000.0)
    >>> abs(sum(element.get_mass(monoisotopic=True) * count for element, count in comp.items()) - 1000.0) < 1.0
    True
    """

    return Counter(dict(_averagine_counts(float(neutral_mass))))


@lru_cache(maxsize=256)
def _element_pattern(element: str) -> ElementPattern:
    """Return normalized nominal offsets, probabilities, and exact masses."""

    element_info = ELEMENT_LOOKUP[element]
    if element_info.mass_number is not None:
        return ((0, 1.0, element_info.get_mass(monoisotopic=True)),)

    offsets = ELEMENT_LOOKUP.get_neutron_offsets_and_abundances(element_info)
    masses = ELEMENT_LOOKUP.get_masses_and_abundances(element_info)
    entries = [
        (int(offset), float(abundance), float(mass))
        for (offset, abundance), (mass, mass_abundance) in zip(offsets, masses, strict=True)
        if abundance > 0.0 and mass_abundance > 0.0
    ]
    if not entries:
        raise PeptacularError(f"no positive natural isotope abundances are available for {element!r}")

    entries.sort(key=lambda item: item[0])
    total = sum(abundance for _, abundance, _ in entries)
    minimum_offset = entries[0][0]
    return tuple((offset - minimum_offset, abundance / total, mass) for offset, abundance, mass in entries)


@lru_cache(maxsize=256)
def _is_brain_stable(element: str) -> bool:
    """Return True when Newton-Girard power-series expansion of ``element`` is numerically stable."""

    pattern = _element_pattern(element)
    if len(pattern) <= 1:
        return True
    base_probability = pattern[0][1]
    if pattern[0][0] != 0 or base_probability <= 0.0:
        return False
    return sum(probability * (_BRAIN_STABLE_RADIUS**offset) for offset, probability, _ in pattern if offset > 0) < base_probability


def _convolve_pair(
    p1: list[float],
    m1: list[float],
    p2: list[float],
    m2: list[float],
    limit: int,
) -> tuple[list[float], list[float]]:
    """Convolve two non-negative (probability, mass-moment) polynomial pairs up to ``limit``."""

    out_len = min(limit, len(p1) + len(p2) - 1)
    p_out = [0.0] * out_len
    m_out = [0.0] * out_len
    len2 = len(p2)
    for i, pi in enumerate(p1):
        if pi == 0.0:
            continue
        mi = m1[i]
        j_end = min(len2, out_len - i)
        for j in range(j_end):
            pj = p2[j]
            if pj == 0.0:
                continue
            idx = i + j
            p_out[idx] += pi * pj
            m_out[idx] += mi * pj + pi * m2[j]

    scale = max(p_out) if p_out else 0.0
    if scale > 0.0 and scale != 1.0:
        inv = 1.0 / scale
        p_out = [value * inv for value in p_out]
        m_out = [value * inv for value in m_out]
    return p_out, m_out


def _element_power_poly(element: str, count: int, limit: int) -> tuple[list[float], list[float]]:
    """Raise one element's (probability, mass-moment) polynomial to ``count`` via binary exponentiation."""

    pattern = _element_pattern(element)
    max_offset = max(offset for offset, _, _ in pattern)
    base_len = min(limit, max_offset + 1)
    base_p = [0.0] * base_len
    base_m = [0.0] * base_len
    for offset, probability, mass in pattern:
        if offset < base_len:
            base_p[offset] += probability
            base_m[offset] += probability * mass

    scale = max(base_p) if base_p else 0.0
    if scale > 0.0 and scale != 1.0:
        inv = 1.0 / scale
        base_p = [value * inv for value in base_p]
        base_m = [value * inv for value in base_m]

    result_p = [1.0]
    result_m = [0.0]
    cur_p, cur_m = base_p, base_m
    exp = count
    while exp > 0:
        if exp & 1:
            result_p, result_m = _convolve_pair(result_p, result_m, cur_p, cur_m, limit)
        exp >>= 1
        if exp:
            cur_p, cur_m = _convolve_pair(cur_p, cur_m, cur_p, cur_m, limit)
    return result_p, result_m


def _canonical_composition(
    chemical_formula: Mapping[str | ElementInfo, int | float],
) -> tuple[CompositionSignature, float]:
    """Canonicalize integer counts and retain the mass effect of rounding."""

    counts: Counter[str] = Counter()
    mass_correction = 0.0
    for raw_element, raw_count in chemical_formula.items():
        element = str(raw_element)
        if isinstance(raw_count, bool) or not isinstance(raw_count, (int, float)):
            raise PeptacularError(f"element counts must be numeric and non-negative, got {raw_count!r} for {element}")
        count = float(raw_count)
        if not isfinite(count) or count < 0.0:
            raise PeptacularError(f"element counts must be finite and non-negative, got {raw_count!r} for {element}")
        integer_count = int(floor(count + 0.5))
        if integer_count:
            counts[element] += integer_count
        mass_correction += (count - integer_count) * lookup_element(element).get_mass(monoisotopic=True)
    return tuple(sorted(counts.items())), mass_correction


@lru_cache(maxsize=512)
def _element_recurrence_coefficients(element: str, length: int) -> tuple[tuple[float, ...], tuple[float, ...]]:
    """Compile one element polynomial for abundance and center-mass recurrences."""

    pattern = _element_pattern(element)
    base_probability = pattern[0][1]
    if pattern[0][0] != 0 or base_probability <= 0.0:
        raise PeptacularError(f"the lightest isotope of {element!r} must have positive abundance")

    abundance_ratio = [0.0] * length
    mass_ratio = [0.0] * length
    abundance_ratio[0] = 1.0
    for offset, probability, mass in pattern:
        if offset < length:
            ratio = probability / base_probability
            if offset > 0:
                abundance_ratio[offset] += ratio
            mass_ratio[offset] += ratio * mass

    log_coefficients = [0.0] * length
    for n in range(1, length):
        correction = sum(k * log_coefficients[k] * abundance_ratio[n - k] for k in range(1, n))
        log_coefficients[n] = abundance_ratio[n] - correction / n

    mass_quotient = [0.0] * length
    for n in range(length):
        mass_quotient[n] = mass_ratio[n] - sum(abundance_ratio[k] * mass_quotient[n - k] for k in range(1, n + 1))

    return tuple(log_coefficients), tuple(mass_quotient)


def _brain_recurrence(composition: CompositionSignature, length: int) -> tuple[tuple[float, ...], tuple[float, ...]]:
    """Calculate relative probabilities and exact center masses via the BRAIN Newton-Girard recurrence."""

    aggregate_log = [0.0] * length
    aggregate_mass = [0.0] * length
    for element, count in composition:
        log_coefficients, mass_quotient = _element_recurrence_coefficients(element, length)
        for index in range(length):
            aggregate_log[index] += count * log_coefficients[index]
            aggregate_mass[index] += count * mass_quotient[index]

    distribution = [0.0] * length
    distribution[0] = 1.0
    for n in range(1, length):
        scale = max(abs(value) for value in distribution[:n])
        if scale > 1e100 or 0.0 < scale < 1e-100:
            for index in range(n):
                distribution[index] /= scale
        value = sum(k * aggregate_log[k] * distribution[n - k] for k in range(1, n + 1)) / n
        if not isfinite(value):
            raise ArithmeticError("BRAIN isotope recurrence did not produce a finite distribution")
        distribution[n] = max(0.0, value)

    center_masses: list[float] = []
    for n, probability in enumerate(distribution):
        if probability == 0.0:
            center_masses.append(0.0)
            continue
        weighted_mass = sum(aggregate_mass[k] * distribution[n - k] for k in range(n + 1))
        center_masses.append(weighted_mass / probability)

    return tuple(distribution), tuple(center_masses)


@lru_cache(maxsize=4096)
def _brain_coefficients(composition: CompositionSignature, length: int) -> tuple[tuple[float, ...], tuple[float, ...]]:
    """Calculate relative probabilities and exact center masses."""

    stable = tuple((element, count) for element, count in composition if _is_brain_stable(element))
    unstable = tuple((element, count) for element, count in composition if not _is_brain_stable(element))
    if not unstable:
        return _brain_recurrence(composition, length)

    if stable:
        stable_max = sum(count * max(offset for offset, _, _ in _element_pattern(element)) for element, count in stable)
        stable_dist, stable_centers = _brain_recurrence(stable, min(length, stable_max + 1))
        scale = max(stable_dist) if stable_dist else 0.0
        inv = 1.0 / scale if scale > 0.0 and scale != 1.0 else 1.0
        probabilities = [prob * inv for prob in stable_dist]
        moments = [prob * center for prob, center in zip(probabilities, stable_centers, strict=True)]
    else:
        probabilities = [1.0]
        moments = [0.0]

    for element, count in unstable:
        elem_p, elem_m = _element_power_poly(element, count, length)
        probabilities, moments = _convolve_pair(probabilities, moments, elem_p, elem_m, length)

    if len(probabilities) < length:
        pad = length - len(probabilities)
        probabilities.extend([0.0] * pad)
        moments.extend([0.0] * pad)

    center_masses = tuple(moment / prob if prob > 0.0 else 0.0 for prob, moment in zip(probabilities, moments, strict=True))
    return tuple(probabilities), center_masses


def _distribution_moments(composition: CompositionSignature) -> tuple[float, float, int, int]:
    mean = 0.0
    variance = 0.0
    maximum_offset = 0
    theoretical_maximum = 0
    for element, count in composition:
        pattern = _element_pattern(element)
        element_mean = sum(offset * probability for offset, probability, _ in pattern)
        element_second = sum(offset * offset * probability for offset, probability, _ in pattern)
        mean += count * element_mean
        variance += count * max(0.0, element_second - element_mean * element_mean)
        element_maximum = max(offset for offset, _, _ in pattern)
        maximum_offset = max(maximum_offset, element_maximum)
        theoretical_maximum += count * element_maximum
    return mean, variance, maximum_offset, theoretical_maximum


def _adaptive_length(
    composition: CompositionSignature,
    min_abundance_threshold: float,
    max_isotopes: int | None,
) -> int:
    if max_isotopes is not None:
        if isinstance(max_isotopes, bool) or not isinstance(max_isotopes, int) or max_isotopes < 1:
            raise PeptacularError(f"max_isotopes must be positive or None, got {max_isotopes!r}")
        theoretical_maximum = _distribution_moments(composition)[3]
        return min(max_isotopes, theoretical_maximum + 1)

    mean, variance, maximum_offset, theoretical_maximum = _distribution_moments(composition)
    if min_abundance_threshold == 0.0:
        length = theoretical_maximum + 1
        if length > MAX_ADAPTIVE_ISOTOPES:
            raise PeptacularError("max_isotopes is required when requesting a zero abundance threshold for a large composition")
        return max(1, length)

    length = max(8, ceil(mean + 8.0 * sqrt(variance) + 2 * maximum_offset + 4))
    length = max(1, min(length, theoretical_maximum + 1))
    trailing_window = max(2, maximum_offset + 1)
    while True:
        probabilities, _ = _brain_coefficients(composition, length)
        maximum = max(probabilities)
        relative = [probability / maximum for probability in probabilities]
        window = relative[-min(trailing_window, length) :]
        apex = max(enumerate(relative), key=lambda item: item[1])[0]
        if apex < length - 1 and all(value < min_abundance_threshold for value in window):
            return length
        if length >= theoretical_maximum + 1:
            return length
        if length >= MAX_ADAPTIVE_ISOTOPES:
            raise ArithmeticError(f"adaptive isotope envelope exceeded the {MAX_ADAPTIVE_ISOTOPES}-peak safety limit")
        length = min(MAX_ADAPTIVE_ISOTOPES, theoretical_maximum + 1, length * 2)


def brain_isotopic_distribution(
    formula: Mapping[str | ElementInfo, int | float],
    *,
    max_isotopes: int | None = None,
    min_abundance_threshold: float = DEFAULT_MIN_RELATIVE_ABUNDANCE,
    charge: int | None = None,
) -> list[IsotopicData]:
    """Calculate an aggregated nominal isotope distribution with BRAIN.

    The returned envelope begins at the all-light composition and continues
    through the last peak at or above ``min_abundance_threshold`` relative to
    the apex. Leading peaks are retained even when they are below the threshold.
    ``max_isotopes`` limits the nominal offset window when supplied.
    """

    threshold = float(min_abundance_threshold)
    if isinstance(min_abundance_threshold, bool) or not isfinite(threshold) or not 0.0 <= threshold <= 1.0:
        raise PeptacularError(f"min_abundance_threshold must be in [0, 1], got {min_abundance_threshold!r}")
    if charge is not None and (isinstance(charge, bool) or not isinstance(charge, int)):
        raise PeptacularError(f"charge must be an integer or None, got {charge!r}")

    composition, mass_correction = _canonical_composition(formula)
    length = _adaptive_length(composition, threshold, max_isotopes)
    probabilities, center_masses = _brain_coefficients(composition, length)
    maximum = max(probabilities)
    relative = [probability / maximum for probability in probabilities]

    if threshold == 0.0:
        end = length
    else:
        significant = [index for index, abundance in enumerate(relative) if abundance >= threshold]
        end = significant[-1] + 1 if significant else relative.index(max(relative)) + 1

    particle_mass_offset = 0.0 if charge in (None, 0) else -charge * constants.ELECTRON_MASS
    return [
        IsotopicData(
            mass=center_masses[index] + mass_correction + particle_mass_offset,
            neutron_count=index,
            abundance=relative[index],
        )
        for index in range(end)
        if probabilities[index] > 0.0
    ]


def estimate_isotopic_distribution(
    neutral_mass: float, *, max_isotopes: int | None = None, min_abundance_threshold: float = DEFAULT_MIN_RELATIVE_ABUNDANCE
) -> list[IsotopicData]:
    """Estimate an aggregated peptide isotope envelope with averagine."""

    mass = float(neutral_mass)
    if not isfinite(mass) or mass < 0.0:
        raise PeptacularError(f"neutral_mass must be finite and non-negative, got {neutral_mass!r}")
    composition = averagine_comp(mass)
    distribution = brain_isotopic_distribution(
        cast(Mapping[str | ElementInfo, int | float], composition),
        max_isotopes=max_isotopes,
        min_abundance_threshold=min_abundance_threshold,
    )
    if not distribution:
        return []
    shift = mass - distribution[0].mass
    return [IsotopicData(mass=peak.mass + shift, neutron_count=peak.neutron_count, abundance=peak.abundance) for peak in distribution]


def merge_isotopic_distributions(*distributions: list[IsotopicData], merge_precision: int | None = None) -> list[IsotopicData]:
    """Merge isotope distributions by summing abundances at each mass."""

    merged: dict[float, tuple[float, int]] = {}
    for distribution in distributions:
        for isotope in distribution:
            mass = round(isotope.mass, merge_precision) if merge_precision is not None else isotope.mass
            if mass in merged:
                merged[mass] = (merged[mass][0] + isotope.abundance, merged[mass][1])
            else:
                merged[mass] = (isotope.abundance, isotope.neutron_count)
    return [IsotopicData(mass=mass, neutron_count=neutron_count, abundance=abundance) for mass, (abundance, neutron_count) in sorted(merged.items())]


__all__ = [
    "AVERAGINE_RATIOS",
    "IsotopicData",
    "averagine_comp",
    "brain_isotopic_distribution",
    "estimate_averagine_comp",
    "estimate_isotopic_distribution",
    "merge_isotopic_distributions",
]
