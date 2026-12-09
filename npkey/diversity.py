"""Diversity estimates over presence and absence across isolates.

Kept apart from the collection report because the same estimators apply to any grouping of
loci into families: the reference families countable today, and this collection's own
families once a within-collection clustering exists.

The sampling unit is an isolate and the datum is whether a family appears in it at all, so
every estimator here is an *incidence* estimator. That is why Chao2 is used and Chao1 is
not: Chao1 is for counts of individuals and would be the wrong estimator on this data.
"""

from collections import Counter, defaultdict
import random

PERMUTATIONS = 100


def summarise(groups, units, *, widespread_min, permutations=PERMUTATIONS):
    """How many families, how concentrated they are, and whether the collection saturates."""
    occupancy = Counter(len(found) for found in groups.values())
    return {
        "observed": len(groups),
        "singleton": occupancy[1],
        "widespread": sum(count for size, count in occupancy.items() if size >= widespread_min),
        "widespread_min_isolates": widespread_min,
        "isolates_per_family": dict(sorted(occupancy.items())),
        "accumulation_curve": accumulation_curve(groups, units, permutations),
        "chao2_estimated_total": chao2(occupancy, len(units)),
    }


def accumulation_curve(groups, units, permutations=PERMUTATIONS):
    """Mean distinct families seen after each additional isolate, over shuffled orders.

    Averaged over permutations because a single ordering is an artefact of which genome
    happened to be sequenced first. A curve that flattens means further isolation is
    turning up what is already here; one still climbing means it is not.
    """
    if not units:
        return []
    per_unit = defaultdict(set)
    for group, found in groups.items():
        for unit in found:
            per_unit[unit].add(group)
    # A fixed seed, so the same collection always reports the same curve.
    generator = random.Random(0)
    totals = [0] * len(units)
    order = list(units)
    for _ in range(permutations):
        generator.shuffle(order)
        seen = set()
        for index, unit in enumerate(order):
            seen |= per_unit[unit]
            totals[index] += len(seen)
    return [{"isolates": index + 1, "mean_families": round(total / permutations, 3)}
            for index, total in enumerate(totals)]


def chao2(occupancy, units):
    """The incidence-based lower-bound estimate of families the collection has not yet seen.

    A lower bound, never a prediction: it rests on how many families appear in exactly one
    and exactly two isolates, so with few isolates it is unstable and with none appearing
    twice it falls back to the bias-corrected form.
    """
    observed = sum(occupancy.values())
    once, twice = occupancy[1], occupancy[2]
    if units < 2 or not once:
        return observed
    correction = (units - 1) / units
    extra = once * once / (2 * twice) if twice else once * (once - 1) / 2
    return round(observed + correction * extra, 3)
