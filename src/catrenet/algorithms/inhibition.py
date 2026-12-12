"""Computations that take inhibition into account."""

from __future__ import annotations

import random as _random
from typing import List, Optional, Set, Tuple, Union

from .._javarandom import PythonRandom, shuffled
from ..model import Reaction, ReactionSystem
from ._util import all_mentioned_products, result_system
from .raf import max_raf


def mu_caf(system: ReactionSystem, seed: Union[int, _random.Random, None] = None) -> ReactionSystem:
    """Computes one maximal uninhibited CAF (MU CAF).

    Starting from the food set, reactions are added one at a time. A reaction can be added, if it can run on the
    molecules present, is not inhibited by any molecule that is present or that it provides itself, and does not
    provide an inhibitor of a reaction that has been added already. The reactions are tried in a random order,
    and different orders can give different results.

    :param system: the system
    :param seed: a seed for the random order, or a ``random.Random``. By default, each call uses another order
    :return: the MU CAF, named "MU CAF", with its reactions in the order in which they were added
    """
    rng = seed if isinstance(seed, _random.Random) else _random.Random(seed)
    input_reactions = shuffled(system.reactions, PythonRandom(rng))
    molecules: Set[str] = set(system.food)
    chosen: List[Reaction] = []
    chosen_names: Set[str] = set()
    inhibitors_of_chosen: Set[str] = set()

    while True:
        found = None
        for reaction in input_reactions:
            if reaction.name not in chosen_names and reaction.can_run(molecules):
                outputs = reaction.outputs
                if (reaction.inhibitors.isdisjoint(molecules) and reaction.inhibitors.isdisjoint(outputs)
                        and outputs.isdisjoint(inhibitors_of_chosen)):
                    found = reaction
                    break
        if found is None:
            break
        chosen.append(found)
        chosen_names.add(found.name)
        molecules = all_mentioned_products(molecules, [found])
        inhibitors_of_chosen.update(found.inhibitors)
    return result_system("MU CAF", chosen, system.food)


def mu_caf_multiple(system: ReactionSystem, runs: int = 10,
                    seed: Union[int, _random.Random, None] = None) -> List[Tuple[ReactionSystem, int]]:
    """Runs :func:`mu_caf` several times, using different orders of the reactions.

    :return: the different results, each with the number of runs that gave it, in the order in which they were
        first seen
    """
    rng = seed if isinstance(seed, _random.Random) else _random.Random(seed)
    results: dict = {}
    for _ in range(runs):
        output = mu_caf(system, rng)
        key = frozenset(output.reaction_names)
        if key in results:
            results[key][1] += 1
        else:
            results[key] = [output, 1]
    return [(output, count) for output, count in results.values()]


def u_raf(system: ReactionSystem) -> ReactionSystem:
    """Computes an uninhibited RAF (uRAF) (Section 6 of [HS16]): a RAF none of whose reactions is inhibited by
    a food item or by a product of the RAF.

    The maximal RAF is computed, all its reactions that are inhibited by a food item or by a product of the
    maximal RAF are removed, and the maximal RAF of what is left is computed. This gives one uRAF and can miss
    others, see :func:`max_u_rafs`.

    :return: the uRAF, named "U RAF". Empty, if none is found
    """
    first = max_raf(system)
    if not first:
        return ReactionSystem(name="U RAF")
    food_and_products = all_mentioned_products(first.food, first.reactions)
    second = ReactionSystem([reaction for reaction in first.reactions
                             if reaction.inhibitors.isdisjoint(food_and_products)], first.food, "R2")
    result = max_raf(second)
    result.name = "U RAF"
    return result


def inhibiting_elements(system: ReactionSystem) -> List[str]:
    """The molecules that inhibit at least one reaction that is not inhibited by a food item, sorted. Their number
    k determines the running time of :func:`max_u_rafs`, which looks at 2\\ :sup:`k` subsets.
    """
    food = set(system.food)
    result: Set[str] = set()
    for reaction in system.reactions:
        if reaction.inhibitors.isdisjoint(food):
            result.update(reaction.inhibitors)
    return sorted(result)


def max_u_rafs(system: ReactionSystem, max_inhibiting_elements: Optional[int] = None) -> List[ReactionSystem]:
    """Computes all maximal uninhibited RAFs (uRAFs).

    A uRAF is a RAF in which no reaction is inhibited by a food item or by the product of any reaction of the RAF.
    By Steel (2026, Proposition 2 and Corollary 3.1), a set is a uRAF exactly when it is a RAF of Q|J for some
    subset J of the inhibiting elements, where Q|J keeps only the reactions whose inhibitors lie within J and
    whose products avoid J. So the maximal RAF is computed for each of the 2\\ :sup:`k` subsets of the k
    inhibiting elements, and the maximal ones among them are kept. This is feasible when k is small, see
    :func:`inhibiting_elements`.

    Reactions that are inhibited by a food item are left out: food is always present, so such a reaction can
    never be in a uRAF.

    :param system: the system
    :param max_inhibiting_elements: if given, a ``ValueError`` is raised, if there are more inhibiting elements
        than this. In any case, there must not be more than 62
    :return: the maximal uRAFs, each named "Max U RAF". Empty, if there is no uRAF
    """
    food = set(system.food)
    reactions = [reaction for reaction in system.reactions if reaction.inhibitors.isdisjoint(food)]
    inhibitors = sorted({molecule for reaction in reactions for molecule in reaction.inhibitors})
    k = len(inhibitors)
    if k > 62 or (max_inhibiting_elements is not None and k > max_inhibiting_elements):
        raise ValueError("Too many inhibiting elements (%d), cannot enumerate their subsets" % k)

    candidates: List[ReactionSystem] = []
    for mask in range(1 << k):
        subset = {inhibitors[b] for b in range(k) if mask & (1 << b)}
        # the reactions whose inhibitors are all in the subset, and none of whose products is in it
        restricted = [reaction for reaction in reactions
                      if reaction.inhibitors <= subset and reaction.outputs.isdisjoint(subset)]
        if restricted:
            raf = max_raf(ReactionSystem(restricted, system.food))
            if raf:
                raf.name = "Max U RAF"
                candidates.append(raf)

    # keep the maximal ones: remove duplicates and any uRAF that is contained in another
    unique: dict = {}
    for candidate in candidates:
        unique.setdefault(frozenset(candidate.reaction_names), candidate)
    return [candidate for names, candidate in unique.items()
            if not any(len(other) > len(names) and other >= names for other in unique)]
