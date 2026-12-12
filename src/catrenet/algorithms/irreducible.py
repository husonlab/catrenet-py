"""Irreducible RAFs."""

from __future__ import annotations

from typing import Iterable, List, Union

from .._javarandom import JavaRandom, shuffled
from ..model import ReactionSystem
from ._util import result_system
from .raf import max_raf


def min_irafs(system: ReactionSystem, runs: int = 100) -> List[ReactionSystem]:
    """Searches for smallest irreducible RAFs in a heuristic fashion [HXS24b].

    An irreducible RAF (iRAF) is a RAF that contains no smaller RAF. Starting from the maximal RAF, reactions are
    removed one at a time, in a random order, each time replacing the set by its maximal RAF, as long as a RAF
    remains. This is repeated for a number of random orders, and the smallest RAFs that are seen are reported.
    These are not guaranteed to be the smallest irreducible RAFs.

    The random orders are those that the CatReNet program uses, so both give the same results.

    :param system: the system
    :param runs: the number of random orders to try
    :return: the smallest RAFs found, each named "iRAF". If there is no RAF, a single empty system
    """
    raf = max_raf(system)
    reactions = list(raf.reactions)
    best: List[ReactionSystem] = []
    best_size = len(raf)

    for run in range(runs):
        ordering = shuffled(reactions, JavaRandom(123 * run))
        work = raf.copy("iRAF")
        for reaction in ordering:
            if reaction.name not in work:
                # has been removed already. The CatReNet program recomputes the maximal RAF here, which gives the
                # same reactions, sorted. This is done so that the reactions are listed in the same order
                work = ReactionSystem(sorted(work.reactions), work.food, "iRAF")
                continue
            work.remove(reaction)
            reduced = max_raf(work)
            reduced.name = "iRAF"
            if reduced:
                work = reduced
                if len(reduced) < best_size:
                    best.clear()
                    best_size = len(reduced)
                if len(reduced) == best_size and all(set(reduced.reactions) != set(other.reactions) for other in best):
                    best.append(reduced)
                if best_size == 1:
                    break
            else:
                work.add(reaction)  # put back
    if not best:
        best.append(raf.copy("iRAF"))
    return best


def min_iraf(system: ReactionSystem, runs: int = 100) -> ReactionSystem:
    """Searches for a smallest irreducible RAF in a heuristic fashion: the first of the RAFs that
    :func:`min_irafs` finds.
    """
    return min_irafs(system, runs)[0]


def _and_item_to_all(conjunctions: List[str], target: str) -> str:
    if not conjunctions:  # no catalyst needed
        return target
    return ",".join(one if one == target else one + "&" + target for one in conjunctions)


def min_raf_generating_element(system: ReactionSystem, targets: Union[str, Iterable[str]],
                               runs: int = 100) -> ReactionSystem:
    """Identifies a subset of the maximal RAF that is a RAF, that generates the given target molecules, and that
    is minimal among all such sets, in a heuristic fashion.

    The targets are added as catalysts to all reactions of the maximal RAF, so that every RAF must produce them,
    and then :func:`min_iraf` is applied.

    :param system: the system
    :param targets: the target molecule, or a list of them. They must not be in the food set
    :param runs: the number of random orders to try, see :func:`min_irafs`
    :return: the RAF, with the reactions as they were given, named after the computation and the target.
        Empty, if there is no RAF that generates the targets
    :raises ValueError: if no target is given, or if a target is in the food set
    """
    targets = [targets] if isinstance(targets, str) else list(targets)
    if len(targets) == 1:
        name = "Min RAF Generating Element '%s'" % targets[0]
    else:
        name = "Min RAF Generating Element '%d targets'" % len(targets)
    if not targets:
        raise ValueError("Min RAF Generating Element: no targets given")
    if set(targets).intersection(system.food):
        raise ValueError("Min RAF Generating Element: a target element is contained in the food set")

    raf = max_raf(system)
    if not raf:
        return ReactionSystem(name=name)
    augmented = ReactionSystem(food=raf.food)
    for reaction in raf.reactions:
        for target in targets:
            reaction = reaction.replace(catalysts=_and_item_to_all(reaction.catalyst_conjunctions, target))
        augmented.add(reaction)
    iraf = min_iraf(augmented, runs)
    return result_system(name, [raf[reaction.name] for reaction in iraf.reactions], system.food)
