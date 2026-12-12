"""Reactions that have to run uncatalyzed."""

from __future__ import annotations

from typing import List, NamedTuple

from ..model import Direction, Reaction, ReactionSystem
from .raf import max_caf, max_raf


def necessarily_spontaneous_in_raf(system: ReactionSystem) -> List[str]:
    """Determines the reactions of the maximal RAF that are necessarily spontaneous: those that must first run
    uncatalyzed, because their catalysts only become available later.

    For each reaction of the maximal RAF, its catalysts are added to its reactants, so that it can only run once
    a catalyst is present. If the maximal RAF then gets smaller, the reaction is necessarily spontaneous.

    :return: the names of the reactions, sorted
    """
    raf = max_raf(system)
    result = []
    for reaction in raf.reactions:
        if _max_raf_size_with_catalysts_as_reactants(raf, reaction) < len(raf):
            result.append(reaction.name)
    return sorted(result)


def _max_raf_size_with_catalysts_as_reactants(raf: ReactionSystem, reaction: Reaction) -> int:
    largest = 0
    for alternative in reaction.catalyst_alternatives or (frozenset(),):
        modified: List[Reaction] = []
        for other in raf.reactions:
            if other is not reaction:
                modified.append(other)
                continue
            two_way = other.direction is Direction.both
            if other.direction.runs_forward:
                modified.append(other.replace(name=other.name + ("/+" if two_way else ""), direction=Direction.forward,
                                              reactants=other.reactants | alternative))
            if other.direction.runs_reverse:
                modified.append(other.replace(name=other.name + ("/-" if two_way else ""), direction=Direction.reverse,
                                              products=other.products | alternative))
        names = max_raf(ReactionSystem(modified, raf.food)).reaction_names
        largest = max(largest, sum(1 for name in names if not name.endswith("/-")))
    return largest


class GreedyGrowResult(NamedTuple):
    """The result of :func:`greedily_grow_max_caf_to_max_raf`."""

    #: the number of reactions of the maximal CAF
    max_caf_size: int
    #: the number of reactions of the maximal RAF
    max_raf_size: int
    #: the names of the reactions that were made spontaneous, in the order in which they were chosen
    spontaneous_reactions: List[str]

    def __str__(self) -> str:
        if not self.spontaneous_reactions and self.max_caf_size == self.max_raf_size:
            return ("Greedily grow MaxCAF to MaxRAF: no reactions required to be spontaneous, "
                    "because MaxCAF=MaxRAF")
        return ("Greedily grow MaxCAF (size %d) to MaxRAF (size %d): required %d reactions to be spontaneous: %s"
                % (self.max_caf_size, self.max_raf_size, len(self.spontaneous_reactions),
                   ", ".join(self.spontaneous_reactions)))


def greedily_grow_max_caf_to_max_raf(system: ReactionSystem) -> GreedyGrowResult:
    """Greedily grows the maximal CAF to the maximal RAF by making reactions spontaneous.

    In each step, the reaction of the maximal RAF is made spontaneous (its catalysts and inhibitors are removed)
    that makes the maximal CAF grow the most. This is repeated until the maximal CAF is the whole maximal RAF.
    Among several reactions that are equally good, the first by name is taken.

    :return: the sizes of the maximal CAF and the maximal RAF, and the reactions that were made spontaneous
    """
    caf = max_caf(system)
    raf = max_raf(system)
    remaining = sorted(name for name in raf.reaction_names if name not in caf)
    spontaneous: List[str] = []
    augmented = raf.copy()
    size = len(caf)

    while size < len(raf) and remaining:
        best = None
        best_size = -1
        for name in remaining:
            candidate = raf[name].replace(catalysts="", inhibitors=())
            work = augmented.copy()
            work.replace(candidate)
            candidate_size = len(max_caf(work))
            if candidate_size > best_size:
                best, best_size = candidate, candidate_size
        assert best is not None
        size = best_size
        augmented.replace(best)
        spontaneous.append(best.name)
        remaining.remove(best.name)
    return GreedyGrowResult(len(caf), len(raf), spontaneous)
