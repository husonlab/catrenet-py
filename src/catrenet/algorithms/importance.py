"""Importance of food items and reactions [HXS24b]."""

from __future__ import annotations

from decimal import ROUND_HALF_UP, Decimal
from typing import Callable, List, Optional, Tuple

from ..model import Reaction, ReactionSystem
from . import raf as _raf

Algorithm = Callable[[ReactionSystem], ReactionSystem]


def food_importance(system: ReactionSystem, algorithm: Algorithm = _raf.max_raf,
                    result: Optional[ReactionSystem] = None) -> List[Tuple[str, float]]:
    """Computes the importance of each food item for the result of a computation: the percentage by which the
    result gets smaller when the food item is removed from the system.

    :param system: the system
    :param algorithm: the computation, such as :func:`max_raf` (the default), :func:`max_caf` or
        :func:`max_pseudo_raf`
    :param result: the result of the computation on the system, if it has been computed already
    :return: the food items of non-zero importance and their importance in percent, in order of decreasing
        importance
    """
    if result is None:
        result = algorithm(system)
    importance: List[Tuple[str, float]] = []
    if not result:
        return importance
    for food in system.food:
        replicate = system.copy("Food importance")
        replicate.remove_food([food])
        value = 100.0 * (len(result) - len(algorithm(replicate))) / len(result)
        if value > 0:
            importance.append((food, value))
    importance.sort(key=lambda pair: -pair[1])
    return importance


def reaction_importance(system: ReactionSystem, algorithm: Algorithm = _raf.max_raf,
                        result: Optional[ReactionSystem] = None) -> List[Tuple[Reaction, float]]:
    """Computes the importance of each reaction for the result of a computation: the percentage by which the rest
    of the result gets smaller when the reaction is removed from the system.

    A reaction has an importance of 100, if nothing is left of the result without it.

    :param system: the system
    :param algorithm: the computation, such as :func:`max_raf` (the default), :func:`max_caf` or
        :func:`max_pseudo_raf`
    :param result: the result of the computation on the system, if it has been computed already
    :return: the reactions of non-zero importance and their importance in percent, in order of decreasing
        importance
    """
    if result is None:
        result = algorithm(system)
    importance: List[Tuple[Reaction, float]] = []
    if len(result) == 1:
        importance.append((result.reactions[0], 100.0))
    elif len(result) > 1:
        size_to_compare_against = len(result) - 1
        # Removing a reaction that is not in the Max RAF, Max CAF or Max Pseudo RAF can't change that set, so only
        # the reactions of the result need to be tried. This does not hold for other computations
        if algorithm in (_raf.max_raf, _raf.max_caf, _raf.max_pseudo_raf):
            candidates = result.reactions
        else:
            candidates = system.reactions
        for reaction in candidates:
            replicate = system.copy("Reaction importance")
            if reaction.name in replicate:
                replicate.remove(reaction)
            size = len(algorithm(replicate))
            if size < size_to_compare_against:
                importance.append((reaction, 100.0 * (size_to_compare_against - size) / size_to_compare_against))
        importance.sort(key=lambda pair: -pair[1])
    return importance


def _percent(value: float) -> str:
    return str(Decimal(repr(value)).quantize(Decimal(1), rounding=ROUND_HALF_UP))


def format_food_importance(importance: List[Tuple[str, float]]) -> str:
    """Writes food importance as a line, as the CatReNet program reports it."""
    return "Food importance: " + ", ".join("%s %s%%" % (food, _percent(value)) for food, value in importance)


def format_reaction_importance(importance: List[Tuple[Reaction, float]]) -> str:
    """Writes reaction importance as a line, as the CatReNet program reports it."""
    return "Reaction importance: " + ", ".join("%s %s%%" % (reaction.name, _percent(value))
                                               for reaction, value in importance)
