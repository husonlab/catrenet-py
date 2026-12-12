"""Helpers that the algorithms share."""

from __future__ import annotations

from collections import deque
from typing import Collection, Dict, Iterable, List, Set

from ..model import Reaction, ReactionSystem


def all_mentioned_products(molecules: Iterable[str], reactions: Iterable[Reaction]) -> Set[str]:
    """The given molecules, together with everything that the given reactions provide when they run: their
    products (forward), their reactants (reverse), or both (two-way)."""
    result = set(molecules)
    for reaction in reactions:
        result.update(reaction.outputs)
    return result


def closure(molecules: Iterable[str], reactions: Iterable[Reaction]) -> Set[str]:
    """The closure of a set of molecules with respect to a set of reactions: all molecules that can be made from
    the given ones by running the reactions. Catalysts and inhibitors are ignored.
    """
    # Each reaction gives one rule per direction: once all molecules that it needs are present, the molecules that
    # it gives are present. Each rule counts the molecules that it is still waiting for, and each molecule knows
    # the rules that wait for it, so every reaction is looked at once
    needs: List[frozenset] = []
    gives: List[frozenset] = []
    for reaction in reactions:
        if reaction.direction.runs_forward:
            needs.append(reaction.reactants)
            gives.append(reaction.products)
        if reaction.direction.runs_reverse:
            needs.append(reaction.products)
            gives.append(reaction.reactants)

    present = set(molecules)
    waiting = [0] * len(needs)
    rules_waiting_for: Dict[str, List[int]] = {}
    ready = deque()
    for rule, needed in enumerate(needs):
        for molecule in needed:
            if molecule not in present:
                waiting[rule] += 1
                rules_waiting_for.setdefault(molecule, []).append(rule)
        if waiting[rule] == 0:
            ready.append(rule)
    while ready:
        for molecule in gives[ready.popleft()]:
            if molecule not in present:
                present.add(molecule)
                for rule in rules_waiting_for.get(molecule, ()):
                    waiting[rule] -= 1
                    if waiting[rule] == 0:
                        ready.append(rule)
    return present


def filter_reactions(molecules: Collection[str], reactions: Iterable[Reaction]) -> List[Reaction]:
    """Those of the given reactions that can run on the given molecules, in the order given. Inhibitors are
    ignored."""
    if not isinstance(molecules, (set, frozenset)):
        molecules = set(molecules)
    return [reaction for reaction in reactions if reaction.can_run(molecules)]


def result_system(name: str, reactions: Iterable[Reaction], food: Iterable[str]) -> ReactionSystem:
    """The result of a computation: the given reactions, and those of the given food items that they mention."""
    result = ReactionSystem(reactions, name=name)
    if result:
        result.add_food(result.mentioned_food(food))
    return result
