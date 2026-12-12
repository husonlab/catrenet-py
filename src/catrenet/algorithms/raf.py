"""Maximal RAFs, CAFs and pseudo-RAFs, and the computations that are derived from them."""

from __future__ import annotations

from typing import Dict, List

from ..model import Reaction, ReactionSystem
from ._util import all_mentioned_products, closure, filter_reactions, result_system


def max_raf(system: ReactionSystem) -> ReactionSystem:
    """Computes the maximal RAF (reflexively autocatalytic and food-generated set) [HSS15].

    A RAF is a set of reactions each of which is catalyzed by a molecule that is in the food set or is produced by
    the set, and all of whose reactants can be built from the food set using the reactions of the set. The union
    of all RAFs is a RAF, the maximal RAF. Inhibitors are ignored.

    :return: the maximal RAF, named "Max RAF", with its reactions sorted by name. Empty, if there is no RAF
    """
    food = system.food
    reactions = sorted(system.reactions)
    while reactions:
        molecules = closure(food, reactions)
        remaining = filter_reactions(molecules, reactions)
        if len(remaining) == len(reactions):
            break
        reactions = remaining
    return result_system("Max RAF", reactions, food)


def max_caf(system: ReactionSystem) -> ReactionSystem:
    """Computes the maximal CAF (constructively autocatalytic and food-generated set) [HSS15].

    A CAF is a RAF whose reactions can be put in an order such that each reaction has all its reactants and one
    of its catalysts available when its turn comes, starting from the food set. Inhibitors are ignored.

    :return: the maximal CAF, named "Max CAF", with its reactions sorted by name. Empty, if there is no CAF
    """
    food = system.food
    input_reactions = sorted(system.reactions)
    molecules = set(food)
    reactions = filter_reactions(molecules, input_reactions)
    while True:
        molecules = all_mentioned_products(molecules, reactions)
        extended = filter_reactions(molecules, input_reactions)
        if len(extended) <= len(reactions):
            break
        reactions = extended
    return result_system("Max CAF", reactions, food)


def max_pseudo_raf(system: ReactionSystem) -> ReactionSystem:
    """Computes the maximal pseudo-RAF [HSS15].

    A pseudo-RAF is a set of reactions each of which has all its reactants and one of its catalysts in the food
    set or among the products of the set. Unlike a RAF, it need not be possible to build it up from the food
    set. Inhibitors are ignored.

    :return: the maximal pseudo-RAF, named "Max Pseudo RAF", with its reactions sorted by name. Empty, if there
        is none
    """
    food = system.food
    reactions = sorted(system.reactions)
    while reactions:
        molecules = all_mentioned_products(food, reactions)
        remaining = filter_reactions(molecules, reactions)
        if len(remaining) == len(reactions):
            break
        reactions = remaining
    return result_system("Max Pseudo RAF", reactions, food)


def strictly_autocatalytic_max_raf(system: ReactionSystem) -> ReactionSystem:
    """Computes the strictly autocatalytic maximal RAF [HXS24]: the largest RAF in which every reaction is
    catalyzed by a catalyst that does not consist of food molecules only. Inhibitors are ignored.

    Any catalyst (that is, any alternative of the catalyst expression) that consists of food molecules only is
    removed, reactions that are left without a catalyst are removed, and then the maximal RAF is computed.

    :return: the result, named "Strictly Autocatalytic Max RAF", with the reactions as they were given
    """
    food = set(system.food)
    original: Dict[str, Reaction] = {}
    work = ReactionSystem(food=system.food, name=system.name)
    for reaction in system.reactions:
        non_food_catalysts = [conjunction for conjunction in reaction.catalyst_conjunctions
                              if not food.issuperset(conjunction.split("&"))]
        if non_food_catalysts:
            work.add(reaction.replace(catalysts=",".join(non_food_catalysts)))
            original[reaction.name] = reaction
    reactions = [original[reaction.name] for reaction in max_raf(work).reactions]
    return result_system("Strictly Autocatalytic Max RAF", reactions, system.food)


def trivial_cafs(system: ReactionSystem) -> ReactionSystem:
    """Determines all trivial CAFs: the reactions that can run using only the food set, that is, whose reactants
    and one of whose catalysts are food. Inhibitors are ignored.

    :return: the reactions, named "trivial CAFs", in the order of the system
    """
    food = set(system.food)
    reactions = [reaction for reaction in system.reactions if reaction.can_run(food)]
    return result_system("trivial CAFs", reactions, system.food)


def _is_trivial_raf(reaction: Reaction, food: set) -> bool:
    return ((reaction.direction.runs_forward and reaction.reactants <= food
             and reaction.is_catalyzed_by(food | reaction.products))
            or (reaction.direction.runs_reverse and reaction.products <= food
                and reaction.is_catalyzed_by(food | reaction.reactants)))


def trivial_rafs(system: ReactionSystem) -> ReactionSystem:
    """Determines all trivial RAFs: the reactions that can run using only the food set, where the catalyst need
    not be in the food set, if the reaction produces it. Inhibitors are ignored.

    :return: the reactions, named "trivial RAFs", in the order of the system
    """
    food = set(system.food)
    reactions = [reaction for reaction in system.reactions if _is_trivial_raf(reaction, food)]
    return result_system("trivial RAFs", reactions, system.food)


def remove_trivial_rafs(system: ReactionSystem) -> ReactionSystem:
    """Computes the system that is obtained by removing all trivial RAFs, see :func:`trivial_rafs`.

    :return: the remaining reactions, named "nontrivial RAFs", in the order of the system
    """
    food = set(system.food)
    reactions: List[Reaction] = []
    for reaction in system.reactions:
        if reaction.direction.runs_forward and reaction.reactants <= food:
            available = food | reaction.products
        elif reaction.direction.runs_reverse and reaction.products <= food:
            available = food | reaction.reactants
        else:
            reactions.append(reaction)  # reactants not present, in either direction
            continue
        if not reaction.is_catalyzed_by(available):
            reactions.append(reaction)
    return result_system("nontrivial RAFs", reactions, system.food)


def quotient_raf(system: ReactionSystem) -> ReactionSystem:
    """Computes the quotient RAF [SXH20]: the maximal RAF without the reactions of the maximal CAF, with the
    products of the maximal CAF added to the food set.

    :return: the quotient RAF, named "Quotient RAF", with its food items sorted by name
    """
    raf = max_raf(system)
    caf = max_caf(raf)
    result = ReactionSystem([reaction for reaction in raf.reactions if reaction not in caf], name="Quotient RAF")
    result.add_food(sorted(all_mentioned_products(raf.food, caf.reactions)))
    return result


def core_raf(system: ReactionSystem) -> ReactionSystem:
    """Computes the core RAF: the unique irreducible RAF, if there is one (Section 4.1 of [SXH20]).

    The reactions of the maximal RAF whose removal leaves no RAF at all are determined. The result is the
    maximal RAF of these reactions.

    :return: the core RAF, named "Core RAF". Empty, if there is no unique irreducible RAF
    """
    from .importance import reaction_importance

    raf = max_raf(system)
    important = [reaction for reaction, importance in reaction_importance(system, max_raf, raf)
                 if importance == 100.0]
    result = max_raf(result_system("Important", important, system.food))
    result.name = "Core RAF"
    return result
