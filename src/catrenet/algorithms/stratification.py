"""Stratification: ranking reactions and molecules by the order in which they can first appear."""

from __future__ import annotations

from typing import Iterable, List, NamedTuple, Set, Tuple

from ..model import Reaction, ReactionSystem


class Stratum(NamedTuple):
    """The reactions and molecules of one rank."""

    #: the rank, starting at 1. The food items have rank 0
    rank: int
    #: the reactions that can first run at this rank, sorted by name
    reactions: List[Reaction]
    #: the molecules that these reactions provide and that were not available before, sorted
    molecules: List[str]


def one_step(molecules: Set[str], done: Iterable[Reaction],
             reactions: Iterable[Reaction]) -> Tuple[List[Reaction], List[str]]:
    """Determines the reactions that are not done yet and that have all their reactants (in one of their
    directions) among the given molecules, and the new molecules that they provide. Catalysts are ignored.
    """
    done_names = {reaction.name for reaction in done}
    next_reactions: List[Reaction] = []
    next_molecules: Set[str] = set()
    for reaction in reactions:
        if reaction.name in done_names:
            continue
        runs = False
        if reaction.direction.runs_forward and reaction.reactants <= molecules:
            runs = True
            next_molecules.update(reaction.products - molecules)
        if reaction.direction.runs_reverse and reaction.products <= molecules:
            runs = True
            next_molecules.update(reaction.reactants - molecules)
        if runs:
            next_reactions.append(reaction)
    return sorted(next_reactions), sorted(next_molecules)


def stratify(system: ReactionSystem) -> List[Stratum]:
    """Ranks the reactions and molecules of a system by the order in which they can first appear, starting from
    the food set, which has rank 0. A reaction has rank i, if all its reactants have a rank below i, and at least
    one has rank i-1. A molecule has the rank of the first reaction that provides it. Catalysts and inhibitors
    are ignored.

    :return: the strata, starting at rank 1. Reactions that can never run are in no stratum
    """
    molecules = set(system.food)
    done: List[Reaction] = []
    strata: List[Stratum] = []
    while True:
        next_reactions, next_molecules = one_step(molecules, done, system.reactions)
        if not next_reactions:
            break
        strata.append(Stratum(len(strata) + 1, next_reactions, next_molecules))
        done.extend(next_reactions)
        molecules.update(next_molecules)
    return strata


def stratification_report(system: ReactionSystem) -> str:
    """Writes the stratification of a system as text, as the Stratify command of the CatReNet program does."""
    lines = ["", "Stratification of reactions and molecules:", "Rank 0 molecules (food set):"]
    lines.extend("\t" + food for food in system.food)
    lines.append("")

    done: List[Reaction] = []
    for stratum in stratify(system):
        lines.append("Rank %d reactions:" % stratum.rank)
        lines.extend("\t" + reaction.name for reaction in stratum.reactions)
        lines.append("Rank %d molecules:" % stratum.rank)
        lines.extend("\t" + molecule for molecule in stratum.molecules)
        lines.append("")
        done.extend(stratum.reactions)

    reactants: Set[str] = set()
    products: Set[str] = set()
    for reaction in done:
        reactants.update(reaction.reactants)
        products.update(reaction.products)
    lines.append("")
    lines.append("Stratification contains %d reactions, %d reactants and %d products"
                 % (len(done), len(reactants), len(products)))
    unused = [food for food in system.food if food not in reactants]
    lines.append("")
    lines.append("Unused food items: %d" % len(unused))
    lines.extend("\t" + food for food in unused)

    food_and_products = set(system.food) | products
    done_names = {reaction.name for reaction in done}
    unmentioned = [reaction for reaction in system.reactions if reaction.name not in done_names]
    lines.append("")
    lines.append("Unmentioned reactions: %d" % len(unmentioned))
    for reaction in unmentioned:
        line = "\t" + reaction.name
        missing_reactants = sorted(reaction.reactants - food_and_products)
        missing_products = sorted(reaction.products - food_and_products)
        if missing_reactants or missing_products:
            line += "\t("
            if missing_reactants:
                line += "missing reactants: %s, " % ", ".join(missing_reactants)
            if missing_products:
                line += " missing products: %s" % ", ".join(missing_products)
            line += ")"
        lines.append(line)
    return "\n".join(lines) + "\n"
