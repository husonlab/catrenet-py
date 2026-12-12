"""Dependencies between reactions and between molecules [HXS24]."""

from __future__ import annotations

from typing import Dict, List, Set

from ..model import Reaction, ReactionSystem
from ..networks import Network
from ._util import closure


def _all_as_forward(system: ReactionSystem) -> List[Reaction]:
    return [forward for reaction in system.reactions for forward in reaction.all_as_forward()]


def reaction_dependencies(system: ReactionSystem) -> Network:
    """Computes the network of dependencies between the reactions that can be generated from the food set
    (catalysts are ignored). There is an edge from a reaction r to a reaction s, if s can't run without r: r is
    needed to produce one of the reactants of s. Edges that follow from others are left out: there is no edge
    from r to s, if there is one from r to a reaction that s depends on.

    Reverse reactions are turned around, and a two-way reaction r is treated as the two reactions ``r[+]`` and
    ``r[-]``.

    :return: a network whose nodes are the reactions and whose edges are the dependencies
    """
    food = set(system.food)
    reactions = _all_as_forward(system)

    # levels: the reactions of level 0 can run on the food, those of level i on the food and what the reactions of
    # the lower levels produce
    level_reactions: List[List[Reaction]] = []
    level_molecules: List[Set[str]] = []  # level_molecules[i]: what is available before level i
    available_molecules = set(food)
    available_reactions = list(reactions)
    while available_reactions:
        additional = [r for r in available_reactions if r.reactants <= available_molecules]
        if not additional:
            break
        level_molecules.append(set(available_molecules))
        level_reactions.append(additional)
        for reaction in additional:
            available_molecules.update(reaction.products)
        names = {r.name for r in additional}
        available_reactions = [r for r in available_reactions if r.name not in names]
    levels = len(level_reactions)

    network = Network("reactionDependencyNetwork")
    nodes = {reaction.name: network.add_node(reaction.name, "reaction") for reaction in reactions}

    # for each level i, all reactions of level i or higher: the reactions that may be used when testing whether a
    # reaction can still run once a reaction r of level i has been removed. A reaction may still be able to run
    # without r, just at a later level
    reactions_from_level: List[List[Reaction]] = [[] for _ in range(levels)]
    for i in range(levels - 1, -1, -1):
        if i + 1 < levels:
            reactions_from_level[i].extend(reactions_from_level[i + 1])
        reactions_from_level[i].extend(level_reactions[i])

    parents: Dict[str, List[str]] = {}
    for k in range(1, levels):
        for s in level_reactions[k]:
            ancestors: Set[str] = set()
            for i in range(k - 1, -1, -1):
                for r in level_reactions[i]:
                    if r.name not in ancestors:
                        if not _can_run_without(level_molecules[i], reactions_from_level[i], r, s):
                            network.add_edge(nodes[r.name], nodes[s.name], "Association")
                            parents.setdefault(s.name, []).append(r.name)
                            stack = [r.name]
                            while stack:
                                name = stack.pop()
                                if name not in ancestors:
                                    ancestors.add(name)
                                    stack.extend(parents.get(name, ()))
    return network


def _can_run_without(food: Set[str], reactions: List[Reaction], ignore: Reaction, reaction: Reaction) -> bool:
    """Can the given reaction run, starting from the given food and using the given reactions, when one reaction
    is ignored?"""
    available = set(food)
    remaining = [r for r in reactions if r is not ignore]
    while True:
        generated = [r for r in remaining if r.reactants <= available]
        if not generated:
            return False
        if any(r is reaction for r in generated):
            return True
        for r in generated:
            available.update(r.products)
        generated_ids = {id(r) for r in generated}
        remaining = [r for r in remaining if id(r) not in generated_ids]


def molecule_dependencies(system: ReactionSystem) -> Network:
    """Computes the network of dependencies between the molecules that can be generated from the food set
    (catalysts are ignored), other than the food items. There is an edge from a molecule a to a molecule b, if b
    can't be produced without the reactions that produce a.

    :return: a network whose nodes are the molecules and whose edges are the dependencies
    """
    food = set(system.food)
    reactions = _all_as_forward(system)
    molecules = sorted(closure(food, reactions) - food)

    network = Network("moleculeDependencyNetwork")
    nodes = {molecule: network.add_node(molecule, "molecule") for molecule in molecules}
    for b in molecules:
        for a in molecules:
            if a != b and not _is_food_generated(food, reactions, b, a):
                network.add_edge(nodes[a], nodes[b], "Association")
    return network


def _is_food_generated(food: Set[str], reactions: List[Reaction], target: str, ignore: str) -> bool:
    """Can the target be produced from the food, without using any reaction that produces the ignored molecule?"""
    if target in food:
        return True
    available = set(food)
    remaining = [r for r in reactions if ignore not in r.products]
    while True:
        generated = [r for r in remaining if r.reactants <= available]
        if not generated:
            return False
        for r in generated:
            if target in r.products:
                return True
            available.update(r.products)
        generated_ids = {id(r) for r in generated}
        remaining = [r for r in remaining if id(r) not in generated_ids]


def format_reaction_dependencies(network: Network) -> str:
    """Writes reaction dependencies as text, as the CatReNet program lists them."""
    earliest = sorted(node.label for node in network.nodes
                      if network.in_degree(node.id) == 0 and network.out_degree(node.id) > 0)
    lines = ["# Earliest reactions (%s):" % format(len(earliest), ",")]
    lines.extend(earliest)
    lines.append("# Dependencies (%s):" % format(len(network.edges), ","))
    lines.extend(sorted("%s -> %s" % (network.node(e.source).label, network.node(e.target).label)
                        for e in network.edges))
    return "\n".join(lines)


def format_molecule_dependencies(network: Network) -> str:
    """Writes molecule dependencies as text, as the CatReNet program lists them."""
    lines = ["# Molecule dependencies (%s):" % format(len(network.edges), ",")]
    lines.extend(sorted("%s -> %s" % (network.node(e.source).label, network.node(e.target).label)
                        for e in network.edges))
    return "\n".join(lines)
