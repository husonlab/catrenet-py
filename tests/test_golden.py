"""Compares results with those of the CatReNet program.

The files in golden/systems were written by the catrenet-tool of CatReNet 1.1.5, those in golden/reports by a
small Java program that calls the algorithms of CatReNet 1.1.5, and those in golden/polymer by its polymer-tool.
"""

import glob
import gzip
import os
import re

import pytest

import catrenet
from catrenet import formats, networks

GOLDEN = os.path.join(os.path.dirname(os.path.abspath(__file__)), "golden")


def _read(path):
    if path.endswith(".gz"):
        with gzip.open(path, "rt", encoding="utf-8") as stream:
            return stream.read()
    with open(path, encoding="utf-8") as stream:
        return stream.read()


def _normalized(text):
    # the CatReNet program lists the food items in an order that is not defined (that of a hash set)
    lines = []
    for line in text.splitlines():
        if line.startswith("Food:"):
            line = "Food: " + ", ".join(sorted(item.strip() for item in line[5:].split(",") if item.strip()))
        lines.append(line)
    return "\n".join(lines).rstrip("\n")


SYSTEMS = sorted(glob.glob(os.path.join(GOLDEN, "systems", "*.txt*")))


@pytest.mark.parametrize("path", SYSTEMS, ids=[os.path.basename(p).split(".txt")[0] for p in SYSTEMS])
def test_systems(path):
    example, name = os.path.basename(path).split(".txt")[0].rsplit(".", 1)
    system = catrenet.load_example(example)
    if name == "maxURafs":
        results = catrenet.max_u_rafs(system)
        text = "".join(formats.to_string(result, coefficients=False) + "\n" for result in results)
    elif name == "iraf":
        results = catrenet.min_irafs(system)
        text = "".join(formats.to_string(result, coefficients=False) + "\n" for result in results)
    else:
        text = formats.to_string(catrenet.algorithm(name)(system), coefficients=False)
    assert _normalized(text) == _normalized(_read(path))


def _edges(title, network, types=False):
    lines = sorted("%s -> %s%s" % (network.node(e.source).label, network.node(e.target).label,
                                   " " + e.type if types else "") for e in network.edges)
    return ["== %s nodes=%d edges=%d" % (title, len(network.nodes), len(lines))] + lines


def _report(system):
    out = []
    for function, name in ((catrenet.max_raf, "Max RAF"), (catrenet.max_caf, "Max CAF"),
                           (catrenet.max_pseudo_raf, "Max Pseudo RAF")):
        out.append("== importance " + name)
        out.append(catrenet.format_food_importance(catrenet.food_importance(system, function)))
        out.append(catrenet.format_reaction_importance(catrenet.reaction_importance(system, function)))
    out.append("== stratification")
    out.extend(catrenet.stratification_report(system).rstrip("\n").split("\n"))
    out += _edges("reactionDependency", catrenet.reaction_dependencies(system))
    out += _edges("moleculeDependency", catrenet.molecule_dependencies(system))
    out += _edges("association", networks.association_network(system))
    out += _edges("reactantAssociation", networks.reactant_association_network(system))
    out += _edges("reactionPrecedence", networks.precedence_network(system))
    for details, name in (("reactions", "ReactionsOnly"), ("required_molecules", "ReactionsRequiredMolecules"),
                          ("all_molecules", "ReactionsAllMolecules")):
        out += _edges("stratification " + name, networks.stratification_network(system, details))
    out += _edges("full", networks.full_network(system), True)
    out.append("== spontaneous")
    out.append(", ".join(catrenet.necessarily_spontaneous_in_raf(system)))
    food = set(system.food)
    for target in sorted({p for r in catrenet.max_raf(system) for p in r.outputs if p not in food}):
        out.append("== minRafGeneratingElement " + target)
        out.append(", ".join(catrenet.min_raf_generating_element(system, target).reaction_names))
    return out


def _normalized_report(lines):
    lines = [line.rstrip() for line in lines]
    # the order of the rank 0 molecules, and of food items of the same importance, is not defined in CatReNet
    if "Rank 0 molecules (food set):" in lines:
        first = lines.index("Rank 0 molecules (food set):") + 1
        last = first
        while lines[last].startswith("\t"):
            last += 1
        lines[first:last] = sorted(lines[first:last])
    for i, line in enumerate(lines):
        if line.startswith("Food importance: "):
            items = [item.rsplit(" ", 1) for item in line[len("Food importance: "):].split(", ") if item]
            items.sort(key=lambda item: (-int(item[1].rstrip("%")), item[0]))
            lines[i] = "Food importance: " + ", ".join("%s %s" % tuple(item) for item in items)
    while lines and not lines[-1]:
        lines.pop()
    return lines


REPORTS = sorted(glob.glob(os.path.join(GOLDEN, "reports", "*.txt")))


@pytest.mark.parametrize("path", REPORTS, ids=[os.path.basename(p)[:-4] for p in REPORTS])
def test_reports(path):
    system = catrenet.load_example(os.path.basename(path)[:-4])
    assert _normalized_report(_report(system)) == _normalized_report(_read(path).split("\n"))


POLYMERS = sorted(glob.glob(os.path.join(GOLDEN, "polymer", "*.crs")))


@pytest.mark.parametrize("path", POLYMERS, ids=[os.path.basename(p)[:-4] for p in POLYMERS])
def test_polymer_model(path):
    a, k, n, m, r = re.match(r"polymer_model_a(\d+)_k(\d+)_n(\d+)_m([\d.]+)_r(\d+)\.crs",
                             os.path.basename(path)).groups()
    system = catrenet.polymer_model(int(a), int(k), int(n), float(m), int(r))
    text = "# Polymer model a=%s k=%s n=%s m=%s r=%s:\n\n%s\n#EOF\n" % (a, k, n, m, r, formats.to_string(system))
    assert text == _read(path)
    assert catrenet.read(path) == system
