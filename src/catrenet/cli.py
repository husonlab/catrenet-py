"""The command line of catrenet.

``catrenet compute`` has the options of the ``catrenet-tool`` of the CatReNet program, and ``catrenet polymer``
those of its ``polymer-tool``.
"""

from __future__ import annotations

import argparse
import os
import shutil
import sys
from typing import List, Optional, Sequence

from . import __version__, algorithms, examples, formats, networks, polymer, validation
from .model import ReactionSystem

_MAX_U_RAFS = "maxURafs"
_INHIBITING_ELEMENTS_WARNING_THRESHOLD = 12

_ANALYSES = {
    "check": "report things that are probably not intended, such as catalysts that are never produced",
    "foodImportance": "importance of each food item for the result of a computation (see --compute)",
    "reactionImportance": "importance of each reaction for the result of a computation (see --compute)",
    "necessarilySpontaneousInRaf": "reactions of the Max RAF that must first run uncatalyzed",
    "greedilyGrowMaxCafToMaxRaf": "grow the Max CAF to the Max RAF by making reactions spontaneous",
    "muCafMultiple": "run the MU CAF algorithm several times (see --runs)",
    "reactionDependencies": "dependencies between reactions",
    "moleculeDependencies": "dependencies between molecules",
    "stratify": "rank reactions and molecules by the order in which they can first appear",
    "inhibitingElements": "the molecules whose subsets maxURafs looks at",
}


def _info(*message) -> None:
    print(*message, file=sys.stderr)


def _add_input(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("-i", "--input", required=True, metavar="FILE",
                        help="input file in CRS format ('stdin' or '-' for standard input). Files that end on "
                             ".gz and files in Wim's format are read as well")


def _add_output(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("-o", "--output", default="stdout", metavar="FILE",
                        help="output file ('stdout' or '-' for standard output, the default). A file that ends "
                             "on .gz is compressed")


def _add_notation(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("-rn", "--reactionNotation", default="full", type=str.lower,
                        choices=["full", "sparse", "tabbed"], help="output reaction notation (default: full)")
    parser.add_argument("-an", "--arrowNotation", default="UsesMinus", metavar="{UsesMinus,UsesEquals}",
                        help="output arrow notation: UsesMinus for '->' (the default), UsesEquals for '=>'")
    parser.add_argument("--no-coefficients", action="store_true",
                        help="do not write the coefficients of reactants and products")


def _read_input(args) -> ReactionSystem:
    system = formats.read(args.input)
    two_way = system.number_of_two_way_reactions
    _info("Read %d reactions%s and %d food items from file: %s"
          % (len(system), " (%d two-way)" % two_way if two_way else "", len(system.food),
             os.path.basename(args.input)))
    if system.comments.strip():
        _info("Comments:\n" + system.comments)
    if system.has_inhibitors:
        _info("Input catalytic reaction system contains inhibitions. These are ignored in the computation of "
              "maxCAF, maxRAF and maxPseudoRAF")
    return system


def _to_string(system: ReactionSystem, args, include_food: bool = True) -> str:
    return formats.to_string(system, notation=args.reactionNotation, arrow=args.arrowNotation,
                             coefficients=not args.no_coefficients, include_food=include_food)


def _write(text: str, args) -> None:
    if args.output not in ("stdout", "-"):
        _info("Writing file: " + args.output)
    formats.write_text(text, args.output)


# ----- compute -----

def _compute(args) -> int:
    names = list(algorithms.ALGORITHMS) + [_MAX_U_RAFS]
    matches = [name for name in names if name.lower() == args.compute.lower()]
    if not matches:
        _info("Illegal value for option --compute: %s, legal values: %s" % (args.compute, ", ".join(names)))
        return 2
    name = matches[0]
    system = _read_input(args)

    if name == _MAX_U_RAFS:
        k = len(algorithms.inhibiting_elements(system))
        if k > _INHIBITING_ELEMENTS_WARNING_THRESHOLD:
            _info("There are %d inhibiting elements, so up to 2^%d subsets must be examined. This may take a "
                  "long time" % (k, k))
        results = algorithms.max_u_rafs(system)
        _info("No uRAF found" if not results else "Found %d maximal uRAF%s"
              % (len(results), "" if len(results) == 1 else "s"))
        _write("".join(_to_string(result, args) + "\n" for result in results), args)
    elif name == "iraf":
        results = algorithms.min_irafs(system, args.runs)
        _write("".join(_to_string(result, args) + "\n" for result in results), args)
    else:
        if name == "minRafGeneratingElement":
            if not args.target:
                _info("Min RAF Generating Element: no targets given, use --target")
                return 2
            result = algorithms.min_raf_generating_element(system, args.target, args.runs)
        elif name == "muCaf":
            result = algorithms.mu_caf(system, args.seed)
        else:
            result = algorithms.ALGORITHMS[name](system)
        _info(result.header_line() if result else "No " + result.name)
        if args.importance and result and name != "muCaf":
            function = algorithms.ALGORITHMS[name]
            if name not in ("minRafGeneratingElement",):
                _info(algorithms.format_food_importance(algorithms.food_importance(system, function, result)))
                _info(algorithms.format_reaction_importance(algorithms.reaction_importance(system, function, result)))
        _write(_to_string(result, args), args)
    return 0


# ----- analyze -----

def _analyze(args) -> int:
    matches = [name for name in _ANALYSES if name.lower() == args.analysis.lower()]
    if not matches:
        _info("Illegal value for option --analysis: %s, legal values: %s" % (args.analysis, ", ".join(_ANALYSES)))
        return 2
    name = matches[0]
    system = _read_input(args)

    if name == "check":
        text = "".join(message + "\n" for message in validation.check(system))
    elif name in ("foodImportance", "reactionImportance"):
        function = algorithms.algorithm(args.compute)
        if name == "foodImportance":
            text = algorithms.format_food_importance(algorithms.food_importance(system, function)) + "\n"
        else:
            text = algorithms.format_reaction_importance(algorithms.reaction_importance(system, function)) + "\n"
    elif name == "necessarilySpontaneousInRaf":
        reactions = algorithms.necessarily_spontaneous_in_raf(system)
        text = "Necessarily spontaneous reactions (%d): %s\n" % (len(reactions), ", ".join(reactions))
    elif name == "greedilyGrowMaxCafToMaxRaf":
        text = str(algorithms.greedily_grow_max_caf_to_max_raf(system)) + "\n"
    elif name == "muCafMultiple":
        results = algorithms.mu_caf_multiple(system, args.runs, args.seed)
        parts = []
        for count, (result, seen) in enumerate(results, start=1):
            parts.append("# Mu CAF %d has %d reactions (and was seen %d/%d times)\n\n"
                         % (count, len(result), seen, args.runs))
            parts.append(_to_string(result, args, include_food=False) + "\n")
        text = "".join(parts)
    elif name == "reactionDependencies":
        text = algorithms.format_reaction_dependencies(algorithms.reaction_dependencies(system)) + "\n"
    elif name == "moleculeDependencies":
        text = algorithms.format_molecule_dependencies(algorithms.molecule_dependencies(system)) + "\n"
    elif name == "stratify":
        text = algorithms.stratification_report(system)
    else:  # inhibitingElements
        elements = algorithms.inhibiting_elements(system)
        text = "Inhibiting elements (%d): %s\n" % (len(elements), ", ".join(elements))
    _write(text, args)
    return 0


# ----- convert, info, network, examples -----

def _convert(args) -> int:
    system = _read_input(args)
    _write(_to_string(system, args), args)
    return 0


def _show_info(args) -> int:
    system = formats.read(args.input)
    system.name = os.path.basename(args.input)
    lines = [system.header_line()]
    if args.input not in ("-", "stdin"):
        opener = formats._open_for_reading  # noqa: SLF001
        with opener(args.input) as stream:
            detected = formats.detect_notation(stream.read().splitlines())
        if detected:
            lines.append("Notation: %s, arrows: %s" % detected)
    lines.append("Molecules: %d" % len(system.molecules))
    lines.append("Reactions with inhibitors: %d" % sum(1 for r in system.reactions if r.inhibitors))
    lines.extend(validation.check(system))
    print("\n".join(lines))
    return 0


def _network(args) -> int:
    system = _read_input(args)
    result = networks.network(system, args.type)
    stem = os.path.basename(args.input)
    for suffix in (".gz", ".crs", ".txt"):
        if stem.lower().endswith(suffix):
            stem = stem[:-len(suffix)]
    format = args.format or ("xgmml" if args.output.lower().endswith(".xgmml") else "gml")
    if format == "gml":
        result.name = stem  # as the CatReNet program names the exported graph
    _info("Nodes: %d, Edges: %d" % (len(result.nodes), len(result.edges)))
    if args.output not in ("stdout", "-"):
        _info("Writing file: " + args.output)
    result.write("-" if args.output == "stdout" else args.output, format)
    return 0


def _examples(args) -> int:
    if args.copy:
        os.makedirs(args.copy, exist_ok=True)
        for name in examples.names():
            shutil.copy(examples.path(name), args.copy)
        _info("Copied %d files to: %s" % (len(examples.names()), args.copy))
    elif args.show:
        with open(examples.path(args.show), encoding="utf-8") as stream:
            sys.stdout.write(stream.read())
    else:
        print("\n".join(examples.names()))
    return 0


# ----- polymer -----

def _numbers(definition: Sequence[str], convert) -> list:
    """Parses a list such as 1,2,3 or a range such as 2-6 or 2-6/2."""
    result = []
    for part in ",".join(definition).replace(" ", ",").split(","):
        part = part.strip()
        if not part:
            continue
        step = None
        if "/" in part:
            part, step_text = part.split("/", 1)
            step = convert(step_text)
        if "-" in part and convert is int:
            first, last = (int(text) for text in part.split("-", 1))
            result.extend(range(first, last + 1, int(step) if step else 1))
        elif "-" in part:
            first, last = (float(text) for text in part.split("-", 1))
            value = first
            while value <= last + 1e-9:
                result.append(round(value, 10))
                value += step if step else 1.0
        else:
            result.append(convert(part))
    if not result or any(value <= 0 for value in result):
        raise argparse.ArgumentTypeError("positive numbers expected: " + ",".join(definition))
    return result


def _polymer(args) -> int:
    alphabet_sizes = _numbers(args.alphabetSize, int)
    food_max_lengths = _numbers(args.foodMaxLength, int)
    polymer_max_lengths = _numbers(args.polymerMaxLength, int)
    means = _numbers(args.meanCatalyzed, float)
    replicates = _numbers(args.replicate, int)

    if args.output not in ("stdout", "-"):
        os.makedirs(args.output, exist_ok=True)
    count = 0
    for a in alphabet_sizes:
        for k in food_max_lengths:
            for n in polymer_max_lengths:
                for m in means:
                    for r in replicates:
                        m_text = polymer._format_mean(m)  # noqa: SLF001
                        system = polymer.polymer_model(a, k, n, m, r)
                        text = ("# Polymer model a=%d k=%d n=%d m=%s r=%d:\n\n" % (a, k, n, m_text, r)
                                + _to_string(system, args) + "\n#EOF\n")
                        if args.output in ("stdout", "-"):
                            sys.stdout.write(text)
                        else:
                            name = (args.fileName.replace("%a", str(a)).replace("%k", str(k)).replace("%n", str(n))
                                    .replace("%m", m_text).replace("%r", str(r)))
                            formats.write_text(text, os.path.join(args.output, name))
                        count += 1
    _info("Number of files created: %s" % format(count, ","))
    return 0


# ----- main -----

def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="catrenet",
        description="Algorithms for (auto-)catalytic reaction networks. The Python companion of the CatReNet "
                    "program: it provides the same algorithms and reads and writes the same files.",
        epilog="Run 'catrenet COMMAND -h' for the options of a command.")
    parser.add_argument("-V", "--version", action="version", version="catrenet " + __version__)
    commands = parser.add_subparsers(dest="command", metavar="COMMAND")

    compute = commands.add_parser(
        "compute", help="compute a Max RAF, Max CAF or another subsystem",
        description="Performs Max RAF and other computations, and writes the result as a CRS file. "
                    "This is the catrenet-tool of the CatReNet program.")
    compute.add_argument("-c", "--compute", required=True, metavar="NAME",
                         help="the computation to perform, one of: "
                              + ", ".join(list(algorithms.ALGORITHMS) + [_MAX_U_RAFS]))
    _add_input(compute)
    _add_output(compute)
    _add_notation(compute)
    compute.add_argument("-r", "--runs", type=int, default=100,
                         help="number of randomized runs for iraf and minRafGeneratingElement (default: 100)")
    compute.add_argument("-t", "--target", action="append", metavar="MOLECULE",
                         help="target molecule for minRafGeneratingElement, can be given several times")
    compute.add_argument("--seed", type=int, help="seed for the random order that muCaf uses")
    compute.add_argument("--importance", action="store_true",
                         help="also report the importance of food items and reactions")
    compute.set_defaults(function=_compute)

    analyze = commands.add_parser(
        "analyze", help="importance, dependencies, stratification and other reports",
        description="Performs a computation whose result is a report, and writes it as text. The analyses are: "
                    + "; ".join("%s: %s" % item for item in _ANALYSES.items()) + ".")
    analyze.add_argument("-a", "--analysis", required=True, metavar="NAME",
                         help="the analysis to perform, one of: " + ", ".join(_ANALYSES))
    _add_input(analyze)
    _add_output(analyze)
    _add_notation(analyze)
    analyze.add_argument("-c", "--compute", default="maxRaf", metavar="NAME",
                         help="the computation that importance is determined for (default: maxRaf)")
    analyze.add_argument("-r", "--runs", type=int, default=10, help="number of runs for muCafMultiple (default: 10)")
    analyze.add_argument("--seed", type=int, help="seed for the random orders that muCafMultiple uses")
    analyze.set_defaults(function=_analyze)

    convert = commands.add_parser(
        "convert", help="rewrite a file in another notation, or import a file in Wim's format",
        description="Reads a file and writes it in the given notation. Comments are not kept.")
    _add_input(convert)
    _add_output(convert)
    _add_notation(convert)
    convert.set_defaults(function=_convert)

    info = commands.add_parser("info", help="describe a file and report warnings",
                               description="Describes a catalytic reaction system and reports warnings.")
    _add_input(info)
    info.set_defaults(function=_show_info)

    network = commands.add_parser(
        "network", help="export a network in GML or XGMML format, for Cytoscape",
        description="Computes one of the networks that the CatReNet program draws, and writes it in GML or XGMML "
                    "format.")
    _add_input(network)
    _add_output(network)
    network.add_argument("-t", "--type", default="fullNetwork", metavar="NAME",
                         help="the network, one of: %s (default: fullNetwork)" % ", ".join(networks.NETWORKS))
    network.add_argument("-f", "--format", choices=["gml", "xgmml"],
                         help="the format (default: xgmml if the output file ends on .xgmml, otherwise gml)")
    network.set_defaults(function=_network)

    polymer_parser = commands.add_parser(
        "polymer", help="generate systems using the binary polymer model",
        description="Constructs polymer models. This is the polymer-tool of the CatReNet program. All parameters "
                    "can be lists (x,y,z) or ranges (x-z or x-z/step), a file is written for each combination.")
    polymer_parser.add_argument("-a", "--alphabetSize", nargs="+", default=["2"], help="alphabet size (default: 2)")
    polymer_parser.add_argument("-k", "--foodMaxLength", nargs="+", default=["2"],
                                help="food molecule max length (default: 2)")
    polymer_parser.add_argument("-n", "--polymerMaxLength", nargs="+", default=["4"],
                                help="polymer max length (default: 4)")
    polymer_parser.add_argument("-m", "--meanCatalyzed", nargs="+", default=["2.0"],
                                help="mean number of catalyzed reactions per molecule (default: 2.0)")
    polymer_parser.add_argument("-r", "--replicate", nargs="+", default=["1"],
                                help="the replicate number (default: 1)")
    polymer_parser.add_argument("-o", "--output", default="stdout", metavar="DIRECTORY",
                                help="output directory (or stdout, the default)")
    polymer_parser.add_argument("-f", "--fileName", default="polymer_model_a%a_k%k_n%n_m%m_r%r.crs",
                                help="file name template, use %%a,%%k,%%n,%%m,%%r for the parameters")
    _add_notation(polymer_parser)
    polymer_parser.set_defaults(function=_polymer)

    examples_parser = commands.add_parser("examples", help="list, show or copy the example files",
                                          description="Lists the example files of the CatReNet program.")
    examples_parser.add_argument("--show", metavar="NAME", help="print an example")
    examples_parser.add_argument("--copy", metavar="DIRECTORY", help="copy all examples into a directory")
    examples_parser.set_defaults(function=_examples)
    return parser


def main(argv: Optional[List[str]] = None) -> int:
    parser = _parser()
    args = parser.parse_args(argv)
    if not getattr(args, "function", None):
        parser.print_help()
        return 0
    try:
        return args.function(args)
    except formats.CRSFormatError as ex:
        _info("Error: %s" % ex)
    except (ValueError, OSError, argparse.ArgumentTypeError) as ex:
        _info("Error: %s" % ex)
    except BrokenPipeError:
        return 0
    return 1


if __name__ == "__main__":
    sys.exit(main())
