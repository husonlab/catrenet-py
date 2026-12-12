---
title: Compatibility with the CatReNet program
nav_order: 5
---

# Compatibility with the CatReNet program

Version 0.1.0 of the package corresponds to version 1.1.5 of the CatReNet program.

## What is the same

**Files.** The package reads everything that the program reads: CRS files in full, sparse and tabbed notation,
with either kind of arrow, food lines in all their forms, reactions without names, coefficients, molecule names
that end in `+` or contain a colon, files compressed with gzip, and Wim's format. It writes the three notations as
the program does.

**Algorithms.** The algorithms are ports of those of the program, and give the same results.

**Randomized computations.** The Min iRAF heuristic and the polymer model use random numbers. The package uses the
same random number generators and seeds as the program, so both give the same irreducible RAFs, and the same
polymer model for the same parameters.

## How this is checked

The tests of the package compare its results with results that were computed with the program:

| What                                                                 | Compared with                                              |
|----------------------------------------------------------------------|------------------------------------------------------------|
| 12 computations on the 15 small example files, 9 on the prokaryotic network: 189 results | output files of the `catrenet-tool`, line by line |
| importance for Max RAF, Max CAF and Max Pseudo RAF, the stratification report, both dependency networks, both association networks, the precedence network, the three stratification networks, the full network, necessarily spontaneous reactions, and Min RAF Generating Element for every product of the Max RAF, on the 15 small example files | the algorithms of the program, called from a small Java program |
| 27 inputs that are hard to read, among them 9 with mistakes: the parsed system or the error message with its line, and the system written in all six combinations of notation and arrow | the reader and writer of the program |
| polymer models (144 during development, 4 are kept as tests)         | output files of the `polymer-tool`, byte by byte           |
| the random number generators                                         | numbers computed with Java                                 |

The expected results are in `tests/golden` of the repository.

## What differs

- **The order of food items.** The package keeps food items in the order in which they are given. The program
  lists them in an order that is not defined. As a consequence, food items of equal importance can be listed in a
  different order.
- **Coefficients.** The package writes stoichiometric coefficients by default, so that nothing is lost when a file
  is read and written. The program leaves them out when it writes results. Use `coefficients=False`, or
  `--no-coefficients` on the command line, to leave them out. Both ignore coefficients in all computations.
- **Comments.** The comments of a file are available as `system.comments`, and are not written back. The program
  keeps comments when it saves its input.
- **No catalyst.** The program marks a reaction that needs no catalyst with the formal food item `$`. The package
  accepts `$` on input, but does not show it: such a reaction has empty catalysts, and `$` is not in the food set.
- **MU CAF.** This computation tries the reactions in a random order, and its result varies from run to run in the
  program, too. In the package the order can be fixed with a seed.
- **Greedily grow Max CAF to Max RAF.** Among several reactions that are equally good, the package takes the first
  by name. The program takes any of them.
- **Min RAF generating element.** The package raises a `ValueError`, if no target is given or a target is in the
  food set. The program shows a warning.
- **Networks.** The package computes the networks and writes them in GML or XGMML format. It does not lay them
  out, draw or animate them, and it does not export images. In the full network, the formal food item is left out,
  and food nodes are not duplicated. A GML file written by the package has the type and the label of each node and
  each edge, as one written by the program, where labels are the names of reactions and molecules.
- **Command line.** `catrenet compute` and `catrenet polymer` take the options of the `catrenet-tool` and the
  `polymer-tool`, without `-P` for a properties file. `minRafGeneratingElement` takes its targets from `--target`.
  The other commands of `catrenet` have no counterpart among the tools of the program.

## Names

| In the program                           | Python                                     | Command line                  |
|------------------------------------------|--------------------------------------------|-------------------------------|
| Max RAF                                  | `max_raf`                                  | `maxRaf`                      |
| Max CAF                                  | `max_caf`                                  | `maxCaf`                      |
| Max Pseudo RAF                           | `max_pseudo_raf`                           | `maxPseudoRaf`                |
| Strictly Autocatalytic Max RAF           | `strictly_autocatalytic_max_raf`           | `strictlyAutocatalyticMaxRaf` |
| Min RAF Generating Given Element         | `min_raf_generating_element`               | `minRafGeneratingElement`     |
| Core RAF                                 | `core_raf`                                 | `coreRaf`                     |
| Quotient RAF                             | `quotient_raf`                             | `quotientRaf`                 |
| Min iRAF Heuristic                       | `min_iraf`, `min_irafs`                    | `iraf`                        |
| Trivial CAFs                             | `trivial_cafs`                             | `trivialCafs`                 |
| Trivial RAFs                             | `trivial_rafs`                             | `trivialRafs`                 |
| Remove Trivial RAFs                      | `remove_trivial_rafs`                      | `nontrivialRafs`              |
| MU CAF                                   | `mu_caf`                                   | `muCaf`                       |
| Run MU CAF Multiple Times                | `mu_caf_multiple`                          | `analyze -a muCafMultiple`    |
| U RAF                                    | `u_raf`                                    | `uRaf`                        |
| All Maximal U RAFs                       | `max_u_rafs`                               | `maxURafs`                    |
| Compute Importance                       | `food_importance`, `reaction_importance`   | `analyze -a foodImportance`, `analyze -a reactionImportance` |
| Determine Necessarily Spontaneous in RAF | `necessarily_spontaneous_in_raf`           | `analyze -a necessarilySpontaneousInRaf` |
| Greedily Grow MaxCAF to MaxRAF           | `greedily_grow_max_caf_to_max_raf`         | `analyze -a greedilyGrowMaxCafToMaxRaf` |
| Compute Reaction Dependencies            | `reaction_dependencies`                    | `analyze -a reactionDependencies` |
| Compute Molecule Dependencies            | `molecule_dependencies`                    | `analyze -a moleculeDependencies` |
| Stratify Reactions and Molecules         | `stratify`, `stratification_report`        | `analyze -a stratify`         |
| New Polymer Model                        | `polymer_model`                            | `catrenet polymer`            |
| Export Network in GML Format             | `Network.write`                            | `catrenet network`            |
| Import (Wim's format)                    | `read`                                     | `catrenet convert`            |
