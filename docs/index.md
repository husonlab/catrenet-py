---
title: User guide
nav_order: 1
---

# catrenet for Python: user guide

`catrenet` is the Python companion of the [CatReNet](https://github.com/husonlab/catrenet) program for working
with (auto-)catalytic reaction networks. It provides the algorithms of the program and reads and writes the same
files. This guide shows how to use it. See also:

- [The CRS file format](formats.md)
- [Python API](api.md)
- [Command line](cli.md)
- [Compatibility with the CatReNet program](compatibility.md)

## Contents

1. [Key concepts](#1-key-concepts)
2. [Installation](#2-installation)
3. [Getting started](#3-getting-started)
4. [Reactions and reaction systems](#4-reactions-and-reaction-systems)
5. [Reading and writing files](#5-reading-and-writing-files)
6. [Computations](#6-computations)
7. [Networks](#7-networks)
8. [The polymer model](#8-the-polymer-model)
9. [The command line](#9-the-command-line)
10. [Working with the CatReNet program](#10-working-with-the-catrenet-program)
11. [Citing](#11-citing)

---

## 1. Key concepts

A **catalytic reaction system (CRS)** consists of a set of molecule types, a set of reactions, a catalysis
relation that says which molecules catalyze which reactions, and a **food set**: the molecules that are available
from the environment.

- A **RAF** (reflexively autocatalytic and food-generated set) is a set of reactions in which every reaction is
  catalyzed by a molecule that is food or is produced by the set, and all reactants can be built from the food set
  using the reactions of the set. The union of all RAFs is the **maximal RAF** (maxRAF).
- A **CAF** (constructively autocatalytic and food-generated set) is a RAF that can be built up step by step from
  the food set, with a catalyst available at every step.
- A **pseudo-RAF** only requires that all reactants and a catalyst of every reaction are food or products of the
  set. It need not be possible to build it up from the food.
- An **irreducible RAF** (iRAF) is a RAF that contains no smaller RAF.
- A reaction can have **inhibitors**. A **uRAF** (uninhibited RAF) is a RAF in which no reaction is inhibited by a
  food item or by a product of the RAF.

Every CAF is a RAF, and every RAF is a pseudo-RAF.

---

## 2. Installation

```bash
pip install catrenet
```

The package needs Python 3.9 or later, and nothing else. To convert networks to
[networkx](https://networkx.org) graphs, install networkx as well: `pip install "catrenet[networkx]"`.

---

## 3. Getting started

```python
import catrenet

system = catrenet.parse("""
Food: f1, f2

r1 : f2 [f1,p3] -> p1
r2 : p1 [f2] -> p2
r3 : p2 [p1] -> p3
""")

raf = catrenet.max_raf(system)
print(raf.header_line())      # Max RAF has 3 one-way reactions on 2 food items
print(raf.reaction_names)     # ['r1', 'r2', 'r3']

if not catrenet.max_caf(system):
    print("there is no CAF")
```

The result of a computation is itself a reaction system, which can be printed, written to a file, or used as the
input of another computation.

The example files of the CatReNet program come with the package:

```python
catrenet.examples.names()                                # ['example-00', 'example-01', ...]
system = catrenet.load_example("example-09")
```

---

## 4. Reactions and reaction systems

Molecules are plain strings. A `Reaction` has a name, reactants, products, catalysts, inhibitors and a direction:

```python
from catrenet import Reaction, ReactionSystem

r1 = Reaction("r1", reactants=["a", "b"], products=["c"], catalysts="x,y&z", inhibitors=["i"])
r1 = Reaction.parse("r1 : a + b [x,y&z] {i} -> c")       # the same reaction

r1.reactants               # frozenset({'a', 'b'})
r1.catalysts               # 'x,y&z': x, or y together with z
r1.catalyst_alternatives   # (frozenset({'x'}), frozenset({'y', 'z'}))
r1.direction               # Direction.forward
r1.can_run({"a", "b", "y", "z"})     # True: all reactants and one catalyst alternative are present
r1.is_inhibited_by({"i"})            # True
```

The catalysts are given as an expression, as between the square brackets in a file: alternatives are separated by
commas, molecules that are needed together are joined by `&`, and parentheses group. They can also be given as a
list of alternatives: `catalysts=["x", ["y", "z"]]`. A reaction without catalysts needs none.

The direction is `"forward"` (`->`), `"reverse"` (`<-`) or `"both"` (`<->`). A reverse reaction uses up what is
written as its products. A two-way reaction can run either way.

Reactions are immutable. `r1.replace(catalysts="x")` gives a modified copy.

A `ReactionSystem` is a named list of reactions with a food set:

```python
system = ReactionSystem([r1, "r2 : c [a] -> x"], food="a, b, z")

len(system)                 # 2, the number of reactions
system["r2"]                # the reaction named r2
"r2" in system              # True
system.food                 # ('a', 'b', 'z')
system.reaction_names       # ['r1', 'r2']
system.molecules            # all molecules, sorted
for reaction in system:
    print(reaction)

system.add("r3 : x [c] <-> y")
system.remove("r3")
system.add_food("y")
smaller = system.subsystem(["r1"])      # r1, and the food items that it mentions
```

A system is true if it has at least one reaction, so `if catrenet.max_raf(system):` asks whether there is a RAF.
Two systems are equal if they have the same reactions and food items, in any order.

Stoichiometric coefficients, as in `2 a + b`, are kept and written to files, but all computations ignore them, as
in the CatReNet program.

---

## 5. Reading and writing files

```python
system = catrenet.read("network.crs")          # also network.crs.gz, and files in Wim's format
system = catrenet.parse(text)                  # from a string

system.write("copy.crs")                                   # full notation, arrows ->
system.write("copy.crs", notation="tabbed", arrow="=>")    # the other notations: "sparse", "tabbed"
text = system.to_string(notation="sparse")
```

The notation of a file is detected when it is read. The [file format](formats.md) is that of the CatReNet
program. A mistake in a file raises a `CRSFormatError`, which is a `ValueError` and has the number of the line:

```python
try:
    catrenet.read("network.crs")
except catrenet.CRSFormatError as error:
    print(error.line, error)        # 4 Line 4: Can't parse reaction: r2: a [b => c
```

`catrenet.check(system)` returns the warnings that the program writes to its Log tab: catalysts that are never
provided or produced, food items that are never used, and names such as `a+` and `a` that are probably meant to be
the same molecule.

---

## 6. Computations

All computations take a reaction system and leave it unchanged.

### Maximal RAF, CAF and pseudo-RAF

```python
raf = catrenet.max_raf(system)
caf = catrenet.max_caf(system)
pseudo = catrenet.max_pseudo_raf(system)
```

Each returns a reaction system, named `"Max RAF"`, `"Max CAF"` or `"Max Pseudo RAF"`, whose reactions are sorted
by name and whose food set consists of those food items that its reactions mention. The result is empty if there
is no such set. These three computations ignore inhibitors.

### Other subsystems

```python
catrenet.strictly_autocatalytic_max_raf(system)   # every reaction needs a catalyst that is not food
catrenet.core_raf(system)                         # the unique irreducible RAF, if there is one
catrenet.quotient_raf(system)                     # the Max RAF without the Max CAF, whose products become food
catrenet.trivial_cafs(system)                     # reactions that run on the food set alone
catrenet.trivial_rafs(system)                     # ... where the catalyst may be a product of the reaction
catrenet.remove_trivial_rafs(system)              # the system without its trivial RAFs
```

### Irreducible RAFs

```python
irafs = catrenet.min_irafs(system, runs=100)      # the smallest irreducible RAFs that the heuristic finds
iraf = catrenet.min_iraf(system)                  # the first of them
```

The heuristic removes the reactions of the Max RAF one at a time, in a random order, as long as a RAF remains, and
repeats this for `runs` orders. The random orders are those of the CatReNet program, so both find the same sets.

```python
raf = catrenet.min_raf_generating_element(system, "g")          # a minimal RAF that produces g
raf = catrenet.min_raf_generating_element(system, ["g", "c"])   # ... that produces g and c
```

### Inhibition

```python
system = catrenet.load_example("inhibitions-1")
#   r1 : a + b [x] => y
#   r2 : c + d [z] {y} => x + z

catrenet.u_raf(system).reaction_names                       # ['r1']
[u.reaction_names for u in catrenet.max_u_rafs(system)]     # [['r1'], ['r2']]
catrenet.mu_caf(system, seed=1).reaction_names              # ['r2']
```

- `u_raf` computes the Max RAF, removes the reactions that are inhibited by a food item or by a product of the
  Max RAF, and computes the Max RAF of what is left. This gives one uRAF and can miss others.
- `max_u_rafs` finds *all* maximal uRAFs, by computing the Max RAF for each subset of the inhibiting elements.
  With k inhibiting elements there are 2<sup>k</sup> subsets, so this is feasible when k is small.
  `catrenet.inhibiting_elements(system)` lists them.
- `mu_caf` computes one maximal uninhibited CAF. Reactions are tried in a random order, and different orders can
  give different results. `mu_caf_multiple(system, runs=10)` runs it several times and returns the different
  results with the number of times each was seen.

### Importance

```python
system = catrenet.load_example("example-02")
importance = catrenet.food_importance(system)        # [('0', 100.0), ('10', 100.0), ('1', 60.0), ...]
print(catrenet.format_food_importance(importance))   # Food importance: 0 100%, 10 100%, 1 60%, 01 40%, 11 40%

catrenet.reaction_importance(system)                 # [(Reaction('r3 : ...'), 50.0), ...]
catrenet.food_importance(system, catrenet.max_caf)   # importance for the Max CAF
```

The importance of a food item is the percentage by which the result of a computation gets smaller when the item
is removed from the food set. The importance of a reaction is the percentage by which the rest of the result gets
smaller when the reaction is removed.

### Spontaneous reactions

```python
catrenet.necessarily_spontaneous_in_raf(system)      # names of reactions that must first run uncatalyzed

result = catrenet.greedily_grow_max_caf_to_max_raf(system)
result.max_caf_size, result.max_raf_size, result.spontaneous_reactions
```

### Dependencies and stratification

```python
network = catrenet.reaction_dependencies(system)     # an edge r -> s, if s can't run without r
network.edge_labels()                                # ['r1 -> r2', 'r2 -> r3', ...]
print(catrenet.format_reaction_dependencies(network))

network = catrenet.molecule_dependencies(system)

for stratum in catrenet.stratify(system):            # in the order in which reactions can first run
    print(stratum.rank, [r.name for r in stratum.reactions], stratum.molecules)
print(catrenet.stratification_report(system))
```

### Computations by name

The computations that return a single system are also available by the names that the command-line tool of the
program uses for them:

```python
catrenet.ALGORITHMS             # {'coreRaf': core_raf, 'maxCaf': max_caf, ...}
catrenet.algorithm("maxRaf")(system)
```

---

## 7. Networks

The networks that the CatReNet program draws are available as graphs:

```python
network = catrenet.full_network(system)              # reactions, molecules, and the edges between them
network = catrenet.association_network(system)       # an edge r -> s, if r produces something that s uses
network = catrenet.network(system, "reactionPrecedence")   # any network, by name

for node in network.nodes:
    print(node.id, node.label, node.kind, node.food)       # kind: 'reaction', 'molecule' or 'and'
for edge in network.edges:
    print(edge.source, edge.target, edge.type)             # type: 'Reactant', 'Product', 'Catalyst', ...

network.write("network.gml")                         # for Cytoscape: File -> Import -> Network From File
network.write("network.xgmml")
graph = network.to_networkx()                        # a networkx.MultiDiGraph
```

The names of the networks are `fullNetwork`, `associationNetwork`, `reactantAssociationNetwork`,
`reactionDependencyNetwork`, `moleculeDependencyNetwork`, `reactionStratificationNetwork`,
`reactionRequiredMoleculesStratificationNetwork`, `reactionAllMoleculesStratificationNetwork` and
`reactionPrecendenceNetwork`.

The package does not lay out, draw or animate networks. Open the file in the CatReNet program for that, or use
networkx or Cytoscape.

---

## 8. The polymer model

Kauffman's binary polymer model consists of all polymers over an alphabet up to a maximal length, with a two-way
reaction for each way to join two polymers into one. The short polymers are food, and each polymer catalyzes a
random number of reactions.

```python
system = catrenet.polymer_model(alphabet_size=2, food_max_length=2, polymer_max_length=4,
                                mean_catalyzed=2.0, replicate=1)
system.header_line()     # PolymerModel_a2_k2_n4_m2_r1 has 40 two-way reactions on 6 food items
```

The replicate number seeds the random choices. The same parameters give the same system as in the CatReNet
program and its `polymer-tool`.

A typical experiment, the fraction of random systems that contain a RAF:

```python
for mean in (0.5, 1.0, 1.5, 2.0):
    systems = [catrenet.polymer_model(2, 2, 6, mean, replicate) for replicate in range(1, 51)]
    print(mean, sum(1 for system in systems if catrenet.max_raf(system)) / len(systems))
```

---

## 9. The command line

Installing the package provides the command `catrenet`:

```bash
catrenet compute -c maxRaf -i network.crs -o maxRAF.crs
```

```bash
catrenet analyze -a stratify -i network.crs
```

```bash
catrenet polymer -a 2 -k 2 -n 4-6 -m 1.0,1.5,2.0 -r 1-10 -o models
```

See [Command line](cli.md) for all commands and options.

---

## 10. Working with the CatReNet program

Files written by the package can be opened in the program, and files saved by the program can be read by the
package. Results of computations are the same in both. A typical way of working:

1. Explore a system in the program: draw the network, run the animations, find the computation that answers the
   question.
2. Run that computation on many systems in a script, for example on all files of a directory or on a range of
   polymer models.
3. Write the interesting results to `.crs` files and open them in the program to look at them.

[Compatibility](compatibility.md) lists what has been checked, and the few places where the two differ.

---

## 11. Citing

If you use this package in your research, please cite:

> Huson, D. H., Xavier, J. C., & Steel, M. A. (2024). *CatReNet: interactive analysis of (auto-)catalytic reaction
> networks.* **Bioinformatics**, 40(8), btae515. <https://doi.org/10.1093/bioinformatics/btae515>

The algorithms are described in the references that are listed in the
[README](https://github.com/husonlab/catrenet-py#references).
