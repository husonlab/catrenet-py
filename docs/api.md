---
title: Python API
nav_order: 3
---

# Python API

Everything listed here can be imported from `catrenet`. All functions have docstrings: `help(catrenet.max_raf)`.

## Model

### `Reaction(name, reactants=None, products=None, catalysts=None, inhibitors=None, direction="forward", reactant_coefficients=None, product_coefficients=None)`

An immutable reaction. Reactants, products and inhibitors are collections of names, or strings such as `"a + b"`.
The catalysts are an expression such as `"a,b&c"`, or a list of alternatives such as `["a", ["b", "c"]]`.
The direction is a `Direction`, or `"forward"`, `"reverse"`, `"both"`, `"->"`, `"<-"` or `"<->"`.

| Member | |
|---|---|
| `name`, `reactants`, `products`, `inhibitors`, `direction` | the parts of the reaction. The sets are frozensets |
| `catalysts` | the catalyst expression, empty if the reaction needs no catalyst |
| `catalyst_alternatives` | the catalysts as a tuple of sets of molecules that are needed together |
| `catalyst_conjunctions` | the same as sorted strings, such as `["a", "b&c"]` |
| `catalyst_elements` | all molecules that occur in the catalysts |
| `is_catalyzed` | does the reaction need a catalyst? |
| `molecules` | all molecules that the reaction mentions |
| `outputs` | what the reaction provides when it runs: products, reactants (reverse), or both (two-way) |
| `reactant_coefficients`, `product_coefficients` | coefficients other than 1, as dictionaries |
| `reactant_coefficient(m)`, `product_coefficient(m)`, `has_coefficients` | |
| `has_all_reactants(molecules, direction=None)` | are all reactants present, in the direction of the reaction? |
| `is_catalyzed_by(molecules)` | is one catalyst alternative present? True without catalysts |
| `is_inhibited_by(molecules)` | is an inhibitor present? |
| `can_run(molecules, direction=None)` | reactants and a catalyst are present. Inhibitors are ignored |
| `replace(**changes)` | a copy with some parts replaced |
| `all_as_forward()` | the reaction as one or two forward reactions, `r[+]` and `r[-]` for a two-way reaction |
| `Reaction.parse(line, tabbed=False)` | parses a line of a CRS file |
| `to_string(notation="full", arrow="->", coefficients=True)` | writes a line of a CRS file |

### `ReactionSystem(reactions=(), food=None, name=None)`

A catalytic reaction system. The reactions are `Reaction` objects or lines such as `"r1 : a [b] -> c"`. The food is
a collection of names, or a string such as `"a, b"`.

| Member | |
|---|---|
| `name` | the name of the system. Results are named after the computation |
| `reactions`, `food` | tuples, in the order given |
| `reaction_names`, `molecules` | lists |
| `comments` | the comment lines of the file that the system was read from |
| `len(system)`, `system.size` | the number of reactions |
| `system[name]`, `system.get(name)`, `name in system`, `iter(system)` | access to the reactions |
| `add(reaction)`, `remove(reaction)`, `replace(reaction)` | change the reactions |
| `add_food(food)`, `remove_food(food)` | change the food set |
| `mentioned_food(food=None)` | the food items that the reactions mention |
| `has_inhibitors`, `has_coefficients` | |
| `number_of_one_way_reactions`, `number_of_two_way_reactions` | |
| `header_line()` | such as `"Max RAF has 6 one-way reactions on 12 food items"` |
| `copy(name=None)`, `sorted()` | copies |
| `subsystem(reactions, name=None)`, `without(reactions, name=None)` | some of the reactions, and the food that they mention |
| `ReactionSystem.read(file)`, `ReactionSystem.parse(text)` | see `catrenet.read` and `catrenet.parse` |
| `write(file, ...)`, `to_string(...)` | see `catrenet.write` and `catrenet.to_string` |

`bool(system)` is true if the system has a reaction. `==` compares reactions and food as sets.

### `Direction`

`Direction.forward`, `Direction.reverse`, `Direction.both`.

## Files

| Function | |
|---|---|
| `read(file, notation=None)` | reads a CRS file. `file` is a name, an open text file, or `"-"` for standard input. Reads `.gz` files and Wim's format |
| `parse(text, notation=None, name=None)` | parses the text of a CRS file |
| `write(system, file, notation="full", arrow="->", coefficients=True, include_food=True)` | writes a CRS file. A name that ends on `.gz` is compressed |
| `to_string(system, notation="full", arrow="->", coefficients=True, include_food=True)` | the text of a CRS file |
| `detect_notation(lines)` | the notation and arrow of the lines of a file, or `None` |
| `CRSFormatError` | raised for a mistake in a file. A `ValueError` with the attributes `line` and `problem` |
| `load_example(name)`, `examples.names()`, `examples.path(name)` | the example files of the program |
| `check(system)` | warnings about a system, as a list of sentences |

More in `catrenet.formats`: `parse_reaction`, `format_reaction`, `split_terms`, `convert_wims_format`,
`is_wims_format`. More in `catrenet.validation`: `missing_catalysts`, `unused_food`, `names_that_differ_by_plus`.

## Computations

Functions that return a `ReactionSystem`:

| Function | Result |
|---|---|
| `max_raf(system)` | the maximal RAF [HSS15] |
| `max_caf(system)` | the maximal CAF [HSS15] |
| `max_pseudo_raf(system)` | the maximal pseudo-RAF [HSS15] |
| `strictly_autocatalytic_max_raf(system)` | the largest RAF in which every reaction needs a catalyst that is not food [HXS24] |
| `core_raf(system)` | the unique irreducible RAF, if there is one [SXH20] |
| `quotient_raf(system)` | the Max RAF without the Max CAF, whose products are added to the food [SXH20] |
| `trivial_cafs(system)` | the reactions that can run on the food set alone |
| `trivial_rafs(system)` | the same, where the catalyst may be a product of the reaction |
| `remove_trivial_rafs(system)` | the system without its trivial RAFs |
| `min_iraf(system, runs=100)` | a smallest irreducible RAF found by the heuristic [HXS24b] |
| `min_raf_generating_element(system, targets, runs=100)` | a minimal RAF that produces the targets |
| `mu_caf(system, seed=None)` | one maximal uninhibited CAF |
| `u_raf(system)` | one uninhibited RAF [HS16] |

Functions that return several systems:

| Function | Result |
|---|---|
| `min_irafs(system, runs=100)` | all smallest irreducible RAFs that the heuristic finds |
| `max_u_rafs(system, max_inhibiting_elements=None)` | all maximal uninhibited RAFs |
| `mu_caf_multiple(system, runs=10, seed=None)` | the different MU CAFs, as pairs of system and count |

Other functions:

| Function | Result |
|---|---|
| `food_importance(system, algorithm=max_raf, result=None)` | pairs of food item and importance in percent, most important first |
| `reaction_importance(system, algorithm=max_raf, result=None)` | pairs of reaction and importance in percent |
| `format_food_importance(importance)`, `format_reaction_importance(importance)` | a line, as the program reports it |
| `inhibiting_elements(system)` | the molecules whose subsets `max_u_rafs` looks at |
| `necessarily_spontaneous_in_raf(system)` | names of reactions of the Max RAF that must first run uncatalyzed |
| `greedily_grow_max_caf_to_max_raf(system)` | a `GreedyGrowResult` with `max_caf_size`, `max_raf_size` and `spontaneous_reactions` |
| `reaction_dependencies(system)`, `molecule_dependencies(system)` | a `Network` of dependencies [HXS24] |
| `format_reaction_dependencies(network)`, `format_molecule_dependencies(network)` | text, as the program lists it |
| `stratify(system)` | a list of `Stratum` with `rank`, `reactions` and `molecules` |
| `stratification_report(system)` | text, as the Stratify command of the program writes it |
| `closure(molecules, reactions)` | all molecules that can be made from the given ones. Catalysts are ignored |
| `algorithm(name)`, `ALGORITHMS` | the computations that return one system, by the names of the command-line tool |

## Networks

| Function | Network |
|---|---|
| `full_network(system, catalyst_edges=True)` | reactions and molecules |
| `association_network(system, use_catalysts=True)` | reactions, with an edge if one produces what another uses |
| `reactant_association_network(system)` | the same, for reactants only |
| `precedence_network(system)` | reactions, with an edge if one is needed to produce a reactant of another |
| `stratification_network(system, details="reactions")` | reactions by stratum. `details`: `"reactions"`, `"required_molecules"`, `"all_molecules"` |
| `reaction_dependencies(system)`, `molecule_dependencies(system)` | the dependency networks |
| `network(system, type="fullNetwork")` | any of them, by the name that the program uses |

### `Network`

| Member | |
|---|---|
| `name` | |
| `nodes` | a list of `Node(id, label, kind, food)`. `kind` is `"reaction"`, `"molecule"` or `"and"` |
| `edges` | a list of `Edge(source, target, type)`. `source` and `target` are node ids |
| `node(id)`, `in_degree(node)`, `out_degree(node)`, `has_edge(source, target)`, `edge_type(source, target)` | |
| `edge_labels()` | sorted strings such as `"r1 -> r2"` |
| `to_gml()`, `to_xgmml()`, `write(file, format=None)` | export |
| `to_networkx()` | a `networkx.MultiDiGraph` |

Edge types: `Reactant`, `Product`, `ReactantReversible`, `ProductReversible`, `Catalyst`, `Inhibitor` and
`Association`.

## Polymer model

`polymer_model(alphabet_size=2, food_max_length=2, polymer_max_length=4, mean_catalyzed=2.0, replicate=1)` returns
a `ReactionSystem`. `catrenet.polymer.check_parameters(...)` says what is wrong with parameters, if anything.

## References

The references are listed in the [README](https://github.com/husonlab/catrenet-py#references).
