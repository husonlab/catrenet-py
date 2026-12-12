# catrenet

**Algorithms for (auto-)catalytic reaction networks, in Python.**

`catrenet` is the Python companion of [CatReNet](https://github.com/husonlab/catrenet), the interactive program
for working with catalytic reaction systems (CRS). It provides the algorithms of the program — maximal RAFs, CAFs and
pseudo-RAFs, irreducible RAFs, uninhibited RAFs, importance, dependencies, stratification, the polymer model and
more — and it reads and writes the same files. So you can explore a system in the program, analyse a thousand
systems in a script, and move between the two.

- The same algorithms: results are checked against those of CatReNet 1.1.5, see [Compatibility](https://github.com/husonlab/catrenet-py/blob/main/docs/compatibility.md).
- The same files: `.crs` files in full, sparse and tabbed notation, with either kind of arrow, also compressed.
- A Python API and a command line, `catrenet`, that takes the options of the `catrenet-tool` and the `polymer-tool`
  of the program.
- Pure Python, no dependencies, Python 3.9 or later.

## Installation

```bash
pip install catrenet
```

## Getting started

A catalytic reaction system consists of a food set and reactions. A reaction is written as
`name : reactants [catalysts] {inhibitors} -> products`:

```python
import catrenet

system = catrenet.parse("""
Food: f1, f2

r1 : f2 [f1,p3] -> p1
r2 : p1 [f2] -> p2
r3 : p2 [p1] -> p3
""")

raf = catrenet.max_raf(system)
print(raf.header_line())        # Max RAF has 3 one-way reactions on 2 food items
print(raf.reaction_names)       # ['r1', 'r2', 'r3']
print(raf)                      # the Max RAF, as the text of a CRS file
```

Read a file, compute, and write the result, to be opened in CatReNet:

```python
system = catrenet.read("my-network.crs")
catrenet.max_raf(system).write("my-network-maxRAF.crs")
```

The example files of the program are included:

```python
system = catrenet.load_example("prokaryotic-network")    # 6039 reactions, 68 food items
len(catrenet.max_raf(system))                            # 1357
catrenet.food_importance(system)[:3]                     # the three most important food items
```

The same from the command line:

```bash
catrenet compute -c maxRaf -i my-network.crs -o my-network-maxRAF.crs
```

```bash
catrenet analyze -a foodImportance -i my-network.crs
```

## What is in the package

| In the CatReNet program                  | Python                                         | `catrenet compute -c` / `analyze -a` |
|------------------------------------------|------------------------------------------------|--------------------------------------|
| Max RAF                                  | `max_raf(system)`                              | `maxRaf`                             |
| Max CAF                                  | `max_caf(system)`                              | `maxCaf`                             |
| Max Pseudo RAF                           | `max_pseudo_raf(system)`                       | `maxPseudoRaf`                       |
| Strictly Autocatalytic Max RAF           | `strictly_autocatalytic_max_raf(system)`       | `strictlyAutocatalyticMaxRaf`        |
| Min RAF Generating Given Element         | `min_raf_generating_element(system, targets)`  | `minRafGeneratingElement -t x`       |
| Core RAF                                 | `core_raf(system)`                             | `coreRaf`                            |
| Quotient RAF                             | `quotient_raf(system)`                         | `quotientRaf`                        |
| Min iRAF Heuristic                       | `min_iraf(system)`, `min_irafs(system)`        | `iraf`                               |
| Trivial CAFs                             | `trivial_cafs(system)`                         | `trivialCafs`                        |
| Trivial RAFs                             | `trivial_rafs(system)`                         | `trivialRafs`                        |
| Remove Trivial RAFs                      | `remove_trivial_rafs(system)`                  | `nontrivialRafs`                     |
| MU CAF                                   | `mu_caf(system)`                               | `muCaf`                              |
| Run MU CAF Multiple Times                | `mu_caf_multiple(system, runs)`                | `muCafMultiple`                      |
| U RAF                                    | `u_raf(system)`                                | `uRaf`                               |
| All Maximal U RAFs                       | `max_u_rafs(system)`                           | `maxURafs`                           |
| Compute Importance                       | `food_importance`, `reaction_importance`       | `foodImportance`, `reactionImportance` |
| Determine Necessarily Spontaneous in RAF | `necessarily_spontaneous_in_raf(system)`       | `necessarilySpontaneousInRaf`        |
| Greedily Grow MaxCAF to MaxRAF           | `greedily_grow_max_caf_to_max_raf(system)`     | `greedilyGrowMaxCafToMaxRaf`         |
| Compute Reaction Dependencies            | `reaction_dependencies(system)`                | `reactionDependencies`               |
| Compute Molecule Dependencies            | `molecule_dependencies(system)`                | `moleculeDependencies`               |
| Stratify Reactions and Molecules         | `stratify(system)`, `stratification_report`    | `stratify`                           |
| New Polymer Model                        | `polymer_model(a, k, n, m, r)`                 | `catrenet polymer`                   |
| Export Network in GML Format             | `full_network(system).write("network.gml")`    | `catrenet network`                   |
| Warnings about the input                 | `check(system)`                                | `check`, `catrenet info`             |

The networks that the program draws — the full network, the association networks, the dependency networks, the
stratification networks and the precedence network — are available as graphs, and can be written in GML or XGMML
format for Cytoscape, or converted to [networkx](https://networkx.org). The package does not draw or animate
networks: that is what the program is for.

## Documentation

- [User guide](https://github.com/husonlab/catrenet-py/blob/main/docs/index.md)
- [The CRS file format](https://github.com/husonlab/catrenet-py/blob/main/docs/formats.md)
- [Python API](https://github.com/husonlab/catrenet-py/blob/main/docs/api.md)
- [Command line](https://github.com/husonlab/catrenet-py/blob/main/docs/cli.md)
- [Compatibility with the CatReNet program](https://github.com/husonlab/catrenet-py/blob/main/docs/compatibility.md)
- [Release notes](https://github.com/husonlab/catrenet-py/blob/main/release-notes/v0.1.0.md)
- [Publishing a release](https://github.com/husonlab/catrenet-py/blob/main/docs/publishing.md) (for maintainers)

## Development

```bash
git clone https://github.com/husonlab/catrenet-py.git
```

```bash
cd catrenet-py && pip install -e ".[test]" && pytest
```

The tests compare the results of all algorithms, on all example files, with results that were computed by the
CatReNet program. These are kept in `tests/golden`.

## Citing

If you use this package in your research, please cite the CatReNet paper:

> Huson, D. H., Xavier, J. C., & Steel, M. A. (2024). *CatReNet: interactive analysis of (auto-)catalytic reaction
> networks.* **Bioinformatics**, 40(8), btae515. <https://doi.org/10.1093/bioinformatics/btae515>

## References

- **[HSS15]** Hordijk, W., Smith, J.I. and Steel, M.A. (2015).
  [Algorithms for detecting and analysing autocatalytic sets](https://almob.biomedcentral.com/articles/10.1186/s13015-015-0042-8).
  Algorithms for Molecular Biology 10: 15.
- **[HS16]** Hordijk, W. and Steel, M.A. (2016). Autocatalytic sets in polymer networks with variable catalysis
  distributions. J. Math. Chem., 54(10): 1997-2021.
- **[SXH20]** Steel, M., Xavier, J.C. and Huson, D.H. (2020).
  [The structure of autocatalytic networks, with application to early biochemistry](https://royalsocietypublishing.org/doi/10.1098/rsif.2020.0488).
  J. Royal Society Interface, 17: 20200488.
- **[XHKSM20]** Xavier, J.C., Hordijk, W., Kauffman, S., Steel, M. and Martin, W.F. (2020).
  [Autocatalytic chemical networks at the origin of metabolism](https://royalsocietypublishing.org/doi/10.1098/rspb.2019.2377).
  Proc. Roy. Soc. B. 287: 20192377.
- **[H23]** Hordijk, W. (2023). [A concise and formal definition of RAF sets and the RAF algorithm](https://arxiv.org/abs/2303.01809),
  arXiv:2303.01809.
- **[HXS24]** Huson, D.H., Xavier, J.C. and Steel, M.A. (2024). Self-generating autocatalytic networks: structural
  results, algorithms, and their relevance to early biochemistry. J. Royal Society Interface, 21(214): 20230732.
  <https://doi.org/10.1098/rsif.2023.0732>
- **[HXS24b]** Huson, D.H., Xavier, J.C. and Steel, M.A. (2024). CatReNet: interactive analysis of (auto-)catalytic
  reaction networks. Bioinformatics, 40(8): btae515. <https://doi.org/10.1093/bioinformatics/btae515>

## License

GPL-3.0-or-later, as the CatReNet program. See [LICENSE](LICENSE).
