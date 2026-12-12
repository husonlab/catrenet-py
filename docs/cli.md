---
title: Command line
nav_order: 4
---

# Command line

Installing the package provides the command `catrenet`. It can also be run as `python -m catrenet`.

```
catrenet COMMAND [options]
```

| Command    |                                                                        |
|------------|------------------------------------------------------------------------|
| `compute`  | compute a Max RAF, Max CAF or another subsystem                        |
| `analyze`  | importance, dependencies, stratification and other reports             |
| `convert`  | rewrite a file in another notation, or import a file in Wim's format   |
| `info`     | describe a file and report warnings                                    |
| `network`  | export a network in GML or XGMML format, for Cytoscape                 |
| `polymer`  | generate systems using the binary polymer model                        |
| `examples` | list, show or copy the example files                                   |

`catrenet COMMAND -h` shows the options of a command, and `catrenet --version` the version.

Results are written to standard output, unless an output file is given. Messages, such as the number of reactions
that were read, are written to standard error.

## compute

`catrenet compute` is the `catrenet-tool` of the CatReNet program, with the same options.

| Option | Long form            | Meaning                                                                         |
|--------|----------------------|---------------------------------------------------------------------------------|
| `-c`   | `--compute`          | the computation to perform — **required**                                       |
| `-i`   | `--input`            | input file, `stdin` or `-` for standard input — **required**                    |
| `-o`   | `--output`           | output file, default `stdout`. A name that ends on `.gz` is compressed          |
| `-rn`  | `--reactionNotation` | output reaction notation: `full` (default), `sparse` or `tabbed`                |
| `-an`  | `--arrowNotation`    | output arrow notation: `UsesMinus` (default) or `UsesEquals`                    |
| `-r`   | `--runs`             | number of randomized runs for `iraf` and `minRafGeneratingElement`, default 100 |
| `-t`   | `--target`           | target molecule for `minRafGeneratingElement`, can be given several times       |
|        | `--seed`             | seed for the random order that `muCaf` uses                                     |
|        | `--importance`       | also report the importance of food items and reactions                          |
|        | `--no-coefficients`  | do not write stoichiometric coefficients                                        |

The computations are `coreRaf`, `maxCaf`, `maxPseudoRaf`, `maxRaf`, `iraf`, `minRafGeneratingElement`, `muCaf`,
`quotientRaf`, `nontrivialRafs`, `strictlyAutocatalyticMaxRaf`, `trivialCafs`, `trivialRafs`, `uRaf` and
`maxURafs`. Case is ignored. `iraf` and `maxURafs` can write several systems, each with its food line.

```bash
catrenet compute -c maxRaf -i network.crs -o maxRAF.crs
```

```bash
catrenet compute -c maxURafs -i network.crs -rn tabbed
```

```bash
catrenet compute -c minRafGeneratingElement -t C00022 -i network.crs
```

```bash
cat network.crs | catrenet compute -c maxCaf -i - | catrenet compute -c trivialCafs -i -
```

## analyze

Computations whose result is a report.

| Option | Long form    | Meaning                                                              |
|--------|--------------|----------------------------------------------------------------------|
| `-a`   | `--analysis` | the analysis to perform — **required**                               |
| `-i`   | `--input`    | input file — **required**                                            |
| `-o`   | `--output`   | output file, default `stdout`                                        |
| `-c`   | `--compute`  | the computation that importance is determined for, default `maxRaf`  |
| `-r`   | `--runs`     | number of runs for `muCafMultiple`, default 10                       |
|        | `--seed`     | seed for the random orders that `muCafMultiple` uses                 |

| Analysis                      |                                                                           |
|-------------------------------|---------------------------------------------------------------------------|
| `check`                       | things that are probably not intended, such as catalysts that are never produced |
| `foodImportance`              | the importance of each food item for the result of a computation          |
| `reactionImportance`          | the importance of each reaction                                           |
| `necessarilySpontaneousInRaf` | reactions of the Max RAF that must first run uncatalyzed                  |
| `greedilyGrowMaxCafToMaxRaf`  | grow the Max CAF to the Max RAF by making reactions spontaneous           |
| `muCafMultiple`               | run the MU CAF algorithm several times                                    |
| `reactionDependencies`        | dependencies between reactions                                            |
| `moleculeDependencies`        | dependencies between molecules                                            |
| `stratify`                    | rank reactions and molecules by the order in which they can first appear  |
| `inhibitingElements`          | the molecules whose subsets `maxURafs` looks at                           |

```bash
catrenet analyze -a reactionImportance -c maxPseudoRaf -i network.crs
```

## convert

Reads a file and writes it in the notation given by `-rn` and `-an`. Files in Wim's format are imported. Comments
are not kept.

```bash
catrenet convert -i network.crs -rn tabbed -o network-tabbed.crs
```

## info

```bash
catrenet info -i network.crs
```

Reports the number of reactions and food items, the notation of the file, and warnings.

## network

| Option | Long form  | Meaning                                                                           |
|--------|------------|-----------------------------------------------------------------------------------|
| `-i`   | `--input`  | input file — **required**                                                         |
| `-o`   | `--output` | output file, default `stdout`                                                     |
| `-t`   | `--type`   | the network, default `fullNetwork`                                                |
| `-f`   | `--format` | `gml` or `xgmml`. By default xgmml if the output file ends on `.xgmml`, else gml  |

The networks are `fullNetwork`, `associationNetwork`, `reactantAssociationNetwork`, `reactionDependencyNetwork`,
`moleculeDependencyNetwork`, `reactionStratificationNetwork`, `reactionRequiredMoleculesStratificationNetwork`,
`reactionAllMoleculesStratificationNetwork` and `reactionPrecendenceNetwork`. `Network` can be left out.

```bash
catrenet network -i network.crs -t association -o association.gml
```

## polymer

`catrenet polymer` is the `polymer-tool` of the CatReNet program, with the same options. All parameters can be
lists (`x,y,z`) or ranges (`x-z` or `x-z/step`). A file is written for each combination.

| Option | Long form            | Meaning                                                        |
|--------|----------------------|----------------------------------------------------------------|
| `-a`   | `--alphabetSize`     | alphabet size, default 2                                       |
| `-k`   | `--foodMaxLength`    | food molecule max length, default 2                            |
| `-n`   | `--polymerMaxLength` | polymer max length, default 4                                  |
| `-m`   | `--meanCatalyzed`    | mean number of catalyzed reactions per molecule, default 2.0   |
| `-r`   | `--replicate`        | the replicate number, default 1                                |
| `-o`   | `--output`           | output directory, or `stdout` (the default)                    |
| `-f`   | `--fileName`         | file name template, default `polymer_model_a%a_k%k_n%n_m%m_r%r.crs` |
| `-rn`, `-an` |                | output notation, as for `compute`                              |

```bash
catrenet polymer -a 2 -k 2 -n 4-6 -m 1.0,1.5,2.0 -r 1-10 -o models
```

## examples

```bash
catrenet examples
```

```bash
catrenet examples --show example-07
```

```bash
catrenet examples --copy my-examples
```
