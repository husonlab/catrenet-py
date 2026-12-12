---
title: The CRS file format
nav_order: 2
---

# The CRS file format

The package reads and writes the plain-text `.crs` files of the CatReNet program. A file lists a food set and
one reaction per line:

```
# a small example
Food: f1, f2

r1 : f2 [f1,p3] -> p1
r2 : p1 [f2] -> p2
r3 : p2 [p1] -> p3
```

## Food set

A line that starts with `Food:` or `FoodSet:` lists food items, separated by commas or white space. The list can
be continued on the following lines, up to the next reaction. The food set may stand before or after the
reactions, and there can be several food lines.

```
Food: a, b, c
```

A first or last line that starts with `F:` is also read as the food set, but not if both the first and the last
line do. A line that contains an arrow is always a reaction, also one that is named `Food` or `F`.

## Reactions

```
name : reactants [catalysts] {inhibitors} -> products
```

- **name** — the name of the reaction, followed by a colon. Names must be unique. A reaction without a name is
  given the name `r1`, `r2`, ..., skipping names that are in use.
- **reactants** and **products** — molecules, separated by `+` or white space. A whole number in front of a
  molecule is its stoichiometric coefficient, as in `2 a + b`. Coefficients are kept, but computations ignore them.
- **catalysts** — in square brackets. Without brackets, or with empty brackets, the reaction needs no catalyst.
- **inhibitors** — in curly braces, separated by commas or white space. This part is optional.

Catalysts and inhibitors must be given before the arrow.

### Arrows

| Arrow          | Direction                         |
|----------------|-----------------------------------|
| `->` or `=>`   | forward                           |
| `<-` or `<=`   | reverse                           |
| `<->` or `<=>` | two-way                           |

### Catalysts

- Alternatives are separated by a comma, white space or `|`: `[a, b]` means *a* or *b*.
- Catalysts that are needed together are joined by `&` or `*`: `[a & b]` means *a* and *b*.
- *And* binds more tightly than *or*, and parentheses group: `[(a, b) & c, d]` means *a* or *b*, together with *c*,
  or *d* alone.

### Molecule names

Names must not contain white space, commas, brackets, braces or arrows.

- A name may end in `+`, as in `H+`, `NAD+` or `Ca++`. A `+` at the end of a name belongs to the name, so put a
  space on both sides of a `+` that separates two molecules: `NAD+ + H+ [E] -> NADH`. Without spaces, `a+b` means
  the two molecules `a` and `b`, whereas `a+ b` means `a+` and `b`.
- A name may contain a colon, as in `C16:0`. A reaction whose first molecule has such a name must be given a name,
  because the first colon in a reaction ends the name of the reaction.

## Comments and other lines

Lines that start with `#` are comments. Blank lines and a line `Reactions:` are ignored. When a file is read, its
comments are available as `system.comments`. They are not written back by `system.write()`.

## Notations

The program and the package write files in one of three notations, with either kind of arrow. All are read.

**Full** — catalysts and inhibitors are separated by commas:

```
Food: a, b, c

r1 : a + b [c,d&e] {x,y} -> f
```

**Sparse** — separated by spaces:

```
Food: a b c

r1 : a + b [c d&e] {x y} -> f
```

**Tabbed** — name, reaction, catalysts and inhibitors in columns that are separated by tabs. The last two columns
can be left out:

```
Food: a b c

r1	a + b -> f	c,d&e	x y
```

The notation of a file is detected from its content: a file whose reactions have square brackets is in full
notation if it contains commas, and in sparse notation otherwise. A file without square brackets that contains
tabs is in tabbed notation.

In Python, the notation is chosen by `notation="full"`, `"sparse"` or `"tabbed"`, and the arrow by `arrow="->"` or
`"=>"`. On the command line these are `-rn full|sparse|tabbed` and `-an UsesMinus|UsesEquals`.

## Compressed files

A file whose name ends on `.gz` is decompressed when it is read and compressed when it is written.

## Wim's format

Files in the format of Wim Hordijk's programs are imported. Such a file starts with `<meta-data>` and has the
sections `<meta-data>`, `<molecules>`, `<food set>` and `<reactions>`:

```
<meta-data>
nrMolecules = 3
nrFoodSet = 2
nrReactions = 2
<molecules>
a
b
ab
<food set>
0;a
1;b
<reactions>
r1: a + b [ab] -> ab
r2: ab [a] -> a + b
```

The numbers that are given in the meta data are checked. `catrenet convert -i file -o file.crs` converts such a
file into a CRS file.

## Networks

Networks are written in GML format, as by *File → Export → Network in GML Format* of the program, or in XGMML
format. Both can be imported into Cytoscape.
