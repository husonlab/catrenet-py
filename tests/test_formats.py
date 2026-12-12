import gzip
import io
import os

import pytest

import catrenet
from catrenet import CRSFormatError, Direction, Reaction, ReactionSystem, formats

GOLDEN = os.path.join(os.path.dirname(os.path.abspath(__file__)), "golden")

EXAMPLE = """
Food: f1, f2

r1 : f2 [f1,p3] => p1
r2 : p1 [f2] => p2
r3 : p2 [p1] => p3
"""


def _java_set(items):
    return "[" + ", ".join(sorted(items)) + "]"


def _java_map(items):
    return "{" + ", ".join("%s=%d" % pair for pair in sorted(items.items())) + "}"


def test_parser_and_writer_agree_with_catrenet():
    """Tricky inputs are parsed, reported as wrong, and written as CatReNet 1.1.5 does."""
    with open(os.path.join(GOLDEN, "parser", "cases.txt"), encoding="utf-8") as stream:
        cases = stream.read().rstrip("\n").split("\n=====\n")
    out = []
    for number, text in enumerate(cases, start=1):
        out.append("### case %d" % number)
        detected = formats.detect_notation(text.split("\n"))
        out.append("notation " + ("null" if detected is None else "%s %s" % (
            detected[0].capitalize(), "UsesEquals" if detected[1] == "=>" else "UsesMinus")))
        try:
            system = catrenet.parse(text)
        except CRSFormatError as ex:
            out.append("ERROR " + str(ex))
            continue
        out.append("food " + " ".join(sorted(system.food)))
        for r in system:
            out.append(" | ".join([r.name, _java_set(r.reactants), _java_set(r.products), r.catalysts,
                                   _java_set(r.inhibitors), r.direction.name, _java_map(r.reactant_coefficients),
                                   _java_map(r.product_coefficients)]))
        for notation in ("Full", "Sparse", "Tabbed"):
            for arrow in ("UsesEquals", "UsesMinus"):
                out.append("--- %s %s" % (notation, arrow))
                if len(system):
                    out.extend(formats.to_string(system, notation, arrow, coefficients=False,
                                                 include_food=False).rstrip("\n").split("\n"))
    with open(os.path.join(GOLDEN, "parser", "expected.txt"), encoding="utf-8") as stream:
        assert out == stream.read().rstrip("\n").split("\n")


def test_parse():
    system = catrenet.parse(EXAMPLE, name="example")
    assert system.name == "example"
    assert system.food == ("f1", "f2")
    assert system.reaction_names == ["r1", "r2", "r3"]
    r1 = system["r1"]
    assert r1.reactants == {"f2"} and r1.products == {"p1"}
    assert r1.catalysts == "f1,p3"
    assert r1.catalyst_alternatives == (frozenset({"f1"}), frozenset({"p3"}))
    assert r1.direction is Direction.forward


def test_error_has_line_number():
    with pytest.raises(CRSFormatError) as info:
        catrenet.parse("Food: a\n\nr1: a [b] -> c\nr2: a [b -> c\n")
    assert info.value.line == 4
    assert str(info.value).startswith("Line 4: Can't parse reaction")
    assert isinstance(info.value, ValueError)


@pytest.mark.parametrize("notation", ["full", "sparse", "tabbed"])
@pytest.mark.parametrize("arrow", ["->", "=>"])
@pytest.mark.parametrize("example", catrenet.examples.names())
def test_round_trip(example, notation, arrow):
    system = catrenet.load_example(example)
    text = system.to_string(notation=notation, arrow=arrow)
    again = catrenet.parse(text)
    assert again == system
    assert again.reaction_names == system.reaction_names
    assert again.to_string(notation=notation, arrow=arrow) == text


def test_coefficients_are_kept():
    system = catrenet.parse("Food: a b c\nr1 : 2 a + 3 b [c] -> 2 d\n")
    r1 = system["r1"]
    assert r1.reactant_coefficients == {"a": 2, "b": 3} and r1.product_coefficients == {"d": 2}
    assert system.has_coefficients
    assert "r1 : 2 a + 3 b [c] -> 2 d" in system.to_string()
    assert "r1 : a + b [c] -> d" in system.to_string(coefficients=False)
    assert catrenet.parse(system.to_string()) == system


def test_names_with_plus_and_colon():
    system = catrenet.parse("r1: NAD+ + H+ [C16:0] -> NADH\nFood: NAD+, H+, C16:0\n")
    assert system["r1"].reactants == {"NAD+", "H+"}
    assert system["r1"].catalysts == "C16:0"
    assert system.food == ("NAD+", "H+", "C16:0")
    assert catrenet.parse(system.to_string()) == system


def test_no_catalyst():
    system = catrenet.parse("Food: a\nr1 : a -> b\nr2 : a [] -> c\nr3 : a [$] -> d\n")
    assert all(not reaction.is_catalyzed for reaction in system)
    assert "$" not in system.food
    assert system.to_string() == "Food: a\n\nr1 : a -> b\nr2 : a -> c\nr3 : a -> d\n"
    assert len(catrenet.max_caf(system)) == 3


def test_read_and_write_files(tmp_path):
    system = catrenet.load_example("example-07")
    for name in ("x.crs", "x.crs.gz"):
        path = str(tmp_path / name)
        system.write(path, notation="tabbed", arrow="=>")
        again = catrenet.read(path)
        assert again == system and again.name == "x"
    with gzip.open(str(tmp_path / "x.crs.gz"), "rt") as stream:
        assert stream.read() == system.to_string(notation="tabbed", arrow="=>")
    buffer = io.StringIO()
    catrenet.write(system, buffer)
    assert catrenet.read(io.StringIO(buffer.getvalue())) == system


def test_comments_and_byte_order_mark():
    system = catrenet.parse("﻿# first\nFood: a\n# second\nr1: a [a] -> b\n")
    assert system.comments == "# first\n# second"
    assert system.food == ("a",)


def test_crlf_line_ends():
    system = catrenet.parse("Food: a\r\n\r\nr1: a [a] -> b\r\n")
    assert system.food == ("a",) and system["r1"].products == {"b"}


WIM = """<meta-data>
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
r1: a + b [ab] -> ab\t0.5
r2: ab [a] -> a + b\t1.0
"""


def test_wims_format(tmp_path):
    path = str(tmp_path / "wim.txt")
    with open(path, "w") as stream:
        stream.write(WIM)
    assert formats.is_wims_format(path)
    system = catrenet.read(path)
    assert system.food == ("a", "b")
    assert system.reaction_names == ["r1", "r2"]
    assert system["r1"].catalysts == "ab"
    assert "# Imported from file: wim.txt" in system.comments
    assert catrenet.parse(WIM) == system

    with pytest.raises(CRSFormatError, match="Expected nrReactions=3 reactions, found 2"):
        catrenet.parse(WIM.replace("nrReactions = 2", "nrReactions = 3"))


def test_unknown_notation():
    system = ReactionSystem(["r1 : a [b] -> c"], "a b")
    with pytest.raises(ValueError):
        system.to_string(notation="dense")
    with pytest.raises(ValueError):
        system.to_string(arrow="~>")
    assert system.to_string(arrow="UsesEquals") == system.to_string(arrow="=>")


def test_reaction_to_string():
    reaction = Reaction("r1", ["a", "b"], ["c"], "x,y&z", ["i", "j"], "both")
    assert reaction.to_string() == "r1 : a + b [x,y&z] {i,j} <-> c"
    assert reaction.to_string("sparse", "=>") == "r1 : a + b [x y&z] {i j} <=> c"
    assert reaction.to_string("tabbed") == "r1\ta + b <-> c\tx,y&z\ti j"
    assert Reaction.parse(reaction.to_string()) == reaction
    assert Reaction.parse(reaction.to_string("tabbed"), tabbed=True) == reaction
