import pytest

import catrenet
from catrenet import Direction, Reaction, ReactionSystem


def test_reaction_construction():
    reaction = Reaction("r1", "a + b", "c", catalysts=[["x", "y"], "z"], inhibitors="i, j")
    assert reaction.reactants == {"a", "b"}
    assert reaction.catalysts == "x&y,z"
    assert set(reaction.catalyst_alternatives) == {frozenset({"x", "y"}), frozenset({"z"})}
    assert reaction.catalyst_conjunctions == ["x&y", "z"]
    assert reaction.catalyst_elements == {"x", "y", "z"}
    assert reaction.inhibitors == {"i", "j"}
    assert reaction.molecules == {"a", "b", "c", "x", "y", "z", "i", "j"}
    assert reaction == Reaction("r1", ["b", "a"], ["c"], "x&y,z", ["j", "i"])
    assert hash(reaction) == hash(Reaction("r1", ["b", "a"], ["c"], "x&y,z", ["j", "i"]))
    assert reaction != reaction.replace(name="r2")


def test_catalyst_expressions():
    assert Reaction("r", "a", "b", "x | y * z").catalysts == "x,y&z"
    assert Reaction("r", "a", "b", "x y").catalysts == "x,y"
    grouped = Reaction("r", "a", "b", "(A,B)&(C,D)")
    assert grouped.catalyst_conjunctions == ["A&C", "A&D", "B&C", "B&D"]
    assert Reaction("r", "a", "b", "$").catalysts == ""
    with pytest.raises(ValueError):
        Reaction("r", "a", "b", "(x,y")
    with pytest.raises(ValueError):
        Reaction("r", "a", "b", "x&&y")


def test_can_run():
    reaction = Reaction("r", "a b", "c", "x&y,z", "i")
    assert reaction.can_run({"a", "b", "z"})
    assert reaction.can_run({"a", "b", "x", "y"})
    assert not reaction.can_run({"a", "b", "x"})
    assert not reaction.can_run({"a", "z"})
    assert reaction.is_inhibited_by({"i"}) and not reaction.is_inhibited_by({"a"})
    assert Reaction("r", "a", "b").can_run({"a"})

    reverse = Reaction("r", "a", "b", "x", direction="<-")
    assert reverse.can_run({"b", "x"}) and not reverse.can_run({"a", "x"})
    assert reverse.outputs == {"a"}
    both = Reaction("r", "a", "b", "x", direction=Direction.both)
    assert both.can_run({"b", "x"}) and both.can_run({"a", "x"})
    assert both.outputs == {"a", "b"}


def test_all_as_forward():
    forward = Reaction("r", "a", "b", "x")
    assert forward.all_as_forward() == [forward]
    reverse = Reaction("r", "a", "b", "x", direction="reverse", reactant_coefficients={"a": 2})
    (turned,) = reverse.all_as_forward()
    assert turned.reactants == {"b"} and turned.products == {"a"} and turned.direction is Direction.forward
    assert turned.product_coefficients == {"a": 2}
    plus, minus = Reaction("r", "a", "b", "x", direction="both").all_as_forward()
    assert (plus.name, minus.name) == ("r[+]", "r[-]")
    assert minus.reactants == {"b"} and minus.products == {"a"}


def test_reaction_system():
    system = ReactionSystem(["r1 : a [b] -> c", Reaction("r2", "c", "d", "a", direction="both")], "a, b, zz",
                            name="test")
    assert len(system) == 2 and system.size == 2 and bool(system)
    assert not ReactionSystem()
    assert "r1" in system and system["r1"] in system and "r3" not in system
    assert system.get("r3") is None
    assert [reaction.name for reaction in system] == ["r1", "r2"]
    assert system.molecules == ["a", "b", "c", "d", "zz"]
    assert system.mentioned_food() == ["a", "b"]
    assert system.number_of_two_way_reactions == 1 and system.number_of_one_way_reactions == 1
    assert system.header_line() == "test has 2 reactions (1 two-way and 1 one-way) on 3 food items"
    assert not system.has_inhibitors

    with pytest.raises(ValueError, match="same name"):
        system.add("r1 : a -> x")
    with pytest.raises(KeyError):
        system.remove("r9")

    copy = system.copy()
    copy.remove("r1")
    copy.remove_food("zz")
    assert len(system) == 2 and len(copy) == 1 and copy.food == ("a", "b")
    assert copy != system and system == system.copy()

    sub = system.subsystem(["r2"])
    assert sub.reaction_names == ["r2"] and sub.food == ("a",)
    assert system.without(["r2"]).reaction_names == ["r1"]

    system.replace(system["r1"].replace(catalysts=""))
    assert not system["r1"].is_catalyzed and system.reaction_names == ["r1", "r2"]


def test_food_is_kept_in_order_and_unique():
    system = ReactionSystem(food=["b", "a", "b", "$"])
    system.add_food("c a")
    assert system.food == ("b", "a", "c")
    assert system.sorted().food == ("a", "b", "c")


def test_doctest_example():
    system = catrenet.parse("Food: f1, f2\nr1 : f2 [f1,p3] -> p1\nr2 : p1 [f2] -> p2\nr3 : p2 [p1] -> p3\n")
    assert catrenet.max_raf(system).reaction_names == ["r1", "r2", "r3"]
