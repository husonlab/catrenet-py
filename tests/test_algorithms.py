import random

import pytest

import catrenet
from catrenet import Reaction, ReactionSystem


def names(system):
    return system.reaction_names


def test_example_00():
    # 6 reactions, 3 food items; has a maxRAF of size 3 and no maxCAF
    system = catrenet.load_example("example-00")
    raf = catrenet.max_raf(system)
    assert len(raf) == 3 and raf.name == "Max RAF"
    assert not catrenet.max_caf(system)
    assert catrenet.max_caf(system).food == ()


def test_example_01():
    # maxCAF none, maxRAF size 6, max-pRAF size 6
    system = catrenet.load_example("example-01")
    assert len(catrenet.max_raf(system)) == 6
    assert len(catrenet.max_pseudo_raf(system)) == 6
    assert len(catrenet.max_caf(system)) == 0


def test_example_09():
    # maxRAF of size 4 (an irreducible RAF), a pseudo-RAF containing everything, and no CAF
    system = catrenet.load_example("example-09")
    assert names(catrenet.max_raf(system)) == ["r1", "r2", "r3", "r4"]
    assert len(catrenet.max_pseudo_raf(system)) == len(system)
    assert not catrenet.max_caf(system)
    assert names(catrenet.core_raf(system)) == ["r1", "r2", "r3", "r4"]
    assert names(catrenet.min_iraf(system)) == ["r1", "r2", "r3", "r4"]


def test_raf_contains_caf_and_is_contained_in_pseudo_raf():
    for example in catrenet.examples.names():
        system = catrenet.load_example(example)
        caf = set(names(catrenet.max_caf(system)))
        raf = set(names(catrenet.max_raf(system)))
        pseudo = set(names(catrenet.max_pseudo_raf(system)))
        assert caf <= raf <= pseudo <= set(system.reaction_names)


def test_max_raf_is_a_fixed_point():
    system = catrenet.load_example("prokaryotic-network")
    raf = catrenet.max_raf(system)
    assert len(system) == 6039 and len(raf) > 0
    assert catrenet.max_raf(raf) == raf
    molecules = catrenet.closure(raf.food, raf.reactions)
    assert all(reaction.can_run(molecules) for reaction in raf)


def test_results_do_not_change_the_input():
    system = catrenet.load_example("example-05")
    before = system.to_string()
    for function in catrenet.ALGORITHMS.values():
        if function is catrenet.min_raf_generating_element:
            continue
        function(system)
    assert system.to_string() == before


def test_inhibition():
    system = catrenet.load_example("inhibitions-1")
    assert system.has_inhibitors
    assert names(catrenet.max_raf(system)) == ["r1", "r2"]  # inhibitions are ignored
    assert names(catrenet.u_raf(system)) == ["r1"]
    u_rafs = catrenet.max_u_rafs(system)
    assert [names(u) for u in u_rafs] == [["r1"], ["r2"]]
    assert catrenet.inhibiting_elements(system) == ["y"]
    with pytest.raises(ValueError):
        catrenet.max_u_rafs(system, max_inhibiting_elements=0)


def test_max_u_rafs_example():
    u_rafs = catrenet.max_u_rafs(catrenet.load_example("uRAF-example"))
    assert sorted(names(u) for u in u_rafs) == [["r0", "rA1", "rA2"], ["r0", "rB1"]]
    for u in u_rafs:  # no reaction is inhibited by food or by a product
        present = catrenet.closure(u.food, u.reactions)
        assert not any(reaction.is_inhibited_by(present) for reaction in u)


def test_reaction_inhibited_by_food_is_in_no_u_raf():
    system = ReactionSystem(["r1 : a [a] {b} -> c", "r2 : a [a] -> d"], "a b")
    assert [names(u) for u in catrenet.max_u_rafs(system)] == [["r2"]]
    assert catrenet.inhibiting_elements(system) == []


def test_mu_caf():
    system = catrenet.load_example("inhibitions-1")
    for seed in range(10):
        result = catrenet.mu_caf(system, seed)
        assert result.name == "MU CAF" and len(result) >= 1
        assert catrenet.mu_caf(system, seed) == result
        present = catrenet.closure(result.food, result.reactions)
        assert not any(reaction.is_inhibited_by(present) for reaction in result)
    runs = catrenet.mu_caf_multiple(system, runs=20, seed=1)
    assert sum(count for _, count in runs) == 20
    assert {tuple(sorted(names(result))) for result, _ in runs} == {("r1",), ("r2",)}
    assert catrenet.mu_caf(system, random.Random(3)) == catrenet.mu_caf(system, 3)


def test_trivial():
    system = ReactionSystem(["r1 : a [b] -> c", "r2 : a [c] -> c", "r3 : c [a] -> d", "r4 : a -> e"], "a b")
    assert names(catrenet.trivial_cafs(system)) == ["r1", "r4"]
    assert names(catrenet.trivial_rafs(system)) == ["r1", "r2", "r4"]
    assert names(catrenet.remove_trivial_rafs(system)) == ["r3"]
    assert catrenet.trivial_cafs(system).name == "trivial CAFs"


def test_strictly_autocatalytic():
    system = ReactionSystem(["r1 : a [b] -> c", "r2 : a [c,b] -> d", "r3 : a [d] -> c"], "a b")
    assert names(catrenet.max_raf(system)) == ["r1", "r2", "r3"]
    result = catrenet.strictly_autocatalytic_max_raf(system)
    assert names(result) == ["r2", "r3"]
    assert result["r2"].catalysts == "c,b"  # the reactions are reported as they were given


def test_quotient_raf():
    system = ReactionSystem(["r1 : a [b] -> c", "r2 : c [d] -> d"], "a b")
    assert names(catrenet.max_caf(system)) == ["r1"]
    quotient = catrenet.quotient_raf(system)
    assert names(quotient) == ["r2"]
    assert quotient.food == ("a", "b", "c")


def test_importance():
    system = catrenet.load_example("example-09")
    assert catrenet.food_importance(system) == [(food, 100.0) for food in ("f1", "f2", "f3", "f4", "f5")]
    importance = catrenet.reaction_importance(system, catrenet.max_pseudo_raf)
    assert catrenet.format_reaction_importance(importance) == \
        "Reaction importance: r2 100%, r3 100%, r4 100%, r6 33%, r7 33%"
    assert catrenet.food_importance(system, catrenet.max_caf) == []


def test_min_irafs():
    system = catrenet.load_example("example-03")
    irafs = catrenet.min_irafs(system)
    assert len(irafs) >= 2 and len({len(iraf) for iraf in irafs}) == 1
    for iraf in irafs:
        assert iraf.name == "iRAF"
        assert catrenet.max_raf(iraf) == iraf  # it is a RAF
        for reaction in iraf:  # and irreducible
            assert not catrenet.max_raf(iraf.without([reaction]))
    assert catrenet.min_irafs(system, runs=5)[0] == catrenet.min_iraf(system, runs=5)
    empty = catrenet.min_irafs(ReactionSystem(["r1 : a [x] -> b"], "a"))
    assert len(empty) == 1 and not empty[0]


def test_min_raf_generating_element():
    system = catrenet.load_example("example-09")
    result = catrenet.min_raf_generating_element(system, "g")
    assert names(result) == ["r1", "r2", "r3", "r4"]
    assert result.name == "Min RAF Generating Element 'g'"
    assert result["r1"] == system["r1"]
    with pytest.raises(ValueError, match="food set"):
        catrenet.min_raf_generating_element(system, "f1")
    with pytest.raises(ValueError, match="no targets"):
        catrenet.min_raf_generating_element(system, [])
    assert not catrenet.min_raf_generating_element(system, "h")  # h is not produced by the Max RAF


def test_spontaneous():
    assert catrenet.necessarily_spontaneous_in_raf(catrenet.load_example("example-09")) == ["r1", "r2"]
    assert catrenet.necessarily_spontaneous_in_raf(catrenet.load_example("example-00")) == ["r2"]

    system = catrenet.load_example("example-01")
    result = catrenet.greedily_grow_max_caf_to_max_raf(system)
    assert result.max_caf_size == 0 and result.max_raf_size == 6
    assert len(result.spontaneous_reactions) >= 1
    assert "required %d reactions to be spontaneous" % len(result.spontaneous_reactions) in str(result)
    # making these reactions spontaneous makes the Max CAF the Max RAF
    raf = catrenet.max_raf(system)
    for name in result.spontaneous_reactions:
        raf.replace(raf[name].replace(catalysts="", inhibitors=()))
    assert len(catrenet.max_caf(raf)) == 6

    caf = catrenet.load_example("how-to-build-a-house-maxCAF")
    assert str(catrenet.greedily_grow_max_caf_to_max_raf(caf)).endswith("because MaxCAF=MaxRAF")
    assert catrenet.necessarily_spontaneous_in_raf(caf) == []


def test_stratify():
    system = catrenet.load_example("example-09")
    strata = catrenet.stratify(system)
    assert [stratum.rank for stratum in strata] == [1, 2, 3, 4]
    assert [[r.name for r in stratum.reactions] for stratum in strata] == [["r1"], ["r2"], ["r3"], ["r4", "r5"]]
    assert strata[3].molecules == ["d", "g"]
    assert "Unmentioned reactions: 2" in catrenet.stratification_report(system)


def test_dependencies():
    system = catrenet.load_example("example-09")
    reactions = catrenet.reaction_dependencies(system)
    assert reactions.edge_labels() == ["r1 -> r2", "r2 -> r3", "r3 -> r4", "r3 -> r5"]
    assert catrenet.format_reaction_dependencies(reactions).startswith("# Earliest reactions (1):\nr1\n")
    molecules = catrenet.molecule_dependencies(system)
    assert len(molecules.nodes) == 5 and len(molecules.edges) == 9
    assert catrenet.format_molecule_dependencies(molecules).startswith("# Molecule dependencies (9):\na -> b\n")


def test_algorithm_by_name():
    assert catrenet.algorithm("maxRaf") is catrenet.max_raf
    assert catrenet.algorithm("MAXRAF") is catrenet.max_raf
    assert set(catrenet.ALGORITHMS) == {
        "coreRaf", "maxCaf", "maxPseudoRaf", "maxRaf", "iraf", "minRafGeneratingElement", "muCaf", "quotientRaf",
        "nontrivialRafs", "strictlyAutocatalyticMaxRaf", "trivialCafs", "trivialRafs", "uRaf"}
    with pytest.raises(ValueError):
        catrenet.algorithm("maxFar")


def test_check():
    system = ReactionSystem(["r1 : a + a+ [x] {i} -> 2 c"], "a a+ b")
    messages = catrenet.check(system)
    assert "There is one catalyst that is never provided or produced: 'x'." in messages
    assert "There is one food item that is never used: 'b'." in messages
    assert any("'a+' and 'a'" in message for message in messages)
    assert any("inhibitions" in message for message in messages)
    assert any("coefficients" in message for message in messages)
    assert catrenet.check(catrenet.load_example("example-01")) == []


def test_empty_system():
    empty = ReactionSystem()
    for function in (catrenet.max_raf, catrenet.max_caf, catrenet.max_pseudo_raf, catrenet.core_raf,
                     catrenet.quotient_raf, catrenet.u_raf, catrenet.trivial_cafs, catrenet.mu_caf):
        assert not function(empty)
    assert catrenet.max_u_rafs(empty) == []
    assert catrenet.stratify(empty) == []
    assert catrenet.necessarily_spontaneous_in_raf(empty) == []
