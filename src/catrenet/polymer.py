"""Kauffman's binary polymer model.

The model consists of all polymers over an alphabet, up to a maximal length. The polymers up to some shorter
length are the food. For each way to split a polymer into two, there is a two-way reaction that joins the two
parts (ligation) or cuts the polymer (cleavage). Each polymer catalyzes a random number of reactions.
"""

from __future__ import annotations

from typing import Dict, List, Optional

from ._javarandom import Binomial, JavaRandom, Well19937c
from .model import Direction, Reaction, ReactionSystem


def _format_mean(mean: float, digits: Optional[int] = None) -> str:
    text = ("%f" % mean) if digits is None else ("%.*f" % (digits, mean))
    if "." in text:
        text = text.rstrip("0")
        if text.endswith("."):
            text = text[:-1]
        if text == "-0":
            text = "0"
    return text


def number_of_reactions(alphabet_size: int, polymer_max_length: int) -> int:
    """The number of reactions of the model before catalysts are assigned: one for each way to split a polymer in
    two."""
    return sum(alphabet_size ** length * (length - 1) for length in range(2, polymer_max_length + 1))


def check_parameters(alphabet_size: int, food_max_length: int, polymer_max_length: int,
                     mean_catalyzed: float) -> Optional[str]:
    """Checks the parameters of the polymer model.

    :return: ``None``, if the parameters can be used, otherwise what is wrong with them
    """
    if alphabet_size < 1 or alphabet_size > 26:
        return "The alphabet size must be between 1 and 26, the letters a to z are used"
    if food_max_length < 1:
        return "The maximum length of food molecules must be at least 1"
    if polymer_max_length < 2:
        return "The maximum length of polymers must be at least 2, a shorter polymer can't be made from two others"
    if mean_catalyzed != mean_catalyzed or mean_catalyzed < 0:
        return "The mean number of catalyzed reactions must not be negative"
    count = number_of_reactions(alphabet_size, polymer_max_length)
    if count > 20000000:
        return ("These settings give %s reactions, which is too many. Reduce the alphabet size or the maximum "
                "length of polymers" % format(count, ","))
    if mean_catalyzed > count:
        return ("The mean number of catalyzed reactions can't be larger than the number of reactions, which is "
                "%s for these settings" % format(count, ","))
    return None


def _polymers(alphabet_size: int, max_length: int, prefix: str, result: List[str]) -> None:
    if max_length > 0:
        letters = [prefix + chr(ord("a") + i) for i in range(alphabet_size)]
        result.extend(letters)
        for polymer in letters:
            _polymers(alphabet_size, max_length - 1, polymer, result)


def polymer_model(alphabet_size: int = 2, food_max_length: int = 2, polymer_max_length: int = 4,
                  mean_catalyzed: float = 2.0, replicate: int = 1) -> ReactionSystem:
    """Generates a catalytic reaction system using the binary polymer model.

    :param alphabet_size: the size of the alphabet (a), from 1 to 26. The letters a to z are used
    :param food_max_length: the maximal length of the food molecules (k)
    :param polymer_max_length: the maximal length of the polymers (n)
    :param mean_catalyzed: the mean number of reactions that a polymer catalyzes (m)
    :param replicate: the replicate number (r), which seeds the random choices
    :return: the system, with all its reactions two-way. Reactions that got no catalyst are left out

    The random choices are made as in the CatReNet program, so that the same parameters give the same system in
    both.

    :raises ValueError: if the parameters can't be used, see :func:`check_parameters`
    """
    problem = check_parameters(alphabet_size, food_max_length, polymer_max_length, mean_catalyzed)
    if problem is not None:
        raise ValueError(problem)

    food: List[str] = []
    _polymers(alphabet_size, food_max_length, "", food)
    polymers: List[str] = []
    _polymers(alphabet_size, polymer_max_length, "", polymers)

    reactions: List[tuple] = []  # name, prefix, suffix, polymer
    for polymer in polymers:
        for i in range(1, len(polymer)):
            reactions.append(("r%03d" % (len(reactions) + 1), polymer[:i], polymer[i:], polymer))

    catalysts: Dict[int, List[str]] = {}
    random = JavaRandom(replicate)
    distribution = Binomial(Well19937c(replicate), len(reactions), mean_catalyzed / len(reactions))
    for polymer in polymers:
        for _ in range(distribution.sample()):
            chosen = catalysts.setdefault(random.next_int(len(reactions)), [])
            if polymer not in chosen:  # drawn before: don't list the polymer twice
                chosen.append(polymer)

    system = ReactionSystem(food=food, name="PolymerModel_a%d_k%d_n%d_m%s_r%d" % (
        alphabet_size, food_max_length, polymer_max_length, _format_mean(mean_catalyzed, 2), replicate))
    for index, (name, prefix, suffix, polymer) in enumerate(reactions):
        if index in catalysts:
            system.add(Reaction(name, [prefix, suffix], [polymer], ",".join(catalysts[index]),
                                direction=Direction.both))
    return system
