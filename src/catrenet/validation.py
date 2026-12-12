"""Checks of a catalytic reaction system that the CatReNet program reports as warnings."""

from __future__ import annotations

from typing import List

from .model import ReactionSystem


def missing_catalysts(system: ReactionSystem) -> List[str]:
    """The catalysts that are never provided or produced: they are neither food nor a product of any reaction.
    Sorted."""
    available = set(system.food)
    catalysts = set()
    for reaction in system.reactions:
        available.update(reaction.outputs)
        catalysts.update(reaction.catalyst_elements)
    return sorted(catalysts - available)


def unused_food(system: ReactionSystem) -> List[str]:
    """The food items that no reaction mentions, in the order of the food set."""
    mentioned = set(system.mentioned_food())
    return [item for item in system.food if item not in mentioned]


def names_that_differ_by_plus(system: ReactionSystem) -> List[str]:
    """Pairs of molecule names that differ only by a ``+`` at the end, such as ``a+`` and ``a``. A ``+`` at the
    end of a name belongs to the name, as in ``H+``, so ``a+ b`` lists the molecules ``a+`` and ``b``. If ``a``
    also occurs, then ``a + b`` may have been meant.
    """
    names = set(system.molecules)
    return ["'%s' and '%s'" % (name, name.rstrip("+")) for name in sorted(names)
            if name.endswith("+") and name.rstrip("+") in names]


def check(system: ReactionSystem) -> List[str]:
    """Checks a system for things that are probably not intended, and notes what computations ignore.

    :return: the warnings and notes, as sentences. Empty, if there is nothing to report
    """
    messages = []
    missing = missing_catalysts(system)
    if len(missing) == 1:
        messages.append("There is one catalyst that is never provided or produced: '%s'." % missing[0])
    elif missing:
        messages.append("There are %d catalysts that are never provided or produced: '%s'."
                        % (len(missing), "', '".join(missing)))
    unused = unused_food(system)
    if len(unused) == 1:
        messages.append("There is one food item that is never used: '%s'." % unused[0])
    elif unused:
        messages.append("There are %d food items that are never used: '%s'." % (len(unused), "', '".join(unused)))
    differ = names_that_differ_by_plus(system)
    if differ:
        messages.append("These names are read as different molecules: %s. A '+' at the end of a name belongs to "
                        "the name. To separate two molecules, put a space on both sides of the '+'."
                        % ", ".join(differ))
    if system.has_inhibitors:
        messages.append("Input catalytic reaction system contains inhibitions. These are ignored in the "
                        "computation of maxCAF, maxRAF and maxPseudoRAF")
    if system.has_coefficients:
        messages.append("Input catalytic reaction system contains coefficients. These are kept when the input "
                        "is saved, but are ignored in all computations")
    return messages
