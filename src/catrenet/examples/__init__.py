"""The example files of the CatReNet program."""

from __future__ import annotations

import os
from typing import List

from ..formats import read
from ..model import ReactionSystem

_DIRECTORY = os.path.dirname(os.path.abspath(__file__))


def names() -> List[str]:
    """The names of the examples, such as ``"example-01"``."""
    return sorted(name[:-len(".crs")] for name in os.listdir(_DIRECTORY) if name.endswith(".crs"))


def path(name: str) -> str:
    """The file of an example. The name can be given with or without ``.crs``."""
    if name.endswith(".crs"):
        name = name[:-len(".crs")]
    file = os.path.join(_DIRECTORY, name + ".crs")
    if not os.path.isfile(file):
        raise ValueError("unknown example '%s', expected one of: %s" % (name, ", ".join(names())))
    return file


def load(name: str) -> ReactionSystem:
    """Reads an example, such as ``load("example-01")``."""
    return read(path(name))
