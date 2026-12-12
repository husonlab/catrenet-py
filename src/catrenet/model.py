"""The model: reactions and catalytic reaction systems.

Molecules are plain strings. A :class:`Reaction` is immutable and can be used in sets and as a dictionary key.
A :class:`ReactionSystem` is a named list of reactions together with a food set.
"""

from __future__ import annotations

import enum
from typing import Collection, Dict, Iterable, Iterator, List, Mapping, Optional, Sequence, Set, Tuple, Union

from . import _dnf

#: The formal food item that the CatReNet program uses to mark a reaction that needs no catalyst. It is accepted
#: on input, as a catalyst and as a food item, and never appears in a :class:`Reaction` or a :class:`ReactionSystem`.
FORMAL_FOOD = "$"


class Direction(enum.Enum):
    """The direction in which a reaction runs."""

    forward = "forward"
    reverse = "reverse"
    both = "both"

    @property
    def runs_forward(self) -> bool:
        return self is not Direction.reverse

    @property
    def runs_reverse(self) -> bool:
        return self is not Direction.forward


def _as_direction(direction: Union[Direction, str]) -> Direction:
    if isinstance(direction, Direction):
        return direction
    aliases = {"->": "forward", "=>": "forward", "<-": "reverse", "<=": "reverse", "<->": "both", "<=>": "both"}
    return Direction(aliases.get(direction, direction))


def _as_names(molecules: Union[str, Iterable[str], None], plus_separates: bool = False) -> frozenset:
    if molecules is None:
        return frozenset()
    if isinstance(molecules, str):
        if plus_separates:  # reactants and products, as in 'a + b'
            from .formats import split_molecules
            return frozenset(split_molecules(molecules.replace(",", " ")))
        return frozenset(molecules.replace(",", " ").split())
    return frozenset(molecules)


class Reaction:
    """A reaction: reactants, products, catalysts, inhibitors and a direction.

    :param name: the name of the reaction, unique within a reaction system
    :param reactants: the reactants, as a collection of names, or as a string of names separated by white space or ``+``
    :param products: the products, given in the same way
    :param catalysts: the catalysts. Either a catalyst expression such as ``"a,b&c"`` (see below), or a list of
        alternatives, each of which is a name or a collection of names of molecules that are needed together.
        Empty, if the reaction needs no catalyst
    :param inhibitors: the inhibitors, given like the reactants
    :param direction: a :class:`Direction`, or one of ``"forward"``, ``"reverse"``, ``"both"``, ``"->"``, ``"<-"``
        and ``"<->"``
    :param reactant_coefficients: stoichiometric coefficients of reactants, where they differ from 1
    :param product_coefficients: stoichiometric coefficients of products, where they differ from 1

    In a catalyst expression, alternatives are separated by commas, molecules that are needed together are joined
    by ``&``, and parentheses group: ``"a,b&c"`` means ``a``, or ``b`` together with ``c``.

    Coefficients are kept, and written to files, but all computations ignore them, as in the CatReNet program.

    Reactions are immutable. Use :meth:`replace` to get a modified copy.
    """

    __slots__ = ("_name", "_reactants", "_products", "_catalysts", "_inhibitors", "_direction",
                 "_reactant_coefficients", "_product_coefficients", "_alternatives", "_hash")

    def __init__(self, name: str, reactants: Union[str, Iterable[str], None] = None,
                 products: Union[str, Iterable[str], None] = None,
                 catalysts: Union[str, Iterable[Union[str, Iterable[str]]], None] = None,
                 inhibitors: Union[str, Iterable[str], None] = None,
                 direction: Union[Direction, str] = Direction.forward,
                 reactant_coefficients: Optional[Mapping[str, int]] = None,
                 product_coefficients: Optional[Mapping[str, int]] = None):
        if catalysts is None:
            expression = ""
        elif isinstance(catalysts, str):
            expression = _dnf.normalize(catalysts)
        else:
            expression = _dnf.from_alternatives(catalysts)
        if expression == FORMAL_FOOD:
            expression = ""
        alternatives = []
        for conjunction in _dnf.dnf(expression):  # raises ValueError, if the expression is malformed
            alternative = frozenset(conjunction.split("&")) - {FORMAL_FOOD}
            if alternative not in alternatives:
                alternatives.append(alternative)

        self._name = str(name)
        self._reactants = _as_names(reactants, True)
        self._products = _as_names(products, True)
        self._catalysts = expression
        self._inhibitors = _as_names(inhibitors)
        self._direction = _as_direction(direction)
        self._reactant_coefficients = {m: int(c) for m, c in (reactant_coefficients or {}).items()
                                       if m in self._reactants and int(c) != 1}
        self._product_coefficients = {m: int(c) for m, c in (product_coefficients or {}).items()
                                      if m in self._products and int(c) != 1}
        self._alternatives = tuple(alternatives)
        self._hash = hash((self._name, self._reactants, self._products, self._catalysts, self._inhibitors,
                           self._direction, frozenset(self._reactant_coefficients.items()),
                           frozenset(self._product_coefficients.items())))

    # ----- properties -----

    @property
    def name(self) -> str:
        return self._name

    @property
    def reactants(self) -> frozenset:
        """The molecules written on the left-hand side of the arrow."""
        return self._reactants

    @property
    def products(self) -> frozenset:
        """The molecules written on the right-hand side of the arrow."""
        return self._products

    @property
    def catalysts(self) -> str:
        """The catalyst expression, such as ``"a,b&c"``. Empty, if the reaction needs no catalyst."""
        return self._catalysts

    @property
    def inhibitors(self) -> frozenset:
        return self._inhibitors

    @property
    def direction(self) -> Direction:
        return self._direction

    @property
    def reactant_coefficients(self) -> Dict[str, int]:
        """The coefficients of the reactants that have one other than 1."""
        return dict(self._reactant_coefficients)

    @property
    def product_coefficients(self) -> Dict[str, int]:
        """The coefficients of the products that have one other than 1."""
        return dict(self._product_coefficients)

    def reactant_coefficient(self, molecule: str) -> int:
        return self._reactant_coefficients.get(molecule, 1)

    def product_coefficient(self, molecule: str) -> int:
        return self._product_coefficients.get(molecule, 1)

    @property
    def has_coefficients(self) -> bool:
        return bool(self._reactant_coefficients or self._product_coefficients)

    @property
    def is_catalyzed(self) -> bool:
        """Does the reaction need a catalyst?"""
        return bool(self._catalysts)

    @property
    def catalyst_alternatives(self) -> Tuple[frozenset, ...]:
        """The catalysts as alternatives, each of which is a set of molecules that must all be present.
        Empty, if the reaction needs no catalyst.
        """
        return self._alternatives

    @property
    def catalyst_conjunctions(self) -> List[str]:
        """The disjunctive normal form of the catalyst expression: its alternatives, sorted, each a string of
        names joined by ``&``.
        """
        return _dnf.dnf(self._catalysts)

    @property
    def catalyst_elements(self) -> frozenset:
        """All molecules that occur in the catalyst expression."""
        result: Set[str] = set()
        for alternative in self._alternatives:
            result.update(alternative)
        return frozenset(result)

    @property
    def molecules(self) -> frozenset:
        """All molecules that the reaction mentions: reactants, products, catalysts and inhibitors."""
        return self._reactants | self._products | self.catalyst_elements | self._inhibitors

    @property
    def inputs(self) -> frozenset:
        """The molecules that the reaction uses up when it runs in its direction. For a two-way reaction these
        are the reactants, as written."""
        return self._products if self._direction is Direction.reverse else self._reactants

    @property
    def outputs(self) -> frozenset:
        """The molecules that the reaction provides when it runs: its products (forward), its reactants (reverse),
        or both (two-way)."""
        if self._direction is Direction.forward:
            return self._products
        if self._direction is Direction.reverse:
            return self._reactants
        return self._products | self._reactants

    # ----- queries -----

    def has_all_reactants(self, molecules: Collection[str], direction: Optional[Direction] = None) -> bool:
        """Are all molecules present that the reaction uses up, in the given direction? For ``Direction.both``,
        one of the two directions suffices. The direction defaults to that of the reaction.
        """
        direction = self._direction if direction is None else direction
        return ((direction.runs_forward and self._reactants.issubset(molecules))
                or (direction.runs_reverse and self._products.issubset(molecules)))

    def is_catalyzed_by(self, molecules: Collection[str]) -> bool:
        """Is at least one catalyst alternative present? True, if the reaction needs no catalyst."""
        if not self._alternatives:
            return True
        for alternative in self._alternatives:
            if alternative.issubset(molecules):
                return True
        return False

    def is_inhibited_by(self, molecules: Collection[str]) -> bool:
        """Is at least one inhibitor present?"""
        return not self._inhibitors.isdisjoint(molecules)

    def can_run(self, molecules: Collection[str], direction: Optional[Direction] = None) -> bool:
        """Can the reaction run on the given molecules, that is, are all its reactants (in the given direction) and
        at least one of its catalysts present? Inhibitors are ignored.
        """
        return self.has_all_reactants(molecules, direction) and self.is_catalyzed_by(molecules)

    # ----- copies -----

    def replace(self, **changes) -> "Reaction":
        """Returns a copy in which the given parts are replaced. The keyword arguments are those of the
        constructor."""
        arguments = dict(name=self._name, reactants=self._reactants, products=self._products,
                         catalysts=self._catalysts, inhibitors=self._inhibitors, direction=self._direction,
                         reactant_coefficients=self._reactant_coefficients,
                         product_coefficients=self._product_coefficients)
        arguments.update(changes)
        return Reaction(**arguments)

    def all_as_forward(self) -> List["Reaction"]:
        """Returns the reaction as one or two forward reactions. A reverse reaction is turned around. A two-way
        reaction ``r`` gives the two reactions ``r[+]`` and ``r[-]``.
        """
        if self._direction is Direction.forward:
            return [self]
        turned = dict(reactants=self._products, products=self._reactants, direction=Direction.forward,
                      reactant_coefficients=self._product_coefficients,
                      product_coefficients=self._reactant_coefficients)
        if self._direction is Direction.reverse:
            return [self.replace(**turned)]
        return [self.replace(name=self._name + "[+]", direction=Direction.forward),
                self.replace(name=self._name + "[-]", **turned)]

    # ----- text -----

    @classmethod
    def parse(cls, line: str, tabbed: bool = False) -> "Reaction":
        """Parses a reaction, as written in a CRS file, such as ``"r1 : a + b [c] -> d"``."""
        from . import formats
        return formats.parse_reaction(line, tabbed=tabbed)

    def to_string(self, notation: str = "full", arrow: str = "->", coefficients: bool = True) -> str:
        """Writes the reaction as a line of a CRS file, see :func:`catrenet.formats.format_reaction`."""
        from . import formats
        return formats.format_reaction(self, notation=notation, arrow=arrow, coefficients=coefficients)

    def __str__(self) -> str:
        return self.to_string()

    def __repr__(self) -> str:
        return "Reaction(%r)" % self.to_string()

    def __eq__(self, other) -> bool:
        if self is other:
            return True
        if not isinstance(other, Reaction):
            return NotImplemented
        return (self._hash == other._hash and self._name == other._name and self._reactants == other._reactants
                and self._products == other._products and self._catalysts == other._catalysts
                and self._inhibitors == other._inhibitors and self._direction is other._direction
                and self._reactant_coefficients == other._reactant_coefficients
                and self._product_coefficients == other._product_coefficients)

    def __hash__(self) -> int:
        return self._hash

    def __lt__(self, other: "Reaction") -> bool:
        return self._name < other._name


class ReactionSystem:
    """A catalytic reaction system (CRS): a list of reactions and a food set.

    :param reactions: the reactions, as :class:`Reaction` objects or as lines such as ``"r1 : a + b [c] -> d"``
    :param food: the food items, as a collection of names, or as a string of names separated by commas or white
        space
    :param name: a name for the system. Results of computations are named after the computation, such as
        ``"Max RAF"``

    The reactions and the food items are kept in the order in which they are given. Reaction names are unique.

    ``len(system)`` is the number of reactions, ``system["r1"]`` is the reaction named r1, ``"r1" in system``
    tests whether there is one, and iterating over a system gives its reactions. A system is true, if it has at
    least one reaction, so that ``if max_raf(system):`` asks whether there is a RAF. Two systems are equal, if they
    have the same reactions and the same food items, in any order.
    """

    def __init__(self, reactions: Iterable[Union[Reaction, str]] = (), food: Union[str, Iterable[str], None] = None,
                 name: Optional[str] = None):
        self.name = name if name is not None else "Reactions"
        self._food: List[str] = []
        self._reactions: List[Reaction] = []
        self._by_name: Dict[str, Reaction] = {}
        #: the comment lines of the file that the system was read from
        self.comments: str = ""
        if food is not None:
            self.add_food(food)
        for reaction in reactions:
            self.add(reaction)

    # ----- content -----

    @property
    def reactions(self) -> Tuple[Reaction, ...]:
        """The reactions, in order."""
        return tuple(self._reactions)

    @property
    def food(self) -> Tuple[str, ...]:
        """The food items, in order."""
        return tuple(self._food)

    @property
    def reaction_names(self) -> List[str]:
        return [reaction.name for reaction in self._reactions]

    def add(self, reaction: Union[Reaction, str]) -> Reaction:
        """Adds a reaction, given as a :class:`Reaction` or as a line such as ``"r1 : a + b [c] -> d"``.
        Raises ``ValueError``, if there is a reaction of that name already.
        """
        if isinstance(reaction, str):
            reaction = Reaction.parse(reaction)
        if reaction.name in self._by_name:
            raise ValueError("Multiple reactions have the same name: " + reaction.name)
        self._reactions.append(reaction)
        self._by_name[reaction.name] = reaction
        return reaction

    def remove(self, reaction: Union[Reaction, str]) -> None:
        """Removes a reaction, given as a :class:`Reaction` or by its name."""
        name = reaction if isinstance(reaction, str) else reaction.name
        present = self._by_name.pop(name, None)
        if present is None:
            raise KeyError("no such reaction: " + name)
        self._reactions.remove(present)

    def replace(self, reaction: Reaction) -> None:
        """Replaces the reaction that has the same name as the given one, at the same position."""
        present = self._by_name.get(reaction.name)
        if present is None:
            raise KeyError("no such reaction: " + reaction.name)
        self._reactions[self._reactions.index(present)] = reaction
        self._by_name[reaction.name] = reaction

    def add_food(self, food: Union[str, Iterable[str]]) -> None:
        """Adds food items that are not present yet. A string is split at commas and white space."""
        items = food.replace(",", " ").split() if isinstance(food, str) else food
        present = set(self._food)
        for item in items:
            if item != FORMAL_FOOD and item not in present:
                self._food.append(item)
                present.add(item)

    def remove_food(self, food: Union[str, Iterable[str]]) -> None:
        """Removes food items."""
        items = set(food.replace(",", " ").split() if isinstance(food, str) else food)
        self._food = [item for item in self._food if item not in items]

    def get(self, name: str) -> Optional[Reaction]:
        """The reaction of the given name, or ``None``."""
        return self._by_name.get(name)

    def __getitem__(self, name: str) -> Reaction:
        return self._by_name[name]

    def __contains__(self, reaction) -> bool:
        if isinstance(reaction, Reaction):
            return self._by_name.get(reaction.name) == reaction
        return reaction in self._by_name

    def __iter__(self) -> Iterator[Reaction]:
        return iter(tuple(self._reactions))

    def __len__(self) -> int:
        return len(self._reactions)

    @property
    def size(self) -> int:
        """The number of reactions."""
        return len(self._reactions)

    def __bool__(self) -> bool:
        return bool(self._reactions)

    # ----- derived -----

    @property
    def number_of_two_way_reactions(self) -> int:
        return sum(1 for reaction in self._reactions if reaction.direction is Direction.both)

    @property
    def number_of_one_way_reactions(self) -> int:
        return len(self._reactions) - self.number_of_two_way_reactions

    @property
    def has_inhibitors(self) -> bool:
        """Does any reaction have an inhibitor?"""
        return any(reaction.inhibitors for reaction in self._reactions)

    @property
    def has_coefficients(self) -> bool:
        return any(reaction.has_coefficients for reaction in self._reactions)

    @property
    def molecules(self) -> List[str]:
        """All molecules: the food items and everything that the reactions mention, sorted."""
        result = set(self._food)
        for reaction in self._reactions:
            result.update(reaction.molecules)
        return sorted(result)

    def mentioned_food(self, food: Optional[Iterable[str]] = None) -> List[str]:
        """Those of the given food items that the reactions mention, as a reactant, product, catalyst or inhibitor,
        in the order given. The food items default to those of the system.
        """
        mentioned: Set[str] = set()
        for reaction in self._reactions:
            mentioned.update(reaction.molecules)
        return [item for item in (self._food if food is None else food) if item in mentioned]

    def header_line(self) -> str:
        """A one-line description, such as ``"Max RAF has 6 one-way reactions on 12 food items"``."""
        two_way = self.number_of_two_way_reactions
        one_way = self.number_of_one_way_reactions
        if one_way == 0 and two_way > 0:
            kind = " two-way reactions"
        elif one_way > 0 and two_way == 0:
            kind = " one-way reactions"
        elif one_way > 0 and two_way > 0:
            kind = " reactions (%d two-way and %d one-way)" % (two_way, one_way)
        else:
            kind = " reactions"
        return "%s has %d%s on %d food items" % (self.name, len(self._reactions), kind, len(self._food))

    # ----- copies -----

    def copy(self, name: Optional[str] = None) -> "ReactionSystem":
        """A copy. The reactions are shared, which is safe, because they are immutable."""
        result = ReactionSystem(self._reactions, self._food, self.name if name is None else name)
        result.comments = self.comments
        return result

    def sorted(self) -> "ReactionSystem":
        """A copy in which the reactions and the food items are sorted by name."""
        return ReactionSystem(sorted(self._reactions), sorted(self._food), self.name)

    def subsystem(self, reactions: Iterable[Union[Reaction, str]], name: Optional[str] = None) -> "ReactionSystem":
        """The system that consists of the given reactions of this system, given as :class:`Reaction` objects or
        by name, in the order of this system, and of those food items that they mention.
        """
        names = {reaction if isinstance(reaction, str) else reaction.name for reaction in reactions}
        unknown = names.difference(self._by_name)
        if unknown:
            raise KeyError("no such reaction: " + ", ".join(sorted(unknown)))
        result = ReactionSystem([r for r in self._reactions if r.name in names], name=name or self.name)
        result.add_food(result.mentioned_food(self._food))
        return result

    def without(self, reactions: Iterable[Union[Reaction, str]], name: Optional[str] = None) -> "ReactionSystem":
        """The system that consists of all reactions of this system but the given ones, and of those food items
        that they mention.
        """
        names = {reaction if isinstance(reaction, str) else reaction.name for reaction in reactions}
        return self.subsystem([r for r in self._reactions if r.name not in names], name=name)

    # ----- input and output -----

    @classmethod
    def read(cls, file, notation: Optional[str] = None) -> "ReactionSystem":
        """Reads a system from a file, see :func:`catrenet.read`."""
        from . import formats
        return formats.read(file, notation=notation)

    @classmethod
    def parse(cls, text: str, notation: Optional[str] = None, name: Optional[str] = None) -> "ReactionSystem":
        """Parses a system from the text of a CRS file, see :func:`catrenet.parse`."""
        from . import formats
        return formats.parse(text, notation=notation, name=name)

    def write(self, file, notation: str = "full", arrow: str = "->", coefficients: bool = True,
              include_food: bool = True) -> None:
        """Writes the system to a file, see :func:`catrenet.write`."""
        from . import formats
        formats.write(self, file, notation=notation, arrow=arrow, coefficients=coefficients,
                      include_food=include_food)

    def to_string(self, notation: str = "full", arrow: str = "->", coefficients: bool = True,
                  include_food: bool = True) -> str:
        """The system as the text of a CRS file, see :func:`catrenet.to_string`."""
        from . import formats
        return formats.to_string(self, notation=notation, arrow=arrow, coefficients=coefficients,
                                 include_food=include_food)

    def __str__(self) -> str:
        return self.to_string()

    def __repr__(self) -> str:
        return "<ReactionSystem %r: %d reactions, %d food items>" % (self.name, len(self._reactions), len(self._food))

    def __eq__(self, other) -> bool:
        if self is other:
            return True
        if not isinstance(other, ReactionSystem):
            return NotImplemented
        return set(self._food) == set(other._food) and set(self._reactions) == set(other._reactions)

    __hash__ = None  # type: ignore[assignment]


def as_names(reactions: Iterable[Union[Reaction, str]]) -> List[str]:
    """The names of the given reactions."""
    return [reaction if isinstance(reaction, str) else reaction.name for reaction in reactions]


__all__ = ["FORMAL_FOOD", "Direction", "Reaction", "ReactionSystem"]
