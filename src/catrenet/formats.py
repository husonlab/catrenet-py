"""Reading and writing catalytic reaction systems.

The CRS file format is that of the CatReNet program, in its three notations (full, sparse and tabbed) and with
either kind of arrow. Files written by this module can be opened in CatReNet, and the other way around.
Files in "Wim's format" (which start with ``<meta-data>``) and files compressed with gzip are read as well.

A CRS file lists food items and reactions::

    # a comment
    Food: f1, f2

    r1 : f2 [f1,p3] -> p1
    r2 : p1 [f2] -> p2
    r3 : p2 [p1] {f1} <-> p3

A reaction is written as ``name : reactants [catalysts] {inhibitors} arrow products``. See the documentation for
the details.
"""

from __future__ import annotations

import gzip
import io
import os
import re
import sys
from typing import IO, Iterable, List, Optional, Sequence, Tuple, Union

from . import _dnf
from .model import FORMAL_FOOD, Direction, Reaction, ReactionSystem

NOTATIONS = ("full", "sparse", "tabbed")

_ARROWS = {
    "->": "->", "=>": "=>", "usesminus": "->", "usesequals": "=>", "minus": "->", "equals": "=>",
}

PathOrFile = Union[str, "os.PathLike[str]", IO[str]]


class CRSFormatError(ValueError):
    """A problem in the text of a catalytic reaction system.

    ``line`` is the number of the line that the problem is on, starting at 1, or 0, if it is not known.
    """

    def __init__(self, message: str, line: int = 0):
        super().__init__(("Line %d: " % line if line > 0 else "") + message)
        self.line = line
        self.problem = message


def _notation(notation: Optional[str]) -> str:
    if notation is None:
        return "full"
    name = str(notation).lower()
    if name not in NOTATIONS:
        raise ValueError("unknown reaction notation '%s', expected one of: %s" % (notation, ", ".join(NOTATIONS)))
    return name


def _arrow(arrow: str) -> str:
    try:
        return _ARROWS[str(arrow).lower()]
    except KeyError:
        raise ValueError("unknown arrow notation '%s', expected '->' or '=>'" % arrow) from None


# ---------------------------------------------------------------------------------------------------------------
# lines

_COMMENT = re.compile(r"^\s*#")
_F_COLON = re.compile(r"^\s*F:\s*")
_FOOD_BLOCK_START = re.compile(r"^\s*(?:FoodSet|Food)\s*:\s*(.*)$", re.IGNORECASE)
_FOOD_SIMPLE = re.compile(r"^\s*(?:FoodSet|Food)\b(?!\s*:)", re.IGNORECASE)
_FOOD_SIMPLE_ITEMS = re.compile(r"^\s*(?:FoodSet|Food)\b\s*(.*)$", re.IGNORECASE)
_F_COLON_ITEMS = re.compile(r"^\s*F:\s*(.*)$")
_NAME_COLON = re.compile(r":(?:\s|$)|\s:")  # a colon that follows a name. One inside a name, as in C16:0, is not
_ANY_ARROW = re.compile(r"<->|<=>|->|=>|<-|<=")

_BLANK, _COMMENT_LINE, _REACTIONS_HEADER, _FOODSET, _REACTION = range(5)


def _strip(text: str) -> str:
    # as String.trim(): removes all characters up to and including the space
    return text.strip("".join(map(chr, range(33))))


class _Line:
    __slots__ = ("index", "raw", "trimmed")

    def __init__(self, index: int, raw: str):
        self.index = index
        self.raw = raw
        self.trimmed = _strip(raw)

    @property
    def number(self) -> int:
        return self.index + 1

    def is_blank(self) -> bool:
        return not self.trimmed

    def is_comment(self) -> bool:
        return _COMMENT.search(self.raw) is not None

    def is_content(self) -> bool:
        return not (self.is_blank() or self.is_comment())

    def contains_arrow(self) -> bool:
        return _ANY_ARROW.search(self.raw) is not None

    def starts_with_food_f(self) -> bool:
        # an 'F: ...' line that can be a food line. One that contains an arrow is a reaction named F
        return _F_COLON.search(self.raw) is not None and not self.contains_arrow()

    def ends_food_block(self) -> bool:
        # a reaction ends a Food: block, and so does another food line
        return (self.contains_arrow() or _NAME_COLON.search(self.raw) is not None
                or _FOOD_BLOCK_START.search(self.raw) is not None or _F_COLON.search(self.raw) is not None)


def _classify(input_lines: Sequence[str]) -> List[Tuple[_Line, int, Optional[str]]]:
    """Determines, for each line, whether it is blank, a comment, a food line or a reaction.

    A line that contains an arrow is a reaction. Otherwise, a line that starts with Food: or FoodSet: starts a
    block of food lines, which ends at the next reaction or food line. A line that starts with Food or FoodSet,
    without a colon, is a single food line. A line that starts with F: is a food line if it is the first or the
    last line, but not both.
    """
    lines = []
    for i, raw in enumerate(input_lines):
        if i == 0 and raw.startswith("\ufeff"):
            raw = raw[1:]  # byte order mark, as written by some editors
        lines.append(_Line(i, raw))

    content = [line.index for line in lines if line.is_content()]
    first_content = content[0] if content else -1
    last_content = content[-1] if content else -1
    start_is_f = first_content >= 0 and lines[first_content].starts_with_food_f()
    end_is_f = last_content >= 0 and lines[last_content].starts_with_food_f()
    unique_end_f = start_is_f != end_is_f

    result: List[Tuple[_Line, int, Optional[str]]] = []
    in_food_block = False
    for line in lines:
        if line.is_blank():
            result.append((line, _BLANK, None))
            continue
        if line.trimmed.lower() == "reactions:":
            result.append((line, _REACTIONS_HEADER, None))
            continue
        if line.is_comment():
            result.append((line, _COMMENT_LINE, None))
            continue
        if in_food_block:
            if line.ends_food_block():
                in_food_block = False
            else:
                result.append((line, _FOODSET, line.trimmed))
                continue
        if line.contains_arrow():  # always a reaction, also one that is named Food or F
            result.append((line, _REACTION, None))
            continue
        match = _FOOD_BLOCK_START.search(line.raw)
        if match:
            result.append((line, _FOODSET, _strip(match.group(1))))
            in_food_block = True
            continue
        if _FOOD_SIMPLE.search(line.raw):
            match = _FOOD_SIMPLE_ITEMS.search(line.raw)
            result.append((line, _FOODSET, _strip(match.group(1)) if match else ""))
            continue
        if line.starts_with_food_f() and unique_end_f and line.index in (first_content, last_content):
            match = _F_COLON_ITEMS.search(line.raw)
            result.append((line, _FOODSET, _strip(match.group(1)) if match else ""))
            continue
        result.append((line, _REACTION, None))
    return result


def _split_food_items(items: str) -> List[str]:
    # items are separated by commas or white space. A colon is part of a name, as in C16:0
    return [item for item in re.split(r"[,\s]+", items.strip()) if item]


# ---------------------------------------------------------------------------------------------------------------
# notation

def detect_notation(lines: Iterable[str]) -> Optional[Tuple[str, str]]:
    """Detects the notation that the given lines of a CRS file are written in.

    Returns the reaction notation (``"full"``, ``"sparse"`` or ``"tabbed"``) and the arrow (``"->"`` or ``"=>"``),
    or ``None``, if the lines contain no arrow.
    """
    uses_equals = uses_minus = tabs = brackets = commas = False
    for line in lines:
        if not line.startswith("#") and not line.startswith("Food:") and not line.startswith("F:"):
            if "\t" in line:
                tabs = True
            if "," in line:
                commas = True
            if "[" in line or "]" in line:
                brackets = True
            if "=>" in line or "<=" in line:
                uses_equals = True
            if "->" in line or "<-" in line:
                uses_minus = True
    if not (uses_equals or uses_minus):
        return None
    arrow = "=>" if uses_equals else "->"
    if brackets:
        return ("full" if commas else "sparse"), arrow
    if tabs:
        return "tabbed", arrow
    return ("full" if commas else "sparse"), arrow


# ---------------------------------------------------------------------------------------------------------------
# reactions

_JAVA_INT = re.compile(r"^[+-]?[0-9]+$")
_JAVA_DOUBLE = re.compile(r"^[+-]?(?:NaN|Infinity|(?:[0-9]+\.?[0-9]*|\.[0-9]+)(?:[eE][+-]?[0-9]+)?[fFdD]?)$")


def _is_integer(token: str) -> bool:
    return _JAVA_INT.match(token) is not None and -2 ** 31 <= int(token) < 2 ** 31


def _is_number(token: str) -> bool:
    return _JAVA_DOUBLE.match(_strip(token)) is not None


def split_terms(text: str) -> List[List[str]]:
    """Splits a list of reactants or products into its terms, which are separated by ``+``. A term consists of
    names and coefficients that are separated by white space, such as ``2 a`` or ``a b``.

    A ``+`` at the end of a name, that is, one that is followed by white space or by the end of the list, belongs
    to the name, as in ``H+``, ``NAD+`` or ``Ca++``. So ``NAD+ + H+`` lists the two molecules ``NAD+`` and ``H+``,
    whereas ``a+b`` and ``a + b`` both list ``a`` and ``b``.
    """
    terms: List[List[str]] = []
    term: List[str] = []
    for word in _strip(text).split():
        end = len(word)
        while end > 0 and word[end - 1] == "+":
            end -= 1
        if end == 0:  # the word consists of '+' only: it separates two terms
            if term:
                terms.append(term)
                term = []
        else:
            parts = word[:end].split("+")
            for i, part in enumerate(parts):
                if i > 0 and term:  # a '+' inside the word separates two terms
                    terms.append(term)
                    term = []
                if part:
                    term.append(part + word[end:] if i == len(parts) - 1 else part)
    if term:
        terms.append(term)
    return terms


def split_molecules(text: str) -> List[str]:
    """Splits a list of reactants or products, as written, into its names and coefficients, see
    :func:`split_terms`."""
    return [token for term in split_terms(text) for token in term]


def _add_molecules(terms: List[List[str]], what: str) -> Tuple[List[str], dict]:
    """Gets the molecules and coefficients of the reactants or products of a reaction, given as terms.

    A whole number is taken to be the coefficient of the name that follows it in the same term, as in ``2 a + b``.
    A number that is not followed by a name, as in ``1 + a`` or ``a + 2``, is the name of a molecule, and so are
    all numbers, if there is nothing but numbers.
    """
    tokens = [token for term in terms for token in term]
    if all(_is_number(token) for token in tokens):
        return tokens, {}
    molecules: List[str] = []
    coefficients: dict = {}
    for term in terms:
        coefficient = -1
        for i, token in enumerate(term):
            if _is_integer(token) and i < len(term) - 1:  # a number that is followed by another token
                if coefficient == -1:
                    coefficient = int(token)
                else:
                    raise CRSFormatError("Can't distinguish between coefficients and %s names : %s"
                                         % (what, " ".join(tokens)))
            else:
                if coefficient == -1 or coefficient > 0:
                    molecules.append(token)
                if coefficient > 0:
                    coefficients[token] = coefficient
                coefficient = -1
    return molecules, coefficients


def parse_reaction(line: str, tabbed: bool = False) -> Reaction:
    """Parses a reaction, written in one of these ways::

        name : [coefficient] reactant ... [ catalyst ... ] { inhibitor ... } -> [coefficient] product ...
        name <tab> reactant ... -> product ... [<tab> catalysts [<tab> inhibitors]]

    The arrow is one of ``->``, ``<-``, ``<->``, ``=>``, ``<=`` and ``<=>``. Reactants and products are
    separated by white space or ``+``. Catalysts are separated by white space or ``,`` (or), or joined by ``&``
    (and), and can be grouped by parentheses. Inhibitors are separated by white space or commas. The second way
    of writing a reaction is only recognized if ``tabbed`` is set.

    Raises :class:`CRSFormatError` if the line can't be parsed.
    """
    line = line.replace("->", "=>").replace("<-", "<=")

    if tabbed:
        tokens = [_strip(token) for token in _strip(line).split("\t")] if _strip(line) else []
        if 2 <= len(tokens) <= 4 and ":" not in tokens[0] and "[" not in tokens[1]:
            arrow_start = tokens[1].find("<=")
            if arrow_start == -1:
                arrow_start = tokens[1].find("=>")
            if arrow_start != -1:
                # a missing or empty catalyst column means that the reaction needs no catalyst
                catalyst_part = " [" + tokens[2] + "]" if len(tokens) >= 3 and tokens[2] else ""
                inhibitor_part = " {" + tokens[3] + "}" if len(tokens) == 4 and tokens[3] else ""
                line = (tokens[0] + ": " + tokens[1][:arrow_start] + catalyst_part + inhibitor_part + " "
                        + tokens[1][arrow_start:])

    colon = line.find(":")
    if colon == -1:
        raise CRSFormatError("Can't parse reaction: " + line)
    open_square = line.find("[")
    if open_square != -1 and open_square < colon:
        raise CRSFormatError("Can't parse reaction: " + line)
    close_square = line.find("]")
    if (open_square == -1 and close_square != -1) or (open_square != -1 and close_square < open_square):
        raise CRSFormatError("Can't parse reaction: " + line)
    open_curly = line.find("{")
    close_curly = line.find("}")

    if line.find("<=>") > 0:
        direction = Direction.both
        start_arrow = line.find("<=>")
        end_arrow = start_arrow + 2
    elif line.find("=>") > 0:
        direction = Direction.forward
        start_arrow = line.find("=>")
        end_arrow = start_arrow + 1
    elif line.find("<=") > 0:
        direction = Direction.reverse
        start_arrow = line.find("<=")
        end_arrow = start_arrow + 1
    else:
        raise CRSFormatError("Can't parse reaction: " + line)

    name = _strip(line[:colon])

    if max(open_square, close_square, open_curly, close_curly) > start_arrow:
        raise CRSFormatError("Can't parse reaction, catalysts and inhibitors must be given before the arrow: " + line)

    # the reactants end where the catalysts, the inhibitors or the arrow begin, whichever comes first
    end_of_reactants = start_arrow
    if open_square != -1:
        end_of_reactants = min(end_of_reactants, open_square)
    if open_curly != -1:
        end_of_reactants = min(end_of_reactants, open_curly)
    if end_of_reactants < colon + 1:
        raise CRSFormatError("Can't parse reaction: " + line)
    reactants = split_terms(line[colon + 1:end_of_reactants])

    catalysts = "" if open_square == -1 else _dnf.normalize(_strip(line[open_square + 1:close_square]))
    try:
        _dnf.dnf(catalysts)  # report a malformed catalyst expression now
    except ValueError as ex:
        raise CRSFormatError("Can't parse catalysts of reaction '%s': %s" % (name, ex)) from None

    if open_curly != -1 and close_curly != -1:
        inhibitors = [item for item in _strip(line[open_curly + 1:close_curly]).replace(",", " ").split() if item]
    elif (open_curly >= 0) != (close_curly >= 0):
        raise CRSFormatError("Can't parse reaction: " + line)
    else:
        inhibitors = []

    products_string = _strip(line[end_arrow + 1:])
    if "=>" in products_string or "<=" in products_string:
        raise CRSFormatError("Can't parse reaction, more than one arrow: " + line)
    products = split_terms(products_string)

    reactant_names, reactant_coefficients = _add_molecules(reactants, "reactant")
    product_names, product_coefficients = _add_molecules(products, "product")
    return Reaction(name, reactant_names, product_names, catalysts, inhibitors, direction,
                    reactant_coefficients, product_coefficients)


def _arrow_position(line: str) -> int:
    normalized = line.replace("->", "=>").replace("<-", "<=")
    positions = [pos for pos in (normalized.find("=>"), normalized.find("<=")) if pos != -1]
    return min(positions) if positions else -1


def _is_unnamed_reaction_line(line: str, tabbed: bool) -> bool:
    # a line counts as unnamed if it has an arrow, but no colon in front of the arrow
    if tabbed:
        return False  # in tabbed format the name is the first column
    arrow = _arrow_position(line)
    if arrow == -1:
        return False
    colon = line.find(":")
    return colon == -1 or colon > arrow


def _explicit_reaction_name(line: str, tabbed: bool) -> Optional[str]:
    if tabbed:
        tab = line.find("\t")
        return None if tab == -1 else _strip(line[:tab])
    if _is_unnamed_reaction_line(line, False):
        return None
    colon = line.find(":")
    return None if colon == -1 else _strip(line[:colon])


def format_reaction(reaction: Reaction, notation: str = "full", arrow: str = "->", coefficients: bool = True) -> str:
    """Writes a reaction as a line of a CRS file.

    :param notation: ``"full"`` (catalysts and inhibitors separated by commas), ``"sparse"`` (separated by spaces)
        or ``"tabbed"`` (name, reaction, catalysts and inhibitors in columns that are separated by tabs)
    :param arrow: ``"->"`` or ``"=>"``
    :param coefficients: write the coefficients of reactants and products, where they differ from 1
    """
    notation = _notation(notation)
    arrow = _arrow(arrow)
    equals = arrow == "=>"
    if reaction.direction is Direction.forward:
        arrow = "=>" if equals else "->"
    elif reaction.direction is Direction.reverse:
        arrow = "<=" if equals else "<-"
    else:
        arrow = "<=>" if equals else "<->"

    def side(molecules, coefficient) -> str:
        if coefficients:
            return " + ".join(("%d %s" % (coefficient(m), m)) if coefficient(m) != 1 else m for m in sorted(molecules))
        return " + ".join(sorted(molecules))

    reactant_string = side(reaction.reactants, reaction.reactant_coefficient)
    product_string = side(reaction.products, reaction.product_coefficient)
    inhibitors = sorted(reaction.inhibitors)

    if notation == "tabbed":
        return "%s\t%s %s %s\t%s%s" % (reaction.name, reactant_string, arrow, product_string, reaction.catalysts,
                                        "\t" + " ".join(inhibitors) if inhibitors else "")
    catalysts = reaction.catalysts if notation == "full" else re.sub(r"\s*,\s*", " ", reaction.catalysts)
    catalyst_string = " [%s]" % catalysts if reaction.catalysts else ""
    inhibitor_string = " {%s}" % ("," if notation == "full" else " ").join(inhibitors) if inhibitors else ""
    return "%s : %s%s%s %s %s" % (reaction.name, reactant_string, catalyst_string, inhibitor_string, arrow,
                                  product_string)


# ---------------------------------------------------------------------------------------------------------------
# reading

def parse_lines(lines: Sequence[str], notation: Optional[str] = None, name: Optional[str] = None) -> ReactionSystem:
    """Parses a system from the lines of a CRS file, see :func:`parse`."""
    lines = [line.rstrip("\r\n") for line in lines]
    if lines and lines[0].startswith("<meta-data>"):
        lines = convert_wims_format(lines)
    if notation is None:
        detected = detect_notation(lines)
        notation = detected[0] if detected else "full"
    tabbed = _notation(notation) == "tabbed"

    comments: List[str] = []
    food_items: List[str] = []
    reaction_lines: List[_Line] = []
    for line, kind, items in _classify(lines):
        if kind == _COMMENT_LINE:
            comments.append(line.raw)
        elif kind == _FOODSET:
            food_items.extend(_split_food_items(items or ""))
        elif kind == _REACTION:
            reaction_lines.append(line)

    system = ReactionSystem(name=name)
    system.comments = "\n".join(comments)
    system.add_food(food_items)

    # collect the explicitly given names first, so that generated names can't collide with them
    explicit_names = set()
    for line in reaction_lines:
        explicit = _explicit_reaction_name(line.raw, tabbed)
        if explicit:
            explicit_names.add(explicit)

    count = 0
    for line in reaction_lines:
        text = line.raw
        if _is_unnamed_reaction_line(text, tabbed):  # name any reaction that has no name
            while True:
                count += 1
                generated = "r%d" % count
                if generated not in explicit_names:
                    break
            text = generated + ": " + _strip(text)
        try:
            reaction = parse_reaction(text, tabbed)
        except CRSFormatError as ex:
            raise CRSFormatError(ex.problem, line.number) from None
        if reaction.name in system:
            raise CRSFormatError("Multiple reactions have the same name: " + reaction.name, line.number)
        system.add(reaction)
    return system


def parse(text: str, notation: Optional[str] = None, name: Optional[str] = None) -> ReactionSystem:
    """Parses a system from the text of a CRS file.

    :param text: the text
    :param notation: ``"full"``, ``"sparse"`` or ``"tabbed"``. By default, the notation is detected. It only
        matters whether the notation is tabbed: full and sparse notation are read in the same way
    :param name: a name for the system
    :raises CRSFormatError: if the text can't be parsed. The error has the number of the offending line
    """
    return parse_lines(_lines(text), notation=notation, name=name)


def _lines(text: str) -> List[str]:
    lines = re.split(r"\r\n|\r|\n", text)
    if lines and lines[-1] == "":
        lines.pop()
    return lines


def _open_for_reading(path: str) -> IO[str]:
    if str(path).lower().endswith(".gz"):
        return io.TextIOWrapper(gzip.open(path, "rb"), encoding="utf-8")
    return open(path, "r", encoding="utf-8")


def read(file: PathOrFile, notation: Optional[str] = None) -> ReactionSystem:
    """Reads a system from a CRS file.

    :param file: the name of a file, or an open text file. ``"-"`` and ``"stdin"`` stand for standard input.
        A file whose name ends on ``.gz`` is decompressed. A file in Wim's format is converted
    :param notation: ``"full"``, ``"sparse"`` or ``"tabbed"``, detected by default
    :raises CRSFormatError: if the file can't be parsed
    """
    if hasattr(file, "read"):
        return parse(file.read(), notation=notation)  # type: ignore[union-attr]
    path = os.fspath(file)  # type: ignore[arg-type]
    if path in ("-", "stdin"):
        return parse(sys.stdin.read(), notation=notation)
    with _open_for_reading(path) as stream:
        text = stream.read()
    name = os.path.basename(path)
    for suffix in (".gz", ".crs", ".txt"):
        if name.lower().endswith(suffix):
            name = name[:-len(suffix)]
    if text.startswith("<meta-data>"):
        lines = convert_wims_format(_lines(text), source=os.path.basename(path))
        return parse_lines(lines, notation=notation, name=name)
    return parse(text, notation=notation, name=name)


# ---------------------------------------------------------------------------------------------------------------
# writing

def food_string(system: ReactionSystem, notation: str = "full") -> str:
    """The food items of a system, separated by commas in full notation, and by spaces otherwise."""
    return (", " if _notation(notation) == "full" else " ").join(item for item in system.food if item != FORMAL_FOOD)


def to_string(system: ReactionSystem, notation: str = "full", arrow: str = "->", coefficients: bool = True,
              include_food: bool = True) -> str:
    """Writes a system as the text of a CRS file.

    :param notation: ``"full"``, ``"sparse"`` or ``"tabbed"``
    :param arrow: ``"->"`` or ``"=>"``
    :param coefficients: write the coefficients of reactants and products, where they differ from 1
    :param include_food: write the line of food items
    """
    parts = []
    if include_food:
        parts.append("Food: " + food_string(system, notation) + "\n\n")
    for reaction in system.reactions:
        parts.append(format_reaction(reaction, notation, arrow, coefficients) + "\n")
    return "".join(parts)


def write(system: ReactionSystem, file: PathOrFile, notation: str = "full", arrow: str = "->",
          coefficients: bool = True, include_food: bool = True) -> None:
    """Writes a system to a CRS file.

    :param file: the name of a file, or an open text file. ``"-"`` and ``"stdout"`` stand for standard output.
        A file whose name ends on ``.gz`` is compressed

    The other parameters are those of :func:`to_string`.
    """
    text = to_string(system, notation=notation, arrow=arrow, coefficients=coefficients, include_food=include_food)
    write_text(text, file)


def write_text(text: str, file: PathOrFile) -> None:
    """Writes text to a file, to an open file, or to standard output (``"-"`` or ``"stdout"``). A file whose
    name ends on ``.gz`` is compressed."""
    if hasattr(file, "write"):
        file.write(text)  # type: ignore[union-attr]
        return
    path = os.fspath(file)  # type: ignore[arg-type]
    if path in ("-", "stdout"):
        sys.stdout.write(text)
    elif path.lower().endswith(".gz"):
        with gzip.open(path, "wb") as stream:
            stream.write(text.encode("utf-8"))
    else:
        with open(path, "w", encoding="utf-8", newline="\n") as stream:
            stream.write(text)


# ---------------------------------------------------------------------------------------------------------------
# Wim's format

def is_wims_format(file: PathOrFile) -> bool:
    """Is this file in Wim's format? Such a file starts with ``<meta-data>``."""
    with _open_for_reading(os.fspath(file)) as stream:  # type: ignore[arg-type]
        return stream.readline().startswith("<meta-data>")


def convert_wims_format(lines: Iterable[str], source: Optional[str] = None) -> List[str]:
    """Converts the lines of a file in Wim's format into the lines of a CRS file.

    A file in Wim's format has the sections ``<meta-data>``, ``<molecules>``, ``<food set>`` and ``<reactions>``.
    The meta data may give ``nrMolecules``, ``nrFoodSet`` and ``nrReactions``, which are then checked.
    """
    food: List[str] = []
    reactions: List[str] = []
    seen_reactions = set()
    part = ""
    expected = {"nrMolecules": (-1, 0), "nrFoodSet": (-1, 0), "nrReactions": (-1, 0)}
    molecules_found = 0

    for number, raw in enumerate(lines, start=1):
        line = _strip(raw)
        if not line:
            continue
        if line.startswith("<") and line.endswith(">"):
            part = line
        elif part == "<meta-data>":
            words = line.split()
            if words and words[0] in expected:
                try:
                    expected[words[0]] = (int(words[-1]), number)
                except ValueError:
                    raise CRSFormatError("Wim's format: number expected: " + line, number) from None
        elif part == "<molecules>":
            molecules_found += 1
        elif part == "<food set>":
            item = _strip(re.split(r"[;\t]", line)[-1])
            if item in food:
                raise CRSFormatError("Wim's format: <food> contains duplicate item: " + item, number)
            food.append(item)
        elif part == "<reactions>":
            if line in seen_reactions:
                raise CRSFormatError("Wim's format: <reactions> contains duplicate item: " + line, number)
            seen_reactions.add(line)
            reactions.append(re.sub(r"\t[0-9.]*$", "", line))

    for key, found, what in (("nrMolecules", molecules_found, "molecules"), ("nrFoodSet", len(food), "food items"),
                             ("nrReactions", len(reactions), "reactions")):
        count, number = expected[key]
        if count > 0 and count != found:
            raise CRSFormatError("Wim's format: Expected %s=%d %s, found %d" % (key, count, what, found), number)

    output = []
    if source:
        output.append("# Imported from file: " + source)
    output.append("# Food: %d" % len(food))
    output.append("# Reactions: %d" % len(reactions))
    output.append("")
    output.extend(reactions)
    output.append("")
    output.append("F: " + ", ".join(food))
    output.append("# EOF")
    return output


__all__ = ["CRSFormatError", "NOTATIONS", "detect_notation", "parse", "parse_lines", "parse_reaction", "read",
           "format_reaction", "food_string", "to_string", "write", "write_text", "split_terms", "split_molecules",
           "is_wims_format", "convert_wims_format"]
