"""Catalyst expressions and their disjunctive normal form.

A catalyst expression lists the catalysts of a reaction. Alternatives are separated by commas (or), molecules
that are needed together are joined by ``&`` (and), and parentheses group. ``&`` binds more tightly than ``,``::

    expression := term (',' term)*
    term       := factor ('&' factor)*
    factor     := name | '(' expression ')'

So ``a,b&c`` is catalyzed by ``a`` alone, or by ``b`` and ``c`` together, and ``(a,b)&c`` by ``a`` and ``c``,
or by ``b`` and ``c``.
"""

from __future__ import annotations

import re
from typing import Iterable, List, Union

_WHITE_SPACE = re.compile(r"\s+")


def normalize(expression: str) -> str:
    """Brings a catalyst expression, as written between the square brackets of a reaction, into the form in which
    it is kept and written: ``|`` becomes ``,``, ``*`` becomes ``&``, and white space becomes ``,``, except around
    ``&`` and ``,`` and just inside parentheses, where it is dropped.
    """
    text = expression.strip()
    text = text.replace("|", ",").replace("*", "&")
    text = re.sub(r"\(\s+", "(", text)
    text = re.sub(r"\s+\)", ")", text)
    text = re.sub(r"\s*&\s*", "&", text)
    text = re.sub(r"\s*,\s*", ",", text)
    text = _WHITE_SPACE.sub(",", text)
    return text


def from_alternatives(alternatives: Iterable[Union[str, Iterable[str]]]) -> str:
    """Builds a catalyst expression from a list of alternatives. Each alternative is a molecule name, or a
    collection of names of molecules that are needed together.
    """
    parts = []
    for alternative in alternatives:
        if isinstance(alternative, str):
            parts.append(alternative)
        else:
            parts.append("&".join(alternative))
    return ",".join(part for part in parts if part)


def dnf(expression: str) -> List[str]:
    """Computes the disjunctive normal form of a catalyst expression.

    Returns the conjunctions, sorted and without duplicates. Each conjunction is a string of names joined by
    ``&``, in the order in which the names appear in the expression. An empty expression has no conjunctions.

    Raises ``ValueError`` if the expression is malformed.
    """
    text = _WHITE_SPACE.sub(",", expression.strip())
    if not text:
        return []
    parser = _Parser(text)
    conjunctions = parser.parse_expression()
    if parser.pos < len(text):
        raise ValueError("unexpected '%s' at position %d of '%s'" % (text[parser.pos], parser.pos + 1, text))
    return sorted({"&".join(conjunction) for conjunction in conjunctions})


class _Parser:
    def __init__(self, text: str):
        self.text = text
        self.pos = 0

    def parse_expression(self) -> List[List[str]]:
        result = list(self._parse_term())
        while self.pos < len(self.text) and self.text[self.pos] == ",":
            self.pos += 1
            result.extend(self._parse_term())
        return result

    def _parse_term(self) -> List[List[str]]:
        result = self._parse_factor()
        while self.pos < len(self.text) and self.text[self.pos] == "&":
            self.pos += 1
            right = self._parse_factor()
            product = []
            for a in result:
                for b in right:
                    conjunction = list(a)
                    for name in b:
                        if name not in conjunction:
                            conjunction.append(name)
                    product.append(conjunction)
            result = product
        return result

    def _parse_factor(self) -> List[List[str]]:
        text = self.text
        if self.pos < len(text) and text[self.pos] == "(":
            self.pos += 1
            result = self.parse_expression()
            if self.pos >= len(text) or text[self.pos] != ")":
                raise ValueError("missing ')' in '%s'" % text)
            self.pos += 1
            return result
        start = self.pos
        while self.pos < len(text) and text[self.pos] not in ",&()":
            self.pos += 1
        if self.pos == start:
            raise ValueError("name expected at position %d of '%s'" % (self.pos + 1, text))
        return [[text[start:self.pos]]]
