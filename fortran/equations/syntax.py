"""Syntax of the equations file (format in README.md): the statements and their expression trees. Used by
generate.py and adjoint.py. Every statement is parsed completely."""

import re
from dataclasses import dataclass, field
from pathlib import Path

TOKEN = re.compile(
    r"(?P<num>\d+\.(?!\.)\d*(?:[ed][+-]?\d+)?|\d+(?:[ed][+-]?\d+)?|\.\d+(?:[ed][+-]?\d+)?)"
    r"|(?P<name>[A-Za-z_]\w*(?:%[A-Za-z_]\w*)*)"
    r"|(?P<op>\*\*|==|/=|<=|>=|\.\.|[-+*/(),<>=:'\[\]])"
    r"|(?P<space>\s+)"
)
# Precedence of the operators, lowest first ("neg" is a sign)
PRECEDENCE = {"or": 1, "and": 2, "not": 3, "==": 4, "/=": 4, "<": 4, ">": 4, "<=": 4, ">=": 4}
PRECEDENCE |= {"+": 5, "-": 5, "neg": 5, "*": 6, "/": 6, "**": 7}


class FormatError(Exception):
    pass


@dataclass
class Line:
    number: int
    text: str
    comment: str = ""
    block: list["Line"] = field(default_factory=list)


def read_lines(path: Path) -> list[Line]:
    """The file as a tree of statements by indentation. A statement continues onto the next lines while brackets
    are open. Comments are kept, in place"""
    root: list[Line] = []
    stack: list[tuple[int, list[Line]]] = [(0, root)]
    pending: Line | None = None
    depth = 0
    with open(path, encoding="utf-8") as file:
        for number, raw in enumerate(file, 1):
            raw = raw.rstrip()
            if len(raw) > 120:
                raise FormatError(f"line {number}: longer than 120 columns")
            code, _, comment = raw.partition("#")
            change = sum(code.count(x) for x in "([") - sum(code.count(x) for x in ")]")
            if pending:
                pending.text += " " + code.strip()
                if comment:
                    pending.comment = (pending.comment + " " + comment.strip()).strip()
                depth += change
                if depth <= 0:
                    pending = None
                continue
            indent = len(code) - len(code.lstrip())
            if not code.strip():
                if comment:
                    while len(raw) - len(raw.lstrip()) < stack[-1][0]:
                        stack.pop()
                    stack[-1][1].append(Line(number, "", comment.strip()))
                continue
            closed = False
            while indent < stack[-1][0]:
                stack.pop()
                closed = True
            if indent > stack[-1][0]:
                parents = [x for x in stack[-1][1] if x.text]
                if closed or not parents:
                    raise FormatError(f"line {number}: unexpected indentation")
                parent = parents[-1]
                # comments between a statement and its indented block belong to the block
                while stack[-1][1][-1] is not parent:
                    parent.block.insert(0, stack[-1][1].pop())
                stack.append((indent, parent.block))
            line = Line(number, code.strip(), comment.strip())
            stack[-1][1].append(line)
            if change > 0:
                pending, depth = line, change
    if pending:
        raise FormatError(f"line {pending.number}: unclosed bracket")
    return root


# -------------------------------------------------------------------------------------------------- expression trees


@dataclass
class Num:
    text: str


@dataclass
class Ref:
    """A name, with primes for time derivatives, and the arguments or indices if it has brackets"""

    name: str
    primes: int = 0
    args: list | None = None


@dataclass
class Paren:
    """Brackets as written"""

    inner: "Node"


@dataclass
class Array:
    items: list


@dataclass
class Unary:
    op: str  # "neg", "+" or "not"
    operand: "Node"


@dataclass
class Binary:
    op: str
    left: "Node"
    right: "Node"


Node = Num | Ref | Paren | Array | Unary | Binary


def children(node: Node) -> list:
    match node:
        case Ref(args=args):
            return args or []
        case Paren(x) | Unary(_, x):
            return [x]
        case Array(items):
            return items
        case Binary(_, a, b):
            return [a, b]
    return []


def number_only(node: Node) -> bool:
    return isinstance(node, Num) or (not isinstance(node, Ref) and all(number_only(x) for x in children(node)))


def show(node: Node) -> str:
    """An expression as in the equations file"""
    match node:
        case Num(text):
            return text
        case Ref(name, primes, args):
            return name + ("" if args is None else f"({', '.join(map(show, args))})") + "'" * primes
        case Paren(x):
            return f"({show(x)})"
        case Array(items):
            return f"[{', '.join(map(show, items))}]"
        case Unary(op, x):
            return ("not " if op == "not" else "-" if op == "neg" else "+") + show(x)
        case Binary(op, a, b):
            return f"{show(a)} {op} {show(b)}"


class Parser:
    """The tokens of one statement"""

    def __init__(self, text: str, number: int):
        self.number = number
        self.tokens: list[tuple[str, str]] = []
        position = 0
        while position < len(text):
            match = TOKEN.match(text, position)
            if not match:
                self.fail(f"cannot read '{text[position:]}'")
            if match.lastgroup != "space":
                self.tokens.append((match.lastgroup, match.group()))
            position = match.end()
        self.at = 0

    def fail(self, message: str):
        raise FormatError(f"line {self.number}: {message}")

    def peek(self, ahead: int = 0) -> str:
        return self.tokens[self.at + ahead][1] if self.at + ahead < len(self.tokens) else ""

    def accept(self, *words: str) -> str:
        word = self.peek()
        if word and word in words:
            self.at += 1
            return word
        return ""

    def expect(self, *words: str) -> str:
        word = self.accept(*words)
        if not word:
            self.fail(f"expected '{words[0]}' " + (f"before '{self.peek()}'" if self.peek() else "at the end"))
        return word

    def end(self) -> None:
        if self.peek():
            self.fail(f"unexpected '{self.peek()}'")

    def name(self) -> str:
        if self.at >= len(self.tokens) or self.tokens[self.at][0] != "name":
            self.fail(f"expected a name, not '{self.peek() or 'the end of the line'}'")
        self.at += 1
        return self.tokens[self.at - 1][1]

    def primed_name(self) -> str:
        name = self.name()
        while self.accept("'"):
            name += "'"
        return name

    def expressions(self) -> list[Node]:
        items = [self.expression()]
        while self.accept(","):
            items.append(self.expression())
        return items

    def expression(self, level: int = 1) -> Node:
        """An expression of operators of at least this precedence"""
        if level <= 3 and self.accept("not"):
            node = Unary("not", self.expression(3))
        elif level <= 5 and (sign := self.accept("-", "+")):
            node = Unary("neg" if sign == "-" else "+", self.expression(6))
        else:
            node = self.primary()
        while (op := self.peek()) in PRECEDENCE and op != "not" and PRECEDENCE[op] >= level:
            self.at += 1
            # ** associates to the right, the others to the left
            node = Binary(op, node, self.expression(PRECEDENCE[op] + (op != "**")))
        return node

    def primary(self) -> Node:
        kind, word = self.tokens[self.at] if self.at < len(self.tokens) else ("", "")
        if not kind:
            self.fail("an expression is incomplete")
        self.at += 1
        if kind == "num":
            return Num(word)
        if word == "(":
            node = Paren(self.expression())
            self.expect(")")
            return node
        if word == "[":
            node = Array(self.expressions())
            self.expect("]")
            return node
        if kind != "name" or word in ("and", "or", "not"):
            self.fail(f"unexpected '{word}'")
        args = None
        if self.accept("("):
            args = [] if self.peek() == ")" else self.expressions()
            self.expect(")")
        primes = 0
        while self.accept("'"):
            primes += 1
        return Ref(word, primes, args)


# -------------------------------------------------------------------------------------------------------- statements


@dataclass
class Statement:
    """A statement of the equations, parsed. kind is the keyword ("assign" for an assignment, "comment" for a line
    with only a comment); the other fields are those of that kind"""

    kind: str
    number: int
    comment: str = ""
    body: list["Statement"] = field(default_factory=list)
    branches: list[tuple] = field(default_factory=list)  # if: (line number, comment, test or None, statements)
    names: list[str] = field(default_factory=list)  # read, tight_modes
    ranges: list[tuple[str, Node, Node]] = field(default_factory=list)  # zero, absent_in_tight_coupling
    index: str = ""  # loops
    target: Node | None = None  # assign, add, damped_modes; which output of source and transfer
    value: Node | None = None  # assign, add, source, transfer; the routine of a call
    first: Node | None = None  # add, hierarchy
    last: Node | None = None  # add, hierarchy, the upper limit of a loop over nu
    results: list[Node] = field(default_factory=list)  # call
    name: str = ""  # hierarchy
    momentum: bool = False  # hierarchy of momentum multipoles
    parts: dict[str, tuple[Node, Node, int]] = field(default_factory=dict)  # hierarchy: equations and their lines
    tail: tuple | None = None  # hierarchy: count, modes, speed, scattering, coupling
    damped: tuple | None = None  # damped_modes: count, modes, scattering, coupling


BLOCKS = ("if", "for", "momenta", "tight_modes", "hierarchy", "sources", "transfers")


def parse_statements(lines: list[Line]) -> list[Statement]:
    out: list[Statement] = []
    i = 0
    while i < len(lines):
        line = lines[i]
        i += 1
        number = line.number
        if not line.text:
            out.append(Statement("comment", number, line.comment))
            continue
        p = Parser(line.text, number)
        word = p.peek()
        if line.block and word not in BLOCKS:
            p.fail("this is not a statement that has an indented block")
        if not line.block and word in BLOCKS:
            p.fail(f"'{word}' needs an indented block")
        # names used as keywords can also be assigned
        keyword = "" if p.peek(1) in ("=", "(", "'") and word not in ("if", "elif") else word
        if keyword == "if":
            chain = [line]
            while True:
                j = i
                while j < len(lines) and not lines[j].text:
                    j += 1
                if j == len(lines) or not re.match(r"(elif\b|else\b)", lines[j].text):
                    break
                notes = " ".join(x.comment for x in [*lines[i:j], lines[j]])
                chain.append(Line(lines[j].number, lines[j].text, notes.strip(), lines[j].block))
                i = j + 1
                if lines[j].text.startswith("else"):
                    break
            statement = Statement("if", number, line.comment, branches=parse_branches(chain))
        elif keyword in ("elif", "else"):
            p.fail(f"'{word}' without 'if'")
        else:
            statement = parse_statement(p, line, keyword)
        out.append(statement)
    return out


def parse_branches(chain: list[Line]) -> list[tuple]:
    result = []
    for branch in chain:
        p = Parser(branch.text, branch.number)
        word = p.expect("if", "elif", "else")
        if not branch.block:
            p.fail(f"'{word}' needs an indented block")
        test = None if word == "else" else p.expression()
        p.expect(":")
        p.end()
        result.append((branch.number, branch.comment, test, parse_statements(branch.block)))
    return result


def parse_statement(p: Parser, line: Line, keyword: str) -> Statement:
    s = Statement(keyword or "assign", p.number, line.comment)
    if keyword == "read":
        p.expect("read")
        while True:
            s.names.append(p.primed_name())
            if not p.peek():
                return s
    if keyword == "tight_modes":
        p.expect(keyword)
        p.expect("sets")
        s.names = [p.primed_name()]
        while p.accept(","):
            s.names.append(p.primed_name())
        p.expect(":")
        p.end()
        s.body = parse_statements(line.block)
    elif keyword in ("absent_in_tight_coupling", "zero"):
        p.expect(keyword)
        s.ranges = parse_ranges(p, derivative=keyword == "zero")
    elif keyword == "hierarchy":
        parse_hierarchy(s, p, line)
    elif keyword in ("for", "momenta"):
        p.expect(keyword)
        if keyword == "for":
            s.index = p.expect("nu", "iq")
            p.expect("=")
            p.expect("1")
            p.expect("..")
            s.last = p.expression()
        else:
            s.index = p.expect("iq")
        p.expect(":")
        p.end()
        s.body = parse_statements(line.block)
    elif keyword == "add":
        for word in ("add", "l", "="):
            p.expect(word)
        s.first = p.expression()
        p.expect("..")
        s.last = p.expression()
        p.expect(":")
        s.target = p.expression()
        p.expect("=")
        s.value = p.expression()
        p.end()
    elif keyword == "damped_modes":
        p.expect(keyword)
        s.target = p.expression()
        p.expect(":")
        count = p.expression()
        p.expect("modes")
        modes = p.name()
        p.expect("scattering")
        scattering = p.expression()
        p.expect("coupling")
        coupling = p.expression()
        p.end()
        s.damped = (count, modes, scattering, coupling)
    elif keyword in ("sources", "transfers"):
        p.expect(keyword)
        p.expect(":")
        p.end()
        s.body = parse_statements(line.block)
    elif keyword in ("source", "transfer"):
        p.expect(keyword)
        s.target = p.expression()
        p.expect("=")
        s.value = p.expression()
        p.end()
    elif keyword == "call":
        p.expect(keyword)
        results = p.expressions()
        if p.accept("="):
            routine = p.expression()
            while isinstance(routine, Paren):
                routine = routine.inner
        else:
            routine, results = (results[0], []) if len(results) == 1 else (None, [])
        p.end()
        s.results, s.value = results, routine
    else:
        s.kind = "assign"
        s.target = p.expression()
        p.expect("=")
        s.value = p.expression()
        p.end()
    return s


def parse_ranges(p: Parser, derivative: bool) -> list[tuple[str, Node, Node]]:
    """F(a .. b), G(c .. d), with primes if derivatives"""
    result = []
    while True:
        family = p.name()
        p.expect("(")
        first = p.expression()
        p.expect("..")
        last = p.expression()
        p.expect(")")
        if derivative:
            p.expect("'")
        result.append((family, first, last))
        if not p.accept(","):
            p.end()
            return result


def parse_hierarchy(s: Statement, p: Parser, line: Line) -> None:
    p.expect("hierarchy")
    s.name = p.name()
    s.momentum = bool(p.accept("("))
    if s.momentum:
        p.expect("iq")
        p.expect(")")
    for word in (",", "l", "="):
        p.expect(word)
    s.first = p.expression()
    p.expect("..")
    s.last = p.expression()
    p.expect(":")
    p.end()
    for entry in line.block:
        if not entry.text:
            if entry.comment:
                s.body.append(Statement("comment", entry.number, entry.comment))
            continue
        if entry.comment:
            s.body.append(Statement("comment", entry.number, entry.comment))
        q = Parser(entry.text, entry.number)
        if q.accept("tail"):
            count = q.expression()
            q.expect("modes")
            modes = q.name()
            speed = q.expression() if q.accept("speed") else Ref("k")
            q.expect("scattering")
            scattering = q.expression()
            q.expect("coupling")
            coupling = q.expression()
            q.expect(":")
            q.end()
            equation = [x for x in entry.block if x.text]
            if s.tail or len(equation) != 1 or equation[0].block:
                q.fail("one tail, with one equation")
            s.tail = (count, modes, speed, scattering, coupling)
            key, entry = "start", equation[0]
            q = Parser(entry.text, entry.number)
        elif entry.block:
            raise FormatError(f"line {entry.block[0].number}: unexpected indentation")
        elif q.peek(1) == ":":
            key = q.expect("last", "closed_end")
            q.expect(":")
        else:
            key = "general"
        left = q.expression()
        q.expect("=")
        right = q.expression()
        q.end()
        if key in s.parts:
            q.fail(f"second '{key}' equation of this hierarchy")
        s.parts[key] = (left, right, entry.number)
