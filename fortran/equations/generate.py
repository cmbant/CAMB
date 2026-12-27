"""Write the Fortran of the scalar equations from scalar.eqs.

With no arguments, rewrite fortran/equations_scalar.f90 and fortran/equations_scalar_integrals.f90 in place.
Otherwise: generate.py equations_file output_directory

The format, and what is checked, are described in README.md. Every statement is parsed completely into expression
trees, which are written out token for token, so that order and brackets, and hence the arithmetic, are as written.
"""

import functools
import re
import sys
from dataclasses import dataclass, field
from pathlib import Path

TOKEN = re.compile(
    r"(?P<num>\d+\.(?!\.)\d*(?:[ed][+-]?\d+)?|\d+(?:[ed][+-]?\d+)?|\.\d+(?:[ed][+-]?\d+)?)"
    r"|(?P<name>[A-Za-z_]\w*(?:%[A-Za-z_]\w*)*)"
    r"|(?P<op>\*\*|==|/=|<=|>=|\.\.|[-+*/(),<>=:'\[\]])"
    r"|(?P<space>\s+)"
)
# Fortran intrinsics, and functions of the module, that expressions may call
FUNCTIONS = {"sqrt", "exp", "log", "log10", "sin", "cos", "tan", "sinh", "cosh", "tanh", "atan", "abs", "min", "max"}
FUNCTIONS |= {"merge", "any", "size", "associated", "f_K"}
LOOP_INDICES = {"l", "iq", "nu"}
# Precedence of the operators, lowest first ("neg" is a sign)
PRECEDENCE = {"or": 1, "and": 2, "not": 3, "==": 4, "/=": 4, "<": 4, ">": 4, "<=": 4, ">=": 4}
PRECEDENCE |= {"+": 5, "-": 5, "neg": 5, "*": 6, "/": 6, "**": 7}
ADDRESSABLE = ("ay", "ayprime", "OutputSources", "CustomSources")
MAX_LINE = 118


HEADER = """\
    ! Generated from fortran/equations/scalar.eqs by fortran/equations/generate.py: do not edit. Change the equations
    ! file and run "python fortran/equations/generate.py"; the format is described in fortran/equations/README.md.
"""

BLOCK_HEADER = """\
    !
    ! Scalar perturbation equations: time derivatives, and the line of sight sources and transfer outputs.
    !
    ! This file is not compiled on its own. It is a block construct included (Fortran include) in two routines,
    ! which define the integer parameter W, the number of k modes evaluated together, and the names used here:
    !   derivs_modes, internal to derivs (equations.f90), W = 1: a single mode, used for all models
    !   derivs_batch (equations_batch.f90), W = batch_width: modes evolved in lockstep (see that file)
    ! so both get the same equations. The helper routines it calls are in equations_scalar_helpers.f90, included as
    ! internal procedures of the same routines.
    !
    ! Names supplied by the including routine (as dummy arguments for W = 1, associated with the components of
    ! the batch for W = batch_width):
    !   EV: the EvolutionVars of the (first) mode, giving the variable layout, approximations and flags
    !   n, tau, ay(W, n/W), ayprime(W, n/W): number of variables, time, variables and their derivatives
    !   k(W), k2(W), denlk, denlk2, polfack, Kf (W, max_l_evolve): data of each mode
    !   tight(W): modes using the tight coupling equations
    !   pig_tc, pigdot_tc (W): set if any mode is tightly coupled, the tight coupling photon anisotropic stress and
    !     its derivative (EV%pig, EV%pigdot)
    !   OutputSources (real(dl) pointer (W, :)), OutputTransfer (real pointer (W, :)): if associated, the
    !     sources or transfer outputs are calculated for each mode
    !   CustomSources (real(dl) pointer (W, :)): if associated (with OutputSources), where to put custom sources
    !   custom_sources_func: a procedure(TSource_func) pointer variable (declared there, as gfortran 13 fails
    !     to compile the block with it declared here)
    ! The including routine also uses MassiveNu, Recombination (CB1) and constants (barssc0, Compton_CT, line21_const).
    !
    ! Anything that depends on k is an array over the W modes, mode index first. Arrays passed to routines are
    ! parenthesised, i.e. passed as values, so that they are not addressable and are kept in registers.
    ! In a batch, modes end tight coupling at their own times: in between, all modes have the variables without tight
    ! coupling but some still use the tight coupling equations (mixed is true).
"""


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


def fortran_name(name: str) -> str:
    base = name.rstrip("'")
    primes = len(name) - len(base)
    return base + "d" * (primes - 1) + "dot" if primes else base


# -------------------------------------------------------------------------------------------------- conditions
# A condition is True, ("atom", test), ("not", c), ("and", c...) or ("or", c...). The atoms are the tests that are not
# built from "and", "or" and "not"; they are independent except as stated by "assume" lines.


def evaluate(condition, values: dict) -> bool | None:
    """The value of a condition, None if it depends on atoms without a value"""
    if condition is True:
        return True
    kind, *parts = condition
    if kind == "atom":
        return values.get(parts[0])
    if kind == "not":
        value = evaluate(parts[0], values)
        return None if value is None else not value
    deciding = kind == "or"
    result = not deciding
    for part in parts:
        value = evaluate(part, values)
        if value is deciding:
            return deciding
        if value is None:
            result = None
    return result


@functools.cache
def atoms(condition) -> tuple[str, ...]:
    if condition is True:
        return ()
    if condition[0] == "atom":
        return (condition[1],)
    return tuple(dict.fromkeys(x for part in condition[1:] for x in atoms(part)))


def solve(conditions: list, values: dict) -> dict | None:
    """Values of atoms making all the conditions true, or None if there are none"""
    for condition in conditions:
        value = evaluate(condition, values)
        if value is False:
            return None
        if value is None:
            atom = next(x for x in atoms(condition) if x not in values)
            for choice in (True, False):
                if (found := solve(conditions, values | {atom: choice})) is not None:
                    return found
            return None
    return values


def describe(values: dict) -> str:
    return " and ".join(name if value else f"not ({name})" for name, value in values.items()) or "always"


# -------------------------------------------------------------------------------------------------- the generator


@dataclass
class Family:
    """A variable, or a family of multipoles, with the Fortran index of multipole l (and, if it has two indices,
    of momentum iq)"""

    name: str
    index: str
    momentum: bool = False

    def at(self, ell: str) -> str:
        if not self.index.endswith("+ l"):
            return self.index
        start = self.index[: -len("+ l")].strip()
        return start if ell == "0" else f"{start} + {ell}"


@dataclass
class Context:
    """What names mean in the expression being translated"""

    number: int
    integers: bool = False  # whole numbers are integers: tests and indices
    index: bool = False  # an index or loop limit
    mode: bool = False  # one mode at a time, index m
    ell: str = ""  # value of l in a hierarchy equation
    own: str = ""  # family of the hierarchy, whose neighbouring multipoles are indexed from ix
    anchor: str = ""  # Fortran index of the multipole the equation is for
    origin: str = ""  # that multipole: "l" or a number
    derivative: bool = False  # families stand for their derivatives (momenta that are not evolved)


@dataclass
class Assignment:
    path: tuple  # conditions under which it is made
    scope: tuple  # loops it is in
    line: int
    listed: bool = False  # made by tight_modes, so only for the tightly coupled modes of a batch
    used: bool = False


class Generator:
    def __init__(self):
        self.line = 0
        self.vector: set[str] = set()
        self.indexed: set[str] = set()
        self.tested: set[str] = set()  # the atoms of the conditions that have been compared
        self.answers: dict[tuple, dict | None] = {}  # of possible()
        self.time: set[str] = set()
        self.per_mode: set[str] = set()
        self.per_mode_l: set[str] = set()
        self.constants: set[str] = set()
        self.outputs: set[str] = set()
        self.mode_by_mode: set[str] = set()
        self.routines_called: set[str] = set()
        self.defines: dict[str, Node] = {}
        self.families: dict[str, Family] = {}
        self.members: dict[str, tuple[str, str]] = {}  # variable name -> family, multipole
        self.not_evolved: dict[str, Node] = {}  # momentum family -> its value for momenta that are not evolved
        self.momenta: tuple = ()  # number of evolved momenta, number of all momenta

    def read_file(self, path: Path) -> None:
        assumptions: list[Line] = []
        lines = read_lines(path)
        split = next((i for i, x in enumerate(lines) if x.text == "equations"), None)
        if split is None:
            raise FormatError("no 'equations' line")
        self.header(lines[:split], assumptions)
        rest = lines[split + 1 :]
        first_routine = next((i for i, x in enumerate(rest) if x.text.startswith("routine ")), len(rest))
        self.body = rest[:first_routine]
        self.routines = [x for x in rest[first_routine:] if x.text]
        self.supplied = self.time | self.per_mode | self.per_mode_l | self.constants | self.outputs
        self.reset()
        self.assumptions = []
        for line in assumptions:
            self.line = line.number
            self.assumptions.append(self.assumption(line))
            if solve(self.assumptions, {}) is None:
                raise FormatError(f"line {line.number}: this contradicts the assumptions above")
        self.assumption_lines = [x.number for x in assumptions]

    # ---------------------------------------------------------------------------------------------- header

    def header(self, lines: list[Line], assumptions: list[Line]) -> None:
        for line in lines:
            if not line.text:
                continue
            self.line = line.number
            word, _, rest = line.text.partition(" ")
            if line.block and word != "variables":
                raise FormatError(f"line {line.block[0].number}: unexpected indentation")
            lists = {"time": self.time, "per_mode": self.per_mode, "per_mode_l": self.per_mode_l}
            lists |= {"constants": self.constants, "output": self.outputs, "mode_by_mode": self.mode_by_mode}
            lists["routines"] = self.routines_called
            if word in lists:
                p = Parser(rest, line.number)
                while p.peek():
                    lists[word].add(p.name())
            elif word == "define":
                p = Parser(rest, line.number)
                name = p.name()
                p.expect("=")
                if name in self.defines:
                    p.fail(f"'{name}' is defined twice")
                self.defines[name] = p.expression()
                p.end()
            elif word == "assume":
                assumptions.append(line)
            elif word == "momenta":
                p = Parser(rest, line.number)
                for expected in ("iq", "=", "1", ".."):
                    p.expect(expected)
                every = p.expression()
                for expected in (",", "evolved", "for", "iq", "<="):
                    p.expect(expected)
                self.momenta = (p.expression(), every)
                p.end()
            elif line.text == "variables":
                for entry in line.block:
                    self.variable(entry)
            else:
                raise FormatError(f"line {line.number}: unknown declaration '{word}'")

    def variable(self, line: Line) -> None:
        if not line.text:
            return
        self.line = line.number
        p = Parser(line.text, line.number)
        if p.accept("not_evolved"):
            target = p.primary()
            p.expect("=")
            self.not_evolved[target.name] = p.expression()
            p.end()
        elif " at " in line.text:
            name = p.name()
            indices = []
            if p.accept("("):
                indices = [p.name()]
                while p.accept(","):
                    indices.append(p.name())
                p.expect(")")
            if indices not in ([], ["l"], ["iq", "l"]):
                p.fail("the indices of a variable are (l) or (iq, l)")
            p.expect("at")
            for x in references(p.expression()):
                if "%" not in x and x not in self.constants | LOOP_INDICES | {"l"}:
                    p.fail(f"'{x}' in the index is not declared under 'constants'")
            p.end()
            if name in self.families or name in self.members:
                p.fail(f"'{name}' is declared twice")
            self.families[name] = Family(name, line.text.split(" at ", 1)[1].strip(), indices == ["iq", "l"])
            if not indices:
                self.members[name] = (name, "0")
        else:
            names = []
            while p.peek() != "=":
                names.append(p.name())
            p.expect("=")
            for name in names:
                value = p.primary()
                known = isinstance(value, Ref) and value.name in self.families and value.args
                if not known or len(value.args) != 1 or not isinstance(value.args[0], Num):
                    p.fail("names stand for members such as g(0) of declared variables")
                if name in self.members:
                    p.fail(f"'{name}' is declared twice")
                self.members[name] = (value.name, value.args[0].text)
            p.end()

    def assumption(self, line: Line):
        p = Parser(line.text, line.number)
        p.expect("assume")
        node = p.expression()
        p.end()
        return self.condition(node, line.number)

    # ---------------------------------------------------------------------------------------------- expressions

    def condition(self, node: Node, number: int):
        match node:
            case Binary("and" | "or" as op, a, b):
                return (op, self.condition(a, number), self.condition(b, number))
            case Unary("not", a):
                return ("not", self.condition(a, number))
            case Paren(a):
                return self.condition(a, number)
            case Ref(name, 0, None) if name in self.defines:
                return self.condition(self.defines[name], number)
        return ("atom", self.emit(node, set(), Context(number, integers=True)))

    def element(self, ref: Ref, context: Context, names: set[str]) -> str:
        """Fortran for multipole (and momentum) ref.args of a variable"""
        family = self.families[ref.name]
        number = context.number
        if ref.args is None or len(ref.args) != 1 + family.momentum or ref.primes > 1:
            raise FormatError(f"line {number}: wrong number of indices or primes for '{ref.name}'")
        ell = ref.args[-1]
        derivative = bool(ref.primes) or context.derivative
        offset = None
        if ref.name == context.own:
            step = None
            match ell:
                case Ref("l", 0, None):
                    step = 0
                case Binary("+" | "-" as op, Ref("l", 0, None), Num(text)) if text.isdigit():
                    step = int(text) if op == "+" else -int(text)
                case Num(text) if text.isdigit() and context.origin.isdigit():
                    offset = int(text) - int(context.origin)
            if step is not None and context.origin == "l":
                offset = step
        names.add("ay")
        if family.momentum and self.unevolved:
            if ref.name not in self.not_evolved:
                raise FormatError(f"line {number}: '{ref.name}' is not defined for momenta that are not evolved")
            value = Context(number, mode=context.mode, ell=show(ell), derivative=derivative)
            return f"({self.emit(self.not_evolved[ref.name], names, value)})"
        self.referenced.setdefault(ref.name, number)
        literal = ell.text if isinstance(ell, Num) else context.ell if show(ell) == "l" else ""
        if not derivative and literal.isdigit() and ref.name != context.own:
            # (the value used for momenta that are not evolved need not have an equation under the same tests)
            path = None if self.unevolved else tuple(self.path)
            self.requirements.append((ref.name, int(literal), path, number))
        array = "ayprime" if derivative else self.state
        if offset is not None:
            index = context.anchor + (f" + {offset}" if offset > 0 else f" - {-offset}" if offset else "")
        else:
            inner = Context(number, integers=True, index=True, ell=context.ell)
            index = family.at(self.emit(ell, names, inner))
        return f"{array}({'m' if context.mode else ':'}, {index})"

    def emit(self, node: Node, names: set[str], context: Context, whole: bool = False, power: bool = False) -> str:
        """Fortran for an expression. The names used are added to names. whole: the expression is an argument by
        itself; power: it is an exponent"""
        number = context.number
        match node:
            case Num(text):
                value = text.replace("d", "e")
                if power or context.integers and value.isdigit():
                    return text
                return f"{value}._dl" if value.isdigit() else f"{value}_dl"
            case Paren(x):
                return f"({self.emit(x, names, context, whole=True)})"
            case Array(items):
                return f"[{', '.join(self.emit(x, names, context) for x in items)}]"
            case Unary("not", x):
                return f".not. {self.emit(x, names, context)}"
            case Unary(op, x):
                return ("-" if op == "neg" else "+") + self.emit(x, names, context)
            case Binary(op, a, b):
                operands = context
                if op == "/" and number_only(a) and number_only(b):
                    # never an integer division of numbers
                    if context.index:
                        raise FormatError(f"line {number}: division of numbers in an index: {show(node)}")
                    operands = Context(**{**vars(context), "integers": False})
                left = self.emit(a, names, operands)
                right = self.emit(b, names, operands, power=op == "**" and isinstance(b, Num))
                spaced = f" .{op}. " if op in ("and", "or") else op if op in ("*", "/", "**") else f" {op} "
                return left + spaced + right
        return self.reference(node, names, context, whole)

    def reference(self, ref: Ref, names: set[str], context: Context, whole: bool) -> str:
        number, name, args = context.number, ref.name, ref.args
        if name in self.families and args is not None:
            return self.element(ref, context, names)
        if name == "sum":
            raise FormatError(f"line {number}: a sum can only be used as x = sum(term) or x = start + sum(term)")
        if name == "where":
            if args is None or len(args) != 3:
                raise FormatError(f"line {number}: expected where(mask, a, b)")
            mask, a, b = (self.emit(x, names, context, whole=True) for x in args)
            return f"merge({a}, {b}, {mask})"
        name += "'" * ref.primes
        if args is not None:
            known = name in self.per_mode_l or name in self.defines or name in FUNCTIONS
            if not (known or "%" in name or name in self.mode_by_mode or name in self.indexed):
                raise FormatError(f"line {number}: unknown function or array '{name}'")
        if name in self.defines:
            if args is not None:
                return self.apply(name, args, names, context)
            return self.emit(self.defines[name], names, context, whole=whole)
        if name == "l" and context.ell:
            return context.ell
        if name in self.per_mode_l:
            names.add(name)
            first = "m" if context.mode else ":"
            if args is None:
                return f"{name}({first}, :)"
            return f"{name}({first}, {', '.join(self.argument(x, names, context, True) for x in args)})"
        if "%" in name or name in FUNCTIONS or name in LOOP_INDICES or name in self.mode_by_mode:
            code = name
        else:
            names.add(name)
            code = fortran_name(name)
            if context.mode and name in ADDRESSABLE:
                code += "(m, :)"
            elif context.mode and name in self.vector:
                code += "(m)"
                # an argument of a function: pass the value
                if whole and args is None and name not in self.supplied:
                    code = f"({code})"
        if args is None:
            return code
        indexes = "%" in name or name in self.indexed
        return f"{code}({', '.join(self.argument(x, names, context, indexes) for x in args)})"

    def argument(self, node: Node, names: set[str], context: Context, indexes: bool) -> str:
        """An argument or index. Where it may index an array (indexes), whole numbers are integers"""
        if indexes:
            context = Context(**{**vars(context), "integers": True})
        return self.emit(node, names, context, whole=True)

    def apply(self, name: str, args: list, names: set[str], context: Context) -> str:
        """A definition that stands for an array, used with indices"""
        value = self.defines[name]
        if not isinstance(value, Ref) or value.args is not None:
            raise FormatError(f"line {context.number}: '{name}' cannot have indices")
        names.add(name)
        return self.reference(Ref(value.name, value.primes, args), names, context, False)

    def bracket(self, node: Node, parent: str = "", right: bool = False) -> Node:
        """The tree with definitions bracketed where replacing them by their text would change the meaning"""
        match node:
            case Ref(name, primes, None) if name in self.defines:
                value = self.defines[name]
                top = value.op if isinstance(value, (Binary, Unary)) else ""
                if not top:
                    return node
                low = PRECEDENCE[top] - PRECEDENCE.get(parent, 0)
                # a test combining conditions stays one condition wherever it is used
                needed = top in ("and", "or", "not") or low < 0 or (low == 0 and (right or parent == "**"))
                return Paren(node) if needed and parent else Paren(node) if top in ("and", "or", "not") else node
            case Ref(name, primes, args) if args is not None:
                return Ref(name, primes, [self.bracket(x) for x in args])
            case Paren(x):
                return Paren(self.bracket(x))
            case Array(items):
                return Array([self.bracket(x) for x in items])
            case Unary(op, x):
                return Unary(op, self.bracket(x, "*" if op == "neg" else op))
            case Binary(op, a, b):
                return Binary(op, self.bracket(a, op), self.bracket(b, op, right=True))
        return node

    def code(self, node: Node, names: set[str], context: Context, whole: bool = False) -> str:
        """emit, with definitions bracketed"""
        return self.emit(self.bracket(node), names, context, whole)

    def arguments(self, args: list, names: set[str], context: Context) -> list[str]:
        """Arguments of a call. Local per mode values are passed in brackets, i.e. as values"""
        result = []
        for argument in args:
            code = self.code(argument, names, context)
            single = isinstance(argument, Ref) and argument.args is None and not code.startswith("(")
            if single:
                name = argument.name + "'" * argument.primes
                if name in self.vector and name not in self.supplied and name not in ADDRESSABLE:
                    code = f"({code})"
            result.append(code)
        return result

    # ---------------------------------------------------------------------------------------------- analysis

    def possible(self, *conditions) -> dict | None:
        """An example of the atoms making all the conditions true, given the assumptions"""
        if conditions in self.answers:
            return self.answers[conditions]
        key, conditions = conditions, list(conditions)
        self.tested.update(y for x in conditions for y in atoms(x))
        linked = set().union(*(atoms(x) for x in conditions)) if conditions else set()
        relevant: list = []
        while new := [x for x in self.assumptions if x not in relevant and linked & set(atoms(x))]:
            relevant += new
            linked.update(y for x in new for y in atoms(x))
        self.answers[key] = found = solve(conditions + relevant, {})
        return found

    def uncovered(self, path: tuple, covering: list[tuple]) -> dict | None:
        """A case where the path is taken and none of the covering paths is, or None if there is no such case"""
        conditions = [*path, *(("not", ("and", True, *x)) for x in covering)]
        case = self.possible(*conditions)
        if case is not None:
            # leave out the tests that do not matter
            for atom in list(case):
                rest = {x: value for x, value in case.items() if x != atom}
                if all(evaluate(x, rest) for x in conditions):
                    case = rest
        return case

    def use(self, names: set[str], number: int) -> None:
        for name in sorted(names):
            if name in self.supplied or name in self.defines or name == "ay":
                continue
            records = self.assigned.get(name, [])
            indexed = name in self.indexed
            visible = [x for x in records if indexed or self.scope[: len(x.scope)] == x.scope]
            if not visible:
                raise FormatError(f"line {number}: '{name}' is used before it is assigned")
            # outside tight_modes, a value set there covers all modes only if every mode is tightly coupled
            paths = [x.path + ((self.all_tight,) if x.listed and not self.in_tight_block else ()) for x in visible]
            if (case := self.uncovered(tuple(self.path), paths)) is not None:
                raise FormatError(f"line {number}: '{name}' has no value when {describe(case)}")
            for record in visible:
                if not record.used and self.possible(*self.path, *record.path) is not None:
                    record.used = True

    def assign(self, name: str, number: int, vector: bool, scope: tuple | None = None) -> None:
        """Record an assignment. It may not repeat another one that can be made on the same path, in the same or an
        enclosing loop"""
        if name in self.defines or name in self.per_mode or name in self.time:
            raise FormatError(f"line {number}: '{name}' cannot be assigned")
        scope = self.scope if scope is None else scope
        records = self.assigned.setdefault(name, [])
        listed = name in self.tight_sets
        for other in records[self.before_tight.get(name, 0) if listed else 0 :]:
            shared = min(len(scope), len(other.scope))
            if scope[:shared] == other.scope[:shared] and self.possible(*self.path, *other.path) is not None:
                if self.in_tight_block:
                    raise FormatError(
                        f"line {number}: '{name}' is also assigned at line {other.line}: list it in 'tight_modes sets'"
                    )
                raise FormatError(f"line {number}: '{name}' is assigned twice (also line {other.line})")
        records.append(Assignment(tuple(self.path), scope, number, listed))
        if vector or listed:
            self.vector.add(name)

    def is_evolved(self, name: str, number: int) -> bool:
        """Whether an assignment of the derivative of a variable here is its equation of motion: the variable has been
        read where the assignment is made. (Values set by the tight coupling approximation are not equations.)"""
        member = self.members.get(name)
        if member is None or self.in_tight_block:
            return False
        read = [path for path, _ in self.evolved.get(member, [])]
        if all(self.possible(*self.path, *x) is None for x in read):
            return False
        if (case := self.uncovered(tuple(self.path), read)) is not None:
            raise FormatError(f"line {number}: {name}' is an equation only in some cases: {name} is not read when "
                              f"{describe(case)}")  # fmt: skip
        return True

    def once(self, what: str, number: int) -> None:
        """A statement that may be made only once on a path"""
        self.assign(what, number, True)
        self.assigned[what][-1].used = True

    def equation(self, family: str, first: int | None, last: int | None, number: int) -> None:
        """Record the equation of multipoles first to last (last None: all above first; first None: unknown)"""
        for other, low, high, path, line in self.equations:
            if other != family or first is None or low is None:
                continue
            overlap = (last is None or low <= last) and (high is None or first <= high)
            if overlap and self.possible(*self.path, *path) is not None:
                raise FormatError(f"line {number}: second equation for {family}({max(first, low)}), also line {line}")
        self.equations.append((family, first, last, tuple(self.path), number))

    # ---------------------------------------------------------------------------------------------- statements

    def statements(self, lines: list[Line], indent: int) -> list[str]:
        out: list[str] = []
        pad = "    " * indent
        i = 0
        while i < len(lines):
            line = lines[i]
            i += 1
            number = self.line = line.number
            if line.comment:
                out.append(f"{pad}! {line.comment}")
            if not line.text:
                continue
            p = Parser(line.text, number)
            word = p.peek()
            blocks = ("if", "for", "momenta", "tight_modes", "hierarchy", "sources", "transfers")
            if line.block and word not in blocks:
                p.fail("this is not a statement that has an indented block")
            if not line.block and word in blocks:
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
                out += self.branches(chain, indent)
            elif keyword in ("elif", "else"):
                p.fail(f"'{word}' without 'if'")
            elif keyword == "read":
                p.expect("read")
                while True:
                    out.append(pad + self.read(p.primed_name(), number))
                    if not p.peek():
                        break
            elif keyword == "tight_modes":
                out += self.tight_modes(p, line, indent)
            elif keyword == "absent_in_tight_coupling":
                p.expect(word)
                out.append(f"{pad}if (mixed) then")
                for family, first, last in self.ranges(p, derivative=False):
                    if isinstance(first, Num):
                        self.absent[family] = min(int(first.text), self.absent.get(family, int(first.text)))
                    low, high = (self.limit(family, x, number) for x in (first, last))
                    out += [
                        f"{pad}    do ix = {low}, {high}",
                        f"{pad}        ayprime(:, ix) = merge(0._dl, ayprime(:, ix), tight)",
                        f"{pad}    end do",
                    ]
                out.append(f"{pad}end if")
            elif keyword == "hierarchy":
                out += self.hierarchy(p, line, indent)
            elif keyword in ("for", "momenta"):
                out += self.loop(p, line, indent)
            elif keyword == "add":
                out += self.add(p, indent)
            elif keyword == "zero":
                p.expect("zero")
                for family, first, last in self.ranges(p, derivative=True):
                    low, high = (self.limit(family, x, number) for x in (first, last))
                    self.equation(family, int(first.text) if isinstance(first, Num) else None, None, number)
                    out.append(f"{pad}ayprime(:, {low}:{high}) = 0")
            elif keyword == "damped_modes":
                out += self.damped_modes(p, indent)
            elif keyword in ("sources", "transfers"):
                p.expect(word)
                p.expect(":")
                p.end()
                array = "OutputSources" if word == "sources" else "OutputTransfer"
                out.append(f"{pad}if (associated({array})) then")
                if array == "OutputSources":
                    out.append(f"{pad}    {array} = 0")
                self.path.append(("atom", f"associated({array})"))
                out += self.statements(line.block, indent + 1)
                self.path.pop()
                out.append(f"{pad}end if")
            elif keyword in ("source", "transfer"):
                p.expect(word)
                which = p.expression()
                wanted = f"associated(Output{'Sources' if word == 'source' else 'Transfer'})"
                if ("atom", wanted) not in self.path or not isinstance(which, Num if word == "source" else Ref):
                    p.fail(f"'{word} which = value' belongs in the '{word}s:' block")
                p.expect("=")
                value = p.expression()
                p.end()
                self.assign(f"{word} {show(which)}", number, True)
                self.assigned[f"{word} {show(which)}"][-1].used = True
                names: set[str] = set()
                code = self.code(value, names, Context(number))
                self.use(names, number)
                which = show(which)
                target = f"OutputSources(:, {which})" if word == "source" else f"OutputTransfer(:, Transfer_{which})"
                out.append(f"{pad}{target} = {code}")
            elif keyword == "call":
                out += self.call(p, indent)
            else:
                out += self.assignment(p, indent)
        return out

    def branches(self, chain: list[Line], indent: int) -> list[str]:
        pad = "    " * indent
        out: list[str] = []
        earlier: list = []  # negations of the tests already failed
        for j, branch in enumerate(chain):
            number = self.line = branch.number
            p = Parser(branch.text, number)
            word = p.expect("if", "elif", "else")
            if not branch.block:
                p.fail(f"'{word}' needs an indented block")
            if j and branch.comment:
                out.append(f"{pad}    ! {branch.comment}")
            conditions = list(earlier)
            if word != "else":
                test = p.expression()
                names: set[str] = set()
                code = self.code(test, names, Context(number, integers=True))
                self.use(names, number)
                condition = self.condition(test, number)
                conditions.append(condition)
                earlier.append(("not", condition))
                if code.startswith("(") and closing_bracket(code) == len(code) - 1:
                    code = code[1:-1]
                out.append(f"{pad}{'if' if j == 0 else 'else if'} ({code}) then")
            else:
                out.append(f"{pad}else")
            p.expect(":")
            p.end()
            self.path += conditions
            out += self.statements(branch.block, indent + 1)
            del self.path[len(self.path) - len(conditions) :]
        out.append(f"{pad}end if")
        return out

    def read(self, name: str, number: int) -> str:
        base = name.rstrip("'")
        if base not in self.members or len(name) > len(base) + 1:
            raise FormatError(f"line {number}: '{base}' is not a variable")
        family, ell = self.members[base]
        index = self.families[family].at(ell)
        array = "ayprime" if name != base else self.state
        self.assign(name, number, True)
        # a read also says that the variable is evolved here, so the value need not be used
        self.assigned[name][-1].used = True
        if name == base:
            self.evolved.setdefault((family, ell), []).append((tuple(self.path), number))
        self.requirements.append((family, int(ell), tuple(self.path), number))
        return f"{fortran_name(name)} = {array}(:, {index})"

    def tight_modes(self, p: Parser, line: Line, indent: int) -> list[str]:
        pad = "    " * indent
        p.expect("tight_modes")
        p.expect("sets")
        listed = [p.primed_name()]
        while p.accept(","):
            listed.append(p.primed_name())
        p.expect(":")
        p.end()
        if self.in_tight_block:
            p.fail("tight_modes inside tight_modes")
        saved = [x for x in listed if x in self.assigned]
        self.vector.update(listed)
        out = [f"{pad}if (any(tight)) then", f"{pad}    if (mixed) then"]
        out.append(f"{pad}        ! values of the modes without tight coupling, restored below")
        out += [f"{pad}        {fortran_name(x)}_free = {fortran_name(x)}" for x in saved]
        self.free.update(f"{fortran_name(x)}_free" for x in saved)
        out.append(f"{pad}    end if")
        before = {x: len(self.assigned.get(x, [])) for x in listed}
        self.before_tight = before
        self.in_tight_block, self.tight_sets = True, set(listed)
        self.path.append(("atom", "any(tight)"))
        out += self.statements(line.block, indent + 1)
        self.path.pop()
        self.in_tight_block, self.tight_sets = False, set()
        for name in listed:
            if len(self.assigned.get(name, [])) == before[name]:
                raise FormatError(f"line {line.number}: tight_modes sets '{name}' but does not assign it")
        out.append(f"{pad}    if (mixed) then")
        out += [
            f"{pad}        {fortran_name(x)} = merge({fortran_name(x)}, {fortran_name(x)}_free, tight)" for x in saved
        ]
        out += [f"{pad}    end if", f"{pad}end if"]
        return out

    def ranges(self, p: Parser, derivative: bool) -> list[tuple[str, Node, Node]]:
        """F(a .. b), G(c .. d), with primes if derivatives"""
        result = []
        while True:
            family = p.name()
            if family not in self.families:
                p.fail(f"'{family}' is not a variable")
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

    def limit(self, family: str, node: Node, number: int) -> str:
        names: set[str] = set()
        code = self.code(node, names, Context(number, integers=True, index=True))
        self.use(names, number)
        return self.families[family].at(code)

    def add(self, p: Parser, indent: int) -> list[str]:
        number, pad = p.number, "    " * indent
        for word in ("add", "l", "="):
            p.expect(word)
        first = p.expression()
        p.expect("..")
        last = p.expression()
        p.expect(":")
        target = p.expression()
        p.expect("=")
        term = p.expression()
        p.end()
        if not (isinstance(target, Ref) and target.name in self.families and target.primes == 1):
            p.fail('expected "add l = a .. b: x(i)\' = term"')
        names: set[str] = set()
        limits = Context(number, integers=True, index=True)
        low, high = self.code(first, names, limits), self.code(last, names, limits)
        lhs = self.element(target, Context(number), names)
        code = self.code(term, names, Context(number))
        self.use(names, number)
        self.once(f"add {show(target)}", number)
        added = f" - {code[1:]}" if code.startswith("-") else f" + {code}"
        return [f"{pad}do l = {low}, {high}", f"{pad}    {lhs} = {lhs}{added}", f"{pad}end do"]

    def damped_modes(self, p: Parser, indent: int) -> list[str]:
        number, pad = p.number, "    " * indent
        p.expect("damped_modes")
        target = p.expression()
        p.expect(":")
        count = p.expression()
        p.expect("modes")
        modes = p.name()
        p.expect("scattering")
        scattering = p.expression()
        p.expect("coupling")
        coupling = p.expression()
        p.end()
        if not (isinstance(target, Ref) and target.name in self.families and target.args and not target.primes):
            p.fail("expected 'damped_modes x(l): ...'")
        names: set[str] = set()
        index = self.limit(target.name, target.args[-1], number)
        count, scattering, coupling = (self.code(x, names, Context(number)) for x in (count, scattering, coupling))
        self.use(names, number)
        self.once(f"damped_modes {show(target)}", number)
        return [
            f"{pad}call HierarchyTail({count}, {modes}, k, {scattering}, {coupling}, &",
            f"{pad}    {self.state}(1, {index}), ayprime(1, {index}))",
        ]

    def assignment(self, p: Parser, indent: int) -> list[str]:
        number, pad = p.number, "    " * indent
        target = p.expression()
        p.expect("=")
        value = p.expression()
        p.end()
        if not isinstance(target, Ref):
            p.fail("expected 'name = expression'")
        while isinstance(value, Paren):
            value = value.inner
        base, primes, index = target.name, "'" * target.primes, target.args
        total, start = None, None
        match value:
            case Ref("sum", 0, [term]):
                total = term
            case Binary("+", start, Ref("sum", 0, [term])):
                total = term
        if total is not None:
            if not self.loops or index is not None:
                p.fail("a sum needs a loop and a name without indices")
            return self.sum(base + primes, start, total, number, indent)
        mode = any(x in self.mode_by_mode for x in references(value))
        context = Context(number, mode=mode)
        names: set[str] = set()
        if index is not None and base in self.families:  # an equation of motion for one multipole
            if primes != "'":
                p.fail("only derivatives of variables can be assigned")
            lhs = self.element(target, context, names)
            code = self.code(value, names, context)
            self.use(names, number)
            ell = index[-1]
            exact = int(ell.text) if isinstance(ell, Num) else None
            self.equation(base, exact, exact, number)
            result = [f"{pad}{lhs} = {code}"]
        else:
            name = base + primes
            if index is None and base in self.families and base not in self.members:
                p.fail(f"'{name}' is a family of multipoles: give one of them, {base}(l)' = ...")
            if index is not None and not (len(index) == 1 and show(index[0]) in ("nu", "iq")):
                p.fail("only values for each eigenstate, x(nu), can have an index")
            code = self.code(value, names, context)
            self.use(names, number)
            if re.search(r"<|>|==|/=|\.or\.|\.and\.", code) and "merge(" not in code:
                self.logical.add(name)
            evolved = primes == "'" and self.is_evolved(base, number)
            if index:  # one value for each eigenstate
                self.indexed.add(name)
            self.assign(name, number, bool(names & self.vector) and not index)
            lhs = fortran_name(name) + (f"({show(index[0])})" if index else "")
            if evolved:
                family, ell = self.members[base]
                self.equation(family, int(ell), int(ell), number)
                place = f"ayprime({'m' if mode else ':'}, {self.families[family].at(ell)})"
            if mode:
                if evolved:
                    self.assigned[name][-1].used = True
                    lhs = place
                elif name in self.vector:
                    lhs += "(m)"
                result = [f"{pad}{lhs} = {code}"]
            else:
                result = [f"{pad}{lhs} = {code}"] if code != lhs else []
                if evolved:
                    result.append(f"{pad}{place} = {lhs}")
        if mode:
            result = [f"{pad}do m = 1, W", *("    " + x for x in result), f"{pad}end do"]
        return result

    def sum(self, name: str, start: Node | None, term: Node, number: int, indent: int) -> list[str]:
        """x = start + sum(term): the terms of the innermost loop are added to start one at a time"""
        loop = self.loops[-1]
        names: set[str] = set()
        first = self.code(start, names, Context(number)) if start else "0"
        self.use(names, number)
        term_names: set[str] = set()
        code = self.code(term, term_names, Context(number))
        self.use(term_names, number)
        vector = bool((names | term_names) & self.vector)
        if name in loop["sums"]:
            line, path = loop["lines"][name]
            if line != number and self.possible(*self.path, *path) is not None:
                raise FormatError(f"line {number}: '{name}' is assigned twice (also line {line})")
        loop["lines"].setdefault(name, (number, tuple(self.path)))
        if name not in loop["sums"]:
            # set before the loop, on the path to it
            path, self.path = self.path, list(loop["path"])
            self.assign(name, number, vector, loop["scope"])
            self.path = path
            loop["sums"][name] = f"{fortran_name(name)} = {first}"
        elif vector:
            self.vector.add(name)
        target = fortran_name(name)
        return [f"{'    ' * indent}{target} = {target} + {code}"]

    def loop(self, p: Parser, line: Line, indent: int) -> list[str]:
        number, pad = p.number, "    " * indent
        names: set[str] = set()
        context = Context(number, integers=True, index=True)
        if p.accept("for"):
            index = p.expect("nu", "iq")
            p.expect("=")
            p.expect("1")
            p.expect("..")
            ranges = [("1", self.code(p.expression(), names, context), False)]
        else:
            p.expect("momenta")
            index = p.expect("iq")
            if not self.momenta:
                p.fail("there is no 'momenta' declaration")
            evolved, every = (self.code(x, names, context) for x in self.momenta)
            ranges = [("1", evolved, False), (f"{evolved} + 1", every, True)]
        p.expect(":")
        p.end()
        self.use(names, number)
        self.loops.append({"path": tuple(self.path), "scope": self.scope, "sums": {}, "lines": {}})
        loops = []
        for low, high, unevolved in ranges:
            self.count += 1
            self.scope = self.loops[-1]["scope"] + (self.count,)
            self.unevolved = unevolved
            if not unevolved:
                typical = 3 if index == "iq" else 1
                loops.append(f"{pad}!DIR$ LOOP COUNT MIN({typical}), AVG({typical})")
            loops.append(f"{pad}do {index} = {low}, {high}")
            self.path.append(("atom", f"loop over {index} up to {high}"))
            loops += self.statements(line.block, indent + 1)
            self.path.pop()
            loops.append(f"{pad}end do")
        self.unevolved = False
        loop = self.loops.pop()
        self.scope = loop["scope"]
        return [f"{pad}{x}" for x in loop["sums"].values()] + loops

    def call(self, p: Parser, indent: int) -> list[str]:
        number, pad = p.number, "    " * indent
        p.expect("call")
        results = p.expressions()
        if p.accept("="):
            routine = p.expression()
            while isinstance(routine, Paren):
                routine = routine.inner
        else:
            routine, results = (results[0], []) if len(results) == 1 else (None, [])
        p.end()
        if not isinstance(routine, Ref) or routine.args is None or routine.primes:
            p.fail("expected 'call a, b = routine(arguments)'")
        name = routine.name
        mode = name in self.mode_by_mode
        if not (mode or "%" in name or name in self.routines_called):
            p.fail(f"unknown routine '{name}'")
        names: set[str] = set()
        arguments = self.arguments(routine.args, names, Context(number, mode=mode))
        self.use(names, number)
        targets = []
        for result in results:
            if not isinstance(result, Ref):
                p.fail("the outputs of a call are names")
            target = result.name + "'" * result.primes
            index = f"({', '.join(map(show, result.args))})" if result.args is not None else ""
            if index:
                self.indexed.add(target)
            self.assign(target, number, bool(names & self.vector) and not index)
            # an output need not be used
            self.assigned[target][-1].used = True
            targets.append(fortran_name(target) + index)
        code = f"{pad}call {name}({', '.join(arguments + targets)})"
        if mode:
            return [f"{pad}do m = 1, W", "    " + code, f"{pad}end do"]
        return [code]

    def hierarchy(self, p: Parser, line: Line, indent: int) -> list[str]:
        number = p.number
        p.expect("hierarchy")
        name = p.name()
        momentum = bool(p.accept("("))
        if momentum:
            p.expect("iq")
            p.expect(")")
        for word in (",", "l", "="):
            p.expect(word)
        start = p.expression()
        p.expect("..")
        top = p.expression()
        p.expect(":")
        p.end()
        if name not in self.families or self.families[name].momentum != momentum:
            p.fail(f"'{name}' is not a family with these indices")
        if not (isinstance(start, Num) and start.text.isdigit()):
            p.fail("a hierarchy starts from a number")
        first, family = int(start.text), self.families[name]
        names: set[str] = set()
        lmax = self.code(top, names, Context(number, integers=True, index=True))
        parts: dict[str, tuple[Node, Node, int]] = {}
        tail = None
        for entry in line.block:
            if not entry.text:
                continue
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
                if tail or len(equation) != 1 or equation[0].block:
                    q.fail("one tail, with one equation")
                tail = (count, modes, speed, scattering, coupling)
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
            if key in parts:
                q.fail(f"second '{key}' equation of this hierarchy")
            parts[key] = (left, right, entry.number)
        for key in ("general", "last", "start" if tail else "general"):
            if key not in parts:
                p.fail(f"the hierarchy has no {'recursion' if key == 'general' else key + ' equation'}")

        def equation(key: str, ell: str, anchor: str, origin: str) -> str:
            left, right, where = parts[key]
            here = "3" if key == "start" else "l"
            wanted = f"{name}({'iq, ' if momentum else ''}{here})'"
            if show(left) != wanted:
                raise FormatError(f"line {where}: expected {wanted} =")
            while isinstance(right, Paren):
                right = right.inner
            used: set[str] = set()
            self.line = where
            code = self.code(right, used, Context(where, ell=ell, own=name, anchor=anchor, origin=origin))
            self.use(used, where)
            return code

        def expression(node: Node) -> str:
            code = self.code(node, names, Context(number))
            self.line = number
            return code

        def under(condition, make):
            self.path.append(condition)
            result = make()
            self.path.pop()
            return result

        def tail_call(pad: str) -> list[str]:
            count, coupling, scattering = (expression(tail[i]) for i in (0, 4, 3))
            speed = expression(tail[2])
            return [
                f"{pad}    ix = {family.at('3')}",
                f"{pad}    ayprime(:, ix) = {equation('start', '3', 'ix', '3')}",
                f"{pad}    call HierarchyTail({count}, {tail[1]}, {speed}, {scattering}, {coupling}, &",
                f"{pad}        {self.state}(1, ix), ayprime(1, ix))",
            ]

        def loop(pad: str, top: str) -> list[str]:
            return [
                f"{pad}! Index the hierarchy loops by l directly rather than by a running index, so they vectorize",
                f"{pad}ix = {family.at('0')}",
                f"{pad}do l = {first}, {top}",
                f"{pad}    ayprime(:, ix + l) = {equation('general', 'l', 'ix + l', 'l')}",
                f"{pad}end do",
            ]

        def last(pad: str) -> list[str]:
            result = [f"{pad}ix = {family.at(lmax)}", f"{pad}ayprime(:, ix) = {equation('last', lmax, 'ix', 'l')}"]
            if "closed_end" in parts:
                result.append(
                    f"{pad}if (State%closed) ayprime(:, ix) = merge({equation('closed_end', lmax, 'ix', 'l')}, "
                    f"ayprime(:, ix), abs(Kf(:, {lmax})) < 1e-6_dl)"
                )
            return result

        pad = "    " * indent
        inner = pad + "    "
        out = [f"{pad}! {x.comment}" for x in line.block if x.comment]
        count = expression(tail[0]) if tail else ""
        damped = ("atom", f"{count} > 0") if tail else ("not", True)
        undamped = ("not", damped)
        if first < 3:
            # The recursion also holds below the multipole where the damped modes start
            if not tail:
                p.fail("a hierarchy starting below l = 3 needs a tail")
            out += loop(pad, f"merge(2, {lmax} - 1, {count} > 0)")
            out += [f"{pad}if ({count} > 0) then", *under(damped, lambda: tail_call(pad)), f"{pad}else"]
            out += [*under(undamped, lambda: last(inner)), f"{pad}end if"]
        else:
            keyword = "if"
            if tail:
                out += [f"{pad}if ({count} > 0) then", *under(damped, lambda: tail_call(pad))]
                keyword = "else if"
            out.append(f"{pad}{keyword} ({lmax} > {first - 1}) then")
            out += under(undamped, lambda: [*loop(inner, f"{lmax} - 1"), *last(inner)])
            out.append(f"{pad}end if")
        self.line = number
        self.equation(name, first, None, number)
        self.use(names, number)
        return out

    # ---------------------------------------------------------------------------------------------- output

    def reset(self) -> None:
        self.assigned: dict[str, list[Assignment]] = {}
        self.equations: list[tuple] = []  # family, first and last multipole, conditions, line
        self.requirements: list[tuple] = []  # family, multipole, conditions, line: needs an equation
        self.referenced: dict[str, int] = {}
        self.evolved: dict[tuple[str, str], list[tuple]] = {}
        self.absent: dict[str, int] = {}  # family -> first multipole with no derivative in tight coupling
        self.free: set[str] = set()
        self.path: list = []  # conditions of the statement being translated
        self.in_tight_block = False
        self.tight_sets: set[str] = set()
        self.before_tight: dict[str, int] = {}  # assignments of the names before the tight_modes block
        self.unevolved = False
        self.scope: tuple = ()
        self.count = 0
        self.loops: list[dict] = []
        self.state = "ay"

    def declarations(self, pad: str, exclude: set[str]) -> list[str]:
        local = [x for x in self.assigned if " " not in x and x not in self.outputs | self.constants | exclude]
        cases: dict[str, str] = {}
        for name in local:
            other = cases.setdefault(fortran_name(name).lower(), fortran_name(name))
            if other != fortran_name(name):
                raise FormatError(f"line {self.assigned[name][0].line}: '{name}' and '{other}' are the same in Fortran")
        result = []
        declared: set[str] = set()
        for start, is_vector, is_logical in (
            ("real(dl) ::", False, False),
            ("real(dl), dimension(W) ::", True, False),
            ("logical", False, True),
            ("logical", True, True),
        ):
            group = [
                fortran_name(x) for x in local if (x in self.vector) == is_vector and (x in self.logical) == is_logical
            ]
            # (x' and a name xdot are the same Fortran variable)
            group = [x for x in dict.fromkeys(group) if x not in declared]
            declared.update(group)
            if is_vector and not is_logical:
                group += sorted(self.free)
            group = [f"{x}(max_nu)" if x in self.indexed else x for x in group]
            if is_vector and is_logical:
                group = [f"{x}(W)" for x in group]
            for i in range(0, len(group), 8):
                result.append(f"{pad}{start} {', '.join(group[i : i + 8])}")
        return result

    def check_equations(self) -> None:
        """Every variable that is read, or referred to by number, has an equation wherever that happens"""
        for family, ell, path, number in self.requirements:
            covering = [
                x[3]
                for x in self.equations
                if x[0] == family and x[1] is not None and x[1] <= ell and (x[2] is None or ell <= x[2])
            ]
            if path is None:
                if not covering:
                    raise FormatError(f"line {number}: {family}({ell}) has no equation")
            elif (case := self.uncovered(path, covering)) is not None:
                raise FormatError(f"line {number}: {family}({ell}) has no equation when {describe(case)}")
        for family, first, _, path, number in self.equations:
            if ("not", self.all_tight) in path and (first is None or first < self.absent.get(family, first + 1)):
                raise FormatError(
                    f"line {number}: {family}({first}) has an equation only without tight coupling, so must be listed "
                    "in absent_in_tight_coupling (modes of a batch can still be tightly coupled)"
                )
        for family, number in self.referenced.items():
            if not any(x[0] == family for x in self.equations):
                raise FormatError(f"line {number}: variable {family} has no equation")

    def check_used(self) -> None:
        unused = [
            (record.line, name)
            for name, records in self.assigned.items()
            for record in records
            if not record.used
            and name not in self.outputs | self.constants
            and not (name.endswith("'") and name[:-1] in self.members)
        ]
        if unused:
            line, name = min(unused)
            raise FormatError(f"line {line}: '{name}' is assigned but never used")

    def block(self) -> str:
        self.vector = set(self.per_mode) | set(self.outputs) | set(ADDRESSABLE)
        self.logical: set[str] = set()
        self.all_tight = ("atom", "EV%TightCoupling")
        # repeated as whether a name is per mode can depend on later assignments
        for _ in range(3):
            self.reset()
            body = self.statements(self.body, 2)
        self.check_equations()
        self.check_used()
        head = [
            "    block",
            "        integer l, ix, iq, nu, m",
            "        logical mixed",
            *self.declarations("        ", set()),
            "",
            "        ! Only some modes of a batch tightly coupled",
            "        mixed = W > 1 .and. any(tight) .and. .not. EV%TightCoupling",
            "",
        ]
        lines = [wrap(x) for x in head + body + ["    end block"]]
        return HEADER + BLOCK_HEADER + "\n" + "\n".join(lines) + "\n"

    def routine(self, line: Line) -> list[str]:
        """A subroutine giving quantities of one eigenstate, from the state y"""
        self.line = line.number
        match = re.match(r"routine (\w+)\(EV, y, a, nu\) gives (\w+(?:, \w+)*):$", line.text)
        if not match or not line.block:
            raise FormatError(f"line {line.number}: expected 'routine name(EV, y, a, nu) gives x, y:' and a block")
        name, results = match[1], match[2].split(", ")
        saved = self.time, self.supplied
        self.time = {"a"}
        self.supplied = self.supplied | {"EV", "y", "a", "nu"}
        for _ in range(3):
            self.reset()
            self.state = "y"
            body = self.statements(line.block, 1)
        for result in results:
            if result not in self.assigned:
                raise FormatError(f"line {line.number}: '{result}' is not assigned")
            for record in self.assigned[result]:
                record.used = True
        self.check_used()
        declarations = self.declarations("    ", set(results))
        self.time, self.supplied = saved
        head = [f"    subroutine {name}(EV, y, a, nu, {', '.join(results)})"]
        if line.comment:
            head.append(f"    ! {line.comment}")
        head += [
            "    type(EvolutionVars), intent(in) :: EV",
            "    real(dl), intent(in) :: y(W, *), a",
            "    integer, intent(in) :: nu",
            f"    real(dl), intent(out), dimension(W) :: {', '.join(results)}",
            "    integer iq",
            *declarations,
            "",
        ]
        return [*head, *body, "", f"    end subroutine {name}"]

    def generate(self) -> dict[str, str]:
        block = self.block()
        routines = []
        for line in self.routines:
            routines += [""] + self.routine(line)
        comment = [
            "    !",
            "    ! Integrals of the scalar equations needed outside them, as internal procedures of a routine that",
            "    ! defines the integer parameter W.",
        ]
        for number, assumption in zip(self.assumption_lines, self.assumptions, strict=True):
            for atom in atoms(assumption):
                if atom not in self.tested:
                    raise FormatError(f"line {number}: '{atom}' is not a test made by the equations")
        integrals = HEADER + "\n".join(comment + [wrap(x) for x in routines]) + "\n"
        return {"equations_scalar.f90": block, "equations_scalar_integrals.f90": integrals}


def references(node: Node) -> list[str]:
    """The names in an expression"""
    own = [node.name + "'" * node.primes] if isinstance(node, Ref) else []
    return own + [x for child in children(node) for x in references(child)]


def closing_bracket(code: str) -> int:
    """Position of the bracket closing the one code starts with"""
    depth = 0
    for i, char in enumerate(code):
        depth += {"(": 1, ")": -1}.get(char, 0)
        if not depth:
            return i
    return -1


def wrap(line: str) -> str:
    """Break long lines at blanks"""
    if len(line) <= MAX_LINE:
        return line
    indent = " " * (len(line) - len(line.lstrip()))
    if line.lstrip().startswith("! ==="):
        line = re.sub("=+", lambda match: match[0][: max(3, len(match[0]) - len(line) + MAX_LINE)], line)
    if line.lstrip().startswith("!"):
        cut = line.rfind(" ", 0, MAX_LINE)
        return line[:cut] + "\n" + wrap(f"{indent}! {line[cut + 1 :]}")
    indent += "    "
    result = []
    while len(line) > MAX_LINE:
        cut = line.rfind(" ", len(indent) + 20, MAX_LINE - 2)
        if cut < 0:
            raise FormatError(f"cannot break line: {line}")
        result.append(line[:cut] + " &")
        line = indent + line[cut + 1 :]
    return "\n".join(result + [line])


def generate(equations: Path) -> dict[str, str]:
    """The text of each generated file, by name. Raises FormatError, naming the line, for anything wrong"""
    generator = Generator()
    try:
        generator.read_file(equations)
        return generator.generate()
    except FormatError:
        raise
    except Exception as error:
        # a case without its own message still names the line
        raise FormatError(f"line {generator.line}: cannot be translated ({type(error).__name__}: {error})") from error


def main() -> None:
    here = Path(__file__).resolve().parent
    if len(sys.argv) == 1:
        equations, output = here / "scalar.eqs", here.parent
    elif len(sys.argv) == 3:
        equations, output = Path(sys.argv[1]), Path(sys.argv[2])
    else:
        sys.exit(__doc__)
    try:
        files = generate(equations)
    except FormatError as error:
        sys.exit(f"{equations}: {error}")
    for name, code in files.items():
        with open(output / name, "w", encoding="utf-8", newline="\n") as file:
            file.write(code)


if __name__ == "__main__":
    main()
