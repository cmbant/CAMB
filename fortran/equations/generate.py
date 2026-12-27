"""Write the Fortran of the scalar equations from scalar.eqs.

With no arguments, rewrite fortran/equations_scalar.f90 and fortran/equations_scalar_integrals.f90 in place.
Otherwise: generate.py equations_file output_directory

The format is described in README.md. Expressions are copied token by token, so that their order and brackets, and
hence the arithmetic, are as written.
"""

import re
import sys
from dataclasses import dataclass, field
from pathlib import Path

TOKEN = re.compile(
    r"(?P<num>\d+\.\d*(?:[ed][+-]?\d+)?|\d+(?:[ed][+-]?\d+)?|\.\d+)"
    r"|(?P<name>[A-Za-z_]\w*(?:%\w+)*)"
    r"|(?P<op>\*\*|==|/=|<=|>=|\.\.|[-+*/(),<>=:'\[\]])"
    r"|(?P<space>\s+)"
)
# Names of Fortran functions, copied as they are
FUNCTIONS = {"sqrt", "min", "max", "abs", "any", "size", "associated", "exp", "log", "merge", "f_K"}
LOOP_INDICES = {"l", "iq", "nu"}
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
            while indent < stack[-1][0]:
                stack.pop()
            if indent > stack[-1][0]:
                parents = [x for x in stack[-1][1] if x.text]
                if not parents:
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


def tokens(text: str, number: int) -> list[tuple[str, str]]:
    result, position = [], 0
    while position < len(text):
        match = TOKEN.match(text, position)
        if not match:
            raise FormatError(f"line {number}: cannot read '{text[position:]}'")
        if match.lastgroup != "space":
            result.append((match.lastgroup, match.group()))
        position = match.end()
    return result


def closing(toks: list[tuple[str, str]], start: int, number: int) -> int:
    """Index of the bracket closing the one at start"""
    depth = 0
    for i in range(start, len(toks)):
        if toks[i][1] in ("(", "["):
            depth += 1
        elif toks[i][1] in (")", "]"):
            depth -= 1
            if not depth:
                return i
    raise FormatError(f"line {number}: unclosed bracket")


def split_top(text: str, separator: str = ",") -> list[str]:
    """Split at separators outside brackets (= does not split ==, /=, <= or >=)"""
    parts, depth, last = [], 0, 0
    for i, char in enumerate(text):
        if char in "([":
            depth += 1
        elif char in ")]":
            depth -= 1
        elif char == separator and not depth:
            if char == "=" and (text[i - 1] in "=/<>" or text[i + 1 : i + 2] == "="):
                continue
            parts.append(text[last:i])
            last = i + 1
    parts.append(text[last:])
    return [x.strip() for x in parts]


def fortran_name(name: str) -> str:
    base = name.rstrip("'")
    primes = len(name) - len(base)
    return base + "d" * (primes - 1) + "dot" if primes else base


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
    test: bool = False  # whole numbers are integers
    mode: bool = False  # one mode at a time, index m
    ell: str = ""  # value of l in a hierarchy equation
    own: str = ""  # family of the hierarchy, whose neighbouring multipoles are indexed from ix
    anchor: str = ""  # Fortran index of the multipole the equation is for
    origin: str = ""  # that multipole: "l" or a number


class Generator:
    def __init__(self, path: Path):
        self.time: set[str] = set()
        self.per_mode: set[str] = set()
        self.per_mode_l: set[str] = set()
        self.constants: set[str] = set()
        self.outputs: set[str] = set()
        self.mode_by_mode: set[str] = set()
        self.defines: dict[str, str] = {}
        self.families: dict[str, Family] = {}
        self.members: dict[str, tuple[str, str]] = {}  # variable name -> family, multipole
        self.not_evolved: dict[str, str] = {}  # momentum family -> its value for momenta that are not evolved
        self.momenta = ("", "")  # number of evolved momenta, number of all momenta
        lines = read_lines(path)
        split = next((i for i, x in enumerate(lines) if x.text == "equations"), None)
        if split is None:
            raise FormatError("no 'equations' line")
        self.header(lines[:split])
        rest = lines[split + 1 :]
        first_routine = next((i for i, x in enumerate(rest) if x.text.startswith("routine ")), len(rest))
        self.body = rest[:first_routine]
        self.routines = [x for x in rest[first_routine:] if x.text]
        self.supplied = self.time | self.per_mode | self.per_mode_l | self.constants | self.outputs

    # ---------------------------------------------------------------------------------------------- header

    def header(self, lines: list[Line]) -> None:
        for line in lines:
            if not line.text:
                continue
            word, _, rest = line.text.partition(" ")
            if word in ("time", "per_mode", "per_mode_l", "constants", "output", "mode_by_mode"):
                getattr(self, "outputs" if word == "output" else word).update(rest.split())
            elif word == "define":
                name, _, value = rest.partition("=")
                self.defines[name.strip()] = value.strip()
            elif word == "momenta":
                match = re.match(r"iq = 1 \.\. (\S+), evolved for iq <= (\S+)$", rest)
                if not match:
                    raise FormatError(f"line {line.number}: expected 'momenta iq = 1 .. n, evolved for iq <= m'")
                self.momenta = (match[2], match[1])
            elif word == "variables":
                for entry in line.block:
                    self.variable(entry)
            else:
                raise FormatError(f"line {line.number}: unknown declaration '{word}'")

    def variable(self, line: Line) -> None:
        if not line.text:
            return
        if match := re.match(r"not_evolved (\w+)\(iq, l\) = (.+)$", line.text):
            self.not_evolved[match[1]] = match[2]
        elif match := re.match(r"(\w+)(\(l\)|\(iq, l\))?\s+at\s+(.+)$", line.text):
            name, indices, index = match.groups()
            self.families[name] = Family(name, index.strip(), indices == "(iq, l)")
            if not indices:
                self.members[name] = (name, "0")
        elif match := re.match(r"([\w ]+?)\s*=\s*(.+)$", line.text):
            names = match[1].split()
            values = re.findall(r"(\w+)\((\d+)\)", match[2])
            if len(names) != len(values):
                raise FormatError(f"line {line.number}: names and members do not match")
            self.members.update(zip(names, values))
        else:
            raise FormatError(f"line {line.number}: cannot read variable declaration")

    # ---------------------------------------------------------------------------------------------- expressions

    def element(self, name: str, args: list[str], derivative: bool, context: Context, names: set[str]) -> str:
        """Fortran for multipole (and momentum) args of a variable"""
        family = self.families[name]
        number = context.number
        if len(args) != 1 + family.momentum:
            raise FormatError(f"line {number}: wrong number of indices for '{name}'")
        ell = args[-1]
        offset = None
        if name == context.own:
            if match := re.match(r"l\s*(?:([+-])\s*(\d+))?$", ell):
                if context.origin == "l":
                    offset = int(f"{match[1] or '+'}{match[2] or 0}")
            elif re.match(r"\d+$", ell) and context.origin.isdigit():
                offset = int(ell) - int(context.origin)
        names.add("ay")
        if family.momentum and self.unevolved:
            if name not in self.not_evolved:
                raise FormatError(f"line {number}: '{name}' is not defined for momenta that are not evolved")
            value = self.not_evolved[name]
            if derivative:
                value = re.sub(r"\b(\w+)\(l\)", r"\1(l)'", value)
            code = self.expression(value, names, Context(number, mode=context.mode, ell=ell))
            return f"({code})"
        self.referenced.setdefault(name, number)
        array = "ayprime" if derivative else self.state
        if offset is not None:
            index = context.anchor + (f" + {offset}" if offset > 0 else f" - {-offset}" if offset else "")
        else:
            index = family.at(self.expression(ell, names, Context(number, test=True, ell=context.ell)))
        return f"{array}({'m' if context.mode else ':'}, {index})"

    def expression(self, text: str, names: set[str], context: Context) -> str:
        """Fortran for an expression. The names used are added to names"""
        number = context.number
        toks = tokens(text, number)
        out: list[str] = []
        subscripts: list[bool] = []  # for each open bracket, whether it holds integer indices
        i = 0
        while i < len(toks):
            kind, tok = toks[i]
            previous = toks[i - 1][1] if i else ""
            following = toks[i + 1][1] if i + 1 < len(toks) else ""
            if kind == "num":
                value = tok.replace("d", "e")
                whole = re.fullmatch(r"\d+", value)
                if previous == "**" or any(subscripts) or (whole and context.test):
                    out.append(tok)
                else:
                    out.append(f"{value}._dl" if whole else f"{value}_dl")
            elif kind == "name":
                if tok in ("and", "or", "not"):
                    out.append(".not. " if tok == "not" else f" .{tok}. ")
                elif tok == "where" and following == "(":
                    end = closing(toks, i + 1, number)
                    args = split_top(joined(toks[i + 2 : end]))
                    mask, a, b = (self.expression(x, names, context) for x in args)
                    out.append(f"merge({a}, {b}, {mask})")
                    i = end
                elif tok in self.families and following == "(":
                    end = closing(toks, i + 1, number)
                    args = split_top(joined(toks[i + 2 : end]))
                    derivative = end + 1 < len(toks) and toks[end + 1][1] == "'"
                    out.append(self.element(tok, args, derivative, context, names))
                    i = end + derivative
                else:
                    primes = 0
                    while i + 1 + primes < len(toks) and toks[i + 1 + primes][1] == "'":
                        primes += 1
                    i += primes
                    name = tok + "'" * primes
                    following = toks[i + 1][1] if i + 1 < len(toks) else ""
                    if name in self.per_mode_l:
                        names.add(name)
                        first = "m" if context.mode else ":"
                        if following == "(":
                            out.append(f"{name}({first}, ")
                            subscripts.append(True)
                            i += 1
                        else:
                            out.append(f"{name}({first}, :)")
                    elif name in self.defines:
                        for _, x in tokens(self.defines[name], number):
                            if x in self.supplied or x in self.defines:
                                names.add(x)
                        value = self.expression(self.defines[name], names, context)
                        after = toks[i + 1][1] if i + 1 < len(toks) else ""
                        out.append(f"({value})" if needs_brackets(value, previous, after) else value)
                    elif name == "l" and context.ell:
                        out.append(context.ell)
                    elif "%" in name or name in FUNCTIONS or name in LOOP_INDICES or name in self.mode_by_mode:
                        out.append(name)
                    else:
                        names.add(name)
                        code = fortran_name(name)
                        if context.mode:
                            if name in ("ay", "ayprime", "OutputSources", "CustomSources"):
                                code += "(m, :)"
                            elif name in self.vector:
                                code += "(m)"
                                # an argument of a function: pass the value
                                if previous in ("(", ",") and following in (",", ")") and name not in self.supplied:
                                    code = f"({code})"
                        out.append(code)
            elif tok in ("(", "["):
                before = toks[i - 1] if i else ("", "")
                subscripts.append(
                    before[0] == "name"
                    and ("%" in before[1] or before[1] in self.indexed or "%" in self.defines.get(before[1], ""))
                )
                out.append(tok)
            elif tok in (")", "]"):
                subscripts.pop()
                out.append(tok)
            elif tok == ",":
                out.append(", ")
            elif tok in ("+", "-"):
                unary = not i or previous in ("(", "[", ",", "=", "*", "/", "<", ">", "not", "and", "or")
                out.append(tok if unary else f" {tok} ")
            elif tok in ("==", "/=", "<", ">", "<=", ">=", "="):
                out.append(f" {tok} ")
            else:
                out.append(tok)
            i += 1
        return "".join(out)

    def arguments(self, text: str, names: set[str], context: Context) -> list[str]:
        """Arguments of a call. Local per mode values are passed in brackets, i.e. as values"""
        result = []
        for argument in split_top(text) if text else []:
            code = self.expression(argument, names, context)
            single = re.fullmatch(r"\w+'*", argument) and not code.startswith("(")
            addressable = ("ay", "ayprime", "OutputSources", "CustomSources")
            if single and argument in self.vector and argument not in self.supplied and argument not in addressable:
                code = f"({code})"
            result.append(code)
        return result

    # ---------------------------------------------------------------------------------------------- analysis

    def use(self, names: set[str], number: int) -> None:
        for name in names:
            if name in self.supplied or name in self.defines or name == "ay":
                continue
            if name not in self.assigned:
                raise FormatError(f"line {number}: '{name}' is used before it is assigned")
            self.used[name] = number

    def is_vector(self, names: set[str]) -> bool:
        return bool(names & self.vector)

    def assign(
        self,
        name: str,
        number: int,
        facts: frozenset,
        vector: bool,
        sets: set[str],
        scope: tuple | None = None,
    ) -> None:
        """Record an assignment. It may not repeat another one that can be on the same path: under tests that are
        not exclusive, in the same or an enclosing loop"""
        if name in self.defines or name in self.per_mode or name in self.time:
            raise FormatError(f"line {number}: '{name}' cannot be assigned")
        scope = self.scope if scope is None else scope
        previous = self.assigned.setdefault(name, [])
        if name not in sets:
            for other, other_scope in previous:
                shared = min(len(scope), len(other_scope))
                exclusive = any((test, not value) in facts for test, value in other)
                if not exclusive and scope[:shared] == other_scope[:shared]:
                    raise FormatError(f"line {number}: '{name}' is assigned twice on one path")
        previous.append((facts, scope))
        if vector or name in sets:
            self.vector.add(name)

    def is_evolved(self, member: tuple[str, str], facts: frozenset) -> bool:
        """Whether an assignment of the derivative is an equation of motion: the variable has been read under tests
        that all hold here. (Values set by the tight coupling approximation are not equations.)"""
        single = {x for x in facts if " and " not in x[0]}
        return not self.in_tight_block and any(
            {x for x in read if " and " not in x[0]} <= single for read in self.evolved.get(member, [])
        )

    # ---------------------------------------------------------------------------------------------- statements

    def statements(self, lines: list[Line], indent: int, facts: frozenset, sets: set[str]) -> list[str]:
        out: list[str] = []
        pad = "    " * indent
        i = 0
        while i < len(lines):
            line = lines[i]
            i += 1
            text, number = line.text, line.number
            if line.comment:
                out.append(f"{pad}! {line.comment}")
            if not text:
                continue
            context = Context(number)
            names: set[str] = set()
            if text.startswith("if ") and text.endswith(":"):
                chain = [(text[3:-1], line)]
                while i < len(lines) and re.match(r"(elif .*|else):$", lines[i].text):
                    other = lines[i]
                    chain.append((other.text[5:-1] if other.text.startswith("elif") else "", other))
                    i += 1
                excluded: set = set()
                for j, (test, branch) in enumerate(chain):
                    literals = set(excluded)
                    if j and branch.comment:
                        out.append(f"{pad}    ! {branch.comment}")
                    if test:
                        names = set()
                        condition = self.expression(test, names, Context(branch.number, test=True))
                        self.use(names, branch.number)
                        positive = literal(test)
                        literals |= set(positive)
                        if len(positive) == 1:
                            excluded.add((positive[0][0], not positive[0][1]))
                        else:
                            literals.add((test, True))
                            excluded.add((test, False))
                        head = "if" if j == 0 else "else if"
                        if condition.startswith("(") and closing_bracket(condition) == len(condition) - 1:
                            condition = condition[1:-1]
                        out.append(f"{pad}{head} ({condition}) then")
                    else:
                        literals = set(excluded)
                        out.append(f"{pad}else")
                    out += self.statements(branch.block, indent + 1, facts | literals, sets)
                out.append(f"{pad}end if")
            elif text.startswith("read "):
                for name in text.split()[1:]:
                    base = name.rstrip("'")
                    if base not in self.members:
                        raise FormatError(f"line {number}: '{base}' is not a variable")
                    family, ell = self.members[base]
                    index = self.families[family].at(ell)
                    array = "ayprime" if name != base else self.state
                    if name == base:
                        self.read_variables.setdefault((family, ell), number)
                        self.evolved.setdefault((family, ell), []).append(facts)
                    self.assign(name, number, facts, True, sets)
                    out.append(f"{pad}{fortran_name(name)} = {array}(:, {index})")
            elif text.startswith("tight_modes sets "):
                listed = [x.strip() for x in text[len("tight_modes sets ") : -1].split(",")]
                saved = [x for x in listed if x in self.assigned]
                self.vector.update(listed)
                out.append(f"{pad}if (any(tight)) then")
                out.append(f"{pad}    if (mixed) then")
                out.append(f"{pad}        ! values of the modes without tight coupling, restored below")
                out += [f"{pad}        {fortran_name(x)}_free = {fortran_name(x)}" for x in saved]
                self.free.update(f"{fortran_name(x)}_free" for x in saved)
                out.append(f"{pad}    end if")
                self.in_tight_block = True
                out += self.statements(line.block, indent + 1, facts | {("any_tight", True)}, sets | set(listed))
                self.in_tight_block = False
                out.append(f"{pad}    if (mixed) then")
                out += [
                    f"{pad}        {fortran_name(x)} = merge({fortran_name(x)}, {fortran_name(x)}_free, tight)"
                    for x in saved
                ]
                out.append(f"{pad}    end if")
                out.append(f"{pad}end if")
            elif text.startswith("absent_in_tight_coupling "):
                out.append(f"{pad}if (mixed) then")
                for family, first, last in re.findall(r"(\w+)\((\d+)\s*\.\.\s*([\w%]+)\)", text):
                    low = self.families[family].at(first)
                    high = self.families[family].at(self.expression(last, names, context))
                    out += [
                        f"{pad}    do ix = {low}, {high}",
                        f"{pad}        ayprime(:, ix) = merge(0._dl, ayprime(:, ix), tight)",
                        f"{pad}    end do",
                    ]
                out.append(f"{pad}end if")
            elif text.startswith("hierarchy "):
                out += self.hierarchy(line, indent)
            elif text.startswith(("for ", "momenta ")):
                out += self.loop(line, indent, facts, sets)
            elif text.startswith("add "):
                match = re.match(r"add l = (.+?) \.\. (.+?): (\w+)\((.+?)\)' = (.+)$", text)
                if not match:
                    raise FormatError(f'line {number}: expected "add l = a .. b: x(i)\' = term"')
                first, last, family, index, term = match.groups()
                low = self.expression(first, names, Context(number, test=True))
                high = self.expression(last, names, Context(number, test=True))
                target = self.element(family, [index], True, context, names)
                code = self.expression(term, names, context)
                self.use(names, number)
                added = f" - {code[1:]}" if code.startswith("-") else f" + {code}"
                out += [f"{pad}do l = {low}, {high}", f"{pad}    {target} = {target}{added}", f"{pad}end do"]
            elif text.startswith("zero "):
                for family, first, last in re.findall(r"(\w+)\((.+?) \.\. (.+?)\)'", text):
                    low, high = (
                        self.families[family].at(self.expression(x, names, Context(number, test=True)))
                        for x in (first, last)
                    )
                    self.equations.add((family, "*"))
                    out.append(f"{pad}ayprime(:, {low}:{high}) = 0")
            elif text.startswith("damped_modes "):
                match = re.match(
                    r"damped_modes (\w+)\((\w+)\): (\S+) modes (\w+) scattering (\S+) coupling (.+)$", text
                )
                if not match:
                    raise FormatError(f"line {number}: cannot read damped_modes")
                family, ell, count, modes, scattering, coupling = match.groups()
                index = self.families[family].at(ell)
                count, scattering, coupling = (
                    self.expression(x, names, context) for x in (count, scattering, coupling)
                )
                self.use(names, number)
                out.append(f"{pad}call HierarchyTail({count}, {modes}, k, {scattering}, {coupling}, &")
                out.append(f"{pad}    {self.state}(1, {index}), ayprime(1, {index}))")
            elif text in ("sources:", "transfers:"):
                array = "OutputSources" if text == "sources:" else "OutputTransfer"
                out.append(f"{pad}if (associated({array})) then")
                if array == "OutputSources":
                    out.append(f"{pad}    {array} = 0")
                out += self.statements(line.block, indent + 1, facts | {(text, True)}, sets)
                out.append(f"{pad}end if")
            elif match := re.match(r"(source|transfer)\s+(\w+)\s*=\s*(.+)$", text):
                what, which, value = match.groups()
                code = self.expression(value, names, context)
                self.use(names, number)
                target = f"OutputSources(:, {which})" if what == "source" else f"OutputTransfer(:, Transfer_{which})"
                out.append(f"{pad}{target} = {code}")
            elif text.startswith("call "):
                out += self.call(line, indent, facts, sets)
            else:
                out += self.assignment(line, indent, facts, sets)
        return out

    def assignment(self, line: Line, indent: int, facts: frozenset, sets: set[str]) -> list[str]:
        text, number = line.text, line.number
        pad = "    " * indent
        parts = split_top(text, "=")
        match = re.match(r"([A-Za-z_]\w*)(\(.*\))?('*)$", parts[0]) if len(parts) == 2 else None
        if not match:
            raise FormatError(f"line {number}: cannot read '{text}'")
        base, index, primes = match.groups()
        value = unbracket(parts[1])
        names: set[str] = set()
        mode = any(re.search(rf"(?<![\w%]){re.escape(x)}\(", value) for x in self.mode_by_mode)
        context = Context(number, mode=mode)
        if total := re.match(r"(?:(.*)\+\s*)?sum\((.*)\)$", value):
            if not self.loops:
                raise FormatError(f"line {number}: sum outside a loop")
            return self.sum(base + primes, total[1], total[2], number, indent, sets)
        if index and base in self.families:  # an equation of motion for one multipole
            if primes != "'":
                raise FormatError(f"line {number}: only derivatives of variables can be assigned")
            target = self.element(base, split_top(index[1:-1]), True, context, names)
            code = self.expression(value, names, context)
            self.use(names, number)
            self.equations.add((base, "*"))
            result = [f"{pad}{target} = {code}"]
        else:
            name = base + primes
            code = self.expression(value, names, context)
            self.use(names, number)
            if re.search(r"<|>|==|/=|\.or\.|\.and\.", code) and "merge(" not in code:
                self.logical.add(name)
            member = self.members.get(base) if primes == "'" else None
            evolved = member is not None and self.is_evolved(member, facts)
            if index:  # one value for each eigenstate
                self.indexed.add(name)
            self.assign(name, number, facts, self.is_vector(names) and not index, sets)
            target = fortran_name(name) + (index or "")
            if mode:
                if evolved:
                    self.equations.add(member)
                    self.used[name] = number
                    target = f"ayprime(m, {self.families[member[0]].at(member[1])})"
                elif name in self.vector:
                    target += "(m)"
                result = [f"{pad}{target} = {code}"]
            else:
                result = [f"{pad}{target} = {code}"] if code != target else []
                if evolved:
                    self.equations.add(member)
                    result.append(f"{pad}ayprime(:, {self.families[member[0]].at(member[1])}) = {target}")
        if mode:
            result = [f"{pad}do m = 1, W", *("    " + x for x in result), f"{pad}end do"]
        return result

    def sum(self, name: str, start: str | None, term: str, number: int, indent: int, sets: set[str]) -> list[str]:
        """x = start + sum(term): the terms of the innermost loop are added to start one at a time"""
        loop = self.loops[-1]
        names: set[str] = set()
        first = self.expression(start.strip(), names, Context(number)) if start else "0"
        self.use(names, number)
        term_names: set[str] = set()
        code = self.expression(term, term_names, Context(number))
        self.use(term_names, number)
        vector = self.is_vector(names | term_names)
        if name not in loop["sums"]:
            self.assign(name, number, loop["facts"], vector, sets, loop["scope"])
            loop["sums"][name] = f"{fortran_name(name)} = {first}"
        elif vector:
            self.vector.add(name)
        target = fortran_name(name)
        return [f"{'    ' * indent}{target} = {target} + {code}"]

    def loop(self, line: Line, indent: int, facts: frozenset, sets: set[str]) -> list[str]:
        number = line.number
        pad = "    " * indent
        names: set[str] = set()
        context = Context(number, test=True)
        if match := re.match(r"for (nu|iq) = 1 \.\. (.+):$", line.text):
            index = match[1]
            ranges = [("1", self.expression(match[2], names, context), False)]
        elif line.text == "momenta iq:":
            index = "iq"
            evolved = self.expression(self.momenta[0], names, context)
            ranges = [("1", evolved, False), (f"{evolved} + 1", self.expression(self.momenta[1], names, context), True)]
        else:
            raise FormatError(f"line {number}: cannot read loop")
        self.use(names, number)
        self.loops.append({"facts": facts, "scope": self.scope, "sums": {}})
        loops = []
        for low, high, unevolved in ranges:
            self.count += 1
            self.scope = self.loops[-1]["scope"] + (self.count,)
            self.unevolved = unevolved
            if not unevolved:
                typical = 3 if index == "iq" else 1
                loops.append(f"{pad}!DIR$ LOOP COUNT MIN({typical}), AVG({typical})")
            loops.append(f"{pad}do {index} = {low}, {high}")
            loops += self.statements(line.block, indent + 1, facts, sets)
            loops.append(f"{pad}end do")
        self.unevolved = False
        loop = self.loops.pop()
        self.scope = loop["scope"]
        return [f"{pad}{x}" for x in loop["sums"].values()] + loops

    def call(self, line: Line, indent: int, facts: frozenset, sets: set[str]) -> list[str]:
        number = line.number
        pad = "    " * indent
        parts = split_top(line.text[len("call ") :], "=")
        match = re.match(r"([\w%]+)\((.*)\)$", unbracket(parts[-1]))
        if not match or len(parts) > 2:
            raise FormatError(f"line {number}: expected 'call a, b = routine(arguments)'")
        results = split_top(parts[0]) if len(parts) == 2 else []
        routine = match[1]
        mode = routine in self.mode_by_mode
        names: set[str] = set()
        arguments = self.arguments(match[2], names, Context(number, mode=mode))
        self.use(names, number)
        targets = []
        for result in results:
            name, _, index = result.partition("(")
            self.call_outputs.add(name)
            if index:
                self.indexed.add(name)
            self.assign(name, number, facts, self.is_vector(names) and not index, sets)
            targets.append(fortran_name(name) + (f"({index}" if index else ""))
        code = f"{pad}call {routine}({', '.join(arguments + targets)})"
        if mode:
            return [f"{pad}do m = 1, W", "    " + code, f"{pad}end do"]
        return [code]

    def hierarchy(self, line: Line, indent: int) -> list[str]:
        number = line.number
        match = re.match(r"hierarchy (\w+)(\(iq\))?, l = (\d+) \.\. (.+):$", line.text)
        if not match:
            raise FormatError(f"line {number}: expected 'hierarchy name, l = first .. lmax:'")
        name, first = match[1], int(match[3])
        family = self.families[name]
        momentum = "iq, " if match[2] else ""
        names: set[str] = set()
        lmax = self.expression(match[4], names, Context(number, test=True))
        parts: dict[str, tuple[str, int]] = {}
        tail = None
        for entry in line.block:
            if not entry.text:
                continue
            if entry.text.startswith("tail "):
                tail = re.match(r"tail (\S+) modes (\w+)(?: speed (\S+))? scattering (\S+) coupling (.+):$", entry.text)
                if not tail:
                    raise FormatError(f"line {entry.number}: cannot read tail")
                equation = [x for x in entry.block if x.text]
                if len(equation) != 1:
                    raise FormatError(f"line {entry.number}: the tail needs one equation")
                parts["start"] = (equation[0].text, equation[0].number)
                continue
            key, _, equation = entry.text.rpartition(": ")
            parts[key or "general"] = (equation, entry.number)

        def equation(key: str, ell: str, anchor: str, origin: str) -> str:
            text, where = parts[key]
            left, _, right = text.partition("=")
            here = "3" if key == "start" else "l"
            if left.strip() != f"{name}({momentum}{here})'":
                raise FormatError(f"line {where}: expected {name}({momentum}{here})' =")
            used: set[str] = set()
            context = Context(where, ell=ell, own=name, anchor=anchor, origin=origin)
            code = self.expression(unbracket(right.strip()), used, context)
            self.use(used, where)
            return code

        def tail_call(pad: str) -> list[str]:
            count, coupling, scattering = (
                self.expression(x, names, Context(number)) for x in (tail[1], tail[5], tail[4])
            )
            speed = self.expression(tail[3] or "k", names, Context(number))
            return [
                f"{pad}    ix = {family.at('3')}",
                f"{pad}    ayprime(:, ix) = {equation('start', '3', 'ix', '3')}",
                f"{pad}    call HierarchyTail({count}, {tail[2]}, {speed}, {scattering}, {coupling}, &",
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
        count = self.expression(tail[1], names, Context(number)) if tail else ""
        if first < 3:
            # The recursion also holds below the multipole where the damped modes start
            if not tail:
                raise FormatError(f"line {number}: a hierarchy starting below l = 3 needs a tail")
            out += loop(pad, f"merge(2, {lmax} - 1, {count} > 0)")
            out += [f"{pad}if ({count} > 0) then", *tail_call(pad), f"{pad}else", *last(inner), f"{pad}end if"]
        else:
            keyword = "if"
            if tail:
                out += [f"{pad}if ({count} > 0) then", *tail_call(pad)]
                keyword = "else if"
            out += [f"{pad}{keyword} ({lmax} > {first - 1}) then", *loop(inner, f"{lmax} - 1"), *last(inner)]
            out.append(f"{pad}end if")
        self.hierarchies[name] = min(first, self.hierarchies.get(name, first))
        self.use(names, number)
        return out

    # ---------------------------------------------------------------------------------------------- output

    def reset(self) -> None:
        self.assigned, self.used, self.read_variables, self.equations = {}, {}, {}, set()
        self.referenced: dict[str, int] = {}
        self.hierarchies: dict[str, int] = {}
        self.free: set[str] = set()
        self.call_outputs: set[str] = set()
        self.evolved: dict[tuple[str, str], list[frozenset]] = {}
        self.in_tight_block = False
        self.unevolved = False
        self.scope: tuple = ()
        self.count = 0
        self.loops: list[dict] = []
        self.state = "ay"

    def declarations(self, pad: str, exclude: set[str]) -> list[str]:
        local = [x for x in self.assigned if x not in self.outputs | self.constants | exclude]
        cases: dict[str, str] = {}
        for name in local:
            other = cases.setdefault(fortran_name(name).lower(), fortran_name(name))
            if other != fortran_name(name):
                raise FormatError(f"'{name}' and '{other}' are the same name in Fortran")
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

    def block(self) -> str:
        self.vector = set(self.per_mode) | set(self.outputs) | {"ay", "ayprime", "OutputSources", "CustomSources"}
        self.logical: set[str] = set()
        self.indexed: set[str] = set()
        # repeated as whether a name is per mode can depend on later assignments
        for _ in range(3):
            self.reset()
            body = self.statements(self.body, 2, frozenset(), set())
        for variable, number in self.read_variables.items():
            covered = self.hierarchies.get(variable[0], 10**6) <= int(variable[1])
            if not covered and variable not in self.equations and (variable[0], "*") not in self.equations:
                raise FormatError(f"line {number}: variable {variable[0]}({variable[1]}) has no equation")
        for family, number in self.referenced.items():
            if family not in self.hierarchies and not any(x[0] == family for x in self.equations):
                raise FormatError(f"line {number}: variable {family} has no equation")
        unused = set(self.assigned) - set(self.used) - self.call_outputs - self.outputs - self.constants
        unused = {x for x in unused if not (x.endswith("'") and x[:-1] in self.members)}
        if unused:
            raise FormatError(f"assigned but never used: {', '.join(sorted(unused))}")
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
        match = re.match(r"routine (\w+)\(EV, y, a, nu\) gives ([\w, ]+):$", line.text)
        if not match:
            raise FormatError(f"line {line.number}: expected 'routine name(EV, y, a, nu) gives x, y:'")
        name, results = match[1], split_top(match[2])
        saved = self.time, self.supplied
        self.time = {"a"}
        self.supplied = self.supplied | {"EV", "y", "a", "nu"}
        for _ in range(3):
            self.reset()
            self.state = "y"
            body = self.statements(line.block, 1, frozenset(), set())
        for result in results:
            if result not in self.assigned:
                raise FormatError(f"line {line.number}: '{result}' is not assigned")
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
        integrals = HEADER + "\n".join(comment + [wrap(x) for x in routines]) + "\n"
        return {"equations_scalar.f90": block, "equations_scalar_integrals.f90": integrals}


def closing_bracket(code: str) -> int:
    """Position of the bracket closing the one code starts with"""
    depth = 0
    for i, char in enumerate(code):
        depth += {"(": 1, ")": -1}.get(char, 0)
        if not depth:
            return i
    return -1


def needs_brackets(value: str, before: str, after: str) -> bool:
    """Whether the replacement of a definition used between these tokens must be bracketed to keep its meaning"""
    top, depth = "", 0
    for char in value:
        depth += {"(": 1, ")": -1}.get(char, 0)
        top += char if not depth and char != ")" else " "
    if re.search(r"\.(and|or|not)\.", top):
        return True  # a test combining conditions stays one condition wherever it is used
    tight = before in ("*", "/", "**", "-") or after in ("*", "/", "**")
    if tight and re.search(r" [+-] |^-| (==|/=|<=|>=|<|>) ", top):
        return True
    return (before in ("/", "**") or after == "**") and bool(re.search(r"[*/]", top))


def joined(toks: list[tuple[str, str]]) -> str:
    """The text of the tokens"""
    return "".join(f" {x} " if kind == "name" else x for kind, x in toks).strip()


def unbracket(text: str) -> str:
    """Remove brackets around a whole right hand side (used to continue it over lines)"""
    text = text.strip()
    if text.startswith("(") and closing(toks := tokens(text, 0), 0, 0) == len(toks) - 1:
        return text[1:-1].strip()
    return text


def literal(test: str) -> list[tuple[str, bool]]:
    """The test as (condition, value) facts that hold in the branch"""
    if " or " in test:
        return [(test, True)]
    result = []
    for part in test.split(" and "):
        part = part.strip()
        result.append((part[4:], False) if part.startswith("not ") else (part, True))
    return result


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
    """The text of each generated file, by name"""
    return Generator(equations).generate()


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
