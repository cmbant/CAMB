"""The transposed scalar equations, from the statements of scalar.eqs: written to fortran/equations_adjoint.f90 by
generate.py.

The equations are linear in the perturbation variables y: derivatives yprime = f(y) and sources s(y). For given
cotangents (weights) ypbar of yprime and sbar of the sources, the kernel accumulates the cotangents ybar of y,
with sum(ybar*y) = sum(ypbar*f(y)) + sum(sbar*s(y)), and those of the quantities that f and s depend on:
- the inputs of each mode, k, k2, Kf, denlk, denlk2 and polfack
- the time-only quantities ("background") that enter per mode expressions, collected in TScalarBackground, which
  ScalarBackground(EV, tau, sources, B) fills for the current model (State). Time-only code is never differentiated:
  their parameter derivatives come from ScalarBackground of neighbouring models.

The kernel is the transpose statement by statement: values needed by the partial derivatives are computed by a forward
sweep (only those), then the statements are reversed in reverse order with the same tests. Values that are assigned
more than once are saved and restored, and loop bodies are recomputed in the reverse loop.
"""

import re
import sys
from dataclasses import dataclass, field
from pathlib import Path
from types import SimpleNamespace

import generate as forward
from syntax import (
    Array,
    Binary,
    FormatError,
    Node,
    Num,
    Paren,
    Ref,
    Statement,
    Unary,
    children,
    number_only,
    parse_statements,
    read_lines,
    show,
)

# Models and outputs that are not supported: the tests (as written in the equations file) that are then false, with the
# Fortran condition for the model to be refused and why. These are mostly external routines that take perturbations,
# which would need hand-written transposes.
DARK_ENERGY = (".not. CP%DarkEnergy%is_cosmological_constant", "dark energy perturbations")
PERTURBED_21CM = ("CP%Do21cm", "21cm perturbations")
PERTURBED_XE = ("CP%Evolve_delta_xe", "perturbed ionization fraction")
WINDOWS = ("State%num_redshiftwindows > 0", "redshift windows")
CUSTOM = ("CP%CustomSources%num_custom_sources > 0", "custom sources")
ASSUMED = {
    "not EV%is_cosmological_constant": (False, DARK_ENERGY),
    "State%CP%Evolve_delta_xe": (False, PERTURBED_XE),
    "State%CP%Evolve_delta_xe and not EV%saha": (False, PERTURBED_XE),
    "State%CP%Evolve_delta_Ts": (False, PERTURBED_21CM),
    "line_21cm": (False, PERTURBED_21CM),
    "windows and size(OutputSources, 2) > 3": (False, WINDOWS),
    "custom": (False, CUSTOM),
    "want_lensing": (True, None),  # the kernel always has the three CMB sources
    "want_clxnu": (False, None),  # only used by transfer outputs, windows and custom sources
    "State%CP%Num_Nu_massive /= 0 and want_clxnu": (False, None),
}
SOURCES_TEST = "associated(OutputTransfer) or associated(OutputSources)"
# Fixed quadrature, not depending on the model
FIXED = {"State%NuPerturbations%nu_q", "State%NuPerturbations%nu_int_kernel"}
# Functions of time-only quantities that depend on the model: their values are members of the background
OPAQUE = {"f_K", "State%tanfunc"}
MAX_NQ = 100  # largest number of massive neutrino momenta
MODE_ARRAYS = {"Kf": "Kfbar", "denlk": "denlkbar", "denlk2": "denlk2bar", "polfack": "polfackbar"}
MODE_INPUTS = {"k": "kbar", "k2": "k2bar"}


def names_in(node: Node) -> list[str]:
    """Names, with primes, referred to by an expression (the indices of variables are not included)"""
    if isinstance(node, Ref):
        own = [node.name + "'" * node.primes]
        return own + [x for child in node.args or [] for x in names_in(child)]
    return [x for child in children(node) for x in names_in(child)]


def token(family: str, primes: int) -> str:
    """What a reference to a variable needs: values of derivatives (equations) or of variables (always known)"""
    return f"ayprime:{family}" if primes else ""


@dataclass
class Op:
    """A statement of the kernel: the forward code, and what is needed to transpose it"""

    kind: str  # "assign", "sum_init", "sum", "element", "source", "read", "if", "loop", "tight", "sources", ...
    fwd: list[str] = field(default_factory=list)
    writes: set[str] = field(default_factory=set)
    reads: set[str] = field(default_factory=set)
    target: str = ""  # per mode name assigned
    value: Node | None = None
    place: str = ""  # element of ayprime assigned ("(:, index)")
    blocks: list[list["Op"]] = field(default_factory=list)  # bodies of if, loop, tight and sources
    heads: list[str] = field(default_factory=list)  # their first lines
    data: dict = field(default_factory=dict)
    save: str = ""  # name of the saved previous value of the target


class Adjoint:
    def __init__(self, equations: Path):
        gen = forward.Generator()
        gen.read_file(equations)
        gen.generate()  # all the checks of the equations
        # the analysis of the main block, and the lines that assign equations of evolved variables
        self.evolved_lines: set[int] = set()
        is_evolved = gen.is_evolved

        def record(name: str, number: int) -> bool:
            result = is_evolved(name, number)
            if result:
                self.evolved_lines.add(number)
            return result

        gen.is_evolved = record
        gen.block()
        self.gen = gen
        self.vector = set(gen.vector)
        self.logical = set(gen.logical)
        self.given = gen.time | gen.per_mode | gen.per_mode_l | gen.constants  # names that are not assigned here
        lines = read_lines(equations)
        start = next(i for i, x in enumerate(lines) if x.text == "equations") + 1
        end = next((i for i, x in enumerate(lines) if x.text.startswith("routine ")), len(lines))
        self.statements = parse_statements(lines[start:end])
        # from here the generator only translates single statements and expressions, already checked
        gen.use = lambda *args, **kwargs: None
        gen.assign = lambda *args, **kwargs: None
        gen.equation = lambda *args, **kwargs: None
        gen.path = []
        self.used_tests: set[str] = set()
        self.sites: dict[str, list[tuple]] = {}  # time-only name -> (dimensions, expression, branch) of assignments
        self.members: dict[str, dict] = {}  # members of the background used by the kernel
        self.loops: list[str] = []
        self.unevolved = False
        self.bars: dict[str, str] = {}  # per mode names that have cotangents
        self.needs: set[str] = set()
        self.saves: dict[str, str] = {}  # saved values: name -> the variable they are copies of
        self.temporaries = 0

    # ---------------------------------------------------------------------------------------------- time-only values

    def is_time_only(self, name: str) -> bool:
        return name not in self.vector

    def find_sites(self, statements: list[Statement], branch: tuple) -> None:
        """The assignments of time-only names: their array dimensions, value and the branches they are in"""
        for s in statements:
            if s.kind == "if":
                for i, (_, _, _, body) in enumerate(self.branches(s)):
                    self.find_sites(body, (*branch, (s.number, i)))
            elif s.kind in ("for", "momenta"):
                self.loops.append(s.index)
                self.find_sites(s.body, branch)
                self.loops.pop()
            elif s.kind in ("tight_modes", "sources"):
                self.find_sites(s.body, branch)
            elif s.kind == "assign" and not self.element(s.target):
                name = s.target.name + "'" * s.target.primes
                if not self.is_time_only(name):
                    continue
                total = self.sum_of(s.value)
                dims = tuple(self.loops[:-1] if total else self.loops)
                if s.target.args is not None:
                    dims = tuple(show(x) for x in s.target.args)
                self.sites.setdefault(name, []).append((dims, self.canonical(s.value), branch))
            elif s.kind == "call":
                for result in s.results:
                    name = result.name + "'" * result.primes
                    if not self.is_time_only(name):
                        raise FormatError(f"line {s.number}: cannot transpose a call giving values of each mode")
                    dims = tuple(show(x) for x in result.args) if result.args else tuple(self.loops)
                    self.sites.setdefault(name, []).append((dims, self.canonical(s.value), branch))

    def canonical(self, node: Node) -> str:
        """An expression with time-only names replaced by their values and no brackets, to compare assignments"""
        match node:
            case Paren(x):
                return self.canonical(x)
            case Binary(op, a, b):
                return f"({self.canonical(a)}{op}{self.canonical(b)})"
            case Unary(op, x):
                return f"({op} {self.canonical(x)})"
            case Ref(name, primes, None) if name in self.gen.defines:
                return self.canonical(self.gen.defines[name])
            case Ref(name, primes, None) if name + "'" * primes in self.sites:
                return self.sites[name + "'" * primes][-1][1]
            case Ref(name, primes, args) if args is not None:
                return f"{name}[{','.join(self.canonical(x) for x in args)}]"
        return show(node)

    def check_sites(self) -> None:
        """The value of a time-only name must not change where it can be assigned twice"""
        for name, sites in self.sites.items():
            for i, (dims, value, branch) in enumerate(sites):
                for other_dims, other, other_branch in sites[:i]:
                    exclusive = any(a[0] == b[0] and a[1] != b[1] for a in branch for b in other_branch)
                    if dims != other_dims or not exclusive and value != other:
                        raise FormatError(f"cannot transpose: the time-only '{name}' takes different values")

    def add_member(self, name: str, source: str, dims: tuple) -> str:
        """A member of the background: source says what it is (a time-only name, or an expression)"""
        member = self.members.setdefault(name, {"source": source, "dims": dims})
        if (member["source"], member["dims"]) != (source, dims):
            raise FormatError(f"cannot transpose: two background quantities would be called '{name}'")
        return name

    def member_ref(self, name: str, dims: tuple) -> Ref:
        missing = [x for x in dims if x not in self.loops]
        if missing:
            raise FormatError(f"cannot transpose: '{name}' is used outside the loop over {missing[0]}")
        return Ref(f"B%{name}", 0, [Ref(x) for x in dims] or None)

    # ---------------------------------------------------------------------------------------------- expressions

    def element(self, ref: Ref) -> bool:
        return ref.name in self.gen.families and ref.args is not None

    def localise(self, node: Node, values: bool = True) -> Node:
        """An expression in terms of the names of the kernel: definitions are expanded, time-only quantities are
        members of the background. values: false for tests, which are not differentiated"""
        gen = self.gen
        match node:
            case Num():
                return node
            case Paren(x):
                return Paren(self.localise(x, values))
            case Array(items):
                return Array([self.localise(x, values) for x in items])
            case Unary(op, x):
                return Unary(op, self.localise(x, values))
            case Binary(op, a, b):
                return Binary(op, self.localise(a, values), self.localise(b, values))
        name, primes, args = node.name, node.primes, node.args
        if name in gen.defines:
            if args is None:
                return Paren(self.localise(gen.defines[name], values))
            value = gen.defines[name]
            return self.localise(Ref(value.name, value.primes, args), values)
        if name in gen.families and args is not None:
            family = gen.families[name]
            if family.momentum and self.unevolved:
                return Paren(self.localise(substitute(gen.not_evolved[name], args[-1], primes), values))
            return node
        if name in OPAQUE and values:
            if any(x in self.vector for x in names_in(node)):
                raise FormatError(f"cannot transpose '{show(node)}': it depends on the mode")
            keys = [x for x, m in self.members.items() if m["source"] == show(node)]
            base = name.split("%")[-1].lower()
            key = keys[0] if keys else f"{base}_{1 + sum(x.startswith(base + '_') for x in self.members)}"
            self.add_member(key, show(node), ())
            self.members[key]["node"] = node
            return self.member_ref(key, ())
        if "%" in name:
            if name.startswith("EV%") or name in FIXED or not values:
                return Ref(name, primes, None if args is None else [self.localise(x, values) for x in args])
            if not name.startswith("State%"):
                raise FormatError(f"cannot transpose a use of '{name}' in an expression for each mode")
            key = name.split("%")[-1]
            dims = tuple(show(x) for x in args or [])
            self.add_member(key, show(node), dims)
            self.members[key]["node"] = node
            return self.member_ref(key, dims)
        if name in forward.FUNCTIONS or args is not None and name not in gen.indexed and name not in gen.per_mode_l:
            return Ref(name, primes, [self.localise(x, values) for x in args])
        full = name + "'" * primes
        if name in gen.per_mode | gen.per_mode_l:
            return node
        if full in self.sites:
            dims = self.sites[full][0][0]
            key = forward.fortran_name(full)
            self.add_member(key, full, dims)
            return self.member_ref(key, dims)
        return node

    def context(self, **values) -> forward.Context:
        return forward.Context(self.gen.line, **values)

    def code(self, node: Node, **context) -> str:
        """Fortran for a localised expression"""
        self.gen.unevolved, self.gen.path, self.gen.state = False, [], "ay"
        return self.gen.code(node, set(), self.context(**context), whole=True)

    def reads_of(self, node: Node) -> set[str]:
        """The values needed to evaluate a localised expression"""
        result: set[str] = set()
        match node:
            case Ref(name, primes, _) if self.element(node):
                result.add(token(name, primes))
            case Ref(name, primes, args):
                if name + "'" * primes in self.vector and name + "'" * primes not in self.given:
                    result.add(name + "'" * primes)
                if name.startswith("B%"):
                    result.add(name)
                for x in args or []:
                    result |= self.reads_of(x)
            case _:
                for x in children(node):
                    result |= self.reads_of(x)
        return result - {""}

    def leaf(self, node: Node) -> bool:
        """Whether a localised expression depends on something with a cotangent"""
        match node:
            case Ref(name, _, _) if self.element(node) or name.startswith("B%"):
                return True
            case Ref(name, primes, args):
                if name in MODE_INPUTS or name in MODE_ARRAYS:
                    return True
                full = name + "'" * primes
                if full in self.vector and full not in self.logical and full not in self.given:
                    return True
                return any(self.leaf(x) for x in args or [])
        return any(self.leaf(x) for x in children(node))

    def value(self, node: Node, **context) -> str:
        """The forward value of a subexpression, used by a partial derivative: noted as needed"""
        self.needs |= self.reads_of(node)
        code = self.code(node, **context)
        atom = re.fullmatch(r"[\w%]+(\([^()]*\))?|[\d._dle+]+", code)
        return code if atom else f"({code})"

    def back(self, node: Node, seed: str, pad: str, **context) -> list[str]:
        """Add seed times the derivative of the localised expression node to the cotangents of what it depends on.
        seed is an array over the modes"""
        if not self.leaf(node):
            return []
        match node:
            case Paren(x):
                return self.back(x, seed, pad, **context)
            case Unary("neg", x):
                return self.back(x, negative(seed), pad, **context)
            case Unary("+", x):
                return self.back(x, seed, pad, **context)
            case Binary(op, a, b):
                both = self.leaf(a) and self.leaf(b)
                out: list[str] = []
                if both and op != "+" and not re.fullmatch(r"\w+(_b)?|apbar\(.*\)|sbar\(.*\)", seed):
                    self.temporaries += 1
                    out.append(f"{pad}adj{self.temporaries} = {seed}")
                    seed = f"adj{self.temporaries}"
                if op in ("+", "-"):
                    out += self.back(a, seed, pad, **context)
                    return out + self.back(b, seed if op == "+" else negative(seed), pad, **context)
                if op == "*":
                    if self.leaf(a):
                        out += self.back(a, times(seed, self.value(b, **context)), pad, **context)
                    if self.leaf(b):
                        out += self.back(b, times(seed, self.value(a, **context)), pad, **context)
                    return out
                if op == "/":
                    if self.leaf(a):
                        out += self.back(a, f"{wrap_seed(seed)}/{self.value(b, **context)}", pad, **context)
                    if self.leaf(b):
                        below = self.value(b, **context)
                        above = self.value(a, **context)
                        out += self.back(b, negative(f"{times(seed, above)}/{below}**2"), pad, **context)
                    return out
                if op == "**" and number_only(b):
                    while isinstance(b, Paren):
                        b = b.inner
                    base = self.value(a, **context)
                    if isinstance(b, Num):
                        power = b.text.replace("d", "e")
                        if float(power) == 0:
                            return out
                        lower = float(power) - 1
                        if lower != 1 and lower != 0:
                            exponent = f"{int(lower)}" if lower.is_integer() else f"{lower}_dl"
                            base += f"**({exponent})" if lower < 0 else f"**{exponent}"
                        factor = power + ("_dl" if "." in power or "e" in power else "._dl")
                        base = None if lower == 0 else base
                    else:
                        factor = self.value(b, **context)
                        base += f"**({factor} - 1._dl)"
                    # (a sign of the seed goes in front, as Fortran does not allow "*-")
                    sign = "-" if seed.startswith("-") else ""
                    product = times(seed.removeprefix("-"), f"{factor}*{base}" if base else factor)
                    return out + self.back(a, sign + product, pad, **context)
                raise FormatError(f"line {self.gen.line}: cannot transpose '{show(node)}'")
            case Ref("where", 0, [mask, a, b]):
                return self.masked(a, b, seed, self.value(mask, **context), pad, **context)
            case Ref("merge", 0, [a, b, mask]):
                return self.masked(a, b, seed, self.value(mask, **context), pad, **context)
            case Ref("min" | "max" as name, 0, [a, b]):
                compare = "<=" if name == "min" else ">="
                mask = f"{self.value(a, **context)} {compare} {self.value(b, **context)}"
                return self.masked(a, b, seed, mask, pad, **context)
            case Ref("sqrt", 0, [a]):
                return self.back(a, f"{wrap_seed(seed)}/(2._dl*{self.value(node, **context)})", pad, **context)
            case Ref("exp", 0, [_]):
                return self.back(node.args[0], times(seed, self.value(node, **context)), pad, **context)
        return self.leaf_back(node, seed, pad, **context)

    def masked(self, a: Node, b: Node, seed: str, mask: str, pad: str, **context) -> list[str]:
        out = self.back(a, f"merge({seed}, 0._dl, {mask})", pad, **context)
        return out + self.back(b, f"merge(0._dl, {seed}, {mask})", pad, **context)

    def leaf_back(self, node: Node, seed: str, pad: str, **context) -> list[str]:
        if not isinstance(node, Ref):
            raise FormatError(f"line {self.gen.line}: cannot transpose '{show(node)}'")
        name, args = node.name, node.args
        if self.element(node):
            code = self.code(node, **context)
            target = re.sub(r"^ayprime\(", "apbar(", re.sub(r"^ay\(", "aybar(", code))
        elif name.startswith("B%"):
            member = name[2:]
            index = "".join(f", {show(x)}" for x in args or [])
            target = f"Bb_{member}(:{index})"
        elif name in MODE_INPUTS:
            target = MODE_INPUTS[name]
        elif name in MODE_ARRAYS:
            target = f"{MODE_ARRAYS[name]}(:, {', '.join(self.code(x, integers=True, **context) for x in args)})"
        elif args is None:
            target = self.bar(name + "'" * node.primes)
        else:
            raise FormatError(f"line {self.gen.line}: cannot transpose '{show(node)}'")
        return [f"{pad}{target} = {target} {plus(seed)}"]

    def bar(self, name: str) -> str:
        return self.bars.setdefault(name, forward.fortran_name(name) + "_b")

    # ---------------------------------------------------------------------------------------------- statements

    def branches(self, s: Statement) -> list[tuple]:
        """The branches of an if that can be taken for the supported models"""
        result = []
        for number, comment, test, body in s.branches:
            written = None if test is None else show(test)
            if written in ASSUMED:
                self.used_tests.add(written)
                if not ASSUMED[written][0]:
                    continue
                test = None
            result.append((number, comment, test, body))
            if test is None:
                break
        return result

    def sum_of(self, value: Node) -> tuple | None:
        while isinstance(value, Paren):
            value = value.inner
        match value:
            case Ref("sum", 0, [term]):
                return None, term
            case Binary("+", start, Ref("sum", 0, [term])):
                return start, term
        return None

    def ops(self, statements: list[Statement]) -> list[Op]:
        """The statements of the kernel for some statements of the equations"""
        out: list[Op] = []
        gen = self.gen
        for s in statements:
            gen.line = s.number
            if s.kind in ("comment", "transfers", "transfer"):
                continue
            if s.kind == "if":
                out += self.if_op(s)
            elif s.kind == "read":
                for name in s.names:
                    base = name.rstrip("'")
                    family, ell = gen.members[base]
                    array = "ayprime" if name != base else "ay"
                    index = gen.families[family].at(ell)
                    place = f"{array}(:, {index})"
                    reads = {token(family, len(name) - len(base))} - {""}
                    out.append(
                        Op("read", [f"{forward.fortran_name(name)} = {place}"], {name}, reads, name, place=place)
                    )
            elif s.kind == "assign":
                out += self.assignment(s)
            elif s.kind == "source":
                value = self.localise(s.value)
                out.append(Op("source", value=value, data={"which": show(s.target)}))
            elif s.kind == "tight_modes":
                out.append(Op("tight", reads={"any"}, blocks=[self.ops(s.body)], data={"names": s.names}))
            elif s.kind == "sources":
                out.append(Op("sources", blocks=[self.ops(s.body)]))
            elif s.kind in ("for", "momenta"):
                out.append(self.loop_op(s))
            elif s.kind in ("zero", "absent_in_tight_coupling"):
                fwd = self.translate(s)
                writes = {f"ayprime:{family}" for family, _, _ in s.ranges}
                kind = "zero" if s.kind == "zero" else "absent"
                out.append(Op(kind, fwd, writes, data={"ranges": s.ranges}))
            elif s.kind == "hierarchy":
                out.append(self.hierarchy_op(s))
            elif s.kind == "add":
                target = s.target
                names = self.localise(s.value)
                op = Op("add", writes={f"ayprime:{target.name}"}, value=names, data={"statement": s})
                op.reads = self.reads_of(names)
                op.fwd = self.translate(Statement("add", s.number, first=s.first, last=s.last, target=target,
                                                  value=names))  # fmt: skip
                out.append(op)
            elif s.kind == "call":
                if any(x in self.vector for x in names_in(s.value)):
                    raise FormatError(f"line {s.number}: cannot transpose a call with arguments of each mode")
            else:
                raise FormatError(f"line {s.number}: cannot transpose a '{s.kind}' statement")
        return out

    def translate(self, s: Statement) -> list[str]:
        """The forward Fortran of a statement, from the generator of the equations (without its comments)"""
        self.gen.unevolved, self.gen.path, self.gen.state = False, [], "ay"
        self.gen.absent = {}
        return [x.strip() if x.strip().startswith("!DIR") else x for x in self.gen.statements([s], 0)
                if not x.strip().startswith("! ")]  # fmt: skip

    def if_op(self, s: Statement) -> list[Op]:
        branches = self.branches(s)
        if not branches:
            return []
        if branches[0][2] is None:
            return self.ops(branches[0][3])
        if show(branches[0][2]) == SOURCES_TEST:
            return [Op("sources", blocks=[self.ops(branches[0][3])])]
        op = Op("if")
        for j, (number, _, test, body) in enumerate(branches):
            self.gen.line = number
            if test is None:
                op.heads.append("else")
            else:
                condition = self.localise(test, values=False)
                op.reads |= self.reads_of(condition)
                code = self.code(condition, integers=True)
                if code.startswith("(") and forward.closing_bracket(code) == len(code) - 1:
                    code = code[1:-1]
                op.heads.append(f"{'if' if j == 0 else 'else if'} ({code}) then")
            op.blocks.append(self.ops(body))
        return [op]

    def assignment(self, s: Statement) -> list[Op]:
        gen = self.gen
        target, value = s.target, s.value
        base, primes, index = target.name, "'" * target.primes, target.args
        while isinstance(value, Paren):
            value = value.inner
        name = base + primes
        if index is not None and base in gen.families:  # an equation for one multipole
            place = gen.element(target, self.context(), set())
            local = self.localise(value)
            op = Op("element", writes={f"ayprime:{base}"}, value=local, place=place)
            op.reads = self.reads_of(local)
            op.fwd = [f"{place} = {self.code(local)}"]
            return [op]
        if self.is_time_only(name):
            return []
        total = self.sum_of(value)
        if total is not None:
            start, term = total
            local_term = self.localise(term)
            op = Op("sum", writes={name}, target=name, value=local_term, reads=self.reads_of(local_term))
            op.fwd = [f"{forward.fortran_name(name)} = {forward.fortran_name(name)} + {self.code(local_term)}"]
            op.data["start"] = None if start is None else self.localise(start)
            return [op]
        local = self.localise(value)
        op = Op("assign", writes={name}, target=name, value=local, reads=self.reads_of(local))
        lhs = forward.fortran_name(name)
        code = self.code(local)
        # x' = xdot, where xdot is the Fortran variable of x': only the array element is assigned
        op.data["same"] = code == lhs
        op.fwd = [f"{lhs} = {code}"] if code != lhs else []
        if s.number in self.evolved_lines:
            family, ell = gen.members[base]
            op.place = f"ayprime(:, {gen.families[family].at(ell)})"
            op.writes.add(f"ayprime:{family}")
            op.fwd.append(f"{op.place} = {lhs}")
        return [op]

    def loop_op(self, s: Statement) -> Op:
        gen = self.gen
        context = self.context(integers=True, index=True)
        if s.kind == "for":
            ranges = [("1", gen.code(s.last, set(), context), False)]
        else:
            evolved, every = (gen.code(x, set(), context) for x in gen.momenta)
            ranges = [("1", evolved, False), (f"{evolved} + 1", every, True)]
        op = Op("loop", data={"index": s.index, "ranges": ranges})
        self.loops.append(s.index)
        for _, _, unevolved in ranges:
            self.unevolved = unevolved
            op.blocks.append(self.ops(s.body))
        self.unevolved = False
        self.loops.pop()
        return op

    def hierarchy_op(self, s: Statement) -> Op:
        parts = {key: (left, self.localise(right), where) for key, (left, right, where) in s.parts.items()}
        tail = None
        reads: set[str] = set()
        if s.tail:
            count, modes, speed, scattering, coupling = s.tail
            tail = (count, modes, *(self.localise(x) for x in (speed, scattering, coupling)))
            for x in tail[2:]:
                reads |= self.reads_of(x)
        for _, right, _ in parts.values():
            reads |= self.reads_of(right)
        statement = Statement("hierarchy", s.number, name=s.name, momentum=s.momentum, first=s.first, last=s.last,
                              parts=parts, tail=tail)  # fmt: skip
        op = Op("hierarchy", writes={f"ayprime:{s.name}"}, reads=reads, data={"statement": statement})
        op.fwd = self.translate(statement)
        return op

    # ---------------------------------------------------------------------------------------------- transpose

    def hierarchy_reverse(self, op: Op, pad: str) -> list[str]:
        s = op.data["statement"]
        gen = self.gen
        family = gen.families[s.name]
        first = int(s.first.text)
        lmax = gen.code(s.last, set(), self.context(integers=True, index=True))
        count = gen.code(s.tail[0], set(), self.context()) if s.tail else ""
        inner = pad + "    "
        self.needs |= {x for x in op.reads if x.startswith("B%")}

        def equation(key: str, p: str, **context) -> list[str]:
            right = s.parts[key][1]
            gen.line = s.parts[key][2]
            return self.back(right, context.pop("seed"), p, own=s.name, **context)

        def loop(p: str, top: str) -> list[str]:
            body = equation("general", p + "    ", seed="apbar(:, ix + l)", ell="l", anchor="ix + l", origin="l")
            return [f"{p}ix = {family.at('0')}", f"{p}do l = {first}, {top}", *body,
                    f"{p}    apbar(:, ix + l) = 0", f"{p}end do"]  # fmt: skip

        def last(p: str) -> list[str]:
            out = [f"{p}ix = {family.at(lmax)}"]
            seed = "apbar(:, ix)"
            if "closed_end" in s.parts:
                out += [f"{p}if (State%closed) then",
                        f"{p}    adj0 = merge(apbar(:, ix), 0._dl, abs(Kf(:, {lmax})) < 1e-6_dl)",
                        f"{p}    apbar(:, ix) = merge(0._dl, apbar(:, ix), abs(Kf(:, {lmax})) < 1e-6_dl)",
                        *equation("closed_end", p + "    ", seed="adj0", ell=lmax, anchor="ix", origin="l"),
                        f"{p}end if"]  # fmt: skip
            out += equation("last", p, seed=seed, ell=lmax, anchor="ix", origin="l")
            return out + [f"{p}apbar(:, ix) = 0"]

        def tail(p: str) -> list[str]:
            _, modes, speed, scattering, coupling = s.tail
            for x in (speed, scattering, coupling):
                self.needs |= self.reads_of(x)
            args = f"{count}, {modes}, {self.code(speed)}, {self.code(scattering)}, {self.code(coupling)}"
            out = [f"{p}ix = {family.at('3')}", f"{p}speed_b = 0", f"{p}scatter_b = 0", f"{p}coupling_b = 0",
                   f"{p}call HierarchyTailAdjoint({args}, &",
                   f"{p}    ay(1, ix), apbar(1, ix), aybar(1, ix), speed_b, scatter_b, coupling_b)"]  # fmt: skip
            out += self.back(speed, "speed_b", p) + self.back(scattering, "scatter_b", p)
            out += self.back(coupling, "coupling_b", p)
            out += equation("start", p, seed="apbar(:, ix)", ell="3", anchor="ix", origin="3")
            return out + [f"{p}apbar(:, ix) = 0"]

        if first < 3:
            out = [f"{pad}if ({count} > 0) then", *tail(inner), f"{pad}else", *last(inner), f"{pad}end if"]
            return out + loop(pad, f"merge(2, {lmax} - 1, {count} > 0)")
        out = []
        keyword = "if"
        if s.tail:
            out += [f"{pad}if ({count} > 0) then", *tail(inner)]
            keyword = "else if"
        out += [f"{pad}{keyword} ({lmax} > {first - 1}) then", *last(inner), *loop(inner, f"{lmax} - 1")]
        return out + [f"{pad}end if"]

    def reverse(self, ops: list[Op], pad: str, sources: bool) -> list[str]:
        """The transposes of ops, in reverse order. The values they need are added to self.needs"""
        out: list[str] = []
        for op in reversed(ops):
            out += self.reverse_op(op, pad, sources)
        return out

    def reverse_op(self, op: Op, pad: str, sources: bool) -> list[str]:
        match op.kind:
            case "assign":
                out = [f"{pad}{forward.fortran_name(op.target)} = {op.save}"] if op.save else []
                if op.target in self.logical:
                    return out
                bar = self.bar(op.target)
                if op.place:
                    index = op.place.replace("ayprime", "apbar", 1)
                    out += [f"{pad}{bar} = {bar} + {index}", f"{pad}{index} = 0"]
                if op.data["same"]:
                    return out
                if op.target in names_in(op.value):
                    out += [f"{pad}adj0 = {bar}", f"{pad}{bar} = 0", *self.back(op.value, "adj0", pad)]
                else:
                    out += [*self.back(op.value, bar, pad), f"{pad}{bar} = 0"]
                return out
            case "sum":
                return self.back(op.value, self.bar(op.target), pad)
            case "sum_init":
                bar = self.bar(op.target)
                out = [] if op.value is None else self.back(op.value, bar, pad)
                return out + [f"{pad}{bar} = 0"]
            case "read":
                bar = self.bar(op.target)
                index = op.place.replace("ayprime", "apbar").replace("ay(", "aybar(")
                out = [f"{pad}{forward.fortran_name(op.target)} = {op.save}"] if op.save else []
                return out + [f"{pad}{index} = {index} + {bar}", f"{pad}{bar} = 0"]
            case "element":
                index = op.place.replace("ayprime", "apbar", 1)
                if any(x.startswith("ayprime:") for x in op.reads):
                    return [f"{pad}adj0 = {index}", f"{pad}{index} = 0", *self.back(op.value, "adj0", pad)]
                return [*self.back(op.value, index, pad), f"{pad}{index} = 0"]
            case "add":
                s = op.data["statement"]
                context = self.context(integers=True, index=True)
                low, high = (self.gen.code(x, set(), context) for x in (s.first, s.last))
                seed = self.gen.element(s.target, self.context(), set()).replace("ayprime", "apbar", 1)
                return [f"{pad}do l = {low}, {high}", *self.back(op.value, seed, pad + "    "), f"{pad}end do"]
            case "source":
                return self.back(op.value, f"sbar(:, {op.data['which']})", pad)
            case "zero":
                return [pad + x.strip().replace("ayprime", "apbar", 1) for x in op.fwd]
            case "absent":
                return [pad + x.replace("ayprime", "apbar") for x in op.fwd]
            case "hierarchy":
                return self.hierarchy_reverse(op, pad)
            case "if":
                bodies = [self.reverse(x, pad + "    ", sources) for x in op.blocks]
                if not any(bodies):
                    return []
                self.needs |= op.reads
                out = []
                for head, body in zip(op.heads, bodies, strict=True):
                    out += [pad + head, *body]
                return out + [f"{pad}end if"]
            case "tight":
                body = self.reverse(op.blocks[0], pad + "    ", sources)
                if not body:
                    return []
                inner = pad + "    "
                restore = [x for x in op.data["restore"] if x in self.bars]
                out = [f"{pad}if (any(tight)) then"]
                if restore:
                    out.append(f"{inner}if (mixed) then")
                    for x in restore:
                        bar, free = self.bars[x], forward.fortran_name(x) + "_free_b"
                        out.append(f"{inner}    {free} = merge(0._dl, {bar}, tight)")
                        out.append(f"{inner}    {bar} = merge({bar}, 0._dl, tight)")
                    out.append(f"{inner}end if")
                out += body
                if restore:
                    out.append(f"{inner}if (mixed) then")
                    for x in restore:
                        bar, free = self.bars[x], forward.fortran_name(x) + "_free_b"
                        out.append(f"{inner}    {bar} = {bar} + {free}")
                    out.append(f"{inner}end if")
                return out + [f"{pad}end if"]
            case "sources":
                body = self.reverse(op.blocks[0], pad + "    ", True)
                return [f"{pad}if (sources) then", *body, f"{pad}end if"] if body else []
            case "loop":
                return self.loop_reverse(op, pad, sources)
        raise FormatError(f"cannot transpose a '{op.kind}' statement")

    def loop_reverse(self, op: Op, pad: str, sources: bool) -> list[str]:
        out: list[str] = []
        index = op.data["index"]
        inner = pad + "    "
        for (low, high, _), body in reversed(list(zip(op.data["ranges"], op.blocks, strict=True))):
            saved, self.needs = self.needs, set()
            reverse = self.reverse(body, inner, sources)
            if not reverse:
                self.needs |= saved
                continue
            # recompute the values of this iteration, except sums that continue from before the loop
            needed = self.closure(body, self.needs)
            replay = self.emit(body, needed, needed, inner, sources, replay=outer_sums(body))
            self.needs |= saved
            out += [f"{pad}do {index} = {high}, {low}, -1", *replay, *reverse, f"{pad}end do"]
        return out

    # ---------------------------------------------------------------------------------------------- forward sweep

    def closure(self, ops: list[Op], needed: set[str]) -> set[str]:
        """needed, and everything needed to compute it"""
        needed = set(needed)

        def visit(items: list[Op], conditions: set[str]) -> None:
            for op in reversed(items):
                if op.blocks:
                    for block in op.blocks:
                        visit(block, conditions | (op.reads - {"any"}))
                    if op.kind == "tight":
                        continue
                elif op.writes & needed:
                    needed.update(op.reads | conditions)

        while True:
            size = len(needed)
            visit(ops, set())
            if len(needed) == size:
                return needed

    def emit(self, ops: list[Op], always: set[str], source: set[str], pad: str, in_sources: bool,
             replay: set[str] | None = None) -> list[str]:  # fmt: skip
        """The forward code of the statements whose results are needed. always: needed with or without sources"""
        out: list[str] = []
        inner = pad + "    "
        replay = set() if replay is None else replay
        for op in ops:
            if op.kind == "if":
                bodies = [self.emit(x, always, source, inner, in_sources, replay) for x in op.blocks]
                if any(bodies):
                    for head, body in zip(op.heads, bodies, strict=True):
                        out += [pad + head, *body]
                    out.append(f"{pad}end if")
            elif op.kind == "sources":
                body = self.emit(op.blocks[0], always, source, inner, True, replay)
                out += [f"{pad}if (sources) then", *body, f"{pad}end if"] if body else []
            elif op.kind == "loop":
                index = op.data["index"]
                for (low, high, _), block in zip(op.data["ranges"], op.blocks, strict=True):
                    body = self.emit(block, always, source, inner, in_sources, replay)
                    if body:
                        out += [f"{pad}do {index} = {low}, {high}", *body, f"{pad}end do"]
            elif op.kind == "tight":
                body = self.emit(op.blocks[0], always, source, inner, in_sources, replay)
                if not body:
                    continue
                restore = [x for x in op.data["restore"] if x in source]
                names = [forward.fortran_name(x) for x in restore]
                out.append(f"{pad}if (any(tight)) then")
                if names:
                    out += [f"{inner}if (mixed) then", *(f"{inner}    {x}_free = {x}" for x in names),
                            f"{inner}end if"]  # fmt: skip
                out += body
                if names:
                    out += [f"{inner}if (mixed) then",
                            *(f"{inner}    {x} = merge({x}, {x}_free, tight)" for x in names),
                            f"{inner}end if"]  # fmt: skip
                out.append(f"{pad}end if")
            elif op.writes & source:
                if op.kind == "sum" and op.target in replay:
                    continue
                if not op.fwd:
                    continue
                lines = ([f"{op.save} = {forward.fortran_name(op.target)}"] if op.save else []) + op.fwd
                if op.writes & always or in_sources:
                    out += [pad + x for x in lines]
                else:
                    out += [f"{pad}if (sources) then", *(inner + x for x in lines), f"{pad}end if"]
        return out

    # ---------------------------------------------------------------------------------------------- assembly

    def place_sums(self, ops: list[Op]) -> list[Op]:
        """Add the initialisation of each sum before its loop"""
        out: list[Op] = []
        for op in ops:
            op.blocks = [self.place_sums(x) for x in op.blocks]
            if op.kind == "loop":
                sums: dict[str, Op] = {}
                for item in all_ops(op.blocks):
                    if item.kind == "sum" and item.target not in sums and item.target in inner_sums(op.blocks[0]):
                        sums[item.target] = item
                for name, item in sums.items():
                    start = item.data["start"]
                    init = Op("sum_init", writes={name}, target=name, value=start,
                              reads=set() if start is None else self.reads_of(start))  # fmt: skip
                    init.fwd = [f"{forward.fortran_name(name)} = {'0' if start is None else self.code(start)}"]
                    out.append(init)
            out.append(op)
        return out

    def kernel(self) -> tuple[list[str], list[str], list[str]]:
        """The forward and reverse sweeps and the declarations of the kernel"""
        self.find_sites(self.statements, ())
        self.check_sites()
        self.loops = []
        self.used_tests.clear()
        ops = self.place_sums(self.ops(self.statements))
        unused = set(ASSUMED) - self.used_tests
        if unused:
            raise FormatError(f"cannot transpose: no test '{min(unused)}' in the equations")

        assignments: dict[str, list[Op]] = {}
        for op in all_ops([ops]):
            if op.kind in ("assign", "read", "sum_init"):
                assignments.setdefault(op.target, []).append(op)
        listed_before: set[str] = set()
        for op in all_ops([ops]):
            if op.kind == "tight":
                inside = {id(x) for x in all_ops(op.blocks)}
                op.data["restore"] = [x for x in op.data["names"]
                                      if any(id(y) not in inside for y in assignments.get(x, []))]  # fmt: skip
                listed_before |= set(op.data["restore"])
        for name in ("pig_tc", "pigdot_tc"):
            self.bar(name)

        # What the transposes need, with and without sources
        self.needs = set()
        self.reverse(ops, "", False)
        need_source = self.closure(ops, self.needs)
        self.needs = set()
        self.reverse(without_sources(ops), "", False)
        need_always = self.closure(without_sources(ops), self.needs)
        # save values that are needed and assigned more than once
        for name, items in assignments.items():
            if len(items) > 1 and name in need_source:
                for i, op in enumerate(items[1:], 1):
                    if op.kind != "sum_init":
                        op.save = f"{forward.fortran_name(name)}_s{i}"
                        self.saves[op.save] = name
        self.needs = set()
        self.temporaries = 0
        reverse = self.reverse(ops, "        ", False)
        sweep = self.emit(ops, need_always, need_source, "        ", False)
        return sweep, reverse, ops

    def background(self) -> list[str]:
        """The body of ScalarBackground: the time-only statements, keeping the members"""
        gen = self.gen
        names = {m["source"]: (key, m["dims"]) for key, m in self.members.items() if "node" not in m}
        externals = {m["source"]: (key, m) for key, m in self.members.items() if "node" in m}
        declared: dict[str, tuple] = {}
        self.loops = []

        def keep(target: str, pad: str) -> list[str]:
            if target not in names:
                return []
            key, dims = names[target]
            index = f"({', '.join(dims)})" if dims else ""
            return [f"{pad}B%{key}{index} = {forward.fortran_name(target)}{index if target in gen.indexed else ''}"]

        def external(node: Node, pad: str) -> list[str]:
            out = []
            for x in walk(node, gen.defines):
                if isinstance(x, Ref) and show(x) in externals:
                    key, member = externals[show(x)]
                    index = f"({', '.join(member['dims'])})" if member["dims"] else ""
                    out.append(f"{pad}B%{key}{index} = {self.background_code(x)}")
            return out

        def externals_of(statements: list[Statement], pad: str) -> list[str]:
            """The external values used by statements that the background does not follow"""
            return [x for x in translate(statements, pad) if re.match(r"\s*B%\w+(\([\w, ]+\))? = State%", x)]

        def declare(name: str, dims: tuple) -> None:
            declared[name] = dims if name.rstrip("'") in gen.indexed or name in gen.indexed else ()

        def translate(statements: list[Statement], pad: str) -> list[str]:
            out: list[str] = []
            inner = pad + "    "
            for s in statements:
                gen.line = s.number
                if s.kind == "if":
                    branches = self.branches(s)
                    if not branches:
                        continue
                    test = branches[0][2]
                    per_mode = test is not None and any(x in self.vector for x in walk_names(test, gen.defines))
                    if test is None or per_mode and show(test) != SOURCES_TEST:
                        # a test of values of each mode counts as true
                        out += translate(branches[0][3], pad)
                        out += [x for branch in branches[1:] for x in externals_of(branch[3], pad)]
                        continue
                    bodies = [translate(x[3], inner) for x in branches]
                    if show(test) == SOURCES_TEST:
                        out += [f"{pad}if (sources) then", *bodies[0], f"{pad}end if"] if bodies[0] else []
                        continue
                    if not any(bodies):
                        continue
                    for j, ((_, _, branch_test, _), body) in enumerate(zip(branches, bodies, strict=True)):
                        if branch_test is None:
                            out.append(f"{pad}else")
                        else:
                            code = self.background_code(branch_test, integers=True)
                            if code.startswith("(") and forward.closing_bracket(code) == len(code) - 1:
                                code = code[1:-1]
                            out.append(f"{pad}{'if' if j == 0 else 'else if'} ({code}) then")
                        out += body
                    out.append(f"{pad}end if")
                elif s.kind == "sources":
                    body = translate(s.body, inner)
                    out += [f"{pad}if (sources) then", *body, f"{pad}end if"] if body else []
                elif s.kind == "tight_modes":
                    out += translate(s.body, pad)
                elif s.kind in ("for", "momenta"):
                    out += loop(s, pad)
                elif s.kind == "assign":
                    out += external(s.value, pad)
                    name = s.target.name + "'" * s.target.primes
                    if s.target.args is not None and self.element(s.target) or not self.is_time_only(name):
                        continue
                    total = self.sum_of(s.value)
                    declare(name, tuple(show(x) for x in s.target.args or []))
                    lhs = forward.fortran_name(name)
                    if s.target.args:
                        lhs += f"({show(s.target.args[0])})"
                    if total is None:
                        out += [f"{pad}{lhs} = {self.background_code(s.value)}", *keep(name, pad)]
                    else:
                        out.append(f"{pad}{lhs} = {lhs} + {self.background_code(total[1])}")
                elif s.kind == "call":
                    routine = s.value
                    arguments = [self.background_code(x) for x in routine.args]
                    results = []
                    for x in s.results:
                        name = x.name + "'" * x.primes
                        declare(name, tuple(show(y) for y in x.args or []))
                        index = f"({show(x.args[0])})" if x.args else ""
                        results.append(forward.fortran_name(name) + index)
                    called = routine.name.replace("EV%ThermoData", "State%ThermoData")
                    out.append(f"{pad}call {called}({', '.join(arguments + results)})")
                    for x in s.results:
                        out += keep(x.name + "'" * x.primes, pad)
                elif s.kind in ("source", "add", "damped_modes"):
                    out += external(s.value, pad) if s.value is not None else []
                elif s.kind == "hierarchy":
                    for _, right, _ in s.parts.values():
                        out += external(right, pad)
                    for x in s.tail[2:] if s.tail else []:
                        out += external(x, pad)
            return out

        def loop(s: Statement, pad: str) -> list[str]:
            context = self.context(integers=True, index=True)
            if s.kind == "for":
                top = gen.code(s.last, set(), context)
            else:
                top = gen.code(gen.momenta[1], set(), context)
            self.loops.append(s.index)
            body = translate(s.body, pad + "    ")
            self.loops.pop()
            if not body:
                return []
            # sums of the loop
            before, after = [], []
            for item in sums_of(s.body):
                name = item.target.name + "'" * item.target.primes
                if self.is_time_only(name):
                    start = self.sum_of(item.value)[0]
                    lhs = forward.fortran_name(name)
                    before.append(f"{pad}{lhs} = {'0' if start is None else self.background_code(start)}")
                    after += keep(name, pad)
            return [*before, f"{pad}do {s.index} = 1, {top}", *body, f"{pad}end do", *after]

        def sums_of(statements: list[Statement]) -> list[Statement]:
            out = []
            for s in statements:
                if s.kind == "assign" and self.sum_of(s.value):
                    out.append(s)
                elif s.kind == "if":
                    for branch in self.branches(s):
                        out += sums_of(branch[3])
                elif s.kind in ("tight_modes", "sources"):
                    out += sums_of(s.body)
            return out

        body = dedupe(translate(self.statements, "        "))
        return body, declared

    def background_code(self, node: Node, integers: bool = False) -> str:
        """Fortran of a time-only expression in ScalarBackground"""
        self.gen.unevolved, self.gen.path = False, []
        code = self.gen.code(node, set(), self.context(integers=integers), whole=True)
        return code.replace("EV%ThermoData", "State%ThermoData")


def substitute(node: Node, ell: Node, primes: int) -> Node:
    """The value of a variable that is not evolved, for multipole ell and derivative primes"""
    match node:
        case Ref("l", 0, None):
            return Paren(ell) if isinstance(ell, (Binary, Unary)) else ell
        case Ref(name, _, args) if args is not None:
            # (an index that is just l needs no brackets)
            replaced = [ell if show(x) == "l" else substitute(x, ell, 0) for x in args]
            return Ref(name, primes, replaced) if "l" in [x for a in args for x in names_in(a)] else node
        case Paren(x):
            return Paren(substitute(x, ell, primes))
        case Unary(op, x):
            return Unary(op, substitute(x, ell, primes))
        case Binary(op, a, b):
            return Binary(op, substitute(a, ell, primes), substitute(b, ell, primes))
    return node


def walk(node: Node, defines: dict):
    """The expression and all its parts, including those of definitions"""
    yield node
    if isinstance(node, Ref) and node.name in defines:
        yield from walk(defines[node.name], defines)
        if node.args is not None:
            value = defines[node.name]
            yield Ref(value.name, value.primes, node.args)
    for child in children(node):
        yield from walk(child, defines)


def walk_names(node: Node, defines: dict) -> list[str]:
    return [x.name + "'" * x.primes for x in walk(node, defines) if isinstance(x, Ref)]


def all_ops(blocks: list[list[Op]]):
    for block in blocks:
        for op in block:
            yield op
            yield from all_ops(op.blocks)


def inner_sums(ops: list[Op]) -> set[str]:
    """Names summed in a loop body, not counting loops inside it"""
    names = {x.target for x in ops if x.kind == "sum"}
    for op in ops:
        if op.kind != "loop":
            for block in op.blocks:
                names |= inner_sums(block)
    return names


def outer_sums(body: list[Op]) -> set[str]:
    """Sums of a loop body that start before the loop: not initialised in the body"""
    return inner_sums(body)


def without_sources(ops: list[Op]) -> list[Op]:
    out = []
    for op in ops:
        if op.kind == "sources":
            continue
        out.append(Op(**{**vars(op), "blocks": [without_sources(x) for x in op.blocks]}) if op.blocks else op)
    return out


def dedupe(lines: list[str]) -> list[str]:
    """Drop repeated assignments of external values within a run of them"""
    out: list[str] = []
    seen: set[str] = set()
    for line in lines:
        if re.match(r"\s*B%\w+(\([\w, ]+\))? = State%", line):
            if line in seen:
                continue
            seen.add(line)
        elif re.match(r"\s*(if|else|end|do)\b", line):
            seen.clear()
        out.append(line)
    return out


def wrap_seed(seed: str) -> str:
    """seed in brackets if it is a sum or difference"""
    depth = 0
    for i, char in enumerate(seed):
        depth += {"(": 1, ")": -1}.get(char, 0)
        if not depth and seed[i : i + 3] in (" + ", " - "):
            return f"({seed})"
    return seed


def times(seed: str, factor: str) -> str:
    if seed.startswith("-"):
        return f"-{times(seed[1:], factor)}"
    return f"{wrap_seed(seed)}*{factor}"


def negative(seed: str) -> str:
    return seed[1:] if seed.startswith("-") else f"-{wrap_seed(seed)}"


def plus(seed: str) -> str:
    return f"- {seed[1:]}" if seed.startswith("-") else f"+ {seed}"


HEADER = """\
    ! Generated from fortran/equations/scalar.eqs by fortran/equations/generate.py: do not edit. Change the equations
    ! file and run "python fortran/equations/generate.py"; the format is described in fortran/equations/README.md.
"""

MODULE_COMMENT = """\
    ! The transposed scalar equations (generated by equations/adjoint.py). The equations of equations_scalar.f90 are
    ! linear in the perturbation variables y: derivatives ayprime = f(y) and CMB sources s(y). For given cotangents
    ! apbar of ayprime and sbar of the sources, ScalarAdjointKernel accumulates the cotangent aybar of y, so that
    ! sum(aybar*ay) = sum(apbar*ayprime) + sum(sbar*src), and the cotangents of the inputs of each mode and of the
    ! time-only quantities (TScalarBackground). W = batch_width modes, mode index first, as in derivs_batch.
"""

KERNEL_ARGUMENTS = """\
    subroutine ScalarAdjointKernel(EV, n, tau, B, k, k2, denlk, denlk2, polfack, Kf, tight, sources, ay, apbar, sbar, &
        pig_tcbar, pigdot_tcbar, aybar, Bbar, kbar, k2bar, denlkbar, denlk2bar, polfackbar, Kfbar)
    ! Arguments as for the equations: EV (layout and approximations of all the modes), n = W*number of variables,
    ! tau, k, k2, denlk, denlk2, polfack, Kf, tight and ay as derivs_batch; B = ScalarBackground(EV, tau, sources).
    ! sources: whether the sources are calculated (with cotangent sbar(mode, source)).
    ! apbar: cotangent of ayprime; used as work space, so destroyed. pig_tcbar, pigdot_tcbar: cotangents of the
    ! tight coupling values pig and pigdot of the tightly coupled modes (must be zero for the others, whose values
    ! derivs_batch may also set but which are not used).
    ! All other arguments are accumulated into: aybar, Bbar (summed over modes, as the array that
    ! ScalarBackgroundToArray gives for the numbers of eigenstates and momenta of the model), and for each mode
    ! kbar, k2bar, denlkbar, denlk2bar, polfackbar and Kfbar.
    type(EvolutionVars), intent(in) :: EV
    integer, intent(in) :: n
    real(dl), intent(in) :: tau
    type(TScalarBackground), intent(in) :: B
    real(dl), intent(in) :: k(W), k2(W)
    real(dl), intent(in), dimension(W, max_l_evolve) :: denlk, denlk2, polfack, Kf
    logical, intent(in) :: tight(W), sources
    real(dl), intent(in) :: ay(W, n/W), sbar(W, 3), pig_tcbar(W), pigdot_tcbar(W)
    real(dl), intent(inout) :: apbar(W, n/W)
    real(dl), intent(inout) :: aybar(W, n/W)
    real(dl), intent(inout) :: Bbar(*)
    real(dl), intent(inout) :: kbar(W), k2bar(W)
    real(dl), intent(inout), dimension(W, max_l_evolve) :: denlkbar, denlk2bar, polfackbar, Kfbar
    real(dl) :: ayprime(W, n/W)
"""


BOUNDS = {"nu": "max_nu", "iq": "max_nq"}


def member_shape(dims: tuple) -> str:
    return f"({', '.join(BOUNDS[x] for x in dims)})" if dims else ""


def declare(kind: str, names: list[str], pad: str = "    ") -> list[str]:
    return [f"{pad}{kind} :: {', '.join(names[i : i + 6])}" for i in range(0, len(names), 6)]


def used_in(text: str, names) -> list[str]:
    words = {x.lower() for x in re.findall(r"(?<![%\w])[A-Za-z_]\w*", text)}
    return sorted((x for x in set(names) if x.lower() in words), key=str.lower)


def module_text(adjoint: Adjoint | None, reason: str = "") -> str:
    """The module of the transposed equations; with adjoint None, a stub that refuses every model, giving reason"""
    if adjoint:
        gen = adjoint.gen
        sweep, reverse, _ = adjoint.kernel()
    else:
        gen, sweep, reverse = forward.Generator(), [], []
    body = "\n".join(sweep + reverse)
    if adjoint:
        if len(adjoint.members) == 0:
            raise FormatError("cannot transpose: no background quantities")
        used = set(re.findall(r"B%(\w+)", body))
        adjoint.members = {key: m for key, m in adjoint.members.items() if key in used}
        members = dict(sorted(adjoint.members.items(), key=lambda x: (len(x[1]["dims"]), x[0].lower())))
        background, declared = adjoint.background()
    else:
        # (the members that the callers set themselves)
        members = {name: {"dims": ()} for name in ("tau0", "tau_maxvis")}
        background, declared = [], {}
        adjoint = SimpleNamespace(vector=set(), given=set(), logical=set(), saves={}, bars={}, temporaries=0)

    bars = sorted(set(adjoint.bars.values()), key=str.lower)
    accumulators = [key for key in members if re.search(rf"\bBb_{key}\b", body)]
    local_names = [forward.fortran_name(x) for x in adjoint.vector if x not in adjoint.given]
    free = [f"{forward.fortran_name(x)}_free" for x in adjoint.vector]
    free += [f"{forward.fortran_name(x)}_free_b" for x in adjoint.vector]
    logical = used_in(body, [forward.fortran_name(x) for x in adjoint.logical])
    reals = used_in(body, local_names + free + list(adjoint.saves))
    reals = [x for x in reals if x not in logical and x not in gen.outputs]
    temporaries = used_in(body, [f"adj{i}" for i in range(adjoint.temporaries + 1)] + ["speed_b", "coupling_b",
                                                                                       "scatter_b"])  # fmt: skip
    declarations = [
        "    integer l, ix, iq, nu, neig, nmom",
        "    logical mixed",
        *declare("real(dl), dimension(W)", reals + sorted(gen.outputs, key=str.lower)),
        *declare("real(dl), dimension(W)", [x for x in bars if x.lower() not in {y.lower() for y in reals}]),
        *declare("real(dl), dimension(W)", temporaries),
        *declare("logical", [f"{x}(W)" for x in logical]),
    ]
    start = [f"    {x} = 0" for x in bars if x not in ("pig_tc_b", "pigdot_tc_b")]
    start += ["    pig_tc_b = pig_tcbar", "    pigdot_tc_b = pigdot_tcbar"]
    # variables that may be copied before they are first assigned
    initial = [f"    {name} = 0" for name in used_in(body, adjoint.saves.values())]
    # (of fixed size, as allocating small arrays on each call takes a significant time)
    start += ["    neig = State%CP%Nu_mass_eigenstates", "    nmom = State%NuPerturbations%nqmax"]
    sizes = {"nu": "neig", "iq": "nmom"}
    for key in accumulators:
        dims = members[key]["dims"]
        declarations.append(f"    real(dl) Bb_{key}({', '.join(['W', *(BOUNDS[x] for x in dims)])})")
        section = f"({', '.join([':', *('1:' + sizes[x] for x in dims)])})" if dims else ""
        start.append(f"    Bb_{key}{section} = 0")
    # added to the array Bbar, in the order of ScalarBackgroundToArray
    scalars, vectors, matrices = ([x for x in members if len(members[x]["dims"]) == n] for n in range(3))
    start_vectors = len(scalars)
    start_matrices = f"{start_vectors} + {len(vectors)}*neig"
    finish = [f"    Bbar({i}) = Bbar({i}) + sum(Bb_{x})" for i, x in enumerate(scalars, 1) if x in accumulators]
    for keys, first, size, index in (
        (vectors, start_vectors, "neig", "nu"),
        (matrices, start_matrices, "neig*nmom", "nu, iq"),
    ):
        lines = []
        for i, key in enumerate(keys):
            if key in accumulators:
                lines.append(f"Bbar(ix + {i}*{size}) = Bbar(ix + {i}*{size}) + sum(Bb_{key}(:, {index}))")
        if not lines:
            continue
        if index == "nu":
            finish += [
                "    do nu = 1, neig",
                f"        ix = {first} + nu",
                *["        " + x for x in lines],
                "    end do",
            ]
        else:
            finish += [
                "    do iq = 1, nmom",
                "        do nu = 1, neig",
                f"            ix = {first} + (iq - 1)*neig + nu",
            ]
            finish += [*["            " + x for x in lines], "        end do", "    end do"]

    out = [HEADER + MODULE_COMMENT.rstrip(), "    module ScalarAdjointKernels"]
    out += [f"    use {x}" for x in ("precision", "model", "results", "MassiveNu", "GaugeInterface")]
    out += [
        "    use constants, only: barssc0, Compton_CT",
        "    use Recombination, only: CB1",
        "    use GaugeInterfaceBatch",
        "    implicit none",
        "    private",
        "",
        "    integer, parameter :: W = batch_width",
        f"    integer, parameter :: max_nq = {MAX_NQ}",
        "",
        "    ! Time-only quantities used by the equations of each mode",
        "    type, public :: TScalarBackground",
    ]
    for key, member in members.items():
        out.append(f"        real(dl) :: {key}{member_shape(member['dims'])} = 0")
    out += [
        "    end type TScalarBackground",
        "",
        "    public ScalarBackground, ScalarAdjointKernel, ScalarAdjointUnsupported, ScalarBackgroundSize, &",
        "        ScalarBackgroundToArray, ArrayToScalarBackground, TestScalarAdjoint",
        "",
        "    contains",
        "",
        "    function ScalarAdjointUnsupported() result(message)",
        "    ! Why the current model is not supported by the transposed equations (empty if it is). Transfer outputs are",
        "    ! not transposed for any model",
        "    character(len=:), allocatable :: message",
        "",
        "    message = ''",
    ]
    refused = list(dict.fromkeys(x[1] for x in ASSUMED.values() if x[1]))
    refused.append(("CP%Num_Nu_massive > 0 .and. State%NuPerturbations%nqmax > max_nq", "this many momenta"))
    for condition, why in refused:
        out.append(f"    if ({condition}) message = 'transposed equations do not support {why}'")
    if reason:
        reason = reason.replace("'", "''")
        out.append(f"    message = 'the equations could not be transposed: {reason}'")
    out += ["", "    end function ScalarAdjointUnsupported", ""]

    out += [
        "    subroutine ScalarBackground(EV, tau, sources, B)",
        "    ! The time-only quantities at tau for the current model (State), with the approximations of EV.",
        "    ! sources: also those only used by the sources. (Their parameter derivatives are found from neighbouring",
        "    ! models.) Only the members used by the equations in this case are set, others keep their values (zero",
        "    ! if never set), as setting them all would cost as much as the derivatives.",
        "    type(EvolutionVars), intent(in) :: EV",
        "    real(dl), intent(in) :: tau",
        "    logical, intent(in) :: sources",
        "    type(TScalarBackground), intent(inout) :: B",
        "    integer iq, nu",
    ]
    local = sorted(declared, key=str.lower)
    out += declare("real(dl)", [forward.fortran_name(x) + ("(max_nu)" if x in gen.indexed else "") for x in local])
    out += ["", *[x[4:] for x in background], "", "    end subroutine ScalarBackground", ""]

    out += [KERNEL_ARGUMENTS.rstrip(), *declarations, ""]
    out += ["    ! Only some modes of a batch tightly coupled",
            "    mixed = any(tight) .and. .not. EV%TightCoupling", ""]  # fmt: skip
    out += initial
    out += ["", "    ! Values needed by the partial derivatives"]
    out += [x[4:] for x in sweep]
    if not reason:
        out += ["", "    ! Transposes of the statements, in reverse order", *start, *[x[4:] for x in reverse], *finish]
    out += ["", "    end subroutine ScalarAdjointKernel", ""]

    out += ["    pure integer function ScalarBackgroundSize(nnu, nq)",
            "    ! The length of the array of members of TScalarBackground with nnu eigenstates and nq momenta",
            "    integer, intent(in) :: nnu, nq", "",
            f"    ScalarBackgroundSize = {count_values(members)}", "",
            "    end function ScalarBackgroundSize", ""]  # fmt: skip
    for name, store in (("ScalarBackgroundToArray", True), ("ArrayToScalarBackground", False)):
        out += [f"    subroutine {name}(B, nnu, nq, values)",
                "    ! The members of B for nnu eigenstates and nq momenta as an array" if store else
                "    ! The inverse of ScalarBackgroundToArray",
                f"    type(TScalarBackground), intent({'in' if store else 'inout'}) :: B",
                "    integer, intent(in) :: nnu, nq",
                f"    real(dl), intent({'out' if store else 'in'}) :: values(ScalarBackgroundSize(nnu, nq))",
                "    integer i, iq", "", "    i = 0"]  # fmt: skip
        for key, member in members.items():
            if dims := member["dims"]:
                loop = len(dims) > 1
                pad = "        " if loop else "    "
                section, part = f"B%{key}(1:nnu{', iq' if loop else ''})", "values(i + 1:i + nnu)"
                lines = [f"{pad}{part} = {section}" if store else f"{pad}{section} = {part}", f"{pad}i = i + nnu"]
                out += ["    do iq = 1, nq", *lines, "    end do"] if loop else lines
            else:
                out += ["    i = i + 1", f"    values(i) = B%{key}" if store else f"    B%{key} = values(i)"]
        out += ["", f"    end subroutine {name}", ""]
    out += [
        '    include "equations_scalar_helpers.f90"',
        '    include "equations_adjoint_helpers.f90"',
        "",
        "    end module ScalarAdjointKernels",
    ]
    return "\n".join(wrap_line(x) for line in out for x in line.split("\n")) + "\n"


def single_brackets(line: str) -> str:
    """line without brackets that only enclose another pair of brackets (which the Fortran formatter removes)"""
    while True:
        opened: list[int] = []
        closes: dict[int, int] = {}
        for i, char in enumerate(line):
            if char == "(":
                opened.append(i)
            elif char == ")" and opened:
                closes[opened.pop()] = i
        for i, j in closes.items():
            if closes.get(i + 1) == j - 1:
                line = line[:i] + line[i + 1 : j] + line[j + 1 :]
                break
        else:
            return line


def wrap_line(line: str) -> str:
    """forward.wrap, also breaking long products where there are no blanks"""
    line = single_brackets(line)
    try:
        return forward.wrap(line)
    except FormatError:
        wrapped = forward.wrap(re.sub(r"(?<=[\w)])([*/])(?=[\w(])", r" \1", line))
        # the blanks added as places to break are not kept within lines
        return re.sub(r"(?<=[\w)]) ([*/])(?=[\w(])", r"\1", wrapped)


def count_values(members: dict) -> str:
    """Fortran expression for the number of members with nnu eigenstates and nq momenta"""
    ranks = [len(m["dims"]) for m in members.values()]
    return f"{ranks.count(0)} + nnu*({ranks.count(1)} + {ranks.count(2)}*nq)"


def generate(equations: Path) -> dict[str, str]:
    """
    The text of the generated file of the transposed equations, by name. If they cannot be transposed it is a stub
    that compiles and refuses every model, so that the equations can still be used.
    """
    try:
        text = module_text(Adjoint(equations))
    except Exception as error:  # noqa: BLE001 (the equations must still be written whatever fails)
        print(f"warning: no transposed equations, so get_gradient will not work: {error}", file=sys.stderr)
        text = module_text(None, str(error))
    return {"equations_adjoint.f90": text}
