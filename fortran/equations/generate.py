"""Write the Fortran block of the scalar equations from an equations file: generate.py scalar.eqs out.f90

The format is described in README.md. Expressions are copied token by token, so that their order and brackets, and
hence the compiled arithmetic, are as written.
"""

import re
import sys
from dataclasses import dataclass, field

TOKEN = re.compile(
    r"(?P<num>\d+\.\d*(?:[ed][+-]?\d+)?|\d+(?:[ed][+-]?\d+)?|\.\d+)"
    r"|(?P<name>[A-Za-z_]\w*(?:%\w+)*'*)"
    r"|(?P<op>\*\*|==|/=|<=|>=|\.\.|[-+*/(),<>=:])"
    r"|(?P<space>\s+)"
)
FUNCTIONS = {"where", "sqrt", "min", "max", "abs", "any", "size", "associated", "exp", "log", "f_K"}
WORDS = {"and": ".and.", "or": ".or.", "not": ".not."}
MAX_LINE = 118


class FormatError(Exception):
    pass


@dataclass
class Line:
    number: int
    text: str
    comment: str = ""
    block: list["Line"] = field(default_factory=list)


def read_lines(path: str) -> list[Line]:
    """The file as a tree of statements by indentation, with comments kept on the statement that follows them"""
    root: list[Line] = []
    stack: list[tuple[int, list[Line]]] = [(0, root)]
    with open(path, encoding="utf-8") as file:
        for number, raw in enumerate(file, 1):
            code, _, comment = raw.rstrip().partition("#")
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
            stack[-1][1].append(Line(number, code.strip(), comment.strip()))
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


def fortran_name(name: str) -> str:
    base = name.rstrip("'")
    primes = len(name) - len(base)
    return base + "d" * (primes - 1) + "dot" if primes else base


@dataclass
class Family:
    """A variable, or a family of multipoles, with the Fortran index of multipole l"""

    name: str
    index: str

    def at(self, ell: str) -> str:
        if self.index.endswith("+ l"):
            start = self.index[: -len("+ l")].strip()
            return start if ell == "0" else f"{start} + {ell}"
        return self.index


class Generator:
    def __init__(self, path: str):
        self.time: set[str] = set()
        self.per_mode: set[str] = set()
        self.per_mode_l: set[str] = set()
        self.constants: set[str] = set()
        self.outputs: set[str] = set()
        self.defines: dict[str, str] = {}
        self.families: dict[str, Family] = {}
        self.members: dict[str, tuple[str, str]] = {}  # variable name -> family, multipole
        lines = read_lines(path)
        split = next((i for i, x in enumerate(lines) if x.text == "equations"), None)
        if split is None:
            raise FormatError("no 'equations' line")
        self.header(lines[:split])
        self.body = lines[split + 1 :]
        self.supplied = self.time | self.per_mode | self.per_mode_l | self.constants | self.outputs
        # results of the analysis
        self.vector: set[str] = set(self.per_mode) | set(self.outputs)
        self.logical: set[str] = set()
        self.assigned: dict[str, list[frozenset]] = {}
        self.used: dict[str, int] = {}
        self.read_variables: dict[tuple[str, str], int] = {}
        self.equations: set[tuple[str, str]] = set()
        self.call_outputs: set[str] = set()
        self.integers: set[str] = set()

    def header(self, lines: list[Line]) -> None:
        for line in lines:
            if not line.text:
                continue
            word, _, rest = line.text.partition(" ")
            if word in ("time", "per_mode", "per_mode_l", "constants", "output"):
                getattr(self, "outputs" if word == "output" else word).update(rest.split())
            elif word == "define":
                name, _, value = rest.partition("=")
                self.defines[name.strip()] = value.strip()
            elif word == "variables":
                for entry in line.block:
                    self.variable(entry)
            else:
                raise FormatError(f"line {line.number}: unknown declaration '{word}'")

    def variable(self, line: Line) -> None:
        if not line.text:
            return
        if match := re.match(r"(\w+)(?:\(l\))?\s+at\s+(.+)$", line.text):
            name, index = match.groups()
            self.families[name] = Family(name, index.strip())
            if "(l)" not in line.text:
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

    def expression(
        self, text: str, number: int, names: set[str], members: dict[str, str] | None = None, test: bool = False
    ) -> str:
        """Fortran for an expression. The names used are added to names. members maps 'g(l-1)' style references of
        a hierarchy equation. In tests (and definitions) whole numbers are integers"""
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
                if previous == "**" or any(subscripts) or (whole and test):
                    out.append(tok)
                else:
                    out.append(f"{value}._dl" if whole else f"{value}_dl")
            elif kind == "name":
                if tok in WORDS:
                    out.append(f" {WORDS[tok]} " if tok != "not" else ".not. ")
                elif members is not None and following == "(" and tok.rstrip("'") in self.families:
                    end = next(j for j in range(i + 2, len(toks)) if toks[j][1] == ")")
                    ref = tok + "(" + "".join(x[1] for x in toks[i + 2 : end]) + ")"
                    if ref not in members:
                        raise FormatError(f"line {number}: '{ref}' is not a neighbouring multipole")
                    out.append(members[ref])
                    i = end
                elif tok in self.per_mode_l:
                    names.add(tok)
                    out.append(f"{tok}(:, ")
                    subscripts.append(True)
                    i += 1
                elif tok in self.defines:
                    define = self.defines[tok]
                    for _, x in tokens(define, number):
                        if x in self.supplied or x in self.defines:
                            names.add(x)
                    value = self.expression(define, number, names, test=True)
                    out.append(value)
                elif tok == "l" and members is not None:
                    out.append("l")
                elif "%" in tok or tok in FUNCTIONS:
                    out.append(tok)
                else:
                    names.add(tok)
                    out.append(fortran_name(tok))
            elif tok == "(":
                subscripts.append(False)
                out.append(tok)
            elif tok == ")":
                subscripts.pop()
                out.append(tok)
            elif tok == ",":
                out.append(", ")
            elif tok in ("+", "-"):
                unary = not i or toks[i - 1][1] in ("(", ",", "=", "*", "/", "<", ">", "not", "and", "or")
                out.append(tok if unary else f" {tok} ")
            elif tok in ("==", "/=", "<", ">", "<=", ">=", "="):
                out.append(f" {tok} ")
            else:
                out.append(tok)
            i += 1
        result = "".join(out)
        return convert_where(result)

    # ---------------------------------------------------------------------------------------------- analysis

    def use(self, names: set[str], number: int, facts: frozenset) -> None:
        for name in names:
            if name in self.supplied or name in self.defines:
                continue
            if name not in self.assigned:
                raise FormatError(f"line {number}: '{name}' is used before it is assigned")
            self.used[name] = number

    def assign(self, name: str, number: int, facts: frozenset, names: set[str], sets: set[str]) -> None:
        if name in self.defines or name in self.per_mode or name in self.time:
            raise FormatError(f"line {number}: '{name}' cannot be assigned")
        previous = self.assigned.setdefault(name, [])
        if name not in sets:
            for other in previous:
                if not any((test, not value) in facts for test, value in other):
                    raise FormatError(f"line {number}: '{name}' is assigned twice on one path")
        previous.append(facts)
        if names & self.vector or name in sets:
            self.vector.add(name)

    def is_evolved(self, member: tuple[str, str], facts: frozenset) -> bool:
        """Whether an assignment of the derivative is an equation of motion: the variable has been read under tests
        that all hold here. (Values set by the tight coupling approximation are not equations.)"""
        return not self.in_tight_block and any(read <= facts for read in self.evolved.get(member, []))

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
                    if test:
                        names = set()
                        condition = self.expression(test, branch.number, names, test=True)
                        self.use(names, branch.number, facts)
                        positive = literal(test)
                        literals |= set(positive)
                        excluded.add((positive[0][0], not positive[0][1]) if len(positive) == 1 else (test, False))
                        head = "if" if j == 0 else "else if"
                        out.append(f"{pad}{head} ({condition}) then")
                    else:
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
                    array = "ayprime" if name != base else "ay"
                    if name == base:
                        self.read_variables.setdefault((family, ell), number)
                        self.evolved.setdefault((family, ell), []).append(facts)
                    self.vector.add(name)
                    self.assign(name, number, facts, {name}, sets)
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
                for family, first, last in re.findall(r"(\w+)\((\d+)\s*\.\.\s*(\w+)\)", text):
                    low = self.families[family].at(first)
                    high = self.families[family].at(self.expression(last, number, names))
                    out += [
                        f"{pad}    do ix = {low}, {high}",
                        f"{pad}        ayprime(:, ix) = merge(0._dl, ayprime(:, ix), tight)",
                        f"{pad}    end do",
                    ]
                out.append(f"{pad}end if")
            elif text.startswith("hierarchy "):
                out += self.hierarchy(line, indent, facts)
            elif text in ("sources:", "transfers:"):
                array = "OutputSources" if text == "sources:" else "OutputTransfer"
                out.append(f"{pad}if (associated({array})) then")
                if array == "OutputSources":
                    out.append(f"{pad}    {array} = 0")
                out += self.statements(line.block, indent + 1, facts | {(text, True)}, sets)
                out.append(f"{pad}end if")
            elif match := re.match(r"(source|transfer)\s+(\w+)\s*=\s*(.+)$", text):
                what, which, value = match.groups()
                code = self.expression(value, number, names)
                self.use(names, number, facts)
                target = f"OutputSources(:, {which})" if what == "source" else f"OutputTransfer(:, Transfer_{which})"
                out.append(f"{pad}{target} = {code}")
            elif match := re.match(r"([\w', ]+?)\s*=\s*([\w%]+%\w+)\((.*)\)$", text):
                results = [x.strip() for x in match[1].split(",")]
                arguments = [self.expression(x, number, names) for x in match[3].split(",")]
                self.use(names, number, facts)
                for name in results:
                    self.call_outputs.add(name)
                    self.assign(name, number, facts, set(), sets)
                out.append(f"{pad}call {match[2]}({', '.join(arguments + [fortran_name(x) for x in results])})")
            elif match := re.match(r"([A-Za-z_]\w*'*)\s*=\s*(.+)$", text):
                name, value = match.groups()
                code = self.expression(value, number, names)
                self.use(names, number, facts)
                if re.search(r"<|>|==|\.or\.|\.and\.", code) and "merge(" not in code and name not in self.defines:
                    self.logical.add(name)
                self.assign(name, number, facts, names, sets)
                target = fortran_name(name)
                if code != target:
                    out.append(f"{pad}{target} = {code}")
                base = name[:-1]
                if name.endswith("'") and base in self.members and self.is_evolved(self.members[base], facts):
                    family, ell = self.members[base]
                    self.equations.add((family, ell))
                    out.append(f"{pad}ayprime(:, {self.families[family].at(ell)}) = {target}")
            else:
                raise FormatError(f"line {number}: cannot read '{text}'")
        return out

    def hierarchy(self, line: Line, indent: int, facts: frozenset) -> list[str]:
        number = line.number
        match = re.match(r"hierarchy (\w+), l = (\d+) \.\. (\w+):$", line.text)
        if not match:
            raise FormatError(f"line {number}: expected 'hierarchy name, l = first .. lmax:'")
        name, first, lmax_name = match[1], int(match[2]), match[3]
        family = self.families[name]
        names: set[str] = set()
        lmax = self.expression(lmax_name, number, names)
        parts: dict[str, tuple[str, int]] = {}
        tail = None
        for entry in line.block:
            if not entry.text:
                continue
            if entry.text.startswith("tail "):
                tail = re.match(r"tail (\S+) modes (\w+) scattering (\S+) coupling (.+):$", entry.text)
                if not tail:
                    raise FormatError(f"line {entry.number}: cannot read tail")
                equation = [x for x in entry.block if x.text]
                if len(equation) != 1:
                    raise FormatError(f"line {entry.number}: the tail needs one equation")
                parts["start"] = (equation[0].text, equation[0].number)
                continue
            key, _, equation = entry.text.rpartition(": ")
            parts[key or "general"] = (equation, entry.number)

        def equation(key: str, ell: str, position: str) -> str:
            text, where = parts[key]
            left, _, right = text.partition("=")
            here = "3" if key == "start" else "l"
            if left.strip() != f"{name}({here})'":
                raise FormatError(f"line {where}: expected {name}({here})' =")
            if key == "start":
                refs = {
                    f"{name}({first})": f"ay(:, {position})",
                    f"{name}({first - 1})": f"ay(:, {position} - 1)",
                }
            else:
                refs = {
                    f"{name}(l)": f"ay(:, {position})",
                    f"{name}(l-1)": f"ay(:, {position} - 1)",
                    f"{name}(l+1)": f"ay(:, {position} + 1)",
                }
            used: set[str] = set()
            code = self.expression(right.strip(), where, used, refs)
            used.discard("l")
            self.use(used, where, facts)
            code = re.sub(r"\bl\b", ell, code)
            return code

        pad = "    " * indent
        out: list[str] = []
        for x in line.block:
            if x.comment:
                out.append(f"{pad}! {x.comment}")
        keyword = "if"
        if tail:
            count = self.expression(tail[1], number, names)
            coupling = self.expression(tail[4], number, names)
            scattering = self.expression(tail[3], number, names)
            out += [
                f"{pad}if ({count} > 0) then",
                f"{pad}    ix = {family.at(str(first))}",
                f"{pad}    ayprime(:, ix) = {equation('start', str(first), 'ix')}",
                f"{pad}    call HierarchyTail({count}, {tail[2]}, k, {scattering}, {coupling}, &",
                f"{pad}        ay(1, ix), ayprime(1, ix))",
            ]
            keyword = "else if"
        general = equation("general", "l", "ix + l")
        out += [
            f"{pad}{keyword} ({lmax} > {first - 1}) then",
            f"{pad}    ! Index the hierarchy loops by l directly rather than by a running index, so they vectorize",
            f"{pad}    ix = {family.at('0')}",
            f"{pad}    do l = {first}, {lmax} - 1",
            f"{pad}        ayprime(:, ix + l) = {general}",
            f"{pad}    end do",
            f"{pad}    ix = {family.at(lmax)}",
            f"{pad}    ayprime(:, ix) = {equation('last', lmax, 'ix')}",
        ]
        if "closed_end" in parts:
            out.append(
                f"{pad}    if (State%closed) ayprime(:, ix) = merge({equation('closed_end', lmax, 'ix')}, "
                f"ayprime(:, ix), abs(Kf(:, {lmax})) < 1e-6_dl)"
            )
        out.append(f"{pad}end if")
        for ell in range(first, first + 1):
            self.equations.add((name, str(ell)))
        self.use(names, number, facts)
        return out

    # ---------------------------------------------------------------------------------------------- output

    def generate(self) -> str:
        # two passes: which names are per mode can depend on later assignments
        for _ in range(2):
            self.assigned, self.used, self.read_variables, self.equations = {}, {}, {}, set()
            self.free: set[str] = set()
            self.evolved: dict[tuple[str, str], list[frozenset]] = {}
            self.in_tight_block = False
            body = self.statements(self.body, 2, frozenset(), set())
        for variable, number in self.read_variables.items():
            if variable not in self.equations:
                raise FormatError(f"line {number}: variable {variable[0]}({variable[1]}) has no equation")
        unused = set(self.assigned) - set(self.used) - self.call_outputs - self.outputs
        unused = {x for x in unused if not (x.endswith("'") and x[:-1] in self.members)}
        if unused:
            raise FormatError(f"assigned but never used: {', '.join(sorted(unused))}")

        local = [x for x in self.assigned if x not in self.outputs]
        declarations = []
        declared: set[str] = set()
        for type_name, is_vector, is_logical in (
            ("real(dl)", False, False),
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
            if group:
                if is_logical:
                    group = [f"{x}(W)" for x in group] if is_vector else group
                    start = "logical"
                else:
                    start = "real(dl), dimension(W) ::" if is_vector else "real(dl) ::"
                for i in range(0, len(group), 8):
                    declarations.append(f"        {start} {', '.join(group[i : i + 8])}")
        head = [
            "    ! Generated from fortran/equations/scalar.eqs by fortran/equations/generate.py: do not edit.",
            "    ! Included in derivs_modes (equations.f90, W = 1) and in derivs_batch (equations_batch.f90).",
            "",
            "    block",
            "        integer l, ix",
            "        logical mixed",
            *declarations,
            "",
            "        ! Only some modes of a batch tightly coupled",
            "        mixed = W > 1 .and. any(tight) .and. .not. EV%TightCoupling",
            "",
        ]
        return "\n".join(wrap(x) for x in head + body + ["    end block"]) + "\n"


def literal(test: str) -> list[tuple[str, bool]]:
    """The test as (condition, value) facts that hold in the branch"""
    if " or " in test:
        return [(test, True)]
    result = []
    for part in test.split(" and "):
        part = part.strip()
        result.append((part[4:], False) if part.startswith("not ") else (part, True))
    return result


def convert_where(code: str) -> str:
    """where(mask, a, b) -> merge(a, b, mask)"""
    while (start := code.find("where(")) >= 0:
        depth, commas = 0, []
        for i in range(start + 5, len(code)):
            if code[i] == "(":
                depth += 1
            elif code[i] == ")":
                depth -= 1
                if not depth:
                    break
            elif code[i] == "," and depth == 1:
                commas.append(i)
        mask, a, b = code[start + 6 : commas[0]], code[commas[0] + 2 : commas[1]], code[commas[1] + 2 : i]
        code = f"{code[:start]}merge({a}, {b}, {mask}){code[i + 1 :]}"
    return code


def wrap(line: str) -> str:
    """Break long lines at blanks, or else before an operator"""
    if len(line) <= MAX_LINE or line.lstrip().startswith("!"):
        return line
    indent = " " * (len(line) - len(line.lstrip()) + 4)
    result = []
    while len(line) > MAX_LINE:
        cut = line.rfind(" ", len(indent) + 20, MAX_LINE - 2)
        if cut < 0:
            raise FormatError(f"cannot break line: {line}")
        result.append(line[:cut] + " &")
        line = indent + line[cut + 1 :]
    return "\n".join(result + [line])


def main() -> None:
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    try:
        code = Generator(sys.argv[1]).generate()
    except FormatError as error:
        sys.exit(f"{sys.argv[1]}: {error}")
    with open(sys.argv[2], "w", encoding="utf-8", newline="\n") as file:
        file.write(code)


if __name__ == "__main__":
    main()
