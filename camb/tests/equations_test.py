"""Tests of the generator of the scalar equations (fortran/equations), which do not need the CAMB library:
run with python -m unittest camb.tests.equations_test, or python camb/tests/equations_test.py"""

import importlib.util
import math
import operator
import re
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

FORTRAN = Path(__file__).resolve().parents[2] / "fortran"
GENERATOR = FORTRAN / "equations" / "generate.py"

# One-line mistakes in the equations file: (name, text replaced, replacement, text of the line reported, message).
# The text replaced is its first occurrence; a "" replacement removes it.
ADDED = "add l = 3 .. lmaxline: line(l)' = -wing2_t*g(l)/4"
MISTAKES = [
    ("misspelt name", "clxc'   = -k*z", "clxc'   = -k*zz", "-k*zz", "'zz' is used before it is assigned"),
    ("variable not read", "read clxr qr pir", "read clxr qr", "sigma_g'  = -2", "'pir' has no value when"),
    ("no equation", "clxc'   = -k*z\n", "", "read etak clxc", "clxc.0. has no equation"),
    ("no equation in one regime", "    clxg' = clxgdot\n", "", "read clxg qg", "g.0. has no equation when not"),
    (
        "no equation in one approximation",
        "        pir' = -3*pir*cothxor - clxr'\n    else:",
        "        z_u = 0\n    else:",
        "pidot_sum =",
        "'pir'' has no value when .*high_ktau",
    ),
    (
        "not zeroed",
        "absent_in_tight_coupling g(2 .. lmaxg), E",
        "absent_in_tight_coupling E",
        "hierarchy g, l",
        "g.3. .*must be listed in absent",
    ),
    ("assigned twice", "clxc'   = -k*z", "clxc'   = -k*z\nclxc'   = 0", "clxc'   = 0", "assigned twice"),
    ("two equations", "    qg'   = 4/3*(", "    g(3)' = 0\n    qg'   = 4/3*(", "hierarchy g, l", "second equation"),
    ("two sources", "source 1 = ISW", "source 1 = 0\n        source 1 = ISW", "source 1 = ISW", "assigned twice"),
    ("unused name", "clxc'   = -k*z", "clxc'   = -k*z\nunused = k", "unused = k", "never used"),
    ("misspelt key", "last: g(l)' =", "lst: g(l)' =", "lst: g(l)'", "expected 'last'"),
    ("misspelt optional key", "closed_end: g(l)'", "closed_ends: g(l)'", "closed_ends", "before 'closed_ends'"),
    ("no last equation", "last: E(l)' =", "E(l)' =", "E(l)' = -opacity*E(l) + k*EV", "second 'general'"),
    ("missing prime", "zero line(0 .. lmaxline)',", "zero line(0 .. lmaxline),", "zero line(0", "expected '''"),
    ("bracket not closed", "clxb'   = -k*(z + vb)", "clxb'   = -k*(z + vb", "clxb'   =", "unclosed bracket"),
    ("extra bracket", "clxb'   = -k*(z + vb)", "clxb'   = -k*(z + vb))", "clxb'   =", "unexpected '.'"),
    ("missing operator", "clxc'   = -k*z", "clxc'   = -k z", "clxc'   =", "unexpected 'z'"),
    ("unknown function", "where(tight,", "were(tight,", "were(tight,", "unknown function or array 'were'"),
    ("misspelt else", "    else:\n        pig = 0", "    els:\n        pig = 0", "els:", "indented block"),
    ("sum in a product", "grhonu_t    = sum(", "grhonu_t    = 2*sum(", "2*sum(", "a sum can only be used"),
    (
        "value of one tight mode",
        "slip_1)*fb\n        slip_2",
        "pig_1)*fb\n        slip_2",
        "pig_1)*fb\n",
        "'pig_1' has no",
    ),
    ("not listed", "tight_modes sets pig, pig':", "tight_modes sets pig:", "pig' = pigdot_tc", "list it in"),
    ("undeclared index", "at ix_vb", "at ix_vbb", "at ix_vbb", "'ix_vbb' in the index"),
    (
        "sum repeated",
        "pi_int    = sum(stress_term)",
        "pi_int = sum(stress_term)\n                pi_int = sum(stress_term) #2",
        "#2",
        "'pi_int' is assigned twice",
    ),
    ("term added twice", ADDED, f"{ADDED}\n            {ADDED} #2", "#2", "assigned twice"),
    (
        "twice in tight_modes",
        "E3_s    = 3/7*k/opacity*E2_s",
        "E3_s = 3/7*k/opacity*E2_s\n            E3_s = 0 #2",
        "#2",
        "'E3_s' is also assigned",
    ),
    ("no equation of dPsi(0)", "dPsi(0)' = +k*a2*qr - k*dPsi(1)", "", "clx_int  = sum(", "dPsi.0. has no equation"),
    (
        "no equation of Psi(iq, 0)",
        "Psi(iq, 0)' = -k*(4/3*z + v*Psi(iq, 1))\n            ",
        "",
        "clx_int  = sum(",
        "Psi.0. has no equation",
    ),
    (
        "assumption about no test",
        "assume not (lmaxg == 2 and lmaxg > 2)",
        "assume not (lmaxg == 2 and lmaxg > 2)\nassume not (lmaxg > 7)",
        "lmaxg > 7",
        "not a test made",
    ),
    ("integer division", "if tau < tau0:", "if tau < tau0 and lmaxg/eigenstates > 1:", "eigenstates > 1", "integers"),
    ("test of each mode", "if tau < tau0:", "if tau < tau0 and k > 0:", "k > 0", "values of each mode"),
]

# Definitions with sums, differences and signs, using each other; and the value for momenta not evolved
PROBES = {"pa": "a - adotoa", "pb": "pa*grho", "pc": "pa", "pd": "-pa", "pe": "grho + adotoa"}
NOT_EVOLVED = "pe - pc*l + l*l*pa"
# (expression, value of l as Fortran): l is replaced textually in hierarchy equations such as last: and closed_end:
EXPRESSIONS = [
    ("grho*pb - a/pc", ""),
    ("grho - pd + (-pc)", ""),
    ("pa**2 - pe*pc/pd", ""),
    ("grho - (+pa)", ""),
    ("min(pb, pe)*sqrt(pc*pc) - pd", ""),
    ("(l + 1)*pe - l*pc", "grho - a"),
    ("grho*Psi(iq, l) - pa", ""),
    ("grho*Psi(iq, l - 1) - pa/Psi(iq, l + 1)", ""),
]


def meaning(module, node, values: dict, ell: float) -> float:
    """The value of a syntax tree, expanding definitions as the equations file means them"""

    def of(x, at=ell):
        return meaning(module, x, values, at)

    match node:
        case module.Num(text):
            return float(text)
        case module.Paren(x) | module.Unary("+", x):
            return of(x)
        case module.Unary("neg", x):
            return -of(x)
        case module.Binary(op, a, b):
            operators = {"+": operator.add, "-": operator.sub, "*": operator.mul, "/": operator.truediv}
            return (operators | {"**": operator.pow})[op](of(a), of(b))
        case module.Ref("l"):
            return ell
        case module.Ref("Psi", _, [_, multipole]):
            return of(values["not_evolved"], of(multipole))
        case module.Ref("min" | "sqrt" as name, _, args):
            return {"min": min, "sqrt": math.sqrt}[name](*map(of, args))
        case module.Ref(name):
            return of(values["defines"][name]) if name in values["defines"] else values[name]


def load_module(path: Path):
    spec = importlib.util.spec_from_file_location(f"camb_equations_{path.stem}", path)
    module = importlib.util.module_from_spec(spec)
    # the modules of the generator import each other
    with (
        mock.patch.dict(sys.modules, {spec.name: module}),
        mock.patch.object(sys, "path", [str(path.parent)] + sys.path),
    ):
        spec.loader.exec_module(module)
    return module


def load_generator():
    return load_module(GENERATOR)


@unittest.skipUnless(GENERATOR.exists(), "Fortran equations source not available (e.g. installed package)")
class EquationsGeneratorTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.generator = load_generator()
        cls.source = GENERATOR.with_name("scalar.eqs").read_text(encoding="utf-8")

    def generate(self, source: str) -> dict[str, str]:
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "scalar.eqs"
            path.write_text(source, encoding="utf-8")
            return self.generator.generate(path)

    def test_generated_files_up_to_date(self):
        adjoint = load_module(GENERATOR.with_name("adjoint.py"))
        files = self.generate(self.source) | adjoint.generate(GENERATOR.with_name("scalar.eqs"))
        for name, code in files.items():
            self.assertEqual(
                (FORTRAN / name).read_text(encoding="utf-8"),
                code,
                f"{name} is out of date: run python fortran/equations/generate.py",
            )

    def test_mistakes_are_reported(self):
        for name, old, new, marker, message in MISTAKES:
            with self.subTest(name):
                self.assertIn(old, self.source)
                source = self.source.replace(old, new, 1)
                self.assertIn(marker, source)
                line = source[: source.index(marker)].count("\n") + 1
                with self.assertRaisesRegex(self.generator.FormatError, f"^line {line}: .*{message}"):
                    self.generate(source)

    def test_definitions_keep_their_meaning(self):
        source = self.source.replace(
            "momenta iq =", "".join(f"define {name} = {value}\n" for name, value in PROBES.items()) + "momenta iq =", 1
        )
        source = re.sub(r"not_evolved Psi\(iq, l\) = .*", f"not_evolved Psi(iq, l) = {NOT_EVOLVED}", source)
        adjoint_module = load_module(GENERATOR.with_name("adjoint.py"))
        adjoint = adjoint_module.Adjoint(GENERATOR.with_name("scalar.eqs"))
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "scalar.eqs"
            path.write_text(source, encoding="utf-8")
            # (one set of modules, so that the syntax trees of both are of the same classes)
            forward = adjoint_module.forward
            generator = forward.Generator()
            generator.read_file(path)
        adjoint.gen.defines, adjoint.gen.not_evolved = generator.defines, generator.not_evolved
        syntax = adjoint_module

        def tree(text: str):
            return syntax.parse_statements([forward.Line(1, f"x = {text}")])[0].value

        values = {"a": 0.37, "adotoa": 1.9, "grho": 5.3, "l": 4.0}

        def python(code: str) -> float:
            return eval(code.replace("_dl", ""), {"min": min, "sqrt": math.sqrt}, values)

        def check(code: str, expression: str, ell_code: str):
            trees = {"defines": {k: tree(v) for k, v in PROBES.items()}, "not_evolved": tree(NOT_EVOLVED)}
            ell = python(ell_code) if ell_code else values["l"]
            expected = meaning(forward, tree(expression), values | trees, ell)
            self.assertAlmostEqual(python(code), expected, delta=1e-12 * abs(expected), msg=f"{expression}: {code}")

        for expression, ell in EXPRESSIONS:
            node = tree(expression)
            generator.unevolved = "Psi" in expression
            check(generator.code(node, set(), forward.Context(1, ell=ell)), expression, ell)
            adjoint.unevolved = generator.unevolved
            if not ell:
                check(adjoint.code(adjoint.localise(node)), expression, ell)

    def test_transposes_are_optional(self):
        adjoint = load_module(GENERATOR.with_name("adjoint.py"))
        for term, transposed in (("0*k**(3/2)", True), ("0*CP%my_term(a)", False)):
            with self.subTest(term), tempfile.TemporaryDirectory() as folder, mock.patch("sys.stderr"):
                path = Path(folder) / "scalar.eqs"
                path.write_text(self.source.replace("clxc'   = -k*z", f"clxc'   = -k*z + {term}", 1), encoding="utf-8")
                self.assertIn(term.split("(")[0][2:], self.generator.generate(path)["equations_scalar.f90"])
                text = adjoint.generate(path)["equations_adjoint.f90"]
                self.assertEqual("could not be transposed" not in text, transposed)

    def test_transposed_powers_are_standard_fortran(self):
        adjoint = load_module(GENERATOR.with_name("adjoint.py"))
        terms = " + ".join(f"0*k**{power}" for power in ("0", "1", "3", "0.5", "(-2)", "(-0.5)"))
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "scalar.eqs"
            path.write_text(self.source.replace("clxc'   = -k*z", f"clxc'   = -k*z + {terms}", 1), encoding="utf-8")
            text = adjoint.generate(path)["equations_adjoint.f90"]
        self.assertNotIn("could not be transposed", text)
        # no sign directly after an operator
        self.assertNotRegex(text, r"[*/] *[-+] *[\w(]")

    def test_exponents_are_double_precision(self):
        source = self.source.replace("clxc'   = -k*z", "clxc'   = -k*z + 0*k**1.1 + 0*k**3", 1)
        text = self.generate(source)["equations_scalar.f90"]
        self.assertIn("**1.1_dl", text)
        self.assertIn("k**3\n", text)

    def test_no_integer_division_of_numbers(self):
        source = self.source.replace("if tau < tau0:", "if tau < tau0 and tau > 1/2:", 1)
        self.assertIn("tau > 1._dl/2._dl", self.generate(source)["equations_scalar.f90"])


if __name__ == "__main__":
    unittest.main()
