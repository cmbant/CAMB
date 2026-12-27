"""Tests of the generator of the scalar equations (fortran/equations), which do not need the CAMB library:
run with python -m unittest camb.tests.equations_test, or python camb/tests/equations_test.py"""

import importlib.util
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
]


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

    def test_no_integer_division_of_numbers(self):
        source = self.source.replace("if tau < tau0:", "if tau < tau0 and tau > 1/2:", 1)
        self.assertIn("tau > 1._dl/2._dl", self.generate(source)["equations_scalar.f90"])


if __name__ == "__main__":
    unittest.main()
