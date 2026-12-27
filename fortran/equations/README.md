# Equations files

`scalar.eqs` is the source of the scalar perturbation equations. `generate.py scalar.eqs out.f90` writes the Fortran
block that `derivs` and `derivs_batch` include. It only needs Python. Expressions are Fortran expressions: the generator
keeps their order and brackets, so the compiler evaluates exactly what is written.

## Layout

A header, the line `equations`, then statements. Indentation gives structure and `#` starts a comment (comments are
copied to the Fortran).

Header lines:

- `time a b`: names that depend only on time, supplied by the including routine.
- `per_mode k tight`: supplied names with one value for each k mode.
- `per_mode_l Kf denlk`: supplied coefficients for each mode and multipole, written `Kf(l)`.
- `constants ...`: other supplied names (parameters, objects).  `output x`: values returned to the caller.
- `define name = Fortran expression`: a shorthand, replaced textually.
- `variables`: the evolved variables. `etak at ix_etak` gives the index of a variable. `g(l) at EV%g_ix + l` declares
  a family of multipoles, and `clxg qg = g(0) g(1)` names members of it.

## Meaning

- Every name is a value at one time. A name is **per mode** if it depends on a per mode name, and otherwise depends on
  time only. There are no mode indices: per mode arithmetic is elementwise.
- A name is **assigned once** on any path through the `if` tests. It must be assigned above where it is used.
- `x'` is the conformal time derivative of `x`. `x' = ...` is the equation of motion of `x` where `x` has been
  `read` under tests that also hold here. Elsewhere (where an approximation replaces the variable, and inside
  `tight_modes`) it only defines the value `x'`. Every variable that is read must have an equation.
- `read x y' `: the values of variables, or of derivatives already set.
- Numbers are real: `4/3` is one and a third. Exponents and indices are integers.

## Statements

- `name = expression`
- `a, b = routine(args)`: a call, with the outputs passed after the arguments.
- `if test:`, `elif test:`, `else:`: tests of time only quantities, or `any(mask)`.
- `where(mask, a, b)`: a per mode choice. `tight` is the mask of tightly coupled modes.
- `tight_modes sets x, y:`: the tight coupling approximation. The block sets the listed names for tightly coupled
  modes; other modes keep the value they had. (Tight coupling can end at different times for the modes of a batch; the
  generator handles that.)
- `absent_in_tight_coupling g(2 .. lmaxg)`: these derivatives are zero for tightly coupled modes.
- `hierarchy g, l = first .. lmax:` followed by
    - `g(l)' = ...`: the recursion for first <= l < lmax
    - `last: g(l)' = ...`: the truncated equation at l = lmax
    - `closed_end: g(l)' = ...` (optional): the exact last equation of closed models, used where `Kf(lmax)` vanishes
    - `tail n modes M scattering s coupling c:` (optional) with `g(first)' = ...`: if `n > 0` the multipoles above
      `first` are replaced by `n` damped modes (`HierarchyTail`), and this is the equation for `first` without the
      coupling upwards.
- `transfers:` and `sources:`: blocks evaluated if those outputs are wanted, with `transfer name = ...` and
  `source i = ...`.

## Checks

The generator reports, with the line number: a name used before any assignment, a name assigned twice on one path, a
variable read without an equation, and an assigned name that is never used. The path analysis treats each distinct test
as independent, so it cannot find a name that is only missing for an impossible-looking combination of flags.
