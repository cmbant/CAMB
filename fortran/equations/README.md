# Equations files

`scalar.eqs` is the source of the scalar perturbation equations: time derivatives, line of sight sources and transfer
outputs. After changing it run

    python fortran/equations/generate.py

which rewrites `fortran/equations_scalar.f90` (the block that `derivs` and `derivs_batch` include),
`fortran/equations_scalar_integrals.f90` (the `routine` sections) and `fortran/equations_adjoint.f90` (the transposed
equations, see below). Commit them with the change: building CAMB compiles the committed files and does not run the
generator, and a unit test checks that they are up to date. It only needs Python. `generate.py equations_file
output_directory` writes elsewhere. `syntax.py` reads the file, `generate.py` writes the equations and `adjoint.py` the
transposed equations.

Expressions are Fortran expressions: the generator keeps their order and brackets, so the compiler evaluates exactly
what is written. A statement continues onto the next lines while a bracket is open (a right hand side that is wholly in
brackets is written without them). Lines are at most 120 characters.

## Layout

A header, the line `equations`, statements, then any `routine` sections. Indentation gives structure and `#` starts a
comment (comments are copied to the Fortran).

Header lines:

- `time a b`, `per_mode k tight`, `per_mode_l Kf denlk`: names supplied by the including routine that depend only on
  time, that have one value for each k mode, or one for each mode and multipole (written `Kf(l)`, or `Kf` for all).
- `constants ...`: other supplied names (parameters, objects). `output x`: values returned to the caller.
- `routines f g`: the routines that `call` can use, other than `%` methods and `mode_by_mode` ones.
- `assume condition`: a combination of tests that cannot happen (see the checks).
- `mode_by_mode f g`: routines and functions that take one mode at a time; the generator loops over the modes.
- `define name = expression`: a shorthand, replaced by the expression (in brackets where its meaning needs them).
- `momenta iq = 1 .. n, evolved for iq <= m`: momenta of the massive neutrinos; those above `m` are not evolved.
- `variables`: the evolved variables. `etak at ix_etak` gives the index of a variable, `g(l) at EV%g_ix + l` a family
  of multipoles (`Psi(iq, l)` for one set for each momentum), `clxg qg = g(0) g(1)` names members of families, and
  `not_evolved Psi(iq, l) = r(l) + pert_scale*dPsi(l)` gives a family for the momenta that are not evolved.

## Meaning

- Every name is a value at one time. A name is **per mode** if it depends on a per mode name, and otherwise depends on
  time only; the generator infers which. There are no mode indices: per mode arithmetic is elementwise.
- A name is **assigned once** on any path (and once in a loop), and has a value wherever it is used: see the checks.
- `x'` is the conformal time derivative of `x`. `x' = ...` is the equation of motion of `x` where `x` has been
  `read`. Where it is not read (an approximation replaces the variable), and inside `tight_modes`, it only defines the
  value `x'`. `g(l)' = ...` is always an equation of motion.
- Numbers are real, so `1/2` is a half. They are integers only in exponents, indices and loop limits, and when compared
  in tests; a division of numbers in an index is an error, as is a division of one integer (loop index or limit) by
  another.
- A name with an index, such as `wnu(nu)`, has one value for each eigenstate (at most `max_nu`, the same for all
  modes).

## Statements

- `name = expression`
- `read x y'`: the values of variables, or of derivatives already set.
- `call a, b = routine(args)`: a call, with the outputs passed after the arguments. `[x, y]` is an array argument.
- `if test:`, `elif test:`, `else:`: tests of time only quantities, or `any(mask)` (a test with a value for each
  mode is an error). Use `and`, `or`, `not`.
- `where(mask, a, b)`: a per mode choice. `tight` is the mask of tightly coupled modes.
- `for nu = 1 .. n:`: a loop over eigenstates or (`for iq`) momenta.
- `momenta iq:`: a loop over all momenta, written as two loops, the second with each family replaced by its
  `not_evolved` value.
- `x = sum(term)` or `x = start + sum(term)`, in a loop: `x` is set to `start` before the innermost loop, and the term
  is added for each value of its index. Each integral is written once, as one sum over all momenta. So `x` is reset
  by the innermost loop only: a sum cannot run over two nested loops.
- `tight_modes sets x, y:`: the tight coupling approximation. The block sets the listed names for tightly coupled
  modes; other modes keep the value they had. (Tight coupling can end at different times for the modes of a batch; the
  generator handles that.)
- `absent_in_tight_coupling g(2 .. lmaxg)`: these derivatives are zero for tightly coupled modes.
- `hierarchy g, l = first .. lmax:` (or `hierarchy Psi(iq), ...`) followed by
    - `g(l)' = ...`: the recursion for first <= l < lmax
    - `last: g(l)' = ...`: the truncated equation at l = lmax
    - `closed_end: g(l)' = ...` (optional): the exact last equation of closed models, used where `Kf(lmax)` vanishes
    - `tail n modes M [speed s] scattering c coupling x:` (optional) with `g(3)' = ...`: if `n > 0` the multipoles
      above 3 are replaced by `n` damped modes (`HierarchyTail`), and this is the equation for `g(3)` without the
      coupling upwards. A hierarchy that starts below l = 3 needs this.
- `damped_modes g(3): n modes M scattering c coupling x`: the damped modes above a multipole whose equation is
  written separately.
- `add l = a .. b: g(3 + l)' = term`: add a term to derivatives already set.
- `zero g(a .. b)', h(c .. d)'`: derivatives that vanish.
- `transfers:` and `sources:`: blocks evaluated if those outputs are wanted, with `transfer name = ...` and
  `source i = ...`.

`routine name(EV, y, a, nu) gives x, y:` after the equations is a separate subroutine, giving quantities of one
eigenstate from the variables `y`, for use outside the equations. It can use the same definitions.

## Checks

Errors give the line, and where relevant an example of the case that goes wrong.

Tests (`if` conditions, and loops having at least one pass) are treated as true or false quantities combined by `and`,
`or` and `not`. Two different tests are taken to be independent, unless a header line says which combinations cannot
happen, with a comment giving the reason:

    # SetupScalarEv sets evolve_baryon_cs if Do21cm
    assume not (State%CP%Do21cm and not EV%evolve_baryon_cs)

These lines are trusted, not checked against the code: verify them, and again when the code that they
describe changes. (An assumption about a test that is never made, or that
contradicts the others, is an error.) With them, the generator checks, over all combinations of the tests, that:

- wherever a name is used it has been assigned above (a value set by `tight_modes` counts outside it only when every
  mode is tightly coupled), and it is not assigned twice on one path;
- every variable read, or referred to by number such as `line(2)`, has an equation wherever it is read or referred to;
- `x' = ...` is either an equation everywhere it is made or nowhere;
- there is one equation for each multipole on a path, and each `source` and `transfer` is set once;
- an equation made only without tight coupling is listed in `absent_in_tight_coupling`;
- every assigned value can be used somewhere.

It does not check the physics, hierarchy lengths (a `hierarchy` counts as giving every multipole from its first), or
what the Fortran compiler checks (components of objects, arguments of routines, names of transfers).

Statements must be complete: unknown words, functions and routines (list those that are not `%` methods under
`routines`) are errors. `camb/tests/equations_test.py` has examples of mistakes and the errors they give.

## Transposed equations

`adjoint.py` derives from the same file the reverse of each statement (module `ScalarAdjointKernels`): the equations are
linear in the perturbation variables, so from cotangents of `ayprime` and of the CMB sources it accumulates the
cotangent of `ay`, of the inputs of each mode (`k`, `k2`, the hierarchy coefficients and `Kf`) and of the quantities
that depend only on time. The latter are calculated from the current model by the generated `ScalarBackground`, and are
not differentiated: their parameter derivatives come from neighbouring models. Nothing needs to be edited for the
transpose when an equation changes. If the equations cannot be transposed, the other files are still written, with a
warning, and `equations_adjoint.f90` is a stub that compiles and refuses every model, giving the reason (so
`get_gradient` and its tests then fail). The limits of the transpose are:

- tests are not differentiated, and a test of values of each mode counts as true (apart from `if test:` around
  sources);
- transfer outputs are not transposed;
- models with dark energy perturbations, perturbed ionization, 21cm, redshift windows or custom sources are refused
  (`ScalarAdjointUnsupported`). The assumed values of the tests that define this scope are in `ASSUMED` in
  `adjoint.py`; a call with arguments of each mode in a supported case is reported as an error by the generator;
- `HierarchyTail` is handwritten, so its transpose is too (`fortran/equations_adjoint_helpers.f90`).

`camb/tests/adjoint_kernel_test.py` checks the transpose against the equations in each approximation regime.
