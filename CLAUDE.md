# CLAUDE.md

Guidance for Claude Code in this repository. It holds the rules; the code and its comments
describe how things work, and the README describes what hosts see.

## Project

OpenTrustRegion is a Fortran library implementing a second-order trust-region optimizer,
with Fortran, C and Python (ctypes) interfaces to one compiled library. The core solver
(`src/`) works on abstract callbacks (parameters, gradient, Hessian-vector products) and
knows nothing about the problem. Opt-in extensions live under `extensions/<name>/`:
- **OAO** and **MO**: orbital objects, the orbitals parameterized in the orthogonalized AO
  basis or by the occupied-virtual rotations of MO coefficients, with exact-Hessian
  callbacks.
- **Density QN**: a history-based approximate Hessian of the density matrices (ARH and its
  multisecant relatives) on top of either orbital object; `ENABLE_DENSITY_QN` builds OAO
  and MO too.

What the extensions share (the extension object, the orbital basis type, shared numerics,
the C holder) lives in `extensions/common`; the MO numerics never depend on OAO's.

Where things live:
- `src/opentrustregion.f90`: module `opentrustregion_core` (solver, stability check,
  subsystem solvers, settings and state types, callback interfaces, error codes) and the
  facade `opentrustregion`, which re-exports only the public Fortran interface. The library
  and the unit tests use `opentrustregion_core`; the system tests use the facade, as a host
  does, so a name missing from it fails to compile.
- `src/c_interface.f90`: the `bind(C)` layer of the core (settings and state twins with
  their conversions, callback bundles, `*_f_wrapper`s, entry points). Its module-scope
  procedure pointers `solver`/`stability_check` are seams only tests point at mocks.
- `include/opentrustregion.h` and `extensions/<name>/include/`: the C headers.
- `pyopentrustregion/python_interface.py` and
  `pyopentrustregion/extensions/<name>/python_interface.py`: the ctypes interfaces.
- `extensions/<name>/src/<name>.f90` and `<name>_c_interface.f90`: an extension and its C
  layer; `extensions/common/src/common.f90` (`otr_common`) and `common_c_interface.f90`
  (`otr_common_c_interface`) hold the shared parts.
- `tests/`, `extensions/<name>/tests/`: Fortran unit tests, C integration tests, mocks and
  reference data; the Python drivers are `pyopentrustregion/tests.py`,
  `pyopentrustregion/extensions/<name>/tests.py` and `pyopentrustregion/testsuite.py`.
- `tools/f90_layout.py`: the Fortran layout checker.

## Build and test

```sh
# Fortran/C build
mkdir build && cd build
cmake ..              # add -DBUILD_SHARED_LIBS=ON for shared
cmake --build .

# Python install (scikit-build-core drives CMake, see pyproject.toml; CMake options
# are passed as -C cmake.define.<OPTION>=<VALUE>)
pip install .
pip install -e .       # editable

# full suite: unit, integration and system tests through libotrtestsuite
python3 -m pyopentrustregion.testsuite     # installed/editable build, run outside the checkout
python3 pyopentrustregion/testsuite.py     # source tree against ./build

# quick check of an installed library, also of a published wheel without libotrtestsuite
python3 -m pyopentrustregion.verify_install

# single test class or method
python3 -m unittest pyopentrustregion.testsuite.OpenTrustRegionUnitTests.test_solver
```

The system tests need `pyopentrustregion/test_data/*.bin`. The Python driver finds a
development build only in `<repo>/build` (after the conda prefix, the installed package and
`pyopentrustregion/`); to run another build directory, run from a scratch directory with
symlinks named `pyopentrustregion` and `build` pointing at the checkout's package and that
directory.

**Before finishing a change:** build with `-DCMAKE_BUILD_TYPE=Debug` (`-Wall -Wextra
-fcheck=all`) and run the suite. After touching `extensions/common/`, also build with each
extension enabled alone and with none, since the shared code and tests are built with any
extension.

**CMake options:**
- `ENABLE_OAO`, `ENABLE_MO`, `ENABLE_DENSITY_QN`: default OFF in CMake; pip builds, wheels
  included, enable all three through `cmake.define` in `pyproject.toml`, and
  `-C cmake.define.ENABLE_<NAME>=OFF` leaves one out.
- `INTEGER_SIZE` (`4` or `8`): integer width, autodetected if unset (32-bit BLAS first);
  the library is named `libopentrustregion_32`/`_64`. With 64-bit BLAS integers,
  `USE_ILP64` switches `ip`/`c_ip` privately and the target exports `OTR_ILP64` for the
  header.
- `BLAS_LIBRARIES`/`LAPACK_LIBRARIES` and `OpenTrustRegion_HOST_PROVIDES_BLAS` require
  `INTEGER_SIZE`; the latter skips the testsuite.
- `OpenTrustRegion_BUILD_TESTING` (ON at top level) builds `libotrtestsuite`, which carries
  the library's objects itself: Flang gives every shared library its own derived-type
  descriptors, so a bundle a test builds would fail `select type` in another library.
- Environment: `CONDA_BUILD=1` makes a pure-Python wheel (the conda package ships the
  library separately); `OTR_RELEASE_WHEEL=1` selects the release overrides
  (`INTEGER_SIZE=4`, no testsuite or test files). An override replaces `cmake.define`
  unless it sets `inherit.cmake.define = "append"`, as the release overrides do.

## Conventions

**Formatting.**
- Fortran lines have at most 88 columns. `tools/f90_layout.py` defines layout, spacing,
  keywords, strings and comment placement; its docstring is the rule list, so don't apply
  its rules by hand. Run `python3 tools/f90_layout.py` after every Fortran edit: it checks
  touched statements by default, `--fix` applies fixes, `--all` checks whole files as CI
  does (`--all --fix` needs explicit paths). It also checks untracked `.f90` files in full,
  so move scratch copies out of the tree before `--fix`. Statements containing a comment,
  `;` or a continuation line starting with `&` are never reflowed; shorten them by hand.
- Array shapes follow the names (`x(n_param), hess_x(n_param)`), never a `dimension`
  attribute.
- Comment blocks (Fortran and Python) fill every line up to 87 columns; only the last line
  of a block may reach 88. Keep deliberate breaks, such as before a list. No tool rewraps
  comments, so check blocks you edited.
- Every procedure opens with a `!` comment block saying what it does, and every logical step
  inside gets a lowercase `!` comment. Reasons for an order of steps or for when memory is
  freed belong at the step, not in the header.
- Python: `black pyopentrustregion tools`. C: `clang-format -i` on every touched `.c`/`.h`
  (repo `.clang-format`, LLVM style, 88 columns).

**Clarity over performance, except in the orbital extensions.** The core is not on the hot
path: prefer short, obviously correct code and don't propose performance refactors without
evidence from a real workload. OAO, MO and density QN run in every solver iteration, and
density QN's approximate Hessian replaces the host's Hessian products, so don't add
avoidable `O(n^3)` work there (transforming a matrix twice, rebuilding one the object
holds).

**BLAS in production, intrinsics in tests.** Production code uses BLAS (`dnrm2`, `ddot`)
for norms and dot products. Tests use intrinsics (`norm2`, `dot_product`, `matmul`, `sum`,
`transpose`) and BLAS/LAPACK only where no intrinsic exists (`dsyev`, `dgeev`, `zheev`).

**Integer kinds and BLAS.** All Fortran is preprocessed; integer kinds and the 64-bit BLAS
symbol remap come from `#ifdef USE_ILP64` and CMake definitions, never from hard-coded
kinds. BLAS/LAPACK are called through implicit interfaces (`external :: dgemm`), so:
- every integer argument is `ip`-kinded (`1_ip`, `size(x, kind=ip)`, `integer(ip)` locals),
  also for project routines with `integer(ip)` dummies. A mistake only breaks
  `INTEGER_SIZE=8`, reported at two unrelated call sites of the same routine; fix the
  kinds, not the named site.
- a newly used BLAS/LAPACK symbol, also in tests, goes into the `name=name_64` remap lists
  in `CMakeLists.txt`; a missing entry corrupts arguments at run time in ILP64 builds.

To verify the remap without an ILP64 BLAS, link stub libraries and check that no object
references a BLAS/LAPACK symbol without `_64` (on Linux a clean link proves nothing):

```sh
cc -shared -o /tmp/blas64stub.dylib /tmp/stubs.c   # one empty function per name_64_ symbol
cmake -S . -B /tmp/build_ilp64 -DINTEGER_SIZE=8 \
      -DBLAS_LIBRARIES=/tmp/blas64stub.dylib -DLAPACK_LIBRARIES=/tmp/blas64stub.dylib \
      -DBLAS_64=1 -DLAPACK_64=1 -DENABLE_DENSITY_QN=ON -DBUILD_SHARED_LIBS=ON
cmake --build /tmp/build_ilp64
find /tmp/build_ilp64 -name '*.o' | xargs nm -u | awk '{print $NF}' | grep -E '^_?[dz][a-z0-9]+_$'   # must print nothing
```

**Local arrays in production code** whose size grows with the problem (parameters, AOs,
orbitals) are allocatable, so that they live on the heap rather than on the stack, where
Intel compilers and `-fstack-arrays` put automatic arrays. Arrays of subspace, history or
particle-channel size and function results keep their explicit shape. Allocatable local
arrays are allocated explicitly, with `source=` where they start from a value and `mold=`
where they take another array's shape, never on assignment, for which gfortran warns about
uninitialized descriptor fields. They are freed on return, so a `deallocate` only lowers
the peak memory or precedes a reallocation, never directly before the procedure returns.

## Testing

### Tiers

- **Unit tests** run one routine against mocks, with exactly one registered test per
  production routine.
- **Integration tests** (`*_c_integration_tests.c`, the `Py*IntegrationTests` classes) run
  the real library through one interface's declarations, one test per interface scenario.
  They gain a check only when a new callback, settings or state field, return value or
  standard-error message crosses their interface. The layout tests read back every settings
  and state field that Fortran fills field by field, and compare struct sizes with the
  sizes the library exports; `python_interface.py` checks the ctypes sizes at import.
- **System tests** (`opentrustregion_system_tests.f90`) run `solver` and `stability_check`
  on the water Foster-Boys localization. A new option that selects a different algorithm
  gets its own `test_h2o_fb_solver_<option>` or `test_h2o_fb_stability_check_<option>`,
  never combined with another non-default option; an option that only tunes the algorithm
  another option selects is covered by unit tests.

Cover a new setting inside the unit test of the routine it affects, including every
materially different branch it can drive (e.g. interior and boundary-crossing steps).

### Unit tests must not depend on untested code

A unit test calls only the routine it tests, never another production routine to build its
inputs or expected values.
- Build inputs directly: randomly, with LAPACK or by hand.
- Where the routine calls other modules' routines, compute the expected value with
  independent `ref_*` reimplementations (e.g. `ref_unpack_asymm`, `ref_project_ov`,
  `ref_hess_x_oao` in `oao_unit_tests.f90`).
- Where a routine merely delegates (a role callback), assert the contract: it hands its
  inputs to the callee and passes on what the callee returned.
- Exercise only the options the routine itself distinguishes. For a callee, check that it
  was called with the right arguments and that its result is used, not the callee's own
  branches (e.g. `test_solver` checks that `line_search` hands the step to `bracket`;
  `test_bracket` covers its branches).
- C settings for C-interface tests are built field by field (`get_reference_*_values`,
  `unset_callbacks`, `setup_unwired_solver_settings_c`), never through the conversions
  under test. The C-interface tests of factories point the factory seams at mocks and
  restore them before returning, since later tests call the real factories.
- Orbital objects are built from test-local `target` arrays through fixtures
  (`setup_mo_object`, `setup_minimal_mo_object`, `setup_density_qn_and_mo_objects`, ...),
  never through a factory; `setup_owning_solver_settings` lets settings own a hand-built
  object. Setting `s_inv_sqrt` to the identity makes the AO and OAO bases coincide. Build
  density QN objects with `density_qn_mo_type(mo)`/`density_qn_oao_type(oao)` only after
  the orbital object's quantities are allocated, on an object with the `target` attribute
  that outlives them.

### Writing a unit test

- Assume success (`test_<name> = .true.`), then one `if (...) then` / `write(stderr, *)
  "test_<name> failed: ..."` / `test_<name> = .false.` block per assertion. Return early
  only where a later assertion would crash or has nothing left to check.
- Compare with a finite reference through `is_close` (`.not. is_close(x, ref)`, `.not.
  all(is_close(x, ref))`, a third argument for a tolerance other than `tol`, `0.0_rp` for
  exact agreement) and check bounds through `is_below`, `is_at_most`, `is_above`,
  `is_at_least`, also for values that must vanish (`is_at_most(abs(x), 0.0_rp)`). These
  fail for NaN; `abs(x - ref) > tol` would let it pass. Python uses `np.isclose`, and C and
  Python write bounds as negated conditions (`not x < 0.0`).
- One registered test per routine: cover configurations (QN method, shell, basis) as cases
  inside it, through a loop or an unregistered `check_*` helper, with the case name in
  every failure message. Run every case and combine results with
  `if (.not. check_case(...)) test_x = .false.`, never `test_x = test_x .and. ...`,
  which gfortran short-circuits.
- An error the routine detects itself: assert the error code and that an error message was
  printed (`setup_error_logging`), not its text. Warnings are compared by exact text
  against the module's `*_warning_msg` parameter.
- Error propagation: a test checks the origins at the routine's own callback call sites
  and for errors an internal callee detects in the routine's arguments. Passing on a
  callback's error through callees is covered by the fault-injection sweeps in
  `test_solver` and `test_stability_check`: a new callback gets a `faulty_*` mock and an
  entry in the fault lists, and an option that changes which callbacks run gets a sweep
  case. An error that only arises inside a callee's algorithm is provoked in the callee's
  test, not through the caller.
- Prefer generated data (`generate_random_*`, `random_number`). Hand-typed values only
  where the expected result depends on them; keep structure (block-diagonal etc.) where
  production has it, randomized within.
- Arrays have explicit shape, since test sizes are small. They are allocatable only where
  the shape is not known at the declaration, such as when it changes between the cases of
  a loop, or where an allocatable dummy or what a mock records needs it.
- Dimensions: import the shared ones (`otr_common_test_reference`, the OAO and MO
  reference modules; in the core the Hartmann `n_param` of `opentrustregion_unit_tests.f90`
  and the C-fixture `n_param` of `test_reference.f90`) instead of redeclaring them.
  - Every dimension is defined once, without a basis suffix, and one quantity has one name
    (`n_occ`, never `n_electrons`).
  - A clashing local name renames the import with the suffix `_ref` (`n_occ_ref =>
    n_occ`), never the prefix `ref_`.
  - The shared `n_param` fits only tests at the shared `n_particle`.
  - Tests with hand-derived expected values for a small structured case may keep their own
    dimensions.
- Verify that a new test fails when the routine is broken: mutate it (flip a sign, drop a
  term), rebuild, run, restore. Mutate one routine per rebuild unless no test runs more
  than one of the mutated routines, wait a second between rebuilds (otherwise
  `libotrtestsuite` may not relink), and pick another mutation if one is benign for the
  test's input.

### Registering a test

A `logical(c_bool) function test_<routine>() bind(C)` is reachable only once wired into:
1. the CMake test source list `OPENTRUSTREGION_TESTS` (inside `if(ENABLE_<EXT>)` for an
   extension, `if(ANY_EXTENSION_ENABLED)` for the shared extension code);
2. the alphabetically ordered name list without the `test_` prefix in
   `fortran_tests[...]` of `pyopentrustregion/tests.py` or
   `pyopentrustregion/extensions/<ext>/tests.py`;
3. an `@add_tests` class in that file using the list;
4. the class import in `pyopentrustregion/testsuite.py`.

A new test in an existing file needs only step 2. A listed name without a Fortran symbol
fails with `AttributeError: dlsym(...)`. System and C integration tests are registered the
same way in the `opentrustregion_system_tests`, `c_integration_tests` and
`<name>_c_integration_tests` lists.

### Test code layout

Files by role:
- `test_reference.f90`, `<name>_test_reference.f90`: tolerances, comparisons, reference
  values, `ref_*` reimplementations used beyond unit tests, the reference settings and
  states (a distinct value in every field, exported field by field to C and by name to
  Python, so no test reaches its reference through the conversions it tests), callback
  checkers (`same_callbacks`, `unset_callbacks`, `callbacks_wrapped`,
  `check_<callback>_funptr`/`_c_funptr`) and the host-context fixtures (`arm_host_context`,
  `check_host_context`, ...).
- `<name>_unit_tests.f90`: the Fortran-level `test_*` functions and the fixtures and mocks
  only they need.
- `<name>_mock.f90`: mocks of the module's own routines bridged to C (`solver`,
  `stability_check`, factories).
- `<name>_c_interface_unit_tests.f90`: tests of the `bind(C)` layer, with their own local
  `bind(C)` mocks.
- `<name>_c_interface_mock.f90`: `bind(C)` mocks for the Python interface unit tests.
- `*_c_integration_tests.c`: what one file provides to others is declared in its own header,
  which the file includes.

Placement: code lives at the most common level that actually uses it, checked against real
usage. Needed by every extension: `extensions/common/tests/`. Needed by some: the most
foundational of them (OAO helpers shared with density QN in `oao_unit_tests.f90`, MO
helpers in `mo_unit_tests.f90`; what OAO and MO share in `common_test_reference.f90` or
`common_unit_tests.f90`). Within a level, a helper goes to `*_test_reference.f90` only if
something other than unit tests calls it. The mock logger and `setup_settings` live in
`tests/opentrustregion_unit_tests.f90`.

Reuse the shared test infrastructure before writing new: the callback mocks of
`extensions/common/tests/common_mock.f90` (which can fail at a given call or return a NaN),
the toy model and run helpers of `common_c_integration_tests.c`, and the Python helpers of
`pyopentrustregion/extensions/common/tests.py` (reference settings by name, shared callback
mocks, `toy_model`/`ToyRun`, `setup_wired_solver_settings`, `check_released`).

**`ref_*` naming.** The prefix marks an independent reimplementation of what a production
routine computes, wherever it lives and however a call site uses it. A fixture building a
plausible input doesn't take it. An unusual name to avoid a clash with a name in scope is
fine (`ref_unpack_asymm` because `unpack_asymm` is in scope).

**Module-level `use` in test files** is limited to the kinds (`rp`, `ip`, `c_rp`, `c_ip`),
`kw_len`, `stderr`, `stdout`, `tol`, the comparisons and bounds, `n_param`/`n_param_c` and
the reference settings with their operators (in extension tests also `ref_<name>_settings`),
intrinsic modules (names from `iso_c_binding` are always imported at module level), and
what a declaration in the specification part needs: the parent of a test-local type, the
interface of a compliance-checking procedure pointer, the type of a recording variable or a
component, or a generic interface the module extends. Everything else is imported inside
the test that uses it.

**Helper procedures.**
- A `check_*` helper must remove real duplication: write one helper parameterized over the
  case or a loop, not one function per case. A helper called once without arguments stays
  inline, unless it is a mock or a function used in an expression (such as a `ref_*`).
- A helper used by one procedure is its internal procedure, unless it belongs to a family
  of module-level `ref_*` twins. Internal procedures use the host's variables directly and
  give their own loop indices and dummies names the host doesn't use.
- Mock callbacks assigned to procedure pointers, and everything in `*_mock.f90`, stay
  module procedures: a pointer to an internal procedure needs an executable-stack
  trampoline, which glibc ≥ 2.41 refuses to `dlopen`, breaking the testsuite on Linux.
- Shared helpers sit before the first test, grouped as mocks, generators, fixtures, `ref_*`,
  then `check_*` (a group used by an earlier one moves up), ordered like the production
  code they serve. Names: `generate_random_<what>`, `<what>_matrix` for deterministic
  constructors, `setup_<what>` for fixtures.

## Interfaces must stay consistent

A change to a core callback signature or a settings or state field (added, removed,
reordered) lands in the same change in all of these (a state field in all but 5):
1. `src/opentrustregion.f90`: the abstract interfaces and the settings and state types,
   and for a new callback interface or error code its entry in the facade's `only:` list.
2. `src/c_interface.f90`: the C interfaces, `bind(C)` settings and state twins, the
   conversions `assign_*_f_c`/`assign_*_c_f`/`assign_*_state_c_f` (and
   `assign_*_state_f_c` in `extensions/common/src/common_c_interface.f90`), and for a
   callback its slot in `c_callbacks_type`, its argument of `store_optional_c_callbacks`
   and its `*_f_wrapper`.
3. `include/opentrustregion.h`.
4. `pyopentrustregion/python_interface.py`: the ctypes `_fields_`, `CFUNCTYPE`s, and for a
   callback its `callback_fields` entry and Python interfaces.
5. The default initializers of the settings components, the only definition of the
   defaults (apart from the sentinels `init_defaults` resolves); a default must stay
   distinct from its reference value, except for logicals.
6. `README.md`: argument lists, snippets, state field descriptions, error-code table.
7. `tests/test_reference.f90`: the reference value, comparisons `equal_*`/`equal_*_c`,
   export `get_reference_*_values`, lookup `reference_field` and the C layout test line;
   for a callback also `same_callbacks`, `unset_callbacks`, `callbacks_wrapped` and a
   distinct address; for a logical its name and field in the two parallel arrays of the C
   layout test, which a static assert keeps in step; for a state field the reference
   state, `equal_*_state_c`, `get_reference_*_state_values`, `reference_state_field`, its
   `check_state_field` line and a value in the mock states of `opentrustregion_mock.f90`.
   The Python settings and layout tests read the fields by name and need no change.

A new callback also needs its checkers `check_<callback>_funptr`/`_c_funptr`, mocks in both
unit suites (a `faulty_*` one included), a callback in `c_integration_tests.c` and its name
in the Python tests.

An extension's callback signature change touches its six places: the Fortran interface and
settings (`<name>.f90`, or `common.f90` for shared ones), the `bind(C)` interface, bundle
slot and wrapper (`<name>_c_interface.f90` or `common_c_interface.f90`), the header, the
Python interface, the mocks in both unit suites with their checkers, and the reference
values and Python mocks. It also reaches the README and, for the orbital extensions, the
host callbacks of the integration tests (`common_c_integration_tests.c`,
`toy_model`/`ToyRun`).
A settings field of an extension also needs its reference value, comparisons, export,
lookup and its line in `test_<name>_settings_layout`.
- Remove a callback an extension doesn't need from all places rather than leaving it
  unused.
- Where one C slot must accept either of two callback signatures, use a named union of the
  two typedefs; one typedef where the signatures coincide.

## Error codes

Codes are `OOEE`: origin × 100 + specific code (README table, which must stay in sync with
the origin parameters).
- Every core callback but the convergence check and the logger is called through its
  `invoke_*` routine, which counts the call, tags the callback's error with its origin
  (`add_error_origin`) and rejects non-finite outputs as an error of the solver or
  stability check; a NaN objective function value counts as infinite and rejects the step.
  No other routine calls callbacks or checks their outputs. A new callback gets an
  `invoke_*` routine.
- Every extension has its own origin in its module (`error_mo`, `error_oao`, ...). Its
  factory tags the errors it detects; its object tags its own errors through
  `extension_type%error_origin`.
- Host callbacks an extension consumes itself go through the extension's `invoke_*`
  routines, which tag with the callback's own `7x` origin (`error_evaluate_dm`, ...) and
  reject non-finite outputs with the object's origin. A new host callback gets such an
  origin, an `invoke_*` routine and a README row.
- `add_error_origin` only tags codes below 100, so nothing is re-tagged after a call that
  returns a host callback's error. C returns the code; Python raises a `RuntimeError`
  holding the raw code.

## Design rules

### Core

- **Settings** are inputs only. Every component has a default initializer, the only
  definition of the defaults; defaults depending on other settings are sentinels (a
  negative `n_random_trial_vectors`) that `init_defaults` resolves. A component shared by
  solver and stability check but with different defaults is declared in both types.
  `solver`, `stability_check` and the factories work on a local copy; only `init_defaults`
  and the sanity checks write it. C's `*_init()` and Python's settings classes obtain the
  defaults from `init_*_settings_c`, so they are never repeated in C or Python. C settings
  carry an `initialized` flag set by `*_init()`; uninitialized C settings are replaced by
  the defaults with a warning printed regardless of the verbosity, and `NULL`/`None` means
  the defaults.
- **States** are plain records the entry points take as an optional `intent(out), target`
  argument and keep current during the call. C has `bind(C)` twins, into which
  `copy_state_to_c` copies before every callback into C and when it returns, also after an
  error. Settings and state structs have no size or version member, so their fields change
  only in minor versions (the library's `SOVERSION` is major.minor).
- **Host context.** Every callback takes `class(*), intent(in), pointer :: context` as its
  last dummy (`void *context` in C) and receives `settings%context`, passed unconditionally
  (a pointer, never allocatable). Nested stability settings inherit the solver's context
  and callbacks where they have none; a context they set wins for every callback the
  internal check calls. The extensions' host callbacks receive the context of their own
  extension's settings.
- **Re-entrancy.** There is no module-level callback state: C entry points keep their
  callback bundle on their own stack frame, and every procedure is compiled recursive, so
  solves nest and run concurrently (`-frecursive`/`-recursive` in `CMakeLists.txt`; the
  nested solve of `test_solver_c` fails in a Debug build without it). The internal
  stability check gets its own bundle, starting as a copy of the solver's. The only global
  state is the random number generator, which `init_rng` reseeds on every call.

### Extensions

- **Objects and wiring.** An extension object is an `extension_type` with a level for the
  solver and one for its stability check. Its roles are type-bound procedures, deferred
  except the projection, which by default forwards to the host's projection of the level;
  `provides` must say whether its type overrides it, and a role becomes a type-bound
  procedure only once an extension provides it. A factory wires the role callbacks into
  `extension_solver_settings_type`, which owns the wired objects; the solver takes only the
  parent type, so objects are never copied. Factories require the record of the solver
  state the host also passes to `solver` (a C `NULL` is an error), which their object
  reads; for C hosts through a copy `refresh_state` refreshes before every role.
- **Every factory call creates a new object** (density QN with an empty history), so a
  second call on wired settings stacks a new object on the first. Factories run their
  sanity checks first, and a failed setup frees the object without changing the settings.
- **C hosts** get a holder (`extension_holder_type`) per factory call, returned as
  `void *extension` and freed by `release_extension`; a holder holding an object must never
  be copied. A projection an object doesn't perform is forwarded straight to the host's C
  function. Wrappers and role callbacks that an extension can re-enter are `recursive`.
- **Python layer.** Settings objects build their `CFUNCTYPE` callbacks once, at
  construction; exceptions raised in callbacks are kept with the call whose library called
  them (`LibraryCall`, `calling_call`) and raised after it returns. Arrays handed to
  callbacks as inputs are read-only. Factories keep what the object needs alive through
  their owner (`ExtensionOwner`, `OrbitalOwner`), which the settings and returned functions
  keep alive, so no reference cycle forms. Python checks only what the C interface can't
  (shapes, memory layout, the occupation list's length, callable signatures); value ranges
  are checked only by the Fortran sanity checks.

### OAO, MO and density QN

- **Naming:** `_cs`/`_os` for closed- and open-shell variants everywhere. What does the same
  in both bases carries the basis before the spin and role suffixes
  (`<name>_<basis>_<spin>_<role>`); `orbital_basis_type` methods are `<method>_mo`/`_oao`,
  density QN methods `<method>_density_qn_mo`/`_oao`, roles `<role>_<extension>`. The
  `oao_` prefix of `otr_oao`'s own routines is a namespace.
- **Order:** variants stay together, MO before OAO, closed before open shell, role suffixes
  last; tests follow the order of the routines they test.
- **Factories read the same in all languages:** `mo_factory` and `oao_factory` with the
  same arguments in the same order, sizes included; `density_qn_factory` builds on the
  object the settings were last wired with (`density_qn_factory_cs`/`_os` in Fortran, one
  function in C and Python).
- Shared code dispatches on `class(density_qn_type)` and `orbital_basis_type`, never
  branches on the basis. Methods read dimensions from `self` and never also receive a
  component they write.
- No object frees memory through a pointer. OAO points `dm_ao` at the caller's density
  matrix; MO points `mo_coeff` and `ao_overlap` at the caller's arrays and `dm_ao` at its
  own `own_dm_ao`, so MO objects are set up where they live and moved with `move_alloc`,
  never assigned. The caller's arrays have to outlive the object.
- The objective functions reject a step rotating an orbital pair by more than π/4
  (`max_orbital_rotation`) with an infinite energy, without evaluating it.
- `evaluate_dm` of the orbital factories is optional (for an object only density QN uses);
  roles needing it return an error (`check_evaluate_dm`) and the factory warns.
- Projection: MO provides none, so a caller's projection is used as it is; OAO applies its
  own and then the caller's; density QN provides none.
- MO symmetry (`orbsym`) works through `param_mask`: every packing goes through
  `pack_ov`/`unpack_ov`/`mo_param_rows`, never `reshape` or `n_occ * n_virt` counts,
  `count_mo_params` counts parameters, and Fock blocks are diagonalized per irrep
  (`diagonalize_per_irrep`), so that eigenbasis rotations keep the mask. MO tests cover
  symmetry through the shared occupation cases (`case_irreps`), and their `ref_*` helpers
  derive same-irrep pairs from the irreps, never from `param_mask`.
- `static_hess_eigen` selects the exact eigendecomposition of the static Hessian part or
  its diagonal approximation, whose eigenbasis is the parameter basis (no decomposition,
  rotations return their vector, eigenvalues are the Hessian diagonal). Code using the
  eigenbasis goes through the orbital basis's `refresh_hess_eigen` and rotation methods,
  so that it works in both modes.
- The density QN history lives in a fixed orthonormal history basis (OAO: the OAO basis;
  MO: the MOs the object was constructed with) as √2-scaled upper triangles, newest first,
  and is transformed once on entry. What it holds is recorded explicitly: the `step` of a
  trial point (`find_trial`), `current_in_history`, and exact-exchange or non-linear
  potentials that vanish, which an entry marks (`exchange_vanishes`,
  `nonlinear_vanishes`) rather than stores.
- The history columns are the full difference matrices, never their occupied-virtual
  blocks; only the packed columns are ov blocks.
- The MO basis exploits the small number of occupied orbitals; the OAO basis is meant for
  sparse density matrices, so it keeps to products with the density matrix and avoids
  dense orbital shortcuts (eigendecompositions of the density matrix, ov blocks between its
  eigenvectors). Combine an OAO matrix with its transpose through `add_transpose`, not an
  element-wise `transpose`.
- **Staleness is an explicit flag, never inferred from values:** `evaluation_stale` (and
  the orbital objects' `response_stale`) start `.true.` and are cleared only after a
  successful evaluation. Don't use proxies such as a vanishing energy or unallocated arrays,
  and don't add default initializers to serve as markers.

## Known gotchas

- `gfortran -fsyntax-only` doesn't re-verify existing `.mod` files; confirm interface
  changes with `cmake --build`.
- Intel stores `.true.` as -1 unless built with `-fpscomp logicals`, which `CMakeLists.txt`
  sets; C tests check the bytes of returned bools (`is_c_bool`).
- gfortran 16 rejects defining anything through the associate name of an `intent(in)`
  pointer dummy (`select type (context)` then `context%n = ...`); point a local pointer at
  the selected object and define through it.
- gfortran stores `c_funloc(proc)` passed to a dummy without `value` as a constant in
  `.rodata`, so the shared libraries need text relocations (`DT_TEXTREL`), which hardened
  systems refuse to load; scalar `intent(in)` `type(c_ptr)` and `type(c_funptr)` dummies
  are always `value`, also in tests.
- Flang needs an explicit initializer (`= stability_settings_type()`) on derived-type
  components for the default structure constructor, and counts on edit descriptors (`1X`).
- `pip install` configures CMake in a temporary directory; a kept `-C build-dir=build` is
  rebuildable only with a system CMake 3.24+ and Ninja/Make. After `pip install .`, run
  from outside the checkout, or Python imports the checkout's library-less package.
- A local sdist packs untracked, unignored files; build it from a clean checkout.
- An extension's Python tests are skipped silently when its test module raises
  `AttributeError` on import (`test_n_ao`, `init_<name>_settings`); compare the test count
  after renaming such symbols.
- Windows has no run path: the SKBUILD install puts the Fortran runtime and BLAS DLLs into
  the package (component `python_dlls`), except in release wheels, where delvewheel
  (`--analyze-existing`) vendors them. A newly bundled library needs its
  `.github/wheels/LICENSE_<library>.txt` and its name in the workflow's `licenses`. The
  `PREFIX`, `IMPORT_PREFIX` and `WINDOWS_EXPORT_ALL_SYMBOLS` properties and the Ninja
  generator are needed for Microsoft-compatible toolchains.
