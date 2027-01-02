# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Added

- bit 2 of `intResetAlg`: a component whose change is only known to lie in
  an interval [ lo , hi ] at every point [see `FunctionMod::shift_lower()`]
  moves the certified lower bound by lo rather than dropping it, so that a
  value within the accuracy of the bound so kept stops the next call; on by
  default [see Changed]

- `intPolyakHalve` [100]: if positive, `Polyak` halves its beta, which
  starts from `dblPolyakBeta`, after that many consecutive iterations in
  which the best value does not decrease by a relative 1e-6, as in the rule
  of Held, Wolfe and Crowder; it is meant for a level below the optimal
  value (in a branch-and-bound, the incumbent), with which a constant beta
  makes the iterates wander around the optimal set; 0 keeps beta constant

- `dblPolyakBetaMin` [0]: a floor below which `Polyak` never halves its
  beta; a positive value is the floor itself, a negative value - c is c
  times the beta 2 eps / ( FiBest - level + eps ) with which the band of
  the best value around the optimal value is within the accuracy eps
  required, never above `dblPolyakBeta`; the halvings alone make the steps
  summable, and can therefore stop the iterates away from the optimal set;
  0 gives no floor

- `Stepsize::get_max_beta_undeflected()`: the bound that the safe rule puts
  on beta when there is no `Deflection`, 1 by default and 2 for `Polyak`,
  which converges for any beta in ( 0 , 2 ) along the subgradient

- `Stepsize::read_target()`: the level of `Polyak`, `FumeroTV` and `ColorTV`
  is never below the best lower bound or the cutoff on the value of a point
  (`dblLwCutOff` for a convex function, `dblUpCutOff` for a concave one),
  whichever is larger, so that `Polyak` and `FumeroTV` also work without a
  lower bound when the caller gives the cutoff (in a branch-and-bound, the
  value of the incumbent); the cutoff is never a certified bound

### Changed

- the test gives the `BoxSolver` to the `LagBFunction`, which uses only the
  inner `Solver` it registers itself
- called by an event handler inside `compute()`, `has_var_solution()`,
  `is_var_feasible()`, `get_var_solution()` and the new `get_var_value()`
  refer to the current iterate, the last point evaluated in full, rather
  than to the best point, as the rule of `ThinComputeInterface` on the
  events says (false and the infinite value after an inner iteration of
  the incremental variant); outside the event handlers nothing changes
  (the unit test checks it on P1)

- the default of `dblPolyakBeta` is 1.99 (it was 1e-2), halved by
  `intPolyakHalve`; a constant beta is given by `intPolyakHalve` 0 and the
  beta wanted

- without a `Deflection`, the safe rule bounds beta by
  `Stepsize::get_max_beta_undeflected()` rather than by 1, so that `Polyak`
  can start from beta = 1.99 with the default `intScheme`; the other rules are
  bounded by 1 as before

- the method stalls (`kLowPrecision`) when the stepsize stays below 1e-8
  times `dbltStar` for 100 consecutive iterations in which the best value
  does not decrease by a relative 1e-6: an improvement restarts the count,
  so that a method whose first steps are tiny because the start is far
  from the optimum in scale is no longer stopped while it improves

- the default of `intResetAlg` is 4 (since SMS++ 0.9.0), i.e., bit 2 on, so
  that the certified lower bound is kept through a change known in an
  interval unless asked otherwise; 0 gives back the previous behaviour

- the makefiles give the shared library of the module by default, a DLL on
  Windows, as CMake does, and its objects with `SMSppSTATIC` [see
  `lib/makefile-shared` of SMS++]

- the library is kept in whoever links it by a source that calls its
  `SMSpp_force_load_` function, the tests and the tools take the static
  libraries whole by the `WHOLE_ARCHIVE` feature of CMake and copy the DLLs
  next to them only where there are any, and the installed run-time path is
  the one of `smspp_install_rpath()`, with no test on the system or on the
  compiler [see `SMSppModule.cmake` of SMS++]; CMake 3.24 or later is needed

### Fixed

- `SubGradSolver_unit_test` deletes the `Objective` of the inner `Block`
  of its Lagrangian Dual, which an `AbstractBlock` does not delete

- `Stepsize::new_Stepsize()` and `Deflection::new_Deflection()` read their
  factory by `SMSpp_find_or_load()` of SMS++, which loads the plugin that
  registers a class that the program does not link, as the factories of the
  core do, and `PrimalDual`, registered by hand in both, is recorded by
  `SMSpp_record_class()`, so that the table of the plugin names it

- `Stepsize::new_Stepsize()` and `Deflection::new_Deflection()` read their
  factories under the shared lock of the factories of SMS++
  (`SMSpp_factory_mutex()`), as `new_Block()` and `new_Solver()` do, and
  construct the object out of it, while before they read it with no lock,
  racing with a plugin that registers a class in it, which a thread may be
  loading meanwhile under the exclusive lock

- `compute()` and `get_var_solution()` look whether there are outstanding
  `Modification` under the active lock of the queue, while the threads that
  push into it raced with the read

- the active lock on the queue of the `Modification` that
  `process_outstanding_Modification()` takes is given back also when the
  flattening of the queue under it throws (say, the `std::bad_alloc` of a
  `push_back()`), by a scoped lock, while it was left held and every later
  `add_Modification()` spun forever

- the Doxygen of `Volume` says that the stepsize of its deflection is the
  latest one, nu_i in the deflection-restricted scheme

- `ColorTV` keeps the target level below the value of the function when
  this jumps from about 0 to -10 or less, as on the first step out of the
  zero multipliers of a Lagrangian dual whose value is 0 there: the level
  stayed at -10, above the stability center, the stepsize was negative and
  the method stopped at once with `kLowPrecision`

## [0.5.0] - 2026-11-16

### Fixed

- the installed module `smspp.subgradsolver` could not be imported, since
  its package gave the interface of the module the target of the library by
  its name in the build tree, which an installed package does not have

- a `C05FunctionMod` with `NothingChanged` or `GlobalPoolRemoved` and an
  unpredictable change of the value (NaN), which a `LagBFunction` issues
  when the feasible region of its inner Block changes, did not reset what is
  known of the function, so that the next call could stop at once on the
  value of the best point and on the certified lower bound of the old one

## [0.4.0] - 2026-11-03

### Added

- the weight of the Objective of a `Block` [see
  `Block::set_objective_weight()`]: the value, bounds, Lipschitz constant and
  linearizations of each component are multiplied by the weight of the
  Objective of its sub-Block

- the makefiles build the C++20 module `smspp.subgradsolver` when
  `SMSppMOD` is not empty (e.g., `make SMSppMOD=1`), with clang++ 16 or
  later [see `lib/makefile-mod` of SMS++]

- the module layout of SMS++ (`include/`, `src/`, `test/`, the CMake and
  makefile builds, the CI), with a unit test solving three small problems
  with every rule and scheme
- the convex combination of linearizations kept in the global pools for the
  primal recovery, either that of the direction or the ergodic average
  (`intPrimalRec`), given by `get_dual_solution()` as the important
  linearization of each component
- a valid lower bound from the direction on the box of the variables
- the handling of the Modification of the functions, of the variables and
  of their bounds
- the addition of variables to the components (strongly quasi-additive,
  with 0 in their box) is followed rather than starting again: the values,
  the points, the subgradient and the direction are kept and extended to
  the new variables, whose entries come from the linearizations in the
  global pools, the direction starting again only if it is not there, and
  the Stepsize is formatted; the other changes of the structure still read
  it again and forget what is known about the functions
- `dblNZEps`: when the norm of the direction projected on the tangent cone
  of the box is at most `dblNZEps`, the value at the stability center minus
  the linearization error is a lower bound, and that norm is also the one of
  the stopping condition, whatever `intProjection` is

- the C++20 module `smspp.subgradsolver` (`src/SubGradSolver.cppm`), which
  exports every name that the headers declare at namespace scope and
  re-exports `smspp`, so that a source file can write `import
  smspp.subgradsolver;` in place of the `#include` of the headers; it is
  built with the CMake option `SMSpp_BUILD_MODULE`, as the target
  `SMS++::SubGradSolver_module`

### Changed

- the README points to the installation guide of the wiki
  (Installing-SMS++) for the channels that distribute SMS++

- the pipeline builds the module also with its makefiles, after CMake, and
  runs on a change of the makefiles too [see `ci/makefile` of the umbrella]

- `SMSpp_BUILD_MODULE` no longer stops the configuration when the C++20
  module cannot be built, i.e., with a CMake older than 3.28, a generator
  other than Ninja or Visual Studio, a compiler other than Clang 16 (with
  `clang-scan-deps`) or MSVC 19.34, or a module it imports that is not
  there: the option is turned off with a warning that says why, and the
  build goes on with the headers [see `cmake/CheckModule.cmake` of SMS++]

- the algorithm re-ported from the `SubGrad` of NDO onto the interface of
  `C05Function`: the subgradient is the sum of those of all the components,
  the 0-th one included, and the linearization errors are those at the
  stability center
- the parameters have descriptive names (`intProjection`, `intScheme`,
  `dbltStar`, `strStepsize`, `strDeflection`, ...), which replace the old
  ones, and those of the rules are parameters of `SubGradSolver`
- `Stepsize` and `Deflection` have their own factories, in which
  `PrimalDual` is registered as both

### Fixed

- on Windows, the executables that copy their DLLs next to themselves
  are linked one at a time (a job pool of Ninja), since two copies of the
  same DLL into one directory collided (e.g., with the clang++ of MSYS2)

- with the compilers of MinGW (MSYS2) the target asks whoever links it
  for the symbol that forces the module in, as with MSVC and on macOS:
  the linker imports a DLL only for the symbols asked for, so that a
  program that used none had the module left out and its classes
  missing from the factory

- the makefiles of the tests and of the tools build also with g++: they
  take the option that stops at the first error and the one of the
  debugging information, which clang++ and g++ spell differently
  (`-ferror-limit=1` and `-glldb` against `-fmax-errors=1` and `-ggdb`),
  from `SMSppSWERR` and `SMSppSWDBG` of `lib/makefile-OS` of SMS++

- `intFumeroEta1` and `intFumeroEta2` of `FumeroTV` were swapped with
  respect to the paper: `intFumeroEta2` is the count of failures of the
  first phase, `intFumeroEta1` that of the second

- the subgradient was never computed, the projections were never written
  back, the bounds of the variables had the wrong sign and a concave
  function was not maximized

## [0.3.0] - 2021-02-05

### Changed

- Maintenance release.

## [0.2.0] - 2020-03-06

### Added

- Changelog.

## [0.1.0] - 2019-11-05

### Added

- First test release.

[Unreleased]: https://gitlab.com/smspp/subgradsolver/-/compare/0.5.0...develop
[0.5.0]: https://gitlab.com/smspp/subgradsolver/-/compare/0.4.0...0.5.0
[0.4.0]: https://gitlab.com/smspp/subgradsolver/-/compare/0.3.0...0.4.0
[0.3.0]: https://gitlab.com/smspp/subgradsolver/-/compare/0.2.0...0.3.0
[0.2.0]: https://gitlab.com/smspp/subgradsolver/-/compare/0.1.0...0.2.0
[0.1.0]: https://gitlab.com/smspp/subgradsolver/-/tags/0.1.0
