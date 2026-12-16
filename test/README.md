# Testing

CI tests Julia 1.12 and 1.13 on Linux, Windows, and macOS. The default suite checks small real fixtures
with analytic values, topology, ownership, and error-path checks. It needs no
external mesher or solver.

Keep tests small and deterministic. Each test should cover public behavior,
a numerical invariant, or a specific bug. Reuse fixtures and remove duplicate
cases. Keep benchmarks separate from package tests.

Run ordinary package tests from the repository root:

```powershell
julia +1.12 --project=. --startup-file=no --check-bounds=yes -e 'using Pkg; Pkg.test()'
julia +1.13 --project=. --startup-file=no --check-bounds=yes -e 'using Pkg; Pkg.test()'
```

The runner selects minimal compilation before loading Tessella. The most
expensive Delaunay, CAD and volume checks share one child process with
normal compilation and bounds checks. Child failures propagate to the
suite. Coverage runs keep every test in the instrumented process.
The following command runs the same checks directly.

```powershell
julia --project=. --startup-file=no --check-bounds=yes --compile=min -O0 test/runtests.jl
```

For the full suite with normal optimized compilation, explicitly opt in:

```powershell
julia --project=. --startup-file=no -O2 -e 'ENV["TESSELLA_TEST_COMPILER"]="optimized"; using Pkg; Pkg.test(; julia_args=["--startup-file=no", "--check-bounds=yes", "-O2"])'
```

CI collects coverage in a separate Julia 1.13 Linux job with normal compilation.
The compiled suite exercises predicates, topology, coordinate queries, quality,
transforms, 1-D/2-D/3-D meshing, refinement, periodicity, structured meshes, NURBS,
healing, elastic FEM, fields and MSH/STL I/O. It also checks warmed kernel allocations.
The report includes executed function-body counters, LCOV data, and total and
covered source-line counts for this suite. Session API tests run separately.
On Julia 1.12 and 1.13, minimal compilation does not reliably emit function
coverage counters.

A separate coverage job runs the session API suite on Julia 1.14 beta, which
supports interpreted function-body counters. Stable Julia versions remain in
the correctness matrix. Its LCOV artifact and the compiled kernel report have
separate line denominators because Julia instruments the two compiler modes
differently.

```sh
julia +1.14.0-beta2 --project=. --startup-file=no --compiled-modules=no --check-bounds=yes --compile=min -O0 --code-coverage=user test/coverage/api.jl
python3 test/coverage/verify.py api
```

Run the same coverage suite locally:

```sh
julia --project=. --startup-file=no --compiled-modules=no --check-bounds=yes --code-coverage=user -O2 test/coverage/runtests.jl
python3 test/coverage/verify.py
```

Kernel allocation checks require normal compilation. Run them separately with:

```sh
julia --project=. --startup-file=no --check-bounds=yes -O2 test/core/allocation_audit_test.jl
```

CI runs elastic FEM and platform math regressions with normal optimization on
every tested platform and Julia version. The default suite retains the public Poisson-control
and boundary-preservation checks. Run the numerical kernel cases separately with:

```sh
julia --project=. --startup-file=no --check-bounds=yes -O2 test/meshing/highorder_elastic_kernel_test.jl
```

Public docstrings and method ambiguities are checked once with normal compilation:

```sh
julia --project=. --startup-file=no --check-bounds=yes -O2 test/core/public_contract_test.jl
```

CI also tests the optional Gridap and HDF5 extensions separately on
Julia 1.12 and 1.13. Run either extension from the repository root in a
temporary environment. Replace `HDF5` with `Gridap` for the FEM checks.

```sh
julia --startup-file=no -e 'using Pkg; Pkg.activate(temp=true); Pkg.develop(path=pwd()); Pkg.add("HDF5"); include("test/integration/hdf5_test.jl")'
```

The HDF5 tests cover MED and CGNS node ordering, cell and node groups,
session and CLI conversion, malformed records and failed writes. The
Gridap tests cover boundary membership, physical material ordering,
curved geometry and periodic constraints.

The extended suite runs larger geometry and meshing regressions in Julia.

```powershell
julia --project=. --startup-file=no --check-bounds=yes test/extended/runtests.jl
```

The standalone suite isolates files that define their own helpers and resets
the API session after each file. Use four threads to exercise the parallel
generation checks. Optional arguments select test paths by prefix.

```sh
julia --project=. --startup-file=no --threads=4 --check-bounds=yes test/extended/standalone.jl
julia --project=. --startup-file=no --threads=4 --check-bounds=yes test/extended/standalone.jl interfaces/api_occ_ geometry/brep_
```

For the optional independent file and element comparisons, install Gmsh
4.15.2 on `PATH` and its matching Python bindings. Set `TESSELLA_LIVE_GMSH`
to `true` for the extended suite or run only the comparison files below.
The default and extended suites otherwise require neither tool.

```sh
julia --project=. --startup-file=no --check-bounds=yes -e 'ENV["TESSELLA_LIVE_GMSH"]="true"; foreach(include, ARGS)' test/core/elements_test.jl test/integration/gmsh_io_test.jl
```

The ONELAB client checks use a local socket fixture. To compare them with a
live server, set `TESSELLA_LIVE_ONELAB=true` and run
`test/interfaces/api_onelab_client_test.jl`. Use `TESSELLA_GMSH` and
`TESSELLA_ONELAB_PY` for the executable and the SDK's `onelab.py` when
they are outside the default search paths.

The extended suite can take hours. Run the individual relevant file when
checking a changed feature; documentation-only changes need a documentation
build.

See the [contribution guide](../docs/src/contributing.md) for documentation builds
and change-verification guidance.
