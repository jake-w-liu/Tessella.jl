# Testing

```sh
julia --project=. -e 'using Pkg; Pkg.test()'                         # everything
julia --project=. --check-bounds=yes test/runtests.jl                # the same
julia --project=. --check-bounds=yes test/runtests.jl api_occ cli_   # paths containing either text
```

`runtests.jl` finds every `*_test.jl` below `test/`, except in `integration/`,
and runs them on a pool of worker processes. There is no list to maintain.
Each file runs in its own module with `Test`, `LinearAlgebra` and `Tessella`
loaded, and a file that runs no assertion fails. The report ends with the
slowest files and the totals.

| Setting | Effect |
|---|---|
| `TESSELLA_TEST_WORKERS` | number of workers; by default limited by cores and memory |
| `TESSELLA_TEST_TIMINGS` | file that receives the counts and seconds of every test file |
| `TESSELLA_TEST_FILES` | file that lists the test files to run, one per line |

Leave the precompile workload on when you run many files. The workers take
most of their code from the package image. Without it (`precompile_workload =
false`), each worker spends minutes compiling. Turn it off only while you edit
`src/` and rerun one file.

## Writing a test

- Test public behaviour, a numerical invariant or one specific bug. Say in a
  comment what Gmsh does if the expected value comes from it.
- Check counts, volumes, coordinates, owners and messages. Do not pin a digest
  of a mesh: it fails on every harmless change and says nothing about the cause.
- Add a case to an existing table before you add a file.
- Aggregate over nodes and cells with `all(...)`. One assertion per node hides
  the ones that matter.
- Values that passed through `sin`, `exp` or `pow` are Gmsh's to the last bit
  only on 64-bit Windows. Use a tolerance elsewhere.

## Tests outside the pool

`integration/` needs optional packages or a Gmsh installation:

```sh
julia -e 'using Pkg; Pkg.activate(temp=true); Pkg.develop(path=pwd()); Pkg.add("HDF5"); include("test/integration/hdf5_test.jl")'
julia --project=. --check-bounds=yes test/integration/gmsh_io_test.jl     # Gmsh 4.15.2 on PATH, with its Python module
```

Replace `HDF5` with `Gridap` for the finite element checks. CI also runs the
elastic kernel, the platform math and the public contract with `-O2`, because
their allocation and rounding checks depend on optimized code:

```sh
julia --project=. --check-bounds=yes -O2 -e 'foreach(include, ARGS)' \
    test/meshing/highorder_elastic_kernel_test.jl test/core/gmsh_libm_test.jl \
    test/core/gmsh_windows_power_test.jl test/core/public_contract_test.jl
```

`TESSELLA_LIVE_GMSH=true` makes `core/elements_test.jl` compare the element tables
with an installed Gmsh. `interfaces/api_onelab_client_test.jl` compares with a live ONELAB server when
`TESSELLA_LIVE_ONELAB=true`. `TESSELLA_GMSH` and `TESSELLA_ONELAB_PY` name the
executable and the SDK's `onelab.py`.

CI runs the suite on Linux, Windows and macOS with Julia 1.12 and 1.13, once
more with coverage counters, and fails if fewer than 85% of the source lines run.
