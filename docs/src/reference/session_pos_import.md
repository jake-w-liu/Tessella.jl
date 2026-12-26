# Import POS list views

Use `API.merge("results.pos")` to add views to the session while keeping
the current model, mesh and associated filename. `API.open("results.pos")`
selects an empty model named `results` with the POS path as its filename.
It reuses an empty current model or adds a model after a nonempty one.
Views bound to earlier models remain available.

Both calls use `Tessella.Post.read_pos` to read parsed POS files. Each
`View` block creates a named list view, including empty blocks. A file
containing only comments creates no views. To identify just the newly
imported views in an initialized session, compare the tags before and after
the call.

```julia
using Tessella: API
before = API.view.get_tags()
API.merge("results.pos")
for tag in setdiff(API.view.get_tags(), before)
    types, data = API.view.get_list_data(tag)
    steps = API.view.get_number(tag, "NbTimeStep")
    @show tag types steps
end
```

## Records and interpolation

The reader accepts scalar, vector and tensor data on points, lines,
triangles, quadrangles, tetrahedra, hexahedra, prisms and pyramids.
`API.view.get_list_data` groups records by type and preserves their order
within each type. Each element stores all x coordinates, then y, then z,
followed by the node values for each time step.

Supported higher-order records retain their suffix. For example, `SL2`
stores a quadratic scalar line with three geometry nodes. A suffix or an
`INTERPOLATION_SCHEME` record can bind interpolation matrices to an element
family. The first binding for each family takes precedence. Coordinates
and values must match the bound scheme. To create a view through
`API.view.add_list_data`, use a base type such as `SL` and set any
matrices with `API.view.set_interpolation_matrices`.

`T2` and `T3` annotations become list strings with one entry per record.
Each entry has x, y, z and style values, with z set to zero for `T2`.
A NUL separates the strings for successive steps. Numeric expressions in
the file can read session options such as `General.GraphicsWidth`.

## Times and errors

`TIME` supplies physical time values. Otherwise the steps use 0, 1, 2 and
so on. `NbTimeStep` counts data steps, so an empty view reports zero even
when it declares times. [Display time](view_data.md#Time-steps) and integer step
selection in PostView fields are independent.

A parse, validation or tag allocation failure leaves the model and views
unchanged. The reader can report and skip an unknown record type when the
record otherwise has the expected coordinates and values syntax.

For [list view export](list_view_exports.md), use `.msh` for supported
interpolation schemes. `API.view.write` rejects `.pos` output when a view
has interpolation matrices.
