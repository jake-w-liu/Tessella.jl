# Read and change view data

A view holds either a list of elements with their own coordinates
(`API.view.add_list_data`) or values on the nodes and elements of a model
(`API.view.add_model_data`). The calls below take both.

## Values at a point

```julia
using Tessella: API
API.initialize()
try
    view = API.view.add("temperature")
    # one triangle: x, y and z of its nodes, then the node values of two time steps
    API.view.add_list_data(view, "ST", 1, [0,1,0, 0,0,1, 0,0,0, 1,2,3, 10,20,30])
    values, distance = API.view.probe(view, 0.25, 0.25, 0)            # [1.75, 17.5], 0.0
    values, distance = API.view.probe(view, 0.25, 0.25, 0; step=1)    # [17.5], 0.0
    values, distance = API.view.probe(view, 2, 0, 0)                  # Float64[], 1.0
    values, distance = API.view.probe(view, 2, 0, 0; distanceMax=1.0) # [2.0, 20.0], 1.0
finally
    API.finalize()
end
```

The result has the values of all time steps, one after the other. If no element
contains the point, the values are empty and `distance` leads to the nearest node.

| Keyword | Meaning |
| --- | --- |
| `step` | One time step, counted from 0. The default -1 takes all |
| `numComp` | Only scalar (1), vector (3) or tensor (9) data. By default the first of them that has an element at the point |
| `gradient` | The derivatives of each component in x, y and z instead of the values. On a line or a surface, the derivatives along it |
| `distanceMax` | Outside the elements, take the values of the nearest node up to this distance. A negative number has no limit, the default 0 switches this off |
| `dim` | Only elements of this dimension |
| `xElemCoord`, `yElemCoord`, `zElemCoord` | Only the element with these node coordinates |

With `numComp`, the distance is -1 if there are no values.

For model data with several steps, the element is searched in the mesh of the
first step. Where a later step has values, but none for a node or element, that one keeps
its value of the step before. A step without any values gives 0.

`API.view.probe(model_name, view, x, y, z)` returns the components of step 0 of
that model alone and throws an error if no element contains the point. The Probe
plugin finds the same values as the first form.

## Time steps

`API.view.get_number(view, "NbTimeStep")` is the number of steps with data. It
cannot be set. For lists it is the number of the element type with the fewest steps.
Model data can leave steps out: they count, with time 0 and no values.

`API.view.set_number(view, "TimeStep", k)` selects the step that is shown. A
negative number selects the last step, a number past the end the first one.
Setting `"Time"` selects the step with the nearest time. Lists have the times of
their [POS file](session_pos_import.md) or 0, 1, 2 and so on.

The shown step matters to plugins and pictures only. `probe` takes its own `step`,
and a [size field](model_view_fields.md) reads step 0.

## Replace the data

`add_list_data` on a view with model data replaces them, and `add_model_data`
on a view with a list replaces the list. The view keeps its tag, name, options
and shown step. The number of steps follows the new data. If the new data are
refused, the view stays as it was.

`API.view.get_list_data` refuses a view with model data, and
`API.view.get_model_data` a view with a list.
