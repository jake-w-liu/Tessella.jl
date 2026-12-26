# Mesh sizes from a view

A `PostView` field reads mesh sizes from a view. This example takes the sizes from
values on the nodes of one model and meshes another with them:

```julia
using Tessella
const A = Tessella.API
A.initialize()
try
    A.model.add("source")
    A.model.occ.add_rectangle(0, 0, 0, 1, 1)
    A.model.occ.synchronize()
    A.mesh.generate(2)
    nodes, xyz, _ = A.mesh.get_nodes()
    sizes = [[0.05 + 0.2 * xyz[3i - 2]] for i in eachindex(nodes)]   # grows with x
    view = A.view.add("sizes")
    A.view.add_model_data(view, 0, "source", "NodeData", nodes, sizes)

    A.model.add("target")
    A.model.occ.add_rectangle(0, 0, 0, 1, 1)
    A.model.occ.synchronize()
    field = A.mesh.field.add("PostView")
    A.mesh.field.set_number(field, "ViewTag", view)
    A.mesh.field.set_as_background_mesh(field)
    A.option("Mesh.MeshSizeExtendFromBoundary", 0)
    A.mesh.generate(2)
finally
    A.finalize()
end
```

The view can hold a list or model data on nodes, elements or element nodes. The field
reads step 0, whatever step is shown. If this step is empty, it sets no
size. A scalar is a size, a vector gives its length as the size, and nine
components are a metric tensor for [anisotropic meshes](metric_model_surfaces.md).
Between the nodes of high-order elements the field follows their shape functions.

The field reads the view when the mesh is generated, so later changes of the view
count. An element with values on only some of its nodes is left out.
