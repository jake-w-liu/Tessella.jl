module ApiMeshRenumberIdentityTest

using Test, Tessella

const API = Tessella.API

# renumber_nodes()/renumber_elements() right after generate: the mesh is
# already numbered in entity order, so Gmsh 4.15.2 changes nothing and the
# tag counters keep their values (98/499 here, 99 with a physical group,
# whose partial-save parking generate already applied). Tessella takes the
# no-copy path for this case; the observable state must be the same.
function square(physical)
    API.initialize()
    API.option("General.Terminal", 0)
    g = API.model.geo
    p = [g.add_point(x, y, 0, 0) for (x, y) in ((0, 0), (1, 0), (1, 1), (0, 1))]
    l = [g.add_line(p[i], p[mod1(i + 1, 4)]) for i in 1:4]
    s = g.add_plane_surface([g.add_curve_loop(l)])
    g.synchronize()
    physical && API.model.add_physical_group(2, [s]; tag=7)
    API.option("Mesh.MeshSizeMax", 0.5)
    API.mesh.generate(2)
end

snapshot() = (API.mesh.get_nodes()[1:2], API.mesh.get_elements()[2:3],
              API.mesh.get_max_node_tag(), API.mesh.get_max_element_tag())

@testset "renumber after generate is the identity, as in Gmsh" begin
    for physical in (false, true)
        try
            square(physical)
            before = snapshot()
            API.mesh.renumber_nodes()
            @test snapshot() == before
            API.mesh.renumber_elements()
            @test snapshot() == before
            # Gmsh 4.15.2's counters for this square.
            if Sys.ARCH === :x86_64
                @test length(before[1][1]) == 98
                @test before[3] == (physical ? 99 : 98)
                @test before[4] == 499
            end
            # A real permutation still goes through the full commit.
            tags = before[1][1]
            first_xyz = API.mesh.get_node(tags[1])[1]
            API.mesh.renumber_nodes(tags, reverse(tags))
            @test API.mesh.get_node(tags[end])[1] == first_xyz
            @test sort(API.mesh.get_nodes()[1]) == sort(tags)
        finally
            API.finalize()
        end
    end
end

# A new numbering takes the data of model views along. Gmsh does the same, but
# leaves the data where they are, on other nodes, once the new mesh has a tag
# beyond the rows of the view: 40 of 44 rows after refine of this square.
@testset "data of model views stay with their nodes and elements" begin
    gmsh = Tessella.gmsh
    gmsh.initialize()
    try
        gmsh.option.setNumber("General.Terminal", 0)
        for (name, operation, elements_stay) in (
                ("optimize", m -> m.optimize(), true),
                ("Relocate3D", m -> m.optimize("Relocate3D"), true),
                ("Laplace2D", m -> m.optimize("Laplace2D"), true),
                ("renumber", m -> (m.renumberNodes(); m.renumberElements()), true),
                ("refine", m -> m.refine(), false),
                ("order", m -> m.setOrder(2), false),
                ("curves", m -> m.generate(1), false))
            gmsh.clear(); gmsh.model.add("r")
            gmsh.model.occ.addRectangle(0, 0, 0, 1, 1); gmsh.model.occ.synchronize()
            mesh = gmsh.model.mesh
            mesh.setSize(gmsh.model.getEntities(0), 0.2); mesh.generate(2)
            tags = mesh.getNodes()[1]
            mesh.renumberNodes(tags, tags .* 3)
            position(node) = mesh.getNode(node)[1]
            centre(cell) = sum(position, mesh.getElement(cell)[2][1:3]) ./ 3
            nodes = mesh.getNodes()[1]; cells = mesh.getElements(2)[2][1]
            nodal = gmsh.view.add("nodal"); elemental = gmsh.view.add("elemental")
            gmsh.view.addModelData(nodal, 0, "r", "NodeData", nodes, position.(nodes))
            gmsh.view.addModelData(elemental, 0, "r", "ElementData", cells, centre.(cells))
            operation(mesh)
            # Laplace2D moves some nodes, by much less than the distance of two.
            near(x, y) = maximum(abs, x - y) < (name == "Laplace2D" ? 0.05 : 1e-9)
            _, rows, values = gmsh.view.getModelData(nodal, 0)
            @test length(rows) == (name == "curves" ? 4 : length(nodes))
            @test all(((node, value),) -> near(position(node), value), zip(rows, values))
            _, rows, values = gmsh.view.getModelData(elemental, 0)
            @test length(rows) == (elements_stay ? length(cells) : 0)
            @test all(((cell, value),) -> near(centre(cell), value), zip(rows, values))
        end
    finally
        gmsh.finalize()
    end
end

end
