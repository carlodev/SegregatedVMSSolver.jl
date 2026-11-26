module AddNewTagsTests

using Test
using SegregatedVMSSolver
using Gridap
using GridapDistributed
using PartitionedArrays

using SegregatedVMSSolver.CreateProblem


function test_label(a::DebugArray)
    return !isempty(findall(x -> x == "centre", a.items[1].tag_to_name))

end

function test_label(a::MPIArray)
    return !isempty(findall(x -> x == "centre", a.item.tag_to_name))
end

function test_addtag(rank_partition, distribute, D)


    parts = distribute(LinearIndices((prod(rank_partition),)))
    domain = (D == 2) ? (0, 1, 0, 1) : (0, 1, 0, 1, 0, 1)
    mesh_partition = (D == 2) ? (11, 11) : (11, 11, 11)
    model = CartesianDiscreteModel(parts, rank_partition, domain, mesh_partition)
    tag_coordinate = (D == 2) ? VectorValue(0.5, 0.5) : VectorValue(0.5, 0.5, 0.5)

    SegregatedVMSSolver.CreateProblem.add_centre_tag!(model, tag_coordinate)
    labels = get_face_labeling(model)

    @testset "New Tag" begin
        @test test_label(labels.labels)
    end


end

# The centre tag must land on the vertex at tag_coordinate, and on no other.
# The coordinates all differ and are not all positive, so comparing the wrong
# component, or its absolute value, is caught.
function test_addtag_position(rank_partition, distribute, D)
    parts = distribute(LinearIndices((prod(rank_partition),)))
    domain = (D == 2) ? (-1, 1, -1, 1) : (-1, 1, -1, 1, -1, 1)
    mesh_partition = (D == 2) ? (10, 10) : (10, 10, 10)
    model = CartesianDiscreteModel(parts, rank_partition, domain, mesh_partition)
    tag_coordinate = (D == 2) ? VectorValue(-0.2, 0.6) : VectorValue(-0.2, 0.6, 0.4)

    SegregatedVMSSolver.CreateProblem.add_centre_tag!(model, tag_coordinate)

    tagged = map(local_views(model)) do m
        mask = Gridap.Geometry.get_face_mask(get_face_labeling(m), "centre", 0)
        coords = Gridap.Geometry.get_vertex_coordinates(Gridap.Geometry.get_grid_topology(m))[mask]
        (length(coords), Int(all(c -> norm(c - tag_coordinate) < 1e-8, coords)))
    end
    n_tagged = PartitionedArrays.getany(reduction(+, map(first, tagged); destination=:all))
    all_at_coordinate = PartitionedArrays.getany(reduction(min, map(last, tagged); destination=:all))

    @testset "New Tag position, D = $D" begin
        @test n_tagged >= 1  # the vertex can be in several parts, as a ghost
        @test all_at_coordinate == 1
    end
end

function main(distribute)
    for D in [2]
        rank_partition = (D == 2) ? (2, 2) : (2, 2, 1)
        test_addtag(rank_partition, distribute, D)
    end
    for D in [2, 3]
        rank_partition = (D == 2) ? (2, 2) : (2, 2, 1)
        test_addtag_position(rank_partition, distribute, D)
    end

end



end #end module

