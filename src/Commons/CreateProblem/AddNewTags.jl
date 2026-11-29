"""
    create_new_tag!(model::GridapDistributed.DistributedDiscreteModel, tagname::String, is_tag::Function)

It creates the `centre` tag at the tag_coordinate (Point); if mesh extremely fine the tolrances have to be smaller (unlikely)
"""
function create_new_tag!(model::GridapDistributed.DistributedDiscreteModel, tagname::String, is_tag::Function)

    map(model.models) do model
       create_new_tag!(model,tagname::String,is_tag)
       end
println("New tag $tagname added to the model")
end

function create_new_tag!(model,tagname::String, is_tag::Function)
       labels = get_face_labeling(model)
       new_entity = num_entities(labels) + 1
        if tagname == "centre"
            Dmax =1
        else
            Dmax = length(labels.d_to_dface_to_entity)
        end
        
    for D = 1:1:Dmax
       model_nodes = DiscreteModel(Polytope{D-1}, model)
       cell_nodes_coords = get_cell_coordinates(model_nodes)
       cell_node_centre = collect1d(lazy_map(is_tag, cell_nodes_coords))
       cell_node = findall(cell_node_centre)
       

       for centre_point in cell_node
           labels.d_to_dface_to_entity[D][centre_point] = new_entity
       end

    end

       add_tag!(labels, tagname, [new_entity])
 
end


"""
    add_new_tag!(model, tag_coordinate::Point, tagname::String)

It add a new tag named `tagname` at the specified `tag_coordinates`    
"""
function add_new_tag!(model, tag_coordinate::Point, tagname::String; a_tol=1e-8)
    
    #   function is_tag(x::Vector{VectorValue{2,Float64}})
    #     isapprox(norm(getindex.(x,1)), tag_coordinate[1], atol=a_tol) && isapprox(norm( getindex.(x,2) ), tag_coordinate[2], atol=a_tol)
    # end
    function is_tag(x::Vector{VectorValue{2,Float64}})
        x = x[1]
        isapprox(getindex(x,1), tag_coordinate[1], atol=a_tol) && isapprox(getindex(x,2), tag_coordinate[2], atol=a_tol)
    end

    function is_tag(x::Vector{VectorValue{3,Float64}})
        x = x[1]
        isapprox(getindex(x,1), tag_coordinate[1], atol=a_tol) && isapprox(getindex(x,2), tag_coordinate[2], atol=a_tol) && isapprox(getindex(x,3), tag_coordinate[3], atol=a_tol)
    end

    create_new_tag!(model,tagname,is_tag)

end


function add_new_tag!(model, range_coordinate::Tuple, tagname::String)
   function is_tag(x::Vector{VectorValue{2,Float64}})
        @assert length(range_coordinate) == 2 "Range new tags not the same dimension of the problem"
        range_x = getindex(range_coordinate,1)
        range_y = getindex(range_coordinate,2)
        x = getindex(x,1)

        return getindex.(x,1) .> range_x[1] && getindex.(x,1) .< range_x[2] && 
               getindex.(x,2) .> range_y[1] && getindex.(x,2) .< range_y[2]
    end

    function is_tag(x::Vector{VectorValue{3,Float64}})
        @assert length(range_coordinate) == 3 "Range new tags not the same dimension of the problem"
        range_x = getindex(range_coordinate,1)
        range_y = getindex(range_coordinate,2)
        range_z = getindex(range_coordinate,3)
        x = getindex(x,1)

        return getindex.(x,1) .> range_x[1] && getindex.(x,1) .< range_x[2] && 
               getindex.(x,2) .> range_y[1] && getindex.(x,2) .< range_y[2] && 
               getindex.(x,3) .> range_z[1] && getindex.(x,3) .< range_z[2]
    end


    create_new_tag!(model,tagname,is_tag)

end

"""
    add_centre_tag!(model, tag_coordinate::Point)

It creates the `centre` tag at the tag_coordinate (Point); if mesh extremely fine the tolrances have to be smaller (unlikely)
"""
function add_centre_tag!(model, tag_coordinate::Point)

    add_new_tag!(model, tag_coordinate, "centre")
    return model
end
