module VectorsOperations

using Gridap
using GridapDistributed
using PartitionedArrays
using SparseArrays
using Parameters
using SegregatedVMSSolver
using SegregatedVMSSolver.ParametersDef

export create_ũ_vector
export update_ũ_vector!
export update_ũ
export update_ũ!
export pazeros
export set_zeros!
export update_time_average



"""
    create_ũ_vector(zfv1::AbstractVector)

It allocates the vector to keep in memory the velocity field up to previous 4 time steps
"""
function create_ũ_vector(zfv1::AbstractVector)
    return [deepcopy(zfv1), deepcopy(zfv1), deepcopy(zfv1), deepcopy(zfv1)]
end


"""
    update_ũ_vector!(ũ_vec::Vector, uh_new::AbstractVector)

It updates the vector which stores the values of velocity at previous time steps,
ordered newest first: `ũ_vec = [uⁿ, uⁿ⁻¹, uⁿ⁻², uⁿ⁻³]`.
"""
function  update_ũ_vector!(ũ_vec::Vector, uh_new::AbstractVector)
  # shift right: [uⁿ⁻¹, uⁿ⁻², uⁿ⁻³, uⁿ⁻⁴] -> [uⁿ⁻⁴, uⁿ⁻¹, uⁿ⁻², uⁿ⁻³]
  circshift!(ũ_vec, 1)
  # recycle the oldest buffer (uⁿ⁻⁴ no longer needed) for the new value
  copy!(ũ_vec[1], uh_new)
  return ũ_vec
end

const ũ_COEFFICIENTS = (2.1875, -2.1875, 1.3125, -0.3125)

"""
  update_ũ(ũ_vec::Vector)

It uses the Taylor expansion proposed by [Banyai2016](@cite)
"""
function update_ũ(ũ_vec::Vector)
  c1, c2, c3, c4 = ũ_COEFFICIENTS
  updt_ũ = ũ_vec[1]*c1 + ũ_vec[2]*c2 + ũ_vec[3]*c3 + ũ_vec[4]*c4
  return updt_ũ
end

"""
  update_ũ!(ũ::PVector, ũ_vec::Vector)

`update_ũ` into the preallocated `ũ`, without the seven temporary vectors.
Each owned value is computed with the same operations in the same order,
((c1 u1 + c2 u2) + c3 u3) + c4 u4, so the result is identical. Ghost values
are not set: `FEFunction` makes them consistent from the owned values.
"""
function update_ũ!(ũ::PVector, ũ_vec::Vector)
  c1, c2, c3, c4 = ũ_COEFFICIENTS
  map(own_values(ũ), map(own_values, ũ_vec)...) do u, u1, u2, u3, u4
    @. u = c1 * u1 + c2 * u2 + c3 * u3 + c4 * u4
  end
  return ũ
end



#Extensions for scripts semplification
function GridapDistributed.change_ghost(a::PVector,M::PSparseMatrix)
  col_part = M.col_partition
  GridapDistributed.change_ghost(a,col_part)
end
  
function GridapDistributed.change_ghost(a::PVector,b::AbstractArray)
  GridapDistributed.change_ghost(a,PRange(b))
end

function pazeros(M::PSparseMatrix)
  PartitionedArrays.pzeros(M.col_partition)
end

function  pazeros(a::PVector)
  PartitionedArrays.pzeros(a.index_partition)
end

"""
    set_zeros!(fields::DebugArray)

Set zeros as free values for a field
"""
function set_zeros!(fields::DebugArray)
  for a in fields.items
    a.free_values .= 0.0
  end
end


function set_zeros!(fields::MPIArray)
    fields.item.free_values .= 0.0
end


# function Base.println(d::Dict)
#   for k in keys(d)
#     if k !== :restart_df
#     kval = d[k]
#     println("$k = $kval")
#     end
#   end
# end


"""
    time_window_steps(time_step::Vector{Float64}, time_window::Tuple)

Indices of the first and last time steps inside `time_window = (tw0, twf)`.
The bounds need not be on the time grid: the window starts at the first
step ≥ tw0 and ends at the last step ≤ twf, up to a round-off tolerance.
"""
function time_window_steps(time_step::Vector{Float64}, time_window::Tuple)
  tw0, twf = time_window
  dt = length(time_step) > 1 ? time_step[2] - time_step[1] : 1.0
  ε = 1e-6 * abs(dt) # round-off of the time grid, far below one step
  first_step = findfirst(t -> t >= tw0 - ε, time_step)
  last_step = findlast(t -> t <= twf + ε, time_step)
  return first_step, last_step
end

function update_time_average(field_tn, field_avg, U, tn::Float64, time_step_idx::Int64, time_step::Vector{Float64}, timep::TimeParameters)

  timep.time_average || return field_avg

  first_step, last_step = time_window_steps(time_step, timep.time_window)
  (isnothing(first_step) || isnothing(last_step)) && return field_avg

  if first_step <= time_step_idx <= last_step
    n_window_step = time_step_idx - first_step + 1

    @info "updating time average"

    field_avg = update_avg_dofs(field_tn, field_avg, U, n_window_step)
  end

  return field_avg
end


function update_avg_dofs(field_tn, field_avg, U, n_step::Int64)
  f_tn_free_dofs = get_free_dof_values(field_tn)

  favg_free_dofs = get_free_dof_values(field_avg)
  favg_free_dofs_update = get_free_dof_values(field_tn)

  if n_step>1
    favg_free_dofs_update = favg_free_dofs*(n_step-1)/n_step + f_tn_free_dofs/n_step
  end

  field_avg = FEFunction(U, favg_free_dofs_update)

  return field_avg
end

end #end module