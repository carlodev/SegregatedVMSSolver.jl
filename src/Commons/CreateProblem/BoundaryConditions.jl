"""
    ramp_factor(t, t0, t_endramp, ramp_type)

The factor of the inflow velocity at time `t`: 0 up to `t0`, 1 from
`t_endramp` on, and in between a function of s = (t - t0)/(t_endramp - t0):
s for `ramp_type = :linear`, (1 - cos(πs))/2 for `:sin`. The `:sin` ramp has
zero slope at both ends, so the acceleration of the inflow does not jump at
`t0` and at `t_endramp`. With `t_endramp = t0` the factor is 1 from `t0` on.
"""
function ramp_factor(t::Real, t0::Real, t_endramp::Real, ramp_type::Symbol)
    t >= t_endramp && return 1.0
    t <= t0 && return 0.0
    s = (t - t0) / (t_endramp - t0)
    return ramp_type === :sin ? (1 - cospi(s)) / 2 : s
end

"""
    boundary_velocities(simcase::VelocityBoundaryCase)

The velocities `u_free`, `u_SEM` and `u_wall` of the boundaries, functions of
`(x, t)` and of `t`. `u_free` is `u_in`, ramped from 0 at `t0` to `u_in` at
`t_endramp` (see `ramp_factor`); `u_SEM` adds the eddies, with the same ramp,
where they enter (see `compute_fluctuation`); `u_wall` is zero.
"""
function boundary_velocities(simcase::VelocityBoundaryCase)
    (; t0, t_endramp, ramp_type) = time_params(simcase)
    (; u_in, u_in_mag) = physical_params(simcase)
    turbulencep = turbulence_params(simcase)
    D = space_dim(simcase)

    u_in_D = VectorValue(Float64.(u_in[1:D])...)
    ramp(t) = ramp_factor(t, t0, t_endramp, ramp_type)

    u_free(x, t) = ramp(t) * u_in_D
    u_free(t::Real) = x -> u_free(x,t)

    function u_SEM(x, t)
        turbulencep.TurbulenceInlet || return u_free(x, t)
        return u_free(x, t) + ramp(t) * compute_fluctuation(x, t, turbulencep, u_in_mag)
    end
    u_SEM(t::Real) = x -> u_SEM(x,t)

    u_wall(x, t::Real) = zero(u_in_D)
    u_wall(t::Real) = x -> u_wall(x,t)

    return u_free, u_SEM, u_wall
end


function create_boundary_conditions(simcase::VelocityBoundaryCase) 
    u_free,u_SEM, u_wall = boundary_velocities(simcase)
    create_boundary_conditions(simcase,u_free,u_SEM, u_wall) 
end

function create_boundary_conditions(simcase::Airfoil, u_free,u_SEM, u_wall)
    u_diri_tags=["inlet", "limits", "airfoil"]
    u_diri_values = [u_SEM, u_free, u_wall]
    p_diri_tags = ["outlet"]
    p_diri_values = [0.0]
    return u_diri_tags,u_diri_values,p_diri_tags,p_diri_values
end


function create_boundary_conditions(simcase::WindTunnel, u_free,u_SEM, u_wall) 
    u_diri_tags=["inlet", "limits", "airfoil"]
    u_diri_values = [u_SEM, u_wall, u_wall]
    p_diri_tags=["outlet"]
    p_diri_values = [0.0]
    return u_diri_tags,u_diri_values,p_diri_tags,p_diri_values
end 


function create_boundary_conditions(simcase::Cylinder, u_free,u_SEM, u_wall) 
    u_diri_tags=["inlet", "limits", "cylinder"]
    u_diri_values = [u_SEM, u_SEM, u_wall]
    p_diri_tags=["outlet"]
    p_diri_values = [0.0]
    return u_diri_tags,u_diri_values,p_diri_tags,p_diri_values
end 


function create_boundary_conditions(simcase::LidDriven, u_free,u_SEM, u_wall) 
    p_diri_values = 0.0
    u_diri_tags=["diri0", "diri1"]
    u_diri_values = [u_wall, u_free]

    p_diri_tags= ["p"]

    return u_diri_tags, u_diri_values, p_diri_tags, p_diri_values 
end 


function create_boundary_conditions(simcase::TaylorGreen{Periodic})
    @unpack a_solution = simcase.bc_type
    @unpack pressure = a_solution

  u_diri_tags=[]
  u_diri_values = []
  p_diri_tags= ["centre"]
  p_diri_values=pressure
  return u_diri_tags,u_diri_values,p_diri_tags,p_diri_values
end


function create_boundary_conditions(simcase::TaylorGreen{Natural})
    @unpack a_solution = simcase.bc_type
    @unpack pressure = a_solution


    u_diri_tags=[]
    u_diri_values = []
    
    p_diri_tags= ["external"]
    p_diri_values=  a_solution[:pressure]

    return u_diri_tags,u_diri_values,p_diri_tags,p_diri_values
end