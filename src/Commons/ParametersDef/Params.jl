abstract type UserParameters end
abstract type MeshInfo <: UserParameters end
abstract type TurbulenceDomain end

@with_kw struct TimeParameters <: UserParameters
    t0::Float64 = 0.0
    dt::Float64
    tF::Float64
    t_endramp::Float64 = t0
    ramp_type::Symbol = :linear # shape of the inflow ramp from t0 to t_endramp: :linear, or :sin, (1 - cos(πs))/2 with s = (t - t0)/(t_endramp - t0)
    time_window::Tuple{Float64,Float64} = (t0,t0)
    time_average::Bool = (time_window[1]==time_window[2]) ? false : true
    @assert t0<tF "t0 = $t0, tF = $tF, condition t0<tF not satisfied"
    @assert time_window[1] >= t0 && time_window[2] <= tF "time_window exceeds time limits: t0 = $t0, tF = $tF, time_window=$(time_window)"
    @assert t0<=t_endramp<tF "$(t_endramp) not valid"
    @assert ramp_type in (:linear, :sin) "ramp_type must be :linear or :sin, got $ramp_type"
end

function TimeParameters(t0::Float64,dt::Float64,tF::Float64)
    TimeParameters(t0=t0,dt=dt,tF=tF)
end


@with_kw struct PhysicalParameters <: UserParameters
    Re::Int64
    u_in::Vector=[1.0,0.0,0.0]
    u_in_mag::Float64 = LinearAlgebra.norm(u_in)
    c::Float64=1.0
    ν::Float64=(c*u_in_mag)/Re
    # @info "Viscosity set ν = $ν"
end


function PhysicalParameters(Re::Int64)
    PhysicalParameters(Re=Re)
end


# The shape of the inlet, where the eddies enter: the tag `inlet`.

"""
    ArcInlet(; R=6.0)

The inlet is an arc of radius `R` centred at the origin, as in a C-mesh around
an airfoil. The eddies enter on its upstream half, x < 0.
"""
@with_kw struct ArcInlet <: TurbulenceDomain
    R::Float64 = 6.0
end

"""
    PlaneInlet(; x_inlet, tol=1e-6)

The inlet is the plane x = `x_inlet`, as in a box domain. The eddies enter at
the nodes closer than `tol` to it.
"""
@with_kw struct PlaneInlet <: TurbulenceDomain
    x_inlet::Float64
    tol::Float64 = 1e-6
end

"""
    on_sem_boundary(x, domain::TurbulenceDomain)

True when the point `x` is on the inlet of `domain`, where the eddies enter.
"""
on_sem_boundary(x, d::ArcInlet) = x[1] < 0.0 && d.R^2 - 0.01 < x[1]^2 + x[2]^2 < d.R^2 + 0.01
on_sem_boundary(x, d::PlaneInlet) = abs(x[1] - d.x_inlet) < d.tol


"""
    SEMCounters

Work of `compute_fluctuation` on this process since the counters were
created: the evaluations on the inlet where the eddies enter
(`inlet_points`), those within reach of the eddies (`reached_points`), where
the fluctuation is computed, and the time spent computing it in nanoseconds
(`fluct_ns`). Gridap evaluates the inflow at every node of every Dirichlet
cell: a node shared by k cells counts k times.
"""
Base.@kwdef mutable struct SEMCounters
    inlet_points::Int = 0
    reached_points::Int = 0
    fluct_ns::Int = 0
end

@with_kw mutable struct TurbulenceParameters{T<:TurbulenceDomain} <: UserParameters
    TI::Float64=0.0
    Re_stress::Matrix=zeros(3,3)
    Eddies::Vector=zeros(3) #Vector{SemEddy} when turbulence at the inlet is active, this is just a placeholder
    Vboxinfo=nothing
    TurbulenceInlet::Bool= (TI==0.0) ? false : true
    Domain::T=ArcInlet()
    counters::SEMCounters=SEMCounters()
    DFSEM::Bool=false # divergence-free SEM (Poletto et al. 2013) instead of the classical SEM
end


"""
    TurbulenceParameters(TI, Vboxinfo, physicalp, Domain=ArcInlet(); seed=1234, DFSEM=false)

Synthetic-eddy inflow of turbulence intensity `TI`, with the eddies in the
virtual box `Vboxinfo`, entering at the inlet of shape `Domain`: `ArcInlet`
or `PlaneInlet`.

`DFSEM = true` uses the divergence-free SEM of SyntheticEddyMethod (Poletto
et al. 2013) instead of the classical SEM with the tent shape function: the
inflow has no net flux through the inlet and no divergence. It needs
spherical eddies, the same σ in x, y and z.
"""
function TurbulenceParameters(TI::Float64, Vboxinfo::VirtualBox, physicalp::PhysicalParameters, Domain::TurbulenceDomain=ArcInlet(); seed = 1234, DFSEM::Bool=false)
    @assert TI>0.0 "Turbulence Intensity Value must be >0.0"
    σ = Vboxinfo.σ
    DFSEM && !(σ[1] == σ[2] == σ[3]) &&
        throw(ArgumentError("DFSEM needs spherical eddies, the same σ in x, y and z; got σ = $(Tuple(σ))"))
    Random.seed!(seed)
    Re_stress, Eddies = initialize_eddies(physicalp.u_in_mag, TI, Vboxinfo)
    @info "Eddies initialized - total eddies: $(length(Eddies))" * (DFSEM ? " (DFSEM)" : "")

    TurbulenceParameters(TI=TI, Re_stress=Re_stress, Eddies=Eddies,Vboxinfo=Vboxinfo,Domain=Domain,DFSEM=DFSEM)
end


@with_kw struct SolverParameters <: UserParameters
    θ::Float64=0.5 #theta for velocity ODE solver
    petsc_options::String=petsc_options_default() #solver options for velocity and pressure
    matrix_freq_update::Int64=20 #update matrices and stabilization parameters every fixed number of time steps
    a_err_threshold::Int64=200 ### threshold to be satisfied:: norm(accelation_initial)/norm(acceleration_final) > a_err_threshold
    M::Int64=20 ## maximum number of internal iterations
    Number_Skip_Expansion::Int64=100 #number of initial time steps where is not used the Taylor-Expansion to compute the velocity field at the next time step, but simply the velcity field at the previous one. At least 5: the expansion combines the last four velocities, and none of them must be the initial condition
    @assert Number_Skip_Expansion > 4 "Number_Skip_Expansion must be > 4, got $Number_Skip_Expansion: the Taylor expansion combines the last four velocities, and none of them must be the initial condition"
    petsc_gc_interval::Int64=100 #full garbage collection (GridapPETSc.gridap_petsc_gc) every petsc_gc_interval time steps, 0: never. The solver also destroys its own PETSc objects at every solve.
    @assert petsc_gc_interval >= 0 "petsc_gc_interval must be >= 0"
    lumping::Symbol=:hrz #diagonal approximation of ML⁻¹ in the velocity correction: :hrz (HRZ-lumped mass, valid for every element) or :rowsum (legacy, before 2026-11: row sums of ML, recomputed at every matrix update; some are not positive, e.g. on P2 triangles and tetrahedra)
    @assert lumping in (:hrz, :rowsum) "lumping must be :hrz or :rowsum, got $lumping"
    max_diverging_steps::Int64=3 #the run stops with SimulationDiverged when more than max_diverging_steps consecutive time steps diverge: their inner iterations end with a velocity or pressure correction larger than the first one. It also stops at once on a NaN/Inf correction or a linear solve that PETSc stops with DIVERGED_NANORINF or DIVERGED_PC_FAILED
    @assert max_diverging_steps >= 0 "max_diverging_steps must be >= 0, got $max_diverging_steps"
end


struct MeshParameters{T<:MeshInfo} <: UserParameters
    rank_partition::Tuple
    D::Int64
    meshinfo::T
end


struct CartesianMeshParams <:MeshInfo
    N::Vector{Int64}
    L::Vector{Float64}
end

struct GmshMeshParams <:MeshInfo
   filename::String
end

function MeshParameters(rank_partition::Tuple, D::Int64; N::Int64,L::Float64)
    @assert length(rank_partition) == D

    Nt = N .* ones(Int64, D)
    Lt = L .* ones(Float64,D)

    meshinfo = CartesianMeshParams(Nt,Lt)
    MeshParameters(rank_partition, D, meshinfo)
end

function MeshParameters(rank_partition::Int64, D::Int64, meshinfo::GmshMeshParams)
    rank_partition_t = (rank_partition, ntuple(_ -> 1, D - 1)...)
    MeshParameters(rank_partition_t, D, meshinfo)
end


function MeshParameters(rank_partition::Union{Int64,Tuple}, D::Int64, filename::String)
    meshinfo = GmshMeshParams(filename)
    MeshParameters(rank_partition, D, meshinfo)
end


const ALLOWED_EXTRA_EXPORTS = ["KineticEnergy", "Enstrophy", "VelocityError", "PressureError"]
const ALLOWED_VTU_EXPORTS = ["uh", "ph", "uh_analytic", "ph_analytic","uh_avg", "ph_avg"]

@with_kw struct ExportParameters <: UserParameters
    printmodel::Bool=true
    printinitial::Bool=true
    benchmark::Bool=false
    log_dir::String="Log"
    save_sim_dir::String="Results_vtu"
    vtu_interval::Int64=100 # write the .vtu fields every vtu_interval time steps, 0: only on request (log_dir/PrintSim.txt)
    @assert vtu_interval >= 0 "vtu_interval must be >= 0"
    name_tags::Vector{String}=[""]
    fieldexport::Vector{Vector{String}}=[[""]]
    export_field::Bool = (isempty(name_tags[1])) ? false : true
    @assert length(name_tags) == length(fieldexport)
    surface_format::Symbol = :hdf5 # surface export: :hdf5 (one file per tag) or :csv (legacy, one file per field and time step)
    @assert surface_format in (:hdf5, :csv) "surface_format must be :hdf5 or :csv, got $surface_format"
    @assert surface_format == :hdf5 || !any(f -> "force" in f, fieldexport) "the field \"force\" is exported in the HDF5 format only (surface_format=:hdf5)"
    surface_dir::String = "Results" # folder of the surface export and of the profile lines
    profiles::Vector{Any} = Any[] # profile lines sampled during the run: ProfileLines, one folder <surface_dir>/<name> each
    checkpoint_interval::Int64 = 0 # write a checkpoint every checkpoint_interval steps (a multiple of matrix_freq_update), 0: never
    @assert checkpoint_interval >= 0 "checkpoint_interval must be >= 0"
    checkpoint_dir::String = "Checkpoint" # folder of the checkpoint
    vtu_export::Vector{String} = ["uh","ph"]
        
    extra_export::Vector{String} = String[]  
    @assert all(x -> x in ALLOWED_EXTRA_EXPORTS, extra_export) "Invalid value in extra_export. Allowed values:$ALLOWED_EXTRA_EXPORTS"


end


@with_kw struct InitialParameters <: UserParameters
    u0::Vector = [0.0, 0.0, 0.0]
    restartfile::String = ""
    restart::Bool= (isempty(restartfile)) ? false : true
    restart_velocity::Union{String,Vector{String}} = "" # velocity in restartfile: a name ("uh_avg": uh_avg_0, uh_avg_1, ... or uh_avg:0, ...) or the component names; "": uh, else uh_avg, else u
    restart_pressure::String = "" # pressure column of restartfile; "": ph (ph_avg with an average velocity), else p; none in the file: p = 0
    restart_method::Symbol = :nearest # value at a node: :nearest point of restartfile, or :linear (plane through the nearest points, clamped; see RestartData)
    @assert restart_method in (:nearest, :linear) "restart_method: :nearest or :linear"
    checkpoint::String = "" # folder of a checkpoint (ExportParameters.checkpoint_dir) to continue the run from, exactly
    @assert isempty(checkpoint) || !restart "give either restartfile or checkpoint"
end

function InitialParameters(restartfile::String; kwargs...)
    InitialParameters(; restartfile=restartfile, restart=true, kwargs...)
end

