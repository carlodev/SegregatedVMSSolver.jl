"""
    FEProblem

The discrete problem of a run, built by `setup_case`:

- `parts`, `model`: the parts (one per process) and the distributed model;
- `U`, `V`: velocity trial (transient) and test spaces;
- `P`, `Q`: pressure trial and test spaces;
- `Ω`, `dΩ`, `degree`: triangulation, measure and its quadrature degree.

During the time loop it also holds:

- `Utn`, `Utn1`, `Ptn`, `Ptn1`: the trial spaces at the current and next
  time levels, advanced at every step;
- `stab_coeff`: the stabilization metrics (G, GG, gg or h), which depend on
  the mesh only and are computed at the first matrix assembly;
- `surface_export`: the surface exporters (or, for the legacy CSV format, its
  data), built by
  `initialize_export_nodes`;
- `profile_export`: the profile-line exporters, built by `initialize_profiles`.

Unpack fields with property destructuring, e.g. `(; Ω, dΩ) = problem`.
"""
mutable struct FEProblem{Tparts,Tmodel,TU,TV,TP,TQ,TΩ,TdΩ}
    const parts::Tparts
    const model::Tmodel
    const U::TU
    const V::TV
    const P::TP
    const Q::TQ
    const Ω::TΩ
    const dΩ::TdΩ
    const degree::Int
    Utn::Any
    Utn1::Any
    Ptn::Any
    Ptn1::Any
    stab_coeff::Any
    surface_export::Any
    profile_export::Any
end

FEProblem(parts, model, U, V, P, Q, Ω, dΩ, degree::Int) =
    FEProblem(parts, model, U, V, P, Q, Ω, dΩ, degree, nothing, nothing, nothing, nothing, nothing, nothing, nothing)

Base.show(io::IO, p::FEProblem) =
    print(io, "FEProblem($(num_cells(p.model)) cells, degree $(p.degree))")
