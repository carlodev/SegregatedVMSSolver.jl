"""
  cconv(uadv, ∇u) 

Wrapper for the convective term
  ``u(\\nabla u)``  
"""
cconv(u, ∇u) = (∇u') ⋅ u

"""
    segregated_equations(u_adv, problem, simcase) -> (Tuu, Tpu, Auu, Aup, Apu, App, ML, S, rhs)

The bilinear forms of the segregated scheme, linearized about the advection
velocity `u_adv`.

The terms are grouped by their trial factor. Every operation between a test
and a trial basis is a pass over an array of (quadrature point × test × trial)
values, 27 × 81 × 81 per Q2 hexahedron, while an operation on the test basis
alone costs 81 times less. So the test factors of the terms that share a trial
factor are added first, and each trial factor is multiplied once:

- `ŵ(v) = v + τm (u⋅∇)v + τm u⋅(∇v)ᵀ`, the test function of every term in
  u, (u⋅∇)u and ∇p (SUPG adds the second term, VMS the third);
- in Auu, all the terms are contracted with ∇u at once, with
  `ŵ⋅(u⋅∇)u = (u ⊗ ŵ) ⊙ ∇u` and `∇⋅u = I ⊙ ∇u`.

These are the forms of the paper, summed in another order: the matrices
differ by round-off. The skew-symmetric terms are added only with `skew`.
"""
function segregated_equations(u_adv, problem::FEProblem, simcase::SimulationCase)
  (; ν) = physical_params(simcase)
  (; dt) = time_params(simcase)
  (; θ) = solver_params(simcase)
  sprob = simcase.sprob
  (; skew) = sprob
  (; dΩ) = problem
  D = space_dim(simcase)

  skewcoeff = skew * 0.5
  vms = is_VMS(sprob.method) == 1

  stab_coeff = compute_stab_coeff(simcase, problem)
  Tm = momentum_stabilization(u_adv, stab_coeff, simcase)
  Tc = continuity_stabilization(u_adv, stab_coeff, simcase)

  # Test function of the terms in u, (u⋅∇)u and ∇p.
  ŵ(v) = vms ? v + Tm * (cconv ∘ (u_adv, ∇(v))) + (u_adv ⋅ (∇(v))') * Tm :
               v + Tm * (cconv ∘ (u_adv, ∇(v)))

  # Test factor of ∇⋅u in the momentum equation: grad-div, and the
  # skew-symmetric term ½ (u⋅ŵ)(∇⋅u).
  div_v(v) = skew ? Tc * (∇ ⋅ v) + skewcoeff * (u_adv ⋅ ŵ(v)) : Tc * (∇ ⋅ v)
  # Test factor of ∇⋅u in the continuity equation: q, and the skew term.
  div_q(q) = skew ? q + skewcoeff * ((Tm * ∇(q)) ⋅ u_adv) : q

  Id = one(TensorValue{D,D,Float64})

  Tuu(u, v) = ∫(ŵ(v) ⊙ u)dΩ
  Tpu(u, q) = ∫((Tm * ∇(q)) ⊙ u)dΩ
  # ν ∇v⊙∇u + ŵ⋅(u⋅∇)u + τc (∇⋅v)(∇⋅u) [+ ½ (u⋅ŵ)(∇⋅u)], one contraction.
  Auu(u, v) = ∫((ν * ∇(v) + div_v(v) * Id + u_adv ⊗ ŵ(v)) ⊙ ∇(u))dΩ
  Aup(p, v) = ∫(ŵ(v) ⊙ ∇(p))dΩ
  Apu(u, q) = ∫(div_q(q) * (∇ ⋅ u) + (Tm * ∇(q)) ⊙ (cconv ∘ (u_adv, ∇(u))))dΩ
  App(p, q) = ∫((Tm * ∇(q)) ⊙ ∇(p))dΩ
  ML(u, v) = Tuu(u, v) + (θ * dt) * Auu(u, v)
  S(p, q) = -θ * ∫(((dt + Tm) * ∇(q)) ⊙ ∇(p))dΩ

  rhs(v) = 0.0

  return Tuu, Tpu, Auu, Aup, Apu, App, ML, S, rhs
end

function is_VMS(method::VMS)
  return 1
end

function is_VMS(method::SUPG)
  return 0
end

"""
    has_reynolds_stress(simcase) -> Bool

Whether the second VMS term (Reynolds stress of the fine scales) is on the
right-hand side: `VMS(order; reynolds_stress=true)`. Never with SUPG.
"""
has_reynolds_stress(simcase::SimulationCase) = has_reynolds_stress(simcase.sprob.method)
has_reynolds_stress(method::VMS) = method.reynolds_stress
has_reynolds_stress(::SUPG) = false

"""
    vms2_rhs(uh, uh_prev, ph, problem, simcase) -> Function

The linear form `v -> ∫ ∇v ⊙ (u′ ⊗ u′) dΩ`, with the fine-scale velocity
`u′ = τm Rm`, of the state `uh`, `ph` and the velocity `uh_prev` one time
step before:

  Rm = (uh - uh_prev)/dt + (uh⋅∇)uh + ∇ph,

with τm of `uh`. It is the second VMS term of Bazilevs et al. (2007), eq. (71),
B^VMS2 = -∫ ∇v ⊙ (τm Rm ⊗ τm Rm) dΩ, moved to the right-hand side of the
momentum equation. Its sign does not depend on the sign of u′.

As in the matrices, Rm has no viscous term -νΔu, and no body force.

Rm and u′ ⊗ u′ are each one pointwise function: written as CellField
operations, u′ would be evaluated twice, and every operation is a pass over
the quadrature points.
"""
function vms2_rhs(uh, uh_prev, ph, problem::FEProblem, simcase::SimulationCase)
  (; dt) = time_params(simcase)
  (; dΩ) = problem
  Tm = momentum_stabilization(uh, compute_stab_coeff(simcase, problem), simcase)
  residual(u, u_prev, ∇u, ∇p) = momentum_residual(u, u_prev, ∇u, ∇p, dt)
  Rm = residual ∘ (uh, uh_prev, ∇(uh), ∇(ph))
  σ = fine_scale_stress ∘ (Tm, Rm)
  return v -> ∫(∇(v) ⊙ σ)dΩ
end

# Rm = (u - u_prev)/dt + (u⋅∇)u + ∇p at a point.
momentum_residual(u, u_prev, ∇u, ∇p, dt) = (u - u_prev) / dt + cconv(u, ∇u) + ∇p

# u′ ⊗ u′, with u′ = τm Rm, at a point.
function fine_scale_stress(τm, Rm)
  u′ = τm * Rm
  return u′ ⊗ u′
end

    

