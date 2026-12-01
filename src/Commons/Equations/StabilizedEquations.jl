"""
  cconv(uadv, ∇u) 

Wrapper for the convective term
  ``u(\\nabla u)``  
"""
cconv(u, ∇u) = (∇u') ⋅ u

function segregated_equations(u_adv,problem::FEProblem,simcase::SimulationCase)
  (; skew) = simcase.sprob
  (; ν) = physical_params(simcase)
  (; dt) = time_params(simcase)
  (; θ) = solver_params(simcase)
  D, order = space_dim(simcase), fe_order(simcase)
  
  sprob = simcase.sprob
  (; dΩ, Ω) = problem
  @unpack skew = sprob
    
    skewcoeff = skew * 0.5 # ==0 if skew == false
    vms_activation = is_VMS(sprob.method)
    
    visc_term =   0.0 #- ν* compute_Δ(u_adv,D) # compute the laplacian of the previous time step
    stab_coeff = compute_stab_coeff(simcase,problem)
    Tm = momentum_stabilization(u_adv, stab_coeff, simcase)
    Tc = continuity_stabilization(u_adv, stab_coeff, simcase)
  
    ### VMS extra equations
    Auu_vms1(u, v) =  ∫(vms_activation .* u_adv ⋅ (∇(v))'*Tm⊙ (cconv ∘ (u_adv, ∇(u)) ) )dΩ + 
     ∫((vms_activation *skewcoeff) .* u_adv ⋅ (∇(v))'*Tm⊙ (u_adv ⋅ (∇ ⋅ u)) )dΩ

    Tuu_vms1(u, v) =  ∫(vms_activation .* u_adv ⋅ (∇(v))'*Tm⊙u )dΩ # VMS1

    Aup_vms1(p, v) =  ∫(vms_activation .* u_adv ⋅ (∇(v))'*Tm⊙ (∇(p)) )dΩ 

    #### SUPG equations
    Tuu(u, v) = ∫((v + Tm * (cconv ∘ (u_adv, ∇(v)))) ⊙ u)dΩ + Tuu_vms1(u, v) 
    Tpu(u, q) = ∫(Tm * (∇(q)) ⊙ u)dΩ
    Auu1(u, v) = ∫(ν * ∇(v) ⊙ ∇(u) + (cconv ∘ (u_adv, ∇(u))) ⋅ v + (Tm * (cconv ∘ (u_adv, ∇(v)))) ⊙ (cconv ∘ (u_adv, ∇(u)) ))dΩ
  
    Auu2(u, v) = ∫((Tc * (∇ ⋅ v)) ⊙ (∇ ⋅ u) + skewcoeff .* u_adv ⋅ (v + Tm * (cconv ∘ (u_adv, ∇(v)))) ⋅ (∇ ⋅ u))dΩ
  
    Auu(u, v) = Auu1(u, v) + Auu2(u, v) + Auu_vms1(u, v)
  
    Aup(p, v) = ∫( v⋅(∇(p) ) + (Tm * (cconv ∘ (u_adv, ∇(v)))) ⊙ ∇(p))dΩ + Aup_vms1(p, v)
  
    Apu(u, q) = ∫(q * (∇ ⋅ u) + skewcoeff .* Tm ⋅ (∇(q)) ⋅ u_adv ⋅ (∇ ⋅ u) + Tm * (∇(q)) ⊙ (cconv ∘ (u_adv, ∇(u)) ))dΩ
  
    App(p, q) = ∫((Tm * ∇(q)) ⊙ (∇(p)))dΩ
  
    ML(u, v) = Tuu(u, v) + (θ * dt) * Auu(u, v)
  
    S(p, q) = - θ * ∫((dt .+ Tm) ⋅ ((∇(q))' ⊙ (∇(p))))dΩ

    rhs(v) = 0.0

    return Tuu,Tpu,Auu,Aup,Apu,App,ML,S,rhs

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

    

