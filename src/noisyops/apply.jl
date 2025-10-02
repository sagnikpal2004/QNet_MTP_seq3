function noise(state::QuantumOptics.Operator, indices)
    mixed_state = express(IdentityOp(basis(state)) / length(basis(state)))

    if !isa(basis(state), CompositeBasis)
        return mixed_state
    elseif length(indices) == length(basis(state).bases)
        return mixed_state
    else
        mixed_basis = CompositeBasis(basis(state).bases[indices])
        mixed_state = express(IdentityOp(mixed_basis) / length(mixed_basis))
        traced_state = ptrace(state, indices)

        bit_order = vcat([i for i in 1:length(basis(state).bases) if !(i in indices)], indices)
        perm = [findfirst(==(x), bit_order) for x in 1:length(bit_order)]

        perfect_state = traced_state ⊗ mixed_state
        noisy_state = permutesystems(perfect_state, perm)

        return noisy_state
    end
end


function apply_noisy!(state::QuantumOptics.Operator, indices, operation::QuantumOptics.Operator; ϵ_g::Float64=0.0)
    op = QuantumOpticsBase.is_apply_shortcircuit(state, indices, operation) ? operation : embed(basis(state), indices, operation)
    state.data = ((1-ϵ_g)*(op*state*op') + ϵ_g*noise(state, indices)).data
    return state
end
function apply_noisy!(state::QuantumOptics.Ket, indices, operation::QuantumOptics.Operator; ϵ_g::Float64=0.0)
    ϵ_g > 0.0 && return apply_noisy!(dm(state), indices, operation; ϵ_g)

    op = QuantumOpticsBase.is_apply_shortcircuit(state, indices, operation) ? operation : embed(basis(state), indices, operation)
    state.data = (op*state).data
    return state
end
apply_noisy!(state::QuantumOptics.Ket, indices, operation::T; ϵ_g::Float64=0.0) where {T<:QuantumInterface.AbstractSuperOperator} = apply_noisy!(dm(state), indices, operation; ϵ_g)
# function apply_noisy!(state::QuantumOptics.Operator, indices, operation::T; ϵ_g::Float64=0.0) where {T<:QuantumInterface.AbstractSuperOperator}
#     if QuantumOpticsBase.is_apply_shortcircuit(state, indices, operation)
#         state.data = (operation*state).data
#         return state
#     else
#         error("`apply_noisy!` does not yet support QuantumOptics.embedding superoperators acting only on a subsystem of the given state")
#     end
# end


function apply_noisy!(state, indices::Base.AbstractVecOrTuple{Int}, operation::QuantumSymbolics.Symbolic{QuantumInterface.AbstractOperator}; ϵ_g::Float64=0.0)
    repr = QuantumSavory.default_repr(state)
    apply_noisy!(state, indices, express(operation, repr, UseAsOperation()); ϵ_g)
end
function apply_noisy!(state, indices::Base.AbstractVecOrTuple{Int}, operation::QuantumSymbolics.Symbolic{QuantumInterface.AbstractSuperOperator}; ϵ_g::Float64=0.0)
    repr = QuantumSavory.default_repr(state)
    apply_noisy!(state, indices, express(operation, repr, UseAsOperation()); ϵ_g)
end
function apply_noisy!(regs::Vector{Register}, indices::Base.AbstractVecOrTuple{Int}, operation::QuantumSymbolics.Symbolic{QuantumInterface.AbstractOperator}; time=nothing, ϵ_g::Float64=0.0)
    invoke(apply_noisy!, Tuple{Vector{Register}, Base.AbstractVecOrTuple{Int}, Any}, regs, indices, operation; time, ϵ_g)
end
function apply_noisy!(regs::Vector{Register}, indices::Base.AbstractVecOrTuple{Int}, operation::QuantumSymbolics.Symbolic{QuantumInterface.AbstractSuperOperator}; time=nothing, ϵ_g::Float64=0.0)
    invoke(apply_noisy!, Tuple{Vector{Register}, Base.AbstractVecOrTuple{Int}, Any}, regs, indices, operation; time, ϵ_g)
end


"""
Apply a given operation on the given set of register slots.

`apply_noisy!([regA, regB], [slot1, slot2], Gates.CNOT)` would apply a CNOT gate
on the content of the given registers at the given slots.
The appropriate representation of the gate is used,
depending on the formalism under which a quantum state is stored in the given registers.
The Hilbert spaces of the registers are automatically joined if necessary.
"""
function apply_noisy!(regs::Vector{Register}, indices::Base.AbstractVecOrTuple{Int}, operation; time=nothing, ϵ_g::Float64=0.0)
    max_time = maximum((r.accesstimes[i] for (r,i) in zip(regs,indices)))
    if !isnothing(time)
        time<max_time && error("The simulation was commanded to apply $(operation) at time t=$(time) although the current simulation time is higher at t=$(max_time). Consider using locks around the offending operations.")
        max_time = time
    end
    uptotime!(regs, indices, max_time)
    subsystemcompose(regs,indices)
    state = regs[1].staterefs[indices[1]].state[]
    state_indices = [r.stateindices[i] for (r,i) in zip(regs, indices)]
    state = apply_noisy!(state, state_indices, operation; ϵ_g)
    regs[1].staterefs[indices[1]].state[] = state
    return regs, max_time
end
apply_noisy!(refs::Vector{RegRef}, operation; time=nothing, ϵ_g::Float64=0.0) = apply_noisy!([r.reg for r in refs], [r.idx for r in refs], operation; time, ϵ_g)
apply_noisy!(refs::NTuple{N,RegRef}, operation; time=nothing, ϵ_g::Float64=0.0) where {N} = apply_noisy!([r.reg for r in refs], [r.idx for r in refs], operation; time, ϵ_g) # TODO temporary array allocated here
apply_noisy!(ref::RegRef, operation; time=nothing, ϵ_g::Float64=0.0) = apply_noisy!([ref.reg], [ref.idx], operation; time, ϵ_g)

