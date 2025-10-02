struct NoisyLocalEntanglementSwap <: CircuitZoo.AbstractCircuit
    ϵ_g::Float64
    ξ::Float64
end
function (circuit::NoisyLocalEntanglementSwap)(localL, localR)
    apply_noisy!((localL, localR), CNOT; ϵ_g=circuit.ϵ_g)
    xmeas = project_traceout_noisy!(localL, σˣ; ξ=circuit.ξ)
    zmeas = project_traceout_noisy!(localR, σᶻ; ξ=circuit.ξ)
    xmeas, zmeas
end
inputqubits(::NoisyLocalEntanglementSwap) = 2


struct NoisyDEJMPSCircuit <: CircuitZoo.AbstractCircuit
    ϵ_g::Float64
    ξ::Float64
end
function (circuit::NoisyDEJMPSCircuit)(purifiedL, purifiedR, sacrificedL, sacrificedR)
    apply!(purifiedL, Rx(π/2))
    apply!(sacrificedL, Rx(π/2))
    apply!(purifiedR, Rx(-π/2))
    apply!(sacrificedR, Rx(-π/2))

    apply_noisy!([purifiedL, sacrificedL], CNOT; ϵ_g=circuit.ϵ_g)
    apply_noisy!([purifiedR, sacrificedR], CNOT; ϵ_g=circuit.ϵ_g)

    measa = project_traceout_noisy!(sacrificedL, σᶻ; ξ=circuit.ξ)
    measb = project_traceout_noisy!(sacrificedR, σᶻ; ξ=circuit.ξ)

    success = measa == measb
    if !success
        traceout!(purifiedL)
        traceout!(purifiedR)
    end
    return success
end
inputqubits(::NoisyDEJMPSCircuit) = 4