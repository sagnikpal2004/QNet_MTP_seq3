struct DEJMPSCircuit <: CircuitZoo.AbstractCircuit end
function (circuit::DEJMPSCircuit)(purifiedL, purifiedR, sacrificedL, sacrificedR)
    apply!(purifiedL, Rx(π/2))
    apply!(sacrificedL, Rx(π/2))
    apply!(purifiedR, Rx(-π/2))
    apply!(sacrificedR, Rx(-π/2))

    apply!([purifiedL, sacrificedL], CNOT)
    apply!([purifiedR, sacrificedR], CNOT)

    measb = project_traceout!(sacrificedR, σᶻ)
    measa = project_traceout!(sacrificedL, σᶻ)

    success = measa == measb
    if !success
        traceout!(purifiedL)
        traceout!(purifiedR)
    end
    return success
end
inputqubits(::DEJMPSCircuit) = 4