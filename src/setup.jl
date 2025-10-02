using QuantumSavory
using QuantumSavory.ProtocolZoo
using QuantumSavory.CircuitZoo

using QuantumOptics
using QuantumSymbolics
using QuantumInterface

using ConcurrentSim
using ResumableFunctions
using Distributions
using Graphs

include("utils/bellstates.jl")

include("baseops/RGate.jl")
include("baseops/CircuitZoo.jl")
include("noisyops/apply.jl")
include("noisyops/traceout.jl")
include("noisyops/CircuitZoo.jl")

include("processes/purify.jl")
include("processes/consumer.jl")
include("processes/entangle.jl")
include("processes/request.jl")
include("processes/swapping.jl")

function simulation_setup(q::Int, n::Int;
    T2::Float64,                # T2 dephasing time in seconds
    λ::Float64,                 # Average number of requests per second
    t_comm::Float64,            # Classical communication time between the nodes
    μ_len::Int,                 # Service queue length
    q_req::Int,                 # Number of qubits to attempt to entangle
    success_prob::Float64,      # Success probability of one attempt of entanglement generation
    F::Float64,                 # Fidelity of the generated Bell pair
    ϵ_g::Float64,               # Gate error rate
    ξ::Float64                  # Measurement error rate
)

    net = RegisterNet([Register(q, T2Dephasing(T2)) for _ in 1:2n])
    sim = get_time_tracker(net)

    for i in 1:n
        net.cchannels[2i-1=>2i] = DelayQueue{Tag}(sim, t_comm)
        net.cchannels[2i=>2i-1] = DelayQueue{Tag}(sim, t_comm)
    end
    for v in Graphs.vertices(net.graph)
        channels = [(;src=w, channel=net.cchannels[w=>v]) for w in neighbors(net.graph, v)]
        net.cbuffers[v] = MessageBuffer(net, v, channels)
    end

    pairstate = F * Φ⁺ + (1-F)/3 * (Φ⁻ + Ψ⁺ + Ψ⁻)
    log = Tuple{Float64, Float64, Float64}[]

    swapcircuit = NoisyLocalEntanglementSwap(ϵ_g, ξ)
    purifycircuit = NoisyDEJMPSCircuit(ϵ_g, ξ)

    purifyprot = PurifierProt(sim, net, 1, 2n; purifycircuit, t_comm=n*t_comm)
    consumeprot = EntanglementConsumeOne(sim, net, 1, 2n; log)
    entangleprot = MultiplexedEntanglerProt(sim, net; t_comm, μ_len, q_req, success_prob, pairstate, purifyprot, consumeprot)

    @process NetworkRequestProt(sim, net; λ, entangleprot)()
    for i in 1:n-1
        @process SwapperProt(sim, net, 2i, 2i+1; swapcircuit)()
    end
    for i in 1:2n
        @process EntanglementTracker(sim, net, i)()
    end

    return sim, net, log
end