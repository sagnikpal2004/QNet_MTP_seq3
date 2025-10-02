@kwdef struct NetworkRequestProt <: ProtocolZoo.AbstractProtocol
    """time-and-schedule-tracking instance from `ConcurrentSim`"""
    sim::Simulation
    """a network graph of registers"""
    net::RegisterNet
    """Poisson distribution rate of requests (per second)"""
    λ::Float64
    """protocol to handle entanglement generation"""
    entangleprot::MultiplexedEntanglerProt
    """total number of requests to make (-1 for infinite)"""
    rounds = -1
end

function NetworkRequestProt(sim::Simulation, net::RegisterNet; kwargs...)
    return NetworkRequestProt(; sim, net, kwargs...)
end

@resumable function (prot::NetworkRequestProt)()
    rng = Exponential(1/prot.λ)

    rounds = prot.rounds
    while rounds != 0
        @yield timeout(prot.sim, rand(rng))

        @process prot.entangleprot(1, 2)
        @info "NetworkRequestProt: request generated at $(now(prot.sim))"

        rounds -= 1
    end
end