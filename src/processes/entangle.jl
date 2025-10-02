function findfreeslots(reg::Register, num_qubits::Int)
    n_slots = length(reg.staterefs)
    freeslots = [i for i in 1:n_slots if !islocked(reg[i]) && !isassigned(reg[i])]
    if length(freeslots) < num_qubits
        return nothing
    end
    return reg[freeslots[1:num_qubits]]
end

@kwdef struct MultiplexedEntanglerProt <: ProtocolZoo.AbstractProtocol
    """time-and-schedule-tracking instance from `ConcurrentSim`"""
    sim::Simulation
    """a network graph of registers"""
    net::RegisterNet
    """classical communication time between the nodes"""
    t_comm::Float64
    """service queue length"""
    μ_len::Int
    """number of qubits to attempt to entangle"""
    q_req::Int
    """success probability of one attempt of entanglement generation"""
    success_prob::Float64
    """the state being generated (supports symbolic, numeric, noisy, and pure)"""
    pairstate = StabilizerState("ZZ XX")
    """purification protocol to use"""
    purifyprot::PurifierProt
    """entanglement consumer protocol to use"""
    consumeprot::EntanglementConsumeOne
end

function MultiplexedEntanglerProt(sim::Simulation, net::RegisterNet; kwargs...)
    MultiplexedEntanglerProt(; sim, net, kwargs...)
end

@resumable function (prot::MultiplexedEntanglerProt)(nodeA::Int, nodeB::Int)
    if nodeA > length(prot.net.registers)
        # @yield timeout(prot.sim, 1)
        @yield @process prot.purifyprot()
        @process prot.consumeprot()
        return
    end

    @info "MultiplexedEntanglerProt($nodeA↔$nodeB): 3way handshake started at $(now(prot.sim))"
    @yield timeout(prot.sim, 3*prot.t_comm)
    @process prot(nodeA+2, nodeB+2)
    @yield timeout(prot.sim, rand(0:prot.μ_len-1)*prot.t_comm)

    left_slots, right_slots = nothing, nothing
    while true
        left_slots = findfreeslots(prot.net[nodeA], prot.q_req)
        right_slots = findfreeslots(prot.net[nodeB], prot.q_req)

        !isnothing(left_slots) && !isnothing(right_slots) && break
        @yield onchange_tag(prot.net[nodeA]) | onchange_tag(prot.net[nodeB])
    end

    @yield Base.:&(lock.(vcat(left_slots, right_slots))...)

    successful_pairs = Tuple{RegRef, RegRef}[]
    for q in 1:prot.q_req
        a = left_slots[q]
        b = right_slots[q]
        
        if rand() < prot.success_prob
            initialize!((a, b), prot.pairstate; time=now(prot.sim))
            push!(successful_pairs, (a, b))
        end
    end

    @info "MultiplexedEntanglerProt($nodeA↔$nodeB): $(length(successful_pairs))/$(prot.q_req) pairs created at $(now(prot.sim))"
    @yield timeout(prot.sim, prot.t_comm)

    for (a, b) in successful_pairs
        tag!(a, EntanglementCounterpart, nodeB, b.idx)
        tag!(b, EntanglementCounterpart, nodeA, a.idx)
    end
    for q in 1:prot.q_req
        unlock(left_slots[q])
        unlock(right_slots[q])
    end
end