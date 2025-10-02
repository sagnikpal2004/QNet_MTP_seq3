function findqubitstopurify(net::RegisterNet, nodeA::Int, nodeB::Int)
    qubit_pairs = []
    for i in 1:length(net[nodeA].traits)
        query1 = query(net[nodeA][i], EntanglementCounterpart, nodeB, W; locked=false, assigned=true)
        if isnothing(query1)
            continue
        end
        query2 = query(net[nodeB][query1.tag[3]], EntanglementCounterpart, nodeA, query1.slot.idx; locked=false, assigned=true)
        if isnothing(query2)
            continue
        end
        push!(qubit_pairs, (query1, query2))
    end
    return qubit_pairs
end

@kwdef struct PurifierProt <: ProtocolZoo.AbstractProtocol
    """time-and-schedule-tracking instance from `ConcurrentSim`"""
    sim::Simulation
    """a network graph of registers"""
    net::RegisterNet
    """the vertex index of node A"""
    nodeA::Int
    """the vertex index of node B"""
    nodeB::Int
    """classical communication time between the nodes"""
    t_comm::Float64
    """purification circuit to use"""
    purifycircuit = DEJMPSCircuit()
end

function PurifierProt(sim::Simulation, net::RegisterNet, nodeA::Int, nodeB::Int; kwargs...)
    return PurifierProt(;sim, net, nodeA, nodeB, kwargs...)
end

@resumable function (prot::PurifierProt)()
    success = false
    while !success
        qubit_pairs = findqubitstopurify(prot.net, prot.nodeA, prot.nodeB)
        if length(qubit_pairs) <= 2
            @yield onchange_tag(prot.net[prot.nodeA]) | onchange_tag(prot.net[prot.nodeB])
            continue
        end

        q1L, id1L, tag1L = qubit_pairs[1][1]
        q1R, id1R, tag1R = qubit_pairs[1][2]
        q2L, id2L, tag2L = qubit_pairs[2][1]
        q2R, id2R, tag2R = qubit_pairs[2][2]

        @yield lock(q1L) & lock(q1R) & lock(q2L) & lock(q2R)

        uptotime!((q1L, q1R, q2L, q2R), now(prot.sim))
        success = prot.purifycircuit(q1L, q1R, q2L, q2R)

        untag!(q2L, id2L)
        untag!(q2R, id2R)
        if !success
            untag!(q1L, id1L)
            untag!(q1R, id1R)
        end
        @info "PurifierProt($(prot.nodeA).$(q1L.idx)↔$(prot.nodeB).$(q1R.idx)): purification $(success ? "succeeded" : "failed") at $(now(prot.sim))"

        @yield timeout(prot.sim, prot.t_comm)

        unlock(q1L)
        unlock(q1R)
        unlock(q2L)
        unlock(q2R)
    end
end
