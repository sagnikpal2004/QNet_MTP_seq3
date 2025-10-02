function findqubitstoconsume(net::RegisterNet, nodeA::Int, nodeB::Int)
    for i in 1:length(net[nodeA].traits)
        query1 = query(net[nodeA][i], EntanglementCounterpart, nodeB, W; locked=false, assigned=true)
        if isnothing(query1)
            continue
        end
        query2 = query(net[nodeB][query1.tag[3]], EntanglementCounterpart, nodeA, query1.slot.idx; locked=false, assigned=true)
        if isnothing(query2)
            continue
        end
        return (query1, query2)
    end
end

@kwdef struct EntanglementConsumeOne <: ProtocolZoo.AbstractProtocol
    """time-and-schedule-tracking instance from `ConcurrentSim`"""
    sim::Simulation
    """a network graph of registers"""
    net::RegisterNet
    """the vertex index of node A"""
    nodeA::Int
    """the vertex index of node B"""
    nodeB::Int
    """stores the time and resulting observable of the bell pair"""
    log::Vector{Tuple{Float64, Float64, Float64}}
end

function EntanglementConsumeOne(sim::Simulation, net::RegisterNet, nodeA::Int, nodeB::Int; kwargs...)
    return EntanglementConsumeOne(;sim, net, nodeA, nodeB, kwargs...)
end

@resumable function (prot::EntanglementConsumeOne)()
    query1, query2 = findqubitstoconsume(prot.net, prot.nodeA, prot.nodeB)
    while isnothing(query1) || isnothing(query2)
        @yield onchange_tag(prot.net[prot.nodeA]) | onchange_tag(prot.net[prot.nodeB])
        query1, query2 = findqubitstoconsume(prot.net, prot.nodeA, prot.nodeB)
    end

    q1, id1, tag1 = query1
    q2, id2, tag2 = query2

    q1 = query1.slot
    q2 = query2.slot
    @yield lock(q1) & lock(q2)

    untag!(q1, id1)
    untag!(q2, id2)
    ob1 = real(observable((q1, q2), Z⊗Z))
    ob2 = real(observable((q1, q2), X⊗X))

    traceout!(prot.net[prot.nodeA][q1.idx], prot.net[prot.nodeB][q2.idx])
    push!(prot.log, (now(prot.sim), ob1, ob2))
    unlock(q1)
    unlock(q2)

    @info "EntanglementConsumeOne($(prot.nodeA).$(q1.idx)↔$(prot.nodeB).$(q2.idx)): consumed at $(now(prot.sim)) with observables (ZZ=$ob1, XX=$ob2)"
end