function findswappablequbits(net::RegisterNet, nodeA::Int, nodeB::Int)
    low_node, high_node = nothing, nothing
    for i in 1:length(net[nodeA].traits)
        low_node = query(net[nodeA][i], EntanglementCounterpart, W, W; locked=false, assigned=true)
        !isnothing(low_node) && break
    end
    for j in 1:length(net[nodeB].traits)
        high_node = query(net[nodeB][j], EntanglementCounterpart, W, W; locked=false, assigned=true)
        !isnothing(high_node) && break
    end
    (isnothing(low_node) || isnothing(high_node)) && return nothing
    return low_node, high_node
end

# function findswappablequbits(net::RegisterNet, nodeA::Int, nodeB::Int)
#     low_nodes = queryall(net[nodeA], EntanglementCounterpart, W, W; locked=false, assigned=true)
#     high_nodes = queryall(net[nodeB], EntanglementCounterpart, W, W; locked=false, assigned=true)

#     (isempty(low_nodes) || isempty(high_nodes)) && return nothing
#     return low_nodes[end], high_nodes[end]
# end

# function findswappablequbits(net::RegisterNet, nodeA::Int, nodeB::Int)
#     low_node = query(net[nodeA], EntanglementCounterpart, W, W; locked=false, assigned=true)
#     high_node = query(net[nodeB], EntanglementCounterpart, W, W; locked=false, assigned=true)

#     (isnothing(low_node) || isnothing(high_node)) && return nothing
#     return low_node, high_node
# end


@kwdef struct SwapperProt <: ProtocolZoo.AbstractProtocol
    """time-and-schedule-tracking instance from `ConcurrentSim`"""
    sim::Simulation
    """a network graph of registers"""
    net::RegisterNet
     """the vertex index of node A"""
    nodeA::Int
    """the vertex index of node B"""
    nodeB::Int
    """swapping circuit to use"""
    swapcircuit = LocalEntanglementSwap()
end

function SwapperProt(sim::Simulation, net::RegisterNet, nodeA::Int, nodeB::Int; kwargs...)
    SwapperProt(; sim, net, nodeA, nodeB, kwargs...)
end

@resumable function (prot::SwapperProt)()
    while true
        qubit_pair = findswappablequbits(prot.net, prot.nodeA, prot.nodeB)
        if isnothing(qubit_pair)
            @yield onchange_tag(prot.net[prot.nodeA]) | onchange_tag(prot.net[prot.nodeB])
            continue
        end

        q1, id1, tag1 = qubit_pair[1]
        q2, id2, tag2 = qubit_pair[2]

        @yield lock(q1) & lock(q2)
        untag!(q1, id1)
        # store a history of whom we were entangled to: remote_node_idx, remote_slot_idx, remote_swapnode_idx, remote_swapslot_idx, local_swap_idx
        tag!(q1, EntanglementHistory, tag1[2], tag1[3], tag2[2], tag2[3], q2.idx)

        untag!(q2, id2)
        # store a history of whom we were entangled to: remote_node_idx, remote_slot_idx, remote_swapnode_idx, remote_swapslot_idx, local_swap_idx
        tag!(q2, EntanglementHistory, tag2[2], tag2[3], tag1[2], tag1[3], q1.idx)

        uptotime!((q1, q2), now(prot.sim))
        xmeas, zmeas = prot.swapcircuit(q1, q2)

        # send from here to new entanglement counterpart:
        # tag with EntanglementUpdateX past_local_node, past_local_slot_idx past_remote_slot_idx new_remote_node, new_remote_slot, correction
        msg1 = Tag(EntanglementUpdateX, prot.nodeA, q1.idx, tag1[3], tag2[2], tag2[3], Int(xmeas))
        put!(channel(prot.net, prot.nodeA=>tag1[2]; permit_forward=true), msg1)

        # send from here to new entanglement counterpart:
        # tag with EntanglementUpdateZ past_local_node, past_local_slot_idx past_remote_slot_idx new_remote_node, new_remote_slot, correction
        msg2 = Tag(EntanglementUpdateZ, prot.nodeB, q2.idx, tag2[3], tag1[2], tag1[3], Int(zmeas))
        put!(channel(prot.net, prot.nodeB=>tag2[2]; permit_forward=true), msg2)

        unlock(q1)
        unlock(q2)
    end
end
