include("../src/setup.jl")

L = 10^1            # Total network distance in km
η_c = 1.0           # Coupling coefficient
ϵ_g = 0.0001        # Gate error rate
n = 4               # Number of segments

q = 64              # Number of qubits per interface
q_req = 16          # Number of elementary links to attempt
T2 = 1.0            # T2 dephasing time in seconds

c = 2e5             # Speed of light in km/s
l_att = 20          # Attenuation length in km

l0 = L / n          # Internode distance in km
success_prob = 0.5η_c^2 * exp(-l0/l_att)  # Entanglement generation probability
ξ = 0.25ϵ_g         # Measurement error rate
F = 1 - 1.25ϵ_g     # Initial bellpair fidelity

t_comm = l0 / c     # internode communication time
λ = 5.0             # Average number of requests per second
μ_len = 10          # Service queue length

sim, net, results = simulation_setup(q, n; T2, λ, t_comm, μ_len, q_req, success_prob, F, ϵ_g, ξ)


using GLMakie
fig = Figure()
coords = [Point2f(i÷2*10+i%2, 1) for i in 1:2n]
_, ax, _, obs = registernetplot_axis(fig[1,1], net, registercoords=coords)
ax.aspect = MathConstants.golden

record(fig, "media/1_visualize.mp4", 0:0.1:10; framerate=1, visible=false) do t
    run(sim, t)
    ax.title = "Time: $t"
    notify(obs)
end

for res in results
    println(res)
end