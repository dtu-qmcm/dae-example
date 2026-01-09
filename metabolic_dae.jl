using OrdinaryDiffEqBDF
using Plots
using LinearAlgebra

# Parameters
const R = 8.314e-3  # kJ/(mol·K)
const T = 298.0     # K
const ΔrG = -2.0    # kJ/mol for all reactions
const Keq = exp(-ΔrG / (R * T))  # ≈ 2.24

# Boundary conditions
const D_e = 1.0
const E_e = 0.1

# Conserved quantity
const X = 3.0  # A + B + C = X

# Kinetic parameters (Vmax and Km values)
const Vmax = [1.0, 1.0, 1.0, 1.0, 1.0]  # v1-v5
const Km = 0.5  # Simplified: same Km for all species

"""
Reversible Michaelis-Menten rate for unimolecular reaction: S <-> P
v = Vmax * (S/Km - P/(Km*Keq)) / (1 + S/Km + P/Km)
"""
function rev_mm(S, P, Vmax, Km, Keq)
    num = Vmax * (S/Km - P/(Km*Keq))
    denom = 1.0 + S/Km + P/Km
    return num / denom
end

"""
Reversible Michaelis-Menten for bimolecular reaction: A + B <-> C + D
Simplified ordered bi-bi mechanism
"""
function rev_mm_bibi(S1, S2, P1, P2, Vmax, Km, Keq)
    num = Vmax * (S1*S2/Km^2 - P1*P2/(Km^2*Keq))
    denom = 1.0 + S1/Km + S2/Km + P1/Km + P2/Km + S1*S2/Km^2 + P1*P2/Km^2
    return num / denom
end

"""
DAE residual function in fully implicit form: 0 = F(du, u, t)
State variables: u = [D, A, C, E, B]
"""
function metabolic_dae_residual!(resid, du, u, p, t)
    D, A, C, E, B = u

    # Reaction rates
    v1 = rev_mm(D_e, D, Vmax[1], Km, Keq)           # D_e <-> D
    v2 = rev_mm_bibi(D, A, C, E, Vmax[2], Km, Keq)  # D + A <-> C + E
    v3 = rev_mm(E, E_e, Vmax[3], Km, Keq)           # E <-> E_e
    v4 = rev_mm(C, B, Vmax[4], Km, Keq)             # C <-> B
    v5 = rev_mm(B, A, Vmax[5], Km, Keq)             # B <-> A

    # Residuals: 0 = du - f(u) for differential equations
    resid[1] = du[1] - (v1 - v2)    # dD/dt = v1 - v2
    resid[2] = du[2] - (-v2 + v5)   # dA/dt = -v2 + v5
    resid[3] = du[3] - (v2 - v4)    # dC/dt = v2 - v4
    resid[4] = du[4] - (v2 - v3)    # dE/dt = v2 - v3

    # Algebraic constraint: A + B + C = X
    resid[5] = A + B + C - X
end

# Initial conditions satisfying A + B + C = X
# D=0.5, A=1.0, C=1.0, E=0.5, B=1.0 (sum = 3.0 = X)
u0 = [0.5, 1.0, 1.0, 0.5, 1.0]

# Compute consistent initial derivatives from the ODEs
function compute_initial_derivatives(u0)
    D, A, C, E, B = u0
    v1 = rev_mm(D_e, D, Vmax[1], Km, Keq)
    v2 = rev_mm_bibi(D, A, C, E, Vmax[2], Km, Keq)
    v3 = rev_mm(E, E_e, Vmax[3], Km, Keq)
    v4 = rev_mm(C, B, Vmax[4], Km, Keq)
    v5 = rev_mm(B, A, Vmax[5], Km, Keq)

    du0 = zeros(5)
    du0[1] = v1 - v2      # dD/dt
    du0[2] = -v2 + v5     # dA/dt
    du0[3] = v2 - v4      # dC/dt
    du0[4] = v2 - v3      # dE/dt
    du0[5] = 0.0          # B is algebraic, no derivative
    return du0
end

du0 = compute_initial_derivatives(u0)

# Verify initial constraint
@assert abs(u0[2] + u0[5] + u0[3] - X) < 1e-10 "Initial conditions must satisfy A + B + C = X"

# Specify which variables are differential (true) vs algebraic (false)
differential_vars = [true, true, true, true, false]

# Time span with points distributed logarithmically
tspan = (1e-3, 100.0)  # Start slightly above 0 for log scale

# Create DAE problem
prob = DAEProblem(metabolic_dae_residual!, du0, u0, tspan,
                  differential_vars=differential_vars)

# Solve using DFBDF (implicit BDF method for DAEs)
sol = solve(prob, DFBDF(), abstol=1e-8, reltol=1e-8,
            saveat=10.0.^range(log10(tspan[1]), log10(tspan[2]), length=200))

# Verify conservation constraint holds throughout
conservation_error = maximum(abs.(sol[2,:] .+ sol[5,:] .+ sol[3,:] .- X))
println("Maximum conservation error (A + B + C - X): ", conservation_error)

# Plot with logarithmic time axis
p = plot(sol.t, sol[1,:], label="D", xlabel="Time", ylabel="Concentration",
         xscale=:log10, title="Metabolic Network DAE Simulation",
         linewidth=2, legend=:outerright, size=(900, 500))
plot!(p, sol.t, sol[2,:], label="A", linewidth=2)
plot!(p, sol.t, sol[3,:], label="C", linewidth=2)
plot!(p, sol.t, sol[4,:], label="E", linewidth=2)
plot!(p, sol.t, sol[5,:], label="B", linewidth=2)

# Add horizontal lines for boundary conditions
hline!(p, [D_e], label="D_e (boundary)", linestyle=:dash, color=:gray)
hline!(p, [E_e], label="E_e (boundary)", linestyle=:dash, color=:lightgray)

# Save the plot
savefig(p, "metabolic_dae_results.png")
println("Plot saved to metabolic_dae_results.png")

# Display the plot (if running interactively)
display(p)
