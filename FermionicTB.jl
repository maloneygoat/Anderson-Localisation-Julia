using QuantumOptics
using LinearAlgebra
using PyPlot

# Parameters
N = 128         # Number of sites
t = 1.0       # Hopping amplitude
W = 0.0       # Onsite disorder width (zero here)
epsilon = zeros(N)  # Onsite energies all zero

# Build single-particle matrix T
T = zeros(Float64, N, N)
for i in 1:N-1
    T[i, i+1] = t
    T[i+1, i] = t
end
for i in 1:N
    T[i, i] = epsilon[i]
end

# Diagonalize single-particle matrix
E, U = eigen(T) # Eigenvalues
idx = sortperm(E)
E = E[idx]
U = U[:, idx]

# Plot eigenspectrum E_k vs k
figure(figsize=(6,4))
plot(1:N, E, label="E_k")
xlabel("Single-particle mode index k")
ylabel("Energy E_k")
title("Single-particle eigenspectrum from T matrix")
grid(true)
legend()

# Plot wavefunction amplitudes |U_{i,k}|^2 for lowest 3 states
figure(figsize=(10,6))
for k in 1:min(3, N)
    plot(1:N, abs.(U[:, k]).^2, label="k = $k")
end
xlabel("Site index i")
ylabel("|U_{i,k}|²")
title("Wavefunction amplitudes for lowest 3 single-particle states")
legend()
grid(true)

show()