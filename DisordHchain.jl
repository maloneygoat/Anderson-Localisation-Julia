using QuantumOptics
using PyPlot
using Random
using Distributions


# Set up constants
J = 1
W = 10 # Width of our uniform probability distribution
N = 10

# for N = 10, W = 0 on every site, gs energy is -4.258

# Set up basis, constuct systematically.
spin_basis = SpinBasis(1//2) # What is our basis? 1//2 assumes Sz.
basis = [spin_basis for base in 1:N] # create array of spins; [spin_basis, spin_basis, ...] N times

full_basis = tensor(basis...) # take tensor product. 
#... is the splat operator, spread it our so tensor(spin_basis, spin_basis, ...)

## Build up our Hamiltonian

# Define Spin operators, Pauli/2 with h bar = 1
sx = sigmax(spin_basis)/2
sy = sigmay(spin_basis)/2
sz = sigmaz(spin_basis)/2


# Initialize Hamiltonian
H = DenseOperator(full_basis) # Dense as wanna use exact diag.
#println(H)

# Add Heisenberg interaction terms
# embed inserts the operators to act on specific sites or spins
for i in 1:N-1 # sum over and add sites. Use global as assume H must be defined in loop.
    global H += J * (embed(full_basis, [i, i+1], sx ⊗ sx) +
              embed(full_basis, [i, i+1], sy ⊗ sy) +
              embed(full_basis, [i, i+1], sz ⊗ sz))
end

# add magnetic field term
if W == 0
    B = zeros(1024)
else
    B = rand(Uniform(-W, W), 1024)
end

for i in 1:N
    global H += B[i] * embed(full_basis, i, sz)
end

# Ensure Hermiticity:
HH = (dagger(H) + H)/2

# Diagonalize
eigvals, eigvecs = eigenstates(HH; n=1)

# Check;
println(eigvals)
#println(eigvecs[1])

## Plotting Basis State Amplitude
# GS is a linear combination of basis states ϕ_j so can take values from eigvecs and plot them.
Amplitude = abs.(eigvecs[1].data).^2 # . applies it element wise to array, .data to get elements of our vector

x = 1:length(Amplitude)
plot(x, Amplitude)
xlabel("Basis state index")
ylabel("Probability amplitude")
title("Ground state probability distribution")
grid(true)
xlim(0, 1024)
#ylim(0, 1)
show()

