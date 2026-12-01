using ITensors, ITensorMPS
using LinearAlgebra
using Random

# Largest deviation from right-orthonormality, max_j ‖Σ A_j A_j† - 1‖, over sites 2..N
function right_canonical_error(psi::MPS)
    err = 0.0
    for j in 2:length(psi)
        l = linkind(psi, j - 1)
        A = psi[j]
        err = max(err, norm(A * prime(dag(A), l) - denseblocks(delta(dag(l), l'))))
    end
    return err
end

function heisenberg_mpo(s)
    N = length(s)
    os = OpSum()
    for j in 1:(N - 1)
        os += 0.5, "S+", j, "S-", j + 1
        os += 0.5, "S-", j, "S+", j + 1
        os += "Sz", j, "Sz", j + 1
    end
    return MPO(os, s)
end

@testset "basis_extend" begin
    N = 10
    neel = [isodd(n) ? "Up" : "Dn" for n in 1:N]

    for conserve_qns in (false, true)
        s = siteinds("S=1/2", N; conserve_qns)
        H = heisenberg_mpo(s)

        Random.seed!(1234)
        # A loosely converged ground state is close to an eigenstate of H, so the
        # weight of H|psi> outside the basis of psi is tiny. This is the regime
        # where rounding noise used to enter the extended basis.
        _, gs = dmrg(H, random_mps(s, neel; linkdims=4);
                     nsweeps=2, maxdim=[10, 20], cutoff=1e-14, outputlevel=0)

        states = [
            ("product", MPS(s, neel)),
            ("random χ=4", random_mps(s, neel; linkdims=4)),
            ("near-eigenstate", gs),
        ]

        for (label, psi) in states
            @testset "qns=$conserve_qns $label" begin
                psix = METTS.basis_extend(psi, H; extension_cutoff=1e-8)
                fidelity = abs(inner(psi, psix)) / (norm(psi) * norm(psix))
                @test fidelity ≈ 1 atol = 1e-12
                @test norm(psix) ≈ norm(psi) atol = 1e-12
                @test right_canonical_error(psix) < 1e-9
                @test maxlinkdim(psix) >= maxlinkdim(psi)
                if label == "near-eigenstate"
                    # Noise vectors made the bond dimension jump (20 → 84) before
                    @test maxlinkdim(psix) <= maxlinkdim(psi) + 2
                end
            end
        end
    end
end
