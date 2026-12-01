import ITensors: pause
#
# Possible improvements
#  - allow a maxdim argument to be passed to `extend`
#    and through `basis_extend`
#  - current behavior is letting bond dimension get too
#    big when used in imaginary time evolution
#  - come up with better names:
#    > should `basis_extend` be called `krylov_extend`?
#    > should `extend` be called `basis_extend`?
#  - Use (1-tau*H)|psi> to generate "Krylov" vectors
#    instead of H|psi>. Needed?
#

# Helper tensors for performing a partial direct sum
function directsum_itensors(i::Index, j::Index, ij::Index)
  S1 = zeros(dim(i), dim(ij))
  for ii in 1:dim(i)
    S1[ii, ii] = true
  end
  S2 = zeros(dim(j), dim(ij))
  for jj in 1:dim(j)
    S2[jj, dim(i) + jj] = true
  end
  D1 = itensor(S1, dag(i), ij)
  D2 = itensor(S2, dag(j), ij)
  return D1, D2
end

"""
Given an MPS psi and a collection of MPS phis,
returns an MPS which is equal to psi
(has fidelity 1.0 with psi) but whose MPS basis
is extended to contain a portion of the basis of
the phis that is orthogonal to the MPS basis of psi.
"""
function extend(psi::MPS, phis::Vector{MPS}; kwargs...)
  cutoff = get(kwargs, :cutoff, 1E-14)
  N = length(psi)
  psi = copy(psi)
  phis = copy(phis)

  orthogonalize!(psi, N)
  for phi in phis
    orthogonalize!(phi, N)
  end

  s = siteinds(psi)

  for j in reverse(2:N)
    # SVD psi[j] to compute B
    linds = (s[j - 1], linkind(psi, j - 1))
    _, S, B = svd(psi[j], linds; righttags="bψ_$j,Link")
    rinds = uniqueinds(B, S)

    # Make projector
    Id = ITensor(1.0)
    for r in rinds
      Id *= denseblocks(delta(r', dag(r)))
    end
    P = Id - prime(B, rinds) * dag(B)

    # Sum phi density matrices
    rho = ITensor()
    for phi in phis
      rho += prime(phi[j], rinds) * dag(phi[j])
    end
    rho /= tr(rho)

    # Apply projector
    PrhoP = apply(apply(P, rho), P)

    # Diagonalize the projected density matrix PrhoP to get Bphi, which spans the
    # part of the right basis of the phis that is orthogonal to the right basis B
    # of psi. The cutoff is absolute (rho has unit trace): with a relative cutoff,
    # a tiny tr(PrhoP) lets rounding-noise eigenvalues through, whose eigenvectors
    # can overlap B and make [B; Bphi] non-orthonormal.
    # `eigen` always keeps at least one eigenvector, so the extension is skipped
    # when no eigenvalue lies above the cutoff.
    extend_here = false
    if norm(PrhoP) > 1E-12
      D, Bphi, spec = eigen(PrhoP; cutoff, use_absolute_cutoff=true,
                            ishermitian=true, righttags="bϕ_$j,Link")
      extend_here = maximum(eigs(spec)) > cutoff
    end

    if extend_here
      # Form direct sum Bx = [B; Bphi] over the left index
      bψ = commonind(B, S)
      bϕ = commonind(Bphi, D)
      if !hasqns(bψ)
        bx = Index(dim(bψ) + dim(bϕ), "bx_$(j-1)")
      else
        bx = Index(vcat(space(bψ), space(bϕ)), "bx_$(j-1)")
      end
      D1, D2 = directsum_itensors(bψ, bϕ, dag(bx))
      Bx = D1 * B + D2 * Bphi

      # Move the ortho center one site left. Only the B part of Bx is contracted
      # into psi[j-1] (the Bphi block gets zero weight), so psi is preserved
      # exactly since psi[j] * dag(B) * B == psi[j], even if Bphi has a small
      # residual overlap with B.
      psi[j - 1] = psi[j - 1] * (psi[j] * dag(B)) * dag(D1)
    else
      Bx = B
      psi[j - 1] = psi[j - 1] * (psi[j] * dag(Bx))
    end
    psi[j] = Bx

    # Express the phis in the same (extended) basis at site j
    for phi in phis
      phi[j - 1] = phi[j - 1] * (phi[j] * dag(Bx))
      phi[j] = Bx
    end
  end

  return psi
end

function basis_extend(psi::MPS, H::MPO; kwargs...)
    kdim = get(kwargs, :extension_krylovdim, 2)
    maxdim = 2 + maxlinkdim(psi)

    phis = Vector{MPS}(undef, kdim)
    for k in 1:kdim
        prev = k == 1 ? psi : phis[k - 1]
        phis[k] = apply(H, prev)
        # phis[k] = apply(H, prev; maxdim)
        normalize!(phis[k])
    end

    cutoff = get(kwargs, :extension_cutoff, 1E-8)
    psix = extend(psi, phis; cutoff)
    return psix
end
