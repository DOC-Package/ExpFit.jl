function solve_vandermonde(
    hk::AbstractVector{<:Number},
    γ::AbstractVector{<:Number},
    dt::Float64
)
    
    K = length(hk)
    M = length(γ)
    
    # Solve the Vandermonde system
    G = Matrix{ComplexF64}(undef, K, M)
    G = [γ[m]^k for k in 0:K-1, m in 1:M]

    # Coefficients
    coeff = G \ hk

    # Exponents
    exponent = Vector{ComplexF64}(undef, M)
    exponent .= -log.(γ) ./ dt
    
    # Sort by magnitude
    idx = sortperm(coeff, by = x -> abs(x), rev=true)
    exponent = exponent[idx]
    coeff = coeff[idx]

    return exponent, coeff
end

function hankel_matrix(hk::AbstractVector{<:Number}; q::Union{Int,Nothing}=nothing) :: Matrix{ComplexF64}
    K = length(hk)
    
    if iseven(K)
        N = K ÷ 2
    else
        N = (K + 1) ÷ 2
    end

    # Set default q if not provided.
    if q === nothing
        if iseven(K)
            q = N + 1    
        else
            q = N    
        end
    end

    # Validate that q is within the allowed range.
    if iseven(K)
        @assert 2 <= q <= N+1 
    else
        @assert 2 <= q <= N 
    end

    # Compute the number of rows p.
    p = K + 1 - q

    return [hk[i + j - 1] for i in 1:p, j in 1:q]
end

function project_to_unit_disk(z::Vector{ComplexF64})
    if any(x -> abs(x) > 1, z)
        println("Some roots are outside the unit disk.")
    end
    return [abs(zi) > 1 ? zi / (abs(zi) + 1e-12) : zi for zi in z]
end