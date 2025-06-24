# Scalar Vandermonde solver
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

# Matrix-valued Vandermonde solver
function solve_vandermonde(
    hk::AbstractVector{<:AbstractMatrix{<:Number}},
    γ::AbstractVector{<:Number},
    dt::Float64
)
    
    K = length(hk)
    M = length(γ)
    
    # Get matrix dimensions
    m, n = size(hk[1])
    vec_size = m * n
    
    # Flatten matrices to vectors
    vec_hk = [vec(matrix) for matrix in hk]
    
    # Solve the Vandermonde system for each vector component
    G = Matrix{ComplexF64}(undef, K, M)
    G = [γ[m]^k for k in 0:K-1, m in 1:M]

    # Coefficients - solve for each component
    coeff_matrices = Vector{Matrix{ComplexF64}}(undef, M)
    
    for i in 1:M
        coeff_matrices[i] = zeros(ComplexF64, m, n)
    end
    
    # Solve for each component of the flattened vectors
    for component in 1:vec_size
        hk_component = [vec_hk[k][component] for k in 1:K]
        coeff_component = G \ hk_component
        
        # Distribute coefficients back to matrices
        for i in 1:M
            row_idx = ((component - 1) % m) + 1
            col_idx = ((component - 1) ÷ m) + 1
            coeff_matrices[i][row_idx, col_idx] = coeff_component[i]
        end
    end

    # Exponents
    exponent = Vector{ComplexF64}(undef, M)
    exponent .= -log.(γ) ./ dt
    
    # Sort by Frobenius norm of coefficient matrices
    norms = [norm(coeff_matrices[i]) for i in 1:M]
    idx = sortperm(norms, rev=true)
    exponent = exponent[idx]
    coeff_matrices = coeff_matrices[idx]

    return exponent, coeff_matrices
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