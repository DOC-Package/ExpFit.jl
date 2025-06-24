function mesprit_sub(hk::AbstractVector{<:AbstractMatrix{<:Number}}, eps::Real; L::Union{Int,Nothing}=nothing, proj::Bool=false)
    N = length(hk)
    
    # Set default L parameter (typically between N/3 and N/2)
    if L === nothing
        L = max(2, min(N ÷ 2, N ÷ 3))
    end
    
    @assert L >= 1 && L < N "L must satisfy 1 ≤ L < N"
    
    # Get matrix dimensions (assuming all matrices have the same size)
    m, n = size(hk[1])
    vec_size = m * n
    
    # Flatten matrices to vectors
    vec_hk = [vec(matrix) for matrix in hk]
    
    # Construct the generalized Hankel matrix
    p = N - L  # number of rows per block
    H = Matrix{eltype(vec_hk[1])}(undef, vec_size * p, L + 1)
    
    for i in 1:p
        for j in 1:(L + 1)
            start_row = (i - 1) * vec_size + 1
            end_row = i * vec_size
            H[start_row:end_row, j] = vec_hk[i + j - 1]
        end
    end
    
    # Perform SVD on the Hankel matrix
    svd_res = svd(H, full=true)
    sv = svd_res.S
    V = svd_res.V'
    
    # Determine the model order M
    M = count(>(eps * sv[1]), sv)
    
    q = size(H, 2)
    W0 = transpose(V[1:M, 1:(q-1)])
    W1 = transpose(V[1:M, 2:q])
    FM = pinv(W0) * W1
    γ = eigvals(FM)
    
    if proj
        γ = project_to_unit_disk(γ)
    end
    
    return γ
end

function mesprit_sub(hk::AbstractVector{<:AbstractMatrix{<:Number}}, M::Int; L::Union{Int,Nothing}=nothing, proj::Bool=false)
    N = length(hk)
    
    # Set default L parameter (typically between N/3 and N/2)
    if L === nothing
        L = max(2, min(N ÷ 2, N ÷ 3))
    end
    
    @assert L >= 1 && L < N "L must satisfy 1 ≤ L < N"
    
    # Get matrix dimensions (assuming all matrices have the same size)
    m, n = size(hk[1])
    vec_size = m * n
    
    # Flatten matrices to vectors
    vec_hk = [vec(matrix) for matrix in hk]
    
    # Construct the generalized Hankel matrix
    p = N - L  # number of rows per block
    H = Matrix{eltype(vec_hk[1])}(undef, vec_size * p, L + 1)
    
    for i in 1:p
        for j in 1:(L + 1)
            start_row = (i - 1) * vec_size + 1
            end_row = i * vec_size
            H[start_row:end_row, j] = vec_hk[i + j - 1]
        end
    end
    
    # Perform SVD on the Hankel matrix
    svd_res = svd(H, full=true)
    V = svd_res.V'
    
    q = size(H, 2)
    W0 = transpose(V[1:M, 1:(q-1)])
    W1 = transpose(V[1:M, 2:q])
    FM = pinv(W0) * W1
    γ = eigvals(FM)
    
    if proj
        γ = project_to_unit_disk(γ)
    end
    
    return γ
end

"""
    mesprit(hk::AbstractVector{<:AbstractMatrix{<:Number}}, dt::Real, eps::Real; L::Union{Int,Nothing}=nothing) :: MatrixExponentials

Perform the ESPRIT algorithm using discrete matrix data `hk` and the sampling interval `dt` for a given tolerance `eps`.
"""
function mesprit(hk::AbstractVector{<:AbstractMatrix{<:Number}}, dt::Real, eps::Real; L::Union{Int,Nothing}=nothing, proj::Bool=false)
    gamm = mesprit_sub(hk, eps; L=L, proj=proj)
    expon, coeff = solve_vandermonde(hk, gamm, dt)
    # if expon have negative real parts, output a warning
    if any(x -> real(x) < 0, expon)
        @warn "Some exponents have positive real parts."
    end
    return MatrixExponentials(expon, coeff)
end

"""
    mesprit(hk::AbstractVector{<:AbstractMatrix{<:Number}}, dt::Real, M::Int; L::Union{Int,Nothing}=nothing) :: MatrixExponentials

Perform the ESPRIT algorithm using discrete matrix data `hk` and the sampling interval `dt` for a given model order `M`.
"""
function mesprit(hk::AbstractVector{<:AbstractMatrix{<:Number}}, dt::Real, M::Int; L::Union{Int,Nothing}=nothing, proj::Bool=false)
    gamm = mesprit_sub(hk, M; L=L, proj=proj)
    expon, coeff = solve_vandermonde(hk, gamm, dt)
    return MatrixExponentials(expon, coeff)
end

# Matrix-valued Fast ESPRIT methods
function fast_mesprit_sub(hk::AbstractVector{<:AbstractMatrix{<:Number}}, eps::Real; L::Union{Int,Nothing}=nothing)
    N = length(hk)
    
    # Set default L parameter (typically between N/3 and N/2)
    if L === nothing
        L = max(2, min(N ÷ 2, N ÷ 3))
    end
    
    @assert L >= 1 && L < N "L must satisfy 1 ≤ L < N"
    
    # Apply partial Lanczos bidiagonalization
    M, V = partial_lanczos_bidiagonalization_matrix(hk, eps)
    
    q = L + 1
    W0 = transpose(V[1:M, 1:(q-1)])
    W1 = transpose(V[1:M, 2:q])
    FM = pinv(W0) * W1
    γ = eigvals(FM)
    
    return γ
end

function fast_mesprit_sub(hk::AbstractVector{<:AbstractMatrix{<:Number}}, M::Int; L::Union{Int,Nothing}=nothing)
    N = length(hk)
    
    # Set default L parameter (typically between N/3 and N/2)
    if L === nothing
        L = max(2, min(N ÷ 2, N ÷ 3))
    end
    
    @assert L >= 1 && L < N "L must satisfy 1 ≤ L < N"
    
    # Apply partial Lanczos bidiagonalization
    V = partial_lanczos_bidiagonalization_matrix(hk, M)
    
    q = L + 1
    W0 = transpose(V[1:M, 1:(q-1)])
    W1 = transpose(V[1:M, 2:q])
    FM = pinv(W0) * W1
    γ = eigvals(FM)
    
    return γ
end

"""
    fast_mesprit(hk::AbstractVector{<:AbstractMatrix{<:Number}}, dt::Real, eps::Real; L::Union{Int,Nothing}=nothing) :: MatrixExponentials

Perform the Fast ESPRIT algorithm using discrete matrix data `hk` and the sampling interval `dt` for a given tolerance `eps`.
"""
function fast_mesprit(hk::AbstractVector{<:AbstractMatrix{<:Number}}, dt::Real, eps::Real; L::Union{Int,Nothing}=nothing, proj::Bool=false)
    if iseven(length(hk))
        hk = hk[1:end-1]
        @warn "nsamples must be odd for Fast ESPRIT method, removing the last element"
    end
    gamm = fast_mesprit_sub(hk, eps; L=L)
    expon, coeff = solve_vandermonde(hk, gamm, dt)
    # if expon have negative real parts, output a warning
    if any(x -> real(x) < 0, expon)
        @warn "Some exponents have positive real parts."
    end
    return MatrixExponentials(expon, coeff)
end

"""
    fast_mesprit(hk::AbstractVector{<:AbstractMatrix{<:Number}}, dt::Real, M::Int; L::Union{Int,Nothing}=nothing) :: MatrixExponentials

Perform the Fast ESPRIT algorithm using discrete matrix data `hk` and the sampling interval `dt` for a given model order `M`.
"""
function fast_mesprit(hk::AbstractVector{<:AbstractMatrix{<:Number}}, dt::Real, M::Int; L::Union{Int,Nothing}=nothing, proj::Bool=false)
    if iseven(length(hk))
        hk = hk[1:end-1]
        @warn "nsamples must be odd for Fast ESPRIT method, removing the last element"
    end
    gamm = fast_mesprit_sub(hk, M; L=L)
    expon, coeff = solve_vandermonde(hk, gamm, dt)
    return MatrixExponentials(expon, coeff)
end

# Matrix-valued partial Lanczos bidiagonalization
function partial_lanczos_bidiagonalization_matrix(
    hk::AbstractVector{<:AbstractMatrix{<:Number}}, 
    eps_or_M::Union{Real,Int}
)
    N = length(hk)
    m, n = size(hk[1])
    vec_size = m * n
    
    # Set default L parameter (typically between N/3 and N/2)
    L = max(2, min(N ÷ 2, N ÷ 3))
    
    # Flatten matrices to vectors for Hankel construction
    vec_hk = [vec(matrix) for matrix in hk]
    
    # Construct the generalized Hankel matrix
    p = N - L  # number of rows per block
    H = Matrix{eltype(vec_hk[1])}(undef, vec_size * p, L + 1)
    
    for i in 1:p
        for j in 1:(L + 1)
            start_row = (i - 1) * vec_size + 1
            end_row = i * vec_size
            H[start_row:end_row, j] = vec_hk[i + j - 1]
        end
    end
    
    # Apply standard partial Lanczos bidiagonalization to the Hankel matrix
    if isa(eps_or_M, Real)
        # Tolerance-based
        svd_res = svd(H)
        sv = svd_res.S
        M = count(>(eps_or_M * sv[1]), sv)
        V = svd_res.V'
        return M, V[1:M, :]
    else
        # Model order specified
        M = eps_or_M
        svd_res = svd(H)
        V = svd_res.V'
        return V[1:M, :]
    end
end
