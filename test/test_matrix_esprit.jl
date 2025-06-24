# Test matrix-valued ESPRIT implementation
using ExpFit
using LinearAlgebra

# Create test data: matrix-valued exponential decay
function test_matrix_esprit()
    # Parameters
    dt = 0.1
    t_end = 5.0
    times = 0:dt:t_end
    
    # True parameters
    λ1 = 0.5 - 1.0im
    λ2 = 1.0 - 0.5im
    
    # Matrix coefficients
    C1 = [1.0 0.5; 0.3 1.2]
    C2 = [0.8 -0.2; 0.1 0.9]
    
    # Generate synthetic matrix-valued data
    hk = [C1 * exp(-λ1 * t) + C2 * exp(-λ2 * t) for t in times]
    
    # Apply matrix ESPRIT with tolerance
    eps = 1e-8
    result = fast_mesprit(hk, dt, eps; L=nothing)
    
    println("Original exponents: ", [λ1, λ2])
    println("Estimated exponents: ", result.expon)
    println("Original coefficients:")
    println("C1 = ", C1)
    println("C2 = ", C2)
    println("Estimated coefficients:")
    for (i, coeff) in enumerate(result.coeff)
        println("C$i = ", coeff)
    end
    
    # Test reconstruction
    t_test = 2.5
    original_val = C1 * exp(-λ1 * t_test) + C2 * exp(-λ2 * t_test)
    reconstructed_val = result(t_test)
    
    println("Original value at t=$t_test: ", original_val)
    println("Reconstructed value at t=$t_test: ", reconstructed_val)
    println("Reconstruction error: ", norm(original_val - reconstructed_val))
    return result
end

# Run the test
if @isdefined ExpFit
    result = test_matrix_esprit()
else
    println("Please run this in the ExpFit environment")
end
