export ScalableASM
export ScalableASM!

"""
    ScalableASM(u, λ, Δx, Δy, z; expand=true, backend=:auto)

return automatically scaled diffraction field by the scalable ASM (see Ref. 1).
The sampling interval in the destination plane ``\\Delta_{d}`` is ``\\Delta_{d}=\\dfrac{\\lambda z}{pN\\Delta_{s}}``,
where ``\\Delta_{s}`` is the sampling interval in the source plane, ``N`` is the number of pixels in the source or destination plane, and ``p=2`` is the padding factor.
If the diffraction distance ``z`` is negative, backpropagation is performed,
i.e. diffracting at positive ``z`` and then diffracting at negative ``z``, the field returns to its original state.

> 1. [Rainer Heintzmann, Lars Loetgering, and Felix Wechsler, "Scalable angular spectrum propagation," Optica **10**, 1407-1416 (2023)](https://doi.org/10.1364/OPTICA.497809)
"""
function ScalableASM(u, λ, Δx, Δy, z; expand=true, backend=:auto)
    return Propagate(ScalableASM, u, λ, Δx, Δy, z; expand, backend)
end

function Calculate(::typeof(ScalableASM), u, λ, Δx, Δy, z; expand)
    λ, Δx, Δy = CheckSampling(u, λ, Δx, Δy, expand)
    z = FiniteParameter(z, "z")
    iszero(z) && throw(ArgumentError("ScalableASM requires a nonzero propagation distance"))

    Δ = [Δy, Δx]
    N = expand ? 2 .* size(u) : size(u)             # row and column directions are x- and y-axis, respectively
    Δs = z > 0 ? Δ : (λ * abs(z)) ./ (N .* Δ)
    L = Δs.*size(u)
    R = Δs./λ
    zₗᵢₘᵢₜ  = @. L*inv(abs(inv(4R) - inv(√(16R^2 + 2))))
    zₘᵢₙ   = (N .* Δs) .* R
    reduce(|, abs(z) .≥ zₗᵢₘᵢₜ) && @warn "Propagated field might be affected by vignetting"
    reduce(|, abs(z) .< zₘᵢₙ) && @warn "Magnification might be less than one"

    Lₚ  = N.*Δs                                     # computational domain sizes
    ν   = Grid(u, fftfreq.(N, inv.(Δs)))            # spatial frequencies (DC corner)
    ν²  = @. ν[1]^2 + ν[2]'^2
    νz  = @. LongitudinalFrequency(1/λ^2 - ν², λ)   # spatial frequencies in the z-axis
    H   = @. exp(2π*im*z*(real(νz) - (1/λ - λ*ν²/2)))*exp(-2π*abs(z)*imag(νz))                      # transfer function
    W   = @. (abs(ν[1]*(1 - λ*νz)) ≤ abs(Lₚ[1]/(2z))*abs(νz)) &
             (abs(ν[2]'*(1 - λ*νz)) ≤ abs(Lₚ[2]/(2z))*abs(νz))     # window function
    r₁  = Grid(u, fftfreq.(N, N.*Δ))                # coordinates in the source plane
    r₂  = Grid(u, fftfreq.(N, λ*z*inv.(Δ)))         # coordinates in the destination plane
    Q₁  = @. exp(π*im/(λ*z)*(r₁[1]^2 + r₁[2]'^2))   # Fresnel kernel in the source plane
    Q₂  = @. exp(2π*im*z/λ)*exp(π*im/(λ*z)*(r₂[1]^2 + r₂[2]'^2))
    û   = ComplexField(u, N)

    if ~signbit(z)  # forward
        û = ifft(fft(ifftshift(û)).*H.*W)
        û = fftshift(Q₂.*fft(Q₁.*û))/(im*√length(û))
    else            # backward
        û = Q₂.*conj(fft(conj(Q₁.*ifftshift(û))))/(-im*√length(û))
        û = fftshift(ifft(fft(û).*H.*W))
    end

    return CropField(û, size(u))
end

"""
    ScalableASM!(u, λ, Δx, Δy, z; expand=true, backend=:auto)

Same as ScalableASM, but operates in-place on `u`, which must be an array of complex floating-point numbers.
"""
function ScalableASM!(u, λ, Δx, Δy, z; expand=true, backend=:auto)
    CheckInPlace(u)

    return WriteField!(u, ScalableASM(u, λ, Δx, Δy, z; expand, backend))
end
