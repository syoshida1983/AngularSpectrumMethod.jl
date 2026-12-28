export BandLimitedASM
export BandLimitedASM!

"""
    BandLimitedASM(u, λ, Δx, Δy, z; expand=true, backend=:auto)

return diffracted field by the band-limited ASM (see Ref. 1).

> 1. [Kyoji Matsushima and Tomoyoshi Shimobaba, "Band-Limited Angular Spectrum Method for Numerical Simulation of Free-Space Propagation in Far and Near Fields," Opt. Express **17**, 19662-19673 (2009)](https://doi.org/10.1364/OE.17.019662)
"""
function BandLimitedASM(u, λ, Δx, Δy, z; expand=true, backend=:auto)
    return Propagate(BandLimitedASM, u, λ, Δx, Δy, z; expand, backend)
end

function Calculate(::typeof(BandLimitedASM), u, λ, Δx, Δy, z; expand)
    λ, Δx, Δy = CheckSampling(u, λ, Δx, Δy, expand)
    z = FiniteParameter(z, "z")

    N   = ifelse(expand, size(u).*2, size(u))                           # row and column directions are x- and y-axis, respectively
    ν   = Grid(u, fftfreq.(N, inv.([Δy, Δx])))                          # spatial frequencies (DC corner)
    νz  = @. LongitudinalFrequency(1/λ^2 - ν[1]^2 - ν[2]'^2, λ)         # spatial frequencies in the z-axis
    Δν  = inv.(N.*[Δy, Δx])                                             # sampling interval
    νₗᵢₘᵢₜ  = @. 1/(λ*√((2Δν*z)^2 + 1))                                 # bandwidth limit
    H   = @. exp(2π*im*z*real(νz))*exp(-2π*abs(z)*imag(νz))             # transfer function
    W   = @. ((ν[1]/νₗᵢₘᵢₜ[1])^2 + (λ*ν[2]')^2 ≤ 1) &
             ((λ*ν[1])^2 + (ν[2]'/νₗᵢₘᵢₜ[2])^2 ≤ 1)                     # window function
    ũ   = PaddedField(u, N)
    û   = fftshift(ifft(fft(ifftshift(ũ)).*H.*W))

    return CropField(û, size(u))
end

"""
    BandLimitedASM!(u, λ, Δx, Δy, z; expand=true, backend=:auto)

Same as BandLimitedASM, but operates in-place on `u`, which must be an array of complex floating-point numbers.
"""
function BandLimitedASM!(u, λ, Δx, Δy, z; expand=true, backend=:auto)
    CheckInPlace(u)

    return WriteField!(u, BandLimitedASM(u, λ, Δx, Δy, z; expand, backend))
end
