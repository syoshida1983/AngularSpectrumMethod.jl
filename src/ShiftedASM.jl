export ShiftedASM
export ShiftedASM!

"""
    ShiftedASM(u, λ, Δx, Δy, z, x₀, y₀; expand=true, backend=:auto)

return shifted diffraction field with the shift distance ``x_{0}`` and ``y_{0}`` by the shifted ASM (see Ref. 1).
For nonzero distances, both phase-gradient bounds limit the propagating spectrum.
At zero distance, the translation is periodic for `expand=false`. With padding,
the translated field is zero if the two windows do not overlap.

> 1. [Kyoji Matsushima, "Shifted angular spectrum method for off-axis numerical propagation," Opt. Express **18**, 18453-18463 (2010)](https://doi.org/10.1364/OE.18.018453)
"""
function ShiftedASM(u, λ, Δx, Δy, z, x₀, y₀; expand=true, backend=:auto)
    return Propagate(ShiftedASM, u, λ, Δx, Δy, z, x₀, y₀; expand, backend)
end

function Calculate(::typeof(ShiftedASM), u, λ, Δx, Δy, z, x₀, y₀; expand)
    λ, Δx, Δy = CheckSampling(u, λ, Δx, Δy, expand)
    z  = FiniteParameter(z, "z")
    x₀ = FiniteParameter(x₀, "x₀")
    y₀ = FiniteParameter(y₀, "y₀")

    if !iszero(z) && iszero(x₀) && iszero(y₀)
        return Calculate(BandLimitedASM, u, λ, Δx, Δy, z; expand)
    end

    N   = ifelse(expand, size(u).*2, size(u))
    r₀  = [y₀, x₀]
    S   = N.*[Δy, Δx]./2                             # half-widths of the computational window
    ν   = Grid(u, fftfreq.(N, inv.([Δy, Δx])))       # spatial frequencies (DC corner)

    if iszero(z)   # pure translation, periodic without padding
        expand && any(abs.(r₀) .≥ S) && return ZeroField(u)
        r₀  = rem.(r₀, 2S)
        H   = @. exp(2π*im*(r₀[1]*ν[1] + r₀[2]*ν[2]'))
    else
        νz  = @. real(LongitudinalFrequency(1/λ^2 - ν[1]^2 - ν[2]'^2, λ))
        W   = @. (νz > 0) & (abs(r₀[1]*νz - z*ν[1]) ≤ S[1]*νz) &
                 (abs(r₀[2]*νz - z*ν[2]') ≤ S[2]*νz)   # both phase-gradient bounds
        H   = @. exp(2π*im*(r₀[1]*ν[1] + r₀[2]*ν[2]' + z*νz))*W
    end

    ũ   = PaddedField(u, N)
    û   = fftshift(ifft(fft(ifftshift(ũ)).*H))

    return CropField(û, size(u))
end

"""
    ShiftedASM!(u, λ, Δx, Δy, z, x₀, y₀; expand=true, backend=:auto)

Same as ShiftedASM, but operates in-place on `u`, which must be an array of complex floating-point numbers.
"""
function ShiftedASM!(u, λ, Δx, Δy, z, x₀, y₀; expand=true, backend=:auto)
    CheckInPlace(u)

    return WriteField!(u, ShiftedASM(u, λ, Δx, Δy, z, x₀, y₀; expand, backend))
end
