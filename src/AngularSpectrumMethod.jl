module AngularSpectrumMethod

using FFTW
import FINUFFT
using LinearAlgebra
using NDTools

function FiniteParameter(x, name)
    x isa Real && !(x isa Bool) || throw(ArgumentError("$name must be a real number"))
    x = Float64(x)
    isfinite(x) || throw(ArgumentError("$name must be finite"))

    return x
end

function CheckSampling(u, λ, Δx, Δy, expand)
    u isa AbstractMatrix{<:Number} && !isempty(u) ||
        throw(ArgumentError("The input field must be a nonempty numeric matrix"))
    Base.require_one_based_indexing(u)
    expand isa Bool || throw(ArgumentError("expand must be true or false"))
    λ  = FiniteParameter(λ, "λ")
    Δx = FiniteParameter(Δx, "Δx")
    Δy = FiniteParameter(Δy, "Δy")
    λ > 0 && Δx > 0 && Δy > 0 ||
        throw(ArgumentError("Wavelength and sampling intervals must be positive"))

    return λ, Δx, Δy
end

function CheckInPlace(u)
    u isa AbstractMatrix{<:Complex{<:AbstractFloat}} ||
        throw(ArgumentError("In-place propagation requires a complex floating-point matrix"))
end

# Suppress roundoff at the boundary between propagating and evanescent waves.
function LongitudinalFrequency(νz², λ)
    δ = 8eps(Float64)/λ^2
    return √(ifelse(abs(νz²) ≤ δ, 0.0, νz²) + 0im)
end

include("Backend.jl")
include("ASM.jl")
include("BandLimitedASM.jl")
include("ScalableASM.jl")
include("ScaledASM.jl")
include("ShiftedASM.jl")
include("TiltedASM.jl")

end
