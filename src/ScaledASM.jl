export ScaledASM
export ScaledASM!

"""
    ScaledASM(u, λ, Δx, Δy, z, R; expand=true, backend=:auto)

return scaled diffraction field according to the scale factor ``R`` by the scaled ASM (see Ref. 1).

> 1. [Tomoyoshi Shimobaba, Kyoji Matsushima, Takashi Kakue, Nobuyuki Masuda, and Tomoyoshi Ito, "Scaled angular spectrum method," Opt. Lett. **37**, 4128-4130 (2012)](https://doi.org/10.1364/OL.37.004128)
"""
function ScaledASM(u, λ, Δx, Δy, z, R; expand=true, backend=:auto)
    return Propagate(ScaledASM, u, λ, Δx, Δy, z, R; expand, backend)
end

function Calculate(::typeof(ScaledASM), u, λ, Δx, Δy, z, R; expand)
    λ, Δx, Δy = CheckSampling(u, λ, Δx, Δy, expand)
    z = FiniteParameter(z, "z")
    R = FiniteParameter(R, "R")
    iszero(R) && throw(ArgumentError("ScaledASM requires a nonzero scale factor R"))

    N   = ifelse(expand, size(u).*2, size(u))   # row and column directions are x- and y-axis, respectively
    Δ   = ifelse(abs(R) ≤ 1, [Δy, Δx], R.*[Δy, Δx])
    S   = ifelse(abs(R) ≤ 1, R, 1/R)            # scale factor
    f   = Grid(u, fftshift.(fftfreq.(N)))       # DFT sample frequencies (DC-centered)
    # FINUFFT uses radians. The first dimension (y) varies fastest in vec(u).
    θ   = 2π * Float64(S)
    ky, kx = ScaledNodes(u, f, θ, N)
    tol = 1e-10
    J   = ifelse(abs(R) ≤ 1, abs(R)/(N[1]*N[2]), 1/abs(R))                       # Jacobian for energy conservation
    νz  = @. LongitudinalFrequency(1/λ^2 - (f[1]/Δ[1])^2 - (f[2]'/Δ[2])^2, λ)    # spatial frequencies in the z-axis
    H   = @. exp(2π*im*z*real(νz))*exp(-2π*abs(z)*imag(νz))                      # transfer function
    û   = ComplexField(u, N)
    v = similar(û)

    if abs(R) ≤ 1   # scale down
        û = fftshift(fft(ifftshift(û)))
        @. û = û*H*J
        NUFFT2!(ky, kx, vec(v), +1, tol, û)
    else    # scale up
        NUFFT1!(ky, kx, vec(û), -1, tol, v)
        @. v = v*H*J
        v = fftshift(ifft(ifftshift(v)))
    end

    return CropField(v, size(u))
end

"""
    ScaledASM!(u, λ, Δx, Δy, z, R; expand=true, backend=:auto)

Same as ScaledASM, but operates in-place on `u`, which must be an array of complex floating-point numbers.
"""
function ScaledASM!(u, λ, Δx, Δy, z, R; expand=true, backend=:auto)
    CheckInPlace(u)

    return WriteField!(u, ScaledASM(u, λ, Δx, Δy, z, R; expand, backend))
end
