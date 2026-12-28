export TiltedASM
export TiltedASM!

"""
    TiltedASM(u, λ, Δx, Δy, T; expand=true, backend=:auto)

return a tilted diffraction field for a rotation matrix ``T`` by the tilted ASM (see Ref. 1, 2).
The matrix ``T`` maps source frequencies to the tilted plane. The x- and y-axes follow
increasing column and row indices, respectively. Only waves propagating forward
on both planes are retained. The square root of the Jacobian weights each
spectral component, so a tilted plane wave can change amplitude.

!!! note
    [Rotations.jl](https://github.com/JuliaGeometry/Rotations.jl) is helpful in generating rotation matrices.

> 1. [Kyoji Matsushima, Hagen Schimmel, and Frank Wyrowski, "Fast calculation method for optical diffraction on tilted planes by use of the angular spectrum of plane waves," J. Opt. Soc. Am. A **20**, 1755-1762 (2003)](https://doi.org/10.1364/JOSAA.20.001755)
> 2. [Kyoji Matsushima, "Formulation of the rotational transformation of wave fields and their application to digital holography," Appl. Opt. **47**, D110-D116 (2008)](https://doi.org/10.1364/AO.47.00D110)
"""
function TiltedASM(u, λ, Δx, Δy, T; expand=true, backend=:auto)
    return Propagate(TiltedASM, u, λ, Δx, Δy, T; expand, backend)
end

function Calculate(::typeof(TiltedASM), u, λ, Δx, Δy, T; expand)
    λ, Δx, Δy = CheckSampling(u, λ, Δx, Δy, expand)
    T isa Union{UniformScaling{<:Real}, AbstractMatrix{<:Real}} ||
        throw(ArgumentError("T must be a real rotation matrix or a uniform scaling"))
    T = T isa UniformScaling ? Matrix{Float64}(T, 3, 3) : Matrix{Float64}(T)
    size(T) == (3, 3) || throw(DimensionMismatch("Expected a 3×3 rotation matrix"))
    all(isfinite, T) && isapprox(T'*T, I; atol=1e-6, rtol=0) && det(T) > 0 ||
        throw(ArgumentError("T must be a proper rotation matrix"))

    N   = ifelse(expand, size(u).*2, size(u))
    ν   = Grid(u, fftfreq.(N, λ./[Δy, Δx]))                   # spatial frequencies normalized by 1/λ (DC corner)
    νy  = ν[1]
    νx  = ν[2]'
    νz  = @. √(max(1 - (νx^2 + νy^2), 0))
    ν̂z  = @. T[3,1]*νx + T[3,2]*νy + T[3,3]*νz
    δ   = 8eps(Float64)                                       # roundoff at grazing incidence
    W   = @. (νz > √δ) & (ν̂z > δ)                             # forward waves on both planes
    any(W) || return ZeroField(u)

    kx  = @. (T[1,1]*νx + T[1,2]*νy + T[1,3]*νz)*(Δx/λ)     # rotated frequencies including the carrier
    ky  = @. (T[2,1]*νx + T[2,2]*νy + T[2,3]*νz)*(Δy/λ)
    ũ   = PaddedField(u, N)
    û   = OutputField(u, N)
    fft!(ifftshift!(û, ũ))

    if all(W)
        kx, ky = vec(kx), vec(ky)
        νz, ν̂z = vec(νz), vec(ν̂z)
        û = vec(û)
    else
        kx, ky = kx[W], ky[W]
        νz, ν̂z = νz[W], ν̂z[W]
        û = û[W]
    end

    all(isfinite, kx) && all(isfinite, ky) ||
        throw(ArgumentError("Rotated frequencies must be finite"))

    @. kx = 2π*(kx - round(kx))                               # FINUFFT nodes in radians
    @. ky = 2π*(ky - round(ky))
    s   = 1/prod(N)                                           # inverse FFT normalization
    @. û = û*(s*√(ν̂z/νz))                                     # square root of the Jacobian
    tol = 1e-10
    v   = OutputField(u, size(u))
    NUFFT1!(ky, kx, û, +1, tol, v)

    return v
end

"""
    TiltedASM!(u, λ, Δx, Δy, T; expand=true, backend=:auto)

Same as TiltedASM, but operates in-place on `u`, which must be an array of complex floating-point numbers.
"""
function TiltedASM!(u, λ, Δx, Δy, T; expand=true, backend=:auto)
    CheckInPlace(u)

    return WriteField!(u, TiltedASM(u, λ, Δx, Δy, T; expand, backend))
end
