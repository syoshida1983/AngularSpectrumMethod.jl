export ASM
export ASM!

"""
    ASM(u, λ, Δx, Δy, z; expand=true, backend=:auto)

return diffracted field by the angular spectrum method (ASM).
Evanescent waves are not eliminated but attenuated as ``\\exp(-2{\\pi}wz)``.
Without attenuation, the total energy ``\\iint|u|^{2}\\mathrm{d}x\\mathrm{d}y`` is conserved.

# Arguments
- `u`: input field.
- `λ`: wavelength.
- `Δx`: sampling interval the in x-axis.
- `Δy`: sampling interval the in y-axis.
- `z`: diffraction distance.
- `expand=true`: if true (default), perform 4× expansion and zero padding for aliasing suppression.
- `backend=:auto`: select `:cpu` or `:gpu` automatically. See [`ASMBackend`](@ref).

!!! note
    The x-axis is the horizontal direction, and the y-axis is the vertical.
"""
function ASM(u, λ, Δx, Δy, z; expand=true, backend=:auto)
    return Propagate(ASM, u, λ, Δx, Δy, z; expand, backend)
end

function Calculate(::typeof(ASM), u, λ, Δx, Δy, z; expand)
    λ, Δx, Δy = CheckSampling(u, λ, Δx, Δy, expand)
    z = FiniteParameter(z, "z")

    N   = ifelse(expand, size(u).*2, size(u))                     # row and column directions are x- and y-axis, respectively
    ν   = Grid(u, fftfreq.(N, inv.([Δy, Δx])))                    # spatial frequencies (DC corner)
    νz  = @. LongitudinalFrequency(1/λ^2 - ν[1]^2 - ν[2]'^2, λ)   # spatial frequencies in the z-axis
    H   = @. exp(2π*im*z*real(νz))*exp(-2π*abs(z)*imag(νz))       # transfer function
    ũ   = PaddedField(u, N)
    û   = fftshift(ifft(fft(ifftshift(ũ)).*H))

    return CropField(û, size(u))
end

"""
    ASM!(u, λ, Δx, Δy, z; expand=true, backend=:auto)

Same as ASM, but operates in-place on `u`, which must be an array of complex floating-point numbers.
"""
function ASM!(u, λ, Δx, Δy, z; expand=true, backend=:auto)
    CheckInPlace(u)

    return WriteField!(u, ASM(u, λ, Δx, Δy, z; expand, backend))
end
