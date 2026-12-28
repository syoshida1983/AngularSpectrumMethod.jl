export ASMBackend

# CPU defaults. Package extensions specialise the CUDA methods.
GPUReady(::Val) = false
GPURoom(::Val, n, nonuniform) = false
GPUTransform(::Val) = false
RequiresNUFFT(f) = f === ScaledASM || f === ScaledASM! || f === TiltedASM || f === TiltedASM!
GPUInput(u) = false

function GPUField end
function GPUResult end

"""
    ASMBackend(f, u; backend=:auto, expand=true)

Return `:cpu` or `:gpu` for propagation function `f` and input field `u`.
Load CUDA for GPU execution and NonuniformFFTs for ScaledASM and TiltedASM on the GPU.
With `backend=:auto`, a supported GPU array stays on the GPU. For CPU arrays,
the choice also depends on the padded field size, free GPU memory and GPU usage.
Specify `backend=:cpu` or `backend=:gpu` to select the device explicitly.
An unavailable GPU raises an error when explicitly requested.
"""
function ASMBackend(f, u; backend=:auto, expand=true)
    backend isa Symbol && backend in (:cpu, :gpu, :auto) ||
        throw(ArgumentError("backend must be :cpu, :gpu or :auto"))
    expand isa Bool || throw(ArgumentError("expand must be true or false"))
    backend === :cpu && return :cpu

    host = backend === :auto && !GPUInput(u)
    n    = length(u)*(expand ? 4 : 1)
    host && n < 512^2 && return :cpu

    if !GPUReady(Val(:cuda))
        backend === :gpu && throw(ArgumentError("A functional CUDA backend is required"))
        return :cpu
    end
    if RequiresNUFFT(f) && !GPUTransform(Val(:cuda))
        backend === :gpu && throw(ArgumentError("Load NonuniformFFTs for this GPU method"))
        return :cpu
    end
    host && !GPURoom(Val(:cuda), n, RequiresNUFFT(f)) && return :cpu

    return :gpu
end

function Propagate(f, u, args...; expand, backend)
    u isa AbstractMatrix{<:Number} && !isempty(u) ||
        throw(ArgumentError("The input field must be a nonempty numeric matrix"))
    Base.require_one_based_indexing(u)

    device = ASMBackend(f, u; expand, backend)
    if device === :gpu
        v = Calculate(f, GPUField(Val(:cuda), u), args...; expand)
        return GPUInput(u) ? v : Array(v)
    elseif GPUInput(u)
        v = Calculate(f, Array(u), args...; expand)
        return GPUResult(Val(:cuda), v)
    end

    return Calculate(f, u, args...; expand)
end

function WriteField!(u, v)
    u[:,:] = v

    return u
end

Grid(u, axes) = axes
PaddedField(u, N) = select_region_view(convert(Matrix, u), new_size=N)
ComplexField(u, N) = convert(Matrix{ComplexF64}, PaddedField(u, N))
CropField(u, N) = select_region(u, new_size=N)
OutputField(u, N) = Matrix{ComplexF64}(undef, N)
ZeroField(u) = zeros(ComplexF64, size(u))

function NUFFT1!(ky, kx, c, sign, tol, v)
    return FINUFFT.nufft2d1!(ky, kx, c, sign, tol, v; modeord=0, nthreads=Threads.nthreads())
end

function NUFFT2!(ky, kx, c, sign, tol, v)
    return FINUFFT.nufft2d2!(ky, kx, c, sign, tol, v; modeord=0, nthreads=Threads.nthreads())
end

function ScaledNodes(u, f, θ, N)
    ky = repeat(θ .* f[1], N[2])
    kx = repeat(θ .* f[2], inner=N[1])

    return ky, kx
end
