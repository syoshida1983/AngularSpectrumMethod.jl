module AngularSpectrumMethodCUDAExt

import AngularSpectrumMethod as A
import CUDA
using FFTW

const checked = Dict{Int, Bool}()
const probe_lock = ReentrantLock()

function Probe()
    try
        a = CUDA.CuArray(ones(ComplexF64, 8, 8))
        b = ifft(fft(fftshift(a)) .* a)
        maximum(abs.(Array(b) .- 1)) < 1e-10 || error("GPU FFT self-test failed")
        return true
    catch err
        err isa InterruptException && rethrow()
        @warn "CUDA self-test failed. Automatic mode will use the CPU." exception=err
        return false
    end
end

function A.GPUReady(::Val{:cuda})
    CUDA.functional() || return false
    id = CUDA.deviceid(CUDA.device())

    return lock(probe_lock) do
        get!(Probe, checked, id)
    end
end

# Heuristics for host inputs only. Leave space for FFT work buffers.
function A.GPURoom(::Val{:cuda}, n, nonuniform)
    bytes = nonuniform ? 512 : 256
    n > CUDA.available_memory() ÷ (2*bytes) && return false

    try
        if CUDA.has_nvml()
            dev = CUDA.NVML.Device(CUDA.uuid(CUDA.device()))
            n > CUDA.NVML.memory_info(dev).free ÷ (2*bytes) && return false
            CUDA.NVML.utilization_rates(dev).compute ≥ 0.90 && return false
        end
    catch err
        err isa InterruptException && rethrow()
        @debug "GPU usage is unavailable" exception=err
    end

    return true
end

A.GPUInput(u::CUDA.AnyCuMatrix) = true
A.GPUField(::Val{:cuda}, u::CUDA.CuMatrix{ComplexF64}) = u
A.GPUField(::Val{:cuda}, u::CUDA.AnyCuMatrix) = ComplexF64.(u)
A.GPUField(::Val{:cuda}, u) = CUDA.CuArray{ComplexF64}(convert(Matrix, u))
A.GPUResult(::Val{:cuda}, v) = CUDA.CuArray(v)

A.OutputField(u::CUDA.CuMatrix, N) = similar(u, ComplexF64, N)
A.ZeroField(u::CUDA.CuMatrix) = CUDA.zeros(ComplexF64, size(u))
A.Grid(u::CUDA.CuMatrix, axes) = map(x -> CUDA.CuArray(collect(x)), axes)

function A.WriteField!(u::CUDA.AnyCuMatrix, v)
    u .= v

    return u
end

# Center DC at div(n,2)+1 for both odd and even axes.
function CenterRange(n, m)
    i = n÷2 - m÷2 + 1
    return i:i+m-1
end

function A.PaddedField(u::CUDA.CuMatrix, N)
    size(u) == N && return u
    v = CUDA.zeros(ComplexF64, N)
    rows, cols = CenterRange.(N, size(u))
    @views v[rows,cols] .= u

    return v
end

A.ComplexField(u::CUDA.CuMatrix, N) = A.PaddedField(u, N)

function A.CropField(u::CUDA.CuMatrix, N)
    size(u) == N && return u
    rows, cols = CenterRange.(size(u), N)

    return u[rows,cols]
end

function A.ScaledNodes(u::CUDA.CuMatrix, f, θ, N)
    ky = @. θ*f[1] + 0.0*f[2]'
    kx = @. θ*f[2]' + 0.0*f[1]

    return vec(ky), vec(kx)
end

end
