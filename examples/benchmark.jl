include("auto.jl")
using FFTW
using LinearAlgebra
using Random

CUDA.allowscalar(false)
Random.seed!(301)

function measures(f, u, args, backend)
    v = f(u, args...; backend)
    CUDA.synchronize()
    times = Float64[]

    for i in 1:5
        elapsed = @elapsed begin
            f(u, args...; backend)
            CUDA.synchronize()
        end
        push!(times, elapsed*1000)
    end

    return v, sort!(times)[3]
end

function benchmark(n)
    u = randn(ComplexF64, n, n)
    z = 3.0*n
    p = (1.0, 0.92, 1.0, z)
    T = [cos(0.27) 0 sin(0.27); 0 1 0; -sin(0.27) 0 cos(0.27)]

    for (f, args) in ((ASM, p), (BandLimitedASM, p), (ShiftedASM, (p..., 0.45, 1.0)),
                      (ScalableASM, p), (ScaledASM, (p..., 0.8)), (ScaledASM, (p..., 2.0)),
                      (TiltedASM, (p[1:3]..., T)))
        a, cpu = measures(f, u, args, :cpu)
        b, gpu = measures(f, u, args, :gpu)
        R = f === ScaledASM ? args[5] : "-"
        println(n, " ", f, " ", R, " ", round(cpu; digits=3), " ", round(gpu; digits=3),
                " ", norm(b-a)/norm(a))
        flush(stdout)
        GC.gc(false)
    end
end

println("Julia ", VERSION, ", Julia threads ", Threads.nthreads(), ", FFTW threads ",
        FFTW.get_num_threads(), ", ", CUDA.name(CUDA.device()))
println("size method scale CPU_ms GPU_ms relative_l2")
for n in (64, 256, 512)
    benchmark(n)
end
