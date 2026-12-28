using AngularSpectrumMethod
using CUDA
using LinearAlgebra
using Random
using Test

CUDA.functional(true) || error("A working CUDA environment is required")
CUDA.allowscalar(false)
Random.seed!(206)

const A = AngularSpectrumMethod

ry_gpu(θ) = [cos(θ) 0 sin(θ); 0 1 0; -sin(θ) 0 cos(θ)]
rel_gpu(x, ref) = norm(Array(x) - ref) / max(norm(ref), eps(Float64))

@testset "CUDA only" begin
    u = CUDA.ones(ComplexF64, 16, 17)
    @test ASMBackend(ASM, u) === :gpu
    @test ASMBackend(ASM, Array(u)) === :cpu
    @test ASMBackend(ASM, Array(u); backend=:gpu) === :gpu
    @test ASMBackend(ASM, u; backend=:cpu) === :cpu
    @test_throws ArgumentError ASMBackend(ASM, u; backend=:other)
    @test_throws ArgumentError ASMBackend(ASM, u; expand=1)
    @test rel_gpu(ASM(u, 1.0, 1.0, 1.0, 0.0; backend=:cpu), Array(u)) < 1e-12
    if isnothing(Base.get_extension(A, :AngularSpectrumMethodNUFFTExt))
        for f in (ScaledASM, ScaledASM!, TiltedASM, TiltedASM!)
            @test ASMBackend(f, u) === :cpu
            @test_throws ArgumentError ASMBackend(f, u; backend=:gpu)
        end
        @test ScaledASM(u, 1.0, 1.0, 1.0, 0.0, 1.0) isa CuMatrix
    end
end
flush(stdout)

include("../examples/auto.jl")
isnothing(Base.get_extension(A, :AngularSpectrumMethodNUFFTExt)) && error("Load NonuniformFFTs")

function check_gpu(f, g, u, args, expand)
    ref = f(u, args...; expand, backend=:cpu)
    v = f(u, args...; expand, backend=:gpu)
    @test v isa Matrix
    @test size(v) == size(u)
    @test rel_gpu(v, ref) < 1e-8
    a = copy(u)
    @test g(a, args...; expand, backend=:gpu) === a
    @test rel_gpu(a, ref) < 1e-8
    d = CuArray(u)
    @test ASMBackend(f, d; expand) === :gpu
    @test ASMBackend(g, d; expand) === :gpu
    w = f(d, args...; expand)
    @test w isa CuMatrix
    @test Array(d) == u
    @test rel_gpu(w, ref) < 1e-8
    @test g(d, args...; expand) === d
    @test rel_gpu(d, ref) < 1e-8
    println(f, " ", size(u), " expand=", expand, " error=", rel_gpu(v, ref))
    flush(stdout)
end

@testset "CPU and CUDA" begin
    for (shape, expand) in (((17, 18), true), ((18, 17), false))
        u = randn(ComplexF64, shape)
        p = (1.0, 0.92, 1.0, 42.0)
        for (f, g, args) in (
            (ASM, ASM!, p),
            (BandLimitedASM, BandLimitedASM!, p),
            (ShiftedASM, ShiftedASM!, (p..., 0.45, -1.0)),
            (ScalableASM, ScalableASM!, p),
            (ScaledASM, ScaledASM!, (p..., 0.8)),
            (ScaledASM, ScaledASM!, (p..., 2.0)),
            (TiltedASM, TiltedASM!, (p[1:3]..., ry_gpu(0.27))))
            @testset "$f $shape" begin
                check_gpu(f, g, u, args, expand)
            end
        end
    end
end

@testset "Additional cases" begin
    for (f, args, shape, expand) in (
        (ASM, (1.0, 0.25, 0.32, -3.0), (32, 25), true),
        (BandLimitedASM, (1.0, 0.23, 0.3, -2.0), (32, 33), false),
        (ShiftedASM, (1.0, 1.0, 1.0, 0.0, 1.25, -1.0), (16, 15), true),
        (ShiftedASM, (1.0, 1.0, 1.0, 0.0, 40.0, 0.0), (16, 15), true),
        (ShiftedASM, (1.0, 1.0, 1.0, -30.0, 0.0, 0.0), (16, 15), true),
        (ScalableASM, (1.0, 2.0, 2.0, -65.0), (16, 15), true),
        (ScaledASM, (1.0, 1.0, 1.0, 2.0, -0.8), (3, 5), false),
        (ScaledASM, (1.0, 1.0, 1.0, 2.0, -2.0), (3, 5), false),
        (TiltedASM, (1.0, 0.4, 0.35, ry_gpu(0.6)), (32, 31), true),
        (TiltedASM, (1.0, 1.0, 1.0, I), (3, 5), false),
        (TiltedASM, (1.0, 1.0, 1.0, ry_gpu(π)), (16, 15), true))
        u = randn(ComplexF64, shape)
        ref = f(u, args...; expand, backend=:cpu)
        v = f(u, args...; expand, backend=:gpu)
        println(f, " ", shape, " expand=", expand, " error=", rel_gpu(v, ref))
        flush(stdout)
        @test rel_gpu(v, ref) < 1e-8
    end
    u = randn(ComplexF32, 15, 16)
    d = CuArray(u)
    ref = ASM(u, 1.0, 1.0, 1.0, 13.0; backend=:cpu)
    @test ASM!(d, 1.0, 1.0, 1.0, 13.0) === d
    @test rel_gpu(d, ref) < 1e-5
    @test !A.GPURoom(Val(:cuda), typemax(Int), false)
    @test !A.GPURoom(Val(:cuda), typemax(Int), true)
    for f in (ASM, ScaledASM, TiltedASM)
        v = ones(ComplexF64, 256, 256)
        @test ASMBackend(f, v; expand=false) === :cpu
        println(f, " host 256 × 256 -> ", ASMBackend(f, v))
    end
end

@testset "Optical parameters in SI units" begin
    u = randn(ComplexF64, 96, 128)
    p = (532e-9, 6.4e-6, 5.5e-6, 0.04)
    for (f, args) in ((ASM, p), (BandLimitedASM, p), (ShiftedASM, (p..., 0.2e-3, -0.1e-3)),
                      (ScalableASM, p), (ScaledASM, (p..., 0.7)), (ScaledASM, (p..., 1.5)),
                      (TiltedASM, (p[1:3]..., ry_gpu(π/18))))
        ref = f(u, args...; backend=:cpu)
        v = f(u, args...; backend=:gpu)
        println(f, " SI error=", rel_gpu(v, ref))
        @test rel_gpu(v, ref) < 1e-8
    end
end
