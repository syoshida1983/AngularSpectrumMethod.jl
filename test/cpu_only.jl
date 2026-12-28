using Test
include("../examples/auto.jl")

@testset "CPU fallback without CUDA" begin
    u = ones(ComplexF64, 257, 256)
    for f in (ASM, BandLimitedASM, ShiftedASM, ScalableASM, ScaledASM, TiltedASM)
        @test ASMBackend(f, u) === :cpu
        @test_throws ArgumentError ASMBackend(f, u; backend=:gpu)
    end
    @test_throws ArgumentError ASM(u, 1.0, 1.0, 1.0, 0.0; backend=:gpu)
    @test_throws ArgumentError ASM(u, 1.0, 1.0, 1.0, 0.0; backend=:invalid)
    @test ASM(u, 1.0, 1.0, 1.0, 0.0) ≈ u
end
