using AngularSpectrumMethod
using LinearAlgebra
using Test

rx(a) = [1.0 0 0; 0 cos(a) -sin(a); 0 sin(a) cos(a)]
ry(a) = [cos(a) 0 sin(a); 0 1 0; -sin(a) 0 cos(a)]
rz(a) = [cos(a) -sin(a) 0; sin(a) cos(a) 0; 0 0 1]
centered(n) = -(n÷2):((n-1)÷2)
relerr(a, b) = norm(a-b)/norm(b)

@testset "TiltedASM: orientation and normalization" begin
    dc = ones(ComplexF64, 32, 32)
    for d in (1.0, 0.50, 0.25)
        v = TiltedASM(dc, 1.0, d, d, I; expand=false)
        @test relerr(v, dc) < 1e-8
    end
    @test all(isfinite, TiltedASM(dc, 1.0, 0.75, 0.75, ry(π/12)))
    @test iszero(TiltedASM(dc, 1.0, 1.0, 1.0, ry(π); expand=false))
    @test norm(TiltedASM(dc, 1.0, 1.0, 1.0, ry(2π/3); expand=false)) < 1e-8
    @test norm(TiltedASM(dc, 1.0, 1.0, 1.0, ry(π/2); expand=false)) < 1e-8
    tangent = [cispi(2*j*49/128) for i in 1:8, j in centered(128)]
    @test norm(TiltedASM(tangent, 1.0, 49/128, 1.0, ry(-π/6); expand=false)) < 1e-8
    @test norm(TiltedASM([(-1.0)^j for i in 1:16, j in 1:16], 1.0, 0.25, 0.25, I; expand=false)) < 1e-8

    for (T, kx, ky) in ((ry(-asin(1/8)), 4, 0), (rx(asin(1/8)), 0, 4),
                      (ry(-0.17)*rx(0.23), -3, 2), (rz(π/2), 2, -1))
        g = [cispi(2*(kx*j + ky*i)/32) for i in centered(32), j in centered(32)]
        a, b, _ = T*[kx/32, ky/32, √(1 - (kx/32)^2 - (ky/32)^2)]
        v = TiltedASM(g, 1.0, 1.0, 1.0, T; expand=false)
        @test abs(v[17, 17]) > 0.1
        @test v[17, 18]/v[17, 17] ≈ cispi(2a) atol=1e-8
        @test v[18, 17]/v[17, 17] ≈ cispi(2b) atol=1e-8
    end

    for n in ((15, 16), (14, 19), (15, 17)), ex in (true, false)
        u = [complex(sin(i+2j), cos(3i-j)) for i in 1:n[1], j in 1:n[2]]
        @test relerr(TiltedASM(u, 1.0, 1.1, 1.2, I; expand=ex), u) < 1e-8
    end

    u = ComplexF32.(dc)
    t = Float32.(ry(0.25))
    v = TiltedASM(u, 1f0, 1f0, 1f0, t)
    @test u == dc
    @test TiltedASM!(u, 1f0, 1f0, 1f0, t) === u
    @test relerr(u, v) < 1e-6

    @test_throws MethodError TiltedASM(dc, 1.0, 1.0, 1.0, I; weight=false)
    @test_throws MethodError TiltedASM!(dc, 1.0, 1.0, 1.0, I; weight=true)
    @test_throws ArgumentError TiltedASM(dc, 0.0, 1.0, 1.0, I)
    @test_throws ArgumentError TiltedASM(dc, 1.0, 1.0, 1.0, -I)
    @test_throws ArgumentError TiltedASM(dc, 1.0, 1.0, 1.0, 2I)
    @test_throws DimensionMismatch TiltedASM(dc, 1.0, 1.0, 1.0, ones(2, 2))
end

# Independent centered DFT and synthesis. Use the explicit 2×2 derivative
# determinant as the reference, without FFTs, NUFFTs or periodic wrapping.
function direct_rotated(u, λ, Δx, Δy, T, expand)
    ny, nx = size(u)
    my, mx = ifelse(expand, size(u).*2, size(u))
    v = zeros(ComplexF64, ny, nx)
    for k in centered(mx), l in centered(my)
        a, b = k/(mx*Δx), l/(my*Δy)
        q = 1/λ^2 - a^2 - b^2
        q > 0 || continue
        z = √(q)
        ax, ay, az = T*[a, b, z]
        az > 0 || continue
        J = det(T[1:2,:]*[1.0 0; 0 1; -a/z -b/z])
        F = sum(u[i, j]*cispi(-2*(k*x/mx + l*y/my))
                for (i, y) in enumerate(centered(ny)), (j, x) in enumerate(centered(nx)))
        for (i, y) in enumerate(centered(ny)), (j, x) in enumerate(centered(nx))
            v[i, j] += F*√(J)*cispi(2*(ax*x*Δx + ay*y*Δy))/(mx*my)
        end
    end

    return v
end

@testset "TiltedASM: local density and centered crop" begin
    for (ny, nx) in ((5, 8), (6, 5)), ex in (false, true),
        T in (ry(0.22), rz(0.19)*rx(-0.51)*ry(0.24), ry(0.91))
        u = [complex(sin(i+j^2), cos(2i-j)) for i in 1:ny, j in 1:nx]
        p = (0.79, 0.51, 0.42, T)
        @test relerr(TiltedASM(u, p...; expand=ex), direct_rotated(u, p..., ex)) < 1e-8
    end

    dc = ones(ComplexF64, 31, 36)
    for a in (0.15, π/4, π/3)
        v = TiltedASM(dc, 1.0, 1.0, 1.0, ry(a); expand=false)
        @test maximum(abs.(abs.(v) .- √(cos(a)))) < 1e-8
    end

    u = [exp(-(x^2+y^2)/72) for y in centered(96), x in centered(96)]
    v = TiltedASM(u, 1.0, 1.0, 1.0, ry(π/6))
    @test abs(sum(abs2, v)/sum(abs2, u) - 1) < 1e-6
end

@testset "Propagation: arguments and in-place updates" begin
    u = [1.0 0.0]
    @test_throws ArgumentError ASM!(u, 1.0, 0.625, 1.0, 1.25; expand=false)
    @test u == [1.0 0.0]
    @test_throws ArgumentError ASM(u, 1.0, 0.0, 1.0, 1.0)
    @test_throws ArgumentError BandLimitedASM(u, 1.0, 1.0, 1.0, NaN)
    @test_throws ArgumentError ScalableASM(u, 1.0, 1.0, 1.0, 0.0)
    @test_throws ArgumentError ScaledASM(u, 1.0, 1.0, 1.0, 1.0, Inf)
    @test_throws ArgumentError ShiftedASM(u, 1.0, 1.0, 1.0, 1.0, NaN, 0.0)
    @test_throws ArgumentError TiltedASM(u, 1.0, 1.0, 1.0, I; expand=1)

    for (f, args) in ((ASM!, ()), (BandLimitedASM!, ()), (ScalableASM!, ()),
                      (ScaledASM!, (1.0,)), (ShiftedASM!, (1.0, 0.0)))
        v = ones(ComplexF32, 8, 8)
        @test f(v, 1.0, 1.0, 1.0, 16.0, args...; expand=false) === v
    end
end

@testset "Propagation: precision and grazing incidence" begin
    u = ones(ComplexF64, 16, 16)
    p = (532f-9, 6.4f-6, 6.4f-6, 0.1f0)
    v = ASM(u, Float64.(p)...; expand=false)
    @test relerr(ASM(u, p...; expand=false), v) < 1e-8
    @test relerr(ScaledASM(u, p..., 1.0; expand=false), v) < 1e-8
    @test relerr(ShiftedASM(u, p..., 0.0, 0.0; expand=false), v) < 1e-8

    λ = 488e-9
    u = [(-1.0)^j for i in 1:16, j in 1:16]
    @test relerr(ASM(u, λ, λ/2, λ/2, 0.1; expand=false), u) < 1e-12
end

@testset "ShiftedASM: passband and translation" begin
    u = [complex(sin(i+j^2), cos(2i-j)) for i in 1:15, j in 1:16]
    v = ShiftedASM(u, 1.0, 1.0, 1.0, 0.0, 8.0, -1.0; expand=false)
    @test relerr(v, circshift(u, (1, -8))) < 1e-12
    @test iszero(ShiftedASM(u, 1.0, 1.0, 1.0, 0.0, 16.0, 0.0))
    v = ShiftedASM(u, 1.0, 1.0, 1.0, 0.0, 1.0, 0.0)
    @test relerr(v, [u[:,2:end] zeros(15)]) < 1e-12

    g = [cispi(2*(10i + 10j)/32) for i in centered(32), j in centered(32)]
    for z in (-8.0, 8.0)
        v = ShiftedASM(u, 1.0, 0.5, 0.5, z, 0.0, 0.0)
        @test relerr(v, BandLimitedASM(u, 1.0, 0.5, 0.5, z)) < 1e-12
        @test norm(ShiftedASM(g, 1.0, 0.5, 0.5, z, 1.0, 1.0; expand=false)) < 1e-10
    end
end
