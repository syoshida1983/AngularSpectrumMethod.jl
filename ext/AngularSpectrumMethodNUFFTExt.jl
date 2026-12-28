module AngularSpectrumMethodNUFFTExt

import AngularSpectrumMethod as A
import CUDA
import NonuniformFFTs as NU

A.GPUTransform(::Val{:cuda}) = true

# NonuniformFFTs uses exp(-i*k*x) for type 1 and exp(+i*k*x) for type 2.
# Centered mode order matches FINUFFT's modeord=0. Pad very small mode arrays
# so the oversampled grid can fit the interpolation kernel.
function GPUPlan(ky, kx, sign, N)
    p = NU.PlanNUFFT(ComplexF64, N; backend=CUDA.CUDABackend(),
                     m=NU.HalfSupport(8), σ=2.0, fftshift=true,
                     kernel=NU.BackwardsKaiserBesselKernel(),
                     kernel_evalmode=NU.FastApproximation())
    y = @. mod(sign*ky, 2π)
    x = @. mod(sign*kx, 2π)
    NU.set_points!(p, (y, x))

    return p
end

function A.NUFFT1!(ky::CUDA.CuVector, kx, c, sign, tol, v)
    N = max.(size(v), 8)
    p = GPUPlan(ky, kx, -sign, N)
    out = N == size(v) ? v : similar(v, N)
    NU.exec_type1!(out, p, c)
    out === v || copyto!(v, A.CropField(out, size(v)))

    return v
end

function A.NUFFT2!(ky::CUDA.CuVector, kx, c, sign, tol, v)
    N = max.(size(v), 8)
    p = GPUPlan(ky, kx, sign, N)
    NU.exec_type2!(c, p, A.PaddedField(v, N))

    return c
end

end
