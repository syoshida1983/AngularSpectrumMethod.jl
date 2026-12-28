# AngularSpectrumMethod

[![Stable](https://img.shields.io/badge/docs-stable-blue.svg)](https://syoshida1983.github.io/AngularSpectrumMethod.jl/stable/)
[![Dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://syoshida1983.github.io/AngularSpectrumMethod.jl/dev/)
[![Build Status](https://github.com/syoshida1983/AngularSpectrumMethod.jl/actions/workflows/CI.yml/badge.svg?branch=master)](https://github.com/syoshida1983/AngularSpectrumMethod.jl/actions/workflows/CI.yml?query=branch%3Amaster)

AngularSpectrumMethod.jl propagates a sampled optical field between planes using the angular spectrum method (ASM).
Choose the method that matches your output plane and sampling requirements.

| What do you need? | Method | Additional arguments |
|---|---|---|
| Parallel planes with the same sampling pitch | [`ASM`](#asm) | — |
| Reduced aliasing at long propagation distances | [`BandLimitedASM`](#band-limited-asm) | — |
| An output pitch determined by propagation distance | [`ScalableASM`](#scalable-asm) | — |
| An output pitch set by a scale factor | [`ScaledASM`](#scaled-asm) | `R` |
| An off-axis observation window | [`ShiftedASM`](#shifted-asm) | `x₀, y₀` |
| A rotated observation plane | [`TiltedASM`](#tilted-asm) | `T` in place of `z` |

All six methods have [in-place versions](#in-place-propagation) and support [CPU and GPU execution](#cpu-and-gpu-execution).

## Installation

Install the registered package in your Julia environment.

```julia
using Pkg
Pkg.add("AngularSpectrumMethod")
```

To use a local checkout, run `Pkg.develop(path="/path/to/AngularSpectrumMethod")` in the environment
where you run your application. The examples below describe the code in this checkout.
CPU execution requires no GPU packages.

## Quick start

Compute the field 50 mm beyond a rectangular aperture illuminated at 532 nm.
The examples below reuse this input field and its sampling parameters.

```julia
using AngularSpectrumMethod

λ = 532e-9                  # Wavelength in meters
Δx, Δy = 6.4e-6, 5.5e-6     # Column and row spacing
z = 50e-3                   # Propagation distance

Ny, Nx = 192, 256
cy, cx = Ny÷2 + 1, Nx÷2 + 1
u = zeros(ComplexF64, Ny, Nx)
u[cy-15:cy+15, cx-31:cx+31] .= 1

v = ASM(u, λ, Δx, Δy, z)
intensity = abs2.(v)
phase = angle.(v)
```

The complex field `v`, its intensity and its phase in radians each have size `(192, 256)`.

## Inputs and sampling

- `u` is a nonempty, one-based numeric matrix. For `Ny, Nx = size(u)`, increasing column indices
  point along positive $x$ and increasing row indices point along positive $y$.
- `λ`, `Δx` and `Δy` are the wavelength and the two input sampling pitches. All three must be positive.
  Pass the horizontal pitch first, even though the first matrix dimension is vertical.
- `z` is the signed propagation distance. Use the same length unit for all distances, pitches and
  offsets. Scalar physical parameters must be finite real numbers.
- `expand=true` doubles each grid dimension by zero padding. The computational grid then has
  four times as many samples. Set `expand=false` to use the original grid.
- `backend=:auto` selects the execution device. Use `:cpu` or `:gpu` to select it explicitly.

All methods return the same number of rows and columns as the input. The physical field of view
changes when the output pitch changes. The illustrations below show representative results.

### In-place propagation

Append `!` to any method name to write the result back to a writable complex floating-point matrix.

```julia
field = copy(u)
result = ASM!(field, λ, Δx, Δy, z)
@assert result === field
```

The function returns the original array and preserves its element type. It may allocate temporary
arrays for the transforms. For example, `ASM!` writes back to `ComplexF32` when given a
`Matrix{ComplexF32}`. The corresponding out-of-place call returns a `Matrix{ComplexF64}`.

## Propagation methods

### ASM

```julia
v = ASM(u, λ, Δx, Δy, z; expand=true, backend=:auto)
```

`ASM` preserves the sampling pitch. For spatial frequencies $\nu_x$ and $\nu_y$, the longitudinal
frequency is $\nu_z = \sqrt{\lambda^{-2} - \nu_x^2 - \nu_y^2}$, with a nonnegative imaginary part.
Evanescent components decay by $\exp(-2\pi |z|\,\operatorname{Im}\nu_z)$ for either sign of `z`.
With only propagating components, the squared field norm is conserved on the full computational
grid. Cropping the result can reduce the norm measured inside the output window.

| Input aperture | ASM at 50 mm |
|:---:|:---:|
| <img src="https://github.com/syoshida1983/AngularSpectrumMethod.jl/blob/images/rect.jpg?raw=true" alt="Input aperture" width="250"> | <img src="https://github.com/syoshida1983/AngularSpectrumMethod.jl/blob/images/ASM50mm.jpg?raw=true" alt="ASM at 50 mm" width="250"> |

### Band-limited ASM

```julia
v_band = BandLimitedASM(u, λ, Δx, Δy, z)
```

`BandLimitedASM` filters the angular spectrum to reduce aliasing of the transfer function
([1](#references)). It retains the intersection of two elliptical regions. A frequency must satisfy
both inequalities.

$$
\left(\frac{\nu_x}{\nu_{x,\mathrm{lim}}}\right)^2 + (\lambda\nu_y)^2 \le 1,
\qquad
(\lambda\nu_x)^2 + \left(\frac{\nu_y}{\nu_{y,\mathrm{lim}}}\right)^2 \le 1.
$$

For each axis $i \in \{x,y\}$, the limit is
$\nu_{i,\mathrm{lim}} = 1/(\lambda\sqrt{1+(2z/L_i)^2})$.
Here $L_x=pN_x\Delta x$ and $L_y=pN_y\Delta y$, with $p=2$ for `expand=true` and $p=1$ otherwise.

| ASM at 5 m | Band-limited ASM |
|:---:|:---:|
| <img src="https://github.com/syoshida1983/AngularSpectrumMethod.jl/blob/images/ASM5m.jpg?raw=true" alt="ASM at 5 m" width="250"> | <img src="https://github.com/syoshida1983/AngularSpectrumMethod.jl/blob/images/BandLimitedASM.jpg?raw=true" alt="Band-limited ASM" width="250"> |

### Scalable ASM

`ScalableASM` determines the output pitches from the propagation distance ([2](#references)).
For the same padding factor $p$ as above,

$$
\Delta x_{\mathrm{out}} = \frac{\lambda |z|}{p N_x \Delta x},
\qquad
\Delta y_{\mathrm{out}} = \frac{\lambda |z|}{p N_y \Delta y}.
$$

For backward propagation, pass the pitches of the field being propagated and use a negative
distance. The example uses the default padding factor of two in both directions.

```julia
v_sas = ScalableASM(u, λ, Δx, Δy, z; expand=true)
Δx_out = λ*abs(z)/(2*Nx*Δx)
Δy_out = λ*abs(z)/(2*Ny*Δy)
v_back = ScalableASM(v_sas, λ, Δx_out, Δy_out, -z; expand=true)
```

The distance must be nonzero. The method warns when the field may be vignetted or the
magnification may fall below one. Filtering and cropping can prevent an exact round trip.

| Input aperture | Scalable ASM |
|:---:|:---:|
| <img src="https://github.com/syoshida1983/AngularSpectrumMethod.jl/blob/images/rect.jpg?raw=true" alt="Input aperture" width="250"> | <img src="https://github.com/syoshida1983/AngularSpectrumMethod.jl/blob/images/ScalableASM.jpg?raw=true" alt="Scalable ASM" width="250"> |

### Scaled ASM

`ScaledASM` uses a nonzero scale factor `R` to set the output sampling pitch on both axes
([3](#references)). For example, `R = 0.5` halves both pitches and `R = 2.0` doubles them.
A negative factor reverses both coordinate directions.

```julia
v_fine   = ScaledASM(u, λ, Δx, Δy, z, 0.5)
v_coarse = ScaledASM(u, λ, Δx, Δy, z, 2.0)
```

The method uses a two-dimensional nonuniform FFT (NUFFT) and includes the scale-dependent
Jacobian factor in the amplitude. It evaluates the field with a type 2 NUFFT for $|R| \le 1$
and computes the spectrum with a type 1 NUFFT for $|R| > 1$.

| Scaled ASM with R = 2.0 | Scaled ASM with R = 0.5 |
|:---:|:---:|
| <img src="https://github.com/syoshida1983/AngularSpectrumMethod.jl/blob/images/ScaledASMx2.jpg?raw=true" alt="Scaled ASM with R = 2.0" width="250"> | <img src="https://github.com/syoshida1983/AngularSpectrumMethod.jl/blob/images/ScaledASMx0.5.jpg?raw=true" alt="Scaled ASM with R = 0.5" width="250"> |

### Shifted ASM

`ShiftedASM` centers the observation window at `(x₀, y₀)` relative to the optical axis
([4](#references)). At nonzero distance, the passband accounts for the phase gradient along both axes.
Setting both offsets to zero then gives the same result as `BandLimitedASM`.

```julia
x₀, y₀ = 0.2e-3, -0.1e-3
v_shift = ShiftedASM(u, λ, Δx, Δy, z, x₀, y₀)
```

At `z = 0` the operation is a translation. Moving the window one sample in positive $x$ makes
the field appear one column to the left. With `expand=false` the translation is periodic.

```julia
v_step = ShiftedASM(u, λ, Δx, Δy, 0.0, Δx, 0.0; expand=false)
@assert v_step ≈ circshift(u, (0, -1))
```

With `expand=true`, a window that has no overlap with the input at `z = 0` returns zeros.

| ASM | Shifted ASM with a horizontal offset |
|:---:|:---:|
| <img src="https://github.com/syoshida1983/AngularSpectrumMethod.jl/blob/images/ASM50mm.jpg?raw=true" alt="ASM" width="250"> | <img src="https://github.com/syoshida1983/AngularSpectrumMethod.jl/blob/images/ShiftedASM.jpg?raw=true" alt="Shifted ASM with a horizontal offset" width="250"> |

### Tilted ASM

`TiltedASM` takes a real $3 \times 3$ rotation matrix `T` in place of the distance `z`
([5, 6](#references)). It maps source spatial frequencies to destination spatial frequencies.
The following example rotates the frequency coordinates by one degree about the $x$-axis.

```julia
θ = deg2rad(1.0)
T = [1.0     0.0      0.0
     0.0  cos(θ)  -sin(θ)
     0.0  sin(θ)   cos(θ)]
v_tilt = TiltedASM(u, λ, Δx, Δy, T)
```

Use a proper rotation with $T^{\mathsf{T}} T = I$ and $\det T=1$. You can also pass `I` from
`LinearAlgebra` for the identity rotation. [Rotations.jl](https://github.com/JuliaGeometry/Rotations.jl)
provides rotation constructors.

The synthesis includes only waves with positive longitudinal frequencies on both planes.
Each retained spectral component is weighted by the square root of the Jacobian,
$\sqrt{\nu_{z,\mathrm{out}}/\nu_{z,\mathrm{in}}}$. A tilted plane wave can therefore change amplitude.
The weighting is automatic. Remove the former `weight` keyword from calls to `TiltedASM` and `TiltedASM!`.

| Input aperture | Tilted ASM with rotation about the x-axis |
|:---:|:---:|
| <img src="https://github.com/syoshida1983/AngularSpectrumMethod.jl/blob/images/rect.jpg?raw=true" alt="Input aperture" width="250"> | <img src="https://github.com/syoshida1983/AngularSpectrumMethod.jl/blob/images/TiltedASM.jpg?raw=true" alt="Tilted ASM with rotation about the x-axis" width="250"> |

## CPU and GPU execution

CPU calculations use FFTW. `ScaledASM` and `TiltedASM` also use FINUFFT for the 2D NUFFT.
On NVIDIA GPUs, CUDA provides the FFTs and NonuniformFFTs provides the NUFFTs.

| Methods | Packages to load for GPU execution |
|---|---|
| `ASM`, `BandLimitedASM`, `ScalableASM`, `ShiftedASM` | `CUDA` |
| `ScaledASM`, `TiltedASM` | `CUDA` and `NonuniformFFTs` |

To enable all six GPU methods, install the optional packages in your application environment.
The tested combination of CUDA.jl 5.11.3 and NonuniformFFTs.jl 0.9.1 requires Julia 1.10 or later.

```julia
using Pkg
Pkg.add(["CUDA", "NonuniformFFTs"])
```

Load the packages with `import CUDA, NonuniformFFTs`, or use [auto.jl](examples/auto.jl) to
load them when available. The helper only loads packages that are already installed.

```julia
using AngularSpectrumMethod
include(joinpath(pkgdir(AngularSpectrumMethod), "examples", "auto.jl"))
```

### Selecting a device

`ASMBackend` reports the device that would be selected for a function and input at the time of
the call. Pass the same `expand` setting that you use for propagation.

```julia
device = ASMBackend(ScaledASM, u; expand=true)
v_cpu = ScaledASM(u, λ, Δx, Δy, z, 0.5; backend=:cpu)
```

| `backend` | Behavior |
|---|---|
| `:auto` | Use the CPU when GPU support for the method is unavailable. Otherwise, prefer the GPU for a `CuArray` and apply the checks below for CPU arrays. |
| `:cpu` | Run on the CPU. |
| `:gpu` | Run on the GPU. Raise an error if the required GPU support is unavailable. |

For a CPU array, automatic selection considers the GPU when the computational grid contains
at least $512^2$ samples. A $256 \times 256$ array reaches this threshold with `expand=true`.
The method stays on the CPU if the estimated workspace exceeds half the available GPU memory
or if reported GPU usage is at least 90%. These checks are estimates. A calculation that fails
after it starts is not retried on the CPU.

In the example above, the padded grid has $384 \times 512$ samples, so `device` is `:cpu`.

### Keeping fields on the GPU

The output stays on the input device, even when the computation runs on the other device.
For repeated calculations, transfer the input once and retrieve the final field after the last step.

```julia
import CUDA, NonuniformFFTs

d = CUDA.CuArray(u)
ASM!(d, λ, Δx, Δy, z; backend=:gpu)
v_gpu = ScaledASM(d, λ, Δx, Δy, z, 0.5; backend=:gpu)
v_host = Array(v_gpu)
```

## Tests and benchmarks

Run `Pkg.test("AngularSpectrumMethod")` after `using Pkg` for the standard tests.
The repository also includes [CPU fallback tests](test/cpu_only.jl),
[CPU and GPU comparisons](test/gpu.jl) and a [benchmark](examples/benchmark.jl).
The benchmark reports median times for five runs after warm-up, including transfers and GPU
synchronization for CPU-resident inputs.

## References

1. [Kyoji Matsushima and Tomoyoshi Shimobaba, "Band-Limited Angular Spectrum Method for Numerical Simulation of Free-Space Propagation in Far and Near Fields," Opt. Express **17**, 19662-19673 (2009)](https://doi.org/10.1364/OE.17.019662)
2. [Rainer Heintzmann, Lars Loetgering, and Felix Wechsler, "Scalable angular spectrum propagation," Optica **10**, 1407-1416 (2023)](https://doi.org/10.1364/OPTICA.497809)
3. [Tomoyoshi Shimobaba, Kyoji Matsushima, Takashi Kakue, Nobuyuki Masuda, and Tomoyoshi Ito, "Scaled angular spectrum method," Opt. Lett. **37**, 4128-4130 (2012)](https://doi.org/10.1364/OL.37.004128)
4. [Kyoji Matsushima, "Shifted angular spectrum method for off-axis numerical propagation," Opt. Express **18**, 18453-18463 (2010)](https://doi.org/10.1364/OE.18.018453)
5. [Kyoji Matsushima, Hagen Schimmel, and Frank Wyrowski, "Fast calculation method for optical diffraction on tilted planes by use of the angular spectrum of plane waves," J. Opt. Soc. Am. A **20**, 1755-1762 (2003)](https://doi.org/10.1364/JOSAA.20.001755)
6. [Kyoji Matsushima, "Formulation of the rotational transformation of wave fields and their application to digital holography," Appl. Opt. **47**, D110-D116 (2008)](https://doi.org/10.1364/AO.47.00D110)

## License

[MIT](LICENSE)
