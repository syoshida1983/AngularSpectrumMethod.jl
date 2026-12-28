using AngularSpectrumMethod

# Load only the optional dependencies visible in the current environment.
if VERSION ≥ v"1.9" && Base.find_package("CUDA") !== nothing
    try
        @eval import CUDA
        if CUDA.functional() && Base.find_package("NonuniformFFTs") !== nothing
            @eval import NonuniformFFTs
        end
    catch err
        err isa InterruptException && rethrow()
        @warn "Optional GPU package failed to load. Unavailable methods will use the CPU." exception=err
    end
end
