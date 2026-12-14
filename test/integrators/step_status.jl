using StochasticIntegrators
using StochasticIntegrators: GeometricSolvers
using StochasticIntegrators.GeometricSolutions: ReturnCode
using GeometricProblems.KuboOscillator
using Random
using Test

import GeometricProblems.KuboOscillator as Kubo

Random.seed!(1234)

const SolverStatus = GeometricSolvers.SolverStatus

# One instance of each implicit family, with the Kubo problem it integrates. `problem(T, q₀, p₀)`
# builds that problem in the precision `T` from the initial condition `q₀` (and `p₀` where the
# problem has a momentum), with the default time span, time step and parameters.
function kubo_keywords(::Type{T}) where {T}
    (timespan = T.(Kubo.DEFAULT_TIMESPAN), timestep = T(Kubo.Δt),
        parameters = Kubo.default_parameters(T))
end

const INSTANCES = (
    (family = "SIRK", method = StochasticGLRK(1), momentum = false,
        problem = (T, q₀, p₀) -> sdeproblem(T.(q₀); kubo_keywords(T)...)),
    (family = "WIRK", method = SRKw1(), momentum = false,
        problem = (T, q₀, p₀) -> sdeproblem(T.(q₀); kubo_keywords(T)...)),
    (family = "SIPRK", method = StochasticStoermerVerlet(), momentum = true,
        problem = (T, q₀, p₀) -> psdeproblem(T.(q₀), T.(p₀); kubo_keywords(T)...)),
    (family = "SISPRK", method = ModifiedStochasticStoermerVerlet(), momentum = true,
        problem = (T, q₀, p₀) -> spsdeproblem(T.(q₀), T.(p₀); kubo_keywords(T)...))
)

# The default initial condition of each problem, and one whose first entry is `NaN`.
function initial_condition(inst)
    inst.momentum ? (Kubo.q_init_C, Kubo.p_init_C) : (Kubo.q_init_A, nothing)
end
nan_condition(inst) = inst.momentum ? ([NaN], [0.0]) : ([NaN, 0.0], nothing)

# A record whose entries no solve writes: code `STALLED` and `iterations = -1`. An entry of a
# `Vector{SolverStatus{T}}(undef, n)` can read as `SUCCESS`, the first code, without being written.
function sentinel(::Type{T}) where {T}
    SolverStatus{T}(GeometricSolvers.STALLED, Int32(-1), T(NaN),
        T(NaN), Int32(0), false)
end
sentinel_record(::Type{T}, n) where {T} = fill(sentinel(T), n)

function written_success(record)
    all(s -> s.code == GeometricSolvers.SUCCESS && s.iterations ≥ 1, record)
end

const nt = Kubo.nt

const WARNING = r"^GeometricSolvers returned MAXITERS at timestep n=\d+ after 1 iterations"
const FAILURE = r"^Nonlinear solver failed at timestep n=\d+: GeometricSolvers returned MAXITERS after 1 iterations"
const REFUSED_RECORD = r"^ArgumentError: record is refused: it takes nothing or an AbstractVector\{GeometricSolvers\.SolverStatus\{Float32\}\}, got a Vector\{(GeometricSolvers\.)?SolverStatus\{Float64\}\}"

@testset "$(rpad("$(inst.family) step status", 80))" for inst in INSTANCES
    q₀, p₀ = initial_condition(inst)

    @testset "converging run, Float64" begin
        record = sentinel_record(Float64, nt)
        sol = integrate(inst.problem(Float64, q₀, p₀), inst.method; record = record)
        @test sol.retcode == ReturnCode.Success
        @test sol.stats.naccept == nt
        @test written_success(record)
    end

    @testset "converging run, Float32" begin
        record = sentinel_record(Float32, nt)
        sol = integrate(inst.problem(Float32, q₀, p₀), inst.method; record = record)
        @test sol.retcode == ReturnCode.Success
        @test sol.stats.naccept == nt
        @test eltype(sol.q[end]) == Float32
        inst.momentum && @test eltype(sol.p[end]) == Float32
        @test written_success(record)
    end

    # The status of a `Float32` step is a `SolverStatus{Float32}`: a record of another element
    # type is refused with an `ArgumentError`.
    @testset "record of another element type, Float32" begin
        @test_throws REFUSED_RECORD integrate(inst.problem(Float32, q₀, p₀), inst.method;
            record = sentinel_record(Float64, nt))
    end

    # One Newton iteration solves the linear stage equations of the Kubo problems to round-off, so
    # a step meets `f_abstol = 0` only at a residual of exactly zero; which steps fail is not pinned.
    @testset "capped run under :warn" begin
        local sol
        @test_logs (:warn, WARNING) match_mode=:any begin
            sol = integrate(inst.problem(Float64, q₀, p₀), inst.method;
                max_iterations = 1, f_abstol = 0.0)
        end
        @test sol.retcode == ReturnCode.MaxIters
        @test sol.stats.nnonlinconvfail ≥ 1
    end

    @testset "capped run under :error" begin
        err = try
            integrate(inst.problem(Float64, q₀, p₀), inst.method;
                max_iterations = 1, f_abstol = 0.0, on_failure = :error)
            nothing
        catch e
            e
        end
        @test err isa ErrorException
        @test err isa ErrorException && occursin(FAILURE, err.msg)
    end

    @testset "NaN start" begin
        q₀ⁿ, p₀ⁿ = nan_condition(inst)
        record = sentinel_record(Float64, nt)
        local sol
        @test_logs (:warn,
            r"^Nonlinear solver failed at timestep n=1: GeometricSolvers returned NONFINITE") begin
            sol = integrate(inst.problem(Float64, q₀ⁿ, p₀ⁿ), inst.method; record = record)
        end
        @test sol.retcode == ReturnCode.Unstable
        @test sol.stats.naccept == 0
        @test record[1].code == GeometricSolvers.NONFINITE
    end
end
