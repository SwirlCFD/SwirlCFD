using Test
using SwirlCFD

# The cavity's walls with the north one sliding at ulid, for the MAC2 kernels.
walls(ulid = 0.0) = (south = NoSlip(), east = NoSlip(), north = NoSlip(ulid), west = NoSlip())

# Bytes allocated by f(args...) once compiled, on one thread. The time loop must not allocate
# (interface.jl), but a loop spread over threads allocates its tasks (threads.jl). F and N make
# Julia compile this for f's and the arguments' types: Julia 1.10 would otherwise call f
# dynamically, which boxes a result such as a Float64 (16 bytes).
function allocs(f::F, args::Vararg{Any,N}) where {F,N}
    SwirlCFD.threading(false)
    try
        f(args...)
        return @allocated f(args...)
    finally
        SwirlCFD.threading(true)
    end
end

# The test files in the order they run, each free to use what the files before it define, with the
# seconds each takes in a process of its own on CI's Linux runners, without coverage and with it (on
# one thread). The times only balance CI's jobs, so a rough one does for a new file.
const FILES = [
    "test_quality.jl" => (30, 30),
    "test_pressure.jl" => (3, 3),
    "test_solvers.jl" => (8, 8),
    "test_convection.jl" => (10, 142),
    "test_timestepping.jl" => (35, 202),
    "test_cavity.jl" => (9, 51),
    "test_interface.jl" => (48, 106),
    "test_rectangles.jl" => (22, 43),
    "test_boundary_conditions.jl" => (137, 129),
    "test_scalars.jl" => (464, 500),
    "test_buoyancy.jl" => (191, 342),
    "test_viscosity.jl" => (284, 428),
    "test_density.jl" => (264, 547),
    "test_turbulence.jl" => (190, 250),
    "test_komega_sa.jl" => (420, 560),
    "test_buoyant_turbulence.jl" => (75, 70),
    "test_phase_field.jl" => (27, 36),
    "test_two_fluids.jl" => (46, 60),
    "test_dgsem_phase_field.jl" => (90, 120),
    "test_volume_of_fluid.jl" => (51, 82),
    "test_level_set.jl" => (48, 324),
    "test_stretched.jl" => (172, 154),
    "test_mac4.jl" => (25, 78),
    "test_device.jl" => (200, 270),
    "test_threads.jl" => (80, 580),
    "test_dgsem.jl" => (75, 124),
    "test_long_lines.jl" => (30, 22),
    "test_solids.jl" => (72, 50),
    "test_bodies.jl" => (19, 52),
    "test_3d.jl" => (125, 153),
    "test_dgsem_3d.jl" => (60, 80),
    "test_steady.jl" => (100, 200),
]
# What runs: every file, or with TEST_SET=covering what CI measures the coverage with, all but
# NOT_COVERING (test_threads.jl is slow under coverage and adds a few lines to it, and test_quality.jl
# runs none of src/), or with TEST_SET=rest the others, or with TEST_SET=threads only THREADED_FILES,
# which reach the lines that run on several threads; and of these with TEST_PART=k/n the k-th of n
# parts that take about as long, as CI's parallel jobs do. Each file, the longest first, goes to the
# part with the least to do so far.
const THREADED_FILES = ("test_solvers.jl",)
const NOT_COVERING = ("test_threads.jl", "test_quality.jl")
const SET = get(ENV, "TEST_SET", "")
SET in ("", "covering", "rest", "threads") || error("TEST_SET is \"$SET\": the sets are covering, rest and threads")
const PART, PARTS = let m = match(r"^(\d+)/(\d+)$", get(ENV, "TEST_PART", "1/1"))
    m === nothing && error("TEST_PART is \"$(ENV["TEST_PART"])\", not k/n such as 1/4")
    k, n = parse.(Int, m.captures)
    1 <= k <= n || error("TEST_PART is $k/$n: the parts are 1 to $n")
    k, n
end
const COVERAGE = Base.JLOptions().code_coverage != 0

function partition(units, n)
    parts, totals = [String[] for _ in 1:n], zeros(n)
    for (name, seconds) in sort(units; by = u -> (-last(u), first(u)))
        k = argmin(totals)
        push!(parts[k], name)
        totals[k] += seconds
    end
    return parts
end

# The files of a set, each with its time.
function units(set)
    set == "threads" && return [file => 10 for file in THREADED_FILES]
    inset(covering) = set == "" || covering == (set == "covering")
    return [file => (COVERAGE ? s[2] : s[1]) for (file, s) in FILES if inset(!(file in NOT_COVERING))]
end
const RUN = Set(partition(units(SET), PARTS)[PART])
runs(name) = name in RUN

# What a test file defines, its test sets left out: a part loads it from the files it does not run
# that come before one it runs.
function definitions(file)
    ex = Meta.parseall(read(file, String); filename = file)
    filter!(a -> !(Meta.isexpr(a, :macrocall) && a.args[1] === Symbol("@testset")), ex.args)
    return Core.eval(Main, ex)
end

# Each file in a test set of its own, whose time the summary shows with those of its test sets.
@testset verbose = true "SwirlCFD" begin
    @test sort(first.(FILES)) == sort(filter(f -> startswith(f, "test_") && endswith(f, ".jl"), readdir(@__DIR__)))
    last_run = findlast(f -> runs(first(f)), FILES)
    for (k, (file, _)) in enumerate(FILES)
        if runs(file)
            @testset verbose = true "$file" begin
                include(file)
            end
        elseif last_run !== nothing && k < last_run
            definitions(joinpath(@__DIR__, file))
        end
    end
    for n in (1, 3, 60)                                # every file in one part
        @test sort(reduce(vcat, partition(units(""), n))) == sort(first.(units("")))
    end
    @test sort(first.([units("covering"); units("rest")])) == sort(first.(units("")))
end
