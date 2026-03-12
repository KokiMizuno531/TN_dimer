using Printf
using Statistics

include("count_dimer_ctm.jl")

function _time_many(f, h::Int, w::Int; reps::Int = 5)
    times = Float64[]
    value = BigInt(0)
    for _ in 1:reps
        GC.gc()
        t = @elapsed value = f(h, w)
        push!(times, t)
    end
    return value, times
end

function benchmark_compare(sizes::Vector{Tuple{Int, Int}}; reps::Int = 5)
    println("Comparing transfer-matrix vs CTM exact contraction")
    println("repetitions per size = $(reps)")
    println("-"^92)
    @printf("%-8s %-18s %-18s %-10s %-14s %-10s\n", "size", "transfer median[s]", "ctm median[s]", "speedup", "result", "equal?")
    println("-"^92)

    for (h, w) in sizes
        v_ref, t_ref = _time_many(count_dimer_tiling_transfer, h, w; reps = reps)
        v_ctm, t_ctm = _time_many(count_dimer_tiling_ctm, h, w; reps = reps)

        med_ref = median(t_ref)
        med_ctm = median(t_ctm)
        speed = med_ref / med_ctm
        eq = v_ref == v_ctm

        @printf(
            "%-8s %-18.6f %-18.6f %-10.3f %-14s %-10s\n",
            "$(h)x$(w)",
            med_ref,
            med_ctm,
            speed,
            string(v_ref),
            string(eq),
        )
    end

    println("-"^92)
end

function _default_sizes()
    return [
        (2, 6),
        (4, 4),
        (4, 6),
        (6, 6),
        (6, 8),
        (8, 8),
    ]
end

function _parse_sizes(args::Vector{String})
    if isempty(args)
        return _default_sizes()
    end

    if isodd(length(args))
        throw(ArgumentError("Pass sizes as H W pairs, e.g. julia benchmark_count_dimer.jl 4 4 6 8"))
    end

    out = Tuple{Int, Int}[]
    for i in 1:2:length(args)
        h = parse(Int, args[i])
        w = parse(Int, args[i + 1])
        push!(out, (h, w))
    end
    return out
end

if abspath(PROGRAM_FILE) == @__FILE__
    sizes = _parse_sizes(ARGS)
    benchmark_compare(sizes; reps = 5)
end
