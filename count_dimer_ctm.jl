"""
    dimer_tensor(l, r, u, d) -> Int

Local 4-leg tensor rule for the dimer model.
Returns 1 iff exactly one of the four legs is 1.
"""
function dimer_tensor(l::Int, r::Int, u::Int, d::Int)::Int
    s = l + r + u + d
    return s == 1 ? 1 : 0
end

@inline bit_at(state::UInt, c::Int)::Int = Int((state >> (c - 1)) & UInt(1))

function enumerate_row_transitions_fixed(width::Int, top_state::UInt, left_bc::Int, right_bc::Int)
    acc = Dict{UInt, Int}()

    function dfs(c::Int, left::Int, down_state::UInt)
        if c > width
            acc[down_state] = get(acc, down_state, 0) + 1
            return
        end

        up = bit_at(top_state, c)

        if c == width
            right = right_bc
            for down in (0, 1)
                if dimer_tensor(left, right, up, down) == 1
                    next_down = down == 1 ? (down_state | (UInt(1) << (c - 1))) : down_state
                    dfs(c + 1, right, next_down)
                end
            end
        else
            for right in (0, 1)
                for down in (0, 1)
                    if dimer_tensor(left, right, up, down) == 1
                        next_down = down == 1 ? (down_state | (UInt(1) << (c - 1))) : down_state
                        dfs(c + 1, right, next_down)
                    end
                end
            end
        end
    end

    dfs(1, left_bc, UInt(0))
    return collect(acc)
end

"""
    count_subrect_with_boundaries(h, w, left_bits, right_bits, top_bits, bottom_bits) -> BigInt

Exact contraction on an h x w rectangle with fixed binary boundaries:
- left/right boundaries: one bit per row
- top/bottom boundaries: one bit per column
"""
function count_subrect_with_boundaries(
    h::Int,
    w::Int,
    left_bits::UInt,
    right_bits::UInt,
    top_bits::UInt,
    bottom_bits::UInt,
)::BigInt
    h >= 1 || throw(ArgumentError("h must be >= 1"))
    w >= 1 || throw(ArgumentError("w must be >= 1"))

    max_bits = 8 * sizeof(UInt)
    h <= max_bits || throw(ArgumentError("h must be <= $(max_bits)"))
    w <= max_bits || throw(ArgumentError("w must be <= $(max_bits)"))
    w < 8 * sizeof(Int) || throw(ArgumentError("w is too large for indexing"))

    nstates = Int(1) << w
    top_idx = Int(top_bits) + 1
    bottom_idx = Int(bottom_bits) + 1
    top_idx <= nstates || throw(ArgumentError("top_bits out of range for width w"))
    bottom_idx <= nstates || throw(ArgumentError("bottom_bits out of range for width w"))

    dp = zeros(BigInt, nstates)
    dp[top_idx] = BigInt(1)

    # Cache row transitions keyed by (top_state, left_bc, right_bc).
    trans_cache = Dict{NTuple{3, UInt}, Vector{Pair{UInt, Int}}}()

    for row in 1:h
        left_bc = bit_at(left_bits, row)
        right_bc = bit_at(right_bits, row)

        newdp = zeros(BigInt, nstates)
        for top_state in 0:(nstates - 1)
            ways_top = dp[top_state + 1]
            ways_top == 0 && continue

            key = (UInt(top_state), UInt(left_bc), UInt(right_bc))
            transitions = get!(trans_cache, key) do
                enumerate_row_transitions_fixed(w, UInt(top_state), left_bc, right_bc)
            end

            for tr in transitions
                down_state = tr.first
                mult = tr.second
                newdp[Int(down_state) + 1] += ways_top * mult
            end
        end
        dp = newdp
    end

    return dp[bottom_idx]
end

"""
    count_dimer_tiling_transfer(H, W) -> BigInt

Reference exact row-to-row transfer implementation (same constraints as count_dimer.jl).
"""
function count_dimer_tiling_transfer(H::Int, W::Int)::BigInt
    H >= 1 || throw(ArgumentError("H must be >= 1"))
    W >= 1 || throw(ArgumentError("W must be >= 1"))

    rows, width = (H >= W) ? (H, W) : (W, H)
    nstates = Int(1) << width

    dp = zeros(BigInt, nstates)
    dp[1] = BigInt(1)

    trans_cache = Dict{UInt, Vector{Pair{UInt, Int}}}()

    for _ in 1:rows
        newdp = zeros(BigInt, nstates)
        for top_state in 0:(nstates - 1)
            ways_top = dp[top_state + 1]
            ways_top == 0 && continue

            transitions = get!(trans_cache, UInt(top_state)) do
                enumerate_row_transitions_fixed(width, UInt(top_state), 0, 0)
            end

            for tr in transitions
                down_state = tr.first
                mult = tr.second
                newdp[Int(down_state) + 1] += ways_top * mult
            end
        end
        dp = newdp
    end

    return dp[1]
end

"""
    count_dimer_tiling_ctm(H, W) -> BigInt

Exact finite-size contraction in a corner-transfer-matrix form:
1) split the HxW rectangle into four corners,
2) build four corner matrices with fixed/open boundaries,
3) contract the four corners.

For H==1 or W==1 this falls back to the transfer implementation.
"""
function count_dimer_tiling_ctm(H::Int, W::Int)::BigInt
    H >= 1 || throw(ArgumentError("H must be >= 1"))
    W >= 1 || throw(ArgumentError("W must be >= 1"))

    if H == 1 || W == 1
        return count_dimer_tiling_transfer(H, W)
    end

    hc = H ÷ 2
    hb = H - hc
    wc = W ÷ 2
    wr = W - wc

    nvt = Int(1) << hc
    nvb = Int(1) << hb
    nhl = Int(1) << wc
    nhr = Int(1) << wr

    # A(vt, hl): NW corner
    cnw = zeros(BigInt, nvt, nhl)
    for vt in 0:(nvt - 1), hl in 0:(nhl - 1)
        cnw[vt + 1, hl + 1] = count_subrect_with_boundaries(
            hc,
            wc,
            UInt(0),
            UInt(vt),
            UInt(0),
            UInt(hl),
        )
    end

    # B(vt, hr): NE corner
    cne = zeros(BigInt, nvt, nhr)
    for vt in 0:(nvt - 1), hr in 0:(nhr - 1)
        cne[vt + 1, hr + 1] = count_subrect_with_boundaries(
            hc,
            wr,
            UInt(vt),
            UInt(0),
            UInt(0),
            UInt(hr),
        )
    end

    # C(vb, hl): SW corner
    csw = zeros(BigInt, nvb, nhl)
    for vb in 0:(nvb - 1), hl in 0:(nhl - 1)
        csw[vb + 1, hl + 1] = count_subrect_with_boundaries(
            hb,
            wc,
            UInt(0),
            UInt(vb),
            UInt(hl),
            UInt(0),
        )
    end

    # D(vb, hr): SE corner
    cse = zeros(BigInt, nvb, nhr)
    for vb in 0:(nvb - 1), hr in 0:(nhr - 1)
        cse[vb + 1, hr + 1] = count_subrect_with_boundaries(
            hb,
            wr,
            UInt(vb),
            UInt(0),
            UInt(hr),
            UInt(0),
        )
    end

    # Contract four corners:
    # Z = sum_{vt,vb,hl,hr} A(vt,hl) B(vt,hr) C(vb,hl) D(vb,hr)
    x = transpose(cnw) * cne  # (hl, hr)
    y = transpose(csw) * cse  # (hl, hr)

    z = BigInt(0)
    for i in eachindex(x)
        z += x[i] * y[i]
    end

    return z
end

function _selfcheck_ctm()
    tests = [
        (1, 1, 0),
        (1, 2, 1),
        (2, 1, 1),
        (2, 2, 2),
        (2, 3, 3),
        (3, 2, 3),
        (3, 3, 0),
        (4, 4, 36),
    ]

    ok = true
    for (h, w, ans) in tests
        got = count_dimer_tiling_ctm(h, w)
        if got != ans
            println("[NG] CTM H=$(h), W=$(w): got $(got), expected $(ans)")
            ok = false
        else
            println("[OK] CTM H=$(h), W=$(w): $(got)")
        end
    end

    for h in 1:5, w in 1:5
        got_ctm = count_dimer_tiling_ctm(h, w)
        got_ref = count_dimer_tiling_transfer(h, w)
        if got_ctm != got_ref
            println("[NG] mismatch H=$(h), W=$(w): ctm=$(got_ctm), ref=$(got_ref)")
            ok = false
        end
    end

    return ok
end

if abspath(PROGRAM_FILE) == @__FILE__
    if length(ARGS) == 2
        h = parse(Int, ARGS[1])
        w = parse(Int, ARGS[2])
        println(count_dimer_tiling_ctm(h, w))
    else
        println("Usage: julia count_dimer_ctm.jl H W")
        println("Running CTM self-checks...")
        _selfcheck_ctm()
    end
end
