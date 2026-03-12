"""
	dimer_tensor(l, r, u, d) -> Int

Local 4-leg tensor value for the dimer constraint.
Each leg must be 0 or 1, and the value is 1 iff exactly one leg is 1.
"""
function dimer_tensor(l::Int, r::Int, u::Int, d::Int)::Int
	s = l + r + u + d
	return s == 1 ? 1 : 0
end

@inline bit_at(state::UInt, c::Int)::Int = Int((state >> (c - 1)) & UInt(1))

function enumerate_row_transitions(width::Int, top_state::UInt)
	acc = Dict{UInt, Int}()

	function dfs(c::Int, left::Int, down_state::UInt)
		if c > width
			acc[down_state] = get(acc, down_state, 0) + 1
			return
		end

		up = bit_at(top_state, c)

		if c == width
			right = 0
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

	dfs(1, 0, UInt(0))
	return collect(acc)
end

"""
	count_dimer_tiling(H, W) -> BigInt

Count the number of dimer tilings on an H x W rectangular region under:
- one local 4-leg tensor per site
- each leg is binary (0/1)
- local tensor value is 1 iff exactly one leg is 1
- boundary (unconnected) legs are fixed to 0
- sum over all internal leg assignments
"""
function count_dimer_tiling(H::Int, W::Int)::BigInt
	H >= 1 || throw(ArgumentError("H must be >= 1"))
	W >= 1 || throw(ArgumentError("W must be >= 1"))

	# Complexity is exponential in width, so rotate for speed.
	rows, width = (H >= W) ? (H, W) : (W, H)

	max_bits_uint = 8 * sizeof(UInt)
	width <= max_bits_uint || throw(ArgumentError("width must be <= $(max_bits_uint)"))
	width < 8 * sizeof(Int) || throw(ArgumentError("width is too large for DP state indexing"))

	nstates = Int(1) << width

	transitions = Vector{Vector{Pair{UInt, Int}}}(undef, nstates)
	for top in 0:(nstates - 1)
		transitions[top + 1] = enumerate_row_transitions(width, UInt(top))
	end

	dp = zeros(BigInt, nstates)
	dp[1] = BigInt(1) # top boundary is all zeros

	for _ in 1:rows
		newdp = zeros(BigInt, nstates)
		for top in 0:(nstates - 1)
			ways_top = dp[top + 1]
			ways_top == 0 && continue
			for tr in transitions[top + 1]
				bottom = tr.first
				mult = tr.second
				newdp[Int(bottom) + 1] += ways_top * mult
			end
		end
		dp = newdp
	end

	# bottom boundary is all zeros
	return dp[1]
end

function _selfcheck()
	tests = [
		(1, 1, 0),
		(1, 2, 1),
		(2, 1, 1),
		(2, 2, 2),
		(2, 3, 3),
		(3, 3, 0),
	]

	ok = true
	for (h, w, ans) in tests
		got = count_dimer_tiling(h, w)
		if got != ans
			println("[NG] H=$(h), W=$(w): got $(got), expected $(ans)")
			ok = false
		else
			println("[OK] H=$(h), W=$(w): $(got)")
		end
	end
	return ok
end

#=
if abspath(PROGRAM_FILE) == @__FILE__
	if length(ARGS) == 2
		H = parse(Int, ARGS[1])
		W = parse(Int, ARGS[2])
		println(count_dimer_tiling(H, W))
	else
		println("Usage: julia count_dimer.jl H W")
		println("Running self-checks...")
		_selfcheck()
	end
end
=#

println(count_dimer_tiling(8, 8)) # 36