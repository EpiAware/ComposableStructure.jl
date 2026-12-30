@doc raw"""
The matrices of a compartment model with groups, `F` for new infections and `V`
for everything else.

Everyone who is infected goes through the same stages, and people in a stage
infect others at a rate of its own.
With a compartment for each group and stage, the infected people follow

```math
\frac{dx}{dt} = (F - V) x
```

while few people have been infected.
The compartments are in the order of `people * strata(:stage => 1:k)`, with
every group in the first stage, then every group in the second.

`F` and `V` are the matrices of a next-generation calculation, so
`reproduction_number(NextGeneration(V), F)` in ReproductionNumber gives R for
the whole population.

With LoweredDistributions loaded, `compartments(K, lower(delay))` takes the
stages from a delay.

# Arguments
- `K`: the infections one infected person causes, from [`mixing`](@ref).
- `S`: the rates of moving between stages, with a row for the stage a person
  leaves and a column for the one they enter, and minus the rate of leaving on
  the diagonal.
- `start`: the chance of starting in each stage.
- `infectious`: how infectious people are in each stage, compared with the
  other stages.
  Without it, people infect others as they finish the stages, which are then
  those of a generation time.

# Keyword Arguments
- `moves`: the rates of moving between groups, from [`move_rates`](@ref), or
  `nothing`.

# Examples

```jldoctest
using ComposableStructure

place = strata(:place => [:north, :south], [0.9 0.2; 0.1 0.8])
latent, infectious = 0.5, 0.25
S = [-latent latent; 0 -infectious]
F, V = compartments(mixing(place, 2), S, [1, 0], [0, 1])
F

# output

4×4 Matrix{Float64}:
 0.0  0.0  0.45  0.1
 0.0  0.0  0.05  0.4
 0.0  0.0  0.0   0.0
 0.0  0.0  0.0   0.0
```
"""
function compartments(
        K::AbstractMatrix{<:Real}, S::AbstractMatrix{<:Real},
        start::AbstractVector{<:Real},
        infectious::Union{Nothing, AbstractVector{<:Real}} = nothing;
        moves::Union{Nothing, AbstractMatrix{<:Real}} = nothing
    )
    _check_compartments(K, S, start, infectious, moves)
    each = infectious === nothing ? _leaving(S) : infectious
    # One person's infectiousness over all stages is 1, so that the columns of
    # `K` are the numbers infected.
    total = _total_infectiousness(S, start, each)
    return _new_infections(K, start, each, total),
        _transitions(S, size(K, 1), moves)
end

# The rate of finishing from each stage.
_leaving(S) = [zero(eltype(S)) - _row_sum(S, i) for i in axes(S, 1)]
function _row_sum(S, i)
    total = zero(eltype(S))
    for j in axes(S, 2)
        total += S[i, j]
    end
    return total
end

function _total_infectiousness(S, start, infectious)
    times = _time_in_stages(S, start)
    total = zero(eltype(times))
    for i in eachindex(times)
        total += times[i] * infectious[i]
    end
    isfinite(total) || throw(
        ArgumentError("people never leave the stages in `S`")
    )
    total > 0 || throw(
        ArgumentError("nobody is infectious in any stage they reach")
    )
    return total
end

# The types below come from `eltype`, which is wrong for arrays of `Real` that
# hold numbers `Float64` can't. Use `_one_type` and `_float_type` for those, as
# in `mixing`, and don't copy this form.

# The expected time in each stage, the solution `x` of `-S' * x = start`.
# People leave a stage at least as fast as they enter others from it, so the
# elimination needs no pivoting. It is written out as Enzyme can't follow `\`.
function _time_in_stages(S, start)
    k = length(start)
    T = float(promote_type(eltype(S), eltype(start)))
    A, x = zeros(T, (k, k)), zeros(T, k)
    for i in 1:k
        x[i] = start[i]
        for j in 1:k
            A[i, j] = -S[j, i]
        end
    end
    for j in 1:k, i in (j + 1):k
        ratio = A[i, j] / A[j, j]
        for l in j:k
            A[i, l] -= ratio * A[j, l]
        end
        x[i] -= ratio * x[j]
    end
    for i in k:-1:1
        for j in (i + 1):k
            x[i] -= A[i, j] * x[j]
        end
        x[i] /= A[i, i]
    end
    return x
end

function _new_infections(K, start, infectious, total)
    n, k = size(K, 1), length(start)
    T = promote_type(
        eltype(K), eltype(start), eltype(infectious), typeof(total)
    )
    F = zeros(T, (n * k, n * k))
    for j in 1:k, h in 1:n, i in 1:k, g in 1:n
        F[g + n * (i - 1), h + n * (j - 1)] =
            start[i] * K[g, h] * infectious[j] / total
    end
    return F
end

function _transitions(S, n, moves)
    k = size(S, 1)
    T = float(
        moves === nothing ? eltype(S) :
            promote_type(eltype(S), eltype(moves))
    )
    V = zeros(T, (n * k, n * k))
    for j in 1:k, i in 1:k, g in 1:n
        V[g + n * (j - 1), g + n * (i - 1)] -= S[i, j]
    end
    moves === nothing && return V
    for i in 1:k, h in 1:n, g in 1:n
        V[g + n * (i - 1), h + n * (i - 1)] -= moves[g, h]
    end
    return V
end

function _check_compartments(K, S, start, infectious, moves)
    n, k = size(K, 1), size(S, 1)
    size(K) == (n, n) && size(S) == (k, k) || throw(
        DimensionMismatch("`K` and `S` have to be square")
    )
    for (name, x) in (("start", start), ("infectious", infectious))
        x === nothing || length(x) == k || throw(
            DimensionMismatch(
                "there are $k stages, and `$name` has $(length(x)) numbers"
            )
        )
    end
    moves === nothing || size(moves) == (n, n) || throw(
        DimensionMismatch(
            "`K` is for $n groups and `moves` for $(size(moves, 1))"
        )
    )
    all(i -> S[i, i] < 0 && _row_sum(S, i) <= 1.0e-8 * abs(S[i, i]), 1:k) ||
        throw(
        ArgumentError(
            "each row of `S` has the rates of leaving a stage for the " *
                "others, and minus the rate of leaving it on the diagonal, " *
                "so it can't add up to more than 0"
        )
    )
    _check_positive(start, "the chance of starting in a stage")
    infectious === nothing ||
        _check_positive(infectious, "how infectious a stage is")
    return nothing
end
