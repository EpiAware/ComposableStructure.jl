@doc raw"""
Where people are after some days of moving, as a matrix.

Element `[g, h]` is the chance that a person in group `h` is in group `g` after
`days`, so every column adds up to 1:

```math
P = \exp(Q \, d),
```

where ``d`` is the days and ``Q_{gh}`` the rate of moving from group ``h`` to
group ``g``.
A move changes one part and leaves the others as they are, and nobody moves to
a group that was filtered out.

# Arguments
- `people`: the groups, from [`strata`](@ref) with `moves`.
- `days`: how long they move for.

# Keyword Arguments
- `scales`: for a part, a number that multiplies the rates of its moves, or a
  vector with a number for each move in the order they were given.
  To fit the rates themselves, give the moves a rate of 1.

# Examples

```jldoctest
using ComposableStructure

place = strata(:place => [:north, :south]; moves = [(:north => :south) => 0.1])
round.(movement(place, 7); digits = 2)

# output

2×2 Matrix{Float64}:
 0.5  0.0
 0.5  1.0
```

# See also
- [`by_lag`](@ref): infections from people who have moved.
"""
function movement(people::Strata, days::Real = 1; scales...)
    _check_positive(days, "`days`")
    return _exp(days .* move_rates(people; scales...))
end

@doc raw"""
The rates of moving between groups, as a matrix.

Element `[g, h]` is the rate at which a person in group `h` moves to group `g`,
per day, and the diagonal is minus the rate of leaving, so every column adds up
to 0.
[`movement`](@ref) gives where people are after some days of moving at these
rates.

# Arguments
- `people`: the groups, from [`strata`](@ref) with `moves`.

# Keyword Arguments
- `scales`: a number, or a vector with a number for each move, that multiplies
  the rates of a part, as for [`movement`](@ref).

# Examples

```jldoctest
using ComposableStructure

place = strata(:place => [:north, :south]; moves = [(:north => :south) => 0.1])
move_rates(place)

# output

2×2 Matrix{Float64}:
 -0.1  0.0
  0.1  0.0
```
"""
function move_rates(people::Strata; scales...)
    given = values(scales)
    _check_move_scales(given, people)
    names, n = _names(people), length(people)::Int
    ones_by_part = NamedTuple{names}(map(Returns(true), names))
    all_scales = values(merge(ones_by_part, given))
    T = float(promote_type(map(eltype, all_scales)...))
    Q = zeros(T, (n, n))
    index = _group_index(people)
    parts = ntuple(identity, length(names))
    map(parts, _moves(people), all_scales) do part, moves, scale
        _add_rates!(Q, people, index, part, moves, scale)
    end
    return Q
end

function _check_move_scales(given, people)
    for (name, scale) in pairs(given)
        part = findfirst(==(name), _names(people))
        part === nothing && throw(
            ArgumentError(
                "`$name` is not a part of these groups, which have " *
                    _list(_names(people))
            )
        )
        moves = _moves(people)[part]
        moves === nothing && throw(ArgumentError("nobody moves by `$name`"))
        n = length(moves.rates)
        scale isa Real ||
            (scale isa AbstractVector{<:Real} && length(scale) == n) || throw(
            ArgumentError(
                "the scale of `$name` has to be a number, or a vector with " *
                    "a number for each of its $n moves"
            )
        )
        _check_positive(scale, "the scale of `$name`")
    end
    return nothing
end

# The group with each combination of levels, or 0 if it was filtered out.
function _group_index(people)
    index = zeros(Int, map(length, _levels(people)))
    for g in eachindex(people)
        index[map(cell -> cell[g], _cells(people))...] = g
    end
    return index
end

_add_rates!(Q, people, index, part, ::Nothing, scale) = nothing
function _add_rates!(Q, people, index, part, moves::Moves, scale)
    from, to = _cells(people)[part], _destinations(people, index, part, moves)
    rates = _rates(people, from, moves)
    for h in axes(to, 1), k in axes(to, 2)
        g = to[h, k]
        g == 0 && continue
        rate = _of(scale, k) * rates[h, k]
        Q[g, h] += rate
        Q[h, h] -= rate
    end
    return nothing
end

# The group each group moves to by each move, or 0 if it can't make it.
function _destinations(people, index, part, moves)
    cells = _cells(people)
    to = zeros(Int, length(people), length(moves.to))
    for h in axes(to, 1), k in axes(to, 2)
        cells[part][h] == moves.from[k] || continue
        level = ntuple(
            i -> i == part ? moves.to[k] : cells[i][h], Val(length(cells))
        )
        to[h, k] = index[level...]
    end
    return to
end

# The rate of each move for each group, before any scale.
function _rates(people, from, moves)
    rates = zeros(length(people), length(moves.rates))
    _fill_rates!(rates, 1, moves.rates, people, from, moves.from)
    return rates
end
function _fill_rates!(rates, k, each::Vector, people, from, moved)
    for i in eachindex(each)
        _fill_rate!(rates, i, each[i], people, from, moved[i])
    end
    return nothing
end
_fill_rates!(rates, k, ::Tuple{}, people, from, moved) = nothing
function _fill_rates!(rates, k, each::Tuple, people, from, moved)
    _fill_rate!(rates, k, first(each), people, from, moved[k])
    return _fill_rates!(rates, k + 1, Base.tail(each), people, from, moved)
end
function _fill_rate!(rates, k, rate::Real, people, from, level)
    for h in axes(rates, 1)
        from[h] == level && (rates[h, k] = rate)
    end
    return nothing
end
function _fill_rate!(rates, k, rate, people, from, level)
    for h in axes(rates, 1)
        from[h] == level || continue
        value = rate(people[h])
        _check_positive(value, "the rate of moving for $(people[h])")
        rates[h, k] = value
    end
    return nothing
end

# The matrix exponential of rates, by a Taylor series and squaring. The number
# of steps is fixed, so that a compiled tape is right at any rates, and is
# enough for a total rate of 1000 to be within 1e-7.
const _SQUARINGS = 14
const _TERMS = 6
function _exp(Q)
    for h in axes(Q, 2)
        -Q[h, h] <= 1000 || throw(
            DomainError(
                -Q[h, h], "people move more than 1000 times over these days"
            )
        )
    end
    X = Q ./ 2^_SQUARINGS
    P = _plus_identity(X, _TERMS)
    for n in (_TERMS - 1):-1:1
        P = _plus_identity(X * P, n)
    end
    for _ in 1:_SQUARINGS
        P = P * P
    end
    return P
end
_plus_identity(X, n) =
    [X[g, h] / n + (g == h) for g in axes(X, 1), h in axes(X, 2)]

@doc raw"""
The infections in every group by days since infection, when people move after
they are infected.

A person infected in group ``h`` has had ``l`` days to move, and infects people
from the group they are in by then:

```math
A_{ghl} = w_{hl} \sum_{i} K_{gi} (P^l)_{ih},
```

where ``K`` is the mixing, ``P`` the movement over one day and ``w`` the share
of infections on each day.
`Recurrence(Pairwise(by_lag(K, P, w)))` in ComposableRecurrences is then a
renewal model in which people move.
The first lag is day 1, unlike in `by_lag(P, delay)`, which is for a
`Convolution` and starts at day 0.

# Arguments
- `K`: the infections one infected person causes, from [`mixing`](@ref), or a
  matrix for each day.
- `P`: where people are a day later, from [`movement`](@ref).
- `w`: the generation time, as the share of infections 1, 2, ... days after
  infection.
  A matrix has a row for each group that a person can be infected in.

A `K` by day gives an array by day too, `[g, h, lag, day]`, for
`TimeVarying(Pairwise(A))`.

# Examples

```jldoctest
using ComposableStructure, LinearAlgebra

place = strata(:place => [:north, :south], I; moves = [(:north => :south) => 1])
A = by_lag(mixing(place, 2), movement(place), [0.5, 0.5])
round.(A[:, 1, :]; digits = 2)

# output

2×2 Matrix{Float64}:
 0.37  0.14
 0.63  0.86
```
"""
function by_lag(
        K::AbstractMatrix{<:Real}, P::AbstractMatrix{<:Real},
        w::AbstractVecOrMat{<:Real}
    )
    _check_by_lag(K, P, w)
    T = float(promote_type(eltype(K), eltype(P), eltype(w)))
    A = Array{T}(undef, size(K)..., size(w, ndims(w)))
    _by_lag!(A, K, P, w, ())
    return A
end
function by_lag(
        K::AbstractArray{<:Real, 3}, P::AbstractMatrix{<:Real},
        w::AbstractVecOrMat{<:Real}
    )
    _check_by_lag(K, P, w)
    T = float(promote_type(eltype(K), eltype(P), eltype(w)))
    A = Array{T}(undef, size(K, 1), size(K, 2), size(w, ndims(w)), size(K, 3))
    for day in axes(K, 3)
        _by_lag!(A, K[:, :, day], P, w, (day,))
    end
    return A
end

@doc raw"""
Where people are when something happens to them a while after infection, such
as a report or a death, by days since infection.

A person infected in group ``h`` has had ``l`` days to move by the time it
happens, ``l`` days after infection:

```math
B_{g h l} = f_{hl} (P^l)_{gh},
```

where ``P`` is the movement over one day and ``f`` the chance that it happens
``l`` days after infection.
The first lag is day 0, before anyone has moved, as a `Convolution` in
ComposableRecurrences reads it.
This differs from `by_lag(K, P, w)`, which starts at day 1 as a `Recurrence`
does.
Using one where the other belongs moves everything by a day with no error.

The delay is the one for the group a person was infected in, wherever they go.
For a delay from another event, such as onset to report, "infected in" is the
group they were in at that event.

# Arguments
- `P`: where people are a day later, from [`movement`](@ref).
- `delay`: the chance that it happens 0, 1, 2, ... days after infection.
  A matrix has a row for each group that a person can be infected in.
  The chances add up to less than 1 when it doesn't happen to everyone, as for
  `risk .* delay`.

# Examples

```jldoctest
using ComposableStructure

place = strata(:place => [:north, :south]; moves = [(:north => :south) => 1])
B = by_lag(movement(place), [0.5, 0.5])
round.(B[:, 1, :]; digits = 2)

# output

2×2 Matrix{Float64}:
 0.5  0.18
 0.0  0.32
```
"""
function by_lag(
        P::AbstractMatrix{<:Real}, delay::AbstractVecOrMat{<:Real}
    )
    n, lags = size(P, 1), size(delay, ndims(delay))
    _check_by_lag(P, P, delay, "delay")
    T = float(promote_type(eltype(P), eltype(delay)))
    B = Array{T}(undef, n, n, lags)
    M = _plus_identity(zero(P), 1)
    for lag in 1:lags
        for h in 1:n, g in 1:n
            B[g, h, lag] = _weight(delay, h, lag) * M[g, h]
        end
        lag == lags || (M = M * P)
    end
    return B
end

function _by_lag!(A, K, P, w, day)
    M = K
    for lag in axes(A, 3)
        M = M * P
        for h in axes(A, 2), g in axes(A, 1)
            A[g, h, lag, day...] = _weight(w, h, lag) * M[g, h]
        end
    end
    return nothing
end
_weight(w::AbstractVector, h, lag) = w[lag]
_weight(w::AbstractMatrix, h, lag) = w[h, lag]

function _check_by_lag(K, P, w, name = "w")
    n = size(P, 1)
    size(P) == (n, n) && size(K, 1) == size(K, 2) == n || throw(
        DimensionMismatch(
            "`K` is for $(size(K, 1)) groups and `P` for $n"
        )
    )
    for h in 1:n
        total = zero(eltype(P))
        for g in 1:n
            total += P[g, h]
        end
        isapprox(total, 1; atol = 1.0e-6) || throw(
            ArgumentError(
                "column $h of `P` adds up to $total and not 1; `P` is where " *
                    "people are a day later, from `movement(people)`"
            )
        )
    end
    w isa AbstractVector || size(w, 1) == n || throw(
        DimensionMismatch("`$name` has $(size(w, 1)) rows for $n groups")
    )
    return nothing
end
