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

`P = movement(people)` is where people are a day later, and
`Recurrence(Moving(w, P); coupling = K)` in ComposableRecurrences is a renewal
model in which people move after they are infected.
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
    all(map(_fits_float, values(given))) ||
        return move_rates(people; map(_one_type, given)...)
    _check_move_scales(given, people)
    names, n = _names(people), length(people)::Int
    ones_by_part = NamedTuple{names}(map(Returns(true), names))
    all_scales = values(merge(ones_by_part, given))
    T = _float_type(map(eltype, all_scales)...)
    Q = zeros(T, (n, n))
    index = _group_index(people)
    parts = ntuple(identity, length(names))
    map(parts, _moves(people), all_scales) do part, moves, scale
        _add_rates!(Q, people, index, part, moves, scale)
    end
    return Q
end

function _check_move_scales(given, people)
    map(keys(given), values(given)) do name, scale
        _check_move_scale(name, scale, people)
    end
    return nothing
end
function _check_move_scale(name, scale, people)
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
