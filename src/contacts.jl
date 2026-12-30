@doc raw"""
The contacts between every pair of groups, as a matrix.

Element `[g, h]` is the contacts one person in group `h` has with people in
group `g`, in the order of `people`:

```math
C_{gh} = \sum_{s} w_s \prod_{p} M^{(p, s)}_{g_p h_p},
```

where ``M^{(p, s)}`` is the matrix of part ``p`` for setting ``s``, ``g_p`` the
level of part ``p`` that group ``g`` has, and ``w_s`` the scale of the setting,
1 unless given.

# Arguments
- `people`: the groups, from [`strata`](@ref).

# Keyword Arguments
- `scales`: a number that multiplies a setting, such as `school = 0.5` for half
  the contacts at school, or a vector with a number for each day.
  With a vector the result has a matrix for each day, `[g, h, day]`.

# Examples

```jldoctest
using ComposableStructure

age = strata(:age => [:child, :adult]; home = [2 1; 1 2], school = [6 1; 1 0])
contacts(age; school = 0.5)

# output

2×2 Matrix{Float64}:
 5.0  1.5
 1.5  2.0
```
"""
function contacts(people::Strata; scales...)
    settings = _settings(people)
    given = values(scales)
    all(map(_fits_float, values(given))) ||
        return contacts(people; map(_one_type, given)...)
    _check_scales(given, keys(settings))
    isempty(settings) && return _contacts(
        nothing, (_only_default(people),), (true,), _cells(people)
    )
    all_scales = values(merge(map(Returns(true), settings), given))
    days = _days(all_scales)
    return _contacts(days, values(settings), all_scales, _cells(people))
end

function _contacts(::Nothing, settings, scales, cells)
    groups = eachindex(first(cells))
    return [_sum(settings, scales, cells, g, h) for g in groups, h in groups]
end
function _contacts(days, settings, scales, cells)
    # One matrix of scales, as Enzyme can't follow vectors held in a tuple.
    W = _scales_by_day(scales, days)
    n = length(first(cells))
    C = zeros(eltype(W), n, n, days)
    # `map` over tuples keeps the type of each entry, and `foreach` does not.
    map(ntuple(identity, length(settings)), settings) do s, matrices
        _add_setting!(C, view(W, s, :), matrices, cells)
    end
    return C
end

function _add_setting!(C, scale, matrices, cells)
    for day in axes(C, 3), h in axes(C, 2), g in axes(C, 1)
        C[g, h, day] += scale[day] * _product(matrices, cells, g, h)
    end
    return nothing
end

# The number of days that scales cover, or `nothing` when none changes.
_days(::Tuple{Vararg{Real}}) = nothing
function _days(scales::Tuple)
    lengths = map(_ndays, scales)
    n = maximum(lengths)
    all(i -> scales[i] isa Real || lengths[i] == n, eachindex(scales)) || throw(
        DimensionMismatch("the scales by day don't cover the same days")
    )
    return n
end
_ndays(::Real) = 0
_ndays(scale::AbstractVector) = length(scale)

function _scales_by_day(scales, days)
    T = _float_type(map(eltype, scales)...)
    W = zeros(T, length(scales), days)
    map(ntuple(identity, length(scales)), scales) do s, scale
        for day in axes(W, 2)
            W[s, day] = _on(scale, day)
        end
    end
    return W
end
_on(scale::Real, day) = scale
_on(scale::AbstractVector, day) = scale[day]

# The sum over settings and the product over parts for one pair of groups.
@inline _sum(settings::Tuple{Any}, scales, cells, g, h) =
    float(only(scales) * _product(only(settings), cells, g, h))
@inline function _sum(settings::Tuple, scales, cells, g, h)
    return float(first(scales) * _product(first(settings), cells, g, h)) +
        _sum(Base.tail(settings), Base.tail(scales), cells, g, h)
end
# The levels are checked when the groups are built.
@inline _product(matrices::Tuple{Any}, cells, g, h) =
    @inbounds only(matrices)[only(cells)[g], only(cells)[h]]
@inline function _product(matrices::Tuple, cells, g, h)
    entry = @inbounds first(matrices)[first(cells)[g], first(cells)[h]]
    return entry * _product(Base.tail(matrices), Base.tail(cells), g, h)
end

# The matrices to use when no part names a setting.
function _only_default(people::Strata)
    for (name, M) in zip(_names(people), _default(people))
        M === nothing && throw(
            ArgumentError(
                "say how people meet by `$name`: give " *
                    "`strata(:$name => ...)` a matrix, or `I` if people " *
                    "only meet within the same `$name`"
            )
        )
    end
    return _default(people)
end

# `map` over tuples, as Enzyme can't follow a loop over scales of which some are
# fixed vectors.
function _check_scales(given, settings)
    map(keys(given), values(given)) do name, scale
        _check_scale(name, scale, settings)
    end
    return nothing
end
function _check_scale(name, scale, settings)
    name in settings || throw(
        ArgumentError(
            "`$name` is not a setting of these groups, which have " *
                (isempty(settings) ? "none" : _list(settings))
        )
    )
    scale isa Union{Real, AbstractVector{<:Real}} || throw(
        ArgumentError(
            "the scale of `$name` has to be a number, or a vector with " *
                "a number for each day"
        )
    )
    _check_positive(scale, "the scale of `$name`")
    return nothing
end

function _check_positive(values, what)
    for x in values
        isfinite(x) && x >= 0 || throw(
            DomainError(x, "$what has to be 0 or more")
        )
    end
    return nothing
end
