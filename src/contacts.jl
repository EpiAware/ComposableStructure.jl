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
  the contacts at school.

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
    _check_scales(given, keys(settings))
    isempty(settings) && return _contacts(
        (_only_default(people),), (true,), _cells(people)
    )
    all_scales = merge(map(Returns(true), settings), given)
    return _contacts(values(settings), values(all_scales), _cells(people))
end

function _contacts(settings, scales, cells)
    groups = eachindex(first(cells))
    return [_sum(settings, scales, cells, g, h) for g in groups, h in groups]
end

# The sum over settings and the product over parts for one pair of groups.
@inline _sum(settings::Tuple{Any}, scales, cells, g, h) =
    float(only(scales) * _product(only(settings), cells, g, h))
@inline function _sum(settings::Tuple, scales, cells, g, h)
    return float(first(scales) * _product(first(settings), cells, g, h)) +
        _sum(Base.tail(settings), Base.tail(scales), cells, g, h)
end
@inline _product(matrices::Tuple{Any}, cells, g, h) =
    only(matrices)[only(cells)[g], only(cells)[h]]
@inline function _product(matrices::Tuple, cells, g, h)
    return first(matrices)[first(cells)[g], first(cells)[h]] *
        _product(Base.tail(matrices), Base.tail(cells), g, h)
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

function _check_scales(given, settings)
    for (name, scale) in pairs(given)
        name in settings || throw(
            ArgumentError(
                "`$name` is not a setting of these groups, which have " *
                    (isempty(settings) ? "none" : _list(settings))
            )
        )
        scale isa Real || throw(
            ArgumentError("the scale of `$name` has to be a number")
        )
        isfinite(scale) && scale >= 0 || throw(
            DomainError(scale, "the scale of `$name` has to be 0 or more")
        )
    end
    return nothing
end
