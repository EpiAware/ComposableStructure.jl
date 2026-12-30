@doc raw"""
The infections in every group caused by one infected person in each group, as a
matrix.

`R` is the number of people one infected person in a group infects, and the
contacts only say whom:

```math
K_{gh} = R_h \frac{C_{gh}}{\sum_{i} C_{ih}},
```

where ``C`` is [`contacts`](@ref)`(people)`, so column ``h`` adds up to
``R_h``.

Scaling a setting therefore changes who is infected, but not how many.
When fewer contacts should mean fewer infections, multiply the contacts by the
chance `p` that one of them leads to an infection, `p * contacts(people)`, and
use that matrix in place of this one.

# Arguments
- `people`: the groups, from [`strata`](@ref).
- `R`: a number for everyone, a vector with a number for each group, or a
  matrix with a row for each group and a column for each day.

# Keyword Arguments
- `scales`: a number, or a vector with a number for each day, that multiplies
  the contacts of a setting, as for [`contacts`](@ref).

A value by day gives a matrix for each day, `[g, h, day]`.

# Examples

```jldoctest
using ComposableStructure

age = strata(:age => [:child, :adult], [6 1; 2 4])
mixing(age, [2.0, 1.0])

# output

2×2 Matrix{Float64}:
 1.5  0.2
 0.5  0.8
```
"""
function mixing(people::Strata, R = 1; scales...)
    haskey(scales, :R) && throw(
        ArgumentError("`R` goes after the groups, as in `mixing(people, R)`")
    )
    _fits_float(R) || return mixing(people, _one_type(R); scales...)
    _check_R(R, length(people))
    C = contacts(people; scales...)
    return _mixing(C, R, people)
end

# What R means for a group: the infections one infected person in it causes.
# The contacts of group `h` add up to `total`.
_infections(contact, total, R) = R * contact / total

# Filled by loops, as Enzyme can't follow a comprehension that holds an `R` that
# is fixed next to contacts that are not.
function _mixing(C::Matrix, R::Union{Real, AbstractVector}, people)
    totals = _totals(C, people)
    K = zeros(_float_type(eltype(C), eltype(R)), size(C))
    for h in axes(C, 2), g in axes(C, 1)
        K[g, h] = _infections(C[g, h], totals[h], _of(R, h))
    end
    return K
end
function _mixing(C::Matrix, R::AbstractMatrix, people)
    totals = _totals(C, people)
    K = zeros(_float_type(eltype(C), eltype(R)), size(C)..., size(R, 2))
    for day in axes(R, 2), h in axes(C, 2), g in axes(C, 1)
        K[g, h, day] = _infections(C[g, h], totals[h], R[h, day])
    end
    return K
end
function _mixing(C::Array{<:Any, 3}, R, people)
    R isa AbstractMatrix && size(R, 2) != size(C, 3) && throw(
        DimensionMismatch(
            "`R` covers $(size(R, 2)) days and the scales $(size(C, 3))"
        )
    )
    totals = _totals(C, people)
    K = zeros(_float_type(eltype(C), eltype(R)), size(C))
    for day in axes(C, 3), h in axes(C, 2), g in axes(C, 1)
        K[g, h, day] = _infections(C[g, h, day], totals[h, day], _of(R, h, day))
    end
    return K
end

_of(R::Real, h, day = 1) = R
_of(R::AbstractVector, h, day = 1) = R[h]
_of(R::AbstractMatrix, h, day) = R[h, day]

# The contacts of each group, by day if they change over time.
function _totals(C, people)
    totals = [_total(C, i) for i in CartesianIndices(Base.tail(size(C)))]
    for i in CartesianIndices(totals)
        totals[i] > 0 || throw(
            ArgumentError(
                "$(people[i[1]]) meets nobody, so there is nobody to infect"
            )
        )
    end
    return totals
end
function _total(C, i)
    total = zero(eltype(C))
    for g in axes(C, 1)
        total += C[g, i]
    end
    return total
end

function _check_R(R, n)
    R isa Union{Real, AbstractVecOrMat{<:Real}} || throw(
        ArgumentError(
            "`R` has to be a number, a vector with a number for each group, " *
                "or a matrix with a row for each group and a column for each " *
                "day"
        )
    )
    R isa Real || size(R, 1) == n || throw(
        DimensionMismatch(
            R isa AbstractVector ?
                "`R` has $(length(R)) numbers for $n groups, in the order of " *
                "`collect(people)`" :
                "`R` is $(size(R, 1)) × $(size(R, 2)) and needs a row for " *
                "each of the $n groups and a column for each day"
        )
    )
    _check_positive(R, "`R`")
    return nothing
end
