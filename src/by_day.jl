@doc raw"""
A table with a row for each group and day, from matrices with a row for each
group and a column for each day.

It is a vector of named tuples, so `DataFrame` and plotting packages read it.
The groups change fastest, in the order of `people`.

Without matrices, `by_day(people, days)` has the groups and days alone, which
is the table a formula needs for a number by group and day.

# Arguments
- `people`: the groups, from [`strata`](@ref).
- `days`: the day of each column, such as `1:40`.
  Without it the columns of the matrices are numbered from 1.

# Keyword Arguments
- `values`: the matrices, each named as its column of the table, such as
  `infections = y`.

# Examples

```jldoctest
using ComposableStructure

place = strata(:place => [:north, :south])
by_day(place; infections = [1 2 4; 0 1 1])[1:3]

# output

3-element Vector{@NamedTuple{place::Symbol, day::Int64, infections::Int64}}:
 (place = :north, day = 1, infections = 1)
 (place = :south, day = 1, infections = 0)
 (place = :north, day = 2, infections = 2)
```

The groups and days alone:

```jldoctest
using ComposableStructure

place = strata(:place => [:north, :south])
by_day(place, 1:2)

# output

4-element Vector{@NamedTuple{place::Symbol, day::Int64}}:
 (place = :north, day = 1)
 (place = :south, day = 1)
 (place = :north, day = 2)
 (place = :south, day = 2)
```
"""
function by_day(people::Strata, days = nothing; values...)
    columns = NamedTuple(values)
    column_days = _days_of(days, columns)
    _check_by_day(columns, people, column_days)
    return _table(people, collect(column_days), columns)
end

# The size of the table is known, so no row is added at the end of a vector.
# Enzyme's reverse mode loses gradient, with no error, when a vector of rows
# like these grows. It also can't follow a comprehension here when one column is
# data and another is fitted.
function _table(people::Strata{T}, days, columns) where {T}
    rows = Vector{_row_type(T, eltype(days), columns)}(
        undef, length(people) * length(days)
    )
    for d in eachindex(days), g in eachindex(people)
        entries = map(y -> y[g, d], columns)
        rows[(d - 1) * length(people) + g] =
            merge(people[g], (; day = days[d]), entries)
    end
    return rows
end
function _row_type(::Type{T}, ::Type{D}, columns::NamedTuple) where {T, D}
    names = (fieldnames(T)..., :day, keys(columns)...)
    types = (fieldtypes(T)..., D, map(eltype, values(columns))...)
    return NamedTuple{names, Tuple{types...}}
end

_days_of(days, columns) = days
_days_of(::Nothing, columns) = Base.OneTo(size(first(columns), 2))
function _days_of(::Nothing, ::NamedTuple{()})
    throw(
        ArgumentError(
            "give the days, such as `by_day(people, 1:40)`, or a matrix for " *
                "each column of the table, such as `infections = y`"
        )
    )
end
function _days_of(day::Real, columns)
    throw(
        ArgumentError("give the days as a list, such as `1:$day`, got `$day`")
    )
end

function _check_by_day(columns, people, days)
    :day in _names(people) && throw(
        ArgumentError(
            "the groups already have a part called `day`; leave it out, as " *
                "`by_day` adds the days"
        )
    )
    wanted = (length(people), length(days))
    for (name, y) in pairs(columns)
        y isa AbstractMatrix && size(y) == wanted || throw(
            DimensionMismatch(
                "`$name` has to be a matrix of $(wanted[1]) groups × " *
                    "$(wanted[2]) days, got $(summary(y))"
            )
        )
        name in (_names(people)..., :day) && throw(
            ArgumentError("the table already has a column `$name`")
        )
    end
    return nothing
end
