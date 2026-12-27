@doc raw"""
A table with a row for each group and day, from matrices with a row for each
group and a column for each day.

It is a vector of named tuples, so `DataFrame` and plotting packages read it.

# Arguments
- `people`: the groups, from [`strata`](@ref).
- `days`: the day of each column.
  Without it they are numbered from 1.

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
"""
function by_day(people::Strata, days = nothing; values...)
    columns = NamedTuple(values)
    isempty(columns) && throw(
        ArgumentError(
            "give a matrix for each column of the table, such as " *
                "`infections = y`"
        )
    )
    n = size(first(columns), 2)
    column_days = days === nothing ? Base.OneTo(n) : days
    _check_by_day(columns, people, column_days)
    return [
        merge(people[g], (; day), map(y -> y[g, d], columns))
            for (d, day) in enumerate(column_days) for g in eachindex(people)
    ]
end

function _check_by_day(columns, people, days)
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
