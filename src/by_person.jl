@doc raw"""
A table with a row for every person in a population, infected or not, from the
size of each group and the cases of an outbreak.

The first rows are the cases, in their own order, with a column for each part
of the groups and then the columns of the case.
After them comes a row for each person who was never infected, group by group,
where every column of a case but `group` is `missing`.

It is a vector of named tuples, so `DataFrame` reads it.

# Arguments
- `people`: the groups, from [`strata`](@ref).
- `sizes`: the number of people in each group, cases included.
- `cases`: a vector with a named tuple for each case, such as
  `tree.individuals` from a tree of infections.
  Each has a `group`, the number of the case's group in `people`.

# Examples

```jldoctest
using ComposableStructure

arm = strata(:arm => ["control", "vaccine"])
cases = [(group = 1, day = 3), (group = 2, day = 5)]
by_person(arm, [2, 3], cases)

# output

5-element Vector{@NamedTuple{arm::String, group::Int64, day::Union{Missing, Int64}}}:
 (arm = "control", group = 1, day = 3)
 (arm = "vaccine", group = 2, day = 5)
 (arm = "control", group = 1, day = missing)
 (arm = "vaccine", group = 2, day = missing)
 (arm = "vaccine", group = 2, day = missing)
```

# See also
- [`by_day`](@ref): a table by group and day.
"""
function by_person(
        people::Strata, sizes::AbstractVector{<:Real},
        cases::AbstractVector{<:NamedTuple}
    )
    length(sizes) == length(people) || throw(
        DimensionMismatch(
            "`sizes` has $(length(sizes)) numbers for $(length(people)) " *
                "groups, in the order of `collect(people)`"
        )
    )
    for (g, size) in enumerate(sizes)
        isinteger(size) && size >= 0 || throw(
            ArgumentError(
                "the size of group $g has to be a whole number of people, " *
                    "got $size"
            )
        )
    end
    Case = _case_type(cases)
    _check_case_columns(people, fieldnames(Case))
    never = Int.(sizes)
    for (i, case) in enumerate(cases)
        never[_group_of(case, i, people)] -= 1
    end
    _check_sizes(people, sizes, never)
    Row = _person_type(eltype(people), Case)
    rows = Row[merge(people[case.group], case) for case in cases]
    names = fieldnames(Case)
    unseen = NamedTuple{names}(ntuple(Returns(missing), length(names)))
    for g in eachindex(people)
        row = Row(merge(people[g], unseen, (; group = g)))
        append!(rows, Iterators.repeated(row, never[g]))
    end
    return rows
end
function by_person(people::Strata, sizes, cases)
    throw(
        ArgumentError(
            "write `by_person(people, sizes, cases)`, with a number for each " *
                "group and a vector with a named tuple for each case; " *
                "`NamedTuple.(eachrow(cases))` gives one from a `DataFrame`"
        )
    )
end

# The type of a case, which is not known from vectors of mixed ones.
function _case_type(cases::AbstractVector{C}) where {C <: NamedTuple}
    isconcretetype(C) && return C
    isempty(cases) && return @NamedTuple{group::Int}
    names = keys(first(cases))
    all(case -> keys(case) == names, cases) || throw(
        ArgumentError("every case needs the same columns, in the same order")
    )
    types = map(names) do name
        Union{unique(typeof(case[name]) for case in cases)...}
    end
    return NamedTuple{names, Tuple{types...}}
end

# A row for a person: their group, and what a case has or `missing`.
function _person_type(
        ::Type{NamedTuple{P, A}}, ::Type{NamedTuple{C, B}}
    ) where {P, A, C, B}
    types = ntuple(length(C)) do i
        C[i] === :group ? Int : Union{Missing, fieldtype(B, i)}
    end
    return NamedTuple{(P..., C...), Tuple{fieldtypes(A)..., types...}}
end

function _check_case_columns(people, names)
    :group in names || throw(
        ArgumentError(
            "each case needs a `group`, the number of its group in the order " *
                "of `collect(people)`; `findfirst(==((; age, place)), people)` " *
                "gives it from the levels"
        )
    )
    both = filter(in(_names(people)), names)
    isempty(both) || throw(
        ArgumentError(
            "the cases have a column $(_list(both)), which comes from the " *
                "groups; leave it out of the cases"
        )
    )
    return nothing
end

function _group_of(case, i, people)
    g = case.group
    g isa Integer && g in eachindex(people) && return Int(g)
    throw(
        ArgumentError(
            "the group of case $i is `$g`, and has to be a number from 1 to " *
                "$(length(people))"
        )
    )
end

function _check_sizes(people, sizes, never)
    g = findfirst(<(0), never)
    g === nothing || throw(
        ArgumentError(
            "group $g, $(people[g]), has $(Int(sizes[g]) - never[g]) cases " *
                "and only $(Int(sizes[g])) people"
        )
    )
    return nothing
end
