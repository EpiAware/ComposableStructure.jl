@doc raw"""
The groups that [`strata`](@ref) builds, on their own or multiplied together.

It is a vector with a named tuple for each group, so anything that reads a
vector of named tuples or a Tables.jl table can use it.
`people.age` is the age of each group.

Inside are the `levels` of each part, the `cells`, which say the level of each
part that every group has, and the matrices of each part, in `settings` for the
settings it names and in `default` for the others.

# Examples

```jldoctest
using ComposableStructure

people = strata(:age => [:child, :adult]) * strata(:place => [:north, :south])
people[3]

# output

(age = :child, place = :south)
```
"""
struct Strata{
        T <: NamedTuple, L <: Tuple, C <: Tuple, S <: NamedTuple, D <: Tuple,
    } <: AbstractVector{T}
    "The levels of each part."
    levels::L
    "Which level of each part every group has."
    cells::C
    "The matrix of each part, for each setting."
    settings::S
    "The matrix of each part for a setting it doesn't name, or `nothing`."
    default::D

    function Strata{T}(levels, cells, settings, default) where {T <: NamedTuple}
        types = map(typeof, (levels, cells, settings, default))
        return new{T, types...}(levels, cells, settings, default)
    end
end

@doc raw"""
One part of a population: a name, its levels and how people in them meet.

Multiply parts with `*` to get every combination of their levels, and drop
combinations that don't exist with `filter`.

Each keyword is a setting, a way of meeting that you name, such as `home` or
`work`.
Parts multiply within a setting, and [`contacts`](@ref) adds the settings up.

A setting is a matrix with a column for each level a person can be in and a row
for each level they can meet.
A survey table often has a row for each person asked, so transpose it first.
Use `I` when people only meet others in the same level.

Build the groups once, before a fit, as Enzyme can't differentiate their
matrices.
The scales in [`contacts`](@ref) can be fitted.

# Arguments
- `part`: the name and the levels, such as `:age => [:child, :adult]`.
- `matrix`: one matrix, or `I`, for every setting that isn't named.

# Keyword Arguments
- `settings`: a matrix, or `I`, for each setting.

# Examples

```jldoctest
using ComposableStructure, LinearAlgebra

age = strata(:age => [:child, :adult, :old]; home = ones(3, 3))
place = strata(:place => [:north, :south]; home = I)
people = filter(p -> !(p.age == :old && p.place == :south), age * place)
length(people)

# output

5
```

# See also
- [`contacts`](@ref): the contacts between every pair of groups.
"""
function strata(part::Pair{Symbol}, matrix = nothing; settings...)
    name, list = part
    list isa Union{AbstractVector, Tuple} || throw(
        ArgumentError(
            "give the levels of `$name` as a list, such as " *
                "`:$name => [:a, :b]`, got $(repr(list))"
        )
    )
    levels = collect(list)
    isempty(levels) && throw(ArgumentError("`$name` has no levels"))
    allunique(levels) || throw(
        ArgumentError("`$name` has the same level more than once")
    )
    n = length(levels)
    default = _matrix(matrix, name, n, "every setting")
    each = map(keys(settings), values(values(settings))) do setting, M
        M === nothing && _throw_matrix(M, name, "`$setting`")
        (_matrix(M, name, n, "`$setting`"),)
    end
    return Strata{NamedTuple{(name,), Tuple{eltype(levels)}}}(
        (levels,), (collect(1:n),), NamedTuple{keys(settings)}(each),
        (default,)
    )
end

# A matrix of contacts, checked against the `n` levels of a part.
_matrix(::Nothing, name, n, setting) = nothing
function _matrix(J::UniformScaling, name, n, setting)
    _check_contact(J.λ, name, setting)
    return J
end
function _matrix(M::AbstractMatrix{<:Real}, name, n, setting)
    size(M) == (n, n) || throw(
        DimensionMismatch(
            "`$name` has $n $(n == 1 ? "level" : "levels"), so its matrix " *
                "for $setting is $n × $n, got $(join(size(M), " × "))"
        )
    )
    foreach(x -> _check_contact(x, name, setting), M)
    return Matrix(M)
end
_matrix(M, name, n, setting) = _throw_matrix(M, name, setting)

@noinline function _throw_matrix(M, name, setting)
    throw(
        ArgumentError(
            "`$name` needs a matrix for $setting, or `I` if people only " *
                "meet within the same `$name`, got $(_what(M))"
        )
    )
end

_what(M) = summary(M)
_what(::Nothing) = "nothing"

function _check_contact(x, name, setting)
    isfinite(x) && x >= 0 && return nothing
    throw(
        DomainError(
            x, "contacts by `$name` for $setting have to be 0 or more"
        )
    )
end

# == Groups as a vector and a table ==

# The fields are read with `getfield`, as `people.age` is a column.
_names(::Strata{T}) where {T} = fieldnames(T)
_levels(people::Strata) = getfield(people, :levels)
_cells(people::Strata) = getfield(people, :cells)
_settings(people::Strata) = getfield(people, :settings)
_default(people::Strata) = getfield(people, :default)

Base.size(people::Strata) = size(first(_cells(people)))
Base.IndexStyle(::Type{<:Strata}) = IndexLinear()
Base.@propagate_inbounds function Base.getindex(
        people::Strata{T}, i::Int
    ) where {T}
    return T(map((l, cell) -> l[cell[i]], _levels(people), _cells(people)))
end

Base.propertynames(people::Strata) = _names(people)
function Base.getproperty(people::Strata, name::Symbol)
    part = findfirst(==(name), _names(people))
    part === nothing && throw(
        ArgumentError(
            "there is no `$name` in these groups, which have " *
                _list(_names(people))
        )
    )
    return _levels(people)[part][_cells(people)[part]]
end

_list(names) = join(("`$name`" for name in names), ", ", " and ")

# == Products and filters ==

@doc raw"""
Every combination of the groups of `a` and `b`, with the groups of `a` changing
fastest.

Contacts multiply within a setting: work contacts are those by age times those
by place.
Both sides therefore need a matrix for every setting that either names.

# Arguments
- `a`, `b`: parts, or products of them, from [`strata`](@ref).

# Examples

```jldoctest
using ComposableStructure

people = strata(:age => [:child, :adult]) * strata(:place => [:north, :south])
people.age

# output

4-element Vector{Symbol}:
 :child
 :adult
 :child
 :adult
```
"""
function Base.:*(a::Strata{A}, b::Strata{B}) where {A, B}
    twice = filter(in(fieldnames(B)), fieldnames(A))
    isempty(twice) || throw(
        ArgumentError(
            "both sides of `*` have $(_list(twice)); use each part once"
        )
    )
    T = NamedTuple{
        (fieldnames(A)..., fieldnames(B)...),
        Tuple{fieldtypes(A)..., fieldtypes(B)...},
    }
    cells = (
        map(cell -> repeat(cell; outer = length(b)), _cells(a))...,
        map(cell -> repeat(cell; inner = length(a)), _cells(b))...,
    )
    names = keys(merge(_settings(a), _settings(b)))
    settings = map(names) do setting
        (_setting(a, setting)..., _setting(b, setting)...)
    end
    return Strata{T}(
        (_levels(a)..., _levels(b)...), cells, NamedTuple{names}(settings),
        (_default(a)..., _default(b)...)
    )
end

# The matrices of a setting, one for each part.
function _setting(people::Strata, setting::Symbol)
    haskey(_settings(people), setting) && return _settings(people)[setting]
    for (name, M) in zip(_names(people), _default(people))
        M === nothing && throw(
            ArgumentError(
                "`$name` says nothing about `$setting`; give " *
                    "`strata(:$name => ...)` a matrix, `$setting = ...`, or " *
                    "`$setting = I` if people only meet within the same " *
                    "`$name`"
            )
        )
    end
    return _default(people)
end

@doc raw"""
The groups for which `keep` is `true`, with the contacts between them.

# Arguments
- `keep`: a function of one group, a named tuple such as
  `(age = :old, place = :south)`.
- `people`: the groups, from [`strata`](@ref).

# Examples

```jldoctest
using ComposableStructure

people = strata(:age => [:child, :old]) * strata(:place => [:north, :south])
filter(p -> p.age == :child || p.place == :north, people).place

# output

3-element Vector{Symbol}:
 :north
 :north
 :south
```
"""
function Base.filter(keep, people::Strata{T}) where {T}
    kept = findall(keep, people)
    isempty(kept) && throw(ArgumentError("the filter leaves no groups"))
    cells = map(cell -> cell[kept], _cells(people))
    return Strata{T}(
        _levels(people), cells, _settings(people), _default(people)
    )
end
