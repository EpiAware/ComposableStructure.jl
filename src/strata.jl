@doc raw"""
The groups that [`strata`](@ref) builds, on their own or multiplied together.

It is a vector with a named tuple for each group, so anything that reads a
vector of named tuples or a Tables.jl table can use it.
`people.age` is the age of each group.

`copy(people)` and `people[:]` are the same groups, with their matrices, moves
and neighbours, and `filter` keeps those of some groups.
Anything else that makes a new vector, such as `collect(people)` or
`people[1:2]`, gives the rows alone.

Internal: `levels`, `cells`, `settings`, `default`, `moves` and `neighbours` hold
what the groups were built from.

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
        M <: Tuple, N <: Tuple,
    } <: AbstractVector{T}
    "The levels of each part."
    levels::L
    "Which level of each part every group has."
    cells::C
    "The matrix of each part, for each setting."
    settings::S
    "The matrix of each part for a setting it doesn't name, or `nothing`."
    default::D
    "The moves between the levels of each part, or `nothing`."
    moves::M
    "Which levels of each part are next to each other, or `nothing`."
    neighbours::N

    function Strata{T}(
            levels, cells, settings, default, moves, neighbours
        ) where {T <: NamedTuple}
        types = map(
            typeof, (levels, cells, settings, default, moves, neighbours)
        )
        return new{T, types...}(
            levels, cells, settings, default, moves, neighbours
        )
    end
end

@doc raw"""
One part of a population: a name, its levels and how people in them meet.

Multiply parts with `*` to get every combination of their levels, with the
first part changing fastest, and drop combinations that don't exist with
`filter`.

Each keyword is a setting, a way of meeting that you name, such as `home` or
`work`.
Parts multiply within a setting, so work contacts are those by age times those
by place, and [`contacts`](@ref) adds the settings up.
Every part therefore needs a matrix for every setting that any of them names.

A setting is a matrix with a column for each level a person can be in and a row
for each level they can meet.
A survey table often has a row for each person asked, so transpose it first.
Use `I` when people only meet others in the same level.

People can also move from one level to another for good.
`moves = [(:north => :south) => 0.05]` moves people from the north to the south
at a rate of 0.05 a day, and [`movement`](@ref) says where they end up.
A rate can be a function of the person, such as
`p -> p.age == :old ? 0.01 : 0.05`.
People who visit and come back are contacts, not moves.

Levels can also be next to each other, such as ages in order or places that
share a border.
`neighbours = [:north => :mid, :mid => :south]` says so, and
[`neighbours`](@ref ComposableStructure.neighbours) gives the pairs of groups.
It says nothing about who meets or moves.

Build the groups once, before a fit, as Enzyme can't differentiate their
matrices.
The scales in [`contacts`](@ref) and [`movement`](@ref) can be fitted.

# Arguments
- `part`: the name and the levels, such as `:age => [:child, :adult]`.
- `matrix`: one matrix, or `I`, for every setting that isn't named.

# Keyword Arguments
- `moves`: a list of moves, each `(from => to) => rate`, with rates per day.
- `neighbours`: a list of pairs, each once or from both sides.
  `:mid => [:north, :south]` is two pairs, and `(:mid => :north) => 2` has a
  weight of 2 in place of 1.
  A matrix that is the same both ways, with 0 for levels that are not next to
  each other, does as well.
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
- [`mixing`](@ref): the infections in every group from each other group.
- [`movement`](@ref): where people are after some days.
"""
function strata(
        part::Pair{Symbol}, matrix = nothing;
        moves = nothing, neighbours = nothing, settings...
    )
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
        (default,), (_moves(moves, name, levels),),
        (_links(neighbours, name, levels),)
    )
end

# Any other call, such as a name that is not a symbol or two parts at once.
function strata(args...; kwargs...)
    throw(
        ArgumentError(
            "write one part at a time, a name and its levels, such as " *
                "`strata(:age => [:child, :adult])`, and multiply parts " *
                "with `*`"
        )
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
    return Matrix(_one_type(M))
end

# An array that mixes types of number, such as `Real[1 0.5; 0.5 1]`, with one
# type for all of them, taken from the numbers. Enzyme gives wrong gradients,
# with no error, for a copy of a mixed one. An array that has one type already
# is left alone, whatever its numbers are.
_one_type(x) = x
function _one_type(x::AbstractArray{T}) where {T <: Real}
    isconcretetype(T) && return x
    common = mapreduce(typeof, promote_type, x)
    isconcretetype(common) || throw(
        ArgumentError(
            "the numbers in $(summary(x)) have no type in common; convert " *
                "them to one type first"
        )
    )
    return convert(AbstractArray{common}, x)
end

# Whether the array that `_float_type` gives can hold the numbers in `x`. A
# `Vector{Real}` with the numbers of ForwardDiff or ReverseDiff in it doesn't
# fit, and the caller starts again with `_one_type(x)`. Plain numbers stay as
# they are, as Enzyme gives wrong gradients, with no error, when the types of
# the scales aren't known.
_fits_float(x) = true
_fits_float(x::AbstractArray{T}) where {T <: Real} =
    isconcretetype(T) || all(v -> float(v) isa float(T), x)

# The type of a result from arrays with these element types. An abstract one
# such as `Real` counts as `Float64`, which its numbers fit. It is swapped
# before the types are promoted, as `Real` would hide the others.
_float_type(Ts...) = float(promote_type(map(_no_abstract, Ts)...))
_no_abstract(T) = isconcretetype(T) ? T : float(T)

_matrix(M, name, n, setting) = _throw_matrix(M, name, setting)
function _matrix(M::AbstractMatrix, name, n, setting)
    throw(
        ArgumentError(
            "the matrix of `$name` for $setting has entries that are not " *
                "numbers; give every pair of levels a number, 0 for no " *
                "contacts"
        )
    )
end
_matrix(::Pair, name, n, setting) = strata()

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
_moves(people::Strata) = getfield(people, :moves)
_neighbours(people::Strata) = getfield(people, :neighbours)

Base.size(people::Strata) = size(first(_cells(people)))
Base.IndexStyle(::Type{<:Strata}) = IndexLinear()
Base.@propagate_inbounds function Base.getindex(
        people::Strata{T}, i::Int
    ) where {T}
    return T(map((l, cell) -> l[cell[i]], _levels(people), _cells(people)))
end

# A copy keeps the matrices and moves, where the method for arrays would give
# the rows alone.
function Base.copy(people::Strata{T}) where {T}
    return Strata{T}(
        map(copy, _levels(people)), map(copy, _cells(people)),
        map(each -> map(_copy, each), _settings(people)),
        map(_copy, _default(people)), map(_copy, _moves(people)),
        map(_copy, _neighbours(people))
    )
end
Base.getindex(people::Strata, ::Colon) = copy(people)
_copy(M::Union{AbstractMatrix, UniformScaling}) = copy(M)
_copy(::Nothing) = nothing
_copy(moves::Moves) =
    Moves(copy(moves.from), copy(moves.to), _copy_rates(moves.rates))
_copy(links::Links) =
    Links(copy(links.from), copy(links.to), copy(links.weights))
_copy_rates(rates::Vector) = copy(rates)
_copy_rates(rates::Tuple) = rates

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

# Every combination of the groups of `a` and `b`, with those of `a` changing
# fastest. The docstring of `strata` describes it.
function Base.:*(a::Strata, b::Strata)
    A, B = eltype(a), eltype(b)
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
        (_default(a)..., _default(b)...), (_moves(a)..., _moves(b)...),
        (_neighbours(a)..., _neighbours(b)...)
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
The groups for which `keep` is `true`, with the contacts between them, their
moves and their neighbours.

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
function Base.filter(keep, people::Strata)
    kept = findall(keep, people)
    isempty(kept) && throw(ArgumentError("the filter leaves no groups"))
    cells = map(cell -> cell[kept], _cells(people))
    return Strata{eltype(people)}(
        _levels(people), cells, _settings(people), _default(people),
        _moves(people), _neighbours(people)
    )
end
