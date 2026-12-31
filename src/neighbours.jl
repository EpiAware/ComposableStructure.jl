@doc raw"""
Which groups are next to each other, as [`neighbours`](@ref) gives it.

It is a list of pairs and not a matrix.
Groups are numbered in the order of `collect(people)`.

# Fields
- `from`, `to`: the two groups of each pair.
  Each pair is there once, with the lower number in `from`.
- `weights`: the weight of each pair.
- `totals`: the sum of the weights of the pairs that each group is in, which is
  0 for a group with no neighbours.
- `connected`: the number of the connected set that each group is in.
  You can get from any group of a set to any other by going from neighbour to
  neighbour, and a group with no neighbours is a set of its own.
  The sets are numbered 1, 2 and so on with no gaps, in the order of the first
  group of each, so `maximum(graph.connected)` is how many there are.
"""
struct Neighbours
    from::Vector{Int}
    to::Vector{Int}
    weights::Vector{Float64}
    totals::Vector{Float64}
    connected::Vector{Int}
end

function Base.show(io::IO, graph::Neighbours)
    pairs, sets = length(graph.from), maximum(graph.connected)
    return print(
        io, "Neighbours: $pairs $(pairs == 1 ? "pair" : "pairs") among ",
        "$(length(graph.totals)) groups, in $sets connected ",
        sets == 1 ? "set" : "sets"
    )
end

@doc raw"""
Which groups are next to each other, as a list of pairs.

Give each part its neighbours in [`strata`](@ref).
Ages next to each other, wards that share staff and places that share a border
are all the same thing here, and nothing needs a map.

In a product, two groups are neighbours if they are neighbours in one part and
the same in all the others.
`filter` drops the pairs of the groups that it drops.
That can cut the rest into sets with no path between them, and `connected` says
which set each group is in.

A smooth effect over the groups needs only this list.
Its size is often measured by the sum over pairs of the weight times the square
of the difference,

```math
\sum_{k} w_k (x_{a_k} - x_{b_k})^2,
```

where pair ``k`` joins the groups ``a_k`` and ``b_k`` with weight ``w_k``.

# Arguments
- `people`: the groups, from [`strata`](@ref).

# Returns
A [`Neighbours`](@ref ComposableStructure.Neighbours), with the plain vectors
`from`, `to`, `weights`, `totals` and `connected`.

# Examples

```jldoctest
using ComposableStructure
using ComposableStructure: neighbours

age = strata(
    :age => [:child, :adult, :old];
    neighbours = [:child => :adult, :adult => :old]
)
graph = neighbours(age)

# output

Neighbours: 2 pairs among 3 groups, in 1 connected set
```

Without the adults, nobody is left next to anyone:

```jldoctest
using ComposableStructure
using ComposableStructure: neighbours

age = strata(
    :age => [:child, :adult, :old];
    neighbours = [:child => :adult, :adult => :old]
)
neighbours(filter(p -> p.age != :adult, age)).connected

# output

2-element Vector{Int64}:
 1
 2
```

# See also
- [`adjacency`](@ref ComposableStructure.adjacency): the same as a matrix.
"""
function neighbours(people::Strata)
    all(isnothing, _neighbours(people)) && throw(
        ArgumentError(
            "say which levels are next to each other, such as " *
                "`strata(:$(first(_names(people))) => ...; neighbours = " *
                "[$(_example(first(_levels(people))))])`"
        )
    )
    from, to, weights = Int[], Int[], Float64[]
    index = _group_index(people)
    for (part, links) in enumerate(_neighbours(people))
        _add_pairs!(from, to, weights, links, part, index, _cells(people))
    end
    totals = zeros(length(people))
    for k in eachindex(weights)
        totals[from[k]] += weights[k]
        totals[to[k]] += weights[k]
    end
    return Neighbours(from, to, weights, totals, _connected(from, to, totals))
end

# The pairs of groups that are neighbours in one part and the same in the
# others.
_add_pairs!(from, to, weights, ::Nothing, part, index, cells) = nothing
function _add_pairs!(from, to, weights, links::Links, part, index, cells)
    groups_at = [Int[] for _ in axes(index, part)]
    for g in eachindex(cells[part])
        push!(groups_at[cells[part][g]], g)
    end
    for k in eachindex(links.weights), g in groups_at[links.from[k]]
        other = ntuple(
            i -> i == part ? links.to[k] : cells[i][g], Val(length(cells))
        )
        h = index[other...]
        # The filter dropped the other one.
        h == 0 && continue
        push!(from, min(g, h))
        push!(to, max(g, h))
        push!(weights, links.weights[k])
    end
    return nothing
end

# The connected set of each group, numbered in the order of the groups. Each
# group starts as its own set, and a pair joins the sets of its two groups.
function _connected(from, to, totals)
    first_in_set = collect(eachindex(totals))
    function find(g)
        while first_in_set[g] != g
            g = first_in_set[g] = first_in_set[first_in_set[g]]
        end
        return g
    end
    for (a, b) in zip(from, to)
        low, high = minmax(find(a), find(b))
        first_in_set[high] = low
    end
    number = zeros(Int, length(totals))
    sets = 0
    for g in eachindex(number)
        start = find(g)
        number[g] = start == g ? (sets += 1) : number[start]
    end
    return number
end

@doc raw"""
Which groups are next to each other, as a matrix with a row and a column for
each group.

[`neighbours`](@ref ComposableStructure.neighbours) gives the same as a list,
which is much smaller when there are many groups.

# Arguments
- `people`: the groups, from [`strata`](@ref).

# Keyword Arguments
- `form`: what is in the matrix.
  - `:binary`, the default, has 1 for neighbours.
  - `:weighted` has the weight of each pair.
  - `:average` has the weights divided by the sum of their row, so
    `adjacency(people; form = :average) * x` is the average of `x` over the
    neighbours of each group.
    A group with no neighbours has a row of zeros, and so an average of 0.

Everything else is 0 in all three.

# Examples

```jldoctest
using ComposableStructure
using ComposableStructure: adjacency

age = strata(
    :age => [:child, :adult, :old];
    neighbours = [:child => :adult, (:adult => :old) => 3]
)
adjacency(age; form = :average)

# output

3×3 Matrix{Float64}:
 0.0   1.0  0.0
 0.25  0.0  0.75
 0.0   1.0  0.0
```
"""
function adjacency(people::Strata; form::Symbol = :binary)
    form in (:binary, :weighted, :average) || throw(
        ArgumentError(
            "`form` is `:binary`, `:weighted` or `:average`, got `:$form`"
        )
    )
    graph = neighbours(people)
    W = zeros(length(people), length(people))
    for (a, b, weight) in zip(graph.from, graph.to, graph.weights)
        W[a, b] = W[b, a] = form === :binary ? 1.0 : weight
    end
    form === :average || return W
    for b in axes(W, 2), a in axes(W, 1)
        iszero(W[a, b]) || (W[a, b] /= graph.totals[a])
    end
    return W
end
