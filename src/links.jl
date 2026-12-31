# Which levels of one part are next to each other: each pair once, with the
# lower level first, and its weight.
struct Links
    from::Vector{Int}
    to::Vector{Int}
    weights::Vector{Float64}
end

_links(::Nothing, name, levels) = nothing
function _links(list, name, levels)
    list isa Union{AbstractVector, Tuple} && all(p -> p isa Pair, list) ||
        throw(
        ArgumentError(
            "write the neighbours of `$name` as a list of pairs, such as " *
                "`neighbours = [$(_example(levels))]`, or as a matrix"
        )
    )
    links, seen = Links(Int[], Int[], Float64[]), Dict{Tuple{Int, Int}, Real}()
    for item in list
        pair, weight = first(item) isa Pair ? item : item => 1
        weight isa Real && isfinite(weight) && weight > 0 || throw(
            ArgumentError(
                "the weight of `$(repr(pair))` has to be a number above 0"
            )
        )
        here = _place(first(pair), name, levels)
        for level in _next_to(last(pair), levels, pair)
            there = _place(level, name, levels)
            here == there && throw(
                ArgumentError(
                    "$(repr(level)) of `$name` can't be its own neighbour"
                )
            )
            # A list for each region names a pair from both sides.
            ends = minmax(here, there)
            known = get!(seen, ends, weight)
            known == weight || throw(
                ArgumentError(
                    "`$(repr(pair))` of `$name` has two weights, $known and " *
                        "$weight"
                )
            )
            length(seen) > length(links.from) && _push!(links, ends..., weight)
        end
    end
    return links
end
function _links(M::AbstractMatrix, name, levels)
    n = length(levels)
    size(M) == (n, n) || throw(
        DimensionMismatch(
            "`$name` has $n $(n == 1 ? "level" : "levels"), so the matrix of " *
                "its neighbours is $n × $n, got $(join(size(M), " × "))"
        )
    )
    all(w -> w isa Real && isfinite(w) && w >= 0, M) || throw(
        ArgumentError(
            "the neighbours of `$name` have to be numbers, 0 for levels that " *
                "are not next to each other and a weight, such as 1, for " *
                "those that are"
        )
    )
    links = Links(Int[], Int[], Float64[])
    for j in 1:n, i in 1:j
        M[i, j] == M[j, i] || throw(
            ArgumentError(
                "neighbours go both ways, and the matrix for `$name` has " *
                    "$(M[i, j]) for $(repr(levels[i])) and " *
                    "$(repr(levels[j])) one way and $(M[j, i]) the other; " *
                    "use `moves` for what goes one way"
            )
        )
        iszero(M[i, j]) && continue
        i == j && throw(
            ArgumentError(
                "$(repr(levels[i])) of `$name` can't be its own neighbour, " *
                    "so the diagonal of the matrix has to be 0"
            )
        )
        _push!(links, i, j, M[i, j])
    end
    return links
end

# The levels on the right of a pair, which can be one or a list of them. A level
# can be a list itself, such as the ages `0:4`.
function _next_to(x, levels, pair)
    any(isequal(x), levels) && return (x,)
    x isa Union{AbstractVector, Tuple} && return x
    x isa Pair && throw(
        ArgumentError(
            "put brackets around the pair to give it a weight, such as " *
                "`($(repr(first(pair))) => $(repr(first(x)))) => " *
                "$(repr(last(x)))`"
        )
    )
    return (x,)
end

function _push!(links, from, to, weight)
    push!(links.from, from)
    push!(links.to, to)
    push!(links.weights, weight)
    return nothing
end
