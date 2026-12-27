# The moves between the levels of one part. The rates are a vector of numbers,
# or a tuple if any of them is a function of a person, so that each function
# keeps its type.
struct Moves{R <: Union{Vector{Float64}, Tuple}}
    from::Vector{Int}
    to::Vector{Int}
    rates::R
end

_moves(::Nothing, name, levels) = nothing
function _moves(list, name, levels)
    list isa Union{AbstractVector, Tuple} &&
        all(m -> m isa Pair && first(m) isa Pair, list) || throw(
        ArgumentError(
            "write the moves of `$name` as a list, such as " *
                "`moves = [($(_example(levels))) => 0.1]`"
        )
    )
    isempty(list) && return nothing
    places = [
        (_place(first(pair), name, levels), _place(last(pair), name, levels))
            for (pair, _) in list
    ]
    for ((from, to), (pair, rate)) in zip(places, list)
        from == to && throw(
            ArgumentError("the move `$(repr(pair))` of `$name` goes nowhere")
        )
        rate isa Real && _check_positive(rate, "the rate of `$(repr(pair))`")
        rate isa Union{Real, Function} || throw(
            ArgumentError(
                "the rate of `$(repr(pair))` has to be a number, or a " *
                    "function of a person"
            )
        )
    end
    allunique(places) || throw(
        ArgumentError("`$name` has the same move more than once")
    )
    rates = [rate for (_, rate) in list]
    all(rate -> rate isa Real, rates) &&
        return Moves(first.(places), last.(places), Vector{Float64}(rates))
    return Moves(first.(places), last.(places), Tuple(rates))
end

_example(levels) = "$(repr(first(levels))) => $(repr(last(levels)))"

function _place(level, name, levels)
    i = findfirst(isequal(level), levels)
    i === nothing && throw(
        ArgumentError(
            "`$name` has no $(repr(level)); it has " *
                join(map(repr, Iterators.take(levels, 10)), ", ") *
                (length(levels) > 10 ? " and $(length(levels) - 10) more" : "")
        )
    )
    return i
end
