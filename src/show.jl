# Groups print as the call that builds them, on one line.
function Base.show(io::IO, people::Strata)
    parts = join(
        (_text(people, i) for i in eachindex(_names(people))), " * "
    )
    n = length(people)
    all_groups = prod(length, _levels(people))
    n == all_groups && return print(io, parts)
    return print(io, "filter(..., ", parts, ") with $n of $all_groups groups")
end
Base.show(io::IO, ::MIME"text/plain", people::Strata) = show(io, people)

# One part, by its place among the parts.
function _text(people::Strata, i)
    levels, default = _levels(people)[i], _default(people)[i]
    shown = length(levels) > 6 ? "$(length(levels)) levels" :
        string("[", join(repr.(levels), ", "), "]")
    matrix = default === nothing ? "" : ", " * _text(default)
    named = (
        "$name = $(_text(M[i]))"
            for (name, M) in pairs(_settings(people)) if M[i] != default
    )
    moves = _text(_moves(people)[i], levels)
    links = _text(_neighbours(people)[i], levels)
    keywords = join(Iterators.flatten((named, moves, links)), ", ")
    settings = isempty(keywords) ? "" : "; " * keywords
    name = _names(people)[i]
    return string("strata(:", name, " => ", shown, matrix, settings, ")")
end
_text(J::UniformScaling) = isone(J.λ) ? "I" : "$(J.λ)I"
_text(M::AbstractMatrix) = "$(size(M, 1))×$(size(M, 2)) matrix"

_text(::Nothing, levels) = ()
function _text(moves::Moves, levels)
    n = length(moves.rates)
    n > 3 && return ("moves = $n moves",)
    rates = collect(Any, moves.rates)
    each = map(moves.from, moves.to, rates) do from, to, rate
        text = rate isa Real ? repr(rate) : "p -> ..."
        "($(repr(levels[from])) => $(repr(levels[to]))) => $text"
    end
    return ("moves = [" * join(each, ", ") * "]",)
end
function _text(links::Links, levels)
    n = length(links.weights)
    n > 3 && return ("neighbours = $n pairs",)
    each = map(links.from, links.to, links.weights) do from, to, weight
        pair = "$(repr(levels[from])) => $(repr(levels[to]))"
        isone(weight) ? pair : "($pair) => $weight"
    end
    return ("neighbours = [" * join(each, ", ") * "]",)
end
