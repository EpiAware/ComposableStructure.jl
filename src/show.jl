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
            for (name, M) in pairs(_settings(people)) if M[i] !== default
    )
    settings = isempty(named) ? "" : "; " * join(named, ", ")
    name = _names(people)[i]
    return string("strata(:", name, " => ", shown, matrix, settings, ")")
end
_text(J::UniformScaling) = isone(J.λ) ? "I" : "$(J.λ)I"
_text(M::AbstractMatrix) = "$(size(M, 1))×$(size(M, 2)) matrix"
