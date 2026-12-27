module ComposableStructureAlgebraicPetriExt

using AlgebraicPetri: AbstractLabelledPetriNet, LabelledPetriNet, inputs, nt,
    outputs, snames, tnames
using ComposableStructure: ComposableStructure, Strata, compartments, stratify

# The type system and the product of typed Petri nets are AlgebraicPetri's. This
# writes out the net that its `typed_product` gives for groups.
function ComposableStructure.stratify(
        disease::AbstractLabelledPetriNet, people::Strata,
        K::AbstractMatrix{<:Real};
        rates, moves::Union{Nothing, AbstractMatrix{<:Real}} = nothing,
        stay = Symbol[], sizes::Union{Nothing, AbstractVector{<:Real}} = nothing
    )
    steps = _steps(disease, rates)
    _check(disease, people, K, moves, stay, sizes)
    groups = [Symbol(join(values(person), "_")) for person in people]
    named(state, g) = Symbol(state, "_", groups[g])
    T = promote_type(eltype(K), map(step -> typeof(step.rate), steps)...)
    transitions, all_rates = Pair{Symbol, Any}[], Dict{Symbol, float(T)}()
    function add!(name, change, rate)
        push!(transitions, name => change)
        all_rates[name] = rate
        return nothing
    end
    for step in steps, g in eachindex(groups)
        if step.infectious === nothing
            within = _side(named.(step.from, g)) => _side(named.(step.to, g))
            add!(named(step.name, g), within, step.rate)
            continue
        end
        for h in eachindex(groups)
            iszero(K[g, h]) && continue
            carrier = named(step.infectious, h)
            change = (named(only(step.from), g), carrier) =>
                (named.(step.to, g)..., carrier)
            rate = step.rate * K[g, h]
            sizes === nothing || (rate /= sizes[g])
            add!(Symbol(named(step.name, g), "_from_", groups[h]), change, rate)
        end
    end
    states = collect(Symbol, snames(disease))
    for state in setdiff(states, moves === nothing ? states : stay)
        for h in eachindex(groups), g in eachindex(groups)
            (g == h || iszero(moves[g, h])) && continue
            name = Symbol(named(state, h), "_to_", groups[g])
            add!(name, named(state, h) => named(state, g), moves[g, h])
        end
    end
    species = [named(state, g) for state in states for g in eachindex(groups)]
    allunique(first.(transitions)) && allunique(species) || throw(
        ArgumentError(
            "two states or transitions would have the same name; rename a " *
                "level or a state"
        )
    )
    return (;
        petri_net = LabelledPetriNet(species, transitions...),
        rates = all_rates,
    )
end

@doc raw"""
The matrices of a disease model from AlgebraicPetri with groups, for R while
few people have been infected.

It takes the arguments of [`stratify`](@ref), so R is that of the same model.

# Arguments
- `disease`: a labelled Petri net from AlgebraicPetri.
- `people`: the groups.
- `K`: the infections between groups.
- `infected`: the states of infected people who can still infect, now or later,
  such as `[:E, :I]`.

# Keyword Arguments
- `rates`: the rate of each transition of `disease`, by name.
- `moves`: the rates of moving, or `nothing`.
- `stay`: the states in which nobody moves.

# Examples

```julia
F, V = compartments(sir, place, mixing(place, 2), [:I]; rates)
```
"""
function ComposableStructure.compartments(
        disease::AbstractLabelledPetriNet, people::Strata,
        K::AbstractMatrix{<:Real}, infected;
        rates, moves::Union{Nothing, AbstractMatrix{<:Real}} = nothing,
        stay = Symbol[]
    )
    steps = _steps(disease, rates)
    _check(disease, people, K, moves, stay, nothing)
    _check_states(disease, infected, "infected")
    n, k = length(people), length(infected)
    place = Dict(state => i for (i, state) in enumerate(infected))
    at(state, g) = g + n * (place[state] - 1)
    T = promote_type(eltype(K), map(step -> typeof(step.rate), steps)...)
    T = float(moves === nothing ? T : promote_type(T, eltype(moves)))
    F, V = zeros(T, (n * k, n * k)), zeros(T, (n * k, n * k))
    for step in steps
        if step.infectious === nothing
            _linear!(V, step, place, at, n)
            continue
        end
        haskey(place, step.infectious) || throw(
            ArgumentError(
                "people in `$(step.infectious)` infect others, so it has to " *
                    "be one of the infected states"
            )
        )
        any(state -> haskey(place, state), step.from) && throw(
            ArgumentError(
                "`$(step.name)` infects people who are already infected, " *
                    "which has no effect on R"
            )
        )
        for state in step.to, h in 1:n, g in 1:n
            haskey(place, state) || continue
            F[at(state, g), at(step.infectious, h)] += step.rate * K[g, h]
        end
    end
    moves === nothing && return F, V
    for state in setdiff(infected, stay), h in 1:n, g in 1:n
        V[at(state, g), at(state, h)] -= moves[g, h]
    end
    return F, V
end

# One side of a transition, as `LabelledPetriNet` reads it.
_side(states) = length(states) == 1 ? only(states) : Tuple(states)

function _linear!(V, step, place, at, n)
    length(step.from) == 1 && haskey(place, only(step.from)) || return nothing
    from = only(step.from)
    for g in 1:n
        V[at(from, g), at(from, g)] += step.rate
        for state in step.to
            haskey(place, state) || continue
            V[at(state, g), at(from, g)] -= step.rate
        end
    end
    return nothing
end

# Each transition of the disease with its rate. For an infection, `infectious`
# is the state of the person who infects, and `from` and `to` are the states of
# the person infected.
function _steps(disease, rates)
    names = collect(Symbol, tnames(disease))
    for name in names
        haskey(rates, name) || throw(
            ArgumentError("`rates` has no rate for `$name`")
        )
    end
    for name in keys(rates)
        name in names || throw(
            ArgumentError("the disease has no transition `$name`")
        )
    end
    states = collect(Symbol, snames(disease))
    return map(1:nt(disease)) do t
        from = states[inputs(disease, t)]
        to = states[outputs(disease, t)]
        _step(names[t], from, to, rates[names[t]])
    end
end

function _step(name, from, to, rate)
    length(from) <= 1 && return (; name, from, to, infectious = nothing, rate)
    still_there = [state for state in from if state in to]
    length(from) == 2 && length(still_there) == 1 || throw(
        ArgumentError(
            "can't tell who infects whom in `$name`; an infection has two " *
                "inputs, and only the infectious one is also an output, as " *
                "in `(:S, :I) => (:E, :I)`"
        )
    )
    infectious = only(still_there)
    rest = deleteat!(copy(to), findfirst(==(infectious), to))
    return (;
        name, from = filter(!=(infectious), from), to = rest, infectious, rate,
    )
end

function _check(disease, people, K, moves, stay, sizes)
    n = length(people)
    size(K) == (n, n) || throw(
        DimensionMismatch("`K` is $(join(size(K), " × ")) for $n groups")
    )
    moves === nothing || size(moves) == (n, n) || throw(
        DimensionMismatch(
            "`moves` is $(join(size(moves), " × ")) for $n groups"
        )
    )
    sizes === nothing || length(sizes) == n || throw(
        DimensionMismatch("`sizes` has $(length(sizes)) numbers for $n groups")
    )
    return _check_states(disease, stay, "stay")
end

function _check_states(disease, states, what)
    known = collect(Symbol, snames(disease))
    for state in states
        state in known || throw(
            ArgumentError(
                "`$what` has `$state`, and the disease has the states " *
                    join(known, ", ")
            )
        )
    end
    return nothing
end

end # module
