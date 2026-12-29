@doc raw"""
Groups and movement for a disease model written as a Petri net in
AlgebraicPetri.

It returns `(; petri_net, rates)`, a `LabelledPetriNet` with every state of the
disease for every group, such as `:I_child_north`, and a dictionary with the
rate of each transition by name, which `vectorfield(petri_net)` takes as its
parameters.

An infection has two inputs, and the infectious person is the one who is still
there afterwards, as `I` is in `(:S, :I) => (:E, :I)`.
Its rate from group ``h`` to group ``g`` is the rate given for it times
``K_{gh}``.
With `K = mixing(people)` that rate is the infections one person causes in a
day.
With `K = mixing(people, R)` it is the rate at which people stop being
infectious, so that each causes ``R`` infections in all.
Every other transition happens within a group.

Only defined when AlgebraicPetri is loaded.

# Arguments
- `disease`: a labelled Petri net from AlgebraicPetri.
- `people`: the groups, from [`strata`](@ref).
- `K`: the infections between groups, from [`mixing`](@ref).

# Keyword Arguments
- `rates`: the rate of each transition of `disease`, by name.
- `moves`: the rates of moving, from [`move_rates`](@ref), or `nothing`.
- `stay`: the states in which nobody moves, such as `[:H]` for hospital.
- `sizes`: the number of people in each group, when the states count people.
  They stay fixed as people move, so use rates of moving that keep the number
  in each group about level.
  Without it the susceptible state is the share of its group.

# Examples

```julia
using ComposableStructure, AlgebraicPetri

place = strata(:place => [:north, :south], [0.9 0.2; 0.1 0.8])
sir = LabelledPetriNet(
    [:S, :I, :R], :infect => ((:S, :I) => (:I, :I)), :recover => (:I => :R)
)
stratify(sir, place, mixing(place, 2); rates = (infect = 0.2, recover = 0.2))
```

# See also
- [`compartments`](@ref): the matrices of the same model, for R.
"""
function stratify(
        disease, people::Strata, K::AbstractMatrix{<:Real};
        rates, moves = nothing, stay = Symbol[], sizes = nothing
    )
    _throw_petri("stratify(net, people, K; rates)")
end
stratify(args...; kwargs...) = _throw_petri("stratify(net, people, K; rates)")

@doc raw"""
The matrices of a disease model from AlgebraicPetri with groups, for R while
few people have been infected.

It takes the arguments of [`stratify`](@ref), so R is that of the same model.

Only defined when AlgebraicPetri is loaded.

# Arguments
- `disease`: a labelled Petri net from AlgebraicPetri.
- `people`: the groups, from [`strata`](@ref).
- `K`: the infections between groups, from [`mixing`](@ref).
- `infected`: the states of infected people who can still infect, now or later,
  such as `[:E, :I]`.

# Keyword Arguments
- `rates`: the rate of each transition of `disease`, by name.
- `moves`: the rates of moving, from [`move_rates`](@ref), or `nothing`.
- `stay`: the states in which nobody moves.

# Examples

```julia
using ComposableStructure, AlgebraicPetri

place = strata(:place => [:north, :south], [0.9 0.2; 0.1 0.8])
sir = LabelledPetriNet(
    [:S, :I, :R], :infect => ((:S, :I) => (:I, :I)), :recover => (:I => :R)
)
rates = (infect = 0.2, recover = 0.2)
F, V = compartments(sir, place, mixing(place, 2), [:I]; rates)
```
"""
function compartments(
        disease, people::Strata, K::AbstractMatrix{<:Real}, infected;
        rates, moves = nothing, stay = Symbol[]
    )
    _throw_petri("compartments(net, people, K, infected; rates)")
end

@noinline function _throw_petri(call)
    throw(
        ArgumentError(
            "this needs AlgebraicPetri, a labelled Petri net, the groups " *
                "and the infections between them; run " *
                "`using AlgebraicPetri` and write `$call`"
        )
    )
end
