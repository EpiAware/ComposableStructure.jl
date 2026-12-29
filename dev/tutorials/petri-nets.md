# Petri nets

This page is for anyone who writes disease models with [AlgebraicPetri](https://algebraicjulia.github.io/AlgebraicPetri.jl/dev/), or who needs a move that depends on the stage of the disease. It assumes you have read [Compartments](/tutorials/compartments#compartments). The numbers are made up.

The example below also uses LinearAlgebra, [AlgebraicPetri](https://algebraicjulia.github.io/AlgebraicPetri.jl/dev/), LabelledArrays, OrdinaryDiffEqTsit5, ReproductionNumber, [DataFramesMeta](https://juliadata.org/DataFramesMeta.jl/stable/), [AlgebraOfGraphics](https://aog.makie.org/stable/), and [CairoMakie](https://docs.makie.org/stable/). LinearAlgebra comes with Julia and gives `I`. [Set up](/tutorials/index#setup) shows how to get them.

## A disease as a net

In a Petri net each state is a circle and each transition takes people from some states and puts them in others. Here some infectious people go to hospital.

```julia
using ComposableStructure, AlgebraicPetri, LinearAlgebra
using DataFramesMeta, AlgebraOfGraphics, CairoMakie

seihr = LabelledPetriNet(
    [:S, :E, :I, :H, :R],
    :infect => ((:S, :I) => (:E, :I)), :progress => (:E => :I),
    :admit => (:I => :H), :recover => (:I => :R), :discharge => (:H => :R)
);
rates = (
    infect = 0.25, progress = 0.4, admit = 0.02, recover = 0.23,
    discharge = 0.1,
);
```

People stop being infectious at a rate of 0.02 + 0.23 = 0.25 a day, by going to hospital or recovering. Using that as the rate of `infect` makes R the number of people each person infects, as in the other tutorials.

## Groups and moves

`stratify` gives every group its own copy of the disease, joined by who infects whom and by people who move. `stay = [:H]` says that nobody moves while in hospital.

```julia
place = strata(
    :place => [:North, :South], [0.95 0.05; 0.05 0.95];
    moves = [(:North => :South) => 0.05, (:South => :North) => 0.05]
)
R = [2.0, 1.5]
K, Q = mixing(place, R), move_rates(place)
sizes = [50_000, 50_000]
model = stratify(seihr, place, K; rates, moves = Q, stay = [:H], sizes)
model.petri_net[:sname]
```

```
10-element Vector{Symbol}:
 :S_North
 :S_South
 :E_North
 :E_South
 :I_North
 :I_South
 :H_North
 :H_South
 :R_North
 :R_South
```

`sizes` stays fixed as people move, so here as many move north as south.

These are the states of an ordinary net, which `vectorfield` turns into equations. The outbreak starts with 10 infectious people in the north. [OrdinaryDiffEqTsit5](https://docs.sciml.ai/OrdinaryDiffEq/stable/) solves them, and [LabelledArrays](https://github.com/SciML/LabelledArrays.jl) names the states.

```julia
using LabelledArrays, OrdinaryDiffEqTsit5

function people_in_hospital(model)
    names = Tuple(model.petri_net[:sname])
    start = LVector(NamedTuple{names}(zeros(length(names))))
    start.S_North, start.S_South = sizes[1] - 10, sizes[2]
    start.I_North = 10
    problem = ODEProblem(
        vectorfield(model.petri_net), start, (0.0, 200.0), model.rates
    )
    solution = solve(problem, Tsit5(); saveat = 0:200)
    return stack(u -> [u.H_North, u.H_South], solution.u)
end

moving = stratify(seihr, place, K; rates, moves = Q, sizes)
stay, move = people_in_hospital(model), people_in_hospital(moving)
beds = DataFrame(by_day(place, 0:200; stay, move))
draw(
    data(beds) *
        mapping(
        :day => "Day", [:stay, :move] .=> "People in hospital";
        color = :place => "Place",
        col = dims(1) => renamer(["Nobody moves in hospital", "Everyone moves"])
    ) * visual(Lines, linewidth = 2);
    figure = (; size = (800, 350))
)
```

The north has the higher R and fills more beds. Letting people move while in hospital would hide some of that difference.

## R for the whole population

`compartments` reads the same net and needs to know which states are infected. [ReproductionNumber](https://github.com/EpiAware/ReproductionNumber.jl) turns its matrices into R.

```julia
using ReproductionNumber
using ReproductionNumber: NextGeneration

F, V = compartments(
    seihr, place, K, [:E, :I, :H]; rates, moves = Q, stay = [:H]
)
reproduction_number(NextGeneration(V), F)
```

```
1.7862676632312926
```

This is between the two places' own values, as people spend some of their infectious time in each.

## Which transitions are infections

An infection has two inputs, and the person who infects is the one still there afterwards. Vaccinated people who are infected at another rate, a second infectious state and waning immunity all work. A transition that can't be read is an error that names it.

To fit a model, use `K` and `move_rates` in equations of your own, as in [Compartments](/tutorials/compartments#compartments), since `vectorfield` looks up each rate by its name.

## Where this comes from

Joining a disease to a population as a product is the idea of AlgebraicPetri, described by [Libkind and others](https://arxiv.org/abs/2203.16345). `stratify` gives the net that its `typed_product` gives.
