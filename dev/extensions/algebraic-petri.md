# AlgebraicPetri extension

`ComposableStructureAlgebraicPetriExt` is loaded automatically when AlgebraicPetri is available alongside ComposableStructure.

It adds groups to a disease written as a Petri net, joined by infections and moves. Here a disease with three states spreads in two places. The example below also uses AlgebraicPetri.

```julia
using ComposableStructure, AlgebraicPetri

place = strata(:place => [:north, :south], [0.9 0.2; 0.1 0.8])
sir = LabelledPetriNet(
    [:S, :I, :R], :infect => ((:S, :I) => (:I, :I)), :recover => (:I => :R)
)
rates = (infect = 0.2, recover = 0.2)
K = mixing(place, 2)
net, all_rates = stratify(sir, place, K; rates)
net[:sname]    # S_north, S_south, I_north, I_south, R_north, R_south
```

- [`stratify`](/lib/public#ComposableStructure.stratify) gives the net and the rate of each of its transitions.

- [`compartments`](/lib/public#ComposableStructure.compartments)`(sir, place, K, [:I]; rates)` gives the matrices of the same model, for R.

[Petri nets](/tutorials/petri-nets#petri-nets) runs a longer example, with a plot.

The product of a disease and a population comes from [AlgebraicPetri](https://algebraicjulia.github.io/AlgebraicPetri.jl/dev/), as described by [Libkind and others](https://arxiv.org/abs/2203.16345).
