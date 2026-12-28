# AlgebraicPetri extension

`ComposableStructureAlgebraicPetriExt` is loaded automatically when AlgebraicPetri is available alongside ComposableStructure.

It adds two methods, which [Petri nets](/tutorials/petri-nets#petri-nets) shows:
- [`stratify`](/lib/public#ComposableStructure.stratify) gives every group its own copy of a disease written as a Petri net, joined by infections and moves.

- `compartments(net, people, K, infected; rates, moves, stay)` gives the matrices of the same model, for R. `infected` lists the states of infected people, such as `[:E, :I]`.

The product of a disease and a population comes from [AlgebraicPetri](https://algebraicjulia.github.io/AlgebraicPetri.jl/dev/), as described by [Libkind and others](https://arxiv.org/abs/2203.16345).
