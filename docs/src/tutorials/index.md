# [Tutorials](@id tutorials)

## A first example

A population has two ages and two places.
`strata` makes each part, and `*` gives every pair.

```@example first
using ComposableStructure, LinearAlgebra

age = strata(:age => [:child, :adult], [6.0 1.0; 1.0 4.0])
place = strata(:place => [:north, :south], [0.9 0.2; 0.1 0.8])
people = age * place
```

The groups are a table, with a column for each part.

```@example first
using DataFramesMeta

DataFrame(people)
```

`contacts` gives the contacts of a person in each group, by column, with people in every group, by row.

```@example first
contacts(people)
```

A child in the north meets 6 children, and 0.9 of those contacts are in the north, so the first number is 5.4.

## Where to go next

- [Groups and how they meet](@ref groups) covers settings, missing groups and formulas, with a plot for each.
- [Mixing and movement](@ref mixing) turns the groups into infections, with contacts that change and people who move.
- [Compartments](@ref compartments) puts the same groups and movement in an SEIR model.
- [Petri nets](@ref petri-nets) adds them to a disease model written with AlgebraicPetri.
- Full interface: [Public API](@ref public-api).
- Problems and questions: open an issue on the [GitHub repository](https://github.com/EpiAware/ComposableStructure.jl).
