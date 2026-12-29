# [LoweredDistributions extension](@id extension-lowered-distributions)

`ComposableStructureLoweredDistributionsExt` is loaded automatically when LoweredDistributions is available alongside ComposableStructure.

It lets [`compartments`](@ref) take its stages from a delay, as [Compartments](@ref compartments) shows.
The example below also uses Distributions, and LoweredDistributions.

```@example lowered
using ComposableStructure, Distributions, LoweredDistributions

place = strata(:place => [:north, :south], [0.9 0.2; 0.1 0.8])
F, V = compartments(mixing(place, 2), lower(Gamma(2.0, 2.5)))
F
```

```@autodocs
Modules = [Base.get_extension(ComposableStructure, :ComposableStructureLoweredDistributionsExt)]
```
