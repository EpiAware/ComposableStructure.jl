# LoweredDistributions extension

`ComposableStructureLoweredDistributionsExt` is loaded automatically when LoweredDistributions is available alongside ComposableStructure.

It lets [`compartments`](/lib/public#ComposableStructure.compartments) take its stages from a delay, as [Compartments](/tutorials/compartments#compartments) shows. The example below also uses Distributions, and LoweredDistributions.

```julia
using ComposableStructure, Distributions, LoweredDistributions

place = strata(:place => [:north, :south], [0.9 0.2; 0.1 0.8])
F, V = compartments(mixing(place, 2), lower(Gamma(2.0, 2.5)))
F
```

```ansi
4×4 Matrix{Float64}:
 0.0  0.0  0.72  0.16
 0.0  0.0  0.08  0.64
 0.0  0.0  0.0   0.0
 0.0  0.0  0.0   0.0
```

ComposableStructure.compartments

The matrices of a compartment model with groups, with the stages of a delay from LoweredDistributions.

`compartments(K, lower(generation_time))` infects as people leave the last stage, so its infections follow that generation time. With `infectious`, the delay is the time from infection to recovery, and people infect others from each stage.

**Arguments**
- `K`: the infections one infected person causes.

- `stages`: a delay from `lower`.

- `infectious`: how infectious people are in each stage, compared with the other stages.

**Keyword Arguments**
- `moves`: the rates of moving between groups, or `nothing`.

**Examples**

```julia
using ComposableStructure, Distributions, LoweredDistributions

place = strata(:place => [:north, :south], [0.9 0.2; 0.1 0.8])
F, V = compartments(mixing(place, 2), lower(Gamma(2.0, 2.5)))
size(F)

# output

(4, 4)
```
