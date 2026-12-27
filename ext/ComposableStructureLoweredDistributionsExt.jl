module ComposableStructureLoweredDistributionsExt

using ComposableStructure: ComposableStructure, compartments
using LoweredDistributions: AbstractLowering, initial_distribution,
    subgenerator

@doc raw"""
The matrices of a compartment model with groups, with the stages of a delay
from LoweredDistributions.

`compartments(K, lower(generation_time))` infects as people leave the last
stage, so its infections follow that generation time.
With `infectious`, the delay is the time from infection to recovery, and people
infect others from each stage.

# Arguments
- `K`: the infections one infected person causes.
- `stages`: a delay from `lower`.
- `infectious`: how infectious people are in each stage, compared with the
  other stages.

# Keyword Arguments
- `moves`: the rates of moving between groups, or `nothing`.

# Examples

```jldoctest
using ComposableStructure, Distributions, LoweredDistributions

place = strata(:place => [:north, :south], [0.9 0.2; 0.1 0.8])
F, V = compartments(mixing(place, 2), lower(Gamma(2.0, 2.5)))
size(F)

# output

(4, 4)
```
"""
function ComposableStructure.compartments(
        K::AbstractMatrix{<:Real}, stages::AbstractLowering, infectious...;
        moves = nothing
    )
    return compartments(
        K, subgenerator(stages), initial_distribution(stages), infectious...;
        moves
    )
end

end # module
