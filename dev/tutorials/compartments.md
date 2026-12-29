# Compartments

This page is for anyone who writes models as compartments, such as SEIR, and wants groups of people and movement in them. It assumes you have read [Mixing and movement](/tutorials/mixing#mixing), and know what an SEIR model is. The numbers are made up.

The example below also uses LinearAlgebra, OrdinaryDiffEqTsit5, ReproductionNumber, [Distributions](https://juliastats.org/Distributions.jl/stable/), LoweredDistributions, [DataFramesMeta](https://juliadata.org/DataFramesMeta.jl/stable/), [AlgebraOfGraphics](https://aog.makie.org/stable/), and [CairoMakie](https://docs.makie.org/stable/). LinearAlgebra comes with Julia and gives `I`. [Set up](/tutorials/index#setup) shows how to get them.

## Two matrices

`mixing` says who infects whom, and `move_rates` how fast people move between groups.

```julia
using ComposableStructure, LinearAlgebra
using DataFramesMeta, AlgebraOfGraphics, CairoMakie

age = strata(:age => ["Child", "Adult"], [8.0 1.6; 1.6 5.0])
place = strata(
    :place => ["North", "South"], I;
    moves = [("North" => "South") => 0.02, ("South" => "North") => 0.01]
)
people = age * place
K = mixing(people, [2.4, 1.6, 2.4, 1.6])
Q = move_rates(people)
```

```ansi
4×4 Matrix{Float64}:
 -0.02   0.0    0.01   0.0
  0.0   -0.02   0.0    0.01
  0.02   0.0   -0.01   0.0
  0.0    0.02   0.0   -0.01
```

## An epidemic

A matrix with a row for each group and a column for each of S, E, I and R holds the whole model. People stay in the latent stage for 1 / σ days and are infectious for 1 / γ days. `Q * U` moves people in every compartment, so nothing else changes when people move. [OrdinaryDiffEqTsit5](https://docs.sciml.ai/OrdinaryDiffEq/stable/) solves the equations.

```julia
using OrdinaryDiffEqTsit5

σ, γ = 0.4, 0.25
function seir!(dU, U, p, t)
    S, E, I, R = eachcol(U)
    N = sum(eachcol(U))
    new = S ./ N .* (K * (γ .* I))
    dU .= [-new (new .- σ .* E) (σ .* E .- γ .* I) (γ .* I)] .+ Q * U
    return nothing
end;
```

`K` holds the infections one person causes over the whole time they are infectious, so each day they cause γ of it. The outbreak starts with 10 infectious adults in the north.

```julia
sizes = [20_000.0, 60_000.0, 10_000.0, 30_000.0]
start = [sizes zeros(4, 3)]
start[2, 1] -= 10
start[2, 3] = 10
days = 0:120
problem = ODEProblem(seir!, start, (0.0, 120.0))
solution = solve(problem, Tsit5(); saveat = days);
```

`by_day` gives a table with a row for each group and day.

```julia
infectious = stack(U -> U[:, 3], solution.u)
draw(
    data(DataFrame(by_day(people, days; infectious))) *
        mapping(
        :day => "Day", :infectious => "Infectious people";
        color = :age => "Age", col = :place
    ) * visual(Lines, linewidth = 2)
)
```

![](vozrvll.png){width=600px height=450px}

The epidemic starts in the north and reaches the south through people who move.

## R for the whole population

`compartments` gives the two matrices of a next-generation calculation, `F` for new infections and `V` for everything else. It takes the rates between the stages, the chance of starting in each, and how infectious each is. [ReproductionNumber](https://github.com/EpiAware/ReproductionNumber.jl) turns them into R for the whole population.

```julia
using ReproductionNumber
using ReproductionNumber: NextGeneration

function population_R(speed)
    F, V = compartments(
        K, [-σ σ; 0 -γ], [1, 0], [0, 1]; moves = speed .* Q
    )
    return reproduction_number(NextGeneration(V), F)
end
population_R(1)
```

```ansi
2.1631420733962656
```

When everyone has the same contacts wherever they live, as here, moving changes nothing. It matters when places differ. Here R is lower in the south, and moving takes people away from where they infect the most.

```julia
R_by_place = [2.4, 1.6, 1.2, 0.8]
K = mixing(people, R_by_place)
speeds = 0:0.5:20
draw(
    data((; speeds, R = population_R.(speeds))) *
        mapping(
        :speeds => "Speed of moving, compared with above",
        :R => "R for the whole population"
    ) * visual(Lines, linewidth = 2)
)
```

![](ngmuqpe.png){width=600px height=450px}

The faster people move, the more of their infectious time they spend in the south, and R falls.

## Stages from a delay

[LoweredDistributions](https://lowereddistributions.epiaware.org/dev/) turns a delay from [Distributions](https://juliastats.org/Distributions.jl/stable/) into stages. With a generation time and nothing else, people infect as they leave the last stage, so these compartments are the continuous form of a renewal model like those in [Mixing and movement](/tutorials/mixing#mixing).

```julia
using Distributions, LoweredDistributions

F, V = compartments(K, lower(Gamma(2.0, 2.5)); moves = Q)
reproduction_number(NextGeneration(V), F)
```

```ansi
1.9789070656684484
```

This is a little higher than for the SEIR stages at the same speed of moving. People infect others sooner here, so they have had less time to move south.
