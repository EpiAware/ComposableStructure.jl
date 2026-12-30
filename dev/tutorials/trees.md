# Trees of infections

This page is for anyone who knows who infected whom in an outbreak, or wants to simulate it, and has groups of people. It assumes you have read [Mixing and movement](/tutorials/mixing#mixing). The numbers are made up.

The example below also uses LinearAlgebra, Random, [ComposedDistributions](https://composeddistributions.epiaware.org/dev/), [Distributions](https://juliastats.org/Distributions.jl/stable/), CensoredDistributions, [ComposableRecurrences](https://composablerecurrences.epiaware.org/dev/), LoweredDistributions, OrdinaryDiffEqTsit5, [DataFramesMeta](https://juliadata.org/DataFramesMeta.jl/stable/), [AlgebraOfGraphics](https://aog.makie.org/stable/), and [CairoMakie](https://docs.makie.org/stable/). LinearAlgebra and Random come with Julia. [Set up](/tutorials/index#setup) shows how to get them.

## One set of groups

People have an age and a place, and meet at home, at work and at school. `mixing` gives the infections in every group, by row, from one infected person in each group, by column.

```julia
using ComposableStructure, ComposedDistributions, Distributions
using LinearAlgebra, Random
using DataFramesMeta, AlgebraOfGraphics, CairoMakie

age = strata(
    :age => ["Child", "Adult"];
    home = [2.0 1.0; 1.0 1.5], work = [0.0 0.0; 0.0 5.0],
    school = [7.0 0.6; 0.6 0.3]
)
place = strata(
    :place => ["North", "South"];
    home = I, work = [0.8 0.2; 0.2 0.8], school = I
)
people = age * place
R = [1.6, 1.3, 1.2, 0.9]
K = mixing(people, R)
```

```ansi
4×4 Matrix{Float64}:
 1.35849   0.247619  0.0       0.0
 0.241509  0.897619  0.0       0.107143
 0.0       0.0       1.01887   0.171429
 0.0       0.154762  0.181132  0.621429
```

## A tree

`branching` from ComposedDistributions is a model of who infects whom, and takes the matrix as its `groups`. Each person infects a number of others drawn from a `Poisson` with the R of their group, and the column of the matrix says which groups those are in.

The tree numbers the groups in the order of `people`, so `people[g]` is the age and place of group `g`. Here children have symptoms sooner than adults. The outbreak starts with 10 infected adults in the north.

```julia
first_group = findfirst(==((age = "Adult", place = "North")), people)
onset = varying(
    g -> Gamma(4.0, people[g].age == "Child" ? 0.75 : 1.5);
    covariate = :group
)
generation_time = Gamma(2.0, 2.5)
outbreak = branching(
    Poisson, onset, generation_time;
    groups = K, start = first_group, seeds = zeros(10)
)
tree = rand(Xoshiro(1), outbreak; max_time = 20.0)
cases = DataFrame(tree.individuals)
cases = hcat(cases, DataFrame(people)[cases.group, :])
last(select(cases, :id, :parent, :birth_time, :course, :age, :place), 5)
```

`birth_time` is the day of infection, and `course` the days from infection to symptoms. In the plot each line joins a person to someone they infected, and people are in order of place, then age.

```julia
cases.position = invperm(sortperm(cases, [:place, :age, :birth_time]))
infected = @subset(cases, .!ismissing.(:parent))
from = cases[infected.parent, :]
links = DataFrame(
    link = repeat(infected.id; inner = 2),
    day = vec([from.birth_time infected.birth_time]'),
    position = vec([from.position infected.position]')
)
draw(
    data(links) *
        mapping(
        :day => "Day of infection", :position => "People";
        group = :link => nonnumeric
    ) * visual(Lines; color = (:grey, 0.4)) +
        data(cases) *
        mapping(
        :birth_time => "Day of infection", :position => "People";
        color = :age => "Age", marker = :place => "Place"
    ) * visual(Scatter);
    axis = (;
        yticksvisible = false, yticklabelsvisible = false, ygridvisible = false,
    )
)
```

![](uskvnov.png){width=600px height=450px}

Infections reach the south through adults, who meet people from both places at work.

## The same groups in three models

The matrix means the same in a tree, a renewal model and a compartment model, so all three expect the same infections.

For the tree, take the mean over many outbreaks.

```julia
days = 0:20
trees = [rand(Xoshiro(s), outbreak; max_time = 20.0) for s in 1:2000]
by_tree = [
    count(
        c -> c.group == g && c.birth_time <= day,
        Iterators.flatten(t.individuals for t in trees)
    ) / length(trees)
        for g in eachindex(people), day in days
];
```

`lower` turns the tree into the renewal model it expects, with a row for each group. It comes from [LoweredDistributions](https://lowereddistributions.epiaware.org/dev/), and uses [ComposableRecurrences](https://composablerecurrences.epiaware.org/dev/) for the model and [CensoredDistributions](https://github.com/EpiAware/CensoredDistributions.jl) for the share of a delay on each day.

```julia
using CensoredDistributions, ComposableRecurrences, LoweredDistributions
using LoweredDistributions: Expectation

model = lower(outbreak, Expectation)
infections = model.birth(ones(4, 20); add = model.seeds(20))
first_cases = 10 .* (eachindex(people) .== first_group)
by_renewal = hcat(first_cases, cumsum(infections; dims = 2));
```

`compartments` takes the same matrix and generation time, as in [Compartments](/tutorials/compartments#compartments). [OrdinaryDiffEqTsit5](https://docs.sciml.ai/OrdinaryDiffEq/stable/) solves the equations.

```julia
using OrdinaryDiffEqTsit5

F, V = compartments(K, lower(generation_time))
function infect!(dU, U, p, t)
    now, so_far = eachcol(U)
    dU .= [((F - V) * now) (F * now)]
    return nothing
end
start = zeros(size(F, 1), 2)
start[first_group, :] .= 10
solution = solve(
    ODEProblem(infect!, start, (0.0, 20.0)), Tsit5(); saveat = days
)
by_compartment = stack(U -> U[eachindex(people), 2], solution.u);
```

```julia
models = [
    :by_tree => "Trees, mean of 2,000", :by_renewal => "Renewal",
    :by_compartment => "Compartments",
]
table = DataFrame(by_day(people, days; by_tree, by_renewal, by_compartment))
draw(
    data(table) *
        mapping(
        :day => "Day", first.(models) .=> "Infections so far";
        color = dims(1) => renamer(last.(models)) => "Model",
        linestyle = dims(1) => renamer(last.(models)) => "Model",
        row = :age, col = :place
    ) * visual(Lines; linewidth = 2);
    facet = (; linkyaxes = :none)
)
```

![](qpmitab.png){width=600px height=450px}

The three agree on how many people each group infects and when. The renewal model is a little below the others, as it counts time in whole days.

## Data with names for the groups

Records of an outbreak have an age and a place for each person, not the number of a group. Joining them to the table of groups gives the number. Here the outbreak above is followed to day 40, and the place of a third of the people was not written down.

```julia
longer = rand(Xoshiro(2), outbreak; given = tree, max_time = 40.0)
records = DataFrame(longer.individuals)
records.age = people.age[records.group]
records.place = ifelse.(
    records.id .% 3 .== 0, missing, people.place[records.group]
)
select!(records, Not(:group))
numbered = hcat(DataFrame(people), DataFrame(group = eachindex(people)))
records = leftjoin(
    records, numbered; on = [:age, :place], matchmissing = :equal, order = :left
)
seen = merge(longer, (individuals = NamedTuple.(eachrow(records)),))
(people = nrow(records), no_group = count(ismissing, records.group))
```

```ansi
(people = 157, no_group = 52)
```

`logpdf` averages over each `group` that is `missing`. It averages over every group, so a person whose place is not known loses their age too. A name that is not in the groups, such as "north" for "North", also ends up as `missing`, so check the count.

A fit asks how well each value of a parameter explains the tree. Here the parameter is the scale of contacts at work, which was 1 when the tree was drawn.

```julia
function score(work, tree)
    law = branching(
        Poisson, onset, generation_time;
        groups = mixing(people, R; work), start = first_group,
        seeds = zeros(10)
    )
    return logpdf(law, tree)
end
work = 0.2:0.05:3
relative(scores) = scores .- maximum(scores)
fits = DataFrame(;
    work, every = relative(score.(work, Ref(longer))),
    some = relative(score.(work, Ref(seen)))
)
draw(
    data(fits) *
        mapping(
        :work => "Contacts at work, compared with the survey",
        [:every, :some] .=> "Log likelihood, below its highest";
        color = dims(1) => renamer(["All known", "A third not known"]) =>
            "Groups"
    ) * visual(Lines, linewidth = 2);
    axis = (; limits = (nothing, (-6, 0.5)))
)
```

![](hfmuzfu.png){width=600px height=450px}

Both are highest close to 1. With some groups missing the curve is flatter, so the tree says a little less about contacts at work.

A fit scores the same tree many times, so read it once with `data = ComposedDistributions.group_records(outbreak, [seen])` and score `data` in its place.

## Everyone, infected or not

A study of who gets infected also needs the people who never were. `by_person` takes the number of people in each group and the cases, and gives a row for each person, with `missing` for what never happened. The tree takes no account of these numbers, so this suits groups with many more people than cases.

```julia
sizes = [250, 400, 100, 250]
everyone = DataFrame(by_person(people, sizes, longer.individuals))
last(select(everyone, :id, :parent, :birth_time, :age, :place, :group), 3)
```

A study leaves out the first cases, as nobody in it infected them. They have no `parent`, but neither do people who were never infected, so a first case is one with a day of infection and no `parent`.

```julia
everyone.first_case = .!ismissing.(everyone.birth_time) .&
    ismissing.(everyone.parent)
at_risk = @subset(everyone, .!:first_case)
infected_by(times, day) = mean(t -> !ismissing(t) && t <= day, times)
shares = @combine(
    groupby(at_risk, [:age, :place]), :day = 0:40,
    :share = [infected_by(:birth_time, day) for day in 0:40]
)
draw(
    data(shares) *
        mapping(
        :day => "Day", :share => "Share infected so far";
        color = :age => "Age", col = :place
    ) * visual(Stairs; step = :post, linewidth = 2)
)
```

![](qntcooz.png){width=600px height=450px}

By day 40 about a third of the children in the north have been infected, twice the share of adults there. The cases alone could not say so, as they leave out everyone who was not infected.
