# Groups and how they meet

This page is for anyone who needs a model with more than one group of people, such as ages, places or vaccination. It assumes you know what a contact matrix is. The numbers are made up.

The example below also uses LinearAlgebra, ComposableFormulas, StatsModels, [DataFramesMeta](https://juliadata.org/DataFramesMeta.jl/stable/), [AlgebraOfGraphics](https://aog.makie.org/stable/), and [CairoMakie](https://docs.makie.org/stable/). LinearAlgebra comes with Julia and gives `I`. [Set up](/tutorials/index#setup) shows how to get them.

## One part at a time

A part has a name, its levels, and a matrix for each setting in which people meet. A column is the person, and a row is who they meet. So a column adds up to all the contacts of one person, which is a quick check that a matrix is the right way round. Many surveys have a row for each person asked, and `permutedims` turns such a matrix round.

```julia
using ComposableStructure, LinearAlgebra
using DataFramesMeta, AlgebraOfGraphics, CairoMakie

age = strata(
    :age => ["Child", "Adult", "Old"];
    home = [2.0 1.0 0.2; 1.0 1.5 0.4; 0.1 0.2 1.0],
    work = [0.0 0.0 0.0; 0.0 5.0 0.5; 0.0 0.2 0.1],
    school = [7.0 0.6 0.0; 0.6 0.3 0.0; 0.0 0.0 0.0]
)
```

```ansi
strata(:age => ["Child", "Adult", "Old"]; home = 3×3 matrix, work = 3×3 matrix, school = 3×3 matrix)
```

The names of the settings are yours to choose. `I` says that people only meet others in the same level, which for a place means nobody visits.

```julia
place = strata(
    :place => ["North", "South"];
    home = I, work = [0.7 0.3; 0.3 0.7], school = I
)
```

```ansi
strata(:place => ["North", "South"]; home = I, work = 2×2 matrix, school = I)
```

## Multiplying parts

The product has every pair of an age and a place. Work contacts are those by age times those by place, and so on for each setting, and then the settings add up.

```julia
people = age * place
```

```ansi
strata(:age => ["Child", "Adult", "Old"]; home = 3×3 matrix, work = 3×3 matrix, school = 3×3 matrix) * strata(:place => ["North", "South"]; home = I, work = 2×2 matrix, school = I)
```

The number of a group is its row in the table `DataFrame(people)`. `findfirst` gives it, with the parts in the order they were multiplied.

```julia
findfirst(==((age = "Old", place = "North")), people)
```

```ansi
3
```

To see one setting, give the others a scale of 0.

```julia
groups = ["$(p.age), $(p.place)" for p in people]
function pairs_of_groups(C, setting)
    n = length(groups)
    return DataFrame(
        person = repeat(groups; inner = n), meets = repeat(groups; outer = n),
        contacts = vec(C), setting = setting
    )
end
settings = vcat(
    pairs_of_groups(contacts(people; work = 0, school = 0), "Home"),
    pairs_of_groups(contacts(people; home = 0, school = 0), "Work"),
    pairs_of_groups(contacts(people; home = 0, work = 0), "School"),
    pairs_of_groups(contacts(people), "All")
)
order = sorter(groups)
draw(
    data(settings) *
        mapping(
        :person => order => "Person", :meets => order => "Meets",
        :contacts => "Contacts";
        layout = :setting => sorter("Home", "Work", "School", "All")
    ) * visual(Heatmap);
    figure = (; size = (800, 700)), axis = (; xticklabelrotation = pi / 4)
)
```

![](nalmfjh.png){width=800px height=700px}

The top left and bottom right of each panel are contacts between places, and of the three settings only work has any.

## Changing one setting

A scale multiplies the contacts of one setting. Here schools go from open, at 1, to closed, at 0.

```julia
closing = mapreduce(vcat, 0:0.25:1) do school
    total = vec(sum(contacts(people; school); dims = 1))
    @transform(DataFrame(people), :total = total, :school = school)
end
draw(
    data(@subset(closing, :place .== "North")) *
        mapping(
        :school => "Scale of school contacts", :total => "Contacts per person";
        color = :age => sorter("Child", "Adult", "Old") => "Age"
    ) * visual(ScatterLines, linewidth = 2)
)
```

![](qdmuzjz.png){width=600px height=450px}

Children lose most of their contacts, and older people none.

## Groups that don't exist

`filter` keeps the groups for which a rule is true. The rule reads each group by name, and the contacts with the dropped groups go too.

```julia
people = filter(p -> !(p.age == "Old" && p.place == "South"), people)
```

```ansi
filter(..., strata(:age => ["Child", "Adult", "Old"]; home = 3×3 matrix, work = 3×3 matrix, school = 3×3 matrix) * strata(:place => ["North", "South"]; home = I, work = 2×2 matrix, school = I)) with 5 of 6 groups
```

## A part that is the same in every setting

With one matrix, or `I`, in place of the settings, a part is the same in all of them. Here 60% of people are vaccinated, whoever is meeting them.

```julia
vaccine = strata(:vaccinated => ["No", "Yes"], [0.4 0.4; 0.6 0.6])
everyone = people * vaccine
adult = findfirst(
    ==((age = "Adult", place = "North", vaccinated = "No")), everyone
)
met = @transform(DataFrame(everyone), :met = contacts(everyone)[:, adult])
draw(
    data(met) *
        mapping(
        :age => sorter("Child", "Adult", "Old") => "Age of the people met",
        :met => "Contacts"; stack = :vaccinated,
        color = :vaccinated => "Vaccinated", col = :place
    ) * visual(BarPlot)
)
```

![](lxkabht.png){width=600px height=450px}

These are the contacts of an unvaccinated adult in the north. Each bar is split 40 to 60, and the contacts in the south are those at work.

## A number for each group

The groups are a table, so [ComposableFormulas](https://github.com/EpiAware/ComposableFormulas.jl) can read them. This formula gives a reproduction number R for each group from effects of age and place. `@formula` comes from [StatsModels](https://juliastats.org/StatsModels.jl/stable/).

```julia
using ComposableFormulas: effects
using StatsModels

R = effects(@formula(log(R) ~ 1 + age + (1 | place)), people)
θ = (fixed = [log(1.5), log(0.8), log(0.5)], place = (σ = 0.2, z = [-1.0, 1.0]))
draw(
    data(@transform(DataFrame(people), :R = R(θ))) *
        mapping(
        :age => sorter("Child", "Adult", "Old") => "Age", :R;
        color = :place => "Place", dodge = :place
    ) * visual(BarPlot)
)
```

![](slfxxjx.png){width=600px height=450px}

There is a bar for each of the five groups, in the same order as the contacts. [Mixing and movement](/tutorials/mixing#mixing) uses an R like this one in a renewal model.

## Which groups are next to each other

Some models take groups that are next to each other to be alike, such as ages in order or places that share a border. `neighbours` in a part says which of its levels are next to each other. It is only about being alike, and says nothing about who meets.

```julia
using ComposableStructure: adjacency, neighbours

ages = ["0-9", "10-19", "20-29", "30-39", "40-49", "50-59", "60-69", "70+"]
bands = strata(
    :age => ages; neighbours = [ages[i] => ages[i + 1] for i in 1:7]
)
neighbours(bands)
```

```ansi
Neighbours: 7 pairs among 8 groups, in 1 connected set
```

This is a list with each pair once, and `adjacency` gives it as a matrix. With `form = :average` the matrix takes the average over the neighbours of each group.

```julia
reported = [10.0, 13.0, 15.0, 29.0, 20.0, 23.0, 25.0, 28.0]
around = adjacency(bands; form = :average) * reported
smoothing = vcat(
    @transform(DataFrame(bands), :rate = reported, :shown = "Own rate"),
    @transform(
        DataFrame(bands), :rate = around, :shown = "Average of its neighbours"
    )
)
draw(
    data(smoothing) *
        mapping(
        :age => sorter(ages) => "Age", :rate => "Reports per 1000";
        color = :shown => sorter("Own rate", "Average of its neighbours") => ""
    ) * visual(ScatterLines, linewidth = 2);
    legend = (; position = :top)
)
```

![](jwywghq.png){width=600px height=450px}

People aged 30 to 39 have far more reports than the ages on either side, and the other ages are closer to theirs. A model that takes neighbours to be alike would pull that age towards the rest.

In a product, groups are neighbours if they are next to each other in one part and the same in the rest. A list on the right of a pair stands for a pair with each, and a pair can have a weight, as in `("Mid" => "South") => 2`.

```julia
region = strata(
    :region => ["North", "Mid", "South"];
    neighbours = ["Mid" => ["North", "South"]]
)
neighbours(bands * region)
```

```ansi
Neighbours: 37 pairs among 24 groups, in 1 connected set
```

A filter can cut the groups into sets with no path between them.

```julia
neighbours(filter(p -> p.region != "Mid", bands * region))
```

```ansi
Neighbours: 14 pairs among 16 groups, in 2 connected sets
```

North and South have nothing between them now, so they are two sets. The field `connected` of the graph has the number of the set that each group is in.

## Where the idea comes from

Building structure as a product of parts is the idea of [AlgebraicPetri.jl](https://algebraicjulia.github.io/AlgebraicPetri.jl/dev/), described by [Libkind and others](https://arxiv.org/abs/2203.16345).
