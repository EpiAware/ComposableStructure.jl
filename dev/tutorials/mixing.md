# Mixing and movement

This page is for anyone who wants a renewal model with groups of people. It assumes you have read [Groups and how they meet](/tutorials/groups#groups), and know that a renewal model gets new infections from earlier ones. The numbers are made up.

The example below also uses LinearAlgebra, [ComposableRecurrences](https://composablerecurrences.epiaware.org/dev/), ComposableFormulas, StatsModels, [DataFramesMeta](https://juliadata.org/DataFramesMeta.jl/stable/), [AlgebraOfGraphics](https://aog.makie.org/stable/), and [CairoMakie](https://docs.makie.org/stable/). LinearAlgebra comes with Julia and gives `I`. [Set up](/tutorials/index#setup) shows how to get them.

## Who infects whom

Here people work in both places, and children go to school in their own.

```julia
using ComposableStructure, ComposableRecurrences, LinearAlgebra
using ComposableRecurrences: Moving
using DataFramesMeta, AlgebraOfGraphics, CairoMakie

age = strata(
    :age => ["Child", "Adult"];
    home = [2.0 1.0; 1.0 1.5], work = [0.0 0.0; 0.0 5.0],
    school = [7.0 0.6; 0.6 0.3]
)
place = strata(
    :place => ["North", "South"];
    home = I, work = [0.9 0.1; 0.1 0.9], school = I
)
people = age * place
```

```ansi
strata(:age => ["Child", "Adult"]; home = 2×2 matrix, work = 2×2 matrix, school = 2×2 matrix) * strata(:place => ["North", "South"]; home = I, work = 2×2 matrix, school = I)
```

`mixing` gives the infections in every group, by row, from one infected person in each group, by column. R is the number of people that person infects, and the contacts only say whom.

```julia
R = [1.6, 1.1, 1.6, 1.1]
K = mixing(people, R)
```

```ansi
4×4 Matrix{Float64}:
 1.35849   0.209524   0.0       0.0
 0.241509  0.825      0.0       0.0654762
 0.0       0.0        1.35849   0.209524
 0.0       0.0654762  0.241509  0.825
```

Each column adds up to that group's R.

The matrix is the coupling of a `Recurrence` from ComposableRecurrences, which runs the model. The generation time is the share of infections 1, 2, 3 and 4 days after infection. The outbreak starts with 10 infected adults in the north.

```julia
generation_time = [0.2, 0.4, 0.3, 0.1]
start = zeros(4, 4)
start[2, 4] = 10
infections = Recurrence(generation_time; coupling = K)(
    1.0; history = start, stop = 40
)
```

```ansi
4×40 Matrix{Float64}:
 0.419048  1.02109     1.42261    1.88208    …  703.385   828.749   976.462
 1.65      3.59421     3.70977    3.24484       282.427   332.822   392.215
 0.0       0.00548753  0.0252519  0.0595922     116.189   138.899   166.013
 0.130952  0.305119    0.380534   0.438239       72.0245   85.6396  101.823
```

`by_day` gives a table with a row for each group and day.

```julia
draw(
    data(DataFrame(by_day(people; infections))) *
        mapping(
        :day => "Day", :infections => "Infections";
        color = :age => "Age", col = :place
    ) * visual(Lines, linewidth = 2)
)
```

![](stqkpav.png){width=600px height=450px}

The south follows the north, as only adults at work carry infection between them.

## Contacts that change over time

`mixing` fixes how many people each person infects, so closing schools would only change whom. When fewer contacts should mean fewer infections, multiply the contacts by the chance that one of them leads to an infection. A scale with a number for each day gives a matrix for each day, and `TimeVarying` passes them to the model.

The function takes the chance and the scale of school contacts, which are the parameters a fit would estimate. `school_open` is 1 when schools are open and 0 when they are closed, from day 15 to 28.

```julia
school_open = [15 <= day <= 28 ? 0.0 : 1.0 for day in 1:40]
function outbreak(chance, school)
    C = contacts(people; school = school .* school_open)
    model = Recurrence(generation_time; coupling = TimeVarying(chance .* C))
    return model(1.0; history = start, stop = 40)
end

as_surveyed, half = outbreak(0.16, 1.0), outbreak(0.16, 0.5)
runs = DataFrame(by_day(people; as_surveyed, half))
draw(
    data(@subset(runs, :place .== "North")) *
        mapping(
        :day => "Day",
        [:as_surveyed, :half] .=> "Infections";
        color = :age => "Age",
        col = dims(1) => renamer(["School as surveyed", "Half"])
    ) * visual(Lines, linewidth = 2);
    axis = (; yscale = log10)
)
```

![](iyeyayc.png){width=600px height=450px}

Infections in children fall when schools close, and grow again when they open. With half the contacts at school, closing them matters less.

## R from a formula

R can also depend on age, place and day, and change over time. [ComposableFormulas](https://github.com/EpiAware/ComposableFormulas.jl) works it out from a formula, written with `@formula` from [StatsModels](https://juliastats.org/StatsModels.jl/stable/). It reads a table with a row for each group and day, which `by_day` gives. `by = (people, :day)` asks for a matrix with a row for each group and a column for each day, in the order that `mixing` takes.

```julia
using ComposableFormulas: effects
using StatsModels

R_by_day = effects(
    @formula(log(R) ~ 1 + age + place * day), by_day(people, 1:40);
    by = (people, :day)
)
coefnames(R_by_day).fixed
```

```ansi
5-element Vector{String}:
 "(Intercept)"
 "age: Adult"
 "place: South"
 "day"
 "place: South & day"
```

These are the names of the parameters, which a fit would estimate. Here R starts near 1.8 for children in the north, is a quarter lower for adults, and falls by 3% a day in the north and 1% in the south.

```julia
θ = (; fixed = [log(1.8), log(0.75), 0.0, -0.03, 0.02])
changing = Recurrence(
    generation_time; coupling = TimeVarying(mixing(people, R_by_day(θ)))
)(1.0; history = start, stop = 40)
runs = DataFrame(by_day(people; R = R_by_day(θ), infections = changing))
draw(
    data(runs) *
        mapping(
        :day => "Day", [:R, :infections] .=> "";
        color = :age => "Age", col = :place,
        row = dims(1) => renamer(["R", "Infections"])
    ) * visual(Lines, linewidth = 2);
    facet = (; linkyaxes = :minimal)
)
```

![](ttuudsq.png){width=600px height=450px}

In the north infections fall as R goes below 1, while in the south they keep growing.

## Visiting and moving

People who visit come back each day, so they are contacts, while people who move stay, so they are moves.

Here people from the north either have a fifth of their contacts in the south, or move there at a rate of 0.2 a day. `movement` says where people are after some days.

```julia
visiting = strata(:place => ["North", "South"], [0.8 0.2; 0.2 0.8])
moving = strata(
    :place => ["North", "South"], I; moves = [("North" => "South") => 0.2]
)

days = 0:14
in_south = vcat(
    DataFrame(
        day = days, people = "Visit",
        share = [(mixing(visiting) * movement(visiting, d))[2, 1] for d in days]
    ),
    DataFrame(
        day = days, people = "Move",
        share = [(mixing(moving) * movement(moving, d))[2, 1] for d in days]
    )
)
draw(
    data(in_south) *
        mapping(
        :day => "Days since infection in the north",
        :share => "Share of infections in the south";
        color = :people => "People"
    ) * visual(ScatterLines, linewidth = 2)
)
```

![](byqbztd.png){width=600px height=450px}

For visitors the share is the same every day, and for movers it grows with the time they have had to move.

## A renewal model in which people move

Someone infected five days ago has had five days to move, and infects people from wherever they are by then. `Moving` holds the generation time and where people are a day later, and moves everyone a step each day.

```julia
flows = [("North" => "South") => p -> p.age == "Adult" ? 0.1 : 0.02]
people = age * strata(
    :place => ["North", "South"];
    home = I, work = I, school = I, moves = flows
)
K, P = mixing(people, R), movement(people)
moved = Recurrence(Moving(generation_time, P); coupling = K)(
    1.0; history = start, stop = 40
)
draw(
    data(DataFrame(by_day(people; infections = moved))) *
        mapping(
        :day => "Day", :infections => "Infections";
        color = :age => "Age", col = :place
    ) * visual(Lines, linewidth = 2)
)
```

![](ciaudwm.png){width=600px height=450px}

People only meet within a place, so the first infections in the south come from people who moved there. The south overtakes the north, as nobody moves back.

The rates can be parameters too. Give a move a rate of 1 and `movement(people; place = rate)` multiplies it.

## Reports by where people are now

People can also move between infection and report. `Moving` takes the delay in the same way, now with a `Convolution`, which starts at the day of infection. `PerStratum` gives each group a delay of its own, and people keep the delay of the place they were infected in. Here reports take 2 to 6 days in the north and 6 to 14 in the south.

```julia
report_after(days, last) = [d in days ? 1 / length(days) : 0.0 for d in 0:last]
north, south = report_after(2:6, 14), report_after(6:14, 14)
delay = PerStratum(permutedims([north north south south]))
follow = Convolution(Moving(delay, P))(moved; history = start)
ignore = Convolution(delay)(moved; history = start)
reports = DataFrame(by_day(people; follow, ignore))
by_place = @combine(
    groupby(reports, [:place, :day]),
    :follow = sum(:follow), :ignore = sum(:ignore)
)
draw(
    data(by_place) *
        mapping(
        :day => "Day", [:follow, :ignore] .=> "Reports";
        color = :place => "Place",
        col = dims(1) => renamer(["Where people are now", "Where infected"])
    ) * visual(Lines, linewidth = 2);
    figure = (; size = (800, 350))
)
```

![](xjyqota.png){width=800px height=350px}

Counting people where they were infected puts too many reports in the north, as some have left by the time they are reported.

Deaths work the same way, with the risk of death times the delay to it.

## Steps of time

A model counts time in steps, and people move and infect within them, so shorter steps are closer to real time.
