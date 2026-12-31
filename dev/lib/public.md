# Public API — ComposableStructure.jl

Which groups a population has, how they meet and how people move between them,
built by multiplying small parts.

# Examples

```jldoctest
using ComposableStructure, LinearAlgebra

age = strata(:age => [:child, :adult]; home = [2 1; 1 2], work = [0 0; 0 5])
place = strata(:place => [:north, :south]; home = I, work = [0.9 0.2; 0.1 0.8])
people = age * place
contacts(people)

# output

4×4 Matrix{Float64}:
 2.0  1.0  0.0  0.0
 1.0  6.5  0.0  1.0
 0.0  0.0  2.0  1.0
 0.0  0.5  1.0  6.0
```

## `Neighbours`

Which groups are next to each other, as [`neighbours`](@ref) gives it.

It is a list of pairs and not a matrix.
Groups are numbered in the order of `collect(people)`.

# Fields
- `from`, `to`: the two groups of each pair.
  Each pair is there once, with the lower number in `from`.
- `weights`: the weight of each pair.
- `totals`: the sum of the weights of the pairs that each group is in, which is
  0 for a group with no neighbours.
- `connected`: the number of the connected set that each group is in.
  You can get from any group of a set to any other by going from neighbour to
  neighbour, and a group with no neighbours is a set of its own.
  The sets are numbered 1, 2 and so on with no gaps, in the order of the first
  group of each, so `maximum(graph.connected)` is how many there are.

## `Strata`

The groups that [`strata`](@ref) builds, on their own or multiplied together.

It is a vector with a named tuple for each group, so anything that reads a
vector of named tuples or a Tables.jl table can use it.
`people.age` is the age of each group.

`copy(people)` and `people[:]` are the same groups, with their matrices, moves
and neighbours, and `filter` keeps those of some groups.
Anything else that makes a new vector, such as `collect(people)` or
`people[1:2]`, gives the rows alone.

Internal: `levels`, `cells`, `settings`, `default`, `moves` and `neighbours` hold
what the groups were built from.

# Examples

```jldoctest
using ComposableStructure

people = strata(:age => [:child, :adult]) * strata(:place => [:north, :south])
people[3]

# output

(age = :child, place = :south)
```

## `adjacency`

Which groups are next to each other, as a matrix with a row and a column for
each group.

[`neighbours`](@ref ComposableStructure.neighbours) gives the same as a list,
which is much smaller when there are many groups.

# Arguments
- `people`: the groups, from [`strata`](@ref).

# Keyword Arguments
- `form`: what is in the matrix.
  - `:binary`, the default, has 1 for neighbours.
  - `:weighted` has the weight of each pair.
  - `:average` has the weights divided by the sum of their row, so
    `adjacency(people; form = :average) * x` is the average of `x` over the
    neighbours of each group.
    A group with no neighbours has a row of zeros, and so an average of 0.

Everything else is 0 in all three.

# Examples

```jldoctest
using ComposableStructure
using ComposableStructure: adjacency

age = strata(
    :age => [:child, :adult, :old];
    neighbours = [:child => :adult, (:adult => :old) => 3]
)
adjacency(age; form = :average)

# output

3×3 Matrix{Float64}:
 0.0   1.0  0.0
 0.25  0.0  0.75
 0.0   1.0  0.0
```

## `by_day`

A table with a row for each group and day, from matrices with a row for each
group and a column for each day.

It is a vector of named tuples, so `DataFrame` and plotting packages read it.
The groups change fastest, in the order of `people`.

Without matrices, `by_day(people, days)` has the groups and days alone, which
is the table a formula needs for a number by group and day.

# Arguments
- `people`: the groups, from [`strata`](@ref).
- `days`: the day of each column, such as `1:40`.
  Without it the columns of the matrices are numbered from 1.

# Keyword Arguments
- `values`: the matrices, each named as its column of the table, such as
  `infections = y`.

# Examples

```jldoctest
using ComposableStructure

place = strata(:place => [:north, :south])
by_day(place; infections = [1 2 4; 0 1 1])[1:3]

# output

3-element Vector{@NamedTuple{place::Symbol, day::Int64, infections::Int64}}:
 (place = :north, day = 1, infections = 1)
 (place = :south, day = 1, infections = 0)
 (place = :north, day = 2, infections = 2)
```

The groups and days alone:

```jldoctest
using ComposableStructure

place = strata(:place => [:north, :south])
by_day(place, 1:2)

# output

4-element Vector{@NamedTuple{place::Symbol, day::Int64}}:
 (place = :north, day = 1)
 (place = :south, day = 1)
 (place = :north, day = 2)
 (place = :south, day = 2)
```

## `by_person`

A table with a row for every person in a population, infected or not, from the
size of each group and the cases of an outbreak.

The first rows are the cases, in their own order, with a column for each part
of the groups and then the columns of the case.
After them comes a row for each person who was never infected, group by group,
where every column of a case but `group` is `missing`.

It is a vector of named tuples, so `DataFrame` reads it.

# Arguments
- `people`: the groups, from [`strata`](@ref).
- `sizes`: the number of people in each group, cases included.
- `cases`: a vector with a named tuple for each case, such as
  `tree.individuals` from a tree of infections.
  Each has a `group`, the number of the case's group in `people`.

# Examples

```jldoctest
using ComposableStructure

arm = strata(:arm => ["control", "vaccine"])
cases = [(group = 1, day = 3), (group = 2, day = 5)]
everyone = by_person(arm, [2, 3], cases)
foreach(person -> println(values(person)), everyone)

# output

("control", 1, 3)
("vaccine", 2, 5)
("control", 1, missing)
("vaccine", 2, missing)
("vaccine", 2, missing)
```

# See also
- [`by_day`](@ref): a table by group and day.

## `compartments`

The matrices of a compartment model with groups, `F` for new infections and `V`
for everything else.

Everyone who is infected goes through the same stages, and people in a stage
infect others at a rate of its own.
With a compartment for each group and stage, the infected people follow

```math
\frac{dx}{dt} = (F - V) x
```

while few people have been infected.
The compartments are in the order of `people * strata(:stage => 1:k)`, with
every group in the first stage, then every group in the second.

`F` and `V` are the matrices of a next-generation calculation, so
`reproduction_number(NextGeneration(V), F)` in ReproductionNumber gives R for
the whole population.

With LoweredDistributions loaded, `compartments(K, lower(delay))` takes the
stages from a delay.

# Arguments
- `K`: the infections one infected person causes, from [`mixing`](@ref).
- `S`: the rates of moving between stages, with a row for the stage a person
  leaves and a column for the one they enter, and minus the rate of leaving on
  the diagonal.
- `start`: the chance of starting in each stage.
- `infectious`: how infectious people are in each stage, compared with the
  other stages.
  Without it, people infect others as they finish the stages, which are then
  those of a generation time.

# Keyword Arguments
- `moves`: the rates of moving between groups, from [`move_rates`](@ref), or
  `nothing`.

# Examples

```jldoctest
using ComposableStructure

place = strata(:place => [:north, :south], [0.9 0.2; 0.1 0.8])
latent, infectious = 0.5, 0.25
S = [-latent latent; 0 -infectious]
F, V = compartments(mixing(place, 2), S, [1, 0], [0, 1])
F

# output

4×4 Matrix{Float64}:
 0.0  0.0  0.45  0.1
 0.0  0.0  0.05  0.4
 0.0  0.0  0.0   0.0
 0.0  0.0  0.0   0.0
```

The matrices of a disease model from AlgebraicPetri with groups, for R while
few people have been infected.

It takes the arguments of [`stratify`](@ref), so R is that of the same model.

Only defined when AlgebraicPetri is loaded.

# Arguments
- `disease`: a labelled Petri net from AlgebraicPetri.
- `people`: the groups, from [`strata`](@ref).
- `K`: the infections between groups, from [`mixing`](@ref).
- `infected`: the states of infected people who can still infect, now or later,
  such as `[:E, :I]`.

# Keyword Arguments
- `rates`: the rate of each transition of `disease`, by name.
- `moves`: the rates of moving, from [`move_rates`](@ref), or `nothing`.
- `stay`: the states in which nobody moves.

# Examples

```julia
using ComposableStructure, AlgebraicPetri

place = strata(:place => [:north, :south], [0.9 0.2; 0.1 0.8])
sir = LabelledPetriNet(
    [:S, :I, :R], :infect => ((:S, :I) => (:I, :I)), :recover => (:I => :R)
)
rates = (infect = 0.2, recover = 0.2)
F, V = compartments(sir, place, mixing(place, 2), [:I]; rates)
```

## `contacts`

The contacts between every pair of groups, as a matrix.

Element `[g, h]` is the contacts one person in group `h` has with people in
group `g`, in the order of `people`:

```math
C_{gh} = \sum_{s} w_s \prod_{p} M^{(p, s)}_{g_p h_p},
```

where ``M^{(p, s)}`` is the matrix of part ``p`` for setting ``s``, ``g_p`` the
level of part ``p`` that group ``g`` has, and ``w_s`` the scale of the setting,
1 unless given.

# Arguments
- `people`: the groups, from [`strata`](@ref).

# Keyword Arguments
- `scales`: a number that multiplies a setting, such as `school = 0.5` for half
  the contacts at school, or a vector with a number for each day.
  With a vector the result has a matrix for each day, `[g, h, day]`.

# Examples

```jldoctest
using ComposableStructure

age = strata(:age => [:child, :adult]; home = [2 1; 1 2], school = [6 1; 1 0])
contacts(age; school = 0.5)

# output

2×2 Matrix{Float64}:
 5.0  1.5
 1.5  2.0
```

## `filter`

The groups for which `keep` is `true`, with the contacts between them, their
moves and their neighbours.

# Arguments
- `keep`: a function of one group, a named tuple such as
  `(age = :old, place = :south)`.
- `people`: the groups, from [`strata`](@ref).

# Examples

```jldoctest
using ComposableStructure

people = strata(:age => [:child, :old]) * strata(:place => [:north, :south])
filter(p -> p.age == :child || p.place == :north, people).place

# output

3-element Vector{Symbol}:
 :north
 :north
 :south
```

## `mixing`

The infections in every group caused by one infected person in each group, as a
matrix.

`R` is the number of people one infected person in a group infects, and the
contacts only say whom:

```math
K_{gh} = R_h \frac{C_{gh}}{\sum_{i} C_{ih}},
```

where ``C`` is [`contacts`](@ref)`(people)`, so column ``h`` adds up to
``R_h``.

Scaling a setting therefore changes who is infected, but not how many.
When fewer contacts should mean fewer infections, multiply the contacts by the
chance `p` that one of them leads to an infection, `p * contacts(people)`, and
use that matrix in place of this one.

# Arguments
- `people`: the groups, from [`strata`](@ref).
- `R`: a number for everyone, a vector with a number for each group, or a
  matrix with a row for each group and a column for each day.

# Keyword Arguments
- `scales`: a number, or a vector with a number for each day, that multiplies
  the contacts of a setting, as for [`contacts`](@ref).

A value by day gives a matrix for each day, `[g, h, day]`.

# Examples

```jldoctest
using ComposableStructure

age = strata(:age => [:child, :adult], [6 1; 2 4])
mixing(age, [2.0, 1.0])

# output

2×2 Matrix{Float64}:
 1.5  0.2
 0.5  0.8
```

## `move_rates`

The rates of moving between groups, as a matrix.

Element `[g, h]` is the rate at which a person in group `h` moves to group `g`,
per day, and the diagonal is minus the rate of leaving, so every column adds up
to 0.
[`movement`](@ref) gives where people are after some days of moving at these
rates.

# Arguments
- `people`: the groups, from [`strata`](@ref) with `moves`.

# Keyword Arguments
- `scales`: a number, or a vector with a number for each move, that multiplies
  the rates of a part, as for [`movement`](@ref).

# Examples

```jldoctest
using ComposableStructure

place = strata(:place => [:north, :south]; moves = [(:north => :south) => 0.1])
move_rates(place)

# output

2×2 Matrix{Float64}:
 -0.1  0.0
  0.1  0.0
```

## `movement`

Where people are after some days of moving, as a matrix.

Element `[g, h]` is the chance that a person in group `h` is in group `g` after
`days`, so every column adds up to 1:

```math
P = \exp(Q \, d),
```

where ``d`` is the days and ``Q_{gh}`` the rate of moving from group ``h`` to
group ``g``.
A move changes one part and leaves the others as they are, and nobody moves to
a group that was filtered out.

# Arguments
- `people`: the groups, from [`strata`](@ref) with `moves`.
- `days`: how long they move for.

# Keyword Arguments
- `scales`: for a part, a number that multiplies the rates of its moves, or a
  vector with a number for each move in the order they were given.
  To fit the rates themselves, give the moves a rate of 1.

# Examples

```jldoctest
using ComposableStructure

place = strata(:place => [:north, :south]; moves = [(:north => :south) => 0.1])
round.(movement(place, 7); digits = 2)

# output

2×2 Matrix{Float64}:
 0.5  0.0
 0.5  1.0
```

`P = movement(people)` is where people are a day later, and
`Recurrence(Moving(w, P); coupling = K)` in ComposableRecurrences is a renewal
model in which people move after they are infected.

## `neighbours`

Which groups are next to each other, as a list of pairs.

Give each part its neighbours in [`strata`](@ref).
Ages next to each other, wards that share staff and places that share a border
are all the same thing here, and nothing needs a map.

In a product, two groups are neighbours if they are neighbours in one part and
the same in all the others.
`filter` drops the pairs of the groups that it drops.
That can cut the rest into sets with no path between them, and `connected` says
which set each group is in.

A smooth effect over the groups needs only this list.
Its size is often measured by the sum over pairs of the weight times the square
of the difference,

```math
\sum_{k} w_k (x_{a_k} - x_{b_k})^2,
```

where pair ``k`` joins the groups ``a_k`` and ``b_k`` with weight ``w_k``.

# Arguments
- `people`: the groups, from [`strata`](@ref).

# Returns
A [`Neighbours`](@ref ComposableStructure.Neighbours), with the plain vectors
`from`, `to`, `weights`, `totals` and `connected`.

# Examples

```jldoctest
using ComposableStructure
using ComposableStructure: neighbours

age = strata(
    :age => [:child, :adult, :old];
    neighbours = [:child => :adult, :adult => :old]
)
graph = neighbours(age)

# output

Neighbours: 2 pairs among 3 groups, in 1 connected set
```

Without the adults, nobody is left next to anyone:

```jldoctest
using ComposableStructure
using ComposableStructure: neighbours

age = strata(
    :age => [:child, :adult, :old];
    neighbours = [:child => :adult, :adult => :old]
)
neighbours(filter(p -> p.age != :adult, age)).connected

# output

2-element Vector{Int64}:
 1
 2
```

# See also
- [`adjacency`](@ref ComposableStructure.adjacency): the same as a matrix.

## `strata`

One part of a population: a name, its levels and how people in them meet.

Multiply parts with `*` to get every combination of their levels, with the
first part changing fastest, and drop combinations that don't exist with
`filter`.

Each keyword is a setting, a way of meeting that you name, such as `home` or
`work`.
Parts multiply within a setting, so work contacts are those by age times those
by place, and [`contacts`](@ref) adds the settings up.
Every part therefore needs a matrix for every setting that any of them names.

A setting is a matrix with a column for each level a person can be in and a row
for each level they can meet.
A survey table often has a row for each person asked, so transpose it first.
Use `I` when people only meet others in the same level.

People can also move from one level to another for good.
`moves = [(:north => :south) => 0.05]` moves people from the north to the south
at a rate of 0.05 a day, and [`movement`](@ref) says where they end up.
A rate can be a function of the person, such as
`p -> p.age == :old ? 0.01 : 0.05`.
People who visit and come back are contacts, not moves.

Levels can also be next to each other, such as ages in order or places that
share a border.
`neighbours = [:north => :mid, :mid => :south]` says so, and
[`neighbours`](@ref ComposableStructure.neighbours) gives the pairs of groups.
It says nothing about who meets or moves.

Build the groups once, before a fit, as Enzyme can't differentiate their
matrices.
The scales in [`contacts`](@ref) and [`movement`](@ref) can be fitted.

# Arguments
- `part`: the name and the levels, such as `:age => [:child, :adult]`.
- `matrix`: one matrix, or `I`, for every setting that isn't named.

# Keyword Arguments
- `moves`: a list of moves, each `(from => to) => rate`, with rates per day.
- `neighbours`: a list of pairs, each once or from both sides.
  `:mid => [:north, :south]` is two pairs, and `(:mid => :north) => 2` has a
  weight of 2 in place of 1.
  A matrix that is the same both ways, with 0 for levels that are not next to
  each other, does as well.
- `settings`: a matrix, or `I`, for each setting.

# Examples

```jldoctest
using ComposableStructure, LinearAlgebra

age = strata(:age => [:child, :adult, :old]; home = ones(3, 3))
place = strata(:place => [:north, :south]; home = I)
people = filter(p -> !(p.age == :old && p.place == :south), age * place)
length(people)

# output

5
```

# See also
- [`contacts`](@ref): the contacts between every pair of groups.
- [`mixing`](@ref): the infections in every group from each other group.
- [`movement`](@ref): where people are after some days.

## `stratify`

Groups and movement for a disease model written as a Petri net in
AlgebraicPetri.

It returns `(; petri_net, rates)`, a `LabelledPetriNet` with every state of the
disease for every group, such as `:I_child_north`, and a dictionary with the
rate of each transition by name, which `vectorfield(petri_net)` takes as its
parameters.

An infection has two inputs, and the infectious person is the one who is still
there afterwards, as `I` is in `(:S, :I) => (:E, :I)`.
Its rate from group ``h`` to group ``g`` is the rate given for it times
``K_{gh}``.
With `K = mixing(people)` that rate is the infections one person causes in a
day.
With `K = mixing(people, R)` it is the rate at which people stop being
infectious, so that each causes ``R`` infections in all.
Every other transition happens within a group.

Only defined when AlgebraicPetri is loaded.

# Arguments
- `disease`: a labelled Petri net from AlgebraicPetri.
- `people`: the groups, from [`strata`](@ref).
- `K`: the infections between groups, from [`mixing`](@ref).

# Keyword Arguments
- `rates`: the rate of each transition of `disease`, by name.
- `moves`: the rates of moving, from [`move_rates`](@ref), or `nothing`.
- `stay`: the states in which nobody moves, such as `[:H]` for hospital.
- `sizes`: the number of people in each group, when the states count people.
  They stay fixed as people move, so use rates of moving that keep the number
  in each group about level.
  Without it the susceptible state is the share of its group.

# Examples

```julia
using ComposableStructure, AlgebraicPetri

place = strata(:place => [:north, :south], [0.9 0.2; 0.1 0.8])
sir = LabelledPetriNet(
    [:S, :I, :R], :infect => ((:S, :I) => (:I, :I)), :recover => (:I => :R)
)
stratify(sir, place, mixing(place, 2); rates = (infect = 0.2, recover = 0.2))
```

# See also
- [`compartments`](@ref): the matrices of the same model, for R.
