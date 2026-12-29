# Tutorials

This page is for anyone who wants an infectious disease model with more than one group of people, such as ages or places. It assumes you can load a table in Julia, and know what a contact matrix is.

## Set up

Each page names the packages it loads. The docs environment of the repository has them, at versions that work together:

```sh
git clone https://github.com/EpiAware/ComposableStructure.jl
cd ComposableStructure.jl
julia --project=docs -e 'using Pkg; Pkg.instantiate()'
julia --project=docs
```

AlgebraicPetri can't be installed beside the others, so for [Petri nets](/tutorials/petri-nets#petri-nets) use `--project=docs/environments/algebraic-petri` in place of `--project=docs`.

## A first example

A population has two ages and two places. `strata` makes each part, and `*` gives every pair.

```julia
using ComposableStructure

age = strata(:age => [:child, :adult], [6.0 1.0; 1.0 4.0])
place = strata(:place => [:north, :south], [0.9 0.2; 0.1 0.8])
people = age * place
```

```ansi
strata(:age => [:child, :adult], 2×2 matrix) * strata(:place => [:north, :south], 2×2 matrix)
```

The groups are a table, with a column for each part. [DataFramesMeta](https://juliadata.org/DataFramesMeta.jl/stable/) loads `DataFrame`, which prints it.

```julia
using DataFramesMeta

DataFrame(people)
```

`contacts` gives the contacts of a person in each group, by column, with people in every group, by row.

```julia
contacts(people)
```

```ansi
4×4 Matrix{Float64}:
 5.4  0.9  1.2  0.2
 0.9  3.6  0.2  0.8
 0.6  0.1  4.8  0.8
 0.1  0.4  0.8  3.2
```

A child in the north meets 6 children, and 0.9 of those contacts are in the north, so the first number is 5.4.

## Which function to use

| To get                                                 | Write                                                            |
|:------------------------------------------------------ |:---------------------------------------------------------------- |
| the groups                                             | `strata(...) * strata(...)`, and `filter` to drop some           |
| who meets whom                                         | `contacts(people)`                                               |
| who infects whom, when you know R                      | `mixing(people, R)`                                              |
| who infects whom, when you know the chance per contact | `chance .* contacts(people)`                                     |
| where people are after some days                       | `movement(people, days)`                                         |
| infections when people move after infection            | `Recurrence(Moving(w, movement(people)); coupling = K)`          |
| reports by where people are now                        | `Convolution(Moving(delay, movement(people)))`                   |
| who infected whom, with a group for each person        | `branching(Poisson, delay, w; groups = K)`                       |
| how fast people move, for a model in compartments      | `move_rates(people)`                                             |
| R for the whole population                             | `compartments(K, S, start, infectious)`, then ReproductionNumber |
| a table by group and day                               | `by_day(people; infections)`                                     |
| the groups and days alone, for a formula               | `by_day(people, 1:40)`                                           |
| a row for everyone, infected or not                    | `by_person(people, sizes, cases)`                                |
| the number of a group                                  | `findfirst(==((age = :child, place = :south)), people)`          |

`Recurrence`, `Convolution` and `Moving` come from [ComposableRecurrences](https://composablerecurrences.epiaware.org/dev/), and `branching` from [ComposedDistributions](https://composeddistributions.epiaware.org/dev/). In every matrix a column is the person and a row is who they meet, whom they infect or where they go.

## Where to go next
- [Groups and how they meet](/tutorials/groups#groups) covers settings, missing groups and formulas, with a plot for each.

- [Mixing and movement](/tutorials/mixing#mixing) turns the groups into infections, with contacts that change and people who move.

- [Compartments](/tutorials/compartments#compartments) puts the same groups and movement in an SEIR model.

- [Trees of infections](/tutorials/trees#trees) uses the same groups for who infected whom, and compares the three kinds of model.

- [Petri nets](/tutorials/petri-nets#petri-nets) adds them to a disease model written with AlgebraicPetri.

- Full interface: [Public API](/lib/public#public-api).

- Problems and questions: open an issue on the [GitHub repository](https://github.com/EpiAware/ComposableStructure.jl).
