# ComposableStructure

Build the groups in an infectious disease model, such as age by place, and get who infects whom and how people move between them.

## Why ComposableStructure?
- Describe age, place or vaccination once each, and multiply them to get every group.

- Keep each way of meeting, such as home or work, as its own setting, and change one without touching the others.

- Say how many people someone in each group infects, and get back who they are.

- Tell people who visit from people who move for good, and follow the ones who move after they are infected.

- Drop groups that don't exist with `filter`, and the contacts follow.

- Get back a table with a row for each group and an ordinary matrix of contacts, which go wherever a model takes them.

## Installation

With Julia 1.12 or later:

```julia
using Pkg
Pkg.add("ComposableStructure")
```

## Getting started

The [tutorials](/tutorials/index#tutorials) build up a population one part at a time.

`strata` makes one part. Each keyword is a setting, with a column for each age a person can be and a row for each age they meet. The numbers here are made up. The example below also uses LinearAlgebra, AlgebraOfGraphics, and CairoMakie. LinearAlgebra comes with Julia, and gives `I`.

```julia
using ComposableStructure, LinearAlgebra

age = strata(
    :age => [:child, :adult, :old];
    home = [2.0 1.0 0.2; 1.0 1.5 0.4; 0.1 0.2 1.0],
    work = [0.0 0.0 0.0; 0.0 5.0 0.5; 0.0 0.2 0.1]
)
```

```ansi
strata(:age => [:child, :adult, :old]; home = 3×3 matrix, work = 3×3 matrix)
```

People only meet at home within a place, which is `I`. At work, a tenth of the north's contacts are in the south, and a fifth of the south's are in the north.

```julia
place = strata(:place => [:north, :south]; home = I, work = [0.9 0.2; 0.1 0.8])
```

```ansi
strata(:place => [:north, :south]; home = I, work = 2×2 matrix)
```

Multiplying the parts gives every pair of an age and a place, and `filter` drops the ones that don't exist. Here nobody old lives in the south.

```julia
people = filter(p -> !(p.age == :old && p.place == :south), age * place)
```

```ansi
filter(..., strata(:age => [:child, :adult, :old]; home = 3×3 matrix, work = 3×3 matrix) * strata(:place => [:north, :south]; home = I, work = 2×2 matrix)) with 5 of 6 groups
```

`contacts` multiplies the parts within each setting and adds the settings up.

```julia
C = contacts(people)
```

```ansi
5×5 Matrix{Float64}:
 2.0  1.0   0.2   0.0  0.0
 1.0  6.0   0.85  0.0  1.0
 0.1  0.38  1.09  0.0  0.04
 0.0  0.0   0.0   2.0  1.0
 0.0  0.5   0.05  1.0  5.5
```

A map of the matrix, with [AlgebraOfGraphics](https://aog.makie.org/stable/) and [CairoMakie](https://docs.makie.org/stable/), shows that places only meet through adults and older people at work:

```julia
using AlgebraOfGraphics, CairoMakie

groups = ["$(p.age), $(p.place)" for p in people]
pairs_of_groups = (
    person = repeat(groups; inner = length(groups)),
    meets = repeat(groups; outer = length(groups)), contacts = vec(C),
)
draw(
    data(pairs_of_groups) *
        mapping(:person => sorter(groups), :meets => sorter(groups), :contacts) *
        visual(Heatmap);
    axis = (; xticklabelrotation = pi / 4)
)
```

![](wpebsdp.png){width=600px height=450px}

`mixing` turns the contacts into infections. Its columns add up to R, the number of people that one infected person in each group infects.

```julia
R = [1.6, 1.1, 0.8, 1.6, 1.1]
K = mixing(people, R)
```

```ansi
5×5 Matrix{Float64}:
 1.03226    0.139594   0.0730594  0.0       0.0
 0.516129   0.837563   0.310502   0.0       0.145889
 0.0516129  0.0530457  0.398174   0.0       0.00583554
 0.0        0.0        0.0        1.06667   0.145889
 0.0        0.069797   0.0182648  0.533333  0.802387
```

The matrix is the coupling of a renewal model, such as `Recurrence` in ComposableRecurrences. [Mixing and movement](/tutorials/mixing#mixing) runs one, with contacts that change over time and people who move. [Compartments](/tutorials/compartments#compartments) uses the same matrix in an SEIR model.

## Related packages
- [ComposableFormulas.jl](https://github.com/EpiAware/ComposableFormulas.jl) turns a formula over the table of groups into a number for each group.

- [ComposableRecurrences.jl](https://composablerecurrences.epiaware.org/dev/) runs renewal models, which take the infections between groups as their coupling.

- [ComposedDistributions.jl](https://composeddistributions.epiaware.org/dev/) builds trees of who infected whom, which take the infections between groups as their `groups`.

- [LoweredDistributions.jl](https://lowereddistributions.epiaware.org/dev/) turns a delay into the stages of a compartment model.

- [ReproductionNumber.jl](https://github.com/EpiAware/ReproductionNumber.jl) gives R for the whole population from the matrices of `compartments`.

- [AlgebraicPetri.jl](https://algebraicjulia.github.io/AlgebraicPetri.jl/dev/) multiplies whole disease models by population structure, and is where the idea of a product of parts comes from. `stratify` adds the groups and moves here to a disease written with it. [Libkind and others](https://arxiv.org/abs/2203.16345) describe it.

## Where to learn more
- [GitHub Repository](https://github.com/EpiAware/ComposableStructure.jl)

## Contributors

Thanks to everyone who has contributed.

&lt;table&gt;   &lt;tbody&gt;     &lt;tr&gt;       &lt;td align="center" valign="top" width="14.28%"&gt;&lt;a href="https://github.com/seabbs"&gt;&lt;img src="https://avatars.githubusercontent.com/u/20317649?v=4" width="100px;" alt="Sam Abbott"/&gt;&lt;br /&gt;&lt;sub&gt;&lt;b&gt;Sam Abbott&lt;/b&gt;&lt;/sub&gt;&lt;/a&gt;&lt;br /&gt;&lt;a href="https://github.com/EpiAware/ComposableStructure.jl/commits?author=seabbs" title="code"&gt;💻&lt;/a&gt;&lt;/td&gt;     &lt;/tr&gt;   &lt;/tbody&gt; &lt;/table&gt;

## Contributing

We welcome contributions and new contributors! Please open an issue or pull request on [GitHub](https://github.com/EpiAware/ComposableStructure.jl). This package follows [ColPrac](https://github.com/SciML/ColPrac) and is formatted with [Runic](https://github.com/fredrikekre/Runic.jl).

## How to cite

If you use ComposableStructure in your work, please cite it. Citation metadata lives in `CITATION.cff` in the repository root, which GitHub renders as a "Cite this repository" button on the [repository page](https://github.com/EpiAware/ComposableStructure.jl).

## Code of conduct

Please note that the ComposableStructure project is released with a [Contributor Code of Conduct](https://github.com/EpiAware/.github/blob/main/CODE_OF_CONDUCT.md). By contributing, you agree to abide by its terms.
