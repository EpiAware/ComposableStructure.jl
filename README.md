# ComposableStructure <picture><source media="(prefers-color-scheme: dark)" srcset="docs/src/assets/logo-dark.svg"><img src="docs/src/assets/logo.svg" width="150" alt="ComposableStructure logo" align="right"></picture>

<!-- badges:start -->
| **Documentation** | **Build Status** | **Code Quality** | **License & DOI** | **Downloads** |
|:-----------------:|:----------------:|:----------------:|:-----------------:|:-------------:|
| [![Stable](https://img.shields.io/badge/docs-stable-blue.svg)](https://composablestructure.epiaware.org/stable/) [![Dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://composablestructure.epiaware.org/dev/) | [![Test](https://github.com/EpiAware/ComposableStructure.jl/actions/workflows/test.yaml/badge.svg?branch=main)](https://github.com/EpiAware/ComposableStructure.jl/actions/workflows/test.yaml) [![codecov](https://codecov.io/gh/EpiAware/ComposableStructure.jl/graph/badge.svg)](https://codecov.io/gh/EpiAware/ComposableStructure.jl) [![AD](https://github.com/EpiAware/ComposableStructure.jl/actions/workflows/ad.yaml/badge.svg?branch=main)](https://github.com/EpiAware/ComposableStructure.jl/actions/workflows/ad.yaml) | [![code style: runic](https://img.shields.io/badge/code_style-%E1%9A%B1%E1%9A%A2%E1%9A%BE%E1%9B%81%E1%9A%B2-black)](https://github.com/fredrikekre/Runic.jl) [![Aqua QA](https://raw.githubusercontent.com/JuliaTesting/Aqua.jl/master/badge.svg)](https://github.com/JuliaTesting/Aqua.jl) [![JET](https://img.shields.io/badge/%E2%9C%88%EF%B8%8F%20tested%20with%20-%20JET.jl%20-%20red)](https://github.com/aviatesk/JET.jl) | [![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT) | [![Downloads](https://img.shields.io/badge/dynamic/json?url=http%3A%2F%2Fjuliapkgstats.com%2Fapi%2Fv1%2Ftotal_downloads%2FComposableStructure&query=total_requests&label=Downloads)](https://juliapkgstats.com/pkg/ComposableStructure) [![Downloads](https://img.shields.io/badge/dynamic/json?url=http%3A%2F%2Fjuliapkgstats.com%2Fapi%2Fv1%2Fmonthly_downloads%2FComposableStructure&query=total_requests&suffix=%2Fmonth&label=Downloads)](https://juliapkgstats.com/pkg/ComposableStructure) |

| ForwardDiff | ReverseDiff (tape) | ReverseDiff (compiled) | Enzyme forward | Enzyme reverse | Mooncake reverse | Mooncake forward |
|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| [![cov ForwardDiff](https://codecov.io/gh/EpiAware/ComposableStructure.jl/graph/badge.svg?flag=ad-forwarddiff)](https://app.codecov.io/gh/EpiAware/ComposableStructure.jl?flags%5B0%5D=ad-forwarddiff) | [![cov ReverseDiff](https://codecov.io/gh/EpiAware/ComposableStructure.jl/graph/badge.svg?flag=ad-reversediff)](https://app.codecov.io/gh/EpiAware/ComposableStructure.jl?flags%5B0%5D=ad-reversediff) | [![cov ReverseDiff compiled](https://codecov.io/gh/EpiAware/ComposableStructure.jl/graph/badge.svg?flag=ad-reversediff-compiled)](https://app.codecov.io/gh/EpiAware/ComposableStructure.jl?flags%5B0%5D=ad-reversediff-compiled) | [![cov Enzyme forward](https://codecov.io/gh/EpiAware/ComposableStructure.jl/graph/badge.svg?flag=ad-enzyme-forward)](https://app.codecov.io/gh/EpiAware/ComposableStructure.jl?flags%5B0%5D=ad-enzyme-forward) | [![cov Enzyme reverse](https://codecov.io/gh/EpiAware/ComposableStructure.jl/graph/badge.svg?flag=ad-enzyme-reverse)](https://app.codecov.io/gh/EpiAware/ComposableStructure.jl?flags%5B0%5D=ad-enzyme-reverse) | [![cov Mooncake reverse](https://codecov.io/gh/EpiAware/ComposableStructure.jl/graph/badge.svg?flag=ad-mooncake-reverse)](https://app.codecov.io/gh/EpiAware/ComposableStructure.jl?flags%5B0%5D=ad-mooncake-reverse) | [![cov Mooncake forward](https://codecov.io/gh/EpiAware/ComposableStructure.jl/graph/badge.svg?flag=ad-mooncake-forward)](https://app.codecov.io/gh/EpiAware/ComposableStructure.jl?flags%5B0%5D=ad-mooncake-forward) |
<!-- badges:end -->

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

The [tutorials](https://composablestructure.epiaware.org/dev/tutorials/) build up a population one part at a time.

`strata` makes one part.
Each keyword is a setting, with a column for each age a person can be and a row for each age they meet.
The numbers here are made up.
The example below also uses LinearAlgebra, AlgebraOfGraphics, and CairoMakie.
LinearAlgebra comes with Julia, and gives `I`.

```julia
using ComposableStructure, LinearAlgebra

age = strata(
    :age => [:child, :adult, :old];
    home = [2.0 1.0 0.2; 1.0 1.5 0.4; 0.1 0.2 1.0],
    work = [0.0 0.0 0.0; 0.0 5.0 0.5; 0.0 0.2 0.1]
)
```

People only meet at home within a place, which is `I`.
At work, a tenth of the north's contacts are in the south, and a fifth of the south's are in the north.

```julia
place = strata(:place => [:north, :south]; home = I, work = [0.9 0.2; 0.1 0.8])
```

Multiplying the parts gives every pair of an age and a place, and `filter` drops the ones that don't exist.
Here nobody old lives in the south.

```julia
people = filter(p -> !(p.age == :old && p.place == :south), age * place)
```

`contacts` multiplies the parts within each setting and adds the settings up.

```julia
C = contacts(people)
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

![Contacts between each pair of groups](docs/src/assets/readme-contacts.png)

`mixing` turns the contacts into infections.
Its columns add up to R, the number of people that one infected person in each group infects.

```julia
R = [1.6, 1.1, 0.8, 1.6, 1.1]
K = mixing(people, R)
```

The matrix is the coupling of a renewal model, such as `Recurrence` in ComposableRecurrences.
[Mixing and movement](https://composablestructure.epiaware.org/dev/tutorials/mixing) runs one, with contacts that change over time and people who move.
[Compartments](https://composablestructure.epiaware.org/dev/tutorials/compartments) uses the same matrix in an SEIR model.

## Related packages

- [ComposableFormulas.jl](https://github.com/EpiAware/ComposableFormulas.jl) turns a formula over the table of groups into a number for each group.
- [ComposableRecurrences.jl](https://composablerecurrences.epiaware.org/dev/) runs renewal models, which take the infections between groups as their coupling.
- [ComposedDistributions.jl](https://composeddistributions.epiaware.org/dev/) builds trees of who infected whom, which take the infections between groups as their `groups`.
- [LoweredDistributions.jl](https://lowereddistributions.epiaware.org/dev/) turns a delay into the stages of a compartment model.
- [ReproductionNumber.jl](https://github.com/EpiAware/ReproductionNumber.jl) gives R for the whole population from the matrices of `compartments`.
- [AlgebraicPetri.jl](https://algebraicjulia.github.io/AlgebraicPetri.jl/dev/) multiplies whole disease models by population structure, and is where the idea of a product of parts comes from.
  `stratify` adds the groups and moves here to a disease written with it.
  [Libkind and others](https://arxiv.org/abs/2203.16345) describe it.

## Where to learn more

- [GitHub Repository](https://github.com/EpiAware/ComposableStructure.jl)

## Contributors

Thanks to everyone who has contributed.

<!-- ALL-CONTRIBUTORS-LIST:START - Do not remove or modify this section -->
<!-- prettier-ignore-start -->
<!-- markdownlint-disable -->
<table>
  <tbody>
    <tr>
      <td align="center" valign="top" width="14.28%"><a href="https://github.com/seabbs"><img src="https://avatars.githubusercontent.com/u/20317649?v=4" width="100px;" alt="Sam Abbott"/><br /><sub><b>Sam Abbott</b></sub></a><br /><a href="https://github.com/EpiAware/ComposableStructure.jl/commits?author=seabbs" title="code">💻</a></td>
    </tr>
  </tbody>
</table>
<!-- markdownlint-restore -->
<!-- prettier-ignore-end -->

<!-- ALL-CONTRIBUTORS-LIST:END -->

<!-- standard-sections:start -->
<!-- MANAGED by EpiAwarePackageTools.scaffold — do not edit between the
     markers. These standard sections are re-rendered on every update;
     edit the package-owned sections outside them, or CITATION.cff. -->

## Contributing

We welcome contributions and new contributors!
Please open an issue or pull request on [GitHub](https://github.com/EpiAware/ComposableStructure.jl).
This package follows [ColPrac](https://github.com/SciML/ColPrac) and is formatted with [Runic](https://github.com/fredrikekre/Runic.jl).

## How to cite

If you use ComposableStructure in your work, please cite it.
Citation metadata lives in `CITATION.cff` in the repository root, which GitHub renders as a "Cite this repository" button on the [repository page](https://github.com/EpiAware/ComposableStructure.jl).

## Code of conduct

Please note that the ComposableStructure project is released with a [Contributor Code of Conduct](https://github.com/EpiAware/.github/blob/main/CODE_OF_CONDUCT.md).
By contributing, you agree to abide by its terms.
<!-- standard-sections:end -->
