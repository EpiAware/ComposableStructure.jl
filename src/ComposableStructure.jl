@doc raw"""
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
"""
module ComposableStructure

# Module-scope `using` and `import` statements live here, not in the
# included files.
using LinearAlgebra: UniformScaling, I
using PrecompileTools: @compile_workload, @setup_workload
using DocStringExtensions: @template, DOCSTRING, EXPORTS, IMPORTS,
    TYPEDEF, TYPEDSIGNATURES

# Register the standard EpiAware docstring conventions before any
# docstrings are defined (see src/docstrings.jl).
include("docstrings.jl")

export strata, contacts, mixing, movement
export move_rates, compartments, by_day, by_person, stratify
public Strata, neighbours, adjacency, Neighbours
# So that its docstring for groups is on the public page.
public filter

include("moves.jl")
include("links.jl")
include("strata.jl")
include("contacts.jl")
include("mixing.jl")
include("movement.jl")
include("neighbours.jl")
include("compartments.jl")
include("by_day.jl")
include("by_person.jl")
include("stratify.jl")
include("show.jl")
include("precompile.jl")

end # module ComposableStructure
