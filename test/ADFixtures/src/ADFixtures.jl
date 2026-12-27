# PACKAGE-OWNED — scaffold writes this once and never overwrites it.
#
# AD-fixture registry implementing the EpiAwarePackageTools `ADRegistry`
# contract: scenarios (each with a ForwardDiff reference), a backend list,
# and broken/skip bookkeeping, consumed by the shared harness
# (`test/ad/setup.jl`).
module ADFixtures

using ADTypes: AutoForwardDiff, AutoReverseDiff, AutoEnzyme, AutoMooncake,
    AutoMooncakeForward
using DifferentiationInterface: DifferentiationInterface
import DifferentiationInterfaceTest as DIT
import ForwardDiff, ReverseDiff, Enzyme, Mooncake
using ComposableStructure: contacts, strata
using LinearAlgebra: I

export scenarios, backends, broken_scenario_names,
    backend_broken_scenarios, backend_skip_scenarios, reference_skip_scenarios

# ForwardDiff reference gradient for a scenario function.
function _reference(f, θ, contexts)
    return DifferentiationInterface.gradient(
        f, AutoForwardDiff(), θ, contexts...
    )
end

const AGE = strata(
    :age => [:child, :adult, :old];
    home = [2.0 1.0 0.2; 1.0 1.8 0.5; 0.1 0.3 1.0],
    work = [0.0 0.0 0.0; 0.0 5.0 0.4; 0.0 0.2 0.1],
    school = [7.0 0.6 0.0; 0.6 0.3 0.0; 0.0 0.0 0.0]
)
const PLACE = strata(
    :place => [:north, :south]; home = I, work = [0.9 0.2; 0.1 0.8], school = I
)
const PEOPLE = filter(p -> !(p.age == :old && p.place == :south), AGE * PLACE)
# Contacts counted in a survey, for each pair of groups.
const COUNTS = [mod(3g + 5h, 7) for g in 1:5, h in 1:5]

# The Poisson log density of the counts, without its constant.
poisson(C) = sum(@. COUNTS * log(C + 0.1) - C)

# Every scale is in `x`, on the log scale.
scales(x) = poisson(
    contacts(PEOPLE; home = exp(x[1]), work = exp(x[2]), school = exp(x[3]))
)
one_scale(x) = poisson(contacts(PEOPLE; school = exp(x[1])))

"The scenarios as `(; name, f, x)`."
function problems()
    start(n) = [0.3 * (-1)^i * i / 4 for i in 1:n]
    return [
        (name = "a scale for every setting", f = scales, x = start(3)),
        (name = "a scale for one setting", f = one_scale, x = start(1)),
    ]
end

@doc raw"""
    scenarios(; with_reference = false, category = :marginal)

The AD gradient scenarios. Each is a `DIT.Scenario{:gradient, :out}` whose
`res1` carries a ForwardDiff reference when `with_reference = true`.
"""
function scenarios(; with_reference::Bool = false, category::Symbol = :marginal)
    out = DIT.Scenario{:gradient, :out}[]
    category === :marginal || return out
    for (; name, f, x) in problems()
        res1 = with_reference ? _reference(f, x, ()) : nothing
        push!(out, DIT.Scenario{:gradient, :out}(f, x; name, res1))
    end
    return out
end

@doc raw"""
    backends()

The AD backends to test, as `(; name, backend)` named tuples.
"""
function backends()
    return [
        (name = "ForwardDiff", backend = AutoForwardDiff()),
        (
            name = "ReverseDiff (tape)",
            backend = AutoReverseDiff(compile = false),
        ),
        (
            name = "ReverseDiff (compiled)",
            backend = AutoReverseDiff(compile = true),
        ),
        (name = "Enzyme forward", backend = AutoEnzyme(mode = Enzyme.Forward)),
        (name = "Enzyme reverse", backend = AutoEnzyme(mode = Enzyme.Reverse)),
        (name = "Mooncake reverse", backend = AutoMooncake(config = nothing)),
        (name = "Mooncake forward", backend = AutoMooncakeForward()),
    ]
end

@doc raw"""
Scenarios broken on every backend, as `name => reason`.

Every entry states its cause, and a scenario that starts passing fails the
suite until it is removed from here.
"""
broken_scenario_names() = Dict{String, String}()

@doc raw"""
Per-backend broken scenarios, as `backend => Dict(scenario => reason)`, for
example `Dict("Enzyme reverse" => Dict("AR" => "needs runtime activity"))`.
"""
backend_broken_scenarios() = Dict{String, Dict{String, String}}()

@doc raw"""
Per-backend scenarios too unstable to run at all, in the same shape, with the
reason each cannot run.
"""
backend_skip_scenarios() = Dict{String, Dict{String, String}}()

# Optional, so it is not defined here: define `benchmark_scenario_names()` in
# this module to return the scenario names the docs benchmark page measures,
# when the full registry makes that build too slow. The managed page reads it
# when it exists.

@doc raw"""
Scenarios whose ForwardDiff reference is not cross-checked against finite
differences (non-smooth ones), as `name => reason`.
"""
reference_skip_scenarios() = Dict{String, String}()

end # module ADFixtures
