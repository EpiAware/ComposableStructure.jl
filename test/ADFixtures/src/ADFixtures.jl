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
using ComposableRecurrences: Convolution, Moving, PerStratum, Recurrence,
    TimeVarying
using ComposableStructure: adjacency, by_day, compartments, contacts, mixing,
    move_rates, movement, neighbours, strata
using ComposedDistributions: branching, group_records, varying
using Distributions: Gamma, NegativeBinomial, logpdf
using LinearAlgebra: I
using Random: Xoshiro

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

# People who move, with one rate that depends on the person.
const MOVING = strata(
    :place => [:north, :south]; home = I, work = [0.9 0.2; 0.1 0.8], school = I,
    moves = [
        (:north => :south) => 1,
        (:south => :north) => p -> p.age == :child ? 0.5 : 1.0,
    ]
)
const MOVERS = filter(p -> !(p.age == :old && p.place == :south), AGE * MOVING)
const HISTORY = [1.0 2.0; 0.5 1.0; 0.1 0.2; 0.0 1.0; 0.3 0.4]
const INFECTIONS = [1.0 + mod(3g + 2t, 5) for g in 1:5, t in 1:6]
softmax(x) = exp.(x) ./ sum(exp, x)

# A renewal model with R by group, the scale of a setting, the rates of moving
# and the generation time all in `x`.
function renewal(x)
    K = mixing(MOVERS, exp.(x[1:5]); work = exp(x[6]), school = exp(x[7]))
    P = movement(MOVERS; place = exp.(x[8:9]))
    w = Moving(softmax(x[10:12]), P)
    y = Recurrence(w; coupling = K)(1.0; history = HISTORY, stop = 8)
    return sum(@. 3 * log(y) - y)
end

# R, and the scale of a setting, for each day.
function renewal_by_day(x)
    K = mixing(MOVERS, exp.(reshape(x[1:20], 5, 4)); school = exp.(x[21:24]))
    w = Moving([0.2, 0.5, 0.3], movement(MOVERS; place = exp(x[25])))
    model = Recurrence(w; coupling = TimeVarying(K))
    y = model(1.0; history = HISTORY, stop = 4)
    return sum(@. 3 * log(y) - y)
end

# Contacts by day as the coupling, with no movement.
function coupling_by_day(x)
    school = exp(x[1]) .* [1.0, 0.0, 0.5]
    C = contacts(PEOPLE; school, work = exp(x[2]))
    K = exp(x[3]) .* C
    model = Recurrence([0.6, 0.4]; coupling = TimeVarying(K))
    y = model(1.0; history = HISTORY, stop = 3)
    return sum(@. 3 * log(y) - y)
end

# Compartments, with R by group, the rates of moving, the rate of leaving each
# stage and how infectious each stage is all in `x`.
function stages(x)
    K = mixing(MOVERS, exp.(x[1:5]))
    Q = move_rates(MOVERS; place = exp.(x[6:7]))
    a, b = exp(x[8]), exp(x[9])
    S = [-a a; zero(a) -b]
    F, V = compartments(K, S, [1.0, 0.0], exp.(x[10:11]); moves = Q)
    F2, V2 = compartments(K, S, [0.7, 0.3])
    v = 1:10
    return sum(abs2, (F - V) * v) + sum(abs2, (F2 - V2) * v)
end

# Where people are when they are reported, with the rates of moving, the delay
# and the chance of a report by group in `x`.
function reports(x)
    P = movement(MOVERS; place = exp.(x[1:2]))
    delay = exp.(x[6:10]) .* permutedims(softmax(x[3:5]))
    y = Convolution(Moving(PerStratum(delay), P))(INFECTIONS)
    return sum(@. 3 * log(y) - y)
end

# Who infected whom, with R by group, the scales of two settings, how much the
# number infected varies and the delays all in `x`.
function tree_law(x)
    k, shape = exp(x[8]), exp(x[9])
    onset(g) = Gamma(3.0, PEOPLE[g].age == :child ? exp(x[10]) : exp(x[11]))
    return branching(
        R -> NegativeBinomial(k, k / (k + R)),
        varying(onset; covariate = :group), Gamma(shape, 2.5);
        groups = mixing(
            PEOPLE, exp.(x[1:5]); work = exp(x[6]), school = exp(x[7])
        ),
        start = 2, seeds = [0.0, 0.0, 0.0]
    )
end
# A tree with every group in it, and with the group of some people not known.
# It is read once, as in a fit.
const TREE = let
    tree = first(
        t for t in (
                rand(Xoshiro(s), tree_law(zeros(11)); max_time = 15.0)
                for s in 1:1000
            ) if length(unique(c.group for c in t.individuals)) == 5 &&
            length(t.individuals) < 30
    )
    individuals = [
        merge(c, (; group = c.id % 3 == 0 ? missing : c.group))
            for c in tree.individuals
    ]
    group_records(tree_law(zeros(11)), [merge(tree, (; individuals))])
end
tree_score(x) = logpdf(tree_law(x), TREE)

# Many groups, as a table that is too short can hide a gradient that gets lost
# when it grows. The matrices mix whole numbers and decimals.
const MANY = strata(
    :area => [Symbol(:area_, i) for i in 1:23];
    home = Real[i == j ? 1 : 0.1 * mod(3i + j, 4) for i in 1:23, j in 1:23],
    work = Union{Int, Float64}[
        mod(i + j, 3) == 0 ? 2 : 0.3 for i in 1:23, j in 1:23
    ]
)
function by_table(x)
    C = contacts(copy(MANY); home = exp(x[1]), work = exp(x[2]))
    y = C * [exp(x[3] + 0.1 * x[4] * d + 0.01 * g) for g in 1:23, d in 1:9]
    table = by_day(MANY; day_number = repeat((1:9)', 23), y)
    return sum(r -> r.y^2 / (1 + r.day_number + (r.area === :area_3)), table) /
        1000
end

# Numbers that are fixed next to ones that are fitted: R by group and by day, a
# scale for each day and a rate for each move.
const FIXED_R = [0.5 + mod(3g + 2d, 7) / 5 for g in 1:23, d in 1:9]
const FIXED_SCALE = [mod(d, 7) < 5 ? 1.0 : 0.4 for d in 1:9]
const MANY_MOVE = strata(
    :area => 1:23; moves = [(i => i + 1) => 0.01 * i for i in 1:22]
) * strata(:zone => [:n, :s]; moves = [(:n => :s) => 0.2])
const FIXED_MOVES = [0.5 + mod(3i, 5) / 5 for i in 1:22]
function fixed_beside_fitted(x)
    home, work = exp(x[1]), exp(x[2])
    P = movement(MANY_MOVE, home; area = FIXED_MOVES, zone = work)
    Q = move_rates(MANY_MOVE; area = FIXED_MOVES, zone = work)
    return sum(abs2, mixing(MANY, FIXED_R[:, 1]; home, work)) +
        sum(abs2, mixing(MANY, FIXED_R; home, work)) +
        sum(abs2, mixing(MANY, FIXED_R; home, work = FIXED_SCALE)) +
        sum(abs2, P) + sum(abs2, Q)
end

# The same numbers in arrays of `Real`, which say nothing of the type of number
# in them. Fitted ones are in the array, next to fixed ones or alone, or the
# array is fixed and they are beside it.
function as_real(f, size...)
    out = Array{Real}(undef, size...)
    for i in eachindex(out)
        out[i] = f(i)
    end
    return out
end
const REAL_R = as_real(g -> 0.5 + mod(3g, 7) / 5, 23)
const PAIR = strata(
    :age => [:child, :old]; home = Real[2 0.5; 0.5 1], work = [1.0 0; 0 3],
    moves = [(:child => :old) => 1, (:old => :child) => 0.5]
)

# The type of the result can't be inferred from such an array. It is stated for
# plain numbers, as Enzyme's forward mode can be wrong, with no error, for a
# function without a known one.
real_arrays(x) = sum_real_arrays(x)
real_arrays(x::Vector{Float64}) = sum_real_arrays(x)::Float64
function sum_real_arrays(x)
    a, b = exp(x[1]), exp(x[2])
    alone = as_real(i -> a * i / 200 + b, 23, 9)
    mixed = as_real(i -> 0.5 + mod(i, 3), 23)
    mixed[4] = a
    mixed[20] = b
    scale = as_real(i -> 1, 2)
    scale[1] = a * b
    return sum(abs2, mixing(MANY, a; home = b)) +
        sum(abs2, mixing(MANY, alone)) + sum(abs2, mixing(MANY, mixed)) +
        sum(abs2, mixing(MANY, REAL_R; home = a, work = b)) +
        sum(abs2, contacts(PAIR; home = scale, work = b)) +
        sum(abs2, movement(PAIR; age = scale)) +
        sum(abs2, move_rates(PAIR; age = scale))
end

# How much neighbours differ, from the list, and how far each group is from the
# average of its neighbours, from the matrix. The filter leaves a group with no
# neighbours. A value for each group and both scales are in `x`.
#
# The graph is made in the function on purpose. With one made beforehand, this
# `sum` over its indices can crash Enzyme in reverse mode on Julia 1.13. The
# case after this one keeps the graph and uses a loop.
const BORDERS = filter(
    p -> !(p.age == :old && p.place == :mid),
    strata(
        :age => [:child, :adult, :old];
        neighbours = [:child => :adult, (:adult => :old) => 2]
    ) * strata(
        :place => [:north, :mid, :south];
        neighbours = [:mid => [:north, :south]]
    )
)
function smooth(x)
    values, scale, share = x[1:8], exp(x[9]), 1 / (1 + exp(-x[10]))
    graph = neighbours(BORDERS)
    rough = sum(eachindex(graph.weights)) do k
        difference = values[graph.from[k]] - values[graph.to[k]]
        return graph.weights[k] * difference^2
    end
    average = adjacency(BORDERS; form = :average) * values
    return 8 * x[9] - scale * rough / 2 -
        sum(abs2, values - share * average)
end

# The same with a graph that is worked out once, as in a fit. It is read as a
# global and as an argument, both in a loop.
const GRAPH = neighbours(BORDERS)
function roughness(graph, values)
    total = zero(eltype(values))
    for k in eachindex(graph.weights)
        difference = values[graph.from[k]] - values[graph.to[k]]
        total += graph.weights[k] * difference^2
    end
    return total
end
function smooth_kept(x)
    values, scale = x[1:8], exp(x[9])
    total = 0 * scale
    for k in eachindex(GRAPH.weights)
        total += GRAPH.weights[k] *
            abs2(values[GRAPH.from[k]] - scale * values[GRAPH.to[k]])
    end
    return 8 * x[9] - scale * roughness(GRAPH, values) / 2 - total
end

"The scenarios as `(; name, f, x)`."
function problems()
    start(n) = [0.3 * (-1)^i * i / 4 for i in 1:n]
    return [
        (name = "a scale for every setting", f = scales, x = start(3)),
        (name = "a scale for one setting", f = one_scale, x = start(1)),
        (name = "renewal with movement", f = renewal, x = start(12)),
        (name = "renewal by day", f = renewal_by_day, x = start(25) ./ 5),
        (name = "contacts by day", f = coupling_by_day, x = start(3)),
        (name = "reports with movement", f = reports, x = start(10) ./ 3),
        (name = "compartments", f = stages, x = start(11) ./ 3),
        (name = "a table of many groups", f = by_table, x = start(4)),
        (name = "fixed numbers", f = fixed_beside_fitted, x = start(2)),
        (name = "arrays of real numbers", f = real_arrays, x = start(2)),
        (name = "smooth over neighbours", f = smooth, x = start(10) ./ 3),
        (name = "a graph kept", f = smooth_kept, x = start(9) ./ 3),
        (name = "a tree of infections", f = tree_score, x = start(11) ./ 3),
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
