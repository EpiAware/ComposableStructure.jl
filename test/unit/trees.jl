@testsnippet Trees begin
    using CensoredDistributions, ComposableRecurrences, ComposedDistributions
    using Distributions, LinearAlgebra, LoweredDistributions, Random
    using LoweredDistributions: Expectation

    ages, places = [6.0 1.0; 2.0 4.0], [0.9 0.3; 0.1 0.7]
    people = strata(:age => [:child, :adult], ages) *
        strata(:place => [:north, :south], places)
    R = [1.5, 1.2, 1.1, 0.8]
    onset(g) = Gamma(3.0, people[g].age == :child ? 1.0 : 1.5)
    gt = Gamma(2.0, 2.5)
    first_group = findfirst(==((age = :adult, place = :north)), people)
    outbreak(groups; kwargs...) = branching(
        Poisson, varying(onset; covariate = :group), gt;
        groups, start = first_group, kwargs...
    )
end

@testitem "mixing gives a tree its groups, scored by hand" setup = [Trees] begin
    law = outbreak(mixing(people, R))
    tree = first(
        t for t in (rand(Xoshiro(s), law; max_time = 12.0) for s in 1:1000)
            if length(t.individuals) > 15 &&
            length(unique(c.group for c in t.individuals)) == 4
    )
    function byhand((; individuals, children, obs_time))
        score = 0.0
        for c in individuals
            age, place = people[c.group]
            a, p = age == :child ? 1 : 2, place == :north ? 1 : 2
            number = [1.5 1.1; 1.2 0.8][a, p]
            delay = Gamma(3.0, a == 1 ? 1.0 : 1.5)
            score += c.course === missing ?
                logccdf(delay, obs_time - c.birth_time) :
                logpdf(delay, c.course)
            score += logpdf(Poisson(number), c.n_children)
            c.parent === missing && continue
            # Whom the parent meets, by age and then by place.
            parent = people[individuals[c.parent].group]
            b, q = parent.age == :child ? 1 : 2, parent.place == :north ? 1 : 2
            score += log(ages[a, b] / sum(ages[:, b]))
            score += log(places[p, q] / sum(places[:, q]))
        end
        for c in children
            born = individuals[c.parent].birth_time
            score += c.time === missing ? logccdf(gt, obs_time - born) :
                logpdf(gt, c.time)
        end
        return score
    end
    @test logpdf(law, tree) ≈ byhand(tree)
end

@testitem "a tree, a renewal and compartments expect the same" setup = [
    Trees,
] begin
    # The old in the south are left out, so the groups are not every pair.
    some = filter(p -> !(p.age == :adult && p.place == :south), people)
    K, n, n_first, stop = mixing(some, R[1:3]), 3, 20, 15
    law = outbreak(K; seeds = zeros(n_first))

    F, V = compartments(K, lower(gt))
    N = size(F, 1)
    # The first rows count everyone infected so far.
    step = exp([zeros(N, N) F; zeros(N, N) (F - V)])
    state = zeros(2N)
    state[[first_group, N + first_group]] .= n_first
    exact = stack(day -> (step^day * state)[1:n], 1:stop)

    function renewal(per_day)
        ops = lower(law, Expectation; width = 1 / per_day, cutoff = 1.0e-6)
        steps = stop * per_day
        y = ops.birth(ones(n, steps); add = ops.seeds(steps))
        return cumsum(y; dims = 2)[:, per_day:per_day:steps]
    end
    coarse, fine = renewal(4), renewal(8)
    # The error halves with the step, so this leaves it out.
    @test 2 .* fine .- coarse ≈ exact rtol = 2.0e-3

    draws = 2000
    mean_tree = zeros(n, stop)
    for s in 1:draws, c in rand(Xoshiro(s), law; max_time = 15.0).individuals
        for day in max(1, ceil(Int, c.birth_time)):stop
            mean_tree[c.group, day] += 1 / draws
        end
    end
    @test mean_tree ≈ exact rtol = 0.02
end
