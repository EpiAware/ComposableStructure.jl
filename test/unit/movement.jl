@testitem "movement is the exponential of the rates" begin
    using LinearAlgebra

    moves = [(:n => :s) => 0.05, (:s => :n) => p -> p.age == :a ? 0.02 : 0.3]
    age = strata(:age => [:a, :b, :c]; moves = [(:a => :b) => 0.01])
    people = filter(
        p -> !(p.age == :b && p.place == :s),
        age * strata(:place => [:n, :s]; moves)
    )
    function byhand(ageing, north, south)
        rates = zeros(5, 5)
        for (h, from) in enumerate(people), (g, to) in enumerate(people)
            same_age, same_place = from.age == to.age, from.place == to.place
            if same_place && (from.age, to.age) == (:a, :b)
                rates[g, h] = 0.01 * ageing
            elseif same_age && !same_place && from.place == :n
                rates[g, h] = 0.05 * north
            elseif same_age && !same_place
                rates[g, h] = (from.age == :a ? 0.02 : 0.3) * south
            end
        end
        return rates - Diagonal(vec(sum(rates; dims = 1)))
    end
    P = movement(people)
    @test P ≈ exp(byhand(1, 1, 1)) rtol = 1.0e-10
    @test vec(sum(P; dims = 1)) ≈ ones(5)
    @test movement(people, 3) ≈ P^3
    @test movement(people, 365) ≈ exp(365 * byhand(1, 1, 1)) rtol = 1.0e-8
    @test movement(people, 0) ≈ I(5)
    # Scales of each move, up to very fast ones.
    @test movement(people; place = [2, 30], age = 5) ≈
        exp(byhand(5, 2, 30)) rtol = 1.0e-8
    @test movement(people; place = 2000) ≈ exp(byhand(1, 2000, 2000)) rtol =
        1.0e-7
    # Nobody moves unless they are said to.
    @test movement(strata(:age => 1:3)) == I(3)
end

@testitem "movement is type stable" begin
    moves = [(:n => :s) => 1, (:s => :n) => p -> 0.1]
    place = strata(:place => [:n, :s]; moves)
    @test (@inferred movement(place)) isa Matrix{Float64}
    @test (@inferred movement(place, 2; place = big"0.1")) isa Matrix{BigFloat}
end

@testitem "a renewal model with movement matches a simulation of people" begin
    using ComposableRecurrences, LinearAlgebra, Random

    travel = [0.9 0.2; 0.1 0.8]
    place = strata(
        :place => [:north, :south]; work = travel,
        moves = [(:north => :south) => 0.3, (:south => :north) => 0.1]
    )
    R, w = [1.5, 0.8], [0.2 0.5 0.3; 0.6 0.4 0.0]
    A = by_lag(mixing(place, R), movement(place), w)
    # One person infected in the north on day 0.
    history = [zeros(2, 2) [1.0, 0.0]]
    renewal = Recurrence(Pairwise(A))(1.0; history, stop = 6)

    # Follow each person through time, one exponential wait at a time.
    leaving = (0.3, 0.1)
    function where_after(rng, place, days)
        left = randexp(rng) / leaving[place]
        while left < days
            place = 3 - place
            left += randexp(rng) / leaving[place]
        end
        return place
    end
    # Infections are few enough a day for one to be at most one here.
    function simulate(rng, n)
        total = zeros(2, 6)
        for _ in 1:n
            cases = [(0, 1)]
            while !isempty(cases)
                day, infected_in = pop!(cases)
                here = infected_in
                for lag in 1:3
                    day + lag > 6 && break
                    here = where_after(rng, here, 1)
                    rate = R[here] * w[infected_in, lag]
                    # Two chances of half the rate keep each below one.
                    for _ in 1:2
                        rand(rng) < rate / 2 || continue
                        to = rand(rng) < travel[1, here] ? 1 : 2
                        total[to, day + lag] += 1
                        push!(cases, (day + lag, to))
                    end
                end
            end
        end
        return total ./ n
    end
    n = 200_000
    simulated = simulate(Xoshiro(1), n)
    @test simulated ≈ renewal rtol = 0.01
end

@testitem "by_lag moves people for as long as they have been infected" begin
    K, P = [1.0 0.2; 0.5 2.0], [0.9 0.3; 0.1 0.7]
    w = [0.2, 0.5, 0.3]
    @test by_lag(K, P, w) ≈ stack(l -> w[l] * K * P^l, 1:3)
    by_group = [0.2 0.8; 0.6 0.4]
    @test by_lag(K, P, by_group) ≈
        stack(l -> K * P^l * [by_group[1, l] 0; 0 by_group[2, l]], 1:2)
    days = stack([K, 2K, 0.5K])
    @test by_lag(days, P, w) ≈ stack(d -> by_lag(days[:, :, d], P, w), 1:3)
    @test (@inferred by_lag(K, P, w)) isa Array{Float64, 3}
    @test (@inferred by_lag(days, P, w)) isa Array{Float64, 4}
    three = [1 0 0; 0 1 0; 0 0 1]
    @test_throws "`K` is for 2 groups and `P` for 3" by_lag(K, three, w)
    @test_throws "`w` has 3 rows for 2 groups" by_lag(K, P, ones(3, 2))
end

@testitem "errors in the moves say what to write" begin
    levels = :place => [:n, :s]
    make(moves) = strata(levels; moves)
    @test_throws "moves = [(:n => :s) => 0.1]" make([:n => :s => 0.1])
    @test_throws "moves = [(:n => :s) => 0.1]" make((:n => :s) => 0.1)
    @test_throws "`place` has no :suoth; it has :n, :s" begin
        make([(:n => :suoth) => 0.1])
    end
    @test_throws "goes nowhere" make([(:n => :n) => 0.1])
    @test_throws "same move more than once" begin
        make([(:n => :s) => 0.1, (:n => :s) => 0.2])
    end
    @test_throws DomainError make([(:n => :s) => -1])
    @test_throws "a number, or a function" make([(:n => :s) => "fast"])
    people = strata(:age => [:a]) * make([(:n => :s) => 0.1])
    @test_throws "nobody moves by `age`" movement(people; age = 2)
    @test_throws "`plaec` is not a part" movement(people; plaec = 2)
    @test_throws "each of its 1 moves" movement(people; place = [1, 2])
    @test_throws DomainError movement(people; place = -1)
    @test_throws DomainError movement(people, -1)
    @test_throws DomainError movement(make([(:n => :s) => p -> -1.0]))
    @test_throws "more than 1000 times" movement(people, 10^6)
end

@testitem "moves print with the part" begin
    place = strata(
        :place => [:n, :s]; moves = [(:n => :s) => 0.1, (:s => :n) => p -> 1]
    )
    @test sprint(show, place) == "strata(:place => [:n, :s]; " *
        "moves = [(:n => :s) => 0.1, (:s => :n) => p -> ...])"
    zones = [(i => i + 1) => 1 for i in 1:5]
    @test sprint(show, strata(:zone => 1:6; moves = zones)) ==
        "strata(:zone => [1, 2, 3, 4, 5, 6]; moves = 5 moves)"
end

@testitem "a renewal model approaches the same model in compartments" begin
    using ComposableRecurrences, LinearAlgebra

    age = strata(:age => [:child, :adult], [2.0 1.5; 1.4 1.6])
    place = strata(
        :place => [:north, :south], [0.9 0.2; 0.1 0.8];
        moves = [(:north => :south) => 0.15, (:south => :north) => 0.1]
    )
    people = age * place
    K = mixing(people, [1.2, 1.6, 0.8, 1.5])
    first_case, days = [1.0, 0, 0, 0], 15

    # The generation time is a gamma with shape 2 and scale 2. Weights are
    # centred on each lag, and those before half a step go on the first lag
    # without a move.
    F(x) = x <= 0 ? 0.0 : 1 - (1 + x / 2) * exp(-x / 2)
    function infected(steps)
        h = 1 / steps
        w = [F((l + 0.5) * h) - F((l - 0.5) * h) for l in 1:(40steps - 1)]
        A = by_lag(K, movement(people, h), w)
        A[:, :, 1] .+= F(h / 2) .* K
        stop = days * steps
        add = [first_case zeros(4, stop - 1)]
        history = zeros(4, 1)
        y = Recurrence(Pairwise(A))(1.0; history, add, stop)
        return vec(sum(y; dims = 2))
    end

    # Two stages at a rate of 1/2, infecting on leaving the second, with the
    # infections so far in the last block. Solved exactly.
    Z, half = zeros(4, 4), 0.5I(4)
    Q = kron([-0.15 0.1; 0.15 -0.1], I(2))
    rates = [
        (Q - half) (K / 2) Z
        half (Q - half) Z
        Z (K / 2) Z
    ]
    exact = exp(days * rates)[9:12, 1] + first_case

    # Another implementation of the same discretisation, by the same formula
    # written out with Kronecker products, gave these.
    @test infected(1) ≈ [
        2.8217259956526313, 1.5187326743420204, 1.0497301461907647,
        0.9116936572646093,
    ] rtol = 1.0e-9
    # The error halves with the step, so two step sizes give the limit.
    @test 2infected(8) - infected(4) ≈ exact rtol = 2.0e-4
end

@testitem "by_lag moves people until something happens to them" begin
    P = [0.9 0.3; 0.1 0.7]
    delay = [0.1, 0.5, 0.3]
    @test by_lag(P, delay) ≈ stack(l -> delay[l + 1] * P^l, 0:2)
    by_group = [0.1 0.5 0.3; 0.4 0.0 0.2]
    @test by_lag(P, by_group) ≈
        stack(l -> P^l * [by_group[1, l + 1] 0; 0 by_group[2, l + 1]], 0:2)
    @test (@inferred by_lag(P, delay)) isa Array{Float64, 3}
    @test_throws "`delay` has 3 rows for 2 groups" by_lag(P, ones(3, 2))
    # The infections between groups in place of the movement.
    K = [1.0 0.2; 0.5 2.0]
    @test_throws "from `movement(people)`" by_lag(K, delay)
    @test_throws "from `movement(people)`" by_lag(P, K, delay)
end

@testitem "reports by where people are approach an exact solution" begin
    using ComposableRecurrences, LinearAlgebra

    people = strata(:age => [:child, :adult], [2.0 1.5; 1.4 1.6]) * strata(
        :place => [:north, :south], [0.9 0.2; 0.1 0.8];
        moves = [(:north => :south) => 0.15, (:south => :north) => 0.1]
    )
    K, Q = mixing(people, [1.2, 1.6, 0.8, 1.5]), move_rates(people)
    first_case, days = [1.0, 0, 0, 0], 15
    # The rate and the chance of a report depend on where people are infected.
    rate, chance = [0.5, 0.5, 0.2, 0.2], [0.6, 0.6, 0.9, 0.9]
    infection(x) = x <= 0 ? 0.0 : 1 - (1 + x / 2) * exp(-x / 2)
    report(x, j) = x <= 0 ? 0.0 : chance[j] * (1 - exp(-rate[j] * x))

    function reported(steps)
        h, stop = 1 / steps, days * steps
        mass(F, l) = F((l + 0.5) * h) - F((l - 0.5) * h)
        P = movement(people, h)
        A = by_lag(K, P, [mass(infection, l) for l in 1:(40steps - 1)])
        A[:, :, 1] .+= infection(h / 2) .* K
        add = [first_case zeros(4, stop - 1)]
        history = zeros(4, 1)
        y = Recurrence(Pairwise(A))(1.0; history, add, stop)
        delay = [mass(x -> report(x, j), l) for j in 1:4, l in 0:(stop - 1)]
        B = by_lag(P, delay)
        return [
            sum(
                B[i, j, l + 1] * y[j, t - l]
                    for t in 1:stop for l in 0:(t - 1) for j in 1:4
            ) for i in 1:4
        ]
    end

    # Two stages to infecting others, and for each person waiting to be
    # reported, both where they are and where they were infected.
    waiting = kron(Diagonal(-rate), I(4)) + kron(I(4), Q)
    enter, leave = zeros(16, 4), zeros(4, 16)
    for j in 1:4, i in 1:4
        i == j && (enter[i + 4 * (j - 1), j] = chance[j])
        leave[i, i + 4 * (j - 1)] = rate[j]
    end
    half, Z = 0.5I(4), zeros(4, 4)
    rates = [
        (Q - half) (K / 2) zeros(4, 16) Z
        half (Q - half) zeros(4, 16) Z
        zeros(16, 4) (enter * K / 2) waiting zeros(16, 4)
        Z Z leave Z
    ]
    start = [first_case; zeros(4); enter * first_case; zeros(4)]
    exact = (exp(days * rates) * start)[25:28]

    # The error halves with the step, so two step sizes give the limit.
    @test 2reported(4) - reported(2) ≈ exact rtol = 2.0e-3
end
