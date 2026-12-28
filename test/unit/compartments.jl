@testitem "compartments infect and move people as written by hand" begin
    using LinearAlgebra

    place = strata(
        :place => [:n, :s], [0.9 0.2; 0.1 0.8];
        moves = [(:n => :s) => 0.15, (:s => :n) => 0.1]
    )
    people = strata(:age => [:a, :b], [2.0 1.5; 1.4 1.6]) * place
    K, Q = mixing(people, [1.2, 1.6, 0.8, 1.5]), move_rates(people)
    @test movement(people, 3) ≈ exp(3Q)
    σ, γ = 0.4, 0.25
    F, V = compartments(K, [-σ σ; 0 -γ], [1, 0], [0, 2]; moves = Q)
    # A person is infectious for 1 / γ days, whatever the scale of how
    # infectious they are.
    function byhand(x)
        exposed, infectious = x[1:4], x[5:8]
        return [
            γ * K * infectious - σ * exposed + Q * exposed
            σ * exposed - γ * infectious + Q * infectious
        ]
    end
    x = [3.0, 1, 4, 1, 5, 9, 2, 6]
    @test (F - V) * x ≈ byhand(x)
    @test compartments(K, [-σ σ; 0 -γ], [1, 0], [0, 2])[2] * x ≈
        -byhand(x) + F * x + [Q * x[1:4]; Q * x[5:8]]
end

@testitem "R from compartments is that of the mixing when nobody moves" begin
    using LinearAlgebra, ReproductionNumber
    using ReproductionNumber: NextGeneration

    people = strata(:age => [:a, :b, :c], [6 1 1; 2 4 1; 1 1 2])
    K = mixing(people, [2.0, 1.0, 0.5])
    S = [-1.0 0.6 0.2; 0 -0.5 0.5; 0 0 -0.3]
    whole = maximum(abs, eigvals(K))
    for infectious in ([0.0, 1, 0.5], [1, 1, 1])
        F, V = compartments(K, S, [0.8, 0.2, 0], infectious)
        @test reproduction_number(NextGeneration(V), F) ≈ whole
    end
    F, V = compartments(K, S, [0.8, 0.2, 0])
    @test reproduction_number(NextGeneration(V), F) ≈ whole
end

@testitem "stages can come from a delay" begin
    using Distributions, LoweredDistributions

    K = [1.0 0.2; 0.5 0.8]
    S = [-0.4 0.4 0; 0 -0.4 0.4; 0 0 -0.4]
    delay = lower(Gamma(3.0, 2.5))
    F, V = compartments(K, delay)
    @test F ≈ first(compartments(K, S, [1, 0, 0], [0, 0, 1]))
    @test V ≈ last(compartments(K, S, [1, 0, 0]))
    @test !any(x -> x === -0.0, F)
    # Rates that don't quite add up, as after rounding.
    rough = [-0.3 0.1 + 0.2 0; 0 -0.4 0.4; 0 0 -0.4]
    @test -0.3 + (0.1 + 0.2) > 0
    @test first(compartments(K, rough, [1, 0, 0]))[1:2, 5:6] ≈ 0.4K
    moves = [-0.1 0; 0.1 0]
    F, V = compartments(K, delay, [0, 1, 1]; moves)
    @test F ≈ first(compartments(K, S, [1, 0, 0], [0, 1, 1]))
    @test V ≈ last(compartments(K, S, [1, 0, 0]; moves))
end

@testitem "compartments are type stable, with errors that say what is wrong" begin
    K, S = [1.0 0.2; 0.5 0.8], [-1.0 1.0; 0 -2]
    M = Matrix{Float64}
    @test (@inferred compartments(K, S, [1, 0])) isa Tuple{M, M}
    @test (@inferred compartments(K, S, [1, 0]; moves = zeros(2, 2))) isa
        Tuple{M, M}
    @test_throws "there are 2 stages" compartments(K, S, [1])
    @test_throws "there are 2 stages" compartments(K, S, [1, 0], [1])
    @test_throws "for 2 groups and `moves` for 3" begin
        compartments(K, S, [1, 0]; moves = zeros(3, 3))
    end
    @test_throws "have to be square" compartments(K, S[1:1, :], [1, 0])
    @test_throws "add up to more than 0" compartments(K, [-1.0 2; 0 -1], [1, 0])
    @test_throws "never leave" compartments(K, [-1.0 1; 1 -1], [1, 0], [1, 1])
    @test_throws "nobody is infectious" compartments(K, S, [0, 1], [1, 0])
    @test_throws DomainError compartments(K, S, [1, 0], [0, -1])
end

@testitem "a table by group and day" begin
    using Tables

    people = strata(:age => [:a, :b]) * strata(:zone => 1:2)
    y, z = reshape(1:12, 4, 3), rand(4, 3)
    table = by_day(people; infections = y, reports = z)
    @test table == [
        (; people[g]..., day = d, infections = y[g, d], reports = z[g, d])
            for d in 1:3 for g in 1:4
    ]
    @test Tables.istable(table)
    @test (@inferred by_day(people; infections = y)) isa Vector
    @test last(by_day(people, [2, 4, 9]; infections = y)).day == 9
    @test_throws "4 groups × 2 days" by_day(people, 1:2; infections = y)
    @test_throws "4 groups × 3 days" by_day(people; y, z = z[1:2, :])
    @test_throws "already has a column `age`" by_day(people; age = y)
    @test_throws "such as `infections = y`" by_day(people)
end

@testitem "a table of groups and days, with no contacts or values" begin
    people = filter(
        p -> !(p.age == 65 && p.zone == :s),
        strata(:age => [65, 0, 18]) * strata(:zone => [:n, :s])
    )
    table = @inferred by_day(people, 3:6)
    @test table == [(; people[g]..., day) for day in 3:6 for g in 1:5]
    # A number for each row goes back to a row for each group.
    number(r) = 100 * r.day + findfirst(==((; r.age, r.zone)), people)
    expected = [100 * day + g for g in 1:5, day in 3:6]
    @test reshape(number.(table), 5, :) == expected
    @test_throws "such as `by_day(people, 1:40)`" by_day(people)
    @test_throws "as a list, such as `1:40`" by_day(people, 40)
    @test_throws "a part called `day`" by_day(strata(:day => 1:3), 1:3)
end
