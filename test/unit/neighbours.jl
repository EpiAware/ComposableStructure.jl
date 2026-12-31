@testitem "neighbours are the same from pairs, lists and a matrix" begin
    using ComposableStructure: adjacency, neighbours

    ages = [0:4, 5:14, 15:64, 65:99]
    weighted = [0 1 0 0; 1 0 2.5 0; 0 2.5 0 1; 0 0 1 0]
    for given in (
            [0:4 => 5:14, (5:14 => 15:64) => 2.5, 65:99 => 15:64],
            ((5:14 => [0:4]), (15:64 => 5:14) => 2.5, 15:64 => (65:99,)),
            # A list for each level, which names each pair from both sides.
            [
                0:4 => [5:14], (15:64 => [5:14]) => 2.5, 15:64 => [65:99],
                65:99 => [15:64], (5:14 => [15:64]) => 2.5, 5:14 => [0:4],
            ],
            weighted,
        )
        age = strata(:age => ages; neighbours = given)
        @test adjacency(age; form = :weighted) == weighted
        @test adjacency(age) == (weighted .> 0)
        @test adjacency(age; form = :average) ≈
            weighted ./ sum(weighted; dims = 2)
        graph = neighbours(age)
        @test issetequal(
            zip(graph.from, graph.to, graph.weights),
            [(1, 2, 1.0), (2, 3, 2.5), (3, 4, 1.0)]
        )
        @test graph.totals == vec(sum(weighted; dims = 2))
        @test graph.connected == [1, 1, 1, 1]
    end
end

@testitem "neighbours in a product and after a filter" begin
    using ComposableStructure: adjacency, neighbours
    using LinearAlgebra

    age = strata(:age => 1:3; neighbours = [1 => 2, (2 => 3) => 4])
    place = strata(
        :place => [:n, :m, :s, :island]; neighbours = [:n => :m, :m => :s]
    )
    vaccine = strata(:vaccine => [:no, :yes])
    people = filter(
        p -> p.place != :m || (p.age == 2 && p.vaccine == :no),
        age * vaccine * place
    )
    rows = collect(people)
    # From the names of two groups: next to in one part, the same in the others.
    by_age = Dict((1, 2) => 1.0, (2, 3) => 4.0)
    by_place = Dict((:m, :n) => 1.0, (:m, :s) => 1.0)
    function weight(p, q)
        same = (p.age == q.age, p.vaccine == q.vaccine, p.place == q.place)
        same == (false, true, true) &&
            return get(by_age, minmax(p.age, q.age), 0.0)
        same == (true, true, false) &&
            return get(by_place, minmax(p.place, q.place), 0.0)
        return 0.0
    end
    W = [weight(p, q) for p in rows, q in rows]
    @test adjacency(people; form = :weighted) == W
    @test adjacency(people) == (W .> 0)
    graph = neighbours(people)
    @test all(graph.from .< graph.to)
    @test allunique(zip(graph.from, graph.to))
    @test sum(graph.weights) == sum(W) / 2
    @test graph.totals == vec(sum(W; dims = 2))
    # Two groups are in one set if some number of steps joins them.
    reached = (I + W)^length(rows) .> 0
    @test [a == b for a in graph.connected, b in graph.connected] == reached
    # Other packages use these numbers as an index, so there can be no gaps.
    @test unique(graph.connected) == 1:maximum(graph.connected)
    # Each set can move up or down on its own.
    precision = Diagonal(graph.totals) - W
    @test length(rows) - rank(precision) == maximum(graph.connected)
    x = [sin(3g) for g in eachindex(rows)]
    @test sum(@. graph.weights * (x[graph.from] - x[graph.to])^2) ≈
        x' * precision * x
    @test copy(people) == people
    @test adjacency(copy(people); form = :weighted) == W
end

@testitem "groups with no neighbours" begin
    using ComposableStructure: adjacency, neighbours

    place = strata(:place => [:n, :s, :island]; neighbours = [:n => :s])
    average = adjacency(place; form = :average)
    @test average == [0 1 0; 1 0 0; 0 0 0]
    @test neighbours(place).connected == [1, 1, 2]
    alone = neighbours(strata(:place => [:n, :s]; neighbours = []))
    @test isempty(alone.weights)
    @test alone.totals == [0, 0]
    @test alone.connected == [1, 2]
    @test sprint(show, neighbours(place)) ==
        "Neighbours: 1 pair among 3 groups, in 2 connected sets"
end

@testitem "neighbours are type stable" begin
    using ComposableStructure: adjacency, neighbours

    age = strata(:age => 1:3; neighbours = [1 => 2])
    people = age * strata(:place => [:n, :s])
    @test (@inferred neighbours(people)) isa ComposableStructure.Neighbours
    @test (@inferred adjacency(people; form = :average)) isa Matrix{Float64}
    # They leave contacts and moves alone.
    @test move_rates(people) == zeros(6, 6)
end

@testitem "errors in the neighbours say what to write" begin
    using ComposableStructure: adjacency, neighbours

    place(neighbours) = strata(:place => [:n, :s]; neighbours)
    @test_throws "write the neighbours of `place` as a list" place(:n => :s)
    @test_throws "write the neighbours of `place` as a list" place(true)
    @test_throws "`(:n => :s) => 2`" place([:n => :s => 2])
    @test_throws "has no :w; it has :n, :s" place([:n => :w])
    @test_throws "can't be its own neighbour" place([:n => :n])
    @test_throws "has two weights, 1 and 2" place([:n => :s, (:s => :n) => 2])
    for weight in (0, -1, Inf, NaN, "1")
        @test_throws "has to be a number above 0" place([(:n => :s) => weight])
    end
    @test_throws "use `moves` for what goes one way" place([0 1; 0 0])
    @test_throws "the diagonal of the matrix has to be 0" place([1 1; 1 0])
    @test_throws "2 × 2, got 3 × 3" place(ones(3, 3))
    for M in ([0 -1; -1 0], [0 NaN; NaN 0], [0 missing; missing 0])
        @test_throws "have to be numbers" place(M)
    end
    @test_throws "say which levels are next to each other" neighbours(
        strata(:place => [:n, :s])
    )
    @test_throws "`:binary`, `:weighted` or `:average`" adjacency(
        place([:n => :s]); form = :row
    )
end
