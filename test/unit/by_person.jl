@testitem "a table of everyone, infected or not" begin
    using Tables

    people = filter(
        p -> !(p.age == :old && p.zone == 2),
        strata(:age => [:young, :old]) * strata(:zone => 1:2)
    )
    cases = [
        (id = 1, parent = missing, time = 0.0, group = 3),
        (id = 2, parent = 1, time = 1.5, group = 1),
        (id = 3, parent = 1, time = 2.5, group = 3),
    ]
    sizes = [4, 2, 3]
    table = by_person(people, sizes, cases)
    @test length(table) == 9
    @test [r.group for r in table] == [3, 1, 3, 1, 1, 1, 2, 2, 3]
    for r in table
        @test (; r.age, r.zone) == people[r.group]
    end
    for (r, case) in zip(table, cases)
        @test isequal(NamedTuple{keys(case)}(r), case)
    end
    for r in table[4:end], name in (:id, :parent, :time)
        @test r[name] === missing
    end
    @test Tables.schema(table).types ==
        (
        Symbol, Int, Union{Int, Missing}, Union{Int, Missing},
        Union{Float64, Missing}, Int,
    )
    typed = @NamedTuple{time::Float64, group::Int}[(1.0, 2)]
    @test (@inferred by_person(people, sizes, typed)) isa Vector
    @test isconcretetype(eltype(table))

    # Whole groups infected, sizes that are not integers by type, and nobody.
    @test length(by_person(people, [1.0, 0.0, 2.0], cases)) == 3
    none = by_person(people, sizes, typeof(typed)())
    @test length(none) == 9
    @test all(r -> r.time === missing, none)
    @test length(by_person(people, sizes, NamedTuple[])) == 9
end

@testitem "a table of everyone needs sizes and groups that agree" begin
    people = strata(:age => [:a, :b])
    cases = [(; group = 1), (; group = 1)]
    @test_throws "has 2 cases and only 1 people" by_person(people, [1, 5], cases)
    @test_throws "3 numbers for 2 groups" by_person(people, [1, 2, 3], cases)
    @test_throws "whole number" by_person(people, [2.5, 1], cases)
    @test_throws "whole number" by_person(people, [2, -1], cases)
    @test_throws "case 2 is `missing`" by_person(
        people, [2, 2], [(; group = 1), (; group = missing)]
    )
    @test_throws "case 1 is `3`" by_person(people, [2, 2], [(; group = 3)])
    @test_throws "needs a `group`" by_person(people, [2, 2], [(; id = 3)])
    @test_throws "a column `age`" by_person(
        people, [2, 2], [(; group = 1, age = :b)]
    )
    @test_throws "the same columns" by_person(
        people, [2, 2], [(; group = 1), (; group = 1, id = 2)]
    )
    @test_throws "NamedTuple.(eachrow(cases))" by_person(people, [2, 2], 1:2)
end
