@testitem "a product has every pair of levels, the first part fastest" begin
    age = strata(:age => [:child, :adult, :old])
    place = strata(:place => ("north", "south"))
    people = age * place
    byhand = [
        (; age, place) for place in ("north", "south")
            for age in (:child, :adult, :old)
    ]
    @test people == byhand
    @test people.age == [p.age for p in byhand]
    @test people.place == [p.place for p in byhand]
    @test propertynames(people) == (:age, :place)

    vaccine = strata(:vaccine => [false, true])
    @test (people * vaccine) == (age * (place * vaccine))
    @test eltype(people * vaccine) ==
        @NamedTuple{age::Symbol, place::String, vaccine::Bool}
end

@testitem "a filter keeps the order and can come before a product" begin
    age = strata(:age => [:child, :old])
    place = strata(:place => [:north, :south])
    keep(p) = !(p.age == :old && p.place == :south)
    people = filter(keep, age * place)
    @test people == filter(keep, collect(age * place))
    vaccine = strata(:vaccine => [:no, :yes])
    @test people * vaccine == filter(keep, age * place * vaccine)
    @test vaccine * people == filter(keep, collect(vaccine * age * place))
end

@testitem "a copy of the groups keeps their matrices and moves" begin
    using LinearAlgebra

    for (ages, zones) in ((1:2, 1:3), ([:child, :old], ["n", "s", "w"]))
        moves = [
            (zones[1] => zones[2]) => 0.1, (zones[2] => zones[3]) => p -> 0.2,
        ]
        age = strata(:age => ages; home = [2 1; 1 2], work = I)
        zone = strata(:zone => zones, ones(3, 3); moves)
        people = filter(p -> p.zone != zones[3], age * zone)
        for same in (copy(people), deepcopy(people), people[:])
            @test typeof(same) == typeof(people)
            @test same == people
            @test contacts(same; work = 0.5) == contacts(people; work = 0.5)
            @test movement(same) == movement(people)
            @test sprint(show, same) == sprint(show, people)
        end
        # The rows alone.
        rows = [(; age = p.age, zone = p.zone) for p in people]
        for plain in (collect(people), people[1:end], people[trues(4)])
            @test plain isa Vector
            @test plain == rows
        end
    end
    age = strata(:age => 1:2; home = [2.0 1; 1 2], work = I)
    same = @inferred copy(age)
    # Nothing is shared.
    home(people) = only(getfield(people, :settings).home)
    @test home(same) !== home(age)
end

@testitem "groups are a table" begin
    using Tables

    people = strata(:age => [:child, :old]) * strata(:zone => 1:3)
    @test Tables.istable(people)
    columns = Tables.columntable(people)
    @test columns == (age = people.age, zone = people.zone)
    @test Tables.schema(people).names == (:age, :zone)
    @test Tables.rowtable(people) == people
end

@testitem "products, rows and columns are type stable" begin
    age = strata(:age => [:child, :old])
    place = strata(:place => ["n", "s"])
    people = @inferred age * place
    @test (@inferred people[1]) == (age = :child, place = "n")
    column(p) = p.place
    @test (@inferred column(people)) isa Vector{String}
end

@testitem "errors in the groups say what to write" begin
    using LinearAlgebra

    levels = :age => [:child, :old]
    age = strata(levels; home = ones(2, 2), work = I)
    @test_throws "such as `:age => [:a, :b]`" strata(:age => "child")
    @test_throws "`age` has no levels" strata(:age => Symbol[])
    for wrong in (
            () -> strata("age" => [:a]), () -> strata(:age, [:a]),
            () -> strata(; age = [:a]), () -> strata(levels, :place => [:n]),
        )
        @test_throws "one part at a time" wrong()
    end
    @test_throws "entries that are not numbers" begin
        strata(levels; home = [1 missing; 1 2])
    end
    @test_throws "same level more than once" strata(:age => [:a, :a])
    @test_throws "2 levels, so its matrix for `home` is 2 × 2, got 3 × 3" begin
        strata(levels; home = ones(3, 3))
    end
    @test_throws "1 level, so its matrix for every setting is 1 × 1" begin
        strata(:age => [:child], ones(1, 2))
    end
    @test_throws "or `I` if people only meet within the same `age`" begin
        strata(levels; home = [1, 2])
    end
    @test_throws "got nothing" strata(:age => [:a]; home = nothing)
    for wrong in (-1.0, NaN, Inf)
        @test_throws DomainError strata(:age => [:a]; home = fill(wrong, 1, 1))
        @test_throws DomainError strata(:age => [:a]; home = wrong * I)
    end
    place = strata(:place => [:n, :s]; home = I)
    @test_throws "`place` says nothing about `work`" age * place
    bare = strata(:place => [:n, :s])
    @test_throws "`place` says nothing about `home`" bare * age
    @test_throws "both sides of `*` have `age`" age * age
    @test_throws "no `aeg` in these groups, which have `age`" age.aeg
    @test_throws "leaves no groups" filter(p -> false, age)
end

@testitem "groups print as the call that builds them" begin
    using LinearAlgebra

    age = strata(:age => [:child, :old]; home = ones(2, 2), work = 0.5I)
    place = strata(:place => 1:10, I)
    @test sprint(show, age) ==
        "strata(:age => [:child, :old]; home = 2×2 matrix, work = 0.5I)"
    @test sprint(show, MIME("text/plain"), age * place) ==
        sprint(show, age) * " * strata(:place => 10 levels, I)"
    @test sprint(show, filter(p -> p.place < 4, age * place)) ==
        "filter(..., $(age * place)) with 6 of 20 groups"
end
