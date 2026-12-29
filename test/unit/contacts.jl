@testitem "contacts match a loop written by hand" begin
    using LinearAlgebra

    home = [2.0 1.0 0.5; 1.0 3.0 0.4; 0.2 0.1 1.0]
    work = [0 0 0; 0 5 1; 0 2 0]
    travel, shares = [0.9 0.2; 0.1 0.8], [0.3 0.3; 0.7 0.7]
    age = strata(:age => [:child, :adult, :old]; home, work)
    place = strata(:place => [:north, :south]; home = 0.5I, work = travel)
    vaccine = strata(:vaccine => [:no, :yes], shares)
    people = filter(
        p -> p.age != :old || p.place == :north, age * place * vaccine
    )

    a = Dict(:child => 1, :adult => 2, :old => 3)
    l = Dict(:north => 1, :south => 2)
    v = Dict(:no => 1, :yes => 2)
    function byhand(home_scale, work_scale)
        return map(Iterators.product(people, people)) do (g, h)
            ages, places = (a[g.age], a[h.age]), (l[g.place], l[h.place])
            at_home = home[ages...] * (g.place == h.place ? 0.5 : 0.0)
            at_work = work[ages...] * travel[places...]
            (home_scale * at_home + work_scale * at_work) *
                shares[v[g.vaccine], v[h.vaccine]]
        end
    end
    @test contacts(people) ≈ byhand(1, 1) rtol = 1.0e-12
    @test contacts(people; work = 0.25) ≈ byhand(1, 0.25) rtol = 1.0e-12
    @test contacts(people; work = 2, home = 0) ≈ byhand(0, 2) rtol = 1.0e-12
end

@testitem "one matrix can be for every setting" begin
    using LinearAlgebra

    shares = [0.3 0.3; 0.7 0.7]
    vaccine = strata(:vaccine => [:no, :yes], shares)
    @test contacts(vaccine) == shares
    place = strata(:place => [:n, :s], 2I)
    @test contacts(vaccine * place) ≈ kron(2I(2), shares)
    # A named setting takes the place of the one for every setting.
    age = strata(:age => [:child, :old]; home = ones(2, 2), school = ones(2, 2))
    mixed = strata(:vaccine => [:no, :yes], shares; school = I)
    @test contacts(age * mixed) ≈ kron(shares + I(2), ones(2, 2))
end

@testitem "changing a matrix afterwards leaves the groups alone" begin
    M = [1.0 2.0; 3.0 4.0]
    age = strata(:age => [:child, :old]; home = M)
    M[1, 1] = 100
    @test contacts(age) == [1.0 2.0; 3.0 4.0]
end

@testitem "contacts are type stable and keep the scales' type" begin
    using LinearAlgebra

    age = strata(:age => [:a, :b]; home = [1 0; 0 1], work = ones(2, 2))
    place = strata(:place => [:n, :s], I)
    people = age * place
    @test (@inferred contacts(people)) isa Matrix{Float64}
    @test (@inferred contacts(people; work = big"0.5")) isa Matrix{BigFloat}
    @test (@inferred contacts(place)) isa Matrix{Float64}
end

@testitem "errors in the contacts say what to write" begin
    age = strata(:age => [:child, :old]; home = ones(2, 2))
    @test_throws "`hoem` is not a setting of these groups, which have" begin
        contacts(age; hoem = 1)
    end
    @test_throws DomainError contacts(age; home = -1)
    @test_throws DomainError contacts(age; home = NaN)
    @test_throws "has to be a number" contacts(age; home = "1")
    bare = strata(:place => [:n, :s])
    @test_throws "say how people meet by `place`" contacts(bare)
end

@testitem "matrices that mix types of number" begin
    plain = [2.0 0.5; 0.5 1.0]
    for T in (Real, Union{Int, Float64})
        M = T[2 0.5; 0.5 1]
        people = strata(:age => [:a, :b]; home = M)
        @test contacts(people) == plain
        @test (@inferred contacts(copy(people); home = 2)) == 2 * plain
    end
    @test contacts(strata(:age => 1:2; home = Real[1 2; 3 big"4"])) isa
        Matrix{BigFloat}
    # Whole numbers stay as they were given.
    @test contacts(strata(:age => 1:2; home = [1 2; 3 4])) == [1 2; 3 4]
end
