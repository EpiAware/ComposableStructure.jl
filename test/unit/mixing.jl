@testitem "R is the number infected by one person in a group" begin
    using LinearAlgebra

    age = strata(:age => [:child, :adult]; home = [2 1; 1 2], work = [0 0; 0 5])
    place = strata(:place => [:n, :s]; home = I, work = [0.9 0.2; 0.1 0.8])
    people = age * place
    R = [1.2, 0.8, 0.0, 3.0]
    K = mixing(people, R; work = 0.5)
    C = contacts(people; work = 0.5)
    @test vec(sum(K; dims = 1)) ≈ R
    @test K ≈ [R[h] * C[g, h] / sum(C[:, h]) for g in 1:4, h in 1:4]
    @test mixing(people, 2) ≈ 2 .* mixing(people)
    # The contacts of a group set who it infects, not how many.
    @test mixing(age; home = 3, work = 3) ≈ mixing(age)
end

@testitem "values by day give a matrix for each day" begin
    age = strata(:age => [:a, :b]; home = [2 1; 1 2], school = [6 0; 0 0])
    R = [1.5 1.2 0.8; 1.0 1.1 1.2]
    school = [1, 0.5, 0]
    on(day) = contacts(age; school = school[day])
    @test contacts(age; school) ≈ stack(on, 1:3)
    @test contacts(age; school, home = 1:3) ≈
        stack(day -> contacts(age; school = school[day], home = day), 1:3)
    @test mixing(age, R) ≈ stack(day -> mixing(age, R[:, day]), 1:3)
    @test mixing(age, R; school) ≈
        stack(day -> mixing(age, R[:, day]; school = school[day]), 1:3)
    for R in (2, [1.0, 2.0])
        @test mixing(age, R; school) ≈
            stack(day -> mixing(age, R; school = school[day]), 1:3)
    end
end

@testitem "mixing is type stable" begin
    age = strata(:age => [:a, :b]; home = [2 1; 1 2], school = [6 0; 0 0])
    @test (@inferred mixing(age)) isa Matrix{Float64}
    @test (@inferred mixing(age, [1, 2]; school = 0.5)) isa Matrix{Float64}
    @test (@inferred mixing(age, ones(2, 3))) isa Array{Float64, 3}
    @test (@inferred mixing(age, big"1.0"; school = ones(3))) isa
        Array{BigFloat, 3}
end

@testitem "errors in the mixing say what to write" begin
    age = strata(:age => [:a, :b]; home = [2 0; 1 0], school = [6 0; 0 1])
    @test_throws "`R` has 3 numbers for 2 groups" mixing(age, ones(3))
    @test_throws "`R` is 5 × 2 and needs a row for each of the 2" begin
        mixing(age, ones(5, 2))
    end
    @test_throws "as in `mixing(people, R)`" mixing(age; R = 2)
    @test_throws "`R` has to be a number" mixing(age, "2")
    @test_throws DomainError mixing(age, -1)
    @test_throws DomainError mixing(age, [1.0, NaN])
    @test_throws "(age = :b,) meets nobody" mixing(age; school = 0)
    @test_throws "meets nobody" mixing(age; school = [1, 0])
    @test_throws "covers 2 days and the scales 3" begin
        mixing(age, ones(2, 2); school = ones(3))
    end
    @test_throws "don't cover the same days" begin
        contacts(age; school = ones(3), home = ones(2))
    end
end
