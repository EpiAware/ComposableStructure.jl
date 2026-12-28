@testitem "stratify says which package it needs" begin
    @test_throws "using AlgebraicPetri" stratify(1, 2, 3; rates = (; a = 1))
    people, rates = strata(:age => [:a, :b], [1 0; 0 1]), (; a = 1)
    K = mixing(people)
    @test_throws "write `stratify(net" stratify(:sir, people, K; rates)
    @test_throws "write `compartments(net" compartments(
        :sir, people, K, [:I]; rates
    )
end
