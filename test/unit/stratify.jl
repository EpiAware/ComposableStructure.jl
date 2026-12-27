@testitem "stratify says which package it needs" begin
    @test_throws "using AlgebraicPetri" stratify(1, 2, 3; rates = (; a = 1))
end
