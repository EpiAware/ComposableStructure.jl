# Compile the README's first calls when the package is precompiled, so they
# run quickly the first time.
@setup_workload begin
    home, work = [2.0 1.0; 1.0 2.0], [0.0 0.0; 0.0 5.0]
    stages = [-1.0 1.0; 0.0 -1.0]
    @compile_workload begin
        age = strata(
            :age => [:child, :adult]; home, work,
            neighbours = [:child => :adult]
        )
        place = strata(
            :place => [:north, :south]; home = I, work = home,
            moves = [(:north => :south) => 0.1]
        )
        people = filter(p -> p.age == :adult || p.place == :north, age * place)
        contacts(people)
        contacts(people; work = 0.5)
        K = mixing(people, ones(length(people)))
        movement(people)
        compartments(K, stages, [1, 0]; moves = move_rates(people))
        by_day(people; infections = K)
        by_day(people, 1:2)
        by_person(people, [1, 1, 1], [(group = 1, day = 0.5)])
        people.age
        adjacency(people)
        sprint(show, people)
    end
end
