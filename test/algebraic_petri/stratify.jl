@testmodule Models begin
    using AlgebraicPetri, ComposableStructure

    age = strata(:age => [:child, :adult], [8.0 1.6; 1.6 5.0])
    place = strata(
        :place => [:north, :south], [0.9 0.2; 0.1 0.8];
        moves = [(:north => :south) => 0.02, (:south => :north) => 0.01]
    )
    people = filter(
        p -> !(p.age == :adult && p.place == :south), age * place
    )
    K, Q = mixing(people, [2.0, 1.5, 0.8]), move_rates(people)
    groups = [:child_north, :adult_north, :child_south]
    seihr = LabelledPetriNet(
        [:S, :E, :I, :H, :R], :infect => ((:S, :I) => (:E, :I)),
        :progress => (:E => :I), :admit => (:I => :H),
        :recover => (:I => :R), :discharge => (:H => :R)
    )
    rates = (
        infect = 0.3, progress = 0.4, admit = 0.05, recover = 0.25,
        discharge = 0.1,
    )

    # The rates of change of a model for the states in a matrix of groups by
    # states, from AlgebraicPetri's own vector field.
    function change(model, U, states)
        names = [Symbol(s, "_", g) for g in groups, s in states]
        u = Dict(zip(names, U))
        du = Dict(name => 0.0 for name in names)
        vectorfield(model.petri_net)(du, u, model.rates, 0.0)
        return [du[name] for name in names]
    end
end

@testitem "a net with groups has the equations written by hand" setup = [Models] tags = [:algebraic_petri] begin
    using ComposableStructure, LinearAlgebra
    using .Models: K, Q, change, people, rates, seihr

    U = [0.3 0.1 0.2 0.4 0.5; 0.7 0.3 0.1 0.2 0.9; 0.2 0.6 0.4 0.8 0.1]
    states = [:S, :E, :I, :H, :R]
    function byhand(U, stays, sizes = ones(3))
        S, E, I, H, R = eachcol(U)
        new = S ./ sizes .* (K * (0.3 .* I))
        within = [-new (new - 0.4E) (0.4E - 0.3I) (0.05I - 0.1H) (0.25I + 0.1H)]
        moved = Q * U
        stays && (moved[:, 4] .= 0)
        return within + moved
    end
    model = stratify(seihr, people, K; rates, moves = Q)
    @test change(model, U, states) ≈ byhand(U, false)
    model = stratify(seihr, people, K; rates, moves = Q, stay = [:H])
    @test change(model, U, states) ≈ byhand(U, true)
    sizes = [100, 300, 50]
    model = stratify(seihr, people, K; rates, moves = Q, stay = [:H], sizes)
    @test change(model, U, states) ≈ byhand(U, true, sizes)
    # Rates can come in a dictionary, and people need not move.
    model = stratify(seihr, people, K; rates = Dict(pairs(rates)))
    @test change(model, U, states) ≈ byhand(U, false) - Q * U
end

@testitem "a net with groups is AlgebraicPetri's typed product" setup = [Models] tags = [:algebraic_petri] begin
    using AlgebraicPetri, AlgebraicPetri.TypedPetri, ComposableStructure
    using Catlab.CategoricalAlgebra, Catlab.Programs
    using .Models: K, Q, groups, people, rates, seihr

    types = LabelledPetriNet(
        [:Pop], :infect => ((:Pop, :Pop) => (:Pop, :Pop)),
        :disease => (:Pop => :Pop), :strata => (:Pop => :Pop)
    )
    wiring = @relation (S, E, I, H, R) where
    {(S::Pop, E::Pop, I::Pop, H::Pop, R::Pop)} begin
        infect(S, I, E, I)
        disease(E, I)
        disease(I, H)
        disease(I, R)
        disease(H, R)
    end
    # Nobody moves in hospital, so `H` has no loop.
    loop = [:strata]
    disease = add_reflexives(
        oapply_typed(types, wiring, collect(keys(rates))),
        [loop, loop, loop, Symbol[], loop], types
    )
    net = LabelledPetriNet()
    add_species!(net, 3; sname = groups)
    kinds, ins, outs = Int[], Int[], Int[]
    function add!(kind, name, from, to)
        t = add_transition!(net; tname = name)
        k = only(incident(types, kind, :tname))
        push!(kinds, k)
        append!(ins, incident(types, k, :it))
        append!(outs, incident(types, k, :ot))
        foreach(s -> add_input!(net, t, s), from)
        return foreach(s -> add_output!(net, t, s), to)
    end
    for h in 1:3, g in 1:3
        name = Symbol(groups[h], "_", groups[g])
        K[g, h] > 0 && add!(:infect, name, (g, h), (g, h))
        g != h && Q[g, h] > 0 && add!(:strata, name, (h,), (g,))
    end
    foreach(g -> add!(:disease, groups[g], (g,), (g,)), 1:3)
    population = ACSetTransformation(
        (S = ones(Int, 3), T = kinds, I = ins, O = outs, Name = x -> nothing),
        net, codom(disease)
    )
    product = dom(typed_product(disease, population))

    # Each transition as the states it takes from and gives to.
    label(name) = name isa Tuple ? Symbol(join(name, "_")) : name
    function changes(net)
        names = label.(net[:sname])
        return sort(
            [
                (sort(names[inputs(net, t)]), sort(names[outputs(net, t)]))
                    for t in 1:nt(net)
            ]
        )
    end
    model = stratify(seihr, people, K; rates, moves = Q, stay = [:H])
    @test sort(label.(product[:sname])) == sort(model.petri_net[:sname])
    @test changes(product) == changes(model.petri_net)
end

@testitem "matrices for R from a net" setup = [Models] tags = [:algebraic_petri] begin
    using AlgebraicPetri, ComposableStructure, LinearAlgebra
    using .Models: K, Q, change, people, rates, seihr

    options = (; rates, moves = Q, stay = [:H])
    F, V = compartments(seihr, people, K, [:E, :I, :H]; options...)
    # They are the model's own equations when nearly nobody is infected.
    small = 1.0e-6 .* [1.0 2 3; 4 5 6; 7 8 9]
    U = [ones(3) small zeros(3)]
    model = stratify(seihr, people, K; options...)
    states = [:S, :E, :I, :H, :R]
    @test vec(change(model, U, states)[:, 2:4]) ≈ (F - V) * vec(small)
    # Without movement everyone causes R infections.
    F, V = compartments(seihr, people, K, [:E, :I]; rates)
    @test maximum(abs, eigvals(F / V)) ≈ maximum(abs, eigvals(K))
    # The same model as the package's own compartments.
    sir = LabelledPetriNet(
        [:S, :I, :R], :infect => ((:S, :I) => (:I, :I)), :recover => (:I => :R)
    )
    F, V = compartments(
        sir, people, K, [:I]; rates = (infect = 0.2, recover = 0.2), moves = Q
    )
    F2, V2 = compartments(K, [-0.2;;], [1], [1]; moves = Q)
    @test F ≈ F2 && V ≈ V2
end

@testitem "infections are read from less usual nets" setup = [Models] tags = [:algebraic_petri] begin
    using AlgebraicPetri, ComposableStructure, LinearAlgebra
    using .Models: K, Q, change, people

    # Vaccinated people `V` are infected at another rate, asymptomatic people
    # `A` infect too, immunity wanes and some people die, with no state for
    # them.
    disease = LabelledPetriNet(
        [:S, :V, :A, :I, :R], :infect_A => ((:S, :A) => (:A, :A)),
        :infect_I => ((:I, :S) => (:I, :A)),
        :breakthrough => ((:V, :I) => (:A, :I)), :worsen => (:A => :I),
        :recover => (:I => :R), :die => (:I => ()), :wane => (:R => :S)
    )
    rates = (
        infect_A = 0.1, infect_I = 0.4, breakthrough = 0.05, worsen = 0.2,
        recover = 0.3, die = 0.01, wane = 0.02,
    )
    function byhand(U)
        S, V, A, I, R = eachcol(U)
        new = S .* (K * (0.1A + 0.4I))
        broke = V .* (K * (0.05I))
        return [
        (-new + 0.02R) -broke (new + broke - 0.2A) (0.2A - 0.31I) #=
            =# (0.3I - 0.02R)
        ] + Q * U
    end
    U = [0.3 0.1 0.2 0.4 0.5; 0.7 0.3 0.1 0.2 0.9; 0.2 0.6 0.4 0.8 0.1]
    model = stratify(disease, people, K; rates, moves = Q)
    @test change(model, U, [:S, :V, :A, :I, :R]) ≈ byhand(U)

    # Everyone is susceptible or vaccinated when nobody is infected, here all
    # susceptible and as many again vaccinated.
    F, V = compartments(disease, people, K, [:A, :I]; rates, moves = Q)
    small = 1.0e-6 .* [1.0 2; 3 4; 5 6]
    U = [ones(3, 2) small zeros(3)]
    @test vec(byhand(U)[:, 3:4]) ≈ (F - V) * vec(small)
end

@testitem "errors for a net say what to write" setup = [Models] tags = [:algebraic_petri] begin
    using AlgebraicPetri, ComposableStructure
    using .Models: K, people, rates, seihr

    @test_throws "has no rate for `infect`" stratify(
        seihr, people, K; rates = (; progress = 1)
    )
    @test_throws "no transition `infcet`" stratify(
        seihr, people, K; rates = (; rates..., infcet = 1)
    )
    @test_throws "`stay` has `Hosp`" stratify(
        seihr, people, K; rates, stay = [:Hosp]
    )
    @test_throws "`K` is 2 × 2 for 3 groups" stratify(
        seihr, people, K[1:2, 1:2]; rates
    )
    @test_throws "`moves` is 2 × 2" stratify(
        seihr, people, K; rates, moves = K[1:2, 1:2]
    )
    @test_throws "`sizes` has 2 numbers" stratify(
        seihr, people, K; rates, sizes = [1, 2]
    )
    @test_throws "`infected` has `X`" compartments(
        seihr, people, K, [:X]; rates
    )
    @test_throws "`I` infect others" compartments(seihr, people, K, [:E]; rates)
    odd = LabelledPetriNet([:A, :B, :C], :meet => ((:A, :B) => :C))
    @test_throws "who infects whom in `meet`" stratify(
        odd, people, K; rates = (; meet = 1.0)
    )
    @test_throws "using AlgebraicPetri" stratify(1)
end
