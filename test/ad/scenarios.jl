# PACKAGE-OWNED — scaffold writes this once and never overwrites it.
#
# Per-backend AD gradient test items. Each backend is its own `@testitem`,
# tagged so the per-backend CI can select it with a tag filter (e.g. `julia
# test/ad/runtests.jl enzyme_reverse`). Harness wiring lives in the managed
# `setup.jl`; the SCENARIOS come from the package's own `ADFixtures`
# registry. This starter seed covers every backend the kit knows about; add
# or trim backends and categories to match the package afterwards.

@testitem "ForwardDiff gradients (marginal)" tags = [:ad, :forwarddiff] setup = [ADHelpers, FreshProcess] begin
    test_working_backend("ForwardDiff")
    @test FreshProcess.gradient_is_right("AutoForwardDiff()")
end

@testitem "ReverseDiff (tape) gradients (marginal)" tags = [:ad, :reversediff] setup = [ADHelpers, FreshProcess] begin
    test_working_backend("ReverseDiff (tape)")
    @test FreshProcess.gradient_is_right("AutoReverseDiff()")
end

@testitem "ReverseDiff (compiled) gradients (marginal)" tags = [:ad, :reversediff_compiled] setup = [ADHelpers, FreshProcess] begin
    test_working_backend("ReverseDiff (compiled)")
    @test FreshProcess.gradient_is_right("AutoReverseDiff(; compile = true)")
end

@testitem "Enzyme forward gradients (marginal)" tags = [:ad, :enzyme, :enzyme_forward] setup = [ADHelpers, FreshProcess] begin
    test_working_backend("Enzyme forward")
    @test FreshProcess.gradient_is_right("AutoEnzyme(; mode = Enzyme.Forward)")
end

@testitem "Enzyme reverse gradients (marginal)" tags = [:ad, :enzyme, :enzyme_reverse] setup = [ADHelpers, FreshProcess] begin
    test_working_backend("Enzyme reverse")
    @test FreshProcess.gradient_is_right("AutoEnzyme(; mode = Enzyme.Reverse)")
end

@testitem "Mooncake reverse gradients (marginal)" tags = [:ad, :mooncake, :mooncake_reverse] setup = [ADHelpers, FreshProcess] begin
    test_working_backend("Mooncake reverse")
    @test FreshProcess.gradient_is_right("AutoMooncake()")
end

@testitem "Mooncake forward gradients (marginal)" tags = [:ad, :mooncake, :mooncake_forward] setup = [ADHelpers, FreshProcess] begin
    test_working_backend("Mooncake forward")
    @test FreshProcess.gradient_is_right("AutoMooncakeForward()")
end

# A sampler records one tape and replays it at new values, which the scenarios
# above do not, as they record a tape for each set of values.
@testitem "A compiled ReverseDiff tape replays at other values" tags =
    [:ad, :reversediff_compiled] begin
    using ADFixtures: problems
    using ForwardDiff, ReverseDiff

    for (; f, x) in problems()
        tape = ReverseDiff.compile(ReverseDiff.GradientTape(f, x))
        for values in (-x, 2 .* x .+ 0.1)
            replayed = ReverseDiff.gradient!(similar(values), tape, values)
            @test replayed ≈ ForwardDiff.gradient(f, values)
        end
    end
end

# A Wren model copies its arguments when it is built, and the groups have to
# come through with their matrices. It uses `copy` for groups that are all
# numbers and `deepcopy` for the others. Each gradient is checked against
# ForwardDiff's.
@testitem "Groups are an argument of a Wren model" tags =
    [:ad, :enzyme, :enzyme_forward, :enzyme_reverse] begin
    using ComposableRecurrences: Recurrence
    using ComposableStructure
    using Enzyme: Enzyme
    using ForwardDiff: ForwardDiff
    using LinearAlgebra: I
    using Wren, Wren.Dists

    @wren function outbreak(cases, people)
        logR ~ MvNormalScale(zeros(length(people)), 0.3I)
        school ~ LogNormal(0.0, 0.5)
        rate ~ LogNormal(-2.0, 0.5)
        K = mixing(people, exp.(logR); school)
        P = movement(people; zone = rate)
        history = ones(length(people), 3)
        infections = Recurrence([0.2, 0.5, 0.3]; coupling = K * P)(
            1.0; history, stop = size(cases, 2)
        )
        for i in eachindex(cases)
            @observe cases[i] ~ Poisson(infections[i])
        end
        return infections
    end
    function groups(ages, zones)
        school, moves = [6 1; 1 2], [(zones[1] => zones[2]) => 1]
        age = strata(:age => ages; home = [2 1; 1 2], school)
        zone = strata(:zone => zones; home = I, school = [9 2; 1 8], moves)
        return age * zone
    end
    cases = [mod(3i, 5) for i in 1:4, _ in 1:6]

    for people in (groups(1:2, 1:2), groups([:child, :adult], ["n", "s"])),
            mode in (Enzyme.Forward, Enzyme.Reverse)

        model = outbreak(cases, people)
        checked = Wren.test_ad(model, AutoEnzyme(; mode); verbose = false)
        @test checked.grad_actual ≈ checked.grad_expected rtol = 1.0e-6
        @test all(!iszero, checked.grad_actual)
    end
end

# Everything in the script is an untyped global of a fresh process, as when a
# user runs a file.
@testmodule FreshProcess begin
    function gradient_is_right(backend)
        script = """
        using ComposableRecurrences, ComposableStructure, ADTypes
        using ComposableRecurrences: Moving
        using ForwardDiff, Mooncake, ReverseDiff
        using DifferentiationInterface: gradient
        using Enzyme: Enzyme

        age = strata(:age => [:a, :b]; home = [2 1; 1 2], work = [0 1; 1 5])
        moves = [(:n => :s) => 1, (:s => :n) => p -> p.age == :a ? 0.5 : 1]
        place = strata(:place => [:n, :s], [0.9 0.2; 0.1 0.8]; moves)
        people = age * place
        function loss(x)
            K = mixing(people, x[1:4]; home = exp(x[5]), work = x[6])
            P = movement(people; place = x[7:8])
            model = Recurrence(Moving([0.4, 0.6], P); coupling = K)
            return sum(abs2, model(1.0; history = ones(4, 2), stop = 3))
        end
        x = [1.2, 0.7, 1.5, 0.9, 0.2, 0.7, 0.1, 0.3]
        h = 1.0e-6
        step(i) = [j == i ? h : 0.0 for j in 1:8]
        slope = [(loss(x + step(i)) - loss(x - step(i))) / 2h for i in 1:8]
        isapprox(gradient(loss, $backend, x), slope; rtol = 1.0e-4) || exit(1)
        """
        flags = `--startup-file=no --project=$(Base.active_project())`
        command = `$(Base.julia_cmd()) $flags -e $script`
        return success(pipeline(command; stderr))
    end
end
