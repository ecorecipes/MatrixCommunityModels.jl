# Resilience metrics through ResilienceCore.jl: linearise, periodic_operator and the community interface (MCMState)
using LinearAlgebra
import ResilienceCore

@testset "ResilienceCore interface" begin
    RC = ResilienceCore
    bykey(z) = (real(z), imag(z))

    @testset "one namespace with ResilienceCore" begin
        # names the two packages share are the same functions, so loading both is unambiguous
        common = intersect(names(MatrixCommunityModels), names(RC))
        @test :jacobian in common && :linearise in common
        @test all(name -> getfield(MatrixCommunityModels, name) === getfield(RC, name), common)
        together = Module()
        Core.eval(together, :(using MatrixCommunityModels, ResilienceCore))
        @test Core.eval(together, :jacobian) === RC.jacobian
        @test Core.eval(together, :linearise) === RC.linearise
    end

    @testset "linearise at fixed points and cycles" begin
        com = flour_beetle_competition(TRIBOLIUM_DESHARNAIS_2005)
        # the unstable horizontal-axis equilibrium: the eigenvalues are periodic_point's multipliers
        h = periodic_point(com, [98.0, 78, 40, 0, 0, 0], nothing)
        J = linearise(com, h.n, nothing)
        @test J isa RC.DiscreteJacobian
        @test RC.operator(J) == jacobian(com, h.n, nothing)
        @test sort(eigvals(RC.operator(J)); by = bykey) ≈ sort(h.multipliers; by = bykey)
        @test !RC.isstable(J)
        # the two-cycle on the same axis: the Jacobian of the two-step map
        c = periodic_point(com, [9.0, 247, 45, 0, 0, 0], nothing; period = 2)
        J2 = linearise(com, c.n, nothing; period = 2)
        @test sort(eigvals(RC.operator(J2)); by = bykey) ≈ sort(c.multipliers; by = bykey)
        @test_throws ArgumentError linearise(com, c.n, nothing)                 # not a fixed point of one step
        @test_throws ArgumentError linearise(com, c.n, nothing; period = 0)
        @test linearise(com, c.n, nothing; check = false) isa RC.DiscreteJacobian
        # a stable coexistence equilibrium (Edmunds et al. 2003, region A)
        beetles = flour_beetle_competition(merge(TRIBOLIUM_EDMUNDS_2003, (c_el = [0.01 0.018; 0.018 0.01],)))
        e = periodic_point(beetles, [8.0, 6, 34, 21, 17, 69], nothing)
        Je = linearise(beetles, e.n, nothing)
        @test RC.isstable(Je) && RC.resilience(Je) > 0
        @test Je.equilibrium == e.n
    end

    @testset "periodic_operator" begin
        # an annual plant that germinates in season 1 and sets seed in season 2 (as in test_analysis.jl)
        life = ValuedProjectionNet(
            [:seed, :plant],
            :dormancy => [(:seed => :seed) => 0.9], :germination => [(:seed => :plant) => 0.5],
            :growth => [(:plant => :plant) => 0.9], :seed_set => [(:plant => :seed) => 10.0]
        )
        on(season) = ctx -> ctx.env == season ? 1.0 : 0.0
        sp = species(
            :x, respond(
                life, :germination => on(1), :seed_set => on(2),
                :germination => ctx -> exp(-ctx.pool.space), :growth => ctx -> ctx.env == 2 ? 0.0 : 1.0
            );
            occupies = [:space => [:plant => 1.0]]
        )
        empty = (space = 0.0,)
        P = periodic_operator(sp, empty, [1, 2])
        @test P isa RC.PeriodicOperator && RC.period(P) == 2
        @test RC.operator(RC.monodromy(P)) ≈ periodic_matrix(sp, empty, [1, 2])
        @test RC.growth_rate(P) ≈ sqrt(maximum(abs, eigvals(periodic_matrix(sp, empty, [1, 2]))))
        @test_throws ArgumentError periodic_operator(sp, empty, Int[])
        # a continuous stage carries its mesh weights
        plant = ContinuousStage(:plant, 0.0, 10.0, 50)
        normpdf(x, m, s) = exp(-0.5 * ((x - m) / s)^2) / (s * sqrt(2pi))
        ipm = species(
            :plant, kernel_net(
                plant, :growing => (y, x) -> 0.8 * normpdf(y, 1.2 + 0.85x, 0.7),
                :seeding => (y, x) -> 0.2 * normpdf(y, 1.0, 0.5)
            )
        )
        Q = periodic_operator(ipm, NamedTuple(), [nothing])
        @test RC.weights(only(Q.parts)) ≈ fill(step_size(plant), 50)
        # mixed discrete + continuous species: L1 and L2 reactivity/amplification stay mesh-independent
        function seed_bank_ipm(cells)
            st = ContinuousStage(:plant, 0.0, 10.0, cells)
            net = kernel_net(
                [:seed, st],
                :dormancy => [(:seed => :seed) => 0.4],
                :germinating => [(:seed => :plant) => y -> 0.3 * normpdf(y, 2.0, 0.7)],
                :growing => [(:plant => :plant) => (y, x) -> 0.7 * normpdf(y, 1.5 + 0.7x, 0.8)],
                :seeding => [(:plant => :seed) => x -> 1.5 + 0.2x]
            )
            return periodic_operator(species(:sb, net), NamedTuple(), [nothing])
        end
        op40 = only(seed_bank_ipm(40).parts)
        op120 = only(seed_bank_ipm(120).parts)
        @test RC.growth_rate(op40) ≈ RC.growth_rate(op120) rtol = 1.0e-3
        @test RC.reactivity(op40; p = 1) ≈ RC.reactivity(op120; p = 1) rtol = 2.0e-2
        @test RC.reactivity(op40; p = 2) ≈ RC.reactivity(op120; p = 2) rtol = 2.0e-2
        @test RC.max_amplification(op40; p = 2)[1] ≈ RC.max_amplification(op120; p = 2)[1] rtol = 2.0e-2
    end

    @testset "MCMState: presses and removals" begin
        beetles = flour_beetle_competition(merge(TRIBOLIUM_EDMUNDS_2003, (c_el = [0.01 0.018; 0.018 0.01],)))
        e = periodic_point(beetles, [8.0, 6, 34, 21, 17, 69], nothing)
        s = MCMState(beetles, e.n, nothing)
        @test s.converged
        @test s.n ≈ e.n rtol = 1.0e-8
        @test RC.richness(s) == 2 && RC.present_species(s) == [1, 2]
        @test RC.state(s) ≈ [sum(e.n[1:3]), sum(e.n[4:6])]
        @test RC.abundances(s) == RC.state(s)
        # the interface's Jacobian is the community's, and linearise gives a DiscreteJacobian
        @test RC.jacobian(s) ≈ jacobian(beetles, s.n, nothing) rtol = 1.0e-6
        @test linearise(s) isa RC.DiscreteJacobian && RC.isstable(linearise(s))
        # baseline mortality factors leave the community where it is
        @test RC.state(RC.with_mortality(s, [1.0, 1.0])) ≈ RC.state(s) rtol = 1.0e-8
        # a small press on one species lowers it and raises its competitor
        p = RC.with_mortality(s, [1.02, 1.0])
        @test p.converged && RC.richness(p) == 2
        @test RC.state(p)[1] < RC.state(s)[1] && RC.state(p)[2] > RC.state(s)[2]
        # a large one excludes it, and the competitor settles where it lives alone
        q = RC.with_mortality(s, [1.5, 1.0])
        @test RC.present_species(q) == [2] && RC.state(q)[1] == 0
        alone = MCMState(beetles, [0, 0, 0, 30.0, 30, 100], nothing)
        @test RC.state(q)[2] ≈ RC.state(alone)[2] rtol = 1.0e-6
        # removal: the other species is released from competition
        r = RC.without_species(s, 1)
        @test RC.present_species(r) == [2] && RC.state(r)[2] > RC.state(s)[2]
        @test_throws ArgumentError RC.without_species(r, 1)
        # ResilienceCore's experiments run unchanged
        rel, l1, lost = RC.press_response(s, [1.02, 1.0])
        @test lost == 0 && l1 > 0
        # the local tolerance is the press that first excludes the species
        tol = first(RC.local_mortality_tolerances(s))
        @test RC.press_response(s, [1 + tol, 1.0])[3] == 1
        @test RC.press_response(s, [1 + tol - 0.1, 1.0])[3] == 0
        @test [x.survivors for x in RC.removal_responses(s)] == [1, 1]
        @test RC.global_mortality_tolerance(s) > 1
        @test all(>(0), RC.local_mortality_tolerances(s))
        @test_throws ArgumentError RC.with_mortality(s, [1.0])
        @testset "press = :removal" begin
            r = MCMState(beetles, e.n, nothing; press = :removal)
            @test r.press === :removal
            @test r.n ≈ s.n rtol = 1.0e-8
            # f = 1 (m = 0) is the model itself
            @test RC.state(RC.with_mortality(r, [1.0, 1.0])) ≈ RC.state(r) rtol = 1.0e-8
            # one pressed step removes the fraction m = removal_scale (f - 1) after the model's step
            pressed = MatrixCommunityModels._copy(r; factors = [1.1, 1.0])
            @test MatrixCommunityModels._step(pressed, r.n) ≈ [
                0.9 .* advance(beetles, r.n, nothing)[1:3];
                advance(beetles, r.n, nothing)[4:6]
            ]
            half = MCMState(beetles, e.n, nothing; press = :removal, removal_scale = [0.5, 1.0])
            @test MatrixCommunityModels._step(MatrixCommunityModels._copy(half; factors = [1.2, 1.0]), r.n)[1:3] ≈
                0.9 .* advance(beetles, r.n, nothing)[1:3]
            @test MatrixCommunityModels._removed(MatrixCommunityModels._copy(r; factors = [3.0, 1.0]), 1) == 1.0
            # direction: removing a little of one species each step (0.2%) lowers it and raises
            # its competitor; removing 0.5% loses it, since it falls on long-lived adults too
            p = RC.with_mortality(r, [1.002, 1.0])
            @test RC.richness(p) == 2
            @test RC.state(p)[1] < RC.state(r)[1] && RC.state(p)[2] > RC.state(r)[2]
            @test RC.richness(RC.with_mortality(r, [1.005, 1.0])) == 1
            # the two kinds of press are different perturbations
            @test !(RC.state(p) ≈ RC.state(RC.with_mortality(s, [1.002, 1.0])))
            # the experiments run; removing a whole species each step loses it
            @test RC.press_response(r, [2.0, 1.0])[3] == 1
            @test RC.global_mortality_tolerance(r) > 1
            @test_throws ArgumentError RC.with_mortality(r, [0.9, 1.0])
            @test_throws ArgumentError MCMState(beetles, e.n, nothing; press = :harvest)
            @test_throws ArgumentError MCMState(beetles, e.n, nothing; removal_scale = [1.0])
            @test occursin("press = :removal", sprint(show, r))
        end
        # a state that cycles is not accepted as a steady state
        cyc = flour_beetle_competition(merge(TRIBOLIUM_EDMUNDS_2003, (c_el = [0.01 0.032; 0.032 0.01],)))
        @test_throws ArgumentError MCMState(
            cyc, [0.62, 16.68, 40.14, 3.05, 32.19, 67.78], nothing; newton = false,
            maxiter = 2_000
        )
    end
end
