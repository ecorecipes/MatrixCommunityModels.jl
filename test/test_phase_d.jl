# Phase D Wave 2 — Track A tests for MatrixCommunityModels.jl:
# - Bridge 2: community_lumping_bound & coarsen_community (ResilienceCore LumpingBound + CoarseningBound)
# - Bridge 5: ManagedCommunity decision-port, derivation_ledger & rollout_table interface
#             unified with CategoricalPopulationDynamics.ManagedOpenCommunity

using Test
using LinearAlgebra
using Random: Xoshiro
using MatrixCommunityModels
const _CPD = MatrixCommunityModels.CategoricalPopulationDynamics
const _RC  = MatrixCommunityModels.ResilienceCore

@testset "Phase D Wave 2 — Track A (MatrixCommunityModels)" begin

    # -------------------------------------------------------------------------
    # Bridge 2: Community spectral lumping & CoarseningBound (Bridge 3 seam)
    # -------------------------------------------------------------------------
    @testset "Bridge 2 — community_lumping_bound & coarsen_community" begin
        # Two-species, 4-stage community (2 stages each)
        sp_a = matrix_net([:juv, :adult],
            :surv => [0.1 0.0; 0.45 0.7],
            :fec  => [0.0 3.0; 0.0 0.0])
        sp_b = matrix_net([:juv, :adult],
            :surv => [0.2 0.0; 0.35 0.65],
            :fec  => [0.0 2.2; 0.0 0.0])
        c = community(species(:a, sp_a), species(:b, sp_b))
        n = [:a => [15.0, 25.0], :b => [12.0, 18.0]]

        # Default species-level lumping (4 states -> 2 species states)
        lb = community_lumping_bound(c, n, nothing; p = 1)
        @test lb isa _RC.LumpingBound
        @test size(lb.coarse_matrix) == (2, 2)
        @test lb.groups == [[1, 2], [3, 4]]
        A_full = community_matrix(c, n, nothing)
        @test lb == _RC.lumping_error(A_full, [[1, 2], [3, 4]], [15.0, 25.0, 12.0, 18.0]; p = 1)

        # coarsen_community emits LumpingBound + CoarseningBound + ModelLedger
        cc = coarsen_community(c, n, nothing;
                               fine_model = :two_species_stage,
                               coarse_model = :two_species_lumped,
                               metric = :tv, p = 1)
        @test cc.matrix ≈ lb.coarse_matrix atol=1e-14
        @test cc.group_names == [:a, :b]
        @test cc.lumping == lb
        @test cc.bound isa _RC.CoarseningBound
        @test cc.bound.fine_model === :two_species_stage
        @test cc.bound.coarse_model === :two_species_lumped
        @test cc.bound.metric === :tv
        @test cc.bound.error_bound ≈ 0.5 * lb.kemeny_snell_defect atol=1e-14
        @test cc.ledger isa _RC.ModelLedger
        @test _RC.total_error_bound(cc.ledger) ≈ cc.bound.error_bound atol=1e-14
        @test any(e -> e.kind === :approximate, cc.ledger.events)
        @test any(e -> e.kind === :compose, cc.ledger.events)

        # Exact Perron–Frobenius spectral invariance with weights = :pf (on irreducible matrix)
        A_irred = [0.1 2.0 0.1 0.2;
                   0.5 0.6 0.0 0.1;
                   0.1 0.1 0.2 1.8;
                   0.0 0.1 0.4 0.7]
        π_pf = _CPD._pf_right_eigenvector(A_irred)
        cc_pf = coarsen_community(A_irred, [[1, 2], [3, 4]], π_pf;
                                  group_names = [:g1, :g2],
                                  fine_model = :fine4, coarse_model = :coarse2,
                                  metric = :spectral)
        @test cc_pf.lumping.exact_pf_invariant == true
        @test cc_pf.lumping.lambda_error < 1e-12
        @test cc_pf.bound.error_bound < 1e-12
        @test cc_pf.group_names == [:g1, :g2]

        # Single-species OpenCommunity with weights = :pf preserves dominant eigenvalue identically
        c_one = species(:a, sp_a)
        cc_one_pf = coarsen_community(c_one, [15.0, 25.0], nothing;
                                      weights = :pf, metric = :spectral)
        @test cc_one_pf.lumping.exact_pf_invariant == true
        @test cc_one_pf.lumping.lambda_error < 1e-12

        # Guild-level lumping on Verde River 7-species fish community + Jacobian operator
        vm = verde_fish_model()
        env_ne = (SP_highflood = 0, SU_highflood = 0, medflood = 0, drought = 0, nonevent = 1)
        guilds = [:native => [:CACL, :GIRO, :CAIN], :nonnative => [:LECY, :MIDO, :CYLU, :AMNA]]
        cc_verde = coarsen_community(vm.community, vm.n0, env_ne;
                                     groups = guilds,
                                     fine_model = :verde_21stage,
                                     coarse_model = :verde_2guild,
                                     metric = :tv, p = 1)
        @test size(cc_verde.matrix) == (2, 2)
        @test cc_verde.group_names == [:native, :nonnative]
        @test cc_verde.bound isa _RC.CoarseningBound
        @test isfinite(cc_verde.bound.error_bound) && cc_verde.bound.error_bound >= 0.0

        # Chain composition into a 1-state community total via ResilienceCore.compose_bounds
        cc_tot = coarsen_community(cc_verde.matrix, [[1, 2]],
                                   [sum(cc_verde.weights[i] for i in g) for g in cc_verde.groups];
                                   fine_model = :verde_2guild, coarse_model = :verde_total,
                                   metric = :tv, p = 1)
        chain = _RC.compose_bounds(cc_verde.bound, cc_tot.bound)
        @test chain.fine_model === :verde_21stage
        @test chain.coarse_model === :verde_total
        @test chain.error_bound ≈ cc_verde.bound.error_bound + cc_tot.bound.error_bound atol=1e-14

        # Jacobian operator lumping
        lb_jac = community_lumping_bound(vm.community, vm.n0, env_ne;
                                         groups = guilds, operator = :jacobian, p = 2)
        @test lb_jac isa _RC.LumpingBound
        @test size(lb_jac.coarse_matrix) == (2, 2)
        @test_throws ArgumentError community_lumping_bound(vm.community, vm.n0, env_ne; operator = :bogus)
    end

    # -------------------------------------------------------------------------
    # Bridge 5: ManagedCommunity decision-port, ledger & rollout_table interface
    # -------------------------------------------------------------------------
    @testset "Bridge 5 — ManagedCommunity ports, ledger & rollout_table" begin
        # Unified function identity across CPD & MCM
        @test management_ports === _CPD.management_ports
        @test indicator_ports === _CPD.indicator_ports
        @test ManagementPort === _CPD.ManagementPort
        @test IndicatorPort === _CPD.IndicatorPort
        @test derivation_ledger === _RC.derivation_ledger
        @test derivation_events === _RC.derivation_events

        U = [0.0 0.0; 0.5 0.8]
        F = [0.0 2.0; 0.0 0.0]
        function build_pair(θ)
            a = births(respond(matrix_net([:juvenile, :adult], :survival => U, :breeding => F),
                               :breeding => ctx -> ctx.env.fecundity), :breeding)
            b = matrix_net([:only], :survival => fill(θ.survival_b, 1, 1))
            return (community = community(species(:a, a), species(:b, b)),
                    n0 = [:a => [10.0, 20.0], :b => [50.0]],
                    envs = fill((fecundity = θ.fecundity,), 8))
        end
        custom_out(run) = (; harvested = sum(run.removed),
                             adults = run.trajectory[:a][end, 2],
                             b = run.trajectory[:b][end, 1])

        mc_base = ManagedCommunity(build_pair;
                                   parameters = (survival_b = 0.9, fecundity = 1.0))
        mc_custom = ManagedCommunity(build_pair;
                                     parameters = (survival_b = 0.9, fecundity = 1.0),
                                     outcomes = custom_out)

        @testset "management_ports & indicator_ports" begin
            # Baseline (no action) exposes one :remove port per species
            mp_base = management_ports(mc_base)
            @test mp_base isa Vector{ManagementPort}
            @test [p.name for p in mp_base] == [:remove_a, :remove_b]
            @test all(p -> p.kind === :remove, mp_base)

            # Acted ManagedCommunity exposes typed ports matching its action fields
            mc_act = ManagedCommunity(mc_custom;
                action = (; remove = (:a, :adult) => 0.25, take = :b => 5,
                            add = (:a, :juvenile) => 3, parameters = (; fecundity = 1.2)))
            mp_act = management_ports(mc_act)
            @test [p.kind for p in mp_act] == [:remove, :harvest, :custom, :press]
            @test mp_act[1].target_species === :a && mp_act[1].target_stages == [:adult]
            @test mp_act[2].target_species === :b && isempty(mp_act[2].target_stages)
            @test mp_act[3].target_species === :a && mp_act[3].target_stages == [:juvenile]
            # Port apply functions are runnable
            @test mp_act[1].apply([20.0], 0.25) ≈ [15.0]
            @test mp_act[2].apply([50.0], 5.0) ≈ [45.0]
            @test mp_act[3].apply([10.0], 3.0) ≈ [13.0]

            # Default indicator_ports -> one per species
            ip_base = indicator_ports(mc_base)
            @test ip_base isa Vector{IndicatorPort}
            @test [p.name for p in ip_base] == [:a, :b]

            # Custom outcomes indicator_ports -> exact custom outcome keys (even for demographic=true!)
            mc_demo = ManagedCommunity(mc_custom; demographic = true)
            ip_custom = indicator_ports(mc_demo)
            @test [p.name for p in ip_custom] == [:harvested, :adults, :b]
            @test ip_custom[3].species === :b
            @test ip_custom[1].species === :community
        end

        @testset "derivation_ledger & derivation_events on ManagedCommunity" begin
            led = derivation_ledger(mc_custom)
            @test led isa _RC.ModelLedger
            @test led.metadata[:type] === :ManagedCommunity
            @test led.metadata[:species] == [:a, :b]
            @test led.metadata[:indicator_ports] == [:harvested, :adults, :b]
            kinds = [e.kind for e in led.events]
            @test :compose in kinds
            @test :intervene in kinds
            @test derivation_events(mc_custom) == led.events
            ld = _RC.ledger_dict(led)
            @test ld["schema"] == _RC.DERIVATION_LEDGER_SCHEMA
        end

        @testset "rollout_table deterministic, custom u0/horizon & demographic CRN" begin
            u0_custom = [:a => [12.0, 24.0], :b => [40.0]]
            actions = [
                :none => (;),
                :harvest_20 => (; remove = (:a, :adult) => 0.2),
                :cull_b => (; take = :b => 5),
            ]
            rt = rollout_table(mc_custom, u0_custom; horizon = 5, actions = actions)
            @test keys(rt) == (:actions, :horizon, :trajectories, :terminal_indicators, :ledger)
            @test rt.actions == [:none, :harvest_20, :cull_b]
            @test rt.horizon == 5
            @test rt.ledger isa _RC.ModelLedger
            @test any(e -> e.kind === :rollout, rt.ledger.events)

            # Exact oracle check against plain project() on resized 5-step model
            build_5(θ) = (m = build_pair(θ); (community = m.community, n0 = u0_custom, envs = m.envs[1:5]))
            for (lbl, act) in actions
                oracle = project(ManagedCommunity(build_5; parameters = mc_custom.parameters,
                                                  action = act, outcomes = custom_out))
                @test rt.trajectories[lbl] isa ManagedTrajectory
                @test rt.trajectories[lbl].trajectory.u ≈ oracle.trajectory.u atol=1e-12
                @test rt.trajectories[lbl].removed ≈ oracle.removed atol=1e-12
                @test rt.terminal_indicators[lbl] == custom_out(oracle)
            end

            # Longer horizon than default envs (8 -> 12) extends cleanly
            rt_long = rollout_table(mc_base; horizon = 12)
            @test rt_long.horizon == 12
            @test size(rt_long.trajectories.baseline.trajectory.u, 1) == 13

            # Demographic stochasticity requires rng and uses common random numbers across actions
            mc_demo = ManagedCommunity(mc_custom; demographic = true)
            @test_throws ArgumentError rollout_table(mc_demo, u0_custom; horizon = 5, actions = actions)
            rt_demo = rollout_table(mc_demo, u0_custom; horizon = 5, actions = actions, rng = Xoshiro(99))
            @test all(isinteger, rt_demo.trajectories.none.trajectory.u)
            # Culling species b leaves species a identical step-for-step under CRN!
            @test rt_demo.trajectories.cull_b.trajectory[:a] == rt_demo.trajectories.none.trajectory[:a]
            @test rt_demo.trajectories.cull_b.trajectory[:b][end, 1] < rt_demo.trajectories.none.trajectory[:b][end, 1]
        end

        @testset "Unified Bridge-5 shape parity between CPD.ManagedOpenCommunity and MCM.ManagedCommunity" begin
            c = build_pair((survival_b = 0.9, fecundity = 1.0)).community
            mp = ManagementPort(:remove_a_adult, :remove, :a; target_stages = [:adult])
            ip_a = IndicatorPort(:a, :a)
            ip_b = IndicatorPort(:b, :b)
            cpd_mc = _CPD.with_management_ports(c, [mp], [ip_a, ip_b])
            mcm_mc = ManagedCommunity(c, [:a => [10.0, 20.0], :b => [50.0]], fill((fecundity = 1.0,), 5))

            ro_cpd = _CPD.rollout_outcomes(cpd_mc, [:a => [10.0, 20.0], :b => [50.0]],
                                           [:none => (;), :harvest_20 => (remove_a_adult = 0.2,)];
                                           horizon = 5, env = (fecundity = 1.0,))
            ro_mcm = rollout_table(mcm_mc, [:a => [10.0, 20.0], :b => [50.0]];
                                   horizon = 5,
                                   actions = [:none => (;), :harvest_20 => (; remove = (:a, :adult) => 0.2)])

            # Both share the exact unified Bridge-5 fields and agree to machine precision!
            for k in (:actions, :horizon, :trajectories, :terminal_indicators, :ledger)
                @test haskey(ro_cpd, k) && haskey(ro_mcm, k)
            end
            @test ro_cpd.actions == ro_mcm.actions
            @test ro_cpd.terminal_indicators.none.a ≈ ro_mcm.terminal_indicators.none.a atol=1e-12
            @test ro_cpd.terminal_indicators.harvest_20.a ≈ ro_mcm.terminal_indicators.harvest_20.a atol=1e-12
            @test ro_cpd.terminal_indicators.harvest_20.b ≈ ro_mcm.terminal_indicators.harvest_20.b atol=1e-12
        end
    end

    @testset "Method ambiguities" begin
        @test isempty(Test.detect_ambiguities(MatrixCommunityModels))
    end
end
