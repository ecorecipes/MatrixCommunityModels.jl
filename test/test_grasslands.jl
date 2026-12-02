# Grasslands of five sites, the multispecies IPMs of Chu & Adler (2015) as run by Tredennick et al. (2017),
# compared with the authors' simulation code run in R (test/reference/R/run_grassland_reference.R) and with the
# coefficients printed in Tredennick et al. (2017, Tables S11-S13) for Kansas.
using LinearAlgebra

grassland_reference(file) = [split(l, ",") for l in readlines(joinpath(@__DIR__, "reference", file))[2:end]]

@testset "grasslands (Chu & Adler 2015; Tredennick et al. 2017)" begin
    threads = BLAS.get_num_threads()
    BLAS.set_num_threads(1)
    kinds = (:bocu, :bohi, :scsc)
    number(x) = parse(Float64, x)
    cover(c, n) = [getproperty(pool_totals(c, n, nothing), Symbol(k, :_cover)) for k in kinds]

    @testset "parameters" begin
        @test collect(keys(GRASSLAND_PARAMETERS)) == [:arizona, :idaho, :kansas, :montana, :newmexico]
        @test collect(keys(GRASSLAND_PARAMETERS.kansas)) == collect(kinds)
        @test [length(GRASSLAND_PARAMETERS[s][1].recruitment.intercept_year) for s in keys(GRASSLAND_PARAMETERS)] ==
            [18, 22, 34, 13, 32]
        @test [GRASSLAND_PARAMETERS.kansas[k].cells for k in kinds] == [75, 50, 75]
        k = GRASSLAND_PARAMETERS.kansas
        # Tredennick et al. (2017), Tables S11 (growth) and S12 (survival): row species i, column neighbour j;
        # Table S13 (recruitment) is printed the other way round, row = the neighbour
        growth = [-0.0017 0.0011 0.001; 0.0002 -0.0046 -0.0078; -0.0003 0.0007 -0.0124]
        survival = [-0.1084 0.0006 0.001; 0.0021 -0.0403 -0.0153; -0.0064 -0.0066 -0.0271]
        recruitment = [-1.1544 -0.0312 -0.0643; 0.341 -0.8681 0.0041; 0.0619 -0.0336 -0.9611]
        for (i, s) in enumerate(kinds)
            @test all(abs.(k[s].growth.crowding .- growth[i, :]) .<= 5.0e-5)
            @test all(abs.(k[s].survival.crowding .- survival[i, :]) .<= 5.0e-5)
            @test all(abs.(k[s].recruitment.crowding .- recruitment[:, i]) .<= 5.0e-5)
        end
        @test pool_totals(grassland_plant(:kansas, :scsc), grassland_state(:kansas, :scsc; cover = 0.03), nothing).scsc_cover ≈ 0.03
        @test_throws ArgumentError grassland_plant(:utah, :scsc)
        @test_throws ArgumentError grassland_plant(:kansas, :artr)
        @test_throws ArgumentError advance(grassland_plant(:kansas, :bocu), grassland_state(:kansas, :bocu), 35)
        # without interactions only the diagonal coefficients remain
        n = grassland_state(:kansas, :bohi; cover = 0.01)
        alone(inter) = community_matrix(grassland_plant(:kansas, :bohi; interactions = inter), n, nothing)
        @test alone(true) == alone(false)       # a species alone has no neighbours to remove
        @test synchrony([1.0 2.0; 2.0 4.0; 3.0 6.0]) ≈ 1
        @test synchrony([1.0 -1.0; -1.0 1.0; 1.0 -1.0]) ≈ 0 atol = 1.0e-12
    end

    @testset "runs against the authors' code" begin
        years = [parse(Int, r[2]) for r in grassland_reference("grassland_kansas_years.csv")]
        runs = grassland_reference("grassland_kansas_runs.csv")
        for (label, inter, drawn) in (
                ("mean_30", true, false), ("mean_30_nointer", false, false),
                ("years_30", true, true), ("years_30_nointer", false, true),
            )
            c = grassland_community(:kansas; interactions = inter)
            n0 = state_vector(c, (k => grassland_state(:kansas, k) for k in kinds)...)
            rows = [r for r in runs if r[1] == label]
            T = length(rows) - 1
            sol = project(c, n0, drawn ? years[2:(T + 1)] : fill(nothing, T))
            worst = maximum(maximum(abs.(cover(c, sol.u[parse(Int, r[2]) + 1, :]) ./ number.(r[3:5]) .- 1)) for r in rows)
            println("grasslands, Kansas, $label: largest relative difference in cover = ", worst)
            # the authors integrate the crowding by conspecifics with R's integrate at its default tolerance
            @test worst < 2.5e-8            # achieved 8.9e-9, 7.4e-9, 9.7e-9 and 1.2e-8 (2026-11-17)
        end
        # their state after 500 mean years is an equilibrium here too
        states = grassland_reference("grassland_kansas_state.csv")
        for (label, inter) in (("mean_500", true), ("mean_500_nointer", false))
            c = grassland_community(:kansas; interactions = inter)
            n = state_vector(c, (k => [number(r[4]) for r in states if r[1] == label && r[2] == uppercase(String(k))] for k in kinds)...)
            @test maximum(abs, advance(c, n, nothing) .- n) / maximum(n) < 1.5e-8     # achieved 1.9e-9 and 6.9e-9 (2026-11-17)
            last_row = only(r for r in runs if r[1] == label && r[2] == "500")
            @test cover(c, n) ≈ number.(last_row[3:5]) rtol = 1.0e-13                   # achieved 8.7e-16
        end
        # the authors' saved run of 2500 drawn years without interactions (their sequence of years, the first left out
        # as above), against the covers they kept for years 501 to 2500 (vignette 20: 2.9e-7)
        c = grassland_community(:kansas; interactions = false)
        n0 = state_vector(c, (k => grassland_state(:kansas, k) for k in kinds)...)
        sol = project(c, n0, years[2:2500])
        C = reduce(vcat, permutedims(cover(c, row)) for row in eachrow(sol.u))
        saved = [(parse(Int, r[2]), number.(r[3:5])) for r in grassland_reference("grassland_kansas_saved.csv") if r[1] == "ENVNOINTER"]
        worst = maximum(maximum(abs.(C[year, :] ./ x .- 1)) for (year, x) in saved)
        println("grasslands, Kansas, the authors' 2500 drawn years without interactions: largest relative difference in cover = ", worst)
        @test worst < 6.0e-7                  # achieved 2.9e-7 (2026-11-17)
        # and the synchrony of the yearly growth rates over the last 2000 years: 0.618 (vignette 20), which is the 0.62
        # of Tredennick et al. (2017, Table S1)
        growth_rates(X) = log.(X[2:end, :] ./ X[1:(end - 1), :])
        @test synchrony(growth_rates(C[501:end, :])) ≈ 0.618 atol = 5.0e-4
        @test synchrony(growth_rates(C[501:end, :])) ≈ 0.62 atol = 5.0e-3
        # the synchrony of the covers the authors saved, with and without interactions: 0.611 and 0.618 (vignette 20)
        theirs(run) = reduce(vcat, permutedims(number.(r[3:5])) for r in grassland_reference("grassland_kansas_saved.csv") if r[1] == run)
        @test synchrony(growth_rates(theirs("ENVINTER"))) ≈ 0.611 atol = 5.0e-4
        @test synchrony(growth_rates(theirs("ENVNOINTER"))) ≈ 0.618 atol = 5.0e-4
    end

    @testset "invasion in the mean year" begin
        # Each species, rare, increases in the community of the other two at their equilibrium, with and without
        # interactions. Vignette 20 prints, to four decimals, 1.6060, 1.0923 and 1.4386 (1.3830, 1.2117 and 1.4863
        # without interactions); its residents run 500 mean years first, which changes the rates by less than 1e-7.
        printed = Dict(true => [1.606, 1.0923, 1.4386], false => [1.383, 1.2117, 1.4863])
        for interactions in (true, false), (j, k) in enumerate(kinds)
            others = Tuple(x for x in kinds if x != k)
            resident = grassland_community(:kansas; kinds = others, interactions)
            n0 = state_vector(resident, (x => grassland_state(:kansas, x) for x in others)...)
            eq = equilibrium(resident, n0, nothing; tol = 1.0e-9, maxiter = 5000)
            @test eq.converged
            @test invasion_growth_rate(grassland_plant(:kansas, k; interactions), resident, eq.n, nothing) ≈ printed[interactions][j] atol = 5.0e-5
        end
    end
    BLAS.set_num_threads(threads)
end
