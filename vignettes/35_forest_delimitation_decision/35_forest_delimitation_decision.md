# Forestry delimitation and stand resilience under spruce pathogen incursion
Simon Frost

- [The question](#the-question)
- [A fast, faithful three-species IPM under stochastic
  disturbance](#a-fast-faithful-three-species-ipm-under-stochastic-disturbance)
- [Running `outcomes` with CRN diagnostics and
  `expected_gain_estimates`](#running-outcomes-with-crn-diagnostics-and-expected_gain_estimates)
- [Multi-attribute trade-offs (`ParetoFront`), tail risk (`CVaR`), and
  EVPPI](#multi-attribute-trade-offs-paretofront-tail-risk-cvar-and-evppi)
- [Sentinel-tree delimitation survey EVSI (`OccupancyStudy` &
  `ImportanceSampling`)](#sentinel-tree-delimitation-survey-evsi-occupancystudy--importancesampling)
- [Summary](#summary)

``` julia
ENV["GKSwstype"] = "100"
using MatrixCommunityModels
using DecisionAnalysis
using LinearAlgebra, Printf, Random, Statistics
using Plots
```

## The question

In [vignette 15](../15_forest_basal_area/15_forest_basal_area.md), we
composed three European forest tree species — Norway spruce (*Picea
abies*), silver fir (*Abies alba*) and European beech (*Fagus
sylvatica*) — as size-structured integral projection models (IPMs;
Kunstler et al. 2021; Guyennon et al. 2023; R package `matreex`) sharing
one stand pool of basal area (m² per hectare).

When a host-specific pest or forest pathogen — such as bark beetles
(*Ips typographus*), emerald ash borer, or ash dieback — enters a mixed
stand, forestry managers face a high-stakes spatial and structural
trade-off:

- **Pre-emptive sanitation felling** removes susceptible spruce
  immediately, sacrificing standing timber volume if the pathogen is
  mild or absent, while releasing light and basal area to non-host fir
  and beech;
- **Thinning** lowers stand basal area broadly to reduce competitive
  drought stress;
- **Resistant underplanting** supplements non-host fir and beech
  regeneration alongside moderate selective spruce removal;
- **Sentinel-tree delimitation surveys** reveal local pathogen severity
  before committing to landscape-scale felling.

This vignette turns the live three-species `forest_tree` IPM into a
stochastic `DecisionAnalysis.jl` study showcasing:

1.  Common random numbers (CRN) noise diagnostics across replicate
    stochastic trajectories (`crn_correlation`, `variance_components`,
    `single_replicate`, `expected_gain_estimates`);
2.  Multi-attribute trade-offs (`ParetoFront` between total stand basal
    area and non-host canopy resilience) and tail protection
    (`CVaR(0.2)`);
3.  Value of information (`evpi`, `SplineRegression` EVPPI, and
    `OccupancyStudy` sentinel-tree delimitation EVSI via
    `ImportanceSampling` with PSIS $\hat{k}$ and `enbs_curve`).

**Provenance:** tree growth, mortality, recruitment regressions and
baseline climate are the published parameters of `FOREST_PARAMETERS` and
`FOREST_CLIMATE` (`matreex` 0.4.0); the spruce-pathogen mortality pulse,
management actions, drought-stress prior, and sentinel-tree delimitation
survey are **illustrative**. Outcomes are measured in **stand basal area
(m² per hectare)** (no monetary prices), compared against an explicit
`:no_action` baseline.

## A fast, faithful three-species IPM under stochastic disturbance

Vignette 15 showed that on 700 mesh cells each, three species have 2,190
states. On 80 mesh cells with kernel tabulation (`tabulate = 0:4:60`),
the IPM runs fast enough for hundreds of stochastic decision
trajectories. We first check its 40-year basal-area accuracy on Norway
spruce alone against a 700-cell reference mesh:

``` julia
const CELLS = 80
const BA_GRID = 0.0:4.0:60.0
const DELAYS = (spruce = FOREST_PARAMETERS.spruce.delay,
                fir    = FOREST_PARAMETERS.fir.delay,
                beech  = FOREST_PARAMETERS.beech.delay)

final_basal_area(sol, kind::Symbol) =
    pool_totals(subcommunity(sol.community, kind), sol[kind][end, :], nothing).basal_area

# Quick mesh check: 80 tabulated cells vs 700 exact cells for spruce alone over 40 years
sp80  = forest_tree(:spruce; cells = CELLS, tabulate = BA_GRID)
sp700 = forest_tree(:spruce; cells = 700, tabulate = 0.0:2.0:60.0)
n0_80  = forest_stand(:spruce; basal_area = 12.0, diameters = (150, 350), cells = CELLS)
n0_700 = forest_stand(:spruce; basal_area = 12.0, diameters = (150, 350), cells = 700)
s80  = project(community(sp80), n0_80, fill(nothing, 40))
s700 = project(community(sp700), n0_700, fill(nothing, 40))
ba80  = final_basal_area(s80, :spruce)
ba700 = final_basal_area(s700, :spruce)
@printf("40-yr spruce basal area: 80-cell tabulated = %.2f m²/ha vs 700-cell = %.2f m²/ha (rel diff %.2f%%)\n",
        ba80, ba700, 100 * abs(ba80 - ba700) / ba700)
```

    40-yr spruce basal area: 80-cell tabulated = 32.44 m²/ha vs 700-cell = 31.56 m²/ha (rel diff 2.79%)

For spruce alone over 40 years, the 80-cell tabulated mesh reproduces
the 700-cell reference within 2.79% (32.44 vs 31.56 m²/ha).

Now we build the mixed spruce–fir–beech stand (initial basal areas 18
m²/ha spruce, 6 m²/ha fir, 6 m²/ha beech = 30 m²/ha total) projected
over 25 years. Three uncertain ecological parameters govern stand
dynamics (plus a fourth parameter, `detection_prob`, drawn for the
sentinel-tree delimitation survey below):

- `pathogen_rate` $\in [0.03, 0.36]$: annual additional mortality rate
  hitting spruce trees across the 25-year projection when an outbreak
  occurs, representing pathogen/bark-beetle attack severity;
- `wai_shift` $\in [-0.30, +0.10]$: climatic water-availability shift
  relative to `FOREST_CLIMATE.wai`;
- `outbreak_prob` $\in [0.05, 0.95]$: latent stand-level infestation
  intensity (which also drives sentinel-tree detection in our
  delimitation survey).

Environmental stochasticity (year-to-year windthrow / bark-beetle flare
pulses drawn via `rng`) is injected inside a lightweight
`DecisionAnalysis` adapter wrapping the live `forest_tree` community so
we can inspect **common random numbers (CRN)** across multiple
replicates (`replicates = 6`).

``` julia
struct MixedForestStand
    pathogen_rate::Float64
    wai_shift::Float64
    outbreak_prob::Float64
    action::Symbol
end

# Cache tabulated three-species communities by rounded (climate, spruce_loss) for speed
const _FOREST_CACHE = Dict{Tuple{Int,Int}, Any}()

function get_forest_community(wai_shift::Float64, extra_spruce_harvest::Float64)
    k = (round(Int, 100 * wai_shift), round(Int, 1000 * extra_spruce_harvest))
    return get!(_FOREST_CACHE, k) do
        clim = (sgdd = FOREST_CLIMATE.sgdd, wai = max(0.05, FOREST_CLIMATE.wai + wai_shift))
        h_sp = clamp(0.006 + extra_spruce_harvest, 0.0, 0.85)
        com = community(
            forest_tree(:spruce; climate = clim, cells = CELLS, harvest = h_sp, tabulate = BA_GRID),
            forest_tree(:fir;    climate = clim, cells = CELLS, harvest = 0.006, tabulate = BA_GRID),
            forest_tree(:beech;  climate = clim, cells = CELLS, harvest = 0.006, tabulate = BA_GRID),
        )
        n0 = [:spruce => forest_stand(:spruce; basal_area = 18.0, diameters = (180, 420), cells = CELLS),
              :fir    => forest_stand(:fir;    basal_area = 6.0,  diameters = (140, 320), cells = CELLS),
              :beech  => forest_stand(:beech;  basal_area = 6.0,  diameters = (140, 320), cells = CELLS)]
        (com, n0)
    end
end

DecisionAnalysis.with_parameters(m::MixedForestStand, θ) =
    MixedForestStand(Float64(θ.pathogen_rate), Float64(θ.wai_shift),
                     Float64(θ.outbreak_prob), m.action)
DecisionAnalysis.apply_action(m::MixedForestStand, a::Symbol) =
    MixedForestStand(m.pathogen_rate, m.wai_shift, m.outbreak_prob, a)

function DecisionAnalysis.simulate(m::MixedForestStand; rng)
    # Action modifiers (illustrative):
    # - :no_action: baseline status quo
    # - :sanitation_felling: cuts 38% of spruce in year 1, reduces outbreak transmission by 82%
    # - :preemptive_thinning: cuts 20% of spruce and 10% of fir/beech in year 1, cuts outbreak by 45%
    # - :resistant_underplanting: opens canopy (cuts 34% of spruce in year 1), plants 70 fir & 70 beech saplings, cuts outbreak by 55%
    # Draw stochastic outbreak onset + windthrow noise up front (paired across actions by CRN!)
    u_onset = rand(rng)
    flare = exp(0.22 * randn(rng))
    wind_shock = rand(rng) < 0.15 ? 0.10 : 0.0

    infested = u_onset < m.outbreak_prob
    suppression = m.action === :sanitation_felling      ? 0.18 :
                  m.action === :preemptive_thinning     ? 0.55 :
                  m.action === :resistant_underplanting ? 0.45 : 1.00
    eff_pathogen = infested ? clamp(m.pathogen_rate * suppression * flare, 0.0, 0.55) : 0.0

    com, n0_base = get_forest_community(m.wai_shift, eff_pathogen)
    # Apply year-0 silvicultural intervention to initial stand state
    n_sp = copy(n0_base[1].second)
    n_fi = copy(n0_base[2].second)
    n_be = copy(n0_base[3].second)

    if m.action === :sanitation_felling
        n_sp .*= 0.62
    elseif m.action === :preemptive_thinning
        n_sp .*= 0.80
        n_fi .*= 0.90
        n_be .*= 0.90
    elseif m.action === :resistant_underplanting
        n_sp .*= 0.66
        # Plant 70 fir and 70 beech saplings/ha ready for ingrowth
        n_fi[DELAYS.fir] += 70.0
        n_be[DELAYS.beech] += 70.0
    end

    # Windthrow hits denser stands slightly harder
    if wind_shock > 0
        ws = m.action === :preemptive_thinning ? 0.5 * wind_shock : wind_shock
        n_sp .*= (1.0 - ws)
    end

    sol = project(com, [n_sp; n_fi; n_be], fill(nothing, 25))
    ba_sp = final_basal_area(sol, :spruce)
    ba_fi = final_basal_area(sol, :fir)
    ba_be = final_basal_area(sol, :beech)
    ba_tot = ba_sp + ba_fi + ba_be
    ba_nonhost = ba_fi + ba_be
    # Ecological stand value (m²/ha equivalent): total basal area plus 0.30 bonus for
    # pathogen-resistant non-host canopy diversity.
    resilient_ba = ba_tot + 0.30 * ba_nonhost
    return (; total_ba = ba_tot, nonhost_ba = ba_nonhost, spruce_ba = ba_sp,
            resilient_ba = resilient_ba)
end

DecisionAnalysis.outcome(::MixedForestStand, o) = o
```

## Running `outcomes` with CRN diagnostics and `expected_gain_estimates`

We draw $S = 120$ prior combinations of
`(pathogen_rate, wai_shift, outbreak_prob, detection_prob)` and run
`replicates = 6` paired stochastic trajectories per `(draw, action)`
cell (`2,880` live three-species IPM projections).

``` julia
rng = Xoshiro(35)
S = 120
draws = (; pathogen_rate = clamp.(0.18 .+ 0.07 .* randn(rng, S), 0.03, 0.36),
         wai_shift = clamp.(-0.10 .+ 0.09 .* randn(rng, S), -0.30, 0.10),
         outbreak_prob = rand(rng, S) .* 0.90 .+ 0.05,
         detection_prob = clamp.(0.65 .+ 0.08 .* randn(rng, S), 0.35, 0.90))

forest_actions = [:no_action => :no_action,
                  :sanitation_felling => :sanitation_felling,
                  :preemptive_thinning => :preemptive_thinning,
                  :resistant_underplanting => :resistant_underplanting]

base_stand = MixedForestStand(0.18, -0.10, 0.50, :no_action)
tab = outcomes(base_stand, forest_actions, draws; replicates = 6, seed = 35)
belief = SampleBelief(draws)
run_counts(tab)
```

    (runs = 2880, ok = 2880, failed = 0, absent = 0)

Before looking at decision rankings, we check **common random numbers
(CRN) noise diagnostics**: how strongly paired replicates correlate
across actions (`crn_correlation`), how much variance comes from
parametric uncertainty vs. replicate stochasticity
(`variance_components`), and the paired `expected_gain_estimates` with
Monte Carlo standard errors!

``` julia
u_res = IndividualsUtility(:resilient_ba)
u_tot = IndividualsUtility(:total_ba)
u_non = IndividualsUtility(:nonhost_ba)

pt_res = payoff_table(tab, u_res)
prob_res = DecisionProblem(pt_res, belief; baseline = :no_action)

@printf("Single replicate table? %s\n", single_replicate(pt_res))
@printf("Pooled CRN correlation across actions: %.3f\n", crn_correlation(tab, u_res))

vc = variance_components(prob_res)
println("\nVariance components (between-draw parametric vs within-draw replicate):")
for row in vc
    @printf("  %-24s  parameter=%.2f  simulation=%.2f  parameter_share=%.1f%%\n",
            row.action, row.parameter, row.simulation, 100 * row.parameter_share)
end
```

    Single replicate table? false
    Pooled CRN correlation across actions: 0.995

    Variance components (between-draw parametric vs within-draw replicate):
      no_action                 parameter=21.01  simulation=11.91  parameter_share=63.8%
      sanitation_felling        parameter=4.12  simulation=2.00  parameter_share=67.3%
      preemptive_thinning       parameter=13.64  simulation=7.85  parameter_share=63.5%
      resistant_underplanting   parameter=7.79  simulation=4.43  parameter_share=63.8%

``` julia
gains = expected_gain_estimates(prob_res)
println("Expected gain over :no_action (m²/ha resilient basal area equivalent):")
for g in gains
    @printf("  %-24s  gain = %+6.2f m²/ha  (SE = %.2f m²/ha)\n",
            g.action, g.value, g.standard_error)
end
```

    Expected gain over :no_action (m²/ha resilient basal area equivalent):
      no_action                 gain =  +0.00 m²/ha  (SE = 0.00 m²/ha)
      sanitation_felling        gain =  +0.53 m²/ha  (SE = 0.34 m²/ha)
      preemptive_thinning       gain =  -2.60 m²/ha  (SE = 0.14 m²/ha)
      resistant_underplanting   gain =  +0.55 m²/ha  (SE = 0.23 m²/ha)

Common random numbers induce a very high pooled cross-action correlation
(0.995), and between-draw parametric uncertainty accounts for 63.5% to
67.3% of total variance across actions. Even with CRN pairing, however,
the gains of the two leading silvicultural interventions over
`:no_action` are modest relative to their standard errors:
`:resistant_underplanting` gains +0.55 ± 0.23 m²/ha and
`:sanitation_felling` gains +0.53 ± 0.34 m²/ha (statistically
indistinguishable from each other, and `:sanitation_felling` is within
1.6 SE of `:no_action`). Only `:preemptive_thinning` separates cleanly,
losing -2.60 ± 0.14 m²/ha.

## Multi-attribute trade-offs (`ParetoFront`), tail risk (`CVaR`), and EVPPI

``` julia
pf = decide((; total_ba = payoff_table(tab, u_tot),
             nonhost_ba = payoff_table(tab, u_non)), belief, ParetoFront())

cvar20_scores = aggregate(CVaR(0.20), prob_res)
for (i, a) in enumerate(action_labels(prob_res))
    et = mean(payoff_table(tab, u_tot).Q[i, :])
    en = mean(payoff_table(tab, u_non).Q[i, :])
    er = mean(pt_res.Q[i, :])
    cv = cvar20_scores[i]
    @printf("%-24s  total=%.2f  nonhost=%.2f  resilient=%.2f  CVaR20=%.2f  Pareto=%s\n",
            a, et, en, er, cv, a in pf.chosen ? "yes" : "no")
end

(meu = first_choice(decide(prob_res, MaxExpectedUtility())),
 cvar20 = first_choice(decide(prob_res, DecisionRule(CVaR(0.20)))),
 minimax_regret = first_choice(decide(prob_res, MinimaxRegret())))
```

    no_action                 total=32.97  nonhost=20.64  resilient=39.16  CVaR20=31.34  Pareto=no
    sanitation_felling        total=33.46  nonhost=20.79  resilient=39.69  CVaR20=35.99  Pareto=yes
    preemptive_thinning       total=30.86  nonhost=19.00  resilient=36.56  CVaR20=30.06  Pareto=no
    resistant_underplanting   total=32.92  nonhost=22.65  resilient=39.71  CVaR20=34.79  Pareto=yes

    (meu = :resistant_underplanting, cvar20 = :sanitation_felling, minimax_regret = :resistant_underplanting)

Only `:sanitation_felling` and `:resistant_underplanting` lie on the
two-attribute Pareto frontier (sanitation_felling,
resistant_underplanting): `:sanitation_felling` achieves the highest
mean total basal area (33.46 m²/ha) and best worst-20% tail protection
(`CVaR20 =` 35.99 m²/ha, winning `CVaR(0.20)`), whereas
`:resistant_underplanting` achieves the highest non-host basal area
(22.65 m²/ha) and edges out `:sanitation_felling` on mean resilient
basal area (39.71 vs 39.69 m²/ha), winning both `MaxExpectedUtility` and
`MinimaxRegret`. Both `:no_action` and `:preemptive_thinning` are
Pareto-dominated.

``` julia
tot_evpi = evpi(prob_res, SampleAverage())
@printf("EVPI (resilient basal area): %.3f m²/ha (SE = %.3f)\n",
        tot_evpi.value, tot_evpi.standard_error)
evppi_map = Dict{Symbol, Any}()
for par in (:outbreak_prob, :pathogen_rate, :wai_shift)
    est = evppi(prob_res, par, SplineRegression())
    evppi_map[par] = est
    @printf("  EVPPI(%-14s) = %.3f m²/ha (SE = %.3f)\n",
            par, est.value, est.standard_error)
end
```

    EVPI (resilient basal area): 1.308 m²/ha (SE = 0.093)
      EVPPI(outbreak_prob ) = 1.048 m²/ha (SE = 0.123)
      EVPPI(pathogen_rate ) = 0.290 m²/ha (SE = 0.139)
      EVPPI(wai_shift     ) = 0.000 m²/ha (SE = 0.000)

Resolving all parameter uncertainty before acting is worth 1.308 ± 0.093
m²/ha of resilient basal area equivalent. Most of that value (80%) comes
from `outbreak_prob` (`EVPPI =` 1.048 ± 0.123 m²/ha), with a smaller
contribution from `pathogen_rate` (0.290 ± 0.139 m²/ha) and zero from
`wai_shift` (0.000 m²/ha). Knowing whether a stand is infested therefore
drives almost the entire value of information.

## Sentinel-tree delimitation survey EVSI (`OccupancyStudy` & `ImportanceSampling`)

Before ordering pre-emptive sanitation felling across a forest
management district, foresters inspect $n$ sentinel spruce plots across
$K = 3$ repeated seasonal visits with uncertain per-visit visual
detection probability `detection_prob` (prior mean 0.65;
`OccupancyStudy(:outbreak_prob, :detection_prob; sites = n, visits = 3)`).
We evaluate the delimitation survey across sample sizes via
`ImportanceSampling` (reporting PSIS $\hat{k}$ and posterior ESS) and
compute `enbs_curve` in basal-area-equivalent survey units
(`setup_cost = 1.0`, `per_sample_cost = 0.15` m²/ha per sentinel plot
inspected across a 10-stand district):

``` julia
site_counts = [4, 8, 15, 25, 40, 60]
evsi_is = map(site_counts) do n
    st = OccupancyStudy(:outbreak_prob, :detection_prob; sites = n, visits = 3)
    study_is = ImportanceSampling(prob_res, st; seed = 35 + n)
    evsi(prob_res, study_is)
end

for (n, e) in zip(site_counts, evsi_is)
    @printf("n=%2d sentinel plots  EVSI=%.3f (SE=%.3f)  median k̂=%.2f  max k̂=%.2f  median ESS=%.1f  min ESS=%.1f\n",
            n, e.value, e.standard_error, e.details.median_pareto_k, e.details.max_pareto_k,
            e.details.median_ess, e.details.minimum_ess)
end

curve = enbs_curve(evsi_is; n = site_counts, setup_cost = 1.0, per_sample_cost = 0.15,
                   population = 10)
opt = optimal_sample_size(curve)
@printf("\nOptimal sentinel delimitation design: n* = %d plots (ENBS = %.2f m²/ha across 10 stands)\n",
        opt.n, opt.enbs)
```

    n= 4 sentinel plots  EVSI=0.638 (SE=0.088)  median k̂=-0.14  max k̂=0.40  median ESS=76.0  min ESS=35.6
    n= 8 sentinel plots  EVSI=0.800 (SE=0.102)  median k̂=-0.23  max k̂=0.52  median ESS=52.2  min ESS=19.1
    n=15 sentinel plots  EVSI=0.907 (SE=0.112)  median k̂=-0.18  max k̂=0.67  median ESS=39.3  min ESS=12.6
    n=25 sentinel plots  EVSI=0.970 (SE=0.108)  median k̂=-0.18  max k̂=1.87  median ESS=29.5  min ESS=3.5
    n=40 sentinel plots  EVSI=0.918 (SE=0.107)  median k̂=-0.12  max k̂=1.52  median ESS=22.7  min ESS=2.4
    n=60 sentinel plots  EVSI=1.059 (SE=0.112)  median k̂=0.16  max k̂=2.84  median ESS=16.5  min ESS=1.4

    Optimal sentinel delimitation design: n* = 15 plots (ENBS = 5.82 m²/ha across 10 stands)

``` julia
p1 = plot(site_counts, [e.value for e in evsi_is]; lw = 2.5, marker = :circle, color = "#0072B2",
          label = "Delimitation EVSI (per stand)",
          xlabel = "Sentinel spruce plots inspected (n)",
          ylabel = "EVSI (m²/ha resilient BA)",
          title = "Sentinel-tree delimitation EVSI")
hline!(p1, [tot_evpi.value]; ls = :dash, color = :grey, label = "EVPI ceiling")

p2 = plot(site_counts, [r.enbs for r in curve]; lw = 2.5, marker = :square, color = "#009E73",
          label = "District ENBS (10 stands)",
          xlabel = "Sentinel spruce plots inspected (n)",
          ylabel = "ENBS (m²/ha equivalent)",
          title = "Expected net benefit of delimitation")
hline!(p2, [0.0]; ls = :dash, color = :grey, label = "")
plot(p1, p2; layout = (1, 2), size = (920, 380),
     left_margin = 5Plots.mm, bottom_margin = 5Plots.mm)
```

![Two side-by-side line charts over sentinel plot counts from 4 to 60. The left panel shows per-stand EVSI rising from 0.64 to about 1.06 m²/ha toward a dashed grey EVPI ceiling at 1.31 m²/ha, with a noisy dip at n = 40. The right panel shows 10-stand district ENBS peaking near 5.82 m²/ha at n = 15 plots before declining below zero at n = 60.](35_forest_delimitation_decision_files/figure-commonmark/cell-11-output-1.svg)

Per-stand EVSI rises from 0.638 m²/ha at `n = 4` plots to 0.907 m²/ha at
`n = 15`, where the 10-stand district ENBS peaks at 5.82 m²/ha (`n* =`
15 plots; `max k̂ =` 0.67, `min ESS =` 12.6). However, the PSIS
diagnostics warn that importance sampling over `S = 120` prior draws
becomes unreliable for larger surveys: at `n = 25` to `60`, `max k̂`
climbs from 1.87 to 2.84 (well above the `0.7` reliability threshold)
and `min ESS` collapses to 1.4 draws, producing the noisy dip at
`n = 40`. The reported `n* =` 15 optimum should therefore be treated as
provisional until confirmed with a larger prior sample or exact
posterior updating.

## Summary

- The live three-species `forest_tree` IPM (`matreex` 0.4.0) integrates
  directly with `DecisionAnalysis.jl` via a lightweight adapter using
  kernel tabulation (`tabulate`); on Norway spruce alone over 40 years,
  the 80-cell tabulated mesh differs from the 700-cell reference by
  2.79% while running fast enough for replicated stochastic runs.
- Common random numbers (`crn_correlation =` 0.995) reduce paired
  simulation noise, yet the estimated resilient-BA gains of
  `:sanitation_felling` (+0.53 ± 0.34 m²/ha) and
  `:resistant_underplanting` (+0.55 ± 0.23 m²/ha) over `:no_action`
  remain modest relative to their Monte Carlo standard errors (while
  `:preemptive_thinning` clearly loses -2.60 ± 0.14 m²/ha).
- `OccupancyStudy` + `ImportanceSampling` EVSI and `enbs_curve` point to
  a provisional peak at `n* =` 15 sentinel plots (`ENBS =` 5.82 m²/ha
  across 10 stands, `max k̂ =` 0.67), while PSIS diagnostics flag severe
  importance-weight degeneracy at larger sample sizes (`max k̂` up to
  2.84, `min ESS` down to 1.4 at `n = 60`).
