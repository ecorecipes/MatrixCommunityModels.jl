# Adaptive waterfowl harvest under additive and compensatory mortality uncertainty
Simon Frost

- [The question](#the-question)
- [A managed two-species waterfowl
  community](#a-managed-two-species-waterfowl-community)
- [Parametric uncertainty and multi-objective
  trade-offs](#parametric-uncertainty-and-multi-objective-trade-offs)
- [Which uncertainty drives the harvest decision? (EVPI &
  EVPPI)](#which-uncertainty-drives-the-harvest-decision-evpi--evppi)
- [Passive vs. active adaptive harvest management
  (`adaptive_management`)](#passive-vs-active-adaptive-harvest-management-adaptive_management)
- [Structural ambiguity across stakeholder priors (`CredalSet` &
  `SmoothAmbiguity`)](#structural-ambiguity-across-stakeholder-priors-credalset--smoothambiguity)
- [Summary](#summary)

``` julia
ENV["GKSwstype"] = "100"
using MatrixCommunityModels
using DecisionAnalysis
using Printf, Random, Statistics
using Plots
```

## The question

In [vignette 28](../28_canvasbacks_redheads/28_canvasbacks_redheads.md),
we rebuilt the process model of Gibson, Arnold, Buderman & Koons (2025,
*Ecological Monographs* 95:e1642) for canvasbacks (*Aythya valisineria*)
and redheads (*A. americana*) on the Prairie Pothole Region, where
redheads parasitise canvasback nests and both species share May breeding
ponds and autumn flyway harvest regulations.

North American waterfowl harvest management (Williams & Johnson 2015;
Johnson et al. 2014) is the canonical field example of **adaptive
management under structural uncertainty**. The two enduring biological
uncertainties are:

1.  **Additive vs. compensatory harvest mortality:** whether shooting
    mortality adds directly to winter natural mortality, or is partly
    offset by reduced natural mortality and stronger density-dependent
    recruitment (`indirect_harvest` and `beta_density` in the coupled
    `waterfowl_community`);
2.  **Inter-specific nest parasitism and environmental regime:** whether
    a drop in the canvasback-to-redhead breeding-female ratio depresses
    canvasback recruitment strongly (`beta_ratio`) across dry vs. wet
    Prairie Pothole pond regimes.

This vignette turns the live coupled `waterfowl_community` into a
decision and adaptive harvest analysis using `DecisionAnalysis.jl`.
**Provenance:** vital rates, stage structure, `omega`,
`indirect_harvest`, `beta_density`, `beta_ratio`, and the 1961–2020
annual posterior-mean environments are the published parameters of
`WATERFOWL_GIBSON_2025` (Gibson et al. 2025); the four harvest
regulations, the additive-vs.-compensatory structural hypotheses, the
priors, and the adaptive-management observation channels are
**illustrative**. Outcomes are counted in **millions of breeding ducks**
and **millions of harvested birds** (no monetary prices), and every
regulation is measured against a `:closed` (no-harvest) baseline.

## A managed two-species waterfowl community

We take the recent 10-year window (2010–2019) from
`waterfowl_environment` as a realistic template of Prairie Pothole
vital-rate variability, starting from the 2010 breeding abundances of
both species, and enable `feedback = true` so conspecific density
dependence and the canvasback-to-redhead parasitism ratio act
dynamically through the two female pools (keeping `parasitism_mult`
within `[0.1, 0.75]` so the log-linear ratio feedback stays within its
fitted covariate support even under a 10-year harvest closure).

A harvest regulation scales the baseline direct harvest probabilities
$\kappa$ across both species (`harvest_scale = 0.0` for `:closed`, up to
`1.85` for `:liberal`). Under uncertain structural biology, three
parameters vary across draws:

- `compensation` $\in [0, 1]$: interpolates between purely **additive**
  adult harvest mortality (`compensation = 0`, where adult survival
  drops with full hazard exponent and winter survival is unchanged) and
  **compensatory** mortality (`compensation = 1`, where winter natural
  survival partly buffers harvest removal and conspecific density
  feedback strengthens);
- `fecundity_mult`: multi-year pond-productivity multiplier around the
  2010–2019 mean;
- `parasitism_mult`: multiplier on redhead brood-parasitism feedback
  `beta_ratio`.

``` julia
const WF = WATERFOWL_GIBSON_2025
const BASE_YEARS = 2010:2019
const BASE_ENVS = waterfowl_environment(WF; years = BASE_YEARS)
const IDX_2010 = findfirst(==(2010), WF.abundance.canvasback.year)
const N0_2010 = (canvasback = vec(WF.abundance.canvasback.n[IDX_2010, :]),
                 redhead = vec(WF.abundance.redhead.n[IDX_2010, :]))

function scaled_env(env, hscale, comp, fmult)
    function mod_sp(r)
        k_hy_f = clamp(hscale * r.kappa_hy_f, 0.0, 0.75)
        k_ahy_f = clamp(hscale * r.kappa_ahy_f, 0.0, 0.75)
        k_hy_m = clamp(hscale * r.kappa_hy_m, 0.0, 0.75)
        k_ahy_m = clamp(hscale * r.kappa_ahy_m, 0.0, 0.75)
        # Compensatory winter buffering: reduced harvest competition raises winter survival
        # slightly when harvest is active and compensation is high.
        buf_hy = 1.0 + 0.35 * comp * k_hy_f
        buf_ahy = 1.0 + 0.45 * comp * k_ahy_f
        return merge(r, (fecundity = r.fecundity * fmult,
                         sw_hy_f = min(0.98, r.sw_hy_f * buf_hy),
                         sw_ahy_f = min(0.98, r.sw_ahy_f * buf_ahy),
                         sw_hy_m = min(0.98, r.sw_hy_m * buf_hy),
                         sw_ahy_m = min(0.98, r.sw_ahy_m * buf_ahy),
                         kappa_hy_f = k_hy_f, kappa_ahy_f = k_ahy_f,
                         kappa_hy_m = k_hy_m, kappa_ahy_m = k_ahy_m))
    end
    return (year = env.year,
            canvasback = mod_sp(env.canvasback),
            redhead = mod_sp(env.redhead),
            reference = env.reference)
end

function build_waterfowl(θ)
    # Stronger density feedback under compensatory dynamics; full additive impact when comp = 0
    dens_scale = 0.7 + 0.8 * θ.compensation
    ih_scale = 1.25 - 0.55 * θ.compensation
    params = merge(WF, (n0 = N0_2010,
                        indirect_harvest = (canvasback = WF.indirect_harvest.canvasback * ih_scale,
                                            redhead = WF.indirect_harvest.redhead * ih_scale),
                        beta_density = (canvasback = WF.beta_density.canvasback * dens_scale,
                                        redhead = WF.beta_density.redhead * dens_scale),
                        beta_ratio = (canvasback = WF.beta_ratio.canvasback * θ.parasitism_mult,
                                      redhead = WF.beta_ratio.redhead * θ.parasitism_mult)))
    wf = waterfowl_community(params; feedback = true)
    envs = [scaled_env(e, θ.harvest_scale, θ.compensation, θ.fecundity_mult) for e in BASE_ENVS]
    return (community = wf.community, n0 = wf.n0, envs = envs)
end

function waterfowl_outcomes(run)
    cb_end = sum(run.trajectory[:canvasback][end, :])
    rh_end = sum(run.trajectory[:redhead][end, :])
    cb_min = minimum(sum(run.trajectory[:canvasback]; dims = 2))
    # Approximate cumulative autumn harvest taken over the 10-year window (millions of birds)
    # from the realised harvest rates under the active parameters and regulation.
    θ = MatrixCommunityModels._acted_parameters(run.problem)
    envs = [scaled_env(e, θ.harvest_scale, θ.compensation, θ.fecundity_mult) for e in BASE_ENVS]
    cb_harv = 0.0
    rh_harv = 0.0
    for (t, env) in enumerate(envs)
        nc = run.trajectory[:canvasback][t, :]
        nr = run.trajectory[:redhead][t, :]
        ec, er = env.canvasback, env.redhead
        cb_harv += (nc[1] + nc[2]) * ec.kappa_ahy_f + (nc[3] + nc[4]) * ec.kappa_ahy_m
        rh_harv += (nr[1] + nr[2]) * er.kappa_ahy_f + (nr[3] + nr[4]) * er.kappa_ahy_m
    end
    return (; canvasback_end = cb_end,
            redhead_end = rh_end,
            total_breeding_end = cb_end + rh_end,
            canvasback_min = cb_min,
            harvest_total = cb_harv + rh_harv,
            # Composite harvest-conservation score in millions of duck-equivalents:
            # cumulative harvest plus terminal breeding stock, penalising canvasback dips below 0.50 M.
            conservation_harvest = cb_harv + rh_harv + 1.5 * (cb_end + rh_end) -
                                   4.0 * max(0.0, 0.50 - cb_min))
end

base_model = ManagedCommunity(build_waterfowl;
                              parameters = (harvest_scale = 0.0, compensation = 0.5,
                                            fecundity_mult = 1.0, parasitism_mult = 0.45),
                              outcomes = waterfowl_outcomes)

regulations = [
    :closed      => (; parameters = (; harvest_scale = 0.0)),
    :restrictive => (; parameters = (; harvest_scale = 0.6)),
    :moderate    => (; parameters = (; harvest_scale = 1.15)),
    :liberal     => (; parameters = (; harvest_scale = 1.85)),
]
```

    4-element Vector{Pair{Symbol, @NamedTuple{parameters::@NamedTuple{harvest_scale::Float64}}}}:
          :closed => (parameters = (harvest_scale = 0.0,),)
     :restrictive => (parameters = (harvest_scale = 0.6,),)
        :moderate => (parameters = (harvest_scale = 1.15,),)
         :liberal => (parameters = (harvest_scale = 1.85,),)

## Parametric uncertainty and multi-objective trade-offs

We draw $S = 240$ joint parameter combinations from an illustrative
prior spanning additive through compensatory mortality (`compensation`
$\in [0, 1]$), multi-year productivity (`fecundity_mult`), and
brood-parasitism strength (`parasitism_mult`), and run all four
regulations through `outcomes`.

``` julia
rng = Xoshiro(2025)
S = 240
draws = (; compensation = rand(rng, S),
         fecundity_mult = clamp.(1.0 .+ 0.12 .* randn(rng, S), 0.72, 1.28),
         parasitism_mult = clamp.(0.45 .+ 0.18 .* randn(rng, S), 0.10, 0.75))

tab = outcomes(base_model, regulations, draws; replicates = 1, seed = 2025)
belief = SampleBelief(draws)
run_counts(tab)
```

    (runs = 960, ok = 960, failed = 0, absent = 0)

First we inspect the two core objectives separately — terminal breeding
stock (`total_breeding_end`) and cumulative harvest (`harvest_total`) —
alongside the composite score `conservation_harvest` (all in millions of
ducks), and compute the non-dominated `ParetoFront`.

``` julia
u_breed = IndividualsUtility(:total_breeding_end)
u_harv = IndividualsUtility(:harvest_total)
u_comp = IndividualsUtility(:conservation_harvest)

prob_breed = DecisionProblem(payoff_table(tab, u_breed), belief; baseline = :closed)
prob_harv = DecisionProblem(payoff_table(tab, u_harv), belief; baseline = :closed)
prob_comp = DecisionProblem(payoff_table(tab, u_comp), belief; baseline = :closed)

pf = decide((; breeding = payoff_table(tab, u_breed),
             harvest = payoff_table(tab, u_harv)), belief, ParetoFront())

for (i, a) in enumerate(action_labels(prob_comp))
    eb = mean(prob_breed.payoff.Q[i, :])
    eh = mean(prob_harv.payoff.Q[i, :])
    ec = mean(prob_comp.payoff.Q[i, :])
    on_pf = a in pf.chosen ? "yes" : "no"
    @printf("%-12s  breeding_end=%.3f M  harvest=%.3f M  composite=%.3f M  Pareto=%s\n",
            a, eb, eh, ec, on_pf)
end
```

    closed        breeding_end=3.037 M  harvest=0.000 M  composite=4.555 M  Pareto=yes
    restrictive   breeding_end=2.325 M  harvest=1.189 M  composite=4.672 M  Pareto=yes
    moderate      breeding_end=1.769 M  harvest=1.942 M  composite=4.392 M  Pareto=yes
    liberal       breeding_end=1.187 M  harvest=2.491 M  composite=3.244 M  Pareto=yes

``` julia
# Gains over the :closed baseline and decision rules on the composite objective
gains = expected_gain_estimates(prob_comp)
for g in gains
    @printf("%-12s  gain over :closed = %+7.3f M  (SE = %.3f M)\n",
            g.action, g.value, g.standard_error)
end
(meu = first_choice(decide(prob_comp, MaxExpectedUtility())),
 cvar20 = first_choice(decide(prob_comp, DecisionRule(CVaR(0.2)))),
 minimax_regret = first_choice(decide(prob_comp, MinimaxRegret())))
```

    closed        gain over :closed =  +0.000 M  (SE = 0.000 M)
    restrictive   gain over :closed =  +0.117 M  (SE = 0.024 M)
    moderate      gain over :closed =  -0.163 M  (SE = 0.055 M)
    liberal       gain over :closed =  -1.311 M  (SE = 0.076 M)

    (meu = :restrictive, cvar20 = :restrictive, minimax_regret = :restrictive)

``` julia
# Plot the trade-off across additive vs. compensatory mortality regimes
low_comp = draws.compensation .< 0.35
high_comp = draws.compensation .> 0.65
p1 = plot(; xlabel = "Compensation parameter (0 = additive, 1 = compensatory)",
          ylabel = "Composite score (M duck-equiv.)",
          title = "Regulation payoff vs. harvest compensation", legend = :topleft)
idx_sort = sortperm(draws.compensation)
x_sorted = draws.compensation[idx_sort]
reg_styles = (
    ("#777777", :solid, :circle),
    ("#0072B2", :dash, :square),
    ("#009E73", :dot, :diamond),
    ("#D55E00", :dashdot, :utriangle),
)
for (i, a) in enumerate(action_labels(prob_comp))
    col, ls, mk = reg_styles[i]
    # Smooth bin means in 8 compensation bins for clean readability
    bins = range(0.0, 1.0; length = 9)
    xm = Float64[]; ym = Float64[]
    for b in 1:8
        mask = (draws.compensation .>= bins[b]) .& (draws.compensation .<= bins[b + 1])
        push!(xm, 0.5 * (bins[b] + bins[b + 1]))
        push!(ym, mean(prob_comp.payoff.Q[i, mask]))
    end
    plot!(p1, xm, ym; lw = 2.5, color = col, ls = ls, marker = mk, label = String(a))
end

p2 = scatter([mean(prob_breed.payoff.Q[i, :]) for i in 1:4],
             [mean(prob_harv.payoff.Q[i, :]) for i in 1:4];
             ms = 7, color = "#0072B2", label = "Regulations",
             xlabel = "Mean terminal breeding stock (M)",
             ylabel = "Mean 10-yr harvest (M)",
             title = "Harvest–breeding Pareto frontier")
for (i, a) in enumerate(action_labels(prob_comp))
    annotate!(p2, mean(prob_breed.payoff.Q[i, :]),
              mean(prob_harv.payoff.Q[i, :]) + 0.08, text(String(a), 8))
end
plot(p1, p2; layout = (1, 2), size = (920, 380),
     left_margin = 5Plots.mm, bottom_margin = 5Plots.mm)
```

![Two side-by-side plots. The left panel plots composite score against compensation (0 additive to 1 compensatory) for four regulations distinguished by colour, line style, and marker: closed (grey solid circles) and restrictive (blue dashed squares) lead at low compensation, while moderate (green dotted diamonds) overtakes them above compensation 0.65 and liberal (orange dash-dot triangles) stays lowest. The right panel plots mean terminal breeding stock against mean 10-year harvest, showing all four regulations forming a downward-sloping Pareto frontier from closed (3.04 M breeding, 0 M harvest) to liberal (1.19 M breeding, 2.49 M harvest).](34_waterfowl_adaptive_harvest_files/figure-commonmark/cell-7-output-1.svg)

Notice the biological crossover in the left panel: when mortality is
**additive** (`compensation` near 0), higher harvest depresses
canvasbacks below the 0.50 M threshold so `:closed` and `:restrictive`
dominate; as mortality becomes **compensatory** (`compensation` near 1),
winter survival buffers harvest and `:moderate` overtakes both `:closed`
and `:restrictive`, while all four regulations sit on the
harvest–breeding `ParetoFront`.

## Which uncertainty drives the harvest decision? (EVPI & EVPPI)

We quantify total EVPI and single-parameter EVPPI using both
`SplineRegression` and `GaussianProcessRegression`.

``` julia
tot_evpi = evpi(prob_comp, SampleAverage())
@printf("EVPI (composite objective): %.4f M duck-equivalents (SE = %.4f)\n",
        tot_evpi.value, tot_evpi.standard_error)

evppi_sp = Dict{Symbol, Any}()
evppi_gp = Dict{Symbol, Any}()
for par in (:compensation, :fecundity_mult, :parasitism_mult)
    sp = evppi(prob_comp, par, SplineRegression())
    gp = evppi(prob_comp, par, GaussianProcessRegression())
    evppi_sp[par] = sp
    evppi_gp[par] = gp
    @printf("%-16s  Spline EVPPI = %.4f (SE %.4f)  |  GP EVPPI = %.4f (SE %.4f)\n",
            par, sp.value, sp.standard_error, gp.value, gp.standard_error)
end
```

    EVPI (composite objective): 0.1825 M duck-equivalents (SE = 0.0112)
    compensation      Spline EVPPI = 0.1757 (SE 0.0118)  |  GP EVPPI = 0.1743 (SE 0.0118)
    fecundity_mult    Spline EVPPI = 0.0058 (SE 0.0057)  |  GP EVPPI = 0.0000 (SE 0.0000)
    parasitism_mult   Spline EVPPI = 0.0000 (SE 0.0000)  |  GP EVPPI = 0.0000 (SE 0.0000)

Total EVPI on the composite objective is 0.1825 ± 0.0112 M
duck-equivalents (about 3.9% of `:restrictive`’s mean composite score of
4.672 M). Nearly all of that value — 0.1757 M by spline regression and
0.1743 M by GP regression (`~` 96% of total EVPI) — comes from resolving
`compensation`, whereas `fecundity_mult` (0.0058 / 0.0000 M) and
`parasitism_mult` (0.0000 M) carry negligible decision value.

## Passive vs. active adaptive harvest management (`adaptive_management`)

In real North American Adaptive Harvest Management (Williams & Johnson
2015), managers do not merely resolve uncertainty before acting — they
learn **from the population’s response to the chosen harvest
regulation**. Critically, **different harvest levels are unequally
informative**:

- A `:closed` season produces almost no contrast between additive and
  compensatory mortality (no harvest occurs, so both hypotheses predict
  the same winter survival);
- A `:restrictive` season gives weak contrast;
- `:moderate` and `:liberal` seasons create stronger contrast in
  next-May breeding-count signals (`:decline`, `:stable`, `:increase`),
  which in principle allows higher harvest to generate more diagnostic
  information per year — though whether that extra information justifies
  deviating from the myopic best regulation depends on the horizon and
  payoff differences.

We extract the four-model structural payoff table directly from the live
`waterfowl_community` evaluated at the four canonical structural
hypotheses (`:add_dry`, `:add_wet`, `:comp_dry`, `:comp_wet` — additive
vs. compensatory mortality × dry vs. wet fecundity regime, averaged per
year of the 10-year window) and construct action-dependent May-survey
`Experiment` channels.

``` julia
struct_states = [:add_dry, :add_wet, :comp_dry, :comp_wet]
struct_params = [
    (compensation = 0.05, fecundity_mult = 0.88, parasitism_mult = 0.45),
    (compensation = 0.05, fecundity_mult = 1.12, parasitism_mult = 0.45),
    (compensation = 0.95, fecundity_mult = 0.88, parasitism_mult = 0.45),
    (compensation = 0.95, fecundity_mult = 1.12, parasitism_mult = 0.45),
]

Q_struct = zeros(4, 4)
for (j, sp) in enumerate(struct_params)
    m_j = with_parameters(base_model, sp)
    for (i, (_, act)) in enumerate(regulations)
        run = project(apply_action(m_j, act))
        # Per-year equivalent payoff (millions of duck-equivalents / year)
        Q_struct[i, j] = waterfowl_outcomes(run).conservation_harvest / length(BASE_YEARS)
    end
end

act_names = first.(regulations)
payoff_am = PayoffTable(act_names, struct_states, Q_struct)
prior_am = FiniteBelief(struct_states, [0.30, 0.20, 0.30, 0.20])
prob_am = DecisionProblem(payoff_am, prior_am; baseline = :closed)
payoff_am
```

**PayoffTable{Float64}: 4 actions × 4 states**

| action        | `add_dry` | `add_wet` | `comp_dry` | `comp_wet` |
|:--------------|----------:|----------:|-----------:|-----------:|
| `closed`      |  0.406469 |  0.586577 |   0.377279 |   0.498209 |
| `restrictive` |  0.359935 |  0.525166 |   0.434267 |   0.567532 |
| `moderate`    |  0.225907 |   0.42238 |   0.463323 |   0.602641 |
| `liberal`     |  0.103369 |  0.228854 |   0.401967 |   0.577231 |

Now define the action-dependent annual May breeding-survey observation
channels (`Experiment` with signals `[:decline, :stable, :increase]`):
`:closed` reveals productivity (`dry` vs. `wet`) only weakly and cannot
separate additive from compensatory mortality; `:moderate` and
`:liberal` increasingly distinguish additive vs. compensatory survival
responses.

``` julia
sigs = [:decline, :stable, :increase]
# Columns correspond to [:add_dry, :add_wet, :comp_dry, :comp_wet]
exp_closed = Experiment([0.50 0.20 0.50 0.20;
                         0.35 0.40 0.35 0.40;
                         0.15 0.40 0.15 0.40]; states = struct_states, signals = sigs)
exp_restr  = Experiment([0.60 0.25 0.42 0.18;
                         0.28 0.42 0.38 0.40;
                         0.12 0.33 0.20 0.42]; states = struct_states, signals = sigs)
exp_mod    = Experiment([0.75 0.35 0.32 0.12;
                         0.18 0.42 0.43 0.38;
                         0.07 0.23 0.25 0.50]; states = struct_states, signals = sigs)
exp_lib    = Experiment([0.88 0.50 0.22 0.08;
                         0.09 0.35 0.48 0.32;
                         0.03 0.15 0.30 0.60]; states = struct_states, signals = sigs)

am_exps = (; closed = exp_closed, restrictive = exp_restr,
           moderate = exp_mod, liberal = exp_lib)

horizons = [1, 2, 3, 4, 5]
am_rows = map(horizons) do H
    res = adaptive_management(prob_am, am_exps; horizon = H, discount = 0.95,
                              method = :beliefs, passive = true)
    prb = abs(res.value_of_probing) < 1e-12 ? 0.0 : res.value_of_probing
    (H = H, act_now = res.act_now_action, first = res.first_action,
     no_learning = res.no_learning, passive = res.passive,
     active = res.active, perfect = res.perfect,
     vol = res.value_of_learning, probing = prb)
end

for r in am_rows
    @printf("H=%d  static=%-11s  active_1st=%-11s  no_learn=%.3f  passive=%.3f  active=%.3f  VoL=%.4f  probing=%.4f\n",
            r.H, r.act_now, r.first, r.no_learning, r.passive, r.active, r.vol, r.probing)
end
```

    H=1  static=restrictive  active_1st=restrictive  no_learn=0.457  passive=0.457  active=0.457  VoL=0.0000  probing=0.0000
    H=2  static=restrictive  active_1st=restrictive  no_learn=0.891  passive=0.892  active=0.892  VoL=0.0017  probing=0.0000
    H=3  static=restrictive  active_1st=restrictive  no_learn=1.303  passive=1.306  active=1.306  VoL=0.0033  probing=0.0000
    H=4  static=restrictive  active_1st=restrictive  no_learn=1.695  passive=1.700  active=1.700  VoL=0.0052  probing=0.0000
    H=5  static=restrictive  active_1st=restrictive  no_learn=2.067  passive=2.074  active=2.074  VoL=0.0076  probing=0.0006

``` julia
p_am = plot(horizons, [r.vol for r in am_rows]; lw = 2.5, marker = :circle, color = "#0072B2",
            label = "Total value of learning (active − no learning)",
            xlabel = "Management horizon (years)",
            ylabel = "Value (M duck-equivalents, discounted)",
            title = "Passive learning vs. active probing in adaptive harvest")
plot!(p_am, horizons, [r.passive - r.no_learning for r in am_rows];
      lw = 2.5, marker = :square, ls = :dash, color = "#009E73",
      label = "Passive adaptive gain (passive − no learning)")
plot!(p_am, horizons, [r.probing for r in am_rows];
      lw = 2.5, marker = :diamond, ls = :dot, color = "#D55E00",
      label = "Value of active probing (active − passive)")
p_am
```

![Line plot of discounted value in millions of duck-equivalents against management horizon from 1 to 5 years for three series distinguished by colour, line style, and marker. Total value of learning (blue solid circles) and passive adaptive gain (green dashed squares) rise almost identically from 0 at H = 1 to 0.0076 and 0.0070 M at H = 5, while value of active probing (orange dotted diamonds) stays at 0.0000 for H = 1 to 4 and ticks up to 0.0006 M at H = 5.](34_waterfowl_adaptive_harvest_files/figure-commonmark/cell-11-output-1.svg)

Here the total value of learning is very small — at most 0.37% of the
no-learning value (0.0076 M out of 2.067 M at `H = 5`, i.e., `≤ 0.4%`).
Passive adaptive management captures almost all of that small gain (93%
at `H = 5`), whereas active probing
(`value_of_probing = active - passive`) is identically `0.0000` for
`H = 1` through `4` and reaches only 0.0006 M (0.03% of baseline) at
`H = 5`, never changing the optimal first-year `:restrictive`
regulation. Under this payoff structure, deliberate experimental probing
does not repay its short-term risk over a 1–5 year horizon.

## Structural ambiguity across stakeholder priors (`CredalSet` & `SmoothAmbiguity`)

Conservation agencies and hunting councils rarely agree on a single
prior over additive vs. compensatory mortality. Representing three
stakeholder priors — precautionary (additive-heavy), balanced, and
harvest-optimistic (compensatory-heavy) — as a `CredalSet`, we compare
`GammaMaximin`, `SmoothAmbiguity`, `EAdmissible`, and `robust_evpi`.

``` julia
credal_wf = CredalSet(struct_states, [
    [0.50, 0.30, 0.12, 0.08],   # precautionary / additive-heavy
    [0.30, 0.20, 0.30, 0.20],   # balanced
    [0.10, 0.10, 0.45, 0.35],   # compensatory-optimistic
])
prob_credal = DecisionProblem(payoff_am, credal_wf; baseline = :closed)
r_evpi = robust_evpi(prob_credal; rule = GammaMaximin())

gmm_wf = decide(prob_credal, GammaMaximin()).chosen
sa_wf = decide(prob_credal, DecisionRule(SmoothAmbiguity(4.0))).chosen
eadm_wf = decide(prob_credal, EAdmissible()).chosen
(gamma_maximin = gmm_wf,
 smooth_amb = sa_wf,
 e_admissible = eadm_wf,
 robust_evpi_rule = round(r_evpi.value; digits = 4),
 evpi_envelope = (round(r_evpi.lower; digits = 4), round(r_evpi.upper; digits = 4)))
```

    (gamma_maximin = [:closed], smooth_amb = [:restrictive], e_admissible = [:closed, :restrictive, :moderate], robust_evpi_rule = 0.0396, evpi_envelope = (0.0187, 0.0429))

Across the three stakeholder priors, ambiguity-averse `GammaMaximin`
chooses :closed, `SmoothAmbiguity(4.0)` chooses :restrictive, and
`EAdmissible` retains closed, restrictive, moderate (eliminating only
`:liberal`). The `GammaMaximin` robust EVPI is 0.0396 M
duck-equivalents/yr, with the single-prior EVPI envelope spanning 0.0187
to 0.0429 M/yr.

## Summary

- The live coupled `waterfowl_community` of Gibson et al. (2025) drives
  a full `DecisionAnalysis.jl` pipeline: `outcomes` over uncertain
  compensation, productivity and brood parasitism, `ParetoFront` over
  breeding stock vs. harvest, and `SplineRegression` /
  `GaussianProcessRegression` EVPPI showing that `compensation` accounts
  for ~96% of the 0.1825 M duck-equivalent EVPI.
- Extracting the structural hypothesis table from the same community
  model enables exact multi-year `adaptive_management`; here the total
  value of learning is small (`≤` 0.37% through `H = 5`) and active
  probing adds zero up to `H = 4` (0.0006 M at `H = 5`), confirming that
  passive updating captures nearly all available learning gain.
- Under stakeholder disagreement (`CredalSet`), `GammaMaximin`
  (:closed), `SmoothAmbiguity(4.0)` (:restrictive), `EAdmissible`
  (closed, restrictive, moderate), and `robust_evpi` (0.0396 M/yr;
  envelope 0.0187–0.0429) bracket the decision and value of structural
  information without forcing a single prior.
