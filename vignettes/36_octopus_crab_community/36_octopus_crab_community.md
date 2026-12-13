# Size refuges, semelparity, and non-target food-web trade-offs in a coupled octopus–blue crab–bivalve community
Simon Frost

- [The ecological question](#the-ecological-question)
  - [Provenance: what is published and what is
    illustrative](#provenance-what-is-published-and-what-is-illustrative)
- [A coupled three-guild matrix
  community](#a-coupled-three-guild-matrix-community)
- [Shelter-limited overcompensation versus recruitment-limited
  stocking](#shelter-limited-overcompensation-versus-recruitment-limited-stocking)
- [Multi-attribute food-web trade-offs under parameter
  uncertainty](#multi-attribute-food-web-trade-offs-under-parameter-uncertainty)
- [Deep uncertainty over food-web couplings (`CredalSet` and
  `SmoothAmbiguity`)](#deep-uncertainty-over-food-web-couplings-credalset-and-smoothambiguity)
- [Seasonal adaptive management and the value of
  probing](#seasonal-adaptive-management-and-the-value-of-probing)
- [Illustrative management
  takeaways](#illustrative-management-takeaways)
- [References](#references)

``` julia
ENV["GKSwstype"] = "100"
using MatrixCommunityModels
using DecisionAnalysis
using LinearAlgebra, Printf, Random, Statistics
using Plots
```

## The ecological question

Evaluating native common octopus (*Octopus vulgaris*) conservation or
hatchery stocking (such as Emilia-Romagna’s 2026 **Octo-Blu** pilot)
against invasive Atlantic blue crab (*Callinectes sapidus*) requires
moving beyond two-species predator–prey aggregates. Four stage- and
food-web mechanisms highlighted in the 2026 octopus–invasive-crab review
interact dynamically:

1.  **Predator semelparity and overcompensatory recruitment:** *O.
    vulgaris* lives only 12–20 months and reproduces once before dying
    (Zaragoza et al. 2026). In Asturias (19 seasons), Roa-Ureta et
    al. (2021) found a strongly overcompensatory **Shepherd
    stock–recruitment** relationship: adding extra paralarvae or
    spawners to a shelter-limited coast need not increase settled
    predator density.
2.  **Prey size refuges:** In captive Mediterranean trials, ~1 kg
    subadult octopuses ate significantly less soft tissue from
    extra-large blue crabs than from small crabs (190 vs. 329 g/day,
    $p = 0.0193$; Falco et al. 2025), and comparative *O. tehuelchus*–
    *Carcinus maenas* experiments showed a refuge near ~70 mm carapace
    width with larger crabs counter-attacking (Livore et al. 2025). Only
    large adult octopuses reliably subdue mature migrating females
    (Fernández et al. 2025).
3.  **Ontogenetic diet shifts and non-target predation:** *O. vulgaris*
    shifts toward finfish and broader native prey near ~11 cm mantle
    length (Zaragoza et al. 2026). Alternative prey can sustain predator
    biomass while permitting focal crabs to recover (Baba et al. 2024) —
    and elevated generalist predator density can spill over onto the
    very native shellfish beds managers seek to protect.
4.  **Stage-specific crab cannibalism (assumed by analogy with European
    green crab):** Adult-biased baited trapping can release juvenile
    crabs from cannibalism (demonstrated as the Seadrift Lagoon **Hydra
    effect** in European green crab *Carcinus maenas*, Grosholz et
    al. 2021; treated here as a modelling assumption for *C. sapidus*).

### Provenance: what is published and what is illustrative

- **Empirical anchors:** Falco et al. (2025) captive soft-tissue intake
  (415 g/d adult, 272 g/d subadult; 53.9 ± 9.6% soft tissue); Fernández
  et al. (2025) wild adult-female encounters; Arechavala-Lopez et
  al. (2019) Mallorca settled octopus density (2.5–8.0 ind/ha); Zaragoza
  et al. (2026) 12–20 month semelparous life cycle, 74,985–291,759
  oocytes, and ~11 cm ML diet shift; Roa-Ureta et al. (2021)
  overcompensatory Shepherd stock–recruitment; Marchessaux et al. (2023)
  seasonal Mediterranean blue-crab juveniles and Sept–Oct ovigerous
  migrations; Grosholz et al. (2021) Seadrift Hydra rebound in European
  green crab *Carcinus maenas* (analogy for stage-specific cannibalism
  release); Noè et al. (2018) MPA predator-assemblage resistance; Powell
  et al. (2022) octopus aquaculture welfare constraints.
- **Illustrative quantities:** Quarterly matrix vital rates, inter-guild
  pool exponents, parameter uncertainty ranges, ecological welfare
  burdens (no monetary €/crab prices), and adaptive-management
  observation channels are **illustrative**. Every action is compared
  against an explicit `:no_intervention` baseline.

## A coupled three-guild matrix community

We compose three stage-structured species into one
`MatrixCommunityModels.jl` community operating on quarterly seasonal
steps (Q1 winter, Q2 spring, Q3 summer, Q4 autumn) linked through five
shared interaction pools (`crab_juv`, `crab_adult`, `oct_subadult`,
`oct_adult`, `native_bivalves`):

- **Invasive blue crab (`:crab`)**: `[:juvenile, :subadult, :adult]`
  (ind/ha), with seasonal spawning, external coastal larval influx,
  overcompensatory adult cannibalism $\exp(-\kappa_c n_{\text{adult}})$,
  and a size refuge protecting adults from subadult octopuses;
- **Semelparous common octopus (`:octopus`)**:
  `[:paralarva, :settled, :subadult, :brooding]` (ind/ha), enforcing
  **strict semelparity** (zero `brooding -> brooding` transition) and
  overcompensatory Shepherd settlement with shelter carrying capacity
  $K_{\text{den}}$;
- **Native shellfish / bivalve guild (`:bivalves`)**:
  `[:spat, :harvestable]` (kg/ha), grazed by both invasive crab stages
  and generalist octopuses (`nontarget_coupling`).

``` julia
const ACTIONS = [:no_intervention, :native_mpa_protection, :artificial_dens,
                 :octo_blu_stocking, :targeted_trapping, :integrated_mpa_trapping]

# Ecological / aquaculture welfare & disturbance burden index (0 = none; higher = worse; Powell 2022)
const WELFARE_BURDEN = Dict(
    :no_intervention => 0.0,
    :native_mpa_protection => 12.0,
    :artificial_dens => 16.0,
    :octo_blu_stocking => 48.0,
    :targeted_trapping => 34.0,
    :integrated_mpa_trapping => 58.0)

function build_octopus_crab_community(;
        action::Symbol = :no_intervention,
        wild_recruitment::Float64 = 1100.0,      # wild late paralarvae per brooding female (low = recruitment-limited coast)
        hatchery_survival::Float64 = 0.0035,     # Octo-Blu paralarval-to-settled survival
        size_refuge::Float64 = 0.72,             # share of adult crabs escaping subadult octopuses
        nontarget_coupling::Float64 = 0.35,      # generalist octopus predation on native bivalves
        cannibalism::Float64 = 0.020,            # adult-on-juvenile crab cannibalism
        larval_influx::Float64 = 16.0,           # quarterly external crab juvenile replenishment
        shepherd_beta::Float64 = 1.9,            # Shepherd overcompensation exponent (Roa-Ureta 2021)
        pulse_quarters::Int = 20)

    oct_mort_mult = 1.0
    den_K = 4.2
    stock_para_q = 0.0
    trap_adult_surv = 1.0
    trap_juv_surv = 1.0
    mpa_assemblage_pred = 0.0

    if action === :native_mpa_protection
        oct_mort_mult = 0.58
        den_K = 6.2
        mpa_assemblage_pred = 0.14
    elseif action === :artificial_dens
        oct_mort_mult = 0.74
        den_K = 7.8
    elseif action === :octo_blu_stocking
        oct_mort_mult = 0.74
        den_K = 7.8
        stock_para_q = 1500.0
    elseif action === :targeted_trapping
        trap_adult_surv = 0.40
        trap_juv_surv = 0.96
    elseif action === :integrated_mpa_trapping
        oct_mort_mult = 0.65
        den_K = 6.8
        mpa_assemblage_pred = 0.10
        trap_adult_surv = 0.56
        trap_juv_surv = 0.60
    end

    crab_net = ValuedProjectionNet(
        [:juvenile, :subadult, :adult],
        :reproduction => [(:adult => :juvenile) => 1.0],
        :grow_js      => [(:juvenile => :subadult) => 0.48],
        :stay_j       => [(:juvenile => :juvenile) => 0.20],
        :grow_sa      => [(:subadult => :adult) => 0.52],
        :stay_s       => [(:subadult => :subadult) => 0.24],
        :adult_surv   => [(:adult => :adult) => 0.74])

    crab_sp = respond(crab_net,
        :reproduction => ctx -> begin
            A = max(ctx.n[:adult], 0.5)
            local_rec = 3.2 * ctx.env.crab_spawn / (1.0 + A / 40.0)
            ext_rec = (larval_influx * ctx.env.crab_spawn) / A
            return (local_rec + ext_rec) * exp(-cannibalism * ctx.n[:adult])
        end,
        :grow_js => ctx -> trap_juv_surv * exp(-0.065 * ctx.pool.oct_subadult - 0.040 * ctx.pool.oct_adult - mpa_assemblage_pred),
        :stay_j  => ctx -> trap_juv_surv * exp(-0.065 * ctx.pool.oct_subadult - 0.040 * ctx.pool.oct_adult - mpa_assemblage_pred),
        :grow_sa => ctx -> exp(-0.045 * ctx.pool.oct_subadult - 0.065 * ctx.pool.oct_adult - 0.6 * mpa_assemblage_pred),
        :stay_s  => ctx -> exp(-0.045 * ctx.pool.oct_subadult - 0.065 * ctx.pool.oct_adult - 0.6 * mpa_assemblage_pred),
        :adult_surv => ctx -> trap_adult_surv * exp(-0.055 * (1.0 - size_refuge) * ctx.pool.oct_subadult -
                                                     0.090 * ctx.pool.oct_adult - 0.45 * mpa_assemblage_pred))

    oct_net = ValuedProjectionNet(
        [:paralarva, :settled, :subadult, :brooding],
        :spawn    => [(:brooding => :paralarva) => 1.0],
        :settle   => [(:paralarva => :settled) => 1.0],
        :grow_ss  => [(:settled => :subadult) => 0.78],
        :grow_sb  => [(:subadult => :brooding) => 0.72],
        :stay_sub => [(:subadult => :subadult) => 0.14])

    oct_sp = respond(oct_net,
        :spawn => ctx -> begin
            B_ad = max(ctx.n[:brooding], 0.05)
            nat_para = wild_recruitment * ctx.env.oct_spawn
            stock_active = ctx.env.step_idx <= pulse_quarters ? ctx.env.stock_pulse : 0.0
            stock_equiv = (stock_para_q * stock_active * (hatchery_survival / 0.0045)) / B_ad
            return nat_para + stock_equiv
        end,
        :settle => ctx -> begin
            crowd = ctx.n[:settled] + 0.7 * ctx.n[:subadult] + 0.5 * ctx.n[:brooding] +
                    0.5 * 0.0045 * ctx.n[:paralarva]
            return 0.0045 / (1.0 + (crowd / den_K)^shepherd_beta)
        end,
        :grow_ss => ctx -> begin
            food = (ctx.pool.crab_juv + 0.5 * ctx.pool.native_bivalves) /
                   (25.0 + ctx.pool.crab_juv + 0.5 * ctx.pool.native_bivalves)
            return exp(-0.22 * oct_mort_mult) * (0.72 + 0.28 * food)
        end,
        :grow_sb  => ctx -> exp(-0.18 * oct_mort_mult),
        :stay_sub => ctx -> exp(-0.18 * oct_mort_mult))

    biv_net = ValuedProjectionNet(
        [:spat, :harvestable],
        :biv_recruit => [(:harvestable => :spat) => 0.95],
        :biv_grow    => [(:spat => :harvestable) => 0.62],
        :biv_surv    => [(:harvestable => :harvestable) => 0.86])

    biv_sp = respond(biv_net,
        :biv_recruit => ctx -> 1.0 / (1.0 + ctx.n[:harvestable] / 420.0),
        :biv_grow => ctx -> exp(-0.0024 * ctx.pool.crab_juv - 0.0038 * ctx.pool.crab_adult -
                                 0.025 * nontarget_coupling * ctx.pool.oct_subadult),
        :biv_surv => ctx -> exp(-0.0010 * ctx.pool.crab_juv - 0.0034 * ctx.pool.crab_adult -
                                 0.048 * nontarget_coupling * ctx.pool.oct_adult))

    com = community(
        species(:crab, births(crab_sp, :reproduction);
                occupies = [:crab_juv => [:juvenile => 1.0, :subadult => 0.4],
                            :crab_adult => [:adult => 1.0]],
                reads = [:oct_subadult, :oct_adult]),
        species(:octopus, births(oct_sp, :spawn);
                occupies = [:oct_subadult => [:subadult => 1.0],
                            :oct_adult => [:brooding => 1.0]],
                reads = [:crab_juv, :native_bivalves]),
        species(:bivalves, births(biv_sp, :biv_recruit);
                occupies = [:native_bivalves => [:harvestable => 1.0]],
                reads = [:crab_juv, :crab_adult, :oct_subadult, :oct_adult]))

    n0 = [:crab => [55.0, 42.0, 65.0],
          :octopus => [1200.0, 2.2, 1.8, 1.0],
          :bivalves => [95.0, 220.0]]
    return (community = com, n0 = n0)
end

function make_envs(nyears::Int = 5)
    envs = NamedTuple[]
    k = 0
    for yr in 1:nyears, q in 1:4
        k += 1
        crab_spawn  = q == 1 ? 0.30 : q == 2 ? 1.15 : q == 3 ? 1.65 : 0.80
        oct_spawn   = q == 1 ? 0.55 : q == 2 ? 1.45 : q == 3 ? 1.35 : 0.65
        stock_pulse = (q == 2 || q == 3) ? 1.0 : 0.0
        push!(envs, (; step_idx = k, year = yr, quarter = q, crab_spawn, oct_spawn, stock_pulse))
    end
    return envs
end

const ENVS5 = make_envs(5)
demo = build_octopus_crab_community()
(species = species_names(demo.community), pools = pool_names(demo.community))
```

    (species = [:crab, :octopus, :bivalves], pools = [:crab_juv, :crab_adult, :oct_subadult, :oct_adult, :native_bivalves])

## Shelter-limited overcompensation versus recruitment-limited stocking

First, let us contrast two coastal recruitment regimes over five years
(20 quarters):

1.  **Recruitment-limited coast (`wild_recruitment = 280`, mild
    `shepherd_beta = 1.2`):** wild octopus spawning is depleted, so
    continuous `:octo_blu_stocking` lifts settled predators sharply
    above `:artificial_dens` — whereas a **single-season Year-1 release
    pulse** (`pulse_quarters = 3`, covering the Q2–Q3 stocking window of
    Year 1) decays back toward baseline within ~1.5 years because *O.
    vulgaris* is semelparous.
2.  **Shelter-limited overcompensatory coast (`wild_recruitment = 1150`,
    Roa-Ureta `shepherd_beta = 2.0`, strong non-target diet shift
    `nontarget_coupling = 0.75`):** existing wild settlers already
    saturate rocky/artificial dens, so dumping extra paralarvae triggers
    Shepherd overcompensation (settled density barely exceeds
    `:artificial_dens`), while abundant generalist octopuses graze
    native bivalves!

``` julia
function run_summary(a; kw...)
    m = build_octopus_crab_community(; action = a, kw...)
    sol = project(m.community, m.n0, ENVS5)
    crabs_t = [sum(sol.u[t, 1:3]) for t in axes(sol.u, 1)]
    oct_t   = [sum(sol.u[t, 5:7]) for t in axes(sol.u, 1)]
    biv_t   = [sol.u[t, 9] for t in axes(sol.u, 1)]
    return (; crabs_t, oct_t, biv_t,
            crabs_y5 = mean(crabs_t[17:21]),
            oct_y5 = mean(oct_t[17:21]),
            biv_y5 = mean(biv_t[17:21]))
end

q_axis = (0:20) ./ 4.0
r_dep_base  = run_summary(:no_intervention; wild_recruitment = 280.0, shepherd_beta = 1.2, hatchery_survival = 0.010, nontarget_coupling = 0.15)
r_dep_pulse = run_summary(:octo_blu_stocking; wild_recruitment = 280.0, shepherd_beta = 1.2, hatchery_survival = 0.010, nontarget_coupling = 0.15, pulse_quarters = 3)
r_dep_cont  = run_summary(:octo_blu_stocking; wild_recruitment = 280.0, shepherd_beta = 1.2, hatchery_survival = 0.010, nontarget_coupling = 0.15)
r_dep_int   = run_summary(:integrated_mpa_trapping; wild_recruitment = 280.0, shepherd_beta = 1.2, hatchery_survival = 0.010, nontarget_coupling = 0.15)

r_sh_base = run_summary(:no_intervention; wild_recruitment = 1150.0, shepherd_beta = 2.0, hatchery_survival = 0.008, nontarget_coupling = 0.75)
r_sh_dens = run_summary(:artificial_dens; wild_recruitment = 1150.0, shepherd_beta = 2.0, hatchery_survival = 0.008, nontarget_coupling = 0.75)
r_sh_oct  = run_summary(:octo_blu_stocking; wild_recruitment = 1150.0, shepherd_beta = 2.0, hatchery_survival = 0.008, nontarget_coupling = 0.75)
r_sh_int  = run_summary(:integrated_mpa_trapping; wild_recruitment = 1150.0, shepherd_beta = 2.0, hatchery_survival = 0.008, nontarget_coupling = 0.75)

p1 = plot(q_axis, r_dep_base.oct_t; label = "baseline", ls = :dash, color = :black, lw = 2,
          xlabel = "years", ylabel = "benthic octopuses (ind/ha)",
          title = "Recruitment-limited: semelparous pulse decay")
plot!(p1, q_axis, r_dep_pulse.oct_t; label = "1-yr Octo-Blu pulse", color = "#D55E00", ls = :dashdot, lw = 2.2)
plot!(p1, q_axis, r_dep_cont.oct_t; label = "continuous stocking", color = "#0072B2", ls = :solid, lw = 2.2)

p2 = plot(q_axis, r_sh_base.biv_t; label = "baseline", ls = :dash, color = :black, lw = 2,
          xlabel = "years", ylabel = "harvestable bivalves (kg/ha)",
          title = "Shelter-limited + diet shift: non-target impact")
plot!(p2, q_axis, r_sh_dens.biv_t; label = "artificial dens", color = "#009E73", ls = :dot, lw = 2.2)
plot!(p2, q_axis, r_sh_oct.biv_t; label = "Octo-Blu stocking", color = "#D55E00", ls = :dashdot, lw = 2.2)
plot!(p2, q_axis, r_sh_int.biv_t; label = "integrated MPA+trap", color = "#0072B2", ls = :solid, lw = 2.2)

plot(p1, p2; layout = (1, 2), size = (940, 380), left_margin = 5Plots.mm, bottom_margin = 5Plots.mm)
```

![Two side-by-side five-year time-series line plots with distinct colours and line styles. Left panel shows benthic octopuses: baseline (black dashed) stays low, a Year-1 stocking pulse (orange dot-dashed) peaks in year 1 and decays back to baseline by year 2.5, and continuous stocking (blue solid) stays elevated. Right panel shows harvestable bivalves: artificial dens (green dotted) and Octo-Blu stocking (orange dot-dashed) fall below baseline (black dashed), whereas integrated MPA plus trapping (blue solid) rises cleanly above baseline.](36_octopus_crab_community_files/figure-commonmark/cell-4-output-1.svg)

The left panel illustrates Zaragoza et al.’s (2026) semelparity warning:
a single-year Octo-Blu pulse boosts benthic predators sharply during
Year 1, then decays back to the unstocked trajectory by Year 2.5 because
brooding females die after spawning. The right panel illustrates the
Roa-Ureta (2021) + Baba (2024) trade-off: under high shelter
overcompensation and strong non-target bivalve grazing, elevating
octopus density leaves native shellfish **below** baseline, whereas
`:integrated_mpa_trapping` cuts crab grazing strongly enough to lift
harvestable bivalves cleanly above baseline.

## Multi-attribute food-web trade-offs under parameter uncertainty

We draw 240 community parameter sets spanning wild octopus recruitment,
hatchery paralarval survival, Shepherd exponent, adult crab size refuge,
non-target bivalve coupling, adult crab cannibalism, and coastal larval
influx. Each of the six actions is evaluated on all 240 draws across
three non-monetary ecological attributes:

1.  **Crab suppression (`crab_suppressed`):** avoided Year-5 invasive
    blue-crab density relative to a 160 ind/ha outbreak reference
    (`max(0, 160 - crabs_y5)`, ind/ha);
2.  **Native shellfish conservation (`biv_y5`):** Year-5 harvestable
    native bivalve biomass (kg/ha);
3.  **Welfare & low-disturbance integrity (`welfare_score`):**
    `60 - WELFARE_BURDEN[action]`, penalising intensive hatchery
    aquaculture and high benthic trap effort (Powell et al. 2022).

``` julia
rng = Xoshiro(20261128)
N = 240
draws = map(1:N) do i
    wild_rec = 250.0 + 1000.0 * rand(rng)
    h_surv   = 10.0^(-3.8 + 1.9 * rand(rng))
    s_refuge = 0.35 + 0.55 * rand(rng)
    nt_coup  = 0.10 + 0.78 * rand(rng)
    cann     = 0.008 + 0.028 * rand(rng)
    influx   = 6.0 + 22.0 * rand(rng)
    s_beta   = 1.1 + 1.1 * rand(rng)
    return (; draw = i, wild_recruitment = wild_rec, hatchery_survival = h_surv,
            size_refuge = s_refuge, nontarget_coupling = nt_coup,
            cannibalism = cann, larval_influx = influx, shepherd_beta = s_beta)
end

runs = NamedTuple[]
for d in draws, a in ACTIONS
    r = run_summary(a; wild_recruitment = d.wild_recruitment,
                    hatchery_survival = d.hatchery_survival,
                    size_refuge = d.size_refuge,
                    nontarget_coupling = d.nontarget_coupling,
                    cannibalism = d.cannibalism,
                    larval_influx = d.larval_influx,
                    shepherd_beta = d.shepherd_beta)
    push!(runs, (; draw = d.draw, action = a, replicate = 1,
                   crab_suppressed = max(0.0, 160.0 - r.crabs_y5),
                   biv_y5 = r.biv_y5,
                   oct_y5 = r.oct_y5,
                   welfare_score = 60.0 - WELFARE_BURDEN[a]))
end

tbl = OutcomeTable(runs; outcomes = [:crab_suppressed, :biv_y5, :oct_y5, :welfare_score],
                   parameters = draws, key = :draw)

prob_crab = DecisionProblem(tbl, LinearUtility(:crab_suppressed); baseline = :no_intervention)
prob_biv  = DecisionProblem(tbl, LinearUtility(:biv_y5); baseline = :no_intervention)
prob_wel  = DecisionProblem(tbl, LinearUtility(:welfare_score); baseline = :no_intervention)

# Multi-objective Pareto front across all three ecological attributes
pf = decide([prob_crab, prob_biv, prob_wel], ParetoFront())

# Compare AdditiveUtility vs Keeney-Raiffa MultiplicativeUtility (complementarity k > 0 vs substitute k < 0)
u_crab = LinearUtility(:crab_suppressed; worst = 0.0, best = 160.0)
u_biv  = LinearUtility(:biv_y5; worst = 0.0, best = 850.0)
u_wel  = LinearUtility(:welfare_score; worst = 0.0, best = 60.0)

u_add  = AdditiveUtility(u_crab => 0.29, u_biv => 0.47, u_wel => 0.24)
# Multiplicative utility with k_i summing below 1 (synergistic complementarity: penalises near-zero welfare!)
u_mult = MultiplicativeUtility(u_crab => 0.21, u_biv => 0.35, u_wel => 0.22)

p_add  = DecisionProblem(tbl, u_add; baseline = :no_intervention)
p_mult = DecisionProblem(tbl, u_mult; baseline = :no_intervention)
r_add  = decide(p_add, MaxExpectedUtility())
r_mult = decide(p_mult, MaxExpectedUtility())

println("3-objective Pareto front: ", pf.chosen)
println("AdditiveUtility choice:       ", first_choice(r_add))
println("MultiplicativeUtility choice: ", first_choice(r_mult))

@printf("%-24s %10s %10s %10s %9s %9s %8s\n",
        "action", "E[crab_sup]", "E[biv_y5]", "welfare", "EU(add)", "EU(mult)", "Pareto?")
for (i, a) in enumerate(ACTIONS)
    @printf("%-24s %10.1f %10.1f %10.1f %9.3f %9.3f %8s\n",
            String(a),
            decide(prob_crab, MaxExpectedUtility()).scores[i],
            decide(prob_biv, MaxExpectedUtility()).scores[i],
            decide(prob_wel, MaxExpectedUtility()).scores[i],
            r_add.scores[i], r_mult.scores[i],
            a in pf.chosen ? "yes" : "no")
end
```

    3-objective Pareto front: [:no_intervention, :native_mpa_protection, :targeted_trapping, :integrated_mpa_trapping]
    AdditiveUtility choice:       integrated_mpa_trapping
    MultiplicativeUtility choice: native_mpa_protection
    action                   E[crab_sup]  E[biv_y5]    welfare   EU(add)  EU(mult)  Pareto?
    no_intervention                49.0      207.9       60.0     0.444     0.412      yes
    native_mpa_protection          67.0      282.4       48.0     0.470     0.431      yes
    artificial_dens                55.6      226.3       44.0     0.402     0.364       no
    octo_blu_stocking              57.7      232.1       12.0     0.281     0.232       no
    targeted_trapping              68.7      357.8       26.0     0.426     0.372      yes
    integrated_mpa_trapping       111.2      499.2        2.0     0.486     0.393      yes

``` julia
ec = decide(prob_crab, MaxExpectedUtility()).scores
eb = decide(prob_biv, MaxExpectedUtility()).scores
in_pf = [a in pf.chosen for a in ACTIONS]

# Compare food-web trade-off under low vs high non-target coupling
lo_nt = findall(d -> d.nontarget_coupling <= 0.35, draws)
hi_nt = findall(d -> d.nontarget_coupling >= 0.60, draws)

p_pf = scatter(ec[.!in_pf], eb[.!in_pf]; color = "#777777", ms = 7, label = "Pareto-dominated",
               xlabel = "expected crab suppression (ind/ha avoided)",
               ylabel = "expected harvestable bivalves (kg/ha)",
               title = "Food-web trade-off across 6 interventions",
               legend = :topleft)
scatter!(p_pf, ec[in_pf], eb[in_pf]; color = "#0072B2", ms = 9, marker = :diamond,
         label = "3-objective Pareto front")
for (i, a) in enumerate(ACTIONS)
    annotate!(p_pf, ec[i], eb[i] + 18, text(String(a), 7, :center))
end

biv_lo = [mean(prob_biv.payoff.Q[i, lo_nt]) for i in eachindex(ACTIONS)]
biv_hi = [mean(prob_biv.payoff.Q[i, hi_nt]) for i in eachindex(ACTIONS)]
p_shift = plot(; xticks = (1:length(ACTIONS), String.(ACTIONS)), xrotation = 22,
               ylabel = "Year-5 bivalves (kg/ha)",
               title = "Effect of octopus non-target diet shift", legend = :topleft)
bar!(p_shift, (1:length(ACTIONS)) .- 0.18, biv_lo; bar_width = 0.34, color = "#0072B2",
     label = "low non-target (≤ 0.35)")
bar!(p_shift, (1:length(ACTIONS)) .+ 0.18, biv_hi; bar_width = 0.34, color = "#D55E00",
     label = "high non-target (≥ 0.60)")

plot(p_pf, p_shift; layout = (1, 2), size = (960, 400), left_margin = 5Plots.mm,
     bottom_margin = 9Plots.mm)
```

![Two side-by-side plots. Left panel is a scatter plot of expected crab suppression against expected harvestable bivalves showing four Pareto-efficient actions as blue diamonds (no_intervention, native_mpa_protection, targeted_trapping, integrated_mpa_trapping) and two dominated actions (artificial_dens, octo_blu_stocking) as grey circles. Right panel is a paired bar chart comparing Year-5 bivalve biomass under low (&lt;= 0.35, blue left bars) and high (&gt;= 0.60, orange right bars) non-target coupling, showing sharp bivalve losses for octopus-only interventions under high non-target coupling.](36_octopus_crab_community_files/figure-commonmark/cell-6-output-1.svg)

Notice how starkly `:octo_blu_stocking` and `:artificial_dens` respond
to the `nontarget_coupling` diet shift: when mature octopuses switch
substantially onto native bivalves (right panel, orange right-hand
bars), octopus-only enhancement loses native shellfish biomass relative
to `:targeted_trapping` and `:integrated_mpa_trapping`.

## Deep uncertainty over food-web couplings (`CredalSet` and `SmoothAmbiguity`)

Because no Mediterranean field study measures both the size-refuge
threshold and the non-target shellfish predation rate simultaneously, we
construct a `CredalSet` spanning three contrasting food-web beliefs
(crab-specialist / low refuge; neutral; generalist bivalve-grazer /
strong refuge) on the multi-attribute `AdditiveUtility` payoff table:

``` julia
w_spec = [exp(-3.5 * d.nontarget_coupling - 2.5 * d.size_refuge + 1.2 * log10(d.hatchery_survival)) for d in draws]
w_spec ./= sum(w_spec)
w_unif = fill(1.0 / N, N)
w_gen  = [exp(3.5 * d.nontarget_coupling + 2.5 * d.size_refuge + 30.0 * d.cannibalism) for d in draws]
w_gen ./= sum(w_gen)

credal_com = DecisionProblem(p_add.payoff, CredalSet(state_labels(p_add), [w_spec, w_unif, w_gen]);
                             baseline = :no_intervention)

r_eadm = decide(credal_com, EAdmissible())
r_gmm  = decide(credal_com, GammaMaximin())
r_sa   = decide(credal_com, DecisionRule(SmoothAmbiguity(4.0)))

println("E-Admissible actions:            ", r_eadm.chosen)
println("GammaMaximin choice:             ", r_gmm.chosen)
println("SmoothAmbiguity (α = 4) choice:  ", r_sa.chosen)
```

    E-Admissible actions:            [:integrated_mpa_trapping]
    GammaMaximin choice:             [:integrated_mpa_trapping]
    SmoothAmbiguity (α = 4) choice:  [:integrated_mpa_trapping]

## Seasonal adaptive management and the value of probing

Finally, we condense the 240 draws into four ecological food-web
hypotheses crossing **coastal crab larval influx** (`low_influx`
vs. `high_influx`) with **non-target diet shift** (`crab_specialist`
vs. `bivalve_grazer`), and solve a 4-season `adaptive_management`
problem (`discount = 0.92`). Deploying `:artificial_dens` or
`:octo_blu_stocking` with paired den-midden and quadrat surveys reveals
the food-web hypothesis with higher accuracy than passive observation
(`:no_intervention` reveals nothing), allowing us to quantify the
**value of probing** (`active - passive`) alongside the total adaptive
gain:

``` julia
inf_med = median([d.larval_influx for d in draws])
nt_med  = median([d.nontarget_coupling for d in draws])
hyps = [:low_spec, :low_gen, :high_spec, :high_gen]
h_of(d) = d.larval_influx <= inf_med ?
          (d.nontarget_coupling <= nt_med ? :low_spec : :low_gen) :
          (d.nontarget_coupling <= nt_med ? :high_spec : :high_gen)

h_vec = [h_of(d) for d in draws]
Q_h = zeros(length(ACTIONS), 4)
p_h = zeros(4)
for (j, h) in enumerate(hyps)
    idx = findall(==(h), h_vec)
    p_h[j] = length(idx) / N
    for i in eachindex(ACTIONS)
        Q_h[i, j] = mean(p_add.payoff.Q[i, idx])
    end
end
am_prob = DecisionProblem(PayoffTable(ACTIONS, hyps, Q_h), p_h; baseline = :no_intervention)

# Probing experiment when deploying dens / stocking (observes den settlement + midden crab share)
L_probe = [0.78 0.12 0.08 0.02;
           0.12 0.76 0.02 0.10;
           0.08 0.02 0.78 0.12;
           0.02 0.10 0.12 0.76]
# Weak passive signal when only trapping or protecting without reef-midden monitoring
L_weak  = [0.46 0.24 0.20 0.10;
           0.24 0.46 0.10 0.20;
           0.20 0.10 0.46 0.24;
           0.10 0.20 0.24 0.46]

e_probe = Experiment(L_probe; signals = [:z_ls, :z_lg, :z_hs, :z_hg], states = hyps)
e_weak  = Experiment(L_weak;  signals = [:z_ls, :z_lg, :z_hs, :z_hg], states = hyps)

am = adaptive_management(am_prob,
                         [:native_mpa_protection => e_weak,
                          :artificial_dens => e_probe,
                          :octo_blu_stocking => e_probe,
                          :targeted_trapping => e_probe,
                          :integrated_mpa_trapping => e_weak];
                         horizon = 4, discount = 0.92)

@printf("No learning:       %.4f\n", am.no_learning)
@printf("Passive adaptive:  %.4f  (+%.4f)\n", am.passive, am.passive - am.no_learning)
@printf("Active adaptive:   %.4f  (+%.4f; value of probing = %.4f)\n",
        am.active, am.active - am.no_learning, am.active - am.passive)
@printf("Perfect info:      %.4f  (+%.4f)\n", am.perfect, am.perfect - am.no_learning)
```

    No learning:       1.7213
    Passive adaptive:  1.7214  (+0.0001)
    Active adaptive:   1.7214  (+0.0001; value of probing = 0.0000)
    Perfect info:      1.7264  (+0.0051)

``` julia
p_cred = plot(; xticks = (1:length(ACTIONS), String.(ACTIONS)), xrotation = 22,
              ylabel = "expected additive utility",
              title = "Multi-attribute utility across food-web priors", legend = :topleft)
bar!(p_cred, (1:length(ACTIONS)) .- 0.22, p_add.payoff.Q * w_spec; bar_width = 0.20,
     color = "#009E73", label = "crab specialist")
bar!(p_cred, (1:length(ACTIONS)), p_add.payoff.Q * w_unif; bar_width = 0.20,
     color = "#0072B2", label = "neutral")
bar!(p_cred, (1:length(ACTIONS)) .+ 0.22, p_add.payoff.Q * w_gen; bar_width = 0.20,
     color = "#D55E00", label = "generalist + refuge")

p_am = bar(["No learning", "Passive AM", "Active AM", "Perfect info"],
           [am.no_learning, am.passive, am.active, am.perfect];
           color = ["#999999", "#0072B2", "#E69F00", "#009E73"], legend = false,
           ylabel = "4-season discounted utility",
           title = "Adaptive learning & probing value",
           ylims = (minimum([am.no_learning]) * 0.92, am.perfect * 1.04))

plot(p_cred, p_am; layout = (1, 2), size = (960, 390), left_margin = 5Plots.mm,
     bottom_margin = 9Plots.mm)
```

![Two side-by-side bar charts. Left panel shows grouped bars of expected additive utility for each of the six interventions under crab-specialist (green), neutral (blue), and generalist-plus-refuge (orange) priors, with integrated_mpa_trapping highest under all three priors. Right panel shows 4-season discounted utility for no learning, passive adaptive management, active adaptive management, and perfect information, all tightly clustered between 1.7213 and 1.7264.](36_octopus_crab_community_files/figure-commonmark/cell-9-output-1.svg)

## Illustrative management takeaways

Because the quarterly vital rates, pool exponents, and welfare weights
above are illustrative, these findings are model-based structural
hypotheses rather than site-specific management prescriptions:

1.  **Semelparity + Shepherd overcompensation limit one-off stocking:**
    unless wild *O. vulgaris* recruitment is depleted, shelter crowding
    caps settled predator density regardless of how many paralarvae are
    released, and a one-season Year-1 release pulse dissipates back
    toward baseline by Year 2.5.
2.  **Non-target predation and welfare trade-offs split additive
    vs. multiplicative preferences:** elevating generalist octopuses can
    reduce native bivalves when adult octopuses shift diets above ~11 cm
    ML, leaving both `:artificial_dens` and `:octo_blu_stocking`
    strictly Pareto-dominated on
    `(crab_suppression, bivalves, welfare_score)`. Among the four
    non-dominated actions, `AdditiveUtility` selects
    :integrated_mpa_trapping (0.486), whereas Keeney–Raiffa
    `MultiplicativeUtility` penalises its lower welfare/effort score and
    reverses to :native_mpa_protection (0.431 vs. 0.393).
3.  **Adaptive probing only pays off when learning can flip the
    preferred action:** under additive utility, :integrated_mpa_trapping
    is the unique E-admissible, $\Gamma$-maximin, and smooth-ambiguity
    choice across the entire `CredalSet`, so passive adaptive management
    adds only a tiny gain (+0.0001 vs. +0.0051 for perfect information)
    and deliberate probing with lower-performing `:artificial_dens` or
    `:octo_blu_stocking` carries zero probing value
    (`active - passive =` 0.0000).

## References

- Arechavala-Lopez, P., Minguito-Frutos, M., Follana-Berná, G., &
  Palmer, M. (2019). Common octopus settled in human-altered
  Mediterranean coastal waters: from individual home range to population
  dynamics. *ICES Journal of Marine Science*, 76(2), 585–597.
  <https://doi.org/10.1093/icesjms/fsy014>
- Falco, S., et al. (2025). Predation by native Mediterranean species on
  the invasive blue crab: experimental evidence from the common octopus
  and the loggerhead sea turtle. *Animals*, 15(24), 3566.
  <https://doi.org/10.3390/ani15243566>
- Fernández, R., et al. (2025). First records of wild octopus (*Octopus
  vulgaris*) preying on adult invasive blue crabs (*Callinectes
  sapidus*). *Ecology and Evolution*, 15(2), e70989.
  <https://doi.org/10.1002/ece3.70989>
- Grosholz, T., Ashton, G., Bradley, M., Brown, C., Ceballos-Osuna, L.,
  & Chang, A. (2021). Stage-specific overcompensation, the hydra effect,
  and the failure to eradicate an invasive predator. *Proceedings of the
  National Academy of Sciences*, 118(12), e2021491118.
  <https://doi.org/10.1073/pnas.2021491118>
- Marchessaux, G., Gjoni, V., & Sarà, G. (2023). Environmental drivers
  of size-based population structure, sexual maturity and fecundity: a
  study of the invasive blue crab *Callinectes sapidus* (Rathbun, 1896)
  in the Mediterranean Sea. *PLOS ONE*, 18(8), e0289611.
  <https://doi.org/10.1371/journal.pone.0289611>
- Powell, A. L. (2022). Octopus aquaculture: welfare practices and
  challenges. *The Canadian Veterinary Journal*, 63(10), 1072–1074.
  PMCID: PMC9484201.
- Roa-Ureta, R. H., Fernández-Rueda, M. P., Acuña, J. L., Rivera, A.,
  González-Gil, R., & García-Flórez, L. (2021). Estimation of the
  spawning stock and recruitment relationship of *Octopus vulgaris* in
  Asturias (Bay of Biscay) with generalized depletion models:
  implications for the applicability of MSY. *ICES Journal of Marine
  Science*, 78(6), 2256–2270. <https://doi.org/10.1093/icesjms/fsab113>
- *Additional cited studies pending full DOI verification*: Baba et
  al. (2024), Livore et al. (2025), Noè et al. (2018), and Zaragoza et
  al. (2026).
