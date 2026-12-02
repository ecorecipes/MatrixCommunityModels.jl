# A community under management: a model built from named parameters, projected with interventions
# on its state (removal, supplementation), its parameters or its environments, and read off as named
# outcomes. Nothing here depends on a decision package: the weak-dependency extension
# ext/MatrixCommunityModelsDecisionAnalysisExt.jl gives DecisionAnalysis.jl's adapter verbs methods
# for these types, and they are all it needs.
#
# An action is plain data, a named tuple, read by `_action` below. Removal follows the removal press
# of `MCMState` (resilience.jl): it acts on the state after a step, newborns included.

const _ACTION_FIELDS = (:remove, :take, :add, :parameters, :environment, :steps)

"""
    ManagedCommunity(build; parameters = (;), action = (;), outcomes = final abundances,
                     demographic = false)
    ManagedCommunity(community, n0, envs; kwargs...)
    ManagedCommunity(m::ManagedCommunity; parameters, action, outcomes, demographic)

A closed community with named parameters, a management action and named outcomes: what a decision
analysis needs of a model. [`project`](@ref)`(m; rng)` runs it and returns a [`ManagedTrajectory`](@ref).

**Parameters.** `build(θ)` takes a named tuple of parameter values and returns the model at those
values as a named tuple with `community`, `n0` and `envs` (further fields are ignored), which is what
the model functions of this package return or nearly so, for example

    θ -> (m = predator_prey(merge(BARRAQUAND_GIMENEZ_2019, (adult_survival = (prey = θ.prey_survival,
                                                                             predator = 0.7),)));
          (community = m.community, n0 = m.n0, envs = fill(nothing, 20)))

So the mapping from names to vital rates or matrix entries is `build` itself, written once and in the
open. `parameters` holds the values in force; names that `build` does not read are ignored by it.
`build` is called once for every projection, so keep it cheap or memoise it.

The second form is for a community whose responses read their rates from the environment (`ctx.env`,
as the Verde River fish and the ducks do): the parameters are merged into the environment of every
step, which must then be a named tuple.

**Actions.** `action` is a named tuple with any of the fields below; `(;)` or `nothing` is no
intervention.

- `remove = target => fraction`: remove that fraction of the target after each step, as harvesting
  or culling would. A target is a species (`:prey`) or `(species, stages)` with a stage or group
  name as understood by [`stage_total`](@ref), or a vector of them (`(:prey, :adult)`). Several
  removals are a vector of pairs.
- `take = target => number`: remove that number of individuals from the target after each step, or
  all of them if there are fewer, spread over the target's states in proportion to their numbers.
- `add = target => number`: add that number to the target after each step (supplementation, a
  release). A target with several states needs a vector, one number per state.
- `parameters = (; name = value, ...)`: replace parameter values; a function is applied to the value
  in force, as in `(; fecundity = x -> 0.8x)`. This is the place for an intervention that changes a
  vital rate.
- `environment = (t, env) -> env′`: replace the environment of step `t`, for an intervention that
  acts through it (a designed flow, a bag limit).
- `steps`: the steps after which `remove`, `take` and `add` apply (default: every step).

Interventions on the state happen at the census that ends a step, on the state that
[`advance`](@ref) returned, in the order `remove`, `take`, `add`; what was removed and added is
recorded by state and time in the result.

**Outcomes.** `outcomes(run)` receives the [`ManagedTrajectory`](@ref) and returns a named tuple of
numbers, for example `run -> (; prey = abundance(run.trajectory, :prey)[end], harvested =
sum(run.removed))`. The default is the final abundance of each species, by name.

**Chance.** With `demographic = true` the projection has demographic stochasticity (see
[`project`](@ref)) and needs `rng`; `remove` then takes each individual with the given probability
and `take` draws individuals without replacement. `rng` itself only seeds other generators: its
first draw seeds the one used by the interventions, and one further draw seeds the generator of each
step. These draws are made whatever the action, so two actions projected with generators in the same
state meet the same chance: every step starts from the same seed under both, and the species that are
stepped before the first one whose state differs draw the same numbers.

The third form copies a problem with some fields replaced. The type is immutable.
"""
struct ManagedCommunity{B, O}
    build::B
    parameters::NamedTuple
    action::NamedTuple
    outcomes::O
    demographic::Bool
end

function ManagedCommunity(
        build; parameters = (;), action = (;), outcomes = _final_abundances,
        demographic::Bool = false
    )
    return ManagedCommunity(build, _named(parameters, "parameters"), _action(action), outcomes, demographic)
end

function ManagedCommunity(c::OpenCommunity, n0, envs; kwargs...)
    return ManagedCommunity(_EnvironmentParameters(c, n0, collect(Any, envs)); kwargs...)
end

function ManagedCommunity(
        m::ManagedCommunity; parameters = m.parameters, action = m.action, outcomes = m.outcomes,
        demographic::Bool = m.demographic
    )
    return ManagedCommunity(m.build; parameters, action, outcomes, demographic)
end

Base.show(io::IO, m::ManagedCommunity) =
    print(
    io, "ManagedCommunity(", length(m.parameters), " parameters set; action ",
    isempty(m.action) ? "none" : join(keys(m.action), ", "), m.demographic ? "; demographic" : "", ")"
)

# the `build` of a community whose parameters are read from the environment
struct _EnvironmentParameters
    community::OpenCommunity
    n0::Any
    envs::Vector{Any}
end
function (b::_EnvironmentParameters)(θ::NamedTuple)
    isempty(θ) && return (community = b.community, n0 = b.n0, envs = b.envs)
    all(env -> env isa NamedTuple, b.envs) || throw(
        ArgumentError(
            "parameters $(keys(θ)) are merged into the environment of every step, which must then be a named tuple; " *
                "give `ManagedCommunity` a `build` function instead"
        )
    )
    return (community = b.community, n0 = b.n0, envs = Any[merge(env, θ) for env in b.envs])
end

_named(x::NamedTuple, what) = x
_named(::Nothing, what) = (;)
_named(x, what) = throw(ArgumentError("$what must be a named tuple, got $(typeof(x))"))

# An action checked for its field names; the targets are checked against the community when it is projected.
function _action(a)
    action = _named(a, "an action")
    for k in keys(action)
        k in _ACTION_FIELDS ||
            throw(ArgumentError("unknown field :$k in an action; the fields are $(join(_ACTION_FIELDS, ", "))"))
    end
    haskey(action, :parameters) && _named(action.parameters, "the `parameters` of an action")
    return action
end

_final_abundances(run) = NamedTuple{Tuple(run.trajectory.community.names)}(
    Tuple(sum(run.trajectory.u[end, run.trajectory.community.layout[sp]]) for sp in run.trajectory.community.names)
)

"""
    ManagedTrajectory

Result of [`project`](@ref) on a [`ManagedCommunity`](@ref): `trajectory`, the
[`CommunityTrajectory`](@ref) (states after the interventions of each census); `removed` and `added`,
matrices laid out as `trajectory.u`, with in row `t + 1` what the action removed from and added to each
state at time `t` (row 1, the start, is zero); and `problem`, the `ManagedCommunity` that was run.
`run.trajectory.community.layout[species]` gives the columns of a species.
"""
struct ManagedTrajectory{M <: ManagedCommunity}
    trajectory::CommunityTrajectory
    removed::Matrix{Float64}
    added::Matrix{Float64}
    problem::M
end

Base.show(io::IO, run::ManagedTrajectory) =
    print(
    io, "ManagedTrajectory(", length(run.trajectory.t) - 1, " steps, ", size(run.trajectory.u, 2),
    " states; removed ", sum(run.removed), ", added ", sum(run.added), ")"
)

# the parameters in force under an action: its `parameters` replace values, a function acting on the value in force
function _acted_parameters(m::ManagedCommunity)
    haskey(m.action, :parameters) || return m.parameters
    θ = m.parameters
    for (name, v) in pairs(m.action.parameters)
        if v isa Function
            haskey(θ, name) || throw(
                ArgumentError(
                    "the action changes parameter :$name by a function, and the problem has no value for it"
                )
            )
            v = v(θ[name])
        end
        θ = merge(θ, NamedTuple{(name,)}((v,)))
    end
    return θ
end

# the columns of the state that a target names: a species, or (species, stage or stages)
function _target(c::OpenCommunity, target)
    sp, stages = target isa Symbol ? (target, nothing) :
        target isa Tuple{Symbol, Any} ? target :
        throw(ArgumentError("a target is a species or (species, stages), got $(repr(target))"))
    sp in c.names || throw(ArgumentError("the community has no species :$sp; it has $(c.names)"))
    block = c.layout[sp]
    stages === nothing && return collect(block)
    groups = c.system[sp].groups
    idx = Int[]
    for s in (stages isa Symbol ? (stages,) : stages)
        haskey(groups, s) || throw(ArgumentError("species :$sp has no stage or group :$s"))
        append!(idx, groups[s])
    end
    return collect(block)[unique(idx)]
end

_listed(x::Pair) = (x,)
_listed(x) = x
_interventions(c, action, field) =
    haskey(action, field) ? [(_target(c, target), amount) for (target, amount) in _listed(action[field])] : []

function _check_interventions(removals, takes, adds, demographic)
    for (_, f) in removals
        f isa Real && 0 <= f <= 1 || throw(ArgumentError("`remove` takes a fraction between 0 and 1, got $(repr(f))"))
    end
    for (_, k) in takes
        k isa Real && k >= 0 || throw(ArgumentError("`take` takes a non-negative number, got $(repr(k))"))
        demographic && !isinteger(k) &&
            throw(ArgumentError("with demographic stochasticity `take` needs a whole number, got $k"))
    end
    for (idx, k) in adds
        k isa Real || (k isa AbstractVector{<:Real} && length(k) == length(idx)) || throw(
            ArgumentError(
                "`add` takes a number, or one number for each of the $(length(idx)) states of its target"
            )
        )
        k isa Real && length(idx) != 1 && throw(
            ArgumentError(
                "the target of `add` has $(length(idx)) states: give one number for each"
            )
        )
        all(>=(0), k) || throw(ArgumentError("`add` takes non-negative numbers, got $(repr(k))"))
        demographic && !all(isinteger, k) &&
            throw(ArgumentError("with demographic stochasticity `add` needs whole numbers, got $(repr(k))"))
    end
    return nothing
end

# Apply the interventions of one census to the state `n`, recording them in `removed` and `added` (views of a row).
function _intervene!(n, removed, added, removals, takes, adds, rng)
    for (idx, f) in removals, i in idx
        x = rng === nothing ? f * n[i] : Float64(StructuredPopulationCore.rand_binomial(rng, round(Int, n[i]), f))
        n[i] -= x
        removed[i] += x
    end
    for (idx, k) in takes
        total = sum(view(n, idx))
        total > 0 || continue
        if k >= total || length(idx) == 1            # all of them, or a number from a single state: no rounding
            for i in idx
                x = k >= total ? n[i] : Float64(k)
                n[i] -= x
                removed[i] += x
            end
        elseif rng === nothing                       # in proportion to the numbers in each state
            for i in idx
                x = k / total * n[i]
                n[i] -= x
                removed[i] += x
            end
        else                                         # whole individuals from several states, without replacement
            left = total
            for _ in 1:round(Int, k)
                u, i = rand(rng) * left, first(idx)
                for j in idx
                    n[j] > 0 || continue
                    i = j
                    u -= n[j]
                    u < 0 && break
                end
                n[i] -= 1
                removed[i] += 1
                left -= 1
            end
        end
    end
    for (idx, k) in adds, (j, i) in enumerate(idx)
        x = k isa Real ? k : k[j]
        n[i] += x
        added[i] += x
    end
    return n
end

"""
    project(m::ManagedCommunity; rng = nothing)

Project a [`ManagedCommunity`](@ref): build the model at its parameters (with the action's changes to
them), then for each environment in turn [`advance`](@ref) the community one step and apply the
action's interventions to the state. Returns a [`ManagedTrajectory`](@ref).

With `m.demographic` the steps have demographic stochasticity and `rng` is required; each step
draws from a generator of its own, seeded from `rng` (see [`ManagedCommunity`](@ref)), so the run
is not the one `project(community, n0, envs; rng)` would give from the same generator. Otherwise
`rng` is not used, the projection is deterministic, and without interventions on the state it is
`project(community, n0, envs)`, step for step.
"""
function project(m::ManagedCommunity; rng = nothing)
    m.demographic && rng === nothing && throw(ArgumentError("a problem with demographic = true needs an rng"))
    model = m.build(_acted_parameters(m))
    model isa NamedTuple && haskey(model, :community) && haskey(model, :n0) && haskey(model, :envs) ||
        throw(ArgumentError("`build` must return a named tuple with `community`, `n0` and `envs`"))
    c = model.community
    c isa OpenCommunity || throw(ArgumentError("`build` must return an `OpenCommunity` as `community`"))
    action = m.action
    removals, takes, adds = (_interventions(c, action, f) for f in (:remove, :take, :add))
    _check_interventions(removals, takes, adds, m.demographic)
    T = length(model.envs)
    steps = haskey(action, :steps) ? action.steps : 1:T
    # `rng` only seeds other generators: one for the interventions, drawn first and always, then one for each
    # step, so that the demographic draws of a step do not depend on how many numbers were drawn before it
    action_rng = m.demographic ? Random.Xoshiro(rand(rng, UInt64)) : nothing
    n = state_vector(c, model.n0)
    u = zeros(Float64, T + 1, length(c))
    pools = fill(NaN, T + 1, length(c.ports))
    vectors = Dict{Symbol, Matrix{Float64}}()
    removed, added = zero(u), zero(u)
    u[1, :] = n
    for (t, env) in enumerate(model.envs)
        haskey(action, :environment) && (env = action.environment(t, env))
        _log_pools!(pools, vectors, t, c.ports, pool_totals(c, n, env))
        n = advance(c, n, env; rng = m.demographic ? Random.Xoshiro(rand(rng, UInt64)) : nothing)
        t in steps && _intervene!(n, view(removed, t + 1, :), view(added, t + 1, :), removals, takes, adds, action_rng)
        u[t + 1, :] = n
    end
    return ManagedTrajectory(CommunityTrajectory(collect(0:T), u, pools, c, vectors), removed, added, m)
end

# ---------------------------------------------------------------------------
# Bridge 5: Explicit decision-port, provenance ledger & finite-horizon rollout
# interface (unified with CategoricalPopulationDynamics.ManagedOpenCommunity)
# ---------------------------------------------------------------------------

function _build_community_snapshot(mc::ManagedCommunity)
    model = mc.build(_acted_parameters(mc))
    model isa NamedTuple && haskey(model, :community) && haskey(model, :n0) && haskey(model, :envs) ||
        throw(ArgumentError("`build` must return a named tuple with `community`, `n0` and `envs`"))
    model.community isa OpenCommunity ||
        throw(ArgumentError("`build` must return an `OpenCommunity` as `community`"))
    return model
end

function _parse_target_spec(c::OpenCommunity, target)
    _target(c, target) # validate species and stages
    if target isa Symbol
        return target, Symbol[]
    else
        sp, stages = target
        st_vec = stages isa Symbol ? Symbol[stages] : Symbol[Symbol(s) for s in stages]
        return sp, st_vec
    end
end

function _unique_port_name(base::Symbol, seen::Set{Symbol})
    if !(base in seen)
        push!(seen, base)
        return base
    end
    k = 2
    cand = Symbol(base, :_, k)
    while cand in seen
        k += 1
        cand = Symbol(base, :_, k)
    end
    push!(seen, cand)
    return cand
end

"""
    management_ports(mc::ManagedCommunity) -> Vector{ManagementPort}

Expose the management interventions of `mc` as typed `ManagementPort`s matching the
`CategoricalPopulationDynamics.ManagedOpenCommunity` Bridge 5 interface.

- When `mc.action` is empty (`(;)`), returns one `:remove` port per species in the built
  community (`:remove_<species>`).
- When `mc.action` specifies `remove`, `take`, `add`, `parameters`, or `environment`,
  returns the corresponding typed `ManagementPort`s (`:remove`, `:harvest`, `:custom`,
  `:press`) with validated target species and stages.
"""
function management_ports(mc::ManagedCommunity)
    model = _build_community_snapshot(mc)
    c = model.community
    ports = ManagementPort[]
    seen = Set{Symbol}()

    if isempty(mc.action)
        for sp in c.names
            pname = _unique_port_name(Symbol(:remove_, sp), seen)
            push!(ports, ManagementPort(pname, :remove, sp))
        end
        return ports
    end

    if haskey(mc.action, :remove)
        for (target, _) in _listed(mc.action.remove)
            sp, st = _parse_target_spec(c, target)
            suffix = isempty(st) ? sp : Symbol(sp, :_, join(st, :_))
            pname = _unique_port_name(Symbol(:remove_, suffix), seen)
            push!(ports, ManagementPort(pname, :remove, sp; target_stages = st))
        end
    end
    if haskey(mc.action, :take)
        for (target, _) in _listed(mc.action.take)
            sp, st = _parse_target_spec(c, target)
            suffix = isempty(st) ? sp : Symbol(sp, :_, join(st, :_))
            pname = _unique_port_name(Symbol(:take_, suffix), seen)
            take_apply = function (u_sub::AbstractVector{<:Real}, quota::Real)
                k = Float64(quota)
                k >= 0.0 || throw(ArgumentError("take quota must be nonnegative, got $quota"))
                tot = sum(u_sub)
                tot <= 0.0 && return Float64.(u_sub)
                k >= tot && return zeros(Float64, length(u_sub))
                return (1.0 - k / tot) .* Float64.(u_sub)
            end
            push!(ports, ManagementPort(pname, :harvest, sp, st, take_apply))
        end
    end
    if haskey(mc.action, :add)
        for (target, _) in _listed(mc.action.add)
            sp, st = _parse_target_spec(c, target)
            suffix = isempty(st) ? sp : Symbol(sp, :_, join(st, :_))
            pname = _unique_port_name(Symbol(:add_, suffix), seen)
            add_apply = function (u_sub::AbstractVector{<:Real}, amount)
                if amount isa Real
                    amount >= 0 || throw(ArgumentError("add amount must be nonnegative, got $amount"))
                    return Float64.(u_sub) .+ Float64(amount)
                else
                    all(>=(0), amount) || throw(ArgumentError("add amounts must be nonnegative"))
                    return Float64.(u_sub) .+ Float64.(amount)
                end
            end
            push!(ports, ManagementPort(pname, :custom, sp, st, add_apply))
        end
    end
    if haskey(mc.action, :parameters)
        pname = _unique_port_name(:parameters, seen)
        push!(ports, ManagementPort(pname, :press, first(c.names), Symbol[], (u, _) -> Float64.(u)))
    end
    if haskey(mc.action, :environment)
        pname = _unique_port_name(:environment, seen)
        push!(ports, ManagementPort(pname, :custom, first(c.names), Symbol[], (u, _) -> Float64.(u)))
    end
    if isempty(ports)
        # e.g. action only sets `steps`
        for sp in c.names
            pname = _unique_port_name(Symbol(:remove_, sp), seen)
            push!(ports, ManagementPort(pname, :remove, sp))
        end
    end
    return ports
end

"""
    indicator_ports(mc::ManagedCommunity) -> Vector{IndicatorPort}

Expose the ecological outcomes of `mc` as typed `IndicatorPort`s matching the
`CategoricalPopulationDynamics.ManagedOpenCommunity` Bridge 5 interface.

- For the default `_final_abundances` outcome function, returns one `IndicatorPort` per
  species in the built community.
- For custom outcome functions returning a `NamedTuple`, inspects the outcome keys and
  exposes one `IndicatorPort` per named indicator.
"""
function indicator_ports(mc::ManagedCommunity)
    model = _build_community_snapshot(mc)
    c = model.community

    if mc.outcomes === _final_abundances
        return IndicatorPort[
            IndicatorPort(sp, sp, snap -> snap isa ManagedTrajectory ? mc.outcomes(snap)[sp] : sum(snap.species_state))
                for sp in c.names
        ]
    end

    # Lightweight zero-dynamics probe of custom outcome keys (safe even for demographic = true)
    T = length(model.envs)
    u0_vec = state_vector(c, model.n0)
    u_probe = repeat(permutedims(u0_vec), T + 1, 1)
    pools_probe = fill(NaN, T + 1, length(c.ports))
    probe_run = ManagedTrajectory(
        CommunityTrajectory(collect(0:T), u_probe, pools_probe, c),
        zeros(Float64, T + 1, length(c)),
        zeros(Float64, T + 1, length(c)),
        mc,
    )
    probe_out = try
        mc.outcomes(probe_run)
    catch
        nothing
    end

    if probe_out isa NamedTuple && !isempty(probe_out)
        ports = IndicatorPort[]
        for k in keys(probe_out)
            sp = (k in c.names) ? k : :community
            measure = snap -> snap isa ManagedTrajectory ? mc.outcomes(snap)[k] :
                (k in c.names ? sum(snap.species_state) : sum(snap.state))
            push!(ports, IndicatorPort(k, sp, measure))
        end
        return ports
    end

    return IndicatorPort[
        IndicatorPort(sp, sp, snap -> sum(snap.species_state))
            for sp in c.names
    ]
end

"""
    derivation_ledger(mc::ManagedCommunity; name = :managed_community) -> ResilienceCore.ModelLedger

Build a `ResilienceCore.ModelLedger` capturing the compositional provenance of the
underlying `OpenCommunity` together with `mc`'s parameters, management ports, indicator
ports, and horizon.
"""
function derivation_ledger(mc::ManagedCommunity; name::Symbol = :managed_community)
    model = _build_community_snapshot(mc)
    c = model.community
    base_ledger = CategoricalPopulationDynamics.derivation_ledger(c; name = name)
    mports = management_ports(mc)
    iports = indicator_ports(mc)
    witness = Dict{Symbol, Any}(
        :parameters => mc.parameters,
        :action_fields => Symbol[k for k in keys(mc.action)],
        :management_ports => Symbol[p.name for p in mports],
        :indicator_ports => Symbol[p.name for p in iports],
        :demographic => mc.demographic,
        :horizon => length(model.envs),
    )
    ev = ResilienceCore.DerivationEvent(
        :intervene, name;
        inputs = Symbol[k for k in keys(mc.parameters)],
        witness = witness,
        verification = :checked_runtime,
        note = "ManagedCommunity over $(length(c.names)) species ($(length(mports)) management port(s), $(length(iports)) indicator port(s), horizon=$(length(model.envs)))"
    )
    out = ResilienceCore.record_event(base_ledger, ev)
    meta = copy(out.metadata)
    meta[:type] = :ManagedCommunity
    meta[:demographic] = mc.demographic
    meta[:species] = copy(c.names)
    meta[:management_ports] = Symbol[p.name for p in mports]
    meta[:indicator_ports] = Symbol[p.name for p in iports]
    return ResilienceCore.ModelLedger(name, out.events, meta)
end

"""
    derivation_events(mc::ManagedCommunity; name = :managed_community) -> Vector{ResilienceCore.DerivationEvent}

Return the ordered `ResilienceCore.DerivationEvent` list for `mc`.
"""
derivation_events(mc::ManagedCommunity; name::Symbol = :managed_community) =
    derivation_events(derivation_ledger(mc; name = name))

function _normalize_mcm_actions(actions, default_action::NamedTuple)
    if actions === nothing
        return Pair{Symbol, Any}[:baseline => default_action]
    elseif actions isa NamedTuple
        isempty(actions) && throw(ArgumentError("actions must be non-empty"))
        return Pair{Symbol, Any}[k => actions[k] for k in keys(actions)]
    elseif actions isa AbstractDict
        isempty(actions) && throw(ArgumentError("actions must be non-empty"))
        return Pair{Symbol, Any}[Symbol(k) => v for (k, v) in pairs(actions)]
    elseif actions isa AbstractVector
        isempty(actions) && throw(ArgumentError("actions must be non-empty"))
        if all(x -> x isa Pair, actions)
            return Pair{Symbol, Any}[Symbol(first(x)) => last(x) for x in actions]
        else
            return Pair{Symbol, Any}[Symbol(:action_, i) => x for (i, x) in enumerate(actions)]
        end
    else
        throw(
            ArgumentError(
                "actions must be nothing, a Vector of Pairs, a NamedTuple, a Dict, or a Vector of actions; got $(typeof(actions))"
            )
        )
    end
end

function _resize_envs(envs, horizon::Int)
    n = length(envs)
    if n == horizon
        return collect(Any, envs)
    elseif n > horizon
        return collect(Any, envs[1:horizon])
    elseif n == 0
        return fill(nothing, horizon)
    else
        return Any[envs[min(t, n)] for t in 1:horizon]
    end
end

"""
    rollout_table(mc::ManagedCommunity, u0 = nothing;
                  horizon = 5, actions = nothing, rng = nothing) -> NamedTuple

Run finite-horizon rollouts of `mc` from initial state `u0` (defaulting to the model's own
`n0`) over `horizon` steps across discrete `actions` (defaulting to `[:baseline => mc.action]`),
returning a unified Bridge 5 decision rollout table matching
`CategoricalPopulationDynamics.rollout_outcomes`:

- `actions::Vector{Symbol}`: ordered action labels
- `horizon::Int`: rollout horizon
- `trajectories::NamedTuple`: per-action [`ManagedTrajectory`](@ref) runs
- `terminal_indicators::NamedTuple`: per-action `mc.outcomes(run)` named tuples
- `ledger::ResilienceCore.ModelLedger`: provenance ledger recording the rollout.

When `mc.demographic = true`, `rng` is required and a common seed derived from `rng` is
reused across actions for paired common-random-number comparisons.
"""
function rollout_table(
        mc::ManagedCommunity, u0 = nothing;
        horizon::Integer = 5,
        actions = nothing,
        rng = nothing
    )
    h = Int(horizon)
    h >= 1 || throw(ArgumentError("horizon must be >= 1, got $horizon"))
    mc.demographic && rng === nothing &&
        throw(ArgumentError("rollout_table on a demographic ManagedCommunity requires `rng`"))

    parsed_actions = _normalize_mcm_actions(actions, mc.action)
    action_labels = Symbol[first(p) for p in parsed_actions]
    allunique(action_labels) || throw(ArgumentError("action labels must be unique, got $action_labels"))

    rollout_build = function (θ::NamedTuple)
        base = mc.build(θ)
        base isa NamedTuple && haskey(base, :community) && haskey(base, :n0) && haskey(base, :envs) ||
            throw(ArgumentError("`build` must return a named tuple with `community`, `n0` and `envs`"))
        n0_use = u0 === nothing ? base.n0 : u0
        envs_use = _resize_envs(base.envs, h)
        return (community = base.community, n0 = n0_use, envs = envs_use)
    end

    base_seed = mc.demographic ? rand(rng, UInt64) : UInt64(0)
    traj_vals = ManagedTrajectory[]
    ind_vals = Any[]

    for (_, act) in parsed_actions
        mc_act = ManagedCommunity(
            rollout_build;
            parameters = mc.parameters,
            action = act,
            outcomes = mc.outcomes,
            demographic = mc.demographic
        )
        step_rng = mc.demographic ? Random.Xoshiro(base_seed) : nothing
        run = project(mc_act; rng = step_rng)
        push!(traj_vals, run)
        push!(ind_vals, mc_act.outcomes(run))
    end

    base_ledger = derivation_ledger(mc)
    ev = ResilienceCore.DerivationEvent(
        :rollout, base_ledger.model_name;
        inputs = action_labels,
        witness = Dict{Symbol, Any}(
            :actions => action_labels,
            :horizon => h,
            :n_actions => length(action_labels),
            :demographic => mc.demographic,
            :custom_u0 => u0 !== nothing,
        ),
        verification = :checked_runtime,
        note = "Finite-horizon ManagedCommunity rollout over $(length(action_labels)) action(s) for horizon=$h"
    )
    ledger = ResilienceCore.record_event(base_ledger, ev)

    key_tup = Tuple(action_labels)
    return (
        actions = action_labels,
        horizon = h,
        trajectories = NamedTuple{key_tup}(Tuple(traj_vals)),
        terminal_indicators = NamedTuple{key_tup}(Tuple(ind_vals)),
        ledger = ledger,
    )
end
