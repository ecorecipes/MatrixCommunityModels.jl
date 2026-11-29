# Resilience of composed communities through ResilienceCore.jl:
#
# - `linearise`: the Jacobian of a closed community at a fixed point (or of the k-step map at a
#   point of a k-cycle) as a discrete-time `EquilibriumJacobian`;
# - `periodic_operator`: the matrices of a rare invader over a cycle of environments as a
#   `PeriodicOperator`;
# - `MCMState`: a community at a fixed point with ResilienceCore's community interface, so that
#   its simulated press, removal and extinction experiments run on matrix community models.
#
# `jacobian` (analysis.jl) and `linearise` are ResilienceCore's functions, extended here.

"""
    linearise(c, n, env; period = 1, check = true, tol = 1e-8, h = 1e-6)

The Jacobian of the closed community `c` at a fixed point `n` of its dynamics in the constant
environment `env`, as a ResilienceCore `DiscreteJacobian` whose equilibrium is `n`. The
metrics of ResilienceCore.jl for discrete time then apply: `isstable`, `resilience`,
`reactivity`, `max_amplification`, the median metrics and the press sensitivities.

With `period = k`, `n` is a point of a `k`-cycle and the result is the Jacobian of the
`k`-step map: the product of the one-step [`jacobian`](@ref)s around the cycle. Its
eigenvalues are the `multipliers` that [`periodic_point`](@ref) returns, and its metrics
describe one pass around the cycle.

`check` verifies that `n` returns to itself after `period` steps, to the relative tolerance
`tol`; find the point first with [`periodic_point`](@ref) (which also finds unstable points)
or [`equilibrium`](@ref). `h` is the relative step of the central differences.
"""
function linearise(c::OpenCommunity, n::AbstractVector, env; period::Integer = 1, check::Bool = true,
                   tol::Real = 1e-8, h::Real = 1e-6)
    period >= 1 || throw(ArgumentError("period must be at least 1, got $period"))
    x = collect(Float64, state_vector(c, n))
    k = length(x)
    J, y = Matrix{Float64}(I, k, k), x
    for _ in 1:period
        J = jacobian(c, y, env; h = h) * J
        y = advance(c, y, env)
    end
    if check
        gap = maximum(abs.(y .- x) ./ max.(abs.(x), 1.0))
        gap <= tol || throw(ArgumentError(
            "the state does not return to itself after $period step(s) (relative change $gap > tol = $tol); " *
            "find a fixed point with `periodic_point` or `equilibrium`, or pass `check = false`"))
    end
    return ResilienceCore.DiscreteJacobian(J, x)
end

# mesh weights of a species' states, in layout order: bin widths of continuous stages, ones for
# discrete ones, so that norms of a discretised kernel approximate integrals
function _state_weights(net)
    layout = CategoricalPopulationDynamics.state_layout(net)
    w = reduce(vcat, (ResilienceCore.mesh_weights(d) for d in values(layout)); init = Float64[])
    return length(w) == length(stage_names(net)) ? w : ones(length(stage_names(net)))
end

# Cell-count matrices act on counts n = H f where H = Diagonal(w) (bin widths for continuous
# cells, ones for discrete stages). Conjugating into density coordinates H⁻¹ A H aligns the
# operator with ResilienceCore.ProjectionMatrix(; weights = w) so L¹, L² and L∞ norms are all
# mesh-independent even when discrete and continuous stages (or different meshes) are mixed.
function _density_coordinates(A::AbstractMatrix, w::AbstractVector)
    all(==(first(w)), w) && return Matrix{Float64}(A)
    return Diagonal(1.0 ./ w) * A * Diagonal(w)
end

"""
    periodic_operator(invader, pool, envs)

The projection matrices of a rare `invader` (a single species, from [`species`](@ref)) over
one cycle of environments `envs`, with the pools held at `pool` (a `NamedTuple`), as a
ResilienceCore `PeriodicOperator` whose parts are applied in the order of `envs`. Its
`monodromy` is similarity-equivalent to [`periodic_matrix`](@ref)`(invader, pool, envs)`
(identical when all stages share the same mesh width, and conjugated into density coordinates
`H⁻¹ A H` when discrete and continuous stages or unequal meshes are mixed so `ResilienceCore`
weighted norms stay mesh-independent). Its `growth_rate` is the invader's growth rate per
step (the per-cycle rate to the power `1/length(envs)`) and its `resilience` the rate at
which its stage structure settles, per step. Continuous stages carry their mesh weights.
"""
function periodic_operator(invader::OpenCommunity, pool::NamedTuple, envs)
    isempty(envs) && throw(ArgumentError("envs must hold at least one environment"))
    net, _ = _rare_context(invader, pool, first(envs))
    w = _state_weights(net)
    return ResilienceCore.PeriodicOperator([ResilienceCore.ProjectionMatrix(_density_coordinates(_rare_matrix(invader, pool, env), w);
                                                                            weights = w)
                                            for env in envs])
end

"""
    MCMState(c, n, env; press = :hazard, removal_scale = 1.0, settle = true, newton = true,
             extinct = 1e-6, tol = 1e-10, maxiter = 100_000)

The closed community `c` at state `n` in the constant environment `env`, with the community
interface of ResilienceCore.jl. ResilienceCore's simulated experiments then run unchanged:
`press_response`, `removal_responses`, `global_mortality_tolerance`,
`local_mortality_tolerances` and `extinction_tolerance`.

- **Species and abundance.** Species are those of `c`, in the order of
  [`species_names`](@ref). `state(s)` is each species' abundance, the sum over its states
  (as in [`abundance`](@ref)); a species is present while that sum exceeds `extinct`.
- **Mortality presses.** `with_mortality(s, factors)` applies a press of strength
  `factors[i]` to species `i`; `factors[i] = 1` is the model itself. What a press does is
  chosen by `press`:
  - `press = :hazard` (the default) multiplies the mortality hazard of every stage by the
    factor `f`: a stage that survives a step with probability `σ` survives with probability
    `σ^f`. It acts on the species' survival transitions (those of
    `survival_fecundity_matrices`) and leaves births alone. This is "baseline mortality × f"
    with mortality read as a hazard, which keeps a small press small for stages that almost
    all die, such as seedlings, and hits them hardest in relative terms.
  - `press = :removal` removes a fixed fraction of every stage after each step, newborns
    included, as harvesting or culling would: `n ← (1 - m) advance(n)` for the states of
    species `i`, with `m = min(removal_scale[i] * (f - 1), 1)`. With the default
    `removal_scale = 1`, `f = 1.1` removes 10% of the species each step. This is an added
    loss proportional to `f - 1`, not baseline mortality multiplied by `f`: it ignores how
    many die anyway, and it does not depend on the stage. `removal_scale` (a number, or one
    per species) converts the factors of ResilienceCore's experiments into fractions removed.
    Factors below one would add individuals and are an error.
- **Removal.** `without_species(s, i)` sets the states of species `i` to zero and holds them
  there.
- **Steady state.** After a perturbation, and on construction when `settle = true`, the
  community is iterated in `env` to a fixed point, trying Newton's method first when
  `newton = true`; species whose abundance falls below `extinct` are removed. If no fixed
  point is reached within `maxiter` steps (cycles, chaos), the state reached is kept and
  `s.converged` is `false`; on construction this is an error. The keyword `steady` of the
  experiments may be a `NamedTuple` overriding `tol` and `maxiter`.
- **Local stability.** `jacobian(s)` is the Jacobian of one (perturbed) step over the states
  of the species present, and `linearise(s)` the corresponding `DiscreteJacobian`.

The state of every stage is `s.n`, in the layout of `c`.

Loading both this package and EcologicalResilience.jl leaves names that differ between them,
such as `equilibrium` and `subcommunity`: qualify them, as in
`MatrixCommunityModels.equilibrium`.
"""
struct MCMState{C<:OpenCommunity,E}
    community::C
    n::Vector{Float64}
    env::E
    factors::Vector{Float64}
    alive::BitVector
    converged::Bool
    press::Symbol
    removal_scale::Vector{Float64}
    newton::Bool
    extinct::Float64
    tol::Float64
    maxiter::Int
end

function MCMState(c::OpenCommunity, n::AbstractVector, env; press::Symbol = :hazard, removal_scale = 1.0,
                  settle::Bool = true, newton::Bool = true, extinct::Real = 1e-6, tol::Real = 1e-10,
                  maxiter::Integer = 100_000)
    press in (:hazard, :removal) || throw(ArgumentError("press must be :hazard or :removal, got :$press"))
    S = length(c.names)
    scale = removal_scale isa Real ? fill(Float64(removal_scale), S) : collect(Float64, removal_scale)
    length(scale) == S && all(>=(0), scale) ||
        throw(ArgumentError("removal_scale must be a non-negative number or $S non-negative numbers"))
    x = collect(Float64, state_vector(c, n))
    alive = BitVector([sum(x[c.layout[sp]]) > extinct for sp in c.names])
    _zero_absent!(x, c, alive)
    s = MCMState(c, x, env, ones(S), alive, true, press, scale, newton, Float64(extinct), Float64(tol), Int(maxiter))
    settle || return s
    t = _settled(s; newton = newton)
    t.converged || throw(ArgumentError(
        "no fixed point reached from this state in $maxiter steps: the dynamics may cycle or be chaotic. " *
        "Analyse a cycle with `linearise(c, n, env; period = k)`, or pass `settle = false`"))
    return t
end

function _zero_absent!(x, c, alive)
    for (i, sp) in enumerate(c.names)
        alive[i] || (x[c.layout[sp]] .= 0)
    end
    return x
end

_copy(s::MCMState; n = copy(s.n), factors = s.factors, alive = copy(s.alive), converged = s.converged) =
    MCMState(s.community, n, s.env, collect(Float64, factors), alive, converged, s.press, s.removal_scale, s.newton,
             s.extinct, s.tol, s.maxiter)

# fraction of species i removed after each step under press = :removal
_removed(s::MCMState, i) = min(s.removal_scale[i] * (s.factors[i] - 1), 1.0)

# One step of the perturbed community: mortality presses applied (as a hazard multiplier on
# survival, or as a removal after the step), absent species held at zero.
function _step(s::MCMState, n::AbstractVector)
    c, env = s.community, s.env
    y = advance(c, n, env)
    for (i, sp) in enumerate(c.names)
        r = c.layout[sp]
        if !s.alive[i]
            y[r] .= 0
            continue
        end
        f = s.factors[i]
        f == 1 && continue
        if s.press === :removal
            y[r] .*= 1 - _removed(s, i)
            continue
        end
        U, _ = survival_fecundity_matrices(c.system[sp], _context(c, sp, n, env))
        # pressed / baseline survival, by stage: the mortality hazard -log(σ) times f, so σ^f / σ
        keep = map(σ -> σ <= 0 ? 0.0 : σ >= 1 ? 1.0 : σ^(f - 1), vec(sum(U; dims = 1)))
        y[r] .= max.(y[r] .- U * ((1 .- keep) .* n[r]), 0.0)
    end
    return y
end

_present_states(s::MCMState) =
    reduce(vcat, (collect(s.community.layout[sp]) for (i, sp) in enumerate(s.community.names) if s.alive[i]);
           init = Int[])

function _step_jacobian(s::MCMState, n::AbstractVector, idx::AbstractVector{<:Integer}; h::Real = 1e-6)
    J = zeros(length(idx), length(idx))
    for (col, j) in enumerate(idx)
        d = h * max(abs(n[j]), 1.0)
        up, dn = copy(n), copy(n)
        up[j] += d
        dn[j] -= d
        J[:, col] = (_step(s, up)[idx] .- _step(s, dn)[idx]) ./ (2d)
    end
    return J
end

# Newton's method for a fixed point of the perturbed step, over the states of the species
# present; accepted only if it converges to a non-negative, locally stable point at which
# every species present stays above the extinction threshold.
function _newton(s::MCMState, x::Vector{Float64}; maxiter::Integer = 30)
    idx = _present_states(s)
    isempty(idx) && return nothing
    n = copy(x)
    for _ in 1:maxiter
        y = _step(s, n)
        J = _step_jacobian(s, n, idx)
        all(isfinite, J) && all(isfinite, y) || return nothing
        δ = try
            (J - I) \ (y[idx] .- n[idx])
        catch
            return nothing
        end
        n[idx] .-= δ
        all(isfinite, n) || return nothing
        if maximum(abs.(δ) ./ max.(abs.(n[idx]), 1.0)) < s.tol
            all(>=(-s.tol), n) || return nothing
            n .= max.(n, 0.0)
            all(sum(n[s.community.layout[sp]]) > s.extinct for (i, sp) in enumerate(s.community.names) if s.alive[i]) ||
                return nothing
            ρ = maximum(abs, eigvals(_step_jacobian(s, n, idx)))
            return ρ < 1 ? n : nothing
        end
    end
    return nothing
end

# Iterate to a fixed point, removing species that fall below the extinction threshold.
function _settled(s::MCMState; newton::Bool = s.newton, tol::Real = s.tol, maxiter::Integer = s.maxiter)
    c = s.community
    alive = copy(s.alive)
    x = _zero_absent!(copy(s.n), c, alive)
    t = _copy(s; n = x, alive = alive)
    if newton
        z = _newton(t, x)
        z === nothing || return _copy(t; n = z, converged = true)
    end
    for _ in 1:maxiter
        y = _step(t, x)
        dead = [alive[i] && sum(y[c.layout[sp]]) <= t.extinct for (i, sp) in enumerate(c.names)]
        if any(dead)
            alive .&= .!dead
            _zero_absent!(y, c, alive)
            t = _copy(t; n = y, alive = alive)
        elseif maximum(abs.(y .- x) ./ max.(abs.(x), 1.0)) < tol
            return _copy(t; n = y, converged = true)
        end
        x = y
    end
    return _copy(t; n = x, converged = false)
end

_steady(s::MCMState, steady) = steady === nothing ? (tol = s.tol, maxiter = s.maxiter) :
                                (tol = get(steady, :tol, s.tol), maxiter = get(steady, :maxiter, s.maxiter))

ResilienceCore.state(s::MCMState) = [sum(s.n[s.community.layout[sp]]) for sp in s.community.names]

ResilienceCore.present_species(s::MCMState) = findall(s.alive)

function ResilienceCore.with_mortality(s::MCMState, factors::AbstractVector; newton::Bool = true, steady = nothing)
    length(factors) == length(s.alive) ||
        throw(ArgumentError("factors has $(length(factors)) entries for $(length(s.alive)) species"))
    all(>=(0), factors) || throw(ArgumentError("mortality factors must be non-negative"))
    s.press === :removal && any(<(1), factors) &&
        throw(ArgumentError("with press = :removal a factor below one would add individuals; got $(minimum(factors))"))
    return _settled(_copy(s; factors = factors); newton = newton && s.newton, _steady(s, steady)...)
end

function ResilienceCore.without_species(s::MCMState, i::Integer; steady = nothing)
    s.alive[i] || throw(ArgumentError("species $i ($(s.community.names[i])) is not present"))
    alive = copy(s.alive)
    alive[i] = false
    n = _zero_absent!(copy(s.n), s.community, alive)
    return _settled(_copy(s; n = n, alive = alive); _steady(s, steady)...)
end

ResilienceCore.jacobian(s::MCMState; h::Real = 1e-6) = _step_jacobian(s, s.n, _present_states(s); h = h)

linearise(s::MCMState) = ResilienceCore.DiscreteJacobian(jacobian(s), s.n[_present_states(s)])

function Base.show(io::IO, s::MCMState)
    names = s.community.names[s.alive]
    print(io, "MCMState(", length(names), " of ", length(s.alive), " species present: ", join(names, ", "),
          s.press === :hazard ? "" : "; press = :$(s.press)", s.converged ? "" : "; not at a fixed point", ")")
end

# ---------------------------------------------------------------------------
# Bridge 2: Community spectral lumping & CoarseningBound (Bridge 3 seam)
# ---------------------------------------------------------------------------

function _resolve_community_groups(c::OpenCommunity, groups)
    if groups === nothing
        return [collect(c.layout[sp]) for sp in c.names], copy(c.names)
    elseif groups isa AbstractVector{<:AbstractVector{<:Integer}}
        idx_groups = [Int[Int(i) for i in g] for g in groups]
        gnames = [Symbol(:group_, i) for i in 1:length(idx_groups)]
        return idx_groups, gnames
    elseif groups isa AbstractVector{<:Pair{Symbol, <:AbstractVector{<:Integer}}}
        idx_groups = [Int[Int(i) for i in last(p)] for p in groups]
        gnames = Symbol[first(p) for p in groups]
        return idx_groups, gnames
    elseif groups isa AbstractVector{<:AbstractVector{Symbol}}
        idx_groups = Vector{Vector{Int}}(undef, length(groups))
        gnames = Vector{Symbol}(undef, length(groups))
        seen = Set{Symbol}()
        for (k, sp_list) in enumerate(groups)
            isempty(sp_list) && throw(ArgumentError("species group $k is empty"))
            idxs = Int[]
            for sp in sp_list
                sp in c.names || throw(ArgumentError("unknown species :$sp in group $k (available: $(c.names))"))
                sp in seen && throw(ArgumentError("species :$sp appears in more than one group"))
                push!(seen, sp)
                append!(idxs, collect(c.layout[sp]))
            end
            idx_groups[k] = idxs
            gnames[k] = length(sp_list) == 1 ? only(sp_list) : Symbol(join(sp_list, :_))
        end
        length(seen) == length(c.names) || throw(ArgumentError(
            "species groups must cover every species in the community; missing $([sp for sp in c.names if !(sp in seen)])"))
        return idx_groups, gnames
    elseif groups isa AbstractVector{<:Pair{Symbol, <:AbstractVector{Symbol}}}
        idx_groups = Vector{Vector{Int}}(undef, length(groups))
        gnames = Vector{Symbol}(undef, length(groups))
        seen = Set{Symbol}()
        for (k, (gname, sp_list)) in enumerate(groups)
            isempty(sp_list) && throw(ArgumentError("species group :$gname is empty"))
            idxs = Int[]
            for sp in sp_list
                sp in c.names || throw(ArgumentError("unknown species :$sp in group :$gname (available: $(c.names))"))
                sp in seen && throw(ArgumentError("species :$sp appears in more than one group"))
                push!(seen, sp)
                append!(idxs, collect(c.layout[sp]))
            end
            idx_groups[k] = idxs
            gnames[k] = gname
        end
        length(seen) == length(c.names) || throw(ArgumentError(
            "species groups must cover every species in the community; missing $([sp for sp in c.names if !(sp in seen)])"))
        return idx_groups, gnames
    else
        throw(ArgumentError(
            "groups must be `nothing`, a vector of integer index groups, a vector of species-name groups, " *
            "or a vector of `name => members` pairs; got $(typeof(groups))"))
    end
end

function _resolve_community_weights(A::AbstractMatrix, groups::Vector{Vector{Int}},
                                    n_vec::Vector{Float64}, weights)
    if weights === :uniform
        return ones(Float64, size(A, 1))
    elseif weights === :state
        return copy(n_vec)
    elseif weights === :pf
        return CategoricalPopulationDynamics._pf_right_eigenvector(A)
    elseif weights === :auto
        if all(>=(0.0), n_vec) && all(g -> sum(n_vec[i] for i in g) > 0.0, groups)
            return copy(n_vec)
        end
        return ones(Float64, size(A, 1))
    elseif weights isa AbstractVector{<:Real}
        return collect(Float64, weights)
    else
        throw(ArgumentError(
            "weights must be :auto, :state, :uniform, :pf, or a nonnegative real vector; got $(repr(weights))"))
    end
end

function _community_lumping_operator(c::OpenCommunity, n_vec::Vector{Float64}, env, operator::Symbol)
    if operator === :community_matrix
        return community_matrix(c, n_vec, env)
    elseif operator === :jacobian
        return jacobian(c, n_vec, env)
    else
        throw(ArgumentError("operator must be :community_matrix or :jacobian, got :$operator"))
    end
end

"""
    community_lumping_bound(A::AbstractMatrix, groups, weights = ones(size(A, 1));
                            p = 2, pf_tol = 1e-10) -> ResilienceCore.LumpingBound
    community_lumping_bound(c::OpenCommunity, n, env;
                            groups = nothing, weights = :auto,
                            operator = :community_matrix,
                            p = 2, pf_tol = 1e-10) -> ResilienceCore.LumpingBound

Evaluate the measure-weighted state-space lumping error of a community projection operator
via `ResilienceCore.lumping_error`, returning a `ResilienceCore.LumpingBound`.

On an [`OpenCommunity`](@ref) `c` frozen at state `n` and environment `env`:
- `operator = :community_matrix` (default) lumps [`community_matrix`](@ref)`(c, n, env)`;
  `operator = :jacobian` lumps the community one-step [`jacobian`](@ref)`(c, n, env)`.
- `groups = nothing` (default) aggregates each species' stages into one coarse state per
  species; you may also pass a partition of fine state indices, a vector of species-name
  guilds (e.g. `[[:prey], [:predator]]`), or named guild pairs
  `[:native => [:CACL, :GIRO], :nonnative => [:LECY, :MIDO]]`.
- `weights = :auto` (default) weights by the community state `n` when every group has
  strictly positive abundance and falls back to uniform weights otherwise; `:state`,
  `:uniform`, `:pf` (exact Perron–Frobenius right eigenvector), or an explicit real vector
  are also accepted.
"""
function community_lumping_bound(A::AbstractMatrix,
                                 groups::AbstractVector{<:AbstractVector{<:Integer}},
                                 weights::AbstractVector{<:Real} = ones(size(A, 1));
                                 p::Real = 2,
                                 pf_tol::Real = 1e-10)
    return ResilienceCore.lumping_error(A, groups, weights; p = p, pf_tol = pf_tol)
end

function community_lumping_bound(c::OpenCommunity, n::AbstractVector, env;
                                 groups = nothing,
                                 weights = :auto,
                                 operator::Symbol = :community_matrix,
                                 p::Real = 2,
                                 pf_tol::Real = 1e-10)
    n_vec = state_vector(c, n)
    A = _community_lumping_operator(c, n_vec, env, operator)
    idx_groups, _ = _resolve_community_groups(c, groups)
    w = _resolve_community_weights(A, idx_groups, n_vec, weights)
    return ResilienceCore.lumping_error(A, idx_groups, w; p = p, pf_tol = pf_tol)
end

"""
    coarsen_community(c::OpenCommunity, n, env;
                      groups = nothing, group_names = nothing,
                      weights = :auto, operator = :community_matrix,
                      fine_model = :fine_community, coarse_model = :coarse_community,
                      metric = :tv, p = 1, pf_tol = 1e-10) -> NamedTuple
    coarsen_community(A::AbstractMatrix, groups, weights = ones(size(A, 1));
                      group_names = nothing, fine_model = :fine_community,
                      coarse_model = :coarse_community, metric = :tv,
                      p = 1, pf_tol = 1e-10) -> NamedTuple

Coarsen a community projection operator along `groups` and emit a Bridge 2/3 fidelity bundle
wrapping `ResilienceCore.lumping_error`, `ResilienceCore.coarsening_bound`, and a composed
`ResilienceCore.ModelLedger`:

- `matrix::Matrix{Float64}`: lumped coarse operator `S A W_π`
- `groups::Vector{Vector{Int}}`: resolved partition of fine state indices
- `group_names::Vector{Symbol}`: coarse state/guild labels
- `weights::Vector{Float64}`: nonnegative measure weights `π`
- `lumping::ResilienceCore.LumpingBound`: spectral & Kemeny–Snell lumping diagnostics
- `bound::ResilienceCore.CoarseningBound`: Bridge 3 fidelity certificate ready for
  `CategoricalDecisionAnalysis.with_error` / `compose_bounds`
- `ledger::ResilienceCore.ModelLedger`: compositional provenance ledger carrying
  `bound.error_bound`.
"""
function coarsen_community(A::AbstractMatrix,
                           groups::AbstractVector{<:AbstractVector{<:Integer}},
                           weights::AbstractVector{<:Real} = ones(size(A, 1));
                           group_names::Union{Nothing, AbstractVector{Symbol}} = nothing,
                           fine_model::Symbol = :fine_community,
                           coarse_model::Symbol = :coarse_community,
                           metric::Symbol = :tv,
                           p::Real = 1,
                           pf_tol::Real = 1e-10)
    lb = community_lumping_bound(A, groups, weights; p = p, pf_tol = pf_tol)
    gnames = group_names === nothing ? [Symbol(:group_, i) for i in 1:length(lb.groups)] :
             collect(Symbol, group_names)
    length(gnames) == length(lb.groups) || throw(DimensionMismatch(
        "length(group_names) = $(length(gnames)) must match length(groups) = $(length(lb.groups))"))
    cb = ResilienceCore.coarsening_bound(lb;
                                         fine_model = fine_model,
                                         coarse_model = coarse_model,
                                         metric = metric)
    ledger = ResilienceCore.derivation_ledger(cb)
    return (matrix = lb.coarse_matrix,
            groups = lb.groups,
            group_names = gnames,
            weights = lb.weights,
            lumping = lb,
            bound = cb,
            ledger = ledger)
end

function coarsen_community(c::OpenCommunity, n::AbstractVector, env;
                           groups = nothing,
                           group_names::Union{Nothing, AbstractVector{Symbol}} = nothing,
                           weights = :auto,
                           operator::Symbol = :community_matrix,
                           fine_model::Symbol = :fine_community,
                           coarse_model::Symbol = :coarse_community,
                           metric::Symbol = :tv,
                           p::Real = 1,
                           pf_tol::Real = 1e-10)
    n_vec = state_vector(c, n)
    A = _community_lumping_operator(c, n_vec, env, operator)
    idx_groups, default_names = _resolve_community_groups(c, groups)
    gnames = group_names === nothing ? default_names : collect(Symbol, group_names)
    length(gnames) == length(idx_groups) || throw(DimensionMismatch(
        "length(group_names) = $(length(gnames)) must match length(groups) = $(length(idx_groups))"))
    w = _resolve_community_weights(A, idx_groups, n_vec, weights)
    lb = ResilienceCore.lumping_error(A, idx_groups, w; p = p, pf_tol = pf_tol)
    cb = ResilienceCore.coarsening_bound(lb;
                                         fine_model = fine_model,
                                         coarse_model = coarse_model,
                                         metric = metric)
    base_ledger = CategoricalPopulationDynamics.derivation_ledger(c; name = fine_model)
    cb_event = only(ResilienceCore.derivation_events(cb))
    meta = Dict{Symbol, Any}(
        :source => :coarsen_community,
        :operator => operator,
        :fine_model => fine_model,
        :coarse_model => coarse_model,
        :group_names => gnames,
        :metric => cb.metric,
    )
    ledger = ResilienceCore.merge_ledgers(coarse_model, ResilienceCore.ModelLedger[base_ledger],
                                          cb_event; metadata = meta)
    return (matrix = lb.coarse_matrix,
            groups = lb.groups,
            group_names = gnames,
            weights = lb.weights,
            lumping = lb,
            bound = cb,
            ledger = ledger)
end
