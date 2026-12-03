#
# Several MCMC chains from different starts on Experiment II data.
#
# Starts (one chain each, run in parallel threads):
#   em_coordinate  the original coordinate-update EM fit (keeps shocks)
#   em_path        the path-Newton EM fit (tends to the no-shock mode)
#   shock_rich     the coordinate EM fit plus jumps of the slab size at 30% of
#                  continuation times, with pi started at 0.3
#   random         random constant loading paths, Delta = 1, default pi
#
# Reports each chain, the pooled posterior (mean of the chains' gamma and
# Omega) and how far the chains agree: the mean absolute difference of gamma
# between pairs of chains. Similar chains mean plain MCMC mixes; chains stuck
# in different modes are the case for parallel tempering.
#
# Run with threads, e.g.
#   PAPER_T=50 julia -t 4 --project=. experiments/paper/multichain.jl p=10 seeds=1:5 out=...
#

include(joinpath(@__DIR__, "common.jl"))

const K_TRUE_MC = 5

function shock_rich_start(Lambda, alive, k, rng; fraction=0.3, tau_active=0.75)
    T, p = size(alive)
    L = [copy(x) for x in Lambda]
    for j in 1:p, t in 2:T
        alive[t, j] && alive[t - 1, j] || continue
        rand(rng) < fraction || continue
        jump = (tau_active / sqrt(k)) .* randn(rng, k)
        # Shift the rest of the spell, so the jump stays a jump in D.
        u = t
        while u <= T && alive[u, j]
            view(L[u], j, :) .+= jump
            u += 1
        end
    end
    return L
end

function multichain_one(p, seed; k=5)
    sim = simulate_experiment2(p, K_TRUE_MC, seed; minimum_active=K_TRUE_MC + 1)
    Omega_true = [L * L' + Diagonal(sim.Delta) for L in sim.Lambda]
    Y, alive = sim.Y, sim.alive

    em_coordinate = fit_birthdeath(Y, alive, k, seed; loading_update=:coordinate, run_mcmc=false)[1][2]
    em_path = fit_birthdeath(Y, alive, k, seed; loading_update=:path, run_mcmc=false)[1][2]

    start_rng = MersenneTwister(50_000 + seed)
    starts = [
        ("em_coordinate", em_coordinate.Lambda, em_coordinate.Delta, em_coordinate.coefficients),
        ("em_path", em_path.Lambda, em_path.Delta, em_path.coefficients),
        ("shock_rich", shock_rich_start(em_coordinate.Lambda, alive, k, start_rng),
         em_coordinate.Delta, [log(0.3 / 0.7), 0.0, 0.0]),
        ("random", initialize_loading_paths(alive, k; scale=0.5, rng=start_rng),
         ones(size(Y, 2)), [-2.0, 0.0, 0.0]),
    ]

    chains = Vector{Any}(undef, length(starts))
    Threads.@threads for c in eachindex(starts)
        name, L0, D0, a0 = starts[c]
        chains[c] = mcmc_fit(Y, alive, k, seed, L0, D0, a0; chain_seed=30_000 + 100 * seed + c)
    end

    mask = falses(size(alive'))
    for t in 2:size(alive, 1), j in 1:size(alive, 2)
        mask[j, t] = alive[t, j] && alive[t - 1, j]
    end
    pairwise = [
        mean(abs.(chains[a].gamma[mask] .- chains[b].gamma[mask]))
        for a in eachindex(chains) for b in eachindex(chains) if a < b
    ]

    pooled_gamma = mean(c.gamma for c in chains)
    pooled_Omega = [mean(c.Omega[t] for c in chains) for t in eachindex(chains[1].Omega)]

    rows = NamedTuple[]
    base = (experiment="II-multichain", p=p, T=size(Y, 1), k=k, seed=seed)
    for (fit_name, gamma, Omega, seconds) in vcat(
        [("em_coordinate", em_coordinate.gamma, em_coordinate.Omega, em_coordinate.seconds),
         ("em_path", em_path.gamma, em_path.Omega, em_path.seconds)],
        [("mcmc_" * starts[c][1], chains[c].gamma, chains[c].Omega, chains[c].seconds) for c in eachindex(chains)],
        [("pooled", pooled_gamma, pooled_Omega, sum(c.seconds for c in chains))]
    )
        push!(rows, merge(base, (fit=fit_name,),
            full_metrics(Omega_true, Omega, alive),
            shock_metrics_paper(gamma, sim.s_true, alive),
            (mean_gamma=mean(gamma[mask]),
             gamma_disagreement_mean=mean(pairwise),
             gamma_disagreement_max=maximum(pairwise),
             seconds=seconds)))
    end
    return rows
end

function multichain_main()
    options = parse_options(ARGS, Dict("p" => "10", "seeds" => "1:5", "k" => "5", "out" => ""))
    p = parse(Int, options["p"])
    k = parse(Int, options["k"])
    for seed in parse_seeds(options["seeds"])
        rows = multichain_one(p, seed; k=k)
        for r in rows
            @printf("MC p=%d seed=%d %-18s RV=%.3f offRV=%.3f AUROC=%.3f prec=%.2f rec=%.2f mean_gamma=%.3f disagree=%.3f/%.3f (%.0fs)\n",
                p, seed, r.fit, r.rv, r.offdiag_rv, r.auroc, r.precision, r.recall,
                r.mean_gamma, r.gamma_disagreement_mean, r.gamma_disagreement_max, r.seconds)
        end
        flush(stdout)
        append_rows(options["out"], rows)
    end
end

multichain_main()
