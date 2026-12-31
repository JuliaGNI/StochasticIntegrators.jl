#!/usr/bin/env julia
# Generate dark- and light-mode README animations for StochasticIntegrators.jl:
# symplectic StochasticGLRK(1) and StochasticStoermerVerlet versus explicit
# BurrageE1 on the Kubo oscillator driven by the same GridProcess sample path.
#
# Usage:
#   julia --project=scripts scripts/readme_animations.jl --results-dir results
#   julia --project=scripts scripts/readme_animations.jl --results-dir results --keyframes-only

using CairoMakie
import GeometricProblems.KuboOscillator as Kubo
using Random
using StochasticIntegrators

const IMG2WEBP = something(Sys.which("img2webp"), "/opt/homebrew/bin/img2webp")

struct ThemeSpec
    name::String
    bg::String
    panel::String
    border::String
    grid::String
    text::String
    subtext::String
    geo::String
    emerald::String
    std::String
end

const DARK_THEME = ThemeSpec(
    "dark",
    "#0D1117",
    "#131922",
    "#2A3546",
    "#1E293B",
    "#E6EDF3",
    "#94A2B6",
    "#38BDF8",
    "#34D399",
    "#FB923C"
)

const LIGHT_THEME = ThemeSpec(
    "light",
    "#FFFFFF",
    "#F8FAFC",
    "#D8E0E9",
    "#E5EBF2",
    "#0F172A",
    "#54647B",
    "#0284C7",
    "#059669",
    "#EA580C"
)

function parse_args(args)
    results_dir = nothing
    keyframes_only = false
    i = 1
    while i <= length(args)
        if args[i] == "--results-dir"
            i < length(args) || error("Missing value for --results-dir")
            results_dir = String(args[i + 1])
            i += 2
        elseif startswith(args[i], "--results-dir=")
            results_dir = String(split(args[i], "="; limit = 2)[2])
            i += 1
        elseif args[i] == "--keyframes-only"
            keyframes_only = true
            i += 1
        else
            error("Unknown argument: $(args[i])")
        end
    end
    results_dir === nothing &&
        error("Pass --results-dir <dir> to specify the output directory.")
    return (; results_dir, keyframes_only)
end

function style_axis!(ax, th::ThemeSpec)
    ax.backgroundcolor = th.panel
    ax.xgridcolor = th.grid
    ax.ygridcolor = th.grid
    ax.xgridwidth = 0.8
    ax.ygridwidth = 0.8
    ax.topspinecolor = th.border
    ax.bottomspinecolor = th.border
    ax.leftspinecolor = th.border
    ax.rightspinecolor = th.border
    ax.topspinevisible = true
    ax.rightspinevisible = true
    ax.xtickcolor = th.border
    ax.ytickcolor = th.border
    ax.xticklabelcolor = th.subtext
    ax.yticklabelcolor = th.subtext
    ax.xlabelcolor = th.text
    ax.ylabelcolor = th.text
    ax.titlecolor = th.text
    ax.titlesize = 13.5
    ax.xlabelsize = 12
    ax.ylabelsize = 12
    ax.xticklabelsize = 10.5
    ax.yticklabelsize = 10.5
    return ax
end

function build_header!(
        fig, th::ThemeSpec, title_str, subtitle_str, labels, colors, counter_obs)
    header = fig[1, 1:2] = GridLayout()

    left = header[1, 1] = GridLayout()
    Label(
        left[1, 1], title_str;
        color = th.text, fontsize = 18.5, font = :bold, halign = :left, tellwidth = false
    )
    Label(
        left[2, 1], subtitle_str;
        color = th.subtext, fontsize = 11.5, halign = :left, tellwidth = false
    )
    rowgap!(left, 2)

    right = header[1, 2] = GridLayout()
    leg_entries = [[LineElement(color = c, linewidth = 3.0),
                       MarkerElement(color = c, marker = :circle, markersize = 7)]
                   for c in colors]
    Legend(
        right[1, 1], leg_entries, labels;
        orientation = :horizontal, framevisible = false,
        labelcolor = th.text, labelsize = 11.5,
        patchsize = (18, 10), colgap = 10, halign = :right, tellwidth = false
    )
    Label(
        right[2, 1], counter_obs;
        color = th.subtext, fontsize = 11.5, halign = :right, tellwidth = false
    )
    rowgap!(right, 2)
    colsize!(header, 1, Relative(0.52))
    colsize!(header, 2, Relative(0.48))
    return header
end

function encode_webp(frames::Vector{String}, outpath::String, fps::Int)
    ms = round(Int, 1000 / fps)
    cmd_args = String["-loop", "0"]
    for (idx, f) in enumerate(frames)
        d = idx == length(frames) ? 1200 : ms
        push!(cmd_args, "-d", string(d), "-mixed", "-q", "82", "-m", "4", f)
    end
    push!(cmd_args, "-o", outpath)
    run(`$IMG2WEBP $cmd_args`)
    return outpath
end

function build_grid_process(nsteps::Int, Δt::Float64, seed::Int)
    rng = Xoshiro(seed)
    sub = 16
    δ = Δt / sub
    ΔW = zeros(1, nsteps)
    ΔZ = zeros(1, nsteps)
    for n in 1:nsteps
        w = 0.0
        z = 0.0
        for _ in 1:sub
            dw = randn(rng) * sqrt(δ)
            z += (w + 0.5 * dw) * δ
            w += dw
        end
        ΔW[1, n] = w
        ΔZ[1, n] = z
    end
    return GridProcess(ΔW, ΔZ)
end

function compute_kubo_data()
    T = 120.0
    Δt = 0.12
    nsteps = round(Int, T / Δt)
    params = (ν = 0.5,)
    q₀ = [1.0]
    p₀ = [0.0]

    gp = build_grid_process(nsteps, Δt, 2026)

    sprob = SDEProblem(
        Kubo.kubo_oscillator_sde_v, Kubo.kubo_oscillator_sde_B, gp,
        (0.0, T), Δt, [q₀[1], p₀[1]]; parameters = params
    )
    pprob = PSDEProblem(
        Kubo.kubo_oscillator_psde_v, Kubo.kubo_oscillator_psde_f,
        Kubo.kubo_oscillator_psde_B, Kubo.kubo_oscillator_psde_G, gp,
        (0.0, T), Δt, q₀, p₀; parameters = params
    )

    sol_glrk = integrate(sprob, StochasticGLRK(1))
    sol_sv = integrate(pprob, StochasticStoermerVerlet())
    sol_exp = integrate(sprob, BurrageE1())

    ts = collect(sol_glrk.t)
    t_idxs = collect(eachindex(sol_glrk.t))
    n = length(ts)

    q_glrk = [sol_glrk.q[i][1] for i in t_idxs]
    p_glrk = [sol_glrk.q[i][2] for i in t_idxs]

    q_sv = [sol_sv.q[i][1] for i in t_idxs]
    p_sv = [sol_sv.p[i][1] for i in t_idxs]

    q_exp = [sol_exp.q[i][1] for i in t_idxs]
    p_exp = [sol_exp.q[i][2] for i in t_idxs]

    H0 = 0.5 * (q₀[1]^2 + p₀[1]^2)
    h_err(q, p) = max(abs(0.5 * (q^2 + p^2) - H0) / H0, 1e-16)

    err_glrk = [h_err(q_glrk[i], p_glrk[i]) for i in 1:n]
    err_sv = [h_err(q_sv[i], p_sv[i]) for i in 1:n]
    err_exp = [h_err(q_exp[i], p_exp[i]) for i in 1:n]

    return (; ts, Δt, params, q_glrk, p_glrk, q_sv, p_sv,
        q_exp, p_exp, err_glrk, err_sv, err_exp)
end

function render_kubo(data, th::ThemeSpec, outdir::String; keyframes_only::Bool)
    n_total = length(data.ts)
    frame_indices = unique(round.(Int, range(1, n_total; length = 180)))
    n_frames = length(frame_indices)

    k_obs = Observable(1)
    counter_obs = @lift("t = $(round(data.ts[frame_indices[$k_obs]]; digits = 1)) / $(Int(data.ts[end]))  (Δt = $(data.Δt))")

    fig = Figure(size = (960, 480), backgroundcolor = th.bg, figure_padding = (
        18, 22, 16, 16))
    build_header!(
        fig, th,
        "Stochastic Kubo Oscillator on One Sample Path",
        "H(q, p) = ½(q² + p²) • shared GridProcess (ν = $(data.params.ν))",
        ["StochasticGLRK(1)", "Stoermer–Verlet", "BurrageE1"],
        [th.geo, th.emerald, th.std],
        counter_obs
    )

    body = fig[2, 1:2] = GridLayout()
    colgap!(body, 22)
    rowgap!(fig.layout, 10)

    # Left panel: Phase space (q, p)
    ax_phase = Axis(
        body[1, 1];
        title = "Stochastic Phase-Space Trajectory",
        xlabel = "q",
        ylabel = "p",
        aspect = DataAspect()
    )
    style_axis!(ax_phase, th)
    rmax = max(
        mapreduce(hypot, max, data.q_exp, data.p_exp),
        mapreduce(hypot, max, data.q_sv, data.p_sv),
        1.35
    ) * 1.12
    xlims!(ax_phase, -rmax, rmax)
    ylims!(ax_phase, -rmax, rmax)

    # Exact invariant circle q^2 + p^2 = 1
    φ = range(0, 2π; length = 200)
    lines!(
        ax_phase, cos.(φ), sin.(φ);
        color = (th.subtext, 0.45), linestyle = :dash, linewidth = 1.4
    )

    lines!(
        ax_phase,
        @lift(data.q_exp[1:frame_indices[$k_obs]]),
        @lift(data.p_exp[1:frame_indices[$k_obs]]);
        color = (th.std, 0.85), linewidth = 2.0
    )
    lines!(
        ax_phase,
        @lift(data.q_sv[1:frame_indices[$k_obs]]),
        @lift(data.p_sv[1:frame_indices[$k_obs]]);
        color = (th.emerald, 0.82), linewidth = 2.0
    )
    lines!(
        ax_phase,
        @lift(data.q_glrk[1:frame_indices[$k_obs]]),
        @lift(data.p_glrk[1:frame_indices[$k_obs]]);
        color = th.geo, linewidth = 2.5
    )

    scatter!(
        ax_phase,
        @lift([data.q_exp[frame_indices[$k_obs]]]),
        @lift([data.p_exp[frame_indices[$k_obs]]]);
        color = th.std, markersize = 10, strokecolor = th.bg, strokewidth = 1.2
    )
    scatter!(
        ax_phase,
        @lift([data.q_sv[frame_indices[$k_obs]]]),
        @lift([data.p_sv[frame_indices[$k_obs]]]);
        color = th.emerald, markersize = 10, strokecolor = th.bg, strokewidth = 1.2
    )
    scatter!(
        ax_phase,
        @lift([data.q_glrk[frame_indices[$k_obs]]]),
        @lift([data.p_glrk[frame_indices[$k_obs]]]);
        color = th.geo, markersize = 10, strokecolor = th.bg, strokewidth = 1.2
    )

    # Right panel: Relative Hamiltonian error
    ax_err = Axis(
        body[1, 2];
        title = "Relative Energy Error  |H(qₙ, pₙ) − H₀| / H₀",
        xlabel = "Time t",
        ylabel = "|ΔH(t)| / H₀",
        yscale = log10
    )
    style_axis!(ax_err, th)
    xlims!(ax_err, 0.0, data.ts[end])
    emax = max(maximum(data.err_exp), 1.0)
    ylims!(ax_err, 4e-17, 10.0^ceil(log10(emax) + 0.4))

    hlines!(
        ax_err, [2.2e-16]; color = (th.subtext, 0.35), linestyle = :dot, linewidth = 1.0)
    text!(
        ax_err, data.ts[end] * 0.55, 2.5e-15;
        text = "machine precision (~10⁻¹⁵)",
        color = th.subtext, fontsize = 10.5, align = (:center, :bottom)
    )

    lines!(
        ax_err,
        @lift(data.ts[1:frame_indices[$k_obs]]),
        @lift(data.err_exp[1:frame_indices[$k_obs]]);
        color = th.std, linewidth = 2.2
    )
    lines!(
        ax_err,
        @lift(data.ts[1:frame_indices[$k_obs]]),
        @lift(data.err_sv[1:frame_indices[$k_obs]]);
        color = th.emerald, linewidth = 2.1
    )
    lines!(
        ax_err,
        @lift(data.ts[1:frame_indices[$k_obs]]),
        @lift(data.err_glrk[1:frame_indices[$k_obs]]);
        color = th.geo, linewidth = 2.3
    )

    scatter!(
        ax_err,
        @lift([data.ts[frame_indices[$k_obs]]]),
        @lift([data.err_exp[frame_indices[$k_obs]]]);
        color = th.std, markersize = 7.5, strokecolor = th.bg, strokewidth = 1.1
    )
    scatter!(
        ax_err,
        @lift([data.ts[frame_indices[$k_obs]]]),
        @lift([data.err_sv[frame_indices[$k_obs]]]);
        color = th.emerald, markersize = 7.5, strokecolor = th.bg, strokewidth = 1.1
    )
    scatter!(
        ax_err,
        @lift([data.ts[frame_indices[$k_obs]]]),
        @lift([data.err_glrk[frame_indices[$k_obs]]]);
        color = th.geo, markersize = 7.5, strokecolor = th.bg, strokewidth = 1.1
    )

    colsize!(body, 1, Relative(0.49))
    colsize!(body, 2, Relative(0.51))

    mkpath(outdir)
    if keyframes_only
        k_obs[] = n_frames
        out = joinpath(outdir, "stochastic_kubo_$(th.name)_keyframe.png")
        save(out, fig; px_per_unit = 1.5)
        return out
    end

    out = joinpath(outdir, "stochastic_kubo_$(th.name).webp")
    mktempdir() do frame_dir
        frame_paths = String[]
        for k in 1:n_frames
            k_obs[] = k
            fp = joinpath(frame_dir, "frame_$(lpad(k, 4, '0')).png")
            save(fp, fig; px_per_unit = 1.25)
            push!(frame_paths, fp)
        end
        encode_webp(frame_paths, out, 22)
    end
    return out
end

function main(args = ARGS)
    opts = parse_args(args)
    data = compute_kubo_data()
    for th in (DARK_THEME, LIGHT_THEME)
        out = render_kubo(data, th, opts.results_dir; keyframes_only = opts.keyframes_only)
        println("Wrote ", out, " (", round(filesize(out) / 1024; digits = 1), " KiB)")
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
