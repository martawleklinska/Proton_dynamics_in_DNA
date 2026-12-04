using CairoMakie, DelimitedFiles, Printf
using StatsBase
# using GLMakie
const dt = 10.  # time step

function create_wigner_animation(run_sim::Bool = true)
    output_paths = [
        "../build/output_E0_0.032242996_nu_0.0014513306/",
        # "masters/moyal_solver/build/output/",
        # "moyal_solver/build/output/",
        # "moyal_solver/build/output/"
    ]

    output_dir = nothing
    for path in output_paths
        if isdir(path)
            output_dir = path
            println("Found output directory at: $path")
            break
        end
    end

    wigner_files = filter(f -> startswith(f, "wigner_") && endswith(f, ".dat"),
                         DelimitedFiles.readdir(output_dir))
    sort!(wigner_files)


    first_file = joinpath(output_dir, wigner_files[1])
    data = readdlm(first_file)
    x_coords, p_coords = data[:, 1], data[:, 2]

    x_unique = sort(unique(x_coords))
    p_unique = sort(unique(p_coords))
    nx, np = length(x_unique), length(p_unique)

    w_min, w_max = Inf, -Inf
    sample_files = wigner_files[1:max(1, length(wigner_files)):end]

    for filename in sample_files
        data = readdlm(joinpath(output_dir, filename))
        w_vals = data[:, 3]
        w_min = min(w_min, minimum(w_vals))
        w_max = max(w_max, maximum(w_vals))
    end
    println("Wigner range: $(round(w_min, digits=4)) to $(round(w_max, digits=4))")

    animation_files = wigner_files[1:1:end]
    n_frames = length(animation_files)

    fig = Figure(size = (900, 700), fontsize = 16)

    time_obs = Observable("t = 0.0")
    wigner_obs = Observable(zeros(nx, np))

    if run_sim
        ax = Axis(fig[1, 1],
                xlabel = L"\text{Położenie}\; x",
                ylabel = L"\text{Pęd} \;p",
                title = time_obs,
                titlesize = 25,
                limits = ((-5., 5.), (-12., 12.)),
                xlabelsize = 25,
                ylabelsize = 25)

        hm = heatmap!(ax, x_unique, p_unique, wigner_obs,
                        colormap = :RdBu,
                        colorrange = (-0.2, 0.2))

        Colorbar(fig[1, 2], hm, label = L"\varrho(x,p; t)", labelsize = 25)

        gif_filename = "../graphics/wdf_evolution_E0_0.3_nu_0014.gif"
        record(fig, gif_filename, 1:n_frames; framerate =5) do frame_idx
            filename = animation_files[frame_idx]

            try
                step_str = match(r"wigner_(\d+)\.dat", filename).captures[1]
                step = parse(Int, step_str)
                time_val = step * dt

                data = readdlm(joinpath(output_dir, filename))
                wigner_real = data[:, 3]

                W = reshape(wigner_real, np, nx)'
                W_vis = W

                time_obs[] = @sprintf("Funkcja Wignera (t = %.3f)", time_val)
                wigner_obs[] = W_vis

                if frame_idx % max(1, n_frames÷20) == 0
                    progress = round(100 * frame_idx / n_frames, digits=1)
                    println("Progress: $progress% (frame $frame_idx/$n_frames)")
                end
            catch e
                println("Warning: Error processing frame $frame_idx ($filename): $e")
            end
        end
    end
end

# create_wigner_animation()

# using GLMakie
# using DelimitedFiles

function plot_wigner_3d(x_coords, p_coords, W;
                        scaling_factor=0.3,
                        colorrange=(-0.32, 0.32))

    α = scaling_factor
    W_scaled = sign.(W) .* asinh.(abs.(W) / α) * α

    GLMakie.activate!()

    β = 0.01
    wigner_scale = ReversibleScale(
        w ->  asinh(w / β) / log(10),
        w -> β * sinh(log(10) * w)
    )

    fig = Figure(size=(1200, 800))

    # Definiujemy limity jawnie, aby użyć ich do pozycjonowania ścianek
    x_lims = (-3.95, 2.45)
    p_lims = (-14.5, 14.5)
    z_lims = (-0.32, 0.32)

    # x_lims = (-2.95, 2.8)
    # p_lims = (-14.5, 14.5)
    # z_lims = (-0.32, 0.32)

    ax3d = Axis3(fig[1, 1],
                 xlabel=L"x \; (\text{a.u.})",
                 ylabel=L"p \; (\text{a.u.})",
                 zlabel=L"\varrho(x,p) \; (\text{a.u.})",
                 xticklabelsize = 25, yticklabelsize = 25, zticklabelsize = 25,
                 title=L"t = 9.25 \times 10^{4} \; \text{a.u.}",
                 titlesize=30,
                 zlabeloffset = 60,
                 xlabelsize=30,
                 ylabelsize=30,
                 zlabelsize=30,
                 limits = (x_lims, p_lims, z_lims),
                 )

    # Główny wykres powierzchniowy funkcji Wignera
    surf = surface!(ax3d, x_coords, p_coords, W_scaled,
                   colormap=:RdBu,
                   colorscale = wigner_scale,
                   colorrange=colorrange,
                   shading=true,
                   transparency=true,
                   alpha=0.8)

    # Mapowanie płaskie (podłoga)
    z_offset = z_lims[1]
    Z_flat = fill(z_offset, length(x_coords), length(p_coords))
    heatmap_surf = surface!(ax3d, x_coords, p_coords, Z_flat,
                           color=W_scaled,
                           colorscale = wigner_scale,
                           colormap=:RdBu,
                           colorrange=colorrange,
                           shading=false,
                           transparency=false)

    # --- OBLICZANIE ROZKŁADÓW BRZEGOWYCH (Całkowanie numeryczne) ---
    # KROKI siatki (zakładamy równomierną siatkę)
    dx = x_coords[2] - x_coords[1]
    dp = p_coords[2] - p_coords[1]

    # P(x) = \int W(x,p) dp (suma wzdłuż kolumn/wierszy pędu)
    # W ma wymiary (nx, np), więc sumujemy po drugim wymiarze (p)
    P_x = sum(W, dims=2)[:] .* dp

    # P(p) = \int W(x,p) dx
    # Sumujemy po pierwszym wymiarze (x)
    P_p = sum(W, dims=1)[:] .* dx

    max_z_display = 0.25
    P_x_plot = (P_x ./ maximum(P_x)) .* max_z_display .+ z_lims[1]
    P_p_plot = (P_p ./ maximum(P_p)) .* max_z_display .+ z_lims[1]

    # --- RYSOWANIE NA ŚCIANKACH ---
    # 1. Rozkład położenia P(x) na tylnej ściance (p = p_lims[2])
    p_wall = fill(p_lims[2], length(x_coords))
    lines!(ax3d, x_coords, p_wall, P_x_plot.+0.32,
           color=:black, linewidth=4, label=L"P(x)")

    # 2. Rozkład pędu P(p) na lewej ściance (x = x_lims[1])
    x_wall = fill(x_lims[2], length(p_coords))
    lines!(ax3d, x_wall, p_coords, P_p_plot.+0.32,
           color=:darkred, linewidth=4, label=L"P(p)")

    # ---
    Colorbar(fig[1, 2], surf;
             label=L"\varrho(x,p; t)",
             labelsize=30, ticklabelsize = 25)

    return fig, ax3d
end

function load_and_plot_wigner_3d(filename; kwargs...)
    data = readdlm(filename)
    x_coords = data[:, 1]
    p_coords = data[:, 2]
    wigner_real = data[:, 3]

    x_unique = sort(unique(x_coords))
    p_unique = sort(unique(p_coords))
    nx, np = length(x_unique), length(p_unique)

    W = reshape(wigner_real, np, nx)'

    return plot_wigner_3d(x_unique, p_unique, W;
                          kwargs...)
end

# fig, ax3d = load_and_plot_wigner_3d("../build_gc_model/output/wigner_00000096000.dat")
# fig, ax3d = load_and_plot_wigner_3d("../build_godbeer_higher_p0/output/wigner_00000096200.dat")
#display(fig)
#save("../graphics/GC/WDF_3d.png", fig)

## function that determines what percent of the WDF is in the canonical form / barrier / tautomerical form
function get_percent_of_WDF(directory::String)
    output_dir = "$(directory)/output/"
    isdir(output_dir) || error("Output directory not found: $output_dir")

    wigner_files = filter(
        f -> startswith(f, "wigner_") && endswith(f, ".dat"),
        readdir(output_dir)
    )

    sort!(wigner_files)

    # take every 50th snapshot
    snap4 = wigner_files[1:1:end]

    # ============================================================
    # Read grid once
    # ============================================================

    data = readdlm(joinpath(output_dir, wigner_files[1]))

    x_unique = sort(unique(data[:, 1]))
    p_unique = sort(unique(data[:, 2]))

    nx = length(x_unique)
    np = length(p_unique)

    dx = x_unique[2] - x_unique[1]
    dp = p_unique[2] - p_unique[1]

    dA = dx * dp

    # ============================================================
    # Region masks
    # ============================================================

    # can_mask = is_at ? x_unique .< -0.51 : x_unique .< -1.03
    # bar_mask = is_at ? (-0.51 .<= x_unique) .& (x_unique .< 1.21) : (-1.03 .<= x_unique) .& (x_unique .< 1.15)
    # tau_mask = is_at ? x_unique .>= 1.21 : x_unique .>= 1.15
    can_mask = x_unique .< -0.51
    bar_mask = (-0.51 .<= x_unique) .& (x_unique .< 1.21)
    tau_mask = x_unique .>= 1.21

    # ============================================================
    # Arrays
    # ============================================================
    # signed quasi-probability
    # P_can = Float64[]
    # P_bar = Float64[]
    # P_tau = Float64[]
    # negativity
    # Neg_total = Float64[]
    # ============================================================
    # Main loop

    # absolute localization
    L_can = Float64[]
    L_bar = Float64[]
    L_tau = Float64[]
    # ============================================================

    for filename in snap4

        raw = readdlm(joinpath(output_dir, filename))

        W = reshape(raw[:, 3], np, nx)'

        # --------------------------------------------------------
        # Signed populations
        # --------------------------------------------------------

        # Pcan = sum(W[can_mask, :]) * dA
        # Pbar = sum(W[bar_mask, :]) * dA
        # Ptau = sum(W[tau_mask, :]) * dA

        # push!(P_can, Pcan)
        # push!(P_bar, Pbar)
        # push!(P_tau, Ptau)

        # --------------------------------------------------------
        # Absolute localization
        # --------------------------------------------------------

        abs_total = sum(abs.(W)) * dA

        Lcan = sum(abs.(W[can_mask, :])) * dA / abs_total
        Lbar = sum(abs.(W[bar_mask, :])) * dA / abs_total
        Ltau = sum(abs.(W[tau_mask, :])) * dA / abs_total

        push!(L_can, Lcan)
        push!(L_bar, Lbar)
        push!(L_tau, Ltau)

        # # --------------------------------------------------------
        # # Negativity volume
        # # --------------------------------------------------------

        # neg = sum(abs.(W) .- W) * dA / 2

        # push!(Neg_total, neg)
    end

    t = collect(1:length(snap4))./20

    return (
        L_can, L_bar, L_tau,t
    )
end

function plot_percent_of_WDF(;is_at = true, is_tau_init = false)
    # canonical
    fig1 = Figure(size = (1000, 500))

    ax1 = Axis(
        fig1[1,1],
        xlabel = L"t \; (10^3\ \mathrm{a.u.})",
        ylabel = L"\mathcal{P}_{\Omega_{\text{C}}}(t)",
        title = L"\Omega_{\text{C}}",
        titlesize = 25,
        xlabelsize = 28,
        ylabelsize = 28,
        xticklabelsize = 22,
        yticklabelsize = 22
    )

    L_can01, L_bar01, L_tau01, t = get_percent_of_WDF("build_01")
    L_can02, L_bar02, L_tau02, t = get_percent_of_WDF("build_02")
    L_can03, L_bar03, L_tau03, t = get_percent_of_WDF("build_03")
    L_can04, L_bar04, L_tau04, t = get_percent_of_WDF("build_04")
    L_can05, L_bar05, L_tau05, t = get_percent_of_WDF("build_05")
    L_can0005, L_bar0005, L_tau0005, t = get_percent_of_WDF("build_0005")
    lines!(ax1, t, L_can0005, label = L"E_0 = 0.0005 \; \text{a.u.}", linewidth = 2.0, color = :skyblue4)
    lines!(ax1, t, L_can01, label = L"E_0=0.01 \; \text{a.u.}", linewidth = 2.0, color = :limegreen)
    lines!(ax1, t, L_can02, label = L"E_0=0.02 \; \text{a.u.}", linewidth = 2.0, color = :deepskyblue3)
    lines!(ax1, t, L_can03, label = L"E_0 = 0.03 \; \text{a.u.}", linewidth = 2.0, color = :palevioletred3)
    lines!(ax1, t, L_can04, label = L"E_0=0.04 \; \text{a.u.}", linewidth =2.0, color = :navajowhite4)
    lines!(ax1, t, L_can05, label = L"E_0=0.05 \; \text{a.u.}", linewidth = 2.0, color = :indianred4)

    Legend(fig1[2,1], ax1, labelsize = 28, orientation = :horizontal, framevisible = false, nbanks = 2)

    fig2 = Figure(size = (800, 500))
    ax2 = Axis(fig2[1,1],xlabel = L"t \; (10^3\ \mathrm{a.u.})",ylabel = L"\mathcal{P}_{\Omega_{B}}(t)",title = L"\Omega_{{\text{B}}}", titlesize = 25,xlabelsize = 28,ylabelsize = 28,xticklabelsize = 22,yticklabelsize = 22)
    lines!(ax2, t, L_bar0005, label = L"E_0 = 0.0005 \; \text{a.u.}", linewidth = 2.0, color = :skyblue4)
    lines!(ax2, t, L_bar01, label = L"E_0=0.01 \; \text{a.u.}", linewidth = 2.0, color = :limegreen)
    lines!(ax2, t, L_bar02, label = L"E_0=0.02 \; \text{a.u.}", linewidth = 2.0, color = :deepskyblue3)
    lines!(ax2, t, L_bar03, label = L"E_0 = 0.03 \; \text{a.u.}", linewidth = 2.0, color = :palevioletred3)
    lines!(ax2, t, L_bar04, label = L"E_0=0.04 \; \text{a.u.}", linewidth = 2.0, color = :navajowhite4)
    lines!(ax2, t, L_bar05, label = L"E_0=0.05 \; \text{a.u.}", linewidth = 2.0, color = :indianred4)
    Legend(fig2[2,1], ax2, labelsize = 28, orientation = :horizontal, framevisible = false, nbanks = 2)

    fig3 = Figure(size = (800, 500))
    ax3 = Axis(fig3[1,1],xlabel = L"t \; (10^3\ \mathrm{a.u.})",ylabel = L"\mathcal{P}_{\Omega_{T}}(t)",title = L"\Omega_{{\text{T}}}", titlesize = 25,xlabelsize = 28,ylabelsize = 28,xticklabelsize = 22,yticklabelsize = 22)
    lines!(ax3, t, L_tau0005, label = L"E_0 = 0.0005 \; \text{a.u.}", linewidth = 2.0, color = :skyblue4)
    lines!(ax3, t, L_tau01, label = L"E_0=0.01 \; \text{a.u.}", linewidth = 2.0, color = :limegreen)
    lines!(ax3, t, L_tau02, label = L"E_0=0.02 \; \text{a.u.}", linewidth = 2.0, color = :deepskyblue3)
    lines!(ax3, t, L_tau03, label = L"E_0 = 0.03 \; \text{a.u.}", linewidth = 2.0, color = :palevioletred3)
    lines!(ax3, t, L_tau04, label = L"E_0=0.04 \; \text{a.u.}", linewidth = 2.0, color = :navajowhite4)
    lines!(ax3, t, L_tau05, label = L"E_0=0.05 \; \text{a.u.}", linewidth = 2.0, color = :indianred4)
    Legend(fig3[2,1], ax3, labelsize = 28, orientation = :horizontal, framevisible = false, nbanks = 2)
    if is_at
        if is_tau_init
            save("../graphics/AT/fraction_wdf_tau.png", fig2)
        else
            save("../graphics/AT/fraction_wdf_can.png", fig1)
            save("../graphics/AT/fraction_wdf_bar.png", fig2)
            save("../graphics/AT/fraction_wdf_tau.png", fig3)
        end
    else
        if is_tau_init
            save("../graphics/GC/fraction_wdf_tau.png", fig2)
        else
            save("../graphics/GC/fraction_wdf.png", fig2)
        end
    end
end

# ===== function that plots the potential function in time =====
function get_potential_simulation()
    E0005 = 0.0005
    E01 = 0.01
    E02 = 0.02
    E03 = 0.03
    E04 = 0.04
    E05 = 0.05
    alpha = 1.963
    omega = [7.256652979759199e-6,7.2566529797592e-5,0.00012094421632931999,0.000193510746126912,0.00024188843265863998,0.000290266119190368,0.00048377686531727996,0.0009675537306345599,0.00145133059595184,0.0019351074612691198,0.0024188843265864,0.00290266119190368,0.0036283264898796,0.0048377686531728,0.006047210816466,0.0072566529797592,0.0084660951430524,0.009312704657357639]
    atomic_time_per_ps = 41_341.37333518211
    a = 0.02069;
    b = -0.005255;
    c = -0.04138;
    d = 0.01577;
    e = 0.03
    v = range(-2, 2, length = 100)
    t_ps = range(0, 1, length = 800)
    x = v .* alpha
    Vx = @. a * v^4 + b * v^3 + c * v^2 + d * v + e

    potential_01 = Observable(copy(Vx))
    potential_02 = Observable(copy(Vx))
    potential_03 = Observable(copy(Vx))
    potential_04 = Observable(copy(Vx))
    potential_05 = Observable(copy(Vx))
    potential_0005 = Observable(copy(Vx))
    title = Observable("")
    fig = Figure(size = (900, 600))
    ax = Axis(fig[1, 1];
        xlabel = L"x \; \text{(a.u.)}",
        ylabel = L"U(x,t) = U_{\text{b}}(x)+U_{\text{e}}(x,t) \; \text{(a.u.)}",
        title = title,
        xlabelsize = 30,
        titlesize = 27,
        ylabelsize = 30,
        xticklabelsize=20,
        yticklabelsize =20,
    )
    ## if doing different E0
    # lines!(ax, x, potential_0005; color = :crimson, linewidth = 2, label = L"E_0=0.275\;\text{V/nm}")
    # lines!(ax, x, potential_01; color = :navajowhite, linewidth = 2, label = L"E_0=5.708\;\text{V/nm}")
    # lines!(ax, x, potential_02; color = :orangered3, linewidth = 2, label = L"E_0=11.140\;\text{V/nm}")
    # lines!(ax, x, potential_03; color = :gold4, linewidth = 2, label = L"E_0=16.573\;\text{V/nm}")
    # lines!(ax, x, potential_04; color = :chartreuse4, linewidth = 2, label = L"E_0=22.006\;\text{V/nm}")
    # lines!(ax, x, potential_05; color = :cyan2, linewidth = 2, label = L"E_0=27.163\;\text{V/nm}")

    ## if doing different ν
    lines!(ax, x, potential_0005; color = :crimson, linewidth = 2, label = L"\nu=0.3\;\text{THz}")
    lines!(ax, x, potential_01; color = :navajowhite, linewidth = 2, label = L"\nu=12.0\;\text{THz}")
    lines!(ax, x, potential_02; color = :orangered3, linewidth = 2, label = L"\nu=20.0\;\text{THz}")
    lines!(ax, x, potential_03; color = :gold4, linewidth = 2, label = L"\nu=80.0\;\text{THz}")
    lines!(ax, x, potential_04; color = :chartreuse4, linewidth = 2, label = L"\nu=150.0\;\text{THz}")
    lines!(ax, x, potential_05; color = :cyan2, linewidth = 2, label = L"\nu=350.0\;\text{THz}")


    lines!(ax, x, Vx; color = :steelblue, linewidth = 2, linestyle = :dash, label = L"E_0 = 0; \; U_{\text{b}}(x)")
    axislegend(ax; position = :rt, labelsize=25, framevisible = false)

    field_bound = abs(E0005) * maximum(abs, x)
    # ylims!(ax, minimum(Vx) - field_bound, maximum(Vx) + field_bound)
    ylims!(ax, -0.1, 0.1)
    xlims!(ax, first(x), last(x))

    gif_filename = "../graphics/potential_diff_nu_E03.gif"
    mkpath(dirname(gif_filename))
    record(fig, gif_filename, eachindex(t_ps); framerate = 7) do frame
        time_ps = t_ps[frame]
        time_au = time_ps * atomic_time_per_ps
        ## if different E0
        # potential_0005[] = Vx .- E0005 .* x .* sin(2*π*omega[1] * time_au)
        # potential_01[] = Vx .- E01 .* x .* sin(2*π*omega[1] * time_au)
        # potential_02[] = Vx .- E02 .* x .* sin(2*π*omega[1] * time_au)
        # potential_03[] = Vx .- E03 .* x .* sin(2*π*omega[1] * time_au)
        # potential_04[] = Vx .- E04 .* x .* sin(2*π*omega[1] * time_au)
        # potential_05[] = Vx .- E05 .* x .* sin(2*π*omega[1] * time_au)
        # if different ν
        potential_0005[] = Vx .- E03 .* x .* sin(2*π*omega[1] * time_au)
        potential_01[] = Vx .- E03 .* x .* sin(2*π*omega[5] * time_au)
        potential_02[] = Vx .- E03 .* x .* sin(2*π*omega[6] * time_au)
        potential_03[] = Vx .- E03 .* x .* sin(2*π*omega[9] * time_au)
        potential_04[] = Vx .- E03 .* x .* sin(2*π*omega[12] * time_au)
        potential_05[] = Vx .- E03 .* x .* sin(2*π*omega[16] * time_au)
        title[] = "Potential evolution (t = $(round(time_ps, digits = 3)) ps, E0=19.0 V/nm)"
    end
    return gif_filename
end
# get_potential_simulation()
# using DelimitedFiles

function trapz1d(y, x)
    sum(diff(x) .* (y[2:end] .+ y[1:end-1]) ./ 2)
end

function transmission_series(directory; xP, dt=10.0)
    output_dir = directory
    files = filter(f -> startswith(f, "wigner_") && endswith(f, ".dat"),
                   readdir(output_dir))
    sort!(files; by = file -> parse(Int, match(r"wigner_(\d+)\.dat", file).captures[1]))
    isempty(files) && error("No Wigner snapshots found in $output_dir")

    times = Float64[]
    P = Float64[]

    for file in files
        data = readdlm(joinpath(output_dir, file))
        x = sort(unique(data[begin:end, 1]))
        p = sort(unique(data[begin:end, 2]))
        (first(x) < xP < last(x)) || error("xP is outside the x grid")

        # Snapshot rows contain x, p, W; reconstruct W as x × p.
        W = permutedims(reshape(data[begin:end, 3], length(p), length(x)))

        # Integrate over p to obtain the position density.
        rho = [trapz1d(vec(W[ix, :]), p) for ix in eachindex(x)]

        # Interpolate rho at xP, then integrate from xP to the right edge.
        i = searchsortedlast(x, xP)
        rhoP = rho[i] + (rho[i+1] - rho[i]) * (xP - x[i]) / (x[i+1] - x[i])
        x_tail = vcat(xP, x[i+1:end])
        rho_tail = vcat(rhoP, rho[i+1:end])
        push!(P, trapz1d(rho_tail, x_tail))

        step = parse(Int, match(r"wigner_(\d+)\.dat", file).captures[1])
        push!(times, step * dt)
    end

    return times, P
end

# t, P = transmission_series("build_01"; xP=0.367)
function get_transmission()
    t, P01 = transmission_series("build_01"; xP=0.0)
    t, P02 = transmission_series("build_02"; xP=0.0)
    t, P03 = transmission_series("build_03"; xP=0.0)
    t, P04 = transmission_series("build_04"; xP=0.0)
    t, P05 = transmission_series("build_05"; xP=0.0)
    t, P0005 = transmission_series("build_0005"; xP=0.0)
    fig = Figure(size = (800, 600))
    ax = Axis(fig[1,1], xlabel = L"t \; \text{(a.u.)}", ylabel = L"P(t)", xlabelsize = 28, ylabelsize = 28)
    lines!(ax, t, P0005, label = L"E_0 = 0.0005 \; \text{a.u.}")
    lines!(ax, t, P01, label = L"E_0 = 0.1 \; \text{a.u.}")
    lines!(ax, t, P02, label = L"E_0 = 0.2 \; \text{a.u.}")
    lines!(ax, t, P03, label = L"E_0 = 0.3 \; \text{a.u.}")
    lines!(ax, t, P04, label = L"E_0 = 0.4 \; \text{a.u.}")
    lines!(ax, t, P05, label = L"E_0 = 0.5 \; \text{a.u.}")
    Legend(fig[2,1], ax, labelsize = 28, framevisible = false, orientation = :horizontal, nbanks = 2)
    save("../graphics/probability.png", fig)
    return fig
end
# get_transmission()

# get transmission for different ω values - same E0=0.0005 a.u.
# 7.256652979759199e-6, 7.2566529797592e-5, 0.00012094421632931999, 0.000193510746126912, 0.00024188843265863998, 0.000290266119190368, 0.00048377686531727996, 0.0009675537306345599, 0.00145133059595184, 0.0019351074612691198, 0.0024188843265864, 0.00290266119190368, 0.0036283264898796, 0.0048377686531728, 0.006047210816466, 0.0072566529797592
function get_transmission_diff_omegas()
    E0 = [0.00053479, 0.011104192, 0.021673594, 0.032242996, 0.042812398, 0.05284701]
    ν = ["7.256653e-06", "7.256653e-05", "0.00012094422", "0.00019351075", "0.00024188843", "0.00029026612", "0.00048377687", "0.00096755373", "0.0014513306", 0.0019351075, 0.0024188843, 0.0029026612, 0.0036283265, 0.0048377687, 0.0060472108, 0.007256653, 0.0084660951, 0.0093127047]
    # t009, P009 = transmission_series("../build/output_E0_$(E0[4])_nu_$(ν[18])"; xP=0.0)
    # t008, P008 = transmission_series("../build/output_E0_0.00053479_nu_0.0084660951"; xP=0.0)
    # t007, P007 = transmission_series("../build/output_E0_0.00053479_nu_0.007256653"; xP=0.0)
    # t006, P006 = transmission_series("../build/output_E0_0.00053479_nu_0.0060472108"; xP=0.0)
    # t0048, P0048 = transmission_series("../build/output_E0_0.00053479_nu_0.0048377687"; xP=0.0)
    # t0036, P0036 = transmission_series("../build/output_E0_0.00053479_nu_0.0036283265"; xP=0.0)
    # t0029, P0029 = transmission_series("../build/output_E0_$(E0[4])_nu_$(ν[12])"; xP = 0.0)
    # t0024, P0024 = transmission_series("../build/output_E0_0.00053479_nu_0.0024188843"; xP=0.0)
    # t0019, P0019 = transmission_series("../build/output_E0_0.00053479_nu_0.0019351075"; xP=0.0)
    # t0014, P0014 = transmission_series("../build/output_E0_0.00053479_nu_0.0014513306"; xP=0.0)
    # t0009, P0009 = transmission_series("../build/output_E0_$(E0[4])_nu_$(ν[8])"; xP=0.0)
    # t00048, P00048 = transmission_series("../build/output_E0_0.00053479_nu_0.00048377687"; xP=0.0)
    # t00029, P00029 = transmission_series("../build/output_E0_0.00053479_nu_0.00029026612"; xP=0.0)
    # t00024, P00024 = transmission_series("../build/output_E0_0.00053479_nu_0.00024188843"; xP=0.0)
    # t00019, P00019 = transmission_series("../build/output_E0_0.00053479_nu_0.00019351075"; xP=0.0)
    # t00012, P00012 = transmission_series("../build/output_E0_0.00053479_nu_0.00012094422"; xP=0.0)
    # t00007, P00007 = transmission_series("../build/output_E0_0.00053479_nu_7.256653e-05"; xP=0.0)
    t000007, P000007 = transmission_series("../build/output_E0_$(E0[4])_nu_$(ν[1])"; xP=0.0)
    t000007_E6, P000007_E6 = transmission_series("../build/output_E0_$(E0[6])_nu_$(ν[1])"; xP=0.0)
    t000007_E1, P000007_E1 = transmission_series("../build/output_E0_$(E0[1])_nu_$(ν[1])"; xP=0.0)
    fig = Figure(size = (800, 600))
    ax = Axis(fig[1,1], xlabel = L"t \; \text{(ps)}", ylabel = L"P(t)",
        # title = L"E_0=19.0 \;\text{V/nm}", titlesize = 25,
        xlabelsize = 28, ylabelsize = 28, xticklabelsize = 24, yticklabelsize = 24)
    # FIR
    lines!(ax, t000007_E1./(1e05).*2.4188, P000007_E1, label = L"\nu = 0.3 \; \text{THz}, \; E_0 = 0.27 \; \text{V/nm}")
    lines!(ax, t000007./(1e05).*2.4188, P000007, label = L"\nu = 0.3 \; \text{THz}, \; E_0 = 19.0 \;\text{V/nm}")
    lines!(ax, t000007_E6./(1e05).*2.4188, P000007_E6, label = L"\nu = 0.3 \; \text{THz}, \; E_0 = 27.0 \;\text{V/nm}")
    # lines!(ax, t00007./(1e05).*2.4188, P00007, label = L"\nu = 3.0 \; \text{THz}")
    # lines!(ax, t00012./(1e05).*2.4188, P00012, label = L"\nu = 5.0 \; \text{THz}")
    # lines!(ax, t00019./(1e05).*2.4188, P00019, label = L"\nu = 8.0 \; \text{THz}")
    # lines!(ax, t00024./(1e05).*2.4188, P00024, label = L"\nu = 10.0 \; \text{THz}")
    # lines!(ax, t00029./(1e05).*2.4188, P00029, label = L"\nu = 12.0 \; \text{THz}")
    # lines!(ax, t00048./(1e05).*2.4188, P00048, label = L"\nu = 20.0 \; \text{THz}")
    # lines!(ax, t0009./(1e05).*2.4188, P0009, label = L"\nu = 40.0 \; \text{THz}")
    # lines!(ax, t0014./(1e05).*2.4188, P0014, label = L"\nu = 60.0 \; \text{THz}")
    # lines!(ax, t0019./1e03, P0019, label = L"\nu = 80.0 \; \text{THz}")
    # lines!(ax, t0024./(1e05).*2.4188, P0024, label = L"\nu = 100.0 \; \text{THz}")
    # lines!(ax, t0029./(1e05).*2.4188, P0029, label = L"\nu = 120.0 \; \text{THz}")
    # lines!(ax, t0036./(1e05).*2.4188, P0036, label = L"\nu = 150.0 \; \text{THz}")
    # lines!(ax, t0048./(1e05).*2.4188, P0048, label = L"\nu = 200.0 \; \text{THz}")
    # lines!(ax, t006./(1e05).*2.4188, P006, label = L"\nu = 250.0 \; \text{THz}")
    # lines!(ax, t007./(1e05).*2.4188, P007, label = L"\nu = 300.0 \; \text{THz}")
    # lines!(ax, t008./(1e05).*2.4188, P008, label = L"\nu = 350.0 \; \text{THz}")
    # lines!(ax, t009./(1e05).*2.4188, P009, label = L"\nu = 385.0 \; \text{THz}")
    Legend(fig[2,1], ax, labelsize = 28, framevisible = false, orientation = :horizontal, nbanks = 4)
    save("../graphics/probability_0.3-E0diff.png", fig)
    return fig
end
# get_transmission_diff_omegas()
### What kind of frequencies are we talking about? [THz]
# [0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 1.0, 2.0, 3.0, 5.0, 8.0, 10.0, 12.0, 14.0, 15.0, 16.0, 17.0, 20.0, 40.0, 60.0, 80.0, 100.0, 120.0, 150.0, 200.0, 250.0, 300.0, 385.0]
const ATOMIC_TIME_PER_PS = 41_341.37333518211

function find_transmission_output(data_dir, E0, nu)
    isdir(data_dir) || error("Simulation data directory does not exist: $data_dir")

    matches = String[]
    for entry in readdir(data_dir)
        name_match = match(r"^output_E0_([^_]+)_nu_([^_]+)$", entry)
        isnothing(name_match) && continue
        folder_E0, folder_nu = parse.(Float64, name_match.captures)
        if isapprox(folder_E0, E0; rtol = 1e-6, atol = 1e-12) &&
           isapprox(folder_nu, nu; rtol = 1e-6, atol = 1e-12)
            push!(matches, joinpath(data_dir, entry))
        end
    end

    isempty(matches) && error("No simulation output found for E0=$E0 a.u. and nu=$nu a.u. in $data_dir")
    length(matches) == 1 || error("Multiple simulation outputs match E0=$E0 a.u. and nu=$nu a.u.: $(join(matches, ", "))")
    return only(matches)
end

function plot_transmission_curves(curves; title, save_path)
    isempty(curves) && error("Select at least one simulation curve to plot")

    fig = Figure(size = (850, 600))
    ax = Axis(fig[1, 1];
        xlabel = L"t \; \text{(ps)}",
        ylabel = L"P(t)",
        title = title,
        titlesize = 24,
        xlabelsize = 28,
        ylabelsize = 28,
        xticklabelsize = 24,
        yticklabelsize = 24,
    )
    for curve in curves
        lines!(ax, curve.time_ps, curve.transmission; label = curve.label)
    end
    Legend(fig[2, 1], ax; labelsize = 18, framevisible = false,
        orientation = :horizontal, nbanks = min(length(curves), 3))

    if !isnothing(save_path)
        mkpath(dirname(save_path))
        save(save_path, fig)
    end
    return fig
end

"""
    get_transmission_for_nu(E0; nus_thz, data_dir, xP, dt, save_path)

Plot transmission curves for a fixed field strength `E0` and selected frequencies
in THz. Simulation folders are matched using their `E0` and atomic-unit `nu`
values in the folder names.
"""
function get_transmission_for_nu(E0::Real; nus_thz, data_dir = "/home/marta/Documents/code/Proton_dynamics_in_DNA/moyal_solver/build/",
        xP = 0.0, dt = 10.0,
        save_path = "/home/marta/Documents/code/Proton_dynamics_in_DNA/moyal_solver/graphics/transmission_vs_nu_E0_$(E0).png")
    isfinite(E0) || throw(ArgumentError("E0 must be finite"))
    frequencies = Float64.(collect(nus_thz))
    isempty(frequencies) && throw(ArgumentError("nus_thz must contain at least one frequency"))
    all(nu -> isfinite(nu) && nu > 0, frequencies) ||
        throw(ArgumentError("Frequencies in nus_thz must be finite and positive"))

    curves = map(frequencies) do nu_thz
        nu_au = nu_thz / ATOMIC_TIME_PER_PS
        directory = find_transmission_output(data_dir, Float64(E0), nu_au)
        t, P = transmission_series(directory; xP, dt)
        (time_ps = t ./ ATOMIC_TIME_PER_PS, transmission = P,
            label = "ν = $(nu_thz) THz")
    end
    return plot_transmission_curves(curves;
        title = "Transmission for E0 = $(E0) a.u.",
        save_path)
end

"""
    get_transmission_for_E0(nu_thz; E0s, data_dir, xP, dt, save_path)

Plot transmission curves for a fixed frequency `nu_thz` in THz and selected
field strengths `E0s` in atomic units.
"""
function get_transmission_for_E0(nu_thz::Real; E0s, data_dir = "/home/marta/Documents/code/Proton_dynamics_in_DNA/moyal_solver/build/",
        xP = 0.0, dt = 10.0,
        save_path = joinpath(@__DIR__, "..", "graphics", "transmission_vs_E0_nu_$(nu_thz)THz.png"))
    isfinite(nu_thz) && nu_thz > 0 ||
        throw(ArgumentError("nu_thz must be finite and positive"))
    field_strengths = Float64.(collect(E0s))
    isempty(field_strengths) && throw(ArgumentError("E0s must contain at least one field strength"))
    all(isfinite, field_strengths) ||
        throw(ArgumentError("Values in E0s must be finite"))

    nu_au = Float64(nu_thz) / ATOMIC_TIME_PER_PS
    curves = map(field_strengths) do E0
        directory = find_transmission_output(data_dir, E0, nu_au)
        t, P = transmission_series(directory; xP, dt)
        (time_ps = t ./ ATOMIC_TIME_PER_PS, transmission = P,
            label = "E0 = $(E0) a.u.")
    end
    return plot_transmission_curves(curves;
        title = "Transmission for nu = $(nu_thz) THz",
        save_path)
end
# get_transmission_for_nu(0.05284701; nus_thz=[3.0, 5.0, 8.0, 10.0, 12.0, 14.0, 15.0, 16.0, 17.0])
get_transmission_for_E0(12; E0s=[0.00053479, 0.032242996, 0.05284701])
# E0 = 0.00053479, 0.011104192, 0.021673594, 0.032242996, 0.042812398, 0.05284701
