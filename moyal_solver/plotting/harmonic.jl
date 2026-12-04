using CairoMakie
using DelimitedFiles



function model_at(x)
    a_can, b_can, c_can = 0.01548757014342916, 0.0544195348802887, 0.04817678375503837
    a_bar, b_bar, c_bar = -0.010377758242695038, 0.007613726939775605, 0.0310333936186076
    a_tau, b_tau, c_tau = 0.0125386460155263, -0.04565578211748337, 0.0619375921034291
    if x < -0.51
        return a_can .* x .^ 2 + b_can .* x + c_can
    elseif x < 1.21
        return a_bar .* x .^ 2 + b_bar .* x + c_bar
    else
        return a_tau .* x .^ 2 + b_tau .* x + c_tau
    end
end

function model_gc(x)
    a_can, b_can, c_can = 0.006457467585167605, 0.03131130708309966, 0.03979932858576989
    a_bar, b_bar, c_bar = -0.006425438605566449, 0.0038910266591298437, 0.025223914926830745
    a_tau, b_tau, c_tau = 0.013406834311699567, -0.044575846347551726, 0.05473263795143025

    if x < -1.03
        return a_can .* x .^ 2 + b_can .* x + c_can .-0.0018
    elseif x < 1.15
        return a_bar .* x .^ 2 + b_bar .* x + c_bar .-0.0018
    else
        return a_tau .* x .^ 2 + b_tau .* x + c_tau .-0.0018
    end
end


function plot_wigner_snapshots(; is_harmonic::Bool=false, is_gc::Bool=false, is_at::Bool=true)
    if is_at
        output_dir = "../build_at_short_sim/output/"
    elseif is_gc
        output_dir = "../build_gc_model_tautomeric/output/"
    end
    isdir(output_dir) || error("Output directory not found: $output_dir")

    wigner_files = filter(f -> startswith(f, "wigner_") && endswith(f, ".dat"),
                         readdir(output_dir))
    sort!(wigner_files)

    # ======== wczytanie siatki z pierwszego pliku =================================
    data      = readdlm(joinpath(output_dir, wigner_files[1]))
    x_unique  = sort(unique(data[:, 1]))
    p_unique  = sort(unique(data[:, 2]))
    nx, np    = length(x_unique), length(p_unique)

    # ======== potencjał i poziomice Hamiltonianu ==============================
    if is_harmonic
        m      = 1.0
        Vx     = @. 0.5 * x_unique^2
        levels = range(0, 20, length=11)
        label  = "HO"
    elseif is_gc
        m  = 1836.0
        V1, V2      = 0.1617, 0.082
        a1_gc, a2_gc = 0.305, 0.755
        r1, r2      = -2.7, 2.1
        Vx     = @. V1*(exp(-2a1_gc*(x_unique-r1)) - 2exp(-a1_gc*(x_unique-r1))) +
                    V2*(exp(-2a2_gc*(r2-x_unique)) - 2exp(-a2_gc*(r2-x_unique))) + 0.166 + 0.00019
        levels = range(0, 0.1, length=15)
        label  = "GC"
        limits = ((-4., 2.7), (-11.5, 11.5))
        potential(x) = model_gc(x)
    elseif is_at
        m  = 1836.0
        levels = range(0, 0.1, length=15)
        label  = "AT"
        limits = ((-3.3, 2.85), (-12.5, 12.5))
        potential(x) = model_at(x)
    else
        error("Wybierz jeden potencjał: is_harmonic, is_gc lub is_at")
    end
    H = [(p^2)/(2m) + model_at(x) for p in p_unique, x in x_unique]

    # =========== zakres kolorów z próbki plików ==========================
    sample = wigner_files[1:max(1, length(wigner_files)÷10):end]
    w_min, w_max = mapreduce(
        f -> extrema(readdlm(joinpath(output_dir, f))[:, 3]),
        (a, b) -> (min(a[1], b[1]), max(a[2], b[2])),
        sample
    )
    println("Wigner range: $(round(w_min, digits=4)) to $(round(w_max, digits=4))")

    # =========== cztery pierwsze snapshoty ==========================
    wigner_files = filter(f -> startswith(f, "wigner_") && endswith(f, ".dat"),
                         readdir(output_dir))
    sort!(wigner_files)
    snap4        = wigner_files[1:40:min(1000, length(wigner_files))]
    # snap4        = wigner_files[1:6:min(800, length(wigner_files))]

    fig = Figure(size=(1000, 1200)) # for long sims
    # fig = Figure(size = (900, 800)) # short sims
    β = 0.01
    wigner_scale = ReversibleScale(
        w ->  asinh(w / β) / log(10),
        w -> β * sinh(log(10) * w)
    )

    for (idx, filename) in enumerate(snap4)
        row, col = divrem(idx - 1, 2) .+ 1          # (1,1) (1,2) (2,1) (2,2)
        titles = [L"t = 0.0 \text{ a.u.}", L"t = 2\times 10^3 \text{ a.u.}", L"t = 4\times 10^3\text{ a.u.}", L"t = 6\times 10^3\text{ a.u.}", L"t = 8\times 10^3\text{ a.u.}", L"t = 10\times 10^3\text{ a.u.}"]
        # titles = [L"t = 0.0 \text{ a.u.}", L"t = 200.0 \text{ a.u.}", L"t = 400.0\text{ a.u.}", L"t = 600.0\text{ a.u.}"]

        step     = parse(Int, match(r"wigner_(\d+)\.dat", filename).captures[1])
        t_val    = step * dt
        W        = reshape(readdlm(joinpath(output_dir, filename))[:, 3], np, nx)'

        ax = Axis(fig[row, col],
                  xlabel       = L"x \; (\text{a.u.})",
                  ylabel       = L"p \; (\text{a.u.})",
                  title        = titles[idx],
                  titlesize    = 30,
                  xlabelsize   = 30,
                  ylabelsize   = 30,
                  yticks = [-10., -5., 0., 5., 10.],
                  xticks = [-2., 0., 2.],
                  xticklabelsize = 25,
                  yticklabelsize = 25,
                  limits       = limits
                  )

        hm = heatmap!(ax, x_unique, p_unique, W;
        colormap   = :RdBu,
        colorscale = wigner_scale,
                      colorrange = (-0.32, 0.32))

        contour!(ax, x_unique, p_unique, H';
                 levels    = levels,
                 linewidth = 1.2,
                 color     = :gray,
                 alpha     = 0.4)

        col == 2 && Colorbar(fig[row, col+1], hm;
                             label     = L"\varrho(x,p;\,t)\; (\text{a.u.})",
                             labelsize = 30, ticks = [-0.2, -0.1, 0.0, 0.1, 0.2], ticklabelsize = 25)
    end

    out_dir  = "/home/marta/Documents/Proton_dynamics_in_DNA/moyal_solver/graphics/$label"
    mkpath(out_dir)
    out_file = joinpath(out_dir, "wigner_snapshots_model_AT_tau_init.png")
    # out_file = joinpath(out_dir, "wigner_snapshots_model_short_sim.png")
    save(out_file, fig; px_per_unit=2)
    println("Zapisano: $out_file")
end

# plot_wigner_snapshots(; is_harmonic=false, is_gc=true, is_at=false)##
##
function create_nonclassicality_plot(;is_at::Bool = true, isnot_sole_nonclassicality::Bool = false)
    stats_file = is_at ? "../build_at_model/output/stats.dat" : "../build_gc_model/output/stats.dat"
    if !isfile(stats_file)
        println("Stats file not found, skipping nonclassicality plot")
        return nothing
    end
    nonclass_filename = is_at ? "../graphics/AT/nonclassicality.pdf" : "../graphics/GC/nonclassicality.pdf"

    data = readdlm(stats_file, skipstart = 1)
    t = data[:, 2]
    x = data[:, 3]
    p = data[:, 4]
    delta = size(data, 2) >= 8 ? data[:, 8] : zeros(length(t))

    fig = Figure(size = (1000, 500))
    ## ====== axis delta ========
    ax = Axis(fig[1, 1],
              xlabel = L"t \;\; (10^3\text{ a.u.)} ",
              ylabel = L"\delta_{\mathrm{W}}(t)",
            #   title = L"\text{Ewolucja nieklasyczności stanu kwantowego}",
              titlesize = 30,
                      xlabelsize = 35,leftspinecolor = :purple, yticklabelcolor = :purple, ylabelcolor = :purple, ytickcolor = :purple,
                      ylabelsize = 35, xticklabelsize = 30, yticklabelsize = 30)
    if isnot_sole_nonclassicality
        ## ====== axis x ========
        ax1_color = :royalblue1
        ax1 = Axis(fig[1,1], xlabel = L"t\; \;(10^3\text{ a.u.})", ylabel = L"\langle x\rangle\; (\text{a.u.})",
        xlabelsize = 35, ylabelsize = 35, xticklabelsize = 30, yticklabelsize = 30, yaxisposition = :right,
        yticklabelcolor = ax1_color, ylabelcolor = ax1_color, ytickcolor = ax1_color, ylabelpadding  = 70)

        hidexdecorations!(ax1)

        ## ====== axis p ========
        ax2_color = :crimson
        ax2 = Axis(fig[1,1], ylabel = L"\langle p \rangle\; \text{(a.u.)}", ylabelsize = 35, titlesize = 30,
        yticklabelsize = 30, yaxisposition = :right, rightspinecolor = ax2_color,
        yticklabelcolor = ax2_color, ylabelcolor = ax2_color, ytickcolor = ax2_color)
        hidexdecorations!(ax2)
        if is_at
            ylims!(ax1, -2.8, 0.0)
            ylims!(ax2, -7.5, 9.0) # for at
        else
            ylims!(ax1, -4.2, 0.0)
            ylims!(ax2, -9.5, 13.0) # for gc
        end
            ## exp vals
        lines!(ax1, t/1e03, x, color = :royalblue1, linewidth = 4)
        lines!(ax2, t/1e03, p, color = :crimson, linewidth = 4)
        nonclass_filename = is_at ? "../graphics/AT/nonclassicality_exp.pdf" : "../graphics/GC/nonclassicality_exp.pdf"
    end
    ## ==== delta
    lines!(ax, t/1e03, delta, linewidth = 6, color = :purple)
    hlines!(ax, [0], color = :black, linestyle = :dash, alpha = 0.5)

    # display(fig)

    nonclass_dir = dirname(nonclass_filename)
    if !isdir(nonclass_dir)
        mkpath(nonclass_dir)
        println("Created directory: $nonclass_dir")
    end
    save(nonclass_filename, fig)
    return fig
end
# create_nonclassicality_plot(;is_at = true, isnot_sole_nonclassicality = true)
##

alpha = 1.963
a4 = 0.0207
a3 = -0.0053
a2 = -0.0414
a1 = 0.0158
a0 = 0.0312


function plot_Godbeer_AT_potential()
    x_unique = range(-3.25, 2.9, 300)
    p_unique = range(-15.5, 15.5, 200)
    # v_unique = x_unique./alpha

    t = 0.0
    # Vx = @. a4 * v_unique^4 + a3 * v_unique^3 + a2 * v_unique^2 + a1 * v_unique + a0
    m = 1836
    H = [(p^2)/(2m) + model_at(x) for p in p_unique, x in x_unique]

    Emin = 0
    Emax = 0 + 0.1
    levels = range(Emin, Emax, length=15)

    fig = Figure(size=(1000, 400))

    ax1 = Axis(fig[1,1],
               xlabel = L"$x$ \text{ (a.u.)}",
               ylabel = L"U^{\mathrm{A-T}}(x) \; \text{(a.u.)}",
               title = L"\text{Przybliżenie harmoniczne A-T}",
               xlabelsize = 27,
               ylabelsize = 27, titlesize = 25, xticklabelsize = 20, yticklabelsize = 20,
               limits = ((-3.25, 2.9), (-0.001, 0.035)))
    lines!(ax1, x_unique, model_at, linewidth=3, color=:blue)

    ax2 = Axis(fig[1,2],
               xlabel = L"$x$ \text{ (a.u.)}",
               ylabel = L"$p$ \text{ (a.u.)}",
               title = L"\text{Hamiltonian w przestrzeni fazowej}",
               xlabelsize = 27,limits = ((-2.95, 2.8), (-15.5, 15.5)),
               ylabelsize = 27, titlesize = 25, xticklabelsize = 20, yticklabelsize = 20)
    contour!(ax2, x_unique, p_unique, H', levels=levels, linewidth=1.5)

# bands symbolizing Ωs
    Ω_C = -3.3:0.1:-0.5
    Ω_B = -0.5:0.1:1.2
    Ω_T = 1.2:0.1:2.9
    lines!(ax1, Ω_C, [-0.0005], color = :lightskyblue, linewidth = 8.)
    lines!(ax1, Ω_T, [-0.0005], color = :springgreen4, linewidth = 8.)
    lines!(ax1, Ω_B, [-0.0005], color = :gray60, linewidth = 8.)

    text!(ax1, -1.9, 0.003; text =  L"\Omega_{\mathrm{C}}", fontsize = 25)
    text!(ax1, 0.2, 0.003; text =  L"\Omega_{\mathrm{B}}", fontsize = 25)
    text!(ax1, 1.85, 0.003; text =  L"\Omega_{\mathrm{T}}", fontsize = 25)

    display(fig)
    save("../graphics/hamiltonian_model_at.pdf", fig)
    return fig
end

# plot_Godbeer_AT_potential()

##
function plot_Slocombe_GC_potential()
    V1 = 0.1617
    V2 = 0.082
    a1 = 0.305
    a2 = 0.755
    r1 = -2.7
    r2 = 2.1
    m = 1836
    x_unique = range(-4.4, 2.6, 300)
    p_unique = range(-15.5, 15.5, 200)

    t = 0.0
    Vx = @. V1 * (exp(-2 * a1 * (x_unique - r1)) - 2 * exp(-a1 * (x_unique - r1))) + V2 * (exp(-2 * a2 * (r2 - x_unique)) - 2 * exp(-a2 * (r2 - x_unique))) + 0.166 + 0.00019
    H = [(p^2)/(2m) + model_gc(x) for p in p_unique, x in x_unique]

    Emin = 0
    Emax = 0 + 0.1
    levels = range(Emin, Emax, length=15)

    fig = Figure(size=(1000, 400))

    ax1 = Axis(fig[1,1],
               xlabel = L"$x$ \text{ (a.u.)}",
               ylabel = L"U^{\mathrm{G-C}}(x) \; \text{(a.u.)}",
               title = L"\text{Przybliżenie harmoniczne G-C}",
               xlabelsize = 27,
               ylabelsize = 27, titlesize = 25, xticklabelsize = 20, yticklabelsize = 20,
               limits = ((-4.4, 2.6), (-0.001, 0.026)))
    lines!(ax1, x_unique, model_gc, linewidth=3, color=:blue)
    # text!(ax1, -3.7, 0.024; text = L"\text{(a)}", fontsize = 30)

    ax2 = Axis(fig[1,2],
               xlabel = L"$x$ \text{ (a.u.)}",
               ylabel = L"$p$ \text{ (a.u.)}",
               title = L"\text{Hamiltonian w przestrzeni fazowej}",
               xlabelsize = 27,limits = ((-3.8, 2.4), (-15.5, 15.5)),
               ylabelsize = 27, titlesize = 25, xticklabelsize = 20, yticklabelsize = 20)
    contour!(ax2, x_unique, p_unique, H', levels=levels, linewidth=1.5)
# bands symbolizing Ωs
    Ω_C = -4.4:0.1:-1.0
    Ω_B = -1.0:0.1:1.11
    Ω_T = 1.1:0.1:2.7
    lines!(ax1, Ω_C, [-0.0005], color = :orange, linewidth = 8.)
    lines!(ax1, Ω_T, [-0.0005], color = :plum2, linewidth = 8.)
    lines!(ax1, Ω_B, [-0.0005], color = :gray60, linewidth = 8.)

    text!(ax1, -2.7, 0.0015; text =  L"\Omega_{\mathrm{C}}", fontsize = 25)
    text!(ax1, -0.1, 0.0015; text =  L"\Omega_{\mathrm{B}}", fontsize = 25)
    text!(ax1, 1.7, 0.0015; text =  L"\Omega_{\mathrm{T}}", fontsize = 25)

    # display(fig)
    save("../graphics/hamiltonian_model_gc.pdf", fig)
    return fig
end
# plot_Slocombe_GC_potential()
## exp values
## have to have more points for this to be konkretne wyniki
function get_exp_vals()
    data0005 = readdlm("build_0005/output/stats.dat", skipstart = 1)
    data01 = readdlm("build_01/output/stats.dat", skipstart = 1)
    data02 = readdlm("build_02/output/stats.dat", skipstart = 1)
    data03 = readdlm("build_03/output/stats.dat", skipstart = 1)
    data04 = readdlm("build_04/output/stats.dat", skipstart = 1)
    data05 = readdlm("build_05/output/stats.dat", skipstart = 1)
    t = data01[:, 2]

    fig = Figure(size = (1000, 500))
    ax1_color = :royalblue1
    ax = Axis(fig[1,1], xlabel = L"t\; \;(10^3\text{ a.u.})", ylabel = L"\langle x\rangle\; (\text{a.u.})",
    xlabelsize = 40, ylabelsize = 40, xticklabelsize = 30, yticklabelsize = 30,
    leftspinecolor = ax1_color, yaxisposition = :left,
    yticklabelcolor = ax1_color, ylabelcolor = ax1_color, ytickcolor = ax1_color)
    ax2_color = :crimson
    ax2 = Axis(fig[1,1], ylabel = L"\langle p \rangle\; \text{(a.u.)}", ylabelsize = 40, titlesize = 30,
    yticklabelsize = 30, yaxisposition = :right, rightspinecolor = ax2_color,
    yticklabelcolor = ax2_color, ylabelcolor = ax2_color, ytickcolor = ax2_color)
    hidexdecorations!(ax2)
    # ylims!(ax2, 8, 10)

    scatter!(ax, data01[:, 2]/1e03, data01[:, 3], color = :navajowhite2, label = L"E_0=0.01 \; \text{a.u.}")
    scatter!(ax, data02[:, 2]/1e03, data02[:, 3], color = :darkred, label = L"E_0=0.02 \; \text{a.u.}")
    lines!(ax, data03[:, 2]/1e03, data03[:, 3], color = :orange1, linewidth =2, label = L"E_0=0.03 \; \text{a.u.}")
    lines!(ax, data04[:, 2]/1e03, data04[:, 3], color = :chartreuse4, linewidth = 2, label = L"E_0=0.04 \; \text{a.u.}")
    lines!(ax, data05[:, 2]/1e03, data05[:, 3], color = :turquoise4, linewidth = 2, label = L"E_0=0.05 \; \text{a.u.}")
    lines!(ax, data0005[:, 2]/1e03, data0005[:, 3], color = :darkviolet, linewidth = 2, label = L"E_0=0.0005 \; \text{a.u.}")
    # lines!(ax2, t/1e03, data01[:, 4], color = ax2_color, linewidth = 4)
    Legend(fig[1,2], ax, labelsize = 20, framevisible = false, orientation = :vertical)
    # display(fig)
    save("graphics/exp_vals.png", fig)
end
# get_exp_vals()

## create trajectory of xp values
function get_traj_of_exp_vals(is_at::Bool = true)
    if is_at
        m = 1836
        x_unique = range(-3.8, 2.8, 300)
        p_unique = range(-12.5, 12.5, 200)

        t = 0.0
        Emin = 0
        Emax = 0 + 0.1
        levels = range(Emin, Emax, length=20)

    else
        x_unique = range(-4.15, 2.8, 300)
        p_unique = range(-12.5, 12.5, 200)

        t = 0.0
        m = 1836

        Emin = 0
        Emax = 0 + 0.1
        levels = range(Emin, Emax, length=20)
    end
    H = is_at ? [(p^2)/(2m) + model_at(x) for p in p_unique, x in x_unique] : [(p^2)/(2m) + model_gc(x) for p in p_unique, x in x_unique]
    # data = is_at ? readdlm("../build_at_model/output/stats.dat", skipstart = 1) : readdlm("../build_gc_model/output/stats.dat", skipstart = 1)
    data0005 = readdlm("build_0005/output/stats.dat", skipstart = 1)
    data01 = readdlm("build_01/output/stats.dat", skipstart = 1)
    data02 = readdlm("build_02/output/stats.dat", skipstart = 1)
    data03 = readdlm("build_03/output/stats.dat", skipstart = 1)
    data04 = readdlm("build_04/output/stats.dat", skipstart = 1)
    data05 = readdlm("build_05/output/stats.dat", skipstart = 1)
    t = data01[:, 2]

    contour_cmap = :viridis
    trajectory_color = (:midnightblue, 0.9)
    start_point_color = :coral1
    # -------------------------------

    fig = Figure(size=(800, 500))
    title = is_at ? L"\text{A-T}" : L"\text{G-C}"
    ax2 = Axis(fig[1,1],
               xlabel = L"x \; \text{(a.u.)}",
               ylabel = L"p \; (\text{a.u.})",
               title = title,
               xlabelsize = 30,
               ylabelsize = 30, titlesize = 30,
               xticklabelsize = 24, yticklabelsize = 24,
               limits = is_at ? ((-2.95, 2.8), (-12.5, 12.5)) :  ((-4.1, 2.4), (-12.5, 12.5))
               )

    contour!(ax2, x_unique, p_unique, H', levels=levels, linewidth=1.2, alpha = 0.4, colormap = contour_cmap)

    # lines!(ax2, x, p, label = "trajektoria wartości oczekiwanych", color = trajectory_color, linewidth = 3.5)
    lines!(ax2, data01[:, 3], data01[:, 4], color = :navajowhite2, linewidth = 2, label = L"E_0=0.01 \; \text{a.u.}")
    lines!(ax2, data02[:, 3], data02[:, 4], color = :darkred, linewidth = 2, label = L"E_0=0.02 \; \text{a.u.}")
    lines!(ax2, data03[:, 3], data03[:, 4], color = :orange1, linewidth =2, label = L"E_0=0.03 \; \text{a.u.}")
    lines!(ax2, data04[:, 3], data04[:, 4], color = :chartreuse4, linewidth = 2, label = L"E_0=0.04 \; \text{a.u.}")
    lines!(ax2, data05[:, 3], data05[:, 4], color = :turquoise4, linewidth = 2, label = L"E_0=0.05 \; \text{a.u.}")
    lines!(ax2, data0005[:, 3], data0005[:, 4], color = :darkviolet, linewidth = 2, label = L"E_0=0.0005 \; \text{a.u.}")

    # scatter!(ax2, [-1.1], [5.4], color=start_point_color, markersize=15, label="centrum początkowego gaussianu")

    Legend(fig[2,1], ax2, position=:lb, framevisible = false, labelsize = 24, orientation = :horizontal, nbanks = 2)

    # display(fig)
    if is_at
        save("graphics/AT/trajectory.png", fig)
    else
        save("graphics/GC/trajectory.png", fig)
    end
    return fig
end
# get_traj_of_exp_vals(false)
##
function get_traj_harmonic_oscillator()
    x_unique = range(-5.2, 5.2, 200)
    p_unique = range(-5.2, 5.2, 200)
    m = 1
    H = [(p.^2)/(2m) + 0.5 * x.^2 for p in p_unique, x in x_unique]
    data = readdlm("../build2_HO/output/stats.dat", skipstart = 1)
    t = data[:, 2]
    x = data[:, 3]
    p = data[:, 4]
    Emin = 0
    Emax = 0 + 7.
    levels = range(Emin, Emax, length=15)
    contour_cmap = :viridis
    trajectory_color = (:midnightblue, 0.9)
    start_point_color = :coral1
    fig = Figure(size=(800, 500))
    ax2 = Axis(fig[1,1],
               xlabel = L"x \; \text{(a.u.)}",
               ylabel = L"p \; (\text{a.u.})",
            #    title = title,
               xlabelsize = 25,
               ylabelsize = 25, titlesize = 25,
               xticklabelsize = 20, yticklabelsize = 20,
               limits = ((-2.7, 2.7), (-2.7, 2.7))
               )
    contour!(ax2, x_unique, p_unique, H', levels=levels, linewidth=1.5, alpha = 0.5, colormap = contour_cmap)
    lines!(ax2, x, p, label = "trajekroria wartości oczekiwanych", color = trajectory_color, linewidth = 3.5)

    scatter!(ax2, [-1.0], [1.], color=start_point_color, markersize=15, label="centrum początkowego gaussianu")
    Legend(fig[2,1], ax2, position=:lb, framevisible = false, labelsize = 24, orientation = :horizontal, nbanks = 2)
    save("../graphics/HO_trajectory.pdf", fig)
    return fig
end
# get_traj_harmonic_oscillator()
