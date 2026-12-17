using CairoMakie
using DelimitedFiles
using Printf

# ── ścieżki: moyal_solver/{build, plotting, graphics} ─────────────────────────
const ROOT     = dirname(@__DIR__)
const BUILD    = joinpath(ROOT, "build")
const ANALYSIS = joinpath(BUILD, "analysis")
const GRAPHICS = joinpath(ROOT, "graphics")
mkpath(GRAPHICS)

# ── jednostki ─────────────────────────────────────────────────────────────────
# E0 i ν w nazwach plików oraz w meanP_*/Pmax_* są w SI: E0 [V/nm], ν [THz].
# Wewnątrz plików P_t_*, spectrum_*, bohr_* czas i częstość kołowa ω są w a.u.
const AU_TIME_S   = 2.4188843265857e-17
const AU_TIME_PS  = AU_TIME_S * 1e12          # a.u. czasu -> ps
const AU_FREQ_THZ = 1e-12 / AU_TIME_S         # a.u. częstotliwości ν -> THz ≈ 41341.37

ω_to_THz(ω) = ω / (2π) * AU_FREQ_THZ          # ω [a.u.] -> ν [THz]

loadcols(path) = readdlm(path, ' '; comments = true, comment_char = '#')

function savefig(fig, name)
    save(joinpath(GRAPHICS, name * ".png"), fig; px_per_unit = 2)
    save(joinpath(GRAPHICS, name * ".pdf"), fig)
end

# ── odnajdywanie przebiegów (nazwy plików parsowane z katalogu) ──────────────
function find_runs(; dir = ANALYSIS)
    runs = NamedTuple[]
    for f in readdir(dir)
        m = match(r"^P_t_E0_(.+)_nu_(.+)\.dat$", f)
        m === nothing && continue
        push!(runs, (E0 = parse(Float64, m[1]), nu = parse(Float64, m[2]),   # V/nm, THz
                     file = joinpath(dir, f), tag = "E0_$(m[1])_nu_$(m[2])"))
    end
    sort!(runs, by = r -> (r.E0, r.nu))
end

function get_run(E0, nu; rtol = 1e-5)   # E0 [V/nm], nu [THz]
    for r in find_runs()
        isapprox(r.E0, E0; rtol = rtol, atol = 1e-12) && isapprox(r.nu, nu; rtol = rtol) && return r
    end
    error("Brak przebiegu E0=$E0 V/nm, nu=$nu THz w $ANALYSIS")
end

label_run(r) = @sprintf("E₀ = %.3g V/nm, ν = %.3g THz", r.E0, r.nu)

# ── 1. P(t) ──────────────────────────────────────────────────────────────────
"""P(t) dla jednego przebiegu (E0 w V/nm, nu w THz)."""
function plot_P_t(E0, nu; save_fig = true)
    r = get_run(E0, nu)
    d = loadcols(r.file)
    fig = Figure(size = (800, 450))
    ax = Axis(fig[1, 1]; xlabel = L"t \; \text{[ps]}", ylabel = L"P(t)",
        xlabelsize = 25, ylabelsize = 25,
        title = label_run(r), titlesize = 20)
    lines!(ax, d[:, 1] .* AU_TIME_PS, d[:, 2])
    save_fig && savefig(fig, "P_t_" * r.tag)
    fig
end

"""Nałożone P(t): wybierz stałe E0 [V/nm] (różne ν) albo stałe nu [THz] (różne E0)."""
function plot_P_t_multi(; E0 = nothing, nu = nothing, save_fig = true)
    runs = filter(find_runs()) do r
        (E0 === nothing || isapprox(r.E0, E0; rtol = 1e-5, atol = 1e-12)) &&
        (nu === nothing || isapprox(r.nu, nu; rtol = 1e-5))
    end
    isempty(runs) && error("Brak pasujących przebiegów")
    fig = Figure(size = (900, 500))
    ax = Axis(fig[1, 1]; xlabel = L"t \;\text{[ps]}", ylabel = L"P(t)",
        xlabelsize = 25, ylabelsize = 25)
    for r in runs
        d = loadcols(r.file)
        lines!(ax, d[:, 1] .* AU_TIME_PS, d[:, 2]; label = label_run(r))
    end
    axislegend(ax; position = :rt)
    save_fig && savefig(fig, "P_t_multi_" * (E0 === nothing ? "" : "E0_$(E0)") * (nu === nothing ? "" : "_nu_$(nu)"))
    fig
end

# ── 2. ⟨P⟩(ν) i P_max(ν) dla różnych E0 ──────────────────────────────────────
function load_scan(prefix)   # meanP / Pmax  ->  E0 [V/nm] => macierz [ν_THz, wartość, ...] posortowana po ν
    out = Dict{Float64, Matrix{Float64}}()
    for f in readdir(ANALYSIS)
        m = match(Regex("^$(prefix)_E0_(.+)\\.dat\$"), f)
        m === nothing && continue
        d = loadcols(joinpath(ANALYSIS, f))
        d = d[sortperm(d[:, 1]; alg = MergeSort), :]
        keep = [i == size(d, 1) || d[i, 1] != d[i + 1, 1] for i in 1:size(d, 1)]  # duplikaty: ostatni wygrywa
        out[parse(Float64, m[1])] = d[keep, :]
    end
    out
end

# yfac: mnożnik kolumny y (np. AU_TIME_PS przy zamianie a.u. -> ps)
function plot_scan(prefix, ycol, ylabel, name; yfac = 1.0, logx = false, save_fig = true)
    scan = load_scan(prefix)
    isempty(scan) && error("Brak plików $(prefix)_E0_*.dat w $ANALYSIS")
    fig = Figure(size = (850, 500))
    ax = Axis(fig[1, 1]; xlabel = L"ν \;\text{[THz]}", ylabel = ylabel, xlabelsize =25, ylabelsize = 20,
            xscale = logx ? log10 : identity)
    for E0 in sort(collect(keys(scan)))
        d = scan[E0]
        sel = logx ? d[:, 1] .> 0 : trues(size(d, 1))
        scatterlines!(ax, d[sel, 1], yfac .* d[sel, ycol];        # ν już w THz
                      label = @sprintf("E₀ = %.3g V/nm", E0), markersize = 7)
    end
    axislegend(ax; position = :rt)
    save_fig && savefig(fig, name)
    fig
end

plot_meanP(; kw...) = plot_scan("meanP", 2, "⟨P⟩", "meanP_vs_nu"; kw...)
plot_Pmax(;  kw...) = plot_scan("Pmax",  2, "P_max", "Pmax_vs_nu"; kw...)
plot_tPmax(; kw...) = plot_scan("Pmax",  3, "t(P_max) [ps]", "tPmax_vs_nu"; yfac = AU_TIME_PS, kw...)

# ── 3. widmo |Π(ν)| ──────────────────────────────────────────────────────────
"""
Widmo numeryczne z `spectrum_<tag>.dat` (+ opcjonalnie analityczne i częstości Bohra).
E0 w V/nm, nu w THz. `fmax_THz`: górna granica osi; `bohr_min`: minimalna waga |a_k* a_l P_kl|.
"""
function plot_spectrum(E0, nu; fmax_THz = nothing, logy = true, show_drive = true,
                       show_analytic = true, show_bohr = true, bohr_min = 1e-4, save_fig = true)
    r = get_run(E0, nu)
    sp = joinpath(ANALYSIS, "spectrum_" * r.tag * ".dat")
    d = loadcols(sp)
    f = ω_to_THz.(d[:, 1]); A = d[:, 4]                 # ω w pliku jest w a.u.
    i0 = logy ? 2 : 1                                   # pomiń ω=0 w skali log
    fig = Figure(size = (900, 500))
    ax = Axis(fig[1, 1]; xlabel = "ν [THz]", ylabel = "|Π(ω)|", title = label_run(r),
              yscale = logy ? log10 : identity)
    lines!(ax, f[i0:end], A[i0:end]; label = "numerycznie z P(t)")

    ap = joinpath(ANALYSIS, "spectrum_analytic_" * r.tag * ".dat")
    if show_analytic && isfile(ap)
        da = loadcols(ap)
        lines!(ax, ω_to_THz.(da[i0:end, 1]), da[i0:end, 4]; linestyle = :dash, label = "wzór analityczny")
    end
    bp = joinpath(ANALYSIS, "bohr_" * r.tag * ".dat")
    if show_bohr && isfile(bp)
        db = loadcols(bp)
        sel = (db[:, 4] .> bohr_min) .& (db[:, 3] .> 0)
        vlines!(ax, ω_to_THz.(abs.(db[sel, 3])); color = (:gray, 0.4), linewidth = 0.8)   # ω_kl w a.u.
    end
    show_drive && nu > 0 && vlines!(ax, nu; color = :red, linestyle = :dot, label = "ν pola")  # nu już w THz
    xlims!(ax, 0, fmax_THz === nothing ? maximum(f) : fmax_THz)
    axislegend(ax; position = :rt)
    save_fig && savefig(fig, "spectrum_" * r.tag)
    fig
end

# ── 4. widmo liczone w Julii (opcjonalnie: bez średniej, okno Hanninga) ──────
"""Π(ω) = ∫ P(t) e^{-iωt} dt (trapezy); t w a.u. Zwraca (ν_THz, |Π|)."""
function spectrum_from_P(t, P; nω = 4000, ωmax = π / (t[2] - t[1]), mean_sub = true, hann = false)
    T = t[end] - t[1]
    Q = copy(P)
    mean_sub && (Q .-= sum(0.5 .* (P[1:end-1] .+ P[2:end]) .* diff(t)) / T)
    hann && (Q .*= 0.5 .* (1 .- cos.(2π .* (t .- t[1]) ./ T)))
    ω = range(0, ωmax; length = nω)
    Π = [sum(0.5 * (Q[i] * cis(-w * t[i]) + Q[i+1] * cis(-w * t[i+1])) * (t[i+1] - t[i])
             for i in 1:length(t)-1) for w in ω]
    ω_to_THz.(ω), abs.(Π)
end

function plot_spectrum_julia(E0, nu; kw...)
    r = get_run(E0, nu)
    d = loadcols(r.file)
    f, A = spectrum_from_P(d[:, 1], d[:, 2]; kw...)
    fig = Figure(size = (900, 450))
    ax = Axis(fig[1, 1]; xlabel = L"\nu \; \text{[THz]}", ylabel = L"|\Pi|",
        xlabelsize = 25, ylabelsize = 25,
        title = label_run(r), titlesize = 20)
    lines!(ax, f, A)
    nu > 0 && vlines!(ax, nu; color = :red, linestyle = :dot)
    savefig(fig, "spectrum_julia_" * r.tag)
    fig
end

# ── uruchomienie: julia plotting/plot_analysis.jl ────────────────────────────
if abspath(PROGRAM_FILE) == @__FILE__
    runs = find_runs()
    println("Znaleziono ", length(runs), " przebiegów")
    for r in runs
        plot_P_t(r.E0, r.nu)
        plot_spectrum(r.E0, r.nu; fmax_THz = 60)
    end
    isempty(load_scan("meanP")) || plot_meanP()
    isempty(load_scan("Pmax"))  || plot_Pmax()
end
