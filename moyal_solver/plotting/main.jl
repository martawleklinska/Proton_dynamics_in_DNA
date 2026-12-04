using CairoMakie, DelimitedFiles, Printf
using StatsBase
# using GLMakie
# 0.275-27.45 V/nm
# # prawdopodobieństwo w danym obszarze
# transformata fouriera częstotliwościwa - zobaczyć u maćka, co on tam zrobił
# uśredniony współczynnik transmisji - rys 7
# reżim nieliniowy i optyki silnych pól (fotochemia) netężenie lasera - I\in (1e10, 1e14) W/cm^2
const dt = 10.  # time step
##
##
## 3 D WDF

# plot_percent_of_WDF()
## FFT delta
# using FFTW
function find_spectral_peaks(freqs, power;
        n_peaks        = 3,
        min_freq       = nothing,
        min_prominence = 0.05)

    # Próg dolny: jeśli nie podano, pomijamy DC (f = 0)
    f_min = isnothing(min_freq) ? freqs[2] : min_freq
    mask  = freqs .>= f_min

    f_masked = freqs[mask]
    p_masked = power[mask]

    threshold = min_prominence * maximum(p_masked)

    # Wykrywanie lokalnych maksimów (sąsiad z obu stron mniejszy)
    is_peak = falses(length(p_masked))
    for i in 2:(length(p_masked) - 1)
        if p_masked[i] > p_masked[i-1] &&
           p_masked[i] > p_masked[i+1] &&
           p_masked[i] >= threshold
            is_peak[i] = true
        end
    end

    peak_freqs  = f_masked[is_peak]
    peak_powers = p_masked[is_peak]

    # Sortuj malejąco po amplitudzie, zwróć n_peaks pierwszych
    order       = sortperm(peak_powers; rev = true)
    n           = min(n_peaks, length(order))

    return peak_freqs[order[1:n]], peak_powers[order[1:n]]
end

function get_fft_delta(; is_at::Bool = true, isnot_sole_nonclassicality::Bool = false)
    stats_file = is_at ? "moyal_solver/build_at_model/output/stats.dat" :
                         "moyal_solver/build_gc_model/output/stats.dat"
    if !isfile(stats_file)
        println("Stats file not found, skipping nonclassicality plot")
        return nothing
    end

    nonclass_filename = is_at ? "moyal_solver/graphics/AT/nonclassicality_fft.pdf" :
                                "moyal_solver/graphics/GC/nonclassicality_fftw.pdf"

    data = readdlm(stats_file, skipstart = 1)
    t     = data[40:end, 2]
    x     = data[:, 3]
    p     = data[:, 4]
    delta = size(data, 2) >= 8 ? data[40:end, 8] : zeros(length(t))

    # ======== FFT =====================================

    N  = length(t)
    dt = (t[end] - t[1]) / (N - 1)        # zakładamy równomierne próbkowanie

    # Transformata i odpowiadające jej częstotliwości
    delta_fft  = fft(delta)                # zespolone widmo
    freqs      = fftfreq(N, 1 / dt)       # wektor częstotliwości [1/jednostka czasu]

    # Jednostronne widmo amplitudowe (f >= 0)
    half      = freqs .>= 0
    freqs_pos = freqs[half]
    power     = abs.(delta_fft[half])
    power[2:end] .*= 2               # kompensacja jednostronności

    _, peak_idx = findmax(power[2:end])
    peak_freq   = freqs_pos[peak_idx + 1]
    peak_freqs, peak_powers = find_spectral_peaks(freqs_pos, power;
        n_peaks        = 3,
        min_prominence = 0.05,
    )

    fig = Figure(size = (900, 650))

    ax1 = Axis(fig[1, 1];
        xlabel = L"t \; \text{(a.u.)}",
        ylabel = L"\delta(t)",
        title  = is_at ? L"\text{Parametr nieklasyczności model AT}" : "Nieklasyczność – model GC",
        titlesize  = 20,
        xlabelsize = 20,
        ylabelsize = 20,
    )
    lines!(ax1, t, delta; color = :steelblue, linewidth = 1.5)

    ax2 = Axis(fig[2, 1];
        xlabel = L"\omega \; \text{(a.u.)}",
        ylabel = L"|\mathcal{F}_{t\to\omega}(\delta)|",
        title  = L"\text{Widmo amplitudowe} \; \delta",
        titlesize  = 20,
        xlabelsize = 20,
        ylabelsize = 20,
    )
    xlims!(ax2, 0.0, 0.01)
    # ylims!(ax2, 0.0, 30)
    lines!(ax2, freqs_pos, power; color = :crimson, linewidth = 1.5)

    vlines!(ax2, [peak_freq]; color = :orange, linestyle = :dash, linewidth = 1.5,
            label = "f_peak = $(round(peak_freq, digits=4))")
    colors = [:orange, :green, :purple]
    for (i, (f, a)) in enumerate(zip(peak_freqs, peak_powers))
        vlines!(ax2, [f];
            color     = colors[i],
            linestyle = :dash,
            linewidth = 1.5,
            label     = "f$(i) = $(round(f, digits=4))",
        )
        # Etykieta nad pikiem
        text!(ax2, f, a;
            text   = " f$(i)",
            color  = colors[i],
            fontsize = 11,
        )
    end
    axislegend(ax2; position = :rt, labelsize = 11)

    ax2.yscale = log10

    save(nonclass_filename, fig)
    # display(fig)
    println("Zapisano: $nonclass_filename")
    return fig
end
# get_fft_delta()
