import SNNModels: resample_spikes

# One vector of spike times (ms) per neuron, `Float32` or `Float64` (`SNNModels.Spiketimes` is the
# `Float32` case). Spike times are plotted in `Float64`: a `Float32` time is rounded to 0.25 ms at
# 2100 s and to 8 ms at 24 h.
const SpikeTrainsLike = AbstractVector{<:AbstractVector{<:Real}}

# Spike times of a population or stimulus, in `Float64` when SNNModels records them in
# `Float64` (`spiketimes(Float64, p; interval)`), in its default precision otherwise.
function _recorded_trains(p; interval = nothing)
    applicable(SNNModels.spiketimes, Float64, p) &&
        return SNNModels.spiketimes(Float64, p; interval)
    return SNNModels.spiketimes(p; interval)
end

"""
    raster(spiketimes::AbstractVector{<:AbstractVector{<:Real}}, t = nothing; markersize = 1)
    raster(P, t = nothing; kwargs...)

Raster plot of spike times in a new Makie figure. Returns a `Makie.FigureAxisPlot`
(destructure it as `fig, ax, plt = raster(...)`).

Two methods:

- `raster(spiketimes, t; markersize)`: `spiketimes` holds one vector of spike times in ms per neuron
  (`Float32` or `Float64`, e.g. a `Spiketimes` as returned by `spiketimes(pop)`). `t` is the time
  window `[t_start, t_end]` in ms (default `[0, latest spike]`). Neuron `n` is drawn on row `n`. Spike times are plotted in ms and the axis
  is labelled "Time (ms)". (Up to SNNPlots 0.2.10 `markersize` was positional and the label read
  "Time (s)".)
- `raster(P, t; kwargs...)`: `P` is a population, a stimulus, or a `NamedTuple` of them (for
  example `model.pop`). Creates a `Figure` and an `Axis` and calls [`raster!`](@ref) with the same
  arguments; see there for the keyword arguments. Time is shown in seconds.

The populations must record spikes: call `monitor!(pop, [:fire])` before the simulation.
At most 200 000 spikes are drawn; larger sets are randomly subsampled (with a warning) by
`SNNModels.resample_spikes`.

# Example
```julia
using SpikingNeuralNetworks
SNN.@load_units
E = SNN.Poisson(N = 50, param = SNN.PoissonParameter(10Hz))
SNN.monitor!(E, [:fire])
SNN.sim!([E]; duration = 1s)
fig, ax, plt = SNN.raster(E, 0:1s)       # population method, time axis in s
fig2, ax2, plt2 = SNN.raster(SNN.spiketimes(E))  # Spiketimes method
```
"""
function raster(spiketimes::SpikeTrainsLike, t = nothing, _markersize = 1; markersize = _markersize)
    t = isnothing(t) ? [0, maximum(vcat(spiketimes...))] : t
    X, Y = _raster(spiketimes, t)
    X, Y = resample_spikes(X, Y)
    fig, ax, plt = scatter(
        X,
        Y,
        markersize = markersize,
        color = :black,
        axis = (;
            xlabel = "Time (ms)",
            ylabel = "Neuron",
        ),
    )
    xlims!(ax, extrema(t))
    isempty(Y) || ylims!(ax, 0, maximum(Y) + 1)
    t = typeof(t) <: AbstractRange ? t[[1, end]] : t
    return Makie.FigureAxisPlot(fig, ax, plt)
end

"""
    raster!(ax::Axis, spiketimes::AbstractVector{<:AbstractVector{<:Real}}, t = nothing; markersize = 1, order = nothing, kwargs...)
    raster!(ax, P, t = nothing; interval = nothing, populations = nothing, names = nothing,
            every = 1, markersize = 1, order = [], kwargs...)

Draw a raster plot into the existing Makie axis `ax` and return the scatter plot object.

`Spiketimes` method: `spiketimes` holds one vector of spike times (ms) per neuron; `t` is the
window `[t_start, t_end]` (ms, default `[0, latest spike]`); `order` is an optional permutation
of the neurons (neuron `order[k]` is drawn on row `k`); remaining `kwargs` are passed to
`Makie.scatter!`. Times are plotted in ms.

Population method: `P` is a population/stimulus or a `NamedTuple` of them; populations are stacked
vertically, separated by red dashed lines, and labelled on the y axis with the first 10
characters of their `name`. Keyword arguments:
- `t` or `interval`: time window in ms (a range or a two-element vector); `t` has precedence.
  The x axis is in seconds (spike times are divided by `s`).
- `populations`: if given, `P` must be a single population and `populations` a vector of index
  vectors; each index set is drawn as a separate group, labelled with `names`
  (default `"pop_i"`). Without `populations`, `names` (if given) labels the populations,
  otherwise their `name` fields are used.
- `every = 1`: draw one spike out of `every`.
- `markersize = 1`: marker size.
- `order = []`: neuron order passed to the per-population raster.
- other `kwargs` are passed to `Makie.scatter!`.

Requires a `:fire` record on every population (`monitor!(pop, [:fire])`). The y-limits are set
on `ax`. (Up to SNNPlots 0.2.10 they were set on the current axis, `names` was ignored without
`populations`, the extra `kwargs` were dropped, and `raster!` was not exported.)

# Example
```julia
using SpikingNeuralNetworks, CairoMakie
SNN.@load_units
E = SNN.Poisson(N = 40, param = SNN.PoissonParameter(10Hz), name = "E")
I = SNN.Poisson(N = 10, param = SNN.PoissonParameter(20Hz), name = "I")
SNN.monitor!([E, I], [:fire])
SNN.sim!([E, I]; duration = 1s)
fig = Figure()
ax = Axis(fig[1, 1], xlabel = "Time (s)")
raster!(ax, (; E, I), 0:1s)
```
"""
function raster!(ax::Axis, spiketimes::SpikeTrainsLike, t = nothing; markersize=1, order=nothing, kwargs...)
    t = isnothing(t) ? [0, maximum(vcat(spiketimes...))] : t
    order = isnothing(order) ? eachindex(spiketimes) : order

    X, Y = _raster(spiketimes[order], t)
    X, Y = resample_spikes(X, Y)
    plt = scatter!(
        ax,
        X,
        Y;
        markersize = markersize,
        color = :black,
        kwargs...,
    )
    t = typeof(t) <: AbstractRange ? t[[1, end]] : t
    !isnothing(t) && xlims!(ax, extrema(t))
    isempty(Y) || ylims!(ax, 0, maximum(Y) + 1)
    return plt
end

function raster(P, t = nothing; kwargs...)
    if _backend == :Plots
        ax = plot(
            m = (1, :black),
            leg = :none,
            xaxis = ("Time (s)", (0, Inf)),
            yaxis = ("Neuron",),
            label = "",
        )
        return raster!(ax, P, t; kwargs...)
    elseif _backend == :Makie
        f = Figure()
        ax = Axis(f[1, 1], 
            xlabel = "Time (s)",
            ylabel = "Neuron",
        )
        plt = raster!(ax, P, t; kwargs...)
        return Makie.FigureAxisPlot(f, ax, plt)
    end
end


function raster!(
    ax,
    P,
    t = nothing;
    interval = nothing,
    populations = nothing,
    names = nothing,
    every = 1,
    markersize = 1,
    order::Vector = [],
    kwargs...,
)
    t = isnothing(t) ? interval : t
    if isnothing(populations)
        y0 = Int32[0]
        X = Float64[]
        Y = Float32[]
        user_names = names
        names = Vector{String}()
        P = typeof(P) <: AbstractPopulation ? [P] : [getfield(P, k) for k in keys(P)]
        for (k, p) in enumerate(P)
            x, y, _y0 = _raster(p, t; order)
            push!(names, isnothing(user_names) ? p.name : string(user_names[k]))
            append!(X, x)
            append!(Y, y .+ sum(y0))
            isempty(_y0) ? push!(y0, p.N) : (y0 = vcat(y0, _y0))
        end
    else
        @assert typeof(P) <: AbstractPopulation
        X, Y, y0 = _raster_populations(P, t; populations = populations)
        names = isnothing(names) ? ["pop_$i" for i = 1:length(P)] : names
    end

    X, Y = resample_spikes(X, Y)
    X = X ./ s

    plt = scatter!(
        ax,
        X[1:every:end],
        Y[1:every:end];
        color = :black,
        markersize,
        kwargs...,
    )
    t = typeof(t) <: AbstractRange ? t[[1, end]] : t
    if _backend == :Plots
        !isnothing(t) && plot!(xlims = t ./ s)
        plot!(yticks = (cumsum(y0)[1:(end-1)] .+ (y0 ./ 2)[2:end], names), yrotation = 45)
        y0 = y0[2:(end-1)]
        !isempty(y0) && hline!(ax, cumsum(y0), linecolor = :red, label = "")
        plot!(ax; kwargs...)
        return ax
    elseif _backend == :Makie
        !isnothing(t) && Makie.xlims!(ax, t ./ s)
        ax.yticks = (cumsum(y0)[1:(end-1)] .+ (y0 ./ 2)[2:end], [n[1:minimum([10, length(n)])] for n in string.(names)])
        ax
        y0 = y0[1:(end)]
        !isempty(y0) && Makie.hlines!(ax, cumsum(y0), color = :red, linewidth = 1, label = "", linestyle = :dash)
        isempty(Y) || ylims!(ax, 0, maximum(Y) + 1)
        return plt
    end
end

function _raster_populations(
    p,
    t = nothing;
    populations::Vector{T},
) where {T<:AbstractVector}
    all_spiketimes = _recorded_trains(p)
    x, y = Float64[], Float32[]
    y0 = Int32[0]
    for pop in populations
        spiketimes_pop = all_spiketimes[pop] ## population spiketimes
        for n in eachindex(spiketimes_pop) ## neuron spiketimes
            for st in spiketimes_pop[n] ## spiketime
                if isnothing(st) || (st > t[1] && st < t[end])
                    push!(x, st)
                    push!(y, n + cumsum(y0)[end])
                end
            end
        end
        push!(y0, length(spiketimes_pop))
    end
    return x, y, y0
end

function _raster(spiketimes::SpikeTrainsLike, t = nothing; order = [])
    t = isnothing(t) ? nothing : t[[1, end]]
    X, Y = Float64[], Float32[]
    order = isempty(order) ? eachindex(spiketimes) : order
    for n in order
        for st in spiketimes[n]
            if isnothing(t) || (st > t[1] && st < t[2])
                push!(X, st)
                push!(Y, n)
            end
        end
    end
    return X, Y
end





function _raster(
    p::T,
    interval = nothing;
    order = [],
) where {T<:Union{AbstractPopulation,AbstractStimulus}}
    !haskey(p.records, :fire) && @error "No fire record found in population $(p.name)"
    interval = typeof(interval) <: AbstractRange ? interval[[1, end]] : interval
    st = _recorded_trains(p; interval)
    x, y = _raster(st, interval; order)
    return x, y, Int32[]
end
