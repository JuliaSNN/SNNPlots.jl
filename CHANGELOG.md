# SNNPlots changelog

## Unreleased

- `raster` and `raster!` accept spike trains of `Float32` or `Float64` (any `AbstractVector{<:AbstractVector{<:Real}}`),
  and draw the spike times in `Float64`. Population rasters read the spikes with `SNNModels.spiketimes(Float64, pop)`
  when the installed SNNModels has it (`Float32` otherwise). A `Float32` time is rounded to 0.25 ms at 2100 s and to 8 ms at
  24 h; before, a `Float64` train was a `MethodError`.
- `vecplot` time axis is in milliseconds, consistent with `raster` and SNNModels: the x label reads "Time (ms)"
  and the fixed seconds-relabelled ticks (and the Plots-backend division by 1000) are removed.
  Fixes JuliaSNN/SpikingNeuralNetworks.jl#41.

## 1.0.0

Requires SNNModels 2 (compat `SNNModels = "2"`); first 1.x release (previous registered version 0.2.11).

- STDP plots read plastic weights through `plasticity_value` and build the synapse transpose arrays
  (`ensure_transpose!`) before reading `J`/`index`.
- Removed code that no module included: the Plots.jl backend (`backend/plots.jl`), `extra_plots.jl`
  (used an undefined `SNN.plasticity_value`), `old_plot.jl`, `other_plots.jl`. They were not loaded in 0.2.11
  either; the Makie backend is the only backend.
- Dependencies removed: Plots, DrWatson, Colors, Requires, LaTeXStrings, Parameters; CairoMakie is a test-only
  dependency (load a Makie backend, for example `using CairoMakie`, before plotting).
