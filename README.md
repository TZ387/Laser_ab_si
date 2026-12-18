# LaserAblation

LaserAblation is a Julia package for simulating the heating and ablation of soft tissue by laser light that is very strongly absorbed, such as the 2.94 µm light of an Er:YAG laser. The default tissue is human skin, but all tissue and laser parameters can be changed.

For one laser pulse or a series of pulses, it computes:

- the temperature throughout the tissue over time;
- when ablation starts, and how much tissue is ablated (removed);
- how deep the tissue is thermally damaged (coagulated).

The physics follows the model of

> B. Majaron, P. Plestenjak, M. Lukač: *Thermo-mechanical laser ablation of soft biological tissue: modeling the micro-explosions*, Appl. Phys. B **69**, 71–80 (1999)

The paper's model is one-dimensional and stops when ablation starts. This package extends it:

- **3D:** beams of any shape and size, and several beams fired at different times, such as scanned spots. The 1D model of the paper is the default.
- **Ablation:** the ablated tissue is removed and the simulation goes on. It can also stop when ablation starts, as in the paper.
- **Optional extras**, off by default as in the paper: an absorption coefficient that changes with temperature, cooling of the surface by air, and cooling by blood flow.
- **Speed:** 3D simulations run on all CPU cores, and large ones can run on an NVIDIA graphics card.

**Contents:** [Getting started](#getting-started) · [Examples](#examples) · [Using the package](#using-the-package) · [Model](#model) · [Comparison with the paper](#comparison-with-the-paper) · [Code layout](#code-layout)

## Getting started

You need [Julia](https://julialang.org/downloads/) 1.12 or newer. In a terminal, in the folder of this repository:

```bash
julia --project=. -e 'using Pkg; Pkg.instantiate()'                          # install the dependencies (once)
julia --project=. --threads auto -i Examples/Example1_single_pulse.jl        # run an example
julia --project=. -e 'using Pkg; Pkg.test(julia_args = ["--threads=auto"])'  # run the tests (optional, a few minutes)
```

The first time, Julia compiles the plotting (GLMakie) and GPU (CUDA) packages, which can take several minutes. `--threads auto` lets 3D simulations use all CPU cores ([Threads](#threads)).

The examples show their results in windows. With `-i`, Julia keeps running after the example, so its windows stay open. The results, such as `res`, can then still be used at the `julia>` prompt; `exit()` quits. Without `-i`, the windows close as soon as the script ends. In a Julia session that is already running, started with `julia --project=. --threads auto`, run an example with `include("Examples/Example1_single_pulse.jl")`.

### A first simulation

```julia
using LaserAblation

tissue = Tissue()                                    # human skin, with the paper's values
laser = Laser(fluence = 0.6, duration = 300µs)      # one pulse of 0.6 J/cm² lasting 300 µs

res = run_simulation(tissue, laser;
                     t_end = 5.3ms,                  # simulate until 5.3 ms, i.e. 5 ms after the pulse
                     Lz = 200µm, nz = 400,           # 200 µm of tissue, in 400 layers of 0.5 µm
                     probes = [0, 10µm, 20µm])       # record the temperature at these depths

coagulation_depth(res) / µm                          # depth of the thermal damage, in µm
plot_results(res)                                    # plots of the temperatures and the damage
```

This is a 1D simulation: the beam is taken to be uniform and much wider than the heated layer, and the temperature is computed along a line into the tissue. [Beam shape and size](#beam-shape-and-size-3d) explains how to simulate a beam of finite size in 3D.

**Units.** The package uses the units of [MCmatlab](https://github.com/ankrh/MCmatlab): centimetres, seconds, joules, watts, kilograms and °C. So fluences are in J/cm², intensities in W/cm², absorption coefficients in cm⁻¹ and pressures in MPa, which is J/cm³. The [Tissue table](#tissue) gives the units of the tissue properties.

For the short lengths and times of laser pulses, the package provides `mm`, `µm`, `ms` and `µs`. Multiply by them to enter a value: `200µm` is 0.02 cm, and `300µs` is 0.0003 s. Divide by them to convert a result: `coagulation_depth(res) / µm` is the depth in µm. To type `µ`, use `\mu` and Tab in the Julia REPL or VS Code.

## Examples

The scripts in [Examples/](Examples) are meant to be run and modified. Each one sets its parameters at the top, with comments.

| Example | What it shows |
|---|---|
| [1](Examples/Example1_single_pulse.jl) | A single pulse on skin: temperatures and the coagulation depth (paper Figs. 4–6) |
| [2](Examples/Example2_ablation_threshold.jl) | The ablation threshold, and the deepest coagulation without ablation, versus pulse duration (Figs. 7 and 8) |
| [3](Examples/Example3_pulse_train.jl) | A train of pulses below the ablation threshold (Figs. 11 and 12) |
| [4](Examples/Example4_pulse_shape.jl) | A pulse of any temporal shape, given as a function of time or as a list of intensities |
| [5](Examples/Example5_beam_profile.jl) | A beam of finite size, in 3D |
| [6](Examples/Example6_microbeams.jl) | A SMOOTH pulse train in the 7 mm dot pattern of a patterned handpiece (PS03X), and the heat spreading between the dots for 2 s, in 3D |
| [7](Examples/Example7_scanned_spots.jl) | Spots fired one after another, as by a scanner, and spots fired together, in 3D |
| [8](Examples/Example8_ablation.jl) | Pulses above the ablation threshold: ablation and coagulation depths versus fluence, and a time-lapse of one pulse, in 3D |

## Using the package

### Tissue

`Tissue()` holds the tissue properties. The defaults are the values for human skin from the paper's Table 1, plus properties of water, water vapour and blood (the blood values are from the IT'IS Foundation tissue database). Any value can be changed with a keyword, e.g. `Tissue(mu = 2500, sigma_c = 3.0)`. The symbols are those used in the [Model](#model).

| Field | Symbol | Default | Unit | Meaning |
|---|---|---|---|---|
| `w` | $w$ | 0.70 | | Water content (mass fraction) |
| `mu` | $\mu$ | 3000 | 1/cm | Absorption coefficient, or a [function of temperature](#absorption-that-changes-with-temperature) |
| `rho` | $\rho$ | 1.1e-3 | kg/cm³ | Density |
| `k` | $k$ | 0.0042 | W/(cm·K) | Thermal conductivity |
| `cs` | $c_s$ | 1700 | J/(kg·K) | Specific heat of the solid (non-water) component |
| `E1` | $E_1$ | 0.5 | MPa | Young's modulus at small strain |
| `E2` | $E_2$ | 48 | MPa | Young's modulus above 100 % strain |
| `nu` | $\nu$ | 0.5 | | Poisson's ratio |
| `sigma_c` | $\sigma_c$ | 3.7 | MPa | Ultimate tensile strength; at most 18.1 MPa, the highest pressure of the [model](#onset) |
| `A` | $A$ | 3.1e98 | 1/s | Arrhenius frequency factor, for the thermal damage |
| `Ea` | $E_a$ | 6.28e5 | J/mol | Arrhenius activation energy, for the thermal damage |
| `rho_w` | $\rho_w$ | 1e-3 | kg/cm³ | Density of liquid water |
| `cw` | $c_w$ | 4180 | J/(kg·K) | Specific heat of liquid water |
| `cv` | $c_v$ | 1410 | J/(kg·K) | Specific heat of water vapour at constant volume |
| `r` | $r$ | 462 | J/(kg·K) | Specific gas constant of water vapour |
| `q0` | $q_0$ | 2.257e6 | J/kg | Latent heat of evaporation at `T0` |
| `p0` | $p_0$ | 0.1 | MPa | Initial pressure of the tissue water (1 bar) |
| `T0` | $T_0$ | 100 | °C | Boiling point of water at `p0` |
| `rho_b` | $\rho_b$ | 1.05e-3 | kg/cm³ | Density of blood |
| `cb` | $c_b$ | 3617 | J/(kg·K) | Specific heat of blood |

### Laser pulses

The second argument of `run_simulation`, called `laser` in the examples, sets how the laser intensity changes over time. It can be given in three ways.

**1. A `Laser`: flat-top pulses.** A single pulse, or a train of identical pulses:

| Field | Default | Meaning |
|---|---|---|
| `fluence` | required | Fluence of one pulse [J/cm²] |
| `duration` | required | Duration of one pulse [s] |
| `n_pulses` | 1 | Number of pulses |
| `rep_rate` | 0 | Repetition rate [Hz]; needed when `n_pulses > 1` |
| `delay` | 0 | Start of the first pulse [s] |

```julia
laser = Laser(fluence = 0.6, duration = 300µs)                                  # one pulse of 0.6 J/cm²
laser = Laser(fluence = 0.6, duration = 300µs, n_pulses = 10, rep_rate = 10.0)  # 10 pulses at 10 Hz (Example 3)
```

**2. A function of time**, for a pulse of any other shape: it gives the intensity in W/cm² at the time `t` in seconds. For example, a sin² pulse with fluence `F` and duration `τ` (Example 4):

```julia
F, τ = 0.6, 300µs                                         # fluence [J/cm²] and duration
laser = t -> t <= τ ? 2F / τ * sin(π * t / τ)^2 : 0.0
```

The function is evaluated at the middle of each time step, so `dt` should be short compared with how fast the pulse changes.

**3. A vector of intensities** in W/cm², one per time step, such as a measured pulse shape resampled to the time step. Element `n` is the intensity from `(n - 1)dt` to `n dt`, and after the end of the vector the intensity is zero. `dt` must then be given to `run_simulation`. For example, the same sin² pulse:

```julia
dt = 1µs                                                  # the time step of run_simulation
laser = [2F / τ * sin(π * (n - 0.5) * dt / τ)^2 for n in 1:round(Int, τ / dt)]
```

For a function or a vector, the fluence is the integral of the intensity over time. For a beam of finite size, the fluence and the intensity are those at the [peak of the beam](#beam-shape-and-size-3d).

### Running a simulation

`run_simulation(tissue, laser; keywords...)` runs a simulation and returns its result. Its keywords are:

| Keyword | Default | Meaning |
|---|---|---|
| `t_end` | required | End of the simulation [s] |
| `dt` | 0.9 × stability limit | Time step [s]; must be given for a vector of intensities ([below](#choosing-the-grid-and-the-time-step)) |
| `Lz`, `nz` | required | Depth of the simulated tissue [cm], and the number of layers it is divided into |
| `Lx`, `Ly`, `nx`, `ny` | 0, 0, 1, 1 | Width of the simulated tissue in x and y [cm], and the number of cells in each direction; the defaults give a 1D simulation |
| `beam` | uniform | Beam profile: a function of the position `(x, y)` [cm] relative to the beam axis, with a maximum of 1 |
| `T_initial` | 36 | Initial temperature [°C] |
| `h_air`, `T_air` | 0, `T_initial` | Cooling of the surface by air: heat transfer coefficient [W/(cm²·K)] and air temperature [°C] |
| `perfusion`, `T_blood` | 0, `T_initial` | Blood perfusion rate [1/s], a number or a function of depth [cm], and blood temperature [°C] |
| `stop_at_ablation` | `false` | Stop when ablation starts, as in the paper |
| `probes` | none | Where to record the temperature over time: depths [cm] on the beam axis, or points `(x, y, z)` [cm] |
| `record_every` | 1 | Interval, in time steps, at which the probes are recorded |
| `snapshots` | none | Times [s], up to `t_end`, at which to save the whole temperature field |
| `frames` | 0 | Number of time-lapse frames, 0 or at least 2, for `plot_timelapse` (100 with `live = true`) |
| `live` | `false` | Show the time-lapse while the simulation runs |
| `use_gpu` | `false` | Run on an NVIDIA GPU |

### Choosing the grid and the time step

The simulated tissue is a box, `Lx` × `Ly` wide and `Lz` deep, divided into `nx` × `ny` × `nz` cells. Some rules of thumb:

- **Layer thickness** `Lz/nz`: much smaller than the absorption depth $1/\mu$, which is 3.3 µm for skin. Most examples use 0.5 µm, as the paper does for single pulses. Example 3, a pulse train in a deeper box, uses 1 µm, again as in the paper. Thicker layers spread the absorbed light over too much tissue, and ablation then starts only at much higher fluences.
- **Time step** `dt`: below the stability limit, which is about 1.1 µs for layers of 0.5 µm and 4.5 µs for 1 µm. Without `dt`, `run_simulation` takes 0.9 of the limit, rounded down to two significant digits: 1 µs and 4 µs. `res.dt` holds the time step used. The limit depends only on the grid, so a pulse that changes within a few time steps needs a shorter `dt`. If `dt` is too large, `run_simulation` stops with an error that gives the limit.
- **Depth** `Lz`: larger than the ablation and coagulation depths plus the distance that heat travels during the simulation. In a time $t$, heat travels about the diffusion length $\sqrt{4Dt}$, with $D \approx 1.1 \times 10^{-3}$ cm²/s for skin: about 50 µm in 5 ms. Example 1 uses 200 µm.
- **Width** `Lx`, `Ly`: the sides of the box reflect heat, so they should be further from the edge of the beam than the diffusion length.
- **Lateral cells**: for a beam that is symmetric about x = 0 or y = 0, use an even `nx` or `ny`. Then only half of the box, or a quarter, is computed, which is faster. The results still cover the whole box.

### Results

`run_simulation` returns a result `res` with the following fields. Quantities over the whole box are arrays indexed `[x, y, z]`, with the cell centres in `res.x`, `res.y` and `res.z` [cm]. To convert a result, divide it by a unit, e.g. `res.z / µm` for the depths in µm.

| Field | Contents |
|---|---|
| `res.t`, `res.T_probe` | Times [s] and temperatures at the probes [°C], with one column per probe |
| `res.t_snapshot`, `res.T_snapshot` | Times of the snapshots [s] and the temperatures at those times [°C]; `res.T_snapshot[:, :, :, k]` is the temperature at the `k`-th snapshot |
| `res.T` | Final temperature [°C] |
| `res.T_peak` | Highest temperature that each cell reached [°C] |
| `res.Omega` | Thermal damage Ω at the end; tissue with Ω ≥ 0.5 counts as coagulated |
| `res.Q` | Energy absorbed by each cell from the laser [J/cm³], summed over the run |
| `res.ablation_depth` | Depth of the tissue ablated from each column [cm] |
| `res.t_ablation` | Time at which ablation started [s], or `nothing` |
| `res.fluence` | Fluence delivered to each column [J/cm²] |
| `res.frames` | Time-lapse frames, for `plot_timelapse` |
| `res.dt` | Time step [s] |

Ablated tissue is `NaN` in `res.T`, `res.T_snapshot` and the probes, while `res.T_peak`, `res.Omega` and `res.Q` keep the values it reached before it was ablated.

Functions for working with results:

```julia
coagulation_depth(res) / µm            # depth of the coagulated tissue on the beam axis, in µm
coagulation_depth(res; x = 0.03) / µm  # the same in the column nearest to x = 0.3 mm, y = 0
ablation_depth(res) / µm               # depth of the ablated tissue on the beam axis, in µm
ablation_threshold(tissue, laser; dt = 1µs, Lz = 200µm, nz = 400)   # lowest fluence that ablates [J/cm²]
ablation_temperature(tissue)           # temperature at which ablation starts [°C]: 265 °C for skin
cavity_state(tissue, 200.0)            # pressure [MPa], volume and vapour fraction of the tissue water at 200 °C
```

The coagulation depth is the depth of the bottom of the coagulated tissue, measured from the original surface. It therefore includes the ablated tissue, and any tissue above the coagulated layer that a cooled surface keeps from coagulating. `ablation_threshold` runs the simulation repeatedly and accepts the keywords of `run_simulation`. Only the temporal shape of `laser` matters, not its fluence, and only a single beam is allowed. For an intensity function, `t_end`, the end of the irradiation, must be given.

### Beam shape and size (3D)

By default the beam is uniform and infinitely wide, and the simulation is 1D. For a beam of finite size, give its profile as `beam`, together with the width of the box (`Lx`, `Ly`) and the number of cells across it (`nx`, `ny`):

```julia
w = 0.05                                               # 1/e² radius of a Gaussian beam [cm]
res = run_simulation(tissue, laser; beam = gaussian(w),
                     Lx = 0.2, Ly = 0.2, nx = 80, ny = 80,                  # 2 mm × 2 mm; a quarter is computed
                     t_end = 2.3ms, dt = 1µs, Lz = 100µm, nz = 200, probes = [0, (w, 0, 0)])
coagulation_depth(res; x = 0.03) / µm                  # in the column nearest to x = 0.3 mm, y = 0
```

The profile gives the intensity relative to its peak, so the `fluence` of the laser is the peak fluence. The pulse energy is the fluence integrated over the profile, e.g. $\pi w^2 F/2$ for a Gaussian beam of radius $w$ and peak fluence $F$. The available profiles ([src/Beam.jl](src/Beam.jl)) are:

| Profile | Shape |
|---|---|
| `gaussian(w)` | Gaussian $e^{-2(x^2 + y^2)/w^2}$, with 1/e² radius `w` |
| `gaussian(wx, wy)` | Elliptical Gaussian $e^{-2(x^2/w_x^2 + y^2/w_y^2)}$ |
| `super_gaussian(w, n)` | Super-Gaussian $e^{-2(r/w)^n}$: a flat top with soft edges, sharper for larger `n` |
| `flat_top(r)` | Disc of radius `r` with sharp edges |
| `rectangle(a, b)` | Rectangle with half-widths `a` in x and `b` in y |

Any other Julia function of `(x, y)` with a maximum of 1 works too, such as an array of microbeams. Examples 5 and 6 show a single beam and an array of microbeams.

### Several beams

Several beams, each with its own timing and profile, are given as a list of pairs `laser => beam` instead of the laser. For example, three spots that a scanner fires one after another, each starting at its `delay`:

```julia
spot = super_gaussian(100µm, 6)
at(x0, y0) = (x, y) -> spot(x - x0, y - y0)             # the spot centred at (x0, y0)
pulse(delay) = Laser(fluence = 0.6, duration = 300µs, delay = delay)
beams = [pulse(0.0) => at(-250µm, 0), pulse(0.4ms) => at(0, 0), pulse(0.8ms) => at(250µm, 0)]
res = run_simulation(tissue, beams; Lx = 0.09, Ly = 0.09, nx = 36, ny = 36,
                     t_end = 1.4ms, dt = 1µs, Lz = 80µm, nz = 160)
```

The intensities of all beams add up, so beams may also overlap in time or in space. Spots that are fired together, as one pulse, can also be given as a single beam whose profile is the sum of the spots. Example 7 shows both.

### Cooling by air and blood perfusion

By default, as in the paper, the surface is insulated and no blood flows through the tissue. Both can be switched on:

- **Air:** with `h_air` [W/(cm²·K)], the surface loses heat to air at `T_air` [°C]. In still air, `h_air` is about 0.001 (10 W/(m²·K)). `h_air = Inf` holds the surface at `T_air`.
- **Blood:** with `perfusion` [1/s], blood at `T_blood` [°C] flows through the tissue and carries heat away. In the dermis the rate is about 0.5–2 × 10⁻³ s⁻¹. It can be a function of depth, to leave out layers without blood vessels, such as the epidermis:

```julia
res = run_simulation(tissue, laser; h_air = 0.001,
                     perfusion = z -> 0.1mm < z < 1.5mm ? 1.25e-3 : 0.0,     # perfused dermis below the epidermis
                     t_end = 60.0, dt = 20ms, Lz = 1.0, nz = 100)
```

`T_air` and `T_blood` default to `T_initial`. The tissue is then in equilibrium before the laser fires, and the air and the blood carry away only the heat of the laser. With other values, the temperature changes even without the laser.

In reality, tissue is not at a uniform temperature before a treatment. Below 100 °C and with a constant `mu`, however, the model is linear, so the computed temperature rise can simply be added to the real starting temperature, provided that this is steady.

### Absorption that changes with temperature

`mu` can also be a function of temperature [°C]. Water absorbs less at 2.94 µm as it heats up; a fit to the measurements of Shori et al. (explained [in the Model](#temperature-dependent-absorption)) is:

```julia
tissue = Tissue(mu = T -> T <= 80 ? 9430 : 9430 / (1 + (T - 80) / 102))
```

Such a function should not start from the paper's 3000 cm⁻¹, which already includes the drop at high temperatures. With a temperature-dependent `mu`, the absorbed light is recomputed in every time step, which makes each step 60 to 80 % slower on the CPU.

### Plots and videos

- `plot_results(res)` shows the temperatures at the probes over time, and the temperature and the damage along the beam axis. For a 3D simulation it adds:
  - the peak temperature in three cross-sections of the box, which can be moved with sliders, with the boiled (above 100 °C), coagulated and ablated zones outlined and the probes marked;
  - maps of the delivered fluence and of the ablation and coagulation depths;
  - the ablated and coagulated volumes.
- `plot_timelapse(res)` replays the simulation, with a play button and a time slider. It needs time-lapse frames: run the simulation with e.g. `frames = 100`.
  - In 3D it shows the temperature in the same cross-sections, with the zones that are boiling, coagulated and ablated at each moment. Ablated tissue is left out, so the crater can be seen to grow (Example 8).
  - In 1D it shows the temperature along the beam axis, with the ablated layer and the coagulated layer below it.
  - `plot_timelapse(res; file = "timelapse.mp4")` also saves it as a video.
  - The colours span the temperatures from the initial to the peak one. `plot_timelapse(res; colorrange = (36, 50))` narrows them to 36–50 °C, and cuts the peaks above, to show heat that spreads slowly after short peaks (Example 6).
  - Each frame stores the whole temperature field, 4 bytes per cell (2.3 MB in Example 5), so large grids need fewer frames.
  - With `live = true`, `run_simulation` shows the time-lapse while it runs.
- `plot_slices(res, data)` shows the same kind of cross-sections of any 3D field: by default the peak temperature, or e.g. the fractional damage with `plot_slices(res, 1 .- exp.(-res.Omega); label = "Damage")`, or where the light was absorbed with `plot_slices(res, res.Q; label = "Absorbed energy (J/cm³)")`.
- Switch on "Value under mouse" beside the sliders, then point at a cell with the mouse, in a cross-section or a map, to see its position and value, as in `x = 12.5 µm, y = -37.5 µm, Depth = 140 µm, Peak temperature (°C) = 85.23`. Switching it on the first time in a Julia session takes about 10 s.
- Switch on "Log scale" to colour the cross-sections on a logarithmic scale. It shows fields that span many orders of magnitude, such as the damage integral in `plot_slices(res, res.Omega; label = "Ω")`. If the field has zeros, the scale starts at its smallest positive value.

### Saving results

`save_simulation` saves a result in an [HDF5](https://www.hdfgroup.org/solutions/hdf5/) file (`.h5`), and `load_simulation` reads it back:

```julia
save_simulation("Example5.h5", res)                              # the whole result
save_simulation("Example5.h5", res; laser, note = "first try")   # with any values to keep with it
res, data = load_simulation("Example5.h5")                       # data.laser, data.note
plot_results(res)                                                # a loaded result works like the original
```

So a long simulation can be run once, and plotted, replayed and analysed later. The result holds the time step, but not the laser or the other settings of `run_simulation`, so pass those you want to keep as keywords. They can be numbers, text, arrays of numbers, a `Laser` or a `Tissue`. Functions, such as a beam profile, cannot be stored; they are left out with a warning.

The file holds the fields of `res` ([Results](#results)) under the same names, with these differences:

| In the file | Contents |
|---|---|
| `probes` | Positions of the probes, one column (x, y, z) per probe |
| `frames/` | The time-lapse frames, as one array per quantity (`t`, `I0`, `T`, `coagulation_depth`, `ablation_depth`) with the frame as the last index; left out when there are no frames |
| `t_ablation` | Left out when nothing was ablated |
| `Q` | Missing from files saved before the absorbed energy was recorded; `load_simulation` then gives it as NaN |
| `tissue/` | The tissue properties. An absorption coefficient that changes with temperature is stored as a table at every 1 °C from 0 °C to the ablation temperature, with the temperatures in the first row and μ in the second; `load_simulation` interpolates in it |
| `data/` | The values given as keywords; a `Laser` or a `Tissue` comes back as a named tuple |

The attribute `units` of the file gives the units, those of the package. The arrays are compressed: the file of Example 5 takes 51 MB, against 258 MB in memory, of which 230 MB are time-lapse frames. It is saved in about 2 s.

To look inside a file, open it with [HDFView](https://www.hdfgroup.org/download-hdfview/) or the H5Web extension of VS Code, or read it with `h5read` in MATLAB or h5py in Python. MATLAB shows the arrays in the same order as Julia, `T_peak` as `[x, y, z]`. HDFView and Python show them in reverse order, `[z, y, x]`.

### Threads

Julia starts with one thread unless told otherwise. With several, `run_simulation` splits each time step of a grid of 1024 cells or more into parts that the CPU cores compute at the same time, and the results are the same as on one thread, to the last digit. On a laptop with 4 cores and 8 threads, 3D simulations run 2 to 3 times faster: Example 6 takes 1.6 minutes instead of 3.2. A 1D simulation of a few hundred cells is too small to split, and runs on one thread as before. When Julia runs on one thread and the grid could be split, `run_simulation` says so, once per session.

In VS Code there is nothing to do: the repository's `.vscode/settings.json` starts the Julia REPL with all threads. Elsewhere, start Julia with `julia --project=. --threads auto`. To use all threads in every session, set an environment variable once for your user account; it takes effect in newly opened terminals:

```text
echo 'export JULIA_NUM_THREADS=auto' >> ~/.bashrc                            # Linux; ~/.zshrc on macOS
[Environment]::SetEnvironmentVariable("JULIA_NUM_THREADS", "auto", "User")   # Windows PowerShell
```

`Threads.nthreads()` gives the number of threads.

Independent simulations, such as a sweep over the fluence, can also run at the same time, each as a task of its own. This speeds up 1D simulations, which are too small to split: on the laptop above, the eight of Example 8 run about 3 times faster, with the same results.

```julia
tasks = [Threads.@spawn run_simulation(tissue, Laser(fluence = F, duration = τ); t_end = τ + 5ms, dt, Lz, nz)
         for F in fluences]
results = fetch.(tasks)
```

Leave out `live = true` there, as GLMakie cannot draw from several threads at once. Ctrl-C stops only the waiting in `fetch`; the simulations already started run on to the end.

### GPU

With `use_gpu = true`, `run_simulation` and `ablation_threshold` run on an NVIDIA GPU with [CUDA.jl](https://cuda.juliagpu.org/). This needs an NVIDIA GPU with an up-to-date driver. The GPU computes in double precision, like the CPU, and its results agree with the CPU's to rounding error; they are returned as ordinary arrays either way.

The GPU pays off only for large grids. Each time step on the GPU has a fixed overhead of about 0.2 ms, whatever the grid size, for launching the computation and reading back the probe temperatures and the ablation check. The CPU takes about 30 ns per cell and time step. On an RTX 2060 SUPER, compared with one CPU core, the GPU is:

| Cells | GPU compared with the CPU |
|---|---|
| below 7 × 10³ | slower |
| 10⁴ | 1.3 times faster |
| 10⁵ | 5 times faster |
| 10⁶ and more | 8 to 9 times faster |

On all threads of the CPU ([Threads](#threads)), large grids run 2 to 3 times faster than on one core, so the GPU gains that much less. Example 1, with 400 cells, takes 1.3 s on the GPU and 0.07 s on the CPU. The first GPU run in a Julia session takes about 10 s longer, while CUDA starts up and compiles the code.

## Model

This section explains exactly what the code computes; neither the code nor the paper is needed to follow it. It starts with an overview. Numbers in parentheses, such as (5), are the paper's equation numbers, and the symbols are those of the [Tissue table](#tissue).

### Overview

1. **Light.** The laser light is absorbed in a thin layer at the surface, a few µm thick, and turns into heat.
2. **Heat.** The heat spreads into the tissue by conduction.
3. **Boiling in closed cavities.** The tissue water sits in tiny closed cavities. Above 100 °C it starts to evaporate, and since the vapour cannot escape, the pressure in the cavities rises. Part of the heat goes into evaporation, so the tissue heats up more slowly.
4. **Ablation.** When the pressure reaches the tensile strength of the tissue, the cavity walls tear in a micro-explosion. For skin this happens at 265 °C. The tissue that reaches this temperature is ablated together with the tissue above it, and the light then heats the new surface.
5. **Thermal damage.** Proteins denature at a rate that rises steeply with temperature. Tissue counts as coagulated once enough damage has accumulated.

Steps 1, 2 and 5 are the ordinary model of laser heating. Steps 3 and 4 are Majaron et al.'s addition, except for the removal of the ablated tissue, which goes beyond the paper.

To compute this, the tissue is divided into small cells, and time advances in small steps. In each step, the code computes the heat that each cell gains from the light and from its neighbours, and updates its temperature. The [numerical method](#numerical-method) describes this in detail.

### Light absorption

The depth below the surface is $z$, with $z = 0$ at the surface, and $x$, $y$ are the lateral coordinates. The beam enters along $z$.

The intensity (power per unit area) that enters the tissue is

$$I_0(t)\, f(x, y),$$

where $I_0(t)$ is the intensity at the peak of the beam and $f$ is the beam profile, whose maximum is 1. Fluences (energy per unit area), such as the pulse fluence $F$ and the ablation threshold, are therefore peak fluences. A `Laser` delivers $I_0 = F/t_p$ during a pulse of duration $t_p$, and 0 between pulses. With several beams, each with its own $I_b(t)$ and $f_b$, the intensity is their sum, $\sum_b I_b(t)\, f_b(x, y)$, and everything below applies to each beam.

Inside the tissue, the light is absorbed according to Beer's law:

$$I(x, y, z, t) = I_0(t)\, f(x, y)\, e^{-\mu z},$$

where $\mu$ is the absorption coefficient. For skin at 2.94 µm the paper takes 3000 cm⁻¹ (300 mm⁻¹), so most of the light is absorbed within $1/\mu \approx$ 3.3 µm of the surface. Over so short a distance a beam does not change its shape, so the light is taken to travel straight down. Focusing, divergence and the angle of incidence matter only through the profile $f$ at the surface. Reflection at the surface and scattering are not modelled: $I_0 f$ is the intensity that enters the tissue.

The light absorbed in a thin layer turns into heat there. The heat source per unit volume is therefore

$$S(x, y, z, t) = -\frac{\partial I}{\partial z} = \mu I_0(t)\, f(x, y)\, e^{-\mu z} \qquad [\mathrm{W/cm^3}].$$

When $\mu$ depends on the temperature $T$, each layer absorbs light with the coefficient at its own temperature: $I = I_0 f\, \exp(-\int_0^z \mu(T)\, dz')$ and $S = \mu(T)\, I$. The background is in [Temperature-dependent absorption](#temperature-dependent-absorption).

### Heat diffusion

The temperature follows the heat diffusion equation:

$$\rho c\, \frac{\partial T}{\partial t} = k \left(\frac{\partial^2 T}{\partial x^2} + \frac{\partial^2 T}{\partial y^2} + \frac{\partial^2 T}{\partial z^2}\right) + S - \omega \rho_b c_b\, (T - T_b).$$

- The left side is the heating of the tissue, with density $\rho$ and specific heat $c = w c_w + (1 - w) c_s$, the mass-weighted average of water (mass fraction $w$) and the solid component.
- The first term on the right is heat conduction, with the thermal conductivity $k$.
- $S$ is the heat from the absorbed light.
- The last term is the heat carried away by blood perfusion (the Pennes model). Blood with density $\rho_b$ and specific heat $c_b$ enters the tissue at the temperature $T_b$ (`T_blood`) and leaves it at the local tissue temperature. The perfusion rate $\omega$ (`perfusion`) is the volume of blood per unit volume of tissue per second, about 0.5–2 × 10⁻³ s⁻¹ in the dermis. It may depend on depth, as the epidermis and, for example, the cornea have no blood vessels. By default $\omega = 0$, as in the paper.

At the surface, heat may be lost to the air:

$$k\, \frac{\partial T}{\partial z} = h\,(T - T_{\rm air}) \quad \text{at } z = 0,$$

with the heat transfer coefficient $h$ (`h_air`), which covers convection and radiation (about 10⁻³ W/(cm²·K) in still air), and the air temperature $T_{\rm air}$ (`T_air`). By default $h = 0$ and the surface is insulated, as in the paper.

The tissue is taken to extend infinitely deep and wide; the simulation approximates this with a finite box (see [Boundaries](#boundaries)). Initially the temperature is uniform, `T_initial` (36 °C). Where the spot is much wider than the heated layer (tens of µm), heat flows only along the depth, and the problem is one-dimensional, as in the paper.

### Tissue water above 100 °C

Ordinary heat diffusion treats the tissue water as if it never boiled. Majaron et al. add a model of the tissue water above 100 °C. It changes two things: above 100 °C the tissue needs more heat to warm up (an effective heat capacity), and it determines when ablation starts.

#### Physical picture

The tissue is a mixture of water (mass fraction $w$) and a solid component that absorbs no light. The water is trapped in microscopic spherical cavities in the elastic solid, and it absorbs the laser light. Below the boiling point the water just heats up. Above it, part of the water evaporates. The vapour cannot escape, so the cavity pressure rises and inflates the cavity against the elastic tissue. When the pressure reaches the ultimate tensile strength $\sigma_c$, the cavity wall tears. This micro-explosion is the onset of ablation.

#### State of the cavities

Water and vapour are assumed to be in equilibrium. The temperature $T$ of a cell then determines the state of its cavities: the pressure $p$, the relative volume $v = V/V_0$ and the vapour mass fraction $x$. The code stores only $T$ for each cell and computes the rest from it when needed (`cavity_state`). The process is reversible: when a cell cools, the vapour condenses and gives its latent heat back.

**Below** $T_0$ = 100 °C: $p = p_0$ = 1 bar, $v = 1$ and $x = 0$.

**Above** $T_0$:

1. **Pressure.** It follows from the integrated Clausius–Clapeyron equation, with the vapour treated as an ideal gas (5):

   $$p(T) = p_0 \exp\left[\frac{\bar q}{r}\left(\frac{1}{T_0} - \frac{1}{T}\right)\right], \qquad \bar q = q_0 - \tfrac{1}{2}(c_w - c_v)(T - T_0).$$

   Here $r$ is the specific gas constant of water vapour, and $\bar q$ is the average over $(T_0, T)$ of the latent heat $q(T) = q_0 - (c_w - c_v)(T - T_0)$ (6).

2. **Volume.** It follows from the elastic response of the tissue around a spherical cavity. Skin is soft at small strain (Young's modulus $E_1$) and stiff beyond 100 % linear strain ($E_2$). The paper assumes that the cavity wall reaches this strain when the cavity volume has grown fourfold, $v = 4$. This happens at the cross-over pressure $p' = p_0 + (\sqrt[3]{4} - 1)/a_1$, which is 4.9 bar for skin:

   $$v = \begin{cases} \left[1 + a_1 (p - p_0)\right]^3, & p < p' \quad (2)\\ 3 + \left[1 + a_2 (p - p')\right]^3, & p \ge p' \quad (12)\end{cases} \qquad a_{1,2} = \frac{1 + \nu}{2E_{1,2}}.$$

3. **Vapour fraction.** It follows from the volume balance: the cavity volume equals the volume of the liquid plus the volume of the vapour (3):

   $$x = \frac{v - 1}{r T \rho_w / p - 1}.$$

#### Effective heat capacity

Above 100 °C, the heat added to the tissue no longer just heats the water and the solid. Part of it evaporates water, heats the vapour and does work against the cavity pressure (7). As the cavity state is a function of $T$, all of this can still be written as $dQ = \rho\, c_{\rm eff}(T)\, dT$, where $dQ$ is the heat per unit volume that raises the temperature by $dT$, with the effective specific heat (8)

$$c_{\rm eff} = w\left[q\frac{dx}{dT} - (c_w - c_v - r)\,x + c_w - \frac{1}{\rho_w}\frac{dp}{dT}\right] + (1 - w)\,c_s .$$

Below $T_0$ this reduces to $c$. The derivatives are computed analytically. The pressure derivative comes from the Clausius–Clapeyron equation, $dp/dT = p\,q(T)/(rT^2)$ (4). Differentiating $x$ from step 3 above gives (9)

$$\frac{dx}{dT} = \frac{1}{D}\frac{dv}{dp}\frac{dp}{dT} - \frac{(v - 1)\, r\rho_w}{p D^2}\left(1 - \frac{T}{p}\frac{dp}{dT}\right), \qquad D = \frac{rT\rho_w}{p} - 1,$$

where $dv/dp$ comes from the volume relation of the current elastic regime.

For skin, $c_{\rm eff}$ above $T_0$ is up to 22 % larger than $c$, mostly because of the latent heat. The maximum is just below the cross-over pressure $p'$, at 154 °C. Beyond $p'$ the stiff tissue limits further evaporation, and $c_{\rm eff}$ drops.

### Ablation

#### Onset

Ablation starts when the cavity pressure $p$ reaches the tensile strength $\sigma_c$. The pressure (5) increases with $T$ up to $T_{\max} = \sqrt{T_0\,(T_0 + 2q_0/(c_w - c_v))}$, with $T_0$ in kelvin, which is 591 °C, where it reaches 18.1 MPa; beyond it, the falling latent heat $\bar q$ lowers it. Ablation therefore starts when $T$ reaches the ablation temperature $T_{ab}$ below $T_{\max}$, at which $p(T_{ab}) = \sigma_c$. The code finds $T_{ab}$ once, by bisection between $T_0$ and $T_{\max}$ (`ablation_temperature`); for skin it is 265 °C. A $\sigma_c$ above 18.1 MPa, which the pressure never reaches, is an error. The model does not know the critical point of water, 374 °C, above which liquid and vapour no longer coexist; it reaches that temperature at $\sigma_c$ ≈ 10 MPa, and a larger $\sigma_c$ takes it past the point where (5) describes water. The first time any part of the tissue reaches $T_{ab}$ is the onset of ablation, `t_ablation`. With `stop_at_ablation = true` the simulation stops there, as in the paper, whose program "can not" treat the ablation itself. Otherwise the ablated tissue is removed.

#### Removal of the ablated tissue

This goes beyond the paper. Tissue that reaches $T_{ab}$ is ablated, together with all the tissue above it, which its micro-explosions blow off. With an insulated surface, the surface is always the hottest point, and so the first to be ablated. The tissue above matters only when the surface is cooled and the hottest point lies deeper.

Ablated tissue takes all its heat with it: about 0.93 J/mm³, the heat needed to bring it from 36 °C to $T_{ab}$ (Fig. 3). It then plays no further part:

- The light enters at the new surface, the floor of the crater, and the air cools the new surface.
- The floor and the walls of the crater are insulated, like the surface.
- The perfusion stays with the tissue layers, which do not move.

During ablation, the surface therefore stays near $T_{ab}$.

#### Ablation depth

Without conduction, the model ablates 1 mm³ of tissue with 0.93 J (the paper: 0.89 J/mm³). This removes about 11 µm of tissue per J/cm² above the threshold, and conduction changes this little (Example 8). Nor does a temperature-dependent absorption coefficient, as the ablated tissue still takes the same heat with it.

The measured heat of ablation of skin is 1.5 J/mm³ or more, which the paper attributes to heat diffusion and to the changing absorption coefficient. The model therefore probably ablates too deep, and leaves too little heat in the tissue.

The model leaves out the absorption of the subsequent light by the ablated material (plume shielding), recoil and other mechanical effects, and the drying of the tissue, which lowers its absorption coefficient.

### Thermal damage

Protein denaturation is described by the Arrhenius damage integral (10):

$$\Omega(x, y, z, t) = A \int_0^t e^{-E_a / (R\, T(x, y, z, t'))}\, dt',$$

where $R$ is the molar gas constant. Tissue counts as coagulated where $\Omega \ge 0.5$. The damage depends only on the temperature history, so the boiling and the ablation do not change how it is computed.

### Temperature-dependent absorption

Water absorbs less at 2.94 µm as it heats up, because its O–H absorption band shifts to shorter wavelengths as the hydrogen bonds weaken. Shori et al. (IEEE J. Sel. Top. Quantum Electron. **7**, 959 (2001)) measured this with Er:YAG pulses of 107 ns in water layers a few µm thick. The water was clamped between two windows, so that it heated at constant volume, and pulses that formed bubbles were discarded. They fitted $\mu = \mu_0/(1 + E/E_{\rm sat})$ in the absorbed energy density $E$, with $\mu_0$ = 13,300 cm⁻¹ and $E_{\rm sat}$ = 0.45 kJ/cm³.

Their data, read off their Fig. 10 (whose fluence is half the peak fluence of the beam), are fitted much better by a coefficient that stays at 12,250 cm⁻¹ up to about 80 °C and then falls as $1/[1 + (T - 80\ °{\rm C})/102\ {\rm K}]$. This fit has a sixth of the rms deviation of theirs, and a bend anywhere from 60 to 90 °C fits about as well. Heating water by 102 K takes 0.43 kJ/cm³, close to their $E_{\rm sat}$. Scaled by the volume fraction of water in skin, $w\rho/\rho_w$ = 0.77, this gives

$$\mu(T) = \frac{9430\ {\rm cm^{-1}}}{1 + \max(T - 80\ °{\rm C},\ 0)/102\ {\rm K}},$$

which drops to 3350 cm⁻¹ at the ablation temperature.

The paper's constant 3000 cm⁻¹ is an effective value, measured during ablation, which already contains this drop. A $\mu(T)$ must therefore start from the value at low intensity, not from 3000 cm⁻¹, or the drop is counted twice.

Compared with the constant 3000 cm⁻¹, this $\mu(T)$:

- heats the surface more: to 252 instead of 226 °C at 0.6 J/cm² in 300 µs;
- lowers the ablation threshold by 23, 11 and 5 % at 50, 300 and 1200 µs, and so ablates about 1 µm deeper at the same fluence;
- leaves 20 to 35 % less heat in the tissue at 1.5 to 4 J/cm² in 300 µs;
- leaves the coagulation depth unchanged.

### Numerical method

#### Grid

As in MCmatlab, the tissue is a box of `Lx` × `Ly` × `Lz`, with $x$ from $-L_x/2$ to $L_x/2$, $y$ from $-L_y/2$ to $L_y/2$, and the depth $z$ from 0 to $L_z$. It is divided into `nx` × `ny` × `nz` cells of size $\Delta x = L_x/n_x$, $\Delta y = L_y/n_y$ and $\Delta z = L_z/n_z$. Layer $\ell$ spans $(\ell - 1)\Delta z \le z \le \ell\Delta z$, with its centre at $z_\ell = (\ell - \tfrac{1}{2})\Delta z$. The lateral cells are arranged in the same way, symmetrically about $x = y = 0$. With a single cell across, there is no conduction in that direction. The default, `nx = ny = 1` with `Lx = Ly = 0`, is a single column on the beam axis: the 1D model.

Each cell $(i, j, \ell)$ holds one temperature, the average temperature of the cell, and its own damage integral $\Omega$ and absorbed energy $Q$, which start at 0. Time advances in steps of $\Delta t$.

#### Heat added to a cell in one time step

The code works with energy. In each time step it computes the heat $\Delta Q$ per unit volume [J/cm³] that each cell gains. This is the sum of four parts.

**Absorbed light.** It is computed in three steps:

1. *The fluence delivered in the step* at the peak of the beam, $F_{\rm step} = \int I_0\, dt$ over the step:
   - for a `Laser`, exactly: $I_0$ times the time for which the step overlaps the pulses;
   - for a function: $I_0$ at the middle of the step times $\Delta t$ (midpoint rule), which is accurate when $I_0$ changes little within a step;
   - for a vector: element $n$ times $\Delta t$ in step $n$, from $(n-1)\Delta t$ to $n\Delta t$, and 0 after the end of the vector.
2. *The beam profile of each column*, $f_{ij}$: the profile averaged over the cell, with the midpoint rule on 8 × 8 points. A cell of zero width, as in the default column, takes $f$ at its centre.
3. *The light absorbed in each cell.* During the step, the light energy per unit area that enters cell $(i, j, \ell)$ through its upper face is $F_{\rm step}\, f_{ij}\, e^{-\tau_{\ell-1}}$, and the energy that leaves it through its lower face is $F_{\rm step}\, f_{ij}\, e^{-\tau_\ell}$. Here $\tau_\ell = \mu \ell \Delta z$ is the optical depth of the lower face. The difference stays in the cell. Divided by the cell thickness, it gives the absorbed energy per unit volume:

$$\Delta Q^{\rm abs} = F_{\rm step}\, f_{ij}\, a_\ell, \qquad a_\ell = \frac{e^{-\tau_{\ell-1}} - e^{-\tau_\ell}}{\Delta z}.$$

This is the source $S$ integrated exactly over the depth of the cell, in which $\mu$ is uniform. As a result, each column absorbs exactly the fluence $F_{\rm step} f_{ij}$ delivered to it, however coarse the grid, and, for a `Laser`, even when $\Delta t$ does not divide the pulse duration. Evaluating $S$ at the cell centre instead would not do this, because $\mu\Delta z$ = 0.15 is not small at $\Delta z$ = 0.5 µm. With several beams, their contributions add up: $\Delta Q^{\rm abs} = \sum_b F_{{\rm step}, b}\, f_{b, ij}\, a_\ell$.

With $\mu(T)$, each cell has the coefficient at its temperature at the start of the step, and the optical depth is summed down each column, $\tau_\ell = \Delta z \sum_{m=1}^{\ell} \mu(T_m)$. $a$ is then computed for every cell in every step. The code tabulates $\mu(T)$ at 1001 temperatures, from the lowest of `T_initial`, `T_air` and `T_blood` to the ablation temperature, and interpolates linearly, so that any Julia function works, even on the GPU.

**Conduction.** By Fourier's law, the heat flux from a cell above into the cell below is $k\,(T_{\rm above} - T)/\Delta z$ [W/cm²], and likewise between lateral neighbours, with $\Delta x$ and $\Delta y$. Over one step, the heat that flows into a cell through its six faces, per unit volume, is

$$\Delta Q^{\rm cond} = \frac{k\, \Delta t}{\Delta x^2} \sum_{\text{2 neighbours in } x} (T_{\rm nb} - T) + \frac{k\, \Delta t}{\Delta y^2} \sum_{\text{2 neighbours in } y} (T_{\rm nb} - T) + \frac{k\, \Delta t}{\Delta z^2}\left(T_{\rm above} - 2T + T_{\rm below}\right).$$

The heat that one cell loses by conduction enters its neighbour, so conduction conserves energy exactly.

**Cooling by air.** Heat flows from the centre of a surface cell ($\ell = 1$) to the air through two resistances in series: conduction across the upper half of the cell, $\Delta z/(2k)$, and the transfer to the air, $1/h$. The surface cell thus gains

$$\Delta Q^{\rm air} = -\frac{h_{\rm eff}\, \Delta t}{\Delta z}\,(T - T_{\rm air}), \qquad h_{\rm eff} = \frac{1}{1/h + \Delta z/(2k)},$$

and the other cells nothing. For cooling by air, $h \ll 2k/\Delta z$ (84 W/(cm²·K) at $\Delta z$ = 1 µm), so $h_{\rm eff} \approx h$. With $h = \infty$, $h_{\rm eff} = 2k/\Delta z$, which holds the top face of the cell at $T_{\rm air}$.

**Blood perfusion.** A cell in layer $\ell$ gains $\Delta Q^{\rm perf} = -\omega_\ell\, \rho_b c_b\, \Delta t\, (T - T_b)$, with $\omega_\ell$ the perfusion rate at the centre of the layer.

The total is $\Delta Q = \Delta Q^{\rm abs} + \Delta Q^{\rm cond} + \Delta Q^{\rm air} + \Delta Q^{\rm perf}$.

#### Temperature update

The temperature rise of a cell is its heat gain divided by its heat capacity:

$$T \leftarrow T + \frac{\Delta Q}{\rho\, c_{\rm eff}(T)},$$

with $c_{\rm eff}$ evaluated at the temperature at the start of the step; below 100 °C it equals $c$. The scheme is explicit: $\Delta Q$ is computed for all cells from the temperatures at the start of the step, and then all cells are updated together. Evaluating $c_{\rm eff}$ at the start of the step is the paper's way of linearising the energy balance, which is nonlinear above 100 °C, and its error is of order $\Delta t$.

#### Time loop

The simulation starts with every cell at `T_initial`, and repeats the following at each time $t = n\Delta t$:

1. **Ablation.** Check whether any cell has $T \ge T_{ab}$; the first time one does is `t_ablation`. With `stop_at_ablation = true` the simulation records the probes and a frame and stops. Otherwise these cells, and all cells above them, are ablated.
2. **Record.**
   - The probe temperatures, every `record_every` steps and at the last step. A probe's temperature is interpolated linearly between the cell centres in each direction. Beyond the outermost centres, e.g. at $z = 0$, it takes the value of the outermost cell.
   - The whole temperature field, when $t$ reaches a snapshot time.
   - With `frames` > 0, a time-lapse frame at that many equally spaced times from 0 to `t_end`, and at the onset of ablation when the simulation stops there. A frame holds the whole temperature field, in single precision, and the coagulation and ablation depths of each column.

   The simulation stops here when $t$ = `t_end`.
3. **Heat input.** With $\mu(T)$, compute the optical depths $\tau_\ell$ from the current temperatures. Then compute $\Delta Q$ for every remaining cell, with the [boundary conditions](#boundaries) at the edges of the box and towards ablated cells, and add $\Delta Q^{\rm abs}$ to the absorbed energy $Q$ of each cell.
4. **Temperature update** of every cell, as above.
5. **Damage and peak temperature.** With the new temperatures, add $A\, e^{-E_a/(R T)}\,\Delta t$ to $\Omega$, and update the peak temperature of each remaining cell.

#### Removal of ablated cells

A cell that reaches $T_{ab}$ is ablated, together with all cells above it in its column. Ablated cells take no further part in the simulation:

- They do not absorb light, so $\tau_\ell$ sums only over the remaining cells. For a constant $\mu$, cell $\ell$ of a column whose top $s$ cells are ablated thus absorbs $F_{\rm step}\, f_{ij}\, a_{\ell - s}$. The air cools cell $s + 1$.
- The face of a remaining cell towards an ablated one is insulated.
- They are NaN in the temperature fields, and so is a probe interpolated from an ablated cell. They keep the peak temperature and the damage $\Omega$ they reached, as they were coagulated before they were ablated, and the energy $Q$ they absorbed.

Cells are ablated whole, so the crater depth is a multiple of $\Delta z$. Each cell has one temperature, so $\Delta z$ must also resolve the absorption depth $1/\mu$. Otherwise the surface reaches $T_{ab}$ only far above the real threshold: a cell of 0.1 mm needs more than 9 J/cm².

#### Boundaries

Computing the conduction of a cell at the edge of the box requires the temperature of a neighbour outside it. These "ghost" values are:

- **Surface and sides:** the ghost cell has the temperature of the edge cell, so no heat is conducted across them. The sides are thus insulated, and so is the surface, as in the paper, apart from the cooling by air. The sides reflect the heat that reaches them, so they should be further from the beam than the diffusion length (below). The same applies towards ablated cells, so the floor and the walls of a crater are insulated.
- **Bottom:** $T_{N+1} = 2T_N - T_{N-1}$ in each column: the temperature gradient is extrapolated into the depth. The heat that leaves through the bottom then equals the heat that enters the last cell from above, so conduction does not change the temperature of the last cell. The bottom thus acts as a heat sink at the initial temperature. This is like infinitely deep tissue only as long as the heat has not reached the bottom, so the box should be deeper than the diffusion length $\sqrt{4Dt}$, with $D = k/(\rho c) \approx 1.1 \times 10^{-3}$ cm²/s.

An insulated side acts as a mirror, which the code uses to save time. Suppose `nx` is even, and every beam profile, averaged over the cells, is symmetric about the plane $x = 0$ to within $10^{-12}$ of the highest peak. The code then simulates only the half with $x > 0$, insulated at $x = 0$, and mirrors the results back. The same holds for $y$, so a centred round beam takes a quarter of the time. An off-centre or rotated beam is simulated on the whole box. So are two off-centre beams that are mirror images of each other, as they need not fire at the same time.

#### Stability

The explicit scheme is stable only for

$$\Delta t \le \frac{\rho c}{2k\,(1/\Delta x^2 + 1/\Delta y^2 + 1/\Delta z^2)},$$

the 3D form of (13). This is roughly the time heat needs to diffuse across one cell. A direction with a single cell has no term. As $\Delta x$ and $\Delta y$ are usually much larger than $\Delta z$, the limit is close to the 1D one, $\rho c\, \Delta z^2 / (2k)$: 1.1 µs for $\Delta z$ = 0.5 µm and 4.5 µs for 1 µm.

- The surface cell, with one neighbour in depth and the air above, has the shorter limit only when $h > 2k/\Delta z$, which is 84 W/(cm²·K) at $\Delta z$ = 1 µm. At $h = \infty$ its limit is $\rho c / [k\,(2/\Delta x^2 + 2/\Delta y^2 + 3/\Delta z^2)]$.
- `run_simulation` stops with an error if `dt` is larger than either limit.
- Without `dt`, `run_simulation` takes 0.9 of the limit, rounded down to two significant digits. At the limit, a zigzag in temperature from cell to cell would change sign in every step without decaying; at 0.9 of it, it shrinks by 20 % per step. Without conduction ($k = 0$, or a single cell and no air) there is no limit, and `dt` must be given.
- The limit uses $c$, the heat capacity below 100 °C. It also holds above 100 °C, as for skin $c_{\rm eff} \ge c$ up to 573 °C, the ablation temperature for $\sigma_c$ = 18.03 MPa.
- Perfusion would shorten the limit by a fraction $\omega \rho_b c_b \Delta z^2 / (2k)$, which is $10^{-4}$ for $\omega = 2 \times 10^{-3}$ s⁻¹ and $\Delta z$ = 0.1 mm, so it is left out.

### Quantities derived from a simulation

- **Coagulation depth** (`coagulation_depth`): the depth at which $\Omega$ drops through 0.5 for the last time, the bottom of the coagulated tissue, in the column nearest to a lateral position, by default the beam axis $x = y = 0$. It is interpolated linearly in $\log\Omega$ between cell centres. It is measured from the original surface: ablated tissue counts as coagulated, and so does tissue above the coagulated layer that a cooled surface (`h_air`) keeps below $\Omega = 0.5$. It is 0 if no cell has $\Omega \ge 0.5$.
- **Ablation depth** (`ablation_depth`): the depth of the tissue ablated from the column nearest to a lateral position, by default the beam axis. `res.ablation_depth` holds it for every column.
- **Ablation threshold** (`ablation_threshold`): the lowest peak fluence at which ablation starts, for a given shape of the intensity in time and a given beam profile.
  - For a `Laser`, it is the fluence of one pulse. An intensity function or vector keeps its shape and is scaled, and the threshold is the fluence it delivers up to `t_end`.
  - Each trial stops at the onset of ablation (`stop_at_ablation = true`) or at `t_end`. `t_end` defaults to the end of the last pulse or of the vector, and must be given for a function. Later times are not needed, because without a heat source the maximum temperature can only fall.
  - Starting from 1 J/cm², the fluence is doubled until ablation occurs, and then bisected down to `tol` (default 10⁻⁴ J/cm²). If nothing up to 10⁶ J/cm² ablates, for example because the laser delivers no light before `t_end`, it stops with an error.

### Notes on the implementation

- Two corrections to the printed equations: in (9) the vapour density $\rho_v$ must be the water density $\rho_w$, as differentiating (3) shows, and (9) is written for the low-strain regime only. The code uses the general $dv/dp$, which covers both regimes.
- As in the paper, $dp/dT$ comes from (4), which is not exactly the derivative of (5). $c_{\rm eff}$ is therefore slightly inconsistent with $p(T)$: by 0.2 % at 200 °C and 1.2 % at 265 °C.
- Temperatures are in kelvin inside the code and in °C at its interface.
- On several threads, each pass over the cells of a large enough grid is split into chunks of layers that are computed at the same time. Every cell is computed as on one thread, so the results do not depend on the number of threads.

## Comparison with the paper

The tests check the code against exact references:

- the equation of state: the effective heat capacity against finite differences of the cavity state, the continuity of the cavity volume, and the pressure at the ablation temperature;
- analytic solutions of heat diffusion below the boiling point, for a pulse in 1D and for a Gaussian beam in 3D;
- analytic solutions for cooling by air and by blood perfusion;
- the damage integral of tissue held at a constant temperature;
- energy conservation, over a train of pulses and with several beams;
- the energy needed to reach the onset of ablation without conduction;
- the energy balance when tissue is ablated, without conduction;
- the temperature profile without conduction, for a temperature-dependent absorption coefficient.

They also check that a symmetric beam computed on a quarter of the box gives the same result as the whole box, that the default time step is 0.9 of the stability limit rounded down, that saved results load back unchanged, that splitting the cells over several threads changes none of them, and that the GPU agrees with the CPU.

The paper's own results are not fully consistent, so they are not used as references. With the default parameters:

| Quantity | This code | Paper |
|---|---|---|
| Ablation temperature `T_ab` | 265 °C | 252 °C |
| Energy density at the onset of ablation without conduction (Fig. 3) | 0.93 J/mm³ | 0.89 J/mm³ |
| Ablation threshold, 50 µs / 300 µs / 1200 µs (Fig. 7) | 0.48 / 0.73 / 1.18 J/cm² | 0.48 / 0.82 / 1.42 J/cm² |
| Coagulation depth at 300 µs, 0.25 / 0.6 J/cm² (Fig. 6) | 8.9 / 23.9 µm | 8.5 / 18.5 µm |
| Peak surface temperature, 300 µs, 0.6 J/cm² (Fig. 4) | 226 °C | 212 °C |
| Same, ordinary heat diffusion without boiling (Fig. 4, dashed) | 233 °C | ≈ 248 °C |
| Coagulation depth, 10 pulses at 10 Hz, 0.6 J/cm² (Fig. 12) | 219 µm | ≈ 165 µm |

- **Ablation temperature.** The paper gives no values for `cw`, `cv` and `q(T0)`, only that `cv` is the specific heat at constant volume. With that value for water vapour, `cv = 1410 J/(kg·K)` (the default), (5) gives 265 °C at `σc = 3.7 MPa`, not 252 °C. Using the specific heat at constant pressure instead, `cv = 2080 J/(kg·K)`, gives 258 °C and a 300 µs threshold of 0.71 J/cm².
- **Fig. 4.** The temperature rise of the dashed curve is about 8 % above that of the exact solution. A grid with nodes rather than cells, with the surface node at `z = 0`, deposits too much laser energy, by a factor `μΔz / (1 − exp(−μΔz)) = 1.077` at `Δz = 0.5 µm`, which matches this excess.
- **Boiling and conduction.** The agreement is good for short pulses and low fluences, where the tissue spends little time above 100 °C. With more boiling and conduction, the paper puts less heat at depth than energy conservation requires.
- **Depth of the domain.** The paper's 50 µm domain shifts the single-pulse coagulation depth by about 2 % through the bottom boundary; the examples use 200 µm.

## Code layout

| File | Contents |
|---|---|
| [src/Tissue.jl](src/Tissue.jl) | `Tissue`: optical, thermal and mechanical properties |
| [src/Cavity.jl](src/Cavity.jl) | State of the tissue water above 100 °C: `cavity_state`, `ablation_temperature` |
| [src/Beam.jl](src/Beam.jl) | Beam profiles: `gaussian`, `super_gaussian`, `flat_top`, `rectangle` |
| [src/Solver.jl](src/Solver.jl) | `Laser`, `run_simulation` on the CPU or the GPU, `ablation_threshold`, `coagulation_depth`, `ablation_depth` |
| [src/SimulationIO.jl](src/SimulationIO.jl) | `save_simulation`, `load_simulation`: results in HDF5 files |
| [src/Plotting.jl](src/Plotting.jl) | `plot_results`, `plot_timelapse`, `plot_slices` (GLMakie) |
| [Examples/](Examples) | Example scripts ([list](#examples)) |
| [test/runtests.jl](test/runtests.jl) | Tests |
