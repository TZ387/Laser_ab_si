# LaserAblation

Simulates in three dimensions how strongly absorbed mid-infrared laser light, such as that of an Er:YAG laser, heats and ablates soft tissue, with an absorption coefficient that may change with the temperature.

The current version implements the thermo-mechanical model of

> B. Majaron, P. Plestenjak, M. Lukač: *Thermo-mechanical laser ablation of soft biological tissue: modeling the micro-explosions*, Appl. Phys. B **69**, 71–80 (1999)

for Er:YAG irradiation of human skin: heat diffusion, the micro-explosion equation of state of tissue water, Arrhenius thermal damage, and the onset of ablation. The paper's model is one-dimensional; here it is extended to three dimensions, for beams of any lateral profile, with the 1D model as a special case. The absorption coefficient is constant, as in the paper, or a function of the temperature. The paper stops at the onset of ablation; here the simulation can stop there too, or remove the ablated tissue and go on.

## Model

This section describes exactly what the code computes, so neither the code nor the paper is needed to follow it. Part 1 is the ordinary model of laser heating: light absorption and heat diffusion. Part 2 adds what is specific to Majaron et al.: evaporation of the tissue water and the onset of ablation. Numbers in parentheses are the paper's equation numbers. The symbols match the fields of `Tissue` ([src/Tissue.jl](src/Tissue.jl)), which lists every value with its unit: $\mu$ = `mu`, $\rho$ = `rho`, $c_s$ = `cs`, $\nu$ = `nu`, $\sigma_c$ = `sigma_c`, $E_a$ = `Ea`, $\rho_w$ = `rho_w`, and so on.

### 1. Light absorption and heat diffusion

In this part the tissue is a homogeneous medium. The depth below the surface is $z$, with $z = 0$ at the surface, and $x$, $y$ are the lateral coordinates. The beam enters along $z$.

#### Light absorption

The intensity (power per unit area) entering the surface is $I_0(t)\, f(x, y)$: the intensity $I_0(t)$ at the peak of the beam times the lateral beam profile $f$, whose maximum is 1. Fluences (energy per unit area), such as the pulse fluence $F$ and the ablation threshold, are therefore peak fluences. The pulse energy is $F \int f\, dx\, dy$, e.g. $\pi w^2 F/2$ for a Gaussian beam of $1/e^2$ radius $w$.

The temporal shape $I_0(t)$ can be given in three ways. A `Laser` is a train of flat-top pulses of duration $t_p$ and fluence $F$: $I_0 = F/t_p$ during a pulse and 0 between pulses, whose spacing is set by `rep_rate`; the first pulse starts at `delay` (default 0). Any other temporal shape can be given as a function $I_0(t)$, or as a vector with the intensity in each time step.

The profile `beam` is any function $f(x, y)$ of the position relative to the beam axis; by default $f = 1$, a uniform beam. Common profiles are provided ([src/Beam.jl](src/Beam.jl)): a Gaussian $e^{-2(x^2/w_x^2 + y^2/w_y^2)}$ (`gaussian(w)` or, elliptical, `gaussian(wx, wy)`), a super-Gaussian $e^{-2(r/w)^n}$ (`super_gaussian(w, n)`), which for large $n$ is a flat top with soft edges, a sharp-edged flat-top disc of radius $r$ (`flat_top(r)`) and a rectangle of half-widths $a$, $b$ (`rectangle(a, b)`).

Several beams can be given at once, each with its own temporal shape $I_b(t)$ and profile $f_b$, such as spots that a scanner fires one after another; the intensity is then their sum, $\sum_b I_b(t)\, f_b(x, y)$, and everything below applies to each beam. Spots fired together, as one pulse, can also be a single beam whose profile is the sum of the spots.

Inside the tissue the light is attenuated according to Beer's law,

$$I(x, y, z, t) = I_0(t)\, f(x, y)\, e^{-\mu z},$$

where $\mu$ is the absorption coefficient. For skin at 2.94 µm the paper takes 300 mm⁻¹, so most of the light is absorbed within $1/\mu \approx$ 3.3 µm of the surface. Over this distance a beam does not change its shape, so the light is taken to travel straight down; focusing, divergence and the angle of incidence matter only through the profile $f$ at the surface. The light lost in a thin layer is absorbed there and turned into heat, so the heat source per unit volume is

$$S(x, y, z, t) = -\frac{\partial I}{\partial z} = \mu I_0(t)\, f(x, y)\, e^{-\mu z} \qquad [\mathrm{W/m^3}].$$

Surface reflection and scattering are not modelled; $I_0 f$ is the intensity that enters the tissue.

The absorption coefficient may also depend on the temperature $T$. The light is then attenuated in each layer with the coefficient at its own temperature, $I = I_0 f\, \exp(-\int_0^z \mu(T)\, dz')$, and $S = \mu(T)\, I$. Water absorbs less at 2.94 µm as it heats up, because its O–H absorption band shifts to shorter wavelengths as the hydrogen bonds weaken. Shori et al. (IEEE J. Sel. Top. Quantum Electron. **7**, 959 (2001)) measured this in water layers a few µm thick, clamped between two windows so that the water heated at constant volume, with Er:YAG pulses of 107 ns, and discarded the pulses that formed bubbles. They fitted $\mu = \mu_0/(1 + E/E_{\rm sat})$ in the absorbed energy density $E$, with $\mu_0$ = 13,300 cm⁻¹ and $E_{\rm sat}$ = 0.45 kJ/cm³. Their data, read off their Fig. 10 (whose fluence is half the peak fluence of the beam), are fitted much better, with a sixth of the rms deviation of their fit, by a coefficient that stays at 12,250 cm⁻¹ up to about 80 °C and then falls as $1/[1 + (T - 80\ °{\rm C})/102\ {\rm K}]$; a bend anywhere from 60 to 90 °C fits about as well. Heating water by 102 K takes 0.43 kJ/cm³, close to their $E_{\rm sat}$. Scaled by the volume fraction of water in skin, $w\rho/\rho_w$ = 0.77, this is

$$\mu(T) = \frac{943\ {\rm mm^{-1}}}{1 + \max(T - 80\ °{\rm C},\ 0)/102\ {\rm K}},$$

which drops to 336 mm⁻¹ at the ablation temperature (Part 2). The constant 300 mm⁻¹ of the paper is an effective value, measured during ablation, which already contains this drop, so a $\mu(T)$ must start from the value at low intensity, not from 300 mm⁻¹, or the drop is counted twice. Compared with the constant 300 mm⁻¹, this $\mu(T)$ heats the surface more, to 252 instead of 226 °C at 0.6 J/cm² in 300 µs, and lowers the ablation threshold by 23, 11 and 5 % at 50, 300 and 1200 µs, while the coagulation depth stays the same.

#### Heat diffusion

The temperature follows the heat diffusion equation with this source,

$$\rho c\, \frac{\partial T}{\partial t} = k \left(\frac{\partial^2 T}{\partial x^2} + \frac{\partial^2 T}{\partial y^2} + \frac{\partial^2 T}{\partial z^2}\right) + S - \omega \rho_b c_b\, (T - T_b).$$

Here $\rho$ is the density of the tissue and $k$ its thermal conductivity. Its specific heat $c = w c_w + (1 - w) c_s$ is the mass-weighted mix of water ($w$ is the water mass fraction) and the solid component. The last term is the heat taken up by blood perfusion (Pennes): blood with density $\rho_b$ and specific heat $c_b$ enters the tissue at the temperature $T_b$ (`T_blood`) and leaves it at the local tissue temperature. The perfusion rate $\omega$ [1/s] (`perfusion`) is the volume of blood per volume of tissue and second, about 0.5–2 × 10⁻³ s⁻¹ in the dermis. It may depend on the depth, as the epidermis and, for example, the cornea have no blood vessels. By default $\omega = 0$, as in the paper.

At the surface, heat is lost to the air, $k\, \partial T/\partial z = h\,(T - T_{\rm air})$ at $z = 0$, with the heat transfer coefficient $h$ (`h_air`), which covers convection and radiation (about 10 W/(m²·K) in still air), and the air temperature $T_{\rm air}$ (`T_air`). By default $h = 0$ and the surface is insulated, as in the paper. The tissue extends infinitely deep and wide, which the grid below approximates with a finite box (see Boundary conditions), and the temperature starts uniform at `T_initial` (36 °C). Where the spot is much wider than the heated layer (tens of µm), heat flows only in depth, and the problem is one-dimensional, as in the paper.

#### Grid

As in MCmatlab, the tissue is a box of `Lx` × `Ly` × `Lz`, with $x$ from $-L_x/2$ to $L_x/2$, $y$ from $-L_y/2$ to $L_y/2$, and the depth $z$ from 0 to $L_z$. It is divided into `nx` × `ny` × `nz` cells of size $\Delta x = L_x/n_x$, $\Delta y = L_y/n_y$ and $\Delta z = L_z/n_z$. Layer $\ell$ spans $(\ell - 1)\Delta z \le z \le \ell\Delta z$ and has its centre at $z_\ell = (\ell - \tfrac{1}{2})\Delta z$; the lateral cells are arranged in the same way, symmetrically about $x = y = 0$. With a single cell across, there is no conduction in that direction. The default, `nx = ny = 1` with `Lx = Ly = 0`, is a single column on the beam axis: the 1D model. Each cell $(i, j, \ell)$ holds one temperature, the average temperature of the cell. Time advances in steps of $\Delta t$.

#### Heat added to a cell in one time step

The code works with energy. In each time step it computes the heat $\Delta Q$ per unit volume [J/m³] that each cell gains, the sum of the contributions below.

**Absorbed light.** The fluence delivered in the step at the peak of the beam is $F_{\rm step} = \int I_0\, dt$ over the step. For a `Laser` it is exact: $I_0$ times the time the step overlaps the pulses. For a function it is $I_0$ at the middle of the step times $\Delta t$ (midpoint rule), which is accurate when $I_0$ changes little within a step. For a vector it is element $n$ times $\Delta t$ in step $n$, from $(n-1)\Delta t$ to $n\Delta t$, and 0 after the end of the vector. Laterally, the profile is averaged over each cell with the midpoint rule on 8 × 8 points, which gives $f_{ij}$; a cell of zero width, as in the default column, takes $f$ at its centre. During the step, the light energy per unit area entering cell $(i, j, \ell)$ through its upper face is $F_{\rm step}\, f_{ij}\, e^{-\tau_{\ell-1}}$, and the energy leaving through its lower face is $F_{\rm step}\, f_{ij}\, e^{-\tau_\ell}$, where $\tau_\ell = \mu \ell \Delta z$ is the optical depth of the lower face. The difference stays in the cell. Dividing it by the cell thickness gives the absorbed energy per unit volume:

$$\Delta Q^{\rm abs} = F_{\rm step}\, f_{ij}\, a_\ell, \qquad a_\ell = \frac{e^{-\tau_{\ell-1}} - e^{-\tau_\ell}}{\Delta z}.$$

This is the source $S$ integrated exactly over the depth of the cell, in which $\mu$ is uniform. As a result, each column absorbs exactly the fluence $F_{\rm step} f_{ij}$ delivered to it, however coarse the grid, and for a `Laser` also when $\Delta t$ does not divide the pulse duration. Evaluating $S$ at the cell centre instead would not do this, because $\mu\Delta z$ = 0.15 is not small at $\Delta z$ = 0.5 µm. With several beams, their contributions add up: $\Delta Q^{\rm abs} = \sum_b F_{{\rm step}, b}\, f_{b, ij}\, a_\ell$.

With $\mu(T)$, each cell has the coefficient at its temperature at the start of the step, and the optical depth is summed down each column, $\tau_\ell = \Delta z \sum_{m=1}^{\ell} \mu(T_m)$, so that $a$ is computed for every cell in every step. The code tabulates $\mu(T)$ at 1001 temperatures, from the lowest of `T_initial`, `T_air` and `T_blood` to the ablation temperature, and interpolates linearly, so that any Julia function works, also on the GPU.

**Conduction.** By Fourier's law, the heat flux from a cell above into the cell below is $k\,(T_{\rm above} - T)/\Delta z$ [W/m²], and likewise between lateral neighbours with $\Delta x$ and $\Delta y$. Over one step, the heat flowing in through the six faces of a cell, per unit volume, is

$$\Delta Q^{\rm cond} = \frac{k\, \Delta t}{\Delta x^2} \sum_{\text{2 neighbours in } x} (T_{\rm nb} - T) + \frac{k\, \Delta t}{\Delta y^2} \sum_{\text{2 neighbours in } y} (T_{\rm nb} - T) + \frac{k\, \Delta t}{\Delta z^2}\left(T_{\rm above} - 2T + T_{\rm below}\right).$$

The heat one cell loses by conduction enters its neighbour, so conduction conserves energy exactly.

**Cooling by air.** Heat flows from the centre of a surface cell ($\ell = 1$) to the air through two resistances in series: conduction across the upper half of the cell, $\Delta z/(2k)$, and the transfer to the air, $1/h$. The surface cell thus gains

$$\Delta Q^{\rm air} = -\frac{h_{\rm eff}\, \Delta t}{\Delta z}\,(T - T_{\rm air}), \qquad h_{\rm eff} = \frac{1}{1/h + \Delta z/(2k)},$$

and the other cells nothing. For cooling by air, $h \ll 2k/\Delta z$ (8 × 10⁵ W/(m²·K) at $\Delta z$ = 1 µm), so $h_{\rm eff} \approx h$. With $h = \infty$, $h_{\rm eff} = 2k/\Delta z$, which holds the top face of the cell at $T_{\rm air}$.

**Blood perfusion.** A cell in layer $\ell$ gains $\Delta Q^{\rm perf} = -\omega_\ell\, \rho_b c_b\, \Delta t\, (T - T_b)$, with $\omega_\ell$ the perfusion rate at the centre of the layer.

The total is $\Delta Q = \Delta Q^{\rm abs} + \Delta Q^{\rm cond} + \Delta Q^{\rm air} + \Delta Q^{\rm perf}$.

#### Temperature update and time loop

The temperature rise of a cell is its heat input divided by its heat capacity, $\Delta T = \Delta Q / (\rho c)$. The scheme is explicit: $\Delta Q$ is computed for all cells from the temperatures at the start of the step, and then all cells are updated together. The loop starts with every cell at `T_initial` and repeats the following at each time $t = n\Delta t$ until `t_end`:

1. **Record.** The probe temperatures are saved every `record_every` steps and at the last step. A probe is a point $(x, y, z)$, or a depth on the beam axis $x = y = 0$. Its temperature is interpolated linearly between the cell centres in each direction; beyond the outermost centres, e.g. at $z = 0$, it takes the value of the outermost cell. The whole temperature field is saved when $t$ reaches a snapshot time. With `frames` > 0, time-lapse frames are saved at that many equally spaced times from 0 to `t_end`, and at the onset of ablation when the simulation stops there: the whole temperature field, in single precision, and the coagulation and ablation depths of each column.
2. **Heat input.** Compute $F_{\rm step}$ and $\Delta Q$ for every cell.
3. **Temperature update.** $T \leftarrow T + \Delta Q / (\rho c)$ in every cell.
4. **Damage and peak temperature.** With the new temperatures, advance the damage integral (see Thermal damage below) and the peak temperature of each cell.

#### Boundary conditions

The conduction term of a cell at the edge of the domain needs the temperature of a neighbour outside it. These ghost values are:

- At the surface and at the sides, the ghost cell has the temperature of the edge cell, so no heat is conducted across them. The sides are thus insulated, and so is the surface, as in the paper, apart from the cooling by air above. The sides reflect the heat that reaches them, so they should be further from the beam than the diffusion length (below).
- At the bottom, $T_{N+1} = 2T_N - T_{N-1}$ in each column: the temperature gradient is extrapolated into the depth. The heat leaving through the bottom then equals the heat entering the last cell from above, so conduction does not change the temperature of the last cell, and the bottom acts as a heat sink at the initial temperature. This is like infinitely deep tissue only as long as the heat has not reached the bottom, so the domain should be deeper than the diffusion length $\sqrt{4Dt}$, with $D = k/(\rho c) \approx 1.1 \times 10^{-7}$ m²/s.

An insulated side acts as a mirror, which the code uses to save time. When `nx` is even and every beam profile, averaged over the cells, is symmetric about the plane $x = 0$ to within $10^{-12}$ of the highest peak, it simulates only the half with $x > 0$, insulated at $x = 0$, and mirrors the results back. The same holds for $y$, so a centred round beam takes a quarter of the time. An off-centre or rotated beam is simulated on the whole box, and so are two off-centre beams that are mirror images of each other, as they need not fire at the same time.

#### Stability

The explicit scheme is stable only for $\Delta t \le \rho c / [2k\,(1/\Delta x^2 + 1/\Delta y^2 + 1/\Delta z^2)]$, the 3D form of (13), roughly the time heat needs to diffuse across one cell. A direction with a single cell has no term. As $\Delta x$ and $\Delta y$ are usually much larger than $\Delta z$, the limit is close to the 1D one, $\rho c\, \Delta z^2 / (2k)$: 1.1 µs for $\Delta z$ = 0.5 µm and 4.5 µs for 1 µm. The surface cell, with one neighbour in depth and the air above, has the shorter limit only when $h > 2k/\Delta z$, which is $8 \times 10^5$ W/(m²·K) at $\Delta z$ = 1 µm; at $h = \infty$ its limit is $\rho c / [k\,(2/\Delta x^2 + 2/\Delta y^2 + 3/\Delta z^2)]$. `run_simulation` stops with an error if `dt` is larger than either. Perfusion would shorten the limit by a fraction $\omega \rho_b c_b \Delta z^2 / (2k)$, $10^{-4}$ for $\omega = 2 \times 10^{-3}$ s⁻¹ and $\Delta z$ = 0.1 mm, so it is left out.

#### Thermal damage

Protein denaturation is described by the Arrhenius damage integral (10),

$$\Omega(x, y, z, t) = A \int_0^t e^{-E_a / (R\, T(x, y, z, t'))}\, dt',$$

where $R$ is the molar gas constant. Tissue counts as coagulated where $\Omega \ge 0.5$. Each cell holds its own $\Omega$, starting at 0. In step 4 the code adds $A\, e^{-E_a/(R T)}\,\Delta t$, using the new temperature. The damage depends only on the temperature history, so Part 2 does not change how it is computed.

### 2. Evaporation and the onset of ablation (Majaron et al.)

Part 1 treats the tissue water as if it never boiled. Majaron et al. add a microscopic model of the tissue water above 100 °C. In the code it does two things: it changes the heat capacity in the temperature update, and it sets the onset of ablation. After the onset, the code also removes the ablated tissue, which the paper does not.

#### Physical picture

The tissue is now a mixture of water (mass fraction $w$) and a solid component that absorbs no light. The water is trapped in microscopic spherical cavities in the elastic solid, and it absorbs the laser light as in Part 1. Below the boiling point the water just heats up. Above it, part of the water evaporates. The vapour cannot escape, so the cavity pressure rises and inflates the cavity against the elastic tissue. When the pressure reaches the ultimate tensile strength $\sigma_c$, the cavity wall tears: this micro-explosion is the onset of ablation.

#### Cavity state at a given temperature

Water and vapour are assumed to be in equilibrium, so the temperature $T$ of a cell alone determines the state of its cavities: the pressure $p$, the relative volume $v = V/V_0$ and the vapour mass fraction $x$. The code stores only $T$ for each cell and computes the rest from it when needed (`cavity_state`). The model is reversible: when a cell cools, vapour condenses and gives its latent heat back.

**Below** $T_0$ = 100 °C: $p = p_0$ = 1 bar, $v = 1$ and $x = 0$.

**Above** $T_0$:

1. The pressure follows from the integrated Clausius–Clapeyron equation, with the vapour treated as an ideal gas (5):

   $$p(T) = p_0 \exp\left[\frac{\bar q}{r}\left(\frac{1}{T_0} - \frac{1}{T}\right)\right], \qquad \bar q = q_0 - \tfrac{1}{2}(c_w - c_v)(T - T_0).$$

   Here $r$ is the specific gas constant of water vapour, and $\bar q$ is the average over $(T_0, T)$ of the latent heat $q(T) = q_0 - (c_w - c_v)(T - T_0)$ (6).

2. The relative volume follows from the elastic response of the tissue around a spherical cavity. Skin is soft at small strain (Young's modulus $E_1$) and stiff beyond 100 % linear strain ($E_2$). The paper takes the cavity wall to reach that strain when the cavity volume has grown fourfold, $v = 4$, i.e. at the cross-over pressure $p' = p_0 + (\sqrt[3]{4} - 1)/a_1$, which is 4.9 bar for skin:

   $$v = \begin{cases} \left[1 + a_1 (p - p_0)\right]^3, & p < p' \quad (2)\\ 3 + \left[1 + a_2 (p - p')\right]^3, & p \ge p' \quad (12)\end{cases} \qquad a_{1,2} = \frac{1 + \nu}{2E_{1,2}}.$$

3. The vapour fraction follows from the volume balance: the cavity volume equals the volume of the liquid plus the volume of the vapour (3):

   $$x = \frac{v - 1}{r T \rho_w / p - 1}.$$

#### Effective heat capacity

Above 100 °C, the heat added to a cell no longer only heats the water and the solid. Part of it evaporates water, heats the vapour and does work against the cavity pressure (7). Because the cavity state is a function of $T$, all of this can still be written as $\Delta Q = \rho\, c_{\rm eff}(T)\, \Delta T$, with the effective specific heat (8)

$$c_{\rm eff} = w\left[q\frac{dx}{dT} - (c_w - c_v - r)\,x + c_w - \frac{1}{\rho_w}\frac{dp}{dT}\right] + (1 - w)\,c_s .$$

Below $T_0$ this reduces to the $c$ of Part 1. The derivatives are analytic. The pressure derivative comes from the Clausius–Clapeyron equation, $dp/dT = p\,q(T)/(rT^2)$ (4). Differentiating $x$ from step 3 above gives (9)

$$\frac{dx}{dT} = \frac{1}{D}\frac{dv}{dp}\frac{dp}{dT} - \frac{(v - 1)\, r\rho_w}{p D^2}\left(1 - \frac{T}{p}\frac{dp}{dT}\right), \qquad D = \frac{rT\rho_w}{p} - 1,$$

where $dv/dp$ comes from the volume relation of the current elastic regime. For skin, $c_{\rm eff}$ above $T_0$ is up to 22 % larger than $c$, mostly because of the latent heat term. The maximum is just below the cross-over pressure $p'$ (154 °C). Beyond $p'$ the stiff tissue limits further evaporation and $c_{\rm eff}$ drops.

In the time loop, the temperature update (step 3 of Part 1) becomes $T \leftarrow T + \Delta Q / (\rho\, c_{\rm eff}(T))$. $c_{\rm eff}$ is evaluated at the temperature at the start of the step. This is the paper's way of linearising the now nonlinear energy balance, and its error is of order $\Delta t$. For skin, $c_{\rm eff} \ge c$ at all temperatures, so the stability limit of Part 1 still holds.

#### Onset of ablation

Ablation starts when $p$ reaches $\sigma_c$. Because $p$ increases monotonically with $T$, this happens when $T$ reaches the ablation temperature $T_{ab}$, the solution of $p(T_{ab}) = \sigma_c$. The code finds $T_{ab}$ once, by bisection (`ablation_temperature`; 265 °C for skin). At the start of every step it checks whether any cell has $T \ge T_{ab}$. The first time one does is the onset of ablation, `t_ablation`. With `stop_at_ablation = true` the run stops there, as in the paper, whose program "can not" treat the ablation itself; otherwise the ablated tissue is removed.

#### Removal of ablated tissue

This goes beyond the paper. A cell that reaches $T_{ab}$ is ablated, together with all cells above it in its column, which its micro-explosions blow off. With an insulated surface the hottest cell, and so the first to be ablated, is always the surface cell; the cells above matter only when the surface is cooled and the hottest point lies deeper. Ablated cells take all their heat with them, about 0.93 J/mm³, the heat needed to bring them from 36 °C to $T_{ab}$ (Fig. 3), and take no further part:

- The light enters at the new surface: ablated cells do not absorb, so $\tau_\ell$ sums only over the remaining cells. For a constant $\mu$, cell $\ell$ of a column whose top $s$ cells are ablated thus absorbs $F_{\rm step}\, f_{ij}\, a_{\ell - s}$. The air cools cell $s + 1$.
- The face of a remaining cell towards an ablated one is insulated, like the surface, so the floor and the walls of the crater are insulated.
- Perfusion stays with the tissue layers, which do not move.

During ablation the surface thus stays near $T_{ab}$. Cells are ablated whole, so the crater depth is a multiple of $\Delta z$. Each cell has one temperature, so $\Delta z$ must also resolve the absorption depth $1/\mu$, or the surface reaches $T_{ab}$ only far above the real threshold: a cell of 0.1 mm needs more than 9 J/cm². Ablated cells are NaN in the temperature fields, and so is a probe interpolated from an ablated cell. They keep the peak temperature and the damage $\Omega$ they reached, as they were coagulated before they were ablated.

The ablated material does not absorb the light that follows it (plume shielding), and recoil and other mechanical effects, as well as the drying out of the tissue, which lowers its absorption coefficient, are not modelled.

Without conduction, the model ablates 1 mm³ of tissue with 0.93 J (the paper: 0.89 J/mm³), which removes about 11 µm per J/cm² above the threshold, and conduction changes this little (Example 8). The $\mu(T)$ of Part 1 does not change it either, as each ablated cell still takes the same heat with it. Its lower threshold, though, makes it ablate about 1 µm deeper at the same fluence, and it leaves 20 to 35 % less heat in the tissue at 1.5 to 4 J/cm² in 300 µs. The measured specific heat of ablation of skin is 1.5 J/mm³ or higher, which the paper attributes to heat diffusion and to the changing absorption coefficient. The model therefore probably ablates too deep, and leaves too little heat in the tissue.

#### Complete time step

With both parts together, the loop does the following at each time $t = n\Delta t$:

1. **Ablation**: if any cell has $T \ge T_{ab}$, the first time gives `t_ablation`. With `stop_at_ablation = true` the run records the probes and a frame and stops; otherwise these cells and all cells above them are ablated.
2. **Record** the probes and snapshots, as in Part 1, and stop if $t$ = `t_end`.
3. **Heat input**: with $\mu(T)$, the optical depths $\tau_\ell$ from the current temperatures; then $\Delta Q = \Delta Q^{\rm abs} + \Delta Q^{\rm cond} + \Delta Q^{\rm air} + \Delta Q^{\rm perf}$ for every remaining cell, with the ghost values at the boundaries and towards ablated cells.
4. **Temperature update**: $T \leftarrow T + \Delta Q / (\rho\, c_{\rm eff}(T))$.
5. **Damage and peak temperature**: $\Omega \leftarrow \Omega + A\, e^{-E_a/(R T)}\,\Delta t$, and update the peak temperature of each remaining cell.

### Quantities derived from runs

- **Coagulation depth** (`coagulation_depth`): the depth at which $\Omega$ drops through 0.5 in the column nearest to a lateral position, by default the beam axis $x = y = 0$, interpolated linearly in $\log\Omega$ between cell centres. It is measured from the original surface, and ablated tissue counts as coagulated. It is 0 if the surface cell has $\Omega < 0.5$.
- **Ablation depth** (`ablation_depth`): the depth of the tissue ablated from the column nearest to a lateral position, by default the beam axis; `res.ablation_depth` holds it for every column.
- **Ablation threshold** (`ablation_threshold`): the lowest peak fluence at which ablation starts for a given temporal shape of the intensity and beam profile. For a `Laser` it is the fluence of one pulse. An intensity function or vector keeps its shape and is scaled, and the threshold is the fluence it delivers up to `t_end`. Each trial stops at the onset of ablation (`stop_at_ablation = true`) or at `t_end`, which defaults to the end of the last pulse or of the vector and must be given for a function. Later times are not needed, because without a heat source the maximum temperature can only fall. Starting from 1 J/cm², the fluence is doubled until ablation occurs and then bisected down to `tol` (default 1 J/m², i.e. 10⁻⁴ J/cm²).

### Notes on the implementation

- Two corrections to the printed equations: in (9) the vapour density $\rho_v$ must be the water density $\rho_w$, as differentiating (3) shows, and (9) is written for the low-strain regime only. The code uses the general $dv/dp$, which covers both regimes.
- As in the paper, $dp/dT$ comes from (4), which is not exactly the derivative of (5). $c_{\rm eff}$ is therefore slightly inconsistent with $p(T)$: by 0.2 % at 200 °C and 1.2 % at 265 °C.
- Temperatures are in kelvin inside the code and in °C at its interface.

## Code

| File | Contents |
|---|---|
| [src/Tissue.jl](src/Tissue.jl) | `Tissue`: optical, thermal and mechanical properties (defaults from the paper's Table 1) |
| [src/Cavity.jl](src/Cavity.jl) | Equation of state of the cavity, `cavity_state`, `ablation_temperature` |
| [src/Beam.jl](src/Beam.jl) | Lateral beam profiles: `gaussian`, `super_gaussian`, `flat_top`, `rectangle` |
| [src/Solver.jl](src/Solver.jl) | `Laser` pulse train or any intensity $I_0(t)$, `run_simulation` with one or several beams on a 3D grid (CPU or GPU), `ablation_threshold`, `coagulation_depth` |
| [src/Plotting.jl](src/Plotting.jl) | `plot_results`, `plot_timelapse`, `plot_slices` (GLMakie) |
| [Examples/](Examples) | Runnable scripts for single pulses, ablation thresholds, pulse trains, other pulse shapes, beams of finite size, arrays of microbeams, spots fired one after another or together, and ablation |
| [test/runtests.jl](test/runtests.jl) | Tests |

Units are SI, so fluences are in J/m² (1 J/cm² = 10⁴ J/m²); temperatures are in °C.

```julia
using LaserAblation

tissue = Tissue()                                      # human skin; e.g. Tissue(mu = 250e3) to change a value
laser = Laser(fluence = 0.6e4, duration = 300e-6)      # 0.6 J/cm², 300 µs; n_pulses and rep_rate for pulse trains
res = run_simulation(tissue, laser; t_end = 5.3e-3, dt = 1e-6, Lz = 200e-6, nz = 400,
                     probes = [0, 10e-6, 20e-6], snapshots = [300e-6, 1e-3])

coagulation_depth(res)                                 # [m]
ablation_threshold(tissue, laser; dt = 1e-6, Lz = 200e-6, nz = 400)       # [J/m²]
plot_results(res)
```

`run_simulation` returns the probe temperatures over time, the temperature fields at the snapshot times, the peak temperature and final damage `Ω` in each cell, the depth of the tissue ablated from each column, and the time at which ablation starts (`nothing` if it does not). Ablated tissue is NaN in the temperatures. With `stop_at_ablation = true` the simulation stops at the onset of ablation, as in the paper. The fields are arrays indexed by (x, y, z), with the cell centres in `res.x`, `res.y` and `res.z`.

Instead of a `Laser`, `run_simulation` and `ablation_threshold` accept any temporal shape of the intensity [W/m²]: a function of time, such as `t -> t < 300e-6 ? 2e7 : 0.0`, or a vector whose element `n` is the intensity from `(n - 1)dt` to `n dt`, zero after its end (Example 4). For a function, `ablation_threshold` needs `t_end`, the end of the irradiation.

Without a beam profile, `run_simulation` computes one column on the axis of a uniform beam, the 1D model of the paper, as above. A lateral profile is given as `beam`, together with the lateral size of the box, `Lx` and `Ly`, and its numbers of cells, `nx` and `ny`. The profile is one of `gaussian`, `super_gaussian`, `flat_top` and `rectangle`, or any function of the position relative to the beam axis with maximum 1, such as an array of microbeams:

```julia
w = 0.5e-3                                             # 1/e² radius of a Gaussian beam [m]
res = run_simulation(tissue, laser; beam = gaussian(w),
                     Lx = 2e-3, Ly = 2e-3, nx = 80, ny = 80,                # computed on a quarter, by symmetry
                     t_end = 2.3e-3, dt = 1e-6, Lz = 100e-6, nz = 200, probes = [0, (w, 0, 0)])
coagulation_depth(res; x = 0.3e-3)                     # [m], in the column nearest to x = 0.3 mm, y = 0
```

The laser's `fluence` is then the peak fluence, where the profile is 1. Examples 5 and 6 show a single beam and an array of microbeams.

Several beams, each with its own timing and profile, are given as pairs `laser => beam` in place of the laser, for example spots that a scanner fires one after another, each starting at its `delay`:

```julia
spot = super_gaussian(100e-6, 6)
at(x0, y0) = (x, y) -> spot(x - x0, y - y0)             # the spot centred at (x0, y0)
pulse(delay) = Laser(fluence = 0.6e4, duration = 300e-6, delay = delay)
beams = [pulse(0.0) => at(-250e-6, 0), pulse(0.4e-3) => at(0, 0), pulse(0.8e-3) => at(250e-6, 0)]
res = run_simulation(tissue, beams; Lx = 0.9e-3, Ly = 0.9e-3, nx = 36, ny = 36,
                     t_end = 1.4e-3, dt = 1e-6, Lz = 80e-6, nz = 160)
```

The intensities of all beams add up, so beams may also overlap in time or space. Spots fired together, as one pulse, can be a single beam whose profile is the sum of the spots. Example 7 shows both. `ablation_threshold` takes a single beam.

By default the surface is insulated and the tissue is not perfused, as in the paper. With `h_air` [W/(m²·K)], e.g. `h_air = 10` for still air, the surface is cooled by air at `T_air` [°C]. With `perfusion` [1/s], blood at `T_blood` [°C] perfuses the tissue. The rate is a number, or a function of the depth [m] for layers with and without blood vessels:

```julia
res = run_simulation(tissue, laser; h_air = 10.0,
                     perfusion = z -> 0.1e-3 < z < 1.5e-3 ? 1.25e-3 : 0.0,   # perfused dermis below the epidermis
                     t_end = 60.0, dt = 0.02, Lz = 10e-3, nz = 100)
```

`T_air` and `T_blood` default to `T_initial`, so that the uniform initial temperature is steady and the air and the blood take up only the heat from the laser. Below 100 °C and with a constant `mu` the model is linear, so the temperature rise it computes can be added to the real temperature before the treatment, which is not uniform, as long as that is steady. With `T_air` or `T_blood` different from `T_initial` the temperature also changes without the laser.

The absorption coefficient `mu` [1/m] of `Tissue` is a number or a function of the temperature [°C], such as the one fitted to the data of Shori et al. (Model):

```julia
tissue = Tissue(mu = T -> T <= 80 ? 943e3 : 943e3 / (1 + (T - 80) / 102))
```

The light absorbed in each cell is then recomputed in every time step, which makes a step 60 to 80 % slower on the CPU.

`plot_results` shows the probe temperatures and the temperature and damage profiles on the beam axis. For a 3D run it adds the peak temperature in three orthogonal slices, which sliders move through the domain, with the boiled (above 100 °C), coagulated and ablated zones outlined on the vertical slices and the probe positions marked; maps of the delivered fluence and the ablation and coagulation depths; and the ablated and coagulated volumes.

With `frames = 100`, `run_simulation` also records a time-lapse of the whole temperature field, which `plot_timelapse(res)` shows in the same kind of slices, with the zones that are boiling, coagulated and ablated at each time and the ablated tissue left out, or, for a single column, as the temperature profile with the ablated layer and the coagulated layer below it (Example 8). It replays them with a time slider and a play button; `plot_timelapse(res; file = "timelapse.mp4")` also saves it as a video. A frame takes 4 bytes per cell, 0.6 MB in Example 5, so large grids need fewer frames. With `live = true` the time-lapse is shown during the run.

`plot_slices(res, data)` shows such slices of any 3D field, by default the peak temperature, or e.g. the fractional damage `1 .- exp.(-res.Omega)`.

With `use_gpu = true`, `run_simulation` and `ablation_threshold` run the time loop on an NVIDIA GPU with [CUDA.jl](https://cuda.juliagpu.org/), in double precision like the CPU. This needs an NVIDIA GPU with a current driver. The results are ordinary arrays either way and agree with the CPU to rounding error. Each time step launches a few GPU kernels and reads back the result of the ablation check and the probe temperatures, which costs about 0.2 ms whatever the grid size, so the GPU pays off only on large grids. The CPU takes about 30 ns per cell and time step. On an RTX 2060 SUPER, compared with one CPU core, the GPU is slower below about 7 × 10³ cells, 1.3 times faster at 10⁴ cells, 5 times faster at 10⁵ cells and 8 to 9 times faster at 10⁶ cells and more. Example 1, with 400 cells, takes 1.3 s on the GPU and 0.07 s on the CPU. The first GPU run in a Julia session takes about 10 s longer, while CUDA starts and compiles the kernels.

## Running

```bash
julia --project=. -e 'using Pkg; Pkg.instantiate()'           # install dependencies
julia --project=. -e 'using Pkg; Pkg.test()'                  # run the tests
julia --project=. Examples/Example1_single_pulse.jl           # run an example
```

The examples open GLMakie windows; run them from the REPL (`include("Examples/Example1_single_pulse.jl")`) to keep the windows open.

## Comparison with the paper

The tests check the code against exact references: the analytic heat-diffusion solution below the boiling point, energy conservation of a pulse train, the energy needed to reach the onset of ablation without conduction, and the temperature profile without conduction for an absorption coefficient that depends on the temperature. The paper's own results are not fully consistent, so they are not used as references. With the default parameters:

| Quantity | This code | Paper |
|---|---|---|
| Ablation temperature `T_ab` | 265 °C | 252 °C |
| Energy density at the onset of ablation without conduction (Fig. 3) | 0.93 J/mm³ | 0.89 J/mm³ |
| Ablation threshold, 50 µs / 300 µs / 1200 µs (Fig. 7) | 0.48 / 0.73 / 1.18 J/cm² | 0.48 / 0.82 / 1.42 J/cm² |
| Coagulation depth at 300 µs, 0.25 / 0.6 J/cm² (Fig. 6) | 8.9 / 23.9 µm | 8.5 / 18.5 µm |
| Peak surface temperature, 300 µs, 0.6 J/cm² (Fig. 4) | 226 °C | 212 °C |
| Same, ordinary heat diffusion without boiling (Fig. 4, dashed) | 233 °C | ≈ 248 °C |
| Coagulation depth, 10 pulses at 10 Hz, 0.6 J/cm² (Fig. 12) | 219 µm | ≈ 165 µm |

- The paper gives no values for `cw`, `cv` and `q(T0)`, only that `cv` is isochoric. With the isochoric specific heat of water vapour, `cv = 1410 J/(kg·K)` (the default), (5) gives 265 °C at `σc = 3.7 MPa`, not 252 °C. With the isobaric one, `cv = 2080 J/(kg·K)`, it gives 258 °C and a 300 µs threshold of 0.71 J/cm².
- The temperature rise of the dashed curve in Fig. 4 is about 8 % above that of the exact solution. A node-based grid with the surface node at `z = 0` over-deposits the laser energy by `μΔz / (1 − exp(−μΔz)) = 1.077` at `Δz = 0.5 µm`, which matches this excess.
- The agreement is good for short pulses and low fluences, where the tissue spends little time above 100 °C. With more boiling and conduction, the paper puts less heat at depth than energy conservation requires.
- The paper's 50 µm domain shifts the single-pulse coagulation depth by about 2 % through the bottom boundary; the examples use 200 µm.
