using LaserAblation
using LaserAblation: effective_heat_capacity, T_K
using CUDA: CUDA
using SpecialFunctions
using Test

const skin = Tissue()
const c_liquid = skin.w * skin.cw + (1 - skin.w) * skin.cs  # specific heat below the boiling point
mu_skin(T) = T <= 80 ? 9430 : 9430 / (1 + (T - 80) / 102)  # a temperature-dependent absorption coefficient (README)

# Temperature rise for a continuous source μ I0 exp(-μz) switched on at t = 0 in a homogeneous
# semi-infinite medium with an insulated surface (Carslaw & Jaeger)
function analytic_rise(z, t; I0, mu, k, D)
    t <= 0 && return 0.0
    s = sqrt(D * t)
    x = z / (2s)
    ierfc = exp(-x^2) / sqrt(pi) - x * erfc(x)
    return I0 / k * (2s * ierfc - exp(-mu * z) / mu + exp(-x^2) * (erfcx(mu * s - x) + erfcx(mu * s + x)) / (2mu))
end

# Temperature rise at time t after an instantaneous pulse of peak fluence F with a Gaussian profile of 1/e² radius w,
# in the same medium: the lateral spreading of the Gaussian times the 1D solution in depth
function analytic_pulse(r, z, t; F, w, mu, k, D)
    s = sqrt(D * t)
    x = z / (2s)
    w2 = w^2 + 8D * t
    return F * D / k * w^2 / w2 * exp(-2r^2 / w2) * mu / 2 * exp(-x^2) * (erfcx(mu * s - x) + erfcx(mu * s + x))
end

@testset "LaserAblation" begin
    @testset "Equation of state" begin
        @test cavity_state(skin, skin.T0) == (p = skin.p0, v = 1.0, x = 0.0)
        @test cavity_state(skin, ablation_temperature(skin)).p ≈ skin.sigma_c
        # The pressure peaks at 18.08 MPa, at 591 °C: a sigma_c just below is reached, and one above never is
        m = Tissue(sigma_c = 18.08)
        @test cavity_state(m, ablation_temperature(m)).p ≈ m.sigma_c
        @test_throws ErrorException ablation_temperature(Tissue(sigma_c = 18.09))

        # The volume is continuous at the cross-over volume 4 V0
        p_cross = skin.p0 + (cbrt(4) - 1) * 2skin.E1 / (1 + skin.nu)
        @test LaserAblation.relative_volume(skin, p_cross * (1 - 1e-12))[1] ≈ 4
        @test LaserAblation.relative_volume(skin, p_cross)[1] ≈ 4

        # With cw = cv the latent heat is constant, eq. (4) is the exact derivative of eq. (5), and the
        # effective heat capacity must follow from finite differences of the cavity state
        m = Tissue(cv = skin.cw)
        for T in (110.0, 140.0, 170.0, 250.0)  # both elastic regimes
            h = 1e-4
            s₋, s, s₊ = cavity_state(m, T - h), cavity_state(m, T), cavity_state(m, T + h)
            dxdT, dpdT = (s₊.x - s₋.x) / 2h, (s₊.p - s₋.p) / 2h
            c_fd = m.w * (m.q0 * dxdT + m.r * s.x + m.cw - dpdT / m.rho_w) + (1 - m.w) * m.cs
            @test effective_heat_capacity(m, T + T_K) ≈ c_fd rtol = 1e-6
        end
    end

    @testset "Heat diffusion below the boiling point" begin
        F, τ = 0.05, 300e-6  # 0.05 J/cm² keeps the tissue below 100 °C
        D = skin.k / (skin.rho * c_liquid)
        times = [150e-6, 300e-6, 1e-3]
        res = run_simulation(skin, Laser(fluence = F, duration = τ);
                             t_end = 1e-3, dt = 0.2e-6, Lz = 100µm, nz = 400, snapshots = times)
        @test maximum(res.T_peak) < skin.T0
        for (j, t) in enumerate(times)
            exact = [36 + analytic_rise(z, t; I0 = F / τ, mu = skin.mu, k = skin.k, D) -
                     analytic_rise(z, t - τ; I0 = F / τ, mu = skin.mu, k = skin.k, D) for z in res.z]
            @test maximum(abs.(res.T_snapshot[1, 1, :, j] .- exact)) < 2e-3 * (maximum(exact) - 36)
        end
        # A snapshot after t_end is not recorded, with a warning
        late = @test_logs (:warn, r"after t_end") run_simulation(skin, Laser(fluence = F, duration = τ);
                                                                 t_end = 200e-6, dt = 1e-6, Lz = 100µm, nz = 200,
                                                                 snapshots = [100e-6, 3e-4])
        @test late.t_snapshot ≈ [100e-6]
    end

    @testset "Cooling by air" begin
        # Without a laser, tissue at 36 °C cooled at the surface by air at 16 °C, against the solution for a
        # semi-infinite solid (Carslaw & Jaeger), with ξ = z/(2√(Dt)) and h = Inf for a surface held at 16 °C:
        # (T - 36)/(16 - 36) = erfc(ξ) - exp(-ξ²) erfcx(ξ + h√(Dt)/k)
        D = skin.k / (skin.rho * c_liquid)
        times = [1e-3, 5e-3]
        for h in (2.0, Inf)
            res = run_simulation(skin, t -> 0.0; h_air = h, T_air = 16.0, t_end = 5e-3, dt = 2e-6, Lz = 300µm,
                                 nz = 300, snapshots = times)
            for (j, t) in enumerate(times)
                ξ, s = res.z ./ (2sqrt(D * t)), sqrt(D * t)
                exact = 36 .- 20 .* (erfc.(ξ) .- exp.(-ξ .^ 2) .* erfcx.(ξ .+ h * s / skin.k))
                @test maximum(abs.(res.T_snapshot[1, 1, :, j] .- exact)) < 2e-3 * 20
            end
        end
        # A surface held at the air temperature needs a shorter time step
        @test_throws ErrorException run_simulation(skin, t -> 0.0; h_air = Inf, t_end = 1e-3, dt = 4e-6, Lz = 300µm,
                                                   nz = 300)
    end

    @testset "Blood perfusion" begin
        # Without a laser, tissue at 36 °C perfused by blood at 46 °C approaches it at the rate ω ρ_b c_b/(ρ c),
        # to the first-order error of the time steps
        ω, t = 0.01, 20.0
        exact = -10exp(-ω * skin.rho_b * skin.cb / (skin.rho * c_liquid) * t)  # T - 46
        kw = (T_blood = 46.0, t_end = t, dt = 0.01, Lz = 4mm, nz = 4)
        @test run_simulation(skin, t -> 0.0; perfusion = ω, kw...).T[:] .- 46 ≈ fill(exact, 4) rtol = 1e-4
        # Without conduction each layer follows its own perfusion rate, here zero in the upper two
        res = run_simulation(Tissue(k = 0.0), t -> 0.0; perfusion = z -> z > 2mm ? ω : 0.0, kw...)
        @test res.T[:] .- 46 ≈ [-10, -10, exact, exact] rtol = 1e-4
    end

    @testset "Thermal damage" begin
        # Tissue held at 60 °C, without a laser or conduction, accumulates Ω = A exp(-Ea/(R T)) t, eq. (10)
        res = run_simulation(Tissue(k = 0.0), t -> 0.0; T_initial = 60.0, t_end = 1.0, dt = 1e-3, Lz = 1mm, nz = 2)
        @test res.Omega ≈ fill(skin.A * exp(-skin.Ea / (8.314 * (60 + T_K))), 1, 1, 2) rtol = 1e-12
    end

    @testset "Heat diffusion from a Gaussian beam" begin
        # A pulse delivered in the first time step
        F, w, dt = 0.05, 10µm, 0.2e-6
        D = skin.k / (skin.rho * c_liquid)
        times = [50e-6, 100e-6]  # the peak has dropped by 31 % and 47 % through lateral diffusion
        res = run_simulation(skin, [F / dt]; beam = gaussian(w), Lx = 60µm, Ly = 60µm, nx = 60, ny = 60,
                             t_end = 100e-6, dt, Lz = 30µm, nz = 120, snapshots = times, frames = 3)
        for (j, t) in enumerate(times)
            exact = [36 + analytic_pulse(hypot(x, y), z, t - dt; F, w, mu = skin.mu, k = skin.k, D)
                     for x in res.x, y in res.y, z in res.z]  # the pulse ends after the first step
            @test maximum(abs.(res.T_snapshot[:, :, :, j] .- exact)) < 2e-3 * (maximum(exact) - 36)
        end

        # The time-lapse frames at 0, 50 and 100 µs hold the same fields, in single precision
        @test [f.t for f in res.frames] ≈ [0; times]
        @test res.frames[2].T == Float32.(res.T_snapshot[:, :, :, 1])
        @test res.frames[3].T == Float32.(res.T_snapshot[:, :, :, 2])
        depth = [coagulation_depth(res.Omega[i, j, :], res.z) for i in eachindex(res.x), j in eachindex(res.y)]
        @test res.frames[3].coagulation_depth == depth
        # The frames include t = 0 and t_end, so a single one is refused
        @test_throws ErrorException run_simulation(skin, [F / dt]; t_end = 100e-6, dt, Lz = 30µm, nz = 120, frames = 1)
    end

    @testset "Symmetric beams" begin
        # A beam symmetric about x = 0 and y = 0 is simulated on a quarter of the box, mirrored back exactly. Breaking
        # the symmetry by 1e-9 makes the code simulate all of the box, which must give the same result.
        kw = (Lx = 120µm, Ly = 120µm, nx = 24, ny = 24, t_end = 400e-6, dt = 1e-6, Lz = 50µm, nz = 100,
              probes = [(10µm, 5µm, 2µm), (-10µm, -5µm, 2µm)])
        laser = Laser(fluence = 1.5, duration = 300e-6)  # through boiling and ablation
        symmetric = run_simulation(skin, laser; beam = gaussian(20µm), kw...)
        whole = run_simulation(skin, laser; beam = (x, y) -> (1 + 1e-9 * (x > 0)) * gaussian(20µm)(x, y), kw...)
        @test ablation_depth(symmetric) > 0
        @test isequal(symmetric.T, reverse(symmetric.T, dims = 1))
        @test isequal(symmetric.T, reverse(symmetric.T, dims = 2))
        @test isequal(symmetric.T_probe[:, 1], symmetric.T_probe[:, 2])
        @test whole.ablation_depth == symmetric.ablation_depth
        @test whole.T ≈ symmetric.T rtol = 1e-8 nans = true
        @test whole.Omega ≈ symmetric.Omega rtol = 1e-6
        @test whole.Q ≈ symmetric.Q rtol = 1e-6
        @test whole.T_probe ≈ symmetric.T_probe rtol = 1e-8 nans = true
    end

    @testset "Energy conservation of a pulse train" begin
        F, depth = 0.05, 200µm
        laser = Laser(fluence = F, duration = 300e-6, n_pulses = 3, rep_rate = 1e3)
        # dt does not divide the pulse
        res = run_simulation(skin, laser; t_end = 2.5e-3, dt = 0.7e-6, Lz = depth, nz = 400)
        stored = sum(skin.rho * c_liquid .* (res.T .- 36)) * 0.5µm
        @test stored ≈ 3F * (1 - exp(-skin.mu * depth)) rtol = 1e-8
        @test_throws ErrorException Laser(fluence = F, duration = 0.0)  # which would deliver F/0

        # Time steps that span several pulses, on a coarse grid
        laser = Laser(fluence = F, duration = 20e-6, n_pulses = 10, rep_rate = 1e4)
        res = run_simulation(skin, laser; t_end = 2e-3, dt = 0.25e-3, Lz = 2mm, nz = 40)
        @test sum(skin.rho * c_liquid .* (res.T .- 36)) * 50µm ≈ 10F rtol = 1e-8

        # A Gaussian beam in a box of 2X × 2X that holds all of it: the energy is F π w²/2
        w, X, n, dz = 20µm, 80µm, 20, 0.5µm
        res = run_simulation(skin, Laser(fluence = F, duration = 300e-6); beam = gaussian(w),
                             Lx = 2X, Ly = 2X, nx = n, ny = n, t_end = 0.5e-3, dt = 0.7e-6, Lz = 100µm, nz = 200)
        dx = 2X / n
        stored = sum(skin.rho * c_liquid .* (res.T .- 36)) * dx^2 * dz
        @test stored ≈ F * π * w^2 / 2 * erf(sqrt(2) * X / w)^2 * (1 - exp(-skin.mu * 100µm)) rtol = 1e-8
        @test stored ≈ sum(res.fluence) * dx^2 * (1 - exp(-skin.mu * 100µm)) rtol = 1e-8  # the delivered fluence
    end

    @testset "Absorbed energy" begin
        # Through boiling and ablation, each column absorbs the fluence delivered to it, as the box is deep enough that
        # no light leaves it, and ablated cells keep what they absorbed. Below the boiling point, without conduction,
        # a cell has absorbed the heat it stores.
        kw = (beam = gaussian(20µm), Lx = 120µm, Ly = 120µm, nx = 24, ny = 24, t_end = 400e-6, dt = 1e-6, Lz = 100µm,
              nz = 200)
        for mu in (skin.mu, mu_skin)
            res = run_simulation(Tissue(; mu), Laser(fluence = 1.5, duration = 300e-6); kw...)
            @test ablation_depth(res) > 0
            @test dropdims(sum(res.Q, dims = 3), dims = 3) * 0.5µm ≈ res.fluence rtol = 1e-9
            res = run_simulation(Tissue(k = 0.0; mu), Laser(fluence = 0.01, duration = 300e-6); kw...)
            @test maximum(res.T) < skin.T0
            @test res.Q ≈ skin.rho * c_liquid .* (res.T .- 36) rtol = 1e-9
        end
    end

    @testset "Several beams" begin
        # Two mirror-image spots fired one after the other, so the pattern is not always symmetric. Below the boiling
        # point the rise is linear in the source, so it is the sum of the rises from each beam alone.
        F, w, a = 0.04, 15µm, 25µm
        spot(x0) = (x, y) -> gaussian(w)(x - x0, y)
        b1 = Laser(fluence = F, duration = 50e-6) => spot(-a)
        b2 = Laser(fluence = F, duration = 50e-6, delay = 120.3e-6) => spot(a)
        kw = (Lx = 120µm, Ly = 80µm, nx = 24, ny = 16, t_end = 300e-6, dt = 0.7e-6, Lz = 100µm, nz = 200,
              snapshots = [100e-6])
        both, alone1, alone2 = (run_simulation(skin, b; kw...) for b in ([b1, b2], [b1], [b2]))
        @test maximum(both.T_peak) < skin.T0
        @test both.fluence ≈ alone1.fluence .+ alone2.fluence rtol = 1e-12
        @test both.T .- 36 ≈ (alone1.T .- 36) .+ (alone2.T .- 36) rtol = 1e-10
        @test both.T_snapshot .- 36 ≈ (alone1.T_snapshot .- 36) .+ (alone2.T_snapshot .- 36) rtol = 1e-10
    end

    @testset "Local equation of state without conduction (paper Fig. 3)" begin
        # The energy density absorbed at the surface up to the onset of ablation equals ∫ ρ c_eff dT
        m, I0, dz = Tissue(k = 0.0), 1e3, 0.5µm
        res = run_simulation(m, Laser(fluence = I0 * 1e-3, duration = 1e-3); t_end = 1e-3, dt = 0.05e-6, Lz = 5µm,
                             nz = 10)
        absorbed = I0 * (1 - exp(-m.mu * dz)) / dz * res.t_ablation
        Ts = range(36 + T_K, ablation_temperature(m) + T_K, length = 1_000_001)
        @test absorbed ≈ sum(m.rho * effective_heat_capacity(m, T) for T in Ts) * step(Ts) rtol = 1e-3
    end

    @testset "Temperature-dependent absorption" begin
        # A constant function gives the result of the constant, through boiling and ablation
        laser, grid = Laser(fluence = 1.0, duration = 300e-6), (t_end = 400e-6, dt = 1e-6, Lz = 100µm, nz = 200)
        ref, res = (run_simulation(m, laser; grid...) for m in (skin, Tissue(mu = T -> skin.mu)))
        @test ablation_depth(ref) > 0 && res.ablation_depth == ref.ablation_depth && res.t_ablation == ref.t_ablation
        for f in (:T_peak, :T, :Omega)
            @test getfield(res, f) ≈ getfield(ref, f) rtol = 1e-12 nans = true
        end

        # Without conduction the profile depends only on the fluence. The fluence that passes the depth where the tissue
        # is at T is g(T) = ∫ρ c_eff/μ dT from 36 °C, and the tissue absorbs e(T) = ∫ρ c_eff dT = -dg/dz, so that T is
        # reached at the depth z(T) = ∫ρ c_eff/(e μ) dT from T to the surface temperature, here 200 °C
        m, dz = Tissue(k = 0.0, mu = mu_skin), 0.05µm
        Ts = range(36.0, 260.0, length = 224_001)
        c = [m.rho * effective_heat_capacity(m, T + T_K) for T in Ts]
        ∫(f) = [0; cumsum((f[1:end-1] .+ f[2:end]) ./ 2 .* step(Ts))]
        at(v, T) = (x = (T - 36) / step(Ts) + 1; i = floor(Int, x); v[i] + (x - i) * (v[i + 1] - v[i]))
        e, g = ∫(c), ∫(c ./ mu_skin.(Ts))
        Z = ∫([0; c[2:end] ./ (e[2:end] .* mu_skin.(Ts[2:end]))])  # the first interval cancels in z(T)
        res = run_simulation(m, Laser(fluence = at(g, 200.0), duration = 50e-6); t_end = 50e-6, dt = 0.05e-6,
                             Lz = 10µm, nz = 200)
        hot = res.T[:] .> 40
        @test maximum(abs.(at(Z, 200.0) .- at.(Ref(Z), res.T[hot]) .- res.z[hot])) < 0.05dz
    end

    @testset "Removal of ablated tissue" begin
        # Without conduction, the light delivered is the heat H = ∫ρ c_eff dT from 36 °C in the ablated cells, at the
        # ablation temperature to within a step, plus that left in the tissue; for μ(T) it must pass the ablated cells.
        m, I0, dz, t = Tissue(k = 0.0), 1e4, 0.5µm, 0.5e-3
        Ts = range(36.0, 300.0, length = 264_001)
        c_eff = [m.rho * effective_heat_capacity(m, T + T_K) for T in Ts]
        Hs = [0; cumsum((c_eff[1:end-1] .+ c_eff[2:end]) ./ 2 .* step(Ts))]
        H(T) = Hs[round(Int, (T - 36) / step(Ts)) + 1]
        for mu in (m.mu, mu_skin)
            res = run_simulation(Tissue(k = 0.0; mu), t -> I0; t_end = t, dt = 0.02e-6, Lz = 100µm, nz = 200)
            ablated = count(isnan, res.T)
            @test ablation_depth(res) ≈ ablated * dz
            @test ablated * dz * H(ablation_temperature(m)) + sum(H, filter(!isnan, res.T)) * dz ≈ I0 * t rtol = 1e-3
        end
    end

    @testset "Ablation threshold and coagulation depth" begin
        grid = (dt = 1e-6, Lz = 100µm, nz = 200)
        F_th = ablation_threshold(skin, Laser(fluence = 0, duration = 300e-6); grid...)
        laser(F) = Laser(fluence = F, duration = 300e-6)
        res = run_simulation(skin, laser(1.01F_th); t_end = 300e-6, grid..., frames = 2, stop_at_ablation = true)
        @test res.t_ablation !== nothing
        @test [f.t for f in res.frames] == [0, res.t_ablation]  # the last frame is at the onset of ablation
        removed = run_simulation(skin, laser(1.01F_th); t_end = 300e-6, grid..., frames = 2)  # goes on, ablating
        @test removed.t_ablation == res.t_ablation
        @test removed.frames[end].t ≈ 300e-6
        @test ablation_depth(removed) > 0 && removed.frames[end].ablation_depth == removed.ablation_depth
        @test run_simulation(skin, laser(0.99F_th); t_end = 300e-6, grid...).t_ablation === nothing
        # No fluence ablates with a pulse that starts after t_end
        @test_throws ErrorException ablation_threshold(skin, Laser(fluence = 0, duration = 300e-6, delay = 1e-3);
                                                       t_end = 500e-6, grid...)

        # Ω = 0.5 lies 2/3 of the way from Ω = 2 to 0.25 in log Ω
        @test coagulation_depth([2.0, 0.25], [0.5, 1.5]) ≈ 0.5 + 2 / 3
        # Below a cooled surface it is the bottom of the coagulated layer, and without one 0
        @test coagulation_depth([0.25, 2.0, 0.25], [0.5, 1.5, 2.5]) ≈ 1.5 + 2 / 3
        @test coagulation_depth([0.25, 0.4], [0.5, 1.5]) == 0
    end

    @testset "Intensity as a function or a vector" begin
        # A flat-top pulse given either way matches the Laser, through boiling
        F, τ = 0.6, 300e-6
        grid = (dt = 1e-6, Lz = 100µm, nz = 200)
        ref = run_simulation(skin, Laser(fluence = F, duration = τ); t_end = 1e-3, grid...)
        for laser in (t -> t < τ ? F / τ : 0.0, fill(F / τ, 300))
            res = run_simulation(skin, laser; t_end = 1e-3, grid...)
            for f in (:T_peak, :T, :Omega)
                @test getfield(res, f) ≈ getfield(ref, f) rtol = 1e-12
            end
        end

        # A delayed Laser matches the same pulse given as a function, to the rounding of the pulse edges
        delayed = run_simulation(skin, Laser(fluence = F, duration = τ, delay = 200e-6); t_end = 1e-3, grid...)
        shifted = run_simulation(skin, t -> 200e-6 <= t < 200e-6 + τ ? F / τ : 0.0; t_end = 1e-3, grid...)
        for f in (:T_peak, :T, :Omega)
            @test getfield(delayed, f) ≈ getfield(shifted, f) rtol = 1e-10
        end

        # Only the shape counts for the threshold; t_end defaults to the end of the vector
        F_th = ablation_threshold(skin, Laser(fluence = 0, duration = τ); grid...)
        @test ablation_threshold(skin, t -> t < τ ? 1.0 : 0.0; t_end = τ, grid...) ≈ F_th
        @test ablation_threshold(skin, ones(300); grid...) ≈ F_th
    end

    @testset "Default time step" begin
        # 0.9 of the stability limit rounded down to two significant digits: 1 µs for cells of 0.5 µm (limit 1.125 µs)
        # and 4 µs for 1 µm (4.5 µs), with the results of that dt given
        laser, grid = Laser(fluence = 1.5, duration = 300e-6), (t_end = 400e-6, Lz = 100µm, nz = 200)
        res = run_simulation(skin, laser; grid...)
        @test res.dt == 1e-6 && isequal(res.T, run_simulation(skin, laser; grid..., dt = 1e-6).T)
        @test run_simulation(skin, laser; t_end = 400e-6, Lz = 100µm, nz = 100).dt == 4e-6
        pulse(t) = t < 300e-6 ? 1.0 : 0.0
        @test ablation_threshold(skin, pulse; grid...) == ablation_threshold(skin, pulse; grid..., dt = 1e-6)
        # An intensity vector, whose elements last dt, needs it given, and so does a tissue without conduction
        @test_throws ErrorException run_simulation(skin, ones(10); grid...)
        @test_throws ErrorException run_simulation(Tissue(k = 0.0), laser; grid...)
        @test_throws ErrorException run_simulation(skin, laser; grid..., nx = 4)  # several cells across need Lx
    end

    @testset "Saving and loading" begin
        # A 3D run through ablation with μ(T), probes, snapshots and frames, and a 1D run with none of them, come back
        # exactly, with the keywords; μ(T) as its table at every 1 °C, interpolated linearly in between
        laser, kw = Laser(fluence = 1.5, duration = 300e-6), (t_end = 400e-6, dt = 1e-6, Lz = 50µm, nz = 100)
        runs = (run_simulation(Tissue(mu = mu_skin), laser; beam = gaussian(20µm), Lx = 60µm, Ly = 40µm, nx = 6, ny = 4,
                               probes = [0, (10µm, 5µm, 2µm)], snapshots = [100e-6, 200e-6], frames = 3, kw...),
                run_simulation(skin, Laser(fluence = 0.1, duration = 100e-6); kw...))
        @test runs[1].t_ablation !== nothing && runs[2].t_ablation === nothing
        mktempdir() do dir
            for res in runs
                file = joinpath(dir, "result.h5")
                save_simulation(file, res; laser, dt = kw.dt, note = "test", durations = (1:3) .* 1e-4)
                loaded, data = load_simulation(file)
                @test all(isequal(getfield(loaded, f), getfield(res, f))
                          for f in fieldnames(SimulationResult) if f != :tissue)
                @test all(getfield(loaded.tissue, f) == getfield(res.tissue, f) for f in fieldnames(Tissue) if f != :mu)
                μ, μ_saved = loaded.tissue.mu, res.tissue.mu
                @test μ isa Real ? μ == μ_saved :
                      μ.(0:265) == μ_saved.(0:265) && μ(100.5) ≈ (μ_saved(100) + μ_saved(101)) / 2
                @test all(data.laser[f] == getfield(laser, f) for f in fieldnames(Laser))
                @test data.dt == kw.dt && data.note == "test" && data.durations == (1:3) .* 1e-4
                # A file saved before the absorbed energy was recorded gives it as NaN
                LaserAblation.HDF5.h5open(f -> LaserAblation.HDF5.delete_object(f, "Q"), file, "r+")
                @test isequal(load_simulation(file)[1].Q, fill(NaN, size(res.T)))
            end
        end
    end

    @testset "Threads" begin
        # On several threads, each_cell! splits a pass over the cells into chunks of layers. Every cell must come out
        # exactly as from one broadcast or map!, for grids too small to split, long columns, odd sizes and thin slabs.
        for dims in ((1, 1, 400), (1, 1, 5000), (37, 29, 13), (200, 200, 3), (2, 3, 700))
            A, B = rand(dims...), rand(dims...)
            up(A, I) = A[I[1], I[2], max(I[3] - 1, 1)] - A[I]  # reads a neighbour, as the time step does
            @test LaserAblation.each_cell!(up, similar(A), (A,), CartesianIndices(A)) == up.((A,), CartesianIndices(A))
            @test LaserAblation.each_cell!((a, b) -> a * exp(-b), similar(A), A, B) == A .* exp.(-B)
        end
    end

    @testset "GPU matches the CPU" begin
        if CUDA.functional()
            # A Gaussian beam through boiling and ablation with all the options, for a constant μ and a μ(T) that is a
            # closure over a table, which is not a bitstype
            laser = Laser(fluence = 1.0, duration = 300e-6)
            kw = (beam = gaussian(30µm), Lx = 120µm, Ly = 120µm, nx = 24, ny = 24, t_end = 1e-3, dt = 1e-6,
                  Lz = 100µm, nz = 200, h_air = 0.1, T_air = 20.0, perfusion = z -> z > 20µm ? 0.1 : 0.0,
                  T_blood = 37.0, probes = [0, (20µm, -10µm, 5µm)], snapshots = [100e-6], frames = 5)
            for m in (skin, Tissue(mu = let table = mu_skin.(0:300); T -> table[round(Int, T) + 1] end))
                gpu, cpu = run_simulation(m, laser; kw..., use_gpu = true), run_simulation(m, laser; kw...)
                @test gpu.t_ablation == cpu.t_ablation !== nothing
                @test gpu.ablation_depth == cpu.ablation_depth
                for f in (:fluence, :T_probe, :T_snapshot, :T_peak, :T, :Omega, :Q)
                    @test getfield(gpu, f) ≈ getfield(cpu, f) rtol = 1e-12 nans = true
                end
                for f in (:T, :coagulation_depth, :ablation_depth)  # T in single precision
                    @test getfield.(gpu.frames, f) ≈ getfield.(cpu.frames, f) rtol = 1e-6 nans = true
                end
            end
        else
            @test_skip CUDA.functional()
        end
    end
end
