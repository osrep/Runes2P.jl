# The total energy of the electrons in whole systems of the fully kinetic mode, whose model
# test_energy_budget.jl describes:
# - the temperature of a cold plasma under a hot tail a hundred times its energy, the chain
#   that determines the temperature;
# - the energy of the knock-ons of fluid runaways;
# - a driven fully kinetic plasma;
# - the energy budgets of two grids across their interface under a field, and the total energy
#   of two grids conserved across the interface without a field;
# - DREAM's fluid heating by runaways.

@testset "energy budget of whole systems" begin
    e = Constants.ELEMENTARY_CHARGE
    c, me = Constants.SPEED_OF_LIGHT, Constants.ELECTRON_MASS
    minus(name) = LinearTerm(name; coefficient = -1)
    density_row(n) = Equation(:cold_electron_density, Algebraic(),
        PrescribedValueTerm(n), minus(:cold_electron_density))

    @testset "a cold plasma under a hot tail" begin
        # A frozen tail with a hundred times the energy of the cold electrons above a fixed
        # momentum, and a prescribed loss P of the cold electrons: T(t) = T₀ − P t/(3/2 e n).
        # The temperature follows from W_tot − W_hot; its error stays near the tolerance
        # times W_tot/W_cold, since the difference amplifies a relative error of W_tot by
        # that ratio.
        T0, n, n_hot = 100.0, 1e19, 1e19
        grid = cylindrical_grid(
            MomentumGrid(uniform_p_faces(200, 0.0, 1.0), uniform_xi_faces(2)),
            RadialGrid(uniform_r_faces(1, 0.5)))
        m = momentum_grid(grid)
        hot = [exp(-p^2 / (1 + sqrt(1 + p^2)) / (1e4 / Constants.ELECTRON_REST_ENERGY))
               for p in m.p_centers, _ in 1:2, _ in 1:1]
        hot .*= n_hot / density(grid, hot)[1]
        region = MomentumRegion(0.05)
        layout = UnknownLayout(grid.radial_grid,
            [KineticUnknown(:f, grid; scale = 1e19),
                RadialUnknown(:cold_electron_temperature; scale = 100.0),
                RadialUnknown(:cold_electron_density; scale = 1e19),
                RadialUnknown(:cold_thermal_energy; scale = THERMAL_ENERGY_FACTOR * 1e21),
                RadialUnknown(:total_electron_energy; scale = THERMAL_ENERGY_FACTOR * 1e23)])
        P = THERMAL_ENERGY_FACTOR * n * 50 / 1e-3     # half the temperature in 1 ms
        equations = [Equation(:f, TimeDerivative(), LinearTerm(:f; coefficient = 0.0)),
            Equation(:cold_electron_temperature, TimeDerivative(:total_electron_energy),
                PrescribedValueTerm([-P])),
            density_row([n]), thermal_energy_equation(), total_energy_equation(:f, grid; region)]
        u0 = zeros(length(layout))
        kinetic_array(u0, layout, 1) .= hot
        unknown_values(u0, layout, 2) .= T0
        unknown_values(u0, layout, 3) .= n
        # the temperature is determined through W_tot ← W_cold ← T although the threshold is fixed
        system = EquationSystem(layout, equations; initial_state = u0)
        times = collect(range(0.0, 1e-3; length = 11))
        solution = integrate(system, u0, times; stepper = FixedSteps())
        W = solution.states[:, 1]
        @test unknown_values(W, layout, 5)[1] / unknown_values(W, layout, 4)[1] > 90
        for (k, t) in enumerate(times)
            @test unknown_values(solution.states[:, k], layout, 2)[1] ≈
                  T0 - P * t / (THERMAL_ENERGY_FACTOR * n) rtol = 1e-7
        end
        # without the chain, nothing would determine the temperature: its row holds the
        # derivative of an energy that does not read it
        unrelated = [equations[1],
            Equation(:cold_electron_temperature, TimeDerivative(:total_electron_energy),
                PrescribedValueTerm([-P])),
            density_row([n]), Equation(:cold_thermal_energy, Algebraic(),
                PrescribedValueTerm([1.0]), minus(:cold_thermal_energy)),
            total_energy_equation(:f, grid; region)]
        @test_throws "nothing determines it" EquationSystem(layout, unrelated; initial_state = u0)
    end

    @testset "the energy of the knock-ons of fluid runaways" begin
        # A frozen tail: the equation of f holds the Rosenbluth-Putvinski source alone, with
        # prescribed n_re and n_tot, and the row of the temperature the energy P of its
        # knock-ons. With the hot region below the cutoff every knock-on joins W_hot, so the
        # cold temperature stays. With the region above p_max, W_hot = 0 and the cold
        # electrons take P: T(t) = T₀ + P t/(3/2 e n).
        T0, n, n_re, n_tot = 100.0, 1e19, 3e16, 1e20
        p_cutoff = 0.04
        grid = cylindrical_grid(
            MomentumGrid(uniform_p_faces(40, 0.0, 0.8), uniform_xi_faces(2)),
            RadialGrid(uniform_r_faces(1, 0.5)))
        m = momentum_grid(grid)
        source = RosenbluthPutvinskiSourceTerm(:f, grid; p_cutoff, electric_field = nothing)
        # P = n_re n_tot Σ_i mₑc²(γ_i − 1) R_i over the cells above the cutoff, a face here, each
        # in the pitch cell ξ > 0 of the two
        P = n_re * n_tot *
            sum(Constants.ELECTRON_REST_ENERGY * e * (sqrt(1 + m.p_centers[i]^2) - 1) *
                rosenbluth_putvinski_rate(m.p_faces[i], m.p_faces[i + 1])
            for i in 1:40 if m.p_faces[i] >= p_cutoff)
        layout = UnknownLayout(grid.radial_grid,
            [KineticUnknown(:f, grid; scale = 1e16),
                RadialUnknown(:cold_electron_temperature; scale = 100.0),
                RadialUnknown(:cold_electron_density; scale = 1e19),
                RadialUnknown(:cold_thermal_energy; scale = THERMAL_ENERGY_FACTOR * 1e21),
                RadialUnknown(:total_electron_energy; scale = THERMAL_ENERGY_FACTOR * 1e21),
                RadialUnknown(:runaway_density; scale = 1e16),
                RadialUnknown(:total_electron_density; scale = 1e20)])
        prescribed(name, value) = Equation(name, Algebraic(), PrescribedValueTerm([value]), minus(name))
        function knockon_run(region)
            equations = [Equation(:f, TimeDerivative(), source),
                prescribed(:runaway_density, n_re), prescribed(:total_electron_density, n_tot),
                Equation(
                    :cold_electron_temperature, TimeDerivative(:total_electron_energy),
                    KineticEnergyChangeTerm(source)),
                density_row([n]), thermal_energy_equation(), total_energy_equation(:f, grid; region)]
            u0 = zeros(length(layout))
            unknown_values(u0, layout, 2) .= T0
            unknown_values(u0, layout, 3) .= n
            unknown_values(u0, layout, 6) .= n_re
            unknown_values(u0, layout, 7) .= n_tot
            system = EquationSystem(layout, equations; initial_state = u0)
            times = collect(range(0.0, 1e-3; length = 11))
            solution = integrate(system, u0, times; stepper = FixedSteps())
            temperatures = [unknown_values(solution.states[:, k], layout, 2)[1]
                            for k in 1:11]
            return times, temperatures
        end
        # every knock-on in W_hot: the limit 0.02 lies a cell below the cutoff 0.04, the lower
        # face of the first cell of the source, and gives an envelope of 1 in every cell of
        # the source. Measured: |T − T₀|/T₀ of at most 2.8e-16, against the rise (T − T₀)/T₀
        # of 9.1e-2 of the second run.
        times, temperatures = knockon_run(MomentumRegion(0.02))
        @test maximum(abs.(temperatures .- T0)) / T0 < 1e-12
        # no knock-on in W_hot: the cold electrons take their whole energy. Measured:
        # |T − T_exact|/T_exact of at most 9.1e-16.
        times, temperatures = knockon_run(MomentumRegion(0.9))
        exact = T0 .+ P .* times ./ (THERMAL_ENERGY_FACTOR * n)
        @test exact[end] - T0 > 0.05 * T0
        @test maximum(abs.(temperatures .- exact) ./ exact) < 1e-12
    end

    @testset "a driven fully kinetic plasma" begin
        # One hot-tail grid with the bulk in f, a prescribed field, the cold density from the
        # free electrons minus the hot ones, the particle source that keeps the bulk, DREAM's
        # corrected ohmic current, and the total energy of the electrons. Once f
        # carries its ohmic current, the electrons gain σ E² with Braams and Karney's σ, within
        # the accuracy of DREAM's fit of the conductivity of the kinetic operator.
        T0, n, E0 = 100.0, 1e20, 1.0
        theta = T0 / Constants.ELECTRON_REST_ENERGY
        grid = cylindrical_grid(
            MomentumGrid(uniform_p_faces(80, 0.0, 10 * sqrt(2theta)), uniform_xi_faces(6)),
            RadialGrid(uniform_r_faces(1, 0.5)))
        base = PlasmaState(; cold_electron_temperature = [T0],
            ions = [IonSpecies("D", 1, 1, [n])], electric_field = [0.0],
            magnetic_field = [0.0], cold_electron_density = [n])
        settings = CollisionSettings(mode = :full, screening = :complete)
        region = MomentumRegion(ThermalMomentum(:cold_electron_temperature; factor = 5))
        plasma = PlasmaFromUnknowns(base)
        fp = FokkerPlanckTerm(:f,
            AdvectionDiffusion(grid; scheme = :exponential_fitting, p_upper_boundary = :f_zero);
            plasma, settings, electric_field = :electric_field)
        correction = ConductivityTerm(:electric_field,
            ConductivityModel(PlasmaFromUnknowns(base; density = nothing);
                kinetic = :dream_fit))
        current(; kwargs...) = CurrentMomentTerm(:f, grid; pitch_rule = :cell_center, kwargs...)
        layout = UnknownLayout(grid.radial_grid,
            [
                RadialUnknown(:electric_field), RadialUnknown(:cold_electron_temperature; scale = 100.0),
                RadialUnknown(:cold_electron_density; scale = 1e20), RadialUnknown(
                    :hot_electron_density; scale = 1e10),
                RadialUnknown(:ohmic_current_density; scale = 1e6), RadialUnknown(
                    :hot_electron_current_density; scale = 1e2),
                RadialUnknown(:cold_thermal_energy; scale = THERMAL_ENERGY_FACTOR * 1e22),
                RadialUnknown(:total_electron_energy; scale = THERMAL_ENERGY_FACTOR * 1e22),
                RadialUnknown(:particle_source; scale = 1e22), KineticUnknown(:f, grid; scale = 1e20)])
        equations = [
            Equation(:electric_field, Algebraic(), PrescribedValueTerm([E0]), minus(:electric_field)),
            Equation(:hot_electron_density, Algebraic(),
                DensityMomentTerm(:f, grid; region), minus(:hot_electron_density)),
            Equation(:cold_electron_density, Algebraic(),
                PrescribedValueTerm([n]), minus(:hot_electron_density),
                minus(:cold_electron_density)),
            Equation(:particle_source, Constraint(),
                DensityMomentTerm(:f, grid), minus(:cold_electron_density),
                minus(:hot_electron_density); scale = n),
            Equation(:f, TimeDerivative(), fp,
                ParticleSourceTerm(:particle_source, grid, :cold_electron_temperature)),
            Equation(:hot_electron_current_density, Algebraic(),
                current(; region), minus(:hot_electron_current_density)),
            Equation(:ohmic_current_density, Algebraic(), current(),
                minus(:hot_electron_current_density), correction,
                minus(:ohmic_current_density)),
            thermal_energy_equation(), total_energy_equation(:f, grid; region),
            Equation(:cold_electron_temperature, TimeDerivative(:total_electron_energy),
                ProductTerm(:electric_field, :ohmic_current_density), ProductTerm(
                    :electric_field, :hot_electron_current_density),
                KineticEnergyLossTerm(fp; part = :sinks, region), MomentumBoundaryFluxTerm(
                    :f, fp; weight = :energy, coefficient = -1))]
        u0 = zeros(length(layout))
        f0 = [exp(-p^2 / (1 + sqrt(1 + p^2)) / theta)
              for p in momentum_grid(grid).p_centers, _ in 1:6, _ in 1:1]
        f0 .*= n / density(grid, f0)[1]
        kinetic_array(u0, layout, unknown_id(layout, :f)) .= f0
        unknown_values(u0, layout, unknown_id(layout, :electric_field)) .= E0
        unknown_values(u0, layout, unknown_id(layout, :cold_electron_temperature)) .= T0
        unknown_values(u0, layout, unknown_id(layout, :cold_electron_density)) .= n
        system = EquationSystem(layout, equations; time_scale = 1e-6, initial_state = u0)
        times = collect(range(0.0, 2e-5; length = 21))     # about 4 collision times per step
        solution = integrate(system, u0, times; stepper = FixedSteps())
        value(k, name) = only(unknown_values(solution.states[:, k], layout, unknown_id(layout, name)))
        rate = (value(21, :total_electron_energy) - value(11, :total_electron_energy)) /
               (times[21] - times[11])
        T_mid = value(16, :cold_electron_temperature)
        @test value(21, :cold_electron_temperature) > T0
        @test rate ≈ braams_karney_conductivity(n, T_mid, 1.0) * E0^2 rtol = 5e-2
        # The gap between the work of the field on the hot region, which W_hot gains in the
        # discrete equation of f, and E j_hot, which the row of the temperature charges: with
        # the total energy as the unknown the difference heats the cold electrons spuriously.
        # Here the hot region holds the tail above 5 thermal momenta.
        field = AdvectionDiffusion(grid; scheme = :exponential_fitting, p_upper_boundary = :f_zero)
        add_electric_field!(field,
            PlasmaState(;
                cold_electron_temperature = [T0], ions = [IonSpecies("D", 1, 1, [n])],
                electric_field = [E0], magnetic_field = [0.0]))
        f_end = kinetic_array(solution.states[:, 21], layout, unknown_id(layout, :f))
        df = zeros(size(f_end))
        Runes2P.apply!(df, field, f_end)
        # the energy moment over the hot region of the change of f by the field, at the
        # temperature of the end state
        changed = copy(solution.states[:, 21])
        kinetic_array(changed, layout, unknown_id(layout, :f)) .= df
        row = unknown_id(layout, :hot_electron_density)
        work = only(unknown_values(
            Runes2P.rhs!(zeros(length(changed)),
                EnergyMomentTerm(:f, grid; region), changed, layout, row,
                times[end]),
            layout,
            row))
        ej_hot = E0 * value(21, :hot_electron_current_density)
        # measured: 1.11 W/m³ of work against 0.023 W/m³ of E j_hot, 7e-7 of the heating rate.
        # Most of the work is the energy of the electrons that the field moves across the
        # threshold, E_k(p₀) Γ, which the total energy correctly takes from the cold electrons.
        @test abs(work - ej_hot) < 1e-2 * abs(rate)
    end

    @testset "the energy budgets of two grids across the interface" begin
        # A hot-tail grid to p = 0.6 and a runaway grid above it on two radii, a prescribed field,
        # argon in partial screening, bremsstrahlung and synchrotron loss, and the knock-ons of a
        # Rosenbluth-Putvinski source on the runaway grid. The schemes are central, so that the
        # energy change of each operator is the sum of the changes of its parts (the field, the
        # electron-electron collisions, the sinks), and the flux through the face is that of its
        # parts at the same interpolated face value. After one step the energy of each grid
        # changes by its channels, written out here with operators of their own.
        T0, n = 100.0, 1e19
        energy_of(p) = Constants.ELECTRON_REST_ENERGY * e * p^2 / (1 + sqrt(1 + p^2))
        radii = RadialGrid(uniform_r_faces(2, 0.5))
        hot = cylindrical_grid(MomentumGrid(uniform_p_faces(30, 0.0, 0.6), uniform_xi_faces(4)), radii)
        upper = runaway_grid(hot, uniform_p_faces(20, 0.6, 5.0)[2:end], uniform_xi_faces(6))
        mixed = PlasmaState(; cold_electron_temperature = [T0, 2T0],
            ions = [IonSpecies("D", 1, 1, [n, 2n]), IonSpecies("Ar", 18, 2, [1e18, 3e18])],
            electric_field = zeros(2), magnetic_field = fill(2.5, 2))
        partial = CollisionSettings(mode = :full, screening = :partial)
        plasma = PlasmaFromUnknowns(mixed)
        lower = FokkerPlanckTerm(:f,
            AdvectionDiffusion(hot; scheme = :central, p_upper_boundary = :interface);
            plasma, settings = partial, electric_field = :electric_field)
        re = FokkerPlanckTerm(:runaway,
            AdvectionDiffusion(upper; scheme = :central, p_lower_boundary = :interface,
                p_upper_boundary = :f_zero);
            plasma, settings = partial, electric_field = :electric_field)
        interface = MomentumInterfaceTerm(:f, :runaway, lower, re)
        source = RosenbluthPutvinskiSourceTerm(:runaway, upper; p_cutoff = 0.6, electric_field = nothing)
        layout = UnknownLayout(radii,
            [KineticUnknown(:f, hot; scale = 1e16),
                KineticUnknown(:runaway, upper; scale = 1e14),
                RadialUnknown(:electric_field; scale = 10.0),
                RadialUnknown(:cold_electron_temperature; scale = 100.0),
                RadialUnknown(:cold_electron_density; scale = 1e19),
                RadialUnknown(:runaway_density; scale = 1e16),
                RadialUnknown(:total_electron_density; scale = 1e20), RadialUnknown(:probe)])
        field = [30.0, 20.0]
        prescribed(name, values) = Equation(name, Algebraic(), PrescribedValueTerm(values), minus(name))
        u0 = zeros(length(layout))
        hot_m, upper_m = momentum_grid(hot), momentum_grid(upper)
        for ir in 1:2
            kinetic_view(u0, layout, 1, ir) .= [1e16 * exp(-p / 0.15)
                                                for p in hot_m.p_centers, _ in 1:4]
            kinetic_view(u0, layout, 2, ir) .= [2e14 * exp(-p / 2)
                                                for p in upper_m.p_centers, _ in 1:6]
        end
        values = Dict(:electric_field => field, :cold_electron_temperature => [T0, 2T0],
            :cold_electron_density => [n, 2n], :runaway_density => [1e16, 2e16],
            :total_electron_density => [1.4e20, 2.4e20], :probe => [0.0, 0.0])
        for (name, v) in values
            unknown_values(u0, layout, unknown_id(layout, name)) .= v
        end
        system = EquationSystem(layout,
            [Equation(:f, TimeDerivative(), lower, interface),
                Equation(:runaway, TimeDerivative(), re, interface, source),
                [prescribed(name, v) for (name, v) in values]...]; initial_state = u0)
        dt = 1e-7
        solution = integrate(system, u0, [0.0, dt]; stepper = FixedSteps())
        u = solution.states[:, 2]
        F = zeros(length(u))
        rhs!(F, u, system, dt)
        probe = unknown_id(layout, :probe)
        value(term) = collect(unknown_values(
            Runes2P.rhs!(zeros(length(u)), term, u, layout, probe, dt), layout, probe))
        # the energy moment of a change `df` of a distribution on its grid, per radius
        moment(grid, df) = [sum(Runes2P._energy_weights(grid, ir) .* view(df, :, :, ir))
                            for ir in 1:2]
        # the change of a distribution by the field alone, without a flux through the face or p_max
        function field_work(grid, boundaries)
            op = AdvectionDiffusion(grid; scheme = :central, boundaries...)
            Runes2P.set_unit_field_coefficients!(op)
            id = unknown_id(layout, grid === hot ? :f : :runaway)
            f = kinetic_array(u, layout, id)
            df = zeros(size(f))
            Runes2P.apply!(df, op, f; electric_field = field)
            return moment(grid, df)
        end
        change(name, grid) = moment(grid, kinetic_array(F, layout, unknown_id(layout, name)))
        # over the step, backward Euler: the change of the energy of a grid is the rate at its end
        W(state, name, grid) = moment(grid, kinetic_array(state, layout, unknown_id(layout, name)))
        for (name, grid) in ((:f, hot), (:runaway, upper))
            @test (W(u, name, grid) .- W(u0, name, grid)) ./ dt ≈ change(name, grid) rtol = 1e-8
        end

        # the runaway grid alone: the field, the heating of the cold electrons, the sinks, the
        # outflow through its p_max, the influx through the interface and the knock-ons
        field_re = field_work(upper, (
            p_lower_boundary = :interface, p_upper_boundary = :interface))
        heating_re = value(free_electron_energy_transfer_term(re))
        sinks_re = value(KineticEnergyLossTerm(re; part = :sinks, coefficient = 1))
        outflow = value(MomentumBoundaryFluxTerm(:runaway, re; weight = :energy))
        influx = change(:runaway, upper) .- moment(upper,
            kinetic_array(
                Runes2P.rhs!(zeros(length(u)), re, u, layout, 2, dt) .+
                Runes2P.rhs!(zeros(length(u)), source, u, layout, 2, dt),
                layout,
                2))
        crossing = [interface_flux(interface, u, layout, ir) for ir in 1:2]
        @test maximum(abs, influx .- energy_of(upper_m.p_centers[1]) .* crossing) <=
              1e-12 * maximum(abs, change(:runaway, upper))
        knockons = value(KineticEnergyChangeTerm(source))
        channels_re = field_re .- heating_re .- sinks_re .- outflow .+ influx .+ knockons
        scale_re = maximum(abs, hcat(
            field_re, heating_re, sinks_re, outflow, influx, knockons))
        @test maximum(abs, change(:runaway, upper) .- channels_re) <= 1e-12 * scale_re

        # the two grids together: the electrons that cross change the energy by the step between
        # the two cells at the face, which the field, the sinks and the electron-electron
        # collisions pay for their parts of the flux, the last from the cold electrons
        field_f = field_work(hot, (p_upper_boundary = :interface,))
        heating_f = value(free_electron_energy_transfer_term(lower))
        sinks_f = value(KineticEnergyLossTerm(lower; part = :sinks, coefficient = 1))
        op = Runes2P._operator_at(lower, u, layout, dt)
        ee = electron_electron_operator(hot, op.coefficient_source[].plasma, partial;
            scheme = :central, p_upper_boundary = :interface)
        # the flux through the face of the coefficients (A, D) of lower pitch cell j, at the face
        # value of the central interpolation
        function part(A_of, D_of, ir)
            distance, weight_left = Runes2P._interface_distance(interface, ir)
            f_l = kinetic_view(u, layout, 1, ir)
            f_u = kinetic_view(u, layout, 2, ir)
            overlap = interface.overlaps[ir]
            total = 0.0
            for j in 1:4, s in overlap.left_ranges[j]

                fl, fr = f_l[30, j], f_u[1, overlap.right_cells[s]]
                face = weight_left * fl + (1 - weight_left) * fr
                gamma = A_of(j) * face - D_of(j) * (fr - fl) / distance
                total += hot_m.xi_widths[j] * overlap.left_fractions[s] *
                         op.jacobian_p_faces[31, j, ir] * gamma
            end
            return total / radii.spatial_jacobian[ir]
        end
        energy_step = energy_of(upper_m.p_centers[1]) - energy_of(hot_m.p_centers[end])
        face_field = [energy_step *
                      part(j -> field[ir] * op.unit_field_advection_p[31, j, ir], j -> 0.0, ir)
                      for ir in 1:2]
        face_sinks = [energy_step *
                      part(j -> op.advection_p[31, j, ir] - ee.advection_p[31, j, ir],
                          j -> op.diffusion_p_p[31, j, ir] - ee.diffusion_p_p[31, j, ir], ir)
                      for ir in 1:2]
        # the term: the energy that the cold electrons gain, the negative of the work that the
        # collisions do on the electrons that cross
        cold_work = value(InterfaceCollisionWorkTerm(interface))
        both = change(:f, hot) .+ change(:runaway, upper)
        without = field_f .+ field_re .+ face_field .- heating_f .- heating_re .- sinks_f .-
                  sinks_re .+ face_sinks .- outflow .+ knockons
        scale = maximum(abs,
            hcat(field_f, field_re, face_field, heating_f, heating_re, sinks_f,
                sinks_re, face_sinks, outflow, knockons))
        miss = maximum(abs, both .- without)
        closure = maximum(abs, both .- (without .- cold_work))
        @info "the energy of two grids across the interface: misses by $(miss / scale) of the largest channel without the work of the collisions, $(closure / scale) with it; the work is $(cold_work) W/m³, the influx $(influx) W/m³"
        # measured: closed to 6.0e-16 of the largest channel (the field) with the term. Without
        # it the budget misses by the work, 71 and 146 W/m³ at the two radii, 1.9e-5 of the
        # largest channel and 27 % and 20 % of the energy influx through the interface.
        @test closure <= 1e-12 * scale
        @test miss > 1e-6 * scale
        @test all(cold_work .> 0)
    end

    @testset "the total energy of two grids conserved across the interface" begin
        # A tail on the hot-tail grid and a runaway grid above p = 0.6, no field, collisions with
        # the free electrons only (complete screening, no radiation): the electrons exchange
        # energy with the cold electrons alone, so W_tot of the row and the energy of the runaway
        # grid together are conserved. The friction pulls electrons down through the face, and
        # each gives the cold electrons the energy step between the two cells at the face, the
        # work of the collisions.
        T0, n = 100.0, 1e19
        radii = RadialGrid(uniform_r_faces(1, 0.5))
        hot = cylindrical_grid(MomentumGrid(uniform_p_faces(60, 0.0, 0.6), uniform_xi_faces(2)), radii)
        upper = runaway_grid(hot, uniform_p_faces(10, 0.6, 3.0)[2:end], uniform_xi_faces(3))
        hot_m, upper_m = momentum_grid(hot), momentum_grid(upper)
        base = PlasmaState(;
            cold_electron_temperature = [T0], ions = [IonSpecies("D", 1, 1, [n])],
            electric_field = [0.0], magnetic_field = [0.0])
        settings = CollisionSettings(mode = :full, screening = :complete, bremsstrahlung = :neglect)
        plasma = PlasmaFromUnknowns(base)
        region = MomentumRegion(ThermalMomentum(:cold_electron_temperature; factor = 5))
        lower = FokkerPlanckTerm(:f,
            AdvectionDiffusion(hot; scheme = :exponential_fitting, p_upper_boundary = :interface);
            plasma, settings, synchrotron = false)
        re = FokkerPlanckTerm(:runaway,
            AdvectionDiffusion(
                upper; scheme = :exponential_fitting, p_lower_boundary = :interface,
                p_upper_boundary = :outflow);
            plasma, settings, synchrotron = false)
        interface = MomentumInterfaceTerm(:f, :runaway, lower, re)
        layout = UnknownLayout(radii,
            [KineticUnknown(:f, hot; scale = 1e19),
                KineticUnknown(:runaway, upper; scale = 1e16),
                RadialUnknown(:cold_electron_temperature; scale = 100.0),
                RadialUnknown(:cold_electron_density; scale = 1e19),
                RadialUnknown(:cold_thermal_energy; scale = THERMAL_ENERGY_FACTOR * 1e21),
                RadialUnknown(:total_electron_energy; scale = THERMAL_ENERGY_FACTOR * 1e21)])
        theta = T0 / Constants.ELECTRON_REST_ENERGY
        u0 = zeros(length(layout))
        bulk = [exp(-p^2 / (1 + sqrt(1 + p^2)) / theta) for p in hot_m.p_centers, _ in 1:2]
        bulk .*= n / density(hot, reshape(bulk, size(bulk)..., 1))[1]
        tail = [1e16 * exp(-p / 0.3) for p in hot_m.p_centers, _ in 1:2]
        kinetic_view(u0, layout, 1, 1) .= bulk .+ tail
        kinetic_view(u0, layout, 2, 1) .= [1e16 * exp(-p / 0.3)
                                           for p in upper_m.p_centers, _ in 1:3]
        unknown_values(u0, layout, 3) .= T0
        unknown_values(u0, layout, 4) .= n
        function run(work_terms...)
            equations = [Equation(:f, TimeDerivative(), lower, interface),
                Equation(:runaway, TimeDerivative(), re, interface),
                Equation(
                    :cold_electron_temperature, TimeDerivative(:total_electron_energy),
                    InterfaceEnergyFluxTerm(interface), work_terms...,
                    free_electron_energy_transfer_term(re)),
                density_row([n]), thermal_energy_equation(), total_energy_equation(:f, hot; region)]
            system = EquationSystem(layout, equations; time_scale = 1e-7, initial_state = u0)
            times = collect(range(0.0, 5e-7; length = 6))
            solution = integrate(system, u0, times; stepper = FixedSteps())
            # W_tot and the energy of the runaway grid, relative to W_tot at the start
            totals = map(1:6) do k
                state = solution.states[:, k]
                W_re = sum(Runes2P._energy_weights(upper, 1) .*
                           kinetic_view(state, layout, 2, 1))
                unknown_values(state, layout, 6)[1] + W_re
            end
            flux = interface_flux(interface, solution.states[:, end], layout, 1)
            return (totals .- totals[1]) ./ totals[1], flux, solution, totals[1]
        end
        # without the work the system refuses the row
        @test_throws "add InterfaceCollisionWorkTerm" run()
        drift, flux, _, _ = run(InterfaceCollisionWorkTerm(interface))
        @test flux < 0
        # a coefficient of −1e-30, which the check accepts, stands for a row without the work
        missed, _, without, start = run(InterfaceCollisionWorkTerm(interface; coefficient = -1e-30))
        # without the term the sum drifts by minus the time integral of the term, the energy that
        # the cold electrons would gain: backward Euler takes the term at the end of each step
        cold_work = InterfaceCollisionWorkTerm(interface)
        work_at(k) = only(unknown_values(
            Runes2P.rhs!(zeros(length(u0)), cold_work, without.states[:, k], layout, 3,
                without.times[k]),
            layout, 3))
        dt = without.times[2] - without.times[1]
        integral = [0.0; cumsum([-dt * work_at(k) for k in 2:6])] ./ start
        @info "the total energy of two grids: drifts by $(maximum(abs, drift)) of W_tot with the work of the collisions at the interface, by $(maximum(abs, missed)) without it, minus the integral of the work $(maximum(abs, integral)); the drift without it less that integral: $(maximum(abs, missed .- integral))"
        # measured: a drift of 1.2e-16 of W_tot with the work, 3.9e-7 without it, which equals minus
        # the time integral of the term to 2.0e-16 of W_tot
        @test maximum(abs, drift) < 1e-12
        @test maximum(abs, missed) > 1e3 * max(maximum(abs, drift), 1e-15)
        @test maximum(abs, missed .- integral) <= 1e-3 * maximum(abs, missed)

        # a row of the cold thermal energy alone takes the term without the conditions of the
        # total energy: the system builds and steps, and refuses a second term of one interface
        cold_layout = UnknownLayout(radii,
            [KineticUnknown(:f, hot; scale = 1e19),
                KineticUnknown(:runaway, upper; scale = 1e16),
                RadialUnknown(:cold_electron_temperature; scale = 100.0),
                RadialUnknown(:cold_electron_density; scale = 1e19),
                RadialUnknown(:cold_thermal_energy; scale = THERMAL_ENERGY_FACTOR * 1e21)])
        cold_u0 = u0[1:length(cold_layout)]
        function cold_system(row_terms...)
            equations = [Equation(:f, TimeDerivative(), lower, interface),
                Equation(:runaway, TimeDerivative(), re, interface),
                Equation(:cold_electron_temperature, TimeDerivative(:cold_thermal_energy),
                    row_terms...),
                density_row([n]), thermal_energy_equation()]
            return EquationSystem(
                cold_layout, equations; time_scale = 1e-7, initial_state = cold_u0)
        end
        row_work = InterfaceCollisionWorkTerm(interface)
        cold_solution = integrate(cold_system(row_work), cold_u0, [0.0, 1e-7];
            stepper = FixedSteps())
        @test all(cold_solution.statistics.accepted)
        @test unknown_values(cold_solution.states[:, 2], cold_layout, 3)[1] != T0
        @test_throws "count the work more than once" cold_system(row_work, row_work)
    end

    @testset "DREAM's fluid heating by runaways" begin
        # e c E_c n_re with E_c = n e³ lnΛ/(4π ε₀² mₑc²): the friction of runaways at the speed of light
        T, n, n_re = 50.0, 2e19, 1e16
        plasma = PlasmaState(; cold_electron_temperature = [T],
            ions = [IonSpecies("D", 1, 1, [n])], electric_field = [0.0],
            magnetic_field = [0.0])
        layout = UnknownLayout(RadialGrid(uniform_r_faces(1, 0.5)),
            [RadialUnknown(:cold_electron_temperature),
                RadialUnknown(:cold_electron_density),
                RadialUnknown(:runaway_density)])
        u = [T, n, n_re]
        term = RunawayFluidEnergyTransferTerm(plasma)
        Runes2P.validate(term, layout, 1)
        out = Runes2P.rhs!(zeros(3), term, u, layout, 1, 0.0)
        lnL = coulomb_logarithm(:electron_electron, :energy_dependent, 20.0, n, T)
        E_c = n * e^3 * lnL / (4π * Constants.VACUUM_PERMITTIVITY^2 * me * c^2)
        @test out[1] ≈ e * c * E_c * n_re rtol = 1e-6
        @test Runes2P._temperature_source(term) == (:unknown, :cold_electron_temperature)
        @test describe(term, Runes2P.DescriptionContext())["coulomb_logarithm"] ==
              "energy_dependent"
        @test_throws ArgumentError RunawayFluidEnergyTransferTerm(plasma; coulomb_logarithm = :other)
    end
end
