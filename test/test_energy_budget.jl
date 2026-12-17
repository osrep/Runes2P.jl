# The total energy of the electrons in the fully kinetic mode. It is an unknown, W_tot = W_cold
# + W_hot, with W_hot the energy of the hot region of the hot-tail grid. The row of the
# temperature holds dW_tot/dt, and T follows from W_cold = W_tot − W_hot.
#
# This file holds the slowing down at p = 0 with plasma derivatives, the transfer from a
# slowing-down tail to the cold electrons against the friction power of superthermal electrons,
# the energy of radial transport in the total energy with its budget at each radius, radial
# transport next to the sinks under an upwind side that a field turns, and a field term without
# collisions. The checks of the row are in test_energy_budget_row.jl and
# test_energy_budget_updates.jl, and the budgets of whole systems in
# test_energy_budget_systems.jl.
import ForwardDiff

@testset "energy budget" begin
    c, r0, me = Constants.SPEED_OF_LIGHT, Constants.CLASSICAL_ELECTRON_RADIUS,
    Constants.ELECTRON_MASS
    minus(name) = LinearTerm(name; coefficient = -1)
    density_row(n) = Equation(:cold_electron_density, Algebraic(),
        PrescribedValueTerm(n), minus(:cold_electron_density))

    @testset "the slowing down at p = 0 with plasma derivatives" begin
        # the energy-dependent Coulomb logarithm at a momentum of zero that carries derivatives
        # (the plasma columns of the Jacobian): finite, the thermal value
        base = PlasmaState(; cold_electron_temperature = [100.0],
            ions = [IonSpecies("D", 1, 1, [1e19])], electric_field = [0.0],
            magnetic_field = [0.0], cold_electron_density = [1e19])
        dual = Runes2P.dual_plasma(base, true)
        for lnl in (:energy_dependent, :thermal)
            model = Runes2P.CollisionModel(dual,
                CollisionSettings(mode = :full, screening = :complete, coulomb_logarithm = lnl))
            nu = Runes2P.p3_slowing_down_frequency_at_zero(model, 1)
            @test all(isfinite, ForwardDiff.partials(nu))
        end
        @test coulomb_logarithm(:electron_electron, :energy_dependent, 0.0, 1e19, 100.0) ==
              thermal_coulomb_logarithm(1e19, 100.0)
    end

    @testset "transfer from a slowing-down tail ($scheme)" for scheme in (:exponential_fitting, :tcdf)
        # A bump of electrons at p = 0.3 above a 100 eV bulk, collisions with the free electrons
        # only (complete screening), no field: the energy the tail loses goes to the cold
        # electrons. Under the limiter TCDF the system accepts the sinks of the row
        # (KineticEnergyLossTerm), which are nearly zero here, and the budget closes as under
        # exponential fitting. The friction power of a superthermal electron on cold free electrons is
        # v F_s = 4π n r₀² mₑc³ lnΛ_ee(p) γ/p, and the transfer is its sum over the tail. The
        # collisions are those of the fully kinetic mode, finite at p = 0 (the superthermal
        # friction diverges there); their thermal corrections at the bump are of order T/E ≈ 0.5 %.
        T0, n, n_b = 100.0, 1e19, 1e16
        grid = cylindrical_grid(
            MomentumGrid(uniform_p_faces(300, 0.0, 0.6), uniform_xi_faces(2)),
            RadialGrid(uniform_r_faces(1, 0.5)))
        m = momentum_grid(grid)
        theta = T0 / Constants.ELECTRON_REST_ENERGY
        bulk = [exp(-p^2 / (1 + sqrt(1 + p^2)) / theta)
                for p in m.p_centers, _ in 1:2, _ in 1:1]
        bulk .*= n / density(grid, bulk)[1]
        bump = [exp(-((p - 0.3) / 0.03)^2) for p in m.p_centers, _ in 1:2, _ in 1:1]
        bump .*= n_b / density(grid, bump)[1]
        f0 = bulk .+ bump
        base = PlasmaState(;
            cold_electron_temperature = [T0], ions = [IonSpecies("D", 1, 1, [n])],
            electric_field = [0.0], magnetic_field = [0.0])
        settings = CollisionSettings(mode = :full, screening = :complete, coulomb_logarithm = :energy_dependent)
        region = MomentumRegion(ThermalMomentum(:cold_electron_temperature; factor = 5))
        layout = UnknownLayout(grid.radial_grid,
            [KineticUnknown(:f, grid; scale = 1e19),
                RadialUnknown(:cold_electron_temperature; scale = 100.0),
                RadialUnknown(:cold_electron_density; scale = 1e19),
                RadialUnknown(:cold_thermal_energy; scale = THERMAL_ENERGY_FACTOR * 1e21),
                RadialUnknown(:total_electron_energy; scale = THERMAL_ENERGY_FACTOR * 1e21)])
        fp = FokkerPlanckTerm(:f,
            AdvectionDiffusion(grid; scheme, p_upper_boundary = :f_zero);
            plasma = PlasmaFromUnknowns(base), settings)
        # the row lists the sinks of the hot region and the energy that leaves through p_max;
        # both are below 1e-10 of the total energy over the step here
        equations = [Equation(:f, TimeDerivative(), fp),
            Equation(:cold_electron_temperature, TimeDerivative(:total_electron_energy),
                PrescribedValueTerm([0.0]),
                KineticEnergyLossTerm(fp; part = :sinks, region),
                MomentumBoundaryFluxTerm(:f, fp; weight = :energy, coefficient = -1)),
            density_row([n]), thermal_energy_equation(), total_energy_equation(:f, grid; region)]
        u0 = zeros(length(layout))
        kinetic_array(u0, layout, 1) .= f0
        unknown_values(u0, layout, 2) .= T0
        unknown_values(u0, layout, 3) .= n
        system = EquationSystem(layout, equations; time_scale = 1e-7, initial_state = u0)
        dt = 5e-8
        solution = integrate(system, u0, [0.0, dt]; stepper = FixedSteps())
        W_cold = [unknown_values(solution.states[:, k], layout, 4)[1] for k in 1:2]
        W_tot = [unknown_values(solution.states[:, k], layout, 5)[1] for k in 1:2]
        # the total holds (no source in the row of the temperature), and the cold electrons
        # gain what the tail loses
        @test W_tot[2] ≈ W_tot[1] rtol = 1e-10
        @test W_tot[1] ≈
              W_cold[1] + only(Runes2P.rhs!(
            zeros(length(u0)), EnergyMomentTerm(:f, grid; region), solution.states[:, 1],
            layout, 5, 0.0)[Runes2P.unknown_range(layout, 5, 1)]) rtol = 1e-12
        f1 = kinetic_array(solution.states[:, 2], layout, 1)
        T1 = unknown_values(solution.states[:, 2], layout, 2)[1]
        p_th = 5 * sqrt(2 * T1 / Constants.ELECTRON_REST_ENERGY)
        V = phase_space_jacobian(grid, 1)
        friction = sum(4π * n * r0^2 * me * c^3 *
                       coulomb_logarithm(:electron_electron, :energy_dependent, p, n, T1) *
                       sqrt(1 + p^2) / p * V[i, j] * m.p_widths[i] * m.xi_widths[j] *
                       f1[i, j, 1]
        for (i, p) in enumerate(m.p_centers) if p > p_th for j in 1:2) /
                   grid.radial_grid.spatial_jacobian[1]
        transfer = (W_cold[2] - W_cold[1]) / dt
        @test transfer > 0
        @test transfer ≈ friction rtol = 2e-2
    end

    @testset "the energy of radial transport in the total energy" begin
        # A hot bump on a 100 eV bulk at three radii of a nonuniform grid, collisions with the
        # free electrons alone (no sinks), the outflow at p_max, and radial transport with a
        # closed edge: Rechester-Rosenbluth diffusion and an inward advection. The row of the
        # total energy holds the energy term of the transport, so at each radius W_tot changes
        # by the step times the transport moment P of the end of the step, computed here from
        # apply! of the transport operator over the whole grid, less the outflow. P integrates
        # to zero over the volume, and so does the change of W_tot apart from the outflow.
        # Without the term, a coefficient of 1e-30 that the
        # check accepts, the row misses P at each radius, and the cold electrons pay it.
        T0, n = 100.0, 1e19
        grid = cylindrical_grid(
            MomentumGrid(uniform_p_faces(40, 0.0, 0.6), uniform_xi_faces(2)),
            RadialGrid([0.0, 0.15, 0.3, 0.5]))
        m = momentum_grid(grid)
        base = PlasmaState(;
            cold_electron_temperature = fill(T0, 3), ions = [IonSpecies("D", 1, 1, fill(n, 3))],
            electric_field = zeros(3), magnetic_field = zeros(3))
        region = MomentumRegion(0.1)
        settings = CollisionSettings(mode = :full, screening = :complete, bremsstrahlung = :neglect)
        fp() = FokkerPlanckTerm(:f,
            AdvectionDiffusion(grid; scheme = :exponential_fitting, p_upper_boundary = :f_zero);
            plasma = PlasmaFromUnknowns(base), settings, synchrotron = false)
        function transport_operator(; filled = true, r_boundary = :zero_flux, r_scheme = :central)
            op = AdvectionDiffusion(grid; scheme = :central, r_scheme, r_boundary,
                cross_diffusion = false)
            if filled
                add_rechester_rosenbluth_diffusion!(op, 2e-3; major_radius = 6.2)
                op.advection_r .= -2e3
            end
            return op
        end
        layout = UnknownLayout(grid.radial_grid,
            [KineticUnknown(:f, grid; scale = 1e19),
                RadialUnknown(:cold_electron_temperature; scale = 100.0),
                RadialUnknown(:cold_electron_density; scale = 1e19),
                RadialUnknown(:cold_thermal_energy; scale = THERMAL_ENERGY_FACTOR * 1e21),
                RadialUnknown(:total_electron_energy; scale = THERMAL_ENERGY_FACTOR * 1e21)])
        function equations_of(collisions, transport, moment_region, row_terms...)
            [Equation(:f, TimeDerivative(), collisions, transport),
                Equation(
                    :cold_electron_temperature, TimeDerivative(:total_electron_energy),
                    MomentumBoundaryFluxTerm(:f, collisions; weight = :energy, coefficient = -1),
                    row_terms...),
                density_row(fill(n, 3)), thermal_energy_equation(),
                total_energy_equation(:f, grid; region = moment_region)]
        end
        theta = T0 / Constants.ELECTRON_REST_ENERGY
        u0 = zeros(length(layout))
        for ir in 1:3
            kinetic_view(u0, layout, 1, ir) .= [n * exp(-p^2 / 2theta) +
                                                1e17 * (4 - ir) *
                                                exp(-((p - 0.3) / 0.05)^2)
                                                for p in m.p_centers, _ in 1:2]
        end
        unknown_values(u0, layout, 2) .= T0
        unknown_values(u0, layout, 3) .= n
        volumes = grid.radial_grid.spatial_jacobian .* grid.radial_grid.r_widths
        # the envelope of the hot region at radius ir: a fixed limit, or the threshold of the
        # temperature of the state u
        function envelope_at(moment_region, u, ir)
            moment_region.limit isa ThermalMomentum ||
                return momentum_envelope(moment_region, grid, ir)
            T = unknown_values(u, layout, 2)[ir]
            p0 = moment_region.limit.factor * sqrt(2T / Constants.ELECTRON_REST_ENERGY)
            return momentum_envelope!(zeros(40), moment_region, m, p0)
        end
        # the moment of the transport from apply!, per radius [W/m³], over the whole grid
        # (`nothing`) or over the hot region of `moment_region`
        function transport_moment(op, u, moment_region)
            df = apply!(zeros(size(grid)), op, kinetic_array(u, layout, 1))
            moments = zeros(3)
            for ir in 1:3, j in 1:2, i in 1:40
                envelope = moment_region === nothing ? ones(40) :
                           envelope_at(moment_region, u, ir)
                moments[ir] += envelope[i] * Runes2P._kinetic_energy(m.p_centers[i]) *
                               df[i, j, ir] * phase_space_jacobian(grid, ir)[i, j] *
                               m.p_widths[i] * m.xi_widths[j] /
                               grid.radial_grid.spatial_jacobian[ir]
            end
            return moments
        end
        values_of(u, k) = unknown_values(u, layout, k)
        dt = 1e-7
        function run(coefficient; updates = (), moment_region = region,
                temperatures = fill(T0, 3), heat = (), r_boundary = :zero_flux,
                r_scheme = :central)
            collisions = fp()
            op = transport_operator(; filled = isempty(updates), r_boundary, r_scheme)
            transport = FokkerPlanckTerm(:f, op)
            equations = equations_of(collisions, transport, moment_region,
                KineticEnergyChangeTerm(transport; coefficient), heat...)
            initial = copy(u0)
            unknown_values(initial, layout, 2) .= temperatures
            system = EquationSystem(layout, equations; time_scale = 1e-7, initial_state = initial)
            update_list = [RechesterRosenbluthUpdate(op, t -> 2e-3; major_radius = 6.2)
                           for _ in updates]
            if !isempty(updates)
                op.advection_r .= -2e3
            end
            solution = integrate(
                system, initial, [0.0, dt]; stepper = FixedSteps(), updates = Tuple(update_list))
            start, finish = solution.states[:, 1], solution.states[:, 2]
            rows = [first(Runes2P.unknown_range(layout, 2, ir)) for ir in 1:3]
            outflow = Runes2P.rhs!(
                zeros(length(finish)), equations[2].terms[1], finish, layout, 2, 0.0)[rows]
            return (; op,
                start, finish, outflow, moment = transport_moment(op, finish, nothing),
                hot = transport_moment(op, finish, moment_region))
        end
        with = run(1.0)
        # the transport moves energy at each radius, and its moment integrates to zero.
        # Measured: the largest |P| is 9.4e6 W/m³, so a step moves 0.26 % of W_tot at the
        # inner radius
        scale = maximum(abs, with.moment)
        @test scale > 1e-3 * maximum(values_of(with.start, 5)) / dt
        @test abs(sum(volumes .* with.moment)) < 1e-13 * sum(volumes .* abs.(with.moment))
        # each radius: the change of W_tot is that of the transport and the outflow. Measured:
        # at most 2.0e-14 of the largest |P|, and |∫P| of 1.5e-16 of ∫|P|
        change = (values_of(with.finish, 5) .- values_of(with.start, 5)) ./ dt
        @test maximum(abs.(change .- (with.moment .+ with.outflow))) < 1e-12 * scale
        @test abs(sum(volumes .* (change .- with.outflow))) <
              1e-12 * sum(volumes .* abs.(with.moment))
        # without the term the row misses the transport at each radius, which the cold
        # electrons pay: W_cold changes by minus the step times the moment, against the run
        # with it. Measured: 9.9e-7 relative, from the collisions at the two temperatures
        without = run(1e-30)
        missed = (values_of(without.finish, 5) .- values_of(without.start, 5)) ./ dt
        @test maximum(abs.(missed .- without.outflow)) < 1e-12 * scale
        paid = (values_of(without.finish, 4) .- values_of(with.finish, 4)) ./ dt
        @test paid ≈ -with.moment rtol = 1e-5
        # the coefficients set in the run by an update: the same budget
        updated = run(1.0; updates = (:rechester_rosenbluth,))
        change = (values_of(updated.finish, 5) .- values_of(updated.start, 5)) ./ dt
        @test maximum(abs.(updated.moment .- with.moment)) < 1e-6 * scale
        @test maximum(abs.(change .- (updated.moment .+ updated.outflow))) < 1e-12 * scale
        # a threshold that follows a temperature that differs between the radii: the row holds
        # the transport over the whole grid, so the budget closes at each radius and in the
        # volume as with one threshold. The moment over the hot region alone, the rejected
        # alternative, no longer integrates to zero, since the transport carries electrons
        # across the threshold. Measured: the budget per radius to 1.9e-14 of the largest |P|,
        # |∫P| of 7.5e-17 of ∫|P|, and the hot region 3.0e-6 of ∫|P|
        thermal = MomentumRegion(ThermalMomentum(:cold_electron_temperature; factor = 3))
        profiled = run(1.0; moment_region = thermal, temperatures = [100.0, 70.0, 40.0])
        change = (values_of(profiled.finish, 5) .- values_of(profiled.start, 5)) ./ dt
        thermal_scale = maximum(abs, profiled.moment)
        thermal_volume_scale = sum(volumes .* abs.(profiled.moment))
        @test maximum(abs.(change .- (profiled.moment .+ profiled.outflow))) <
              1e-12 * thermal_scale
        @test abs(sum(volumes .* profiled.moment)) < 1e-13 * thermal_volume_scale
        @test abs(sum(volumes .* (change .- profiled.outflow))) <
              1e-12 * thermal_volume_scale
        @test abs(sum(volumes .* profiled.hot)) > 1e-7 * thermal_volume_scale
        # an absorbing edge and a four-point radial scheme: the same budget at each radius.
        # The volume integral of P is minus the energy flux out through the edge, the
        # particle flux of ε f there. Measured: at each radius 1.6e-14 (absorbing) and
        # 2.7e-14 (TCDF) of the largest |P|, in the volume 1.7e-16 and 7.4e-17 of ∫|P|
        energies = [Runes2P._kinetic_energy(p) for p in m.p_centers]
        for (r_boundary, r_scheme) in ((:absorbing, :central), (:zero_flux, :tcdf))
            case = run(1.0; r_boundary, r_scheme)
            change = (values_of(case.finish, 5) .- values_of(case.start, 5)) ./ dt
            case_scale = maximum(abs, case.moment)
            @test maximum(abs.(change .- (case.moment .+ case.outflow))) <
                  1e-12 * case_scale
            edge = radial_particle_flux(
                case.op, energies .* kinetic_array(case.finish, layout, 1), 4)
            if r_boundary === :absorbing
                @test edge > 0
            end
            @test abs(sum(volumes .* case.moment) + edge) <
                  1e-13 * sum(volumes .* abs.(case.moment))
        end
        # the Rechester-Rosenbluth heat transport next to the term is refused when the system
        # is built; a prescribed diffusivity steps, and the heat transport moves energy
        # between the radii alone
        rr_heat = HeatTransportTerm(; delta_b_over_b = 2e-3, major_radius = 6.2)
        @test_throws "the heat of the bulk would move twice" run(1.0; heat = (rr_heat,))
        heated = run(1.0; heat = (HeatTransportTerm(; diffusion = 1.0),),
            temperatures = [100.0, 70.0, 40.0])
        change = (values_of(heated.finish, 5) .- values_of(heated.start, 5)) ./ dt
        @test all(isfinite, heated.finish)
        @test abs(sum(volumes .* (change .- heated.outflow))) <
              1e-12 * sum(volumes .* abs.(heated.moment))
    end

    @testset "radial transport next to the sinks under an upwind side that a field turns" begin
        # Partial screening gives the collisions of f sinks, which the row takes over the hot
        # region under :upwind in p, where every part of the loss takes the side of the whole
        # advection. A field of 2 V/m beats the friction above a few thermal momenta, so the
        # whole advection changes its sign along p. Radial transport of f on three radii with
        # a closed edge, with its energy term. At each radius W_tot changes by the sinks, the
        # outflow at p_max and the transport, and in the volume by the sinks and the outflow
        # alone. Measured: 18 of the 117 inner faces of the pitch cell ξ > 0 with friction and
        # 99 with the field ahead, the budget at each radius to 9.9e-15 of the largest channel,
        # |∫P| of 6.3e-17 of ∫|P|, and the volume change less the losses 2.2e-14 of ∫|P|
        T0, n, E = 100.0, 1e19, 2.0
        grid = cylindrical_grid(
            MomentumGrid(uniform_p_faces(40, 0.0, 0.6), uniform_xi_faces(2)),
            RadialGrid([0.0, 0.15, 0.3, 0.5]))
        m = momentum_grid(grid)
        base = PlasmaState(;
            cold_electron_temperature = fill(T0, 3), ions = [
                IonSpecies("Ar", 18, 2, fill(1e18, 3)),
                IonSpecies("D", 1, 1, fill(n, 3))],
            electric_field = fill(E, 3), magnetic_field = fill(2.5, 3))
        region = MomentumRegion(ThermalMomentum(:cold_electron_temperature; factor = 3))
        collisions = FokkerPlanckTerm(:f,
            AdvectionDiffusion(grid; scheme = :upwind, p_upper_boundary = :f_zero);
            plasma = PlasmaFromUnknowns(base),
            settings = CollisionSettings(mode = :full, screening = :partial))
        transport_op = AdvectionDiffusion(grid; scheme = :central, cross_diffusion = false)
        add_rechester_rosenbluth_diffusion!(transport_op, 2e-3; major_radius = 6.2)
        transport = FokkerPlanckTerm(:f, transport_op)
        sinks = KineticEnergyLossTerm(collisions; part = :sinks, region)
        outflow = MomentumBoundaryFluxTerm(:f, collisions; weight = :energy, coefficient = -1)
        energy = KineticEnergyChangeTerm(transport)
        layout = UnknownLayout(grid.radial_grid,
            [KineticUnknown(:f, grid; scale = 1e19),
                RadialUnknown(:cold_electron_temperature; scale = 100.0),
                RadialUnknown(:cold_electron_density; scale = 1e19),
                RadialUnknown(:cold_thermal_energy; scale = THERMAL_ENERGY_FACTOR * 1e21),
                RadialUnknown(:total_electron_energy; scale = THERMAL_ENERGY_FACTOR * 1e21)])
        equations = [Equation(:f, TimeDerivative(), collisions, transport),
            Equation(:cold_electron_temperature, TimeDerivative(:total_electron_energy),
                sinks, outflow, energy),
            density_row(fill(n, 3)), thermal_energy_equation(),
            total_energy_equation(:f, grid; region)]
        theta = T0 / Constants.ELECTRON_REST_ENERGY
        u0 = zeros(length(layout))
        for ir in 1:3
            kinetic_view(u0, layout, 1, ir) .= [n * exp(-p^2 / 2theta) +
                                                1e17 * (4 - ir) *
                                                exp(-((p - 0.3) / 0.05)^2)
                                                for p in m.p_centers, _ in 1:2]
        end
        unknown_values(u0, layout, 2) .= [100.0, 70.0, 40.0]
        unknown_values(u0, layout, 3) .= n
        system = EquationSystem(layout, equations; time_scale = 1e-7, initial_state = u0)
        dt = 1e-7
        solution = integrate(system, u0, [0.0, dt]; stepper = FixedSteps())
        start, finish = solution.states[:, 1], solution.states[:, 2]
        # the whole advection takes both signs along p in each pitch cell of each radius
        advection = Runes2P._operator_at(collisions, finish, layout, dt).advection_p
        @test any(<(0), advection[2:40, 2, :]) && any(>(0), advection[2:40, 2, :])
        rows = [first(Runes2P.unknown_range(layout, 2, ir)) for ir in 1:3]
        channel(term) = Runes2P.rhs!(zeros(length(finish)), term, finish, layout, 2, dt)[rows]
        losses = channel(sinks) .+ channel(outflow)
        transported = channel(energy)
        change = (unknown_values(finish, layout, 5) .- unknown_values(start, layout, 5)) ./
                 dt
        volumes = grid.radial_grid.spatial_jacobian .* grid.radial_grid.r_widths
        scale = maximum(abs, transported)
        @test maximum(abs, losses) > 0 && scale > 0
        @test maximum(abs.(change .- (losses .+ transported))) <
              1e-12 * max(scale, maximum(abs, losses))
        @test abs(sum(volumes .* transported)) < 1e-13 * sum(volumes .* abs.(transported))
        @test abs(sum(volumes .* (change .- losses))) <
              1e-12 * sum(volumes .* abs.(transported))
    end

    @testset "the field as an unknown in a term without collisions" begin
        # The coefficients of a unit field are not counted among the coefficients in
        # momentum: their work is the product of the field and the hot current, which the
        # row holds. The field also moves electrons out through p_max, here at 50 V/m under
        # :upwind with a constant 1e16 added to every cell of f up to p_max, so the row
        # needs the boundary term of the field term as well. With it, W_cold changes by the
        # gap between E j_hot and the work of the discrete field term alone. Measured:
        # |dW_cold/dt| is 2.7e-4 of the energy flux through p_max
        T0, n, E = 100.0, 1e19, 50.0
        grid = cylindrical_grid(
            MomentumGrid(uniform_p_faces(30, 0.0, 0.4), uniform_xi_faces(2)),
            RadialGrid(uniform_r_faces(2, 0.5)))
        m = momentum_grid(grid)
        region = MomentumRegion(0.1)
        layout = UnknownLayout(grid.radial_grid,
            [KineticUnknown(:f, grid; scale = 1e19),
                RadialUnknown(:electric_field; scale = 1.0),
                RadialUnknown(:hot_electron_current_density; scale = 1e5),
                RadialUnknown(:cold_electron_temperature; scale = 100.0),
                RadialUnknown(:cold_electron_density; scale = 1e19),
                RadialUnknown(:cold_thermal_energy; scale = THERMAL_ENERGY_FACTOR * 1e21),
                RadialUnknown(:total_electron_energy; scale = THERMAL_ENERGY_FACTOR * 1e21)])
        field_term = FokkerPlanckTerm(:f, AdvectionDiffusion(grid; scheme = :upwind);
            electric_field = :electric_field)
        outflow = MomentumBoundaryFluxTerm(:f, field_term; weight = :energy, coefficient = -1)
        equations(row_terms...) = [Equation(:f, TimeDerivative(), field_term),
            Equation(:electric_field, Algebraic(), PrescribedValueTerm([E, E]),
                minus(:electric_field)),
            Equation(:hot_electron_current_density, Algebraic(),
                CurrentMomentTerm(:f, grid; region), minus(:hot_electron_current_density)),
            Equation(:cold_electron_temperature, TimeDerivative(:total_electron_energy),
                ProductTerm(:electric_field, :hot_electron_current_density), row_terms...),
            density_row([n, n]), thermal_energy_equation(), total_energy_equation(:f, grid; region)]
        theta = T0 / Constants.ELECTRON_REST_ENERGY
        u0 = zeros(length(layout))
        for ir in 1:2
            kinetic_view(u0, layout, 1, ir) .= [n * exp(-p^2 / 2theta) + 1e16
                                                for p in m.p_centers, _ in 1:2]
        end
        unknown_values(u0, layout, 2) .= E
        unknown_values(u0, layout, 4) .= T0
        unknown_values(u0, layout, 5) .= n
        @test_throws "through p_max" EquationSystem(
            layout, equations(); time_scale = 1e-7, initial_state = u0)
        system = EquationSystem(layout, equations(outflow); time_scale = 1e-7, initial_state = u0)
        dt = 1e-8
        solution = integrate(system, u0, [0.0, dt]; stepper = FixedSteps())
        start, finish = solution.states[:, 1], solution.states[:, 2]
        rows = [first(Runes2P.unknown_range(layout, 4, ir)) for ir in 1:2]
        through_p_max = Runes2P.rhs!(zeros(length(finish)), outflow, finish, layout, 4, dt)[rows]
        cold_change = (unknown_values(finish, layout, 6) .-
                       unknown_values(start, layout, 6)) ./
                      dt
        @info "a field term without collisions: dW_cold/dt $(cold_change) W/m³ against the energy through p_max $(through_p_max) W/m³"
        @test all(<(-1e5), through_p_max)
        @test all(abs.(cold_change) .< 1e-3 .* abs.(through_p_max))
    end
end
