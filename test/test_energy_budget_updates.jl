# The row of the total energy W_tot = W_cold + W_hot of the fully kinetic mode, whose model
# test_energy_budget.jl describes, under radial transport set after the build: radial transport
# set by an update or by hand needs its energy term (KineticEnergyChangeTerm) in the row as
# well.

@testset "the row of the total energy under updates" begin
    minus(name) = LinearTerm(name; coefficient = -1)
    density_row(n) = Equation(:cold_electron_density, Algebraic(),
        PrescribedValueTerm(n), minus(:cold_electron_density))

    @testset "radial transport set after the build under the total energy" begin
        # An operator of radial transport built by hand declares radial transport and holds no
        # coefficients when the system is built, so the system accepts it without the energy
        # term of the transport. A RechesterRosenbluthUpdate sets its coefficients in the run,
        # and the run then requires the term, as the system does for transport set before it
        # is built. Coefficients set by hand after the build need it as well.
        T0, n = 100.0, 1e19
        grid = cylindrical_grid(
            MomentumGrid(uniform_p_faces(20, 0.0, 0.4), uniform_xi_faces(2)),
            RadialGrid(uniform_r_faces(2, 0.5)))
        base = PlasmaState(;
            cold_electron_temperature = [T0, T0], ions = [IonSpecies("D", 1, 1, [n, n])],
            electric_field = zeros(2), magnetic_field = zeros(2))
        region = MomentumRegion(ThermalMomentum(:cold_electron_temperature; factor = 5))
        fp = FokkerPlanckTerm(:f,
            AdvectionDiffusion(grid; scheme = :exponential_fitting, p_upper_boundary = :f_zero);
            plasma = PlasmaFromUnknowns(base),
            settings = CollisionSettings(mode = :full, screening = :complete, bremsstrahlung = :neglect))
        transport = AdvectionDiffusion(grid; scheme = :central, r_boundary = :absorbing)
        @test transport.radial_transport[] && all(iszero, transport.diffusion_r_r)
        update = RechesterRosenbluthUpdate(transport, t -> 1e-3; major_radius = 6.2)
        layout = UnknownLayout(grid.radial_grid,
            [KineticUnknown(:f, grid; scale = 1e19),
                RadialUnknown(:cold_electron_temperature; scale = 100.0),
                RadialUnknown(:cold_electron_density; scale = 1e19),
                RadialUnknown(:cold_thermal_energy; scale = THERMAL_ENERGY_FACTOR * 1e21),
                RadialUnknown(:total_electron_energy; scale = THERMAL_ENERGY_FACTOR * 1e21)])
        moving = FokkerPlanckTerm(:f, transport)
        equations(row_terms...) = [Equation(:f, TimeDerivative(), fp, moving),
            Equation(:cold_electron_temperature, TimeDerivative(:total_electron_energy),
                PrescribedValueTerm([0.0, 0.0]), KineticEnergyLossTerm(fp; part = :sinks, region),
                MomentumBoundaryFluxTerm(:f, fp; weight = :energy, coefficient = -1), row_terms...),
            density_row([n, n]), thermal_energy_equation(), total_energy_equation(:f, grid; region)]
        theta = T0 / Constants.ELECTRON_REST_ENERGY
        u0 = zeros(length(layout))
        for ir in 1:2
            kinetic_view(u0, layout, 1, ir) .= [n * exp(-p^2 / (2theta))
                                                for p in momentum_grid(grid).p_centers,
            _ in 1:2]
        end
        unknown_values(u0, layout, 2) .= T0
        unknown_values(u0, layout, 3) .= n
        # accepted when built: the operator moves nothing yet
        system = EquationSystem(layout, equations(); time_scale = 1e-7, initial_state = u0)
        @test system isa EquationSystem
        @test_throws "add KineticEnergyChangeTerm(term)" integrate(
            system, u0, [0.0, 1e-8]; stepper = FixedSteps(), updates = (update,))
        # with the energy term of the transport the run takes the update; a second term is
        # refused when the system is built
        with_term = EquationSystem(
            layout, equations(KineticEnergyChangeTerm(moving));
            time_scale = 1e-7, initial_state = u0)
        solution = integrate(
            with_term, u0, [0.0, 1e-8]; stepper = FixedSteps(), updates = (update,))
        @test all(isfinite, solution.states)
        @test any(!iszero, transport.diffusion_r_r)
        # coefficients in momentum set by hand after the build: the run refuses them
        transport.advection_p .= -50.0
        @test_throws "coefficients in momentum" integrate(
            with_term, u0, [0.0, 1e-8]; stepper = FixedSteps(), updates = (update,))
        fill!(transport.advection_p, 0.0)
        fill!(transport.diffusion_r_r, 0.0)
        twice = equations(KineticEnergyChangeTerm(moving), KineticEnergyChangeTerm(moving))
        @test_throws "more than once" EquationSystem(
            layout, twice; time_scale = 1e-7, initial_state = u0)
        # the same coefficients set by hand on the built system: the run refuses them before
        # its first step, also when it resumes, and the system refuses them when it is built
        add_rechester_rosenbluth_diffusion!(transport, 1e-3; major_radius = 6.2)
        @test_throws "add KineticEnergyChangeTerm(term)" integrate(
            system, u0, [0.0, 1e-8]; stepper = FixedSteps())
        @test_throws "add KineticEnergyChangeTerm(term)" integrate(
            system, u0, [0.0, 1e-8]; stepper = FixedSteps(),
            resume = joinpath(mktempdir(), "missing.h5"))
        @test_throws "add KineticEnergyChangeTerm(term)" EquationSystem(
            layout, equations(); time_scale = 1e-7, initial_state = u0)
    end
end
