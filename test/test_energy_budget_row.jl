# The checks of the row of the total energy W_tot = W_cold + W_hot of the fully kinetic mode,
# whose model test_energy_budget.jl describes.
# - The row lists every channel of W_hot.
# - Next to a loss that takes no flux through p_max, the upper momentum boundary of the
#   hot-tail grid, it needs the energy flux through p_max, and it refuses the row without it.
# - Radial transport set after the build, by an update or by hand, needs its energy term
#   (KineticEnergyChangeTerm) in the row as well.

@testset "the row of the total energy" begin
    minus(name) = LinearTerm(name; coefficient = -1)
    density_row(n) = Equation(:cold_electron_density, Algebraic(),
        PrescribedValueTerm(n), minus(:cold_electron_density))

    @testset "the row of the total energy lists every channel of W_hot" begin
        T0, n = 100.0, 1e19
        grid = cylindrical_grid(
            MomentumGrid(uniform_p_faces(60, 0.0, 0.4), uniform_xi_faces(2)),
            RadialGrid(uniform_r_faces(2, 0.5)))
        base = PlasmaState(;
            cold_electron_temperature = [T0, T0], ions = [IonSpecies("D", 1, 1, [n, n])],
            electric_field = zeros(2), magnetic_field = fill(2.5, 2))
        region = MomentumRegion(ThermalMomentum(:cold_electron_temperature; factor = 5))
        plasma = PlasmaFromUnknowns(base)
        fp(boundary; settings = CollisionSettings(mode = :full, screening = :partial)) = FokkerPlanckTerm(
            :f,
            AdvectionDiffusion(grid; scheme = :exponential_fitting, p_upper_boundary = boundary);
            plasma, settings)
        term = fp(:f_zero)
        sinks = KineticEnergyLossTerm(term; part = :sinks, region)
        outflow = MomentumBoundaryFluxTerm(:f, term; weight = :energy, coefficient = -1)
        energy = [thermal_energy_equation(), total_energy_equation(:f, grid; region)]
        row(terms...) = Equation(:cold_electron_temperature, TimeDerivative(:total_electron_energy), terms...)
        check(f_terms, row_terms...) = Runes2P._check_plasma_pairings([Equation(:f,
                                                                           TimeDerivative(),
                                                                           f_terms...);
                                                                       row(row_terms...);
                                                                       energy])
        @test check((term,), sinks, outflow) === nothing
        @test_throws "part = :sinks" check((term,), outflow)
        @test_throws "through p_max" check((term,), sinks)
        # the boundary term of this Fokker-Planck term, charged as a loss
        @test_throws "through p_max" check((term,), sinks,
            MomentumBoundaryFluxTerm(:f, term; weight = :energy, coefficient = 1))
        # a copy of the term built from the same arguments: the identity check refuses it before the
        # row check
        @test_throws "not a term of the system" check((term,), sinks,
            MomentumBoundaryFluxTerm(:f, fp(:f_zero); weight = :energy, coefficient = -1))
        # complete screening without radiation has no sinks
        bare = fp(:f_zero;
            settings = CollisionSettings(mode = :full, screening = :complete, bremsstrahlung = :neglect))
        bare = FokkerPlanckTerm(
            :f, bare.operator; plasma, settings = bare.settings, synchrotron = false)
        @test check((bare,), MomentumBoundaryFluxTerm(:f, bare; weight = :energy, coefficient = -1)) ===
              nothing
        # no screening counts the bound electrons as targets, which the free-electron operator of
        # the sinks term does not: a sink
        none = fp(:f_zero;
            settings = CollisionSettings(mode = :full, screening = :none, bremsstrahlung = :neglect))
        none = FokkerPlanckTerm(
            :f, none.operator; plasma, settings = none.settings, synchrotron = false)
        @test_throws "part = :sinks" check(
            (none,), MomentumBoundaryFluxTerm(:f, none; weight = :energy, coefficient = -1))
        @test check((none,), KineticEnergyLossTerm(none; part = :sinks, region),
            MomentumBoundaryFluxTerm(:f, none; weight = :energy, coefficient = -1)) ===
              nothing
        # the sinks term charged as a gain, or over another region than the energy moment
        @test_throws "negative coefficient" check(
            (term,), KineticEnergyLossTerm(term; part = :sinks, region, coefficient = 1),
            outflow)
        @test_throws "another region" check((term,),
            KineticEnergyLossTerm(term; part = :sinks, region = MomentumRegion(0.1)),
            outflow)
        # the interface to a runaway grid under the total energy: the interface term of this term,
        # charged as a loss
        upper = runaway_grid(grid, uniform_p_faces(20, 0.4, 5.0)[2:end])
        lower = FokkerPlanckTerm(:f,
            AdvectionDiffusion(grid; scheme = :exponential_fitting, p_upper_boundary = :interface);
            plasma, settings = CollisionSettings(mode = :full, screening = :partial))
        re = FokkerPlanckTerm(:runaway,
            AdvectionDiffusion(upper; scheme = :exponential_fitting, p_lower_boundary = :interface);
            plasma, settings = lower.settings)
        interface = MomentumInterfaceTerm(:f, :runaway, lower, re)
        two(row_terms...) = Runes2P._check_plasma_pairings([Equation(:f, TimeDerivative(), lower, interface);
                                                            Equation(:runaway, TimeDerivative(), re, interface);
                                                            row(row_terms...); energy])
        crossing = KineticEnergyLossTerm(lower; part = :sinks, region)
        work = InterfaceCollisionWorkTerm(interface)
        @test two(crossing, InterfaceEnergyFluxTerm(interface), work) === nothing
        @test_throws "add InterfaceEnergyFluxTerm" two(crossing, work)
        @test_throws "negative coefficient" two(
            crossing, InterfaceEnergyFluxTerm(interface; coefficient = 1), work)
        # the work of the collisions on the electrons that cross: required with the energy that
        # crosses, of the same interface, charged to the cold electrons
        @test_throws "add InterfaceCollisionWorkTerm" two(crossing, InterfaceEnergyFluxTerm(interface))
        @test_throws "gives the cold electrons the work that they pay" two(
            crossing, InterfaceEnergyFluxTerm(interface),
            InterfaceCollisionWorkTerm(interface; coefficient = 1))
        # the work of a copy of the interface: the identity check refuses it before the row check
        copy_of_interface = MomentumInterfaceTerm(:f, :runaway, lower, re)
        @test_throws "not a term of the system" two(
            crossing, InterfaceEnergyFluxTerm(interface),
            InterfaceCollisionWorkTerm(copy_of_interface))
        # the work of the interface of another Fokker-Planck term of f
        other = FokkerPlanckTerm(:f,
            AdvectionDiffusion(grid; scheme = :exponential_fitting, p_upper_boundary = :interface);
            plasma, settings = lower.settings)
        other_interface = MomentumInterfaceTerm(:f, :runaway, other, re)
        f_both = Equation(:f, TimeDerivative(), lower, other, interface, other_interface)
        re_both = Equation(:runaway, TimeDerivative(), re, interface, other_interface)
        row_other = row(crossing, KineticEnergyLossTerm(other; part = :sinks, region),
            InterfaceEnergyFluxTerm(interface), InterfaceCollisionWorkTerm(other_interface))
        other_equations = [f_both, re_both, row_other, energy...]
        other_message = "collision work at the interface of f reads the interface of another term"
        @test_throws other_message Runes2P._check_plasma_pairings(other_equations)
        # two terms of the work of one interface count it twice
        @test_throws "count the work more than once" two(
            crossing, InterfaceEnergyFluxTerm(interface), work, work)
        # the transfer of the runaway grid to the cold electrons enters W_tot from outside
        # it and stays allowed, in both forms
        @test two(crossing, InterfaceEnergyFluxTerm(interface), work,
            free_electron_energy_transfer_term(re)) === nothing
        @test two(crossing, InterfaceEnergyFluxTerm(interface), work,
            FrictionEnergyTransferTerm(:runaway, upper, plasma)) === nothing
        # the sinks and the energy flux through p_max of the runaway grid: that grid loses
        # the energy itself, so the row would charge it to the cold electrons as well
        @test_throws "loses that energy itself" two(
            crossing, InterfaceEnergyFluxTerm(interface),
            work, KineticEnergyLossTerm(re; part = :sinks))
        @test_throws "loses that energy itself" two(
            crossing, InterfaceEnergyFluxTerm(interface),
            work, MomentumBoundaryFluxTerm(:runaway, re; weight = :energy, coefficient = -1))
        # a term without collisions that carries the field unknown next to the interface, at
        # either upper boundary: the electrons that its field moves would not reach the
        # runaway grid, so it is refused. Without an interface it needs the boundary term
        # (the testset of the field as an unknown below)
        field_out = FokkerPlanckTerm(:f, AdvectionDiffusion(grid; scheme = :central);
            electric_field = :electric_field)
        field_in = FokkerPlanckTerm(:f,
            AdvectionDiffusion(grid; scheme = :central, p_upper_boundary = :interface);
            electric_field = :electric_field)
        beside(field_term, row_terms...) = Runes2P._check_plasma_pairings([Equation(:f,
                                                                               TimeDerivative(),
                                                                               lower,
                                                                               field_term,
                                                                               interface);
                                                                           Equation(
                                                                               :runaway,
                                                                               TimeDerivative(),
                                                                               re,
                                                                               interface);
                                                                           row(row_terms...);
                                                                           energy])
        field_outflow = MomentumBoundaryFluxTerm(:f, field_out; weight = :energy, coefficient = -1)
        @test_throws "Put the field unknown (electric_field)" beside(field_out, crossing,
            InterfaceEnergyFluxTerm(interface), work, field_outflow)
        @test_throws "Put the field unknown (electric_field)" beside(field_in, crossing,
            InterfaceEnergyFluxTerm(interface), work)
        @test check((term, field_out), sinks, outflow, field_outflow) === nothing
        # the work at the interface of a distribution outside W_tot: the electrons that cross
        # there are not in W_tot, so the row refuses the term
        g_lower = FokkerPlanckTerm(:g,
            AdvectionDiffusion(grid; scheme = :exponential_fitting, p_upper_boundary = :interface);
            plasma, settings = lower.settings)
        g_interface = MomentumInterfaceTerm(:g, :runaway, g_lower, re)
        g_equations = [Equation(:f, TimeDerivative(), term),
            Equation(:g, TimeDerivative(), g_lower, g_interface),
            Equation(:runaway, TimeDerivative(), re, g_interface)]
        @test Runes2P._check_plasma_pairings([g_equations; row(sinks, outflow); energy]) ===
              nothing
        g_row = row(sinks, outflow, InterfaceCollisionWorkTerm(g_interface))
        g_system = [g_equations; g_row; energy]
        outside_message = "reads the interface of g, whose distribution is not in the total energy"
        @test_throws outside_message Runes2P._check_plasma_pairings(g_system)
        # radial transport moves the energy of the electrons of f: the row takes one energy term
        # of this very Fokker-Planck term, with a positive coefficient and no region
        transport = AdvectionDiffusion(grid; scheme = :central, r_boundary = :absorbing)
        add_rechester_rosenbluth_diffusion!(transport, 1e-3; major_radius = 6.2)
        moving = FokkerPlanckTerm(:f, transport)
        transport_energy = KineticEnergyChangeTerm(moving)
        @test check((term, moving), sinks, outflow, transport_energy) === nothing
        # a Fokker-Planck term without collisions whose operator holds coefficients in
        # momentum changes the energy of f without a channel of the row: refused. Pitch
        # coefficients move no energy and stay allowed
        stirred = AdvectionDiffusion(grid; scheme = :central, r_boundary = :absorbing)
        add_rechester_rosenbluth_diffusion!(stirred, 1e-3; major_radius = 6.2)
        stirred.advection_p .= -50.0
        stirred_term = FokkerPlanckTerm(:f, stirred)
        @test_throws "coefficients in momentum" check(
            (term, stirred_term), sinks, outflow, KineticEnergyChangeTerm(stirred_term))
        scattered = AdvectionDiffusion(grid; scheme = :central)
        scattered.diffusion_xi_xi .= 1e3
        @test check((term, FokkerPlanckTerm(:f, scattered)), sinks, outflow) === nothing
        # each counted coefficient alone, and the helpers that write into advection_p, are
        # refused in a term without collisions; the pitch coefficients alone are not
        function hand_term(set!; p_min = 0.0, kwargs...)
            hand_grid = p_min == 0 ? grid :
                        cylindrical_grid(
                MomentumGrid(uniform_p_faces(60, p_min, 0.4), uniform_xi_faces(2)),
                RadialGrid(uniform_r_faces(2, 0.5)))
            op = AdvectionDiffusion(hand_grid; scheme = :central, kwargs...)
            set!(op)
            return FokkerPlanckTerm(:f, op)
        end
        fielded = PlasmaState(;
            cold_electron_temperature = [T0, T0], ions = [IonSpecies("D", 1, 1, [n, n])],
            electric_field = fill(1.0, 2), magnetic_field = fill(2.5, 2))
        refused = [hand_term(op -> op.diffusion_p_p .= 1e3),
            hand_term(op -> op.diffusion_p_xi .= 1e3),
            hand_term(op -> op.p_flux_at_lower_boundary .= 1e20; p_min = 0.05,
                p_lower_boundary = :prescribed),
            hand_term(op -> op.advection_p_times_p2_at_zero .= -1.0),
            hand_term(op -> add_electric_field!(op, fielded)),
            hand_term(op -> add_synchrotron!(op, fielded))]
        for hand in refused
            @test_throws "coefficients in momentum" check((hand,))
        end
        accepted = [hand_term(op -> nothing; p_min = 0.05, p_lower_boundary = :prescribed),
            hand_term(op -> op.advection_xi .= 1e3), hand_term(op -> op.diffusion_xi_p .= 1e3)]
        for hand in accepted
            @test check((hand,)) === nothing
        end
        @test_throws "add KineticEnergyChangeTerm(term)" check((term, moving), sinks, outflow)
        @test_throws "more than once" check(
            (term, moving), sinks, outflow, transport_energy, transport_energy)
        for coefficient in (0, -1)
            @test_throws "give it a positive coefficient" check(
                (term, moving), sinks, outflow,
                KineticEnergyChangeTerm(moving; coefficient))
        end
        # a region: refused when the term is built, and by the row for a term built otherwise
        @test_throws "takes no region" KineticEnergyChangeTerm(moving; region)
        with_region = KineticEnergyChangeTerm(:f, moving, 1.0, region, nothing)
        @test_throws "give it no region" check((term, moving), sinks, outflow, with_region)
        # the energy term of a copy of the transport term: the identity check refuses it
        @test_throws "not a term of the system" check((term, moving), sinks, outflow,
            KineticEnergyChangeTerm(FokkerPlanckTerm(:f, transport)))
        # a transport term that holds no coefficients yet needs no energy term, and takes one
        idle = FokkerPlanckTerm(:f, AdvectionDiffusion(grid; scheme = :central))
        @test check((term, idle), sinks, outflow) === nothing
        @test check((term, idle), sinks, outflow, KineticEnergyChangeTerm(idle)) ===
              nothing
        @test_throws "more than once" check((term, idle), sinks, outflow,
            KineticEnergyChangeTerm(idle), KineticEnergyChangeTerm(idle))
        # the energy term of the transport of a distribution outside W_tot
        g_moving = FokkerPlanckTerm(:g, transport)
        g_transport = [Equation(:f, TimeDerivative(), term, moving),
            Equation(:g, TimeDerivative(), g_moving)]
        g_energy = KineticEnergyChangeTerm(g_moving)
        g_row = row(sinks, outflow, transport_energy, g_energy)
        @test_throws "whose distribution is not in the total energy" Runes2P._check_plasma_pairings([g_transport;
                                                                                                     g_row;
                                                                                                     energy])
        f_row = row(sinks, outflow, transport_energy)
        @test Runes2P._check_plasma_pairings([g_transport; f_row; energy]) === nothing
        # a row of the energy of the cold electrons alone holds no distribution, so the energy
        # term of the transport would give the cold electrons the energy of f
        cold_row = Equation(
            :cold_electron_temperature, TimeDerivative(:cold_thermal_energy),
            transport_energy)
        @test_throws "an energy of the cold electrons alone without a distribution" Runes2P._check_plasma_pairings([
            Equation(:f, TimeDerivative(), term, moving), cold_row, thermal_energy_equation()])
        # the Rechester-Rosenbluth heat transport next to the energy term of radial transport
        # moves the heat of the bulk twice, whatever its level: refused. A prescribed
        # diffusivity is allowed, and so is the Rechester-Rosenbluth heat transport without
        # the energy term, in a row of the total energy or of the cold thermal energy alone
        rr_heat = HeatTransportTerm(; delta_b_over_b = 1e-3, major_radius = 6.2)
        prescribed_heat = HeatTransportTerm(; diffusion = 1.0)
        @test_throws "the heat of the bulk would move twice" check(
            (term, moving), sinks, outflow, transport_energy, rr_heat)
        @test check((term, moving), sinks, outflow, transport_energy, prescribed_heat) ===
              nothing
        @test check((term,), sinks, outflow, rr_heat) === nothing
        cold_heat_row = Equation(
            :cold_electron_temperature, TimeDerivative(:cold_thermal_energy),
            rr_heat)
        @test Runes2P._check_plasma_pairings([
            Equation(:f, TimeDerivative(), term, moving), cold_heat_row,
            thermal_energy_equation()]) === nothing
        # the knock-ons of the fluid runaways above the grid bring their energy into W_tot: the
        # row takes one energy term of this very source, with a positive coefficient and no
        # region
        rp = RosenbluthPutvinskiSourceTerm(:f, grid)
        @test check((term, rp), sinks, outflow, KineticEnergyChangeTerm(rp)) === nothing
        @test_throws "add KineticEnergyChangeTerm(source)" check((term, rp), sinks, outflow)
        for coefficient in (0, -1)
            @test_throws "give it a positive coefficient" check(
                (term, rp), sinks, outflow, KineticEnergyChangeTerm(rp; coefficient))
        end
        @test_throws "give it no region" check((term, rp), sinks, outflow,
            KineticEnergyChangeTerm(rp; region = MomentumRegion(0.1)))
        @test_throws "more than once" check((term, rp), sinks, outflow,
            KineticEnergyChangeTerm(rp), KineticEnergyChangeTerm(rp))
        # the energy term of a copy of the source built from the same arguments: the identity
        # check refuses it before the row check
        @test_throws "not a term of the system" check((term, rp), sinks, outflow,
            KineticEnergyChangeTerm(RosenbluthPutvinskiSourceTerm(:f, grid)))
        # two sources in the equation of f: each needs its own energy term, matched by the
        # identity of the source, not by the distribution
        rp_low = RosenbluthPutvinskiSourceTerm(:f, grid; p_cutoff = 0.02)
        @test check((term, rp, rp_low), sinks, outflow, KineticEnergyChangeTerm(rp),
            KineticEnergyChangeTerm(rp_low)) === nothing
        @test_throws "add KineticEnergyChangeTerm(source)" check(
            (term, rp, rp_low), sinks, outflow, KineticEnergyChangeTerm(rp))
        @test_throws "add KineticEnergyChangeTerm(source)" check(
            (term, rp, rp_low), sinks, outflow, KineticEnergyChangeTerm(rp_low))
        # the energy term of the source of a distribution outside W_tot: its knock-ons are not
        # in W_tot, so the row refuses the term
        rp_g = RosenbluthPutvinskiSourceTerm(:g, grid)
        outside(row_terms...) = Runes2P._check_plasma_pairings([Equation(:f, TimeDerivative(), term, rp);
                                                                Equation(:g, TimeDerivative(), rp_g);
                                                                row(row_terms...); energy])
        @test outside(sinks, outflow, KineticEnergyChangeTerm(rp)) === nothing
        @test_throws "whose distribution is not in the total energy" outside(
            sinks, outflow, KineticEnergyChangeTerm(rp), KineticEnergyChangeTerm(rp_g))
        @test_throws "whose distribution is not in the total energy" outside(
            sinks, outflow, KineticEnergyChangeTerm(rp_g))
        # a prescribed loss rate and a Maxwellian source move electrons with their energy out
        # of W_hot and into it, which no row term carries
        @test_throws "prescribed loss rate is refused" check(
            (term, LossRateTerm(:f, [1e3, 1e3])), sinks, outflow)
        @test_throws "Maxwellian source is refused" check(
            (term, MaxwellianSourceTerm(:f, grid, T0; target_density = n, rate = 1e5)),
            sinks, outflow)
        # a LinearTerm of a kinetic unknown moves electrons into f or out of it, the same
        # channel as the loss rate. With a zero coefficient it moves none.
        @test_throws "LinearTerm of f in the equation of f" check(
            (term, LinearTerm(:f; coefficient = -1e3)), sinks, outflow)
        @test_throws "LinearTerm with a nonzero coefficient is refused" check(
            (term, LinearTerm(:g; coefficient = [0.0, 1e3])), sinks, outflow)
        @test check((term, LinearTerm(:f; coefficient = 0.0)), sinks, outflow) === nothing
        @test check((term, LinearTerm(:g; coefficient = [0.0, 0.0])), sinks, outflow) ===
              nothing
        # the transfer of f to the cold electrons stays inside W_tot, which W_cold already
        # receives: the row would count it twice, in either form
        @test_throws "would count it twice" check((term,), sinks, outflow,
            KineticEnergyLossTerm(term; part = :free_electrons))
        @test_throws "would count it twice" check((term,), sinks, outflow,
            free_electron_energy_transfer_term(term))
        @test_throws "would count it twice" check((term,), sinks, outflow,
            FrictionEnergyTransferTerm(:f, grid, plasma))
        # a prescribed flux through p_min of a term with collisions brings electrons into f
        # whose energy no row term carries. A zero flux brings none
        above_grid = cylindrical_grid(
            MomentumGrid(uniform_p_faces(60, 0.05, 0.4), uniform_xi_faces(2)),
            RadialGrid(uniform_r_faces(2, 0.5)))
        function fed(flux)
            op = AdvectionDiffusion(above_grid; scheme = :exponential_fitting,
                p_lower_boundary = :prescribed, p_upper_boundary = :f_zero)
            op.p_flux_at_lower_boundary .= flux
            return FokkerPlanckTerm(:f, op; plasma, synchrotron = false,
                settings = CollisionSettings(mode = :full, screening = :complete, bremsstrahlung = :neglect))
        end
        for (flux, refused) in ((1e20, true), (0.0, false))
            source = fed(flux)
            at_p_max = MomentumBoundaryFluxTerm(:f, source; weight = :energy, coefficient = -1)
            if refused
                @test_throws "prescribed flux through p_min" check((source,), at_p_max)
            else
                @test check((source,), at_p_max) === nothing
            end
        end
        # in an algebraic equation of f a LinearTerm of f is the closure of the row
        @test Runes2P._check_plasma_pairings([Equation(:f, Algebraic(), LinearTerm(:g),
                                                  LinearTerm(:f; coefficient = -1));
                                              row(); energy]) === nothing
        # a system without the total energy needs none of these row terms
        @test Runes2P._check_plasma_pairings([Equation(
            :f, TimeDerivative(), term, FokkerPlanckTerm(:f, transport))]) === nothing
        @test Runes2P._check_plasma_pairings([Equation(
            :f, TimeDerivative(), term, LossRateTerm(:f, [1e3, 1e3]),
            MaxwellianSourceTerm(:f, grid, T0; target_density = n, rate = 1e5),
            LinearTerm(:f; coefficient = -1e3))]) === nothing

        # Neither part of the loss takes a flux through p_max, whatever the boundary of the
        # source: the energy of the electrons that cross it is the boundary term's alone.
        # A tail at the end of the grid, where the flux through p_max is large.
        layout = UnknownLayout(grid.radial_grid,
            [KineticUnknown(:f, grid; scale = 1e16),
                RadialUnknown(:cold_electron_temperature; scale = 100.0),
                RadialUnknown(:cold_electron_density; scale = 1e19)])
        u = zeros(length(layout))
        m = momentum_grid(grid)
        for ir in 1:2
            kinetic_view(u, layout, 1, ir) .= [1e16 * exp(-((p - 0.38) / 0.05)^2)
                                               for p in m.p_centers, _ in 1:2]
        end
        unknown_values(u, layout, 2) .= T0
        unknown_values(u, layout, 3) .= n
        loss(boundary, part) = Runes2P.rhs!(zeros(length(u)),
            KineticEnergyLossTerm(fp(boundary); part, region = nothing),
            u, layout, 2, 0.0)[Runes2P.unknown_range(layout, 2, 1)]
        for part in (:sinks, :free_electrons)
            reference = loss(:interface, part)
            @test only(reference) != 0
            for boundary in (:f_zero, :constant_flux)
                @test loss(boundary, part) == reference
            end
        end
        # the electron-electron operator of the source carries electrons through p_max here,
        # so the free-electron part of a source at :constant_flux would differ with the flux
        source = fp(:constant_flux)
        ee = electron_electron_operator(
            grid, Runes2P.plasma_values(plasma, u, layout, 0.0), source.settings;
            scheme = source.operator.p_scheme, p_upper_boundary = :constant_flux)
        through_p_max = MomentumBoundaryFluxTerm(:f, ee; weight = :energy)
        @test only(Runes2P.rhs!(zeros(length(u)), through_p_max, u, layout, 2, 0.0)[Runes2P.unknown_range(
            layout, 2, 1)]) != 0
    end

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
