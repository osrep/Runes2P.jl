# Equation system M du/dt = rhs(u, t): one equation per unknown, built from terms; the
# stored sparse Jacobian from colored AD over the `:sparse` implicit terms only, and
# matrix-free products for the `:matrix_free` terms.

using LinearAlgebra: Diagonal
using SparseArrays: nnz, findnz, nonzeros, nzrange, rowvals
using SparseMatrixColorings: column_groups

"""
    Tolerance(absolute, relative; group=0)

Convergence tolerance of one unknown: an entry passes when `|δ| ≤ absolute + relative |x|`,
with `absolute` in the unknown's physical units. `group` adds `group Σ |x_k|` over the
components `k` of the entry's group at its radius ([`component_groups`](@ref)): the
tolerance of a charge state relative to the density of its species, so that a trace
impurity is converged on its own scale (DREAM tests the 2-norm of the whole ion block with
an absolute tolerance of 0, `src/ConvergenceChecker.cpp:110-120, 193`). A `group`
part needs a radial unknown: [`EquationSystem`](@ref) refuses it on a kinetic or scalar
unknown.
"""
struct Tolerance
    absolute::Float64
    relative::Float64
    group::Float64
    function Tolerance(absolute::Real, relative::Real; group::Real = 0.0)
        group >= 0 ||
            throw(ArgumentError("the group part of a tolerance must be nonnegative"))
        return new(Float64(absolute), Float64(relative), Float64(group))
    end
end

# a term bound to the id of its row unknown
struct BoundTerm{E <: EquationTerm}
    term::E
    row::Int
end

"""
    EquationSystem(layout, equations; time_scale=1, newton_tolerances, time_step_tolerances,
                   initial_time=0, initial_state=nothing)

The system `M du/dt = rhs(u, t)` for the unknowns of `layout`, with one
[`Equation`](@ref) per unknown. On construction it checks that every unknown has exactly
one equation, that every term's dependencies are unknowns of the layout (and passes the
term's own checks), and that every algebraic unknown appears in its own equation (some
implicit term depends on it; the numerical regularity of the algebraic block is not
checked). The terms are split into three groups:

- implicit `:sparse` terms, whose Jacobian is stored ([`jacobian!`](@ref)): by colored AD
  over the terms with automatic assembly, and by their own entries for the terms with
  [`jacobian_assembly`](@ref)`(term) === :direct` (`direct_terms`), whose rows the coloring
  does not see;
- implicit `:matrix_free` terms, which enter the Jacobian only through
  [`jacobian_operator`](@ref);
- explicit terms, evaluated at the previous time level in [`residual!`](@ref) and absent
  from the Jacobian.

Sparse terms whose stored block is an approximation ([`jacobian_kind`](@ref)`(term) ===
:approximate`) are also listed in `correction_terms`;
`stored_jacobian_exact` is false when there are any, and `linear` is true when every
implicit term is linear in the state ([`is_linear`](@ref)), both read by the Newton
iteration.

`time_scale` [s] sets the scaling of differential rows ([`residual_scales`](@ref));
`newton_tolerances` and `time_step_tolerances` map unknown names to [`Tolerance`](@ref)s
(defaults from [`tolerance`](@ref)). The time-step tolerances are those of the error
control of the adaptive steppers ([`StepDoubling`](@ref), [`StepController`](@ref)).

The construction evaluates the implicit `:sparse` terms once, at the state `initial_state`
(the zero state by default) and the time `initial_time` [s], for the structure of the stored
Jacobian. A [`KineticEnergyLossTerm`](@ref) of a source with `lagged = :all` that was never
prepared is prepared there at `initial_state` ([`prepare_step!`](@ref)) before its block is
assembled; one prepared before keeps its plasma. Set `initial_time` to the start of the run
when a term is defined only on the run's time interval (the `plasma_at` of a
[`prescribed_fokker_planck_term`](@ref)), and `initial_state` to the initial state when a
term needs a valid state, such as a Fokker-Planck term whose plasma reads the temperature
from an unknown ([`PlasmaFromUnknowns`](@ref)).
"""
struct EquationSystem{
    T, S <: Tuple, M <: Tuple, X <: Tuple, C <: Tuple, D <: Tuple, K <: Tuple, F, P, B}
    layout::UnknownLayout{T}
    equations::Vector{Equation}
    sparse_terms::S
    matrix_free_terms::M
    explicit_terms::X
    correction_terms::C
    direct_terms::D                       # the sparse terms that assemble their own block
    column_terms::K                       # the sparse terms that add the columns of their plasma unknowns
    automatic_jacobian::SparseMatrixCSC{T, Int}  # the AD part, with the pattern of the coloring
    automatic_positions::Vector{Int}      # its stored entries in the stored Jacobian
    stored_jacobian_exact::Bool
    linear::Bool
    mass::Vector{T}                       # per row: 1 with a time derivative, 0 without
    mass_columns::Vector{Int}             # per row: the entry whose time derivative the row holds
    row_scales::Vector{T}                 # per row: magnitude of the quantity of the row
    pattern::SparseMatrixCSC{Bool, Int}
    sparse_rhs!::F
    preparation::P
    backend::B
    prototype::SparseMatrixCSC{T, Int}
    time::Base.RefValue{T}
    buffer::Vector{T}
    product::Vector{T}
    time_scale::T
    newton_tolerances::Dict{Symbol, Tolerance}
    time_step_tolerances::Dict{Symbol, Tolerance}
end

# Add the right-hand sides of a tuple of bound terms, unrolled at compile time.
@inline _add_terms!(out, ::Tuple{}, u, layout, t) = out
@inline function _add_terms!(out, terms::Tuple, u, layout, t)
    bound = first(terms)
    rhs!(out, bound.term, u, layout, bound.row, t)
    return _add_terms!(out, Base.tail(terms), u, layout, t)
end

@inline _prepare_terms!(::Tuple{}, u_old, layout, t) = nothing
@inline function _prepare_terms!(terms::Tuple, u_old, layout, t)
    bound = first(terms)
    prepare_step!(bound.term, u_old, layout, bound.row, t)
    return _prepare_terms!(Base.tail(terms), u_old, layout, t)
end

@inline _add_products!(out, ::Tuple{}, u, v, layout, t) = out
@inline function _add_products!(out, terms::Tuple, u, v, layout, t)
    bound = first(terms)
    jacobian_vector_product!(out, bound.term, u, v, layout, bound.row, t)
    return _add_products!(out, Base.tail(terms), u, v, layout, t)
end

@inline _add_jacobians!(J, ::Tuple{}, u, layout, t) = J
@inline function _add_jacobians!(J, terms::Tuple, u, layout, t)
    bound = first(terms)
    add_jacobian!(J, bound.term, u, layout, bound.row, t)
    return _add_jacobians!(J, Base.tail(terms), u, layout, t)
end

@inline _add_plasma_columns!(J, ::Tuple{}, u, layout, t) = J
@inline function _add_plasma_columns!(J, terms::Tuple, u, layout, t)
    bound = first(terms)
    add_plasma_columns!(J, bound.term, u, layout, bound.row, t)
    return _add_plasma_columns!(J, Base.tail(terms), u, layout, t)
end

@inline _add_corrections!(out, ::Tuple{}, u, v, layout, t) = out
@inline function _add_corrections!(out, terms::Tuple, u, v, layout, t)
    bound = first(terms)
    jacobian_correction_product!(out, bound.term, u, v, layout, bound.row, t)
    return _add_corrections!(out, Base.tail(terms), u, v, layout, t)
end

function EquationSystem(layout::UnknownLayout{T}, equations::AbstractVector;
        time_scale::Real = 1.0,
        newton_tolerances::AbstractDict = Dict{Symbol, Tolerance}(),
        time_step_tolerances::AbstractDict = Dict{Symbol, Tolerance}(),
        initial_time::Real = 0.0, initial_state::Union{Nothing, AbstractVector} = nothing) where {T}
    count = length(layout.unknowns)
    rows = zeros(Int, count)
    for eq in equations
        id = unknown_id(layout, eq.unknown)
        if rows[id] != 0
            throw(ArgumentError("unknown $(eq.unknown) has more than one equation"))
        end
        rows[id] = 1
    end
    missing_equations = [layout.unknowns[id].name for id in 1:count if rows[id] == 0]
    if !isempty(missing_equations)
        throw(ArgumentError("no equation for $(join(missing_equations, ", "))"))
    end
    # a group part needs the component groups of a radial unknown: Newton would skip it on
    # another unknown, and the step controller would fail at its first estimate
    for tolerances in (newton_tolerances, time_step_tolerances), (name, tol) in tolerances

        if !(iszero(tol.group) || unknown(layout, name) isa RadialUnknown)
            throw(ArgumentError("the tolerance of $name has a group part, which only a radial unknown has"))
        end
    end

    _check_conductivity_correction(equations)
    _check_prescribed_operators(equations)
    _check_plasma_pairings(equations)
    sparse_terms, matrix_free_terms, explicit_terms = BoundTerm[], BoundTerm[], BoundTerm[]
    mass = zeros(T, length(layout))
    mass_columns = collect(1:length(layout))
    row_scales = T.(unknown_scales(layout))
    derivative_rows = zeros(Int, count)   # per unknown: the unknown whose row holds its time derivative
    for eq in equations
        row = unknown_id(layout, eq.unknown)
        if !(eq.kind isa Union{TimeDerivative, Algebraic, Constraint})
            throw(ArgumentError("unknown equation kind $(eq.kind)"))
        end
        # explicit terms are evaluated at the previous time level and determine nothing
        holds_unknown = any(
            term -> treatment(term) === :implicit &&
                    eq.unknown in dependencies(term), eq.terms)
        if eq.kind isa Algebraic
            if !holds_unknown
                throw(ArgumentError("the algebraic equation of $(eq.unknown) has no implicit term " *
                                    "depending on $(eq.unknown), so it cannot determine it"))
            end
        elseif eq.kind isa Constraint
            if eq.scale === nothing
                throw(ArgumentError("the equation of $(eq.unknown) is a constraint and needs the scale of the " *
                                    "quantity it balances (Equation(...; scale)): the scale of its unknown, a " *
                                    "rate, does not fit the row"))
            end
            determined_by_other = false
            for other in equations
                other.unknown === eq.unknown && continue
                if any(
                    term -> treatment(term) === :implicit &&
                            eq.unknown in dependencies(term),
                    other.terms)
                    determined_by_other = true
                    break
                end
            end
            if !determined_by_other
                throw(ArgumentError("the equation of $(eq.unknown) is a constraint, and no other equation has an " *
                                    "implicit term depending on $(eq.unknown), so nothing determines it"))
            end
        else
            of = eq.kind.of === nothing ? row : unknown_id(layout, eq.kind.of)
            if of != row
                if !(layout.kinds[of] === layout.kinds[row] &&
                     layout.sizes[of, :] == layout.sizes[row, :])
                    throw(ArgumentError("the equation of $(eq.unknown) holds the time derivative of " *
                                        "$(eq.kind.of), which needs the same kind and sizes"))
                end
                # the unknown of the row is determined by its own row or, as the temperature by
                # the energy in DREAM's pairing, by the equation of the unknown it differentiates,
                # directly or through algebraic rows (the total energy reads the energy of the
                # cold electrons, whose row reads the temperature)
                determined_by_of = _reaches(equations, eq.kind.of, eq.unknown)
                if !(holds_unknown || determined_by_of)
                    throw(ArgumentError("the equation of $(eq.unknown) holds the time derivative of " *
                                        "$(eq.kind.of), and neither it nor the equation of $(eq.kind.of) has an " *
                                        "implicit term depending on $(eq.unknown), so nothing determines it"))
                end
            end
            if derivative_rows[of] != 0
                throw(ArgumentError("the time derivative of $(layout.unknowns[of].name) is in the equations of " *
                                    "$(layout.unknowns[derivative_rows[of]].name) and of $(eq.unknown)"))
            end
            derivative_rows[of] = row
            for (rows_here, columns_here) in zip(_unknown_ranges(layout, row), _unknown_ranges(layout, of))
                mass[rows_here] .= one(T)
                mass_columns[rows_here] .= columns_here
                row_scales[rows_here] .= layout.unknowns[of].scale
            end
        end
        if eq.scale !== nothing
            for range in _unknown_ranges(layout, row)
                row_scales[range] .= eq.scale
            end
        end
        for term in eq.terms
            for name in dependencies(term)
                unknown_id(layout, name)  # throws for unknown names
            end
            validate(term, layout, row, T(initial_time))
            if !(coupling(term) in (:sparse, :matrix_free))
                throw(ArgumentError("unknown coupling $(coupling(term)) of $(typeof(term))"))
            end
            bound = BoundTerm(term, row)
            if treatment(term) === :explicit
                push!(explicit_terms, bound)
            elseif treatment(term) === :implicit
                push!(coupling(term) === :sparse ? sparse_terms : matrix_free_terms, bound)
            else
                throw(ArgumentError("unknown treatment $(treatment(term)) of $(typeof(term))"))
            end
        end
    end
    #! format: off
    sparse_tuple, matrix_free_tuple, explicit_tuple = Tuple(sparse_terms), Tuple(matrix_free_terms),
                                                      Tuple(explicit_terms)
    correction_tuple = Tuple(bound for bound in sparse_terms if jacobian_kind(bound.term) === :approximate)
    #! format: on
    linear = all(bound -> is_linear(bound.term), sparse_terms) &&
             all(bound -> is_linear(bound.term), matrix_free_terms)

    for bound in sparse_terms
        if !(jacobian_assembly(bound.term) in (:automatic, :direct))
            throw(ArgumentError("unknown Jacobian assembly $(jacobian_assembly(bound.term)) of $(typeof(bound.term))"))
        end
        if jacobian_assembly(bound.term) === :direct &&
           jacobian_kind(bound.term) === :approximate
            throw(ArgumentError("$(typeof(bound.term)) assembles its block itself, so the block is exact"))
        end
    end
    #! format: off
    automatic_tuple = Tuple(bound for bound in sparse_terms if jacobian_assembly(bound.term) === :automatic)
    direct_tuple = Tuple(bound for bound in sparse_terms if jacobian_assembly(bound.term) === :direct)
    #! format: on
    column_tuple = Tuple(bound for bound in sparse_terms if has_plasma_columns(bound.term))

    # structural pattern of the stored Jacobian: the diagonal (for M/Δt) and the sparse
    # terms. The coloring takes the part of the terms with automatic assembly
    n = length(layout)
    entries = Tuple{Int, Int}[(i, i) for i in 1:n]
    # the entries of the mass matrix off the diagonal
    append!(entries, (i, mass_columns[i]) for i in 1:n if mass_columns[i] != i)
    for bound in automatic_tuple
        sparsity!(entries, bound.term, layout, bound.row)
    end
    as_pattern(list) = sparse(
        first.(list), last.(list), trues(length(list)), n, n, (a, b) -> a | b)
    automatic_pattern = as_pattern(entries)
    for bound in direct_tuple
        sparsity!(entries, bound.term, layout, bound.row)
    end
    # the columns of the plasma unknowns of terms whose coefficients follow them: assembled
    # by the terms, outside the coloring like the direct terms
    for bound in column_tuple
        plasma_column_sparsity!(entries, bound.term, layout, bound.row)
    end
    pattern = as_pattern(entries)

    time = Ref(T(initial_time))
    # residual of the part that AD differentiates: the coloring must not see matrix-free
    # terms, whose entries outside the pattern would be folded onto entries inside it
    sparse_rhs! = let terms = automatic_tuple, layout = layout, time = time
        (du, u) -> begin
            fill!(du, zero(eltype(du)))
            _add_terms!(du, terms, u, layout, time[])
            return nothing
        end
    end
    # one type of dual numbers for every system (JacobianTag)
    backend = sparse_ad_backend(pattern = automatic_pattern, tag = ForwardDiff.Tag{
        JacobianTag, T}())
    if !(initial_state === nothing || length(initial_state) == n)
        throw(DimensionMismatch("the initial state has $(length(initial_state)) entries, the layout $n"))
    end
    x0 = initial_state === nothing ? zeros(T, n) : collect(T, initial_state)
    buffer = zeros(T, n)
    preparation, automatic_jacobian = try
        preparation = DI.prepare_jacobian(sparse_rhs!, buffer, backend, x0)
        preparation, DI.jacobian(sparse_rhs!, buffer, preparation, backend, x0)
    catch failure
        if failure isa DomainError && initial_state === nothing
            throw(ArgumentError("a term is not defined at the zero state, where the structure of the Jacobian is " *
                                "evaluated ($(sprint(showerror, failure))): give the initial state, " *
                                "EquationSystem(...; initial_state)"))
        end
        rethrow()
    end
    # the prototype is evaluated at u = x0 and t = initial_time, where some derivatives
    # vanish; it must still carry the whole pattern, or jacobian! at other states would
    # miss entries
    if nnz(automatic_jacobian) != nnz(automatic_pattern)
        error("the Jacobian prototype lost structural entries ($(nnz(automatic_jacobian)) of " *
              "$(nnz(automatic_pattern)))")
    end
    if isempty(direct_tuple) && isempty(column_tuple)
        prototype = automatic_jacobian
        automatic_positions = Int[]
    else
        # the stored matrix holds both parts; the entries of the AD part are copied to their
        # positions in it
        rows, columns, _ = findnz(pattern)
        prototype = sparse(rows, columns, zeros(T, length(rows)), n, n)
        automatic_positions = zeros(Int, nnz(automatic_jacobian))
        automatic_rows = rowvals(automatic_jacobian)
        stored_rows = rowvals(prototype)
        for column in 1:n, k in nzrange(automatic_jacobian, column)

            range = nzrange(prototype, column)
            automatic_positions[k] = searchsortedfirst(
                stored_rows, automatic_rows[k], first(range), last(range),
                Base.Order.Forward)
        end
        _merge_jacobian!(prototype, automatic_jacobian, automatic_positions)
        for bound in direct_tuple
            _prepare_for_prototype!(bound.term, x0, layout, bound.row, T(initial_time))
        end
        _add_jacobians!(prototype, direct_tuple, x0, layout, T(initial_time))
        _add_plasma_columns!(prototype, column_tuple, x0, layout, T(initial_time))
    end
    return EquationSystem(
        layout, collect(Equation, equations), sparse_tuple, matrix_free_tuple,
        explicit_tuple, correction_tuple, direct_tuple, column_tuple, automatic_jacobian,
        automatic_positions,
        isempty(correction_tuple), linear, mass, mass_columns, row_scales, pattern,
        sparse_rhs!, preparation, backend, prototype,
        time, buffer, zeros(T, n), T(time_scale), Dict{Symbol, Tolerance}(newton_tolerances),
        Dict{Symbol, Tolerance}(time_step_tolerances))
end

# the entries of the AD part at their positions in the stored matrix, zero elsewhere
function _merge_jacobian!(J::SparseMatrixCSC, automatic::SparseMatrixCSC, positions::Vector{Int})
    stored, values = nonzeros(J), nonzeros(automatic)
    fill!(stored, zero(eltype(stored)))
    @inbounds for k in eachindex(positions)
        stored[positions[k]] = values[k]
    end
    return J
end

function _unknown_ranges(layout, id)
    if layout.kinds[id] === :scalar
        return (unknown_range(layout, id),)
    else
        return (unknown_range(layout, id, ir) for ir in 1:radial_cell_count(layout))
    end
end

"""
    rhs!(du, u, system::EquationSystem, t)

Right-hand side of `M du/dt = rhs(u, t)` with all terms at `u` and the time `t` [s] (the ODE
form, as passed to a general integrator).
"""
function rhs!(du::AbstractVector, u::AbstractVector, system::EquationSystem, t)
    fill!(du, zero(eltype(du)))
    layout = system.layout
    # the ODE form has no previous time level: a lagged part takes the state itself
    _prepare_terms!(system.sparse_terms, u, layout, t)
    _prepare_terms!(system.matrix_free_terms, u, layout, t)
    _add_terms!(du, system.sparse_terms, u, layout, t)
    _add_terms!(du, system.matrix_free_terms, u, layout, t)
    _add_terms!(du, system.explicit_terms, u, layout, t)
    return du
end

"""
    residual!(F, u, u_old, system::EquationSystem, t, dt; reference=u_old)

Backward-Euler residual `F = M (u - reference)/dt - rhs(u, t)` at the time `t` [s] that ends
the step of length `dt` [s], with explicit terms at `u_old` and the terms prepared from
`u_old` ([`prepare_step!`](@ref)). The reference is the start state for backward Euler; the
two-step BDF2 of [`StepController`](@ref)`(order = 2)` passes its combination of the two
last states and its effective step. `M` has one entry per row with a time derivative, in the
column of the unknown whose derivative the row holds. It allocates no more than its terms do,
and with more than one Julia thread the loops over the radii of a Fokker-Planck term allocate
their tasks.
"""
function residual!(F::AbstractVector, u::AbstractVector, u_old::AbstractVector,
        system::EquationSystem, t, dt; reference::AbstractVector = u_old)
    rhs = system.buffer
    fill!(rhs, zero(eltype(rhs)))
    layout = system.layout
    _prepare_terms!(system.sparse_terms, u_old, layout, t)
    _prepare_terms!(system.matrix_free_terms, u_old, layout, t)
    _add_terms!(rhs, system.sparse_terms, u, layout, t)
    _add_terms!(rhs, system.matrix_free_terms, u, layout, t)
    _add_terms!(rhs, system.explicit_terms, u_old, layout, t)
    mass, columns = system.mass, system.mass_columns
    @inbounds for i in eachindex(F)
        column = columns[i]
        F[i] = mass[i] * (u[column] - reference[column]) / dt - rhs[i]
    end
    return F
end

# whether the equation of `from` depends implicitly on `target`, directly or through the
# unknowns of algebraic equations that it depends on
function _reaches(equations, from::Symbol, target::Symbol)
    seen, queue = Set{Symbol}([from]), [from]
    while !isempty(queue)
        name = popfirst!(queue)
        for equation in equations
            equation.unknown === name || continue
            name === from || equation.kind isa Algebraic || continue
            for term in equation.terms, dependency in dependencies(term)

                treatment(term) === :implicit || continue
                dependency === target && return true
                if !(dependency in seen)
                    push!(seen, dependency)
                    push!(queue, dependency)
                end
            end
        end
    end
    return false
end

"""
    fill_initial_values!(u, system, t; unknowns=nothing)

Set the unknowns whose [`Equation`](@ref) has `initial_value = :from_equation` from their
algebraic rows at the time `t` [s], entry by entry (DREAM's `INITRULE_EVAL_EQUATION`; the
energy of the cold electrons from their temperature and density). A row
`0 = c x + r(u)` that is linear in its own unknown `x` gives `x = −r/c`. The coefficient
`c` comes from the row at `x = 0, s, 2s`, with `s` the scale of the unknown, so a row
needs no particular form. A row that reads another filled unknown is solved again until
every filled row holds, whatever the order of the equations. `unknowns` limits the fill
to those names, the unknowns that a resumed run adds to the stored layout. Returns the
names of the filled unknowns.

The coefficient `c` of an entry is that of its own row with every entry of the unknown
moved at once, so a row that reads other entries of its own unknown (a radial transport
term, Ampère's law for the poloidal flux) has no value here: its `c` would be a sum over the
entries it reads. Such a row is refused unless the values solved entry by entry satisfy it.

Throws an `ArgumentError` for a row that does not depend on its unknown or is not linear in
it, for a row that reads other entries of its unknown where its coefficient vanishes or it
does not hold after the fill, and for filled rows that read each other in a cycle.
"""
function fill_initial_values!(u::AbstractVector, system::EquationSystem, t::Real; unknowns = nothing)
    layout = system.layout
    rows = [eq
            for eq in system.equations
            if eq.initial_value === :from_equation &&
        (unknowns === nothing || eq.unknown in unknowns)]
    isempty(rows) && return Symbol[]
    out = similar(u)
    #! format: off
    positions = Dict(eq.unknown => reduce(vcat, collect.(_unknown_ranges(layout, unknown_id(layout, eq.unknown))))
                     for eq in rows)
    #! format: on
    coefficients = Dict{Symbol, Vector{eltype(u)}}()
    function row_values(eq)
        fill!(out, zero(eltype(out)))
        row = unknown_id(layout, eq.unknown)
        for term in eq.terms
            rhs!(out, term, u, layout, row, t)
        end
        return out[positions[eq.unknown]]
    end
    # whether a row of `eq` reads another entry of its unknown: the rows with one entry
    # moved at a time from zero, the other entries kept at zero; `u` is restored after
    function couples_entries(eq)
        x = positions[eq.unknown]
        s = layout.unknowns[unknown_id(layout, eq.unknown)].scale
        saved = u[x]
        u[x] .= 0
        r0 = row_values(eq)
        coupled = false
        for k in eachindex(x)
            u[x[k]] = s
            r = row_values(eq)
            u[x[k]] = 0
            coupled = any(r[i] != r0[i] for i in eachindex(r) if i != k)
            coupled && break
        end
        u[x] .= saved
        return coupled
    end
    coupling_error(eq) = ArgumentError(
        "the row of $(eq.unknown), which gives its initial value, couples the entries of " *
        "$(eq.unknown) (a radial transport term, Ampère's law): the fill solves each entry " *
        "from its own row, so set $(eq.unknown) in the initial state instead")
    for eq in rows, term in eq.terms

        prepare_step!(term, u, layout, unknown_id(layout, eq.unknown), t)
    end
    #! format: off
    function holds(eq)
        scale = layout.unknowns[unknown_id(layout, eq.unknown)].scale
        return all(abs(r) <= 1e-10 * abs(c) * max(abs(v), scale)
                   for (r, c, v) in zip(row_values(eq), coefficients[eq.unknown], u[positions[eq.unknown]]))
    end
    #! format: on
    for _ in 1:length(rows)
        for eq in rows
            x = positions[eq.unknown]
            s = layout.unknowns[unknown_id(layout, eq.unknown)].scale
            u[x] .= 0
            r0 = row_values(eq)
            u[x] .= s
            r1 = row_values(eq)
            u[x] .= 2s
            r2 = row_values(eq)
            c = (r1 .- r0) ./ s
            for i in eachindex(c)
                magnitude = max(abs(r0[i]), abs(r1[i]), abs(r2[i]))
                # a row far larger than the unknown's scale times its coefficient loses the
                # coefficient in round-off: the initial state is in other units than the scale
                if !(abs(c[i]) * s > 1e-6 * magnitude)
                    # a coefficient that is a sum over coupled entries can vanish
                    if couples_entries(eq)
                        throw(coupling_error(eq))
                    end
                    throw(ArgumentError("the row of $(eq.unknown), which gives its initial value, is $magnitude in " *
                                        "magnitude against its unknown's scale $s: check the units of the initial " *
                                        "state, or that the row depends on $(eq.unknown)"))
                end
                if !(abs(r2[i] - 2r1[i] + r0[i]) <= 1e-10 * magnitude)
                    throw(ArgumentError("the initial value of $(eq.unknown) comes from its equation, whose row " *
                                        "must be linear in $(eq.unknown)"))
                end
            end
            u[x] .= .-r0 ./ c
            coefficients[eq.unknown] = c
        end
        all(holds, rows) && return [eq.unknown for eq in rows]
    end
    # of the rows that do not hold after every pass, one that couples the entries of its
    # unknown is the cause before a cycle
    for eq in rows
        if !holds(eq) && couples_entries(eq)
            throw(coupling_error(eq))
        end
    end
    throw(ArgumentError("the rows of $(join((eq.unknown for eq in rows), ", ")), which give their initial values, " *
                        "read each other in a cycle"))
end

"""
    fill_maxwellian!(u, layout, unknown, density, temperature; shape=:relativistic_maxwellian)

Fill the kinetic unknown `unknown` of the state `u` with a Maxwellian of the density
`density` [m⁻³] and the temperature `temperature` [eV], profiles in any form of
[`radial_values`](@ref) on the cell centres of the radial grid. Returns `u`.

The shape is that of [`ParticleSourceTerm`](@ref) at the cell centres: `exp(-(γ − 1)/Θ)`
with `Θ = T/mₑc²` for `:relativistic_maxwellian`, or `exp(-p²/2Θ)` for `:maxwellian`. It is
scaled at each radius so that its moment [`density`](@ref) on the grid equals the profile.
This is DREAM's initial distribution of a fully kinetic run: the relativistic Maxwellian at
the cell centres, rescaled to the density on the grid (`ConstructEquation_f_maxwellian` in
`src/Settings/Equations/distribution.cpp`, with `rescaleMaxwellian` true for `f_hot` in
`src/Settings/Equations/f_hot.cpp`, DREAM v26.12).

Throws an `ArgumentError` for an unknown that is not kinetic, another `shape`, a density
that is negative or not finite, or a temperature that is not positive or not finite, and a
`DimensionMismatch` for a profile with another number of values than radii; these leave `u`
as it was. A `DomainError` for a Maxwellian with no density on the momentum grid (a
temperature far below the first momentum cell) comes after the radii before it are filled.
"""
function fill_maxwellian!(
        u::AbstractVector, layout::UnknownLayout, unknown::Symbol, density,
        temperature; shape::Symbol = :relativistic_maxwellian)
    shape in (:relativistic_maxwellian, :maxwellian) ||
        throw(ArgumentError("shape must be :relativistic_maxwellian or :maxwellian, not $shape"))
    id = unknown_id(layout, unknown)
    layout.kinds[id] === :kinetic ||
        throw(ArgumentError("$unknown is not a kinetic unknown"))
    grid = kinetic_grid(layout, id)
    centers = grid.radial_grid.r_centers
    densities = radial_values(density, centers)
    temperatures = radial_values(temperature, centers)
    for ir in 1:radial_cell_count(grid)
        if !(isfinite(densities[ir]) && densities[ir] >= 0)
            throw(ArgumentError("the density of the Maxwellian must be finite and not negative, " *
                                "it is $(densities[ir]) at radius $ir"))
        end
        if !(isfinite(temperatures[ir]) && temperatures[ir] > 0)
            throw(ArgumentError("the temperature of the Maxwellian must be finite and positive, " *
                                "it is $(temperatures[ir]) at radius $ir"))
        end
    end
    for ir in 1:radial_cell_count(grid)
        f = kinetic_view(u, layout, id, ir)
        _source_shape!(f, shape, grid, ir, temperatures[ir])
        f .*= densities[ir]
    end
    return u
end

"""
    RUNAWAY_SHAPES

The shapes of [`fill_runaway_distribution!`](@ref): `:forward`, `:xi_positive`, `:xi_negative`
and `:isotropic`, DREAM's `INIT_FORWARD`, `INIT_XI_POSITIVE`, `INIT_XI_NEGATIVE` and
`INIT_ISOTROPIC` of `f_re` (`src/Settings/Equations/f_re.cpp`, DREAM v26.12).
"""
const RUNAWAY_SHAPES = (:forward, :xi_positive, :xi_negative, :isotropic)

"""
    fill_runaway_distribution!(u, layout, unknown, density; shape=:forward, electric_field=nothing)

Fill the kinetic unknown `unknown` of the state `u` with the electrons of the density `density`
[m⁻³], a profile in any form of [`radial_values`](@ref) on the cell centres, all in the first
momentum cell of its grid, so that their moment [`density`](@ref) on the grid equals the profile.
These are DREAM's starts of `f_re` from `n_re` (`src/Settings/Equations/f_re.cpp:162-225`,
DREAM v26.12). A shape of one pitch cell puts the value ``n V' / (\\mathcal{V}'_{1j} \\Delta p_1
\\Delta\\xi_j)`` in the cell ``(1, j)``, with the spatial Jacobian ``V'`` of the radius and the
phase-space Jacobian ``\\mathcal{V}'`` of the cell; the isotropic shape puts
``n V' / (\\Delta\\xi_\\mathrm{grid} \\mathcal{V}'_{1j} \\Delta p_1)`` in every pitch cell ``j``, with the
pitch range ``\\Delta\\xi_\\mathrm{grid}`` of the grid, 2 on DREAM's grids from −1 to 1:

- `shape = :xi_positive`: the last pitch cell, at the largest `ξ` of the grid (`INIT_XI_POSITIVE`);
- `:xi_negative`: the first pitch cell, at the smallest `ξ` (`INIT_XI_NEGATIVE`);
- `:forward`: the last pitch cell where the field `electric_field` [V/m] (a profile as
  `density`, of which only the sign counts) is not negative, the first where it is
  (`INIT_FORWARD`, DREAM's default);
- `:isotropic`: every pitch cell, with `f 𝒱'` uniform in `ξ` (`INIT_ISOTROPIC`).

DREAM's analytic avalanche distribution (`INIT_AVALANCHE`) is not one of the shapes. The other
cells of `unknown` are set to zero. Returns `u`.

Throws an `ArgumentError` for an unknown that is not kinetic, another `shape`, `:forward`
without a field, a density that is negative or not finite, or a field that is not finite, and a
`DimensionMismatch` for a profile with another number of values than radii; these leave `u` as
it was.
"""
function fill_runaway_distribution!(
        u::AbstractVector, layout::UnknownLayout, unknown::Symbol,
        density; shape::Symbol = :forward, electric_field = nothing)
    shape in RUNAWAY_SHAPES ||
        throw(ArgumentError("shape must be one of $(join(RUNAWAY_SHAPES, ", ")), not $shape"))
    shape === :forward && electric_field === nothing &&
        throw(ArgumentError("shape = :forward needs the electric field"))
    id = unknown_id(layout, unknown)
    layout.kinds[id] === :kinetic ||
        throw(ArgumentError("$unknown is not a kinetic unknown"))
    grid = kinetic_grid(layout, id)
    centers = grid.radial_grid.r_centers
    densities = radial_values(density, centers)
    fields = electric_field === nothing ? nothing : radial_values(electric_field, centers)
    for ir in 1:radial_cell_count(grid)
        if !(isfinite(densities[ir]) && densities[ir] >= 0)
            throw(ArgumentError("the density of the runaways must be finite and not negative, " *
                                "it is $(densities[ir]) at radius $ir"))
        end
        if fields !== nothing && !isfinite(fields[ir])
            throw(ArgumentError("the electric field must be finite, it is $(fields[ir]) at radius $ir"))
        end
    end
    for ir in 1:radial_cell_count(grid)
        f = kinetic_view(u, layout, id, ir)
        f .= 0
        m = momentum_grid(grid, ir)
        V = phase_space_jacobian(grid, ir)
        nxi = pitch_cell_count(m)
        pitches = if shape === :isotropic
            1:nxi
        elseif shape === :xi_negative || (shape === :forward && fields[ir] < 0)
            1:1
        else
            nxi:nxi
        end
        spatial = grid.radial_grid.spatial_jacobian[ir]
        # the pitch range of the grid, 2 on a grid from −1 to 1
        span = last(m.xi_faces) - first(m.xi_faces)
        for j in pitches
            # n V' / (Δξ_grid 𝒱' Δp) spread over ξ, Δξ_grid = 2 on a full pitch grid, or
            # n V' / (𝒱' Δp Δξ) in one cell
            # (f_re.cpp:191, 222, DREAM v26.12)
            f[1, j] = if shape === :isotropic
                densities[ir] * spatial / (span * V[1, j] * m.p_widths[1])
            else
                densities[ir] * spatial / (V[1, j] * m.p_widths[1] * m.xi_widths[j])
            end
        end
    end
    return u
end

"""
    mass_matrix(system)

Mass matrix `M`, constant: 1 in the rows with a time derivative, in the column of the
unknown whose derivative the row holds, and nothing in the algebraic rows. A `Diagonal`
when every row holds the derivative of its own unknown, a sparse matrix otherwise
(`TimeDerivative(of)`).
"""
function mass_matrix(system::EquationSystem)
    n = length(system.mass)
    all(i -> system.mass_columns[i] == i, 1:n) && return Diagonal(system.mass)
    rows = findall(!iszero, system.mass)
    return sparse(rows, system.mass_columns[rows], system.mass[rows], n, n)
end

"""
    jacobian_sparsity(system)

Structural pattern of the stored Jacobian: the diagonal and the implicit `:sparse` terms.
"""
jacobian_sparsity(system::EquationSystem) = system.pattern

"""
    jacobian_prototype(system)

A new sparse matrix with the structure of [`jacobian_sparsity`](@ref), to be filled by
[`jacobian!`](@ref).
"""
jacobian_prototype(system::EquationSystem) = copy(system.prototype)

"""
    jacobian_colors(system)

Number of colors of the stored Jacobian's column coloring: the number of directional
derivatives (dual-number passes over the sparse terms) one [`jacobian!`](@ref) costs. The
terms that assemble their own block do not count.
"""
jacobian_colors(system::EquationSystem) = length(column_groups(system.preparation))

"""
    jacobian!(J, system::EquationSystem, u, t)

Values of the stored Jacobian `∂rhs/∂u` of the implicit `:sparse` terms at `(u, t)`, with
the time `t` [s], into `J` (from [`jacobian_prototype`](@ref)), by colored forward-mode AD
and by the entries of the terms that assemble their own block ([`jacobian_assembly`](@ref));
for terms with an approximate Jacobian ([`jacobian_kind`](@ref)) their stored block, not the
derivative. Matrix-free and explicit terms are not included.
"""
function jacobian!(J::SparseMatrixCSC, system::EquationSystem, u::AbstractVector, t)
    system.time[] = t
    if isempty(system.direct_terms) && isempty(system.column_terms)
        DI.jacobian!(
            system.sparse_rhs!, system.buffer, J, system.preparation, system.backend, u)
        return J
    end
    automatic = system.automatic_jacobian
    DI.jacobian!(
        system.sparse_rhs!, system.buffer, automatic, system.preparation, system.backend, u)
    _merge_jacobian!(J, automatic, system.automatic_positions)
    _add_jacobians!(J, system.direct_terms, u, system.layout, t)
    _add_plasma_columns!(J, system.column_terms, u, system.layout, t)
    return J
end

"""
    jacobian_operator(J, system::EquationSystem, u, t)

`∂rhs/∂u` at `(u, t)`, with the time `t` [s], as a linear operator: the stored matrix `J`
(from [`jacobian!`](@ref) at the same point) plus the products of the implicit matrix-free
terms and the corrections of the terms with an approximate stored block
([`jacobian_correction_product!`](@ref)), so the operator is the exact Jacobian whatever the
stored blocks hold. `u` is referenced, not copied. The products go through a buffer owned by
the system, shared by all operators of the same system, so they must not be applied
concurrently. The Newton-Krylov solver [`GMRES`](@ref) builds its own operator.
"""
function jacobian_operator(J::SparseMatrixCSC{T}, system::EquationSystem, u::AbstractVector, t) where {T}
    stored = LinearOperator(J)
    isempty(system.matrix_free_terms) && isempty(system.correction_terms) && return stored
    n = length(system.layout)
    product = system.product
    function matrix_free!(result, v, a, b)
        fill!(product, zero(T))
        _add_products!(product, system.matrix_free_terms, u, v, system.layout, t)
        _add_corrections!(product, system.correction_terms, u, v, system.layout, t)
        if iszero(b)
            result .= a .* product
        else
            result .= a .* product .+ b .* result
        end
        return result
    end
    return stored +
           LinearOperator{T, Vector{T}}(n, n, false, false, matrix_free!, nothing, nothing)
end

"""
    residual_scales(system)

Scale of every row of the residual: `scale/time_scale` for rows with a time derivative,
with `time_scale` [s], and `scale` for algebraic rows. `scale` is the scale of the equation
when it names one, else the reference scale of the unknown whose time derivative the row
holds, else that of the row's unknown. Dividing the residual by these makes all rows of
order one. The Newton iteration of [`NewtonSolver`](@ref) does not use them: it weights
differential rows by `dt/scale` (on a kinetic unknown with the larger of the scale and the
entry at the start of the step), since round-off in `(u - u_old)/dt` at a short step would
exceed a tolerance scaled by a fixed `time_scale`.
"""
function residual_scales(system::EquationSystem)
    scales = system.row_scales
    return [system.mass[i] == 0 ? scales[i] : scales[i] / system.time_scale
            for i in eachindex(scales)]
end

"""
    tolerance(system, name; kind=:newton)

[`Tolerance`](@ref) of the unknown `name` for Newton convergence (`kind = :newton`) or
time-step error control (`kind = :time_step`); by default `relative = 1e-10` and
`absolute = 1e-10` times the unknown's reference scale. A radial unknown that declares
groups of its components ([`component_groups`](@ref), the ion densities, also of a single
species) takes `group = 1e-10` and `absolute = 1e-20` times its scale for the Newton
iteration: each species is converged relative to its own density, and the absolute part
only covers a species absent at a radius.
"""
function tolerance(system::EquationSystem, name::Symbol; kind::Symbol = :newton)
    settings = if kind === :newton
        system.newton_tolerances
    elseif kind === :time_step
        system.time_step_tolerances
    else
        throw(ArgumentError("kind must be :newton or :time_step"))
    end
    haskey(settings, name) && return settings[name]
    u = unknown(system.layout, name)
    kind === :newton && _grouped(u) &&
        return Tolerance(1e-20 * u.scale, 1e-10; group = 1e-10)
    return Tolerance(1e-10 * u.scale, 1e-10)
end

"""
    ode_function(system::EquationSystem)

SciML `ODEFunction` of the system, for OrdinaryDiffEq and NonlinearSolve. Defined by the
package extension `Runes2PSciMLBaseExt`, which loads with SciMLBase (`using SciMLBase`).
"""
function ode_function end

# A bare operator that a FokkerPlanckTerm with a plasma source owns holds the coefficients
# of the last rebuild of that term, which belong to another plasma when an interface, a
# boundary flux or a conductivity model reads them before the term is evaluated at the new
# time. Such a term takes the Fokker-Planck term, which rebuilds at the evaluation. The
# rebuild also fixes what the term that owns the operator may share:
# - one term rebuilds an operator: two would each keep their own key on shared arrays, and
#   the coefficients of the last rebuild would pass for those of the other;
# - the rebuild clears the radial coefficients, so radial transport needs an operator and
#   a term of its own;
# - a field-particle term on the same unknown restores the momentum that the e-e part of
#   the Fokker-Planck term takes, which needs the same collision settings.
function _check_prescribed_operators(equations)
    prescribed = FokkerPlanckTerm[]
    for equation in equations, term in equation.terms

        if term isa FokkerPlanckTerm && has_plasma_source(term)
            push!(prescribed, term)
        end
    end
    isempty(prescribed) && return nothing
    for equation in equations, term in equation.terms, source in _coefficient_sources(term)
        if source isa AdvectionDiffusion && any(p -> p.operator === source, prescribed)
            throw(ArgumentError("a $(nameof(typeof(term))) of $(equation.unknown) reads the bare operator of a " *
                                "FokkerPlanckTerm with a plasma source, whose coefficients belong to the plasma of " *
                                "its last rebuild: give it the Fokker-Planck term in place of its operator"))
        end
    end
    for (k, term) in enumerate(prescribed)
        if any(other -> other.operator === term.operator, @view prescribed[(k + 1):end])
            throw(ArgumentError("two Fokker-Planck terms with a plasma source rebuild the same operator of " *
                                "$(term.unknown): give each term an operator of its own"))
        end
        op = term.operator
        if any(!iszero, op.advection_r) || any(!iszero, op.diffusion_r_r)
            throw(ArgumentError("the operator of the Fokker-Planck term of $(term.unknown) with a plasma source " *
                                "holds radial transport, which its rebuild clears: give the radial transport an " *
                                "operator and a FokkerPlanckTerm of its own"))
        end
    end
    for equation in equations, term in equation.terms

        term isa FieldParticleTerm && has_plasma_source(term) || continue
        for owner in prescribed
            if owner.unknown === term.unknown && owner.settings != term.settings
                throw(ArgumentError("the field-particle term of $(term.unknown) has other collision settings than " *
                                    "the Fokker-Planck term of that unknown, so the field-particle part does not " *
                                    "restore the momentum of its electron-electron part: give both the same settings"))
            end
        end
    end
    return nothing
end

# Where a term of the cold bulk takes its temperature from: `(:unknown, name)` for an
# unknown of the system, `(:fixed,)` for a prescribed or frozen value, `nothing` for a
# term that reads no temperature of the bulk. Other terms, such as a Maxwellian source at a
# temperature of its own, are not part of the bulk.
_temperature_source(term) = nothing
_temperature_source(term::FieldParticleTerm) = _source_temperature(term.plasma)
# a Fokker-Planck term without a plasma whose operator has no collision coefficients (radial
# transport alone, the layout the rebuilt terms ask for) reads no temperature
function _temperature_source(term::FokkerPlanckTerm)
    if term.plasma === nothing && term.operator.coefficient_source[] === nothing
        return nothing
    else
        return _source_temperature(term.plasma)
    end
end
_temperature_source(term::ConductivityTerm) = _source_temperature(term.model.plasma)
_temperature_source(term::ParticleSourceTerm) = _limit_temperature(term.temperature)
_temperature_source(term::HeatTransportTerm) = (:unknown, term.temperature)
_temperature_source(term::IonEnergyExchangeTerm) = (:unknown, term.temperature)
_temperature_source(term::RunawayFluidEnergyTransferTerm) = (:unknown, term.temperature)
_temperature_source(term::KineticEnergyLossTerm) = _temperature_source(term.source)
_temperature_source(term::RadiatedPowerTerm) = (:unknown, term.temperature)
_temperature_source(term::IonRateTerm) = (:unknown, term.temperature)
_temperature_source(term::ExternalAvalancheTerm) = (:unknown, term.temperature)
_temperature_source(term::SecondaryHeatingTerm) = (:unknown, term.temperature)
# the threshold of a kinetic ionization reads the temperature of its region
function _temperature_source(term::KineticIonizationTerm)
    term.envelopes === nothing ? nothing : _region_temperature(term.envelopes.region.limit)
end
function _temperature_source(term::Union{
        DensityMomentTerm, CurrentMomentTerm, EnergyMomentTerm})
    term.envelopes === nothing ? nothing : _region_temperature(term.envelopes.region.limit)
end
_source_temperature(::Union{Nothing, PlasmaSource}) = (:fixed,)
_source_temperature(source::PlasmaFromUnknowns) = (:unknown, source.temperature)
function _limit_temperature(temperature)
    temperature isa Symbol ? (:unknown, temperature) : (:fixed,)
end
_region_temperature(limit::ThermalMomentum) = _limit_temperature(limit.temperature)
_region_temperature(limit) = nothing      # a limit in momentum reads no temperature

# the temperature unknown that the terms of the cold bulk read, or nothing
function _bulk_temperature_unknown(equations)
    names = Set{Symbol}()
    for equation in equations, term in equation.terms

        source = _temperature_source(term)
        if source !== nothing && first(source) === :unknown
            push!(names, last(source))
        end
    end
    if length(names) > 1
        throw(ArgumentError("the terms of the cold bulk read the temperature from the unknowns " *
                            "$(join(sort!(collect(names)), " and ")): give them one temperature"))
    end
    return isempty(names) ? nothing : only(names)
end

# the kind of the plasma of a term, for the pairs whose coefficients must agree
_plasma_kind(::Nothing) = (:frozen,)
_plasma_kind(::PrescribedPlasma) = (:prescribed,)
function _plasma_kind(source::PlasmaFromUnknowns)
    (:unknowns, source.temperature, source.density, source.ions)
end

# the plasma source of a term whose coefficients can follow the unknowns, or nothing
_plasma_source(term) = nothing
_plasma_source(term::Union{FokkerPlanckTerm, FieldParticleTerm}) = term.plasma
_plasma_source(term::ConductivityTerm) = term.model.plasma

"""
    temperature_floors(system)

The floor [eV] of every temperature unknown that a [`PlasmaFromUnknowns`](@ref) of the
system reads, as pairs `name => floor`, with the largest floor where several sources read
one unknown. The Newton iteration takes each as the lower limit of that unknown.
"""
function temperature_floors(equations::AbstractVector)
    floors = Dict{Symbol, Float64}()
    for equation in equations, term in equation.terms

        source = _plasma_source(term)
        source isa PlasmaFromUnknowns || continue
        name = source.temperature
        floors[name] = max(get(floors, name, -Inf), source.temperature_floor)
    end
    return sort!(collect(floors); by = first)
end
temperature_floors(system::EquationSystem) = temperature_floors(system.equations)

"""
    fluid_temperature_floors(system)

The temperature unknowns that only the fluid terms read (no [`PlasmaFromUnknowns`](@ref)
gives them a floor), as pairs `name => floor` with the default floor of
`PlasmaFromUnknowns`, 0.5 eV ([`DEFAULT_TEMPERATURE_FLOOR`](@ref)). The Newton iteration
takes each as the lower limit of an unknown that declares none of its own: at and below
zero the ADAS coefficients vanish, so the radiation would switch off, and
the Rechester-Rosenbluth transport has no thermal speed. An unknown with a `LowerLimit` of
its own keeps it, so a comparison that follows DREAM below 0.5 eV can set a lower one.
`SecondaryHeatingTerm` is in the list as well: its temperature is that of the cold
electrons it heats, though it enters no coefficient of the term.
"""
function fluid_temperature_floors(equations::AbstractVector)
    floored = Set(first.(temperature_floors(equations)))
    names = Set{Symbol}()
    for equation in equations, term in equation.terms
        #! format: off
        term isa Union{IonRateTerm,RadiatedPowerTerm,HeatTransportTerm,IonEnergyExchangeTerm,
                       RunawayFluidEnergyTransferTerm,SecondaryHeatingTerm,ExternalAvalancheTerm} || continue
        #! format: on
        if !(term.temperature in floored)
            push!(names, term.temperature)
        end
    end
    return sort!([name => DEFAULT_TEMPERATURE_FLOOR for name in names]; by = first)
end
function fluid_temperature_floors(system::EquationSystem)
    fluid_temperature_floors(system.equations)
end

# Terms that must agree take their plasma from the same source and in the same treatment,
# explicit with explicit and implicit with implicit where both exist:
# - one temperature for the terms of the cold bulk: all read the unknown when one does;
# - the Fokker-Planck and the field-particle term of one unknown: the same kind of plasma,
#   and lagged with lagged when it follows the unknowns, since the field-particle term is
#   lagged only;
# - a corrected conductivity that follows the temperature (implicit) with an implicit
#   Fokker-Planck term only.
function _check_plasma_pairings(equations)
    temperature = _bulk_temperature_unknown(equations)
    if temperature !== nothing
        for equation in equations, term in equation.terms

            if _temperature_source(term) == (:fixed,)
                throw(ArgumentError("a $(nameof(typeof(term))) in the equation of $(equation.unknown) takes a " *
                                    "prescribed or fixed temperature, while other terms of the cold bulk read the " *
                                    "unknown $temperature: give it the temperature of that unknown " *
                                    "(PlasmaFromUnknowns, or the name of the unknown)"))
            end
        end
    end
    fokker_planck = FokkerPlanckTerm[]
    for equation in equations, term in equation.terms

        if term isa FokkerPlanckTerm
            push!(fokker_planck, term)
        end
    end
    for equation in equations, term in equation.terms

        term isa FieldParticleTerm || continue
        for owner in fokker_planck
            owner.unknown === term.unknown || continue
            if _plasma_kind(owner.plasma) != _plasma_kind(term.plasma)
                throw(ArgumentError("the field-particle term of $(term.unknown) and the Fokker-Planck term of that " *
                                    "unknown take their plasma from different sources, so the field-particle part " *
                                    "does not restore the momentum of the electron-electron part: give both the " *
                                    "same plasma"))
            end
            if is_state_dependent(owner.plasma) && !_is_lagged(owner)
                throw(ArgumentError("the field-particle term of $(term.unknown) follows the plasma of the unknowns " *
                                    "lagged and the Fokker-Planck term of that unknown implicitly, so the " *
                                    "field-particle part misses the change of the electron-electron part within a " *
                                    "step: use lagged = :all for the Fokker-Planck term"))
            end
        end
    end
    # the moments of the hot region of one temperature unknown count the same electrons: the
    # density, the current and the energy of the hot electrons. The side may differ, since
    # the regions above and below a threshold complement each other.
    # The kinetic ionization of the split counts the hot electrons of its region as well
    # (n_cold = n_M (1 − f_>)), and the sinks charged to the total energy those of W_hot.
    regions = MomentumRegion[]
    for equation in equations, term in equation.terms

        if term isa Union{DensityMomentTerm, CurrentMomentTerm,
               EnergyMomentTerm, KineticIonizationTerm,
               KineticEnergyLossTerm} && term.envelopes !== nothing &&
           term.envelopes.region.limit isa ThermalMomentum{Symbol}
            push!(regions, term.envelopes.region)
        end
    end
    for (k, a) in enumerate(regions), b in regions[(k + 1):end]

        a.limit.temperature === b.limit.temperature || continue
        if (a.limit.factor, a.envelope, a.smooth_width) !=
           (b.limit.factor, b.envelope, b.smooth_width)
            throw(ArgumentError("two moments over the hot region of $(a.limit.temperature) take different thresholds " *
                                "or envelopes (factor $(a.limit.factor) and $(b.limit.factor)), so they count different " *
                                "electrons as hot: give them one region"))
        end
    end
    _check_heating_regions(equations)
    # the friction of bound_friction = :ionization_split charges f for the ionization that the
    # kinetic ionization of the system counts: the same threshold, and the heating by the
    # secondaries gives the cold electrons the moment that f pays
    ionizations = KineticIonizationTerm[]
    heatings = SecondaryHeatingTerm[]
    for equation in equations, term in equation.terms

        if term isa KineticIonizationTerm
            push!(ionizations, term)
        end
        if term isa SecondaryHeatingTerm
            push!(heatings, term)
        end
    end
    for owner in fokker_planck
        settings = owner.settings
        settings.bound_friction === :ionization_split || continue
        paired = [k for k in ionizations if k.kinetic === owner.unknown]
        if isempty(paired)
            throw(ArgumentError("the Fokker-Planck term of $(owner.unknown) takes bound_friction = :ionization_split, " *
                                "which charges f for the ionization that a KineticIonizationTerm of $(owner.unknown) " *
                                "counts, and the system has none: add the kinetic ionization or take " *
                                "bound_friction = :bethe"))
        end
        for k in paired
            region = k.envelopes === nothing ? nothing : k.envelopes.region
            factor = if region === nothing
                0.0
            elseif region.limit isa ThermalMomentum{Symbol}
                region.limit.factor
            else
                throw(ArgumentError("bound_friction = :ionization_split takes the threshold of the kinetic " *
                                    "ionization of $(owner.unknown) as a factor of the thermal momentum of the " *
                                    "temperature unknown (ThermalMomentum with the name of the unknown)"))
            end
            if factor != settings.ionization_threshold
                throw(ArgumentError("the kinetic ionization of $(owner.unknown) has its threshold at $factor thermal " *
                                    "momenta and the friction of bound_friction = :ionization_split at " *
                                    "$(settings.ionization_threshold) (ionization_threshold of CollisionSettings), so f " *
                                    "pays for other ionizations than it causes: give both the same factor"))
            end
            if k.ionization_cross_section_form !== settings.ionization_cross_section_form
                throw(ArgumentError("the kinetic ionization of $(owner.unknown) takes the cross sections of the form " *
                                    ":$(k.ionization_cross_section_form) and the friction of bound_friction = :ionization_split " *
                                    "the form :$(settings.ionization_cross_section_form), so f pays for other " *
                                    "ionizations than it causes: give both the same form"))
            end
            # where the system books the sinks of f, the energy of the secondaries that f pays
            # goes to the cold electrons only through the heating by secondaries
            books_sinks = false
            for equation in equations, term in equation.terms

                if term isa KineticEnergyLossTerm && term.source === owner &&
                   term.part === :sinks
                    books_sinks = true
                    break
                end
            end
            if books_sinks && !any(heating -> heating.kinetic_ionization === k, heatings)
                # the region comes first: the heating that the message below asks for is
                # refused under a total energy whose moment takes another region
                for entry in _total_energy_rows(equations)
                    _check_ionization_region(entry, k, true)
                end
                throw(ArgumentError("the Fokker-Planck term of $(owner.unknown) takes bound_friction = " *
                                    ":ionization_split and its sinks leave the electrons (KineticEnergyLossTerm with " *
                                    "part = :sinks), and the system has no SecondaryHeatingTerm of its kinetic " *
                                    "ionization: the energy of the secondaries, which join the cold electrons through " *
                                    "the closure, would be lost. Add SecondaryHeatingTerm(kinetic_ionization) to the " *
                                    "row of the temperature"))
            end
            widths = merge(SECONDARY_SPECTRUM_WIDTHS, settings.secondary_widths)
            for heating in heatings
                heating.kinetic_ionization === k || continue
                if heating.cut === :threshold
                    throw(ArgumentError("the heating by secondaries of the kinetic ionization of $(owner.unknown) takes " *
                                        "cut = :threshold, while the friction of bound_friction = :ionization_split " *
                                        "takes the mean over every secondary from f: take cut = :none, or cut = " *
                                        ":knockon next to a knock-on term of $(owner.unknown)"))
                end
                if heating.spectrum !== settings.secondary_spectrum
                    throw(ArgumentError("the heating by secondaries takes the spectrum :$(heating.spectrum) and the " *
                                        "friction of bound_friction = :ionization_split the spectrum " *
                                        ":$(settings.secondary_spectrum): give both the same"))
                end
                if heating.spectrum !== :beb
                    width_pairs = zip(k.composition.names, heating.widths)
                    widths_agree = all(
                        ((name, width),) -> get(widths, atomic_element(name), NaN) == width,
                        width_pairs)
                    if !widths_agree
                        throw(ArgumentError("the heating by secondaries and the friction of bound_friction = " *
                                            ":ionization_split take different widths of the secondary spectrum: give " *
                                            "SecondaryHeatingTerm the secondary_widths of the CollisionSettings"))
                    end
                end
            end
        end
    end
    # a knock-on term of the primaries of a kinetic ionization on the bound electrons puts the
    # secondaries above its cutoff into f. The heating by secondaries then takes only those
    # below the cutoff (cut = :knockon), from such a term: the cuts :none and :threshold would
    # count energy above the cutoff twice. The target :total_electron_density counts the bound
    # electrons, a target of FREE_ELECTRON_UNKNOWNS the free electrons only.
    knockons = KnockOnTerm[]
    for equation in equations, term in equation.terms

        if term isa KnockOnTerm
            push!(knockons, term)
        end
    end
    for heating in heatings
        kinetic = heating.kinetic_ionization.kinetic
        on_bound = KnockOnTerm[]
        for term in knockons
            if term.primary === kinetic && term.target_density === :total_electron_density
                push!(on_bound, term)
            end
        end
        if heating.cut === :knockon
            named = heating.knockon_term
            if !any(term -> term === named, knockons)
                throw(ArgumentError("the heating by secondaries of the kinetic ionization of $kinetic takes cut = " *
                                    ":knockon with a knock-on term that is not in the system: give it a KnockOnTerm " *
                                    "of the system"))
            end
            if named.primary !== kinetic
                throw(ArgumentError("the heating by secondaries of the kinetic ionization of $kinetic takes cut = " *
                                    ":knockon with the knock-on term of the primary $(named.primary): give it a " *
                                    "knock-on term of the primary $kinetic"))
            end
            if named.target_density isa Symbol &&
               named.target_density in FREE_ELECTRON_UNKNOWNS
                throw(ArgumentError("the heating by secondaries of the kinetic ionization of $kinetic takes cut = " *
                                    ":knockon with a knock-on term on $(named.target_density), which counts free " *
                                    "electrons only: no term puts the secondaries above its cutoff into a " *
                                    "distribution. Give it a knock-on term on :total_electron_density"))
            end
            if !isempty(on_bound) && !any(term -> term === named, on_bound)
                throw(ArgumentError("the heating by secondaries of the kinetic ionization of $kinetic takes cut = " *
                                    ":knockon with a knock-on term of $kinetic that is not on :total_electron_density, " *
                                    "next to one that is: give it the knock-on term on :total_electron_density"))
            end
        elseif !isempty(on_bound)
            if heating.cut === :none
                throw(ArgumentError("the heating by secondaries of the kinetic ionization of $kinetic takes cut = " *
                                    ":none next to a knock-on term of $kinetic on the bound electrons, which puts " *
                                    "the secondaries above its cutoff into a distribution: their energy would be " *
                                    "counted twice. Take cut = :knockon, knockon_term = that term"))
            end
            throw(ArgumentError("the heating by secondaries of the kinetic ionization of $kinetic takes cut = " *
                                ":$(heating.cut) next to a knock-on term of $kinetic on the bound electrons, which " *
                                "puts the secondaries above its cutoff into a distribution: part of their energy " *
                                "would count twice. Take cut = :knockon, knockon_term = that term"))
        end
    end
    # a term that reads the coefficients of a Fokker-Planck term or an interface of the system
    # takes that term itself, not a copy with other coefficients. The energy terms take
    # the term of the system always. A boundary flux or an interface takes it when its plasma
    # reads unknowns: a copy is never prepared for the step, so with lagged ions it reads the
    # charge states of the iterate without their columns, and with lagged = :all it keeps the
    # coefficients of its construction, and the flux through it is wrong without a refusal.
    # A copy with a prescribed plasma rebuilds at its evaluation and stays allowed (the
    # operator of a conductivity model is one), and a bare operator is prescribed data
    # (_check_prescribed_operators).
    terms_of_system = collect(Iterators.flatten(equation.terms for equation in equations))
    for equation in equations, term in equation.terms
        #! format: off
        sources = if term isa Union{KineticEnergyLossTerm, KineticEnergyChangeTerm}
            (term.source,)
        elseif term isa InterfaceRowTerm
            (term.interface,)
        else
            filter(s -> s isa FokkerPlanckTerm && is_state_dependent(s.plasma), _coefficient_sources(term))
        end
        #! format: on
        for source in sources
            if !any(other -> other === source, terms_of_system)
                throw(ArgumentError("a $(nameof(typeof(term))) in the equation of $(equation.unknown) reads a " *
                                    "$(nameof(typeof(source))) that is not a term of the system: give it the term of the system"))
            end
        end
    end
    # the energy exchange with the ions conserves energy only with both of its sides
    exchanges = IonEnergyExchangeTerm[]
    for equation in equations, term in equation.terms

        if term isa IonEnergyExchangeTerm
            push!(exchanges, term)
        end
    end
    for term in exchanges
        other = term.side === :ions ? :electrons : :ions
        if !any(
            t -> t.side === other && t.ion_energy === term.ion_energy &&
                 t.temperature === term.temperature &&
                 t.density === term.density && t.ions === term.ions &&
                 _plasma_kind(t.plasma) == _plasma_kind(term.plasma),
            exchanges)
            throw(ArgumentError("the energy exchange of the ions has its side :$(term.side) without the side :$other on " *
                                "the same unknowns, so it does not conserve energy: give the system both sides"))
        end
    end
    _check_ion_pairings(equations)
    _check_sink_regions(equations)
    _check_collision_work_counts(equations)
    _check_total_energy_rows(equations)
    lagged = [term for term in fokker_planck if _is_lagged(term)]
    isempty(lagged) && return nothing
    for equation in equations, term in equation.terms

        if term isa ConductivityTerm && term.model.kinetic !== :none &&
           is_state_dependent(term.model.plasma)
            throw(ArgumentError("the corrected conductivity in the equation of $(equation.unknown) follows the " *
                                "temperature implicitly and the Fokker-Planck term of $(first(lagged).unknown) " *
                                "lagged, so the correction and the current of the distribution belong to different " *
                                "temperatures: lag no more than the ions of the Fokker-Planck term"))
        end
    end
    return nothing
end

# the radial unknown of the ion densities that a term reads, `nothing` for prescribed ions,
# and :none for a term that reads no ions
_ions_read(term) = :none
function _ions_read(term::Union{FokkerPlanckTerm, FieldParticleTerm})
    if term.plasma isa PlasmaFromUnknowns
        return term.plasma.ions
    elseif term.plasma === nothing
        return _ions_read_operator(term)
    else
        return nothing
    end
end
# a term without a plasma source reads the ions of the plasma its operator was built from
function _ions_read_operator(term::FokkerPlanckTerm)
    term.operator.coefficient_source[] === nothing ? :none : nothing
end
_ions_read_operator(term) = :none
function _ions_read(term::ConductivityTerm)
    if term.model.plasma isa PlasmaFromUnknowns
        return term.model.plasma.ions
    elseif term.model.plasma === nothing
        return :none
    else
        return nothing
    end
end
function _ions_read(term::Union{RadiatedPowerTerm, IonEnergyExchangeTerm,
        RunawayFluidEnergyTransferTerm, ExternalAvalancheTerm})
    term.ions
end

# The terms of the ion charge states and the energies that read them: the split
# of the ionization with its kinetic part in the system and the temperature of its threshold,
# the same tables and extrapolation for the rates and the binding energy, the closure of the
# cold density next to a kinetic ionization, one source of ions where the system evolves them
# and one composition per ion unknown.
function _check_ion_pairings(equations)
    terms = collect(Iterators.flatten(equation.terms for equation in equations))
    rates = [term for term in terms if term isa IonRateTerm]
    radiations = [term for term in terms if term isa RadiatedPowerTerm]
    kinetics = [term for term in terms if term isa KineticIonizationTerm]
    for owner in [rates; radiations]
        k = owner.kinetic_ionization
        k === nothing && continue
        if !any(t -> t === k, kinetics)
            throw(ArgumentError("the $(nameof(typeof(owner))) splits the ionization with a KineticIonizationTerm that " *
                                "is not a term of the system, so the share of the electrons above its threshold is " *
                                "left out: give the system that term"))
        end
        if !(owner.ions === nothing || k.ions === owner.ions)
            throw(ArgumentError("the $(nameof(typeof(owner))) of the ion densities $(owner.ions) splits the ionization " *
                                "with a kinetic ionization of $(k.ions): give both the same ion unknown"))
        end
        if _temperature_source(k) != (:unknown, owner.temperature)
            throw(ArgumentError("the $(nameof(typeof(owner))) reads the temperature $(owner.temperature) and the " *
                                "threshold of its kinetic ionization another one, whose Jacobian columns it does not " *
                                "list: give both the same temperature unknown"))
        end
    end
    for rate in rates, radiation in radiations

        radiation.ions === rate.ions || continue
        if radiation.kinetic_ionization !== rate.kinetic_ionization
            throw(ArgumentError("the IonRateTerm and the RadiatedPowerTerm of the ion densities $(rate.ions) split the " *
                                "ionization differently (one with a kinetic part, the other with another or none), so " *
                                "the binding energy is charged at another rate than the rate equations take: give " *
                                "both the same kinetic_ionization keyword"))
        end
        if radiation.extrapolation !== rate.extrapolation
            throw(ArgumentError("the IonRateTerm and the RadiatedPowerTerm of the ion densities $(rate.ions) take the " *
                                "extrapolations :$(rate.extrapolation) and :$(radiation.extrapolation) of the ADAS " *
                                "tables: give both the same"))
        end
        for (s, name) in enumerate(rate.composition.names)
            index = findfirst(==(name), radiation.species_names)
            if !(index !== nothing &&
                 radiation.tables[index].scd.source == rate.tables[s].scd.source)
                throw(ArgumentError("the IonRateTerm and the RadiatedPowerTerm of the ion densities $(rate.ions) read " *
                                    "the ionization of $name from different ADF11 files: read both from one directory"))
            end
        end
    end
    closures = Set(term.unknown for term in terms if term isa WeightedSumTerm)
    for k in kinetics
        if !(k.ions in closures)
            throw(ArgumentError("the kinetic ionization of $(k.ions) raises the charge of the ions, and no closure of " *
                                "the cold density reads those ions, so no electron appears: add the " *
                                "population_equations of the composition"))
        end
    end
    # where the system evolves the charge states, every term that reads ions takes them from it
    #! format: off
    evolved = Set(term.ions for term in terms if term isa Union{IonRateTerm,KineticIonizationTerm,IonDiffusionTerm})
    #! format: on
    if !isempty(evolved)
        for term in terms
            read = _ions_read(term)
            read === :none && continue
            if !(read in evolved)
                ions_text = read === nothing ? "prescribed ions" : "the ions $read"
                throw(ArgumentError("a $(nameof(typeof(term))) reads " *
                                    ions_text *
                                    " while the system evolves the charge states of " *
                                    "$(join(sort!(collect(evolved)), " and ")): give it the ion unknown (the ions " *
                                    "keyword, or PlasmaFromUnknowns(...; ions))"))
            end
        end
    end
    compositions = Dict{Symbol, IonComposition}()
    for term in terms
        term isa Union{IonRateTerm, KineticIonizationTerm, IonDiffusionTerm} || continue
        known = get!(compositions, term.ions, term.composition)
        if !(known.names == term.composition.names &&
             known.nuclear_charges == term.composition.nuclear_charges)
            throw(ArgumentError("two terms of the ion unknown $(term.ions) take the species " *
                                "$(join(known.names, ", ")) and $(join(term.composition.names, ", ")): give them one " *
                                "composition in one order"))
        end
    end
    for term in terms
        term isa SecondaryHeatingTerm || continue
        if !(_temperature_source(term.kinetic_ionization) in
             (nothing, (:unknown, term.temperature)))
            throw(ArgumentError("the heating by secondaries reads the temperature $(term.temperature) and the threshold " *
                                "of its kinetic ionization another one: give both the same temperature unknown"))
        end
    end
    return nothing
end

# A sinks term charged to the total energy holds the hot region of W_hot: without a region it
# charges the bulk as well, whose radiation the cold electrons pay through RadiatedPowerTerm.
# The regions themselves are compared with the other moments.
function _check_sink_regions(equations)
    terms = collect(Iterators.flatten(equation.terms for equation in equations))
    for sinks in terms
        sinks isa KineticEnergyLossTerm && sinks.part === :sinks &&
        sinks.envelopes === nothing || continue
        if any(
            term -> term isa EnergyMomentTerm && term.kinetic === sinks.kinetic &&
                    term.envelopes !== nothing &&
                    term.envelopes.region.limit isa ThermalMomentum,
            terms)
            throw(ArgumentError("the sinks of $(sinks.kinetic) are charged without a region while the energy of its " *
                                "hot electrons is a moment over a thermal threshold, so the sinks of the bulk are " *
                                "charged as well: give KineticEnergyLossTerm the region of the energy moment"))
        end
    end
    return nothing
end

# whether a Fokker-Planck term holds collisions, whose flux through p_max and sinks move energy
function _has_collisions(term::FokkerPlanckTerm)
    term.plasma !== nothing || term.operator.coefficient_source[] !== nothing
end
# whether its collisions have sinks: radiation or the friction on bound electrons, which the
# partially screened frequencies hold and the non-screened ones as well, since their target
# density counts the bound electrons
function _has_sinks(term::FokkerPlanckTerm)
    term.synchrotron || term.settings.bremsstrahlung === :stopping_power ||
        term.settings.screening in (:partial, :none)
end
# whether two regions count the same electrons: the same limit, side, envelope and width
function _same_limit(a::ThermalMomentum, b::ThermalMomentum)
    a.temperature == b.temperature && a.factor == b.factor
end
_same_limit(a, b) = a == b
function _same_region(a::MomentumRegion, b::MomentumRegion)
    _same_limit(a.limit, b.limit) && a.side === b.side && a.envelope === b.envelope &&
        a.smooth_width == b.smooth_width
end
_same_region(a, b) = a === nothing && b === nothing
_region_of(envelopes) = envelopes === nothing ? nothing : envelopes.region
# whether a term moves f in radius
function _moves_in_radius(term::FokkerPlanckTerm)
    any(!iszero, term.operator.diffusion_r_r) || any(!iszero, term.operator.advection_r)
end
# Whether the operator of a term holds coefficients that change the energy of f: those of
# the flux in p (advection, diffusion and the p-ξ cross diffusion of that flux) and the
# fluxes through p_min and p = 0 that its boundaries take. The energy of a cell depends on p
# alone, so the pitch fluxes, the ξ-p cross term among them, move no energy. The
# coefficients of a unit field (`unit_field_advection_p`) are left out: the work of the
# field is E j_hot in the row, and its flux through p_max needs the boundary term of the row
# (_check_total_energy_rows).
function _moves_in_energy(term::FokkerPlanckTerm)
    op = term.operator
    any(!iszero, op.advection_p) && return true
    any(!iszero, op.diffusion_p_p) && return true
    any(!iszero, op.diffusion_p_xi) && return true
    if op.p_lower_boundary === :prescribed && any(!iszero, op.p_flux_at_lower_boundary)
        return true
    end
    return op.p_zero_boundary === :outflow && any(!iszero, op.advection_p_times_p2_at_zero)
end

# The energy of the knock-ons that the Rosenbluth-Putvinski source `source` of the distribution
# `d` creates, in the terms `listed` of the row of `temperature` that holds the time derivative
# of `total`: one KineticEnergyChangeTerm of this very source, with a positive coefficient and
# without a region, since every knock-on is in W_tot. The term creates the energy of the
# knock-ons in the system, a choice of this package: the primaries, the fluid runaways above
# the grid, have no energy unknown, so no population pays it. The alternative that it rejects
# charges that energy to the cold electrons, as a row without the term would.
function _check_knockon_energy(source, listed, temperature, total, d)
    changes = [t for t in listed if t isa KineticEnergyChangeTerm && t.source === source]
    if isempty(changes)
        throw(ArgumentError("the row of $temperature holds the time derivative of the total energy $total, and " *
                            "the knock-ons of the fluid runaways above the grid of $d bring their energy into " *
                            "$total without a term of the row, so the cold electrons would pay it: add " *
                            "KineticEnergyChangeTerm(source) of this RosenbluthPutvinskiSourceTerm to the row"))
    end
    if length(changes) > 1
        throw(ArgumentError("the row of $temperature holds the time derivative of the total energy $total, and " *
                            "it holds $(length(changes)) energy terms of the Rosenbluth-Putvinski source of $d, " *
                            "which count the energy of its knock-ons more than once: keep one"))
    end
    change = only(changes)
    if !(change.coefficient > 0)
        throw(ArgumentError("the row of $temperature holds the time derivative of the total energy $total, and " *
                            "the energy term of the Rosenbluth-Putvinski source of $d has the coefficient " *
                            "$(change.coefficient), which does not add the energy of the knock-ons to the total: " *
                            "give it a positive coefficient"))
    end
    if change.region !== nothing
        throw(ArgumentError("the row of $temperature holds the time derivative of the total energy $total, and " *
                            "the energy term of the Rosenbluth-Putvinski source of $d takes a region, but every " *
                            "knock-on of the source is in $total: give it no region"))
    end
    return nothing
end

# the EnergyMomentTerm of the distribution `d` in the algebraic equations `closures` of W_tot
function _energy_moment(closures, d)
    for e in closures, t in e.terms

        if t isa EnergyMomentTerm && t.kinetic === d
            return t
        end
    end
    return nothing
end

# whether the terms `listed` hold a KineticEnergyChangeTerm of the term `source`
function _has_energy_change(listed, source)
    any(t -> t isa KineticEnergyChangeTerm && t.source === source, listed)
end

# The energy that the radial transport of the Fokker-Planck term `term` of the distribution
# `d` moves, in the terms `listed` of the row of `temperature` that holds the time derivative
# of `total`: one KineticEnergyChangeTerm of this very term, with a positive coefficient and
# without a region, so that the row holds the change of the energy of all of f that the
# transport makes. The term takes the whole grid, a choice of this package: with a closed
# edge it conserves the total energy whatever the threshold of each radius, and the energy
# that the transport moves with the electrons below the threshold goes to the cold electrons.
# The alternative that it rejects takes the hot region of the energy moment, which loses or
# gains the energy of the electrons that the transport carries across a threshold that
# differs between radii.
function _check_transport_energy(term, listed, temperature, total, d)
    changes = [t for t in listed if t isa KineticEnergyChangeTerm && t.source === term]
    if isempty(changes)
        throw(ArgumentError("the row of $temperature holds the time derivative of the total energy $total, and " *
                            "$d moves in radius, which changes the energy of its electrons without a term of " *
                            "the row: add KineticEnergyChangeTerm(term) of this FokkerPlanckTerm to the row"))
    end
    if length(changes) > 1
        throw(ArgumentError("the row of $temperature holds the time derivative of the total energy $total, and " *
                            "it holds $(length(changes)) energy terms of the radial transport of $d by one " *
                            "Fokker-Planck term, which count its energy more than once: keep one"))
    end
    change = only(changes)
    if !(change.coefficient > 0)
        throw(ArgumentError("the row of $temperature holds the time derivative of the total energy $total, and " *
                            "the energy term of the radial transport of $d has the coefficient " *
                            "$(change.coefficient), which does not add the energy that the transport moves to " *
                            "the total: give it a positive coefficient"))
    end
    if change.region !== nothing
        throw(ArgumentError("the row of $temperature holds the time derivative of the total energy $total, and " *
                            "the energy term of the radial transport of $d takes a region, but the transport " *
                            "moves every electron of $d: give it no region"))
    end
    return nothing
end

# The row `row` of the total energy `total` refuses the energy term of a radial transport of
# f next to a HeatTransportTerm with the Rechester-Rosenbluth diffusivity, whatever its level.
# The energy term over the whole grid already moves the thermal energy of the bulk with its
# electrons, and that diffusivity is the energy moment of the same kinetic diffusion on a
# Maxwellian (HeatTransportTerm), so the heat of the bulk would move twice. On a Maxwellian
# bulk of uniform density at a temperature profile on 8 radii the two agree to 1 % at the
# six inner radii (test/test_heat_transport.jl). A prescribed diffusivity is a heat transport
# of the user's on top of the kinetic transport and stays allowed.
function _check_bulk_heat_transport(row, total)
    transported = [t.kinetic
                   for t in row.terms
                   if t isa KineticEnergyChangeTerm && t.source isa FokkerPlanckTerm]
    isempty(transported) && return nothing
    for heat in row.terms
        heat isa HeatTransportTerm && heat.model === :rechester_rosenbluth || continue
        throw(ArgumentError("the row of $(row.unknown) holds the time derivative of the total energy $total, the " *
                            "energy term of the radial transport of $(first(transported)) and a HeatTransportTerm " *
                            "with the Rechester-Rosenbluth diffusivity, the energy moment of the same kinetic " *
                            "diffusion on a Maxwellian: the heat of the bulk would move twice in radius. Give " *
                            "the HeatTransportTerm a prescribed diffusivity (diffusion or diffusion_at), or remove " *
                            "it. The transport of $(first(transported)) is not the same heat transport: at a " *
                            "uniform temperature it carries heat down a density gradient (docs page Energy and " *
                            "current balance)"))
    end
    return nothing
end

# Each KineticEnergyChangeTerm in the row `row` of the total energy `total` has a source that
# is a term in the equation of one of the `distributions` in W_hot. Another source gives its
# energy to electrons outside W_tot, and the row would give that energy to the cold electrons.
function _check_energy_change_sources(row, total, distributions, equations)
    for change in row.terms
        change isa KineticEnergyChangeTerm || continue
        # a row of the energy of the cold electrons alone holds no distribution
        if isempty(distributions)
            throw(ArgumentError("the row of $(row.unknown) holds the time derivative of $total, an energy of the " *
                                "cold electrons alone without a distribution, and its KineticEnergyChangeTerm counts " *
                                "the energy that its source gives $(change.kinetic): the cold electrons would " *
                                "receive it. Remove the term, or take the total energy of total_energy_equation"))
        end
        in_total = false
        for equation in equations
            equation.unknown in distributions || continue
            if any(t -> t === change.source, equation.terms)
                in_total = true
            end
        end
        if !in_total
            throw(ArgumentError("the row of $(row.unknown) holds the time derivative of the total energy $total, and " *
                                "its KineticEnergyChangeTerm takes a source of $(change.kinetic), whose distribution " *
                                "is not in the total energy: the row would give the cold electrons the energy that " *
                                "the source gives electrons outside $total. Remove the term, or put " *
                                "$(change.kinetic) into $total"))
        end
    end
    return nothing
end

# The row `row` of the total energy `total` refuses the transfer to the cold electrons from
# one of the `distributions` in W_hot: KineticEnergyLossTerm with part = :free_electrons and
# FrictionEnergyTransferTerm. W_cold = W_tot − W_hot already receives that transfer, so the
# row would count it twice. The same terms of a distribution outside W_tot stay allowed.
function _check_internal_transfer(row, total, distributions)
    for transfer in row.terms
        transfer isa Union{KineticEnergyLossTerm, FrictionEnergyTransferTerm} || continue
        transfer isa KineticEnergyLossTerm && transfer.part !== :free_electrons && continue
        transfer.kinetic in distributions || continue
        throw(ArgumentError("the row of $(row.unknown) holds the time derivative of the total energy $total, and " *
                            "its $(nameof(typeof(transfer))) gives the cold electrons the energy that " *
                            "$(transfer.kinetic) loses to them by collisions. That transfer stays inside $total, " *
                            "and the cold energy, $total less the energy of $(transfer.kinetic), already receives " *
                            "it, so the row would count it twice: remove the term. The transfer from a " *
                            "distribution outside $total, such as a runaway grid, stays allowed"))
    end
    return nothing
end

# The row `row` of the total energy `total` refuses the sinks term and the energy flux
# through p_max of a distribution outside the `distributions` of W_hot. That distribution
# loses the energy itself, so the row would charge the same loss to the cold electrons.
function _check_outside_losses(row, total, distributions)
    isempty(distributions) && return nothing
    for loss in row.terms
        sinks = loss isa KineticEnergyLossTerm && loss.part === :sinks
        outflow = loss isa MomentumBoundaryFluxTerm && loss.weight === :energy
        (sinks || outflow) || continue
        loss.kinetic in distributions && continue
        throw(ArgumentError("the row of $(row.unknown) holds the time derivative of the total energy $total, and " *
                            "its $(nameof(typeof(loss))) charges a loss of $(loss.kinetic), whose distribution is " *
                            "not in $total and loses that energy itself: the cold electrons would pay it as well. " *
                            "Remove the term, or put $(loss.kinetic) into $total"))
    end
    return nothing
end

# The heating by the secondaries of the kinetic ionization `ionization` in the row of the
# total energy `entry` (a named tuple of _total_energy_row): where its distribution is in
# W_hot, its region is that of the energy moment. Over a wider region the heating gives the
# cold electrons the secondaries of ionizations that the sinks term does not charge, and over
# a narrower one it leaves out secondaries that the sinks term charges. `split` is true under
# bound_friction = :ionization_split, whose ionization takes a ThermalMomentum threshold.
function _check_ionization_region(entry, ionization, split)
    (; row, total, closures, distributions) = entry
    d = ionization.kinetic
    d in distributions || return nothing
    moment = _energy_moment(closures, d)
    _same_region(_region_of(ionization.envelopes), _region_of(moment.envelopes)) &&
        return nothing
    remedy = if split
        "Under bound_friction = :ionization_split the threshold of the ionization is a " *
        "ThermalMomentum: give the energy moment a ThermalMomentum region (region of " *
        "total_energy_equation), the ionization the same region, and CollisionSettings the " *
        "ionization_threshold of its factor"
    else
        "Give the KineticIonizationTerm the region of the energy moment"
    end
    throw(ArgumentError("the row of $(row.unknown) holds the time derivative of the total energy $total, and the " *
                        "kinetic ionization of $d takes another region than the energy moment of $d, wider or " *
                        "narrower. Its heating by secondaries (SecondaryHeatingTerm) would then not match the " *
                        "ionizations that the sinks term of the row charges. " * remedy))
end

# Each SecondaryHeatingTerm in a row of the total energy takes a kinetic ionization over the
# region of the energy moment of its distribution (_check_ionization_region).
function _check_heating_regions(equations)
    for entry in _total_energy_rows(equations), term in entry.row.terms

        term isa SecondaryHeatingTerm || continue
        d = term.kinetic_ionization.kinetic
        split = any(
            t -> t isa FokkerPlanckTerm && t.unknown === d &&
                 t.settings.bound_friction === :ionization_split,
            Iterators.flatten(equation.terms for equation in equations))
        _check_ionization_region(entry, term.kinetic_ionization, split)
    end
    return nothing
end

# The row `row` that holds the time derivative of the total energy W_tot = W_cold + W_hot as
# a named tuple of four fields: `row` itself, `total` the name of W_tot, `closures` the
# algebraic equations of W_tot, and `distributions` the kinetic unknowns whose energy
# moments in them make up W_hot.
function _total_energy_row(row, equations)
    total = row.kind.of
    closures = [e for e in equations if e.unknown === total && e.kind isa Algebraic]
    kinetic_names = Symbol[]
    for e in closures, t in e.terms

        if t isa EnergyMomentTerm
            push!(kinetic_names, t.kinetic)
        end
    end
    return (; row, total, closures, distributions = unique(kinetic_names))
end

# The work of the electron-electron collisions on the electrons that cross the interface of
# the Fokker-Planck term `term` of `d`: the row of a total energy lists one
# InterfaceCollisionWorkTerm of the interface of each of its InterfaceEnergyFluxTerms
# `crossings`, charged to the cold electrons, and none of an interface of another term of `d`.
function _check_interface_collision_work(row, total, d, term, crossings, listed)
    works = [t
             for t in listed if t isa InterfaceCollisionWorkTerm && t.interface.lower === d]
    for t in works
        if t.interface.lower_term !== term
            throw(ArgumentError("the row of $(row.unknown) holds the time derivative of the total energy $total, " *
                                "and its collision work at the interface of $d reads the interface of another term " *
                                "of $d: give it the interface of this term"))
        end
        if !(t.coefficient < 0)
            throw(ArgumentError("the row of $(row.unknown) holds the time derivative of the total energy $total, " *
                                "and its collision work at the interface of $d has the coefficient $(t.coefficient), " *
                                "which gives the cold electrons the work that they pay: give it a negative coefficient"))
        end
    end
    for crossing in crossings
        if !any(t -> t.interface === crossing.interface, works)
            throw(ArgumentError("the row of $(row.unknown) holds the time derivative of the total energy $total, " *
                                "and the electron-electron collisions do work on the electrons of $d that cross " *
                                "the interface, which no term of the row charges to the cold electrons: add " *
                                "InterfaceCollisionWorkTerm of the interface of its InterfaceEnergyFluxTerm"))
        end
    end
    return nothing
end

# Each InterfaceCollisionWorkTerm in the row `row` of the total energy `total` reads an
# interface whose lower distribution is one of the `distributions` in W_hot. The electrons
# that cross the interface of another distribution are outside W_tot, and the row would charge
# the work on them to the cold electrons. A row of the cold thermal energy alone holds no
# distribution, and its terms are not checked here.
function _check_collision_work_interfaces(row, total, distributions)
    isempty(distributions) && return nothing
    for work in row.terms
        work isa InterfaceCollisionWorkTerm || continue
        lower = work.interface.lower
        if !(lower in distributions)
            throw(ArgumentError("the row of $(row.unknown) holds the time derivative of the total energy $total, and " *
                                "its InterfaceCollisionWorkTerm reads the interface of $lower, whose distribution is " *
                                "not in the total energy: the row would charge the work of the collisions there to " *
                                "the cold electrons. Remove the term, or put $lower into $total"))
        end
    end
    return nothing
end

# Each row holds at most one InterfaceCollisionWorkTerm of an interface, since a second one
# counts the work of the collisions twice. This holds in a row of every kind.
function _check_collision_work_counts(equations)
    for equation in equations
        works = [t for t in equation.terms if t isa InterfaceCollisionWorkTerm]
        for work in works
            copies = count(w -> w.interface === work.interface, works)
            if copies > 1
                throw(ArgumentError("the row of $(equation.unknown) holds $copies terms of the collision work at the " *
                                    "interface of $(work.interface.lower), which count the work more than once: " *
                                    "keep one"))
            end
        end
    end
    return nothing
end

# The rows that hold the time derivative of a total energy with an algebraic equation, each
# as the named tuple of _total_energy_row.
function _total_energy_rows(equations)
    candidates = [_total_energy_row(row, equations)
                  for row in equations
                  if row.kind isa TimeDerivative && row.kind.of !== nothing]
    return [entry for entry in candidates if !isempty(entry.closures)]
end

# The row of a total energy holds the time derivative of W_tot = W_cold + W_hot, with W_hot
# the energy moments of the distributions in the closure of W_tot, so every change of W_hot
# that no term of the row lists is charged to the cold electrons. The checks go by term
# type and by boundary condition, and a term of a type that they do not name passes without
# a check, its change of W_hot going to the cold electrons. For each distribution of
# W_hot the row lists the sinks of its collisions, the energy that crosses p_max for each
# Fokker-Planck term with collisions or with the field unknown (the flux of the boundary, or
# the interface to the runaway grid with the work of the electron-electron collisions on the
# electrons that cross it), the energy of the knock-ons of each Rosenbluth-Putvinski source
# over the whole grid, the energy that each Fokker-Planck term with radial transport moves
# over the whole grid, and refuses the channels that no row term carries: knock-on
# secondaries on its grid, a prescribed loss rate, a Maxwellian source, a prescribed flux
# through p_min of a term with collisions, and a LinearTerm with a nonzero coefficient,
# which moves electrons into f from a kinetic unknown or out of it. The row refuses a
# transfer from W_hot to the cold electrons, which W_cold already receives, an energy term
# of a source outside the equations of the distributions of W_hot, whose energy is not in
# W_tot, and a work term of an interface whose lower distribution is not in W_hot. The
# checks read the coefficients of the operators as they are, so a run repeats them before
# its first step (_check_run), and a RechesterRosenbluthUpdate checks the transport that it
# sets in the run (check_update).
function _check_total_energy_rows(equations)
    for (; row, total, closures, distributions) in _total_energy_rows(equations)
        listed = row.terms
        _check_energy_change_sources(row, total, distributions, equations)
        _check_collision_work_interfaces(row, total, distributions)
        _check_bulk_heat_transport(row, total)
        _check_internal_transfer(row, total, distributions)
        _check_outside_losses(row, total, distributions)
        for d in distributions, equation in equations

            equation.unknown === d || continue
            moment = _energy_moment(closures, d)
            for term in equation.terms
                # a term without collisions that carries the field unknown moves electrons
                # through p_max as well, and needs the boundary term but no sinks
                if term isa FokkerPlanckTerm &&
                   (_has_collisions(term) || term.electric_field !== nothing)
                    # the sinks term of this Fokker-Planck term, charged as a loss, over the
                    # region of the energy moment
                    sinks = [t
                             for t in listed
                             if t isa KineticEnergyLossTerm && t.source === term &&
                                    t.part === :sinks]
                    if _has_collisions(term) && _has_sinks(term) && isempty(sinks)
                        throw(ArgumentError("the row of $(row.unknown) holds the time derivative of the total energy " *
                                            "$total, and the collisions of $d have sinks (radiation or bound electrons) " *
                                            "that no term of the row lists, so the cold electrons would pay them: add " *
                                            "KineticEnergyLossTerm(term; part = :sinks, region) to the row"))
                    end
                    for t in sinks
                        if !(t.coefficient < 0)
                            throw(ArgumentError("the row of $(row.unknown) holds the time derivative of the total energy " *
                                                "$total, and its sinks term of $d has the coefficient $(t.coefficient), " *
                                                "which adds the sinks to the total in place of removing them: give it " *
                                                "a negative coefficient"))
                        end
                        if !_same_region(_region_of(t.envelopes), _region_of(moment.envelopes))
                            throw(ArgumentError("the row of $(row.unknown) holds the time derivative of the total energy " *
                                                "$total, and its sinks term of $d takes another region than the energy " *
                                                "moment of $d, so it charges electrons outside W_hot: give it the region " *
                                                "of the moment"))
                        end
                    end
                    boundary = term.operator.p_upper_boundary
                    # a field term without collisions in a distribution with an interface:
                    # its field moves electrons through its own p_max, not into the runaway
                    # grid
                    at_interface = any(
                        t -> t isa FokkerPlanckTerm &&
                             t.operator.p_upper_boundary === :interface,
                        equation.terms)
                    if !_has_collisions(term) && at_interface
                        throw(ArgumentError("the row of $(row.unknown) holds the time derivative of the total energy " *
                                            "$total, and the FokkerPlanckTerm of $d without collisions carries the field " *
                                            "with p_upper_boundary = :$boundary in a distribution with an interface to " *
                                            "a runaway grid, whose terms belong to the collisions: the electrons that " *
                                            "its field moves would not cross the interface. Put the field unknown " *
                                            "(electric_field) on the FokkerPlanckTerm with collisions at the interface"))
                    end
                    if boundary === :interface
                        crossings = [t
                                     for t in listed
                                     if t isa InterfaceEnergyFluxTerm &&
                            t.interface.lower === d]
                        if isempty(crossings)
                            throw(ArgumentError("the row of $(row.unknown) holds the time derivative of the total energy " *
                                                "$total, and the electrons of $d that cross the interface to the runaway " *
                                                "grid leave W_hot without a term of the row: add InterfaceEnergyFluxTerm"))
                        end
                        for t in crossings
                            if t.interface.lower_term !== term
                                throw(ArgumentError("the row of $(row.unknown) holds the time derivative of the total " *
                                                    "energy $total, and its interface term of $d reads the interface of " *
                                                    "another term of $d: give it the interface of this term"))
                            end
                            if !(t.coefficient < 0)
                                throw(ArgumentError("the row of $(row.unknown) holds the time derivative of the total " *
                                                    "energy $total, and its interface term of $d has the coefficient " *
                                                    "$(t.coefficient), which adds the energy that crosses the interface " *
                                                    "to the total in place of removing it: give it a negative coefficient"))
                            end
                        end
                        _check_interface_collision_work(
                            row, total, d, term, crossings, listed)
                    elseif !any(
                        t -> t isa MomentumBoundaryFluxTerm && t.kinetic === d &&
                             t.source === term &&
                             t.weight === :energy && t.coefficient < 0,
                        listed)
                        throw(ArgumentError("the row of $(row.unknown) holds the time derivative of the total energy " *
                                            "$total, and the electrons of $d that leave the grid through p_max " *
                                            "(p_upper_boundary = :$boundary) take their energy without a term of the " *
                                            "row: add MomentumBoundaryFluxTerm($d, term; weight = :energy, " *
                                            "coefficient = -1) of this term"))
                    end
                end
                if term isa FokkerPlanckTerm && _has_collisions(term) &&
                   term.operator.p_lower_boundary === :prescribed &&
                   any(!iszero, term.operator.p_flux_at_lower_boundary)
                    throw(ArgumentError("the row of $(row.unknown) holds the time derivative of the total energy " *
                                        "$total, and the FokkerPlanckTerm of $d takes a prescribed flux through p_min " *
                                        "(p_lower_boundary = :prescribed), whose energy no term of the row carries: " *
                                        "the cold electrons would pay or gain it. Take p_lower_boundary = :zero_flux, " *
                                        "or a zero p_flux_at_lower_boundary"))
                end
                if term isa FokkerPlanckTerm &&
                   (_moves_in_radius(term) || _has_energy_change(listed, term))
                    _check_transport_energy(term, listed, row.unknown, total, d)
                end
                # a Fokker-Planck term without collisions (no plasma and no coefficient
                # source) has no sinks term of the row, and its boundary term carries the
                # flux of the field alone, so its momentum coefficients would move energy of
                # f without a channel
                if term isa FokkerPlanckTerm && !_has_collisions(term) &&
                   _moves_in_energy(term)
                    throw(ArgumentError("the row of $(row.unknown) holds the time derivative of the total energy " *
                                        "$total, and the FokkerPlanckTerm of $d without collisions (no plasma and no " *
                                        "coefficient source) holds coefficients in momentum (advection_p, " *
                                        "diffusion_p_p, diffusion_p_xi, or a flux through p_min or p = 0) that change " *
                                        "the energy of $d, which no term of the row carries: the cold electrons would " *
                                        "pay or gain it. Keep radial and pitch coefficients alone in that operator, or " *
                                        "give the momentum part a plasma as collisions"))
                end
                if term isa KnockOnTerm
                    throw(ArgumentError("the row of $(row.unknown) holds the time derivative of the total energy $total, " *
                                        "and the knock-on secondaries on the grid of $d take their energy from the " *
                                        "cold electrons, since no term carries the energy of the secondaries: refused"))
                end
                if term isa RosenbluthPutvinskiSourceTerm
                    _check_knockon_energy(term, listed, row.unknown, total, d)
                end
                if term isa LossRateTerm
                    throw(ArgumentError("the row of $(row.unknown) holds the time derivative of the total energy $total, " *
                                        "and the LossRateTerm in the equation of $d removes electrons whose energy no " *
                                        "term of the row carries: the cold electrons would gain the energy of the lost " *
                                        "electrons. A prescribed loss rate is refused under the total energy"))
                end
                if term isa MaxwellianSourceTerm
                    throw(ArgumentError("the row of $(row.unknown) holds the time derivative of the total energy $total, " *
                                        "and the MaxwellianSourceTerm in the equation of $d adds or removes electrons " *
                                        "whose energy no term of the row carries: the cold electrons would pay or gain " *
                                        "the energy that it adds to the hot region or removes from it. A Maxwellian " *
                                        "source is refused under the total energy"))
                end
                # in an algebraic equation of the distribution a LinearTerm is its closure
                if term isa LinearTerm && equation.kind isa TimeDerivative &&
                   any(!iszero, term.coefficient)
                    throw(ArgumentError("the row of $(row.unknown) holds the time derivative of the total energy $total, " *
                                        "and the LinearTerm of $(term.unknown) in the equation of $d moves electrons " *
                                        "into $d or out of it, whose energy no term of the row carries: the cold " *
                                        "electrons would pay or gain it. A LinearTerm with a nonzero coefficient is " *
                                        "refused in the equation of a distribution under the total energy"))
                end
            end
        end
    end
    return nothing
end
