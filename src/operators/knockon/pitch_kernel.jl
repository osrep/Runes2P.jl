# Pitch part of the knock-on operator in cylindrical geometry (B constant, ξ = ξ₀),
# following DREAM `KnockOnUtilities.cpp` (namespace `AnalyticDelta`,
# `SetDeltaMatrixColumnOnGrid`), `KnockOnQuadrature.cpp` and `MollerDeltaAngleKernel.cpp`
# of release v26.12.
#
# A primary with pitch ξ₁ produces a knock-on at angle arccos ξ* from its direction.
# Averaged over the gyrophase φ, the knock-on pitch ξ = a + b cos φ with a = ξ₁ξ*,
# b = √((1 - ξ₁²)(1 - ξ*²)) is distributed with density 1/(π√(b² - (ξ - a)²)) on
# [a - b, a + b]; its antiderivative is asin((ξ - a)/b)/π.
#
# Local names: xi1 is ξ₁ (primary pitch), xi_s is ξ* (scattering cosine).

using QuadGK: gauss

"""
    pitch_cell_fraction(lower_face, upper_face, xi1, xi_s)

Fraction of knock-ons with pitch in `[lower_face, upper_face]` produced by a primary with
pitch `xi1` (ξ₁) at scattering-angle cosine `xi_s` (ξ*), averaged over the gyrophase
(`AnalyticDelta::EvaluateXiIntegral` of DREAM release v26.12). The argument of `asin` is
clamped to `[-1, 1]`, so no separate reachability test is needed. When the distribution degenerates
to a point (`b² ≤ 5ε`), the point is assigned to the half-open cell
`(lower_face, upper_face]`, as in DREAM.
"""
function pitch_cell_fraction(lower_face, upper_face, xi1, xi_s)
    a = xi_s * xi1
    b2 = (1 - xi_s^2) * (1 - xi1^2)
    if b2 <= 5 * eps(typeof(b2))
        return (lower_face < a && a <= upper_face) ? one(a) : zero(a)
    end
    b = sqrt(b2)
    antiderivative(y) = asin(clamp((y - a) / b, -one(a), one(a))) / pi
    return antiderivative(upper_face) - antiderivative(lower_face)
end

# Turn the cell fractions `column` into a density per unit pitch with
# `Σ_j Δξ_j column[j] = 1`, and return their sum, the norm before normalization.
function _normalize_pitch_column!(column, xi_faces)
    norm = sum(column)
    for j in eachindex(column)
        column[j] /= (xi_faces[j + 1] - xi_faces[j])
    end
    if norm > 0
        column ./= norm
    end
    return norm
end

"""
    pitch_kernel_column!(column, xi_faces, xi_s; primary_cell, nodes=(0.0,), weights=(2.0,))

Fill `column[j] = δ_j` for knock-on pitch cells with faces `xi_faces`, normalized so that
`Σ_j Δξ_j δ_j = 1`, and return the norm before normalization. The primary pitch is
averaged over `primary_cell = (xi1_lower, xi1_upper)` with Gauss nodes and weights on
`[-1, 1]`; with `primary_cell = (xi1, xi1)` and the default single node the primary sits
at `xi1`. A primary at `xi1 = -1` whose knock-on pitch is exactly `-1` is assigned
to the first cell.
"""
function pitch_kernel_column!(column::AbstractVector, xi_faces::AbstractVector, xi_s;
        primary_cell, nodes = (0.0,), weights = (2.0,))
    nxi = length(column)
    lower, upper = primary_cell
    fill!(column, 0)
    for (x, w) in zip(nodes, weights)
        xi1 = (lower + upper) / 2 + x * (upper - lower) / 2
        for j in 1:nxi
            column[j] += w / 2 *
                         pitch_cell_fraction(xi_faces[j], xi_faces[j + 1], xi1, xi_s)
        end
        # point mass at ξ = -1 (half-open cells exclude it)
        if (1 - xi_s^2) * (1 - xi1^2) <= 5 * eps(xi_s) && xi_s * xi1 == xi_faces[1]
            column[1] += w / 2
        end
    end
    return _normalize_pitch_column!(column, xi_faces)
end

"""
    pitch_kernel_column_split!(column, xi_faces, xi_s; primary_cell, nodes, weights)

Like [`pitch_kernel_column!`](@ref) with the primary averaged over
`primary_cell = (xi1_lower, xi1_upper)`, but exact to high order: as a function of the
primary pitch ξ₁, the fraction `D_j(ξ₁)` reaching knock-on cell `j` has square-root kinks
where an edge `a ± b` of the gyro-averaged distribution crosses a face `t` of the
knock-on grid, i.e. at `ξ₁ = cos(arccos t ± θ*)` with `cos θ* = ξ*` (and jumps at the
faces when `ξ* = 1`). The cell is split at these points, and each piece is integrated
with the Gauss `nodes` and `weights` (on `[-1, 1]`) in the variable `s` of
`ξ₁ = mid + h sin(πs/2)`, which turns the square-root behaviour at the piece ends into
a smooth one.
"""
function pitch_kernel_column_split!(column::AbstractVector, xi_faces::AbstractVector, xi_s;
        primary_cell, nodes, weights)
    nxi = length(column)
    lower, upper = primary_cell
    if !(upper > lower)
        throw(ArgumentError("the primary cell must have positive width"))
    end
    theta_s = acos(clamp(xi_s, -one(xi_s), one(xi_s)))
    cuts = [lower, upper]
    for face in xi_faces
        theta_face = acos(clamp(face, -one(face), one(face)))
        for x in (cos(theta_face + theta_s), cos(theta_face - theta_s))
            if lower < x < upper
                push!(cuts, x)
            end
        end
    end
    sort!(cuts)
    fill!(column, 0)
    for q in 1:(length(cuts) - 1)
        u, v = cuts[q], cuts[q + 1]
        v > u || continue
        mid, h = (u + v) / 2, (v - u) / 2
        for (x, w) in zip(nodes, weights)
            xi1 = mid + h * sin(pi * x / 2)
            weight = w * h * (pi / 2) * cos(pi * x / 2)
            for j in 1:nxi
                column[j] += weight *
                             pitch_cell_fraction(xi_faces[j], xi_faces[j + 1], xi1, xi_s)
            end
        end
    end
    column ./= (upper - lower)
    return _normalize_pitch_column!(column, xi_faces)
end

"""
    endpoint_clustered_rule(nodes, weights)

Gauss rule on `[0, 1]` in the variable `t` of `x = sin²(πt/2)`, from the Gauss `nodes` and
`weights` on `[-1, 1]`. The points `x` cluster at both ends of the interval, which resolves
a square-root behaviour there. The weights are scaled to the sum 1. Returns the points and
the weights.

Ported from DREAM `KnockOnQuadrature.cpp` (`GaussLegendreRule`) of release v26.12.
"""
function endpoint_clustered_rule(nodes, weights)
    points = [(1 + sin(pi * x / 2)) / 2 for x in nodes]
    clustered_weights = [w * cos(pi * x / 2) for (x, w) in zip(nodes, weights)]
    return points, clustered_weights ./ sum(clustered_weights)
end

"""
    pitch_kernel_column_split_per_knockon_cell!(column, xi_faces, xi_s;
                                                primary_cell, points, weights)

Like [`pitch_kernel_column_split!`](@ref), with the primary cell split separately for each
knock-on cell, as DREAM does. `points` and `weights` are a rule on `[0, 1]`, such as that of
[`endpoint_clustered_rule`](@ref).

- A knock-on cell that contains `ξ = 0` is divided there into two parts. DREAM cuts at
  zero pitch and at the trapped-passing boundary, which lies at zero in a constant field.
- For each part, `primary_cell` is split at `ξ₁ = 0` and where an edge of the gyro-averaged
  distribution meets a face `t` of the part, at `ξ₁ = ±|ξ* t ± √(1 - ξ*²) √(1 - t²)|`.
  Both signs are taken, as in DREAM. A point of them without a kink divides a smooth piece,
  which does not harm the average.
- The rule is applied to each piece.

The cells have different quadrature errors, so the norm before normalization differs from 1
by the error of the rule.

Ported from DREAM `KnockOnUtilities.cpp` (`IntegratePrimaryCell`, `NormalizeDeltaColumn`)
and `KnockOnQuadrature.cpp` (`PrimaryPitchSplitPoints`) of release v26.12, in the limit of a
constant magnetic field.
"""
function pitch_kernel_column_split_per_knockon_cell!(
        column::AbstractVector, xi_faces::AbstractVector, xi_s;
        primary_cell, points, weights)
    lower, upper = primary_cell
    if !(upper > lower)
        throw(ArgumentError("the primary cell must have positive width"))
    end
    fill!(column, 0)
    cuts = [lower, upper]
    for j in eachindex(column)
        cell_lower, cell_upper = xi_faces[j], xi_faces[j + 1]
        middle = clamp(zero(cell_lower), cell_lower, cell_upper)
        for (part_lower, part_upper) in ((cell_lower, middle), (middle, cell_upper))
            part_upper > part_lower || continue
            _primary_pitch_cuts!(cuts, lower, upper, part_lower, part_upper, xi_s)
            for q in 1:(length(cuts) - 1)
                width = cuts[q + 1] - cuts[q]
                width > 0 || continue
                for (x, w) in zip(points, weights)
                    # measured from the nearer end, to keep the digits close to it
                    xi1 = if x <= 0.5
                        cuts[q] + width * x
                    else
                        cuts[q + 1] - width * (1 - x)
                    end
                    column[j] += w * width *
                                 pitch_cell_fraction(part_lower, part_upper, xi1, xi_s)
                end
            end
        end
    end
    column ./= (upper - lower)
    return _normalize_pitch_column!(column, xi_faces)
end

# The ends of the primary cell [lower, upper] and the points inside it at which
# `pitch_kernel_column_split_per_knockon_cell!` splits it for the knock-on faces of one part,
# sorted.
function _primary_pitch_cuts!(cuts, lower, upper, part_lower, part_upper, xi_s)
    empty!(cuts)
    push!(cuts, lower, upper)
    if lower < 0 < upper
        push!(cuts, zero(lower))
    end
    # a table value can lie above 1 by round-off
    sine_s = sqrt(max((1 - xi_s) * (1 + xi_s), zero(xi_s)))
    for face in (part_lower, part_upper)
        half_width = sine_s * sqrt((1 - abs(face)) * (1 + abs(face)))
        for edge in (xi_s * face - half_width, xi_s * face + half_width)
            for xi1 in (-abs(edge), abs(edge))
                if lower < xi1 < upper
                    push!(cuts, xi1)
                end
            end
        end
    end
    return sort!(cuts)
end

"""
    MollerPitchKernel{T}

Knock-on pitch kernel `δ[j, l](ξ*)` between primary pitch cells `l` and knock-on pitch
cells `j`, tabulated on a uniform grid of `ξ*` values and interpolated linearly to the
`ξ*` of each momentum pair `(i, k)`. Every tabulated column satisfies
`Σ_j Δξ_j δ[j, l] = 1`, and so does every interpolated one.

- `xi_star_values`: tabulated ξ*, one per table slice.
- `table[j, l, m]`: δ of slice `m`.
- `lower_slice[i, k]`, `upper_weight[i, k]`: the single-ξ* interpolation of pair `(i, k)`,
  which uses slices `lower_slice` and `lower_slice + 1` with weights `1 - upper_weight`
  and `upper_weight`. With `xi_star_mode = :interval` the operator instead spreads the
  pair over every slice its ξ* range covers ([`KnockOnKernels`](@ref)); these two fields
  then describe the midpoint interpolation, which serves as a reference.
- `xi_star_mode`: how ξ* of a pair enters (`:interval`, `:midpoint` or `:centre`).
- `no_contributing_pairs`: no `(i, k)` pair produces knock-ons (cutoff above the grid).

In cylindrical geometry the kernel does not depend on radius; one table serves all
radii (DREAM stores one per radius).
"""
struct MollerPitchKernel{T <: AbstractFloat}
    xi_star_values::Vector{T}   # length table_size
    table::Array{T, 3}           # (knock-on ξ cells, primary ξ cells, table_size)
    lower_slice::Matrix{Int}    # (knock-on p cells, primary p cells)
    upper_weight::Matrix{T}     # (knock-on p cells, primary p cells)
    xi_star_mode::Symbol
    no_contributing_pairs::Bool
end

"""
    MollerPitchKernel(knockon, primary, p_cutoff; table_size=80, dream_compatible=false,
                      xi_star_mode=(dream_compatible ? :centre : :interval),
                      primary_pitch=(dream_compatible ? :split_per_knockon_cell : :split),
                      primary_pitch_points=4)

- The part of knock-on cell `i` that receives knock-ons from primary cell `k` is
  `[max(p_{i-1/2}, p_cutoff), min(p_{i+1/2}, p_max(p1_k))]`, with the momenta in units of
  `mₑc`, the interval the energy kernel integrates over. `ξ*` varies over it, fastest at low
  `p`.
- `xi_star_mode` selects how that is treated. In every mode the table covers the `ξ*` of all
  contributing pairs, so that no pair is clamped, apart from the exception under
  `dream_compatible`.
  - `:interval` (the default) spreads each pair over the table slices its `ξ*` range covers,
    with the weights of [`KnockOnKernels`](@ref). The table covers the `ξ*` of the interval
    ends, which keeps the production exact.
  - `:midpoint` evaluates `ξ*` once, at the midpoint of the interval.
  - `:centre` evaluates `ξ*` once, at the centre of the knock-on momentum cell, or at the
    nearer end of the interval where the centre lies outside it (DREAM). On a knock-on grid
    coarser than the primary grid, where a cell centre can lie above `p1`, this keeps
    `ξ* < 1`.
- `dream_compatible = true` follows DREAM release v26.12 (`MollerDeltaAngleKernel.cpp`,
  `KnockOnUtilities.cpp`, `KnockOnQuadrature.cpp`) in cylindrical geometry. It sets
  `xi_star_mode = :centre` and `primary_pitch = :split_per_knockon_cell`. As in DREAM, an
  interval no wider than five times the machine epsilon (in units of `mₑc`) does not count
  for the range of the table.
- The knock-on pitch grid must span `[-1, 1]`; the primary pitch grid may cover part of it.
- `primary_pitch`: how the primary pitch enters.
  - `:split` averages it over the cell, split at the kink points
    ([`pitch_kernel_column_split!`](@ref)), with `primary_pitch_points` Gauss points per
    piece. Isotropic primaries then give isotropic knock-ons to quadrature accuracy.
  - `:split_per_knockon_cell` averages it with a split of its own for each knock-on cell
    ([`pitch_kernel_column_split_per_knockon_cell!`](@ref)), with `primary_pitch_points` points per
    piece (DREAM, whose default is also 4). It agrees with `:split` to quadrature accuracy.
  - `:gauss` averages with `primary_pitch_points` plain Gauss points over the whole cell
    (slow convergence, kept for comparison).
  - `:centre` evaluates it at the centre of the primary pitch cell (kept for comparison),
    which breaks reciprocity and isotropy at O(1) in the max norm.
"""
function MollerPitchKernel(
        knockon::MomentumGrid{T}, primary::MomentumGrid{T}, p_cutoff::Real;
        table_size::Integer = 80, dream_compatible::Bool = false,
        xi_star_mode::Symbol = (dream_compatible ? :centre : :interval),
        primary_pitch::Symbol = (dream_compatible ? :split_per_knockon_cell : :split),
        primary_pitch_points::Integer = 4) where {T}
    table_size >= 2 || throw(ArgumentError("table_size must be at least 2"))
    primary_pitch in (:centre, :split, :split_per_knockon_cell, :gauss) ||
        throw(ArgumentError("unknown primary_pitch $primary_pitch"))
    xi_star_mode in (:interval, :midpoint, :centre) ||
        throw(ArgumentError("unknown xi_star_mode $xi_star_mode"))
    !(dream_compatible && xi_star_mode !== :centre) ||
        throw(ArgumentError("dream_compatible = true requires xi_star_mode = :centre"))
    primary_pitch_points >= 1 ||
        throw(ArgumentError("primary_pitch_points must be at least 1"))
    p_cutoff > 0 || throw(ArgumentError("p_cutoff must be positive"))
    # the gyro-averaged knock-on pitch covers [-1, 1]; on a partial grid the column
    # normalization would move the knock-ons outside it onto the grid
    (first(knockon.xi_faces) == -1 && last(knockon.xi_faces) == 1) ||
        throw(ArgumentError("the knock-on pitch grid must span [-1, 1]"))
    np_knockon, np_primary = momentum_cell_count(knockon), momentum_cell_count(primary)
    # the narrowest interval that counts for the range of the table
    narrowest = dream_compatible ? 5 * eps(T) : zero(T)
    # ξ* of each momentum pair, and whether it sets the table range
    pair_xi_star = zeros(T, np_knockon, np_primary)
    lowest, highest = T(Inf), T(-Inf)
    for i in 1:np_knockon, k in 1:np_primary

        p1 = primary.p_centers[k]
        p_lower = max(knockon.p_faces[i], T(p_cutoff))
        p_upper = min(knockon.p_faces[i + 1], max_knockon_momentum(p1))
        in_range = p_upper > p_lower + narrowest
        p = if !in_range
            knockon.p_centers[i]
        elseif xi_star_mode === :centre
            clamp(knockon.p_centers[i], p_lower, p_upper)
        else
            (p_lower + p_upper) / 2
        end
        xi_s = xi_star(p, p1)
        pair_xi_star[i, k] = xi_s
        (in_range && isfinite(xi_s)) || continue
        if xi_star_mode === :interval
            # the whole ξ* range of the pair must be inside the table: the hat functions
            # are a partition of unity there, which keeps the production exact
            lowest = min(lowest, xi_star(p_lower, p1))
            highest = max(highest, xi_star(p_upper, p1))
        else
            lowest, highest = min(lowest, xi_s), max(highest, xi_s)
        end
    end
    no_contributing_pairs = !(lowest <= highest)
    if no_contributing_pairs
        lowest, highest = zero(T), one(T)
    end
    spacing = (highest - lowest) / (table_size - 1)
    xi_star_values = [lowest + m * spacing for m in 0:(table_size - 1)]

    nodes, weights = if primary_pitch === :centre
        ([zero(T)], [T(2)])
    else
        gauss(T, primary_pitch_points)
    end
    points, clustered_weights = endpoint_clustered_rule(nodes, weights)
    nxi_knockon, nxi_primary = pitch_cell_count(knockon), pitch_cell_count(primary)
    table = zeros(T, nxi_knockon, nxi_primary, table_size)
    for m in 1:table_size, l in 1:nxi_primary

        column = view(table, :, l, m)
        norm = if primary_pitch === :centre
            pitch_kernel_column!(column, knockon.xi_faces, xi_star_values[m];
                primary_cell = (primary.xi_centers[l], primary.xi_centers[l]))
        elseif primary_pitch === :gauss
            pitch_kernel_column!(column, knockon.xi_faces, xi_star_values[m];
                primary_cell = (primary.xi_faces[l], primary.xi_faces[l + 1]), nodes, weights)
        elseif primary_pitch === :split_per_knockon_cell
            pitch_kernel_column_split_per_knockon_cell!(
                column, knockon.xi_faces, xi_star_values[m];
                primary_cell = (primary.xi_faces[l], primary.xi_faces[l + 1]),
                points, weights = clustered_weights)
        else
            pitch_kernel_column_split!(column, knockon.xi_faces, xi_star_values[m];
                primary_cell = (primary.xi_faces[l], primary.xi_faces[l + 1]),
                nodes, weights)
        end
        if !(norm > 0 || no_contributing_pairs)
            throw(ErrorException("empty knock-on pitch column at l = $l, ξ* = $(xi_star_values[m])"))
        end
    end

    lower_slice = ones(Int, np_knockon, np_primary)
    upper_weight = zeros(T, np_knockon, np_primary)
    for i in 1:np_knockon, k in 1:np_primary

        xi_s = pair_xi_star[i, k]
        if !(xi_s > lowest) || spacing == 0
            lower_slice[i, k], upper_weight[i, k] = 1, zero(T)
        elseif xi_s >= highest
            lower_slice[i, k], upper_weight[i, k] = table_size - 1, one(T)
        else
            s = (xi_s - lowest) / spacing
            m = min(floor(Int, s), table_size - 2)
            lower_slice[i, k], upper_weight[i, k] = m + 1, s - m
        end
    end
    return MollerPitchKernel{T}(
        xi_star_values, table, lower_slice, upper_weight, xi_star_mode,
        no_contributing_pairs)
end

"""
    pitch_kernel_matrix!(D, kernel::MollerPitchKernel, i, k)
    pitch_kernel_matrix!(D, kernels::KnockOnKernels, i, k)

Pitch kernel of the momentum pair `(i, k)`: from a [`MollerPitchKernel`](@ref) the kernel
interpolated at the pair's single ξ*, `D[j, l] = δ[j, l](ξ*(p_i, p1_k))`; from
[`KnockOnKernels`](@ref) the effective kernel the operator applies, the table slices of
the pair weighted by its entries and normalized by the pair's production, which for
`xi_star_mode = :interval` is the kernel integrated over ξ*(p) across the receiving
interval and otherwise the same interpolation. `rates[i, k]` times this matrix is what
[`apply!`](@ref) contributes for the pair.
"""
function pitch_kernel_matrix!(D::AbstractMatrix, kernel::MollerPitchKernel, i, k)
    m = kernel.lower_slice[i, k]
    w = kernel.upper_weight[i, k]
    @views D .= (1 - w) .* kernel.table[:, :, m] .+ w .* kernel.table[:, :, m + 1]
    return D
end
