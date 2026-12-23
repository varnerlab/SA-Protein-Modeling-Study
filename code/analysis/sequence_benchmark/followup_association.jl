# Use only the anonymous families and computations authenticated by the fixed panel -
include("followup_panel.jl")

# Measure mutual information with the same complete observations for the joint table and both margins -
function information(rows)

    # Tabulate the change in x log x when an observation enters an occupied or empty cell -
    width, n = size(rows)
    f(x) = x * log(x)
    joint_step = diff(f.((0:n) .+ 0.05)) # one twentieth of a count per joint cell
    margin_step = diff(f.((0:n) .+ 1.0)) # one count per marginal cell
    joint = zeros(Int, 20, 20)
    left, right = zeros(Int, 20), zeros(Int, 20)
    totals = zeros(width)
    scores = zeros(width * (width - 1) ÷ 2) # one score per unordered column pair
    k = 0

    # Visit pairs in the same order as the independent natural reference calculation -
    for i in 1:width, j in (i+1):width

        # Initialize the table with the mass of all pseudocounts -
        term = 400 * f(0.05)
        total = 20
        fill!(joint, 0)
        fill!(left, 0)
        fill!(right, 0)

        # Update only cells with observations at both positions -
        for r in axes(rows, 2)

            # Label zero indicates an unobserved cell -
            a, b = rows[i,r], rows[j,r]
            (a == 0 || b == 0) && continue
            joint[a,b] += 1
            left[a] += 1
            right[b] += 1
            term += joint_step[joint[a,b]] - margin_step[left[a]] - margin_step[right[b]]
            total += 1
        end

        # Accumulate off-diagonal sums for the average product correction -
        k += 1
        scores[k] = max(0.0, term / total + log(total))
        totals[i] += scores[k]
        totals[j] += scores[k]
    end

    # Compute the corrected values using the grand mean over distinct pairs -
    grand = mean(scores)
    @assert grand > 0
    means = totals ./ (width - 1)
    corrected = copy(scores)
    k = 0

    # Retain negative residuals after correction -
    for i in 1:width, j in (i+1):width

        # Each pair contributes once to the vector used for correlation -
        k += 1
        corrected[k] -= means[i] * means[j] / grand
    end
    return scores, corrected
end

# Compare only the selected reference columns without changing the fitted inputs -
function agreement(rows, cols, target)

    # Compute raw and corrected correlations over the same pairs -
    raw, apc = information(rows[cols,:])
    return cor(raw, target[1]), cor(apc, target[2])
end

# Preserve gaps, label counts and test rows in the shuffled training control -
function shuffled(train, seed)

    # Use a distinct random stream for each fold and permutation -
    rng = MersenneTwister(seed)
    out = copy(train)

    # Reorder the observed values independently in each column of the original alignment -
    for site in axes(train, 1)

        # A row of the transposed input represents one alignment position -
        indices = findall(!iszero, view(train, site, :))
        shuffle!(rng, view(out, site, indices))
        @assert sort(out[site,:]) == sort(train[site,:])
    end
    @assert (out .== 0) == (train .== 0)
    return out
end

# Reproduce the natural reference and retain only correlations from the fixed statistical runs -
function audit_fold(folder, i, reference)

    # Select the same well-observed columns as in the natural reference -
    f = CASES[i]
    train, test, bytes = panel_data(folder, f)
    cols = findall(j -> 5 * count(!iszero, view(train, j, :)) >= 4 * f.n &&
                        5 * count(!iszero, view(test, j, :)) >= 4 * f.held, axes(train, 1))
    @assert f.pfam == reference.pfam && f.fold == reference.fold && length(cols) == reference.sites
    target = information(test[cols,:])
    first, second = agreement(train, cols, target)
    @assert abs(first - reference.raw) < 1e-9 && abs(second - reference.apc) < 1e-9
    summaries = NamedTuple[]

    # Hold the SA stream and test reference fixed across the original and shuffled training tables -
    for rep in 0:9

        # Replicate zero must reproduce all three archived SA count blocks -
        x = rep == 0 ? train : shuffled(train, 20261222 + 10*i + rep) # ten slots per fold
        labels, _ = measure_sa(x)
        rep == 0 && check_sa(bytes, labels, train, test)
        raw, apc = agreement(labels, cols, target)
        @assert isfinite(raw) && isfinite(apc)
        push!(summaries, (; pfam=String(f.pfam), fold=f.fold, rep, raw, apc))
    end
    return summaries
end

# Check every natural comparison before accepting any corresponding model result -
function run_panel(folder)

    # Write each completed split to its own file and verify the entire panel on collection -
    references = collect(CSV.File(joinpath(REFERENCE, "reference_folds.csv")))
    @assert length(references) == length(CASES) == 675
    results = joinpath(folder, "association")
    mkdir(results)

    # Keep separate files so the thread schedule cannot change row order within a split -
    Threads.@threads :dynamic for i in eachindex(CASES)

        # Keep the archived progress previews out of the diagnostic log -
        with_logger(NullLogger()) do

            # Only correlation statistics leave this worker -
            values = audit_fold(folder, i, references[i])
            CSV.write(joinpath(results, string(i) * ".csv"), values)
        end
    end
end

# Run the verified panel in manifest order -
run_panel(only(ARGS))
