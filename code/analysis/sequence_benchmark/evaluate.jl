# Load the numerical dependencies used by the archived calculations -
using LinearAlgebra          # norms and one BLAS thread per simultaneous fit
using Statistics            # means of per-position distances
using Random                # reproduce the archived random streams
using Logging               # suppress alignment previews
using SHA                   # check the fixed inputs
using CSV                   # read the split manifest and record counts
using MultivariateStats     # training-only principal components
using Distributions: Dirichlet
using NNlib: softmax
import NNlib, StatsBase

# Keep the evaluation separate from the original experiment directories -
const CODE = dirname(dirname(@__DIR__))
const OUT = joinpath(dirname(CODE), "reviews", "sequence-benchmark")
const METHODS = ("SA", "consensus_noise", "convex", "reconstructed", "resample", "independent")
BLAS.set_num_threads(1)

# Load the original numerical functions, leaving all experiment entry points inactive -
for file in ("Compute", "Protein", "Reproducibility", "Utilities")

    # Resolve the source relative to this driver -
    include(joinpath(CODE, "src", file * ".jl"))
end

# Restrict each extracted expression to the version used by this analysis -
function archived(path, checksum, left, right)

    # Exclude file writers, package initialization and historical data loading -
    body = read(joinpath(CODE, path), String)
    @assert bytes2hex(sha256(body)) == checksum
    first_index = first(findfirst(left, body))
    stop = first(findnext(right, body, first_index))
    return body[first_index:prevind(body, stop)] # exclude the start of the next block
end

# Import the archived experiment parameters, chain calculation and simple controls -
const EXPERIMENT = "pfam-families/run_pfam_families.jl"
const EXP_HASH = "790859e8b10bd6b2172ccd96487b74ed557ca16a1aa22e9d0316ca1e4e809e7f"
const CONSENSUS = "baselines/run_consensus_baseline.jl"
const CN_HASH = "45ef3fcff2bb907695cf021aa123e3b35e25e41da8f6cc18c91d12a196eb317b"
Base.include_string(@__MODULE__, archived(EXPERIMENT, EXP_HASH, "const α_mix", "\"\"\"\n    run_mala_chains"))
Base.include_string(@__MODULE__, archived(EXPERIMENT, EXP_HASH, "function run_simple_baselines", "# ═"))
Base.include_string(@__MODULE__, archived(CONSENSUS, CN_HASH, "function compute_consensus", "\"\"\"\n    bootstrap_kl_se"))

# Reuse the consensus calculation verbatim, without the sequence preview or the original scoring code -
const CN_BODY = archived(CONSENSUS, CN_HASH, "    # project consensus", "    # decode to AA")
Base.include_string(@__MODULE__, "function archived_control(char_mat, X_hat, pca_model, L, S_total)\n" *
    "    d, K = size(X_hat)\n    consensus_seq = compute_consensus(char_mat)\n" *
    CN_BODY * "\n    return consensus_noisy_pca\nend")

# Compare anonymous categories within a site. Code zero denotes a missing observation -
function comparisons(x, y)

    # Store both the number of agreements and the number of jointly observed sites -
    @assert size(x, 1) == size(y, 1) < typemax(UInt16)
    result = Array{UInt16}(undef, 2, size(x, 2), size(y, 2))

    # Visit every ordered pair, including the diagonal for later validation -
    for j in axes(y, 2), i in axes(x, 2)

        # Count only sites with a nonzero label in each row -
        equal = 0
        observed = 0

        # Scan the aligned columns in contiguous memory order -
        @inbounds @simd for k in axes(x, 1)

            # A match requires both observations, even when two missing codes coincide -
            a, b = x[k,i], y[k,j]
            valid = (a != 0) & (b != 0)
            observed += valid
            equal += valid & (a == b)
        end
        result[1,i,j] = equal
        result[2,i,j] = observed
    end
    return result
end

# Compute the average distance between categorical distributions over observed sites -
function variation(x, y)

    # Keep the number of sites in the mean so missing positions are visible -
    values = Float64[]

    # Compare empirical proportions without smoothing and omit missing labels -
    for i in axes(x, 1)

        # Code zero is outside the histogram bins -
        a = [count(==(k), view(x, i, :)) for k in 1:N_AA]
        b = [count(==(k), view(y, i, :)) for k in 1:N_AA]
        min(sum(a), sum(b)) == 0 && continue
        push!(values, sum(abs.(a ./ sum(a) .- b ./ sum(b))) / 2) # total variation
    end
    return isempty(values) ? NaN : mean(values), length(values)
end

# Convert the historical reconstruction into per-site category numbers for scoring only -
function categories(vectors, pca, width)

    # Each column holds a draw, with zero reserved for missing categories -
    result = zeros(UInt8, width, length(vectors))

    # Apply the original reconstruction and tie rule to anonymous positions -
    for (i, v) in enumerate(vectors)

        # Check that the historical decoder preserved the training width -
        labels = decode_sample(v, pca, width)
        @assert length(labels) == width

        # Recover the categorical indices used for counting agreements -
        for (j, label) in enumerate(labels)

            # The historical decoder uses a dash when no channel has positive support -
            result[j,i] = get(AA_TO_IDX, label, 0)
        end
    end
    return result
end

# Score the six fixed methods against the same withheld rows -
# Write the decoded draws so the structural comparison can fold the same sequences the
# sequence comparison scored. The benchmark stores pair counts and summary statistics only,
# so without this the sequences exist in memory and are discarded. Generation is seeded, so
# re-running reproduces them exactly, and the archived scores are the check that it did.
#
# This runs after every computation in evaluate_fold and consumes no random numbers, so the
# scoring path is unchanged whether or not it is enabled.
function write_sequences(file, fold, cols, methods, controls)
    io = IOBuffer()
    write(io, "fold,method,draw,width,sequence\n")
    for (method, labels) in zip(methods, controls)
        for i in axes(labels, 2)

            # Zero marks a position the historical decoder left without support, which
            # the structural pipeline then strips as a gap.
            letters = [c == 0 ? '-' : AA_ALPHABET[c] for c in labels[:,i]]
            write(io, "$fold,$method,$i,$(length(cols)),", String(letters), "\n")
        end
    end
    body = take!(io)
    write(file * ".sequences", body)

    # Record the digest beside the dump. The draws of one fold reverse and pass the resample
    # control just as well after another fold's draws have been substituted for them, so the
    # dump needs to be tied to the run that produced it.
    write(file * ".sequences.sha256", bytes2hex(sha256(body)))
end


function evaluate_fold(raw, partitions, fold, file)

    # Derive the column and row masks from the training partition alone -
    pool = findall(!=(fold), partitions)
    held = findall(==(fold), partitions)
    cols = findall(j -> 2 * count(iszero, raw[pool,j]) <= length(pool), axes(raw, 2))
    keep = filter(i -> 10 * count(iszero, raw[i,cols]) <= 3 * length(cols), pool)
    @assert !isempty(cols) && length(keep) >= 2 && !isempty(held)

    # Unknown letters count as non-gaps during filtering and as unobserved when scoring -
    clean = ifelse.(raw .<= N_AA, raw, 0x00) # code 21 denotes an ambiguous letter
    train = permutedims(clean[keep,cols])
    test = permutedims(clean[held,cols])
    table = [c == 0 ? '.' : AA_ALPHABET[c] for c in permutedims(train)]
    memory, pca, width, _ = build_memory_matrix(table; pratio=R_pca)
    dim, n = size(memory)
    @assert dim > 0 && all(isfinite, memory) && width == length(cols)

    # Use the generation setting and start allocation of the original experiment -
    critical = find_entropy_inflection(memory; α=α_mix).β_star
    temperature = round(Int, max(2 * critical, 5)) # historical rounding of inverse temperature
    starts = StatsBase.sample(make_experiment_rng(42), 1:n, n_chains, replace=n_chains > n)
    attention = run_sa_chains(memory, Float64(temperature))
    noise = archived_control(table, memory, pca, width, S)
    simple = run_simple_baselines(memory, Float64(temperature), S)

    # Pair the direct and reconstructed bootstrap by drawing the same training indices -
    rng = make_experiment_rng(12345)
    indices = [rand(rng, 1:n) for _ in 1:S]
    @assert all(memory[:,indices[i]] == simple["Bootstrap"][i] for i in 1:S)
    bootstrap = train[:,indices]

    # Draw observed labels independently by site for the empirical column baseline -
    independent = zeros(UInt8, width, S)
    rng_column = make_experiment_rng(713)

    # Leave columns without any standard observation missing -
    for j in axes(train, 1)

        # Preserve observed category frequencies in expectation -
        valid = filter(!iszero, train[j,:])
        isempty(valid) && continue
        independent[j,:] = rand(rng_column, valid, S)
    end

    # Save pair counts and summary statistics only, without model draws or fitted parameters -
    controls = (categories(attention, pca, width), categories(noise, pca, width),
                categories(simple["Convex combination"], pca, width),
                categories(simple["Bootstrap"], pca, width), bootstrap, independent)
    scores = NamedTuple[]
    open(file * ".counts", "w") do io

        # The reference distribution and natural distance to training are common to all methods -
        write(io, comparisons(test, test), comparisons(test, train))

        # Use the same scoring functions for all six sets of observations -
        for (method, labels) in zip(METHODS, controls)

            # Retain both identity denominators and coverage of the test frequency estimates -
            @assert size(labels) == (width, S)
            write(io, comparisons(labels, labels), comparisons(labels, train), comparisons(labels, test))
            tv, positions = variation(labels, test)
            push!(scores, (; method, tv, positions))
        end
    end

    # Retain original row numbers so repeated starts and removed training rows can be audited -
    CSV.write(file * ".scores", scores)

    # Emit the draws only when asked, so an ordinary run writes exactly what it always did -
    isempty(get(ENV, "SEQUENCE_DUMP", "")) || write_sequences(file, fold, cols, METHODS, controls)
    info = (; fold, n, held=length(held), width, dim, critical, temperature,
             kept=join(keep, " "), starts=join(keep[starts], " "), columns=join(cols, " "))
    CSV.write(file * ".fit", [info])
end

# Load only the cohort and categorical input hashes fixed before the fits -
function evaluate(folder, limit)

    # Reject a changed assignment or an alternate alignment collection -
    coded = joinpath(OUT, "coded_inputs.csv")
    splitfile = joinpath(OUT, "partitions.csv")
    @assert bytes2hex(sha256(read(coded))) == "e9737bc2a1f307cdb7228601b4b6b628ab807a64b2cceb52b97842351f76ed54"
    @assert bytes2hex(sha256(read(splitfile))) == "6c834ced45a364f389c7c4b96c31086d117103f76e94b6945ca6f87d9ab7403b"
    rows = collect(CSV.File(coded))
    assignments = collect(CSV.File(splitfile))
    mkpath(joinpath(folder, "fits"))

    # Evaluate families independently and preserve deterministic output order within each fit -
    Threads.@threads :dynamic for i in 1:min(length(rows), limit)

        # Verify the fixed categorical input before applying a training split -
        r = rows[i]
        pf = String(r.pfam)
        data = read(joinpath(folder, "inputs", pf * ".bin"))
        @assert bytes2hex(sha256(data)) == r.hash
        raw = reshape(data, r.rows, r.width)
        parts = [a.partition for a in assignments if a.pfam == pf]
        @assert length(parts) == r.rows && sort(unique(parts)) == collect(1:5)

        # Record failures per partition and keep the original denominator -
        for fold in 1:5

            # A completed fit can be reused on restart within the same run directory -
            file = joinpath(folder, "fits", pf * "-" * string(fold))
            isfile(file * ".fit") && continue
            try

                # Suppress only the original progress messages -
                with_logger(NullLogger()) do

                    # Compute the paired statistics for this test split -
                    evaluate_fold(raw, parts, fold, file)
                end
            catch err

                # Keep failure details and halt on an implementation error -
                write(file * ".error", sprint(showerror, err))
                rethrow()
            end
        end
        println("Completed ", pf)
        flush(stdout)
    end
end

# The optional family count supports a small execution check of the locked panel -
evaluate(ARGS[1], length(ARGS) == 1 ? typemax(Int) : parse(Int, ARGS[2]))
