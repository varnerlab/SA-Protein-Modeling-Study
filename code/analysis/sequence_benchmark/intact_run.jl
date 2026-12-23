# Load the same six comparisons and change only which training observations enter each fit -
using SHA # verify the Julia source and the anonymous input files
const DRIVER = joinpath(@__DIR__, "evaluate.jl")
const ARCHIVE = read(DRIVER, String)
@assert bytes2hex(sha256(ARCHIVE)) == "d592ec44b1e938ddbafc048f56d6234816a9178e6d1e2bd7424586bc8fde9aaf"

# Keep every training row and all columns with a training observation -
const BEFORE = first(split(ARCHIVE, "    cols = findall("; limit=2))
const AFTER = last(split(ARCHIVE, "    @assert !isempty(cols)"; limit=2))
const MASK = """
    cols = findall(j -> any(!iszero, view(raw, pool, j)), axes(raw, 2))
    keep = pool
    @assert !isempty(cols)"""
const FIT = first(split(BEFORE * MASK * AFTER, "# Load only the cohort"; limit=2))

# Count occupied positions directly before the archived comparison discards the categorical rows -
function occupancy(file, method, train, labels, raw)

    # Classify each position by the fraction of training rows with an observation -
    support = vec(sum(!iszero, train; dims=2))
    n = size(train, 2)
    sparse = 2 .* support .<= n # up to half of training rows observed
    rare = 10 .* support .<= n # up to one tenth observed
    lengths = vec(sum(!iszero, labels; dims=1))
    limit = maximum(sum(!iszero, raw; dims=2)) # longest eligible interval across the five partitions

    # Retain counts by support band, without storing output labels or site identities -
    summary = NamedTuple[]
    for (band, mask) in (("up_to_10", rare), ("over_10_to_50", sparse .& .!rare), ("over_50", .!sparse))

        # Record both denominators so wide alignments can contribute in proportion to their size -
        push!(summary, (; method, band, columns=count(mask), train_observed=sum(support[mask]),
                        train_total=n * count(mask), output_observed=count(!iszero, labels[mask,:]),
                        output_total=size(labels, 2) * count(mask)))
    end

    # Check that the bands partition the output before saving the length comparison once per method -
    @assert sum(row.output_observed for row in summary) == sum(lengths)
    stat = (; method, limit, longer=count(>(limit), lengths), occupied=sum(lengths))
    CSV.write(file * "." * method * ".support", summary)
    CSV.write(file * "." * method * ".length", [stat])
end

# Insert the diagnostic immediately after checking the dimensions of each comparison -
const MARK = "@assert size(labels) == (width, S)"
@assert count(MARK, FIT) == 1
const BODY = replace(FIT, MARK => MARK * "\n            occupancy(file, method, train, labels, raw)")
Base.include_string(@__MODULE__, BODY, DRIVER)

# Verify the intact inputs before computing any fold statistics -
function run_intact(folder)

    # Check that the manifest fixes every family, row, partition and label table -
    path = joinpath(OUT, "intact", "data", "inputs.csv")
    @assert bytes2hex(sha256(read(path))) == "94ae69403f2ee06528eb3986b651607cce1c232002aa22b66d746033c26eccba"
    rows = collect(CSV.File(path))
    @assert length(rows) == 135
    mkdir(joinpath(folder, "fits")) # never load counts from an earlier analysis

    # Assign one work item to each family to keep the five fits in the same order -
    Threads.@threads :dynamic for i in eachindex(rows)

        # Check the relabeled alignment against the hash reconstructed from the seed -
        row = rows[i]
        pf = String(row.pfam)
        data = read(joinpath(folder, "inputs", pf * ".bin"))
        @assert bytes2hex(sha256(data)) == row.sha256
        raw = reshape(data, row.rows, row.width) # columns are contiguous in the binary input
        parts = parse.(Int, split(row.folds))
        @assert maximum(raw) <= N_AA && length(parts) == row.rows && sort(unique(parts)) == collect(1:5)

        # Record the pair counts using row numbers in the intact input manifest -
        for fold in 1:5

            # Disable archived progress messages while keeping failures visible -
            file = joinpath(folder, "fits", pf * "-" * string(fold))
            with_logger(NullLogger()) do

                # Store only counts and fit summaries for the training-supported columns -
                evaluate_fold(raw, parts, fold, file)
            end
        end
    end
end

# Run on the anonymous tables staged by intact.py -
run_intact(only(ARGS))
