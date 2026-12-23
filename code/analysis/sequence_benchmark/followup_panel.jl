# Load the archived measurement and comparison functions without running the earlier timing panel -
using SHA # authenticate the frozen numerical code
const TIMING = joinpath(@__DIR__, "potts_timing.jl")
const ORIGINAL = read(TIMING, String)
@assert bytes2hex(sha256(ORIGINAL)) == "a7a44418d45aa1c3c3075cc33e2f43fb49628addde55cad2d4ef1c6016cbe12b"
Base.include_string(@__MODULE__, first(split(ORIGINAL, "# Reuse the frozen masks"; limit=2)), TIMING)

# Reject any change to the archived categorical samples, folds or analysis plan -
const REFERENCE = joinpath(OUT, "intact")
const MANIFEST = joinpath(REFERENCE, "data", "inputs.csv")
const FITS = joinpath(REFERENCE, "fits.csv")
@assert bytes2hex(sha256(read(MANIFEST))) == "94ae69403f2ee06528eb3986b651607cce1c232002aa22b66d746033c26eccba"
@assert bytes2hex(sha256(read(FITS))) == "05876549971531e70a0bd4e6427620b3ffcfc6a81b60283d00ef8ad95c91c81d"
@assert bytes2hex(sha256(read(joinpath(OUT, "followup", "plan.md")))) == "bd0673c226f331e5085615cbf9be6bbf119494e1a80bc5e815a3bf064781e923"
const DIMENSIONS = Dict(String(r.pfam) => r for r in CSV.File(MANIFEST))
const CASES = collect(CSV.File(FITS))

# Read a fixed split and verify that every training observation survived the mask -
function panel_data(folder, fit)

    # Verify the original categorical bytes and the held-out indices -
    pf = String(fit.pfam)
    row = DIMENSIONS[pf]
    data = read(joinpath(folder, "inputs", pf * ".bin"))
    @assert bytes2hex(sha256(data)) == row.sha256
    raw = reshape(data, row.rows, row.width)
    held = findall(==(fit.fold), parse.(Int, split(row.folds)))
    keep = parse.(Int, split(fit.kept))
    cols = parse.(Int, split(fit.columns))
    @assert keep == setdiff(axes(raw, 1), held)

    # Exclude only positions that have no observed label anywhere in training -
    train = permutedims(raw[keep, cols])
    test = permutedims(raw[held, cols])
    @assert count(!iszero, train) == fit.training_labels
    @assert size(train) == (fit.width, fit.n) && size(test) == (fit.width, fit.held)
    path = joinpath(folder, "fits", pf * "-" * string(fit.fold) * ".counts")
    bytes = read(path)
    @assert bytes2hex(sha256(bytes)) == fit.counts_sha256
    return train, test, bytes
end

# Require every numerator and overlap count to agree with the intact replay -
function check_sa(bytes, labels, train, test)

    # Skip the two reference blocks before the three SA blocks -
    io = IOBuffer(bytes)
    h, n = size(test, 2), size(train, 2)
    skip(io, 2 * sizeof(UInt16) * h * (h + n)) # two integer counts per pair

    # Check the within-output, training and test comparisons in file order -
    for other in (labels, train, test)

        # Recompute both counts independently of any correlation or timing calculation -
        counts = comparisons(labels, other)
        @assert read!(io, similar(counts)) == counts
    end
end

# Select the six lower-median cases using the intact widths for the first fold -
function timing_cases()

    # Keep the original depth and length cells even if an individual row was set aside -
    cohort = joinpath(OUT, "cohort.csv")
    @assert bytes2hex(sha256(read(cohort))) == "553b6626f9201fd451e4bd21c429b32d71ef5838dcd94319a7120cd515463f65"
    cells = Dict(String(r.pfam) => (String(r.depth_band), String(r.length_band))
                 for r in CSV.File(cohort) if r.panel == "primary")
    selected = Int[]

    # Rank by width and resolve ties by Pfam accession -
    for cell in sort(unique(collect(values(cells))))

        # Select the tenth of the twenty primary cases in this cell -
        ids = findall(f -> f.panel == "primary" && f.fold == 1 && cells[String(f.pfam)] == cell, CASES)
        @assert length(ids) == 20
        push!(selected, sort(ids; by=i -> (CASES[i].width, String(CASES[i].pfam)))[10])
    end
    @assert length(selected) == 6
    return CASES[selected]
end

# Measure SA and exclude warm-up, disk access and verification from all timed repetitions -
function serial_times(folder)

    # Keep both the Julia scheduler and BLAS single-threaded -
    @assert Threads.nthreads() == 1 && BLAS.get_num_threads() == 1
    results = NamedTuple[]

    # Start every repetition from the same intact training table -
    for f in timing_cases()

        # Verify the reference before measuring the first repetition -
        train, test, bytes = panel_data(folder, f)

        # Use four executions to obtain three measurements after warm-up -
        for rep in 0:3

            # The original routine times only fitting and the 150 observations -
            GC.gc()
            labels, seconds = measure_sa(train)
            check_sa(bytes, labels, train, test)
            rep == 0 && continue # compilation and warm-up
            push!(results, (; pfam=String(f.pfam), fold=1, method="SA", rep, seconds...))
        end
    end
    CSV.write(joinpath(folder, "sa_times.csv"), results)
end
