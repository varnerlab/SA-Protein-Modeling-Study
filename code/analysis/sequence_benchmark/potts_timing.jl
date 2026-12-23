# Load the benchmark definitions without starting its full set of fits -
using SHA # verify the driver before loading its numerical functions
const SOURCE = read(joinpath(@__DIR__, "evaluate.jl"), String)
@assert bytes2hex(sha256(SOURCE)) == "f707427e32fcb5ce2d8a050969a266e9454eb46a44e03cae52944d32d4c77357"
const BOUNDARY = first(findfirst("# The optional family count", SOURCE))
Base.include_string(@__MODULE__, SOURCE[1:prevind(SOURCE, BOUNDARY)], joinpath(@__DIR__, "evaluate.jl"))

# Measure SA from retained anonymous categories through the final 150 observations -
function measure_sa(train)

    # Include categorical preparation, principal components and the historical temperature choice -
    t0 = time_ns()
    table = [c == 0 ? '.' : AA_ALPHABET[c] for c in permutedims(train)] # zero marks an unobserved label
    memory, pca, width, _ = build_memory_matrix(table; pratio=R_pca)
    critical = find_entropy_inflection(memory; α=α_mix).β_star
    temperature = round(Int, max(2 * critical, 5))
    t1 = time_ns()

    # Include all chains and reconstruction, stopping before any test comparison -
    attention = run_sa_chains(memory, Float64(temperature))
    observed = categories(attention, pca, width)
    t2 = time_ns()
    return observed, (; fit_s=(t1-t0)/1e9, draw_s=(t2-t1)/1e9, total_s=(t2-t0)/1e9) # nanoseconds to seconds
end

# Reuse the frozen masks and compare all three SA count arrays against the original run -
function time_panel(folder, repeats)

    # Require a single Julia worker and the locked input manifests -
    @assert Threads.nthreads() == 1 && BLAS.get_num_threads() == 1

    # Compare the cohort, masks and test assignments to the benchmark checksums -
    for (file, expected) in (("cohort.csv", "553b6626f9201fd451e4bd21c429b32d71ef5838dcd94319a7120cd515463f65"),
                             ("fits.csv", "7a916e6ab621df6b8484ca0ceeed19384bbca7a81967616f1df02a35118a150f"),
                             ("coded_inputs.csv", "e9737bc2a1f307cdb7228601b4b6b628ab807a64b2cceb52b97842351f76ed54"),
                             ("partitions.csv", "6c834ced45a364f389c7c4b96c31086d117103f76e94b6945ca6f87d9ab7403b"))

        # Reject any change to the timing population or its masks -
        @assert bytes2hex(sha256(read(joinpath(OUT, file)))) == expected
    end

    # Select the lower median width in fold one of each primary sampling cell -
    cohort = [r for r in CSV.File(joinpath(OUT, "cohort.csv")) if r.panel == "primary"]
    fits = Dict(String(r.pfam) => r for r in CSV.File(joinpath(OUT, "fits.csv")) if r.fold == 1)
    dims = Dict(String(r.pfam) => r for r in CSV.File(joinpath(OUT, "coded_inputs.csv")))
    parts = collect(CSV.File(joinpath(OUT, "partitions.csv")))
    cells = sort(unique([(String(r.depth_band), String(r.length_band)) for r in cohort]))
    @assert length(cells) == 6
    records = NamedTuple[]

    # Use one timing case per depth and length combination -
    for cell in cells

        # Break equal-width ties by accession -
        ids = [String(r.pfam) for r in cohort if (r.depth_band, r.length_band) == cell]
        @assert length(ids) == 20
        pf = sort(ids; by=id -> (fits[id].width, id))[10] # tenth of twenty
        d, f = dims[pf], fits[pf]
        data = read(joinpath(folder, "inputs", pf * ".bin"))
        @assert bytes2hex(sha256(data)) == d.hash

        # Project held-out and training rows onto the original training columns -
        raw = reshape(data, d.rows, d.width)
        clean = ifelse.(raw .<= N_AA, raw, 0x00) # ambiguous categories are unobserved
        keep = parse.(Int, split(f.kept))
        cols = parse.(Int, split(f.columns))
        held = findall(==(1), [a.partition for a in parts if a.pfam == pf])
        train = permutedims(clean[keep, cols])
        test = permutedims(clean[held, cols])
        @assert isempty(intersect(keep, held)) && size(train) == (f.width, f.n)

        # Exclude the first execution for each family and verify every timed result -
        path = joinpath(folder, "fits", pf * "-1.counts")
        @assert bytes2hex(sha256(read(path))) == f.counts_sha256

        # Repeat the same calculation from the retained matrix each time -
        for rep in 0:repeats

            # Keep compilation, disk access and all count checks outside the measured interval -
            GC.gc()
            labels, seconds = measure_sa(train)

            # Compare the measured run to the saved benchmark -
            open(path, "r") do io

                # Skip the two natural comparison blocks preceding the SA counts -
                skip(io, 2 * sizeof(UInt16) * f.held * (f.held + f.n))

                # Check within-set, training and held-out comparisons in file order -
                for other in (labels, train, test)

                    # Verify every numerator and overlap count -
                    counts = comparisons(labels, other)
                    @assert read!(io, similar(counts)) == counts
                end
            end

            # Retain the measured repetitions only -
            rep == 0 && continue # warm-up
            push!(records, (; pfam=pf, fold=1, method="SA", rep, seconds...))
        end
    end

    # Keep pilot measurements out of the reported three-repeat timing table -
    CSV.write(joinpath(folder, "sa-times-$(repeats).csv"), records)
end

# Suppress alignment previews during serial measurement -
with_logger(NullLogger()) do

    # Run the pilot or the full set of timed repetitions -
    time_panel(ARGS[1], parse(Int, ARGS[2]))
end
