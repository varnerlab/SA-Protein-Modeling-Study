# Load only the dependencies of the archived Table S16 calculation -
using LinearAlgebra      # matrix operations and BLAS version
using Statistics         # historical means and sample standard deviations
using Random             # archived random streams
using MultivariateStats  # archived principal component model
using CSV                # historical table and replay records
using SHA                # verify the archived calculation before replay
using Logging            # suppress the original sequence previews

# Resolve all archived inputs independently of the working directory -
const CODE = dirname(dirname(@__DIR__))
const PFAM_DATA_DIR = joinpath(CODE, "pfam-families", "data")
const ORIGINAL = joinpath(CODE, "baselines", "run_consensus_baseline.jl")
const HISTORY = joinpath(CODE, "baselines", "data", "consensus_baseline_results.csv")
const DEST = joinpath(dirname(CODE), "reviews", "evidence-audit", "consensus", "replay")
const INPUT_HASH = "45ef3fcff2bb907695cf021aa123e3b35e25e41da8f6cc18c91d12a196eb317b"
const TABLE_HASH = "73d5bc5d436308ac23c338ae440f5ea0a7c1cfe062508d7796b900b0f78c4673"
const RECOVERED = NamedTuple[]
include(joinpath(CODE, "src", "Utilities.jl"))
include(joinpath(CODE, "src", "Protein.jl"))
include(joinpath(CODE, "src", "Reproducibility.jl"))

# Run the fixed historical calculation without its setup or output statements -
function replay()

    # Restrict the replay to the reviewed version of the original script and summary -
    source = read(ORIGINAL, String)
    @assert bytes2hex(sha256(source)) == INPUT_HASH
    @assert bytes2hex(sha256(read(HISTORY))) == TABLE_HASH
    start = first(findfirst("const FAMILIES =", source))
    stop = first(findfirst(r"(?m)^    @info \" +CN:", source))
    body = source[start:prevind(source, stop)] # stop after collecting both historical rows
    @assert !occursin("CSV.write", body)

    # Retain the local variables from the historical family loop before it ends -
    capture = """
        push!(RECOVERED, (; fam, X_hat, pca_model, L, sa_data, sa_pca, sigma_empirical,
                          consensus_noisy_pca, consensus_noisy_seqs))
    end
    """
    with_logger(NullLogger()) do

        # Preserve the original input filenames and suppress its preview of each sequence -
        Base.include_string(@__MODULE__, body * capture, ORIGINAL)
    end
end

# Compare all means and standard errors before calculating the corrected novelty -
function verify_history(rows)

    # Match rows by the two archived keys so file order cannot mask a mismatch -
    reference = Dict((r.Family, r.Method) => r for r in CSV.File(HISTORY))
    @assert length(unique((r.Family, r.Method) for r in rows)) == length(rows) == length(reference) == 16
    checks = NamedTuple[]

    # Compare all six columns of each row at full precision -
    for r in rows

        # Read the reference for this family and method -
        old = reference[(r.Family, r.Method)]

        # Keep both numbers and the absolute discrepancy in the audit trail -
        for field in (:KL_val, :KL_se, :Nov_val, :Nov_se, :SID_val, :SID_se)

            # Fail before exporting recovered records if the archived result changed -
            a, b = old[field], r[field]
            delta = abs(a - b)
            @assert delta <= 1e-10 (r.Family, r.Method, field, a, b, delta)
            push!(checks, (; family=r.Family, method=r.Method, field, archived=a, replay=b, delta))
        end
    end
    return checks
end

# Archive the verified control and the novelty of the two sets of final sequences -
function export_replay(checks)

    # Keep the control vectors in their original coordinate order and preserve SA file order -
    mkpath(DEST)
    scores = NamedTuple[]
    settings = NamedTuple[]
    @assert length(RECOVERED) == 8

    # Write one control record per archived draw with an unambiguous replay identifier -
    for x in RECOVERED

        # Check the sequence counts before aligning draw indices across files -
        n = length(x.consensus_noisy_seqs)
        @assert n == length(x.sa_data) == length(x.consensus_noisy_pca) == 150
        ids = [string(x.fam.id, "_control_", i) for i in 1:n]
        archive = [(id=ids[i], sequence=x.consensus_noisy_seqs[i],
                    vector=join(x.consensus_noisy_pca[i], " ")) for i in 1:n]
        CSV.write(joinpath(DEST, x.fam.id * ".csv"), archive)

        # Use the same projection and cosine distance for both final sequences -
        for i in 1:n

            # The two index columns identify records independently of the later matching -
            projected = project_to_pca(x.consensus_noisy_seqs[i], x.pca_model, x.L)
            score(v) = 1 - nearest_cosine_similarity(v, x.X_hat)
            push!(scores, (; family=x.fam.name, index=i, sa_id=x.sa_data[i][1], control_id=ids[i],
                           sa=score(x.sa_pca[i]), control=score(projected),
                           historical_control=score(x.consensus_noisy_pca[i])))
        end

        # Retain the original settings needed to interpret the recovered vectors -
        push!(settings, (; family=x.fam.name, pfam=x.fam.id, n, columns=x.L, dimension=size(x.X_hat, 1),
                          spread=x.sigma_empirical, retained_variance=R_pca, draw_seed=42,
                          historical_boot_seed=314, historical_boot_n=n_bootstrap, julia=string(VERSION),
                          blas=string(BLAS.get_config()), blas_threads=BLAS.get_num_threads()))
    end

    # Keep replay checks apart from the submitted baseline CSV -
    CSV.write(joinpath(DEST, "checks.csv"), checks)
    CSV.write(joinpath(DEST, "novelty.csv"), scores)
    CSV.write(joinpath(DEST, "settings.csv"), settings)
    println("Verified ", length(checks), " historical values. Maximum absolute error ", maximum(c.delta for c in checks))
end

# Complete the historical validation before releasing the records for matching -
replay()
export_replay(verify_history(rows))
