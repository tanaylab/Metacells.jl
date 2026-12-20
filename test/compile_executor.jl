# Run the compile test's cases (the workload's `COMPILE_CASES` on each of the `WORKLOAD_STORAGES`, then the canary) in a
# fresh process, as `julia --project=<package> --trace-compile=<trace> test/compile_executor.jl <trace>`. Each case
# writes its data sets, then makes its call. When anything compiles during a call (the `trace` grows), this prints
# `RAISED <case>.<storage>`, then the new lines of the trace. It first prints `CACHE <path>`, the compiled cache of the
# package it loaded.

using Metacells

import Metacells.Workloads.COMPILE_CASES
import Metacells.Workloads.WORKLOAD_STORAGES
import Metacells.Workloads.call_case
import Metacells.Workloads.open_dafs

# A matrix type which only this test defines, so no workload can cover it.
struct CanaryMatrix <: AbstractMatrix{Float32}
    matrix::Matrix{Float32}
end

function Base.size(canary::CanaryMatrix)::Tuple{Int, Int}
    return size(canary.matrix)
end

function Base.getindex(canary::CanaryMatrix, row_index::Int, column_index::Int)::Float32
    return canary.matrix[row_index, column_index]
end

function Base.strides(canary::CanaryMatrix)::Tuple{Int, Int}
    return strides(canary.matrix)
end

# Apply the `call` to the `arguments`, and print what it compiled, if anything, as the case named `case_name`. This
# isn't specialized on the `call` and the `arguments`. Otherwise, everything the call reaches without a dynamic dispatch
# would compile with this function, before the trace is measured.
function report_compiles(
    @nospecialize(call::Function),
    @nospecialize(arguments::Tuple),
    trace::AbstractString,
    case_name::AbstractString,
)::Any
    size_before = filesize(trace)
    result = call(arguments...)
    size_after = filesize(trace)
    if size_after > size_before
        println("RAISED $(case_name)")
        open(trace) do file
            seek(file, size_before)
            print(read(file, String))
            return nothing
        end
    end
    return result
end

function main(trace::AbstractString)::Nothing
    # The compiled cache of the package which this process loaded, since what compiles depends on it.
    println("CACHE $(Base.pkgorigins[Base.PkgId(Metacells)].cachepath)")

    # Compile `report_compiles` itself before the first case.
    report_compiles(identity, (nothing,), trace, "warmup")

    for compile_case in COMPILE_CASES
        for storage in WORKLOAD_STORAGES
            case_name = "$(compile_case.name).$(storage)"
            println("CASE $(case_name)")
            mktempdir() do directory
                # Writing the data isn't what a user does here, so what it compiles is ignored. The call is.
                daf_per_name = open_dafs(compile_case, storage, directory)
                report_compiles(call_case, (compile_case, daf_per_name), trace, case_name)
                return nothing
            end
        end
    end

    # The case which must always compile: a public function given a `CanaryMatrix`.
    println("CASE canary")
    report_compiles(rank_variables, (CanaryMatrix(Float32[1 2; 3 4; 5 6]),), trace, "canary")
    return nothing
end

main(ARGS[1])
