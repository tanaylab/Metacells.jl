# The workload cases which still compile, until the workload covers them, each with the exact `precompile(...)` lines of
# the trace it may compile. It shrinks to empty. A compile shows under the first case which needs it, so covering one
# may move a gap to a later case. The test fails if a case compiles a line which isn't listed here. It also fails if a
# listed line no longer compiles. That line must then be removed, and so must a case with no lines left.
const KNOWN_COMPILE_GAPS = Dict{String, Vector{String}}()

# The trace lines which each case compiled, from the `output` of the compile executor: the lines which follow its
# `RAISED <case>` line.
function compiled_lines_per_case(output::AbstractString)::Dict{String, Vector{String}}
    lines_per_case = Dict{String, Vector{String}}()
    case_lines = nothing
    for line in split(output, "\n")
        if startswith(line, "RAISED ")
            case_lines = get!(lines_per_case, String(split(line)[2]), String[])
        elseif startswith(line, "CASE ")
            case_lines = nothing
        elseif case_lines !== nothing && startswith(line, "precompile(")
            push!(case_lines, String(line))
        end
    end
    return lines_per_case
end

nested_test("workloads") do
    nested_test("run_workload") do
        @test Metacells.Workloads.run_workload() === nothing
    end

    # Every case runs on a memory data set, and on each of the workload storages.
    nested_test("cases") do
        for compile_case in Metacells.Workloads.COMPILE_CASES
            for storage in ["memory"; Metacells.Workloads.WORKLOAD_STORAGES]
                nested_test("$(compile_case.name).$(storage)") do
                    Metacells.Workloads.run_case(compile_case, storage)
                    @test true
                end
            end
        end
    end

    # The cells' UMIs stored dense are an error naming the matrix, in each case whose computation reads them.
    nested_test("dense_cells_UMIs") do
        message = chomp("""
                        the matrix: UMIs
                        for the rows axis: gene
                        for the columns axis: cell
                        is not sparse
                        """)
        for compile_case in Metacells.Workloads.COMPILE_CASES
            nested_test(compile_case.name) do
                daf_per_name = Metacells.Workloads.open_dafs(compile_case, "memory", "")
                for daf in values(daf_per_name)
                    if has_matrix(daf, "gene", "cell", "UMIs")
                        UMIs_per_gene_per_cell = Matrix(get_matrix(daf, "gene", "cell", "UMIs"; relayout = false).array)
                        set_matrix!(daf, "gene", "cell", "UMIs", UMIs_per_gene_per_cell; overwrite = true)
                    end
                end
                try
                    Metacells.Workloads.call_case(compile_case, daf_per_name)
                    @test true
                catch exception
                    @test exception isa ErrorException && contains(exception.msg, message)
                end
            end
        end
    end

    # Only the canary compiles in a fresh process, which loads the package as a user does (and the known gaps, until
    # the workload covers them).
    nested_test("compiles") do
        mktempdir() do directory
            trace = joinpath(directory, "trace.jl")
            julia = Base.julia_cmd().exec[1]
            package = dirname(@__DIR__)
            executor = joinpath(@__DIR__, "compile_executor.jl")
            # Debug logging compiles code (e.g. progress bars) a user's session doesn't, so it is off, as for a user.
            # The compile report of `METACELLS_TRACE_COMPILE` needs a trace with timing, which this one isn't, so it is
            # off too.
            flags = `--project=$(package) --startup-file=no --threads=4 --trace-compile=$(trace)`
            environment = ("JULIA_DEBUG" => "", "METACELLS_TRACE_COMPILE" => nothing)
            output = read(addenv(`$(julia) $(flags) $(executor) $(trace)`, environment...), String)
            lines_per_case = compiled_lines_per_case(output)
            unlisted_lines = sort!([
                "$(case_name): $(line)" for (case_name, lines) in lines_per_case for
                line in lines if case_name != "canary" && !(line in get(KNOWN_COMPILE_GAPS, case_name, String[]))
            ])
            uncompiled_lines = sort!([
                "$(case_name): $(line)" for (case_name, lines) in KNOWN_COMPILE_GAPS for
                line in lines if !(line in get(lines_per_case, case_name, String[]))
            ])
            if !haskey(lines_per_case, "canary") || !isempty(unlisted_lines)
                print(output)
            end
            @test haskey(lines_per_case, "canary")
            @test unlisted_lines == String[]
            @test uncompiled_lines == String[]
            return nothing
        end
    end
end
