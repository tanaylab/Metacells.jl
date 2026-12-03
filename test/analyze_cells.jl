# Absorb a full repository of 7 cells projected on 2 metacells, given a focus repository of 3 of them, and return the
# metacell of each full cell. By default:
#
# - C1 keeps its focus metacell M1, although it was projected on M2.
# - C2 is absorbed into its projected M2.
# - C3 is deviant, and C4 is a base outlier, so neither has a metacell.
# - C5 is excluded, so it has no projected metacell, and no metacell.
# - C6 is an outlier of the focus repository, so it is absorbed into its projected M2 like any other cell.
# - C7 keeps its focus metacell M2, although its projection is deviant.
function absorbed_test_metacells(;
    projected_metacell_per_full_cell::Vector{String} = ["M2", "M2", "M1", "M1", "", "M2", "M1"],
    is_excluded_per_full_cell::Vector{Bool} = [false, false, false, false, true, false, false],
    focus_cell_names::Vector{String} = ["C7", "C1", "C6"],
    metacell_per_focus_cell::Vector{String} = ["M2", "M1", ""],
)::AbstractVector{<:AbstractString}
    full_daf = MemoryDaf(; name = "full!")
    add_axis!(full_daf, "cell", ["C$(index)" for index in 1:7])
    add_axis!(full_daf, "metacell", ["M1", "M2"])
    set_vector!(full_daf, "cell", "projected_metacell", projected_metacell_per_full_cell)
    set_vector!(full_daf, "cell", "is_excluded", is_excluded_per_full_cell)
    set_vector!(full_daf, "cell", "is_base_outlier", [false, false, false, true, false, false, false])
    set_vector!(full_daf, "cell", "is_deviant", [false, false, true, false, false, false, true])

    focus_daf = MemoryDaf(; name = "focus!")
    add_axis!(focus_daf, "cell", focus_cell_names)
    set_vector!(focus_daf, "cell", "metacell", metacell_per_focus_cell)

    compute_vector_of_metacell_per_cell_by_absorption!(; full_daf, focus_daf)
    return get_vector(full_daf, "cell", "metacell").array
end

nested_test("analyze_cells") do
    nested_test("compute_vector_of_metacell_per_cell_by_absorption") do
        nested_test("default") do
            @test absorbed_test_metacells() == ["M1", "M2", "", "", "", "M2", "M2"]
        end

        nested_test("!focus") do
            @test_throws "missing entry: C9" absorbed_test_metacells(; focus_cell_names = ["C7", "C1", "C9"])
        end

        nested_test("!metacell") do
            @test_throws "missing entry: M3" absorbed_test_metacells(; metacell_per_focus_cell = ["M2", "M3", ""])
        end

        nested_test("!excluded") do
            nested_test("projected") do
                @test_throws "an excluded cell has a projected metacell" absorbed_test_metacells(;
                    projected_metacell_per_full_cell = ["M2", "M2", "M1", "M1", "M1", "M2", "M1"],
                )
            end

            nested_test("kept") do
                @test_throws "an excluded cell has a focus metacell" absorbed_test_metacells(;
                    projected_metacell_per_full_cell = ["", "M2", "M1", "M1", "", "M2", "M1"],
                    is_excluded_per_full_cell = [true, false, false, false, true, false, false],
                )
            end
        end

        nested_test("!projected") do
            @test_throws "a cell to absorb has no projected metacell" absorbed_test_metacells(;
                projected_metacell_per_full_cell = ["M2", "", "M1", "M1", "", "M2", "M1"],
            )
        end
    end
end
