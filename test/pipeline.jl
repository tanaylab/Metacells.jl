import Metacells.Pipeline.round_prefix

nested_test("pipeline") do
    nested_test("import_base_metacells") do
        # A zip repository is append-only, so the metacell of each cell is written once.
        for is_zip in (false, true)
            nested_test(is_zip ? "zip" : "memory") do
                mktempdir() do path
                    cells_daf = MemoryDaf(; name = "cells!")
                    add_axis!(cells_daf, "cell", ["C$(index)" for index in 1:7])
                    metacells_daf = if is_zip
                        ZipDaf(joinpath(path, "metacells.daf.zip"), "w+"; name = "metacells!")
                    else
                        MemoryDaf(; name = "metacells!")
                    end
                    add_axis!(metacells_daf, "cell", ["C$(index)" for index in 1:7])
                    import_base_metacells!(;
                        cells_daf,
                        metacells_daf,
                        metacell_per_cell = ["M1", "M1", "M1", "M1", "M2", "M2", "Outliers"],
                        empty_metacells = "Outliers",
                        min_cells_in_metacell = 4,
                    )
                    @test get_vector(metacells_daf, "cell", "metacell") == ["M1", "M1", "M1", "M1", "", "", ""]
                    @test get_vector(cells_daf, "cell", "is_base_outlier") ==
                          [false, false, false, false, true, true, true]
                    return nothing
                end
            end
        end
    end

    nested_test("round_prefix") do
        nested_test("single") do
            @test round_prefix("B", 0) == "B"
            @test round_prefix("B", 1) == "C"
            @test round_prefix("B", 10) == "L"
            @test round_prefix("M", 1) == "N"
            @test round_prefix("M", 10) == "W"
        end

        nested_test("double") do
            @test round_prefix("B", 11) == "BB"
            @test round_prefix("B", 12) == "BC"
            @test round_prefix("B", 22) == "CB"
            @test round_prefix("B", 131) == "LL"
        end

        nested_test("triple") do
            @test round_prefix("B", 132) == "BBB"
        end

        nested_test("!letter") do
            @test_throws "the base prefix: BB is not a single letter" round_prefix("BB", 1)
        end

        nested_test("!room") do
            @test_throws "invalid base prefix: Q" round_prefix("Q", 1)
        end
    end

    nested_test("sharpening_rounds") do
        daf = MemoryDaf(; name = "memory!")

        nested_test("!overlap") do
            @test_throws "overlapping metacells prefix: F and blocks prefix: B" sharpening_rounds(;
                initial_daf = daf,
                base_daf = daf,
                score_daf = daf,
                directory = "unused",
                metacells_prefix = "F",
            )
        end

        nested_test("prefixes") do
            rounds = sharpening_rounds(; initial_daf = daf, base_daf = daf, score_daf = daf, directory = "unused")
            sharpening_round, _ = iterate(rounds)
            @test sharpening_round.index == 1
            @test sharpening_round.previous_daf === daf
            @test sharpening_round.metacells_prefix == "N"
            @test sharpening_round.blocks_prefix == "C"
        end

        nested_test("!run") do
            rounds = sharpening_rounds(; initial_daf = daf, base_daf = daf, score_daf = daf, directory = "unused")
            _, index = iterate(rounds)
            @test_throws "the sharpening round: 1 was not run" iterate(rounds, index)
        end
    end
end
