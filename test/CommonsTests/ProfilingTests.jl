module ProfilingTests

using Test
using SegregatedVMSSolver.Profiling
using SegregatedVMSSolver.Profiling: process_rank

csv_rows(path) = split.(readlines(path)[2:end], ',')

# Live log of one process, then a second "rank" one record behind it and a
# line still being written: the summary combines the records both have.
function main()
    @testset "profiling live log" begin
        dir = mktempdir()
        reset_profiling!()
        enable_profiling!(; live_dir=dir)
        record_memory!("phase a")
        record_krylov_iterations!(:velocity, 7)
        record_krylov_iterations!(:pressure, 5)
        record_time_step!(1, 0.1, 0.25, true, 3, 2)
        record_memory!("phase, b")
        disable_profiling!()
        reset_profiling!()

        rank = lpad(process_rank(), 4, '0')
        memory_file = joinpath(dir, "memory_rank$rank.csv")
        steps_file = joinpath(dir, "steps_rank$rank.csv")
        memory = csv_rows(memory_file)
        steps = csv_rows(steps_file)
        @test first.(memory) == ["phase a", "phase  b"]
        @test length(steps) == 1
        @test steps[1][[1, 2, 5, 6, 7, 8, 12]] == ["1", "0.1", "1", "3", "7", "5", "2"]
        @test parse(Float64, memory[1][3]) > 0 || !(Sys.islinux() || Sys.iswindows())

        # Disabled: nothing more is written.
        record_memory!("disabled")
        @test length(csv_rows(memory_file)) == 2

        # A second rank with one memory record less, and a partial line.
        open(joinpath(dir, "memory_rank9999.csv"), "w") do io
            println(io, readlines(memory_file)[1])
            println(io, readlines(memory_file)[2])
            print(io, "phase  b,1.0,12")
        end
        cp(steps_file, joinpath(dir, "steps_rank9999.csv"))

        memory_summary, steps_summary = summarize_profile(dir)
        total = csv_rows(memory_summary)
        @test length(total) == 1
        @test total[1][1] == "phase a"
        @test parse(Float64, total[1][3]) ≈ round(2 * parse(Float64, memory[1][3]) / 1024; digits=2) atol = 0.011
        step_total = csv_rows(steps_summary)
        @test length(step_total) == 1
        @test step_total[1][[1, 5, 6, 7, 8, 13]] == ["1", "1", "3", "7", "5", "2"]
        @test parse(Float64, step_total[1][9]) ≈ round(2 * parse(Float64, steps[1][9]) / 1024; digits=2) atol = 0.011

        # The summary files are not taken for rank files.
        @test summarize_profile(dir) == (memory_summary, steps_summary)
    end
end

end
