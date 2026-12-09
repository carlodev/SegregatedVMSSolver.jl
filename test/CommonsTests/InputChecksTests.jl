module InputChecksTests

using Test
using MPI
using Serialization
using SegregatedVMSSolver
using SegregatedVMSSolver.InputChecks: input_problems, merge_problems, ranks_string

const MODELS = joinpath(@__DIR__, "..", "..", "models")
const RESTARTS = joinpath(@__DIR__, "..", "..", "restarts")

function case_with(; meshp=MeshParameters((2, 2), 2; N=4, L=0.5), initialp=InitialParameters(),
    exportp=ExportParameters(printmodel=false), solverp=SolverParameters())
    timep = TimeParameters(t0=0.0, dt=0.1, tF=0.3)
    simparams = SimulationParameters(timep, PhysicalParameters(Re=1000), solverp, exportp, initialp)
    return LidDriven(meshp, simparams, StabilizedProblem())
end

gmsh_case(file; rank_partition=(2, 2)) = case_with(meshp=MeshParameters(rank_partition, 2, file))
restart_case(file; kwargs...) = case_with(initialp=InitialParameters(file; kwargs...))

# The single problem found, or the list if there are several.
function only_problem(simcase; kwargs...)
    problems = input_problems(simcase; kwargs...)
    return length(problems) == 1 ? problems[1] : problems
end

function main()
    @testset "Input checks" begin
        @testset "partition and processes" begin
            @test isempty(input_problems(case_with()))
            @test isempty(input_problems(case_with(); nranks=4))
            p = only_problem(case_with(); nranks=3)
            @test occursin("(2, 2) is 4 parts", p) && occursin("3 MPI processes", p)
            # One number of parts per direction for a Cartesian mesh.
            meshp = MeshParameters((2, 2, 1), 2, CartesianMeshParams([4, 4], [0.5, 0.5]))
            @test occursin("one number of parts per direction", only_problem(case_with(; meshp)))
            meshp = MeshParameters((2, 0), 2, CartesianMeshParams([4, 4], [0.5, 0.5]))
            @test occursin("positive integer", only_problem(case_with(; meshp)))
            # An integer is the number of parts of a Gmsh mesh.
            mesh = joinpath(MODELS, "DU89_2D_A1_M.msh")
            @test MeshParameters(4, 2, mesh).rank_partition == (4, 1)
            @test MeshParameters(4, 3, mesh).rank_partition == (4, 1, 1)
            @test isempty(input_problems(gmsh_case(mesh; rank_partition=4); nranks=4))
        end

        @testset "mesh file" begin
            @test isempty(input_problems(gmsh_case(joinpath(MODELS, "DU89_2D_A1_M.msh"))))
            mktempdir() do dir
                missing_mesh = joinpath(dir, "none.msh")
                @test only_problem(gmsh_case(missing_mesh)) == "mesh file $missing_mesh not found"
                @test occursin("working directory", only_problem(gmsh_case("none.msh")))
                @test occursin("is a folder", only_problem(gmsh_case(dir)))
                empty = joinpath(dir, "empty.msh")
                touch(empty)
                @test occursin("is empty", only_problem(gmsh_case(empty)))
            end
        end

        @testset "restart file" begin
            @test isempty(input_problems(restart_case(joinpath(RESTARTS, "BL_DU89_2D_A1_M.csv"))))
            @test occursin("no file given", only_problem(case_with(initialp=InitialParameters(restart=true))))
            mktempdir() do dir
                csv(name, text) = (file = joinpath(dir, name); write(file, text); file)
                @test occursin("not found", only_problem(restart_case(joinpath(dir, "none.csv"))))
                @test occursin("no data rows", only_problem(restart_case(csv("header.csv", "x,y,uh_0,uh_1\n"))))

                good = csv("good.csv", "x,y,uh_0,uh_1,ph\n0,0,1,0,0\n1,0,1,0.1,0.2\n")
                @test isempty(input_problems(restart_case(good)))
                @test isempty(input_problems(restart_case(good; restart_velocity=["uh_0", "uh_1"], restart_pressure="ph")))
                # The columns asked for are not in the file.
                @test startswith(only_problem(restart_case(good; restart_velocity="uh_avg")), "restart file $good: no columns uh_avg_0")
                @test occursin("no column pp", only_problem(restart_case(good; restart_pressure="pp")))
                @test only_problem(restart_case(good; restart_velocity=["uh_0"])) ==
                      "restart file $good: restart_velocity: 2 or 3 column names"

                @test occursin("no velocity", only_problem(restart_case(csv("novel.csv", "x,y,p\n0,0,0\n"))))
                @test occursin("no coordinates", only_problem(restart_case(csv("nocoord.csv", "a,b,uh_0,uh_1\n0,0,1,0\n"))))
                p = only_problem(restart_case(csv("text.csv", "x,y,uh_0,uh_1\n0,0,fast,0\n")))
                @test occursin("uh_0 is not numeric", p)
                # No pressure column: p = 0, not a problem.
                @test isempty(input_problems(restart_case(csv("nop.csv", "x,y,u,v\n0,0,1,0\n"))))
            end
        end

        @testset "checkpoint" begin
            interval = case_with(exportp=ExportParameters(printmodel=false, checkpoint_interval=3),
                solverp=SolverParameters(matrix_freq_update=2))
            @test occursin("multiple of matrix_freq_update", only_problem(interval))
            mktempdir() do dir
                checkpoint_case(path) = case_with(initialp=InitialParameters(checkpoint=path))
                @test occursin("checkpoint folder", only_problem(checkpoint_case(joinpath(dir, "none"))))
                @test occursin("no checkpoint in", only_problem(checkpoint_case(dir)))
                info(n) = open(io -> serialize(io, (; ntime=7, tn=0.07, nparts=n)), joinpath(dir, "checkpoint.jls"), "w")
                info(2)
                @test occursin("written by 2 parts, rank_partition has 4", only_problem(checkpoint_case(dir)))
                info(4)
                touch.(joinpath.(dir, ["part_1.jls", "part_2.jls"]))
                @test occursin("no file for the parts 3-4", only_problem(checkpoint_case(dir)))
                touch.(joinpath.(dir, ["part_3.jls", "part_4.jls"]))
                @test isempty(input_problems(checkpoint_case(dir)))
            end
        end

        @testset "check_inputs" begin
            @test check_inputs(case_with(); nranks=4) === nothing
            mktempdir() do dir
                simcase = case_with(meshp=MeshParameters((2, 2), 2, joinpath(dir, "none.msh")),
                    initialp=InitialParameters(joinpath(dir, "none.csv")))
                e = try
                    check_inputs(simcase; nranks=8)
                catch e
                    e
                end
                @test e isa InvalidInputs
                @test length(e.problems) == 3 # processes, mesh file, restart file
                message = sprint(showerror, e)
                @test startswith(message, "InvalidInputs: 3 problems")
                @test all(p -> occursin(p, message), e.problems)
            end

            # One process: the collective check throws on process 0.
            MPI.Initialized() || MPI.Init()
            comm = MPI.COMM_WORLD
            if MPI.Comm_size(comm) == 1
                @test check_inputs(case_with(meshp=MeshParameters((1, 1), 2; N=4, L=0.5)), comm) === nothing
                @test_throws InvalidInputs check_inputs(case_with(), comm)
            end
        end

        @testset "problems of all the processes" begin
            @test ranks_string([0, 1, 2, 5, 7, 8]) == "0-2, 5, 7-8"
            found = [("n0", ["a", "b"]), ("n1", ["a"]), ("n1", ["a", "c"]), ("n2", ["c"])]
            @test merge_problems(found) == ["a (on processes 0-2 of 4, hosts n0, n1)",
                "b (on process 0 of 4, host n0)", "c (on processes 2-3 of 4, hosts n1, n2)"]
            @test merge_problems([("n0", ["a"]), ("n1", ["a"])]) == ["a"]
        end
    end
end

end
