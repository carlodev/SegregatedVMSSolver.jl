module CreateVtuTests

using Test
using SegregatedVMSSolver.CreateVtu

# The files the solver writes for one time step: a .pvtu and the folder of
# its pieces.
function write_step(dir, case, t)
    touch(joinpath(dir, "$(case)_$(t)_.vtu.pvtu"))
    mkpath(joinpath(dir, "$(case)_$(t)_.vtu"))
end

datasets(pvd) = [(m[1], m[2]) for m in eachmatch(r"timestep=\"([^\"]+)\" part=\"0\" file=\"([^\"]+)\"", read(pvd, String))]

mktempdir() do root
    results = joinpath(root, "Results_vtu")
    mkpath(results)
    for t in (0.1, 0.02, 1.0e-5, 1.5)
        write_step(results, "Airfoil", t)
    end
    touch(joinpath(results, "notes.txt")) # not a solution file

    @testset "one case" begin
        pvd = create_pvd_file(results)
        @test pvd == joinpath(root, "Airfoil.pvd")
        @test datasets(pvd) == [("1.0e-5", "Results_vtu/Airfoil_1.0e-5_.vtu.pvtu"),
                                ("0.02", "Results_vtu/Airfoil_0.02_.vtu.pvtu"),
                                ("0.1", "Results_vtu/Airfoil_0.1_.vtu.pvtu"),
                                ("1.5", "Results_vtu/Airfoil_1.5_.vtu.pvtu")]
        @test first.(datasets(create_pvd_file(results; step=2))) == ["1.0e-5", "0.1"]
        @test create_vtu_file(results) == pvd # former name
    end

    @testset "several cases" begin
        write_step(results, "TaylorGreen{Periodic}", 0.5)
        @test_throws ErrorException create_pvd_file(results)
        pvd = create_pvd_file(results; case="TaylorGreen{Periodic}", pvd_file=joinpath(results, "tgv.pvd"))
        @test datasets(pvd) == [("0.5", "TaylorGreen{Periodic}_0.5_.vtu.pvtu")]
    end

    @testset "errors" begin
        @test_throws ErrorException create_pvd_file(mktempdir(root))
        @test_throws ArgumentError create_pvd_file(results; case="Airfoil", step=0)
    end
end

end #end module
