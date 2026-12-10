# push!(LOAD_PATH,joinpath("..","src"))

using Documenter, DocumenterCitations, SegregatedVMSSolver


bib = CitationBibliography(joinpath(@__DIR__, "src", "docs.bib"); style=:numeric)


makedocs(;plugins=[bib],
    sitename = "SegregatedVMSSolver.jl",
    # assets/logo.svg and assets/logo-dark.svg already show the name
    format = Documenter.HTML(sidebar_sitename = false,
        inventory_version = string(pkgversion(SegregatedVMSSolver))),
    modules = [SegregatedVMSSolver],
    pages = [
        "Introduction" => "index.md",
        "Parameters Guide" => [
        "User Parameters"=>"user_params.md",
        "Simulation Parameters" => "sim_params.md"],

        "MPI Run" => "mpi.md",
        "Examples" =>[
        "Overview" => "Cases/examples.md",
        "Taylor–Green Vortex 2D" => "Cases/taylorgreen2D.md",
        "Taylor–Green Vortex 3D" => "Cases/taylorgreen3D.md",
        "Lid-Driven Cavity Flow" => "Cases/liddriven.md",
        "Cylinder" => "Cases/cylinder.md",
        "Airfoil" => "Cases/airfoil.md",
        "Create Your Own Case" => "create_case.md",
        ],
        "Theory"=>[
            "Incompressible Navier–Stokes" => "Theory/NS_inc.md",
            "Finite Element Method" => "Theory/FEMTheory.md",
            "SUPG and VMS Stabilization" => "Theory/SUPG_VMS_stab.md",
            "Error and Parallelization" => "Theory/Errors.md"],
        "Tools" => [
        "Visualization" => "Tools/visualization.md",
        "Post-Processing" => "Tools/post_proc.md",
        "Checkpoint and Restart" => "Tools/checkpoint.md",
        "Profiling" => "Tools/profiling.md",
        "Turbulent Inflow" => "Tools/inflow.md",
        "Boundary Layer Initialization" => "Tools/blinit.md"],
        "API Reference" => [
            "Overview" => "API/index.md",
            "Parameters" => "API/parameters.md",
            "Problem Setup" => "API/setup.md",
            "Equations and Matrices" => "API/equations.md",
            "Linear Solvers and Time Loop" => "API/solve.md",
            "Output" => "API/output.md",
            "Profiling" => "API/profiling.md",
            "Post-Processing" => "API/postprocessing.md",
            "Wall Distance" => "API/walldistance.md"],
        "Publications" => "publications.md",
        "References" => "references.md",
    ],
)

deploydocs(
    repo = "github.com/carlodev/SegregatedVMSSolver.jl",
    push_preview = true,
)


#julia --project make.jl