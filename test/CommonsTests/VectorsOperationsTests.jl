module VectorsOperationsTests

using Test
using Gridap
using SegregatedVMSSolver
using SegregatedVMSSolver.ParametersDef
using SegregatedVMSSolver.VectorsOperations
using SegregatedVMSSolver.VectorsOperations: time_window_steps

# The time-average window, with bounds on and off the time grid.
function test_time_window_steps()
    time_step = collect(0.0+0.01:0.01:0.1)
    @test time_window_steps(time_step, (0.03, 0.06)) == (3, 6)
    @test time_window_steps(time_step, (0.025, 0.065)) == (3, 6)
    @test time_window_steps(time_step, (0.1 + 0.2 - 0.27, 0.06)) == (3, 6) # 0.030000000000000027
    @test time_window_steps(time_step, (0.0, 0.1)) == (1, 10)
end

# Average of a field equal to k at step k, over a window that is not on the
# time grid: steps 3 to 6, average 4.5.
function test_update_time_average(P)
    timep = TimeParameters(t0=0.0, dt=0.01, tF=0.1, time_window=(0.025, 0.065))
    time_step = collect(timep.t0+timep.dt:timep.dt:timep.tF)
    ph_avg = interpolate_everywhere(0.0, P)
    for (ntime, tn) in enumerate(time_step)
        ph = interpolate_everywhere(Float64(ntime), P)
        ph_avg = update_time_average(ph, ph_avg, P, tn, ntime, time_step, timep)
    end
    values = get_free_dof_values(ph_avg)
    @test all(v -> isapprox(v, 4.5; atol=1e-12), collect(values))
end

function main(params)
    test_time_window_steps()
    test_update_time_average(params[:P](0.0))
end

end
