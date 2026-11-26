module SegregatedVMSSolverFFTWExt

# Spectra of the post-processing, loaded with FFTW: `using FFTW`.

using FFTW
using Statistics: mean
import SegregatedVMSSolver.ReadAirfoilResults: compute_PSD

"""
    compute_PSD(U, times)

Power spectral density of the turbulent kinetic energy of a probe: `U[k, j, c]`
is component `c` of the velocity at time `times[k]` and node `j` (see
`probe`). The energy ½ Σ_c (u_c - ū_c)² of each node is transformed, and the
spectra are averaged over the nodes. The times must be equally spaced.
Returns `(PSD, frequencies)`, both centred on the zero frequency.
"""
function compute_PSD(U::AbstractArray{<:Real,3}, times::AbstractVector)
    nt = size(U, 1)
    nt == length(times) || throw(DimensionMismatch("U has $nt time steps and times $(length(times))"))
    tke = 0.5 .* sum((U .- mean(U; dims=1)) .^ 2; dims=3)
    dt = times[2] - times[1]
    spectra = map(axes(tke, 2)) do j
        k̂ = fft(tke[:, j, 1])
        real(fftshift(k̂ .* conj(k̂) ./ nt))
    end
    return mean(spectra), collect(fftshift(fftfreq(nt, 1 / dt)))
end

end
