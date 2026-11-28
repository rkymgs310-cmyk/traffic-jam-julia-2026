"""
Optimal-velocity functions fitted to the 230 m circuit experiment, taken from
A. Nakayama et al., New J. Phys. 18, 043040 (2016),
https://doi.org/10.1088/1367-2630/18/4/043040.

Their form (eq. 7) is V(h) = alpha * tanh(beta * (h - h0)) + v0.
Parameters: Table D2. Cusps and backward velocity of the jam: Tables D1 and 4.
Sensitivity a = 1.8 /s: eq. (5), an approximate value that the paper applies to
all sessions (it is not fitted separately to each run).
Transcribed from the paper's text; check them against the paper.
"""
module Nakayama2016

export SENSITIVITY, RUNS, ov_keywords

const SENSITIVITY = 1.8

const RUNS = (
    (name = "Run(I)", alpha = 7.2, beta = 0.24, h0 = 7.5, v0 = 3.5,
     lower_cusp = (h = 5.6, v = 0.0), upper_cusp = (h = 14.2, v = 10.2),
     backward_speed = -6.7),
    (name = "Run(II)", alpha = 5.4, beta = 0.22, h0 = 8.8, v0 = 3.3,
     lower_cusp = (h = 5.4, v = 0.0), upper_cusp = (h = 14.0, v = 7.7),
     backward_speed = -4.9),
)

"""
Keywords for `OVMParams` that reproduce the fitted V(h) exactly. The project
form is vmax/2 * (tanh((h-hc)/w) + tanh(hc/w)) + offset.
"""
ov_keywords(r) = (max_speed = 2r.alpha, critical_gap = r.h0,
    transition_width = 1 / r.beta,
    velocity_offset = r.v0 - r.alpha * tanh(r.beta * r.h0))

end # module
