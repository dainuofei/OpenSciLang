# One pair of C4_370 relaxation spectra admits two different assignments of time changes

## Method

Take C4_370 from [Deng et al., Fig. 6](https://doi.org/10.1038/s41467-026-77607-9). B and C denote the formulations in 6b and 6c. We read A5:C43 from `Figure 6b` and `Figure 6c` in the [publisher workbook](https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-026-77607-9/MediaObjects/41467_2026_77607_MOESM4_ESM.xlsx). Each side has 39 angular frequencies and two moduli, storage and loss, for 156 components in total. Inferred spectra in the workbook were excluded from validation. Sampled loss maxima occur at 0.95094 rad/s for B and 0.30071 rad/s for C.

In a generalized Maxwell model, a branch with time $\tau$ and stiffness $g$ contributes $gx^2/(1+x^2)$ and $gx/(1+x^2)$ at $x=\omega\tau$, with independent nonnegative equilibrium springs and dashpots on each side. The project previously used linear programming to find feasible spectra. This replay uses one fixed construction without refitting.

## Evidence

The [construction](../files/hydrogel-endpoints/collision.json) has 22 edges. Index $i$ stands for a time of $4^{(i-58)/10}$ s. Each edge $i\to j$ with modulus share $m$ adds $m/s$ at $i$ in B and $m$ at $j$ in C, with common gain $s=6.689445820481122$. The first two `base` entries are B equilibrium modulus and viscosity multiplied by $s$, the last two are C values.

- Following edges, every stiffness share is multiplied by $s$, and each time stays fixed or increases by at most a factor of 4.
- Summing by index on each side gives exactly the same 16 nonzero time locations. Matching identical indices instead leaves all times fixed, with stiffness ratios between 3.573422 and 13.936346.

Each assignment has exactly the same total branch and background response on each side. Even complete frequency coverage of the individual fixed states cannot choose the assignment. Equality follows from a summation identity. The maximum componentwise relative residual against the workbook is a numerical result of 14.800000078%.

As a model test, start at rest and apply strain $A[\sin(0.06t)-\sin(6t)+0.099\sin(60t)]$ for $-2\pi/0.06\le t\le0$, with $A>0$. Solve $\dot z+z/\tau=\dot\gamma$ for each terminal spring strain. For an instantaneous B to C switch at time 0 with inherited strain and no additional stress, the immediate stress divided by $A$ is **+48.92 Pa and −75.56 Pa**, respectively, for the fixed-time and edge assignments. If added stiffness enters stress-free, both can give −11.30 Pa.

In the [attachment directory](../files/hydrogel-endpoints/) run `python3 -I -B check_endpoints.py 41467_2026_77607_MOESM4_ESM.xlsx`. The [script](../files/hydrogel-endpoints/check_endpoints.py) checks the workbook digest. Without an argument it replays the model and skips data residuals. Only the Python 3.12 standard library is needed.

## Uncertainties

The 15% pointwise tolerance was chosen after inspecting misfit and lacks independent replicate calibration. The workbook does not separate individual repeat curves. An instantaneous switch between these formulations on one specimen has not been demonstrated, and the simulated signs have no experimental confirmation. The times are effective mechanical modes with no assignment to specific bond lifetimes.

## Open problems

Can both explanations remain feasible under independently calibrated errors? If formation takes time or inherits strain only partially, what measurements during formation can separate the predictions?
