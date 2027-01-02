# With bounded strain and force errors, five windows bound the 1000 s stress forecast error below 0.10 Pa in a stable gel model

## Method

Consider one linear time-invariant specimen with no inertia, direct port dashpot or spontaneous force, represented by a nonnegative Maxwell spectrum and an equilibrium spring. Ramp to 1% strain in 1 s. Set the ramp end to 0 s and hold to 1000 s. The target is signed instantaneous stress at 1000 s on the same specimen under its actual motion.

Release only the five window averages $y_i$ below in actual Pa. Predict $\widehat\sigma=-0.034797+\sum_i w_i y_i$ in Pa. The coefficients are a revision devised after the project's first forecast. This replay holds them fixed and checks their upper bound.

| Nominal window center (s) | Weight |
|---:|---:|
| 23 | 0.016127 |
| 112 | −0.081377 |
| 298 | 0.366825 |
| 596 | −1.654849 |
| 789.45 | 2.353274 |

The five weights sum to 1, cancelling the constant spring contribution during the nominal hold. For each relaxation rate, monotonicity and convexity of the exponential kernel bound allowed window shapes. Interval recursion bounds the joint effect of a shared strain error history on the five readings and target. Entry energy and force errors are then included.

## Evidence

- Instantaneous total stiffness is at most 1155 Pa and entry energy density at most 0.0005 J/m³. The start is exact. Strain deviation from command is at most $10^{-6}$ throughout and is piecewise absolutely continuous.
- Each nonnegative window integrates to 1. Its actual centroid is within 0.05 s of nominal and its support within 0.5 s of its actual centroid on either side. Per-window residuals are bounded by 0.008 Pa, common offset by 0.002 Pa. Drift is anchored at ramp end and its absolute change between any two times is at most $10^{-5}$ Pa/s times their separation.
- In the [attachment directory](../files/hydrogel-hold/) run `python3 -I -B check_hold.py`. The [driver](../files/hydrogel-hold/check_hold.py) calls the [rational interval code](../files/hydrogel-hold/certify.py) to cover 53 rate subintervals plus the entire fast tail. Multiplying the normalized error bound of 9.519982045 Pa by 0.01 gives an actual stress error bound of **0.09519982045 Pa**. The [derivation](../files/hydrogel-hold/hold.zh.md) in Chinese explains the bound. The script optionally accepts five actual stress arguments in time order.

The last window ends by 790 s. Delivery latency of at most 10 s leaves at least 200 s of lead time. Preparation and calibration plus latency must fit within 197 s. Position control and recording continue through 1000 s, occupying the instrument for 1001 s including the ramp.

## Uncertainties

The number is a conditional theoretical bound for a post hoc rule. There is no physical blind score and no proof of the earliest feasible cutoff. Ongoing gelation or aging invalidates reuse of the bound, as does inferring entry energy from zero port force alone. Measurement error of the independent 1000 s reference must be budgeted separately. Early observations cannot guarantee future position control at delivery.

## Open problems

Use the [wet experiment checklist](../files/hydrogel-relaxation/wet-lab.en.md) to check continuous strain control, entry energy and stiffness bounds. Freeze the rule and baselines in advance and score independently while withholding future readings from the forecaster. Report ineligible specimens and all preparation time.
