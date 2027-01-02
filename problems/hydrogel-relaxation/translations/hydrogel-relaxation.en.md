# Which measurements distinguish formation histories and predict stress after a hydrogel stiffens?

## Background

Hold a hydrogel at fixed extension and the force it exerts usually falls over time. If two gels give the same early force readings, what happens later? If a gel stiffens under load and is partially released, can its reaction tell us how much load new connections carried when they formed?

In Fig. 6, Deng et al. compared two groups of protein hydrogel formulations using frequency sweeps and relaxation spectra inferred from them. A loss peak at lower frequency can reflect slower processes or a larger share of load borne by slow processes. Comparing formulations does not track connections within a single specimen. We study how much information the measurements contain in two settings. One concerns mechanical memory across formation. The other asks how well early readings constrain the future of stable materials.

**For experimental collaboration start with the [wet experiment checklist](../files/hydrogel-relaxation/wet-lab.en.md).** The immediate need is synchronized empty-fixture, stimulus-blank and ordinary pre-crosslinked gel records to assess measurement accuracy during unloading. The research records below provide a reproducible model counterexample, unloading criteria and a forecasting baseline.

## Goals

- **Distinguish mechanisms.** Exhibit concrete models with identical observations and different internal processes. Identify an additional measurement with disjoint predictions after instrumental uncertainties, or show why it remains insufficient.
- **Forecast early.** Predict the stress at 1000 s of holding from early stress measurements on the same stable specimen under realistic time and error budgets. Compare lead time, worst-case error, preparation and instrument time.
- **Test real materials.** Seek independently prepared specimens with matched inputs to test whether identical visible early reports can accompany distinguishable futures.

## Criteria

1. Specify what is visible when, with units and uncertainty. If two models admit the same report but their targets differ by Δ, any single-valued forecast based only on this report errs by at least Δ/2 in one model. Visual similarity of measured curves is insufficient.
2. Fix specimen groups, windows, controls, errors and exclusion rules before seeing outcomes. Exclude a class only when independent calibration supports the premises and the observation including uncertainty is disjoint from its allowed range. Both or neither may be excluded.
3. AI can construct counterexamples, recompute inequalities and audit anonymized traces. Materials and rheology specialists must assess formation time, linearity, slip, drift, initial stored energy, instrument bandwidth and specimen independence. Molecular interpretation also needs independent structural or chemical evidence.

## Open problems

| Independent task | Useful deliverable |
|---|---|
| Recheck C4_370 in Fig. 6 | Replay both explanations from the sweeps and test feasibility across error budgets. Estimate errors independently if individual repeats are available |
| Check acquisition | Report actual motion, net force, timing and errors for blanks and a pre-crosslinked control. Retain the first failing condition |
| Track gelation under load | Obtain a same-specimen trace of formation and partial unloading with endpoint calibration, plus a separate same-specimen record through forced full return and recovery |
| Blind test on stable material | After cutoff, save the forecast and delivery time before revealing the independent 1000 s stress. Compare with carrying forward the last read and simple extrapolation at the same cutoff |

## Sources

Deng et al., [*Generating protein hydrogels with customizable stress relaxation behavior via deep learning-driven entanglement design*](https://doi.org/10.1038/s41467-026-77607-9), Nature Communications, 2026, Fig. 6b and 6c. [Publisher's Source Data workbook](https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-026-77607-9/MediaObjects/41467_2026_77607_MOESM4_ESM.xlsx). The article is under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), subject to individual third-party credits. Obtain the workbook from the publisher. It is not redistributed here. The accompanying experimental needs, code and derived results are supplied under CC BY 4.0.

## Requirements

Separate public measurements, model deductions, synthetic data and proposed experiments. Provide inputs, versions, assumptions, calculation steps and failure conditions for each result. Frequency points and repeated readings on the same specimen do not count as independent specimens. Spectra inferred from data cannot independently validate those data. Label rules tuned on future observations as retrospective.
