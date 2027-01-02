# Wet experiments needed for hydrogel relaxation

[中文](wet-lab.zh.md) · 2027-01-02 · Awaiting measurements

**First establish whether the rheometer can measure force and displacement reliably during unloading.** Start with empty fixtures and an ordinary pre-crosslinked gel. If synchronization fails, report the limiting quantity and save the target material. All numbers below are proposed design conditions. No complete physical run meeting these conditions is available in this project.

| Priority | Measurement | Decision it informs |
|---|---|---|
| 1 | Empty fixture, stimulus blank and ordinary pre-crosslinked control | How much of the signal can the instrument, stimulus or drift explain? |
| 2 | Gelation under load and partial unloading on one specimen, plus a separate same-specimen forced full return | Can an energy hypothesis be excluded under the specified models? What reaction remains at zero displacement? |
| Separate study | Hold a stable specimen to 1000 s | Can a forecast with error below 0.10 Pa be issued at least 200 s early? |

## Instrument preflight

1. **Empty and stimulus-only runs.** On one clock log commands, actual displacement or angle, signed raw force or torque, stimulus onset and end, and temperature. Preserve unfiltered channels, sampling and exposure, latency, traces before and after inertia correction and the blank subtraction. Quantify zero drift, residual inertia and signal or extra work from the stimulus.
2. **Ordinary pre-crosslinked gel without triggering gelation.** Run the same 210 s control, substituting a synchronized marker at 0 s. Scale the actual trigger amplitude to 1. Ramp from zero to 1 over −120 to −110 s, hold through +45 s, then ramp to 0.5 over +45 to +90 s. Keep the full raw trace and clock. The reporting grid uses 0.25 s cells with 841 position nodes and 840 force readings. The reference window is −10 to 0 s.
3. **Check between samples.** Bound motion and missed work using independent high-speed monitoring or calibrated physical bounds. The discrete logs alone cannot establish these bounds. Assess force and displacement errors jointly and retain failed runs.

In the [partial unloading attachment directory](../hydrogel-unload/), use Python 3.12 to generate the acquisition form. This example uses cell integrals. An empty form should return `PENDING_PROOF`. Passing preflight only supports further qualification.

~~~sh
python3 -I -B audit/hl/unload-preflight/preflight.py --blank-preflight --method integral > blank.json
python3 -I -B audit/hl/unload-preflight/preflight.py --evaluate blank.json
python3 -I -B audit/hl/unload-readout/readout.py --schema shear integral physical
~~~

## Gelation under load

Use **one specimen that can stiffen under control**. Check linearity, slip, temperature and fixture compliance. Measure the physical trigger at fixed strain. Independently establish completion by +30 s and stable subsequent dynamics. Wait 15 s more, then unload halfway as above. Include all signed work from the trigger onward, even small clamp motions. Record mean force during the ramp minus the reference mean, normalized by the actual signed trigger strain.

- **Budget calibration separately.** Measure steady storage and loss moduli with error bounds at 0.01 rad/s on that specimen before and after formation. A cycle takes about 628.32 s. Check startup transients and residual energy after stopping. Calibration and recovery require extra time. Zero external force cannot establish zero internal energy.
- **When to stop.** Leave the outcome unresolved without evidence on entry energy, actual path, endpoint ranges, clocks or within-cell errors. Revisit the design if ongoing bond exchange, significant rupture of old bonds or slow formation challenges the assumptions. For a new material or new endpoint ranges, register the question, freeze predictions and review them again.
- **Separate gap.** In a separately planned run, follow one specimen from loading through formation under load to forced full return. Record reaction at zero displacement and recovery. The 210 s primary program unloads only halfway. Existing viscoelastic branches can also produce a negative reaction.

## Separate thousand-second prediction on stable material

Use one specimen with no ongoing gelation or aging, a fixed linear nonnegative Maxwell spectrum and an equilibrium spring. Ramp to 1% strain in 1 s and hold to 1000 s, setting the ramp end to 0 s. Maintain position control and continuous acquisition throughout, occupying the instrument for at least 1001 s. Release only five stress averages centered at 23, 112, 298, 596 and 789.45 s. Cut off at 790 s, lock and deliver by 800 s, then independently reveal the 1000 s reference and its measurement uncertainty. Preparation and calibration plus delivery latency must fit within 197 s, with latency at most 10 s.

Check the [five-window record](../../translations/hydrogel-hold.en.md) for initial energy, stiffness, control, clock and force conditions. At delivery there must already be independent grounds for the position guarantee through 1000 s. Another possible study uses independently prepared specimens whose early observations admit identical reports within preset errors yet whose late stresses are distinguishable. Prespecify matched input, error budgets, decision thresholds and blinding order.

## Minimum useful return

Start with anonymized raw time series and instrument parameters from one complete preflight. For each run include specimen and independent batch IDs, geometry, gap, temperature, units, sign conventions, time origin, missing or excluded samples with reasons and calibration evidence. Link repeated readings on the same specimen. For existing Fig. 6 data, useful additions are whether the curves were representative, averaged or processed otherwise, and individual repeats if shareable. Publish only authorized material.
