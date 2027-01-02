# Half unloading after gelation under load separates two model predictions within specified errors

## Method

Consider a gel stiffening while held in a fixture. New connections that enter relaxed and those that immediately bear the existing deformation may allow different amounts of mechanical work to be recovered during unloading. The project compared 20 preset unloading programs at 4 joint error levels. The criteria and preflight here are theoretical and synthetic. No instrument run has been performed.

- **Class P** bounds signed work recovered from the trigger onward by the stored energy just before triggering plus limited additional supply. In the primary case the entry energy cap is 0.1 Pa and the extra supply cap is 0.5 Pa. Energy density is divided by squared trigger strain. The supply constraint applies only to P.
- **Class I** starts all internal nodes at zero configuration, shares internal friction, bounds pre-formation and clamped stiffness matrices above by the final matrix, and fixes internal dynamics from 30 s after triggering. See [model, endpoint ranges and error assumptions](../files/hydrogel-unload/audit/hl/unload-design/model.zh.md) in Chinese.

The primary PU1 program takes 210 s. Ramp from −120 to −110 s and hold to the trigger at 0 s. Clamp for 30 s, wait another 15 s and unload to half the trigger amplitude over 45 s. The report $Y$ is mean net stress on the unloading ramp minus mean net stress in the 10 s before triggering, divided by actual signed trigger strain. Account for work from the trigger using synchronized traces. Pre-state energy bounds give an upper bound for P. Final spectra and internal evolution give a lower bound for I. Expand both bounds outward for errors.

## Evidence

Run the following in the [attachment directory](../files/hydrogel-unload/) with the Python 3.12 standard library. The first command checks 310 finite intervals and 20 tails using rationals and piecewise exponential bounds, then recomputes 80 rows. The second replays 6 sets of synthetic preflight checks through reader 1.2, covering timing, combined errors, between-sample gaps and missing evidence.

~~~sh
python3 -I -B check_unload.py
python3 -I -B audit/hl/unload-preflight/preflight.py
~~~

| Joint error multiplier | Programs with guaranteed separation out of 20 | PU1 gap lower bound (normalized Pa) |
|---|---:|---:|
| 0 | 9 | 20.029961437 |
| 1 | 6 | 6.767651317 |
| 2 | 0 | −4.620308534 |
| 4 | 0 | −28.153462378 |

The primary multiplier is 1. Given all premises and a work error metric $K_{\rm obs}\le2$ normalized Pa, $Y>10.718483231$ excludes P and $Y\lt 17.486134547$ excludes I. A value strictly between them excludes both. Equality does not exclude the corresponding class. A negative gap lower bound only means separation is no longer guaranteed.

In synthetic control J2 the two errors are 0.3651 and 0.2032 normalized Pa. Each falls below 0.442 but their sum of 0.5683 exceeds the limit and stops adjudication. The [derivation](../files/hydrogel-unload/verification/reviews/hl/unload-design/bounds.zh.md) in Chinese and [numerical table](../files/hydrogel-unload/audit/hl/unload-design-forecast/forecast.csv) are included. Historical commit IDs and ancillary digests in the manifests are provenance markers. Replay uses only the attached files.

## Uncertainties

These are conditional exclusions for two restricted mechanical models. The endpoint, entry energy, internal friction and sustained stability assumptions have yet to be confirmed on real specimens. Passing preflight cannot establish continuous motion within cells, instrument calibration or the gelation mechanism. Negative unloading force alone cannot identify new connections.

## Open problems

Start with blanks and a pre-crosslinked control using the [wet experiment checklist](../files/hydrogel-relaxation/wet-lab.en.md). If qualified, independently establish formation completion, four before-and-after moduli at 0.01 rad/s on the same specimen and entry energy. Separately obtain reaction and recovery traces through forced full return after formation under load on the same specimen.
