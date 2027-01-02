"""WT1-R. Recompute the post hoc 790 s five-window upper bound, not an experiment.
Run with no arguments to certify, or add five ordered actual stress averages (Pa)
to also evaluate the affine predictor. The input values cannot verify eligibility.
"""
from fractions import Fraction as Q
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from certify import require, shared

CENTRES = list(map(Q, ["23", "112", "298", "596", "789.45"]))
WEIGHTS = [Q(i, 10**6) for i in (16127, -81377, 366825, -1654849, 2353274)]
INTERCEPT = Q("-3.4797")  # Pa after division by strain 0.01


def predict_pa(values):
    require(len(values) == 5, "expected five stresses in Pa")
    return INTERCEPT/100 + sum(w*y for w, y in zip(WEIGHTS, values, strict=True))


def main():
    require(sum(WEIGHTS) == 1 and CENTRES[-1]+Q("0.55") == 790, "timing or weights")
    require(predict_pa([Q(1)]*5) == Q("0.965203"), "unit conversion")
    count, upper = shared(CENTRES, WEIGHTS, INTERCEPT, 1155,
                          (Q("0.0019"), Q("0.032")), Q("9.520"))
    require(upper <= Q("9.519982045"), "bound changed")
    print("Rate intervals %d plus tail. Conditional actual-stress bound %.11f Pa."
          % (count, upper/100))
    if len(sys.argv) > 1:
        print("Forecast %.9f Pa (eligibility not checked)" %
              predict_pa([Q(v) for v in sys.argv[1:]]))


if __name__ == "__main__":
    main()
