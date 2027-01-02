"""Replay C4_370. Optional argument: the unmodified publisher Source Data XLSX.
Deng et al., Nature Communications (2026), doi:10.1038/s41467-026-77607-9.
Uses only the standard library. No network or specimen data are required for the
model example. Decimal masses and gain ratios are exact, response values numeric.
"""
from collections import defaultdict
from fractions import Fraction as F
from hashlib import sha256
from math import expm1, fsum, isclose, pi
from pathlib import Path
import json
import sys
from xml.etree import ElementTree as ET
from zipfile import ZipFile

DIGEST = "b08bed3b752951c93bdec281163e7dd2366afe030edb1e39a5f1ac8cc760dfd1"


def require(ok, message):
    if not ok:
        raise ValueError(message)


def observations(path):
    """Read cells A5:C43 from Figure 6b and Figure 6c of the pinned version."""
    with open(path, "rb") as stream:
        require(sha256(stream.read()).hexdigest() == DIGEST, "review workbook version")
        with ZipFile(stream) as z:
            rels = {a.get("Id"): a.get("Target")
                    for a in ET.fromstring(z.read("xl/_rels/workbook.xml.rels"))}
            panels = {}
            for item in ET.fromstring(z.read("xl/workbook.xml")).findall(".//{*}sheet"):
                name = item.get("name")
                if name not in ("Figure 6b", "Figure 6c"):
                    continue
                link, = [v for k, v in item.attrib.items() if k.endswith("}id")]
                cells = ET.fromstring(z.read("xl/" + rels[link])).findall(".//{*}c")
                data = {c.get("r"): c.findtext("{*}v") for c in cells if c.find("{*}f") is None}
                panels[name] = [tuple(float(data[col + str(i)]) for col in "ABC")
                                for i in range(5, 44)]
    b, c = panels["Figure 6b"], panels["Figure 6c"]
    require(len(set(row[0] for row in b)) == 39 and
            all(x[0] == y[0] for x, y in zip(b, c, strict=True)), "frequency grid")
    return b, c


def terminal_strain(tau):
    """Unit-A spring strain after sin(.06t) - sin(6t) + .099 sin(60t)."""
    def loss(w):
        x = w * tau
        return x / (1 + x*x)
    return -expm1(-2*pi / (0.06*tau)) * (loss(0.06) - loss(6) + 0.099*loss(60))


def main():
    data = json.loads(Path(__file__).with_name("collision.json").read_text(encoding="utf-8"),
                      parse_float=F)
    fit = data["solution"]
    scale = fit["scale"]
    start, end, density = data["mesh"]
    require((data["id"], data["M"], data["k"], data["e"]) ==
            ("C4_370", 4, 1, F(15, 100)), "wrong case")
    require(scale > 1 and min(fit["base"]) >= 0 and density > 0, "bad background")
    edges = list(zip(fit["i"], fit["j"], fit["weights"], fit["gain"], strict=True))
    b, c = defaultdict(F), defaultdict(F)
    for i, j, mass, flag in edges:
        require(0 <= i <= j <= end-start and j-i <= density and mass > 0
                and flag == "upper", "bad transport")
        b[i] += mass / scale
        c[j] += mass
    require(b.keys() == c.keys() and len(b) == 16 and len(edges) == 22, "support mismatch")
    gains = [c[i] / b[i] for i in b]
    require(1 < min(gains) < max(gains) <= 4*min(gains), "gain check")
    tau = {i: 4**((start+i)/density) for i in b}
    print("16 times, 22 edges. Fixed-time gain range %.6f to %.6f. Uniform gain %.9f."
          % (min(gains), max(gains), scale))
    z = {i: terminal_strain(tau[i]) for i in b}
    fixed = fsum(float(c[i])*z[i] for i in c)
    moved = fsum(float(m)*z[i] for i, j, m, flag in edges)
    stress_free = fsum(float(b[i])*z[i] for i in b)
    require(isclose(moved, float(scale)*stress_free, abs_tol=1e-10), "marginal")
    require(fixed > 0 > moved, "inherited signs")
    print("Stress/A (Pa), fixed %.6f, moved %.6f, stress-free addition %.6f"
          % (fixed, moved, stress_free))
    if len(sys.argv) == 1:
        print("Workbook residuals skipped. Supply the original XLSX to check 156 components.")
        return
    require(len(sys.argv) == 2, "expected one XLSX path")
    errors = []
    for side, rows in enumerate(observations(sys.argv[1])):
        masses = (b, c)[side]
        # The serialized B background and edge masses are both scaled by s.
        factor = (scale, 1)[side]
        spring, viscosity = [float(v / factor) for v in fit["base"][2*side:2*side+2]]
        for omega, storage, loss in rows:
            require(min(omega, storage, loss) > 0, "invalid data")
            terms = [(omega*tau[i], float(m)) for i, m in masses.items()]
            gp = spring + fsum(m*x*x/(1+x*x) for x, m in terms)
            gpp = viscosity*omega + fsum(m*x/(1+x*x) for x, m in terms)
            errors.extend((abs(gp/storage-1), abs(gpp/loss-1)))
        print("Figure 6%s, sampled loss maximum at %g rad/s" %
              ("bc"[side], max(rows, key=lambda r: r[2])[0]))
    require(len(errors) == 156 and max(errors) <= float(data["e"]), "outside budget")
    print("156 components, max relative residual %.9f%%" % (100*max(errors)))


if __name__ == "__main__":
    main()
