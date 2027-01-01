"""Exact checks of the numerical inequalities for Theorem F, without analytic inputs."""

from fractions import Fraction as Q
from pathlib import Path
import re


def check(tex):
    def number(prefix):
        match = re.search(re.escape(prefix) + r"(\d+(?:[./]\d+)?)", tex)
        assert match, prefix
        return Q(match[1])

    boundary = number(r"L(z,\chi)\ne0\quad(\Re z>")
    outer, middle, inner = (number(f"R_{i}=") for i in (1, 2, 3))
    line = number("shifting to $")
    assert boundary == Q(31, 32) < 2 - outer, "open half-plane"
    assert outer > middle > inner > 1, "disk gaps"
    assert 2 - inner == number("2-R_3=") == line < 1, "derivative reach"

    residue = 1 / number(r"=\epsilon_\chi y^2/")
    assert 2 * residue == 1 and residue == 1 / number(r"\epsilon_\chi(y+h/"), "principal residue"
    smooth = number("y^2/2+O(y^{")
    step = number("h=y^{")
    prime = number(r"\Li(y)+O\big(y^{")
    saving = number("X^{-")
    a = number(r"A\ge")
    assert smooth == 1 + line, "contour"
    assert smooth - step == step == prime > Q(1, 2), "difference and powers"
    assert saving == 1 - prime, "normalization"
    assert 1 - a * saving <= -Q(3, 5), "conductor loss"

    # Upper bounds log 2 < 1, log 5 < 2. Normalize log sizes by V
    # and support/collision exponents by s. Fixed factors cost o(1).
    delta = Q(1, 10 ** int(number(r"\delta\le10^{-")))
    draws = number(r"K=\lceil") * delta
    radical = 1 / number(r"c'=\kappa/")
    support = 1 / number(r"\omega_{\odd}(D_0)\le s/")
    base = 1 / number("T_*)>s/(")
    arc = 1 / number(r"\eta=e^{-s/")
    group = 1 / number("D_*=e^{s/")
    assert draws / 5 > delta, "witness union"
    size = 1 / number(r"KA\log s\le V/")
    assert draws / number("a_0,1/(") < size < 1 - Q(1, 4), "draw size"
    assert 1 + size == number(r"\ll_{s_0}Y^{") < 3, "Fricke height"
    assert 2 * radical < base / 2, "radical factorial"
    assert draws < support == 1 / number(r"\omega(T_0)+K}\le e^{s/"), "draw support"
    assert 8 * group < arc < 1, "short products and moving arc"
    assert 2 * draws + group / a < min(arc, group / 2), "angular union"
    collisions = re.findall(
        r"1\+e\^\{(\d*)s/(\d+)\}\(1\+(?:C_\*)?Ye\^\{-s/(\d+)\}\)", tex)
    assert len(collisions) == 2, "collision formulas"
    real, fricke = [(Q(int(num or 1), int(den)), Q(1, int(loss)))
                    for num, den, loss in collisions]
    assert real[0] == base + support and delta + real[0] < real[1] == Q(1, 2), "real collisions"
    assert fricke[0] == support and delta + fricke[0] + arc < fricke[1] == Q(1, 2), "Fricke collisions"
    assert 3 / number(r"c=\delta\kappa/") < 1, "final scale"
    proof, test = tex.split(r"\label{uniformtest}")
    for prefix in (r"c=\delta\kappa/", r"c'=\kappa/"):
        # Do not count 2c' as a second declaration of c'.
        pattern = r"(?<!\w)" + re.escape(prefix) + r"(\d+(?:[./]\d+)?)"
        declared, repeated = re.findall(pattern, proof), re.findall(pattern, test)
        assert len(declared) == len(repeated) == 1, prefix
        assert Q(declared[0]) == Q(repeated[0]), "finite test constants"


paper = (Path(__file__).resolve().parents[1] / "paper/main.tex").read_text("utf-8")
# Earlier arguments use different scales and share some of the same formulas.
_, section = paper.split(r"\label{uniform}")
source, _ = section.split(r"\appendix")
assert r"\begin{theorem}\label{F}" in source and r"\label{uniformtest}" in source
check(source)
mutations = [
    (r"with $c=\delta\kappa/8$", r"with $c=\delta\kappa/2$", "finite test constants"),
    (r"and $c'=\kappa/256$", r"and $c'=\kappa/128$", "finite test constants"),
    ("1.030", "1.03125", "open half-plane"),
    ("1.028", "1.025", "disk gaps"),
    ("1.025", "1.024", "derivative reach"),
    (r"\epsilon_\chi y^2/2", r"\epsilon_\chi y^2/4", "principal residue"),
    ("79/40", "78/40", "contour"),
    ("h=y^{79/80}", "h=y^{78/80}", "difference and powers"),
    ("X^{-1/80}", "X^{-1/8}", "normalization"),
    (r"A\ge128", r"A\ge80", "conductor loss"),
    (r"K=\lceil10", r"K=\lceil4", "witness union"),
    (r"c'=\kappa/256", r"c'=\kappa/32", "radical factorial"),
    (r"KA\log s\le V/100", r"KA\log s\le V/10", "Fricke height"),
    ("D_*=e^{s/1024", "D_*=e^{s/128", "short products and moving arc"),
    ("D_*=e^{s/1024", "D_*=e^{s/10000000", "angular union"),
    ("Ye^{-s/2}", "Ye^{-s/20}", "real collisions"),
    ("e^{3s/16}", "e^{9s/16}", "real collisions"),
    ("C_*Ye^{-s/2}", "C_*Ye^{-s/20}", "Fricke collisions"),
    ("e^{s/8}(1+C_", "e^{s/2}(1+C_", "Fricke collisions"),
    ("T_*)>s/(16", "T_*)>s/(2", "real collisions"),
    (r"\eta=e^{-s/16", r"\eta=e^{-s/2", "Fricke collisions"),
]
for old, new, reason in mutations:
    assert old in source, old
    try:
        check(source.replace(old, new))
    except AssertionError as error:
        assert error.args == (reason,), (old, error)
    else:
        raise AssertionError(f"undetected mutation {old} -> {new}")
print(f"PASS exact Theorem F margins and {len(mutations)} mutation controls")
