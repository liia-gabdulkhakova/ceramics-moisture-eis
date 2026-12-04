"""Equivalent-circuit impedance models from a compact string description.

Syntax (same spirit as impedance.py):
    elements   R, C, L, Q (constant-phase element, 2 params: Q, n), W (semi-infinite Warburg, 1 param)
    '-'        series connection
    p(A,B,...) parallel connection
Example:  "L-R-p(R,Q)-p(R,Q)"   ->  parameters are named L0, R1, R2, Q2, n2, R3, Q3, n3 ...
"""
from __future__ import annotations
import re
import numpy as np

N_PARAMS = {"R": 1, "C": 1, "L": 1, "Q": 2, "W": 1}


def _elem_z(kind, p, w):
    jw = 1j * w
    if kind == "R":
        return np.full_like(jw, p[0])
    if kind == "C":
        return 1.0 / (jw * p[0])
    if kind == "L":
        return jw * p[0]
    if kind == "Q":
        return 1.0 / (p[0] * jw ** p[1])
    if kind == "W":
        return p[0] * (1 - 1j) / np.sqrt(w)
    raise ValueError(kind)


class Circuit:
    def __init__(self, spec: str):
        self.spec = spec.replace(" ", "")
        self.names: list[str] = []
        self._tree = self._parse(self.spec)

    # --- parsing -------------------------------------------------------
    def _split(self, s, sep):
        out, depth, cur = [], 0, ""
        for ch in s:
            if ch == "(":
                depth += 1
            elif ch == ")":
                depth -= 1
            if ch == sep and depth == 0:
                out.append(cur)
                cur = ""
            else:
                cur += ch
        out.append(cur)
        return out

    def _parse(self, s):
        parts = self._split(s, "-")
        if len(parts) > 1:
            return ("s", [self._parse(x) for x in parts])
        if s.startswith("p(") and s.endswith(")"):
            return ("p", [self._parse(x) for x in self._split(s[2:-1], ",")])
        m = re.fullmatch(r"([RCLQW])", s)
        if not m:
            raise ValueError(f"cannot parse '{s}'")
        k = s
        idx = len(self.names)
        tag = sum(1 for n in self.names if not n.startswith("n"))  # element counter
        if k == "Q":
            self.names += [f"Q{tag}", f"n{tag}"]
        else:
            self.names.append(f"{k}{tag}")
        return ("e", k, idx)

    # --- evaluation ----------------------------------------------------
    def _eval(self, node, p, w):
        if node[0] == "e":
            _, k, i = node
            return _elem_z(k, p[i:i + N_PARAMS[k]], w)
        zs = [self._eval(c, p, w) for c in node[1]]
        if node[0] == "s":
            return sum(zs)
        return 1.0 / sum(1.0 / z for z in zs)

    def __call__(self, params, f):
        w = 2 * np.pi * np.asarray(f, float)
        return self._eval(self._tree, np.asarray(params, float), w)

    @property
    def n_params(self):
        return len(self.names)

    def __repr__(self):
        return f"Circuit('{self.spec}', params={self.names})"
