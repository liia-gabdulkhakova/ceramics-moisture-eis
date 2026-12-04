import numpy as np, pathlib, re

def load(path):
    d = np.loadtxt(path, delimiter=",", skiprows=1)
    d = d[np.argsort(-d[:, 0])]
    return d[:, 0], d[:, 1] + 1j * d[:, 2]

def condition(name):
    """Map the lab's file label to a short condition code."""
    n = name.lower()
    if n.startswith("dry") or "p4o10" in n:
        return "dry air (P4O10)"
    if "res" in n and "co2" in n:
        return "Res + CO2"
    if "res" in n:
        return "Res"
    if "co2" in n:
        return "air + CO2"
    return "air"
