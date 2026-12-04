"""Measurement protocol, decoded from the second header row of the lab files.

Each sensor went through the same sequence (one spectrum per step, 2 MHz → 2 Hz, room temperature):
  1  air            1 atm ambient air
  2  air + CO2      +3 atm CO2 on top  -> 4 atm total, CO2 fraction 3/4
  3  Res            pressure released to 1 atm (gas composition kept: CO2 3/4)
  4  Res + CO2      +3 atm CO2 again   -> 4 atm, CO2 fraction 3.75/4
  5  Res 2          released to 1 atm  (CO2 3.75/4)
  6+ dry air        1 atm air over P4O10 (desiccant), repeated spectra over time
"""
import re

STEPS = [
    ("air",       1.0, 0.0004, "1 atm air"),
    ("air+CO2",   4.0, 0.75,   "4 atm, 75 % CO2"),
    ("release 1", 1.0, 0.75,   "released to 1 atm, 75 % CO2"),
    ("re-press",  4.0, 0.9375, "4 atm, 94 % CO2"),
    ("release 2", 1.0, 0.9375, "released to 1 atm, 94 % CO2"),
    ("dry air",   1.0, 0.0004, "1 atm air over P4O10"),
]


def step_of(label):
    n = label.lower()
    if n.startswith("dry") or "p4o10" in n:
        return 5
    if "res_2" in n or "res_p_2" in n:
        return 4
    if "res" in n and "co2" in n:
        return 3
    if "res" in n:
        return 2
    if "co2" in n:
        return 1
    return 0


def repeat_of(label):
    m = re.search(r"_(\d+)(_q)?$", label)
    return int(m.group(1)) if m else 1
