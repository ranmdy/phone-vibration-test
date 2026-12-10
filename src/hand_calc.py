import math

G = 9.81

# AISC Design Guide 11 (1st ed.), Table 4.1 and Section 2.1. P0 in kN, a0/g as a fraction.
DG11 = {
    "office":            {"P0": 0.29, "a0_g": 0.005, "label": "offices, residences, churches"},
    "shopping_mall":     {"P0": 0.29, "a0_g": 0.015, "label": "shopping malls"},
    "indoor_footbridge": {"P0": 0.41, "a0_g": 0.015, "label": "indoor footbridges"},
    "outdoor_footbridge": {"P0": 0.41, "a0_g": 0.05, "label": "outdoor footbridges"},
}

# SCI P354 Table 5.3, multiplying factors for continuous vibration (single walker)
P354_FACTOR = {"office": 8, "shopping_mall": 4, "dealing_floor": 4}

# Sétra (2006) vertical comfort classes, peak acceleration in m/s2.
# Taken from secondary sources (see README), the original guide wasn't reachable.
SETRA_VERTICAL = [(0.5, "maximum comfort"), (1.0, "mean comfort"), (2.5, "minimum comfort")]


def simply_supported_frequency(EI, mass_per_m, span):
    # first bending mode, uniform pinned-pinned beam: f1 = (pi / 2) sqrt(EI / (m L^4))
    return (math.pi / 2) * math.sqrt(EI / (mass_per_m * span ** 4))


def self_weight_deflection_mm(EI, mass_per_m, span):
    w = mass_per_m * G
    return 1000 * 5 * w * span ** 4 / (384 * EI)


def frequency_from_deflection(delta_mm):
    # SCI P354 eq. (4): f1 ~ 18 / sqrt(delta in mm)
    return 18.0 / math.sqrt(delta_mm)


def dg11_walking_accel(fn, beta, weight_kN, P0_kN):
    # DG11 eq. (4.1): ap/g = P0 exp(-0.35 fn) / (beta W)
    return P0_kN * math.exp(-0.35 * fn) / (beta * weight_kN)


def setra_class(a_peak):
    for limit, name in SETRA_VERTICAL:
        if a_peak <= limit:
            return name
    return "uncomfortable (above 2.5 m/s2)"


def hand_estimate(structure):
    s = structure
    EI = s["E_Pa"] * s["I_m4"] * s.get("n_members", 1)
    m = s["mass_per_m_kg"]
    L = s["span_m"]
    f_formula = simply_supported_frequency(EI, m, L)
    delta = self_weight_deflection_mm(EI, m, L)
    return {
        "EI": EI,
        "f_beam": f_formula,
        "delta_mm": delta,
        "f_deflection": frequency_from_deflection(delta),
        "weight_kN": m * G * L / 1000 * s.get("effective_weight_factor", 1.0),
    }


def comfort_checks(fn, zeta, structure, walk=None):
    occ = structure["occupancy"]
    dg = DG11[occ]
    est = hand_estimate(structure)
    beta = zeta if zeta is not None else structure["design_damping"]
    ap_g = dg11_walking_accel(fn, beta, est["weight_kN"], dg["P0"])

    checks = {
        "dg11_label": dg["label"],
        "dg11_beta_used": beta,
        "dg11_ap_g": ap_g,
        "dg11_limit": dg["a0_g"],
        "dg11_ok": ap_g <= dg["a0_g"],
        "p354_min_freq_ok": fn >= 3.0,
        # P354 treats floors above 10 Hz as high frequency: the 4th walking
        # harmonic tops out at 8.8 Hz, so response is a series of footfall impulses
        "high_frequency_floor": fn > 10.0,
    }
    if walk is not None:
        checks["walk_peak"] = walk["peak"]
        checks["walk_peak_g"] = walk["peak"] / G
        checks["walk_R"] = walk["R"]
        checks["setra"] = setra_class(walk["peak"])
        if occ in P354_FACTOR:
            checks["p354_factor"] = P354_FACTOR[occ]
            checks["p354_ok"] = walk["R"] <= P354_FACTOR[occ]
    return checks
