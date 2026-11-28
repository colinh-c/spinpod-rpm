"""Bounded decision screen for passive spheres in ideal rigidly rotating water.

This module issues no motor commands and creates no CFD solution.  Model
admissibility is a declared screening policy, not experimental validation.
Uses only Python's standard library; JSON is the app-facing interface.
"""
from __future__ import annotations

from dataclasses import asdict, dataclass, replace
import argparse
import cmath
import json
import math
from pathlib import Path
from typing import Any

VERSION = "spinpod-bounded-1.0.0"
KB = 1.380649e-23
METRICS = {
    "particle_surface_rms_mPa": {
        "label": "Minimize particle-surface stress", "unit": "mPa",
        "definition": "Tangential traction RMS over sphere area and uniform rotation phase at fixed r0; not instantaneous, maximum, or trajectory-averaged biological stress.",
        "default_target_tolerance": 0.001,
    },
    "deterministic_drift_bound_um": {
        "label": "Limit deterministic particle drift", "unit": "um",
        "definition": "Conservative upper bound on deterministic transverse displacement from the initial position in the pod frame, over the selected duration, before wall interaction. Excludes Brownian motion and motility; not a retention probability or effective gravity.",
        "default_target_tolerance": 0.01,
    },
    "centrifugal_acceleration_g": {
        "label": "Limit centrifugal acceleration", "unit": "g relative to specified gravity",
        "definition": "Omega squared times reference radius divided by the positive specified gravity magnitude. A forcing indicator, not simulated-microgravity quality or a biological effective-g prediction.",
        "default_target_tolerance": 0.00001,
    },
}


@dataclass(frozen=True)
class Inputs:
    particle_diameter_um: float = 2.0
    particle_density_kg_m3: float = 1078.056
    fluid_density_kg_m3: float = 998.2
    viscosity_Pa_s: float = 0.001
    temperature_K: float = 293.15
    radius_m: float = 0.010
    depth_m: float = 0.010
    radius_fraction: float = 0.8
    duration_s: float = 300.0
    gravity_m_s2: float = 9.81
    rpm_min: float = 1.0
    rpm_max: float = 20.0
    rpm_step: float = 1.0
    metric: str = "particle_surface_rms_mPa"
    target: float = 0.0
    target_tolerance: float = 0.001


def validate(inp: Inputs) -> None:
    if inp.metric not in METRICS:
        raise ValueError("Unknown objective; choose one of " + ", ".join(METRICS))
    for name, value in asdict(inp).items():
        if name == "metric":
            continue
        if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value):
            raise ValueError(f"{name} must be a finite number")
    for name in ("particle_diameter_um", "particle_density_kg_m3", "fluid_density_kg_m3",
                 "viscosity_Pa_s", "temperature_K", "radius_m", "depth_m", "duration_s",
                 "gravity_m_s2", "rpm_step"):
        if getattr(inp, name) <= 0:
            raise ValueError(f"{name} must be positive")
    if not 0 < inp.radius_fraction < 1:
        raise ValueError("radius_fraction must be strictly between zero and one")
    if inp.rpm_min < 0 or inp.rpm_max < inp.rpm_min:
        raise ValueError("RPM bounds must satisfy 0 <= minimum <= maximum")
    if inp.target < 0 or inp.target_tolerance < 0:
        raise ValueError("Target and target tolerance must be nonnegative")
    if inp.particle_diameter_um * 0.5e-6 >= min(inp.radius_m*(1-inp.radius_fraction), inp.depth_m/2):
        raise ValueError("The particle does not fit at the selected initial location")


def rpm_grid(lo: float, hi: float, step: float, maximum_points: int = 201) -> list[float]:
    """Include both bounds; the final interval may be shorter than the requested step."""
    if step <= 0 or hi < lo or lo < 0 or not all(math.isfinite(x) for x in (lo, hi, step)):
        raise ValueError("Invalid RPM grid")
    intervals = (hi-lo)/step
    if intervals > maximum_points:
        raise ValueError("RPM range/resolution exceeds 201 points; increase step or narrow range")
    count = math.floor(intervals + 1e-12) + 1
    grid = [lo+i*step for i in range(count)]
    if math.isclose(grid[-1], hi, rel_tol=1e-12, abs_tol=1e-12):
        grid[-1] = hi
    elif grid[-1] < hi:
        grid.append(hi)
    else:
        grid[-1] = hi
    if len(grid) > maximum_points:
        raise ValueError("RPM range/resolution exceeds 201 points; increase step or narrow range")
    return grid


def evaluate(inp: Inputs, rpm: float) -> dict[str, Any]:
    d = inp.particle_diameter_um * 1e-6
    delta = inp.particle_density_kg_m3-inp.fluid_density_kg_m3
    B = delta*d*d/(18*inp.viscosity_Pa_s)
    k = math.sqrt(6)*abs(delta)*d/18
    r0 = inp.radius_fraction*inp.radius_m
    omega = rpm*2*math.pi/60
    ac = omega*omega*r0
    lam = B*omega*omega
    x = lam*inp.duration_s
    # Exponents past 50 already imply enormous unconfined motion. Do not return
    # clipped values as if they were valid displacement predictions.
    overflow = abs(x) > 50
    if not overflow:
        e = math.exp(max(x, 0))
        c = r0*abs(math.expm1(x))
        grav = abs(B)*inp.gravity_m_s2*(inp.duration_s if omega == 0 else min(inp.duration_s*e, (e+1)/math.hypot(lam, omega)))
        bound = c+grav
    else:
        c = grav = bound = None
    tau_eff = (inp.particle_density_kg_m3+0.5*inp.fluid_density_kg_m3)*d*d/(18*inp.viscosity_Pa_s)
    # Use the outer accessible particle-center radius for a conservative in-pod
    # slip-Re screen; the reported local surface stress still uses r0.
    slip_peak_local = abs(B)*(inp.gravity_m_s2+ac)
    slip_peak_pod = abs(B)*(inp.gravity_m_s2+omega*omega*(inp.radius_m-d/2))
    rep_local = inp.fluid_density_kg_m3*slip_peak_local*d/inp.viscosity_Pa_s
    rep_pod = inp.fluid_density_kg_m3*slip_peak_pod*d/inp.viscosity_Pa_s
    rerot = inp.fluid_density_kg_m3*omega*d*d/inp.viscosity_Pa_s
    st = omega*tau_eff
    initial_gap = inp.radius_m-r0-d/2
    remaining_gap = initial_gap-bound if bound is not None else None
    initial_gap_ratio = (d/2)/initial_gap
    local_ok = rep_pod <= .1 and rerot <= .1 and st <= .01 and d/inp.radius_m <= .01 and d/inp.depth_m <= .01 and initial_gap_ratio <= .1
    clearance_ok = remaining_gap is not None and remaining_gap > 0 and (d/2)/remaining_gap <= .1
    fixed_radius_ok = c is not None and c <= .1*r0 and grav <= .1*inp.radius_m
    transport_ok = local_ok and clearance_ok and not overflow
    stress_ok = transport_ok and fixed_radius_ok
    diffusivity = KB*inp.temperature_K/(3*math.pi*inp.viscosity_Pa_s*d)
    flags = []
    if rep_pod > .1: flags.append("slip_Re_exceeds_0.1")
    if rerot > .1: flags.append("particle_rotation_Re_exceeds_0.1")
    if st > .01: flags.append("rotation_St_exceeds_0.01")
    if d/inp.radius_m > .01: flags.append("diameter_over_radius_exceeds_0.01")
    if d/inp.depth_m > .01: flags.append("diameter_over_depth_exceeds_0.01")
    if initial_gap_ratio > .1: flags.append("initial_wall_separation_screen_failed")
    if not clearance_ok: flags.append("deterministic_clearance_bound_failed")
    if not fixed_radius_ok: flags.append("fixed_radius_screen_failed")
    if overflow: flags.append("unconfined_exponential_outside_numeric_range")
    if rpm > 20: flags.append("outside_initial_1_to_20_RPM_screen")
    return {
        "rpm": rpm, "omega_rad_s": omega, "B_s": B, "lambda_per_s": lam,
        "particle_surface_rms_mPa": 1000*k*math.hypot(inp.gravity_m_s2, ac),
        "instant_surface_area_rms_min_mPa": 1000*k*abs(inp.gravity_m_s2-ac),
        "instant_surface_area_rms_max_mPa": 1000*k*(inp.gravity_m_s2+ac),
        "gravity_surface_rms_floor_mPa": 1000*k*inp.gravity_m_s2,
        "deterministic_drift_bound_um": bound*1e6 if bound is not None else None,
        "deterministic_drift_bound_fraction_R": bound/inp.radius_m if bound is not None else None,
        "centrifugal_displacement_magnitude_um": c*1e6 if c is not None else None,
        "gravity_displacement_bound_um": grav*1e6 if grav is not None else None,
        "centrifugal_acceleration_g": ac/inp.gravity_m_s2,
        "brownian_free_3D_RMS_um": math.sqrt(6*diffusivity*inp.duration_s)*1e6,
        "initial_clearance_um": initial_gap*1e6,
        "remaining_deterministic_clearance_bound_um": remaining_gap*1e6 if remaining_gap is not None else None,
        "local_slip_Re": rep_local, "in_pod_slip_Re_bound": rep_pod,
        "particle_rotation_Re": rerot, "rotation_St": st,
        "local_particle_screen": local_ok,
        "deterministic_clearance_screen": clearance_ok,
        "fixed_radius_screen": fixed_radius_ok,
        "admissible": {
            "particle_surface_rms_mPa": stress_ok,
            "deterministic_drift_bound_um": transport_ok,
            "centrifugal_acceleration_g": True,
        },
        "flags": flags,
        "evidence": "analytical_candidate_not_experimentally_validated",
    }


def tied(a: float, b: float) -> bool:
    return abs(a-b) <= 1e-12*max(abs(a), abs(b), 1e-15)


def summarize(rows: list[dict[str, Any]], metric: str, target: float, tolerance: float) -> dict[str, Any] | None:
    if not rows:
        return None
    low, high = min(r[metric] for r in rows), max(r[metric] for r in rows)
    minima = [r for r in rows if tied(r[metric], low)]
    maxes = [r for r in rows if tied(r[metric], high)]
    error = min(abs(r[metric]-target) for r in rows)
    # Preserve monotone endpoint selection for out-of-range targets even if an
    # enormous target would round all target-minus-value differences identically.
    if target < low:
        closest = minima
    elif target > high:
        closest = maxes
    else:
        closest = [r for r in rows if abs(abs(r[metric]-target)-error) <= 1e-12*max(abs(r[metric]), abs(target), 1e-15)]
    representative = min(minima, key=lambda r: r["rpm"])
    closest_representative = min(closest, key=lambda r: r["rpm"])
    target_position = "below_achievable_range" if target < low and not tied(target, low) else "above_achievable_range" if target > high and not tied(target, high) else "inside_achievable_range"
    return {
        "sample_count": len(rows), "metric_minimum": low, "metric_maximum": high,
        "metric_span": high-low,
        "minimum_rpm": representative["rpm"], "minimum_tie_rpms": [r["rpm"] for r in minima],
        "minimum_tie_count": len(minima), "minimum_tie_range_rpm": [min(r["rpm"] for r in minima), max(r["rpm"] for r in minima)],
        "maximum_tie_rpms": [r["rpm"] for r in maxes],
        "closest_target_rpm": closest_representative["rpm"], "closest_target_value": closest_representative[metric],
        "closest_absolute_error": error, "closest_signed_error": closest_representative[metric]-target,
        "closest_tie_rpms": [r["rpm"] for r in closest], "closest_tie_count": len(closest),
        "closest_within_user_tolerance": error <= tolerance,
        "target_position": target_position,
        "metric_range_within_user_tolerance": high-low <= tolerance,
        "all_rpms_numerically_equivalent": len(minima) == len(rows),
        "all_rpms_exactly_equal_in_computed_values": all(r[metric] == rows[0][metric] for r in rows),
        "minimum_is_at_grid_edge": representative["rpm"] in (rows[0]["rpm"], rows[-1]["rpm"]),
        "tie_rule": "lowest RPM among numerically tied sampled values; all tied RPMs retained",
        "minimum_details": representative, "closest_details": closest_representative,
    }


def optimize(inp: Inputs) -> dict[str, Any]:
    validate(inp)
    grid = rpm_grid(inp.rpm_min, inp.rpm_max, inp.rpm_step)
    rows = [evaluate(inp, rpm) for rpm in grid]
    formal_rows = [row for row in rows if row[inp.metric] is not None]
    accepted = [row for row in formal_rows if row["admissible"][inp.metric]]
    primary = summarize(accepted, inp.metric, inp.target, inp.target_tolerance)
    formal = summarize(formal_rows, inp.metric, inp.target, inp.target_tolerance)
    return {
        "schema_version": "1.0", "model_version": VERSION,
        "inputs": asdict(inp), "metric": METRICS[inp.metric],
        "status": "analytical_candidates_available" if primary else "no_admissible_candidate",
        "prediction_uncertainty_established": False,
        "primary": primary, "formal_only_unfiltered": formal,
        "grid": {"count": len(grid), "rpm_values": grid, "includes_both_bounds": True,
                 "resolution_is_sampling_not_accuracy": True},
        "rows": rows,
        "scope": [
            "Already-spun-up ideal rigid carrier; no startup or empirical PIV calibration.",
            "Horizontal axis and transverse gravity; isolated passive sphere, one-way coupling.",
            "No claim of achieved biological microgravity or zero total cellular stress.",
            "Clearance is a deterministic bound; Brownian motion is unbounded and is shown separately.",
            "No interpolation across invalid samples; closest target is among sampled admissible RPMs.",
            "An empty admissible set must not be replaced by the formal optimum in the primary output.",
        ],
    }


def exact_unbounded_displacement(inp: Inputs, rpm: float, phase: float, t: float) -> float:
    """Independent complex expression used only to verify the conservative bound."""
    d = inp.particle_diameter_um*1e-6
    B = (inp.particle_density_kg_m3-inp.fluid_density_kg_m3)*d*d/(18*inp.viscosity_Pa_s)
    omega = rpm*2*math.pi/60
    lam = B*omega*omega
    z0 = inp.radius_m*inp.radius_fraction*cmath.exp(1j*phase)
    if omega == 0:
        z = z0-1j*B*inp.gravity_m_s2*t
    else:
        z = math.exp(lam*t)*z0-1j*B*inp.gravity_m_s2*(math.exp(lam*t)-cmath.exp(-1j*omega*t))/(lam+1j*omega)
    return abs(z-z0)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", type=Path, help="JSON object matching Inputs; omitted keys use explicit defaults")
    parser.add_argument("--output", type=Path, help="Output JSON; stdout when omitted")
    args = parser.parse_args()
    inp = Inputs(**json.loads(args.input.read_text(encoding="utf-8-sig"))) if args.input else Inputs()
    result = optimize(inp)
    encoded = json.dumps(result, ensure_ascii=False, indent=2, allow_nan=False)
    if args.output:
        args.output.write_text(encoded, encoding="utf-8")
    else:
        print(encoded)


if __name__ == "__main__":
    main()
