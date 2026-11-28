"""Implementation checks and Excel comparison fixtures; not physical validation."""
from dataclasses import asdict, replace
import json
import math
from pathlib import Path

from bounded_optimizer import Inputs, METRICS, evaluate, exact_unbounded_displacement, optimize, rpm_grid, validate

OUT = Path(__file__).resolve().parent
checks = []


def check(name, fn):
    fn()
    checks.append({"name": name, "passed": True})


def assert_true(value, message="assertion failed"):
    assert value, message


def close(a, b, rtol=1e-10, atol=1e-12):
    assert math.isclose(a, b, rel_tol=rtol, abs_tol=atol), (a, b)


def raises(fn):
    try:
        fn()
    except ValueError:
        return
    raise AssertionError("Expected ValueError")


base = Inputs()
check("Default includes each integer RPM from 1 through 20", lambda: assert_true(rpm_grid(1, 20, 1) == list(range(1, 21))))
check("Nondivisible interval includes exact upper endpoint", lambda: assert_true(rpm_grid(1, 2, .3) == [1, 1.3, 1.6, 1.9, 2]))
check("Exactly 201 points accepted", lambda: assert_true(len(rpm_grid(0, 20, .1)) == 201))
check("More than 201 points rejected", lambda: raises(lambda: rpm_grid(0, 20, .099)))
check("Descending bounds rejected", lambda: raises(lambda: rpm_grid(20, 1, 1)))
check("Zero and nonfinite physical inputs rejected", lambda: [raises(lambda p=p: validate(p)) for p in [replace(base, viscosity_Pa_s=0), replace(base, radius_fraction=1), replace(base, particle_diameter_um=math.nan), replace(base, gravity_m_s2=0)]] )

default = optimize(base)
check("Default surface stress minimum is 1 RPM", lambda: assert_true(default["primary"]["minimum_rpm"] == 1))
check("Default cycle RMS at 20 RPM matches previous derivation", lambda: close(default["primary"]["metric_maximum"], .21321239778735024))
check("Tiny RPM stress differences are not falsely exact ties", lambda: assert_true(default["primary"]["minimum_tie_count"] == 1))
check("Tiny stress variation is flagged within user tolerance", lambda: assert_true(default["primary"]["metric_range_within_user_tolerance"]))
check("Zero stress target remains explicitly below range", lambda: assert_true(default["primary"]["target_position"] == "below_achievable_range"))
target_above = optimize(replace(base, target=.25))
check("Out-of-range target returns closest allowed RPM", lambda: assert_true(target_above["primary"]["closest_target_rpm"] == 20 and target_above["primary"]["target_position"] == "above_achievable_range"))
check("Huge target still selects the metric-maximum endpoint", lambda: assert_true(optimize(replace(base, target=1e30))["primary"]["closest_target_rpm"] == 20))
midpoint = (evaluate(base, 1)["particle_surface_rms_mPa"]+evaluate(base, 2)["particle_surface_rms_mPa"])/2
check("Midpoint target preserves two numerical closest ties", lambda: assert_true(optimize(replace(base, rpm_max=2, target=midpoint))["primary"]["closest_tie_count"] == 2))
check("Surface traction independent of viscosity in terminal model", lambda: close(evaluate(replace(base, viscosity_Pa_s=.002), 20)["particle_surface_rms_mPa"], evaluate(base, 20)["particle_surface_rms_mPa"]))
check("Surface traction scales linearly with particle diameter", lambda: close(evaluate(replace(base, particle_diameter_um=20), 20)["particle_surface_rms_mPa"], 10*evaluate(base, 20)["particle_surface_rms_mPa"]))
check("Brownian RMS scales as inverse square root of diameter", lambda: close(evaluate(replace(base, particle_diameter_um=20), 20)["brownian_free_3D_RMS_um"], evaluate(base, 20)["brownian_free_3D_RMS_um"]/math.sqrt(10)))

neutral = replace(base, particle_density_kg_m3=base.fluid_density_kg_m3)
for metric in ["particle_surface_rms_mPa", "deterministic_drift_bound_um"]:
    res = optimize(replace(neutral, metric=metric))
    check("Neutral all-RPM exact tie: "+metric, lambda res=res: assert_true(res["primary"]["minimum_tie_count"] == 20 and res["primary"]["metric_maximum"] == 0 and res["primary"]["all_rpms_numerically_equivalent"] and res["primary"]["all_rpms_exactly_equal_in_computed_values"]))
check("Neutral still has nonzero Brownian motion", lambda: assert_true(evaluate(neutral, 10)["brownian_free_3D_RMS_um"] > 0))
check("Zero RPM gravity displacement has no singularity", lambda: close(evaluate(base, 0)["deterministic_drift_bound_um"], 52.225824))
drift = optimize(replace(base, metric="deterministic_drift_bound_um"))
check("Default drift objective has interior sampled optimum", lambda: assert_true(drift["primary"]["minimum_rpm"] == 15 and not drift["primary"]["minimum_is_at_grid_edge"]))

too_large = optimize(replace(base, particle_diameter_um=1000, metric="deterministic_drift_bound_um"))
check("No admissible candidate does not silently use formal optimum", lambda: assert_true(too_large["primary"] is None and too_large["status"] == "no_admissible_candidate" and too_large["formal_only_unfiltered"] is not None))
check("Geometric acceleration survives particle-model failure", lambda: assert_true(optimize(replace(base, particle_diameter_um=1000, metric="centrifugal_acceleration_g"))["primary"] is not None))
check("Shortened final RPM interval cannot lose the upper-bound closest target", lambda: assert_true(optimize(replace(base, rpm_min=1, rpm_max=2, rpm_step=.3, target=.25))["primary"]["closest_target_rpm"] == 2))

# Test the bound against the exact closed-form deterministic trajectory at many
# independent time/phase samples, including signed density mismatch and zero RPM.
max_ratio = 0.0
sample_count = 0
for diameter in [2, 20, 100]:
    for ratio in [.92, 1.0, 1.08]:
        for horizon in [.01, 1, 30, 300]:
            inp = replace(base, particle_diameter_um=diameter, particle_density_kg_m3=base.fluid_density_kg_m3*ratio, duration_s=horizon)
            for rpm in [0, .001, 1, 10, 20, 100]:
                bound = evaluate(inp, rpm)["deterministic_drift_bound_um"]
                if bound is None:
                    continue
                bound *= 1e-6
                for phase_index in range(12):
                    phase = phase_index*2*math.pi/12
                    for time_index in range(21):
                        t = horizon*time_index/20
                        disp = exact_unbounded_displacement(inp, rpm, phase, t)
                        assert disp <= bound+1e-12*max(1, bound), (diameter, ratio, horizon, rpm, phase, t, disp, bound)
                        sample_count += 1
                        if bound > 1e-16:
                            max_ratio = max(max_ratio, disp/bound)
checks.append({"name": "Conservative drift bound contains sampled exact trajectories", "passed": True, "time_phase_samples": sample_count, "maximum_actual_over_bound": max_ratio})

# Same-size light/heavy stress magnitudes agree; signed migration need not have
# equal finite-time magnitudes because one exponent grows and the other decays.
check("Equal light/heavy density contrast gives equal local surface stress", lambda: close(evaluate(replace(base, particle_density_kg_m3=base.fluid_density_kg_m3*.92), 20)["particle_surface_rms_mPa"], evaluate(base, 20)["particle_surface_rms_mPa"]))

fixture_inputs = {
    "default_zero_stress": base,
    "default_target_0p25_mPa": replace(base, target=.25),
    "default_drift": replace(base, metric="deterministic_drift_bound_um", target=0, target_tolerance=.01),
    "default_drift_target_0p5_um": replace(base, metric="deterministic_drift_bound_um", target=.5, target_tolerance=.01),
    "default_centrifugal_target_0p001g": replace(base, metric="centrifugal_acceleration_g", target=.001, target_tolerance=.00001),
    "neutral_zero_stress": replace(neutral, metric="particle_surface_rms_mPa"),
    "neutral_nonzero_stress": replace(neutral, metric="particle_surface_rms_mPa", target=.1),
    "neutral_drift": replace(neutral, metric="deterministic_drift_bound_um", target_tolerance=.01),
    "include_zero_RPM": replace(base, rpm_min=0),
    "include_zero_RPM_drift": replace(base, rpm_min=0, metric="deterministic_drift_bound_um", target_tolerance=.01),
    "tube_drift": replace(base, radius_m=.015, depth_m=.1, metric="deterministic_drift_bound_um", target_tolerance=.01),
    "20um_heavy_drift": replace(base, particle_diameter_um=20, metric="deterministic_drift_bound_um", target_tolerance=.01),
    "100um_heavy_stress": replace(base, particle_diameter_um=100),
    "100um_heavy_drift": replace(base, particle_diameter_um=100, metric="deterministic_drift_bound_um", target_tolerance=.01),
    "1000um_no_admissible_drift": replace(base, particle_diameter_um=1000, metric="deterministic_drift_bound_um", target_tolerance=.01),
    "1000um_geometric_forcing": replace(base, particle_diameter_um=1000, metric="centrifugal_acceleration_g", target=.001),
    "nondivisible_grid": replace(base, rpm_min=1, rpm_max=2, rpm_step=.3, target=.25),
    "viscosity_doubled_drift": replace(base, viscosity_Pa_s=.002, metric="deterministic_drift_bound_um", target_tolerance=.01),
    "light_drift": replace(base, particle_density_kg_m3=base.fluid_density_kg_m3*.92, metric="deterministic_drift_bound_um", target_tolerance=.01),
}
fixtures = {name: optimize(inp) for name, inp in fixture_inputs.items()}
(OUT/"excel_fixtures.json").write_text(json.dumps(fixtures, indent=2, ensure_ascii=False, allow_nan=False), encoding="utf-8")
report = {"all_checks_passed": True, "checks": checks, "fixture_count": len(fixtures), "scope": "Algebra, deterministic bounds, bounded selection, input boundaries and model gates. No experimental, native CFD or biological validation."}
(OUT/"verification.json").write_text(json.dumps(report, indent=2, allow_nan=False), encoding="utf-8")
print(json.dumps({"passed_checks": len(checks), "exact_trajectory_samples": sample_count, "fixture_cases": len(fixtures), "default_drift_optimum_rpm": drift["primary"]["minimum_rpm"]}))
