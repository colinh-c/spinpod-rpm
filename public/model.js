/* Browser port of biologist-tool/optimizer/bounded_optimizer.py and Choose RPM.
   Classic script so the dashboard also works as a local file without a server. */
(() => {
  'use strict';

  const gravity = 9.81;
  const boltzmann = 1.380649e-23;
  const waterDensity = 998.2;
  const profiles = [
    ['water_passive_2um_heavy', 2, 1.08, 1078.056],
    ['water_passive_2um_neutral', 2, 1.00, 998.2],
    ['water_passive_2um_light', 2, 0.92, 918.344],
    ['water_passive_20um_heavy', 20, 1.08, 1078.056],
    ['water_passive_20um_light', 20, 0.92, 918.344],
  ].map(([id, diameterUm, densityRatio, particleDensity]) => ({
    id, label: diameterUm + ' µm · ' + densityRatio.toFixed(2) + '× water density',
    diameterUm, densityRatio, particleDensity, fluidDensity: waterDensity,
    viscosity: 0.001, temperature: 293.15,
  }));
  const vessels = [
    {id: 'tube30x100', label: 'Tube · 30 × 100 mm', radiusM: 0.015, depthM: 0.100},
    {id: 'disk20x10', label: 'Disk · 20 × 10 mm', radiusM: 0.010, depthM: 0.010},
    {id: 'tube20x100', label: 'Tube · 20 × 100 mm', radiusM: 0.010, depthM: 0.100},
  ];
  const metrics = {
    stress: {label: 'Particle-surface stress', unit: 'mPa', tolerance: 0.001},
    drift: {label: 'Deterministic particle drift', unit: 'µm', tolerance: 0.01},
    acceleration: {label: 'Centrifugal acceleration', unit: 'g', tolerance: 0.00001},
  };
  const defaults = {
    profileId: 'water_passive_2um_heavy', vesselId: 'tube30x100', metric: 'stress',
    target: 0, rpmMin: 1, rpmMax: 20, rpmStep: 1, duration: 300, radiusFraction: 0.8,
    maxG: null, tolerance: 0.001,
  };

  function numeric(raw, label) {
    if ((typeof raw !== 'number' && typeof raw !== 'string') ||
        (typeof raw === 'string' && raw.trim() === '') || !Number.isFinite(Number(raw))) {
      throw new Error('Enter a number for ' + label + '.');
    }
    return Number(raw);
  }

  function positive(raw, label) {
    const value = numeric(raw, label);
    if (value <= 0) throw new Error('Use a positive value for ' + label + '.');
    return value;
  }

  function nonnegative(raw, label) {
    const value = numeric(raw, label);
    if (value < 0) throw new Error('Use zero or more for ' + label + '.');
    return value;
  }

  function readInputs(overrides) {
    const input = {...defaults, ...overrides};
    const profile = profiles.find(item => item.id === input.profileId);
    const vessel = vessels.find(item => item.id === input.vesselId);
    if (!profile) throw new Error('Choose a material profile.');
    if (!vessel) throw new Error('Choose a vessel.');
    if (!Object.hasOwn(metrics, input.metric)) throw new Error('Choose a quantity to optimize.');
    const property = (key, label) => positive(key in input ? input[key] : profile[key], label);
    const config = {
      vessel, metric: input.metric,
      target: nonnegative(input.target, 'target'), duration: positive(input.duration, 'observation time'),
      tolerance: nonnegative(overrides.tolerance === undefined ? metrics[input.metric].tolerance : input.tolerance, 'target tolerance'),
      min: nonnegative(input.rpmMin, 'minimum RPM'), max: nonnegative(input.rpmMax, 'maximum RPM'),
      step: positive(input.rpmStep, 'RPM step'), radiusFraction: numeric(input.radiusFraction, 'reference radius'),
      maxG: input.maxG == null || input.maxG === '' ? null : nonnegative(input.maxG, 'acceleration limit'),
      diameter: property('diameterUm', 'particle diameter') * 1e-6,
      particleDensity: property('particleDensity', 'particle density'), fluidDensity: property('fluidDensity', 'fluid density'),
      viscosity: property('viscosity', 'viscosity'), temperature: property('temperature', 'temperature'),
    };
    if (config.max < config.min) throw new Error('Maximum RPM must be at least minimum RPM.');
    if (config.radiusFraction <= 0 || config.radiusFraction >= 1) {
      throw new Error('Use a reference radius between 0 and 1, excluding both endpoints.');
    }
    config.radius = vessel.radiusM * config.radiusFraction;
    if (config.diameter / 2 >= Math.min(vessel.radiusM - config.radius, vessel.depthM / 2)) {
      throw new Error('The particle does not fit at this starting position.');
    }
    return config;
  }

  function rpmGrid(min, max, step) {
    if (min === max) return [min];
    const count = Math.max(2, Math.ceil((max - min) / step - 1e-12) + 1);
    if (count > 201) throw new Error('Use a larger RPM step or narrower range to sample at most 201 rates.');
    return Array.from({length: count}, (_, i) => i === count - 1 ? max : min + i * step);
  }

  function evaluate(p, rpm, brownian) {
    const d = p.diameter;
    const densityContrast = p.particleDensity - p.fluidDensity;
    const slipFactor = densityContrast * d ** 2 / (18 * p.viscosity);
    const omega = rpm * 2 * Math.PI / 60;
    const radialAcceleration = omega ** 2 * p.radius;
    const growthRate = slipFactor * omega ** 2;
    const exponent = growthRate * p.duration;
    const acceleration = radialAcceleration / gravity;
    const stress = 1000 * Math.sqrt(6) * Math.abs(densityContrast) * d / 18 * Math.hypot(gravity, radialAcceleration);
    let centrifugalDrift = null;
    let gravityDrift = null;
    let drift = null;
    if (Math.abs(exponent) <= 50) {
      const growthBound = Math.exp(Math.max(exponent, 0));
      centrifugalDrift = p.radius * Math.abs(Math.expm1(exponent));
      const durationBound = omega === 0 ? p.duration :
        Math.min(p.duration * growthBound, (growthBound + 1) / Math.hypot(growthRate, omega));
      gravityDrift = Math.abs(slipFactor) * gravity * durationBound;
      drift = (centrifugalDrift + gravityDrift) * 1e6;
    }
    const initialGap = p.vessel.radiusM - p.radius - d / 2;
    const slipAtRim = Math.abs(slipFactor) * (gravity + omega ** 2 * (p.vessel.radiusM - d / 2));
    const slipRe = p.fluidDensity * slipAtRim * d / p.viscosity;
    const rotationRe = p.fluidDensity * omega * d ** 2 / p.viscosity;
    const stokes = omega * (p.particleDensity + 0.5 * p.fluidDensity) * d ** 2 / (18 * p.viscosity);
    const localOK = slipRe <= 0.1 && rotationRe <= 0.1 && stokes <= 0.01 &&
      d / p.vessel.radiusM <= 0.01 && d / p.vessel.depthM <= 0.01 && (d / 2) / initialGap <= 0.1;
    const remainingGap = drift === null ? 0 : initialGap - drift * 1e-6;
    const clearanceOK = remainingGap > 0 && (d / 2) / remainingGap <= 0.1;
    const fixedRadiusOK = centrifugalDrift !== null && centrifugalDrift <= 0.1 * p.radius &&
      gravityDrift <= 0.1 * p.vessel.radiusM;
    const value = {stress, drift, acceleration}[p.metric];
    const reasons = [];
    if (p.maxG !== null && acceleration > p.maxG) reasons.push('Above the acceleration limit.');
    if (p.metric !== 'acceleration') {
      if (!localOK) reasons.push('Outside the passive-sphere model limits.');
      if (!clearanceOK) reasons.push('Predicted drift exceeds the clearance limit.');
      if (p.metric === 'stress' && !fixedRadiusOK) reasons.push('The fixed-radius stress estimate is unreliable here.');
    }
    if (!Number.isFinite(value)) reasons.push('The numerical range of the model is exceeded.');
    return {rpm, value, eligible: reasons.length === 0, reasons, stress, drift, acceleration, brownian};
  }

  function tied(a, b) {
    return Math.abs(a - b) <= 1e-12 * Math.max(Math.abs(a), Math.abs(b), 1e-15);
  }

  function calculate(inputs = {}) {
    const config = readInputs(inputs);
    const diffusivity = boltzmann * config.temperature / (3 * Math.PI * config.viscosity * config.diameter);
    const brownian = Math.sqrt(6 * diffusivity * config.duration) * 1e6;
    if (!Number.isFinite(brownian)) throw new Error('The material values exceed the numerical range of the model.');
    const rows = rpmGrid(config.min, config.max, config.step).map(rpm => evaluate(config, rpm, brownian));
    const accepted = rows.filter(row => row.eligible);
    const result = {rows, eligibleCount: accepted.length, minimum: null, closest: null, maximum: null,
      minTieCount: 0, closestTieCount: 0, mismatch: null, withinTolerance: false, targetPosition: null, brownian};
    if (!accepted.length) return result;

    const low = Math.min(...accepted.map(r => r.value));
    const high = Math.max(...accepted.map(r => r.value));
    const minima = accepted.filter(r => tied(r.value, low));
    const maxima = accepted.filter(r => tied(r.value, high));
    const target = config.target;
    const smallestError = Math.min(...accepted.map(r => Math.abs(r.value - target)));
    const position = target < low ? 'below' : target > high ? 'above' : 'inside';
    const closest = position === 'below' ? minima : position === 'above' ? maxima : accepted.filter(r =>
      Math.abs(Math.abs(r.value - target) - smallestError) <= 1e-12 * Math.max(Math.abs(r.value), Math.abs(target), 1e-15));
    const mismatch = Math.abs(closest[0].value - target);
    return {...result, minimum: minima[0], closest: closest[0], maximum: accepted.find(r => r.value === high),
      minTieCount: minima.length, closestTieCount: closest.length, mismatch,
      withinTolerance: mismatch <= config.tolerance, targetPosition: position};
  }

  const model = {profiles, vessels, metrics, defaults, calculate};
  globalThis.SpinPodModel = model;
  if (typeof module !== 'undefined' && module.exports) module.exports = model;
})();
