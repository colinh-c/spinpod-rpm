const test = require('node:test');
const assert = require('node:assert/strict');
const { calculate, profiles, vessels } = require('../public/model.js');

test('default tube example reproduces the guide and the workbook', () => {
  const r = calculate({target: 0.25});
  assert.equal(r.minimum.rpm, 1);
  assert.equal(r.closest.rpm, 20);
  assert.equal(r.targetPosition, 'above');
  assert.equal(r.rows.length, 20);
  assert.ok(Math.abs(r.minimum.value - 0.21321103368) < 1e-10);
  assert.ok(Math.abs(r.maximum.value - 0.21321410293) < 1e-10);
  assert.ok(Math.abs(r.mismatch - 0.03678589707) < 1e-10);
  assert.equal(calculate({metric: 'drift'}).minimum.rpm, 13);
  assert.equal(calculate({metric: 'drift', vesselId: 'disk20x10'}).minimum.rpm, 15);
});

test('density-matched particles have zero density-slip stress across both end points', () => {
  const r = calculate({profileId: 'water_passive_2um_neutral', rpmMin: 1, rpmMax: 2, rpmStep: 0.3});
  assert.equal(r.minTieCount, 5);
  assert.equal(r.minimum.rpm, 1);
  assert.equal(r.rows.at(-1).rpm, 2);
  assert.equal(r.maximum.value, 0);
  assert.ok(r.brownian > 0);
});

test('each starter profile and vessel produces an eligible acceleration estimate', () => {
  assert.equal(profiles.length, 5);
  assert.equal(vessels.length, 3);
  for (const profile of profiles) {
    for (const vessel of vessels) {
      const r = calculate({profileId: profile.id, vesselId: vessel.id, metric: 'acceleration'});
      assert.equal(r.eligibleCount, 20);
      assert.equal(r.minimum.rpm, 1);
    }
  }
});

test('excluded rates never become recommendations', () => {
  const r = calculate({maxG: 0});
  assert.equal(r.minimum, null);
  assert.equal(r.closest, null);
  assert.equal(r.eligibleCount, 0);
  assert.throws(() => calculate({rpmStep: 0}));
});
