# Changelog

## Unreleased: bug-fix release

The code version used in Marin & Ries (bioRxiv 2025.04.08.647786) stays
available under the tag `SimuFLUXv0`.

### Changes that alter simulation results

- **Abberior sequences: background abort threshold** (MATLAB and Python).
  `bgcThreshold` (Hz) was converted to photons with a factor 1e-6 instead of
  1e-3, so the "background" abort only fired on zero photons. Traces now end
  when the detected photons in a pattern stay below `bgcThreshold` for longer
  than `maxOffTime`, as on the instrument (for example after bleaching or
  blinking off). A numeric `maxOffTime` in the JSON (seconds) is now converted
  to ms correctly.
- **Abberior sequences: recentering after an invalid localization** (MATLAB
  and Python). After the first localization rejected by the CFR check, EOD
  and galvo recentering stopped for the rest of the trace. Now only the
  current iteration's estimate decides. This affects tracking and imaging
  with `ccrLimit` (examples 3, 10, 11).
- **Gaussian / pinhole-orbit estimator with a centre point** (MATLAB and
  Python). The centre-point correction in `est_GaussLSQ1_2D` was unreachable,
  so estimates with a centre measurement were scaled by about 0.8.
- **Bleaching budget** (MATLAB and Python). `FlBleach`/`FlBlinkBleach`
  compared detected photons with the remaining emitted photons. With a
  pinhole (detection factor < 1) fluorophores bleached too early, and the
  budget could become negative.
- **`efo`/`efc`** (MATLAB and Python) were recomputed for all localizations
  with the current iteration's dwell times; now per localization.
- **Python: last localization** of every `runSequence` was dropped.
- **Python: z scans and collections.** The `zscan` pattern was (−1, −1)
  instead of (−1, +1), so z was not localized; z offsets of collections with
  three or more fluorophores were applied to the wrong fluorophore.
- **Python: vectorial PSF interpolation.** If any query point was outside the
  PSF grid, all points of that call were evaluated by nearest neighbour.
  Collections with a distant fluorophore were affected.
- **Python: small changes.** Standard deviations use N−1 like MATLAB
  (larger by sqrt(N/(N−1))); vectorial PSFs are normalized at the focal plane
  (values change by a constant factor, about 0.08% on the default grid);
  estimates in `SimSequencefile` were rounded to whole nm; scouting grids can
  gain one column (as in MATLAB).

### Fixes without effect on results

- Python works with numpy ≥ 2.4 (tested with 2.3 and 2.5).
- Python: `maxlocs=1`, `repetitions>1`, `est_qLSQ1_2D`, per-point dwell
  times, `calculateCRBdirect` with partial dims, `psf_sequence` with
  non-vectorial PSFs and pinhole lists, `setpinhole` with name-value pairs,
  PSF modifiers in any order, PSF cache keys, `plotpositions`, `export`.
- `scan_fov` always restores the fluorophore position.
- MATLAB: `PsfDonut2D` with several fluorophores and a z pinhole.
- Examples and notebooks: ex2 zero offset, ex2b focus slice, ex2d variable
  name, ex4 Eilers brightness, ex5 vibration frequency (now `sin(2πft)`, f in
  kHz), ex7 Gauss pattern, ex10 labels, ex11 MSD, lost-track indices and
  "better estimator" (it ran with zero iterations before); notebooks use the
  standard `python3` kernel.

### Known limitations, not changed in this release

- The `pinholeorbit` option is stored but not used: "phl" iterations are
  simulated with a fixed pinhole.
- Vectorial PSF: the axial field component E_z is too small by the immersion
  index, the pupil is always flat (the yaml `gauss` fill is not applied), and
  the pinhole PSF is computed at the excitation wavelength.
- Example parameters differ between some MATLAB scripts and Python notebooks,
  so their figures are not directly comparable.
