# Offline certificate for the cooled-wall theorem

From this directory, run the following with Python 3.9 or later. The checker uses the standard library, needs a writable temporary directory and makes no network requests.

```sh
python3 -I -S -B run.py
```

Success requires exit status zero and the final line `PASS: all certificate checks and negative controls completed.` An earlier PASS line covers only its own check. Keep the files byte-for-byte intact, including line endings. The runner checks five SHA-256 digests, copies those exact bytes to a fresh temporary directory and runs each stage in a separate interpreter. It stops on any failure.

The result concerns the hottest **region** on the front of a 20 × 18 mm rectangle with a centered circular hole of radius 6 mm. For the boundary conditions in the preprint, the sole tie occurs at a radius-based Biot number strictly between 0.4810788067 and 0.4810788070. Only the center and the two edges maximize the front temperature at the tie. Exact locations of regional maxima are certified on [0.48107880, 0.48107882]. Outside this interval the conclusion selects the winning region.

## What the checks establish

The preprint supplies the continuum argument. These programs verify its finite inequalities using integers and rational arithmetic. Floating-point values in the transcript are for display.

- `witness.json` contains 21 arrays keyed by `p/q`, with `1/0` for the isothermal limit. Divide the integers by 10⁵⁵ to obtain the coefficients in Section 1. Keep the displayed numerator and denominator because the basis uses both.
- `thermal.py` checks the residuals, peak bounds, local change of sign, negative secant and global regional gaps in Sections 1–4.
- `endpoints.py` uses those results to localize both regional maxima and bound the transition in Section 5.
- `audit.py .` evaluates the Laurent derivatives independently at 12,570 integer inputs across 105 polynomial identities. After the substitution t = s/(1+s) and clearing denominators, each degree-D identity is tested at s = 0 through D. The audit also minimizes the interpolation quadratics directly and checks the alternate endpoint estimate below. It shares the primary point, residual and regional gap routines.
- `negative_tests.py` changes a logarithmic coefficient in memory at three separate anchors. Each corresponding inequality check must reject the altered witness.

## Alternate endpoint estimate

Use the even reflection in Section 5 with disk radii 2.9 mm at the center and 3.5 mm at the corner. Both disks avoid the channel since the distances to it are 3 mm and (√181 − 6) mm. The reflected function has magnitude at most 9 + 3.5 < 13. Write m = 29 or 35 respectively. The inward drop d(t) at distance 0.1√t mm has coefficients bounded by 26/m²ᵏ for powers tᵏ with k ≥ 1. For 0 < t ≤ 1, the linear term cancels from d(t)/t − d(1). Each remaining factor |tᵏ⁻¹ − 1| is at most one, giving

```text
|d(t)/t − d(1)| ≤ sum over k ≥ 2 of 26/m^(2k) = 26 / (m²(m² − 1)).
```

Throughout the localization interval, the checked lower bound for d(1) exceeds this tail by more than 10⁻⁶ mm at both endpoints. Thus the drop is strictly positive. Together with the exclusions in Section 3 this proves endpoint localization by a second estimate.
