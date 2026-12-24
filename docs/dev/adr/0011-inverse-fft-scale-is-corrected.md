# ADR 0011: the scale of the inverse FFT is corrected in place

**Status:** proposed (2026-12-24); merging the pull request accepts it.

**Context.** `scubas.utils.fft` returns `2 / N` times the real FFT, and `ifft` multiplied the inverse by `2 * n` with `n = N / 2 + 1`.
The round trip returned `2 (1 + 2 / N)` times the signal, so every electric field computed from a magnetic record, and every voltage
from it, was twice too large. All PyPI releases (0.1.1 to 0.2.0) have it. It is not a convention: the transfer function is already the
ratio of the seafloor field to the surface magnetic field (C2022 Eq 2), the analytic solution of C2022 Eq 25 has no factor 2, and C2022 Figure 5
shows a slope of 1. The checks compared shapes by correlation, which cannot see a scale.

**Decision.** `ifft` multiplies by `n - 1 = N / 2`. This changes the default output, an exception to
[ADR 0005](0005-known-defects-are-pinned.md), which asks for a new function or option. The exception is limited to this defect.

**Consequences.** Fields and voltages from a magnetic record are divided by `2 (1 + 2 / N)`; a field given by the user is not affected.
To reproduce an earlier result install `scubas==0.2.0`, or multiply the new one by `2 (1 + 2 / N)`. The compatibility baseline is
regenerated for the arrays that moved, and only those. Published comparisons that used the time-domain fields need review by their
authors. An amplitude test now stands next to the correlation test.

**Rejected.** An option that is off by default (a new user would still get doubled voltages without knowing); correcting `to_Efields`
and leaving `ifft` (two wrong factors that cancel); changing `fft` (its `2 / N` gives sine amplitudes, which is useful).
