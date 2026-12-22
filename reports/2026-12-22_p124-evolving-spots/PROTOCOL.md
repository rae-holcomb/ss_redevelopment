# Protocol: the `unpopular` shortlist on evolving spots (first half of P124)

Written on 2026-12-22 and committed **before any result was seen**. One star was run once to time the code; its answers were deleted unread. Code: `tools/lc_pilot/spots_unpopular.py` (runs) and `spots_compare.py`
(counts and choice). No setting or combination rule from the tuning (P122) is changed.

1. **Options.** A + B (stronger answer), triple (both current + C, vote), A + D (stronger answer). For comparison: the current version without the polynomial, both current versions (stronger answer), and A alone.
2. **Stars.** The 15 quiet pilot stars. The 8 tuning and 7 held-out stars are also reported separately. The held-out stars were scored once before, so this is a second look, not a fresh test.
3. **Spots.** `pixel_injection.EvolvingSpots`: about 20 spots present at once at latitudes 10-40 deg, seen equator-on, solar-like differential rotation (shear 0.2), one signal running on across sectors. Equatorial
   periods 1, 3, 7, 10, 15, 20, 25, 30 d. Spot lifetimes (e-folding, growth and decay alike) 1, 4 and 1000 rotations; with 1000 the spots do not change, but they still drift. Eight random patterns for each star, period
   and lifetime.
4. **Amplitude** = half the peak-to-peak range over the star's whole window: 0.5, 1, 2%. For a sinusoid that is its semi-amplitude, as in the tuning. An evolving star is usually less variable than its peak, so at the same
   number it is a weaker signal than a sinusoid.
5. **Also:** steady sinusoids at the same periods (two phases), and nothing injected.
6. **Reference for what is possible:** the same signals at the same cadences without pixels or correction, with white noise at the star's own level (its 30-min scatter in the current version). Sector medians are divided out as
   for the real light curves. A second reference keeps the levels, which shows what that division costs.
7. **Pipeline change first.** The tuning used the older comb check. The sinusoids are rerun with the current default (`_v10`) and compared with the tuning's answers for the same signals before the spots are read.
8. **Outcomes.** *Success* = within 10% of the equatorial period or of the period range of the spots' latitudes (the project's usual rule; with this shear the range reaches 9% beyond the equatorial period). *Alias* = half or double.
   *Wrong* = any other. *None* = no period. *False* = any period with nothing injected, counted for a combination as a whole.
9. **Choice.** Over spots at 7-30 d, all lifetimes and amplitudes, all 15 stars, with 95% ranges from resampling stars. Start from A + B, the tuning's choice. If it does not beat the current version with a range above zero, or
   clearly loses 1-3 d rotators, fall back to the current version. Move to the triple or A + D only if it has clearly more successes, not clearly more alias and wrong answers, and does not clearly lose 1-3 d rotators. "Clearly" = the
   range excludes zero. False periods are reported beside the choice; 15 stars cannot decide on them.
10. **Outcome:** which option to carry forward, not an adopted setting.
