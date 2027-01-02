# Astronomy

Solar position and satellite visibility calculations.

## SunCalculator

**Solar position and sunrise/sunset computation.**

Calculates sunrise, sunset, and day length for any location and date using the Earth's axial tilt and the equation of time. The lunar phase is approximated using the synodic month period.

**Algorithm:**
- Ecliptic longitude: λ = M + C + 282.9373°, at local noon
- Solar declination: sin(δ) = sin(λ) × sin(23.4393°)
- Hour angle from zenith angle: cos(ω) = (sin(−0.833°) − sin(φ)sin(δ)) / (cos(φ)cos(δ))
- Equation of time: E = −0.0053 sin(M) + 0.0069 sin(2λ), in days
- Solar noon: 12:00 − longitude/15° − E
- Lunar cycle: 29.53-day synodic month approximation

**References:**
- NOAA Solar Calculator - [gml.noaa.gov/grad/solcalc](https://gml.noaa.gov/grad/solcalc/)
- Meeus, J. - ["Astronomical Algorithms"](https://dn710207.ca.archive.org/0/items/astronomicalalgorithmsjeanmeeus1991/Astronomical%20Algorithms-%20Jean%20Meeus%20%281991%29.pdf), 2nd ed., Willmann-Bell, 1998, Chapters 12–15

## VisualMagnitudeCalculator

**Apparent visual magnitude and naked-eye visibility for satellites.**

Determines whether a satellite pass is visible to the naked eye by computing apparent brightness at sampled points along the trajectory, accounting for observer darkness, satellite illumination, range, and phase angle.

**Algorithm:**
- Sun elevation: NOAA-based J2000.0 model - mean anomaly, equation of center, ecliptic longitude, right ascension, hour angle via GMST, then elevation from the fundamental astronomical triangle
- Sun azimuth: from the same hour angle and declination, so that the geometry below knows which side of the sky the satellite is on
- Earth shadow: cylinder of one Earth radius, tested against the satellite's real position (azimuth, elevation, range). A satellite overhead enters it when the Sun is acos(Re/r) below the horizon: 20° for the ISS
- Apparent magnitude: m = m_std + 5 log₁₀(r/r_std) + Δm_phase
  - Range correction: inverse square law (5 mag per decade of distance)
  - Phase correction: Lambertian diffuse sphere model - Δm = −2.5 log₁₀[Φ(θ)/Φ(θ_std)], Φ(θ) = [sin θ + (π−θ) cos θ]/π
- Visibility criterion: apparent magnitude ≤ 6.0 (naked-eye limit in dark skies), at least 10° above the horizon

**References:**
- McCants, M. - ["Visual Satellite Observer's FAQ: Predicting Satellite Brightness"](https://www.heavens-above.com/faq.aspx)
- Astronomical magnitude system: Pogson, N.R. - ["Magnitudes of Thirty-six of the Minor Planets"](https://academic.oup.com/mnras/article/17/1/12/956950), MNRAS 17, 1857
- Standard magnitude convention: 1000 km range, half lit (90° phase angle)
