// ────────────────────────────────────────────────────────────────────────────
// VisualMagnitudeCalculator.swift
// AllMySatKit · Astronomy
//
// Estimates the apparent visual magnitude of a satellite during a pass,
// accounting for range, illumination geometry, Earth's shadow, and
// observer twilight conditions.
//
// The apparent brightness of a satellite depends on:
//   1. Intrinsic brightness (standard magnitude at 1000 km, half lit)
//   2. Observer–satellite range (inverse-square dimming in magnitudes)
//   3. Phase angle between Sun–satellite–observer (Lambertian diffuse model)
//   4. Whether the satellite is in sunlight (outside Earth's shadow)
//   5. Whether the observer is in sufficient darkness (twilight check)
//
// Magnitude scale:
//   Astronomical apparent magnitude is logarithmic and inverted.
//   Δm = −2.5 × log₁₀(flux_ratio)
//   Lower values are brighter. Sirius = −1.46, naked eye limit ≈ +6.0.
//
// Copyright 2026 AllMySat · Apache License 2.0
// ────────────────────────────────────────────────────────────────────────────

import Foundation
import CoreLocation

// MARK: - Result Type

/// Visibility analysis for a complete satellite pass.
public struct PassVisibility: Sendable, Hashable {
    /// Peak (lowest numerical) apparent magnitude during the pass.
    /// Lower values = brighter.
    public let peakApparentMagnitude: Double

    /// Whether the satellite is potentially visible to the naked eye (mag ≤ 6.0).
    public let isNakedEyeVisible: Bool

    /// Fraction of trajectory points where the satellite is both sunlit
    /// and the observer is in twilight or darkness, in [0, 1].
    public let visibleFraction: Double

    /// Categorical brightness assessment.
    public let brightnessLabel: BrightnessLevel

    public init(peakApparentMagnitude: Double, isNakedEyeVisible: Bool,
                visibleFraction: Double, brightnessLabel: BrightnessLevel) {
        self.peakApparentMagnitude = peakApparentMagnitude
        self.isNakedEyeVisible = isNakedEyeVisible
        self.visibleFraction = visibleFraction
        self.brightnessLabel = brightnessLabel
    }

    /// Categorical brightness assessment of a satellite pass.
    public enum BrightnessLevel: String, Sendable, CaseIterable, Hashable {
        /// Easily visible, brighter than most stars (mag ≤ 0).
        case brilliant
        /// Clearly visible to the naked eye (0 < mag ≤ 2).
        case bright
        /// Visible in clear dark skies (2 < mag ≤ 4).
        case moderate
        /// At the limit of naked-eye visibility (4 < mag ≤ 6).
        case faint
    }
}

// MARK: - Sun Direction

/// Direction of the Sun in an observer's sky.
public struct SunDirection: Sendable, Hashable {
    /// Degrees from north, clockwise, in [0, 360).
    public let azimuth: Double

    /// Degrees above the horizon (negative = below).
    public let elevation: Double

    public init(azimuth: Double, elevation: Double) {
        self.azimuth = azimuth
        self.elevation = elevation
    }
}

// MARK: - Visual Magnitude Calculator

/// Estimates the apparent visual magnitude of a satellite during a pass.
///
/// All methods are pure functions with no shared state.
public enum VisualMagnitudeCalculator {

    // MARK: - Constants

    /// Limiting apparent magnitude for naked-eye visibility.
    ///
    /// Under ideal conditions (no light pollution, perfect dark adaptation).
    /// Source: Schaefer, B. - "Telescopic Limiting Magnitudes", PASP 102, 1990
    private static let nakedEyeLimit: Double = 6.0

    /// Reference range for standard (catalog) magnitude, in km.
    ///
    /// Standard magnitude is measured at 1000 km slant range.
    /// Source: McCants satellite visual magnitude database conventions.
    private static let standardRange: Double = 1000.0

    /// Reference phase angle for standard magnitude, in degrees.
    ///
    /// Source: McCants database convention (half lit, seen from the side).
    private static let standardPhaseAngle: Double = 90.0

    /// Lowest elevation a satellite is counted as visible from, in degrees.
    ///
    /// Below it, haze and the skyline hide even bright satellites. Prediction
    /// sites such as Heavens-Above use the same limit.
    private static let minimumElevation: Double = 10.0

    // MARK: - Sun Position

    /// Computes the Sun's elevation angle above the observer's horizon.
    ///
    /// Uses the low-precision solar position algorithm:
    ///   1. Mean anomaly from Julian centuries since J2000.0
    ///   2. Equation of center (3-term trigonometric series)
    ///   3. Ecliptic longitude → right ascension + declination
    ///   4. Greenwich Mean Sidereal Time → local hour angle
    ///   5. Altitude via the standard spherical astronomy formula
    ///
    /// Accuracy: ~0.01° for dates within ±50 years of J2000.0.
    ///
    /// - Parameters:
    ///   - date: UTC time.
    ///   - latitude: Observer latitude in degrees.
    ///   - longitude: Observer longitude in degrees.
    /// - Returns: Sun elevation in degrees (negative = below horizon).
    public static func sunElevation(date: Date, latitude: Double, longitude: Double) -> Double {
        sunDirection(date: date, latitude: latitude, longitude: longitude).elevation
    }

    /// Computes where the Sun stands in the observer's sky.
    ///
    /// Same algorithm and accuracy as ``sunElevation(date:latitude:longitude:)``,
    /// with the azimuth as well.
    ///
    /// - Parameters:
    ///   - date: UTC time.
    ///   - latitude: Observer latitude in degrees.
    ///   - longitude: Observer longitude in degrees.
    public static func sunDirection(date: Date, latitude: Double, longitude: Double) -> SunDirection {

        // Julian centuries since J2000.0
        let jd = AstrodynamicsConstants.julianDate(from: date)
        let T = (jd - AstrodynamicsConstants.j2000JulianDate) / 36525.0

        // ── Mean anomaly (degrees) ─────────────────────────────────
        // Source: Meeus, "Astronomical Algorithms", 2nd ed., Table 25.A
        let M = (357.5291 + 35999.0503 * T)
            .truncatingRemainder(dividingBy: 360.0)

        let Mrad = M * AstrodynamicsConstants.deg2rad

        // ── Equation of center ─────────────────────────────────────
        // 3-term trigonometric expansion for Earth's orbit eccentricity.
        // Source: Meeus, Chapter 25
        let C = 1.9146 * sin(Mrad)
               + 0.0200 * sin(2.0 * Mrad)
               + 0.0003 * sin(3.0 * Mrad)

        // ── Ecliptic longitude ─────────────────────────────────────
        // λ = M + C + ω + 180°
        // ω ≈ 102.9373° (longitude of perihelion)
        let eclLon = (M + C + 102.9373 + 180.0)
            .truncatingRemainder(dividingBy: 360.0) * AstrodynamicsConstants.deg2rad

        // ── Solar declination ──────────────────────────────────────
        // sin(δ) = sin(λ) × sin(ε)
        // ε ≈ 23.4393° (mean obliquity, IAU 2006)
        let obliquity = 23.4393 * AstrodynamicsConstants.deg2rad
        let sinDec = sin(eclLon) * sin(obliquity)
        let declination = asin(sinDec)

        // ── Right ascension ────────────────────────────────────────
        let rightAscension = atan2(
            sin(eclLon) * cos(obliquity),
            cos(eclLon)
        )

        // ── Greenwich Mean Sidereal Time ───────────────────────────
        // GMST at 0h UT + Earth rotation since midnight
        // Source: Meeus, Chapter 12
        let gmst = (280.46061837
                   + 360.98564736629 * (jd - AstrodynamicsConstants.j2000JulianDate))
            .truncatingRemainder(dividingBy: 360.0) * AstrodynamicsConstants.deg2rad

        // ── Local Hour Angle ───────────────────────────────────────
        let localSiderealTime = gmst + longitude * AstrodynamicsConstants.deg2rad
        let hourAngle = localSiderealTime - rightAscension

        // ── Elevation ──────────────────────────────────────────────
        // sin(h) = sin(φ)sin(δ) + cos(φ)cos(δ)cos(H)
        let latRad = latitude * AstrodynamicsConstants.deg2rad
        let sinElevation = sin(latRad) * sin(declination)
                         + cos(latRad) * cos(declination) * cos(hourAngle)

        // ── Azimuth ────────────────────────────────────────────────
        // From north, clockwise
        let azimuth = atan2(
            -cos(declination) * sin(hourAngle),
            sin(declination) * cos(latRad) - cos(declination) * sin(latRad) * cos(hourAngle)
        ) * AstrodynamicsConstants.rad2deg

        return SunDirection(
            azimuth: azimuth < 0 ? azimuth + 360.0 : azimuth,
            elevation: asin(max(-1.0, min(1.0, sinElevation))) * AstrodynamicsConstants.rad2deg
        )
    }

    // MARK: - Earth Shadow

    /// Determines whether a satellite seen in a given direction is in sunlight.
    ///
    /// Cylindrical shadow: the satellite is eclipsed when it is on the night side
    /// of the Earth and closer than one Earth radius to the axis of the shadow.
    /// The penumbra is ignored, a few seconds for a LEO satellite.
    ///
    /// - Parameters:
    ///   - sun: Direction of the Sun in the observer's sky.
    ///   - satelliteAzimuthDeg: Satellite azimuth, in degrees.
    ///   - satelliteElevationDeg: Satellite elevation, in degrees.
    ///   - rangeKm: Slant range from observer to satellite, in km.
    /// - Returns: `true` if the satellite is in sunlight.
    public static func isSatelliteSunlit(
        sun: SunDirection,
        satelliteAzimuthDeg: Double,
        satelliteElevationDeg: Double,
        rangeKm: Double
    ) -> Bool {

        let Re = AstrodynamicsConstants.earthMeanRadiusKm
        let sinElevation = sin(satelliteElevationDeg * AstrodynamicsConstants.deg2rad)

        // Satellite position from the Earth's center, split along the Sun's
        // direction. The observer stands at Re on the local vertical.
        let towardSun = Re * sin(sun.elevation * AstrodynamicsConstants.deg2rad)
            + rangeKm * cosSeparation(
                sun.elevation, satelliteElevationDeg,
                azimuthDelta: satelliteAzimuthDeg - sun.azimuth)
        if towardSun >= 0 { return true }

        let radiusSquared = Re * Re + rangeKm * rangeKm + 2.0 * Re * rangeKm * sinElevation
        return radiusSquared - towardSun * towardSun > Re * Re
    }

    /// Determines whether a satellite straight above the observer is in sunlight.
    ///
    /// It is while the Sun is less than `acos(Re / r)` below the horizon: 20° for
    /// the ISS, 81° for a geostationary satellite. For any other direction, use
    /// ``isSatelliteSunlit(sun:satelliteAzimuthDeg:satelliteElevationDeg:rangeKm:)``:
    /// the shadow is reached later toward the Sun, earlier away from it.
    ///
    /// - Parameters:
    ///   - sunElevationDeg: Sun elevation at the observer, in degrees.
    ///   - satelliteAltitudeKm: Satellite altitude above Earth's surface, in km.
    public static func isSatelliteSunlit(
        sunElevationDeg: Double,
        satelliteAltitudeKm: Double
    ) -> Bool {
        isSatelliteSunlit(
            sun: SunDirection(azimuth: 0, elevation: sunElevationDeg),
            satelliteAzimuthDeg: 0,
            satelliteElevationDeg: 90,
            rangeKm: satelliteAltitudeKm)
    }

    // MARK: - Apparent Magnitude

    /// Computes the apparent visual magnitude of a satellite.
    ///
    /// Two corrections are applied to the catalog (standard) magnitude:
    ///
    /// **Range correction** (inverse-square law in magnitude space):
    ///   Δm_range = 5 × log₁₀(range / range_std)
    ///
    /// **Phase angle correction** (Lambertian diffuse sphere):
    ///   Φ(θ) = (sin θ + (π − θ) cos θ) / π
    ///   Δm_phase = −2.5 × log₁₀( Φ(θ) / Φ(θ_std) )
    ///
    /// The Lambertian model assumes uniform diffuse reflection from a sphere.
    /// Real satellites have specular components (solar panels) that can cause
    /// brief flares - this model does not account for those.
    ///
    /// - Parameters:
    ///   - standardMagnitude: Catalog magnitude at 1000 km and 90° phase angle (half lit).
    ///   - rangeKm: Slant range from observer to satellite, in km.
    ///   - phaseAngleDeg: Sun–satellite–observer angle, in degrees.
    /// - Returns: Estimated apparent visual magnitude.
    public static func apparentMagnitude(
        standardMagnitude: Double,
        rangeKm: Double,
        phaseAngleDeg: Double
    ) -> Double {

        // ── Range correction ───────────────────────────────────
        let rangeCorrection = 5.0 * log10(max(rangeKm, 1.0) / standardRange)

        // ── Phase angle correction (Lambertian model) ──────────
        let phaseRad = phaseAngleDeg * AstrodynamicsConstants.deg2rad
        let stdPhaseRad = standardPhaseAngle * AstrodynamicsConstants.deg2rad

        let actualPhase = diffuseSphere(phaseRad)
        let stdPhase    = diffuseSphere(stdPhaseRad)

        // Guard against zero brightness (satellite showing no illuminated area)
        let phaseCorrection: Double
        if actualPhase > 1e-6 {
            phaseCorrection = -2.5 * log10(actualPhase / stdPhase)
        } else {
            phaseCorrection = 15.0  // effectively invisible
        }

        return standardMagnitude + rangeCorrection + phaseCorrection
    }

    /// Light sent back by a diffuse sphere at a phase angle, 1 when fully lit.
    private static func diffuseSphere(_ phaseRad: Double) -> Double {
        (sin(phaseRad) + (.pi - phaseRad) * cos(phaseRad)) / .pi
    }

    // MARK: - Phase Angle

    /// Sun–satellite–observer phase angle: 0° when the lit side faces the
    /// observer (satellite opposite the Sun), 180° when it is turned away.
    ///
    /// Assumes the Sun is infinitely distant (parallax < 0.01°), so the phase
    /// angle is 180° minus the angle between the two in the sky.
    ///
    /// - Parameters:
    ///   - sunElevationDeg: Sun elevation at the observer, in degrees.
    ///   - satelliteElevationDeg: Satellite elevation, in degrees.
    ///   - azimuthFromSunDeg: Satellite azimuth minus Sun azimuth, in degrees.
    /// - Returns: Phase angle in degrees, in [0°, 180°].
    public static func estimatePhaseAngle(
        sunElevationDeg: Double,
        satelliteElevationDeg: Double,
        azimuthFromSunDeg: Double = 0
    ) -> Double {
        180.0 - acos(cosSeparation(
            sunElevationDeg, satelliteElevationDeg, azimuthDelta: azimuthFromSunDeg)
        ) * AstrodynamicsConstants.rad2deg
    }

    /// Cosine of the angle in the sky between two directions.
    private static func cosSeparation(
        _ elevationA: Double, _ elevationB: Double, azimuthDelta: Double
    ) -> Double {
        let a = elevationA * AstrodynamicsConstants.deg2rad
        let b = elevationB * AstrodynamicsConstants.deg2rad
        let delta = azimuthDelta * AstrodynamicsConstants.deg2rad
        return max(-1.0, min(1.0, sin(a) * sin(b) + cos(a) * cos(b) * cos(delta)))
    }

    // MARK: - Pass Analysis

    /// Analyzes a complete satellite pass for visual observability.
    ///
    /// Samples the trajectory at regular intervals and for each sample:
    ///   1. Checks that the observer is in astronomical twilight (sun < −2°)
    ///   2. Checks that the satellite is in sunlight (above Earth's shadow)
    ///   3. Computes apparent magnitude with range and phase corrections
    ///
    /// The twilight threshold of −2° is more permissive than the standard
    /// astronomical twilight (−18°) because bright satellites like the ISS
    /// (mag −3 to −6) are visible in lighter skies.
    ///
    /// - Parameters:
    ///   - trajectory: Trajectory points from a `PredictedPass`.
    ///   - standardMagnitude: Catalog magnitude of the satellite.
    ///   - observer: Observer geographic location.
    /// - Returns: Visibility analysis for the pass, or `nil` if the trajectory is empty.
    public static func analyzePass(
        trajectory: [TrajectoryPoint],
        standardMagnitude: Double,
        observer: CLLocation
    ) -> PassVisibility? {

        guard !trajectory.isEmpty else { return nil }

        // Sample at most 30 points, evenly distributed across the trajectory
        let maxSamples = 30
        let stride = max(1, trajectory.count / maxSamples)
        let sampledPoints = Swift.stride(from: 0, to: trajectory.count, by: stride)
            .map { trajectory[$0] }

        var bestMagnitude = Double.infinity
        var visibleCount = 0

        for point in sampledPoints {

            // ── Height in the sky ───────────────────────────────
            guard point.elevation >= minimumElevation else { continue }

            // ── Observer twilight check ─────────────────────────
            // Sun must be below −2° for satellite visibility against the sky
            let sun = sunDirection(
                date: point.time,
                latitude: observer.coordinate.latitude,
                longitude: observer.coordinate.longitude
            )
            guard sun.elevation < -2.0 else { continue }

            // ── Satellite sunlight check ───────────────────────
            guard isSatelliteSunlit(
                sun: sun,
                satelliteAzimuthDeg: point.azimuth,
                satelliteElevationDeg: point.elevation,
                rangeKm: point.range
            ) else { continue }

            // ── Apparent magnitude ─────────────────────────────
            let phase = estimatePhaseAngle(
                sunElevationDeg: sun.elevation,
                satelliteElevationDeg: point.elevation,
                azimuthFromSunDeg: point.azimuth - sun.azimuth
            )
            let mag = apparentMagnitude(
                standardMagnitude: standardMagnitude,
                rangeKm: point.range,
                phaseAngleDeg: phase
            )

            visibleCount += 1
            bestMagnitude = min(bestMagnitude, mag)
        }

        // If no point was visible, report as faintest possible
        if visibleCount == 0 {
            return PassVisibility(
                peakApparentMagnitude: 99.0,
                isNakedEyeVisible: false,
                visibleFraction: 0,
                brightnessLabel: .faint
            )
        }

        let fraction = Double(visibleCount) / Double(sampledPoints.count)
        let level = classifyBrightness(magnitude: bestMagnitude)

        return PassVisibility(
            peakApparentMagnitude: bestMagnitude,
            isNakedEyeVisible: bestMagnitude <= nakedEyeLimit,
            visibleFraction: fraction,
            brightnessLabel: level
        )
    }

    // MARK: - Classification

    /// Maps an apparent magnitude to a brightness category.
    private static func classifyBrightness(magnitude: Double) -> PassVisibility.BrightnessLevel {
        switch magnitude {
        case ...0:    return .brilliant
        case ...2:    return .bright
        case ...4:    return .moderate
        default:      return .faint
        }
    }
}
