//! Orbital elements and state vectors.

use serde::{Deserialize, Serialize};
use tracing::instrument;

use crate::error::{FalakError, Result};

/// Classical (Keplerian) orbital elements defining an orbit.
///
/// All angles are in radians. Semi-major axis is in the same unit system
/// as the gravitational parameter used (typically meters or kilometers).
///
/// Deserialization goes through [`OrbitalElements::new`], so invalid element
/// sets are rejected; the serialized form is unchanged.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(try_from = "RawOrbitalElements")]
#[non_exhaustive]
pub struct OrbitalElements {
    /// Semi-major axis (distance units). For parabolic orbits (e = 1), this
    /// field stores the semi-latus rectum *p* instead, since *a* is undefined.
    pub semi_major_axis: f64,

    /// Eccentricity (dimensionless, 0 = circular, 0..1 = elliptical,
    /// 1 = parabolic, >1 = hyperbolic).
    pub eccentricity: f64,

    /// Inclination (radians, 0..pi).
    pub inclination: f64,

    /// Right ascension of the ascending node (radians; any finite value,
    /// conventionally 0..2π).
    pub raan: f64,

    /// Argument of periapsis (radians; any finite value, conventionally 0..2π).
    pub argument_of_periapsis: f64,

    /// True anomaly (radians; any finite value, conventionally 0..2π or
    /// (−π, π]). For parabolic and hyperbolic orbits it must satisfy
    /// 1 + e cos ν > 0 (between the asymptotes).
    pub true_anomaly: f64,
}

/// Unvalidated mirror of [`OrbitalElements`] used for deserialization.
#[derive(Deserialize)]
struct RawOrbitalElements {
    semi_major_axis: f64,
    eccentricity: f64,
    inclination: f64,
    raan: f64,
    argument_of_periapsis: f64,
    true_anomaly: f64,
}

impl TryFrom<RawOrbitalElements> for OrbitalElements {
    type Error = FalakError;

    fn try_from(raw: RawOrbitalElements) -> Result<Self> {
        Self::new(
            raw.semi_major_axis,
            raw.eccentricity,
            raw.inclination,
            raw.raan,
            raw.argument_of_periapsis,
            raw.true_anomaly,
        )
    }
}

impl OrbitalElements {
    /// Create a new set of orbital elements with validation.
    ///
    /// # Errors
    ///
    /// Returns [`FalakError::NonFinite`] if any element is NaN or infinite.
    ///
    /// Returns [`FalakError::InvalidParameter`] if:
    /// - `eccentricity` is negative
    /// - `semi_major_axis` is not positive for elliptical/circular orbits (e < 1)
    /// - `semi_major_axis` (the semi-latus rectum p) is not positive for
    ///   parabolic orbits (e = 1 exactly)
    /// - `semi_major_axis` is not negative for hyperbolic orbits (e > 1)
    /// - `inclination` is not in `[0, pi]`
    /// - the true anomaly of a parabolic or hyperbolic orbit lies on or beyond
    ///   the asymptotes (1 + e cos ν ≤ 0)
    #[must_use = "returns the validated orbital elements"]
    #[instrument(level = "trace")]
    pub fn new(
        semi_major_axis: f64,
        eccentricity: f64,
        inclination: f64,
        raan: f64,
        argument_of_periapsis: f64,
        true_anomaly: f64,
    ) -> Result<Self> {
        crate::error::require_all_finite(
            &[
                semi_major_axis,
                eccentricity,
                inclination,
                raan,
                argument_of_periapsis,
                true_anomaly,
            ],
            "OrbitalElements::new",
        )?;

        if eccentricity < 0.0 {
            return Err(FalakError::InvalidParameter(
                format!("eccentricity must be non-negative, got {eccentricity}").into(),
            ));
        }

        if eccentricity < 1.0 && semi_major_axis <= 0.0 {
            return Err(FalakError::InvalidParameter(
                format!(
                    "semi-major axis must be positive for elliptical orbits, got {semi_major_axis}"
                )
                .into(),
            ));
        }

        if eccentricity > 1.0 && semi_major_axis >= 0.0 {
            return Err(FalakError::InvalidParameter(
                format!(
                    "semi-major axis must be negative for hyperbolic orbits, got {semi_major_axis}"
                )
                .into(),
            ));
        }

        // Parabolic: e == 1 exactly. a is infinite, so the semi-latus rectum p
        // is stored in semi_major_axis by convention and must be positive.
        if eccentricity == 1.0 && semi_major_axis <= 0.0 {
            return Err(FalakError::InvalidParameter(
                format!(
                    "semi-latus rectum (stored as semi_major_axis) must be positive for parabolic orbits, got {semi_major_axis}"
                )
                .into(),
            ));
        }

        if !(0.0..=std::f64::consts::PI).contains(&inclination) {
            return Err(FalakError::InvalidParameter(
                format!("inclination must be in [0, pi], got {inclination}").into(),
            ));
        }

        if eccentricity >= 1.0 && 1.0 + eccentricity * true_anomaly.cos() <= 0.0 {
            return Err(FalakError::InvalidParameter(
                format!(
                    "true anomaly {true_anomaly} is beyond the asymptotes of an open orbit with e={eccentricity}"
                )
                .into(),
            ));
        }

        Ok(Self {
            semi_major_axis,
            eccentricity,
            inclination,
            raan,
            argument_of_periapsis,
            true_anomaly,
        })
    }

    /// Periapsis distance (closest approach), in the unit of `semi_major_axis`.
    ///
    /// For parabolic orbits (e = 1 exactly), returns p/2 where p is stored as
    /// `semi_major_axis`. For hyperbolic orbits (a < 0, e > 1), returns
    /// |a|(e − 1).
    #[must_use]
    #[inline]
    pub fn periapsis(&self) -> f64 {
        if self.is_parabolic() {
            // Parabolic: periapsis = p / 2
            self.semi_major_axis / 2.0
        } else {
            self.semi_major_axis.abs() * (1.0 - self.eccentricity).abs()
        }
    }

    /// Apoapsis distance (farthest point), in the unit of `semi_major_axis`.
    ///
    /// Only meaningful for elliptical orbits (e < 1).
    /// Returns `f64::INFINITY` for parabolic and hyperbolic orbits.
    #[must_use]
    #[inline]
    pub fn apoapsis(&self) -> f64 {
        if self.eccentricity >= 1.0 {
            f64::INFINITY
        } else {
            self.semi_major_axis * (1.0 + self.eccentricity)
        }
    }

    /// Semi-latus rectum p = |a| × |1 − e²|, in the unit of `semi_major_axis`.
    ///
    /// For parabolic orbits (e = 1 exactly) this is the stored
    /// `semi_major_axis`.
    #[must_use]
    #[inline]
    pub fn semi_latus_rectum(&self) -> f64 {
        if self.is_parabolic() {
            self.semi_major_axis
        } else {
            self.semi_major_axis.abs() * (1.0 - self.eccentricity * self.eccentricity).abs()
        }
    }

    /// Whether this orbit is elliptical (e < 1).
    #[must_use]
    #[inline]
    pub fn is_elliptical(&self) -> bool {
        self.eccentricity < 1.0
    }

    /// Whether this orbit is circular (e ≈ 0).
    #[must_use]
    #[inline]
    pub fn is_circular(&self) -> bool {
        self.eccentricity < 1e-10
    }

    /// Whether this orbit is parabolic (e = 1 exactly).
    ///
    /// Matches the classification used by [`OrbitalElements::new`]: exactly
    /// one of [`is_elliptical`](Self::is_elliptical), `is_parabolic` and
    /// [`is_hyperbolic`](Self::is_hyperbolic) is true. Near-parabolic orbits
    /// store a true (huge) semi-major axis; [`kepler::state_to_elements`]
    /// snaps |e − 1| < 1e-10 to exactly 1.
    ///
    /// [`kepler::state_to_elements`]: crate::kepler::state_to_elements
    #[must_use]
    #[inline]
    pub fn is_parabolic(&self) -> bool {
        self.eccentricity == 1.0
    }

    /// Whether this orbit is hyperbolic (e > 1).
    #[must_use]
    #[inline]
    pub fn is_hyperbolic(&self) -> bool {
        self.eccentricity > 1.0
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn valid_elliptical() {
        let orbit = OrbitalElements::new(7000.0e3, 0.01, 0.9, 1.0, 0.5, 0.0);
        assert!(orbit.is_ok());
        assert!(orbit.unwrap().is_elliptical());
    }

    #[test]
    fn valid_hyperbolic() {
        let orbit = OrbitalElements::new(-10000.0e3, 1.5, 0.5, 0.0, 0.0, 0.5);
        assert!(orbit.is_ok());
        assert!(orbit.unwrap().is_hyperbolic());
    }

    #[test]
    fn valid_parabolic() {
        let orbit = OrbitalElements::new(7000.0e3, 1.0, 0.0, 0.0, 0.0, 0.0);
        assert!(orbit.is_ok());
        assert!(orbit.unwrap().is_parabolic());
    }

    #[test]
    fn negative_sma_rejected_elliptical() {
        let orbit = OrbitalElements::new(-1.0, 0.5, 0.0, 0.0, 0.0, 0.0);
        assert!(matches!(orbit, Err(FalakError::InvalidParameter(_))));
    }

    #[test]
    fn positive_sma_rejected_hyperbolic() {
        let orbit = OrbitalElements::new(1000.0, 1.5, 0.0, 0.0, 0.0, 0.0);
        assert!(matches!(orbit, Err(FalakError::InvalidParameter(_))));
    }

    #[test]
    fn negative_eccentricity_rejected() {
        let orbit = OrbitalElements::new(7000.0e3, -0.1, 0.0, 0.0, 0.0, 0.0);
        assert!(matches!(orbit, Err(FalakError::InvalidParameter(_))));
    }

    #[test]
    fn periapsis_apoapsis_elliptical() {
        let orbit = OrbitalElements::new(10000.0, 0.5, 0.0, 0.0, 0.0, 0.0).unwrap();
        assert!((orbit.periapsis() - 5000.0).abs() < 1e-10);
        assert!((orbit.apoapsis() - 15000.0).abs() < 1e-10);
    }

    #[test]
    fn apoapsis_hyperbolic_infinite() {
        let orbit = OrbitalElements::new(-10000.0, 1.5, 0.0, 0.0, 0.0, 0.0).unwrap();
        assert!(orbit.apoapsis().is_infinite());
        assert!(orbit.periapsis() > 0.0);
    }

    #[test]
    fn semi_latus_rectum() {
        let orbit = OrbitalElements::new(10000.0, 0.5, 0.0, 0.0, 0.0, 0.0).unwrap();
        assert!((orbit.semi_latus_rectum() - 7500.0).abs() < 1e-10);
    }

    #[test]
    fn periapsis_parabolic() {
        // Parabolic: semi_major_axis stores p, periapsis = p/2
        let orbit = OrbitalElements::new(14000.0, 1.0, 0.0, 0.0, 0.0, 0.0).unwrap();
        assert!(
            (orbit.periapsis() - 7000.0).abs() < 1e-10,
            "parabolic periapsis: {}",
            orbit.periapsis()
        );
    }

    #[test]
    fn periapsis_hyperbolic() {
        // Hyperbolic: a = -10000, e = 1.5 → periapsis = |a| × |1-e| = 10000 × 0.5 = 5000
        let orbit = OrbitalElements::new(-10000.0, 1.5, 0.0, 0.0, 0.0, 0.0).unwrap();
        assert!(
            (orbit.periapsis() - 5000.0).abs() < 1e-10,
            "hyperbolic periapsis: {}",
            orbit.periapsis()
        );
    }

    #[test]
    fn orbit_type_queries() {
        let circ = OrbitalElements::new(7000.0, 0.0, 0.0, 0.0, 0.0, 0.0).unwrap();
        assert!(circ.is_circular());
        assert!(circ.is_elliptical());
        assert!(!circ.is_hyperbolic());
        assert!(!circ.is_parabolic());
    }

    // ── 1.0.1 regression tests ───────────────────────────────────────

    #[test]
    fn non_finite_elements_rejected() {
        assert!(matches!(
            OrbitalElements::new(f64::NAN, 0.5, 0.1, 0.0, 0.0, 0.0),
            Err(FalakError::NonFinite { .. })
        ));
        assert!(OrbitalElements::new(7e6, f64::NAN, 0.1, 0.0, 0.0, 0.0).is_err());
        assert!(OrbitalElements::new(f64::INFINITY, 0.5, 0.1, 0.0, 0.0, 0.0).is_err());
        assert!(OrbitalElements::new(7e6, 0.5, 0.1, f64::NAN, f64::INFINITY, 0.0).is_err());
    }

    #[test]
    fn open_orbit_true_anomaly_beyond_asymptote_rejected() {
        // e = 2: asymptote at ν∞ = arccos(−1/2) = 120°
        assert!(OrbitalElements::new(-1e7, 2.0, 0.0, 0.0, 0.0, 2.0).is_ok());
        assert!(OrbitalElements::new(-1e7, 2.0, 0.0, 0.0, 0.0, 2.5).is_err());
        // Parabola: ν = π is at infinity.
        assert!(OrbitalElements::new(1e7, 1.0, 0.0, 0.0, 0.0, std::f64::consts::PI).is_err());
    }

    /// Regression: periapsis treated |e − 1| < 1e-10 as parabolic although
    /// such elements store a real semi-major axis (and gave a negative
    /// distance for near-parabolic hyperbolas).
    #[test]
    fn near_parabolic_periapsis() {
        let ell = OrbitalElements::new(1.4e17, 1.0 - 5e-11, 0.0, 0.0, 0.0, 0.0).unwrap();
        assert!(
            (ell.periapsis() - 7.0e6).abs() < 1e-3 * 7.0e6,
            "{}",
            ell.periapsis()
        );
        let hyp = OrbitalElements::new(-1.4e17, 1.0 + 5e-11, 0.0, 0.0, 0.0, 0.0).unwrap();
        assert!(
            (hyp.periapsis() - 7.0e6).abs() < 1e-3 * 7.0e6,
            "{}",
            hyp.periapsis()
        );
        assert!(!hyp.is_parabolic() && hyp.is_hyperbolic());
    }

    /// Regression: the parabolic semi-latus rectum was |p|·|1 − 1| = 0.
    #[test]
    fn parabolic_semi_latus_rectum() {
        let orbit = OrbitalElements::new(14000.0, 1.0, 0.0, 0.0, 0.0, 0.0).unwrap();
        assert!((orbit.semi_latus_rectum() - 14000.0).abs() < 1e-10);
    }

    /// Exactly one orbit class applies.
    #[test]
    fn orbit_classes_are_exclusive() {
        for (a, e) in [
            (1e7, 0.5),
            (1e7, 1.0),
            (-1e7, 1.0 + 1e-12),
            (1e7, 1.0 - 1e-12),
        ] {
            let o = OrbitalElements::new(a, e, 0.0, 0.0, 0.0, 0.0).unwrap();
            let n = [o.is_elliptical(), o.is_parabolic(), o.is_hyperbolic()]
                .iter()
                .filter(|&&b| b)
                .count();
            assert_eq!(n, 1, "a={a}, e={e}");
        }
    }

    /// Deserialization validates through `new` and keeps the format.
    #[test]
    fn serde_validates() {
        let orbit = OrbitalElements::new(7e6, 0.01, 0.9, 1.0, 0.5, 0.2).unwrap();
        let json = serde_json::to_string(&orbit).unwrap();
        let back: OrbitalElements = serde_json::from_str(&json).unwrap();
        assert_eq!(orbit, back);
        let bad = r#"{"semi_major_axis":-1.0,"eccentricity":0.5,"inclination":0.0,"raan":0.0,"argument_of_periapsis":0.0,"true_anomaly":0.0}"#;
        assert!(serde_json::from_str::<OrbitalElements>(bad).is_err());
    }
}
