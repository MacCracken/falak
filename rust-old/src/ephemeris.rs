//! Ephemeris computation — Julian date, sidereal time, planetary/lunar positions.
//!
//! Provides the time foundation for orbital mechanics: Julian dates,
//! Modified Julian dates, Greenwich Mean Sidereal Time, and simplified
//! planetary/lunar position models.

use tracing::instrument;

use crate::error::{FalakError, Result};

/// Julian date of the J2000.0 epoch (2000 January 1, 12:00 TT).
pub const J2000_JD: f64 = 2_451_545.0;

/// Julian date of the Unix epoch (1970 January 1, 00:00 UTC).
pub const UNIX_EPOCH_JD: f64 = 2_440_587.5;

/// Modified Julian Date offset (MJD = JD − 2400000.5).
pub const MJD_OFFSET: f64 = 2_400_000.5;

/// Seconds per Julian day.
pub const SECONDS_PER_DAY: f64 = 86_400.0;

/// Seconds per sidereal day (IERS 2010).
pub const SECONDS_PER_SIDEREAL_DAY: f64 = 86_164.090_5;

/// Earth's sidereal rotation rate (rad/s).
pub const EARTH_ROTATION_RATE: f64 = std::f64::consts::TAU / SECONDS_PER_SIDEREAL_DAY;

/// Julian century in days.
pub const DAYS_PER_JULIAN_CENTURY: f64 = 36_525.0;

// ── Julian Date conversions ───────────────────────────────────────────────

/// Convert a calendar date to Julian Date.
///
/// Meeus, *Astronomical Algorithms* ch. 7: dates from 1582-10-15 onward are
/// Gregorian; earlier dates are Julian-calendar dates (the astronomical
/// convention, and the inverse of [`jd_to_calendar`]). Years are astronomical
/// (year 0 = 1 BC).
///
/// # Arguments
///
/// * `year` — Calendar year (e.g. 2024)
/// * `month` — Month (1–12)
/// * `day` — Day of month (1–31, may include fractional part for time)
///
/// # Errors
///
/// Returns [`FalakError::InvalidParameter`] if month is out of range, or
/// [`FalakError::NonFinite`] if `day` is NaN or infinite.
#[must_use = "returns the computed Julian Date"]
#[instrument(level = "trace")]
pub fn calendar_to_jd(year: i32, month: u32, day: f64) -> Result<f64> {
    if !(1..=12).contains(&month) {
        return Err(FalakError::InvalidParameter(
            format!("month must be 1–12, got {month}").into(),
        ));
    }
    crate::error::require_finite(day, "calendar_to_jd: day")?;

    let (y, m) = if month <= 2 {
        (year as f64 - 1.0, month as f64 + 12.0)
    } else {
        (year as f64, month as f64)
    };

    // Gregorian correction applies from 1582-10-15; before that the date is
    // in the Julian calendar.
    let gregorian = (year, month, day) >= (1582, 10, 15.0);
    let b = if gregorian {
        let a = (y / 100.0).floor();
        2.0 - a + (a / 4.0).floor()
    } else {
        0.0
    };

    Ok((365.25 * (y + 4716.0)).floor() + (30.6001 * (m + 1.0)).floor() + day + b - 1524.5)
}

/// Convert Julian Date to calendar date.
///
/// Returns `(year, month, day)` where day may include a fractional part.
/// Dates before 1582-10-15 (JD < 2299160.5) are in the Julian calendar, as in
/// [`calendar_to_jd`] (Meeus ch. 7). `jd` must be finite and ≥ 0; other
/// inputs give meaningless output.
#[must_use]
pub fn jd_to_calendar(jd: f64) -> (i32, u32, f64) {
    let jd = jd + 0.5;
    let z = jd.floor();
    let f = jd - z;

    let a = if z < 2_299_161.0 {
        z
    } else {
        let alpha = ((z - 1_867_216.25) / 36_524.25).floor();
        z + 1.0 + alpha - (alpha / 4.0).floor()
    };

    let b = a + 1524.0;
    let c = ((b - 122.1) / 365.25).floor();
    let d = (365.25 * c).floor();
    let e = ((b - d) / 30.6001).floor();

    let day = b - d - (30.6001 * e).floor() + f;
    let month = if e < 14.0 { e - 1.0 } else { e - 13.0 };
    let year = if month > 2.0 { c - 4716.0 } else { c - 4715.0 };

    (year as i32, month as u32, day)
}

/// Convert Julian Date to Modified Julian Date.
#[must_use]
#[inline]
pub fn jd_to_mjd(jd: f64) -> f64 {
    jd - MJD_OFFSET
}

/// Convert Modified Julian Date to Julian Date.
#[must_use]
#[inline]
pub fn mjd_to_jd(mjd: f64) -> f64 {
    mjd + MJD_OFFSET
}

/// Convert Unix timestamp (seconds since 1970-01-01 00:00 UTC) to Julian Date.
#[must_use]
#[inline]
pub fn unix_to_jd(unix_seconds: f64) -> f64 {
    UNIX_EPOCH_JD + unix_seconds / SECONDS_PER_DAY
}

/// Convert Julian Date to Unix timestamp.
#[must_use]
#[inline]
pub fn jd_to_unix(jd: f64) -> f64 {
    (jd - UNIX_EPOCH_JD) * SECONDS_PER_DAY
}

/// Julian centuries since J2000.0.
#[must_use]
#[inline]
pub fn julian_centuries_since_j2000(jd: f64) -> f64 {
    (jd - J2000_JD) / DAYS_PER_JULIAN_CENTURY
}

// ── Sidereal Time ─────────────────────────────────────────────────────────

/// Compute Greenwich Mean Sidereal Time (GMST) in radians.
///
/// Uses the IAU 1982 expression for GMST at 0h UT1, then adds the
/// fractional UT1 day scaled by the sidereal/solar ratio.
///
/// # Arguments
///
/// * `jd_ut1` — Julian Date in UT1 time scale
#[must_use]
#[inline]
pub fn gmst(jd_ut1: f64) -> f64 {
    // Separate into 0h UT1 and fractional day
    let jd_0h = (jd_ut1 + 0.5).floor() - 0.5;
    let frac_day = jd_ut1 - jd_0h;

    // Julian centuries from J2000.0 to 0h UT1 (NOT the full JD)
    let t0 = (jd_0h - J2000_JD) / DAYS_PER_JULIAN_CENTURY;

    // GMST at 0h UT1 in seconds (IAU 1982)
    let gmst_0h_sec =
        24_110.548_41 + 8_640_184.812_866 * t0 + 0.093_104 * t0 * t0 - 6.2e-6 * t0 * t0 * t0;

    // Add fractional day scaled by sidereal/solar ratio
    let gmst_total_sec = gmst_0h_sec + frac_day * SECONDS_PER_DAY * 1.002_737_909_350_795;

    // Convert to radians and normalise to [0, 2π)
    let gmst_rad = (gmst_total_sec / SECONDS_PER_DAY) * std::f64::consts::TAU;
    gmst_rad.rem_euclid(std::f64::consts::TAU)
}

// ── Day of year ───────────────────────────────────────────────────────────

/// Compute the day of year (1–366) from calendar date.
///
/// Uses the Gregorian leap-year rule for every year (proleptic Gregorian),
/// unlike [`calendar_to_jd`], which switches to the Julian calendar before
/// 1582-10-15.
///
/// # Errors
///
/// Returns [`FalakError::InvalidParameter`] if month or day is out of range.
#[must_use = "returns the computed day of year"]
#[instrument(level = "trace")]
pub fn day_of_year(year: i32, month: u32, day: u32) -> Result<u32> {
    if !(1..=12).contains(&month) {
        return Err(FalakError::InvalidParameter(
            format!("month must be 1–12, got {month}").into(),
        ));
    }
    let is_leap = (year % 4 == 0 && year % 100 != 0) || year % 400 == 0;
    let days_in_month: [u32; 12] = if is_leap {
        [31, 29, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31]
    } else {
        [31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31]
    };

    let max_day = days_in_month[month as usize - 1];
    if day == 0 || day > max_day {
        return Err(FalakError::InvalidParameter(
            format!("day must be 1–{max_day} for month {month}, got {day}").into(),
        ));
    }

    let mut doy = day;
    for &dim in &days_in_month[..(month as usize - 1)] {
        doy += dim;
    }

    Ok(doy)
}

// ── Simplified planetary positions (JPL Keplerian elements) ───────────────

/// Heliocentric ecliptic longitude and latitude of a planet (radians, mean
/// ecliptic and equinox of J2000.0) plus distance from the Sun (AU).
#[derive(Debug, Clone, PartialEq, serde::Serialize, serde::Deserialize)]
#[non_exhaustive]
pub struct PlanetaryPosition {
    /// Ecliptic longitude (radians).
    pub longitude: f64,
    /// Ecliptic latitude (radians).
    pub latitude: f64,
    /// Distance from the Sun (AU).
    pub distance: f64,
}

/// Planet identifier for simplified ephemeris.
#[derive(Debug, Clone, Copy, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
#[non_exhaustive]
pub enum Planet {
    /// Mercury.
    Mercury,
    /// Venus.
    Venus,
    /// Earth.
    Earth,
    /// Mars.
    Mars,
    /// Jupiter.
    Jupiter,
    /// Saturn.
    Saturn,
}

/// Compute a simplified heliocentric planetary position.
///
/// Two-body Keplerian motion with the mean elements and linear rates of
/// Standish, "Keplerian Elements for Approximate Positions of the Major
/// Planets" (JPL), Table 1: referred to the mean ecliptic and equinox of
/// J2000.0 and fitted to 1800–2050 AD. All six elements are used, including
/// the inclination and node, so `latitude` is the true heliocentric ecliptic
/// latitude (up to 7° for Mercury). [`Planet::Earth`] is the Earth–Moon
/// barycentre (≈ 4700 km from Earth's centre).
///
/// Nominal accuracy over 1800–2050 AD (JPL): longitude 15″ (Mercury) to 600″
/// (Saturn), latitude 1″–25″, distance 1000–1.5e6 km. The elements are not
/// valid far outside that interval. Suitable for visualization, mission
/// geometry and third-body perturbation estimates, not precision navigation.
///
/// # Arguments
///
/// * `planet` — Which planet to compute.
/// * `jd` — Julian Date (TT).
#[must_use]
pub fn planetary_position(planet: Planet, jd: f64) -> PlanetaryPosition {
    let t = julian_centuries_since_j2000(jd);

    // JPL Table 1 (Standish): element at J2000 and rate per Julian century.
    // a (AU), e, I (deg), L (deg), ϖ = long. of perihelion (deg),
    // Ω = long. of ascending node (deg).
    #[rustfmt::skip]
    let el: [[f64; 2]; 6] = match planet {
        Planet::Mercury => [
            [0.387_099_27, 0.000_000_37], [0.205_635_93, 0.000_019_06],
            [7.004_979_02, -0.005_947_49], [252.250_323_50, 149_472.674_111_75],
            [77.457_796_28, 0.160_476_89], [48.330_765_93, -0.125_340_81],
        ],
        Planet::Venus => [
            [0.723_335_66, 0.000_003_90], [0.006_776_72, -0.000_041_07],
            [3.394_676_05, -0.000_788_90], [181.979_099_50, 58_517.815_387_29],
            [131.602_467_18, 0.002_683_29], [76.679_842_55, -0.277_694_18],
        ],
        Planet::Earth => [
            [1.000_002_61, 0.000_005_62], [0.016_711_23, -0.000_043_92],
            [-0.000_015_31, -0.012_946_68], [100.464_571_66, 35_999.372_449_81],
            [102.937_681_93, 0.323_273_64], [0.0, 0.0],
        ],
        Planet::Mars => [
            [1.523_710_34, 0.000_018_47], [0.093_394_10, 0.000_078_82],
            [1.849_691_42, -0.008_131_31], [-4.553_432_05, 19_140.302_684_99],
            [-23.943_629_59, 0.444_410_88], [49.559_538_91, -0.292_573_43],
        ],
        Planet::Jupiter => [
            [5.202_887_00, -0.000_116_07], [0.048_386_24, -0.000_132_53],
            [1.304_396_95, -0.001_837_14], [34.396_440_51, 3_034.746_127_75],
            [14.728_479_83, 0.212_526_68], [100.473_909_09, 0.204_691_06],
        ],
        Planet::Saturn => [
            [9.536_675_94, -0.001_250_60], [0.053_861_79, -0.000_509_91],
            [2.485_991_87, 0.001_936_09], [49.954_244_23, 1_222.493_622_01],
            [92.598_878_31, -0.418_972_16], [113.662_424_48, -0.288_677_94],
        ],
    };
    let at = |k: usize| el[k][0] + el[k][1] * t;
    let a = at(0);
    let ecc = at(1);
    let incl = at(2).to_radians();
    let mean_lon = at(3);
    let lon_peri = at(4);
    let node = at(5).to_radians();
    let arg_peri = lon_peri.to_radians() - node;

    // Mean anomaly M = L − ϖ, eccentric anomaly from Kepler's equation
    // (e < 0.21, so the solver cannot fail; fall back to M if it ever did).
    let m = (mean_lon - lon_peri).to_radians();
    let ea = crate::kepler::solve_kepler_elliptic(m, ecc).unwrap_or(m);

    // Position in the orbital plane (x' towards perihelion), AU
    let (sin_e, cos_e) = ea.sin_cos();
    let xp = a * (cos_e - ecc);
    let yp = a * (1.0 - ecc * ecc).sqrt() * sin_e;

    // Rotate to the J2000 ecliptic: R₃(−Ω) R₁(−I) R₃(−ω)
    let (sw, cw) = arg_peri.sin_cos();
    let (so, co) = node.sin_cos();
    let (si, ci) = incl.sin_cos();
    let x = (cw * co - sw * so * ci) * xp + (-sw * co - cw * so * ci) * yp;
    let y = (cw * so + sw * co * ci) * xp + (-sw * so + cw * co * ci) * yp;
    let z = sw * si * xp + cw * si * yp;

    let distance = (x * x + y * y + z * z).sqrt();
    PlanetaryPosition {
        longitude: y.atan2(x).rem_euclid(std::f64::consts::TAU),
        latitude: (z / distance).clamp(-1.0, 1.0).asin(),
        distance,
    }
}

/// Convert heliocentric ecliptic position to Cartesian `[x, y, z]` in AU.
///
/// Z is perpendicular to the ecliptic (zero for simplified positions).
#[must_use]
#[inline]
pub fn ecliptic_to_cartesian(pos: &PlanetaryPosition) -> [f64; 3] {
    let r = pos.distance;
    [
        r * pos.longitude.cos() * pos.latitude.cos(),
        r * pos.longitude.sin() * pos.latitude.cos(),
        r * pos.latitude.sin(),
    ]
}

// ── Simple lunar ephemeris ────────────────────────────────────────────────

/// Lunar position in geocentric ecliptic coordinates.
#[derive(Debug, Clone, PartialEq, serde::Serialize, serde::Deserialize)]
#[non_exhaustive]
pub struct LunarPosition {
    /// Ecliptic longitude (radians).
    pub longitude: f64,
    /// Ecliptic latitude (radians).
    pub latitude: f64,
    /// Geocentric distance (km).
    pub distance_km: f64,
}

/// Compute a simplified lunar position.
///
/// Uses the largest terms of Meeus, *Astronomical Algorithms* ch. 47.
/// Longitude is referred to the mean equinox **of date** (unlike
/// [`planetary_position`], which uses J2000.0; the two differ by about
/// 1.397° per century from J2000). Accuracy: ~1° longitude, ~0.5° latitude,
/// ~1000 km distance. Suitable for tidal perturbation estimates and
/// visualization.
///
/// # Arguments
///
/// * `jd` — Julian Date (TT).
#[must_use]
pub fn lunar_position(jd: f64) -> LunarPosition {
    let t = julian_centuries_since_j2000(jd);

    // Fundamental arguments (degrees, then convert)
    // Mean longitude of the Moon
    let l_prime = 218.316_447_7 + 481_267.881_343_6 * t;
    // Mean anomaly of the Moon
    let m_moon = 134.963_396_4 + 477_198.867_505_5 * t;
    // Mean anomaly of the Sun
    let m_sun = 357.529_109_2 + 35_999.050_290_9 * t;
    // Mean elongation of the Moon
    let d = 297.850_192_1 + 445_267.111_403_4 * t;
    // Argument of latitude of the Moon
    let f = 93.272_095_0 + 483_202.017_523_3 * t;

    let m_moon_r = m_moon.to_radians();
    let m_sun_r = m_sun.to_radians();
    let d_r = d.to_radians();
    let f_r = f.to_radians();

    // Longitude perturbations (largest terms, degrees)
    let mut lon_pert = 6.289 * m_moon_r.sin();
    lon_pert += 1.274 * (2.0 * d_r - m_moon_r).sin();
    lon_pert += 0.658 * (2.0 * d_r).sin();
    lon_pert += 0.214 * (2.0 * m_moon_r).sin();
    lon_pert -= 0.186 * m_sun_r.sin();
    lon_pert -= 0.114 * (2.0 * f_r).sin();

    let longitude = (l_prime + lon_pert)
        .to_radians()
        .rem_euclid(std::f64::consts::TAU);

    // Latitude (largest terms)
    let mut lat_pert = 5.128 * f_r.sin();
    lat_pert += 0.281 * (m_moon_r + f_r).sin();
    lat_pert += 0.278 * (m_moon_r - f_r).sin();

    let latitude = lat_pert.to_radians();

    // Distance (km, mean + largest perturbations)
    let mut dist = 385_000.56;
    dist -= 20_905.36 * m_moon_r.cos();
    dist -= 3_699.11 * (2.0 * d_r - m_moon_r).cos();
    dist -= 2_955.97 * (2.0 * d_r).cos();

    LunarPosition {
        longitude,
        latitude,
        distance_km: dist,
    }
}

/// Convert lunar position to geocentric Cartesian `[x, y, z]` in metres.
#[must_use]
#[inline]
pub fn lunar_to_cartesian_metres(pos: &LunarPosition) -> [f64; 3] {
    let r = pos.distance_km * 1000.0;
    [
        r * pos.longitude.cos() * pos.latitude.cos(),
        r * pos.longitude.sin() * pos.latitude.cos(),
        r * pos.latitude.sin(),
    ]
}

// ── Rise / set / transit ─────────────────────────────────────────────────

/// Rise, transit, and set times for a celestial body.
#[derive(Debug, Clone, PartialEq, serde::Serialize, serde::Deserialize)]
#[non_exhaustive]
pub struct RiseTransitSet {
    /// Julian date of rise (body crosses above the horizon), or `None` if
    /// the body is circumpolar or never rises.
    pub rise: Option<f64>,
    /// Julian date of transit (body crosses the observer's meridian).
    pub transit: Option<f64>,
    /// Julian date of set (body crosses below the horizon), or `None` if
    /// the body is circumpolar or never rises.
    pub set: Option<f64>,
}

/// Compute rise, transit, and set times for a body at a fixed right ascension
/// and declination, as observed from a location on Earth.
///
/// Uses Meeus, *Astronomical Algorithms* ch. 15, converting the sidereal-time
/// offsets to UT with the sidereal rate 1.002 737 909 35. For a fixed
/// RA/Dec (stars) the times are exact up to the GMST model (UT1 ≈ UT).
///
/// For moving bodies (Sun, Moon, planets) the RA/Dec change during the day.
/// Refine each event by calling again with the RA/Dec evaluated at the
/// returned time and keeping the matching event; one refinement brings the
/// Sun to within a few seconds.
///
/// Each event is the first occurrence at or after `jd_0h`, so all three lie
/// in `[jd_0h, jd_0h + 1)` and `set` may come before `rise`.
///
/// # Arguments
///
/// * `jd_0h` — Julian date at 0h UT on the day of interest
/// * `ra` — Apparent right ascension (radians, 0..2π)
/// * `dec` — Apparent declination (radians, −π/2..π/2)
/// * `observer_lat` — Observer geodetic latitude (radians, −π/2..π/2)
/// * `observer_lon` — Observer longitude (radians, east positive)
/// * `horizon_elev` — Horizon elevation angle (radians, typically
///   [`STANDARD_REFRACTION`] = −0.5667° for stars and planets, or 0.0 for the
///   geometric horizon)
///
/// # Returns
///
/// `rise` and `set` are `None` when the body never crosses the horizon that
/// day: either it is circumpolar (always above; `transit` is still given) or
/// it never rises (`transit` is `None` as well).
///
/// # Errors
///
/// Returns [`FalakError::NonFinite`] if any input is NaN or infinite.
#[must_use = "returns rise/transit/set times"]
#[instrument(level = "trace")]
pub fn rise_transit_set(
    jd_0h: f64,
    ra: f64,
    dec: f64,
    observer_lat: f64,
    observer_lon: f64,
    horizon_elev: f64,
) -> Result<RiseTransitSet> {
    crate::error::require_all_finite(
        &[jd_0h, ra, dec, observer_lat, observer_lon, horizon_elev],
        "rise_transit_set",
    )?;

    // Hour angle at rise/set: cos(H₀) = (sin(h₀) - sin(φ)sin(δ)) / (cos(φ)cos(δ))
    let sin_h0 = horizon_elev.sin();
    let cos_lat = observer_lat.cos();
    let sin_lat = observer_lat.sin();
    let cos_dec = dec.cos();
    let sin_dec = dec.sin();

    let denom = cos_lat * cos_dec;

    if denom.abs() < 1e-15 {
        // Observer at a pole or body at a celestial pole: the altitude is
        // constant, sin(h) = sin(φ)sin(δ). Compare it with the horizon.
        return if sin_lat * sin_dec > sin_h0 {
            // Always above the horizon → circumpolar (never sets)
            Ok(RiseTransitSet {
                rise: None,
                transit: Some(transit_time(jd_0h, ra, observer_lon)),
                set: None,
            })
        } else {
            // Always below the horizon → never rises
            Ok(RiseTransitSet {
                rise: None,
                transit: None,
                set: None,
            })
        };
    }

    let cos_h0 = (sin_h0 - sin_lat * sin_dec) / denom;

    if cos_h0 < -1.0 {
        // Body is circumpolar (always above horizon)
        return Ok(RiseTransitSet {
            rise: None,
            transit: Some(transit_time(jd_0h, ra, observer_lon)),
            set: None,
        });
    }
    if cos_h0 > 1.0 {
        // Body never rises
        return Ok(RiseTransitSet {
            rise: None,
            transit: None,
            set: None,
        });
    }

    let h0 = cos_h0.acos(); // hour angle at rise/set (radians)

    // Transit: hour angle = 0 → local sidereal time = RA. In sidereal
    // turns after 0h UT: s₀ = (RA − lon − GMST₀ₕ) / 2π.
    let s0 = sidereal_turns_to_transit(jd_0h, ra, observer_lon);
    let half_arc = h0 / std::f64::consts::TAU;

    // Sidereal time runs 1.0027379 times faster than UT, so a sidereal offset
    // s (turns) is reached after s / 1.0027379 days (Meeus 15.2 with the
    // θ₀ = Θ₀ + 360.985647°·m correction).
    let to_days = |s: f64| s.rem_euclid(1.0) / SIDEREAL_PER_SOLAR;

    Ok(RiseTransitSet {
        rise: Some(jd_0h + to_days(s0 - half_arc)),
        transit: Some(jd_0h + to_days(s0)),
        set: Some(jd_0h + to_days(s0 + half_arc)),
    })
}

/// Ratio of sidereal to solar (UT1) rotation rate (IERS 2010).
const SIDEREAL_PER_SOLAR: f64 = 1.002_737_909_350_795;

/// Sidereal turns after 0h UT until the body's RA is on the meridian.
#[inline]
fn sidereal_turns_to_transit(jd_0h: f64, ra: f64, observer_lon: f64) -> f64 {
    (ra - observer_lon - gmst(jd_0h)) / std::f64::consts::TAU
}

/// Compute transit time (meridian crossing) for a body.
fn transit_time(jd_0h: f64, ra: f64, observer_lon: f64) -> f64 {
    let s0 = sidereal_turns_to_transit(jd_0h, ra, observer_lon);
    jd_0h + s0.rem_euclid(1.0) / SIDEREAL_PER_SOLAR
}

/// Standard atmospheric refraction correction for rise/set (radians).
///
/// The standard value is −0°34' = −0.5667°, which accounts for atmospheric
/// refraction at the horizon. Use this as `horizon_elev` in [`rise_transit_set`].
pub const STANDARD_REFRACTION: f64 = -0.009_890_199_5; // -0.5667° in radians

// ── Eclipse prediction ───────────────────────────────────────────────────

/// Eclipse illumination state of a satellite.
#[derive(Debug, Clone, Copy, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
#[non_exhaustive]
pub enum EclipseState {
    /// Fully illuminated by the Sun.
    Sunlit,
    /// In the penumbral shadow (partial illumination).
    Penumbra,
    /// In the umbral shadow (no direct sunlight).
    Umbra,
}

/// Result of an eclipse check.
#[derive(Debug, Clone, PartialEq, serde::Serialize, serde::Deserialize)]
#[non_exhaustive]
pub struct EclipseInfo {
    /// Current eclipse state.
    pub state: EclipseState,
    /// Shadow fraction: 0.0 = fully sunlit, 1.0 = full umbra.
    /// Values between 0 and 1 indicate penumbra.
    pub shadow_fraction: f64,
}

/// Check whether a satellite is in eclipse using a cylindrical shadow model.
///
/// The cylindrical model assumes the shadow is a cylinder of radius equal to
/// the occulting body's radius, cast in the anti-Sun direction. Simple and
/// fast; suitable for LEO/MEO eclipse estimation.
///
/// # Arguments
///
/// * `sat_pos` — Satellite position `[x, y, z]` (metres, ECI or body-centred inertial)
/// * `sun_pos` — Sun position `[x, y, z]` (metres, same frame)
/// * `body_radius` — Radius of the occulting body (metres)
///
/// # Returns
///
/// [`EclipseInfo`] with the eclipse state and shadow fraction.
///
/// **Limitation**: assumes parallel solar rays (Sun at infinity). Accurate for
/// LEO/MEO; use [`eclipse_conical`] for GEO or cislunar orbits.
#[must_use]
#[inline]
pub fn eclipse_cylindrical(sat_pos: [f64; 3], sun_pos: [f64; 3], body_radius: f64) -> EclipseInfo {
    // Unit vector from body centre toward the Sun
    let sun_mag =
        (sun_pos[0] * sun_pos[0] + sun_pos[1] * sun_pos[1] + sun_pos[2] * sun_pos[2]).sqrt();
    if sun_mag < 1e-10 {
        return EclipseInfo {
            state: EclipseState::Sunlit,
            shadow_fraction: 0.0,
        };
    }
    let sun_hat = [
        sun_pos[0] / sun_mag,
        sun_pos[1] / sun_mag,
        sun_pos[2] / sun_mag,
    ];

    // Project satellite position onto Sun direction
    let sat_dot_sun = sat_pos[0] * sun_hat[0] + sat_pos[1] * sun_hat[1] + sat_pos[2] * sun_hat[2];

    // If satellite is on the Sun side of the body, it's sunlit
    if sat_dot_sun > 0.0 {
        return EclipseInfo {
            state: EclipseState::Sunlit,
            shadow_fraction: 0.0,
        };
    }

    // Perpendicular distance from satellite to the Sun-body line
    let perp = [
        sat_pos[0] - sat_dot_sun * sun_hat[0],
        sat_pos[1] - sat_dot_sun * sun_hat[1],
        sat_pos[2] - sat_dot_sun * sun_hat[2],
    ];
    let perp_dist = (perp[0] * perp[0] + perp[1] * perp[1] + perp[2] * perp[2]).sqrt();

    if perp_dist < body_radius {
        EclipseInfo {
            state: EclipseState::Umbra,
            shadow_fraction: 1.0,
        }
    } else {
        EclipseInfo {
            state: EclipseState::Sunlit,
            shadow_fraction: 0.0,
        }
    }
}

/// Check whether a satellite is in eclipse using a conical shadow model.
///
/// The conical model accounts for the finite angular sizes of both the Sun
/// and the occulting body, producing accurate umbra/penumbra boundaries.
/// More accurate than cylindrical for high-altitude orbits (GEO, cislunar).
///
/// # Arguments
///
/// * `sat_pos` — Satellite position `[x, y, z]` (metres, body-centred inertial)
/// * `sun_pos` — Sun position `[x, y, z]` (metres, same frame)
/// * `body_radius` — Radius of the occulting body (metres)
/// * `sun_radius` — Radius of the Sun (metres, default 6.957e8)
#[must_use]
#[inline]
pub fn eclipse_conical(
    sat_pos: [f64; 3],
    sun_pos: [f64; 3],
    body_radius: f64,
    sun_radius: f64,
) -> EclipseInfo {
    let sat_mag =
        (sat_pos[0] * sat_pos[0] + sat_pos[1] * sat_pos[1] + sat_pos[2] * sat_pos[2]).sqrt();
    let sun_mag =
        (sun_pos[0] * sun_pos[0] + sun_pos[1] * sun_pos[1] + sun_pos[2] * sun_pos[2]).sqrt();

    if sat_mag < 1e-10 || sun_mag < 1e-10 {
        return EclipseInfo {
            state: EclipseState::Sunlit,
            shadow_fraction: 0.0,
        };
    }

    // The body is at the origin. As seen from the satellite, the body centre
    // lies along −sat_pos and the Sun along (sun_pos − sat_pos).
    let to_sun = [
        sun_pos[0] - sat_pos[0],
        sun_pos[1] - sat_pos[1],
        sun_pos[2] - sat_pos[2],
    ];
    let to_sun_mag = (to_sun[0] * to_sun[0] + to_sun[1] * to_sun[1] + to_sun[2] * to_sun[2]).sqrt();

    if to_sun_mag < 1e-10 {
        return EclipseInfo {
            state: EclipseState::Sunlit,
            shadow_fraction: 0.0,
        };
    }

    // Apparent angular radii as seen from the satellite (Montenbruck & Gill
    // §3.4.2). At or below the body's surface the body fills a hemisphere
    // (π/2), which reduces the test to day/night.
    let theta_body = (body_radius / sat_mag).min(1.0).asin();
    let theta_sun = (sun_radius / to_sun_mag).min(1.0).asin();

    // Angle between "toward body centre" and "toward Sun" as seen from satellite
    let cos_sep = -(sat_pos[0] * to_sun[0] + sat_pos[1] * to_sun[1] + sat_pos[2] * to_sun[2])
        / (sat_mag * to_sun_mag);
    let sep = cos_sep.clamp(-1.0, 1.0).acos();

    if sep > theta_body + theta_sun {
        // No overlap — fully sunlit
        EclipseInfo {
            state: EclipseState::Sunlit,
            shadow_fraction: 0.0,
        }
    } else if sep < theta_body - theta_sun && theta_body > theta_sun {
        // Sun fully behind body — total eclipse (umbra)
        EclipseInfo {
            state: EclipseState::Umbra,
            shadow_fraction: 1.0,
        }
    } else if sep < theta_sun - theta_body && theta_sun > theta_body {
        // Body in front of Sun but smaller — annular eclipse
        // Shadow fraction is the area ratio
        let frac = (theta_body / theta_sun).powi(2);
        EclipseInfo {
            state: EclipseState::Penumbra,
            shadow_fraction: frac,
        }
    } else {
        // Partial overlap — penumbra
        // Approximate shadow fraction from overlap geometry
        let frac = overlap_fraction(sep, theta_body, theta_sun);
        EclipseInfo {
            state: EclipseState::Penumbra,
            shadow_fraction: frac,
        }
    }
}

/// Approximate fractional overlap area of two circles (discs on the sky).
/// Fraction of the Sun's disc (angular radius `r2`) obscured by the body
/// (angular radius `r1`) at angular separation `sep`.
///
/// This equals the fraction of sunlight blocked — a satellite in this
/// penumbral zone receives `(1 - overlap_fraction)` of full illumination.
fn overlap_fraction(sep: f64, r1: f64, r2: f64) -> f64 {
    if sep >= r1 + r2 {
        return 0.0;
    }
    if sep <= (r1 - r2).abs() {
        return r1.min(r2).powi(2) / r2.powi(2);
    }

    // Area of intersection of two circles
    let d = sep;
    let cos_a1 = (d * d + r1 * r1 - r2 * r2) / (2.0 * d * r1);
    let cos_a2 = (d * d + r2 * r2 - r1 * r1) / (2.0 * d * r2);
    let a1 = cos_a1.clamp(-1.0, 1.0).acos();
    let a2 = cos_a2.clamp(-1.0, 1.0).acos();

    let overlap = r1 * r1 * (a1 - a1.sin() * a1.cos()) + r2 * r2 * (a2 - a2.sin() * a2.cos());
    let sun_area = std::f64::consts::PI * r2 * r2;

    if sun_area > 0.0 {
        (overlap / sun_area).clamp(0.0, 1.0)
    } else {
        0.0
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    // ── Julian Date ──────────────────────────────────────────────────

    #[test]
    fn j2000_epoch() {
        // J2000.0 = 2000 Jan 1, 12:00 TT → JD 2451545.0
        let jd = calendar_to_jd(2000, 1, 1.5).unwrap();
        assert!(
            (jd - J2000_JD).abs() < 1e-6,
            "J2000: {} vs {}",
            jd,
            J2000_JD
        );
    }

    #[test]
    fn known_date_sputnik() {
        // Sputnik launch: 1957 Oct 4 → JD ~2436116.0
        let jd = calendar_to_jd(1957, 10, 4.0).unwrap();
        assert!((jd - 2_436_115.5).abs() < 0.5, "Sputnik JD: {}", jd);
    }

    #[test]
    fn calendar_roundtrip() {
        let jd = calendar_to_jd(2024, 7, 15.75).unwrap();
        let (y, m, d) = jd_to_calendar(jd);
        assert_eq!(y, 2024);
        assert_eq!(m, 7);
        assert!((d - 15.75).abs() < 1e-10, "day: {d}");
    }

    #[test]
    fn calendar_roundtrip_leap() {
        let jd = calendar_to_jd(2024, 2, 29.0).unwrap();
        let (y, m, d) = jd_to_calendar(jd);
        assert_eq!(y, 2024);
        assert_eq!(m, 2);
        assert!((d - 29.0).abs() < 1e-10);
    }

    #[test]
    fn calendar_invalid_month() {
        assert!(calendar_to_jd(2024, 0, 1.0).is_err());
        assert!(calendar_to_jd(2024, 13, 1.0).is_err());
    }

    // ── MJD ──────────────────────────────────────────────────────────

    #[test]
    fn mjd_roundtrip() {
        let jd = 2_460_000.5;
        let mjd = jd_to_mjd(jd);
        let jd2 = mjd_to_jd(mjd);
        assert!((jd - jd2).abs() < 1e-15);
    }

    // ── Unix ─────────────────────────────────────────────────────────

    #[test]
    fn unix_epoch() {
        let jd = unix_to_jd(0.0);
        assert!((jd - UNIX_EPOCH_JD).abs() < 1e-10, "unix epoch JD: {}", jd);
    }

    #[test]
    fn unix_roundtrip() {
        let ts = 1_700_000_000.0; // ~2023-11-14
        let jd = unix_to_jd(ts);
        let ts2 = jd_to_unix(jd);
        // Large values lose some f64 precision
        assert!((ts - ts2).abs() < 0.01, "unix roundtrip: {ts} vs {ts2}");
    }

    // ── GMST ─────────────────────────────────────────────────────────

    #[test]
    fn gmst_range() {
        // GMST should always be in [0, 2π)
        for day_offset in 0..365 {
            let jd = J2000_JD + day_offset as f64;
            let g = gmst(jd);
            assert!(
                (0.0..std::f64::consts::TAU).contains(&g),
                "GMST out of range at JD {jd}: {g}"
            );
        }
    }

    #[test]
    fn gmst_monotonic_over_day() {
        // GMST should increase over the course of a day (modulo 2π wrap)
        let jd_base = J2000_JD + 100.0; // arbitrary day
        let g1 = gmst(jd_base);
        let g2 = gmst(jd_base + 0.25); // 6 hours later
        // 6 hours ≈ π/2 radians of sidereal rotation
        let diff = (g2 - g1).rem_euclid(std::f64::consts::TAU);
        assert!(
            (diff - std::f64::consts::FRAC_PI_2).abs() < 0.05,
            "6h should ≈ π/2 rad: diff={diff}"
        );
    }

    #[test]
    fn gmst_j2000() {
        // At J2000.0 (2000 Jan 1.5 UT1), GMST = 18h 41m 50.55s = 280.4606°
        // IAU 1982: at 0h UT1 on Jan 1 2000, GMST = 24110.54841s = 6h 41m 50.5s
        // Plus 12h of sidereal rotation for the half-day → 280.46°
        let g = gmst(J2000_JD);
        let g_deg = g.to_degrees();
        assert!((g_deg - 280.46).abs() < 0.1, "GMST at J2000: {g_deg}°");
    }

    // ── Day of year ──────────────────────────────────────────────────

    #[test]
    fn doy_jan1() {
        assert_eq!(day_of_year(2024, 1, 1).unwrap(), 1);
    }

    #[test]
    fn doy_leap_dec31() {
        assert_eq!(day_of_year(2024, 12, 31).unwrap(), 366);
    }

    #[test]
    fn doy_non_leap_dec31() {
        assert_eq!(day_of_year(2023, 12, 31).unwrap(), 365);
    }

    #[test]
    fn doy_march1_leap() {
        // 2024 is leap: Jan(31) + Feb(29) + 1 = 61
        assert_eq!(day_of_year(2024, 3, 1).unwrap(), 61);
    }

    #[test]
    fn doy_invalid() {
        assert!(day_of_year(2024, 0, 1).is_err());
        assert!(day_of_year(2024, 1, 0).is_err());
    }

    #[test]
    fn doy_feb30_rejected() {
        assert!(day_of_year(2024, 2, 30).is_err());
        // But Feb 29 is valid in leap year
        assert!(day_of_year(2024, 2, 29).is_ok());
        // And rejected in non-leap year
        assert!(day_of_year(2023, 2, 29).is_err());
    }

    #[test]
    fn doy_apr31_rejected() {
        assert!(day_of_year(2024, 4, 31).is_err());
        assert!(day_of_year(2024, 4, 30).is_ok());
    }

    // ── Julian centuries ─────────────────────────────────────────────

    #[test]
    fn centuries_at_j2000() {
        assert!((julian_centuries_since_j2000(J2000_JD)).abs() < 1e-15);
    }

    #[test]
    fn centuries_one_century() {
        let jd = J2000_JD + DAYS_PER_JULIAN_CENTURY;
        assert!((julian_centuries_since_j2000(jd) - 1.0).abs() < 1e-12);
    }

    // ── Planetary positions ──────────────────────────────────────────

    #[test]
    fn earth_distance_1au() {
        let pos = planetary_position(Planet::Earth, J2000_JD);
        assert!(
            (pos.distance - 1.0).abs() < 0.02,
            "Earth distance: {} AU",
            pos.distance
        );
    }

    #[test]
    fn mercury_closer_than_earth() {
        let m = planetary_position(Planet::Mercury, J2000_JD);
        let e = planetary_position(Planet::Earth, J2000_JD);
        assert!(m.distance < e.distance, "Mercury should be closer to Sun");
    }

    #[test]
    fn jupiter_further_than_mars() {
        let j = planetary_position(Planet::Jupiter, J2000_JD);
        let m = planetary_position(Planet::Mars, J2000_JD);
        assert!(
            j.distance > m.distance,
            "Jupiter should be further than Mars"
        );
    }

    #[test]
    fn planet_longitude_range() {
        for planet in [
            Planet::Mercury,
            Planet::Venus,
            Planet::Earth,
            Planet::Mars,
            Planet::Jupiter,
            Planet::Saturn,
        ] {
            let pos = planetary_position(planet, J2000_JD + 500.0);
            assert!(
                (0.0..std::f64::consts::TAU).contains(&pos.longitude),
                "{planet:?} longitude out of range: {}",
                pos.longitude
            );
        }
    }

    /// 1.1.0: inclination and node are now used (latitude was always 0).
    /// Meeus, *Astronomical Algorithms* Example 32.a (VSOP87): Venus at
    /// JDE 2448976.5 (1992 Dec 20.0 TD) has L = 26.11428°, B = −2.62070°,
    /// R = 0.724603 AU referred to the equinox of date. Referred to J2000
    /// the longitude is larger by the general precession p_A
    /// (5028.796″/cy × T = −0.09823°).
    #[test]
    fn planetary_position_venus_meeus_32a() {
        let jd = 2_448_976.5;
        let t = julian_centuries_since_j2000(jd);
        let p_a = 5_028.796_195 * t / 3600.0; // degrees
        let pos = planetary_position(Planet::Venus, jd);
        let lon = pos.longitude.to_degrees();
        let lat = pos.latitude.to_degrees();
        assert!((lon - (26.114_28 - p_a)).abs() < 0.01, "L = {lon}°");
        assert!((lat - -2.620_70).abs() < 0.002, "B = {lat}°");
        assert!(
            (pos.distance - 0.724_603).abs() < 5e-5,
            "R = {}",
            pos.distance
        );
    }

    /// Mercury's latitude stays within its 7° inclination and reaches it.
    #[test]
    fn planetary_latitude_bounded_by_inclination() {
        let mut max_lat: f64 = 0.0;
        for k in 0..88 {
            let pos = planetary_position(Planet::Mercury, J2000_JD + f64::from(k));
            max_lat = max_lat.max(pos.latitude.abs());
        }
        let max_deg = max_lat.to_degrees();
        assert!(max_deg > 6.9 && max_deg < 7.01, "max |B| = {max_deg}°");
    }

    #[test]
    fn ecliptic_to_cartesian_roundtrip() {
        let pos = planetary_position(Planet::Earth, J2000_JD);
        let cart = ecliptic_to_cartesian(&pos);
        let r = (cart[0] * cart[0] + cart[1] * cart[1] + cart[2] * cart[2]).sqrt();
        assert!(
            (r - pos.distance).abs() < 1e-10,
            "cartesian distance: {r} vs {}",
            pos.distance
        );
    }

    // ── Lunar position ───────────────────────────────────────────────

    #[test]
    fn lunar_distance_range() {
        // Moon distance varies ~356,500–406,700 km
        let pos = lunar_position(J2000_JD);
        assert!(
            pos.distance_km > 350_000.0 && pos.distance_km < 410_000.0,
            "lunar distance: {} km",
            pos.distance_km
        );
    }

    #[test]
    fn lunar_latitude_range() {
        // Lunar latitude should be within ±5.3°
        let pos = lunar_position(J2000_JD);
        assert!(
            pos.latitude.abs() < 6.0_f64.to_radians(),
            "lunar latitude: {}°",
            pos.latitude.to_degrees()
        );
    }

    #[test]
    fn lunar_cartesian_distance() {
        let pos = lunar_position(J2000_JD);
        let cart = lunar_to_cartesian_metres(&pos);
        let r = (cart[0] * cart[0] + cart[1] * cart[1] + cart[2] * cart[2]).sqrt();
        assert!(
            (r - pos.distance_km * 1000.0).abs() < 1.0,
            "cartesian: {r} vs {}",
            pos.distance_km * 1000.0
        );
    }

    #[test]
    fn lunar_position_varies() {
        let p1 = lunar_position(J2000_JD);
        let p2 = lunar_position(J2000_JD + 15.0); // half a lunar month
        // Longitude should differ significantly
        let diff = (p2.longitude - p1.longitude).rem_euclid(std::f64::consts::TAU);
        assert!(
            diff > 2.0,
            "lunar longitude should change over 15 days: {diff} rad"
        );
    }

    // ── Eclipse ──────────────────────────────────────────────────────

    const R_EARTH: f64 = 6_378_137.0;
    const R_SUN: f64 = 6.957e8;
    const AU: f64 = 1.495_978_707e11;

    #[test]
    fn eclipse_cylindrical_sunlit() {
        // Satellite on Sun side of Earth — clearly sunlit
        let sat = [R_EARTH + 400e3, 0.0, 0.0];
        let sun = [AU, 0.0, 0.0]; // Sun along +x
        let info = eclipse_cylindrical(sat, sun, R_EARTH);
        assert_eq!(info.state, EclipseState::Sunlit);
        assert!((info.shadow_fraction - 0.0).abs() < 1e-10);
    }

    #[test]
    fn eclipse_cylindrical_umbra() {
        // Satellite directly behind Earth (opposite Sun)
        let sat = [-(R_EARTH + 400e3), 0.0, 0.0];
        let sun = [AU, 0.0, 0.0];
        let info = eclipse_cylindrical(sat, sun, R_EARTH);
        assert_eq!(info.state, EclipseState::Umbra);
        assert!((info.shadow_fraction - 1.0).abs() < 1e-10);
    }

    #[test]
    fn eclipse_cylindrical_edge() {
        // Satellite behind Earth but far off-axis — should be sunlit
        let sat = [-1e7, R_EARTH * 2.0, 0.0]; // way off to the side
        let sun = [AU, 0.0, 0.0];
        let info = eclipse_cylindrical(sat, sun, R_EARTH);
        assert_eq!(info.state, EclipseState::Sunlit);
    }

    #[test]
    fn eclipse_conical_sunlit() {
        let sat = [R_EARTH + 400e3, 0.0, 0.0];
        let sun = [AU, 0.0, 0.0];
        let info = eclipse_conical(sat, sun, R_EARTH, R_SUN);
        assert_eq!(info.state, EclipseState::Sunlit);
    }

    #[test]
    fn eclipse_conical_umbra() {
        // Satellite directly behind Earth, close enough for umbra
        let sat = [-(R_EARTH + 400e3), 0.0, 0.0];
        let sun = [AU, 0.0, 0.0];
        let info = eclipse_conical(sat, sun, R_EARTH, R_SUN);
        // At LEO altitude, Earth's angular size > Sun's → full eclipse
        assert_eq!(info.state, EclipseState::Umbra);
        assert!((info.shadow_fraction - 1.0).abs() < 1e-10);
    }

    #[test]
    fn eclipse_conical_geo_shadow() {
        // At GEO (~42164 km), Earth's shadow is narrower — test that
        // a satellite directly behind Earth is still in shadow
        let r_geo = 42_164e3;
        let sat = [-r_geo, 0.0, 0.0];
        let sun = [AU, 0.0, 0.0];
        let info = eclipse_conical(sat, sun, R_EARTH, R_SUN);
        // At GEO, Earth (angular radius ~8.7°) still bigger than Sun (~0.27°)
        assert!(
            info.state == EclipseState::Umbra || info.state == EclipseState::Penumbra,
            "GEO satellite behind Earth should be eclipsed: {:?}",
            info.state
        );
        // GEO behind Earth → umbra (Earth angular radius ~8.7° >> Sun ~0.27°)
        assert_eq!(info.state, EclipseState::Umbra);
    }

    #[test]
    fn eclipse_cylindrical_vs_conical_agreement() {
        // Both models should agree on clearly-eclipsed and clearly-sunlit cases
        let sun = [AU, 0.0, 0.0];

        // Clearly sunlit (Sun-side)
        let sat_sunlit = [R_EARTH + 400e3, 0.0, 0.0];
        let cyl = eclipse_cylindrical(sat_sunlit, sun, R_EARTH);
        let con = eclipse_conical(sat_sunlit, sun, R_EARTH, R_SUN);
        assert_eq!(cyl.state, EclipseState::Sunlit);
        assert_eq!(con.state, EclipseState::Sunlit);

        // Clearly in shadow (directly behind Earth)
        let sat_shadow = [-(R_EARTH + 400e3), 0.0, 0.0];
        let cyl = eclipse_cylindrical(sat_shadow, sun, R_EARTH);
        let con = eclipse_conical(sat_shadow, sun, R_EARTH, R_SUN);
        assert_eq!(cyl.state, EclipseState::Umbra);
        assert_eq!(con.state, EclipseState::Umbra);
    }

    #[test]
    fn eclipse_penumbra_region() {
        // Place satellite at the edge of Earth's shadow — should be penumbra
        // in conical model, but binary in cylindrical model.
        let sun = [AU, 0.0, 0.0];
        // Satellite behind Earth, offset by slightly more than R_EARTH
        let offset = R_EARTH * 1.001; // just outside cylindrical shadow
        let sat = [-(R_EARTH + 400e3), offset, 0.0];

        let cyl = eclipse_cylindrical(sat, sun, R_EARTH);
        // Cylindrical: just outside shadow → sunlit
        assert_eq!(cyl.state, EclipseState::Sunlit);

        // Conical may still detect penumbra (or sunlit depending on geometry)
        let con = eclipse_conical(sat, sun, R_EARTH, R_SUN);
        assert!(
            con.state == EclipseState::Sunlit || con.state == EclipseState::Penumbra,
            "edge case should be sunlit or penumbra: {:?}",
            con.state
        );
    }

    // ── Rise/set/transit ─────────────────────────────────────────────

    #[test]
    fn rise_transit_set_sun_at_equinox() {
        // Vernal equinox: Sun at RA=0, Dec=0.
        // Observer at Greenwich (lat=51.5°N, lon=0°).
        // Sun should transit around noon (~12h UT).
        let jd_0h = calendar_to_jd(2024, 3, 20.0).unwrap();
        let lat = 51.5_f64.to_radians();
        let lon = 0.0;
        let ra = 0.0;
        let dec = 0.0;

        let rts = rise_transit_set(jd_0h, ra, dec, lat, lon, STANDARD_REFRACTION).unwrap();

        assert!(rts.rise.is_some(), "Sun should rise at 51.5°N");
        assert!(rts.transit.is_some(), "Sun should transit");
        assert!(rts.set.is_some(), "Sun should set at 51.5°N");

        // Transit should be near 0.5 days (noon)
        let transit_frac = rts.transit.unwrap() - jd_0h;
        assert!(
            (transit_frac - 0.5).abs() < 0.1,
            "transit at {transit_frac:.3} days, expected ~0.5"
        );

        // Rise before transit, set after transit
        assert!(rts.rise.unwrap() < rts.transit.unwrap());
        assert!(rts.set.unwrap() > rts.transit.unwrap());
    }

    #[test]
    fn rise_transit_set_circumpolar() {
        // Star at Dec=+80° seen from 70°N latitude → circumpolar (never sets)
        let jd_0h = calendar_to_jd(2024, 6, 21.0).unwrap();
        let lat = 70.0_f64.to_radians();
        let dec = 80.0_f64.to_radians();
        let ra = 1.0;

        let rts = rise_transit_set(jd_0h, ra, dec, lat, 0.0, 0.0).unwrap();

        // Circumpolar: rise and set are None, transit exists
        assert!(rts.rise.is_none(), "circumpolar body should not rise");
        assert!(rts.set.is_none(), "circumpolar body should not set");
        assert!(rts.transit.is_some(), "circumpolar body should transit");
    }

    #[test]
    fn rise_transit_set_never_rises() {
        // Star at Dec=−80° seen from 70°N latitude → never above horizon
        let jd_0h = calendar_to_jd(2024, 6, 21.0).unwrap();
        let lat = 70.0_f64.to_radians();
        let dec = -80.0_f64.to_radians();
        let ra = 1.0;

        let rts = rise_transit_set(jd_0h, ra, dec, lat, 0.0, 0.0).unwrap();

        assert!(rts.rise.is_none());
        assert!(rts.set.is_none());
        assert!(rts.transit.is_none());
    }

    #[test]
    fn rise_transit_set_equatorial_observer() {
        // Observer at equator: all bodies should rise and set (except pole stars)
        let jd_0h = calendar_to_jd(2024, 1, 15.0).unwrap();
        let lat = 0.0;
        let dec = 30.0_f64.to_radians(); // Dec=30°

        let rts = rise_transit_set(jd_0h, 3.0, dec, lat, 0.0, 0.0).unwrap();
        assert!(rts.rise.is_some());
        assert!(rts.set.is_some());
        assert!(rts.transit.is_some());

        // Day length should be ~12 hours at equator
        let mut day_frac = rts.set.unwrap() - rts.rise.unwrap();
        if day_frac < 0.0 {
            day_frac += 1.0; // set wrapped past midnight
        }
        assert!(
            day_frac > 0.3 && day_frac < 0.7,
            "day fraction={day_frac:.3}, expected ~0.5"
        );
    }

    // ── 1.0.1 regression tests ──────────────────────────────────────────

    /// Regression: `calendar_to_jd` was proleptic Gregorian while
    /// `jd_to_calendar` used the Julian calendar before 1582-10-15. Meeus
    /// Example 7.b: 333 January 27.5 (Julian calendar) = JD 1842713.0.
    #[test]
    fn calendar_julian_before_reform_meeus_7b() {
        let jd = calendar_to_jd(333, 1, 27.5).unwrap();
        assert!((jd - 1_842_713.0).abs() < 1e-9, "jd = {jd}");
        // The last Julian day and first Gregorian day are consecutive.
        let last_julian = calendar_to_jd(1582, 10, 4.0).unwrap();
        let first_gregorian = calendar_to_jd(1582, 10, 15.0).unwrap();
        assert!((last_julian - 2_299_159.5).abs() < 1e-9);
        assert!((first_gregorian - last_julian - 1.0).abs() < 1e-9);
        // Round trips agree on both sides of the reform.
        for (y, m, d) in [
            (1582, 10, 4.0),
            (1000, 1, 1.25),
            (-584, 5, 28.63),
            (1582, 10, 15.0),
        ] {
            let jd = calendar_to_jd(y, m, d).unwrap();
            let (y2, m2, d2) = jd_to_calendar(jd);
            assert_eq!((y2, m2), (y, m), "{y}-{m}-{d}");
            assert!((d2 - d).abs() < 1e-6, "{y}-{m}-{d}: day {d2}");
        }
    }

    #[test]
    fn calendar_rejects_non_finite_day() {
        assert!(matches!(
            calendar_to_jd(2024, 1, f64::NAN),
            Err(FalakError::NonFinite { .. })
        ));
    }

    /// Hour angle (radians, wrapped to (−π, π]) and altitude of a fixed
    /// RA/Dec at a given JD, from GMST directly.
    fn hour_angle_and_altitude(jd: f64, ra: f64, dec: f64, lat: f64, lon: f64) -> (f64, f64) {
        let lst = gmst(jd) + lon;
        let ha = (lst - ra + std::f64::consts::PI).rem_euclid(std::f64::consts::TAU)
            - std::f64::consts::PI;
        let alt = (lat.sin() * dec.sin() + lat.cos() * dec.cos() * ha.cos()).asin();
        (ha, alt)
    }

    /// Regression: 1.0.0 converted sidereal offsets to days without the
    /// 1.0027379 sidereal rate, so star events were up to ~4 min late.
    /// Check that at each returned time the body is really on the meridian
    /// or the horizon.
    #[test]
    fn rise_transit_set_star_events_on_meridian_and_horizon() {
        let jd_0h = calendar_to_jd(2024, 3, 20.0).unwrap();
        let cases = [
            (162.0_f64, 20.0_f64, 51.5_f64, 0.0_f64),
            (10.0, 30.0, 51.5, 0.0),
            (250.0, -15.0, 35.68, 139.7),
            (80.0, 45.0, 42.36, -71.06),
        ];
        let h0 = STANDARD_REFRACTION;
        for (ra_deg, dec_deg, lat_deg, lon_deg) in cases {
            let (ra, dec) = (ra_deg.to_radians(), dec_deg.to_radians());
            let (lat, lon) = (lat_deg.to_radians(), lon_deg.to_radians());
            let rts = rise_transit_set(jd_0h, ra, dec, lat, lon, h0).unwrap();
            let (transit, rise, set) = (rts.transit.unwrap(), rts.rise.unwrap(), rts.set.unwrap());
            for t in [transit, rise, set] {
                assert!((jd_0h..jd_0h + 1.0).contains(&t), "event outside day: {t}");
            }
            // 1 s of time = 7.3e-5 rad of hour angle.
            let (ha, _) = hour_angle_and_altitude(transit, ra, dec, lat, lon);
            assert!(ha.abs() < 1e-6, "transit hour angle {ha} rad ({ra_deg}°)");
            for t in [rise, set] {
                let (_, alt) = hour_angle_and_altitude(t, ra, dec, lat, lon);
                assert!(
                    (alt - h0).abs() < 1e-6,
                    "altitude {alt} vs {h0} ({ra_deg}°)"
                );
            }
            let (ha_rise, _) = hour_angle_and_altitude(rise, ra, dec, lat, lon);
            let (ha_set, _) = hour_angle_and_altitude(set, ra, dec, lat, lon);
            assert!(ha_rise < 0.0 && ha_set > 0.0, "rise east, set west");
        }
    }

    /// Regression: at the pole the constant altitude was compared with 0
    /// instead of the requested horizon.
    #[test]
    fn rise_transit_set_pole_uses_horizon() {
        let jd_0h = calendar_to_jd(2024, 3, 20.0).unwrap();
        let pole = std::f64::consts::FRAC_PI_2;
        // Altitude −0.25° is above the refraction horizon (−0.567°): always up.
        let up = rise_transit_set(
            jd_0h,
            1.0,
            (-0.25_f64).to_radians(),
            pole,
            0.0,
            STANDARD_REFRACTION,
        )
        .unwrap();
        assert!(up.rise.is_none() && up.set.is_none() && up.transit.is_some());
        // Altitude +0.25° is below a +1° horizon: never up.
        let down = rise_transit_set(
            jd_0h,
            1.0,
            0.25_f64.to_radians(),
            pole,
            0.0,
            1.0_f64.to_radians(),
        )
        .unwrap();
        assert!(down.rise.is_none() && down.set.is_none() && down.transit.is_none());
    }

    #[test]
    fn rise_transit_set_rejects_non_finite() {
        assert!(matches!(
            rise_transit_set(2_451_545.0, 1.0, f64::NAN, 0.5, 0.0, 0.0),
            Err(FalakError::NonFinite { .. })
        ));
    }

    /// Regression: the Sun's angular radius used the distance from the body
    /// centre, not from the satellite. On the Sun–Earth axis at L2 distance
    /// (1.5e9 m) the Earth is annular against the Sun.
    #[test]
    fn eclipse_conical_sun_radius_seen_from_satellite() {
        let r_earth = 6_378_137.0_f64;
        let r_sun = 6.957e8_f64;
        let au = 1.495_978_707e11_f64;
        let d = 1.5e9_f64;
        let info = eclipse_conical([-d, 0.0, 0.0], [au, 0.0, 0.0], r_earth, r_sun);
        let theta_body = (r_earth / d).asin();
        let theta_sun = (r_sun / (au + d)).asin();
        let expected = (theta_body / theta_sun).powi(2);
        assert_eq!(info.state, EclipseState::Penumbra);
        assert!(
            (info.shadow_fraction - expected).abs() < 1e-12,
            "{} vs {expected}",
            info.shadow_fraction
        );
        assert!((info.shadow_fraction - 0.8529).abs() < 1e-3);
    }

    /// Regression: points inside the body radius gave asin(>1) = NaN.
    #[test]
    fn eclipse_conical_inside_body_radius_is_finite() {
        let a = 6_378_137.0;
        let sun = [1.495_978_707e11, 0.0, 0.0];
        // WGS-84 pole point lies inside the equatorial radius.
        let pole = eclipse_conical([0.0, 0.0, 6_356_752.3], sun, a, 6.957e8);
        assert!(pole.shadow_fraction.is_finite());
        assert!((0.0..=1.0).contains(&pole.shadow_fraction));
        // Night side, below the equatorial radius: in shadow.
        let night = eclipse_conical([-(a - 10e3), 0.0, 0.0], sun, a, 6.957e8);
        assert_eq!(night.state, EclipseState::Umbra);
        // Day side, below the equatorial radius: sunlit.
        let day = eclipse_conical([a - 10e3, 0.0, 0.0], sun, a, 6.957e8);
        assert_eq!(day.state, EclipseState::Sunlit);
    }

    #[test]
    fn standard_refraction_value() {
        // Verify the constant is approximately -0.5667°
        let deg = STANDARD_REFRACTION.to_degrees();
        assert!(
            (deg + 0.5667).abs() < 0.001,
            "standard refraction = {deg}°, expected -0.5667°"
        );
    }
}
