//! N-body gravitational simulation — direct computation, numerical integration.
//!
//! Provides gravitational acceleration computation and symplectic/explicit
//! integrators for evolving systems of gravitating bodies.

use tracing::instrument;

use crate::error::{FalakError, Result, require_all_finite, require_finite};
use crate::kepler::G;

/// A gravitating body with position, velocity, and mass.
#[derive(Debug, Clone, PartialEq, serde::Serialize, serde::Deserialize)]
#[non_exhaustive]
pub struct Body {
    /// Position `[x, y, z]` (metres).
    pub position: [f64; 3],
    /// Velocity `[vx, vy, vz]` (m/s).
    pub velocity: [f64; 3],
    /// Mass (kg).
    pub mass: f64,
    /// Gravitational parameter μ (m³/s²). If `None`, uses `G × mass`.
    pub mu: Option<f64>,
}

impl Body {
    /// Create a new body (gravity computed as G × mass).
    ///
    /// Position in metres, velocity in m/s, mass in kg. No validation is done
    /// here; [`System::new`] rejects non-finite or non-positive values.
    #[must_use]
    #[inline]
    pub fn new(position: [f64; 3], velocity: [f64; 3], mass: f64) -> Self {
        Self {
            position,
            velocity,
            mass,
            mu: None,
        }
    }

    /// Create a new body with an explicit gravitational parameter μ.
    ///
    /// Use this when the standard μ value is known more precisely than G × M
    /// (e.g., μ_Earth = 3.986004418e14 m³/s²).
    ///
    /// No validation is done here; [`System::new`] rejects a non-finite or
    /// non-positive μ.
    #[must_use]
    #[inline]
    pub fn with_mu(position: [f64; 3], velocity: [f64; 3], mass: f64, mu: f64) -> Self {
        Self {
            position,
            velocity,
            mass,
            mu: Some(mu),
        }
    }

    /// Effective gravitational parameter (m³/s²).
    #[must_use]
    #[inline]
    pub fn gravitational_parameter(&self) -> f64 {
        self.mu.unwrap_or(G * self.mass)
    }

    /// Kinetic energy (J).
    #[must_use]
    #[inline]
    pub fn kinetic_energy(&self) -> f64 {
        let [vx, vy, vz] = self.velocity;
        0.5 * self.mass * (vx * vx + vy * vy + vz * vz)
    }
}

/// An N-body system: a collection of gravitating bodies.
///
/// [`System::new`] and deserialization validate the bodies and softening
/// (see [`System::new`] for the rules). The fields are public, so values
/// written to them after construction are not re-validated; the integrators
/// do not panic on such values but propagate NaN/∞ through the state.
#[derive(Debug, Clone, PartialEq, serde::Serialize)]
#[non_exhaustive]
pub struct System {
    /// The bodies in the system.
    pub bodies: Vec<Body>,
    /// Gravitational softening length squared (m²) to prevent singularities.
    pub softening_sq: f64,
}

/// Unvalidated wire form of [`System`]. Same field names and struct name, so
/// the serialized format is unchanged; [`System`]'s `Deserialize` goes through
/// this and then applies the same checks as [`System::new`].
#[derive(serde::Deserialize)]
#[serde(rename = "System")]
struct SystemRaw {
    bodies: Vec<Body>,
    softening_sq: f64,
}

impl<'de> serde::Deserialize<'de> for System {
    fn deserialize<D: serde::Deserializer<'de>>(
        deserializer: D,
    ) -> std::result::Result<Self, D::Error> {
        let raw = SystemRaw::deserialize(deserializer)?;
        validate_bodies(&raw.bodies).map_err(serde::de::Error::custom)?;
        validate_softening_sq(raw.softening_sq).map_err(serde::de::Error::custom)?;
        Ok(Self {
            bodies: raw.bodies,
            softening_sq: raw.softening_sq,
        })
    }
}

/// Check every body: finite positive mass, finite position and velocity, and
/// (if given) finite positive μ.
fn validate_bodies(bodies: &[Body]) -> Result<()> {
    if bodies.is_empty() {
        return Err(FalakError::InvalidParameter("need at least 1 body".into()));
    }
    for (i, b) in bodies.iter().enumerate() {
        require_finite(b.mass, "nbody::System: body mass")?;
        if b.mass <= 0.0 {
            return Err(FalakError::InvalidParameter(
                format!("body {i} has non-positive mass: {}", b.mass).into(),
            ));
        }
        require_all_finite(&b.position, "nbody::System: body position")?;
        require_all_finite(&b.velocity, "nbody::System: body velocity")?;
        if let Some(mu) = b.mu {
            require_finite(mu, "nbody::System: body mu")?;
            if mu <= 0.0 {
                return Err(FalakError::InvalidParameter(
                    format!("body {i} has non-positive gravitational parameter: {mu}").into(),
                ));
            }
        }
    }
    Ok(())
}

/// Check a squared softening length: finite and non-negative.
fn validate_softening_sq(softening_sq: f64) -> Result<()> {
    require_finite(softening_sq, "nbody::System: softening squared")?;
    if softening_sq < 0.0 {
        return Err(FalakError::InvalidParameter(
            format!("softening squared must be non-negative, got {softening_sq}").into(),
        ));
    }
    Ok(())
}

impl System {
    /// Create a new system from a list of bodies.
    ///
    /// # Arguments
    ///
    /// * `bodies` — The gravitating bodies.
    /// * `softening` — Softening length (metres). Use 0.0 for exact Newtonian gravity.
    ///
    /// # Errors
    ///
    /// - [`FalakError::NonFinite`] if `softening`, any mass, position or
    ///   velocity component, or any explicit μ is NaN or ±∞ (or if
    ///   `softening²` overflows).
    /// - [`FalakError::InvalidParameter`] if there are no bodies, any mass is
    ///   non-positive, any explicit μ ([`Body::with_mu`]) is non-positive, or
    ///   `softening` is negative.
    #[must_use = "returns the constructed system"]
    #[instrument(level = "trace", skip(bodies))]
    pub fn new(bodies: Vec<Body>, softening: f64) -> Result<Self> {
        require_finite(softening, "nbody::System::new: softening")?;
        if softening < 0.0 {
            return Err(FalakError::InvalidParameter(
                format!("softening must be non-negative, got {softening}").into(),
            ));
        }
        validate_bodies(&bodies)?;
        let softening_sq = softening * softening;
        validate_softening_sq(softening_sq)?;
        Ok(Self {
            bodies,
            softening_sq,
        })
    }

    /// Number of bodies.
    #[must_use]
    #[inline]
    pub fn len(&self) -> usize {
        self.bodies.len()
    }

    /// Whether the system is empty.
    #[must_use]
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.bodies.is_empty()
    }

    /// Total kinetic energy of the system (J).
    #[must_use]
    pub fn kinetic_energy(&self) -> f64 {
        self.bodies.iter().map(|b| b.kinetic_energy()).sum()
    }

    /// Total gravitational potential energy of the system (J).
    #[must_use]
    pub fn potential_energy(&self) -> f64 {
        let n = self.bodies.len();
        let mut pe = 0.0;
        for i in 0..n {
            for j in (i + 1)..n {
                let dx = self.bodies[j].position[0] - self.bodies[i].position[0];
                let dy = self.bodies[j].position[1] - self.bodies[i].position[1];
                let dz = self.bodies[j].position[2] - self.bodies[i].position[2];
                let r = (dx * dx + dy * dy + dz * dz + self.softening_sq).sqrt();
                // Symmetric PE: −(μ_i × m_j + μ_j × m_i) / (2r)
                // Reduces to −G × m_i × m_j / r when both use G×M
                let pe_ij = self.bodies[i].gravitational_parameter() * self.bodies[j].mass
                    + self.bodies[j].gravitational_parameter() * self.bodies[i].mass;
                pe -= pe_ij / (2.0 * r);
            }
        }
        pe
    }

    /// Total energy (kinetic + potential) of the system (J).
    #[must_use]
    #[inline]
    pub fn total_energy(&self) -> f64 {
        self.kinetic_energy() + self.potential_energy()
    }

    /// Mass-weighted centre of mass position `[x, y, z]` (m).
    #[must_use]
    pub fn centre_of_mass(&self) -> [f64; 3] {
        let mut total_mass = 0.0;
        let mut com = [0.0; 3];
        for b in &self.bodies {
            total_mass += b.mass;
            for (c, &p) in com.iter_mut().zip(b.position.iter()) {
                *c += b.mass * p;
            }
        }
        if total_mass > 0.0 {
            for c in &mut com {
                *c /= total_mass;
            }
        }
        com
    }
}

// ── Gravitational acceleration ────────────────────────────────────────────

/// Compute gravitational accelerations for all bodies via direct summation.
///
/// O(N²) pairwise computation. Returns one `[ax, ay, az]` per body, in m/s².
/// Uses each body's [`Body::gravitational_parameter`] for gravity (canonical μ
/// when available, otherwise G × mass) and the system's Plummer softening
/// (`a = μ·r / (|r|² + ε²)^{3/2}`).
#[must_use]
pub fn compute_accelerations(system: &System) -> Vec<[f64; 3]> {
    let n = system.bodies.len();
    let mut acc = vec![[0.0; 3]; n];
    compute_accelerations_into(system, &mut acc);
    acc
}

/// Compute gravitational accelerations (m/s²) into a reusable buffer.
///
/// Same as [`compute_accelerations`] but reuses `acc`'s allocation. `acc` may
/// have any length on entry: it is resized (grown or truncated) to exactly
/// `system.bodies.len()` and every element is overwritten, so `acc[i]` is the
/// acceleration of body `i`. Passing the same `Vec` on every call avoids
/// reallocation.
pub fn compute_accelerations_into(system: &System, acc: &mut Vec<[f64; 3]>) {
    let n = system.bodies.len();
    acc.resize(n, [0.0; 3]);
    for a in acc.iter_mut() {
        *a = [0.0, 0.0, 0.0];
    }
    let eps2 = system.softening_sq;

    for i in 0..n {
        for j in (i + 1)..n {
            let dx = system.bodies[j].position[0] - system.bodies[i].position[0];
            let dy = system.bodies[j].position[1] - system.bodies[i].position[1];
            let dz = system.bodies[j].position[2] - system.bodies[i].position[2];

            let r2 = dx * dx + dy * dy + dz * dz + eps2;
            let r = r2.sqrt();
            let r3 = r2 * r;

            let mu_j = system.bodies[j].gravitational_parameter();
            let mu_i = system.bodies[i].gravitational_parameter();

            let fac_j = mu_j / r3;
            let fac_i = mu_i / r3;

            acc[i][0] += fac_j * dx;
            acc[i][1] += fac_j * dy;
            acc[i][2] += fac_j * dz;

            acc[j][0] -= fac_i * dx;
            acc[j][1] -= fac_i * dy;
            acc[j][2] -= fac_i * dz;
        }
    }
}

// ── Barnes-Hut octree ────────────────────────────────────────────────────

/// Maximum octree depth. Bodies that still share a leaf at this depth stay
/// together in that leaf's bucket and are summed directly, so tree
/// construction terminates for any input (including coincident or non-finite
/// positions).
const BH_MAX_DEPTH: u32 = 64;

/// A node in the Barnes-Hut octree.
///
/// A node is either empty (just created), a leaf (`body_index` is `Some`;
/// the leaf holds one body plus any `bucket` members) or internal
/// (`body_index` is `None`, at least one child).
#[derive(Debug)]
struct OctreeNode {
    /// μ-weighted centre of all bodies in this node (m). This is the centre of
    /// mass when every body uses μ = G·m, and the expansion point that makes
    /// the monopole's dipole term vanish in general.
    com: [f64; 3],
    /// Total gravitational parameter μ (m³/s²).
    total_mu: f64,
    /// Half-width of this cubic cell (m).
    half_width: f64,
    /// Centre of the cubic cell (m).
    centre: [f64; 3],
    /// Child octants (all `None` for leaves).
    children: [Option<Box<OctreeNode>>; 8],
    /// First body of a leaf; `None` for empty and internal nodes.
    body_index: Option<usize>,
    /// Further bodies of a leaf: bodies at exactly the same position as
    /// `body_index`, or any bodies that reached [`BH_MAX_DEPTH`]. Usually
    /// empty (no allocation).
    bucket: Vec<usize>,
}

impl OctreeNode {
    fn new(centre: [f64; 3], half_width: f64) -> Self {
        Self {
            com: [0.0; 3],
            total_mu: 0.0,
            half_width,
            centre,
            children: Default::default(),
            body_index: None,
            bucket: Vec::new(),
        }
    }

    /// Determine which octant a position falls into (0..7).
    ///
    /// Deterministic in `pos`, so a body's path through the tree during a
    /// query is exactly the path it was inserted along.
    #[inline]
    fn octant(&self, pos: [f64; 3]) -> usize {
        let mut idx = 0;
        if pos[0] >= self.centre[0] {
            idx |= 1;
        }
        if pos[1] >= self.centre[1] {
            idx |= 2;
        }
        if pos[2] >= self.centre[2] {
            idx |= 4;
        }
        idx
    }

    /// Centre of the child octant.
    fn child_centre(&self, octant: usize) -> [f64; 3] {
        let qw = self.half_width * 0.5;
        [
            self.centre[0] + if octant & 1 != 0 { qw } else { -qw },
            self.centre[1] + if octant & 2 != 0 { qw } else { -qw },
            self.centre[2] + if octant & 4 != 0 { qw } else { -qw },
        ]
    }

    /// Add a body's μ to this node's running total and μ-weighted centre.
    fn accumulate(&mut self, pos: [f64; 3], mu: f64) {
        let new_total = self.total_mu + mu;
        if self.total_mu == 0.0 || new_total == 0.0 {
            self.com = pos;
        } else {
            for (c, &p) in self.com.iter_mut().zip(pos.iter()) {
                *c = (*c * self.total_mu + p * mu) / new_total;
            }
        }
        self.total_mu = new_total;
    }

    /// Insert body `idx` into the subtree rooted at this node (`depth` = this
    /// node's depth, root = 0).
    fn insert(&mut self, idx: usize, bodies: &[Body], depth: u32) {
        let pos = bodies[idx].position;
        self.accumulate(pos, bodies[idx].gravitational_parameter());

        if let Some(first) = self.body_index {
            // Occupied leaf. Never split a leaf whose bodies coincide with the
            // new one (no subdivision can separate them) or that is already at
            // the depth cap: keep them together and sum them directly.
            if depth >= BH_MAX_DEPTH || bodies[first].position == pos {
                self.bucket.push(idx);
                return;
            }
            // Split: below the cap, bucket members all coincide with `first`,
            // so they follow it into the same child.
            self.body_index = None;
            let moved = std::mem::take(&mut self.bucket);
            self.insert_into_child(first, bodies, depth);
            for m in moved {
                self.insert_into_child(m, bodies, depth);
            }
        } else if self.children.iter().all(Option::is_none) {
            // Empty node: becomes a leaf.
            self.body_index = Some(idx);
            return;
        }

        self.insert_into_child(idx, bodies, depth);
    }

    fn insert_into_child(&mut self, idx: usize, bodies: &[Body], depth: u32) {
        let oct = self.octant(bodies[idx].position);
        let cc = self.child_centre(oct);
        let hw = self.half_width * 0.5;
        self.children[oct]
            .get_or_insert_with(|| Box::new(OctreeNode::new(cc, hw)))
            .insert(idx, bodies, depth + 1);
    }

    /// Add the Barnes-Hut acceleration (m/s²) on body `query` from this
    /// subtree to `acc`.
    ///
    /// `contains_query` must be true iff `query` was inserted into this
    /// subtree. Such a cell is always opened (never replaced by its monopole),
    /// so the body's own mass is never folded into a pseudo-particle. Leaves
    /// are summed exactly, skipping `query`.
    fn add_acceleration(
        &self,
        bodies: &[Body],
        query: usize,
        contains_query: bool,
        theta_sq: f64,
        softening_sq: f64,
        acc: &mut [f64; 3],
    ) {
        let pos = bodies[query].position;

        if let Some(first) = self.body_index {
            for j in std::iter::once(first).chain(self.bucket.iter().copied()) {
                if j != query {
                    let b = &bodies[j];
                    let a = point_acceleration(
                        pos,
                        b.position,
                        b.gravitational_parameter(),
                        softening_sq,
                    );
                    acc[0] += a[0];
                    acc[1] += a[1];
                    acc[2] += a[2];
                }
            }
            return;
        }

        if !contains_query {
            // Opening criterion: cell size / distance < θ (softening included
            // in the distance, as in the softened force law).
            let dx = self.com[0] - pos[0];
            let dy = self.com[1] - pos[1];
            let dz = self.com[2] - pos[2];
            let dist_sq = dx * dx + dy * dy + dz * dz + softening_sq;
            let cell_size = 2.0 * self.half_width;
            if cell_size * cell_size < theta_sq * dist_sq {
                // Far enough — monopole approximation.
                let a = point_acceleration(pos, self.com, self.total_mu, softening_sq);
                acc[0] += a[0];
                acc[1] += a[1];
                acc[2] += a[2];
                return;
            }
        }

        // Too close (or contains the query body) — recurse into children. The
        // query body was inserted along `octant(pos)`, so only that child can
        // contain it.
        let query_oct = self.octant(pos);
        for (oct, child) in self.children.iter().enumerate() {
            if let Some(c) = child {
                c.add_acceleration(
                    bodies,
                    query,
                    contains_query && oct == query_oct,
                    theta_sq,
                    softening_sq,
                    acc,
                );
            }
        }
    }
}

/// Gravitational acceleration (m/s²) at `pos` from a point source of
/// parameter `mu` (m³/s²) at `source` (m), with Plummer softening ε² (m²).
#[inline]
fn point_acceleration(pos: [f64; 3], source: [f64; 3], mu: f64, softening_sq: f64) -> [f64; 3] {
    let dx = source[0] - pos[0];
    let dy = source[1] - pos[1];
    let dz = source[2] - pos[2];
    let r2 = dx * dx + dy * dy + dz * dz + softening_sq;
    let r = r2.sqrt();
    let r3 = r2 * r;
    let fac = mu / r3;
    [fac * dx, fac * dy, fac * dz]
}

/// Compute gravitational accelerations using the Barnes-Hut tree algorithm.
///
/// O(N log N) approximation of the O(N²) direct summation
/// ([`compute_accelerations`]). A distant octree cell is replaced by a point
/// source at its μ-weighted centre when `cell_size / distance < theta`;
/// cells containing the body being evaluated are always opened, and bodies
/// that share a leaf (e.g. exactly coincident bodies) are summed directly.
/// Accuracy is controlled by the opening angle `theta`:
/// - `theta = 0.0` — exact (equivalent to direct summation, up to round-off)
/// - `theta = 0.5` — good accuracy for most simulations
/// - `theta = 1.0` — faster but less accurate
///
/// # Arguments
///
/// * `system` — The N-body system
/// * `theta` — Opening angle parameter (dimensionless, 0.0–1.0, typical 0.5).
///   Only `theta²` is used, so the sign is ignored; NaN behaves like 0.0
///   (every cell opened).
///
/// # Returns
///
/// One acceleration `[ax, ay, az]` (m/s²) per body, in body order.
#[must_use]
pub fn compute_accelerations_barnes_hut(system: &System, theta: f64) -> Vec<[f64; 3]> {
    let n = system.bodies.len();
    if n <= 1 {
        return vec![[0.0; 3]; n];
    }

    // Find bounding box
    let mut min = system.bodies[0].position;
    let mut max = system.bodies[0].position;
    for b in &system.bodies[1..] {
        for k in 0..3 {
            min[k] = min[k].min(b.position[k]);
            max[k] = max[k].max(b.position[k]);
        }
    }
    let centre = [
        (min[0] + max[0]) * 0.5,
        (min[1] + max[1]) * 0.5,
        (min[2] + max[2]) * 0.5,
    ];
    let half_width = ((max[0] - min[0]).max((max[1] - min[1]).max(max[2] - min[2])) * 0.5).max(1.0); // minimum 1m to avoid degenerate trees

    // Build octree
    let mut root = OctreeNode::new(centre, half_width);
    for i in 0..n {
        root.insert(i, &system.bodies, 0);
    }

    // Compute accelerations. Every body is in the root's subtree.
    let theta_sq = theta * theta;
    let mut acc = vec![[0.0; 3]; n];
    for (i, a) in acc.iter_mut().enumerate() {
        root.add_acceleration(&system.bodies, i, true, theta_sq, system.softening_sq, a);
    }
    acc
}

// ── Leapfrog (Stormer-Verlet) integrator ──────────────────────────────────

/// Advance the system by one step using the leapfrog (kick-drift-kick) integrator.
///
/// Symplectic — conserves energy over long timescales. Second-order accurate.
///
/// # Arguments
///
/// * `system` — The N-body system (modified in place).
/// * `dt` — Time step (seconds).
#[instrument(level = "trace", skip(system))]
pub fn step_leapfrog(system: &mut System, dt: f64) {
    let half_dt = 0.5 * dt;
    let mut acc = Vec::with_capacity(system.bodies.len());

    // Kick (half step)
    compute_accelerations_into(system, &mut acc);
    for (body, a) in system.bodies.iter_mut().zip(acc.iter()) {
        body.velocity[0] += half_dt * a[0];
        body.velocity[1] += half_dt * a[1];
        body.velocity[2] += half_dt * a[2];
    }

    // Drift (full step)
    for body in &mut system.bodies {
        body.position[0] += dt * body.velocity[0];
        body.position[1] += dt * body.velocity[1];
        body.position[2] += dt * body.velocity[2];
    }

    // Kick (half step) — reuses acc buffer
    compute_accelerations_into(system, &mut acc);
    for (body, a) in system.bodies.iter_mut().zip(acc.iter()) {
        body.velocity[0] += half_dt * a[0];
        body.velocity[1] += half_dt * a[1];
        body.velocity[2] += half_dt * a[2];
    }
}

// ── Runge-Kutta 4 integrator ──────────────────────────────────────────────

/// Advance the system by one step using the classic RK4 integrator.
///
/// Fourth-order accurate but not symplectic — energy drifts over long runs.
/// Better for short-duration high-accuracy propagation.
///
/// # Arguments
///
/// * `system` — The N-body system (modified in place).
/// * `dt` — Time step (seconds).
#[instrument(level = "trace", skip(system))]
pub fn step_rk4(system: &mut System, dt: f64) {
    let n = system.bodies.len();

    // Pre-allocate all scratch space in flat arrays (2 × 4 × n × 3 values)
    // Layout: [k1, k2, k3, k4] for both position-rates (kx) and velocity-rates (kv)
    let mut kx = vec![[0.0; 3]; 4 * n]; // position rates (velocities at each stage)
    let mut kv = vec![[0.0; 3]; 4 * n]; // velocity rates (accelerations at each stage)
    let mut pos0 = vec![[0.0; 3]; n];
    let mut vel0 = vec![[0.0; 3]; n];
    let mut acc = Vec::with_capacity(n);

    // Save initial state
    for i in 0..n {
        pos0[i] = system.bodies[i].position;
        vel0[i] = system.bodies[i].velocity;
    }

    // k1: rates at initial state
    compute_accelerations_into(system, &mut acc);
    kv[..n].copy_from_slice(&acc[..n]);
    kx[..n].copy_from_slice(&vel0[..n]);

    // Set state to x0 + 0.5*dt*k1
    for i in 0..n {
        for k in 0..3 {
            system.bodies[i].position[k] = pos0[i][k] + 0.5 * dt * kx[i][k];
            system.bodies[i].velocity[k] = vel0[i][k] + 0.5 * dt * kv[i][k];
        }
    }

    // k2: rates at midpoint via k1
    compute_accelerations_into(system, &mut acc);
    for i in 0..n {
        kv[n + i] = acc[i];
        kx[n + i] = system.bodies[i].velocity;
    }

    // Set state to x0 + 0.5*dt*k2
    for i in 0..n {
        for k in 0..3 {
            system.bodies[i].position[k] = pos0[i][k] + 0.5 * dt * kx[n + i][k];
            system.bodies[i].velocity[k] = vel0[i][k] + 0.5 * dt * kv[n + i][k];
        }
    }

    // k3: rates at midpoint via k2
    compute_accelerations_into(system, &mut acc);
    for i in 0..n {
        kv[2 * n + i] = acc[i];
        kx[2 * n + i] = system.bodies[i].velocity;
    }

    // Set state to x0 + dt*k3
    for i in 0..n {
        for k in 0..3 {
            system.bodies[i].position[k] = pos0[i][k] + dt * kx[2 * n + i][k];
            system.bodies[i].velocity[k] = vel0[i][k] + dt * kv[2 * n + i][k];
        }
    }

    // k4: rates at endpoint via k3
    compute_accelerations_into(system, &mut acc);
    for i in 0..n {
        kv[3 * n + i] = acc[i];
        kx[3 * n + i] = system.bodies[i].velocity;
    }

    // Combine: x = x0 + (dt/6)(k1 + 2k2 + 2k3 + k4)
    let dt6 = dt / 6.0;
    for i in 0..n {
        for k in 0..3 {
            system.bodies[i].position[k] = pos0[i][k]
                + dt6 * (kx[i][k] + 2.0 * kx[n + i][k] + 2.0 * kx[2 * n + i][k] + kx[3 * n + i][k]);
            system.bodies[i].velocity[k] = vel0[i][k]
                + dt6 * (kv[i][k] + 2.0 * kv[n + i][k] + 2.0 * kv[2 * n + i][k] + kv[3 * n + i][k]);
        }
    }
}

// ── Adaptive RK4 integrator (step doubling) ──────────────────────────────

/// Maximum number of step halvings per [`step_adaptive`] call: the smallest
/// step tried is `|dt| / 2^30` (≈ 9.3e-10 × |dt|).
const ADAPTIVE_MAX_HALVINGS: u32 = 30;

/// Absolute step floor (seconds) for [`step_adaptive`]: a step of this size
/// or smaller is accepted without further halving, and the suggested next
/// step never falls below it (unless the caller asked for a smaller step).
const ADAPTIVE_MIN_STEP: f64 = 1e-6;

/// Step-size safety factor for the next-step suggestion.
const ADAPTIVE_SAFETY: f64 = 0.9;

/// Restore saved positions and velocities.
fn restore_state(system: &mut System, pos0: &[[f64; 3]], vel0: &[[f64; 3]]) {
    for ((b, p), v) in system.bodies.iter_mut().zip(pos0).zip(vel0) {
        b.position = *p;
        b.velocity = *v;
    }
}

/// Whether a body's position and velocity are all finite.
#[inline]
fn body_state_is_finite(b: &Body) -> bool {
    b.position
        .iter()
        .chain(b.velocity.iter())
        .all(|x| x.is_finite())
}

/// Advance the system by one adaptive step using RK4 step doubling.
///
/// Each attempt takes one RK4 step of size `h` and, from the same start, two
/// RK4 steps of size `h/2`. The largest per-component position difference
/// between the two results is the error estimate (it is ≈ 15× the local error
/// of the two-half-step result). If it is within `tolerance` the two-half-step
/// result is kept (no Richardson extrapolation is applied, so the accepted
/// solution is 4th order); otherwise the system is restored and `h` is halved.
/// Starting at `h = |dt|`, at most 30 halvings are made.
///
/// **Minimum step.** The step is never reduced below
/// `h_min = min(|dt|, max(|dt| / 2^30, 1e-6 s))`. If the error is still above
/// `tolerance` at `h_min`, that `h_min` step is accepted anyway (when its
/// result is finite) and reported as taken, so the returned `actual_dt` is
/// always the time actually advanced. This happens when `tolerance` is below
/// what floating point can resolve: the estimate cannot drop below the
/// round-off of the positions (≈ 2.2e-16 × |x| per component, e.g. ≈ 3e-5 m
/// at 1 AU).
///
/// **Backward integration.** A negative `dt` integrates backward in time;
/// step control works on `|dt|` and both returned values carry the sign of
/// `dt`.
///
/// # Arguments
///
/// * `system` — The N-body system (modified in place).
/// * `dt` — Suggested time step (seconds); negative to integrate backward.
/// * `tolerance` — Maximum allowed position error estimate per step, as an
///   absolute distance (metres) applied to every position component of every
///   body. Must be finite and positive.
///
/// # Returns
///
/// `(actual_dt, next_suggested_dt)` in seconds, both with the sign of `dt`.
/// `|next_suggested_dt|` lies in `[0.1, 2] × |actual_dt|` and is at least
/// `h_min`.
///
/// `actual_dt == 0.0` means **nothing was done and `system` is unchanged**;
/// the second value is then `dt` itself. This is returned when `dt` is zero
/// or non-finite, when `tolerance` is non-finite or not positive, or when
/// every attempt down to `h_min` produced a non-finite state (e.g. two
/// coincident bodies with zero softening). A caller looping until a target
/// time must check for it to avoid looping forever.
#[must_use]
pub fn step_adaptive(system: &mut System, dt: f64, tolerance: f64) -> (f64, f64) {
    if !dt.is_finite() || dt == 0.0 || !tolerance.is_finite() || tolerance <= 0.0 {
        return (0.0, dt);
    }
    let sign = dt.signum();
    let requested = dt.abs();
    let min_step = requested
        .min((requested / f64::from(1u32 << ADAPTIVE_MAX_HALVINGS)).max(ADAPTIVE_MIN_STEP));

    let n = system.bodies.len();
    // Initial state, saved once (avoids a system.clone() per attempt).
    let pos0: Vec<[f64; 3]> = system.bodies.iter().map(|b| b.position).collect();
    let vel0: Vec<[f64; 3]> = system.bodies.iter().map(|b| b.velocity).collect();
    let mut full_pos = vec![[0.0; 3]; n];

    let mut h = requested;
    for attempt in 0..=ADAPTIVE_MAX_HALVINGS {
        let at_floor = h <= min_step || attempt == ADAPTIVE_MAX_HALVINGS;

        // Full step with RK4, then save result
        step_rk4(system, sign * h);
        let mut finite = true;
        for (fp, b) in full_pos.iter_mut().zip(&system.bodies) {
            *fp = b.position;
            finite &= body_state_is_finite(b);
        }

        // Restore initial state and do two half steps
        restore_state(system, &pos0, &vel0);
        step_rk4(system, sign * 0.5 * h);
        step_rk4(system, sign * 0.5 * h);

        // Error estimate: max position difference. Any non-finite value in
        // either result makes the attempt a rejection (f64::max would
        // silently drop a NaN difference).
        let mut max_err: f64 = 0.0;
        for (b, fp) in system.bodies.iter().zip(&full_pos) {
            finite &= body_state_is_finite(b);
            for (bp, fp_k) in b.position.iter().zip(fp) {
                max_err = max_err.max((bp - fp_k).abs());
            }
        }

        if finite && (max_err <= tolerance || at_floor) {
            // Accept — two-half-step result is already in system.
            let proposal = if max_err > 0.0 {
                ADAPTIVE_SAFETY * h * (tolerance / max_err).powf(0.2)
            } else {
                2.0 * h
            };
            // NaN-safe limits (no `clamp`, which panics on bad bounds).
            let next = proposal.max(0.1 * h).min(2.0 * h).max(min_step);
            return (sign * h, sign * next);
        }

        // Reject — restore and halve (not below the floor).
        restore_state(system, &pos0, &vel0);
        if at_floor {
            break;
        }
        h = (0.5 * h).max(min_step);
    }

    // Every attempt down to the floor produced a non-finite state: nothing
    // was advanced and the system has been restored.
    (0.0, dt)
}

// ── Multi-step integration ────────────────────────────────────────────────

/// Fixed-step integration method used by [`evolve`].
///
/// For adaptive step control use [`step_adaptive`] directly.
#[derive(Debug, Clone, Copy, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
#[non_exhaustive]
pub enum Integrator {
    /// Leapfrog (kick-drift-kick, [`step_leapfrog`]). Symplectic, 2nd order.
    Leapfrog,
    /// Classic fixed-step Runge-Kutta 4 ([`step_rk4`]). Non-symplectic, 4th order.
    Rk4,
}

/// Largest step count [`evolve`] accepts: 2⁵³. Beyond it `dt` is finer than
/// f64 can resolve against `total_time` (any `dt < ulp(total_time) / 2` needs
/// more steps than this), and step indices stop being exact in f64.
const EVOLVE_MAX_STEPS: f64 = 9_007_199_254_740_992.0;

/// Evolve a system for a given duration with fixed steps.
///
/// Takes `ceil(total_time / dt)` steps: all of size `dt` except the last,
/// which is shortened so the steps sum to `total_time` (up to round-off).
/// `total_time = 0.0` takes no steps.
///
/// # Arguments
///
/// * `system` — The N-body system (modified in place).
/// * `total_time` — Total integration time (seconds), finite and ≥ 0.
/// * `dt` — Time step (seconds), finite and > 0.
/// * `integrator` — Which integration method to use.
///
/// # Errors
///
/// - [`FalakError::NonFinite`] if `dt` or `total_time` is NaN or ±∞.
/// - [`FalakError::InvalidParameter`] if `dt` is not positive, `total_time` is
///   negative, or `total_time / dt` exceeds 2⁵³ steps (`dt` too small to
///   resolve against `total_time` in f64).
#[must_use = "returns Ok on success or an error"]
#[instrument(level = "debug", skip(system))]
pub fn evolve(system: &mut System, total_time: f64, dt: f64, integrator: Integrator) -> Result<()> {
    require_finite(dt, "nbody::evolve: dt")?;
    require_finite(total_time, "nbody::evolve: total_time")?;
    if dt <= 0.0 {
        return Err(FalakError::InvalidParameter(
            format!("time step must be positive, got {dt}").into(),
        ));
    }
    if total_time < 0.0 {
        return Err(FalakError::InvalidParameter(
            format!("total time must be non-negative, got {total_time}").into(),
        ));
    }

    // Both inputs are finite with dt > 0, so this is in [0, +∞] (never NaN);
    // +∞ (overflow) is rejected with the other out-of-range counts.
    let steps_f = (total_time / dt).ceil();
    if steps_f > EVOLVE_MAX_STEPS {
        return Err(FalakError::InvalidParameter(
            format!("total_time / dt = {steps_f} steps is too many to integrate").into(),
        ));
    }
    // Exact: steps_f is a non-negative integer ≤ 2^53.
    let steps = steps_f as u64;

    let step_fn = match integrator {
        Integrator::Leapfrog => step_leapfrog,
        Integrator::Rk4 => step_rk4,
    };

    for k in 0..steps {
        // Time already covered is k·dt (not a running sum, so no drift).
        let elapsed = k as f64 * dt;
        let step_dt = dt.min(total_time - elapsed);
        // Round-off in ceil(total/dt) can leave a non-positive last step.
        if step_dt > 0.0 {
            step_fn(system, step_dt);
        }
    }

    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::TAU;

    const MU_EARTH: f64 = 3.986_004_418e14;
    const M_EARTH: f64 = 5.972e24;

    fn two_body_system() -> System {
        // Earth at origin with canonical μ, satellite in circular LEO
        let r = 7e6;
        let v = (MU_EARTH / r).sqrt();
        System::new(
            vec![
                Body::with_mu([0.0, 0.0, 0.0], [0.0, 0.0, 0.0], M_EARTH, MU_EARTH),
                Body::new([r, 0.0, 0.0], [0.0, v, 0.0], 1.0),
            ],
            0.0,
        )
        .unwrap()
    }

    // ── System ───────────────────────────────────────────────────────

    #[test]
    fn system_creation() {
        let sys = two_body_system();
        assert_eq!(sys.len(), 2);
        assert!(!sys.is_empty());
    }

    #[test]
    fn system_empty_rejected() {
        assert!(System::new(vec![], 0.0).is_err());
    }

    #[test]
    fn system_single_body() {
        let sys = System::new(vec![Body::new([0.0; 3], [1.0, 0.0, 0.0], 1e30)], 0.0).unwrap();
        assert_eq!(sys.len(), 1);
        let acc = compute_accelerations(&sys);
        assert_eq!(acc[0], [0.0, 0.0, 0.0]); // no self-interaction
    }

    #[test]
    fn system_negative_mass() {
        assert!(
            System::new(
                vec![
                    Body::new([0.0; 3], [0.0; 3], 1.0),
                    Body::new([1.0, 0.0, 0.0], [0.0; 3], -1.0),
                ],
                0.0,
            )
            .is_err()
        );
    }

    #[test]
    fn energy_conservation_basic() {
        let sys = two_body_system();
        let ke = sys.kinetic_energy();
        let pe = sys.potential_energy();
        let te = sys.total_energy();
        assert!((te - (ke + pe)).abs() < 1e-10);
        // Bound orbit → total energy should be negative
        assert!(te < 0.0, "bound orbit should have negative energy: {te}");
    }

    #[test]
    fn centre_of_mass() {
        let sys = two_body_system();
        let com = sys.centre_of_mass();
        // Earth is so massive that COM is very close to origin
        let com_mag = (com[0] * com[0] + com[1] * com[1] + com[2] * com[2]).sqrt();
        assert!(com_mag < 2.0, "COM should be near Earth: {com_mag}");
    }

    // ── Accelerations ────────────────────────────────────────────────

    #[test]
    fn accelerations_newton_third_law() {
        // Use G×M bodies (no canonical μ) for exact Newton's 3rd law
        let r = 7e6;
        let v = (G * M_EARTH / r).sqrt();
        let sys = System::new(
            vec![
                Body::new([0.0, 0.0, 0.0], [0.0, 0.0, 0.0], M_EARTH),
                Body::new([r, 0.0, 0.0], [0.0, v, 0.0], 1.0),
            ],
            0.0,
        )
        .unwrap();
        let acc = compute_accelerations(&sys);
        // Newton's third law: m1*a1 + m2*a2 = 0
        for (k, (&a0, &a1)) in acc[0].iter().zip(acc[1].iter()).enumerate() {
            let net = sys.bodies[0].mass * a0 + sys.bodies[1].mass * a1;
            assert!(
                net.abs() < 1e-6,
                "Newton's 3rd law violated: axis {k}, net={net}"
            );
        }
    }

    #[test]
    fn acceleration_magnitude() {
        let sys = two_body_system();
        let acc = compute_accelerations(&sys);
        // Satellite acceleration should be μ/r² ≈ 8.13 m/s² (canonical μ used)
        let a_sat = (acc[1][0] * acc[1][0] + acc[1][1] * acc[1][1] + acc[1][2] * acc[1][2]).sqrt();
        let expected = MU_EARTH / (7e6 * 7e6);
        assert!(
            (a_sat - expected).abs() / expected < 1e-6,
            "satellite accel: {a_sat} vs {expected}"
        );
    }

    // ── Leapfrog integrator ──────────────────────────────────────────

    #[test]
    fn leapfrog_one_orbit() {
        let mut sys = two_body_system();
        let e0 = sys.total_energy();
        let r0 = sys.bodies[1].position;

        // One orbital period: T = 2π√(a³/μ)
        let a = 7e6;
        let period = TAU * (a * a * a / MU_EARTH).sqrt();
        let dt = 10.0; // 10s steps
        let steps = (period / dt) as u64;

        for _ in 0..steps {
            step_leapfrog(&mut sys, dt);
        }

        // Energy should be conserved (leapfrog is symplectic)
        let e1 = sys.total_energy();
        let e_err = ((e1 - e0) / e0).abs();
        assert!(e_err < 1e-6, "leapfrog energy drift: {e_err:.2e}");

        // Position should return close to start
        let dr = [
            sys.bodies[1].position[0] - r0[0],
            sys.bodies[1].position[1] - r0[1],
            sys.bodies[1].position[2] - r0[2],
        ];
        let dr_mag = (dr[0] * dr[0] + dr[1] * dr[1] + dr[2] * dr[2]).sqrt();
        let frac = dr_mag / 7e6;
        assert!(
            frac < 0.01,
            "leapfrog position drift: {frac:.4} of orbit radius"
        );
    }

    // ── RK4 integrator ───────────────────────────────────────────────

    #[test]
    fn rk4_one_orbit() {
        let mut sys = two_body_system();
        let r0 = sys.bodies[1].position;

        let a = 7e6;
        let period = TAU * (a * a * a / MU_EARTH).sqrt();
        let dt = 1.0; // 1s steps for tight closure
        let steps = (period / dt) as u64;

        for _ in 0..steps {
            step_rk4(&mut sys, dt);
        }

        // RK4 with canonical μ should close the orbit tightly
        let dr = [
            sys.bodies[1].position[0] - r0[0],
            sys.bodies[1].position[1] - r0[1],
            sys.bodies[1].position[2] - r0[2],
        ];
        let dr_mag = (dr[0] * dr[0] + dr[1] * dr[1] + dr[2] * dr[2]).sqrt();
        let frac = dr_mag / 7e6;
        assert!(
            frac < 0.001,
            "RK4 position drift: {frac:.6} of orbit radius"
        );
    }

    // ── Evolve ───────────────────────────────────────────────────────

    #[test]
    fn evolve_leapfrog() {
        let mut sys = two_body_system();
        let e0 = sys.total_energy();
        // Evolve for 1000 seconds
        evolve(&mut sys, 1000.0, 10.0, Integrator::Leapfrog).unwrap();
        let e1 = sys.total_energy();
        let e_err = ((e1 - e0) / e0).abs();
        assert!(e_err < 1e-8, "evolve energy drift: {e_err:.2e}");
    }

    #[test]
    fn evolve_rk4() {
        let mut sys = two_body_system();
        evolve(&mut sys, 1000.0, 10.0, Integrator::Rk4).unwrap();
        // Should not crash, satellite should still be orbiting
        let r = (sys.bodies[1].position[0].powi(2)
            + sys.bodies[1].position[1].powi(2)
            + sys.bodies[1].position[2].powi(2))
        .sqrt();
        assert!((r - 7e6).abs() / 7e6 < 0.01, "RK4 orbit radius drift: {r}");
    }

    #[test]
    fn evolve_invalid() {
        let mut sys = two_body_system();
        assert!(evolve(&mut sys, 100.0, -1.0, Integrator::Leapfrog).is_err());
        assert!(evolve(&mut sys, -1.0, 10.0, Integrator::Leapfrog).is_err());
    }

    // ── Adaptive integrator ────────────────────────────────────────────

    #[test]
    fn adaptive_conserves_energy() {
        let mut sys = two_body_system();
        let e0 = sys.total_energy();

        let mut dt: f64 = 50.0;
        let mut t: f64 = 0.0;
        let target: f64 = 1000.0;
        while t < target {
            let (actual_dt, next_dt) = step_adaptive(&mut sys, dt.min(target - t), 1.0);
            t += actual_dt;
            dt = next_dt;
        }

        let e1 = sys.total_energy();
        let e_err = ((e1 - e0) / e0).abs();
        assert!(e_err < 1e-6, "adaptive energy drift: {e_err:.2e}");
    }

    #[test]
    fn adaptive_reduces_step_for_tight_tolerance() {
        let mut sys = two_body_system();
        let (actual_dt, next_dt) = step_adaptive(&mut sys, 100.0, 0.001);
        // Should have reduced from 100s to something smaller
        assert!(actual_dt <= 100.0);
        assert!(next_dt > 0.0);
    }

    // ── Three-body ───────────────────────────────────────────────────

    #[test]
    fn three_body_energy() {
        let sys = System::new(
            vec![
                Body::new([0.0, 0.0, 0.0], [0.0, 0.0, 0.0], 1e30),
                Body::new([1e11, 0.0, 0.0], [0.0, 3e4, 0.0], 1e24),
                Body::new([-1e11, 0.0, 0.0], [0.0, -3e4, 0.0], 1e24),
            ],
            0.0,
        )
        .unwrap();

        let e = sys.total_energy();
        // Should be finite and negative (bound system)
        assert!(e.is_finite(), "energy should be finite: {e}");
    }

    #[test]
    fn body_kinetic_energy() {
        let b = Body::new([0.0; 3], [3.0, 4.0, 0.0], 2.0);
        assert!((b.kinetic_energy() - 25.0).abs() < 1e-10);
    }

    // ── Barnes-Hut ──────────────────────────────────────────────────────

    #[test]
    #[allow(clippy::needless_range_loop)]
    fn barnes_hut_matches_direct_two_body() {
        let sys = two_body_system();
        let direct = compute_accelerations(&sys);
        let bh = compute_accelerations_barnes_hut(&sys, 0.0); // θ=0 → exact

        for i in 0..2 {
            for k in 0..3 {
                let rel = if direct[i][k].abs() > 1e-10 {
                    (bh[i][k] - direct[i][k]).abs() / direct[i][k].abs()
                } else {
                    (bh[i][k] - direct[i][k]).abs()
                };
                assert!(
                    rel < 1e-10,
                    "body {i} axis {k}: direct={} bh={}",
                    direct[i][k],
                    bh[i][k]
                );
            }
        }
    }

    #[test]
    fn barnes_hut_approximate_accuracy() {
        // Multi-body system: verify θ=0.5 gives < 1% error
        let bodies = vec![
            Body::new([0.0, 0.0, 0.0], [0.0; 3], 1e30),
            Body::new([1e10, 0.0, 0.0], [0.0; 3], 1e28),
            Body::new([0.0, 2e10, 0.0], [0.0; 3], 1e28),
            Body::new([-1e10, -1e10, 0.0], [0.0; 3], 1e28),
            Body::new([5e9, 5e9, 5e9], [0.0; 3], 1e28),
        ];
        let sys = System::new(bodies, 0.0).unwrap();

        let direct = compute_accelerations(&sys);
        let bh = compute_accelerations_barnes_hut(&sys, 0.5);

        for i in 0..5 {
            let d_mag = (direct[i][0].powi(2) + direct[i][1].powi(2) + direct[i][2].powi(2)).sqrt();
            let err_mag = ((bh[i][0] - direct[i][0]).powi(2)
                + (bh[i][1] - direct[i][1]).powi(2)
                + (bh[i][2] - direct[i][2]).powi(2))
            .sqrt();
            let rel_err = if d_mag > 0.0 { err_mag / d_mag } else { 0.0 };
            assert!(
                rel_err < 0.01,
                "body {i}: relative error = {rel_err:.4} (> 1%)"
            );
        }
    }

    #[test]
    fn barnes_hut_single_body() {
        let sys = System::new(vec![Body::new([0.0; 3], [0.0; 3], 1e30)], 0.0).unwrap();
        let bh = compute_accelerations_barnes_hut(&sys, 0.5);
        assert_eq!(bh[0], [0.0, 0.0, 0.0]);
    }

    #[test]
    #[allow(clippy::needless_range_loop)]
    fn barnes_hut_newton_third_law() {
        let sys = two_body_system();
        let bh = compute_accelerations_barnes_hut(&sys, 0.5);
        // m1*a1 + m2*a2 ≈ 0 (Newton's third law)
        for k in 0..3 {
            let net = sys.bodies[0].mass * bh[0][k] + sys.bodies[1].mass * bh[1][k];
            assert!(net.abs() < 1e-3, "net force axis {k}: {net}");
        }
    }

    // ── 1.0.1 regression tests ──────────────────────────────────────────

    /// Deterministic uniform `[0, 1)` generator (SplitMix64).
    fn uniform01(state: &mut u64) -> f64 {
        *state = state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = *state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^= z >> 31;
        (z >> 11) as f64 / (1u64 << 53) as f64
    }

    fn norm(v: [f64; 3]) -> f64 {
        (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt()
    }

    /// |a − b| / |b|
    fn vec_rel_err(a: [f64; 3], b: [f64; 3]) -> f64 {
        norm([a[0] - b[0], a[1] - b[1], a[2] - b[2]]) / norm(b)
    }

    /// Sun + Earth + Jupiter with every coordinate non-zero.
    fn sun_earth_jupiter() -> System {
        let au = 1.495_978_707e11;
        System::new(
            vec![
                Body::new([1.0e6, -2.0e6, 3.0e5], [0.1, -0.2, 0.05], 1.989e30),
                Body::new(
                    [au * 0.8, au * 0.6, au * 0.01],
                    [-17_870.0, 23_830.0, 300.0],
                    5.972e24,
                ),
                Body::new(
                    [-5.2 * au * 0.6, 5.2 * au * 0.8, 0.02 * au],
                    [-10_464.0, -7_848.0, 100.0],
                    1.898e27,
                ),
            ],
            0.0,
        )
        .unwrap()
    }

    /// Analytic satellite position of `two_body_system` (circular orbit,
    /// Earth's motion negligible) at time `t` (s).
    fn circular_orbit_position(t: f64) -> [f64; 3] {
        let r: f64 = 7e6;
        let w = (MU_EARTH / (r * r * r)).sqrt();
        [r * (w * t).cos(), r * (w * t).sin(), 0.0]
    }

    #[test]
    fn barnes_hut_coincident_bodies_match_direct() {
        // Two bodies at exactly the same position used to recurse forever in
        // OctreeNode::insert (stack overflow). Reference: analytic direct sum
        // with ε = 1e3 m: a0 = a1 = G·1e22·r/(r²+ε²)^1.5 ≈ 6.6743e-3 m/s²,
        // a2 = −G·2e24·r/(r²+ε²)^1.5 ≈ −1.33486 m/s².
        let sys = System::new(
            vec![
                Body::new([0.0; 3], [0.0; 3], 1e24),
                Body::new([0.0; 3], [0.0; 3], 1e24),
                Body::new([1e7, 0.0, 0.0], [0.0; 3], 1e22),
            ],
            1e3,
        )
        .unwrap();
        let r: f64 = 1e7;
        let s3 = (r * r + 1e6).powf(1.5);
        let a_pair = G * 1e22 * r / s3;
        let a_far = -G * 2e24 * r / s3;
        assert!((a_pair - 6.6743e-3).abs() < 1e-8, "{a_pair}");
        assert!((a_far + 1.33486).abs() < 1e-5, "{a_far}");
        let expected = [[a_pair, 0.0, 0.0], [a_pair, 0.0, 0.0], [a_far, 0.0, 0.0]];

        let direct = compute_accelerations(&sys);
        for theta in [0.0, 0.5, 1.0, 2.0] {
            let bh = compute_accelerations_barnes_hut(&sys, theta);
            for i in 0..3 {
                let e = vec_rel_err(bh[i], expected[i]);
                assert!(e < 1e-12, "θ={theta} body {i}: bh={:?} err={e:.2e}", bh[i]);
                let e = vec_rel_err(bh[i], direct[i]);
                assert!(e < 1e-12, "θ={theta} body {i} vs direct: {e:.2e}");
            }
        }
    }

    #[test]
    fn barnes_hut_degenerate_positions_terminate() {
        // A clump of coincident bodies, bodies one ulp apart (near and far
        // from the origin, the latter finer than the 64-level depth cap can
        // separate) and ordinary bodies: θ = 0 must equal direct summation.
        let p = [1e9, -2e9, 3e9];
        let x = 1e11;
        let big = 1e20;
        let mut bodies: Vec<Body> = (0..5).map(|_| Body::new(p, [0.0; 3], 1e23)).collect();
        bodies.push(Body::new([x, 0.0, 0.0], [0.0; 3], 1e22));
        bodies.push(Body::new([x.next_up(), 0.0, 0.0], [0.0; 3], 2e22));
        bodies.push(Body::new([big, 0.0, 0.0], [0.0; 3], 1e22));
        bodies.push(Body::new([big.next_up(), 0.0, 0.0], [0.0; 3], 3e22));
        bodies.push(Body::new([-big, 5e10, 0.0], [0.0; 3], 1e25));
        bodies.push(Body::new([0.0, 0.0, -7e10], [0.0; 3], 1e24));
        let sys = System::new(bodies, 1e3).unwrap();
        let direct = compute_accelerations(&sys);
        let bh = compute_accelerations_barnes_hut(&sys, 0.0);
        for (i, (b, d)) in bh.iter().zip(&direct).enumerate() {
            let e = vec_rel_err(*b, *d);
            assert!(e < 1e-12, "body {i}: bh={b:?} direct={d:?} err={e:.2e}");
        }
        for theta in [0.5, 1.0] {
            let bh = compute_accelerations_barnes_hut(&sys, theta);
            assert!(bh.iter().flatten().all(|a| a.is_finite()), "θ={theta}");
        }

        // Non-finite positions written after construction: no hang, and the
        // NaN pattern matches direct summation.
        let mut sys = sun_earth_jupiter();
        sys.bodies[0].position = [f64::NAN; 3];
        sys.bodies[1].position = [f64::NAN; 3];
        let bh = compute_accelerations_barnes_hut(&sys, 0.5);
        let direct = compute_accelerations(&sys);
        for (b, d) in bh.iter().flatten().zip(direct.iter().flatten()) {
            assert_eq!(b.is_nan(), d.is_nan());
        }
        sys.bodies[0].position = [f64::INFINITY, 0.0, f64::NEG_INFINITY];
        assert_eq!(compute_accelerations_barnes_hut(&sys, 0.5).len(), 3);
    }

    #[test]
    fn barnes_hut_excludes_own_mass_at_large_theta() {
        // The cell containing the query body was never forced open, so for
        // θ > 1/√3 body 0's own mass went into the root monopole:
        // |a0| = 2.746626e-4 instead of G·m1/(3L²) = 2.002290e-4 m/s² (+37 %).
        let l: f64 = 1e9;
        let sys = System::new(
            vec![
                Body::new([0.0; 3], [0.0; 3], 1e24),
                Body::new([l, l, l], [0.0; 3], 9e24),
            ],
            0.0,
        )
        .unwrap();
        let a0_ref = G * 9e24 / (3.0 * l * l);
        let a1_ref = G * 1e24 / (3.0 * l * l);
        assert!((a0_ref - 2.002_290e-4).abs() < 1e-10, "{a0_ref}");
        for theta in [0.5, 0.65, 1.0, 2.0, 10.0] {
            let bh = compute_accelerations_barnes_hut(&sys, theta);
            let e0 = (norm(bh[0]) - a0_ref).abs() / a0_ref;
            let e1 = (norm(bh[1]) - a1_ref).abs() / a1_ref;
            assert!(e0 < 1e-12, "θ={theta}: |a0|={:e} err={e0:.2e}", norm(bh[0]));
            assert!(e1 < 1e-12, "θ={theta}: |a1|={:e} err={e1:.2e}", norm(bh[1]));
        }

        // Any two-body system is all leaf-leaf interactions: exact for any θ.
        let mut st = 7;
        for _ in 0..200 {
            let mut pos = [[0.0; 3]; 2];
            for c in pos.iter_mut().flatten() {
                *c = (uniform01(&mut st) - 0.5) * 2e10;
            }
            let m0 = 10f64.powf(20.0 + 6.0 * uniform01(&mut st));
            let m1 = 10f64.powf(20.0 + 6.0 * uniform01(&mut st));
            let theta = 0.3 + 2.7 * uniform01(&mut st);
            let sys = System::new(
                vec![
                    Body::new(pos[0], [0.0; 3], m0),
                    Body::new(pos[1], [0.0; 3], m1),
                ],
                0.0,
            )
            .unwrap();
            let direct = compute_accelerations(&sys);
            let bh = compute_accelerations_barnes_hut(&sys, theta);
            for i in 0..2 {
                let e = vec_rel_err(bh[i], direct[i]);
                assert!(e < 1e-12, "θ={theta} body {i}: err={e:.2e}");
            }
        }
    }

    #[test]
    fn barnes_hut_random_cluster_error_bounded() {
        // 300 bodies (masses 1e23–1e25 kg) in a 2e11 m cube, uniform and with
        // half of them in an off-centre clump. Per-body relative error vs
        // direct summation; bounds are ~2× the measured values.
        for clumpy in [false, true] {
            let mut st = 12_345;
            let mut bodies = Vec::new();
            for i in 0..300 {
                let mut p = [0.0; 3];
                for c in &mut p {
                    *c = (uniform01(&mut st) - 0.5) * 2e11;
                }
                if clumpy && i % 2 == 0 {
                    for (c, off) in p.iter_mut().zip([3e10, -2e10, 1e10]) {
                        *c = *c * 0.01 + off;
                    }
                }
                let m = 10f64.powf(23.0 + 2.0 * uniform01(&mut st));
                bodies.push(Body::new(p, [0.0; 3], m));
            }
            let sys = System::new(bodies, 0.0).unwrap();
            let direct = compute_accelerations(&sys);

            let errors = |theta: f64| -> Vec<f64> {
                let bh = compute_accelerations_barnes_hut(&sys, theta);
                let mut e: Vec<f64> = bh
                    .iter()
                    .zip(&direct)
                    .map(|(b, d)| vec_rel_err(*b, *d))
                    .collect();
                e.sort_by(f64::total_cmp);
                e
            };

            let exact = errors(0.0);
            assert!(exact[exact.len() - 1] < 1e-12, "θ=0 max {:e}", exact[299]);

            // (θ, rms bound, median bound); measured rms ≈ 0.009/0.04/0.09,
            // median ≈ 0.005/0.019/0.038.
            for (theta, rms_max, median_max) in
                [(0.5, 0.02, 0.01), (0.75, 0.08, 0.04), (1.0, 0.2, 0.08)]
            {
                let e = errors(theta);
                assert!(e.iter().all(|x| x.is_finite()), "θ={theta}");
                let rms = (e.iter().map(|x| x * x).sum::<f64>() / e.len() as f64).sqrt();
                let median = e[e.len() / 2];
                let max = e[e.len() - 1];
                assert!(rms < rms_max, "clumpy={clumpy} θ={theta}: rms {rms:.3e}");
                assert!(
                    median < median_max,
                    "clumpy={clumpy} θ={theta}: median {median:.3e}"
                );
                assert!(max < 1.0, "clumpy={clumpy} θ={theta}: max {max:.3e}");
            }
        }
    }

    #[test]
    fn adaptive_exhaustion_reports_time_actually_taken() {
        // After 30 rejections the old code restored the initial state but
        // returned (dt/2^30, dt/2^30) = (2.414e-3, 2.414e-3) as if it had
        // advanced. Now the minimum step is taken and reported.
        let mut sys = sun_earth_jupiter();
        let dt = 2.592e6;
        let (actual, next) = step_adaptive(&mut sys, dt, 1e-10);
        let h_min = dt / f64::from(1u32 << 30);
        assert_eq!(actual, h_min);
        assert!(next >= h_min && next <= 2.0 * h_min, "{next}");
        assert_ne!(sys, sun_earth_jupiter(), "state must have advanced");
        // Independent computation: two RK4 half steps of `actual`.
        let mut reference = sun_earth_jupiter();
        step_rk4(&mut reference, 0.5 * actual);
        step_rk4(&mut reference, 0.5 * actual);
        assert_eq!(sys, reference);
    }

    #[test]
    fn adaptive_step_floored_when_tolerance_below_round_off() {
        // tol = 1e-9 m is below the round-off of AU-scale positions; the old
        // code let next_dt shrink geometrically (dt ≈ 2.3e-10 s after 400
        // calls). Now it stays at the 1e-6 s floor and the reported time
        // matches the state: compare with plain RK4 over the summed time.
        let mut sys = sun_earth_jupiter();
        let mut dt = 86_400.0;
        let mut t = 0.0;
        for _ in 0..400 {
            let (actual, next) = step_adaptive(&mut sys, dt, 1e-9);
            assert!(actual >= ADAPTIVE_MIN_STEP, "{actual}");
            assert!(next >= ADAPTIVE_MIN_STEP, "{next}");
            t += actual;
            dt = next;
        }
        assert!(t >= 400.0 * ADAPTIVE_MIN_STEP, "{t}");
        let mut reference = sun_earth_jupiter();
        step_rk4(&mut reference, t);
        for (b, r) in sys.bodies.iter().zip(&reference.bodies) {
            let d = norm([
                b.position[0] - r.position[0],
                b.position[1] - r.position[1],
                b.position[2] - r.position[2],
            ]);
            assert!(d < 0.05, "position mismatch {d} m after t = {t} s");
        }
        // Earth moved ≈ 30 km/s × t ≈ 14 m ≫ 0.05 m, so the check is meaningful.
        let start = sun_earth_jupiter().bodies[1].position;
        let p = sys.bodies[1].position;
        assert!(norm([p[0] - start[0], p[1] - start[1], p[2] - start[2]]) > 1.0);
    }

    #[test]
    fn adaptive_negative_dt_integrates_backward() {
        // next_dt.clamp(current_dt*0.1, current_dt*2.0) panicked for dt < 0.
        let mut sys = two_body_system();
        let (actual, next) = step_adaptive(&mut sys, -10.0, 1.0);
        assert!((-10.0..0.0).contains(&actual), "{actual}");
        assert!(next < 0.0, "{next}");
        // Analytic circular orbit at t = actual (< 0).
        let expected = circular_orbit_position(actual);
        let sat = sys.bodies[1].position;
        let earth = sys.bodies[0].position;
        let rel = [sat[0] - earth[0], sat[1] - earth[1], sat[2] - earth[2]];
        let err = norm([
            rel[0] - expected[0],
            rel[1] - expected[1],
            rel[2] - expected[2],
        ]);
        assert!(err < 1e-3, "backward step off analytic orbit by {err} m");
        assert!(rel[1] < 0.0, "satellite must be behind its start (y < 0)");
        // Time-reversal symmetry: the velocity-reversed system stepped forward
        // is the exact mirror image.
        let mut rev = two_body_system();
        for b in &mut rev.bodies {
            b.velocity = b.velocity.map(|v| -v);
        }
        let (actual_rev, next_rev) = step_adaptive(&mut rev, 10.0, 1.0);
        assert_eq!(actual_rev, -actual);
        assert_eq!(next_rev, -next);
        for (b, r) in sys.bodies.iter().zip(&rev.bodies) {
            assert_eq!(b.position, r.position);
            assert_eq!(b.velocity, r.velocity.map(|v| -v));
        }
    }

    #[test]
    fn adaptive_invalid_inputs_leave_system_untouched() {
        // NaN dt/tolerance used to panic in f64::clamp; negative tolerance
        // gave a NaN next_dt.
        let cases = [
            (f64::NAN, 1.0),
            (f64::INFINITY, 1.0),
            (f64::NEG_INFINITY, 1.0),
            (0.0, 1.0),
            (10.0, f64::NAN),
            (10.0, f64::INFINITY),
            (10.0, -1.0),
            (10.0, 0.0),
            (-10.0, -1.0),
        ];
        for (dt, tol) in cases {
            let mut sys = two_body_system();
            let (actual, next) = step_adaptive(&mut sys, dt, tol);
            assert_eq!(actual, 0.0, "dt={dt} tol={tol}");
            assert!(next == dt || (next.is_nan() && dt.is_nan()), "dt={dt}");
            assert_eq!(sys, two_body_system(), "dt={dt} tol={tol}");
        }
    }

    #[test]
    fn adaptive_never_accepts_non_finite_state() {
        // Two coincident bodies with zero softening give NaN accelerations.
        // f64::max dropped the NaN error, so the old code returned (10, 20)
        // with NaN positions. Now: nothing taken, state restored.
        let orig = System::new(
            vec![
                Body::new([0.0; 3], [0.0; 3], 1e24),
                Body::new([0.0; 3], [0.0; 3], 1e24),
                Body::new([1e7, 0.0, 0.0], [0.0, 1e3, 0.0], 1e22),
            ],
            0.0,
        )
        .unwrap();
        assert!(compute_accelerations(&orig)[0][0].is_nan());
        for dt in [10.0, -10.0] {
            let mut sys = orig.clone();
            let (actual, next) = step_adaptive(&mut sys, dt, 1.0);
            assert_eq!((actual, next), (0.0, dt));
            assert_eq!(sys, orig);
        }
    }

    #[test]
    fn evolve_rejects_non_finite_and_unresolvable_inputs() {
        // total_time = ∞ used to hang, NaN returned Ok after 0 steps, dt = NaN
        // took one giant step, and dt < ulp(remaining)/2 never terminated.
        let mut sys = two_body_system();
        let non_finite = [
            (f64::INFINITY, 10.0),
            (f64::NAN, 10.0),
            (100.0, f64::NAN),
            (100.0, f64::INFINITY),
            (100.0, f64::NEG_INFINITY),
        ];
        for (total, dt) in non_finite {
            let r = evolve(&mut sys, total, dt, Integrator::Leapfrog);
            assert!(
                matches!(r, Err(FalakError::NonFinite { .. })),
                "{total} {dt}: {r:?}"
            );
        }
        let invalid = [
            (100.0, 0.0),
            (100.0, -1.0),
            (-1.0, 10.0),
            (1e17, 4.0), // ulp(1e17) = 16 > 2·dt: old loop never terminated
            (1e300, 1e-300),
        ];
        for (total, dt) in invalid {
            let r = evolve(&mut sys, total, dt, Integrator::Rk4);
            assert!(
                matches!(r, Err(FalakError::InvalidParameter(_))),
                "{total} {dt}: {r:?}"
            );
        }
        assert_eq!(sys, two_body_system(), "rejected calls must not step");
        evolve(&mut sys, 0.0, 10.0, Integrator::Rk4).unwrap();
        assert_eq!(sys, two_body_system(), "zero duration takes no steps");
    }

    #[test]
    fn evolve_covers_exact_total_time() {
        // Free particle at 1 m/s: final x equals the summed step lengths.
        // 95 s at dt = 10 → 9 full steps + one 5 s step, all exact.
        let free = || System::new(vec![Body::new([0.0; 3], [1.0, 0.0, 0.0], 1.0)], 0.0).unwrap();
        let mut sys = free();
        evolve(&mut sys, 95.0, 10.0, Integrator::Leapfrog).unwrap();
        assert_eq!(sys.bodies[0].position[0], 95.0);
        let mut sys = free();
        evolve(&mut sys, 0.3, 0.1, Integrator::Rk4).unwrap();
        assert!((sys.bodies[0].position[0] - 0.3).abs() < 1e-15);

        // Circular orbit vs analytic after 95 s of RK4.
        let mut sys = two_body_system();
        evolve(&mut sys, 95.0, 10.0, Integrator::Rk4).unwrap();
        let expected = circular_orbit_position(95.0);
        let p = sys.bodies[1].position;
        let e = sys.bodies[0].position;
        let err = norm([
            p[0] - e[0] - expected[0],
            p[1] - e[1] - expected[1],
            p[2] - e[2] - expected[2],
        ]);
        assert!(err < 1e-3, "orbit error {err} m");
    }

    #[test]
    fn system_new_validates_inputs() {
        let with = |b: Body, softening: f64| {
            System::new(
                vec![Body::new([1e7, 0.0, 0.0], [0.0; 3], 1.0), b],
                softening,
            )
        };
        let origin = [0.0; 3];
        let non_finite = [
            with(Body::new(origin, origin, f64::NAN), 0.0),
            with(Body::new(origin, origin, f64::INFINITY), 0.0),
            with(Body::new(origin, origin, f64::NEG_INFINITY), 0.0),
            with(Body::new([0.0, f64::NAN, 0.0], origin, 1.0), 0.0),
            with(Body::new(origin, [0.0, 0.0, f64::INFINITY], 1.0), 0.0),
            with(Body::with_mu(origin, origin, 1.0, f64::NAN), 0.0),
            with(Body::with_mu(origin, origin, 1.0, f64::INFINITY), 0.0),
            with(Body::new(origin, origin, 1.0), f64::NAN),
            with(Body::new(origin, origin, 1.0), f64::INFINITY),
            with(Body::new(origin, origin, 1.0), 1e200), // softening² overflows
        ];
        for (k, r) in non_finite.iter().enumerate() {
            assert!(
                matches!(r, Err(FalakError::NonFinite { .. })),
                "case {k}: {r:?}"
            );
        }
        let invalid = [
            with(Body::new(origin, origin, 0.0), 0.0),
            with(Body::new(origin, origin, -1.0), 0.0),
            with(Body::with_mu(origin, origin, 1.0, 0.0), 0.0),
            with(Body::with_mu(origin, origin, 1.0, -MU_EARTH), 0.0),
            with(Body::new(origin, origin, 1.0), -1.0),
        ];
        for (k, r) in invalid.iter().enumerate() {
            assert!(
                matches!(r, Err(FalakError::InvalidParameter(_))),
                "case {k}: {r:?}"
            );
        }
        let ok = with(Body::with_mu(origin, origin, M_EARTH, MU_EARTH), 1e3).unwrap();
        assert_eq!(ok.softening_sq, 1e6);
    }

    #[test]
    fn system_deserialize_validates_and_keeps_format() {
        let sys = two_body_system();
        let json = serde_json::to_string(&sys).unwrap();
        let value: serde_json::Value = serde_json::from_str(&json).unwrap();
        let keys: Vec<&String> = value.as_object().unwrap().keys().collect();
        assert_eq!(keys, ["bodies", "softening_sq"]);
        let back: System = serde_json::from_str(&json).unwrap();
        assert_eq!(back, sys);

        let rejected = |path: &dyn Fn(&mut serde_json::Value)| {
            let mut v = value.clone();
            path(&mut v);
            serde_json::from_value::<System>(v).is_err()
        };
        assert!(rejected(
            &|v| v["bodies"][1]["mass"] = serde_json::json!(-1.0)
        ));
        assert!(rejected(&|v| v["bodies"][0]["mu"] = serde_json::json!(0.0)));
        assert!(rejected(&|v| v["softening_sq"] = serde_json::json!(-1.0)));
        assert!(rejected(&|v| v["bodies"] = serde_json::json!([])));
        assert!(!rejected(&|v| v["softening_sq"] = serde_json::json!(4.0)));
    }

    #[test]
    fn accelerations_into_resizes_buffer() {
        let sys = two_body_system();
        let expected = compute_accelerations(&sys);
        for start_len in [0, 1, 5] {
            let mut buf = vec![[9.0; 3]; start_len];
            compute_accelerations_into(&sys, &mut buf);
            assert_eq!(buf, expected, "start_len={start_len}");
        }
    }
}
