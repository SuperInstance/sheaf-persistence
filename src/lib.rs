//! # sheaf-persistence
//!
//! Persistent cohomology of a **cellular sheaf** over a filtration, computed
//! over exact rationals — no floating-point rank guesses. A cellular sheaf
//! assigns a vector space (stalk) to every simplex and a restriction map to
//! every face relation; its cohomology detects global consistency of local
//! data (sensor readings that agree on overlaps, opinions that cannot be
//! reconciled). Filtering the complex by birth stage and tracking
//! cohomology through the restriction maps gives a barcode: which
//! consistency obstructions appear, and at which stages they live.
//!
//! ## Conventions (the honest fine print)
//!
//! Cohomology is contravariant: as the complex grows, restriction maps go
//! `Hᵏ(F_t) → Hᵏ(F_s)` for t ≥ s. The barcode is therefore computed on the
//! reversed persistence module and reported as inclusive stage intervals
//! `[first_stage, last_stage]` with multiplicities, derived from the rank
//! invariant by Möbius inversion — no convention is hidden in
//! "birth/death" naming. For a constant sheaf this recovers ordinary
//! persistent cohomology intervals. Arithmetic is exact `i128` rationals;
//! overflow is an error (`CannotCertify`-style), never a wrapped answer.
//! Sizes are small by design (dense matrices): this is the exact reference
//! implementation, not a ripser-scale engine.
//!
//! ## Near-miss routing
//!
//! * Want persistent homology of point clouds at scale? ripser / Gudhi
//!   (different language, battle-tested). Constant-sheaf barcodes here are
//!   for verification and small exact fixtures.
//! * Want sheaf Laplacians / sheaf NN layers? `sheaf-spectral` (ours) —
//!   spectral, float. This crate is cohomological, exact.
//! * Want sheaf morphisms / ℤ-cohomology with torsion? Not here: rationals
//!   kill torsion by design. That is the documented next step, and
//!   `exact-int-linalg` (SNF) is the tool it will build on.
//!
//! ## Example
//!
//! ```
//! use sheaf_persistence::Sheaf;
//! // Hollow triangle born in stages: vertices 0, edges 1, face 2.
//! let sheaf = Sheaf::constant(&[
//!     (vec![0], 0), (vec![1], 0), (vec![2], 0),
//!     (vec![0, 1], 1), (vec![1, 2], 1), (vec![0, 2], 1),
//!     (vec![0, 1, 2], 2),
//! ]).unwrap();
//! assert_eq!(sheaf.betti(1, 1).unwrap(), 1); // cycle at stage 1
//! assert_eq!(sheaf.betti(2, 1).unwrap(), 0); // filled at stage 2
//! let bars = sheaf.barcode(1).unwrap();
//! assert_eq!(bars.len(), 1);
//! assert_eq!((bars[0].first_stage, bars[0].last_stage), (1, 1));
//! ```

use std::collections::BTreeMap;
use std::fmt;

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Error {
    BadInput(String),
    /// Exact arithmetic overflowed i128: refuse rather than approximate.
    Overflow,
    /// δ² ≠ 0: restriction maps do not form a sheaf (or signs are wrong).
    NotACochainComplex,
}
impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{:?}", self)
    }
}
impl std::error::Error for Error {}
pub type Result<T> = std::result::Result<T, Error>;

// ---------- Exact rationals ----------

fn gcd(mut a: i128, mut b: i128) -> i128 {
    a = a.abs();
    b = b.abs();
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a.max(1)
}

/// Exact rational, normalized, denominator positive.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Rational {
    pub num: i128,
    pub den: i128,
}
impl Rational {
    pub fn new(num: i128, den: i128) -> Result<Self> {
        if den == 0 {
            return Err(Error::BadInput("zero denominator".into()));
        }
        let g = gcd(num, den);
        let (mut n, mut d) = (num / g, den / g);
        if d < 0 {
            n = -n;
            d = -d;
        }
        Ok(Rational { num: n, den: d })
    }
    pub fn int(v: i128) -> Self {
        Rational { num: v, den: 1 }
    }
    pub fn zero() -> Self {
        Rational::int(0)
    }
    pub fn is_zero(&self) -> bool {
        self.num == 0
    }
    pub fn add(self, o: Self) -> Result<Self> {
        let n = self
            .num
            .checked_mul(o.den)
            .and_then(|a| o.num.checked_mul(self.den).and_then(|b| a.checked_add(b)))
            .ok_or(Error::Overflow)?;
        let d = self.den.checked_mul(o.den).ok_or(Error::Overflow)?;
        Rational::new(n, d)
    }
    pub fn neg(self) -> Self {
        Rational { num: -self.num, den: self.den }
    }
    pub fn sub(self, o: Self) -> Result<Self> {
        self.add(o.neg())
    }
    pub fn mul(self, o: Self) -> Result<Self> {
        // Cross-cancel first to delay overflow.
        let g1 = gcd(self.num, o.den);
        let g2 = gcd(o.num, self.den);
        let n = (self.num / g1)
            .checked_mul(o.num / g2)
            .ok_or(Error::Overflow)?;
        let d = (self.den / g2)
            .checked_mul(o.den / g1)
            .ok_or(Error::Overflow)?;
        Rational::new(n, d)
    }
    pub fn div(self, o: Self) -> Result<Self> {
        if o.is_zero() {
            return Err(Error::BadInput("divide by zero".into()));
        }
        self.mul(Rational::new(o.den, o.num)?)
    }
}
impl fmt::Display for Rational {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        if self.den == 1 {
            write!(f, "{}", self.num)
        } else {
            write!(f, "{}/{}", self.num, self.den)
        }
    }
}

type Matrix = Vec<Vec<Rational>>;

fn mat_rank(a: &Matrix) -> Result<usize> {
    Ok(rref(a)?.1.len())
}

/// Reduced row echelon form; returns (rref, pivot columns).
fn rref(a: &Matrix) -> Result<(Matrix, Vec<usize>)> {
    let rows = a.len();
    let cols = if rows == 0 { 0 } else { a[0].len() };
    let mut m = a.to_vec();
    let mut pivots = Vec::new();
    let mut r = 0;
    for c in 0..cols {
        if r >= rows {
            break;
        }
        let piv = (r..rows).find(|&i| !m[i][c].is_zero());
        let piv = match piv {
            Some(p) => p,
            None => continue,
        };
        m.swap(r, piv);
        let d = m[r][c];
        for j in c..cols {
            m[r][j] = m[r][j].div(d)?;
        }
        for i in 0..rows {
            if i != r && !m[i][c].is_zero() {
                let f = m[i][c];
                for j in c..cols {
                    m[i][j] = m[i][j].sub(f.mul(m[r][j])?)?;
                }
            }
        }
        pivots.push(c);
        r += 1;
    }
    Ok((m, pivots))
}

/// Basis for the kernel of a matrix (columns = domain coordinates).
fn kernel_basis(a: &Matrix, ncols: usize) -> Result<Vec<Vec<Rational>>> {
    if a.is_empty() {
        // Zero map: whole space is kernel.
        return Ok((0..ncols)
            .map(|i| {
                let mut v = vec![Rational::zero(); ncols];
                v[i] = Rational::int(1);
                v
            })
            .collect());
    }
    let (m, pivots) = rref(a)?;
    let free: Vec<usize> = (0..ncols).filter(|c| !pivots.contains(c)).collect();
    let mut basis = Vec::new();
    for &f in &free {
        let mut v = vec![Rational::zero(); ncols];
        v[f] = Rational::int(1);
        for (row, &pc) in pivots.iter().enumerate() {
            v[pc] = m[row][f].neg();
        }
        basis.push(v);
    }
    Ok(basis)
}

fn columns_rank(cols: &[Vec<Rational>], dim: usize) -> Result<usize> {
    if cols.is_empty() || dim == 0 {
        return Ok(0);
    }
    let mat: Matrix = (0..dim)
        .map(|i| cols.iter().map(|c| c[i]).collect())
        .collect();
    mat_rank(&mat)
}

// ---------- Cellular sheaf over a filtration ----------

#[derive(Debug, Clone)]
pub struct Simplex {
    /// Sorted vertex list; dimension = len − 1.
    pub vertices: Vec<usize>,
    pub stalk_dim: usize,
    /// Filtration stage at which this simplex appears.
    pub birth: usize,
}
impl Simplex {
    pub fn dim(&self) -> usize {
        self.vertices.len() - 1
    }
}

/// Restriction map for face `face` ⊂ `coface` (codimension 1):
/// matrix of shape stalk_dim(coface) × stalk_dim(face).
#[derive(Debug, Clone)]
pub struct Restriction {
    pub face: usize,
    pub coface: usize,
    pub matrix: Matrix,
}

#[derive(Debug, Clone)]
pub struct Sheaf {
    pub simplices: Vec<Simplex>,
    pub restrictions: Vec<Restriction>,
}

impl Sheaf {
    pub fn new(simplices: Vec<Simplex>, restrictions: Vec<Restriction>) -> Result<Self> {
        let s = Sheaf { simplices, restrictions };
        s.validate()?;
        Ok(s)
    }

    /// Constant sheaf (stalk ℝ, restriction [1]) on a filtered complex.
    /// Input: `(vertices, birth)` per simplex; all faces must be present
    /// with birth ≤ coface birth.
    pub fn constant(spec: &[(Vec<usize>, usize)]) -> Result<Self> {
        let simplices: Vec<Simplex> = spec
            .iter()
            .map(|(v, b)| Simplex { vertices: v.clone(), stalk_dim: 1, birth: *b })
            .collect();
        let index: BTreeMap<Vec<usize>, usize> = simplices
            .iter()
            .enumerate()
            .map(|(i, s)| (s.vertices.clone(), i))
            .collect();
        let mut restrictions = Vec::new();
        for (j, s) in simplices.iter().enumerate() {
            if s.dim() == 0 {
                continue;
            }
            for drop in 0..s.vertices.len() {
                let face: Vec<usize> = s
                    .vertices
                    .iter()
                    .enumerate()
                    .filter(|(i, _)| *i != drop)
                    .map(|(_, v)| *v)
                    .collect();
                let i = *index
                    .get(&face)
                    .ok_or_else(|| Error::BadInput(format!("missing face {face:?}")))?;
                restrictions.push(Restriction {
                    face: i,
                    coface: j,
                    matrix: vec![vec![Rational::int(1)]],
                });
            }
        }
        Sheaf::new(simplices, restrictions)
    }

    fn validate(&self) -> Result<()> {
        for s in &self.simplices {
            if s.vertices.is_empty() || s.stalk_dim == 0 {
                return Err(Error::BadInput("empty simplex/stalk".into()));
            }
            let mut sorted = s.vertices.clone();
            sorted.sort_unstable();
            sorted.dedup();
            if sorted != s.vertices {
                return Err(Error::BadInput("vertices must be sorted, unique".into()));
            }
        }
        for r in &self.restrictions {
            let (f, c) = (&self.simplices[r.face], &self.simplices[r.coface]);
            if c.dim() != f.dim() + 1
                || !f.vertices.iter().all(|v| c.vertices.contains(v))
            {
                return Err(Error::BadInput("restriction is not a codim-1 face".into()));
            }
            if f.birth > c.birth {
                return Err(Error::BadInput("face born after coface".into()));
            }
            if r.matrix.len() != c.stalk_dim
                || r.matrix.iter().any(|row| row.len() != f.stalk_dim)
            {
                return Err(Error::BadInput("restriction matrix shape".into()));
            }
        }
        // Every codim-1 face relation needs exactly one restriction map.
        for (j, c) in self.simplices.iter().enumerate() {
            if c.dim() == 0 {
                continue;
            }
            for drop in 0..c.vertices.len() {
                let face: Vec<usize> = c
                    .vertices
                    .iter()
                    .enumerate()
                    .filter(|(i, _)| *i != drop)
                    .map(|(_, v)| *v)
                    .collect();
                let count = self
                    .restrictions
                    .iter()
                    .filter(|r| r.coface == j && self.simplices[r.face].vertices == face)
                    .count();
                if count != 1 {
                    return Err(Error::BadInput(format!(
                        "face {face:?} of {:?} has {count} restrictions",
                        c.vertices
                    )));
                }
            }
        }
        Ok(())
    }

    /// Sorted distinct birth stages.
    pub fn stages(&self) -> Vec<usize> {
        let mut v: Vec<usize> = self.simplices.iter().map(|s| s.birth).collect();
        v.sort_unstable();
        v.dedup();
        v
    }

    fn present(&self, stage: usize, dim: usize) -> Vec<usize> {
        self.simplices
            .iter()
            .enumerate()
            .filter(|(_, s)| s.birth <= stage && s.dim() == dim)
            .map(|(i, _)| i)
            .collect()
    }

    fn cochain_dim(&self, stage: usize, dim: usize) -> usize {
        self.present(stage, dim)
            .iter()
            .map(|&i| self.simplices[i].stalk_dim)
            .sum()
    }

    /// Coboundary δ_dim at a stage: matrix from C^dim to C^(dim+1).
    /// Sign convention: dropping the i-th vertex contributes (−1)^i.
    pub fn coboundary(&self, stage: usize, dim: usize) -> Result<Matrix> {
        let src = self.present(stage, dim);
        let dst = self.present(stage, dim + 1);
        let (nrows, ncols) = (self.cochain_dim(stage, dim + 1), self.cochain_dim(stage, dim));
        let mut mat = vec![vec![Rational::zero(); ncols]; nrows];
        // Column offset per source simplex, row offset per target.
        let mut col_off = BTreeMap::new();
        let mut off = 0;
        for &i in &src {
            col_off.insert(i, off);
            off += self.simplices[i].stalk_dim;
        }
        let mut row_off = BTreeMap::new();
        let mut off = 0;
        for &j in &dst {
            row_off.insert(j, off);
            off += self.simplices[j].stalk_dim;
        }
        for r in &self.restrictions {
            let (f, c) = (&self.simplices[r.face], &self.simplices[r.coface]);
            if f.dim() != dim || c.birth > stage {
                continue;
            }
            // Sign: position of the dropped vertex in the coface.
            let dropped = c
                .vertices
                .iter()
                .find(|v| !f.vertices.contains(v))
                .unwrap();
            let pos = c.vertices.iter().position(|v| v == dropped).unwrap();
            let sign = if pos % 2 == 0 { 1 } else { -1 };
            let (ro, co) = (row_off[&r.coface], col_off[&r.face]);
            for i in 0..c.stalk_dim {
                for j in 0..f.stalk_dim {
                    let v = r.matrix[i][j];
                    mat[ro + i][co + j] = if sign > 0 { v } else { v.neg() };
                }
            }
        }
        Ok(mat)
    }

    /// Verify δ² = 0 at the final stage (exact). A sheaf whose restrictions
    /// do not compose consistently fails here, before any Betti number is
    /// believed.
    pub fn verify_cochain_complex(&self) -> Result<()> {
        let stage = *self.stages().last().unwrap_or(&0);
        let max_dim = self.simplices.iter().map(|s| s.dim()).max().unwrap_or(0);
        for dim in 0..max_dim {
            let d0 = self.coboundary(stage, dim)?;
            let d1 = self.coboundary(stage, dim + 1)?;
            // d1 * d0 == 0 ?
            let rows = d1.len();
            let inner = d0.len();
            let cols = if inner == 0 { 0 } else { d0[0].len() };
            for i in 0..rows {
                for j in 0..cols {
                    let mut acc = Rational::zero();
                    for k in 0..inner {
                        acc = acc.add(d1[i][k].mul(d0[k][j])?)?;
                    }
                    if !acc.is_zero() {
                        return Err(Error::NotACochainComplex);
                    }
                }
            }
        }
        Ok(())
    }

    /// Betti number b_k(stage) = dim ker δ_k − rank δ_{k−1}, exact.
    pub fn betti(&self, stage: usize, k: usize) -> Result<usize> {
        let dk = self.coboundary(stage, k)?;
        let ker = self.cochain_dim(stage, k) - mat_rank(&dk)?;
        let im = if k == 0 {
            0
        } else {
            mat_rank(&self.coboundary(stage, k - 1)?)?
        };
        Ok(ker - im)
    }

    /// Betti curve: b_k at every stage, in stage order.
    pub fn betti_curve(&self, k: usize) -> Result<Vec<(usize, usize)>> {
        self.stages()
            .into_iter()
            .map(|s| Ok((s, self.betti(s, k)?)))
            .collect()
    }

    /// Rank of the restriction map Hᵏ(F_t) → Hᵏ(F_s), t ≥ s.
    /// Computed as dim(proj(ker δ_k(t)) + im δ_{k−1}(s)) − dim im δ_{k−1}(s),
    /// where proj keeps coordinates of simplices present at stage s.
    pub fn restriction_rank(&self, t: usize, s: usize, k: usize) -> Result<usize> {
        if t < s {
            return Err(Error::BadInput("restriction needs t >= s".into()));
        }
        let src_t = self.present(t, k);
        let src_s = self.present(s, k);
        // Coordinate projection: positions in C^k(t) belonging to stage-s simplices.
        let mut keep: Vec<usize> = Vec::new();
        let mut off = 0;
        for &i in &src_t {
            let d = self.simplices[i].stalk_dim;
            if self.simplices[i].birth <= s {
                keep.extend(off..off + d);
            }
            off += d;
        }
        let dim_s = self.cochain_dim(s, k);
        debug_assert_eq!(keep.len(), dim_s);
        let dk_t = self.coboundary(t, k)?;
        let ker = kernel_basis(&dk_t, self.cochain_dim(t, k))?;
        let mut cols: Vec<Vec<Rational>> = ker
            .iter()
            .map(|v| keep.iter().map(|&i| v[i]).collect())
            .collect();
        let im_dim = if k == 0 {
            0
        } else {
            let dm = self.coboundary(s, k - 1)?;
            let r = mat_rank(&dm)?;
            // Columns of δ_{k-1}(s) span the image.
            let ncols = if dm.is_empty() { 0 } else { dm[0].len() };
            for j in 0..ncols {
                cols.push((0..dim_s).map(|i| dm[i][j]).collect());
            }
            r
        };
        let _ = src_s;
        Ok(columns_rank(&cols, dim_s)? - im_dim)
    }

    /// Barcode of Hᵏ over the filtration: inclusive stage intervals with
    /// multiplicity, via Möbius inversion of the restriction-rank invariant
    /// on the reversed module (see module docs).
    pub fn barcode(&self, k: usize) -> Result<Vec<Interval>> {
        let stages = self.stages();
        let s_count = stages.len();
        // r[i][j] for reversed indices i<=j: rank H^k(stage_{S-1-i}) -> H^k(stage_{S-1-j})
        let mut r = vec![vec![0i64; s_count]; s_count];
        for i in 0..s_count {
            for j in i..s_count {
                let t = stages[s_count - 1 - i];
                let s = stages[s_count - 1 - j];
                r[i][j] = self.restriction_rank(t, s, k)? as i64;
            }
        }
        let rank = |i: i64, j: i64| -> i64 {
            if i < 0 || j >= s_count as i64 || i > j {
                0
            } else {
                r[i as usize][j as usize]
            }
        };
        let mut out = Vec::new();
        for b in 0..s_count as i64 {
            for d in b + 1..=s_count as i64 {
                // Interval [b, d) in reversed index.
                let mu = rank(b, d - 1) - rank(b - 1, d - 1) - rank(b, d) + rank(b - 1, d);
                if mu > 0 {
                    // Reversed [b,d) = stages [S-d, S-1-b] inclusive.
                    out.push(Interval {
                        first_stage: stages[s_count - d as usize],
                        last_stage: stages[s_count - 1 - b as usize],
                        multiplicity: mu as usize,
                    });
                } else if mu < 0 {
                    return Err(Error::NotACochainComplex);
                }
            }
        }
        out.sort_by_key(|iv| (iv.first_stage, iv.last_stage));
        Ok(out)
    }
}

/// One barcode interval: a cohomology class alive at stages
/// `first_stage..=last_stage` (inclusive), with multiplicity.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Interval {
    pub first_stage: usize,
    pub last_stage: usize,
    pub multiplicity: usize,
}

#[cfg(test)]
mod tests {
    use super::*;

    fn triangle(filled: bool) -> Sheaf {
        let mut spec = vec![
            (vec![0], 0),
            (vec![1], 0),
            (vec![2], 0),
            (vec![0, 1], 1),
            (vec![1, 2], 1),
            (vec![0, 2], 1),
        ];
        if filled {
            spec.push((vec![0, 1, 2], 2));
        }
        Sheaf::constant(&spec).unwrap()
    }

    #[test]
    fn rational_arithmetic_exact() {
        let a = Rational::new(1, 3).unwrap();
        let b = Rational::new(1, 6).unwrap();
        assert_eq!(a.add(b).unwrap(), Rational::new(1, 2).unwrap());
        assert_eq!(a.mul(Rational::int(3)).unwrap(), Rational::int(1));
        assert_eq!(Rational::new(2, -4).unwrap(), Rational::new(-1, 2).unwrap());
    }

    #[test]
    fn constant_sheaf_betti_numbers() {
        let hollow = triangle(false);
        hollow.verify_cochain_complex().unwrap();
        assert_eq!(hollow.betti(0, 0).unwrap(), 3); // 3 components
        assert_eq!(hollow.betti(1, 0).unwrap(), 1);
        assert_eq!(hollow.betti(1, 1).unwrap(), 1); // the cycle
        let filled = triangle(true);
        filled.verify_cochain_complex().unwrap();
        assert_eq!(filled.betti(2, 1).unwrap(), 0);
        assert_eq!(filled.betti(2, 0).unwrap(), 1);
    }

    #[test]
    fn barcode_hollow_then_filled() {
        let filled = triangle(true);
        let bars1 = filled.barcode(1).unwrap();
        assert_eq!(
            bars1,
            vec![Interval { first_stage: 1, last_stage: 1, multiplicity: 1 }]
        );
        // H0: three components at stage 0 merge to one at stage 1:
        // one class lives [0,2], two die after stage 0.
        let bars0 = filled.barcode(0).unwrap();
        let total_at = |stage: usize| -> usize {
            bars0
                .iter()
                .filter(|iv| iv.first_stage <= stage && stage <= iv.last_stage)
                .map(|iv| iv.multiplicity)
                .sum()
        };
        assert_eq!(total_at(0), 3);
        assert_eq!(total_at(1), 1);
        assert_eq!(total_at(2), 1);
        // Barcode multiplicities reproduce the Betti curve (both degrees).
        for k in 0..2 {
            let bars = filled.barcode(k).unwrap();
            for (stage, betti) in filled.betti_curve(k).unwrap() {
                let alive: usize = bars
                    .iter()
                    .filter(|iv| iv.first_stage <= stage && stage <= iv.last_stage)
                    .map(|iv| iv.multiplicity)
                    .sum();
                assert_eq!(alive, betti, "k={k} stage={stage}");
            }
        }
    }

    #[test]
    fn twisted_sheaf_kills_cohomology() {
        // Cycle of 3 edges, stalk R, one restriction = -1 (holonomy -1):
        // global sections need x = -x, so H0 = 0; Euler characteristic then
        // forces H1 = 0 too. A float implementation might "find" a section.
        let simplices = vec![
            Simplex { vertices: vec![0], stalk_dim: 1, birth: 0 },
            Simplex { vertices: vec![1], stalk_dim: 1, birth: 0 },
            Simplex { vertices: vec![2], stalk_dim: 1, birth: 0 },
            Simplex { vertices: vec![0, 1], stalk_dim: 1, birth: 0 },
            Simplex { vertices: vec![1, 2], stalk_dim: 1, birth: 0 },
            Simplex { vertices: vec![0, 2], stalk_dim: 1, birth: 0 },
        ];
        let one = vec![vec![Rational::int(1)]];
        let neg = vec![vec![Rational::int(-1)]];
        let restrictions = vec![
            Restriction { face: 0, coface: 3, matrix: one.clone() },
            Restriction { face: 1, coface: 3, matrix: one.clone() },
            Restriction { face: 1, coface: 4, matrix: one.clone() },
            Restriction { face: 2, coface: 4, matrix: one.clone() },
            Restriction { face: 0, coface: 5, matrix: neg },
            Restriction { face: 2, coface: 5, matrix: one },
        ];
        let sheaf = Sheaf::new(simplices, restrictions).unwrap();
        sheaf.verify_cochain_complex().unwrap();
        assert_eq!(sheaf.betti(0, 0).unwrap(), 0);
        assert_eq!(sheaf.betti(0, 1).unwrap(), 0);
    }

    #[test]
    fn inconsistent_restrictions_detected() {
        // Filled triangle where one vertex->edge map disagrees with the
        // vertex->face composition: δ² ≠ 0 must be caught exactly.
        let mut sheaf = triangle(true);
        // Restriction vertex0 -> edge[0,1] scaled by 2 breaks composition
        // with edge->face [1] vs vertex0->edge[0,2]->face.
        for r in sheaf.restrictions.iter_mut() {
            if r.face == 0 && sheaf.simplices[r.coface].vertices == vec![0, 1] {
                r.matrix = vec![vec![Rational::int(2)]];
            }
        }
        assert_eq!(sheaf.verify_cochain_complex(), Err(Error::NotACochainComplex));
    }

    #[test]
    fn higher_dim_stalks_and_rational_maps() {
        // Two vertices, one edge, stalks R^2, restrictions = rotation-ish
        // rational matrices; H0 = pairs agreeing after restriction.
        let simplices = vec![
            Simplex { vertices: vec![0], stalk_dim: 2, birth: 0 },
            Simplex { vertices: vec![1], stalk_dim: 2, birth: 0 },
            Simplex { vertices: vec![0, 1], stalk_dim: 2, birth: 1 },
        ];
        let id = vec![
            vec![Rational::int(1), Rational::zero()],
            vec![Rational::zero(), Rational::int(1)],
        ];
        let third = vec![
            vec![Rational::new(1, 3).unwrap(), Rational::zero()],
            vec![Rational::zero(), Rational::new(1, 3).unwrap()],
        ];
        let sheaf = Sheaf::new(
            simplices,
            vec![
                Restriction { face: 0, coface: 2, matrix: id },
                Restriction { face: 1, coface: 2, matrix: third },
            ],
        )
        .unwrap();
        assert_eq!(sheaf.betti(0, 0).unwrap(), 4);
        assert_eq!(sheaf.betti(1, 0).unwrap(), 2);
        assert_eq!(sheaf.betti(1, 1).unwrap(), 0);
        let bars = sheaf.barcode(0).unwrap();
        let alive1: usize = bars
            .iter()
            .filter(|iv| iv.first_stage <= 1 && 1 <= iv.last_stage)
            .map(|iv| iv.multiplicity)
            .sum();
        assert_eq!(alive1, 2);
    }

    #[test]
    fn two_components_merge_barcode() {
        let sheaf = Sheaf::constant(&[(vec![0], 0), (vec![1], 0), (vec![0, 1], 1)]).unwrap();
        let bars = sheaf.barcode(0).unwrap();
        assert_eq!(
            bars,
            vec![
                Interval { first_stage: 0, last_stage: 0, multiplicity: 1 },
                Interval { first_stage: 0, last_stage: 1, multiplicity: 1 },
            ]
        );
    }
}
