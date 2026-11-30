//! The empty holes among a structure's atoms: the tetrahedral and octahedral holes of a close
//! packing, the cubes among the anions of fluorite, and the like.
//!
//! A hole is found at a vertex of the Voronoi (Dirichlet) partition of the corner atoms, the
//! atoms around it: a point with four or more corners at one distance and none closer, the
//! centre of an empty sphere among them (as ToposPro and Zeo++ find voids). Each four corners
//! near each other that bound an empty sphere give one; spheres whose centres meet are one hole
//! (an octahedral hole is the sphere of 15 such fours), its corners theirs together. A hole holds
//! its sphere's centre inside the polyhedron of its corners (a flat four holds it on a face). It
//! is empty while no other atom lies inside the polyhedron of its corners. A hole is placed at
//! the centroid of its corners, around which its shape is told: a distorted hole's sphere centre
//! lies off it, towards its longest edges.

use cgmath::{EuclideanSpace, InnerSpace, Matrix, Matrix3, Point3, SquareMatrix, Vector3};

use crate::Cell;
use crate::geometry::{Grid, copies_in_reach, lattice};

/// The largest radius a hole may have, as a share of the shortest distance between its corners:
/// a cuboctahedral hole's (1), whose radius is its edge, and the holes with less (a
/// tetrahedral hole's 0.61, an octahedral one's 0.71, a cube's 0.87). Larger empty spheres lie in the
/// gaps between molecules or layers.
pub const MAX_RADIUS_RATIO: f64 = 1.01;

/// How far apart the four corners of a sphere may be, as a multiple of the distance from the
/// first of them (by site, then lattice translation) to its nearest corner: as far as the
/// opposite corners of a cuboctahedral hole (2), the farthest of the holes [`MAX_RADIUS_RATIO`]
/// admits.
const NEIGHBOUR_REACH: f64 = 2.05;

/// Spheres whose centres are closer than this share of their radius are one hole: a distorted
/// octahedron's fours of corners bound spheres whose centres lie close together.
const MERGE_SHARE: f64 = 0.2;

/// Corners closer than this (Å) to each other are one: the atoms of a place several share.
const COINCIDING: f64 = 0.01;

/// How close (Å) a point may lie to a sphere or a face and count as on it.
const ON: f64 = 1.0e-3;

/// An empty hole among the corner atoms.
#[derive(Debug, Clone, PartialEq)]
pub struct Void {
    /// Its centre, the centroid of its corners (fractional, in `[0, 1)`).
    pub centre: Point3<f64>,
    /// The distance (Å) from its centre to its farthest corner.
    pub radius: f64,
    /// Its corners: each the index of its corner site and the lattice translation (in cells along
    /// a, b and c) from that site to it.
    pub corners: Vec<(usize, [i32; 3])>,
}

impl Void {
    /// Its corners as vectors (Å) from its centre, their sites at `corners` (fractional, in
    /// `[0, 1)` of `cell`, by the indices [`Self::corners`] names). Empty for a cell without
    /// volume.
    pub fn corner_offsets(&self, cell: &Cell, corners: &[Point3<f64>]) -> Vec<Vector3<f64>> {
        let Some(lattice) = lattice(cell) else {
            return Vec::new();
        };
        self.corners
            .iter()
            .map(|&(site, translation)| {
                lattice * (corners[site] + Vector3::from(translation.map(f64::from)) - self.centre)
            })
            .collect()
    }
}

/// The empty holes among the atoms at `corners` (fractional, in `[0, 1)` of `cell`), each once,
/// centred in the cell: holes no atom at `others` (fractional, in `[0, 1)`) lies inside. Corners
/// sharing a place are one, the first of them.
pub fn empty_voids(cell: &Cell, corners: &[Point3<f64>], others: &[Point3<f64>]) -> Vec<Void> {
    let distinct = distinct_places(cell, corners);
    let places: Vec<Point3<f64>> = distinct.iter().map(|&corner| corners[corner]).collect();
    voids_among(cell, &places, others)
        .into_iter()
        .map(|mut void| {
            for (corner, _) in &mut void.corners {
                *corner = distinct[*corner];
            }
            void
        })
        .collect()
}

/// The indices of `points` (fractional, in `[0, 1)` of `cell`) but those sharing the place of an
/// earlier one (closer than [`COINCIDING`] to a copy of it).
fn distinct_places(cell: &Cell, points: &[Point3<f64>]) -> Vec<usize> {
    let Some(lattice) = lattice(cell) else {
        return Vec::new();
    };
    let Some(copies) = copies_in_reach(cell, points, 1.0) else {
        return Vec::new();
    };
    let positions: Vec<Vector3<f64>> = copies
        .copies
        .iter()
        .map(|&(point, translation)| {
            lattice * (points[point].to_vec() + Vector3::from(translation.map(f64::from)))
        })
        .collect();
    let grid = Near::new(&positions, 1.0);
    (0..points.len())
        .filter(|&point| {
            !grid
                .within(lattice * points[point].to_vec(), COINCIDING)
                .any(|other| copies.copies[other].0 < point)
        })
        .collect()
}

/// The empty holes among the atoms at `corners`, as [`empty_voids`] finds them, no two corners
/// sharing a place.
fn voids_among(cell: &Cell, corners: &[Point3<f64>], others: &[Point3<f64>]) -> Vec<Void> {
    let Some(lattice) = lattice(cell) else {
        return Vec::new();
    };
    let Some(inverse) = lattice.invert() else {
        return Vec::new();
    };
    let Some(nearest) = nearest_distances(cell, &lattice, corners) else {
        return Vec::new();
    };
    let Some(reach) = nearest.iter().copied().reduce(f64::max) else {
        return Vec::new();
    };
    let reach = NEIGHBOUR_REACH * reach;

    let Some(copies) = copies_in_reach(cell, corners, (2.0 * reach) as f32) else {
        return Vec::new();
    };
    let positions: Vec<Vector3<f64>> = copies
        .copies
        .iter()
        .map(|&(site, translation)| {
            lattice * (corners[site].to_vec() + Vector3::from(translation.map(f64::from)))
        })
        .collect();
    let grid = Near::new(&positions, reach);

    let mut spheres = Vec::new();
    for (site, &corner) in corners.iter().enumerate() {
        let a = lattice * corner.to_vec();
        let near = NEIGHBOUR_REACH * nearest[site];
        // Each four is taken from its first corner by site, then by lattice translation, so it is
        // looked at once.
        let neighbours: Vec<usize> = grid
            .within(a, near)
            .filter(|&other| {
                let (other_site, translation) = copies.copies[other];
                other_site > site || (other_site == site && translation > [0, 0, 0])
            })
            .filter(|&other| (positions[other] - a).magnitude() > COINCIDING)
            .collect();

        for (x, &b) in neighbours.iter().enumerate() {
            for (y, &c) in neighbours.iter().enumerate().skip(x + 1) {
                if (positions[b] - positions[c]).magnitude() > near {
                    continue;
                }
                for &d in &neighbours[y + 1..] {
                    if (positions[b] - positions[d]).magnitude() > near
                        || (positions[c] - positions[d]).magnitude() > near
                    {
                        continue;
                    }
                    let four = [a, positions[b], positions[c], positions[d]];
                    let Some((centre, radius)) = circumsphere(four) else {
                        continue;
                    };
                    let shortest = shortest_edge(&four);
                    if radius > MAX_RADIUS_RATIO * shortest || radius > reach {
                        continue;
                    }
                    let empty = grid
                        .within(centre, radius - ON)
                        .all(|other| (positions[other] - centre).magnitude() >= radius - ON);
                    if empty {
                        let mut on_sphere: Vec<(usize, [i32; 3])> = grid
                            .within(centre, radius + ON)
                            .map(|other| copies.copies[other])
                            .collect();
                        on_sphere.sort();
                        spheres.push(Sphere::centred_in_cell(&inverse, centre, radius, on_sphere));
                    }
                }
            }
        }
    }

    let merged = merge(&lattice, spheres);
    let Some(other_copies) = copies_in_reach(cell, others, reach as f32) else {
        return Vec::new();
    };
    let other_positions: Vec<Vector3<f64>> = other_copies
        .copies
        .iter()
        .map(|&(site, translation)| {
            lattice * (others[site].to_vec() + Vector3::from(translation.map(f64::from)))
        })
        .collect();
    let other_grid = Near::new(&other_positions, reach);

    merged
        .into_iter()
        .filter_map(|sphere| {
            let corner_positions: Vec<Vector3<f64>> = sphere
                .corners
                .iter()
                .map(|&(site, translation)| {
                    lattice * (corners[site].to_vec() + Vector3::from(translation.map(f64::from)))
                })
                .collect();
            let farthest = |from: Vector3<f64>| {
                corner_positions
                    .iter()
                    .map(|corner| (corner - from).magnitude())
                    .fold(0.0, f64::max)
            };
            let sphere_centre = lattice * sphere.centre.to_vec();
            if farthest(sphere_centre) > MAX_RADIUS_RATIO * shortest_edge(&corner_positions) {
                return None;
            }
            let faces = hull_faces(&corner_positions);
            if !inside(&faces, sphere_centre) {
                return None;
            }

            let centroid =
                corner_positions.iter().sum::<Vector3<f64>>() / corner_positions.len() as f64;
            let radius = farthest(centroid);
            let occupied = other_grid
                .within(centroid, radius)
                .any(|other| inside(&faces, other_positions[other]));
            if occupied {
                return None;
            }
            let hole = Sphere::centred_in_cell(&inverse, centroid, radius, sphere.corners);
            Some(Void {
                centre: hole.centre,
                radius,
                corners: hole.corners,
            })
        })
        .collect()
}

/// The distance (Å) from each of the sites at `fractional` to the nearest other corner of the
/// periodic structure. `None` without any.
fn nearest_distances(
    cell: &Cell,
    lattice: &Matrix3<f64>,
    fractional: &[Point3<f64>],
) -> Option<Vec<f64>> {
    if fractional.is_empty() {
        return None;
    }
    // The longest edge of the cell reaches a copy of every site; the search starts at twice the
    // spacing the sites would have spread evenly, and widens until every site has a neighbour.
    let longest = [0, 1, 2]
        .map(|axis| lattice[axis].magnitude())
        .into_iter()
        .fold(0.0, f64::max);
    let spacing = (lattice.determinant().abs() / fractional.len() as f64).cbrt();
    let mut cutoff = (2.0 * spacing).min(longest);
    loop {
        let copies = copies_in_reach(cell, fractional, cutoff as f32)?;
        let positions: Vec<Vector3<f64>> = copies
            .copies
            .iter()
            .map(|&(site, translation)| {
                lattice * (fractional[site].to_vec() + Vector3::from(translation.map(f64::from)))
            })
            .collect();
        let grid = Near::new(&positions, cutoff);
        let distances: Vec<f64> = fractional
            .iter()
            .enumerate()
            .map(|(site, point)| {
                let position = lattice * point.to_vec();
                grid.within(position, cutoff)
                    .filter(|&other| copies.copies[other] != (site, [0, 0, 0]))
                    .map(|other| (positions[other] - position).magnitude())
                    .fold(f64::INFINITY, f64::min)
            })
            .collect();
        if distances.iter().all(|distance| distance.is_finite()) {
            return Some(distances);
        }
        if cutoff >= longest {
            return None;
        }
        cutoff = (2.0 * cutoff).min(longest);
    }
}

/// The centre and radius of the sphere through the four points `four`. `None` where they lie in
/// one plane.
fn circumsphere(four: [Vector3<f64>; 4]) -> Option<(Vector3<f64>, f64)> {
    let [a, b, c, d] = four;
    let rows = [b - a, c - a, d - a];
    let matrix = Matrix3::from_cols(rows[0], rows[1], rows[2]).transpose();
    let scale = rows.iter().map(|row| row.magnitude2()).fold(0.0, f64::max);
    if matrix.determinant().abs() < 1.0e-6 * scale.powf(1.5) {
        return None;
    }
    let right = Vector3::from(rows.map(|row| row.magnitude2() / 2.0));
    let offset = matrix.invert()? * right;
    Some((a + offset, offset.magnitude()))
}

/// The shortest distance between two of `points`.
fn shortest_edge(points: &[Vector3<f64>]) -> f64 {
    let mut shortest = f64::INFINITY;
    for (index, a) in points.iter().enumerate() {
        for b in &points[index + 1..] {
            shortest = shortest.min((a - b).magnitude());
        }
    }
    shortest
}

/// The faces of the convex hull of `points`, each a point on it and its outward normal: every
/// plane through three of them with all of them on one side.
fn hull_faces(points: &[Vector3<f64>]) -> Vec<(Vector3<f64>, Vector3<f64>)> {
    let mut faces = Vec::new();
    for (i, &a) in points.iter().enumerate() {
        for (j, &b) in points.iter().enumerate().skip(i + 1) {
            for &c in &points[j + 1..] {
                let normal = (b - a).cross(c - a);
                if normal.magnitude() < ON {
                    continue;
                }
                let normal = normal.normalize();
                let sides = points.iter().map(|&point| (point - a).dot(normal));
                let (below, above) = sides.fold((false, false), |(below, above), side| {
                    (below || side < -ON, above || side > ON)
                });
                match (below, above) {
                    (true, false) => faces.push((a, normal)),
                    (false, true) => faces.push((a, -normal)),
                    _ => {}
                }
            }
        }
    }
    faces
}

/// Whether `point` lies inside the convex hull of the faces `faces` (see [`hull_faces`]), off
/// its faces.
fn inside(faces: &[(Vector3<f64>, Vector3<f64>)], point: Vector3<f64>) -> bool {
    !faces.is_empty()
        && faces
            .iter()
            .all(|&(on_face, outward)| (point - on_face).dot(outward) < -ON)
}

/// An empty sphere among the corners, its centre moved into the cell.
struct Sphere {
    /// Its centre (fractional, in `[0, 1)`).
    centre: Point3<f64>,
    /// Its radius (Å).
    radius: f64,
    /// The corners on it, sorted, each its site and lattice translation.
    corners: Vec<(usize, [i32; 3])>,
}

impl Sphere {
    /// The sphere of `radius` around `centre` (Cartesian), through `corners`, moved by a lattice
    /// translation so that its centre lies in the cell.
    fn centred_in_cell(
        inverse: &Matrix3<f64>,
        centre: Vector3<f64>,
        radius: f64,
        corners: Vec<(usize, [i32; 3])>,
    ) -> Self {
        let fractional = inverse * centre;
        let shift = fractional.map(|coordinate| coordinate.floor());
        let mut centre = fractional - shift;
        // A coordinate just below a whole number rounds to it.
        for axis in 0..3 {
            if centre[axis] >= 1.0 - 1.0e-9 {
                centre[axis] = 0.0;
            }
        }
        let shift = (fractional - centre).map(|coordinate| coordinate.round() as i32);
        Self {
            centre: Point3::from_vec(centre),
            radius,
            corners: corners
                .into_iter()
                .map(|(site, [a, b, c])| (site, [a - shift.x, b - shift.y, c - shift.z]))
                .collect(),
        }
    }
}

/// `spheres` with those whose centres meet as one: the first's centre and the corners of all.
fn merge(lattice: &Matrix3<f64>, spheres: Vec<Sphere>) -> Vec<Sphere> {
    let mut merged: Vec<Sphere> = Vec::new();
    for sphere in spheres {
        let centre = lattice * sphere.centre.to_vec();
        let close = merged.iter_mut().find_map(|kept| {
            let kept_centre = lattice * kept.centre.to_vec();
            nearest_image(lattice, kept_centre, centre)
                .filter(|&(distance, _)| distance < MERGE_SHARE * kept.radius.min(sphere.radius))
                .map(|(_, shift)| (kept, shift))
        });
        match close {
            Some((kept, shift)) => {
                for (site, [a, b, c]) in sphere.corners {
                    let corner = (site, [a + shift[0], b + shift[1], c + shift[2]]);
                    if let Err(at) = kept.corners.binary_search(&corner) {
                        kept.corners.insert(at, corner);
                    }
                }
            }
            None => merged.push(sphere),
        }
    }
    merged
}

/// The distance (Å) from `to` to the nearest lattice translate of `from`, and that translation
/// (in cells), among those to the neighbouring cells.
fn nearest_image(
    lattice: &Matrix3<f64>,
    to: Vector3<f64>,
    from: Vector3<f64>,
) -> Option<(f64, [i32; 3])> {
    let mut nearest: Option<(f64, [i32; 3])> = None;
    for a in -1..=1 {
        for b in -1..=1 {
            for c in -1..=1 {
                let shift = [a, b, c];
                let image = from + lattice * Vector3::from(shift.map(f64::from));
                let distance = (image - to).magnitude();
                if nearest.is_none_or(|(best, _)| distance < best) {
                    nearest = Some((distance, shift));
                }
            }
        }
    }
    nearest
}

/// Positions in a [`Grid`], to find those within a distance of a point.
struct Near<'a> {
    /// The positions.
    positions: &'a [Vector3<f64>],
    /// The positions sorted into cells.
    grid: Grid,
}

impl<'a> Near<'a> {
    /// `positions` sorted into cells of `edge` (Å).
    fn new(positions: &'a [Vector3<f64>], edge: f64) -> Self {
        let grid = Grid::new(positions.iter().map(|&position| position.into()), edge);
        Self { positions, grid }
    }

    /// The indices of the positions at most `distance` (Å) from `point`.
    fn within(&self, point: Vector3<f64>, distance: f64) -> impl Iterator<Item = usize> + '_ {
        self.grid
            .near(point.into(), distance)
            .filter(move |&index| (self.positions[index] - point).magnitude() <= distance)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A cubic cell with the edge `a` (Å).
    fn cubic(a: f64) -> Cell {
        let mut cell = Cell::default();
        (cell.a, cell.b, cell.c) = (a.into(), a.into(), a.into());
        (cell.alpha, cell.beta, cell.gamma) = (90.0.into(), 90.0.into(), 90.0.into());
        cell
    }

    /// Writes for each CIF in the file `$VOIDS_SAMPLE` (one path per line) a row of `$VOIDS_OUT`:
    /// its cell atoms, its anions (the corners, charges guessed where the CIF states none) and
    /// the time (ms) finding the empty holes among
    /// them took, and per hole its number of corners, its shape (`-` for none known) and its
    /// radius over its shortest edge and the distance from its centre to its nearest face over its
    /// radius.
    #[test]
    #[cfg(feature = "cif")]
    #[ignore = "needs CIFs to read: VOIDS_SAMPLE, VOIDS_OUT"]
    fn voids_on_cifs() {
        use std::io::Write;

        use crate::cell_atoms::cell_atoms;
        use crate::shapes::{MAX_SHAPE_ERROR, classify};
        use crate::type_symbol::Charge;

        let sample = std::env::var("VOIDS_SAMPLE").expect("names the CIFs");
        let out = std::env::var("VOIDS_OUT").expect("names the CSV to write");
        let paths = std::fs::read_to_string(sample).unwrap();
        let mut out = std::io::BufWriter::new(std::fs::File::create(out).unwrap());
        writeln!(out, "path,atoms,corners,ms,corners_shape_ratio").unwrap();

        for path in paths.lines().map(str::trim).filter(|line| !line.is_empty()) {
            let Some((_, phase)) = std::fs::read(path)
                .ok()
                .and_then(|bytes| crate::cif_phase::try_phase_from_cif_bytes(&bytes))
            else {
                writeln!(out, "{path},,,,unreadable").unwrap();
                continue;
            };
            let phase = crate::oxidation::with_guessed_oxidation_states(&phase).into_owned();
            let atoms = cell_atoms(&phase);
            let (corners, others): (Vec<_>, Vec<_>) = atoms.iter().partition(|atom| {
                Charge::of(&phase.atoms[atom.site].type_) == Some(Charge::Negative)
            });
            let corner_points: Vec<Point3<f64>> =
                corners.iter().map(|atom| atom.fractional).collect();
            let other_points: Vec<Point3<f64>> =
                others.iter().map(|atom| atom.fractional).collect();

            let start = std::time::Instant::now();
            let voids = empty_voids(&phase.cell, &corner_points, &other_points);
            let ms = start.elapsed().as_secs_f64() * 1000.0;

            let holes: Vec<String> = voids
                .iter()
                .map(|void| {
                    let offsets = void.corner_offsets(&phase.cell, &corner_points);
                    let shape = classify(
                        &offsets
                            .iter()
                            .map(|offset| offset.cast().unwrap())
                            .collect::<Vec<_>>(),
                        MAX_SHAPE_ERROR,
                    )
                    .map_or("-".to_string(), |found| format!("{:?}", found.shape));
                    let ratio = void.radius / shortest_edge(&offsets);
                    let depth = hull_faces(&offsets)
                        .iter()
                        .map(|&(on_face, outward)| on_face.dot(outward))
                        .fold(f64::INFINITY, f64::min)
                        / void.radius;
                    format!("{}:{shape}:{ratio:.3}:{depth:.3}", void.corners.len())
                })
                .collect();
            writeln!(
                out,
                "{path},{},{},{ms:.1},{}",
                atoms.len(),
                corners.len(),
                holes.join(" ")
            )
            .unwrap();
            out.flush().unwrap();
        }
    }

    fn points(coordinates: &[[f64; 3]]) -> Vec<Point3<f64>> {
        coordinates
            .iter()
            .map(|&[x, y, z]| Point3::new(x, y, z))
            .collect()
    }

    /// A face-centred cubic packing's four atoms of a cell.
    const FCC: [[f64; 3]; 4] = [
        [0.0, 0.0, 0.0],
        [0.5, 0.5, 0.0],
        [0.5, 0.0, 0.5],
        [0.0, 0.5, 0.5],
    ];

    /// The holes' numbers of corners, sorted.
    fn corner_counts(voids: &[Void]) -> Vec<usize> {
        let mut counts: Vec<usize> = voids.iter().map(|void| void.corners.len()).collect();
        counts.sort();
        counts
    }

    #[test]
    fn a_close_packing_has_eight_tetrahedral_and_four_octahedral_holes_per_cell() {
        let voids = empty_voids(&cubic(5.41), &points(&FCC), &[]);

        assert_eq!(corner_counts(&voids), [vec![4; 8], vec![6; 4]].concat());
        for void in &voids {
            let expected = if void.corners.len() == 4 {
                5.41 * 3.0_f64.sqrt() / 4.0
            } else {
                5.41 / 2.0
            };
            assert!((void.radius - expected).abs() < 1.0e-6, "{void:?}");
        }
    }

    #[test]
    fn sphalerite_leaves_half_its_tetrahedral_holes_and_all_octahedral_ones_empty() {
        let zinc = points(&[
            [0.25, 0.25, 0.25],
            [0.75, 0.75, 0.25],
            [0.75, 0.25, 0.75],
            [0.25, 0.75, 0.75],
        ]);
        let voids = empty_voids(&cubic(5.41), &points(&FCC), &zinc);

        assert_eq!(corner_counts(&voids), [vec![4; 4], vec![6; 4]].concat());
        // The zincs' holes have an even number of coordinates at 3/4, the empty ones an odd.
        for void in voids.iter().filter(|void| void.corners.len() == 4) {
            let at_three_quarters = [void.centre.x, void.centre.y, void.centre.z]
                .iter()
                .filter(|&&coordinate| (coordinate - 0.75).abs() < 1.0e-6)
                .count();
            assert_eq!(at_three_quarters % 2, 1, "{void:?}");
        }
    }

    #[test]
    fn rock_salt_leaves_its_tetrahedral_holes_empty() {
        let sodium = points(&[
            [0.5, 0.5, 0.5],
            [0.0, 0.0, 0.5],
            [0.0, 0.5, 0.0],
            [0.5, 0.0, 0.0],
        ]);
        let voids = empty_voids(&cubic(5.64), &points(&FCC), &sodium);

        assert_eq!(corner_counts(&voids), vec![4; 8]);
    }

    #[test]
    fn fluorite_leaves_every_other_cube_of_its_anions_empty() {
        // The fluorides fill every tetrahedral hole of the calcium packing: a simple cubic
        // packing of half the edge, every other cube of which a calcium centres.
        let fluorine: Vec<[f64; 3]> = [0.25, 0.75]
            .iter()
            .flat_map(|&x| [0.25, 0.75].map(|y| (x, y)))
            .flat_map(|(x, y)| [0.25, 0.75].map(|z| [x, y, z]))
            .collect();
        let voids = empty_voids(&cubic(5.46), &points(&fluorine), &points(&FCC));

        assert_eq!(corner_counts(&voids), vec![8; 4]);
        for void in &voids {
            assert!((void.radius - 5.46 * 3.0_f64.sqrt() / 4.0).abs() < 1.0e-6);
        }
    }

    #[test]
    fn corners_sharing_a_place_are_one() {
        let shared: Vec<[f64; 3]> = FCC.iter().flat_map(|&corner| [corner, corner]).collect();
        let voids = empty_voids(&cubic(5.41), &points(&shared), &[]);

        assert_eq!(corner_counts(&voids), [vec![4; 8], vec![6; 4]].concat());
        assert!(
            voids
                .iter()
                .flat_map(|void| &void.corners)
                .all(|&(corner, _)| corner % 2 == 0)
        );
    }

    #[test]
    fn rhenium_trioxide_leaves_its_cuboctahedral_hole_empty() {
        let oxygen = points(&[[0.5, 0.0, 0.0], [0.0, 0.5, 0.0], [0.0, 0.0, 0.5]]);
        let rhenium = points(&[[0.0, 0.0, 0.0]]);
        let voids = empty_voids(&cubic(3.75), &oxygen, &rhenium);

        assert_eq!(corner_counts(&voids), vec![12]);
        let centre = voids[0].centre;
        assert!(
            (centre - Point3::new(0.5, 0.5, 0.5)).magnitude() < 1.0e-6,
            "{centre:?}"
        );
    }

    #[test]
    fn a_holes_corners_lie_around_its_centre() {
        let fcc = points(&FCC);
        for void in empty_voids(&cubic(5.41), &fcc, &[]) {
            for offset in void.corner_offsets(&cubic(5.41), &fcc) {
                assert!(
                    (offset.magnitude() - void.radius).abs() < 1.0e-6,
                    "{void:?}"
                );
            }
        }
    }
}
