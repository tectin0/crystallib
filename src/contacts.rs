//! Interactions between atoms the bond rule doesn't bond: hydrogen bonds and short contacts.
//!
//! Both are found geometrically, as Mercury finds them: atoms closer than the sum of their van
//! der Waals radii (crystallib's `VAN_DER_WAALS_RADII`) plus a tolerance (see [`Tolerances`])
//! that aren't bonded and are more than [`FEWEST_BONDS_APART`] bonds apart. A hydrogen bond is
//! such a contact from a hydrogen bonded to a donor to an acceptor, at a donor–H···acceptor
//! angle of at least [`SMALLEST_ANGLE`].
//!
//! Where a structure doesn't place all its hydrogens (see [`hydrogens_unplaced`]), as most
//! determined by X-rays don't, a donor without a hydrogen of its own is told by the bond valence
//! its other bonds leave it short of its charge, each hydrogen giving it [`HYDROGEN_VALENCE`],
//! and its hydrogen bonds go to the nearest acceptors within van der Waals reach of it, one for
//! each hydrogen (see [`ContactKind::UnplacedHydrogenBond`]).
//!
//! A short contact (van der Waals or dipole–dipole) is any other such contact between two
//! non-metals of different fragments (molecules, layers, chains: atoms not joined by bonds).
//! Within a framework, the oxygens of neighbouring polyhedra come closer than their van der
//! Waals radii allow, and the radii of metals are large enough to put most cations of an ionic
//! structure within them; neither is a contact.
//!
//! Two atoms are in contact only where they must at times be present together, their places'
//! occupancies (by any atom) adding to more than 1 (see [`crate::occupancy::together`]): the
//! orientations of a disordered molecule (each copy on sites a fraction occupied) touch none of
//! the others. A disorder group (see [`crate::disorder`]) tells which atoms are present together
//! only within one piece of the structure, while neighbouring pieces take their configurations
//! independently, so it tells nothing of contacts between pieces.

use crate::{ELECTRONEGATIVITIES, VAN_DER_WAALS_RADII};
use cgmath::{InnerSpace, vec3};
use std::collections::{HashMap, HashSet};

use crate::bonding::{BondAtom, bond_valence};
use crate::elements::{anion_state, element_of, is_metal};
use crate::type_symbol::state_of;

/// The elements a hydrogen bonded to one of them gives a hydrogen bond from.
pub const DONORS: [&str; 4] = ["N", "O", "F", "S"];

/// The donors whose hydrogens are found where a structure doesn't place them (see
/// [`ContactKind::UnplacedHydrogenBond`]). A shortfall of bond valence doesn't tell fluorine's
/// and sulfur's hydrogens: most fluorines and sulfurs short of their charge carry none.
pub const UNPLACED_DONORS: [&str; 2] = ["N", "O"];

/// The elements a hydrogen bond goes to, each with its valence electrons. An acceptor needs a
/// lone pair (IUPAC, Pure Appl. Chem. 83, 1637, 2011): its valence electrons less its oxidation
/// state are at least two. The centre of an oxyanion (S⁶⁺ in sulfate, N⁵⁺ in nitrate, Cl⁷⁺ in
/// perchlorate) has none and accepts no hydrogen bond, its oxygens do; N⁻ in hydroxylamine or
/// an oxime has one. An atom whose type symbol names no oxidation state counts as having none
/// where it is bonded to a more electronegative atom.
pub const ACCEPTORS: [(&str, f64); 7] = [
    ("N", 5.0),
    ("O", 6.0),
    ("F", 7.0),
    ("S", 6.0),
    ("Cl", 7.0),
    ("Br", 7.0),
    ("I", 7.0),
];

/// The smallest donor–H···acceptor angle (degrees) of a hydrogen bond.
pub const SMALLEST_ANGLE: f32 = 120.0;

/// The most bonds two atoms may be apart and still never be in contact: atoms of one octahedron
/// (two bonds apart through its centre) or of one small group stay out.
pub const FEWEST_BONDS_APART: usize = 3;

/// The bond valence (v.u.) a hydrogen gives the donor it is bonded to: about 0.8 of its 1, the
/// rest going to its acceptor (Brown, The Chemical Bond in Inorganic Chemistry, 2002).
pub const HYDROGEN_VALENCE: f32 = 0.8;

/// The least bond valence (v.u.) a N or O must be short of its charge, from its bonds to atoms
/// other than hydrogen, to be a donor whose hydrogens aren't placed: an oxygen without a hydrogen
/// is typically about 0.1 v.u. short, one with a hydrogen about 0.9 and one with two about 1.6,
/// so 0.6 lies between none and one.
pub const UNPLACED_DONOR_DEFICIT: f32 = 0.6;

/// The least share of the hydrogens a phase's formula states that its sites must place for its
/// hydrogens to count as placed (see [`hydrogens_unplaced`]): a little below all of them, for
/// formulas and occupancies rounded when written.
pub const PLACED_SHARE: f64 = 0.95;

/// What kind of interaction a contact is. More kinds may join it without a breaking release.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum ContactKind {
    /// From a hydrogen bonded to a donor to an acceptor.
    HydrogenBond,
    /// From a donor whose hydrogens the structure doesn't place to an acceptor its hydrogen
    /// would bond to: a guess from the donor's shortfall of bond valence and the acceptors
    /// nearest to it, which misses some of the hydrogen bonds placed hydrogens would give and
    /// adds some they wouldn't.
    UnplacedHydrogenBond,
    /// Any other contact closer than the van der Waals radii allow.
    Short,
}

/// How far past the sum of two atoms' van der Waals radii (Å) each kind of contact reaches, as
/// Mercury's "sum of vdW radii plus": a positive tolerance takes in contacts just beyond the
/// radii (molybdenite's S···S between layers, 3.63 Å against 3.60 Å), a negative one keeps only
/// the closest. The tolerances of more kinds may join it without a breaking release, so it is
/// built from [`Tolerances::default`] outside the crate.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
#[non_exhaustive]
pub struct Tolerances {
    /// For hydrogen bonds, between the hydrogen and its acceptor, or the donor and its acceptor
    /// where the hydrogen isn't placed.
    pub hydrogen_bond: f32,
    /// For short contacts.
    pub short: f32,
}

/// Whether `phase`'s formula states hydrogens its sites don't place: its cell holds fewer than
/// [`PLACED_SHARE`] of the formula's hydrogens times the formula units, or none where the number
/// of formula units isn't stated.
pub fn hydrogens_unplaced(phase: &crate::Phase) -> bool {
    let stated: f64 = phase
        .formula
        .iter()
        .filter(|(element, _)| element == "H")
        .map(|(_, count)| count)
        .sum();
    if stated <= 0.0 {
        return false;
    }

    let placed: f64 = crate::cell_atoms::cell_atoms(phase)
        .iter()
        .map(|atom| &phase.atoms[atom.site])
        .filter(|atom| element_of(&atom.type_) == "H")
        .map(|atom| atom.occupancy.value)
        .sum();
    match phase.formula_units {
        Some(units) => placed < PLACED_SHARE * stated * units,
        None => placed == 0.0,
    }
}

/// Two atoms in contact. More of what is known of a contact may join it without a breaking
/// release.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub struct Contact {
    /// The two atoms (indices into the atoms given): for a hydrogen bond, the hydrogen first;
    /// for an unplaced one, the donor first.
    pub atoms: (usize, usize),
    /// Their distance (Å).
    pub distance: f32,
    /// What kind of contact it is.
    pub kind: ContactKind,
}

/// The contacts within `tolerances` between the first `inner` of the atoms at `positions`
/// (Cartesian, Å) whose `bonds` (index pairs with their lengths, each listed once) the bond rule
/// found in any of their configurations (see
/// [`crate::bonding::BondRule::bonds_of_any_configuration`]). The atoms past
/// `inner` only join others into fragments and count towards how many bonds apart they are, so
/// that atoms joined through atoms past them aren't taken for separate fragments; they should
/// surround the first `inner` by at least one cell. `hydrogens_unplaced` tells whether the
/// structure leaves hydrogens out (see [`hydrogens_unplaced`]), so that its donors without one
/// get [`ContactKind::UnplacedHydrogenBond`]s.
pub fn contacts(
    positions: &[[f32; 3]],
    atoms: &[BondAtom],
    bonds: &[(usize, usize, f32)],
    inner: usize,
    tolerances: Tolerances,
    hydrogens_unplaced: bool,
) -> Vec<Contact> {
    let elements: Vec<String> = atoms
        .iter()
        .map(|atom| element_of(atom.type_symbol))
        .collect();
    let radii: Vec<f32> = elements
        .iter()
        .map(|element| *VAN_DER_WAALS_RADII.get(element))
        .collect();

    let mut neighbours: Vec<Vec<usize>> = vec![Vec::new(); atoms.len()];
    for &(i, j, _) in bonds {
        neighbours[i].push(j);
        neighbours[j].push(i);
    }

    let position = |atom: usize| {
        let [x, y, z] = positions[atom];
        vec3(x, y, z)
    };
    let largest = radii.iter().copied().fold(0.0, f32::max);
    let inner = inner.min(positions.len());
    let touching = |i: usize, j: usize, distance: f32, tolerance: f32| {
        distance < radii[i] + radii[j] + tolerance
            && crate::occupancy::together(atoms[i].place_occupancy, atoms[j].place_occupancy)
    };
    let close: Vec<(usize, usize, f32)> =
        crate::geometry::pairs_within(&positions[..inner], 2.0 * largest + tolerances.short)
            .into_iter()
            .filter(|&(i, j, distance)| touching(i, j, distance, tolerances.short))
            .collect();

    // Hydrogen bonds first, among all the atoms given: they join their atoms as bonds do, so that
    // a donor and its acceptor, or the hydrogens around them, aren't short contacts besides, also
    // where the hydrogen lies past the first `inner`.
    let largest_acceptor = ACCEPTORS
        .iter()
        .map(|(element, _)| *VAN_DER_WAALS_RADII.get(element))
        .fold(0.0, f32::max);
    let hydrogen_reach =
        *VAN_DER_WAALS_RADII.get("H") + largest_acceptor + tolerances.hydrogen_bond;
    let candidates = crate::geometry::pairs_within(positions, hydrogen_reach)
        .into_iter()
        .filter(|&(i, j, distance)| {
            (elements[i] == "H" || elements[j] == "H")
                && touching(i, j, distance, tolerances.hydrogen_bond)
        });

    let mut found = Vec::new();
    let electronegativity = |atom: usize| ELECTRONEGATIVITIES.get(&elements[atom]);
    let accepts = |atom: usize| {
        let Some(&(_, valence_electrons)) = ACCEPTORS
            .iter()
            .find(|(element, _)| *element == elements[atom])
        else {
            return false;
        };
        match state_of(atoms[atom].type_symbol) {
            Some(state) => valence_electrons - state >= 2.0,
            None => !neighbours[atom]
                .iter()
                .any(|&other| electronegativity(other) > electronegativity(atom)),
        }
    };

    let mut joined = neighbours.clone();
    for (i, j, distance) in candidates {
        let hydrogen_bond = [(i, j), (j, i)].into_iter().find(|&(hydrogen, acceptor)| {
            elements[hydrogen] == "H"
                && accepts(acceptor)
                && !within(&neighbours, hydrogen, FEWEST_BONDS_APART).contains(&acceptor)
                && neighbours[hydrogen].iter().any(|&donor| {
                    DONORS.contains(&elements[donor].as_str()) && {
                        let to_donor = position(donor) - position(hydrogen);
                        let to_acceptor = position(acceptor) - position(hydrogen);
                        to_donor.angle(to_acceptor).0.to_degrees() >= SMALLEST_ANGLE
                    }
                })
        });
        if let Some(atoms) = hydrogen_bond {
            joined[i].push(j);
            joined[j].push(i);
            if i < inner && j < inner {
                found.push(Contact {
                    atoms,
                    distance,
                    kind: ContactKind::HydrogenBond,
                });
            }
        }
    }

    if hydrogens_unplaced {
        let largest_donor = UNPLACED_DONORS
            .iter()
            .map(|element| *VAN_DER_WAALS_RADII.get(element))
            .fold(0.0, f32::max);
        let reach = largest_donor + largest_acceptor + tolerances.hydrogen_bond;
        let mut by_donor: HashMap<usize, Vec<(usize, f32)>> = HashMap::default();
        for (i, j, distance) in crate::geometry::pairs_within(positions, reach) {
            if touching(i, j, distance, tolerances.hydrogen_bond) {
                by_donor.entry(i).or_default().push((j, distance));
                by_donor.entry(j).or_default().push((i, distance));
            }
        }

        // Each donor chooses among the atoms bonds and placed hydrogens join it to, so that an
        // acceptor one donor takes stays open to the donors next to it.
        let mut chosen: Vec<(usize, usize, f32)> = Vec::new();
        let mut donors: Vec<usize> = by_donor.keys().copied().collect();
        donors.sort_unstable();
        for donor in donors {
            let Some(hydrogens) =
                unplaced_hydrogens(donor, atoms, &elements, &neighbours, positions)
            else {
                continue;
            };
            let bonds_apart = within(&joined, donor, FEWEST_BONDS_APART);
            let mut candidates: Vec<(usize, f32)> = by_donor[&donor]
                .iter()
                .copied()
                .filter(|&(acceptor, _)| {
                    elements[acceptor] != "H"
                        && accepts(acceptor)
                        && !bonds_apart.contains(&acceptor)
                })
                .collect();
            candidates.sort_by(|a, b| a.1.total_cmp(&b.1));
            chosen.extend(
                candidates
                    .iter()
                    .take(hydrogens)
                    .map(|&(acceptor, distance)| (donor, acceptor, distance)),
            );
        }

        let mut pairs: HashSet<(usize, usize)> = HashSet::default();
        for (donor, acceptor, distance) in chosen {
            if !pairs.insert((donor.min(acceptor), donor.max(acceptor))) {
                continue;
            }
            joined[donor].push(acceptor);
            joined[acceptor].push(donor);
            if donor < inner && acceptor < inner {
                found.push(Contact {
                    atoms: (donor, acceptor),
                    distance,
                    kind: ContactKind::UnplacedHydrogenBond,
                });
            }
        }
    }

    let fragment = fragments(&neighbours);
    let mut near: HashMap<usize, HashSet<usize>> = HashMap::default();
    for &(i, j, distance) in &close {
        if fragment[i] == fragment[j] || is_metal(&elements[i]) || is_metal(&elements[j]) {
            continue;
        }
        let bonds_apart = near
            .entry(i)
            .or_insert_with(|| within(&joined, i, FEWEST_BONDS_APART));
        if !bonds_apart.contains(&j) {
            found.push(Contact {
                atoms: (i, j),
                distance,
                kind: ContactKind::Short,
            });
        }
    }
    found
}

/// How many hydrogens `donor` (an index into `atoms`) carries that its structure doesn't place:
/// its shortfall of bond valence in [`HYDROGEN_VALENCE`]s, at least one. `None` unless it is
/// one of the [`UNPLACED_DONORS`] with a negative charge (its element's as an anion where its
/// type symbol states none), has no hydrogen bonded to it, has a bond valence for every bond it
/// has, and these leave it at least [`UNPLACED_DONOR_DEFICIT`] short of its charge. The bonds of
/// every configuration count fully, so a donor among alternative positions of its neighbours
/// counts as more bonded than it is, and is less often taken for one.
fn unplaced_hydrogens(
    donor: usize,
    atoms: &[BondAtom],
    elements: &[String],
    neighbours: &[Vec<usize>],
    positions: &[[f32; 3]],
) -> Option<usize> {
    if !UNPLACED_DONORS.contains(&elements[donor].as_str()) {
        return None;
    }
    let state = match state_of(atoms[donor].type_symbol) {
        Some(state) => state,
        None => f64::from(anion_state(&elements[donor])?),
    };
    if state >= 0.0 {
        return None;
    }
    let charge = -state as f32;

    let mut valence = 0.0;
    for &other in &neighbours[donor] {
        if elements[other] == "H" {
            return None;
        }
        let [x, y, z] = positions[donor];
        let [u, v, w] = positions[other];
        let distance = vec3(x - u, y - v, z - w).magnitude();
        valence += bond_valence(atoms[donor].type_symbol, atoms[other].type_symbol, distance)?;
    }

    let deficit = charge - valence;
    (deficit >= UNPLACED_DONOR_DEFICIT)
        .then(|| ((deficit / HYDROGEN_VALENCE).round() as usize).max(1))
}

/// Each atom's fragment: the same number for atoms joined by a path along `neighbours`.
fn fragments(neighbours: &[Vec<usize>]) -> Vec<usize> {
    let mut fragment = vec![usize::MAX; neighbours.len()];
    for start in 0..neighbours.len() {
        if fragment[start] != usize::MAX {
            continue;
        }
        fragment[start] = start;
        let mut stack = vec![start];
        while let Some(atom) = stack.pop() {
            for &next in &neighbours[atom] {
                if fragment[next] == usize::MAX {
                    fragment[next] = start;
                    stack.push(next);
                }
            }
        }
    }
    fragment
}

/// The atoms at most `most` bonds from `atom` along `neighbours`, `atom` included.
fn within(neighbours: &[Vec<usize>], atom: usize, most: usize) -> HashSet<usize> {
    let mut reached: HashSet<usize> = HashSet::default();
    reached.insert(atom);
    let mut frontier = vec![atom];
    for _ in 0..most {
        frontier = frontier
            .iter()
            .flat_map(|&atom| &neighbours[atom])
            .copied()
            .filter(|&next| reached.insert(next))
            .collect();
    }
    reached
}

#[cfg(test)]
mod tests {
    use super::*;

    fn atoms(symbols: &[&'static str]) -> Vec<BondAtom<'static>> {
        symbols
            .iter()
            .map(|&symbol| BondAtom::from(symbol))
            .collect()
    }

    #[test]
    fn a_hydrogen_between_two_waters_bonds_them_and_their_oxygens_touch_no_further() {
        // O–H···O, linear, 0.97 and 1.85 Å; the second water's hydrogens point away.
        let positions = [
            [0.0, 0.0, 0.0],
            [0.97, 0.0, 0.0],
            [2.82, 0.0, 0.0],
            [3.1, 0.9, 0.0],
            [3.1, -0.9, 0.0],
        ];
        let atoms = atoms(&["O2-", "H1+", "O2-", "H1+", "H1+"]);
        let bonds = [(0, 1, 0.97), (2, 3, 0.94), (2, 4, 0.94)];

        let found = contacts(
            &positions,
            &atoms,
            &bonds,
            positions.len(),
            Tolerances::default(),
            false,
        );
        assert_eq!(found.len(), 1, "{found:?}");
        assert_eq!(found[0].kind, ContactKind::HydrogenBond);
        assert_eq!(found[0].atoms, (1, 2), "the hydrogen first");
        assert!(
            (found[0].distance - 1.85).abs() < 1e-4,
            "{}",
            found[0].distance
        );
    }

    #[test]
    fn a_bent_approach_is_a_short_contact_not_a_hydrogen_bond() {
        // The acceptor at 90° to O–H, 2.2 Å from the hydrogen.
        let positions = [[0.0, 0.0, 0.0], [0.97, 0.0, 0.0], [0.97, 2.2, 0.0]];
        let atoms = atoms(&["O2-", "H1+", "O2-"]);
        let bonds = [(0, 1, 0.97)];

        let found = contacts(
            &positions,
            &atoms,
            &bonds,
            positions.len(),
            Tolerances::default(),
            false,
        );
        assert!(
            found
                .iter()
                .all(|contact| contact.kind == ContactKind::Short),
            "{found:?}"
        );
        assert!(!found.is_empty());
    }

    #[test]
    fn atoms_few_bonds_apart_are_never_in_contact() {
        // Two oxygens of one octahedron edge, 2.83 Å apart through their titanium.
        let positions = [[0.0, 0.0, 0.0], [2.0, 0.0, 0.0], [0.0, 2.0, 0.0]];
        let atoms = atoms(&["Ti4+", "O2-", "O2-"]);
        let bonds = [(0, 1, 2.0), (0, 2, 2.0)];
        assert!(
            contacts(
                &positions,
                &atoms,
                &bonds,
                positions.len(),
                Tolerances::default(),
                false,
            )
            .is_empty()
        );
    }

    #[test]
    fn atoms_that_may_never_be_present_together_are_never_in_contact() {
        // Two carbons of separate molecules, 3.2 Å apart.
        let positions = [[0.0, 0.0, 0.0], [3.2, 0.0, 0.0]];
        let found = |occupancies: [f32; 2]| {
            let atoms: Vec<BondAtom> = occupancies
                .iter()
                .map(|&place_occupancy| BondAtom {
                    place_occupancy,
                    disorder: None,
                    ..BondAtom::from("C")
                })
                .collect();
            contacts(
                &positions,
                &atoms,
                &[],
                positions.len(),
                Tolerances::default(),
                false,
            )
            .len()
        };

        assert_eq!(found([1.0, 1.0]), 1);
        assert_eq!(found([1.0, 0.25]), 1, "the full one is always there");
        assert_eq!(
            found([0.5, 0.5]),
            0,
            "two orientations of a disordered molecule"
        );
    }

    /// The hydrogen bonds among the atoms of `symbols` at `positions` with `bonds`.
    fn hydrogen_bonds(
        positions: &[[f32; 3]],
        symbols: &[&'static str],
        bonds: &[(usize, usize, f32)],
    ) -> Vec<(usize, usize)> {
        contacts(
            positions,
            &atoms(symbols),
            bonds,
            positions.len(),
            Tolerances::default(),
            false,
        )
        .into_iter()
        .filter(|contact| contact.kind == ContactKind::HydrogenBond)
        .map(|contact| contact.atoms)
        .collect()
    }

    #[test]
    fn a_hydrogen_bonds_to_a_sulfates_oxygen_not_to_its_sulfur() {
        // As in gypsum: O–H···O in a line, H···O 1.86 Å, the sulfur 2.91 Å from the hydrogen,
        // within 3.0 Å, the sum of their van der Waals radii.
        let positions = [
            [0.0, 0.0, 0.0],
            [0.96, 0.0, 0.0],
            [2.82, 0.0, 0.0],
            [3.585, 1.255, 0.0],
        ];
        let bonds = [(0, 1, 0.96), (2, 3, 1.47)];

        // S⁶⁺ has no lone pair.
        let stated = ["O2-", "H1+", "O2-", "S6+"];
        assert_eq!(hydrogen_bonds(&positions, &stated, &bonds), [(1, 2)]);

        // Without charges, it is bonded to the more electronegative oxygen.
        let unstated = ["O", "H", "O", "S"];
        assert_eq!(hydrogen_bonds(&positions, &unstated, &bonds), [(1, 2)]);

        let found = contacts(
            &positions,
            &atoms(&unstated),
            &bonds,
            positions.len(),
            Tolerances::default(),
            false,
        );
        assert!(
            found.iter().all(|contact| contact.atoms != (1, 3)),
            "nor a short contact to the sulfur: {found:?}"
        );
    }

    #[test]
    fn hydroxylamines_nitrogen_bonded_to_oxygen_accepts_where_its_charge_says_it_has_a_lone_pair() {
        // O–H···N in a line, H···N 1.95 Å; the nitrogen bonded to an oxygen behind it.
        let positions = [
            [0.0, 0.0, 0.0],
            [0.96, 0.0, 0.0],
            [2.91, 0.0, 0.0],
            [3.6, 1.2, 0.0],
        ];
        let bonds = [(0, 1, 0.96), (2, 3, 1.45)];

        let stated = ["O2-", "H1+", "N1-", "O2-"];
        assert_eq!(hydrogen_bonds(&positions, &stated, &bonds), [(1, 2)]);

        let unstated = ["O", "H", "N", "O"];
        assert!(
            hydrogen_bonds(&positions, &unstated, &bonds).is_empty(),
            "without a charge, the electronegativity stand-in rules it out"
        );
    }

    #[test]
    fn layers_without_bonds_between_them_touch() {
        // Two sulfurs of neighbouring MoS2 layers, 3.5 Å apart, each bonded only in its layer.
        let positions = [
            [0.0, 0.0, 0.0],
            [0.0, 0.0, 1.6],
            [0.0, 0.0, 5.1],
            [0.0, 0.0, 6.7],
        ];
        let atoms = atoms(&["Mo4+", "S2-", "S2-", "Mo4+"]);
        let bonds = [(0, 1, 1.6), (2, 3, 1.6)];

        let found = contacts(
            &positions,
            &atoms,
            &bonds,
            positions.len(),
            Tolerances::default(),
            false,
        );
        assert_eq!(found.len(), 1, "{found:?}");
        assert_eq!(found[0].atoms, (1, 2));
        assert_eq!(found[0].kind, ContactKind::Short);
    }

    #[test]
    fn a_tolerance_takes_in_contacts_beyond_the_radii_and_a_negative_one_drops_the_furthest() {
        // Sulfurs of neighbouring MoS2 layers `apart` (Å), against a sum of 3.60 Å.
        let atoms = atoms(&["Mo4+", "S2-", "S2-", "Mo4+"]);
        let bonds = [(0, 1, 1.6), (2, 3, 1.6)];
        let found = |apart: f32, short| {
            let positions = [
                [0.0, 0.0, 0.0],
                [0.0, 0.0, 1.6],
                [0.0, 0.0, 1.6 + apart],
                [0.0, 0.0, 3.2 + apart],
            ];
            let tolerances = Tolerances {
                short,
                ..Tolerances::default()
            };
            contacts(
                &positions,
                &atoms,
                &bonds,
                positions.len(),
                tolerances,
                false,
            )
            .iter()
            .map(|contact| contact.atoms)
            .collect::<Vec<_>>()
        };

        // Molybdenite's, 3.63 Å apart.
        assert!(found(3.63, 0.0).is_empty());
        assert_eq!(found(3.63, 0.1), [(1, 2)]);

        assert_eq!(found(3.5, 0.0), [(1, 2)]);
        assert!(found(3.5, -0.2).is_empty());
    }

    #[test]
    fn a_hydrogen_bond_reaches_as_far_as_its_own_tolerance() {
        // O–H···O in a line, H···O 2.85 Å against a sum of 2.80 Å.
        let positions = [[0.0, 0.0, 0.0], [0.97, 0.0, 0.0], [3.82, 0.0, 0.0]];
        let atoms = atoms(&["O2-", "H1+", "O2-"]);
        let bonds = [(0, 1, 0.97)];
        let kinds = |tolerances| {
            contacts(
                &positions,
                &atoms,
                &bonds,
                positions.len(),
                tolerances,
                false,
            )
            .iter()
            .map(|contact| contact.kind)
            .collect::<Vec<_>>()
        };

        assert!(kinds(Tolerances::default()).is_empty());
        assert_eq!(
            kinds(Tolerances {
                hydrogen_bond: 0.1,
                short: 0.0,
            }),
            [ContactKind::HydrogenBond]
        );
        assert_eq!(
            kinds(Tolerances {
                hydrogen_bond: 0.0,
                short: 0.1,
            }),
            [ContactKind::Short],
            "within the short contacts' reach only, it is one of them"
        );
    }

    /// Positions, atoms and bonds, as [`contacts`] takes them.
    type Structure = (
        Vec<[f32; 3]>,
        Vec<BondAtom<'static>>,
        Vec<(usize, usize, f32)>,
    );

    /// A water on a calcium, without its hydrogens, and three sulfate oxygens 2.7, 2.8 and
    /// 2.95 Å from it, each on its sulfur; with `hydrogen`, one of the water's hydrogens placed.
    fn hydrate(hydrogen: bool) -> Structure {
        let mut positions = vec![
            [0.0, 0.0, 0.0],
            [-2.4, 0.0, 0.0],
            [2.7, 0.0, 0.0],
            [4.17, 0.0, 0.0],
            [0.0, 2.8, 0.0],
            [0.0, 4.27, 0.0],
            [0.0, 0.0, 2.95],
            [0.0, 0.0, 4.42],
        ];
        let mut symbols = vec!["O2-", "Ca2+", "O2-", "S6+", "O2-", "S6+", "O2-", "S6+"];
        let mut bonds = vec![(0, 1, 2.4), (2, 3, 1.47), (4, 5, 1.47), (6, 7, 1.47)];
        if hydrogen {
            positions.push([0.3, -0.92, 0.0]);
            symbols.push("H1+");
            bonds.push((0, 8, 0.97));
        }
        (positions, atoms(&symbols), bonds)
    }

    fn unplaced(found: &[Contact]) -> Vec<(usize, usize)> {
        let mut pairs: Vec<_> = found
            .iter()
            .filter(|contact| contact.kind == ContactKind::UnplacedHydrogenBond)
            .map(|contact| contact.atoms)
            .collect();
        pairs.sort();
        pairs
    }

    #[test]
    fn a_water_without_its_hydrogens_bonds_to_as_many_nearest_acceptors_as_it_has_hydrogens() {
        let (positions, atoms, bonds) = hydrate(false);
        let found = |hydrogens_unplaced| {
            contacts(
                &positions,
                &atoms,
                &bonds,
                positions.len(),
                Tolerances::default(),
                hydrogens_unplaced,
            )
        };

        // The calcium gives the water 0.31 v.u., leaving it 1.7 short: two hydrogens.
        assert_eq!(unplaced(&found(true)), [(0, 2), (0, 4)]);
        assert!(
            unplaced(&found(false)).is_empty(),
            "a structure that places its hydrogens"
        );
    }

    #[test]
    fn a_donor_with_a_hydrogen_placed_or_enough_bond_valence_gets_none() {
        let (positions, atoms, bonds) = hydrate(true);
        let found = contacts(
            &positions,
            &atoms,
            &bonds,
            positions.len(),
            Tolerances::default(),
            true,
        );
        assert!(unplaced(&found).is_empty(), "{found:?}");

        // The sulfates' oxygens, 0.5 v.u. short of their charge, are no donors either.
        let (positions, atoms, mut bonds) = hydrate(false);
        bonds.retain(|&(i, _, _)| i != 0);
        let found = contacts(
            &positions,
            &atoms,
            &bonds,
            positions.len(),
            Tolerances::default(),
            true,
        );
        assert!(
            unplaced(&found).iter().all(|&(donor, _)| donor == 0),
            "{found:?}"
        );
    }

    /// A phase of water in a 5 Å cubic P1 cell, its formula `formula` with `units` per cell,
    /// placing the hydrogens `hydrogens` of occupancy `occupancy`.
    fn water(
        formula: &[(&str, f64)],
        units: Option<f64>,
        hydrogens: usize,
        occupancy: f64,
    ) -> crate::Phase {
        let site = |label: &str, type_: &str, x: f64, occupancy: f64| crate::Atom {
            label: label.to_string(),
            type_: type_.to_string(),
            x: x.into(),
            y: 0.0.into(),
            z: 0.0.into(),
            occupancy: occupancy.into(),
            ..crate::Atom::default()
        };
        let mut atoms = vec![site("O1", "O2-", 0.0, 1.0)];
        for n in 0..hydrogens {
            atoms.push(site(
                &format!("H{n}"),
                "H1+",
                0.2 * (n + 1) as f64,
                occupancy,
            ));
        }
        crate::Phase {
            cell: crate::Cell {
                a: 5.0.into(),
                b: 5.0.into(),
                c: 5.0.into(),
                alpha: 90.0.into(),
                beta: 90.0.into(),
                gamma: 90.0.into(),
                space_group_number: 1,
                ..crate::Cell::default()
            },
            atoms: crate::Atoms(atoms),
            formula: formula
                .iter()
                .map(|&(element, count)| (element.to_string(), count))
                .collect(),
            formula_units: units,
        }
    }

    #[test]
    fn hydrogens_are_unplaced_where_the_formula_states_more_than_the_sites_hold() {
        let formula = [("H", 2.0), ("O", 1.0)];
        assert!(!hydrogens_unplaced(&water(&formula, Some(1.0), 2, 1.0)));
        assert!(
            hydrogens_unplaced(&water(&formula, Some(1.0), 1, 1.0)),
            "one of two"
        );
        assert!(hydrogens_unplaced(&water(&formula, Some(1.0), 0, 1.0)));
        assert!(
            hydrogens_unplaced(&water(&formula, Some(1.0), 2, 0.5)),
            "two half-occupied sites hold one"
        );
        assert!(
            !hydrogens_unplaced(&water(&formula, None, 1, 1.0)),
            "without the formula units, any hydrogen placed counts as all"
        );
        assert!(hydrogens_unplaced(&water(&formula, None, 0, 1.0)));
        assert!(!hydrogens_unplaced(&water(
            &[("O", 1.0)],
            Some(1.0),
            0,
            1.0
        )));
        assert!(!hydrogens_unplaced(&water(&[], None, 0, 1.0)), "no formula");
    }
}
