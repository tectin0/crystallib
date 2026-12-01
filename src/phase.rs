use crate::{atoms::Atoms, cell::Cell};

#[cfg_attr(feature = "serde", derive(serde::Deserialize, serde::Serialize))]
#[cfg_attr(feature = "serde", serde(default))]
#[derive(Default, Debug, Clone, PartialEq)]
/// A crystalline phase: its unit cell and the atoms on its sites. More of what a CIF tells may
/// join it without a breaking release, so it is built from [`Phase::default`] outside the crate.
#[non_exhaustive]
pub struct Phase {
    /// The unit cell and space group.
    pub cell: Cell,
    /// The atoms, one per site of the asymmetric unit.
    pub atoms: Atoms,
    /// What a formula unit holds as stated (`_chemical_formula_sum`), which may include atoms
    /// no site places (hydrogens a structure determined by X-rays leaves out): each element
    /// (deuterium and tritium as hydrogen) with its count. Empty where none is stated.
    pub formula: Vec<(String, f64)>,
    /// How many formula units the cell holds (`_cell_formula_units_Z`), where stated.
    pub formula_units: Option<f64>,
}
