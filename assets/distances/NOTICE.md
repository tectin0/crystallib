# Distance distributions: sources and licences

`distances.bin.zlib` holds distributions of bond lengths and interatomic distances derived from
two sources: the Crystallography Open Database's measured structures and, for the kinds of bonds
and atom pairs those give too few structures for, the Materials Project's r2SCAN relaxations of
structures matched to experimental ones.

Both were changed: each structure's charges were guessed and its bonds found by crystallib, and
its distances binned per kind of atom pair and summed over all structures (in `src/distances.rs`,
the ignored test `generate` writes a table from one source, and `fill` completes the COD's table
with the Materials Project's).

## Crystallography Open Database

508,585 of the COD's 535,229 structures (those crystallib reads with at most 1000 atoms in the
cell; of a structure with partly occupied sites, only the distances between fully occupied ones),
fetched on 2026-11-18 from https://www.crystallography.net. The COD's data are dedicated to the
public domain (CC0, https://creativecommons.org/publicdomain/zero/1.0/); credit goes to the
original authors of the structures and to the COD:

S. Gražulis, A. Daškevič, A. Merkys, D. Chateigner, L. Lutterotti, M. Quirós, N. R. Serebryanaya,
P. Moeck, R. T. Downs and A. Le Bail, "Crystallography Open Database (COD): an open-access
collection of crystal structures and platform for world-wide collaboration", Nucleic Acids
Research 40, D420–D427 (2012), https://doi.org/10.1093/nar/gkr900.

## Materials Project

The Materials Project's database release 2025-09-25, used under the Creative Commons Attribution
4.0 International licence (CC BY 4.0, https://creativecommons.org/licenses/by/4.0/). Only
materials whose `builder_meta.license` is `BY-C` (CC BY 4.0), that are matched to an experimental
structure (`theoretical: false`) and not deprecated were used, and of those their r2SCAN
relaxations: 21,186 structures. Their records are 975 of the table's 28,656.

Materials Project Data was accessed on 2026-11-19 from
https://registry.opendata.aws/materials-project.

A. Jain, S. P. Ong, G. Hautier, W. Chen, W. D. Richards, S. Dacek, S. Cholia, D. Gunter,
D. Skinner, G. Ceder and K. A. Persson, "Commentary: The Materials Project: A materials genome
approach to accelerating materials innovation", APL Materials 1, 011002 (2013),
https://doi.org/10.1063/1.4812323.
