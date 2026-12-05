"""GROMACS force field addon (``.ffa``) writer for ACPYPE.

Writes a ``<basename>.ffa`` directory that extends a base force field with
the parameters of a single ligand residue, for use with
``gmx pdb2gmx -ff <base> -ffa <basename>`` (GROMACS 2027 and later, see
the ``extendable-force-field`` merge requests).

The addon carries:

``compatibility.dat``
    The base force fields the addon may be used with, one name per line.
    Restricted to the AMBER-family force fields, whose nonbonded defaults
    match GAFF's.
``residuetypes.dat``
    Maps the ligand residue name to a residue type of its own, so pdb2gmx
    makes it a molecule on its own.
``atomtypes.atp``
    The new atom types with their masses.
``forcefield-addon.itp``
    The full Lennard-Jones definitions plus ``#include "ffbonded.itp"``;
    pdb2gmx includes this file into the generated topology directly after
    the base force field, so it is the only path through which the addon
    bonded type tables reach grompp.  It starts with a ``[ addon_priority ]``
    declaration so that the addon definitions win conflicts with the base
    force field; grompp propagates it into the included files.
``ffbonded.itp``
    Bonded *type* definitions (``[ bondtypes ]``, ``[ angletypes ]``,
    ``[ dihedraltypes ]``) merged into pdb2gmx's type tables. Proper
    torsions are written as multi-term (type 9) blocks, one
    consecutive block per atom-type quartet, matching the AMBER Fourier
    terms of that torsion.  GROMACS resolves bonded type tables in both
    atom orders, so the canonical orientation of each type is written once.
``<residue>.rtp``
    The residue topology: atom names, types and charges plus the bonded
    interaction connectivity (atom names only; parameters are resolved
    from the type tables above).

Everything the addon carries belongs to the solute: atom types, bonded
types and interactions of solvent or counter ions are left to the base
force field, so that the addon priority cannot override them.
"""

import math
import os

from acpype import __version__
from acpype.errors import UnsupportedTopologyError
from acpype.params import cal, radPi

# GAFF/AMBER parameters are only meaningful on a base force field with
# combination rule 2 and fudgeLJ 0.5, fudgeQQ 1/1.2, i.e. the GROMACS
# AMBER-family force fields: GROMOS would read the sigma/epsilon columns as
# C6/C12, and OPLS and CHARMM mix or scale 1-4 interactions differently.
# pdb2gmx matches these names case-insensitively and without wildcards; add
# a name here (or in the copy of this file next to the addon) after
# validating a custom AMBER-based force field against it.
COMPATIBLE_FORCE_FIELDS = (
    "amber03",
    "amber14sb",
    "amber19sb",
    "amber94",
    "amber96",
    "amber99",
    "amber99sb",
    "amber99sb-ildn",
    "amberGS",
)

# Atom type sets whose names (CT, HC, ...) are shared with the AMBER base
# force fields the addon targets: the addon priority would let the ligand's
# entries override the base force field's own protein and nucleic acid
# parameters. GAFF's lowercase names do not collide.
COLLIDING_ATOM_TYPE_SETS = ("amber", "amber2")


def _sigma_epsilon(a_type):
    """Sigma (nm) and epsilon (kJ/mol) from AMBER A/B coefficients."""
    a_coef = a_type.ACOEF
    b_coef = a_type.BCOEF
    if b_coef == 0.0:
        return 0.0, 0.0
    sigma = 0.1 * math.pow(a_coef / b_coef, 1.0 / 6)
    epsilon = 0.25 * b_coef * b_coef / a_coef * cal
    return sigma, epsilon


def _canonical(types: tuple):
    """Return the lexicographically smaller of a type tuple and its reverse."""
    return min(types, types[::-1])


def write_ffa(mol):
    """Write the ``<mol.baseName>.ffa`` force field addon for one ligand."""
    if mol.cmaps:
        raise UnsupportedTopologyError(
            "the force field addon writer does not support CMAP terms; "
            "use the regular GROMACS topology output for this molecule"
        )

    atom_type_set = getattr(mol, "atomType", None)
    if atom_type_set in COLLIDING_ATOM_TYPE_SETS:
        raise UnsupportedTopologyError(
            f"the force field addon writer does not support the {atom_type_set!r} atom type set: "
            "its type names are shared with the AMBER base force fields the addon is built for, "
            "so the addon priority would override the base force field's own residues; "
            "type the ligand with GAFF instead (-a gaff or -a gaff2)"
        )

    solvent_names = (mol.freeIonResidues() if mol.amb2gmx else set()) | {"WAT"}
    solute_atoms = [a for a in mol.atomsGromacs if mol.residueLabel[a.resid] not in solvent_names]
    # Count residues, not residue names: two copies of the ligand share a
    # name but are separate residues and must not be merged into one block.
    solute_resids = {a.resid for a in solute_atoms}
    if len(solute_resids) != 1:
        raise UnsupportedTopologyError(
            f"the force field addon writer supports exactly one solute residue, found {len(solute_resids)}"
        )
    residue = mol.residueLabel[next(iter(solute_resids))]

    if mol.topo14Data.hasNondefault14():
        mol.printWarn(
            "Non-default 1-4 scale factors detected. The force field addon applies "
            "the uniform scaling of the base force field; per-torsion factors are "
            "not carried over.\n"
        )

    addon_dir = os.path.join(os.path.abspath("."), mol.baseName + ".ffa")
    os.makedirs(addon_dir, exist_ok=True)
    stamp = f"; Written by ACPYPE {__version__} for gmx pdb2gmx -ffa\n"

    def write(name: str, text):
        path = os.path.join(addon_dir, name)
        with open(path, "w") as fhd:
            fhd.writelines(text)
        mol.printMess(f"  wrote {os.path.relpath(path)}\n")

    # GROMACS atom type name per atom id: --merge renames or folds types in
    # atomsGromacs while the interaction lists keep the original Atom
    # objects, so every bonded type name is resolved by id to stay
    # consistent with the residue topology and the atom type definitions.
    gmx_type_name = {a.id: a.atomType.atomTypeName for a in mol.atomsGromacs}
    solute_ids = {a.id for a in solute_atoms}
    solute_types = {gmx_type_name[i] for i in solute_ids}

    def in_solute(atoms) -> bool:
        """Whether all atoms are solute atoms; interactions with solvent stay out."""
        return all(a.id in solute_ids for a in atoms)

    # compatibility.dat: only the AMBER-family bases validated above.
    write("compatibility.dat", "".join(f"{name}\n" for name in COMPATIBLE_FORCE_FIELDS))

    # residuetypes.dat: the residue becomes a molecule of its own.
    write("residuetypes.dat", f"{residue} {residue}\n")

    # atomtypes.atp: the solute's atom types with masses.
    atp = [f"{t.atomTypeName:<8s} {t.mass:9.5f}\n" for t in mol.atomTypesGromacs if t.atomTypeName in solute_types]
    write("atomtypes.atp", atp)

    # forcefield-addon.itp: full atom type definitions, included into the
    # generated topology right after the base force field.
    # [ addon_priority ] makes the addon definitions win type conflicts with the
    # base force field, and grompp propagates it into the included files below.
    itp = [
        stamp,
        "\n[ addon_priority ]\n10\n",
        "\n[ atomtypes ]\n",
        ";name   bond_type     mass     charge   ptype   sigma         epsilon\n",
    ]
    for a_type in mol.atomTypesGromacs:
        if a_type.atomTypeName not in solute_types:
            continue
        sigma, epsilon = _sigma_epsilon(a_type)
        if a_type.BCOEF == 0.0:
            mol.printWarn(
                f"Atom type {a_type.atomTypeName} has zero van der Waals "
                "epsilon; it will be non-interacting in the addon.\n"
            )
        itp.append(
            f" {a_type.atomTypeName:<8s} {a_type.atomTypeName:<11s} {a_type.mass:9.5f}  0.00000   A"
            f"   {sigma:13.5e} {epsilon:13.5e}\n"
        )
    # The bonded type tables must reach the topology through this file as
    # well: pdb2gmx includes only forcefield-addon.itp into the generated
    # top, while its own read of the addon's ffbonded.itp only fills the
    # internal lookup tables.
    itp.append('\n#include "ffbonded.itp"\n')
    write("forcefield-addon.itp", itp)

    # ffbonded.itp: bonded types used by the residue, solute interactions
    # only. GROMACS looks bonded types up in both atom orders, so the
    # canonical orientation is written once per type.
    bonded = [stamp]

    bond_types = {}
    for bond in mol.bonds:
        if not in_solute(bond.atoms):
            continue
        types = tuple(gmx_type_name[a.id] for a in bond.atoms)
        key = _canonical(types)
        params = (bond.rEq * 0.1, bond.kBond * 200 * cal)
        params = (round(params[0], 8), round(params[1], 4))
        seen = bond_types.setdefault(key, [])
        if params not in seen:
            if seen:
                mol.printWarn(
                    f"Bond types {key[0]}-{key[1]} have more than one parameter set; pdb2gmx will use the first one.\n"
                )
            seen.append(params)
    bonded.append("\n[ bondtypes ]\n; i    j   funct   length    force.c.\n")
    for types, param_list in sorted(bond_types.items()):
        for r_eq, k_bond in param_list:
            bonded.append(f"{types[0]:<6s} {types[1]:<6s} 1   {r_eq:.4e}   {k_bond:.4e}\n")

    angle_types = {}
    for angle in mol.angles:
        if not in_solute(angle.atoms):
            continue
        types = tuple(gmx_type_name[a.id] for a in angle.atoms)
        key = _canonical(types)
        params = (round(angle.thetaEq * radPi, 4), round(2 * cal * angle.kTheta, 4))
        seen = angle_types.setdefault(key, [])
        if params not in seen:
            if seen:
                mol.printWarn(
                    f"Angle types {key[0]}-{key[1]}-{key[2]} have more than one parameter set; "
                    "pdb2gmx will use the first one.\n"
                )
            seen.append(params)
    bonded.append("\n[ angletypes ]\n; i    j    k  funct   angle     force.c.\n")
    for types, param_list in sorted(angle_types.items()):
        for theta, k_theta in param_list:
            bonded.append(f"{types[0]:<6s} {types[1]:<6s} {types[2]:<6s} 1   {theta:.3f}   {k_theta:.4e}\n")

    # Proper torsions: one multi-term (type 9) block per atom-type quartet,
    # with the Fourier terms of the AMBER torsion on consecutive lines.
    dihedral_blocks = {}
    terms_by_atoms = {}
    type_key_by_atoms = {}
    for dih in mol.properDihedralsGmx45:
        if not in_solute(dih[0]):
            continue
        types = tuple(gmx_type_name[a.id] for a in dih[0])
        key = _canonical(types)
        term = (round(dih[1], 4), round(dih[2] * cal, 6), int(dih[3]))
        seen = dihedral_blocks.setdefault(key, [])
        if term not in seen:
            seen.append(term)
        akey = tuple(a.id for a in dih[0])
        terms_by_atoms.setdefault(akey, set()).add(term)
        type_key_by_atoms[akey] = key
    # One atom-type quartet with different term sets only happens in edited
    # topologies (tleap assigns torsions by type); merging the sets would
    # silently give every torsion of that quartet the sum of the terms.
    sets_by_type = {}
    for akey, terms in terms_by_atoms.items():
        sets_by_type.setdefault(type_key_by_atoms[akey], set()).add(frozenset(terms))
    for key in sorted(sets_by_type):
        if len(sets_by_type[key]) > 1:
            mol.printWarn(
                f"Torsion atom types {key[0]}-{key[1]}-{key[2]}-{key[3]} appear with different Fourier terms; "
                "the addon merges them into a single multi-term block and every torsion of that type "
                "receives all terms, which does not reproduce the reference parameters. "
                "Use the regular GROMACS topology output instead.\n"
            )
    bonded.append("\n[ dihedraltypes ]\n;i    j    k    l   funct   phase      kd        pn\n")
    for types, terms in sorted(dihedral_blocks.items()):
        for phase, kd, pn in terms:
            bonded.append(
                f"{types[0]:<6s} {types[1]:<6s} {types[2]:<6s} {types[3]:<6s} 9   {phase:8.2f}   {kd:9.5f}   {pn:2d}\n"
            )

    # Impropers (periodic improper function 4) and the AMBER alpha/gamma
    # special propers, which the regular output also writes as function 4.
    # A quartet can only carry one funct 4 term: GROMACS uses the first one.
    improper_types = {}
    for dih in mol.improperDihedrals:
        if not in_solute(dih.atoms):
            continue
        types = tuple(gmx_type_name[a.id] for a in dih.atoms)
        key = _canonical(types)
        term = (round(dih.phase * radPi, 4), round(dih.kPhi * cal, 6), int(dih.period))
        seen = improper_types.setdefault(key, [])
        if term not in seen:
            if seen:
                mol.printWarn(
                    f"Improper types {key[0]}-{key[1]}-{key[2]}-{key[3]} have more than one term; "
                    "GROMACS takes the first one. Merge the terms by hand if that is not intended.\n"
                )
            seen.append(term)
    for dih in mol.properDihedralsAlphaGamma:
        if not in_solute(dih[0]):
            continue
        types = tuple(gmx_type_name[a.id] for a in dih[0])
        key = _canonical(types)
        term = (round(dih[1], 4), round(dih[2] * cal, 6), int(dih[3]))
        seen = improper_types.setdefault(key, [])
        if term not in seen:
            if seen:
                mol.printWarn(
                    f"Alpha/gamma torsion types {key[0]}-{key[1]}-{key[2]}-{key[3]} have more than one term; "
                    "written as function 4, GROMACS takes the first one and ignores the rest. "
                    "Use the regular GROMACS topology output instead.\n"
                )
            seen.append(term)
    for types, terms in sorted(improper_types.items()):
        for phase, kd, pn in terms:
            bonded.append(
                f"{types[0]:<6s} {types[1]:<6s} {types[2]:<6s} {types[3]:<6s} 4   {phase:8.2f}   {kd:9.5f}   {pn:2d}\n"
            )
    write("ffbonded.itp", bonded)

    # <residue>.rtp: residue topology referencing the types above by name.
    rtp = [
        stamp,
        "\n[ bondedtypes ]\n",
        "; bonds  angles  dihedrals  impropers all_dihedrals nrexcl HH14 RemoveDih\n",
        "     1       1          9          4          1       3     1         0\n",
        f"\n[ {residue} ]\n",
        " [ atoms ]\n",
        ";name   atomtype   charge    cgenr\n",
    ]
    for atom in solute_atoms:
        rtp.append(f" {atom.atomName:<6s} {atom.atomType.atomTypeName:<6s} {atom.charge:10.6f}   {atom.cgnr}\n")

    def emit_section(header: str, items):
        if not items:
            return
        rtp.append(f" [ {header} ]\n")
        for combo in items:
            rtp.append("  " + "  ".join(f"{name:<6s}" for name in combo) + "\n")

    bonds = sorted({tuple(_atom_name(a) for a in b.atoms) for b in mol.bonds if in_solute(b.atoms)})
    angles = sorted({tuple(_atom_name(a) for a in ang.atoms) for ang in mol.angles if in_solute(ang.atoms)})
    emit_section("bonds", bonds)
    emit_section("angles", angles)

    seen_quartets = set()
    dihedral_combos = []
    for dih in mol.properDihedralsGmx45:
        if not in_solute(dih[0]):
            continue
        combo = tuple(_atom_name(a) for a in dih[0])
        if combo in seen_quartets:
            continue
        seen_quartets.add(combo)
        dihedral_combos.append(combo)
    emit_section("dihedrals", dihedral_combos)

    seen_quartets = set()
    improper_combos = []
    for dih_atoms in [dih.atoms for dih in mol.improperDihedrals] + [dih[0] for dih in mol.properDihedralsAlphaGamma]:
        if not in_solute(dih_atoms):
            continue
        combo = tuple(_atom_name(a) for a in dih_atoms)
        if combo in seen_quartets:
            continue
        seen_quartets.add(combo)
        improper_combos.append(combo)
    emit_section("impropers", improper_combos)

    write(f"{residue}.rtp", rtp)

    write(
        "README.txt",
        [
            f"Force field addon {mol.baseName!r}: residue {residue} with GAFF/AMBER parameters,\n"
            "generated by ACPYPE for gmx pdb2gmx's -ffa option (GROMACS 2027+).\n"
            "\n"
            "Usage (run next to this directory, or give its path after -ffa):\n"
            "\n"
            f"  gmx pdb2gmx -ff <base-force-field> -ffa {mol.baseName} -f <ligand>.pdb -o out.gro -p topol.top\n"
            "\n"
            "The ligand residue in the input structure must be named "
            f"{residue!r}.\n"
            "\n"
            "compatibility.dat lists the base force fields this addon was validated\n"
            "against (AMBER-family defaults: combination rule 2, fudgeLJ 0.5,\n"
            "fudgeQQ 1/1.2). To use a custom AMBER-based force field, check the\n"
            "defaults and add its name to compatibility.dat.\n",
        ],
    )

    mol.printMess(f"Force field addon written to {addon_dir}\n")


def _atom_name(atom) -> str:
    return atom.atomName
