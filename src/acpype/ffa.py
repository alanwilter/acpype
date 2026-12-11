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
``<residue>.hdb``
    Hydrogen database entries for the residue, written when it carries
    hydrogens, so ``gmx pdb2gmx`` rebuilds them in structures that lack
    them; multi-hydrogen entries carry the name stem of the residue
    topology, which pdb2gmx matches against the topology's ``<stem><number>``
    atom names.
``<residue>.arn``
    Atom renaming data, written only when hydrogen names had to be adjusted
    to the convention of the hydrogen database, so that input structures
    keeping the original names are translated by pdb2gmx.

Everything the addon carries belongs to the solute: atom types, bonded
types and interactions of solvent or counter ions are left to the base
force field, so that the addon priority cannot override them.
"""

import math
import os
import re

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

# Safety valve for the hydrogen renaming: the first free index of the form
# <base><number> is searched up to here.
_RENAME_MAX_INDEX = 100000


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


def _common_prefix(names):
    """Longest common prefix of the given strings (empty when they share none)."""
    if not names:
        return ""
    prefix = names[0]
    for name in names[1:]:
        while not name.startswith(prefix):
            prefix = prefix[:-1]
            if not prefix:
                return ""
    return prefix


def _hdb_common_prefix(names):
    """Name stem of a hydrogen group for a hydrogen database entry.

    Multi-hydrogen entries of the hydrogen database name their hydrogens with
    a shared stem plus a number, and pdb2gmx matches the ``<stem><number>``
    atom names in the residue topology, so the stem is the common prefix of
    names of the form ``<stem><digits>`` (e.g. HB for HB1/HB2).
    """
    if len(names) == 1:
        return names[0]
    prefix = _common_prefix(names)
    if not prefix:
        return None
    if any(not name[len(prefix) :].isdigit() for name in names):
        return None
    return prefix


def _hdb_control_atom(node, candidates, forward, reverse):
    """Pick one control atom for a hydrogen database entry from the candidates.

    A candidate that starts with the same letter as the node and carries a
    number is preferred (so C5 is chosen as the reference for C6), otherwise
    the candidate with the most heavy-atom links is used.
    """
    if re.search(r".\d", node):
        for candidate in candidates:
            if re.search(r".\d", candidate) and candidate[0] == node[0]:
                return candidate
    best, count = None, 0
    for candidate in candidates:
        links = len(forward.get(candidate, [])) + len(reverse.get(candidate, []))
        if links > count:
            best, count = candidate, links
    return best


def _hdb_descent(j, node, forward, reverse):
    """Candidates for the second control atom from the neighbours of the first.

    Excludes j itself and the atom the hydrogens are attached to, which would
    otherwise make the control atoms coincide.
    """
    return [x for x in forward.get(j, []) + reverse.get(j, []) if x not in (j, node)]


def _hdb_controls(node, forward, reverse):
    """The two primary control atoms (j and k) of a hydrogen database entry.

    Follows the heavy-atom bond graph around the atom the hydrogens are
    attached to; when that atom has a single heavy neighbour, the neighbour's
    own neighbours are used (e.g. for a hydroxyl group).
    """
    fh = forward.get(node, [])
    rb = reverse.get(node, [])
    if fh and rb:
        return _hdb_control_atom(node, fh, forward, reverse), _hdb_control_atom(node, rb, forward, reverse)
    if fh:
        j = _hdb_control_atom(node, fh, forward, reverse)
        rest = [x for x in fh if x != j]
        if rest:
            return j, _hdb_control_atom(node, rest, forward, reverse)
        return j, _hdb_control_atom(j, _hdb_descent(j, node, forward, reverse), forward, reverse)
    if rb:
        j = _hdb_control_atom(node, rb, forward, reverse)
        rest = [x for x in rb if x != j]
        if rest:
            return j, _hdb_control_atom(node, rest, forward, reverse)
        return j, _hdb_control_atom(j, _hdb_descent(j, node, forward, reverse), forward, reverse)
    return None, None


def _hdb_ring_planar(node, heavy_neighbours, hydrogen_counts):
    """Whether the hydrogen-bearing atom is an sp2 carbon of a conjugated ring.

    Recognised from conjugation: a carbon carrying a single hydrogen with two
    heavy neighbours and no improper term to mark sp2 (aromatic and olefinic
    CH groups in force fields whose residue topologies keep planarity through
    dihedrals). A node qualifies when it lies in a 5- or 6-membered ring in
    which most atoms have fewer connections than their normal valence (an
    aromatic ring; a saturated pyranose-type ring does not qualify).
    """
    valences = {"C": 4, "N": 3, "O": 2, "S": 2}
    ring_neighbours = {a: [x for x in xs if x[0] not in ("-", "+")] for a, xs in heavy_neighbours.items()}

    def unsaturated(atom):
        return hydrogen_counts.get(atom, 0) + len(ring_neighbours.get(atom, [])) < valences.get(atom[0], 4)

    for size in (5, 6):
        stack = [(start, (node, start)) for start in ring_neighbours.get(node, [])]
        while stack:
            current, path = stack.pop()
            if len(path) == size:
                if node in ring_neighbours.get(current, []) and 2 * sum(unsaturated(a) for a in path) > size:
                    return True
                continue
            for nxt in ring_neighbours.get(current, []):
                if nxt != node and nxt not in path:
                    stack.append((nxt, (*path, nxt)))
    return False


def _hdb_hydrogen_type(element, n_hydrogens, n_links, planar=False):
    """Hydrogen addition method of the GROMACS hydrogen database (types 1-6).

    Maps the local environment of a hydrogen-carrying atom onto the addition
    methods documented in the pdb2gmx manual; combinations that cannot be
    constructed with the available methods return None.
    """
    if element in ("O", "S"):
        # A sulfhydryl hydrogen is constructed like a hydroxyl one, as in the
        # shipped amino acid hydrogen databases (CYS: "1 2 HG SG CB CA").
        return 2 if n_hydrogens == 1 else None
    if element == "N":
        if n_hydrogens == 1:
            return 1
        if n_links == 1:
            if n_hydrogens == 2:
                return 3
            if n_hydrogens == 3:
                return 4
        return None
    if element == "C":
        if n_hydrogens == 1:
            # Three heavy neighbours give the tetrahedral construction; with
            # two, an sp2 centre (marked by an improper term, e.g. aromatic and
            # olefinic CH) uses the planar construction as the shipped
            # databases do, whereas a carbon with an open valence is
            # constructed like a hydroxyl hydrogen; a single neighbour uses
            # that single-hydrogen approximation as well, which the GROMACS
            # documentation recommends for other uncovered cases.
            if n_links == 2:
                return 1 if planar else 2
            return {3: 5, 1: 2}.get(n_links)
        if n_hydrogens == 2:
            if n_links == 1:
                return 3
            if n_links == 2:
                return 6
            return None
        if n_hydrogens == 3 and n_links == 1:
            return 4
        return None
    return None


def _rename_hydrogens(atoms, bonds, impropers, warn):
    """Rename hydrogen atoms whose names the hydrogen database cannot express.

    For groups of more than one hydrogen on the same heavy atom, pdb2gmx
    matches names as ``<stem><number>`` in the residue topology, so names
    carrying letter suffixes (such as H5A/H5E) make such groups impossible to
    rebuild. The affected groups are renamed to ``H<heavy><number>``, where
    ``<heavy>`` is the name of the attached heavy atom without its leading C
    (C5 -> H51/H52); the atom data and the improper definitions are adjusted
    in place accordingly, and the mapping of the original names is returned so
    that it can be written as .arn renaming data for structures that still use
    them. Groups that already follow the convention and single hydrogens are
    left untouched; candidate names taken by other atoms of the residue are
    skipped in favour of the next free index, so a group is renamed unless the
    index limit is exhausted.

    Args:
        atoms: dict of residue name to lists of (atom name, atom type, charge)
            tuples in residue topology order; entries are replaced in place.
        bonds: dict of residue name to lists of 1-based index pairs defining
            the bonds.
        impropers: dict of residue name to lists of atom-name quartets used
            for the sp2 detection; adjusted in place (may be None).
        warn: callable receiving the warning messages.

    Returns:
        tuple of (atoms, impropers, renames), renames maps residue names to
        dicts of {original name: new name}.
    """
    renames = {}
    for res in atoms:
        entries = atoms[res]
        names = [at[0] for at in entries]
        hydrogens = {}
        for pair in bonds.get(res, []):
            first, second = names[pair[0] - 1], names[pair[1] - 1]
            if first.startswith("H") and not second.startswith("H"):
                hydrogens.setdefault(second, []).append(first)
            elif second.startswith("H") and not first.startswith("H"):
                hydrogens.setdefault(first, []).append(second)
        rename_map = {}
        taken = set(names)
        for node, h_names in hydrogens.items():
            if len(h_names) < 2 or _hdb_common_prefix(h_names) is not None:
                continue
            base = "H" + (node[1:] if node[0] == "C" else node)
            # Take the first free indices after the conventional base: names already
            # used by other atoms of the residue are skipped, so even a degenerate
            # input (e.g. the element-symbol names tleap produces from a PDB whose
            # hydrogens are all called "H") still gets a hydrogen database entry.
            new_names = []
            candidate = 1
            while len(new_names) < len(h_names) and candidate <= _RENAME_MAX_INDEX:
                name = f"{base}{candidate}"
                if name not in taken:
                    new_names.append(name)
                candidate += 1
            if len(new_names) < len(h_names):
                warn(
                    f"Cannot rename the hydrogens {h_names} on {node} in residue {res}: no free "
                    f"names of the form {base}<number> within {_RENAME_MAX_INDEX}; these hydrogens "
                    "cannot be reconstructed from the hydrogen database.\n"
                )
                continue
            taken.update(new_names)
            for old_name, new_name in zip(h_names, new_names, strict=True):
                rename_map[old_name] = new_name
        if not rename_map:
            continue
        atoms[res] = [(rename_map.get(at[0], at[0]), *at[1:]) for at in entries]
        if impropers is not None and res in impropers:
            impropers[res] = [tuple(rename_map.get(name, name) for name in imp) for imp in impropers[res]]
        renames[res] = rename_map
    return atoms, impropers, renames


def _rtp_to_hdb(atoms, bonds, impropers, warn):
    """Hydrogen database entries for the residue topology data.

    The hydrogen atoms present in the atom data determine how they have to be
    re-created in structures that lack them: for every heavy atom carrying
    hydrogens an entry lists their number, the construction method, the name
    stem taken from the actual names, the atom itself and the control atoms
    that anchor the construction. Groups that cannot be represented
    (unsupported environment, hydrogen on a connection atom, hydrogen names
    not following the ``<stem><number>`` convention) are skipped with a
    warning.

    Args:
        atoms: dict of residue name to lists of (atom name, atom type, charge)
            tuples in residue topology order, as adjusted by _rename_hydrogens.
        bonds: dict of residue name to lists of 1-based index pairs defining
            the bonds.
        impropers: dict of residue name to lists of atom-name quartets; used
            to recognise sp2 centres, for which single hydrogens are built
            planar (may be None).
        warn: callable receiving the warning messages.

    Returns:
        dict of residue name to lists of entry tuples
        (number of hydrogens, type, stem, atom, j, k[, extra]).
    """
    hdb = {}
    for res in atoms:
        names = [at[0] for at in atoms[res]]
        planar_atoms = set()
        if impropers is not None and res in impropers:
            for imp in impropers[res]:
                planar_atoms.update(imp)
        hydrogen_counts = {}
        forward, reverse, hydrogens = {}, {}, {}
        for pair in bonds.get(res, []):
            first, second = names[pair[0] - 1], names[pair[1] - 1]
            if first.startswith("H") and not second.startswith("H"):
                hydrogens.setdefault(second, []).append(first)
            elif second.startswith("H") and not first.startswith("H"):
                hydrogens.setdefault(first, []).append(second)
            elif not (first.startswith("H") or second.startswith("H")):
                forward.setdefault(first, []).append(second)
                reverse.setdefault(second, []).append(first)
        for heavy in set(list(forward) + list(reverse)):
            hydrogen_counts[heavy] = 0
        for heavy, h_names in hydrogens.items():
            hydrogen_counts[heavy] = len(h_names)
        forward_keys = set(list(forward) + list(reverse))
        entries = []
        for node, h_names in hydrogens.items():
            if "-" in node or "+" in node:
                warn(
                    f"No hydrogen database entries generated for residue {res}: hydrogen attached "
                    f"to the connection atom {node}.\n"
                )
                break
            prefix = _hdb_common_prefix(h_names)
            if prefix is None:
                warn(
                    f"Skipping the hydrogen group on {node} in residue {res}: the names {h_names} do "
                    "not follow the <stem><number> convention of the hydrogen database.\n"
                )
                continue
            neighbors = list(dict.fromkeys(forward.get(node, []) + reverse.get(node, [])))
            planar = node in planar_atoms
            if not planar and node[0] == "C" and len(h_names) == 1 and len(neighbors) == 2:
                heavy_neighbours = {
                    a: list(dict.fromkeys(forward.get(a, []) + reverse.get(a, []))) for a in forward_keys
                }
                planar = _hdb_ring_planar(node, heavy_neighbours, hydrogen_counts)
            h_type = _hdb_hydrogen_type(node[0], len(h_names), len(neighbors), planar)
            if h_type is None:
                warn(
                    f"Cannot construct a hydrogen database entry for {len(h_names)} hydrogen(s) on "
                    f"{node} with {len(neighbors)} heavy neighbour(s) in residue {res}: the combination "
                    "is not supported by the hydrogen database.\n"
                )
                continue
            j, k = _hdb_controls(node, forward, reverse)
            extra = None
            if h_type == 5:
                remaining = [n for n in neighbors if n not in (j, k)]
                if remaining:
                    extra = remaining[0]
            control_atoms = [node, j, k] + ([extra] if extra is not None else [])
            if any(c is None for c in control_atoms) or len(set(control_atoms)) != len(control_atoms):
                warn(
                    f"Not enough distinct control atoms for the hydrogen group on {node} in residue {res}; skipping.\n"
                )
                continue
            entries.append((len(h_names), h_type, prefix, node, j, k) + ((extra,) if extra is not None else ()))
        if entries:
            hdb[res] = entries
    return hdb


def _hdb_lines(entries):
    """Hydrogen database file lines for the entries of one or more residues.

    The GROMACS hdb reader does not support comments: every non-blank line is
    parsed as a residue entry, so no header comment may be written.
    """
    lines = []
    for res, res_entries in entries.items():
        lines.append(f"{res}\t{len(res_entries)}\n")
        for entry in res_entries:
            lines.append("\t".join(str(field) for field in entry) + "\n")
    return lines


def _arn_lines(residue, rename_map):
    """Atom renaming file lines translating the original hydrogen names."""
    lines = [
        "; renaming of hydrogen atoms adjusted by ACPYPE for the hydrogen database\n",
        "; residue   original   gromacs\n",
    ]
    for old_name, new_name in sorted(rename_map.items()):
        lines.append(f"{residue:8s} {old_name:9s} {new_name}\n")
    return lines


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

    # Hydrogen database (.hdb) and, when hydrogen names had to be adjusted to
    # its convention, atom renaming (.arn) data: pdb2gmx rebuilds the hydrogens
    # of structures that lack them from these entries, using the names of the
    # residue topology written below.
    name_index = {a.id: i for i, a in enumerate(solute_atoms, start=1)}
    atoms_data = {residue: [(a.atomName, a.atomType.atomTypeName, a.charge) for a in solute_atoms]}
    bonds_data = {
        residue: [(name_index[b.atoms[0].id], name_index[b.atoms[1].id]) for b in mol.bonds if in_solute(b.atoms)]
    }
    impropers_data = {
        residue: [tuple(a.atomName for a in dih.atoms) for dih in mol.improperDihedrals if in_solute(dih.atoms)]
    }
    atoms_data, impropers_data, renames = _rename_hydrogens(atoms_data, bonds_data, impropers_data, mol.printWarn)
    hdb_entries = _rtp_to_hdb(atoms_data, bonds_data, impropers_data[residue] or None, mol.printWarn)
    if hdb_entries:
        write(f"{residue}.hdb", _hdb_lines(hdb_entries))
    rename_map = renames.get(residue, {})
    if rename_map:
        write(f"{residue}.arn", _arn_lines(residue, rename_map))

    def rtp_name(atom) -> str:
        """Atom name as written into the residue topology, after hydrogen renaming."""
        return rename_map.get(atom.atomName, atom.atomName)

    # The residue topology requires unique atom names; _rename_hydrogens keeps them
    # unique by skipping groups whose new names would clash, so this only guards
    # against bugs in the renaming.
    final_names = [rtp_name(a) for a in solute_atoms]
    if len(set(final_names)) != len(final_names):
        raise UnsupportedTopologyError(
            f"hydrogen renaming produced duplicate atom names in residue {residue}; "
            "the residue topology requires unique atom names"
        )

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
        rtp.append(f" {rtp_name(atom):<6s} {atom.atomType.atomTypeName:<6s} {atom.charge:10.6f}   {atom.cgnr}\n")

    def emit_section(header: str, items):
        if not items:
            return
        rtp.append(f" [ {header} ]\n")
        for combo in items:
            rtp.append("  " + "  ".join(f"{name:<6s}" for name in combo) + "\n")

    bonds = sorted({tuple(rtp_name(a) for a in b.atoms) for b in mol.bonds if in_solute(b.atoms)})
    angles = sorted({tuple(rtp_name(a) for a in ang.atoms) for ang in mol.angles if in_solute(ang.atoms)})
    emit_section("bonds", bonds)
    emit_section("angles", angles)

    seen_quartets = set()
    dihedral_combos = []
    for dih in mol.properDihedralsGmx45:
        if not in_solute(dih[0]):
            continue
        combo = tuple(rtp_name(a) for a in dih[0])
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
        combo = tuple(rtp_name(a) for a in dih_atoms)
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
            f"The addon carries a hydrogen database ({residue}.hdb) so that pdb2gmx\n"
            "can rebuild the ligand's hydrogens in structures that lack them.\n"
            "\n"
            "compatibility.dat lists the base force fields this addon was validated\n"
            "against (AMBER-family defaults: combination rule 2, fudgeLJ 0.5,\n"
            "fudgeQQ 1/1.2). To use a custom AMBER-based force field, check the\n"
            "defaults and add its name to compatibility.dat.\n",
        ],
    )

    mol.printMess(f"Force field addon written to {addon_dir}\n")
