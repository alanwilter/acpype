"""Unit tests for the GROMACS force field addon writer (``--ffa``, acpype.ffa).

The addon extends a base force field with one ligand residue for
``gmx pdb2gmx -ff <base> -ffa <addon>`` (GROMACS 2027+). These tests convert the
single-residue K11 ligand (GAFF parameters in ``K11.prmtop``/``K11.inpcrd``) and
pin what the addon directory must contain:

* the file layout pdb2gmx expects, including the ``#include "ffbonded.itp"``
  in ``forcefield-addon.itp`` through which the bonded type tables reach the
  generated topology (and hence grompp);
* atom type definitions, bonded type tables and the residue topology that are
  consistent with the parsed molecule: same types, same Fourier terms and
  parameter values, same charges;
* that only the solute enters the addon: solvent atom types and interactions
  stay with the base force field, and that the single-residue check counts
  residues, not residue names;
* that ``--merge``-style atom type renames stay consistent between the
  residue topology and the bonded type tables.

The molecule-level numbers are taken from the same in-memory ``MolTopol`` that
produced the files, so the tests pin the writer, not a hand-copied expectation.
"""

import re
from pathlib import Path

import pytest

from acpype.errors import UnsupportedTopologyError
from acpype.ffa import COMPATIBLE_FORCE_FIELDS, write_ffa
from acpype.mol import Atom, AtomType, Bond
from acpype.params import cal, radPi
from acpype.topol import MolTopol

# Data lines only: skip blanks, ';' comments and '#' preprocessor directives.
_SKIP = re.compile(r"^\s*(?:[;#].*)?$")


def parse_sections(path: Path) -> dict[str, list[str]]:
    """Split an itp-like file into ``{section name: [data line, ...]}``."""
    sections: dict[str, list[str]] = {}
    section = ""
    for raw in path.read_text().splitlines():
        header = re.match(r"^\s*\[\s*(.+?)\s*\]", raw)
        if header:
            section = header.group(1)
            sections.setdefault(section, [])
            continue
        if section and not _SKIP.match(raw):
            sections[section].append(raw)
    return sections


def canon(types: tuple[str, ...]) -> tuple[str, ...]:
    return min(types, types[::-1])


def write_addon(base: str) -> tuple[MolTopol, Path]:
    """Convert a prmtop/inpcrd pair with ``ffa=True`` and return molecule + addon dir."""
    molecule = MolTopol(acFileTop=f"{base}.prmtop", acFileXyz=f"{base}.inpcrd", ffa=True)
    molecule.writeGromacsTopolFiles()
    return molecule, Path(molecule.absHomeDir) / f"{molecule.baseName}.ffa"


def parse_k11(janitor: list[str]) -> MolTopol:
    """Parse K11 and run the GROMACS atom type setup, without writing anything."""
    molecule = MolTopol(acFileTop="K11.prmtop", acFileXyz="K11.inpcrd", ffa=True)
    janitor.append(molecule.absHomeDir)
    molecule.setAtomType4Gromacs()
    return molecule


def solute_atoms(mol: MolTopol) -> list:
    solvent = (mol.freeIonResidues() if mol.amb2gmx else set()) | {"WAT"}
    return [a for a in mol.atomsGromacs if mol.residueLabel[a.resid] not in solvent]


def new_resid(mol: MolTopol, label: str) -> int:
    """Append a label to the residue list and return its new index."""
    resid = max(a.resid for a in mol.atomsGromacs) + 1
    while len(mol.residueLabel) <= resid:
        mol.residueLabel.append(label)
    return resid


def test_addon_files_are_written(janitor: list[str]) -> None:
    """All files of the addon directory exist under <baseName>.ffa."""
    molecule, addon = write_addon("K11")
    janitor.append(molecule.absHomeDir)
    assert addon.is_dir()
    for name in (
        "compatibility.dat",
        "residuetypes.dat",
        "atomtypes.atp",
        "forcefield-addon.itp",
        "ffbonded.itp",
        "K11.rtp",
        "K11.hdb",
        "README.txt",
    ):
        assert (addon / name).is_file(), f"missing {name}"


def test_residue_and_compatibility(janitor: list[str]) -> None:
    """The residue becomes a molecule of its own; only AMBER-family bases are allowed."""
    molecule, addon = write_addon("K11")
    janitor.append(molecule.absHomeDir)
    compat = {line.strip() for line in addon.joinpath("compatibility.dat").read_text().splitlines() if line.strip()}
    # GAFF sigma/epsilon and 1-4 scaling only match comb-rule-2 AMBER bases;
    # a wildcard would let GROMOS read them as C6/C12.
    assert compat == set(COMPATIBLE_FORCE_FIELDS)
    assert "amber19sb" in compat and "*" not in compat
    assert "gromos54A7" not in compat and "charmm36" not in compat
    assert addon.joinpath("residuetypes.dat").read_text().strip() == "K11 K11"


def test_bonded_types_reach_the_topology(janitor: list[str]) -> None:
    """forcefield-addon.itp includes ffbonded.itp -- the only path to grompp."""
    molecule, addon = write_addon("K11")
    janitor.append(molecule.absHomeDir)
    text = (addon / "forcefield-addon.itp").read_text()
    assert '#include "ffbonded.itp"' in text
    # Priority first, before any section: grompp resolves type conflicts by it.
    assert text.index("[ addon_priority ]") < text.index("[ atomtypes ]")
    assert text.splitlines()[text.splitlines().index("[ addon_priority ]") + 1].strip() == "10"
    atomtypes = parse_sections(addon / "forcefield-addon.itp")["atomtypes"]
    # Full LJ definitions: name bondA mass charge ptype sigma epsilon.
    assert all(len(line.split()) == 7 for line in atomtypes)
    # Zero sigma/epsilon occur for GAFF ho hydrogens; the writer warns about them.
    assert all(float(line.split()[5]) >= 0.0 and float(line.split()[6]) >= 0.0 for line in atomtypes)


def test_atom_types_match_the_molecule(janitor: list[str]) -> None:
    """atomtypes.atp lists exactly the solute atom types."""
    molecule, addon = write_addon("K11")
    janitor.append(molecule.absHomeDir)
    atp = {line.split()[0] for line in addon.joinpath("atomtypes.atp").read_text().splitlines() if line.strip()}
    assert atp == {a.atomType.atomTypeName for a in solute_atoms(molecule)}


def test_solvent_never_enters_the_addon(janitor: list[str]) -> None:
    """Atom types and bonded tables of a solvated system carry only the solute."""
    molecule = parse_k11(janitor)
    ow = AtomType("OW", 16.0, 1.0, 1.0)
    hw = AtomType("HW", 1.008, 1.0, 1.0)
    resid = new_resid(molecule, "WAT")
    ow_atom = Atom("OW", ow, 90001, resid, 16.0, -0.834, (0.0, 0.0, 0.0))
    hw_atom = Atom("HW", hw, 90002, resid, 1.008, 0.417, (0.0, 0.757, 0.586))
    molecule.atomTypesGromacs = [*molecule.atomTypesGromacs, ow, hw]
    molecule.atomsGromacs = [*molecule.atomsGromacs, ow_atom, hw_atom]
    molecule.bonds = [*molecule.bonds, Bond([ow_atom, hw_atom], 450.0, 0.9572)]

    write_ffa(molecule)
    addon = Path(f"{molecule.baseName}.ffa")
    assert "OW" not in addon.joinpath("atomtypes.atp").read_text()
    assert "OW" not in (addon / "forcefield-addon.itp").read_text()
    bonded = parse_sections(addon / "ffbonded.itp")
    for section in bonded.values():
        for line in section:
            assert "OW" not in line and "HW" not in line, f"solvent leaked into {line!r}"


def test_bond_and_angle_type_tables(janitor: list[str]) -> None:
    """Each canonical bond/angle type appears once, in one orientation, with the parameters."""
    molecule, addon = write_addon("K11")
    janitor.append(molecule.absHomeDir)
    bonded = parse_sections(addon / "ffbonded.itp")

    expected = {}
    for bond in molecule.bonds:
        types = tuple(a.atomType.atomTypeName for a in bond.atoms)
        expected.setdefault(canon(types), set()).add((bond.rEq * 0.1, bond.kBond * 200 * cal))
    written = {}
    for line in bonded["bondtypes"]:
        t = line.split()
        assert int(t[2]) == 1
        written.setdefault(canon(tuple(t[:2])), set()).add((float(t[3]), float(t[4])))
    # Identical parameter sets are written once, so compare de-duplicated sets.
    assert set(written) == set(expected)
    for key, want in expected.items():
        got = written[key]
        assert len(got) == len(want), f"{key}: written {got} for model {want}"
        for w in want:
            assert any(g[0] == pytest.approx(w[0], abs=1e-4) and g[1] == pytest.approx(w[1], rel=1e-4) for g in got), (
                key,
                w,
                got,
            )

    expected = {}
    for angle in molecule.angles:
        types = tuple(a.atomType.atomTypeName for a in angle.atoms)
        expected.setdefault(canon(types), set()).add((angle.thetaEq * radPi, 2 * cal * angle.kTheta))
    written = {}
    for line in bonded["angletypes"]:
        t = line.split()
        assert int(t[3]) == 1
        written.setdefault(canon(tuple(t[:3])), set()).add((float(t[4]), float(t[5])))
    assert set(written) == set(expected)
    for key, want in expected.items():
        got = written[key]
        assert len(got) == len(want), f"{key}: written {got} for model {want}"
        for w in want:
            assert any(g[0] == pytest.approx(w[0], abs=5e-4) and g[1] == pytest.approx(w[1], rel=1e-4) for g in got), (
                key,
                w,
                got,
            )


def test_dihedral_fourier_terms(janitor: list[str]) -> None:
    """The [ dihedraltypes ] Fourier terms are exactly the AMBER torsion terms."""
    molecule, addon = write_addon("K11")
    janitor.append(molecule.absHomeDir)
    lines = parse_sections(addon / "ffbonded.itp")["dihedraltypes"]

    def terms_of(func: int) -> dict[tuple, set]:
        out: dict[tuple, set] = {}
        for line in lines:
            t = line.split()
            if int(t[4]) != func:
                continue
            phase, kd, pn = float(t[5]), float(t[6]), int(t[7])
            out.setdefault(canon(tuple(t[:4])), set()).add((phase, kd, pn))
        return out

    proper = terms_of(9)
    expected: dict[tuple, set] = {}
    for dih in molecule.properDihedralsGmx45:
        types = tuple(a.atomType.atomTypeName for a in dih[0])
        expected.setdefault(canon(types), set()).add((round(dih[1], 2), round(dih[2] * cal, 5), int(dih[3])))
    assert set(proper) == set(expected)
    for quartet, want in expected.items():
        got = proper[quartet]
        assert len(want) == len(got), f"{quartet}: {want} != {got}"
        for w, g in zip(sorted(want), sorted(got), strict=True):
            assert abs(w[0] - g[0]) < 6e-3 and abs(w[1] - g[1]) < 2e-5 and w[2] == g[2], f"{quartet}: {want} != {got}"

    improper = terms_of(4)
    expected = {}
    for dih in molecule.improperDihedrals:
        types = tuple(a.atomType.atomTypeName for a in dih.atoms)
        expected.setdefault(canon(types), set()).add(
            (round(dih.phase * radPi, 2), round(dih.kPhi * cal, 5), int(dih.period))
        )
    assert set(improper) == set(expected)


def test_rtp_atoms_charges_and_connectivity(janitor: list[str]) -> None:
    """The .rtp residue block carries the model atoms, charges and connectivity."""
    molecule, addon = write_addon("K11")
    janitor.append(molecule.absHomeDir)
    rtp = parse_sections(addon / "K11.rtp")

    atoms = rtp["atoms"]
    model = {a.atomName: a.charge for a in solute_atoms(molecule)}
    assert len(atoms) == len(model)
    for line in atoms:
        name, _type, charge = line.split()[:3]
        assert float(charge) == pytest.approx(model[name], abs=1e-6)
    assert sum(float(t.split()[2]) for t in atoms) == pytest.approx(sum(model.values()), abs=1e-4)

    assert len(rtp["bonds"]) == len({tuple(a.atomName for a in b.atoms) for b in molecule.bonds})
    assert len(rtp["angles"]) == len({tuple(a.atomName for a in ang.atoms) for ang in molecule.angles})
    quartets = {tuple(a.atomName for a in dih[0]) for dih in molecule.properDihedralsGmx45}
    assert len(rtp["dihedrals"]) == len(quartets)


def test_merge_renamed_types_stay_consistent(janitor: list[str]) -> None:
    """The bonded tables resolve names through atomsGromacs, as --merge leaves them."""
    molecule = parse_k11(janitor)
    old = {t.atomTypeName: t for t in molecule.atomTypesGromacs}
    assert "c3" in old, "K11 fixture must contain a c3 type for this test"
    # Emulate what --merge does for a type that collides with an uppercase
    # one: only atomsGromacs/atomTypesGromacs carry the new name, while
    # mol.bonds and the other interaction lists keep the original atoms.
    renamed = AtomType("c3_", old["c3"].mass, old["c3"].ACOEF, old["c3"].BCOEF)
    molecule.atomTypesGromacs = [renamed if t.atomTypeName == "c3" else t for t in molecule.atomTypesGromacs]
    atoms_gromacs = []
    for a in molecule.atomsGromacs:
        if a.atomType.atomTypeName != "c3":
            atoms_gromacs.append(a)
            continue
        copy = Atom(a.atomName, renamed, a.id, a.resid, a.mass, a.charge, a.coords)
        copy.cgnr = a.cgnr
        atoms_gromacs.append(copy)
    molecule.atomsGromacs = atoms_gromacs

    write_ffa(molecule)
    addon = Path(f"{molecule.baseName}.ffa")

    atp = {line.split()[0] for line in addon.joinpath("atomtypes.atp").read_text().splitlines() if line.strip()}
    assert "c3_" in atp and "c3" not in atp
    rtp_types = {line.split()[1] for line in parse_sections(addon / "K11.rtp")["atoms"]}
    assert "c3_" in rtp_types and "c3" not in rtp_types

    bonded = parse_sections(addon / "ffbonded.itp")
    used = set()
    for section, n_types in (("bondtypes", 2), ("angletypes", 3), ("dihedraltypes", 4)):
        for line in bonded[section]:
            used.update(line.split()[:n_types])
    assert used, "no bonded types written"
    assert "c3_" in used and "c3" not in used, f"stale type names in {used}"


def test_addon_rejects_multi_residue_solute(janitor: list[str]) -> None:
    """A multi-residue solute cannot be represented by a single-residue addon."""
    molecule = MolTopol(acFileTop="glycam_exe.prmtop", acFileXyz="glycam_exe.inpcrd", ffa=True)
    with pytest.raises(UnsupportedTopologyError, match="exactly one solute residue"):
        molecule.writeGromacsTopolFiles()


def test_addon_rejects_duplicate_ligand_copies(janitor: list[str]) -> None:
    """The single-residue check counts residues, not residue names."""
    molecule = parse_k11(janitor)
    label = molecule.residueLabel[molecule.atomsGromacs[0].resid]
    resid = new_resid(molecule, label)
    copies = [
        Atom(a.atomName, a.atomType, 90000 + a.id, resid, a.mass, a.charge, a.coords) for a in molecule.atomsGromacs
    ]
    molecule.atomsGromacs = [*molecule.atomsGromacs, *copies]
    with pytest.raises(UnsupportedTopologyError, match="exactly one solute residue"):
        write_ffa(molecule)


def test_rtp_atom_names_are_unique(janitor: list[str]) -> None:
    """The residue topology lists every atom name exactly once."""
    molecule, addon = write_addon("K11")
    janitor.append(molecule.absHomeDir)
    names = [line.split()[0] for line in parse_sections(addon / "K11.rtp")["atoms"]]
    assert len(names) == len(set(names))


def test_hdb_covers_every_hydrogen(janitor: list[str]) -> None:
    """The hydrogen database covers every ligand hydrogen with entries pdb2gmx can apply."""
    molecule, addon = write_addon("K11")
    janitor.append(molecule.absHomeDir)
    lines = [line for line in (addon / "K11.hdb").read_text().splitlines() if line.strip()]
    # The GROMACS hdb reader does not support comments.
    assert not any(line.lstrip().startswith(";") for line in lines)
    res, count = lines[0].split("\t")
    assert res == "K11"
    entries = [line.split("\t") for line in lines[1 : 1 + int(count)]]
    assert len(entries) == int(count)
    # Number of control atoms per hydrogen addition type (GROMACS ncontrol[]).
    n_control = {1: 3, 2: 3, 3: 3, 4: 3, 5: 4, 6: 3}
    solute = solute_atoms(molecule)
    n_hydrogens = len([a for a in solute if a.atomName.startswith("H")])
    assert sum(int(e[0]) for e in entries) == n_hydrogens
    # K11's hydrogen names already follow the <stem><number> convention.
    assert not (addon / "K11.arn").exists()
    rtp = parse_sections(addon / "K11.rtp")
    rtp_names = {line.split()[0] for line in rtp["atoms"]}
    bonded = {}
    for line in rtp["bonds"]:
        first, second = line.split()[:2]
        bonded.setdefault(first, set()).add(second)
        bonded.setdefault(second, set()).add(first)
    for e in entries:
        n_h, h_type, stem, node = int(e[0]), int(e[1]), e[2], e[3]
        assert 1 <= h_type <= 6 and n_h >= 1
        # nh tp stem atom + the control atoms of the type
        assert len(e) == 3 + n_control[h_type]
        assert node in rtp_names
        assert all(control in rtp_names for control in e[4:])
        if n_h == 1:
            # A single-hydrogen entry names the atom itself.
            assert stem in bonded.get(node, set())
        else:
            # Multi-hydrogen entries give a stem; pdb2gmx matches the <stem><number>
            # names bonded to the attachment atom in the residue topology.
            matches = [n for n in bonded.get(node, set()) if n.startswith(stem) and n[len(stem) :].isdigit()]
            assert len(matches) == n_h


def test_rename_hydrogens_renames_letter_suffixed_groups() -> None:
    """Groups whose names do not follow <stem><number> are renamed to H<heavy><n>."""
    from acpype.ffa import _rename_hydrogens

    atoms = {"LIG": [("C5", "c3", 0.0), ("H5A", "h1", 0.0), ("H5E", "h1", 0.0), ("C4", "c3", 0.0)]}
    bonds = {"LIG": [(1, 2), (1, 3), (1, 4)]}
    impropers = {"LIG": [("C5", "H5A", "C4", "H5E")]}
    warns: list[str] = []
    atoms, impropers, renames = _rename_hydrogens(atoms, bonds, impropers, warns.append)
    assert renames == {"LIG": {"H5A": "H51", "H5E": "H52"}}
    assert [at[0] for at in atoms["LIG"]] == ["C5", "H51", "H52", "C4"]
    assert impropers["LIG"] == [("C5", "H51", "C4", "H52")]
    assert warns == []
    assert len({at[0] for at in atoms["LIG"]}) == len(atoms["LIG"])


def test_rename_hydrogens_keeps_names_unique_across_groups() -> None:
    """Renaming several groups never produces duplicate atom names in the residue."""
    from acpype.ffa import _rename_hydrogens

    atoms = {
        "LIG": [
            ("C5", "c3", 0.0),
            ("H5A", "h1", 0.0),
            ("H5E", "h1", 0.0),
            ("C12", "c3", 0.0),
            ("H12A", "h1", 0.0),
            ("H12E", "h1", 0.0),
        ]
    }
    bonds = {"LIG": [(1, 2), (1, 3), (4, 5), (4, 6)]}
    warns: list[str] = []
    atoms, _, renames = _rename_hydrogens(atoms, bonds, None, warns.append)
    names = [at[0] for at in atoms["LIG"]]
    assert len(names) == len(set(names))
    assert renames == {"LIG": {"H5A": "H51", "H5E": "H52", "H12A": "H121", "H12E": "H122"}}
    assert warns == []


def test_rename_hydrogens_picks_free_names_on_clash() -> None:
    """A group whose conventional new names are taken gets the next free indices."""
    from acpype.ffa import _rename_hydrogens

    atoms = {
        "LIG": [
            ("C5", "c3", 0.0),
            ("H5A", "h1", 0.0),
            ("H5E", "h1", 0.0),
            ("C4", "c3", 0.0),
            ("H51", "h1", 0.0),
        ]
    }
    bonds = {"LIG": [(1, 2), (1, 3), (4, 5)]}
    warns: list[str] = []
    atoms, _, renames = _rename_hydrogens(atoms, bonds, None, warns.append)
    # H51 is taken by the C4 hydrogen, so the group on C5 moves to H52/H53.
    assert renames == {"LIG": {"H5A": "H52", "H5E": "H53"}}
    names = [at[0] for at in atoms["LIG"]]
    assert names == ["C5", "H52", "H53", "C4", "H51"]
    assert len(names) == len(set(names))
    assert warns == []


def test_rename_hydrogens_handles_element_symbol_names() -> None:
    """Degenerate tleap names (H, H1, ... on element-symbol carbons) still get entries."""
    from acpype.ffa import _rename_hydrogens, _rtp_to_hdb

    # The shape tleap produces from a PDB whose hydrogens are all called "H":
    # sequential H, H1, H2, ... on element-symbol heavy atoms.
    atoms = {
        "UNL": [
            ("C", "c3", 0.0),
            ("H", "h1", 0.0),
            ("H1", "h1", 0.0),
            ("C1", "c3", 0.0),
            ("H2", "h1", 0.0),
            ("N", "n3", 0.0),
        ]
    }
    bonds = {"UNL": [(1, 2), (1, 3), (1, 4), (1, 6), (4, 5)]}
    warns: list[str] = []
    atoms, _, renames = _rename_hydrogens(atoms, bonds, None, warns.append)
    names = [at[0] for at in atoms["UNL"]]
    assert len(names) == len(set(names))
    # H1/H2 are taken by other hydrogens, so the group on C moves to H3/H4.
    assert renames == {"UNL": {"H": "H3", "H1": "H4"}}
    assert warns == []
    # The renamed group now yields a hydrogen database entry.
    entries = _rtp_to_hdb(atoms, bonds, None, warns.append)["UNL"]
    assert (2, 6, "H", "C", "C1", "N") in entries
    assert (1, 2, "H2", "C1", "C", "N") in entries
    assert sum(e[0] for e in entries) == 3
