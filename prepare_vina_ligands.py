import argparse
import os
import re

from rdkit import Chem
from rdkit.Chem import AllChem
from meeko import MoleculePreparation, PDBQTWriterLegacy


def make_normal_name(name, number):
    if name is None or name.strip() == "":
        name = "ligand_" + str(number)
    name = name.strip()
    name = re.sub(r"[^A-Za-z0-9_.-]", "_", name)
    return name


def get_name(mol, number):
    # In sdf files names can be stored in different fields
    if mol.HasProp("name"):
        return mol.GetProp("name")
    if mol.HasProp("_Name"):
        return mol.GetProp("_Name")
    if mol.HasProp("Name"):
        return mol.GetProp("Name")
    return "ligand_" + str(number)


def read_sdf(filename):
    suppl = Chem.SDMolSupplier(filename, removeHs=False)
    mols = []

    i = 1
    for mol in suppl:
        if mol is None:
            print("bad molecule in sdf, number", i)
            i += 1
            continue
        mols.append((mol, get_name(mol, i)))
        i += 1

    return mols


def read_smi(filename, has_header=True):
    mols = []

    with open(filename, "r", encoding="utf-8") as f:
        lines = f.readlines()

    if has_header and len(lines) > 0:
        lines = lines[1:]

    n = 1
    for line in lines:
        line = line.strip()
        if line == "":
            continue

        parts = line.split()
        smiles = parts[0]
        if len(parts) > 1:
            name = parts[1]
        else:
            name = "ligand_" + str(n)

        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            print("bad smiles:", smiles)
        else:
            mol.SetProp("_Name", name)
            mols.append((mol, name))

        n += 1

    return mols


def molecule_has_3d(mol):
    if mol.GetNumConformers() == 0:
        return False

    conf = mol.GetConformer()
    if not conf.Is3D():
        return False

    # Sometimes sdf contains only 2D coordinates. Check z coordinates too.
    z = []
    for i in range(mol.GetNumAtoms()):
        z.append(conf.GetAtomPosition(i).z)

    if max(z) - min(z) < 0.001:
        return False

    return True


def make_3d_molecule(mol, seed, do_optimize=True):
    mol = Chem.Mol(mol)
    Chem.SanitizeMol(mol)

    if molecule_has_3d(mol):
        mol = Chem.AddHs(mol, addCoords=True)
    else:
        mol = Chem.AddHs(mol)
        params = AllChem.ETKDGv3()
        params.randomSeed = seed

        res = AllChem.EmbedMolecule(mol, params)
        if res != 0:
            print("normal embedding failed, trying random coordinates")
            params.useRandomCoords = True
            res = AllChem.EmbedMolecule(mol, params)

        if res != 0:
            raise Exception("cannot make 3d coordinates")

    if do_optimize:
        try:
            if AllChem.MMFFHasAllMoleculeParams(mol):
                AllChem.MMFFOptimizeMolecule(mol, maxIters=500)
            else:
                AllChem.UFFOptimizeMolecule(mol, maxIters=500)
        except Exception as e:
            print("optimization problem:", e)

    return mol


def save_pdbqt(mol, filename, flexible_rings=True):
    # min_ring_size=6 is used to make large aliphatic rings flexible
    prep = MoleculePreparation(
        rigid_macrocycles=not flexible_rings,
        min_ring_size=6,
    )

    setup = prep.prepare(mol)
    pdbqt_string, ok, error = PDBQTWriterLegacy.write_string(setup[0])

    if not ok:
        raise Exception(error)

    with open(filename, "w", encoding="utf-8") as f:
        f.write(pdbqt_string)


def convert_all(mols, output_dir, seed=1, optimize=True, flexible_rings=True):
    if not os.path.exists(output_dir):
        os.makedirs(output_dir)

    good = 0
    bad = 0

    for i, item in enumerate(mols):
        mol = item[0]
        name = make_normal_name(item[1], i + 1)
        out_file = os.path.join(output_dir, name + ".pdbqt")

        try:
            mol3d = make_3d_molecule(mol, seed + i, optimize)
            save_pdbqt(mol3d, out_file, flexible_rings)
            good += 1
        except Exception as e:
            print("failed:", name, e)
            bad += 1

    print("Converted", good, "ligand(s), failed", bad)
    return bad


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--sdf", action="append", default=[])
    parser.add_argument("--smi", action="append", default=[])
    parser.add_argument("-o", "--output-dir", required=True)
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--no-optimize", action="store_true")
    parser.add_argument("--no-flexible-rings", action="store_true")
    parser.add_argument("--no-smi-header", action="store_true")
    parser.add_argument("-v", "--verbose", action="store_true")
    args = parser.parse_args()

    if len(args.sdf) == 0 and len(args.smi) == 0:
        print("No input files")
        return 1

    all_mols = []

    for sdf_file in args.sdf:
        all_mols += read_sdf(sdf_file)

    for smi_file in args.smi:
        all_mols += read_smi(smi_file, has_header=not args.no_smi_header)

    return convert_all(
        all_mols,
        args.output_dir,
        seed=args.seed,
        optimize=not args.no_optimize,
        flexible_rings=not args.no_flexible_rings,
    )


if __name__ == "__main__":
    exit(main())
