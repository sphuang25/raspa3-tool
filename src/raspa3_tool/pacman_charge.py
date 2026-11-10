import os
import shutil

from PACMANCharge import pmcharge

PACMAN_CHARGE_TYPE = "DDEC6"
PACMAN_DIGITS = 10
PACMAN_ATOM_TYPE = True
PACMAN_NEUTRAL = True
PACMAN_KEEP_CONN = True

def clean_cif_partial_charge(cif_path):
    """
    Remove the atom-type partial charge column from a CIF file.

    Identifies the `_atom_type_partial_charge` field in a CIF loop and
    removes its declaration and the last value from each corresponding
    data row. The modified content overwrites the original CIF file.

    Args:
        cif_path (str or pathlib.Path): Path to the CIF file to modify.

    Returns:
        None: The CIF file is modified in place.

    Notes:
        Assumes that `_atom_type_partial_charge` is the last column
        in its loop and that data values are whitespace-separated.
        Other CIF content is intended to remain unchanged.
    """
    with open(cif_path, "r") as f:
        lines = f.read().splitlines() 
    new = []
    in_loop = False
    remove_pc = False
    atom_cols = []

    for line in lines:
        s = line.strip()
        if s.startswith("loop_"):
            in_loop = True
            remove_pc = False
            atom_cols = []
            new.append(line)
            continue
        if in_loop and s.startswith("_atom_"):
            atom_cols.append(s)
            if s.startswith("_atom_type_partial_charge"):
                remove_pc = True
                continue
            new.append(line)
            continue

        if in_loop and not s.startswith("_"):
            if remove_pc:
                parts = s.split()
                if len(parts) >= len(atom_cols):
                    parts = parts[:-1]
                new.append(" ".join(parts))
            else:
                new.append(line)
            continue
        new.append(line)
    with open(cif_path, "w") as f:
        f.write("\n".join(new) + "\n")

def run_pacman(cif_path):
    """
    Predict atomic partial charges for a CIF structure using PACMAN.

    Runs PACMAN charge assignment with the predefined configuration
    parameters for charge type, numerical precision, atom typing,
    charge neutrality, and connectivity preservation. 

    Args:
        cif_path (str or pathlib.Path): Path to the input CIF file.

    Returns:
        None: No value is explicitly returned. PACMAN handles the
        generation of charge-assigned output files.
    """
    pmcharge.predict(
        cif_file=cif_path,
        charge_type=PACMAN_CHARGE_TYPE,
        digits=PACMAN_DIGITS,
        atom_type=PACMAN_ATOM_TYPE,
        neutral=PACMAN_NEUTRAL,
        keep_connect=PACMAN_KEEP_CONN,
    )


def clear_charge_and_pacman(cif_path, output_dir=None):
    """
    Remove existing partial charges and reassign charges using PACMAN.

    If output_dir is provided, copies the CIF file to that directory
    before processing. Otherwise, modifies the original CIF file in place.

    Args:
        cif_path (str or pathlib.Path): Path to the input CIF file.
        output_dir (str or pathlib.Path, optional): Directory in which
            to process the CIF file. If None, processes the original file
            in place. Defaults to None.

    Returns:
        str: Path to the CIF file passed to PACMAN.
    """
    cif_path = os.path.abspath(cif_path)

    if output_dir is not None:
        os.makedirs(output_dir, exist_ok=True)
        output_path = os.path.join(output_dir, os.path.basename(cif_path))

        if os.path.abspath(output_path) != cif_path:
            shutil.copy2(cif_path, output_path)
    else:
        output_path = cif_path

    clean_cif_partial_charge(output_path)
    run_pacman(output_path)

    return output_path


