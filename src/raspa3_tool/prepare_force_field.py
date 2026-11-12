# generates RASPA3 force field json file
# includes atoms in cif file, and contents from pseudo_atoms.def in RASPA2 settings
import re
import json
from .pacman_charge import clear_charge_and_pacman
from importlib.resources import files
import os
import shutil

def load_package_json(*path_parts):
    path = files("raspa3_tool").joinpath("data", *path_parts)
    return json.loads(path.read_text(encoding="utf-8"))

atomic_weights = load_package_json(
    "atomic_weights", "atomic_weights_IUPAC.json"
)

def prepare_files_for_simulations(cif_file_name, gases, simulation_dir, MOF_force_field = "UFF4MOF", cutoff = 12.8, grid_interpolation = False, pacman_path_from = None, grid_information = None):
    """
    given a cif file, and gases as absorbants
    generate the files needed for GCMC simulation in RASPA3
    1. pacman charge calculations
    2. force_field file, including atoms in the framework and atoms in gas
    3. gas json files
    """
    MOF_name = os.path.basename(cif_file_name).replace(".cif","")
    if MOF_name.__contains__("pacman"):
        MOF_name = MOF_name.replace("_pacman", "")
    if not os.path.isdir(simulation_dir):
        os.makedirs(simulation_dir)

    # 1. pacman charge
    pacman_filename =f"{simulation_dir}/{MOF_name}_pacman.cif"

    if pacman_path_from:
        shutil.copy(pacman_path_from, pacman_filename)
    else:
        clear_charge_and_pacman(cif_file_name, simulation_dir)

    # 2. force_field
    generate_force_field(pacman_filename, simulation_dir, gases, MOF_force_field, cutoff, grid_interpolation, grid_information)

    # 3. absorbates json files
    truncate_gas_json_files(simulation_dir, gases)
    return

def parse_cif_file(cif_filename):
    """
    Parse atomic partial charges from a CIF file.

    Reads the atom-site data from a CIF file and extracts atomic labels
    and their corresponding partial charges using the
    `_atom_site_label` and `_atom_site_charge` columns.

    Args:
        cif_filename (str or pathlib.Path): Path to the input CIF file.

    Returns:
        dict[str, float]: Dictionary mapping atomic labels (element) to their
        corresponding partial charges.
    """
    with open(cif_filename, "r") as f:
        lines = f.read().splitlines() 

    atom_cols = []
    atom_infos = dict()
    start_charge_reading = False

    atom_label_idx, atom_charge_idx = None, None
    for line in lines:
        s = line.strip()
        
        if s.startswith("_atom_"):
            atom_cols.append(s)
            if s.startswith("_atom_site_charge"):
                start_charge_reading = True
                atom_charge_idx = len(atom_cols)-1
                continue
            if s.startswith("_atom_site_label"):
                atom_label_idx = len(atom_cols)-1
            continue

        if start_charge_reading:
            parts = s.split()
            if len(parts) != len(atom_cols):
                return atom_infos
            atom_infos[parts[atom_label_idx]] = float(parts[atom_charge_idx])

    return atom_infos



def generate_force_field(cif_file_name, output_dir, gases, MOF_force_field, cutoff = 12.8, grid_interpolation = False, grid_information = None):
    """
    Generate a RASPA3 force-field configuration for a MOF–adsorbate system.

    Constructs a force-field dictionary containing mixing rules, van der Waals
    settings, pseudo-atom definitions, and self-interaction parameters for
    the MOF framework and specified gas molecules. Optionally enables
    interpolation grids for van der Waals and Coulomb interactions.

    The resulting configuration is saved as `force_field.json` in the
    specified output directory.

    Args:
        cif_file_name (str or pathlib.Path): Path to the MOF CIF file
            containing atomic labels and partial charges.
        dir (str or pathlib.Path): Directory in which to save the
            generated force-field configuration.
        gases (list[str]): Names of adsorbate molecules whose parameters
            are stored in `absorbates/{gas}.json`.
        MOF_force_field (str): Framework force-field identifier passed to
            `generate_selfInteractions_cifs`.
        grid_interpolation (bool, optional): Whether to enable interpolation
            grids for van der Waals and Coulomb interactions.
            Defaults to False.
        grid_information (dict, optional): Dictionary containing custom
            interpolation grid settings. Provided values override the default
            settings when `grid_interpolation=True`. Supported keys include:

            - `UseInterpolationGrids` (list[str]): Adsorbate atom types for
            which interpolation grids are generated. Defaults to the unique
            atom types listed in the adsorbates' `selfInteractions`.
            - `SpacingVDWGrid` (float): Spacing of the van der Waals
            interpolation grid in Å. Defaults to 0.15.
            - `SpacingCoulombGrid` (float): Spacing of the Coulomb
            interpolation grid in Å. Defaults to 0.15.
            - `NumberOfGridTestPoints` (int): Number of test points used
            to evaluate interpolation accuracy. Defaults to 100000.
            - `InterpolationScheme` (int): Interpolation scheme.
            Supported values are 1 (energy), 3 (energy and forces),
            and 5 (energy, forces, and Hessian). Defaults to 3.

            If None, all default grid settings are used.
            This argument has no effect when `grid_interpolation=False`.
            Defaults to None.

    Returns:
        None: Writes the force-field configuration to
        `force_field.json` without returning a value.
    """

    # foundation
    force_field_dict = {
        "MixingRule" : "Lorentz-Berthelot",
        "TruncationMethod" : "shifted",
        "TailCorrections" : False,
        "CutOffVDW" : cutoff,
    }

    # grid
    if grid_interpolation:
        gas_atom_with_LJ = []
        for gas in gases:
                gas_data = load_package_json("absorbates", f"{gas}.json")
                gas_atom_with_LJ.extend(list(map(lambda x:x["name"], gas_data["selfInteractions"]))[:])

        default_grid_information = {
            "UseInterpolationGrids": list(set(gas_atom_with_LJ[:])),
            "SpacingVDWGrid": 0.15, # RASPA3 default
            "SpacingCoulombGrid": 0.15, # RASPA3 default
            "NumberOfGridTestPoints": 100000, # RASPA3 default
            "InterpolationScheme": 3, # 1: energy, 3: energy+force, 5: energy+force+Hessian
        }

        if grid_information is not None:
            default_grid_information.update(grid_information)

        force_field_dict.update(default_grid_information)

    # pseudoAtoms (cifs, gases)
    cif_atom_infos = parse_cif_file(cif_file_name)
    full_pseudoAtoms_list = generate_pseudoatoms_cifs(cif_atom_infos)
    for gas in gases:
        gas_data = load_package_json("absorbates", f"{gas}.json")
        full_pseudoAtoms_list.extend(gas_data["charges"])
    force_field_dict["PseudoAtoms"] = full_pseudoAtoms_list

    # interactions (cifs, gases)
    full_selfInteractions_list = generate_selfInteractions_cifs(list(cif_atom_infos.keys()), MOF_force_field)
    for gas in gases:
        gas_data = load_package_json("absorbates", f"{gas}.json")
        full_selfInteractions_list.extend(gas_data["selfInteractions"])
    force_field_dict["selfInteractions"] = full_selfInteractions_list

    # write the curated dictionary to force_field.json
    with open(f"{output_dir}/force_field.json", "w") as f:
        json.dump(force_field_dict, f, indent = 2, ensure_ascii=False)

def generate_pseudoatoms_cifs(atom_name_and_charge_list: dict):
    """
    expect to take in dict that has {atom name: atom charge} of the cif file
    """
    pseudoatoms_data = []
    for atom_name, atom_charge in atom_name_and_charge_list.items():
        element_symbol = re.match(r"[A-Z][a-z]?", atom_name).group()
        pseudoatoms_data.append({"name": atom_name,
                                 "framework": True,
                                 "print_to_output": True,
                                 "element": element_symbol,
                                 "print_as": element_symbol,
                                 "mass": atomic_weights[element_symbol],
                                 "charge": atom_charge})
    return pseudoatoms_data

def generate_selfInteractions_cifs(atom_list: list, MOF_force_field: str):
    selfInteractions_data = []

    force_field_LJ_params = load_package_json(
        "force_field", f"{MOF_force_field}.json"
    )

    for atom_name in atom_list:
        element_symbol = re.match(r"[A-Z][a-z]?", atom_name).group()
        selfInteractions_data.append({"name": atom_name,
                                      "type": "lennard-jones",
                                      "parameters": force_field_LJ_params["params"][element_symbol], 
                                      "source": force_field_LJ_params.get("source", f"unspecified source for {MOF_force_field}, check data/force_field/{MOF_force_field}.json")})
        
    return selfInteractions_data

def truncate_gas_json_files(dir, gases):
    for gas in gases:
        gas_data = load_package_json("absorbates", f"{gas}.json")
        truncated_gas_data = {k:gas_data[k] for k in  ["CriticalTemperature", "CriticalPressure", "AcentricFactor", "pseudoAtoms"]}
        gas_name = gas.split("_")[0]
        with open(f"{dir}/{gas_name}.json", "w") as g:
            json.dump(truncated_gas_data, g, indent=2, ensure_ascii=False)



        

