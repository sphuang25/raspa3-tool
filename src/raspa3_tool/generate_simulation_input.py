import os
import json
import numpy as np

def unitcell_dimension(MOF_pathname, cutoff = 12.8):
    """
    Calculate the minimum unit-cell replication factors for a MOF simulation. 
    To be placed in simulation file.

    Args:
        MOF_pathname (str or pathlib.Path): Path to the MOF CIF file
            containing unit-cell lengths and angles.
        cutoff (float, optional): Nonbonded interaction cutoff distance
            in Å. The replicated simulation cell must have perpendicular
            widths of at least twice this value. Defaults to 12.8 Å.

    Returns:
        list[int]: Minimum replication factors [na, nb, nc] along the
        three lattice vectors, respectively.
    """
    with open(MOF_pathname, 'r') as cif:
            mof_cif= cif.read()
    for line in mof_cif.split("\n"):
        if "_cell_length_a" in line:
            length_a = line.split()[1] # unit cell vector
            length_a =float(length_a) # string to float
        if "_cell_length_b" in line:
            length_b = line.split()[1]
            length_b = float(length_b)
        if "_cell_length_c" in line:
            length_c= line.split()[1]
            length_c= float(length_c)
        if "_cell_angle_alpha" in line:
            alpha = line.split()[1]
            alpha = float(alpha)
        if "_cell_angle_beta" in line:
            beta= line.split()[1]
            beta= float(beta)
        if "_cell_angle_gamma" in line:
            gamma = line.split()[1]
            gamma = float(gamma)
    
    #Convert cif information to unit_cell vectors
    ax = length_a
    ay = 0.0
    az = 0.0
    bx = length_b * np.cos(gamma * np.pi / 180.0)
    by = length_b * np.sin(gamma * np.pi / 180.0)
    bz = 0.0
    cx = length_c * np.cos(beta * np.pi / 180.0)
    cy = (length_c * length_b * np.cos(alpha * np.pi /180.0) - bx * cx) / by
    cz = (length_c ** 2 - cx ** 2 - cy ** 2) ** 0.5
    
    unit_cell =  np.asarray([[ax, ay, az],[bx, by, bz], [cx, cy, cz]])
    #Unit cell vectors
    A = unit_cell[0]
    B = unit_cell[1]
    C = unit_cell[2]
    #minimum distances between unit cell faces
    Wa = np.divide(np.linalg.norm(np.dot(np.cross(B,C),A)), np.linalg.norm(np.cross(B,C)))
    Wb = np.divide(np.linalg.norm(np.dot(np.cross(C,A),B)), np.linalg.norm(np.cross(C,A)))
    Wc = np.divide(np.linalg.norm(np.dot(np.cross(A,B),C)), np.linalg.norm(np.cross(A,B)))

    uc_x = int(np.ceil(cutoff/(0.5*Wa)))
    uc_y = int(np.ceil(cutoff/(0.5*Wb)))
    uc_z = int(np.ceil(cutoff/(0.5*Wc)))
    return [uc_x, uc_y, uc_z]


def generate_simulation(MOF_name, temperature, pressure, gas_and_fractions, simulation_dir, 
                        cutoff = 12.8,
                        cycle_number = (20000, 50000, 200000), 
                        CFCMC = False,
                        gas_simulation_info = None, 
                        print_every = 1000):
    """
    Generate a RASPA3 Monte Carlo simulation configuration.

    Creates a simulation.json file for gas adsorption in a MOF framework.
    Supports conventional GCMC and CFCMC-CBMC simulations with customizable
    Monte Carlo move probabilities and initial molecule counts.

    Parameters
    ----------
    MOF_name : str
        Name of the MOF. The file `{MOF_name}_pacman.cif` must exist
        in `simulation_dir`.
    temperature : float
        Simulation temperature in K.
    pressure : float
        External pressure in Pa.
    gas_and_fractions : dict[str, float]
        Mapping of gas names to molar fractions, such as
        {"co2": 0.15, "n2": 0.85}.
        Fractions are normalized automatically.
    simulation_dir : str or pathlib.Path
        Directory containing the MOF CIF file and where simulation.json
        will be saved.
    cycle_number : tuple[int, int, int], optional
        Number of initialization, equilibration, and production cycles,
        respectively. Defaults to (20000, 50000, 200000).
    CFCMC : bool, optional
        Whether to enable CFCMC-CBMC swap moves alongside conventional
        swap moves. Defaults to False.
    gas_simulation_info : dict[str, dict], optional
        Additional settings for individual gas components.
        Each gas-specific dictionary overrides the default settings.
        Defaults to None.
    print_every : int, optional
        Number of Monte Carlo cycles between output reports.
        Defaults to 1000.

    Returns
    -------
    None
        Writes simulation.json to the specified simulation directory.
    """

    MOF_pacman_pathname = f"{simulation_dir}/{MOF_name}_pacman.cif"
    if not os.path.exists(MOF_pacman_pathname):
        raise FileNotFoundError(f"{MOF_pacman_pathname} cannot be found.")
    
    simulation_dict = {
    "SimulationType" : "MonteCarlo",
    "NumberOfInitializationCycles" : cycle_number[0],
    "NumberOfEquilibrationCycles": cycle_number[1],
    "NumberOfProductionCycles" : cycle_number[2],
    "PrintEvery" : print_every,
    "Systems" : [{
        "Type" : "Framework",
        "Name" : f"{MOF_name}_pacman",
        "NumberOfUnitCells" : unitcell_dimension(MOF_pacman_pathname, cutoff),
        "ChargeMethod" : "Ewald",
        "ExternalTemperature" : temperature,
        "ExternalPressure" : pressure
        }
    ]
    }

    total_frac = sum(gas_and_fractions.values())
    components = []

    if gas_simulation_info is None:
        gas_simulation_info = {}
    for gas, frac in gas_and_fractions.items():

        if CFCMC:
            dict_this_gas = {
            "Name" : gas,
            "MolFraction": frac/total_frac,
            "TranslationProbability" : 1.0,
            "RotationProbability" : 1.0,
            "ReinsertionProbability" : 1.0,
            "SwapProbability" : 0.5,
            "CFCMC_CBMC_SwapProbability" : 0.5, 
            "CreateNumberOfMolecules" : 0}
            # "CreateNumberOfMolecules" : 100 if gas != "hcl" else 5}

        else:
            dict_this_gas = {
            "Name" : gas,
            "MolFraction": frac/total_frac,
            "TranslationProbability" : 1.0,
            "RotationProbability" : 1.0,
            "ReinsertionProbability" : 1.0,
            "SwapProbability" : 1.0,
            "WidomProbability" : 1.0,
            "CreateNumberOfMolecules" : 0
            }

        if gas in gas_simulation_info:
            dict_this_gas.update(gas_simulation_info[gas])
        components.append(dict_this_gas)
        
    simulation_dict["Components"] = components

    with open(f"{simulation_dir}/simulation.json", "w") as f:
        json.dump(simulation_dict, f, indent=2)