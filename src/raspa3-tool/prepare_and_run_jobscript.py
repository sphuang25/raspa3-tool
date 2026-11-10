import json
import glob
import os
import subprocess
import shutil

# with open(f"/home/sphuang/orcd/pool/ternary_with_HCl_trial_1102/20_MOFs_to_compare.json", "r") as f:
#     MOF_names_to_simulate = json.load(f)
# MOFs_to_simulate = list(map(lambda x: f"/home/sphuang/orcd/pool/calf20_comparison_v2_0925/CIF_pacman_calculations/cifs_pacman/{x}.cif", MOF_names_to_simulate))

def single_simulation_job(simulation_dir, 
                              task_name,
                              submit_job = False,
                              out_logname = "out",
                              err_logname = "err",
                              partition = "ou_cheme",
                              memory = 4,
                              time = "2-12:00:00"):
    """
    Generate and submit a Slurm job for a RASPA3 simulation.

    Creates a `job.sh` script in the specified simulation directory and
    submits it using `sbatch`. The RASPA3 executable is run from the
    simulation directory with predefined resource settings.

    Parameters
    ----------
    simulation_dir : str or pathlib.Path
        Directory containing the RASPA3 simulation files.
        Relative paths are resolved from the current working directory.
    task_name : str
        Name of the Slurm job.
    out_logname : str, optional
        Filename prefix for the standard output log.
        Defaults to "out".
    err_logname : str, optional
        Filename prefix for the standard error log.
        Defaults to "err".
    partition : str, optional
        Slurm partition to submit the job to.
        Defaults to "ou_cheme".
    memory : int or float, optional
        Total memory requested for the job in GB.
        Defaults to 4.
    time : str, optional
        Maximum walltime for the job in D-HH:MM:SS format.
        Defaults to "2-12:00:00".

    Returns
    -------
    None
        Writes `job.sh` to the simulation directory and submits the
        job using `sbatch`.

    Raises
    ------
    subprocess.CalledProcessError
        If the Slurm job submission fails.

    Notes
    -----
    The job requests one node, one task, and one CPU per task.
    The RASPA_DIR environment variable is set to a predefined path.
    """
    
    job_string = "#!/bin/bash\n"
    job_string += f"#SBATCH --job-name={task_name}\n"
    job_string += f"#SBATCH --output={out_logname}.log\n"
    job_string += f"#SBATCH --error={err_logname}.log\n"
    job_string += "#SBATCH -N 1\n"
    job_string += "#SBATCH --ntasks-per-node=1\n"
    job_string += "#SBATCH --cpus-per-task=1\n"
    job_string += f"#SBATCH -p {partition}\n"
    job_string += f"#SBATCH --mem={memory}GB\n"
    job_string += f"#SBATCH -t {time}\n"
    
    job_string += "\nexport RASPA_DIR=/home/sphuang/.conda/envs/raspa3_source\n"
    job_string += "raspa3"

    with open(f"{simulation_dir}/job.sh", "w") as f:
        f.write(job_string)

    if submit_job:
        subprocess.run(
            ["sbatch", "job.sh"],
            cwd=simulation_dir,
            check=True
        )


def batch_simulation_job(simulation_dirs, 
                        task_name,
                        early_stop = False,
                        num_batch = 10,
                        submit_job = False,
                        out_logname = "out",
                        err_logname = "err",
                        partition = "ou_cheme",
                        memory = 4,
                        time = "2-12:00:00"):
    """
    Generate and submit a Slurm job for a RASPA3 simulation.

    Creates a `job.sh` script in the specified simulation directory and
    submits it using `sbatch`. The RASPA3 executable is run from the
    simulation directory with predefined resource settings.

    Parameters
    ----------
    simulation_dir : str or pathlib.Path
        Directory containing the RASPA3 simulation files.
        Relative paths are resolved from the current working directory.
    task_name : str
        Name of the Slurm job.
    out_logname : str, optional
        Filename prefix for the standard output log.
        Defaults to "out".
    err_logname : str, optional
        Filename prefix for the standard error log.
        Defaults to "err".
    partition : str, optional
        Slurm partition to submit the job to.
        Defaults to "ou_cheme".
    memory : int or float, optional
        Total memory requested for the job in GB.
        Defaults to 4.
    time : str, optional
        Maximum walltime for the job in D-HH:MM:SS format.
        Defaults to "2-12:00:00".

    Returns
    -------
    None
        Writes `job.sh` to the simulation directory and submits the
        job using `sbatch`.

    Raises
    ------
    subprocess.CalledProcessError
        If the Slurm job submission fails.

    Notes
    -----
    The job requests one node, one task, and one CPU per task.
    The RASPA_DIR environment variable is set to a predefined path.
    """
    array_range = f"0-{num_batch-1}"
    
    job_string = "#!/bin/bash\n"
    job_string += f"#SBATCH --job-name={task_name}\n"
    job_string += f"#SBATCH --array={array_range}\n"
    job_string += f"#SBATCH --output={out_logname}-%A-%a.out\n"
    job_string += f"#SBATCH --error={err_logname}-%A-%a.err\n"
    job_string += "#SBATCH -N 1\n"
    job_string += "#SBATCH --ntasks-per-node=1\n"
    job_string += "#SBATCH --cpus-per-task=1\n"
    job_string += f"#SBATCH -p {partition}\n"
    job_string += f"#SBATCH --mem={memory}GB\n"
    job_string += f"#SBATCH -t {time}\n"

    job_string += "\nsource ~/.bashrc\n"
    job_string += "conda activate raspa3_source\n"
    job_string += '\necho "Array task: $SLURM_ARRAY_TASK_ID"\n'
    job_string += 'echo "Node: $(hostname)"\n'
    job_string += 'echo "Start: $(date)"\n'
    job_string += f"\npython -u run_RASPA3.py $SLURM_ARRAY_TASK_ID {early_stop}\n"
    job_string += '\necho "End: $(date)"\n'

    with open(f"job_array.sh", "w") as f:
        f.write(job_string)

    if submit_job:
        subprocess.run(
            ["sbatch", "job_array.sh"],
            check=True
        )

    pass # need to work on run_RASPA3.py TODO
    # total_batches = 19 #105
    # total_samples = len(MOF_names_to_simulate)
    # batch_idx = int(sys.argv[1])
    # base_size, remainder = divmod(total_samples, total_batches)
    # start_idx = batch_idx * base_size + min(batch_idx, remainder)
    # end_idx = start_idx + base_size + int(batch_idx < remainder)
    # print(f"Start idx: {start_idx}. End idx: {end_idx}.")

    # with open(f"{simulation_dir}/job.sh", "w") as f:
    #     f.write(job_string)

    # if submit_job:
    #     subprocess.run(
    #         ["sbatch", "job.sh"],
    #         cwd=simulation_dir,
    #         check=True
    #     )





    


        
