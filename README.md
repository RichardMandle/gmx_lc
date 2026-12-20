# gmx_lc
Tools and scripts for gromacs simulations of liquid crystals

# GAFF force field tools 
# gau2resp.py
Constructs a Gaussian input file (`.gjf`) to calculate RESP charges at the B3LYP/6-31G(d,p) level

# log2gaff.sh
Takes a Gaussian .log output (optionally with RESP charges) and, via Antechamber and Acpype, obtains GAFF parameters with RESP charges. optionally applies the GAFF-LCFF corrections (10.1039/C7CP07496D, 10.1039/C5CP03702F). 
Also optionally adds parameters for alkylsilanes from Dong et al (10.1039/D1CP01169C). Calls a few smaller python scripts (`gaff_lcff.py`, `silane.py`).


# Gromacs Workflow Tools
## setup.sh
A bash script for simulation setup and scheduling equilibration (4 steps; 1000, 100, 10 and 1 kj E tolerence), NVE equilibration, NVT equilibration, (optional) electric field poling, production MD simulation. It expects you to have generated your initial configuration using acpype (https://github.com/alanwilter/acpype) and will use the *_GMX.gro file as the initial configuration, the *_GMX.top file as the basis of the topoloy file, and the *_GMX.itp file as the force field. The script _will submit jobs to the SLURM queue_ unless you pass the ```-s``` flag. <br><br>

A few optional arguments:<br>
        ```-n```: number of mols to insert into initigal configuration<br>
        ```-b```: initial box size (too small and they won't all fit)<br>
        ```-t```: number of tries when filling box<br>
        ```-k```: production MD run temperature (in K)<br>
        ```-v```: flag for GROMACS version; normally will just load the "default" on your HPC via "module load"<br>
        ```-e```: flag to enable field-based simulation - if enabled will apply a big electric field to "pole" the simulation between the NVT equilibration and production MD simulation (i.e. polar order)<br>
        ```-s```: flag to only prepare simulation but not submit jobs - if called, will just write inputs.<br>
        
Example:<br>
First, put the output of acpype in your current directory. Then:<br>
```bash $HOME/gromacs_sh_files/setup.sh -n 2000 -b 20 -t 50 -e -k 400```<br>
This sets up a simulation of 2000 molecules in an initial box of 20 nm^3 with up to 50 tries. An electric field is applied (-e). The temperature to be used is 400k. 

Notes:<br>
You can edit the .mdp files for additional control over the simulations. By default, we are using anisotropic pressure coupling with a V-rescale thermostat. We offload as much of the computation to L40 GPUs as possible. 

## t_sweep_setup.sh
Takes a equilibrated .gro file and builds identical production MD simulations with different temperatures in a range given by -tmax and -tmin and -tstep.

Both `setup.sh` and `t_sweep_setup.sh` submit a chain of jobs to the HPC scheduler, the parameters/scripts for which are kept in the following directories:

### gromacs_mdp_files/
Contains mdp files for energy minimisation steps, equilibration (NVE, NVT, NPT), electric field biasing, and production MD. 

### gromacs_sh_files/
Contains .sh files for job submission through `slurm`

### gromacs_grompp_files/
Contains small .sh files to submit to slurm which make calls to `gmx grompp` to build the various simulation steps.

# Simulation Analysis Tools
## lcmd.py
Python script for analysis of molecular dynamics trajectories of liquid crystalline phases / materials. 
Computes the P1 (```-p1```), P2 (```-p2```), and P4 (```-p4```) order paramters. Can compute spontaneous polarisation (```-ps```). 
Requires mdtraj (P2, P4) and gromacs (P1, Ps) to be installed. 
