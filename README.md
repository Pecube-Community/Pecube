# Pecube version 4.3


This version of Pecube is compatible with the user interface PecubeGUI.

## Installation

Pecube needs compilers to be able to run. Two options for the installation of Pecube are suggested below depending on where Pecube needs to be installed.

### On Local Machine


### On cluster

On High-Performance Computing (HPC) clusters, compilers are often available and we suggest to contact the relevant IT service to learn how to make them available. On HPC, use
the PyPI installation, which does not install fortran compilers (to avoid installation over pre-existing compilers), but compile Pecube with existing compilers. The installation steps are:

1. Download the Pecube release package from github and move it to a working directory of your choice on the HPC
2. go to the working Pecube directory uploaded:
```
cd path_to_the_Pecube_Package_directory
```
4. Install Pecube by writing this command:
```
pip install .
```
4. Pecube is now installed and ready to run.
5. To run a Pecube project, go to the Pecube directory and run (e.g., for EXMP1):
```
./bin/run.sh EXMP1
```
