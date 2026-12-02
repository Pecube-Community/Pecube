# Pecube version 4.3


This version of Pecube is compatible with the user interface PecubeGUI.

## Installation

Pecube is a Fortran90 code that needs compilers to be able to run. To simplify the compilation of the code, while ensuring cross-platform usage and distribution, the installation procedure can now be done via a python environnement. Two options for the installation of Pecube are listed below depending on the target machine Pecube needs to be installed on, after setting up a python environment.

### On Local Machine

To set up an python environment on a local machine, follow the instructions from: [set up python environment](https://docs.python.org/3/library/venv.html)

The current installation uses the PyPI package, that does not include compilers needed to run Pecube. Compilers for runing fortran90 code therefore needs to be installed on the local machine.
A installation procedure that includes compilers using Conda is in active developpement, and will be released soon.
In the meantime, the installation steps using PyPI are:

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


### On cluster

To setup python environment on a HPC, we suggest the user to refer to the HPC documentation and the relevant IT service of the University/Institute.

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
