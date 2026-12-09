# Pecube version 4.3


This version of Pecube is compatible with the user interface PecubeGUI.

## Standard installation and compilation

### GCC, GFortran, and MPI Installation Guide

This guide provides step-by-step instructions for installing:

- **GCC** (GNU C/C++ Compiler)
- **GFortran** (GNU Fortran Compiler)
- **MPI** (Message Passing Interface via OpenMPI)

on **Linux**, **macOS**, and **Windows** systems.

---

### Linux Installation

#### Ubuntu / Debian

##### Step 1: Update Package Lists

```bash
sudo apt update
```

---

##### Step 2: Install GCC and Development Tools

Install the standard GNU development toolchain:

```bash
sudo apt install build-essential
```

This package installs:

- gcc
- g++
- make
- development libraries

Verify the installation:

```bash
gcc --version
g++ --version
```

---

##### Step 3: Install GFortran

```bash
sudo apt install gfortran
```

Verify:

```bash
gfortran --version
```

Expected output:

```text
GNU Fortran (Ubuntu XX.X.X)
```

---

##### Step 4: Install OpenMPI

Install MPI support:

```bash
sudo apt install openmpi-bin libopenmpi-dev
```

Verify the installation:

```bash
mpicc --version
mpifort --version
mpirun --version
```

---

#### macOS Installation

The recommended installation method is **Homebrew**.

---

##### Step 1: Install Xcode Command Line Tools

Check whether they are already installed:

```bash
xcode-select -p
```

If not installed:

```bash
xcode-select --install
```

This installs:

- Apple Clang
- Build tools
- SDK headers
- make

---

##### Step 2: Install Homebrew

Install Homebrew:

```bash
/bin/bash -c "$(curl -fsSL https://raw.githubusercontent.com/Homebrew/install/HEAD/install.sh)"
```

Verify:

```bash
brew --version
```

---

##### Step 3: Install GCC and GFortran

```bash
brew install gcc
```

This package provides:

- gcc
- g++
- gfortran

Verify:

```bash
gfortran --version
```

and

```bash
gcc-14 --version
```

*(Version number may differ.)*

---

##### Apple Silicon (M1/M2/M3)

Compiler binaries are typically installed in:

```bash
/opt/homebrew/bin
```

Check:

```bash
ls /opt/homebrew/bin/gcc*
```

---

#### Intel Macs

Compiler binaries are typically installed in:

```bash
/usr/local/bin
```

Check:

```bash
ls /usr/local/bin/gcc*
```

---

##### Step 4: Install OpenMPI

```bash
brew install open-mpi
```

Verify:

```bash
mpicc --version
mpifort --version
mpirun --version
```

---

#### Windows

On Windows, installation and compilation of Pecube is more stable using Msys2 approach:

##### Step 1: Download Msys2

Download and install Msys2 from: https://www.msys2.org/
Open MSYS2 MINGW

##### Step 2: Install compilers

Download and install the gcc-gfortran and mpi compilers with the following two commands:

```
pacman -S mingw-w64x86_64-gcc-fortran
```
```
pacman -S mingw-w64-x86_64-msmpi
```
Install make if not available:
```
pacman -S make
```

### Pecube compilation

Go to the Pecube directory and write:

```
./bin/compile.sh
```

Pecube should compile.

### Test Pecube

To test the Pecube compilation, you can run EXMP1:

```
./bin/run.sh EXMP1
```

---


## Future installation (Not yet fully tested)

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
