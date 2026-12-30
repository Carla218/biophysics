# biophysics project

# PKLR (PDB: 2VGB) Protein–Protein Interface Energy Analysis

This repository contains the scripts, processed structure files, and force-field parameters used to evaluate the interaction energy and mutational effects at the A–B subunit interface of human erythrocyte/liver pyruvate kinase (PKLR, PDB: `2VGB`).

## Repository Structure

### Scripts
* **`interface_residues.py`**: Identifies the residues forming the A–B interface based on a distance cut-off.
* **`prepare_files_from_gromacs.py`**: Extracts partial charges and van der Waals (VdW) parameters from GROMACS topology/structure outputs (`amber99sb-ildn` force field) to build `.pdbqt` and `.vdwprm` files.
* **`analysis.py`**: Computes the A–B interaction energy ($\Delta G^{A-B}$) using electrostatic (Mehler-Solmajer dielectric), van der Waals, and solvation (ASA) terms, and evaluates interface hot-spots (*in silico* alanine scanning) and mutations.

### Interface Definition
* **`2VGB_interface.txt`**: List of interface residues identified between chains A and B.

### Wild-Type Structure & Parameter Files
* **`2vgb_amberff.pdbqt` / `2vgb_amberff.vdwprm`**: Full prepared wild-type structure with AMBER99SB-ILDN charges and corresponding VdW parameters.
* **`chainA.pdbqt` / `chainB.pdbqt`**: Isolated chain A and chain B coordinate files used for unbound state energy calculations.

### Mutant Structure & Parameter Files
* **`2vgb_E427A.pdb`**, **`2vgb_E427A_amberff.pdbqt`**, **`2vgb_E427A_amberff.vdwprm`**: Structure and force-field parameter files for the E427A variant.
* **`2vgb_R569Q.pdb`**, **`2vgb_R569Q_amberff.pdbqt`**, **`2vgb_R569Q_amberff.vdwprm`**: Structure and force-field parameter files for the R569Q variant.

## Workflow Overview

1. **Interface Identification**: Determine A–B interface residues using a distance cut-off (`interface_residues.py` → `2VGB_interface.txt`).
2. **Structure Preparation & Parameterization**: Clean and repair the `2VGB` structure, assign `amber99sb-ildn` parameters via GROMACS (`pdb2gmx`), and convert them into `.pdbqt` and `.vdwprm` formats (`prepare_files_from_gromacs.py`).
3. **Energy Analysis**: Run `analysis.py` to compute pairwise and residue-level interaction energies for the wild-type dimer, perform *in silico* alanine scanning, and compare against the `E427A` and `R569Q` variants.
